#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;

// Decoder combination check (2026-12-29), the cheap checks behind the card on genes the fungal decoder misses because something outscored
// them. The author: "maybe we could combine the model trained against the misses and trained as our initial start, because both models
// complete each other". No rule; it sizes the card.
//   dotnet run -c Release scripts/platform-checks/decoder_combination_check.cs <genes.tsv>
// from the repo root, no database; genes.tsv is what splice_join_check.cs --genome writes beside its CSV.
//   1 Do they complete each other? Codon tables trained on half of the exact genes and on half of the misses, each against chance ORFs; the
//     other halves scored by either, by their sum, by the better of the two and by a logistic on both; then with the start context added.
//   2 A stronger start model: independent bases over -12..+6 (the decoder's) against 30 bases before the start, independent and as a
//     first-order chain. Real starts of all annotated genes, found or not, so our own decoder didn't choose them; decoys are ATGs inside
//     the coding sequence at least 60 nt from its start, any frame.
//   3 What outscored the outscored misses: the calls lying across them, and by how much those win.
const int before = 30, near = 12;
var watch = Stopwatch.StartNew();
var lines = File.ReadLines(args[0]).Skip(1).Select(l => l.Split('\t')).Where(f => f[1] != "dropped").ToList();
var structures = GeneStructures.Read(args[0]);
var droppedCalls = GeneStructures.Read(args[0], dropped: true);
// Optional: podospora_codon_check.cs's output, to see whether an arm finds the misses that evolve like coding sequence or the others.
var conserved = args.Length < 2 ? [] : File.ReadLines(args[1]).Skip(1).Select(l => l.Split('\t')).Where(f => f[0] == "missed" && double.Parse(f[5], CultureInfo.InvariantCulture) >= 0.8)
    .ToDictionary(f => $"{f[1]}|{f[2]}|{f[3]}", f => double.Parse(f[9], CultureInfo.InvariantCulture) > 0);
var scores = structures.Select((g, i) => (g, f: lines[i])).ToDictionary(x => x.g, x => x.f[10].Length == 0 ? null : x.f[10..14].Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray(), ReferenceEqualityComparer.Instance);
var files = new (string Label, string Prefix)[]
{
    ("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0"), ("Trichoderma semiorbis", "GCA_020045945.2_ASM2004594v2"), ("Venturia effusa", "GCA_007735645.1_ASM773564v1"),
};
var reports = new string[files.Length];
Parallel.For(0, files.Length, i => reports[i] = Report(files[i].Label, files[i].Prefix));
foreach (var r in reports) Console.WriteLine(r);
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s.");

string Report(string label, string prefix)
{
    var text = new System.Text.StringBuilder($"==== {label}\n");
    void Say(string line) => text.Append(line).Append('\n');
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", prefix + "_genomic.fna.gz"));
    var random = new Random(20261229);
    var own = structures.Where(g => g.Genome == label).ToList();
    var genes = own.Where(g => !g.Called && !g.Partial && g.Bases >= 150).Select(g => Read(genome[g.SeqId], g)).Where(g => g is not null).Select(g => g!).ToList();
    var chance = ChanceOrfs(genome, own).OrderBy(_ => random.Next()).Take(6000).ToList();
    foreach (var g in genes.Concat(chance)) g.Learn = random.Next(2) == 0;

    // 1. Two codon tables.
    var exact = genes.Where(g => g.Structure!.Group == "exact").ToList();
    var missed = genes.Where(g => g.Structure!.Group == "missed").ToList();
    double[] background = Codons(chance.Where(g => g.Learn)), fromExact = Codons(exact.Where(g => g.Learn)), fromMissed = Codons(missed.Where(g => g.Learn));
    double[,] startReal = Bases(exact.Where(g => g.Learn).Select(g => g.Context), near, 3), startNull = Bases(chance.Where(g => g.Learn).Select(g => g.Context), near, 3);
    foreach (var g in genes.Concat(chance))
    {
        g.E = g.Codon.Sum(c => Math.Log(fromExact[c] / background[c]));
        g.M = g.Codon.Sum(c => Math.Log(fromMissed[c] / background[c]));
        g.K = Independent(g.Context, startReal, startNull, near, 3);
    }
    var learnReal = exact.Concat(missed).Where(g => g.Learn).ToList();
    var learnChance = chance.Where(g => g.Learn).ToList();
    List<Read_> testMissed = missed.Where(g => !g.Learn).ToList(), testExact = exact.Where(g => !g.Learn).ToList(), testChance = chance.Where(g => !g.Learn).ToList();
    var logisticMissed = Logistic(missed.Where(g => g.Learn).ToList(), learnChance, g => [g.E, g.M]);
    var logisticStart = Logistic(missed.Where(g => g.Learn).ToList(), learnChance, g => [g.E, g.K]);
    var logisticLength = Logistic(missed.Where(g => g.Learn).ToList(), learnChance, g => [g.E, g.Codon.Length]);
    var logisticAll = Logistic(missed.Where(g => g.Learn).ToList(), learnChance, g => [g.E, g.M, g.K]);
    var arms = new (string Name, Func<Read_, double> Score)[]
    {
        ("exact genes' table", g => g.E), ("misses' table", g => g.M), ("sum of both", g => g.E + g.M), ("better of the two", g => Math.Max(g.E, g.M)),
        ("logistic on both", logisticMissed), ("length alone", g => g.Codon.Length), ("logistic, exact table + length", logisticLength), ("exact genes' table + start", g => g.E + g.K), ("  logistic", logisticStart), ("  logistic, both tables + start", logisticAll),
    };
    Say($"1 Held-out misses ({testMissed.Count:N0}) and exact genes ({testExact.Count:N0}) against chance ORFs ({testChance.Count:N0}), whole genes");
    Say($"   {"score",-32} {"AUC misses",10} {"AUC exact",10} {"misses found at 5% / 1% of chance ORFs",40}");
    foreach (var (name, score) in arms)
    {
        var control = testChance.Select(score).Order().ToArray();
        Say($"   {name,-32} {Auc(testMissed.Select(score), control),10:F3} {Auc(testExact.Select(score), control),10:F3} {Above(testMissed, score, control, 0.05),30:P1} / {Above(testMissed, score, control, 0.01):P1}");
    }
    double cutE = testChance.Select(g => g.E).Order().ElementAt((int)(0.95 * testChance.Count)), cutM = testChance.Select(g => g.M).Order().ElementAt((int)(0.95 * testChance.Count));
    int both = testMissed.Count(g => g.E > cutE && g.M > cutM), onlyE = testMissed.Count(g => g.E > cutE && g.M <= cutM), onlyM = testMissed.Count(g => g.E <= cutE && g.M > cutM);
    Say($"   At 5%: found by both {both / (double)testMissed.Count:P1}, only by the exact genes' table {onlyE / (double)testMissed.Count:P1}, only by the misses' {onlyM / (double)testMissed.Count:P1}; " +
        $"correlation of the two scores per codon {Correlation(testMissed.Select(g => g.E / g.Codon.Length).ToArray(), testMissed.Select(g => g.M / g.Codon.Length).ToArray()):F3}");

    if (label.StartsWith("Podospora") && conserved.Count > 0)
        foreach (bool kept in new[] { true, false })
        {
            var of = testMissed.Where(g => conserved.TryGetValue($"{g.Structure!.SeqId}|{g.Structure.Start}|{g.Structure.End}", out bool c) && c == kept).ToList();
            Say($"   Misses {(kept ? "with" : "without")} the codon-position pattern between the two genomes ({of.Count:N0}), found at 5% of chance ORFs: " + string.Join(", ", arms.Where(a => a.Name is "exact genes' table" or "misses' table" or "logistic on both" or "logistic, exact table + length")
                .Select(a => $"{a.Name} {Above(of, a.Score, testChance.Select(a.Score).Order().ToArray(), 0.05):P1}")));
        }

    // 2. Start models.
    List<int[]> Decoys(bool learn) => genes.Where(g => g.Learn == learn).SelectMany(g => g.Inside.OrderBy(_ => random.Next()).Take(5)).ToList();
    List<int[]> real = genes.Where(g => g.Learn).Select(g => g.Context).ToList(), decoy = Decoys(true), testDecoy = Decoys(false);
    double[,] near1 = Bases(real, near, 3), near0 = Bases(decoy, near, 3), far1 = Bases(real, before, 3), far0 = Bases(decoy, before, 3);
    double[,,] chain1 = Pairs(real), chain0 = Pairs(decoy);
    double chainNear(int[] c) => Chain(c, near1, near0, chain1, chain0, near);
    var startArms = new (string Name, Func<int[], double> Score)[]
    {
        ("-12..+6, independent (decoder's)", c => Independent(c, near1, near0, near, 3)), ("-30..+6, independent", c => Independent(c, far1, far0, before, 3)),
        ("-12..+6, first-order chain", chainNear), ("-30..+6, first-order chain", c => Chain(c, far1, far0, chain1, chain0, before)),
    };
    Say($"2 Starts of all annotated genes, {genes.Count(g => !g.Learn):N0} held out, against {testDecoy.Count:N0} ATGs inside coding sequence");
    foreach (var (name, score) in startArms)
    {
        var control = testDecoy.Select(score).Order().ToArray();
        var starts = genes.Where(g => !g.Learn).ToList();
        string Of(Func<Read_, bool> of) { var s = starts.Where(of).Select(g => score(g.Context)).ToList(); return s.Count < 30 ? "    -" : Auc(s, control).ToString("F3"); }
        var ordered = starts.Select(g => score(g.Context)).OrderDescending().ToArray();
        double half = ordered[ordered.Length / 2];
        Say($"   {name,-34} AUC all {Of(_ => true)}, exact {Of(g => g.Structure!.Group == "exact")}, start wrong {Of(g => g.Structure!.Class == "start wrong")}, missed {Of(g => g.Structure!.Group == "missed")}; inside ATGs past the cut that finds half: {control.Count(s => s >= half) / (double)control.Length:P1}");
    }

    // 3. What outscored them.
    var calls = own.Where(g => g.Called).ToLookup(g => g.SeqId);
    var all = own.Where(g => !g.Called).ToList();
    var outscored = all.Where(g => g.Reason.StartsWith("outscored")).ToList();
    Say($"3 Outscored by another reading: {outscored.Count:N0} of {all.Count:N0} genes ({outscored.Count / (double)all.Count:P1}); missed among them {outscored.Count(g => g.Group == "missed"):N0} ({outscored.Count(g => g.Group == "missed") / (double)all.Count:P1})");
    foreach (var (name, of) in new (string, Func<GeneStructure, bool>)[] { ("missed", g => g.Group == "missed"), ("called, but not right", g => g.Group != "missed") })
    {
        var rows = outscored.Where(of).Select(g =>
        {
            var across = calls[g.SeqId].Where(c => c.Start < g.End && c.End > g.Start).ToList();
            var same = across.Where(c => c.Reverse == g.Reverse).ToList();
            string kind = across.Count == 0 ? "nothing across it" : same.Count == 0 ? "opposite strand only" : same.Count == across.Count ? "same strand only" : "both strands";
            double rival = across.Sum(c => scores[c]?[0] ?? 0);
            return (Gene: g, Kind: kind, Across: across.Count, True: scores[g]![0], Rival: rival, Longer: across.Any(c => c.Bases > g.Bases),
                InIntron: same.Any(c => c.Exons.Zip(c.Exons.Skip(1), (a, b) => (a.End, b.Start)).Any(i => i.End <= g.Start && i.Start >= g.End)),
                OnGene: across.Count > 0 && across.All(c => c.Class != "extra"));
        }).ToList();
        Say($"   {name} ({rows.Count:N0}): median own score {Median(rows.Select(r => r.True)):F1}, CDS {Median(rows.Select(r => (double)r.Gene.Bases)):F0} bases");
        var free = rows.Where(r => r.Across == 0).ToList();
        if (free.Count > 0)
        {
            var lostHere = droppedCalls.Where(d => d.Genome == label).ToLookup(d => (d.SeqId, d.Reverse));
            var blockers = free.Select(r => lostHere[(r.Gene.SeqId, r.Gene.Reverse)].Where(d => d.Start < r.Gene.End && d.End > r.Gene.Start).ToList()).ToList();
            Say($"      of those with nothing across them, a call on their own strand lay there and was dropped for {blockers.Count(b => b.Count > 0):N0} of {free.Count:N0}; it had their very exons in part {blockers.Zip(free).Count(x => x.First.Any(d => d.Exons.Any(e => x.Second.Gene.Exons.Any(g => e.Start < g.End && e.End > g.Start)))):N0} times");
        }
        foreach (var k in rows.GroupBy(r => r.Kind).OrderByDescending(k => k.Count()))
            Say($"      {k.Key,-22} {k.Count(),5:N0} ({k.Count() / (double)rows.Count,5:P0}); rivals score {Median(k.Select(r => r.Rival)),6:F1}, gene {Median(k.Select(r => r.True)),6:F1}, behind by {Median(k.Select(r => r.Rival - r.True)),6:F1}; " +
                $"within 5: {k.Count(r => r.Rival - r.True <= 5) / (double)k.Count(),4:P0}; every rival on an annotated gene {k.Count(r => r.OnGene) / (double)k.Count(),4:P0}; inside a rival's intron {k.Count(r => r.InIntron) / (double)k.Count(),4:P0}");
    }
    return text.ToString();
}

static Read_? Read(string s, GeneStructure g)
{
    int at = g.Reverse ? g.End : g.Start;
    if (at < before || at > s.Length - before) return null;
    var cds = GeneStructures.CodingSequence(g, s);
    var upstream = g.Reverse ? GeneStructures.ReverseComplement(s[at..(at + before)]) : s[(at - before)..at];
    return Make(upstream, cds, g);
}

static Read_? Make(string upstream, string cds, GeneStructure? g)
{
    if (!GeneStructures.Translate(cds[..3]).StartsWith('M')) return null;
    var letters = (upstream + cds).Select(GeneStructures.Digit).ToArray();
    int[] Around(int start) => [.. letters[(start - before)..start], .. letters[(start + 3)..(start + 6)]];
    var inside = new List<int[]>();
    if (g is not null)
        for (int i = before + 60; i + 6 <= letters.Length; i++)
            if (letters[i] == 0 && letters[i + 1] == 3 && letters[i + 2] == 2) inside.Add(Around(i));
    var codons = Enumerable.Range(1, cds.Length / 3 - 2).Select(i => before + 3 * i).Where(i => (letters[i] | letters[i + 1] | letters[i + 2]) >= 0).Select(i => 16 * letters[i] + 4 * letters[i + 1] + letters[i + 2]).ToArray();
    return new Read_(g, codons, Around(before), inside);
}

// ATG to stop of 50 aa and up, the first ATG after a stop, clear of annotated and called genes, mostly unmasked.
static List<Read_> ChanceOrfs(Dictionary<string, string> genome, List<GeneStructure> genes)
{
    var found = new List<Read_>();
    foreach (var (id, s) in genome)
    {
        int at = 0;
        foreach (var g in genes.Where(g => g.SeqId == id).OrderBy(g => g.Start).Append(null))
        {
            int end = g?.Start ?? s.Length;
            if (end - at >= 300)
                foreach (bool reverse in new[] { false, true })
                {
                    var p = reverse ? GeneStructures.ReverseComplement(s[at..end]) : s[at..end];
                    for (int frame = 0; frame < 3; frame++)
                    {
                        var protein = GeneStructures.Translate(p, frame);
                        int start = -1; bool open = false;
                        for (int i = 0; i < protein.Length; i++)
                        {
                            if (protein[i] == 'X') (open, start) = (false, -1);
                            else if (protein[i] == '*')
                            {
                                int from = frame + 3 * start, to = frame + 3 * i + 3;
                                if (start >= 0 && i - start >= 50 && from >= before && p[from..to].Count(char.IsLower) <= (to - from) / 2 && Make(p[(from - before)..from], p[from..to], null) is { } orf) found.Add(orf);
                                (open, start) = (true, -1);
                            }
                            else if (protein[i] == 'M' && open && start < 0) start = i;
                        }
                    }
                }
            if (g is not null) at = Math.Max(at, g.End);
        }
    }
    return found;
}

static double[] Codons(IEnumerable<Read_> genes)
{
    var t = Enumerable.Repeat(0.5, 64).ToArray();
    foreach (var g in genes) foreach (int c in g.Codon) t[c]++;
    double sum = t.Sum();
    return [.. t.Select(x => x / sum)];
}

// Contexts are 30 bases before the start and 3 after the ATG; a model of `n` before reads the last n of the 30.
static double[,] Bases(IEnumerable<int[]> contexts, int n, int after)
{
    var t = new double[n + after, 4];
    foreach (var c in contexts) for (int p = 0; p < n + after; p++) if (c[before - n + p] is >= 0 and int b) t[p, b]++;
    for (int p = 0; p < n + after; p++) { double sum = Enumerable.Range(0, 4).Sum(b => t[p, b] + 0.5); for (int b = 0; b < 4; b++) t[p, b] = (t[p, b] + 0.5) / sum; }
    return t;
}

static double Independent(int[] context, double[,] real, double[,] control, int n, int after) =>
    Enumerable.Range(0, n + after).Sum(p => context[before - n + p] is >= 0 and int b ? Math.Log(real[p, b] / control[p, b]) : 0);

static double[,,] Pairs(List<int[]> contexts)
{
    var t = new double[before + 3, 4, 4];
    foreach (var c in contexts) for (int p = 1; p < before + 3; p++) if (c[p - 1] >= 0 && c[p] >= 0) t[p, c[p - 1], c[p]]++;
    for (int p = 1; p < before + 3; p++)
        for (int a = 0; a < 4; a++) { double sum = Enumerable.Range(0, 4).Sum(b => t[p, a, b] + 0.5); for (int b = 0; b < 4; b++) t[p, a, b] = (t[p, a, b] + 0.5) / sum; }
    return t;
}

static double Chain(int[] context, double[,] first1, double[,] first0, double[,,] next1, double[,,] next0, int n)
{
    int from = before - n;
    double score = context[from] >= 0 ? Math.Log(first1[0, context[from]] / first0[0, context[from]]) : 0;
    for (int p = from + 1; p < before + 3; p++)
        if (context[p - 1] >= 0 && context[p] >= 0) score += Math.Log(next1[p, context[p - 1], context[p]] / next0[p, context[p - 1], context[p]]);
    return score;
}

// Logistic regression on standardized features, by gradient steps; both sides weigh the same.
static Func<Read_, double> Logistic(List<Read_> real, List<Read_> control, Func<Read_, double[]> features)
{
    var x = real.Concat(control).Select(features).ToArray();
    int d = x[0].Length;
    double[] mean = [.. Enumerable.Range(0, d).Select(j => x.Average(r => r[j]))], sd = [.. Enumerable.Range(0, d).Select(j => Math.Sqrt(x.Average(r => (r[j] - mean[j]) * (r[j] - mean[j]))))], w = new double[d];
    double bias = 0;
    for (int round = 0; round < 3000; round++)
    {
        var slope = new double[d]; double slope0 = 0;
        for (int i = 0; i < x.Length; i++)
        {
            double z = bias; for (int j = 0; j < d; j++) z += w[j] * (x[i][j] - mean[j]) / sd[j];
            double error = ((i < real.Count ? 1 : 0) - 1 / (1 + Math.Exp(-z))) / (2.0 * (i < real.Count ? real.Count : control.Count));
            slope0 += error; for (int j = 0; j < d; j++) slope[j] += error * (x[i][j] - mean[j]) / sd[j];
        }
        bias += 2 * slope0; for (int j = 0; j < d; j++) w[j] += 2 * slope[j];
    }
    return g => { var f = features(g); return Enumerable.Range(0, d).Sum(j => w[j] * (f[j] - mean[j]) / sd[j]); };
}

static double Above(List<Read_> genes, Func<Read_, double> score, double[] control, double share)
{
    double cut = control[(int)((1 - share) * control.Length)];
    return genes.Count(g => score(g) > cut) / (double)genes.Count;
}

static double Auc(IEnumerable<double> scores, double[] control)
{
    double sum = 0; int n = 0;
    foreach (double s in scores)
    {
        int at = Array.BinarySearch(control, s);
        sum += (at < 0 ? ~at : at + 0.5) / control.Length; n++;
    }
    return sum / n;
}

static double Median(IEnumerable<double> values) { var a = values.Order().ToArray(); return a.Length == 0 ? double.NaN : a[a.Length / 2]; }

static double Correlation(double[] a, double[] b)
{
    double ma = a.Average(), mb = b.Average();
    return a.Zip(b, (x, y) => (x - ma) * (y - mb)).Sum() / Math.Sqrt(a.Sum(x => (x - ma) * (x - ma)) * b.Sum(y => (y - mb) * (y - mb)));
}

sealed record Read_(GeneStructure? Structure, int[] Codon, int[] Context, List<int[]> Inside)
{
    public bool Learn { get; set; }
    public double E { get; set; }
    public double M { get; set; }
    public double K { get; set; }
}
