#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Diagnostics;

// Missed gene signals check (2026-12-29, the author: "the missed genes, do they have Kozak, SD, ORF, if we take them and align them will we
// find a pattern on codons?"). An exploration, no rule.
//   dotnet run -c Release scripts/platform-checks/missed_gene_signals_check.cs <genes.tsv> [evidence.tsv] [podospora_codon.tsv]
// from the repo root, no database; genes.tsv is what splice_join_check.cs --genome writes, the other two what fungal_gene_evidence_check.cs
// and podospora_codon_check.cs write (they split the missed by homolog and by codon-position conservation, neither of which reads the start).
// Genes are lined up at their annotated start codon. The control is chance ORFs: ATG to stop, 50 aa and up, the first ATG after a stop, in
// DNA clear of annotated and called genes on both strands and mostly unmasked. They have an ORF by construction, as the annotated genes do.
//   Kozak   a base table over -12..-1 and +4..+6, half of the exact genes against half of the control; tested on the other halves
//   SD      a 4-mer of AGGAGG at -20..-5, against the same span moved to -60..-45
//   codons  a 64-codon table, exact genes against control ORFs; and the same trained on half of the missed, to find a pattern of their own
// "Share" places a group's mean score between the control's (0%) and the exact genes' (100%); a mean of log-odds is linear in a mixture.
// It is biased both ways: our exact genes were partly chosen by their start and codon scores and the missed for lacking them (too low), and
// the annotation's own gene predictor picks ORFs that look like genes, which chance ORFs weren't (too high). podospora_codon_check.cs has
// neither bias.
const int before = 12, after = 3, spaced = 49;
var watch = Stopwatch.StartNew();
var structures = GeneStructures.Read(args[0]);
Dictionary<string, bool> Flags(int arg, Func<string[], string?> key, Func<string[], bool> flag) => args.Length <= arg ? [] :
    File.ReadLines(args[arg]).Skip(1).Select(l => l.Split('\t')).Where(f => key(f) is not null).ToDictionary(f => key(f)!, flag);
var homolog = Flags(1, f => f[1] == "missed" ? $"{f[0]}|{f[6]}|{f[7]}|{f[8]}" : null, f => f[4] == "True");
var conserved = Flags(2, f => f[0] == "missed" && double.Parse(f[5], System.Globalization.CultureInfo.InvariantCulture) >= 0.8 ? $"Podospora pseudocomata|{f[1]}|{f[2]}|{f[3]}" : null,
    f => double.Parse(f[9], System.Globalization.CultureInfo.InvariantCulture) > 0);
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
    var items = new List<Item>();
    foreach (var g in own.Where(g => !g.Called && !g.Partial && g.Bases >= 150))
    {
        string key = $"{label}|{g.SeqId}|{g.Start}|{g.End}";
        items.Add(Make(genome[g.SeqId], g.Exons, g.Reverse, g.Group ?? (g.Class == "start wrong" ? "start wrong" : "other"), g,
            homolog.TryGetValue(key, out bool h) ? h : null, conserved.TryGetValue(key, out bool c) ? c : null));
    }
    long clear = 0;
    var chance = ControlOrfs(genome, own, ref clear);
    var sample = chance.OrderBy(_ => random.Next()).Take(6000).Select(o => Make(genome[o.SeqId], [(o.Start, o.End)], o.Reverse, "control", null, null, null)).ToList();
    items.AddRange(sample);
    foreach (var i in items) i.Learn = random.Next(2) == 0;

    var missed = items.Where(i => i.Group == "missed").ToList();
    Say($"ORF: missed genes with ATG, stop and no stop inside {missed.Average(i => i.Orf ? 1.0 : 0):P1} of {missed.Count:N0} (exact {items.Where(i => i.Group == "exact").Average(i => i.Orf ? 1.0 : 0):P1}); one exon {missed.Average(i => i.Gene!.Exons.Length == 1 ? 1.0 : 0):P0}.");
    var lengths = chance.Select(o => (o.End - o.Start) / 3).ToList();
    var single = missed.Where(i => i.Gene!.Exons.Length == 1).Select(i => i.Codons.Length).ToList();
    Say($"   Chance ORFs in {clear / 1e6:F1} Mb of clear DNA: " + string.Join(", ", new[] { 50, 100, 150, 200, 300 }.Select(n => $"{lengths.Count(l => l >= n):N0} of {n}+ aa")) +
        "; missed one-exon genes: " + string.Join(", ", new[] { 50, 100, 150, 200, 300 }.Select(n => $"{single.Count(l => l >= n):N0}")));

    var groups = new List<(string Name, Func<Item, bool> Of)>
    {
        ("exact (test half)", i => i.Group == "exact" && !i.Learn), ("start wrong", i => i.Group == "start wrong"), ("control ORFs (test half)", i => i.Group == "control" && !i.Learn),
        ("missed", i => i.Group == "missed"), ("missed, named", i => i.Group == "missed" && i.Gene!.IsNamed), ("missed, no function", i => i.Group == "missed" && !i.Gene!.IsNamed),
        ("missed, scores under zero", i => i.Group == "missed" && i.Gene!.Reason.StartsWith("scores under zero")), ("missed, outscored", i => i.Group == "missed" && i.Gene!.Reason.StartsWith("outscored")),
        ("missed, homolog", i => i.Group == "missed" && i.Homolog == true), ("missed, no homolog", i => i.Group == "missed" && i.Homolog == false),
        ("missed, codon pos. 3 conserved", i => i.Group == "missed" && i.Conserved == true), ("missed, not conserved", i => i.Group == "missed" && i.Conserved == false),
        ("missed under 100 aa", i => i.Group == "missed" && i.Codons.Length < 100),
    };

    // Starts.
    var exactLearn = items.Where(i => i.Group == "exact" && i.Learn && i.Context is not null).ToList();
    var controlLearn = items.Where(i => i.Group == "control" && i.Learn && i.Context is not null).ToList();
    double[,] real = Table(exactLearn, i => i.Context!, before + after, 4), null_ = Table(controlLearn, i => i.Context!, before + after, 4);
    foreach (var i in items) i.Kozak = i.Context is null ? double.NaN : Enumerable.Range(0, before + after).Sum(p => i.Context[p] < 0 ? 0 : Math.Log2(real[p, i.Context[p]] / null_[p, i.Context[p]]));
    // Codons.
    double[] CodonTable(IEnumerable<Item> of) { var t = Table(of.SelectMany(i => i.Codons.Skip(1).SkipLast(1)).Where(c => c >= 0).Select(c => new[] { c }).ToList(), c => c, 1, 64); return Enumerable.Range(0, 64).Select(c => t[0, c]).ToArray(); }
    var exactCodons = CodonTable(items.Where(i => i.Group == "exact" && i.Learn));
    var controlCodons = CodonTable(items.Where(i => i.Group == "control" && i.Learn));
    var missedCodons = CodonTable(missed.Where(i => i.Learn));
    foreach (var i in items)
    {
        i.Codon = Score(i.Codons, exactCodons, controlCodons, all: true);
        i.CodonEven = Score(i.Codons, exactCodons, controlCodons, all: false);
        i.OwnEven = Score(i.Codons, missedCodons, controlCodons, all: false);
    }

    var controls = items.Where(i => i.Group == "control" && !i.Learn).ToList();
    var exacts = items.Where(i => i.Group == "exact" && !i.Learn).ToList();
    var kozakControl = controls.Where(i => !double.IsNaN(i.Kozak)).Select(i => i.Kozak).Order().ToArray();
    var codonControl = controls.Select(i => i.CodonEven).Order().ToArray();
    double k0 = kozakControl.Average(), k1 = exacts.Where(i => !double.IsNaN(i.Kozak)).Average(i => i.Kozak);
    double c0 = PerCodon(controls), c1 = PerCodon(exacts);
    Say($"   {"group",-32} {"genes",6} | {"A/G at -3",9} {"start bits",10} {"AUC",6} {"share [95%]",22} | {"SD",6} {"moved",6} | {"periodicity",11} {"GC3",6} {"AUC 49 cod.",11} {"share [95%]",22}");
    foreach (var (name, of) in groups)
    {
        var g = items.Where(of).ToList();
        if (g.Count < 30) continue;
        var withStart = g.Where(i => !double.IsNaN(i.Kozak)).ToList();
        string Interval<T>(List<T> on, Func<List<T>, double> f) { var d = Enumerable.Range(0, 400).Select(_ => f(Enumerable.Range(0, on.Count).Select(_ => on[random.Next(on.Count)]).ToList())).Order().ToArray(); return $"{f(on),4:P0} [{d[10],4:P0} to {d[389],4:P0}]"; }
        var bases = PositionBases(g);
        Say($"   {name,-32} {g.Count,6:N0} | {withStart.Average(i => i.Context![before - 3] is 0 or 2 ? 1.0 : 0),9:P1} {Information(withStart, null_),10:F2} {Auc(withStart.Select(i => i.Kozak), kozakControl),6:F3} {Interval(withStart, w => (w.Average(i => i.Kozak) - k0) / (k1 - k0)),22} | " +
            $"{withStart.Average(i => i.Sd ? 1.0 : 0),6:P1} {withStart.Average(i => i.SdMoved ? 1.0 : 0),6:P1} | {Periodicity(bases),11:F4} {(bases[2, 1] + bases[2, 2]) / Enumerable.Range(0, 4).Sum(b => bases[2, b]),6:P1} {Auc(g.Select(i => i.CodonEven), codonControl),11:F3} {Interval(g, w => (PerCodon(w) - c0) / (c1 - c0)),22}");
    }
    var missedTest = missed.Where(i => !i.Learn).ToList();
    var noHomolog = missedTest.Where(i => i.Homolog == false).ToList();
    var ownControl = controls.Select(i => i.OwnEven).Order().ToArray();
    Say($"   A codon table trained on the other half of the missed: AUC against control ORFs {Auc(missedTest.Select(i => i.OwnEven), ownControl):F3} (exact genes' table {Auc(missedTest.Select(i => i.CodonEven), codonControl):F3}); " +
        (noHomolog.Count < 30 ? "" : $"missed without a homolog {Auc(noHomolog.Select(i => i.OwnEven), ownControl):F3} ({Auc(noHomolog.Select(i => i.CodonEven), codonControl):F3})"));
    double[] Tilt(double[] table) => Enumerable.Range(0, 64).Select(c => Math.Log2(table[c] / controlCodons[c])).ToArray();
    double[] e = Tilt(exactCodons), m = Tilt(missedCodons);
    var senses = Enumerable.Range(0, 64).Where(c => c is not (48 or 50 or 56)).ToArray();
    Say($"   Codon preferences against chance ORFs, missed vs exact: correlation {Correlation(senses.Select(c => e[c]).ToArray(), senses.Select(c => m[c]).ToArray()):F2}, slope {senses.Sum(c => e[c] * m[c]) / senses.Sum(c => e[c] * e[c]):F2}");
    string Name(int c) => $"{"ACGT"[c >> 4]}{"ACGT"[(c >> 2) & 3]}{"ACGT"[c & 3]}";
    Say("      most preferred in exact genes (exact / missed, log2): " + string.Join(", ", senses.OrderByDescending(c => e[c]).Take(8).Select(c => $"{Name(c)} {e[c]:+0.0;-0.0}/{m[c]:+0.0;-0.0}")));
    Say("      most preferred in the missed (missed / exact, log2):  " + string.Join(", ", senses.OrderByDescending(c => m[c]).Take(8).Select(c => $"{Name(c)} {m[c]:+0.0;-0.0}/{e[c]:+0.0;-0.0}")));
    Say("   Base shares A C G T at -6..-1 and +4 (commonest shown), lined up at the ATG");
    foreach (var (name, of) in groups.Where(g => g.Name is "exact (test half)" or "missed" or "missed, named" or "missed, homolog" or "missed, no homolog" or "control ORFs (test half)"))
    {
        var g = items.Where(i => of(i) && i.Context is not null).ToList();
        if (g.Count < 30) continue;
        var t = Table(g, i => i.Context!, before + after, 4);
        Say($"      {name,-28} " + string.Join("  ", Enumerable.Range(before - 6, 7).Select(p => { int b = Enumerable.Range(0, 4).MaxBy(x => t[p, x]); return $"{(p < before ? p - before : 4),2}:{"ACGT"[b]} {t[p, b]:P0}"; })));
    }
    return text.ToString();
}

static Item Make(string s, (int Start, int End)[] exons, bool reverse, string group, GeneStructure? gene, bool? homolog, bool? conserved)
{
    var cds = string.Concat(exons.Select(e => s[e.Start..e.End]));
    if (reverse) cds = GeneStructures.ReverseComplement(cds);
    var protein = GeneStructures.Translate(cds);
    bool orf = cds.Length % 3 == 0 && protein[0] == 'M' && protein.IndexOf('*') == protein.Length - 1;
    var codons = Enumerable.Range(0, cds.Length / 3).Select(i =>
    {
        int a = GeneStructures.Digit(cds[3 * i]), b = GeneStructures.Digit(cds[3 * i + 1]), c = GeneStructures.Digit(cds[3 * i + 2]);
        return (a | b | c) < 0 ? -1 : 16 * a + 4 * b + c;
    }).ToArray();
    string? upstream = reverse ? (exons[^1].End + 60 <= s.Length ? GeneStructures.ReverseComplement(s[exons[^1].End..(exons[^1].End + 60)]) : null)
        : exons[0].Start >= 60 ? s[(exons[0].Start - 60)..exons[0].Start] : null;
    if (protein[0] != 'M') upstream = null;
    var context = upstream is null ? null : (upstream[^before..] + cds.Substring(3, after)).Select(GeneStructures.Digit).ToArray();
    bool Sd(int from, int to) => upstream is not null && new[] { "AGGA", "GGAG", "GAGG" }.Any(w => upstream[(60 + from)..(61 + to)].Contains(w, StringComparison.OrdinalIgnoreCase));
    return new Item(group, gene, codons, context, orf, Sd(-20, -5), Sd(-60, -45), homolog, conserved);
}

static List<(string SeqId, int Start, int End, bool Reverse)> ControlOrfs(Dictionary<string, string> genome, List<GeneStructure> genes, ref long clear)
{
    var found = new List<(string, int, int, bool)>();
    foreach (var (id, s) in genome)
    {
        int at = 0;
        foreach (var g in genes.Where(g => g.SeqId == id).OrderBy(g => g.Start).Append(null))
        {
            int end = g?.Start ?? s.Length;
            if (end - at >= 300)
            {
                clear += end - at;
                var piece = s[at..end];
                foreach (bool reverse in new[] { false, true })
                {
                    var p = reverse ? GeneStructures.ReverseComplement(piece) : piece;
                    for (int frame = 0; frame < 3; frame++)
                    {
                        int start = -1;
                        // An ORF counts only after a stop seen in its frame, so its ATG is the first one.
                        bool open = false;
                        for (int i = frame; i + 3 <= p.Length; i += 3)
                        {
                            var residue = GeneStructures.Translate(p.Substring(i, 3))[0];
                            if (residue == 'X') { open = false; start = -1; }
                            else if (residue == '*')
                            {
                                if (start >= 0 && i + 3 - start >= 153 && p.AsSpan(start, i + 3 - start).ToArray().Count(char.IsLower) <= (i + 3 - start) / 2)
                                    found.Add(reverse ? (id, end - i - 3, end - start, true) : (id, at + start, at + i + 3, false));
                                (open, start) = (true, -1);
                            }
                            else if (residue == 'M' && open && start < 0) start = i;
                        }
                    }
                }
            }
            if (g is not null) at = Math.Max(at, g.End);
        }
    }
    return found;
}

static double[,] Table<T>(IReadOnlyCollection<T> of, Func<T, int[]> values, int positions, int letters)
{
    var t = new double[positions, letters];
    foreach (var x in of) { var v = values(x); for (int p = 0; p < positions; p++) if (v[p] >= 0) t[p, v[p]]++; }
    for (int p = 0; p < positions; p++)
    {
        double sum = Enumerable.Range(0, letters).Sum(b => t[p, b] + 0.5);
        for (int b = 0; b < letters; b++) t[p, b] = (t[p, b] + 0.5) / sum;
    }
    return t;
}

// Bits by which a group's own start table differs from the control's, less what a sample of this size shows by chance.
static double Information(List<Item> group, double[,] control)
{
    var t = Table(group, i => i.Context!, before + after, 4);
    double bits = 0;
    for (int p = 0; p < before + after; p++) for (int b = 0; b < 4; b++) bits += t[p, b] * Math.Log2(t[p, b] / control[p, b]);
    return bits - (before + after) * 3 / (2 * Math.Log(2) * group.Count);
}

static double[,] PositionBases(IEnumerable<Item> group)
{
    var t = new double[3, 4];
    foreach (var i in group) foreach (int c in i.Codons.Skip(1).SkipLast(1)) if (c >= 0) { t[0, c >> 4]++; t[1, (c >> 2) & 3]++; t[2, c & 3]++; }
    return t;
}

// Bits a base tells about its codon position.
static double Periodicity(double[,] t)
{
    double total = t.Cast<double>().Sum(), bits = 0;
    for (int p = 0; p < 3; p++)
        for (int b = 0; b < 4; b++)
        {
            double joint = t[p, b] / total, column = (t[0, b] + t[1, b] + t[2, b]) / total;
            bits += joint * Math.Log2(joint / (column / 3));
        }
    return bits;
}

static double Score(int[] codons, double[] real, double[] control, bool all)
{
    // Without the start and the stop: every codon, or a fixed number evenly spaced so that length doesn't decide how noisy the score is.
    int n = codons.Length - 2;
    var picked = all ? Enumerable.Range(1, n) : Enumerable.Range(0, spaced).Select(i => 1 + (int)((long)i * n / spaced));
    return picked.Where(i => codons[i] >= 0).Average(i => Math.Log2(real[codons[i]] / control[codons[i]]));
}

static double PerCodon(List<Item> group) => group.Average(i => i.Codon);

static double Auc(IEnumerable<double> scores, double[] control)
{
    double sum = 0; int n = 0;
    foreach (double s in scores)
    {
        int low = Array.BinarySearch(control, s), high;
        if (low < 0) low = high = ~low;
        else { high = low + 1; while (low > 0 && control[low - 1] == s) low--; while (high < control.Length && control[high] == s) high++; }
        sum += (low + high) / 2.0 / control.Length; n++;
    }
    return sum / n;
}

static double Correlation(double[] a, double[] b)
{
    double ma = a.Average(), mb = b.Average();
    return a.Zip(b, (x, y) => (x - ma) * (y - mb)).Sum() / Math.Sqrt(a.Sum(x => (x - ma) * (x - ma)) * b.Sum(y => (y - mb) * (y - mb)));
}

sealed record Item(string Group, GeneStructure? Gene, int[] Codons, int[]? Context, bool Orf, bool Sd, bool SdMoved, bool? Homolog, bool? Conserved)
{
    public bool Learn { get; set; }
    public double Kozak { get; set; }
    public double Codon { get; set; }
    public double CodonEven { get; set; }
    public double OwnEven { get; set; }
}
