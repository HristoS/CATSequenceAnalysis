#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:include shared/ShiftedWindowScore.cs
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using SequenceAnalyses;
using SequencePlatform.Core;

// Shifted gene score check (2026-12-29, the card "a gene score that forgives insertions and moved starts", step 1; step 0's ceiling was
// 67.9 / 68.8%, results/README.md section 2). Stored genes don't change; the query's windows may each slide along the protein, at a cost per
// residue moved (shared/ShiftedWindowScore.cs), and only the best few genes of today's search are scored again.
//   dotnet run -c Release scripts/platform-checks/shifted_gene_score_check.cs <genes.tsv,...> <changes.tsv,...> --tune [output.csv]
//   dotnet run -c Release scripts/platform-checks/shifted_gene_score_check.cs <genes.tsv,...> <changes.tsv,...> --cost <c> --start <s> --range <r> --top <n> [--calls] [--time] [output.csv]
// from the repo root, no database, no download. genes.tsv is what splice_join_check.cs --genome --again [--unseen] writes, changes.tsv what
// --relatives [--unseen] writes.
//
// --tune walks the grid on Podospora pseudocomata, Trichoderma semiorbis and Venturia effusa searching each other: a different gene set and
// different query proteins from the judged run, so nothing is chosen on what judges. The judged run takes one setting on the command line and
// measures Pyricularia oryzae and Aspergillus fumigatus searched by each other's proteins, as step 0 did.
// The right answer is the annotated gene closest to the query by direct alignment over 70% of both proteins and past the score 0.5% of
// shuffled queries pass, exactly as predicted_gene_search_check.cs picks it, so today's arm reproduces its 54.9 / 55.2%.
// Rules of the card, fixed before the run: keep the shifted score if the right gene comes first >= 5 points more often on Pyricularia and
// Aspergillus both; the cross-genus rules are ProteinMomentCreditBenchmark.ShiftedWindows on confirm64c; a query may take at most 1.5x as long
// (--time, measured one query at a time).
// --calls adds the decoder's calls (after the relatives step) in place of the annotated genes, reported, not gated.
const int shuffledSample = 1000, shuffledCut = 5, timedQueries = 150;
string[] tuningFungi = ["Podospora pseudocomata", "Trichoderma semiorbis", "Venturia effusa"];
string[] judgedFungi = ["Pyricularia oryzae", "Aspergillus fumigatus"];
string[] bandNames = ["50-99", "100-199", "200-299", "300-499", "500+"];
var files = new Dictionary<string, string>
{
    ["Pyricularia oryzae"] = "GCF_000002495.2_MG8", ["Aspergillus fumigatus"] = "GCF_000002655.1_ASM265v1",
    ["Podospora pseudocomata"] = "GCF_035222375.1_CBS415.72m_1.0", ["Trichoderma semiorbis"] = "GCA_020045945.2_ASM2004594v2",
    ["Venturia effusa"] = "GCA_007735645.1_ASM773564v1",
};

bool tuning = args.Contains("--tune"), withCalls = args.Contains("--calls");
bool onlyTimed = args.Contains("--only-time"), timed = onlyTimed || args.Contains("--time");
double Argument(string name, double fallback) => Array.IndexOf(args, name) is int i && i >= 0 ? double.Parse(args[i + 1], CultureInfo.InvariantCulture) : fallback;
var fungi = tuning ? tuningFungi : judgedFungi;
// The coarse grid walks the whole range; --fine refines around cost 0.05 with a charged start, where the first run left both corpora
// closest, and makes the range the lever between them (+-15 favoured confirm64, +-50 the fungi).
// --quantize asks what a job that carries the query as finer windows instead of the protein could recut: the settled setting with its shifts
// restricted to multiples of q residues (step 2's card, the check before any migration). q = 1 is the control and must reproduce the setting.
var quantize = Array.IndexOf(args, "--quantize") is int at && at >= 0
    ? args[at + 1].Split(',').Select(int.Parse).ToArray()
    : null;
Setting[] settings = quantize is not null
    ? [.. quantize.Select(q => new Setting(Argument("--cost", 0.2), Argument("--start", 0), (int)Argument("--range", 50), q))]
    : tuning
    ? args.Contains("--fine")
        ? (from cost in new[] { 0.03, 0.05, 0.07, 0.1 }
           from share in new[] { 0.5, 1.0, 1.5 }
           from range in new[] { 15, 20, 25, 30, 35, 40, 50 }
           select new Setting(cost, share * cost, range)).ToArray()
        : (from cost in new[] { 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5 }
           from start in new[] { 0.0, 1.0 }
           from range in new[] { 15, 50 }
           select new Setting(cost, start * cost, range)).ToArray()
    : [new Setting(Argument("--cost", 0.05), Argument("--start", 0), (int)Argument("--range", 50))];
int[] tops = tuning && quantize is null ? (args.Contains("--fine") ? [200] : [50, 100, 200]) : [(int)Argument("--top", quantize is null ? 100 : 200)];
int maxShift = settings.Max(s => s.Range), mostRescored = tops.Max(), cells = settings.Length * tops.Length;
Cell CellAt(int c) => new(settings[c / tops.Length], tops[c % tops.Length]);
var output = args.LastOrDefault(a => a.EndsWith(".csv", StringComparison.OrdinalIgnoreCase))
    ?? (tuning ? "ShiftedGeneScore_Tuning.csv" : null);

var watch = Stopwatch.StartNew();
var workers = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) };
var structures = args[0].Split(',').SelectMany(f => GeneStructures.Read(f)).ToLookup(g => g.Genome);
var changes = args[1].Split(',').SelectMany(f => File.ReadLines(f).Skip(1)).Select(l => l.Split('\t')).ToDictionary(f => (f[0], f[1], f[2] == "-", f[3]), f => f[4]);
Console.WriteLine($"{cells} setting(s), shifts up to +-{maxShift} residues, {mostRescored} genes rescored; {(tuning ? "tuning on " : "judging ")}{string.Join(", ", fungi)}");

var loaded = fungi.AsParallel().AsOrdered().Select(name =>
{
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", files[name] + "_genomic.fna.gz"));
    var annotated = structures[name].Where(g => !g.Called).ToArray();
    var calls = structures[name].Where(g => g.Called)
        .Select(g => changes.TryGetValue((g.Genome, g.SeqId, g.Reverse, Text(g.Exons)), out var to)
            ? g with { Exons = [.. to.Split(';').Select(e => e.Split('-')).Select(e => (int.Parse(e[0]), int.Parse(e[1])))] }
            : g).ToArray();
    return new Fungus(name, genome, annotated, calls);
}).ToArray().ToDictionary(f => f.Name);
Console.WriteLine($"read {loaded.Count} genomes in {watch.Elapsed.TotalSeconds:F0} s");

var lines = new List<string> { "target,source,arm,cost per residue,start cost,range,rescored,queries,today,shifted,compared at all" };
var verdicts = new List<(string Target, double Today, double Shifted)>();
var tunedHits = new long[cells];
long tunedQueries = 0, tunedToday = 0;
foreach (var target in onlyTimed ? Enumerable.Empty<Fungus>() : fungi.Select(f => loaded[f]))
{
    var layers = new[] { new Layer(target, target.Annotated), withCalls ? new Layer(target, target.Calls) : null };
    var standsFor = withCalls ? StandsFor(target) : null;
    var complete = target.Annotated.Select((g, i) => (Index: i, Protein: g.Partial ? null : ProteinOf(target, g))).Where(x => x.Protein is not null).ToArray();
    var library = new ProteinRelatives([.. complete.Select(x => (0, LowComplexity.Mask(ProteinRelatives.Encode(x.Protein!))))]);

    foreach (var name in fungi.Where(f => f != target.Name))
    {
        var source = loaded[name];
        var pool = source.Annotated.Where(g => !g.Partial).Select(g => (Gene: g, Protein: ProteinOf(source, g)))
            .Where(x => x.Protein is { Length: >= ProteinSearch.MinLengthAa and <= ProteinSearch.MaxLengthAa }).ToArray();
        var random = new Random(20261229);
        var shuffled = pool.OrderBy(_ => random.Next()).Take(shuffledSample)
            .Select(q => { var p = ProteinRelatives.Encode(q.Protein!); random.Shuffle(p); return LowComplexity.Mask(p); }).ToArray();
        int cut = shuffled.AsParallel().Select(p => ProteinRelatives.Scores([.. library.Find(p, -1).Select(t => library.Proteins[t].Protein)], p)
            .DefaultIfEmpty(0).Max()).OrderDescending().ElementAt(shuffledCut);
        var found = new Asked?[pool.Length];
        Parallel.ForEach(Partitioner.Create(0, pool.Length, 16), workers, part =>
        {
            for (int i = part.Item1; i < part.Item2; i++)
            {
                var p = LowComplexity.Mask(ProteinRelatives.Encode(pool[i].Protein!));
                var near = library.Find(p, -1);
                var scores = ProteinRelatives.Scores([.. near.Select(t => library.Proteins[t].Protein)], p);
                double self = ProteinRelatives.Self(p);
                foreach (var (t, score) in near.Zip(scores).Where(x => x.Second > cut)
                    .OrderByDescending(x => 2 * x.Second / (self + ProteinRelatives.Self(library.Proteins[x.First].Protein))))
                    if (ProteinRelatives.Covers(p, library.Proteins[t].Protein) is { A: >= 0.7, B: >= 0.7 })
                    {
                        found[i] = new Asked(pool[i].Gene.Name, pool[i].Protein!, complete[t].Index, cells);
                        break;
                    }
            }
        });
        var asked = found.OfType<Asked>().ToArray();
        Console.WriteLine($"\n==== {name} proteins search {target.Name}: {pool.Length:N0} proteins, {asked.Length:N0} with a relative over the whole length " +
            $"(cut {cut}; {watch.Elapsed.TotalSeconds:F0} s)");

        var truths = asked.Select(a => new[] { a.Truth, withCalls ? standsFor![a.Truth] : -1 }).ToArray();
        Parallel.For(0, asked.Length, workers, i =>
        {
            var atShifts = ShiftedWindowScore.AtShifts(asked[i].Protein, maxShift);
            for (int arm = 0; arm < layers.Length; arm++)
                if (layers[arm] is { } layer) Evaluate(layer, asked[i], arm, truths[i][arm], atShifts);
        });
        Report(target.Name, name, 0, "annotated", asked);
        if (withCalls) Report(target.Name, name, 1, "decoder + relatives", asked);
        if (tuning)
        {
            tunedQueries += asked.Length;
            tunedToday += asked.Count(a => a.Today[0]);
            for (int c = 0; c < cells; c++) tunedHits[c] += asked.Count(a => a.Shifted[0][c]);
        }
    }
}

if (tuning)
{
    var best = Enumerable.Range(0, cells).Select(c => (Cell: CellAt(c), First: tunedHits[c] / (double)tunedQueries))
        .OrderByDescending(x => x.First).ThenBy(x => x.Cell.Top).ThenBy(x => x.Cell.Setting.Range).ToArray();
    double today = tunedToday / (double)tunedQueries;
    Console.WriteLine($"\n==== the grid, pooled over the tuning fungi ({tunedQueries:N0} queries; today {today:P2}, rule +5 points)");
    lines.Add("");
    lines.Add($"cost per residue,start cost,range,rescored,right gene first,vs today (pooled today {Format(today)})");
    foreach (var x in best)
        lines.Add(string.Join(",", Format(x.Cell.Setting.PerResidue), Format(x.Cell.Setting.StartCost), x.Cell.Setting.Range, x.Cell.Top,
            Format(x.First), Format(100 * (x.First - today))));
    foreach (var x in best.Take(18)) Console.WriteLine($"   {x.Cell}  {x.First:P2} ({100 * (x.First - today):+0.0;-0.0} points)");
    Console.WriteLine($"\nchosen: {best[0].Cell} at {best[0].First:P2}; judge it with --cost {Format(best[0].Cell.Setting.PerResidue)} " +
        $"--start {Format(best[0].Cell.Setting.StartCost)} --range {best[0].Cell.Setting.Range} --top {best[0].Cell.Top}");
}
else if (verdicts.Count > 0)
{
    bool pass = verdicts.All(v => v.Shifted - v.Today >= 0.05);
    Console.WriteLine("\nRule (right gene first >= 5 points more often on both): " + string.Join("; ",
        verdicts.Select(v => $"{v.Target} {v.Today:P1} -> {v.Shifted:P1} ({100 * (v.Shifted - v.Today):+0.0;-0.0})")) + $": {(pass ? "PASSES" : "FAILS")}");
}
if (timed) Time();
if (output is not null) File.WriteAllLines(output, lines);
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s");

// Today's search of one layer, then the shifted score of the best `mostRescored` genes; the flags of every grid cell per arm.
void Evaluate(Layer layer, Asked a, int arm, int truth, sbyte[][] atShifts)
{
    var query = ProteinQuery.FromProtein(a.Protein, ProteinQuery.StandardCode, GeneLayer.Residue);
    var packed = ZCurveResidueProfile.QueryFromFeatures(query.Axes);
    var candidate = ProteinSearch.CandidateRule(query);
    var scored = new List<(int Gene, double Score)>();
    foreach (int bucket in GeneProfiles.BucketsFor(query.LengthAa, ProteinSearch.LengthBand))
        if (layer.Rows.TryGetValue(bucket, out var row))
            ZCurveResidueProfile.ScoreRow(row, packed, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)], candidate,
                (gene, score) => scored.Add((gene.Family, score)));
    if (truth < 0 || !scored.Any(x => x.Gene == truth)) return;
    a.Compared[arm] = true;
    int first = -1;
    double top = double.NegativeInfinity;
    foreach (var (gene, score) in scored) if (score > top) (top, first) = (score, gene);
    a.Today[arm] = first == truth;

    var order = scored.Select((x, i) => (x.Gene, x.Score, i)).OrderByDescending(x => x.Score).ThenBy(x => x.i).ToArray();
    var scorer = new ShiftedWindowScore(maxShift, query.WindowCount);
    int rescored = Math.Min(mostRescored, order.Length);
    var shifted = new double[rescored, settings.Length];
    var chosen = new int[query.WindowCount];
    for (int n = 0; n < rescored; n++)
    {
        var levels = layer.Levels[layer.Stored[order[n].Gene]];
        scorer.Measure(atShifts, levels, ShiftedWindowScore.CommonWindows(packed, levels));
        if (scorer.Unshifted() != order[n].Score) a.Mismatched = true;
        for (int s = 0; s < settings.Length; s++) shifted[n, s] = scorer.Score(settings[s].PerResidue, settings[s].StartCost, settings[s].Range, null, settings[s].Step);
        if (settings.Length == 1 && order[n].Gene == truth)
        {
            scorer.Score(settings[0].PerResidue, settings[0].StartCost, settings[0].Range, chosen, settings[0].Step);
            a.Moved = chosen.Take(scorer.Windows).Count(v => v != 0);
            a.Widest = chosen.Take(scorer.Windows).Select(Math.Abs).DefaultIfEmpty(0).Max();
        }
    }
    for (int c = 0; c < cells; c++)
    {
        var cell = CellAt(c);
        int kept = Math.Min(cell.Top, rescored), setting = c / tops.Length;
        double outside = kept < order.Length ? order[kept].Score : double.NegativeInfinity, bestIn = double.NegativeInfinity;
        int winner = -1;
        for (int n = 0; n < kept; n++) if (shifted[n, setting] > bestIn) (bestIn, winner) = (shifted[n, setting], order[n].Gene);
        a.Shifted[arm][c] = winner == truth && bestIn > outside;
    }
}

void Report(string target, string source, int arm, string name, Asked[] asked)
{
    double Rate(Func<Asked, bool> of) => asked.Count(of) / (double)Math.Max(1, asked.Length);
    double before = Rate(a => a.Today[arm]);
    Console.WriteLine($"   {name,-20} {asked.Length,6:N0} queries; today {before:P1}, compared {Rate(a => a.Compared[arm]):P1}" +
        (asked.Any(a => a.Mismatched) ? $"; {asked.Count(a => a.Mismatched)} unshifted scores off the stored row" : ""));
    for (int c = 0; c < cells; c++)
    {
        var cell = CellAt(c);
        double after = Rate(a => a.Shifted[arm][c]);
        lines.Add(string.Join(",", target, source, name, Format(cell.Setting.PerResidue), Format(cell.Setting.StartCost), cell.Setting.Range, cell.Top,
            asked.Length, Format(before), Format(after), Format(Rate(a => a.Compared[arm]))));
        if (cells <= 4) Console.WriteLine($"      {cell} -> {after:P1} ({100 * (after - before):+0.0;-0.0} points)");
    }
    if (cells > 1) return;
    if (!tuning && arm == 0) verdicts.Add((target, before, Rate(a => a.Shifted[0][0])));
    var moved = asked.Where(a => a.Compared[arm]).ToArray();
    Console.WriteLine($"      the right gene's windows moved for {moved.Count(a => a.Moved > 0) / (double)Math.Max(1, moved.Length):P1} of the compared, " +
        $"widest shift at the range's edge {moved.Count(a => a.Widest >= settings[0].Range) / (double)Math.Max(1, moved.Length):P1}");
    for (int b = 0; b < bandNames.Length; b++)
    {
        var band = asked.Where(a => BandOf(a.Protein.Length) == b).ToArray();
        if (band.Length > 0)
            Console.WriteLine($"      {bandNames[b],-9} {band.Length,6:N0}: {band.Count(a => a.Today[arm]) / (double)band.Length:P1} -> " +
                $"{band.Count(a => a.Shifted[arm][0]) / (double)band.Length:P1}");
    }
}

// One query at a time, no parallelism: today's search, then the same search with the shifted rescoring on top.
void Time()
{
    var target = loaded[fungi[0]];
    var layer = new Layer(target, target.Annotated);
    var source = loaded[fungi[1]];
    var random = new Random(20261229);
    var sample = source.Annotated.Where(g => !g.Partial).Select(g => ProteinOf(source, g))
        .Where(p => p is { Length: >= ProteinSearch.MinLengthAa and <= ProteinSearch.MaxLengthAa }).OrderBy(_ => random.Next()).Take(timedQueries).ToArray();
    var plain = new List<double>();
    var cutting = new List<double>();
    var rescoring = new List<double>();
    for (int round = 0; round < 2; round++)
        foreach (var protein in sample)
        {
            var query = ProteinQuery.FromProtein(protein!, ProteinQuery.StandardCode, GeneLayer.Residue);
            var packed = ZCurveResidueProfile.QueryFromFeatures(query.Axes);
            var candidate = ProteinSearch.CandidateRule(query);
            var clock = Stopwatch.StartNew();
            var scored = new List<(int Gene, double Score)>();
            foreach (int bucket in GeneProfiles.BucketsFor(query.LengthAa, ProteinSearch.LengthBand))
                if (layer.Rows.TryGetValue(bucket, out var row))
                    ZCurveResidueProfile.ScoreRow(row, packed, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)], candidate,
                        (gene, score) => scored.Add((gene.Family, score)));
            double today = clock.Elapsed.TotalMilliseconds;
            var order = scored.OrderByDescending(x => x.Score).Take(mostRescored).ToArray();
            var atShifts = ShiftedWindowScore.AtShifts(protein!, maxShift);
            double cut = clock.Elapsed.TotalMilliseconds;
            var scorer = new ShiftedWindowScore(maxShift, query.WindowCount);
            foreach (var (gene, _) in order)
            {
                var levels = layer.Levels[layer.Stored[gene]];
                scorer.Measure(atShifts, levels, ShiftedWindowScore.CommonWindows(packed, levels));
                scorer.Score(settings[0].PerResidue, settings[0].StartCost, settings[0].Range);
            }
            if (round == 0) continue;
            plain.Add(today);
            cutting.Add(cut - today);
            rescoring.Add(clock.Elapsed.TotalMilliseconds - cut);
        }
    double Median(List<double> values) { var sorted = values.Order().ToArray(); return sorted[sorted.Length / 2]; }
    double added = Median(cutting) + Median(rescoring);
    Console.WriteLine($"\nTime per query on {target.Name} ({plain.Count} queries, one at a time, {mostRescored} genes rescored): " +
        $"this harness's own search of one genome {Median(plain):F2} ms, added {added:F1} ms " +
        $"(recutting the query at {2 * maxShift + 1} shifts {Median(cutting):F1} ms, scoring the shortlist {Median(rescoring):F1} ms)");
    Console.WriteLine($"   against this harness's search {(Median(plain) + added) / Median(plain):F1}x; against a catalogue protein search of " +
        $"2,800-7,800 ms (results/README.md, SearchBreakdown) {1 + added / 7800:F3}-{1 + added / 2800:F3}x (rule 1.5x)");
    lines.Add($"timing,{target.Name},{plain.Count},{Median(plain):F2},{Median(cutting):F2},{Median(rescoring):F2}");
}

// The call standing for each annotated gene: the one sharing most of its coding bases, if at least half (predicted_gene_search_check.cs).
int[] StandsFor(Fungus f)
{
    var at = f.Calls.Select((c, i) => (c, i)).ToLookup(x => (x.c.SeqId, x.c.Reverse));
    return f.Annotated.AsParallel().AsOrdered().Select(g =>
    {
        var best = at[(g.SeqId, g.Reverse)].Where(x => x.c.Start < g.End && x.c.End > g.Start)
            .Select(x => (x.i, Bases: Shared(x.c.Exons, g.Exons))).DefaultIfEmpty((i: -1, Bases: 0)).MaxBy(x => x.Bases);
        return 2 * best.Bases >= g.Bases ? best.i : -1;
    }).ToArray();
}

static string Text((int Start, int End)[] exons) => string.Join(";", exons.Select(e => $"{e.Start}-{e.End}"));
static int Shared((int Start, int End)[] a, (int Start, int End)[] b) => a.Sum(x => b.Sum(y => Math.Max(0, Math.Min(x.End, y.End) - Math.Max(x.Start, y.Start))));
static int BandOf(int length) => length < 100 ? 0 : length < 200 ? 1 : length < 300 ? 2 : length < 500 ? 3 : 4;
static string Format(double value) => value.ToString("0.#####", CultureInfo.InvariantCulture);

static string? ProteinOf(Fungus f, GeneStructure g)
{
    var protein = GeneStructures.Translate(GeneStructures.CodingSequence(g, f.Genome[g.SeqId]).ToUpperInvariant()).TrimEnd('*');
    return protein.Length < ZCurveGeneProfile.MinResidues || protein.Contains('*') ? null : protein;
}

internal sealed record Setting(double PerResidue, double StartCost, int Range, int Step = 1);

internal sealed record Cell(Setting Setting, int Top)
{
    public override string ToString() => $"cost {Setting.PerResidue:0.###}, start {Setting.StartCost:0.###}, range {Setting.Range}, top {Top}" + (Setting.Step > 1 ? $", shifts every {Setting.Step} aa" : "");
}

internal sealed record Fungus(string Name, Dictionary<string, string> Genome, GeneStructure[] Annotated, GeneStructure[] Calls);

// One gene set of one fungus: the stored rows a search reads, and the same windows as query-layout levels for the shifted score.
internal sealed class Layer
{
    public Layer(Fungus fungus, GeneStructure[] genes)
    {
        var numbers = fungus.Genome.Keys.Select((id, i) => (id, i)).ToDictionary(x => x.id, x => x.i);
        var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (g, i))
            .Where(x => x.g.Bases >= 3 * ZCurveGeneProfile.MinResidues)
            .Select(x => (numbers[x.g.SeqId], x.g.Start, x.g.End, x.g.Reverse, x.i,
                GeneStructures.CodingSequence(x.g, fungus.Genome[x.g.SeqId]).ToUpperInvariant())));
        Rows = Enumerable.Range(0, profile.Genes.Count).GroupBy(i => GeneProfiles.BucketOf(profile.Genes[i].Residues))
            .ToDictionary(b => b.Key, b => profile.Select(b).ToBinary());
        Stored = Enumerable.Range(0, profile.Genes.Count).ToDictionary(i => profile.Genes[i].Family, i => i);
        Levels = new sbyte[profile.Genes.Count][];
        Parallel.For(0, profile.Genes.Count, i => Levels[i] = ZCurveResidueProfile.QueryFromFeatures(profile.WindowsOf(i)));
    }

    public Dictionary<int, byte[]> Rows { get; }
    public Dictionary<int, int> Stored { get; }
    public sbyte[][] Levels { get; }
}

internal sealed record Asked(string Name, string Protein, int Truth, int Cells)
{
    public bool[] Today { get; } = new bool[2];
    public bool[] Compared { get; } = new bool[2];
    public bool[][] Shifted { get; } = [new bool[Cells], new bool[Cells]];
    public bool Mismatched { get; set; }
    public int Moved { get; set; }
    public int Widest { get; set; }
}
