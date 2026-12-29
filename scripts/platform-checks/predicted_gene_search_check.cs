#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using SequenceAnalyses;
using SequencePlatform.Core;

// Predicted gene search check (2026-12-29, card "are the decoder's genes good enough for protein search?").
//   dotnet run -c Release scripts/platform-checks/predicted_gene_search_check.cs <genes.tsv,...> <changes.tsv,...> [output.tsv]
// from the repo root, no database, no download. genes.tsv is what splice_join_check.cs --genome --again [--unseen] writes, changes.tsv what
// --relatives [--unseen] writes: the calls the relatives step changed.
// The proteins of one fungus search the genes of another by the residue profile, with the platform's buckets, candidate rule and scorer:
// against the annotated genes, the decoder's calls, and those calls after the relatives step. The right answer is the annotated gene closest
// to the query by direct alignment (shared/ProteinRelatives.cs), over 70% of both proteins and past the score 0.5% of shuffled queries
// pass; a query without one isn't asked. A call counts as that gene if it holds at least half of its coding bases.
// The queries come from Aspergillus and Pyricularia, which the relatives step's reference set doesn't hold, so no call was corrected towards one.
// Rules fixed before the run, on the two fungi searching each other:
//   Control. The annotated genes give the right gene first for >= 50% of the queries on both, or the test says nothing.
//   Result. Of the queries the annotated genes answer right, the calls after the relatives step answer >= 80% right too, on both. Under
//   that, a gene layer for unannotated fungi and the decoder line close.
var files = new Dictionary<string, string>
{
    ["Pyricularia oryzae"] = "GCF_000002495.2_MG8", ["Aspergillus fumigatus"] = "GCF_000002655.1_ASM265v1",
    ["Podospora pseudocomata"] = "GCF_035222375.1_CBS415.72m_1.0", ["Trichoderma semiorbis"] = "GCA_020045945.2_ASM2004594v2",
    ["Venturia effusa"] = "GCA_007735645.1_ASM773564v1",
};
string[] judged = ["Pyricularia oryzae", "Aspergillus fumigatus"], arms = ["annotated", "decoder", "decoder + relatives"];
string[] bandNames = ["50-99", "100-199", "200-299", "300-499", "500+"];

var watch = Stopwatch.StartNew();
var workers = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) };
var structures = args[0].Split(',').SelectMany(f => GeneStructures.Read(f)).ToLookup(g => g.Genome);
var changes = args[1].Split(',').SelectMany(f => File.ReadLines(f).Skip(1)).Select(l => l.Split('\t')).ToDictionary(f => (f[0], f[1], f[2] == "-", f[3]), f => f[4]);

var fungi = files.AsParallel().AsOrdered().Select(file =>
{
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", file.Value + "_genomic.fna.gz"));
    var annotated = structures[file.Key].Where(g => !g.Called).ToArray();
    var called = structures[file.Key].Where(g => g.Called).ToArray();
    int changed = 0;
    var corrected = called.Select(g =>
    {
        if (!changes.TryGetValue((g.Genome, g.SeqId, g.Reverse, Text(g.Exons)), out var to)) return g;
        changed++;
        return g with { Exons = [.. to.Split(';').Select(e => e.Split('-')).Select(e => (int.Parse(e[0]), int.Parse(e[1])))] };
    }).ToArray();
    return new Fungus(file.Key, genome, [annotated, called, corrected], changed);
}).ToArray().ToDictionary(f => f.Name);
foreach (var f in fungi.Values)
{
    var known = f.Arms[0].Select(g => (g.SeqId, g.Reverse, Text(g.Exons))).ToHashSet();
    double Exact(int arm) => 100.0 * f.Arms[arm].Count(g => known.Contains((g.SeqId, g.Reverse, Text(g.Exons)))) / f.Arms[0].Length;
    Console.WriteLine($"{f.Name,-24} {f.Arms[0].Length,6:N0} annotated, {f.Arms[1].Length,6:N0} called, {f.Changed,5:N0} of {changes.Keys.Count(k => k.Item1 == f.Name),5:N0} changes applied; exact {Exact(1):F1}% -> {Exact(2):F1}%");
}
Console.WriteLine($"read in {watch.Elapsed.TotalSeconds:F0} s");

var output = new List<string> { "target\tquery_genome\tquery\tlength_aa\ttruth\tannotated\tdecoder\trelatives\twhy_lost" };
var verdicts = new List<(double Control, double Kept)>();
foreach (var target in fungi.Values)
{
    var layers = target.Arms.Select(genes => LayerOf(target, genes)).ToArray();
    var complete = target.Arms[0].Select((g, i) => (Index: i, Protein: g.Partial ? null : ProteinOf(target, g))).Where(x => x.Protein is not null).ToArray();
    var library = new ProteinRelatives([.. complete.Select(x => (0, LowComplexity.Mask(ProteinRelatives.Encode(x.Protein!))))]);
    // The call standing for each annotated gene in each arm: the one sharing most of its coding bases, if at least half.
    var standsFor = target.Arms.Skip(1).Select(calls =>
    {
        var at = calls.Select((c, i) => (c, i)).ToLookup(x => (x.c.SeqId, x.c.Reverse));
        return target.Arms[0].AsParallel().AsOrdered().Select(g =>
        {
            var best = at[(g.SeqId, g.Reverse)].Where(x => x.c.Start < g.End && x.c.End > g.Start).Select(x => (x.i, Bases: Shared(x.c.Exons, g.Exons))).DefaultIfEmpty((i: -1, Bases: 0)).MaxBy(x => x.Bases);
            return 2 * best.Bases >= g.Bases ? best.i : -1;
        }).ToArray();
    }).ToArray();

    var asked = new List<Asked>();
    foreach (var name in judged.Where(j => j != target.Name))
    {
        var source = fungi[name];
        var queries = source.Arms[0].Where(g => !g.Partial).Select(g => (Gene: g, Protein: ProteinOf(source, g))).Where(x => x.Protein is { Length: >= ProteinSearch.MinLengthAa and <= ProteinSearch.MaxLengthAa }).ToArray();
        var random = new Random(20261229);
        var shuffled = queries.OrderBy(_ => random.Next()).Take(1000).Select(q => { var p = ProteinRelatives.Encode(q.Protein!); random.Shuffle(p); return LowComplexity.Mask(p); }).ToArray();
        int cut = shuffled.AsParallel().Select(p => ProteinRelatives.Scores(Near(library, p), p).DefaultIfEmpty(0).Max()).OrderDescending().ElementAt(5);
        var found = new Asked?[queries.Length];
        Parallel.ForEach(Partitioner.Create(0, queries.Length, 16), workers, range =>
        {
            for (int i = range.Item1; i < range.Item2; i++)
            {
                var p = LowComplexity.Mask(ProteinRelatives.Encode(queries[i].Protein!));
                var near = library.Find(p, -1);
                var scores = ProteinRelatives.Scores([.. near.Select(t => library.Proteins[t].Protein)], p);
                double self = ProteinRelatives.Self(p);
                foreach (var (t, score) in near.Zip(scores).Where(x => x.Second > cut).OrderByDescending(x => 2 * x.Second / (self + ProteinRelatives.Self(library.Proteins[x.First].Protein))))
                    if (ProteinRelatives.Covers(p, library.Proteins[t].Protein) is { A: >= 0.7, B: >= 0.7 })
                    {
                        found[i] = new Asked(name, queries[i].Gene.Name, queries[i].Protein!.Length, complete[t].Index, ProteinQuery.FromProtein(queries[i].Protein!, ProteinQuery.StandardCode, GeneLayer.Residue));
                        break;
                    }
            }
        });
        asked.AddRange(found.OfType<Asked>());
        Console.WriteLine($"\n==== {name} proteins search {target.Name}: {queries.Length:N0} proteins, {found.Count(x => x is not null):N0} with a relative there over the whole length (cut {cut}; {watch.Elapsed.TotalSeconds:F0} s)");

        var own = asked.Where(a => a.Source == name).ToArray();
        Parallel.ForEach(own, workers, a =>
        {
            for (int arm = 0; arm < arms.Length; arm++)
            {
                int right = arm == 0 ? a.Truth : standsFor[arm - 1][a.Truth];
                var (first, scored) = Search(layers[arm], a.Query, right);
                a.Right[arm] = right >= 0 && first == right;
                if (arm == 2 && a.Right[0] && !a.Right[2]) a.Why = right < 0 ? "no call holds half of the gene" : !scored ? "call outside the length band" : "another call scores higher";
            }
        });
        void Line(string label, Asked[] of)
        {
            if (of.Length == 0) return;
            double Rate(int arm) => of.Count(a => a.Right[arm]) / (double)of.Length;
            double Kept(int arm) => of.Count(a => a.Right[0] && a.Right[arm]) / (double)Math.Max(1, of.Count(a => a.Right[0]));
            Console.WriteLine($"   {label,-12} {of.Length,6:N0} queries; right gene first: annotated {Rate(0),6:P1}, decoder {Rate(1),6:P1}, + relatives {Rate(2),6:P1}; of what the annotated genes answer, decoder {Kept(1),6:P1}, + relatives {Kept(2),6:P1}");
            if (label == "all" && judged.Contains(target.Name)) verdicts.Add((Rate(0), Kept(2)));
        }
        Line("all", own);
        for (int b = 0; b < bandNames.Length; b++) Line(bandNames[b] + " aa", [.. own.Where(a => BandOf(a.Length) == b)]);
        int lost = own.Count(a => a.Why.Length > 0);
        Console.WriteLine($"   lost ({lost:N0}): " + string.Join(", ", own.Where(a => a.Why.Length > 0).GroupBy(a => a.Why).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count() / (double)lost:P0}")));
        output.AddRange(own.Select(a => string.Create(CultureInfo.InvariantCulture, $"{target.Name}\t{a.Source}\t{a.Name}\t{a.Length}\t{target.Arms[0][a.Truth].Name}\t{a.Right[0]}\t{a.Right[1]}\t{a.Right[2]}\t{a.Why}")));
    }
    if (target.Name == judged[^1])
    {
        bool control = verdicts.All(v => v.Control >= 0.5), pass = verdicts.All(v => v.Kept >= 0.8);
        Console.WriteLine($"\nControl {(control ? "PASSES" : "FAILS: the test says nothing")} ({string.Join(" / ", verdicts.Select(v => $"{v.Control:P1}"))}, rule 50% on both)");
        if (control) Console.WriteLine($"Result {(pass ? "PASSES" : "FAILS")} ({string.Join(" / ", verdicts.Select(v => $"{v.Kept:P1}"))} of what the annotated genes answer, rule 80% on both)");
        Console.WriteLine("The other three fungi, without a rule:");
    }
}
if (args.Length > 2) File.WriteAllLines(args[2], output);
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s");

static string Text((int Start, int End)[] exons) => string.Join(";", exons.Select(e => $"{e.Start}-{e.End}"));
static int BandOf(int length) => length < 100 ? 0 : length < 200 ? 1 : length < 300 ? 2 : length < 500 ? 3 : 4;
static int Shared((int Start, int End)[] a, (int Start, int End)[] b) => a.Sum(x => b.Sum(y => Math.Max(0, Math.Min(x.End, y.End) - Math.Max(x.Start, y.Start))));
static byte[][] Near(ProteinRelatives library, byte[] p) => [.. library.Find(p, -1).Select(t => library.Proteins[t].Protein)];

static string? ProteinOf(Fungus f, GeneStructure g)
{
    var protein = GeneStructures.Translate(GeneStructures.CodingSequence(g, f.Genome[g.SeqId]).ToUpperInvariant()).TrimEnd('*');
    return protein.Length < ZCurveGeneProfile.MinResidues || protein.Contains('*') ? null : protein;
}

// The stored rows of a fungus's genes, one a length bucket; a gene's place in the list travels as its family number.
static Dictionary<int, byte[]> LayerOf(Fungus f, GeneStructure[] genes)
{
    var numbers = f.Genome.Keys.Select((id, i) => (id, i)).ToDictionary(x => x.id, x => x.i);
    var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (g, i)).Where(x => x.g.Bases >= 3 * ZCurveGeneProfile.MinResidues)
        .Select(x => (numbers[x.g.SeqId], x.g.Start, x.g.End, x.g.Reverse, x.i, GeneStructures.CodingSequence(x.g, f.Genome[x.g.SeqId]).ToUpperInvariant())));
    return Enumerable.Range(0, profile.Genes.Count).GroupBy(i => GeneProfiles.BucketOf(profile.Genes[i].Residues)).ToDictionary(b => b.Key, b => profile.Select(b).ToBinary());
}

// The best-scoring gene, and whether the right one was compared at all.
static (int First, bool Scored) Search(Dictionary<int, byte[]> layer, ProteinQuery query, int right)
{
    var packed = ZCurveResidueProfile.QueryFromFeatures(query.Axes);
    var candidate = ProteinSearch.CandidateRule(query);
    int first = -1;
    double top = double.NegativeInfinity;
    bool scored = false;
    foreach (int bucket in GeneProfiles.BucketsFor(query.LengthAa, ProteinSearch.LengthBand))
    {
        if (!layer.TryGetValue(bucket, out var row)) continue;
        ZCurveResidueProfile.ScoreRow(row, packed, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)], candidate, (gene, score) =>
        {
            if (gene.Family == right) scored = true;
            if (score > top) (top, first) = (score, gene.Family);
        });
    }
    return (first, scored);
}

sealed record Fungus(string Name, Dictionary<string, string> Genome, GeneStructure[][] Arms, int Changed);

sealed record Asked(string Source, string Name, int Length, int Truth, ProteinQuery Query)
{
    public bool[] Right { get; } = new bool[3];
    public string Why { get; set; } = "";
}
