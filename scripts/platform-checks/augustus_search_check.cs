#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using SequenceAnalyses;
using SequencePlatform.Core;

// Are AUGUSTUS's genes, or the corrected decoder's, good enough for protein search? (2026-12-30)
//   dotnet run -c Release scripts/platform-checks/augustus_search_check.cs -- <gene tables> <old changes> <new changes> <AUGUSTUS out> <output.tsv>
// from the repo root, no database, about 6.5 min. It is predicted_gene_search_check.cs on its two judged fungi with more gene sets:
//   <gene tables>    data/genomes/eukaryotes/gene-search, holding unseen_again.genes.tsv (splice_join_check.cs --genome --again --unseen
//                    --as-built: every inner codon counted twice) and unseen_again_once.genes.tsv (the same without --as-built)
//   <old changes>    relatives_unseen.tsv, from splice_join_check.cs --relatives --unseen --as-built
//   <new changes>    the same without --as-built
//   <AUGUSTUS out>   the out folder augustus_check.cs scores
// The proteins of one fungus search the genes of the other by the residue profile, with the platform's buckets, candidate rule and scorer. The
// right answer is the annotated gene closest to the query by direct alignment (shared/ProteinRelatives.cs), over 70% of both proteins and past
// the score 0.5% of shuffled queries pass; a query without one isn't asked. A call counts as that gene if it holds at least half of its bases.
// Rules fixed before the run, on both fungi; "keeps" = of the queries the annotated genes answer right, the share a gene set answers right too:
//   Controls. The annotated genes give the right gene first for >= 50% of the queries, and the old set keeps the recorded 69.2 / 64.8%.
//   Result. The corrected decoder after the relatives step, and AUGUSTUS with the species' own settings, each keep >= 80%.
// RESULT (Pyricularia / Aspergillus searched): both controls pass. AUGUSTUS, own settings, 85.7 / 81.6%: PASSES. The corrected decoder 72.7 /
// 68.0%: FAILS. AUGUSTUS with neurospora_crassa's settings 85.3 / 66.0%, no rule: it needs settings from a close species. AUGUSTUS's own settings
// were trained on genes of these species, and both fungi had been used before, so none of this is a held-out result.
var files = new Dictionary<string, string>
{
    ["Pyricularia oryzae"] = "GCF_000002495.2_MG8", ["Aspergillus fumigatus"] = "GCF_000002655.1_ASM265v1",
};
string[] judged = ["Pyricularia oryzae", "Aspergillus fumigatus"], arms = ["annotated", "old + relatives", "once", "once + relatives", "AUGUSTUS own", "AUGUSTUS neurospora"];
// Judged by the 80% rule, fixed before the run: arms 3 and 4. Arm 1 is the control: it must give the recorded 69.2 / 64.8% or the run is void.
int[] ruled = [3, 4];
string[] bandNames = ["50-99", "100-199", "200-299", "300-499", "500+"];

var watch = Stopwatch.StartNew();
var workers = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) };
ILookup<string, GeneStructure> TableOf(string name) => GeneStructures.Read(Path.Combine(args[0], name)).ToLookup(g => g.Genome);
var old = TableOf("unseen_again.genes.tsv"); var once = TableOf("unseen_again_once.genes.tsv");
Dictionary<(string, string, bool, string), string> ChangesOf(string path) => File.ReadLines(path).Skip(1).Select(l => l.Split('\t')).ToDictionary(f => (f[0], f[1], f[2] == "-", f[3]), f => f[4]);
var oldChanges = ChangesOf(args[1]); var onceChanges = ChangesOf(args[2]);
GeneStructure[] Corrected(GeneStructure[] called, Dictionary<(string, string, bool, string), string> changes)
{
    int changed = 0;
    GeneStructure[] result = [.. called.Select(g =>
    {
        if (!changes.TryGetValue((g.Genome, g.SeqId, g.Reverse, Text(g.Exons)), out var to)) return g;
        changed++;
        return g with { Exons = [.. to.Split(';').Select(e => e.Split('-')).Select(e => (int.Parse(e[0]), int.Parse(e[1])))] };
    })];
    int expected = changes.Keys.Count(k => k.Item1 == called[0].Genome);
    Console.WriteLine($"{called[0].Genome}: {changed:N0} of {expected:N0} changes applied{(changed == expected ? "" : "  <-- VOID")}");
    return result;
}
GeneStructure[] Augustus(string name, string arm) => [.. Directory.GetFiles(Path.Combine(args[3], arm, name.Split(' ')[1]), "*.gff").Order(StringComparer.Ordinal).SelectMany(path =>
    File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).Where(f => f.Length >= 9 && f[2] == "CDS").GroupBy(f => f[8]).Select(x =>
        new GeneStructure(name, true, x.First()[0], x.First()[6] == "-", [.. x.Select(f => (int.Parse(f[3]) - 1, int.Parse(f[4]))).Order()], "", "", false, "", x.Key)))];
var fungi = files.AsParallel().AsOrdered().Select(file =>
{
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", file.Value + "_genomic.fna.gz"));
    GeneStructure[] Called(ILookup<string, GeneStructure> table) => [.. table[file.Key].Where(g => g.Called)];
    return new Fungus(file.Key, genome, [[.. old[file.Key].Where(g => !g.Called)], Corrected(Called(old), oldChanges), Called(once), Corrected(Called(once), onceChanges),
        Augustus(file.Key, "own"), Augustus(file.Key, "transfer")], 0);
}).ToArray().ToDictionary(f => f.Name);
foreach (var f in fungi.Values)
{
    var known = f.Arms[0].Select(g => (g.SeqId, g.Reverse, Text(g.Exons))).ToHashSet();
    double Exact(int arm) => 100.0 * f.Arms[arm].Count(g => known.Contains((g.SeqId, g.Reverse, Text(g.Exons)))) / f.Arms[0].Length;
    Console.WriteLine($"{f.Name}: {f.Arms[0].Length:N0} annotated; " + string.Join(", ", Enumerable.Range(1, arms.Length - 1).Select(a => $"{arms[a]} {f.Arms[a].Length:N0} calls, exact {Exact(a):F1}%")));
}
Console.WriteLine($"read in {watch.Elapsed.TotalSeconds:F0} s");

var output = new List<string> { "target\tquery_genome\tquery\tlength_aa\ttruth\t" + string.Join("\t", arms) + "\t" + string.Join("\t", arms.Select(a => "why " + a)) };
var verdicts = new List<(double Control, double[] Kept)>();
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
                if (arm > 0 && a.Right[0] && !a.Right[arm]) a.Why[arm] = right < 0 ? "no call holds half of the gene" : !scored ? "call outside the length band" : "another call scores higher";
            }
        });
        void Line(string label, Asked[] of)
        {
            if (of.Length == 0) return;
            double Rate(int arm) => of.Count(a => a.Right[arm]) / (double)of.Length;
            double Kept(int arm) => of.Count(a => a.Right[0] && a.Right[arm]) / (double)Math.Max(1, of.Count(a => a.Right[0]));
            Console.WriteLine($"   {label,-10} {of.Length,6:N0} queries; annotated right first {Rate(0),6:P1}; " + string.Join("; ", Enumerable.Range(1, arms.Length - 1).Select(a => $"{arms[a]} {Rate(a):P1} (keeps {Kept(a):P1})")));
            if (label == "all" && judged.Contains(target.Name)) verdicts.Add((Rate(0), [.. Enumerable.Range(0, arms.Length).Select(Kept)]));
        }
        Line("all", own);
        for (int b = 0; b < bandNames.Length; b++) Line(bandNames[b] + " aa", [.. own.Where(a => BandOf(a.Length) == b)]);
        for (int arm = 1; arm < arms.Length; arm++)
        {
            var lost = own.Where(a => a.Why[arm] is not null).ToArray();
            Console.WriteLine($"   lost by {arms[arm]} ({lost.Length:N0}): " + string.Join(", ", lost.GroupBy(a => a.Why[arm]).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count() / (double)lost.Length:P0}")));
        }
        output.AddRange(own.Select(a => $"{target.Name}\t{a.Source}\t{a.Name}\t{a.Length}\t{target.Arms[0][a.Truth].Name}\t{string.Join('\t', a.Right)}\t{string.Join('\t', a.Why)}"));
    }
    if (target.Name == judged[^1])
    {
        bool control = verdicts.All(v => v.Control >= 0.5), same = verdicts.Select(v => Math.Round(1000 * v.Kept[1])).SequenceEqual([692, 648]);
        Console.WriteLine($"\nControls: annotated {string.Join(" / ", verdicts.Select(v => $"{v.Control:P1}"))} (rule 50% on both) {(control ? "pass" : "FAIL")}; old set {string.Join(" / ", verdicts.Select(v => $"{v.Kept[1]:P1}"))} (recorded 69.2 / 64.8%) {(same ? "pass" : "FAIL: VOID")}");
        foreach (int arm in Enumerable.Range(2, arms.Length - 2))
            Console.WriteLine($"{arms[arm]}: keeps {string.Join(" / ", verdicts.Select(v => $"{v.Kept[arm]:P1}"))}{(ruled.Contains(arm) ? $", rule 80% on both => {(verdicts.All(v => v.Kept[arm] >= 0.8) ? "PASSES" : "FAILS")}" : ", no rule")}");
    }
}
File.WriteAllLines(args[4], output);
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
    public bool[] Right { get; } = new bool[6];
    public string?[] Why { get; } = new string?[6];
}
