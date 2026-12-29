#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;

// Short gene homology check (2026-12-29), the cheap check behind the card on finding the short genes the fungal decoder misses by comparing
// them with known fungal proteins. No rule; it sizes the card.
//   dotnet run -c Release scripts/platform-checks/short_gene_homology_check.cs <genes.tsv> [output.tsv]
// from the repo root, no database, no download; genes.tsv is what splice_join_check.cs --genome --again writes.
// Each protein is aligned (Smith-Waterman, BLOSUM62, gap 11 + 1 a residue) with the annotated proteins of the fungi on disk, its own genus
// left out: the 10 that share most 4-mers with it near one diagonal. Stretches made of few kinds of residue are masked first (12-residue
// windows under 2.2 bits), or proteins of repeats score high even shuffled. Asked of the genes still missed, of exact genes of the same lengths
// (what a real short gene shows), of chance ORFs (what a search of the DNA would bring in by mistake) and of shuffled proteins, which set
// the cut: the score 0.5% of them pass, per length band. Here the gene's exons are given; a real search would have to find them, so these are ceilings.
//
// --readings (2026-12-29, step 1 of the card "relatives' proteins as evidence"): for the genes called with the wrong structure, does a relative
// prefer the annotated reading to ours? Each gene and the call sharing most of its coding bases are aligned with the relatives either one
// finds. A reading's score with a relative is 2 x alignment / (its own + the relative's alignment with itself), so residues left over on
// either side cost; the relative where the better of the two scores highest decides. Counted: genes where that relative passes the shuffled
// cut and covers 70% of both proteins for either reading; decided when the two scores differ by 0.01 or more. Rule fixed before the run:
// go on to step 2 only if the annotated reading wins >= 70% of the decided pairs and those are >= 30% of the wrongly called genes, in all
// three genomes.
const int chanceSample = 4000, shuffles = 1200;
string[] bandNames = ["50-99", "100-149", "150-299", "300+"];
var watch = Stopwatch.StartNew();
string At(string set, string file) => Path.Combine("data", "genomes", set, file);
var references = new (string Genus, string Path)[]
{
    ("Podospora", At("eukaryotes", "GCF_035222375.1_CBS415.72m_1.0_cds_from_genomic.fna.gz")), ("Trichoderma", At("eukaryotes", "GCA_020045945.2_ASM2004594v2_cds_from_genomic.fna.gz")),
    ("Venturia", At("eukaryotes", "GCA_007735645.1_ASM773564v1_cds_from_genomic.fna.gz")), ("Histoplasma", At("confirm64", "60_GCA_051312685.1.cds.fna.gz")),
    ("Pneumocystis", At("confirm64", "61_GCA_017301755.1.cds.fna.gz")), ("Rhodotorula", At("confirm64b", "60_GCA_051805495.1.cds.fna.gz")), ("Somion", At("confirm64b", "61_GCA_964035595.1.cds.fna.gz")),
    ("Insectozyma", At("confirm64c", "60_GCA_987538045.1.cds.fna.gz")), ("Malassezia", At("confirm64c", "61_GCF_029542925.1.cds.fna.gz")),
};
var proteins = references.AsParallel().AsOrdered().SelectMany((r, genus) => ReadProteins(r.Path).Select(p => (Genus: genus, Protein: p))).ToArray();
var library = new ProteinRelatives(proteins);
Console.WriteLine($"{proteins.Length:N0} proteins of {references.Length} fungi, {library.Places:N0} 4-mers ({watch.Elapsed.TotalSeconds:F0} s)");

bool readings = args.Contains("--readings");
var structures = GeneStructures.Read(args[0]);
var files = new (string Label, string Prefix)[]
{
    ("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0"), ("Trichoderma semiorbis", "GCA_020045945.2_ASM2004594v2"), ("Venturia effusa", "GCA_007735645.1_ASM773564v1"),
};
var lines = new List<string> { "genome\tgroup\tlength_aa\tscore\tidentity\tquery_cover\ttarget_cover\tpass\tseq\tstart\tend\treason\tproduct" };
foreach (var (label, prefix) in files)
{
    var random = new Random(20261229);
    var genome = GeneStructures.ReadGenome(At("eukaryotes", prefix + "_genomic.fna.gz"));
    var own = structures.Where(g => g.Genome == label).ToList();
    int genus = Array.FindIndex(references, r => label.StartsWith(r.Genus));
    if (readings) { CompareReadings(label, genome, own, genus); continue; }
    var queries = new List<Query>();
    foreach (var g in own.Where(g => !g.Called && !g.Partial && g.Group is "missed" or "exact" && !g.Called && !g.Partial && g.Bases >= 153))
        queries.Add(new Query(g.Group!, ProteinRelatives.Encode(GeneStructures.Translate(GeneStructures.CodingSequence(g, genome[g.SeqId])).TrimEnd('*')), g));
    // As many exact genes a band as there are misses there, at least 300.
    queries = [.. queries.Where(q => q.Group == "missed"), .. queries.Where(q => q.Group == "exact").OrderBy(_ => random.Next()).GroupBy(q => BandOf(q.Protein.Length)).SelectMany(b => b.Take(Math.Max(300, queries.Count(q => q.Group == "missed" && BandOf(q.Protein.Length) == b.Key))))];
    long clear = 0;
    var chance = GeneStructures.ChanceOrfs(genome, own, ref clear);
    queries.AddRange(chance.OrderBy(_ => random.Next()).Take(chanceSample).Select(o =>
    {
        var cds = genome[o.SeqId][o.Start..o.End];
        return new Query("chance", ProteinRelatives.Encode(GeneStructures.Translate(o.Reverse ? GeneStructures.ReverseComplement(cds) : cds).TrimEnd('*')), new GeneStructure(label, false, o.SeqId, o.Reverse, [(o.Start, o.End)], "", "", false, "", ""));
    }));
    for (int band = 0; band < bandNames.Length; band++)
    {
        var real = queries.Where(q => q.Group is "missed" or "exact" && BandOf(q.Protein.Length) == band).ToList();
        for (int i = 0; i < shuffles && real.Count > 0; i++) { var p = real[i % real.Count].Raw.ToArray(); random.Shuffle(p); queries.Add(new Query("shuffled", p, real[i % real.Count].Gene)); }
    }
    Parallel.ForEach(Partitioner(queries), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) }, q => q.Best = Search(q.Protein, genus));
    var cuts = Enumerable.Range(0, bandNames.Length).Select(b => { var s = queries.Where(q => q.Group == "shuffled" && BandOf(q.Protein.Length) == b).Select(q => q.Best.Score).OrderDescending().ToArray(); return s.Length == 0 ? int.MaxValue : s[(int)(0.005 * s.Length)]; }).ToArray();
    bool Hit(Query q) => q.Best.Score > cuts[BandOf(q.Protein.Length)];
    bool Whole(Query q) => Hit(q) && q.Best.QueryCover >= 0.7 && q.Best.TargetCover >= 0.7;
    int annotated = own.Count(g => !g.Called);
    Console.WriteLine($"\n==== {label}: {annotated:N0} genes; cuts {string.Join(" / ", cuts)} ({watch.Elapsed.TotalSeconds:F0} s)");
    Console.WriteLine($"   {"length",-9} {"missed",7} {"hit",7} {"whole length",13} {"identity",9} | {"exact hit",9} {"whole",7} | {"chance ORFs hit",16} {"whole",7} {"in the genome, hit / whole",28}");
    for (int b = 0; b <= bandNames.Length; b++)
    {
        List<Query> Of(string group) => queries.Where(q => q.Group == group && (b == bandNames.Length || BandOf(q.Protein.Length) == b)).ToList();
        List<Query> missed = Of("missed"), exact = Of("exact"), random0 = Of("chance");
        double Share(List<Query> of, Func<Query, bool> f) => of.Count == 0 ? double.NaN : of.Count(f) / (double)of.Count;
        double scale = chance.Count / (double)Math.Min(chance.Count, chanceSample);
        var identities = missed.Where(Hit).Select(q => q.Best.Identity).Order().ToArray();
        Console.WriteLine($"   {(b == bandNames.Length ? "all" : bandNames[b]),-9} {missed.Count,7:N0} {missed.Count(Hit),7:N0} {missed.Count(Whole),13:N0} {(identities.Length == 0 ? double.NaN : identities[identities.Length / 2]),9:P0} | {Share(exact, Hit),9:P1} {Share(exact, Whole),7:P1} | " +
            $"{Share(random0, Hit),16:P2} {Share(random0, Whole),7:P2} {random0.Count(Hit) * scale,16:N0} / {random0.Count(Whole) * scale,6:N0}");
    }
    foreach (var (name, of) in new (string, Func<Query, bool>)[] { ("scores under zero", q => q.Gene.Reason.StartsWith("scores under")), ("outscored or lost to the other strand", q => q.Gene.Reason.StartsWith("outscored") || q.Gene.Reason.StartsWith("called")), ("can't be formed", q => !q.Gene.Reason.StartsWith("scores under") && !q.Gene.Reason.StartsWith("outscored") && !q.Gene.Reason.StartsWith("called")) })
    {
        var g = queries.Where(q => q.Group == "missed" && of(q)).ToList();
        Console.WriteLine($"   why missed: {name,-38} {g.Count,5:N0}, hit {g.Count(Hit),4:N0}, over the whole length {g.Count(Whole),4:N0}; under 150 aa {g.Count(q => Whole(q) && q.Protein.Length < 150),4:N0}");
    }
    lines.AddRange(queries.Where(q => q.Group != "shuffled").Select(q => string.Create(CultureInfo.InvariantCulture, $"{label}\t{q.Group}\t{q.Protein.Length}\t{q.Best.Score}\t{q.Best.Identity:F2}\t{q.Best.QueryCover:F2}\t{q.Best.TargetCover:F2}\t{Hit(q)}\t{q.Gene.SeqId}\t{q.Gene.Start}\t{q.Gene.End}\t{q.Gene.Reason}\t{q.Gene.Product}")));
}
if (args.Length > 1 && !readings) File.WriteAllLines(args[1], lines);
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s.");

static int BandOf(int length) => length < 100 ? 0 : length < 150 ? 1 : length < 300 ? 2 : 3;
static System.Collections.Concurrent.OrderablePartitioner<Query> Partitioner(List<Query> of) => System.Collections.Concurrent.Partitioner.Create(of, true);
static List<byte[]> ReadProteins(string path)
{
    var found = new List<byte[]>();
    var cds = new System.Text.StringBuilder();
    void Add()
    {
        if (cds.Length < 150) return;
        var p = GeneStructures.Translate(cds.ToString()).TrimEnd('*');
        if (!p.Contains('*')) found.Add(LowComplexity.Mask(ProteinRelatives.Encode(p)));
    }
    using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress), bufferSize: 1 << 20);
    while (reader.ReadLine() is { } line)
        if (line.Length > 0 && line[0] == '>') { Add(); cds.Clear(); } else cds.Append(line);
    Add();
    return found;
}

void CompareReadings(string label, Dictionary<string, string> genome, List<GeneStructure> own, int genus)
{
    byte[] ProteinOf(GeneStructure g) => LowComplexity.Mask(ProteinRelatives.Encode(GeneStructures.Translate(GeneStructures.CodingSequence(g, genome[g.SeqId])).TrimEnd('*')));
    static int SharedBases(GeneStructure a, GeneStructure b) => a.Exons.Sum(x => b.Exons.Sum(y => Math.Max(0, Math.Min(x.End, y.End) - Math.Max(x.Start, y.Start))));
    var calls = own.Where(g => g.Called).ToLookup(g => (g.SeqId, g.Reverse));
    var wrong = own.Where(g => !g.Called && !g.Partial && g.Group is null).ToList();
    // The cut at whole-protein lengths, from shuffled annotated readings.
    var random = new Random(20261229);
    var shuffled = wrong.OrderBy(_ => random.Next()).Take(1000).Select(g => { var p = ProteinRelatives.Encode(GeneStructures.Translate(GeneStructures.CodingSequence(g, genome[g.SeqId])).TrimEnd('*')); random.Shuffle(p); return LowComplexity.Mask(p); }).ToArray();
    int cut = shuffled.AsParallel().Select(p => library.Find(p, genus).Select(t => ProteinRelatives.Score(p, proteins[t].Protein)).DefaultIfEmpty(0).Max()).OrderDescending().ElementAt(5);
    var results = new (GeneStructure Gene, bool Relative, double Annotated, double Ours, int Lengths)[wrong.Count];
    Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, wrong.Count, 16), new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) }, range =>
    {
        for (int i = range.Item1; i < range.Item2; i++)
        {
            var g = wrong[i];
            var call = calls[(g.SeqId, g.Reverse)].Where(c => c.Start < g.End && c.End > g.Start).MaxBy(c => SharedBases(c, g))!;
            byte[] a = ProteinOf(g), b = ProteinOf(call);
            double selfA = ProteinRelatives.Self(a), selfB = ProteinRelatives.Self(b), top = 0, bestA = 0, bestB = 0;
            int target = -1, scoreA = 0, scoreB = 0;
            foreach (int t in library.Find(a, genus).Union(library.Find(b, genus)))
            {
                var p = proteins[t].Protein;
                int sa = ProteinRelatives.Score(a, p), sb = ProteinRelatives.Score(b, p);
                double self = ProteinRelatives.Self(p), na = 2 * sa / (selfA + self), nb = 2 * sb / (selfB + self);
                if (Math.Max(na, nb) > top) (top, target, bestA, bestB, scoreA, scoreB) = (Math.Max(na, nb), t, na, nb, sa, sb);
            }
            bool relative = target >= 0 && Math.Max(scoreA, scoreB) > cut
                && new[] { a, b }.Select(x => ProteinRelatives.Align(x, proteins[target].Protein)).Any(h => h.QueryCover >= 0.7 && h.TargetCover >= 0.7);
            results[i] = (g, relative, bestA, bestB, a.Length.CompareTo(b.Length));
        }
    });
    Console.WriteLine($"\n==== {label}: {wrong.Count:N0} genes called with the wrong structure; cut {cut} ({watch.Elapsed.TotalSeconds:F0} s)");
    Console.WriteLine($"   {"",-34} {"genes",6} {"relative",9} {"decided",8} {"of genes",9} {"annotated reading wins",23}");
    void Line(string name, Func<(GeneStructure Gene, bool Relative, double Annotated, double Ours, int Lengths), bool> of)
    {
        var g = results.Where(of).ToList();
        var decided = g.Where(r => r.Relative && Math.Abs(r.Annotated - r.Ours) >= 0.01).ToList();
        if (g.Count > 0) Console.WriteLine($"   {name,-34} {g.Count,6:N0} {g.Count(r => r.Relative),9:N0} {decided.Count,8:N0} {decided.Count / (double)g.Count,9:P1} {decided.Count(r => r.Annotated > r.Ours) / (double)Math.Max(1, decided.Count),23:P1}");
    }
    Line("all", _ => true);
    foreach (var c in results.GroupBy(r => r.Gene.Class).OrderByDescending(c => c.Count())) Line(c.Key, r => r.Gene.Class == c.Key);
    Line("annotated reading longer", r => r.Lengths > 0);
    Line("annotated reading shorter", r => r.Lengths < 0);
    Line("named", r => r.Gene.IsNamed);
    Line("no known function", r => !r.Gene.IsNamed);
    var all = results.Where(r => r.Relative && Math.Abs(r.Annotated - r.Ours) >= 0.01).ToList();
    double wins = all.Count(r => r.Annotated > r.Ours) / (double)all.Count, share = all.Count / (double)wrong.Count;
    Console.WriteLine($"   Step 1: {(wins >= 0.7 && share >= 0.3 ? "PASS" : "FAIL")} (wins {wins:P1}, rule 70%; decided {share:P1} of the genes, rule 30%)");
}

Hit Search(byte[] query, int ownGenus)
{
    int best = 0, target = -1;
    foreach (int protein in library.Find(query, ownGenus))
        if (ProteinRelatives.Score(query, proteins[protein].Protein) is var score && score > best) (best, target) = (score, protein);
    if (target < 0) return new Hit(0, 0, 0, 0);
    var hit = ProteinRelatives.Align(query, proteins[target].Protein);
    return hit.Score == best ? hit : throw new InvalidOperationException("The two alignments disagree.");
}

sealed record Query(string Group, byte[] Raw, GeneStructure Gene)
{
    public byte[] Protein { get; } = LowComplexity.Mask(Raw);
    public Hit Best { get; set; } = new(0, 0, 0, 0);
}
