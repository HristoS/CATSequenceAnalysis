#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Fungal gene evidence check (2026-12-29, card "does protein search recognise what the fungal decoder misses?", steps 0 and 1).
//   dotnet run -c Release scripts/platform-checks/fungal_gene_evidence_check.cs <genes.tsv> [output.csv]
// from the repo root with SEQUENCE_PLATFORM_DB set; genes.tsv is what splice_join_check.cs --genome writes beside its CSV.
// Queries, per genome: genes the decoder gets exactly right (up to 500 a length band), genes it misses, and its calls on no annotated
// gene, each as a protein scored on the residue layer against the annotated fungi with the query's own genus left out; the best score
// counts. No E-value: the protein null is built from genes with a family, and no eukaryote gene has one. The cut comes from decoys made of
// the exact genes instead: the protein with its residues shuffled, and the longest stop-free stretch read on the opposite strand.
// Rules fixed before the run:
//   Step 0, control. Per genome and length band, the cut is the score 5% of the decoys (both kinds pooled) pass. Go on only if at least 50%
//   of the exact genes pass, bands weighted as in all of the genome's exact genes, in all three genomes.
//   Step 1. The missed genes' and the extra calls' pass share against exact genes reweighted to the same length bands. The annotation is a
//   material part of the error if the missed pass at under half the matched rate, or the extra calls at over half of it.
const int perBand = 500;
const double decoyShare = 0.05;
string[] bandNames = ["50-99", "100-199", "200-299", "300-499", "500+"];
string[] decoyKinds = ["shuffled", "opposite"];
var files = new Dictionary<string, string>
{
    ["Podospora pseudocomata"] = "GCF_035222375.1_CBS415.72m_1.0", ["Trichoderma semiorbis"] = "GCA_020045945.2_ASM2004594v2",
    ["Venturia effusa"] = "GCA_007735645.1_ASM773564v1",
};

var watch = Stopwatch.StartNew();
var structures = GeneStructures.Read(args[0]);
var queries = new List<Query>();
var exactBands = new Dictionary<string, int[]>();
int unreadable = 0;
foreach (var (label, prefix) in files)
{
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", prefix + "_genomic.fna.gz"));
    var random = new Random(20261229);
    exactBands[label] = new int[bandNames.Length];
    var taken = new int[bandNames.Length];
    foreach (var gene in structures.Where(g => g.Genome == label && g.Group is not null).OrderBy(_ => random.Next()))
    {
        var cds = GeneStructures.CodingSequence(gene, genome[gene.SeqId]);
        // A partial gene may start inside a codon: its frame is the one without a stop inside.
        var protein = Enumerable.Range(0, gene.Partial ? 3 : 1).Select(o => GeneStructures.Translate(cds, o).TrimEnd('*')).FirstOrDefault(p => !p.Contains('*'));
        if (protein is null) { unreadable++; continue; }
        if (protein.Length < ZCurveGeneProfile.MinResidues) continue;
        int band = BandOf(protein.Length);
        double masked = cds.Count(char.IsLower) / (double)cds.Length;
        if (gene.Group == "exact")
        {
            exactBands[label][band]++;
            if (taken[band]++ >= perBand) continue;
            var letters = protein.ToCharArray();
            random.Shuffle(letters);
            Add("shuffled", new string(letters), gene, masked);
            var opposite = GeneStructures.ReverseComplement(cds);
            var stretch = Enumerable.Range(0, 3).SelectMany(o => GeneStructures.Translate(opposite, o).Split('*')).MaxBy(s => s.Length)!;
            if (stretch.Length >= ZCurveGeneProfile.MinResidues) Add("opposite", stretch, gene, masked);
        }
        Add(gene.Group!, protein, gene, masked);
    }

    void Add(string group, string protein, GeneStructure gene, double masked)
    {
        var query = ProteinQuery.FromProtein(protein, ProteinQuery.StandardCode, GeneLayer.Residue);
        queries.Add(new Query(label, group, BandOf(protein.Length), protein.Length, gene, masked, ZCurveResidueProfile.QueryFromFeatures(query.Axes),
            ProteinSearch.CandidateRule(query), GeneProfiles.BucketsFor(protein.Length, ProteinSearch.LengthBand)));
    }
}
Console.WriteLine($"{queries.Count:N0} queries, {unreadable} genes with a stop inside left out ({watch.Elapsed.TotalSeconds:F0} s).");

await using var dataSource = NpgsqlDataSource.Create(Environment.GetEnvironmentVariable("SEQUENCE_PLATFORM_DB")!);
var genera = new Dictionary<long, string>();
await using (var command = dataSource.CreateCommand(
    "select r.id, coalesce(t.tax_genus, r.tax_genus, split_part(coalesce(t.tax_species, r.tax_species, r.name), ' ', 1)) from sequence_record r " +
    "left join taxon t on t.taxid = r.ncbi_taxid where coalesce(t.tax_kingdom, r.tax_kingdom) = 'Fungi' " +
    "and exists (select 1 from gene_profile_residue g where g.sequence_id = r.id)"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync()) genera[reader.GetInt64(0)] = reader.GetString(1);
Console.WriteLine($"{genera.Count} annotated fungi of {genera.Values.Distinct().Count()} genera; left out as the query's own: " +
    string.Join(", ", files.Keys.Select(f => $"{genera.Values.Count(g => g == GenusOf(f))} {GenusOf(f)}")));
if (files.Keys.Any(f => !genera.ContainsValue(GenusOf(f)))) throw new InvalidOperationException("A query's own genus isn't in the catalogue by that name.");

var byBucket = queries.Select((q, i) => (q, i)).SelectMany(x => x.q.Buckets.Select(b => (b, x.i))).ToLookup(x => x.b, x => x.i);
var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
var workers = Enumerable.Range(0, Math.Max(1, Environment.ProcessorCount - 1)).Select(_ => Task.Run(() =>
{
    var best = Enumerable.Repeat(double.NegativeInfinity, queries.Count).ToArray();
    var genes = Array.Empty<ZCurveGeneProfile.Gene>();
    int q = 0;
    Action<ZCurveGeneProfile.Gene, double> keep = (_, score) => { if (score > best[q]) best[q] = score; };
    foreach (var (id, bucket, payload) in rows.GetConsumingEnumerable())
    {
        int count = ZCurveGeneProfile.GeneCountOf(payload);
        if (genes.Length < count) genes = new ZCurveGeneProfile.Gene[count];
        foreach (int i in byBucket[bucket])
        {
            var query = queries[i];
            if (GenusOf(query.Genome) == genera[id]) continue;
            q = i;
            ZCurveResidueProfile.ScoreRow(payload, query.Packed, genes, query.Candidate, keep);
        }
    }
    return best;
})).ToArray();
await using (var command = dataSource.CreateCommand("select sequence_id, bucket, payload from gene_profile_residue where sequence_id = any($1) and window_count > 0"))
{
    command.CommandTimeout = 0;
    command.Parameters.AddWithValue(genera.Keys.ToArray());
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync()) rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)));
}
rows.CompleteAdding();
var perWorker = await Task.WhenAll(workers);
for (int i = 0; i < queries.Count; i++) queries[i].Best = perWorker.Max(b => b[i]);
Console.WriteLine($"scored in {watch.Elapsed.TotalSeconds:F0} s; {queries.Count(q => double.IsNegativeInfinity(q.Best))} queries had no candidate.");

bool controlPassed = true, material = false;
foreach (var label in files.Keys)
{
    var own = queries.Where(q => q.Genome == label).ToList();
    double[] CutsOf(params string[] kinds) => Enumerable.Range(0, bandNames.Length).Select(b =>
    {
        var scores = own.Where(q => q.Band == b && kinds.Contains(q.Group)).Select(q => q.Best).OrderDescending().ToArray();
        return scores.Length < 40 ? double.NaN : scores[(int)(decoyShare * scores.Length)];
    }).ToArray();
    var cuts = CutsOf(decoyKinds);
    foreach (var q in own) q.Pass = q.Best > cuts[q.Band];

    // The share a group would pass at if its genes were exact ones of the same lengths.
    double Matched(Func<Query, bool> exact, double[] weights, double[] by)
    {
        double sum = 0, total = 0;
        for (int b = 0; b < bandNames.Length; b++)
        {
            var e = own.Where(q => q.Group == "exact" && q.Band == b && exact(q)).ToList();
            if (weights[b] == 0 || e.Count == 0) continue;
            sum += weights[b] * e.Count(q => q.Best > by[b]) / e.Count;
            total += weights[b];
        }
        return sum / total;
    }
    double[] Mix(IEnumerable<Query> group) => Enumerable.Range(0, bandNames.Length).Select(b => (double)group.Count(q => q.Band == b)).ToArray();
    static double Rate(IReadOnlyCollection<Query> g) => g.Count == 0 ? double.NaN : g.Count(q => q.Pass) / (double)g.Count;

    var mix = exactBands[label].Select(n => (double)n).ToArray();
    double control = Matched(_ => true, mix, cuts);
    controlPassed &= control >= 0.5;
    Console.WriteLine($"\n==== {label}");
    Console.WriteLine($"Step 0: exact genes past the cut {control:P1} (rule 50%): {(control >= 0.5 ? "PASS" : "FAIL")}; cut from shuffled proteins alone {Matched(_ => true, mix, CutsOf("shuffled")):P1}, " +
        $"from the opposite strand alone {Matched(_ => true, mix, CutsOf("opposite")):P1}; named {Matched(q => q.Gene.IsNamed, mix, cuts):P1}, no function {Matched(q => !q.Gene.IsNamed, mix, cuts):P1}");
    Console.WriteLine($"   {"length",-9} {"cut",7}  {"exact",14}  {"shuffled",14}  {"opposite",14}  {"missed",14}  {"extra",14}");
    for (int b = 0; b < bandNames.Length; b++)
        Console.WriteLine($"   {bandNames[b],-9} {cuts[b],7:F2}  " + string.Join("  ", new[] { "exact", "shuffled", "opposite", "missed", "extra" }.Select(g =>
        {
            var of = own.Where(q => q.Group == g && q.Band == b).ToList();
            return $"{Rate(of),7:P1} {"(" + of.Count + ")",6}";
        })));

    Console.WriteLine($"Step 1 ({"group",-28}  {"genes",6}  {"past",6}  {"matched exact",13}  ratio [95%])");
    void Line(string name, Func<Query, bool> of, bool rule = false)
    {
        var group = own.Where(of).ToList();
        if (group.Count < 20) { Console.WriteLine($"   {name,-34}  {group.Count,6}  too few"); return; }
        double rate = Rate(group), matched = Matched(_ => true, Mix(group), cuts), error = 1.96 * Math.Sqrt(rate * (1 - rate) / group.Count);
        string verdict = "";
        if (rule)
        {
            bool hit = group[0].Group == "missed" ? rate < matched / 2 : rate > matched / 2;
            material |= hit;
            verdict = hit ? "  <- past the rule" : "";
        }
        Console.WriteLine($"   {name,-34}  {group.Count,6:N0}  {rate,6:P1}  {matched,13:P1}  {rate / matched:F2} [{(rate - error) / matched:F2}-{(rate + error) / matched:F2}]{verdict}");
    }
    Line("missed", q => q.Group == "missed", rule: true);
    Line("missed, named", q => q.Group == "missed" && q.Gene.IsNamed);
    Line("missed, no function", q => q.Group == "missed" && !q.Gene.IsNamed);
    Line("missed, scores under zero", q => q.Group == "missed" && q.Gene.Reason.StartsWith("scores under zero"));
    Line("missed, other strand called", q => q.Group == "missed" && q.Gene.Class.Contains("other strand"));
    Line("extra", q => q.Group == "extra", rule: true);
    Line("extra, opposite a gene", q => q.Group == "extra" && q.Gene.Reason.Length > 0);
    Line("extra, clear of genes", q => q.Group == "extra" && q.Gene.Reason.Length == 0);
    Line("extra, mostly masked repeat", q => q.Group == "extra" && q.Masked > 0.5);
    Line("extra, clear and not masked", q => q.Group == "extra" && q.Gene.Reason.Length == 0 && q.Masked <= 0.5);
}
Console.WriteLine($"\nStep 0: {(controlPassed ? "PASS in all three" : "FAIL: step 1 can't be read, stop here")}. " +
    (controlPassed ? $"Step 1: the annotation is {(material ? "" : "not ")}a material part of the error by the rule." : ""));
if (args.Length > 1)
    File.WriteAllLines(args[1], queries.Select(q => string.Create(CultureInfo.InvariantCulture,
        $"{q.Genome}\t{q.Group}\t{q.LengthAa}\t{q.Best:F4}\t{q.Pass}\t{q.Masked:F2}\t{q.Gene.SeqId}\t{q.Gene.Start}\t{q.Gene.End}\t{q.Gene.Name}\t{q.Gene.Product}"))
        .Prepend("genome\tgroup\tlength_aa\tbest\tpass\tmasked\tseq\tstart\tend\tname\tproduct"));
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s.");

static int BandOf(int residues) => residues < 100 ? 0 : residues < 200 ? 1 : residues < 300 ? 2 : residues < 500 ? 3 : 4;
static string GenusOf(string species) => species.Split(' ')[0];

sealed record Query(string Genome, string Group, int Band, int LengthAa, GeneStructure Gene, double Masked, sbyte[] Packed,
    Func<ZCurveGeneProfile.Gene, bool> Candidate, int[] Buckets)
{
    public double Best { get; set; }
    public bool Pass { get; set; }
}
