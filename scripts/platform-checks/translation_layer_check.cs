#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// A translation layer (card 2026-12-11, the author's idea: read the DNA as the ribosome would, from wherever a protein could start, and
// profile what matters for the protein). Two questions, measured apart; rules fixed before the run:
//   (a) What a stored gene's windows hold: today its actual codons (ZCurveCodonProfile.FeaturesFromGene), against the same 27 numbers
//       from its translation (FeaturesFromProtein: the mean over synonymous codons, exactly what a protein query is). Adopt only if
//       ortholog first gains >= 3 points with the 95% bootstrap interval above 0 and own gene first loses <= 1 point; keep the codon
//       profile if ortholog first loses >= 1 point.
//   (b) Where windows start: every ORF of >= 50 aa at every in-frame start (ATG/GTG/TTG; ATG only in eukaryotes), no annotation.
//       Accurate if own gene first >= 95% on bacteria and phages and ortholog first within 2 points of the annotated arm; built only with
//       a storage design under 10x today's rows. Eukaryotes: under 50% of yeast genes found -> prokaryotes and phages only.
// Arms: A1 annotated + codon (today), A2 annotated + translated, O1 all ORFs/starts + codon, O2 all ORFs/starts + translated.
// Sets: E. coli K-12 against O157:H7 Sakai, Shigella flexneri 2a, Salmonella LT2, Klebsiella MGH 78578 (BV-BRC, PATRIC CDS); 3 tailed-
// phage genus pairs from the catalogue (seeded); S. pombe against S. osmophilus (NCBI, CDS files); Cryptococcus neoformans H99 (introns
// in nearly every gene, own gene only). Queries: up to 300 annotated proteins of each set's first genome (seeded), as ProteinSearch
// queries them (QueryFromProtein). Own gene first: pool = the query's genome; ortholog first: pool = one target genome, the ortholog being
// the target's annotated gene sharing the largest share (>= 0.3) of the query's distinct amino-acid 5-mers (CdsWindowSweepBenchmark's key).
// A gene counts as found by any entry ending at its stop (any start). Candidate rule and score as ProteinSearch and ZCurveCodonProfile
// .Score (int8 whitened windows, integer squared distance per window); checked against ZCurveCodonProfile.Score on the A1 arm.
// --near-starts (card 2026-12-15): where O1's ortholog gain comes from, and whether a few starts near the annotated one recover it.
//   Arms: A1; N1-N3 annotated genes plus their k nearest in-frame ATG/GTG/TTG (up- or downstream, by codon distance, upstream only
//   back to the previous stop, downstream keeping >= 50 aa); Q1-Q3 the A1 layer, the query also searched cut at its first k internal
//   Met (each cut with its own candidate rule; a gene's score is its best over the cuts); O1. Bacteria and 10 phage pairs (the first 3
//   are the earlier run's), no eukaryotes. Attribution: for each ortholog O1 ranks first and A1 doesn't, the winning start's rank among
//   the target gene's alternative starts. Rules fixed before the run: stop if no k <= 3 gains >= 3 points of ortholog first in both
//   bacteria and phages, or own gene first drops > 0.5 points; if a Q arm gets >= 2/3 of the best N arm's gain, build Q (no storage);
//   if +3 needs k >= 4, stop.
// --filtered (card 2026-12-15, the author: generate every frame and start at ingest, keep only what matters): a translation layer
//   built with no annotation, every ORF and start enumerated in memory and filtered before anything would be stored. Arms: A1; O1;
//   L every ORF at its longest form; F ORFs passing a coding score (Z1: the 27 window means of the longest form + ln length, logistic,
//   cut keeping 99% of annotated stops in training) at every start; FL F at the longest form; FC1 / FC3 F at the 1 / 3 best starts by a
//   start-region score (C: start codon, Shine-Dalgarno match and spacer, AT around the start, place among the ORF's starts, ln length);
//   Fm F at every start with near-duplicates merged (same side of 500 aa, lengths within 3%, mean window distance <= 0.5 sd: 1 - Score);
//   FC3m the 3 best distinct starts; FS3 the 3 best starts by C refit on the genome itself (pseudo-labels: C's best start of its ORFs
//   of >= 300 aa passing Z1, two rounds; pooled C if under 100 such ORFs). Models are trained on other genomes: 6 annotated bacteria of
//   other orders for the E. coli set, the other half of the phage pairs (alternating) for each pair. Rules fixed before the run: an arm
//   passes with <= 10x A1's rows, own gene first >= 95% in bacteria and in phages, and ortholog first >= A1 - 2 points per kind; stop if
//   none passes; merging adopted only if Fm removes >= 20% of F's rows losing <= 0.5 points of ortholog first; a passing arm above 5x
//   comes back as a decision, not a build card.
// --stop-anchor (card 2026-12-15, the control first): windows of genes of >= 500 aa counted back from the stop instead of from the
//   start (the head that start anchoring keeps is dropped in place of the tail, and the window ending at the stop comes first, query
//   and stored alike), so genes differing only at their N-terminus line up. Under 500 aa the 5 windows span the whole gene and nothing
//   changes, so the queries are every annotated gene of >= 500 aa of each set's first genome. Arms: A1; A1s stop-anchored; M1 each
//   gene moved to its nearest alternative in-frame start (both pools and the target's), start-anchored; M1s the same, stop-anchored.
//   Rules fixed before the run: A1s losing > 2 points of own gene first or of ortholog first against A1 in either kind -> stop
//   anchoring is dead; if A1s passes but M1s recovers under half of M1's own-gene-first loss in bacteria, it buys nothing -> closed too.
// --miss-causes (2026-12-15, before any change to the window or length rules): the --stop-anchor arms on the 300 seeded queries plus
//   every gene of >= 500 aa, and each miss classified: the right gene was scored but another scored higher (outscored) or as high
//   (tied), or it wasn't a candidate at all: outside the +-10% band (queries under 500 aa), crossed 500 aa (a long query, the gene now
//   shorter), or too few windows. Rule fixed before the run, on M1's own-gene misses (today's windows, every start moved), all kinds:
//   if "not a candidate" is under half of them, the length rules aren't the bottleneck and the line stays closed; if half or more, a
//   start-tolerant length rule gets a card.
// --bands (2026-12-15, step 1 of the start-tolerant length rule card): the length band of queries under 500 aa at +-10% (today),
//   +-20%, +-30%, +-40%, on A1 (today's layer, unmoved: does a wider band let unrelated genes win?), M1 (every gene at its nearest
//   alternative start: does it bring moved genes back?) and the --filtered layers FL / FC1 / FC3 (models trained as there). The 300
//   seeded queries, so +-10% reproduces the earlier runs. Per arm: own gene first, ortholog first, miss causes, rows read per query
//   under 500 aa. Rules fixed before the run: on A1, a band losing > 0.5 points of own gene first or any ortholog first (either kind) is
//   out; the best surviving band must win back >= half of M1's band misses at +-10% (own gene, all kinds), else the band alone doesn't
//   work; if > half of the moved genes newly admitted at +-20% are outscored or tied, proportional windows are the limit (step 2 card:
//   fixed stop-anchored windows for every length); a passing band reading > 4x today's rows comes back as a decision.
// Genomes are held in memory only and dropped. Nothing is written to the database.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run -c Release scripts/platform-checks/translation_layer_check.cs [--near-starts | --filtered | --stop-anchor | --miss-causes | --bands]
const int seed = 20261211, queryCount = 300, kmer = 5, bootstrapRounds = 2000, maxCuts = 3, trainingBacteria = 6;
const int notCoding = -2, selfMinResidues = 300, selfMinOrfs = 100, selfRounds = 2;
const double codingKeep = 0.99, mergeDistance = 0.5, mergeLengthShare = 0.03;
bool nearStarts = args.Contains("--near-starts");
bool filtered = args.Contains("--filtered");
bool missCauses = args.Contains("--miss-causes");
bool stopAnchor = args.Contains("--stop-anchor") || missCauses;
bool bands = args.Contains("--bands");
double[] bandWidths = [0.10, 0.20, 0.30, 0.40];
const string stopArmAnnotated = "A1s annotated, stop-anchored", stopArmMoved = "M1s moved start, stop-anchored", movedArm = "M1 moved start, start-anchored";
int phagePairs = nearStarts || filtered || stopAnchor || bands ? 10 : 3;
var causes = new List<(string Kind, string Arm, string Case, string Band, string Cause, double Off)>();
var rowsRead = new List<(string Kind, string Arm, int Rows)>();
const double orthologMinShare = 0.3;
const string code = ZCurveGeneProfile.standardCode;
var genomeCache = new Dictionary<string, Genome>(StringComparer.Ordinal);

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(30) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");

async Task<HttpResponseMessage> SendAsync(string url, string accept)
{
    var request = new HttpRequestMessage(HttpMethod.Get, url);
    request.Headers.Accept.ParseAdd(accept);
    var response = await http.SendAsync(request, HttpCompletionOption.ResponseHeadersRead);
    response.EnsureSuccessStatusCode();
    return response;
}

// Phage pairs: tailed phages of 20-100 kbp with a gene layer, two per genus, genera in seeded order.
var phageSources = new List<(string Genus, string Accession)>();
await using (var command = dataSource.CreateCommand(
    "select r.tax_genus, s.accession from sequence_source s join sequence_record r on r.source_id = s.id " +
    "where s.provider = 'BV-BRC' and s.owner_id is null and r.kind = 'virus' and r.tax_class = 'Caudoviricetes' and r.tax_genus is not null " +
    "and r.length_bp between 20000 and 100000 and exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) " +
    "order by md5(r.tax_genus || $1), md5(s.accession || $1)"))
{
    command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync()) phageSources.Add((reader.GetString(0), reader.GetString(1)));
}
var phageGenera = phageSources.GroupBy(p => p.Genus).Where(g => g.Select(p => p.Accession).Distinct().Count() >= 2).Take(phagePairs)
    .Select(g => (g.Key, g.Select(p => p.Accession).Distinct().Take(2).ToArray())).ToList();
var ncbiUrls = new Dictionary<string, string>(StringComparer.Ordinal);
await using (var command = dataSource.CreateCommand("select accession, url from sequence_source where accession = any($1)"))
{
    command.Parameters.AddWithValue(new[] { "GCF_000002945.2", "GCF_027921745.1", "GCF_000149245.1" });
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync()) ncbiUrls[reader.GetString(0)] = reader.GetString(1);
}

var sets = new List<(string Name, string Kind, (string Label, Func<Task<Genome>> Load)[] Genomes)>
{
    ("E. coli K-12 vs 4 enterobacteria", "bacteria", new[] { "511145.12|E. coli K-12", "386585.9|O157:H7 Sakai", "198214.7|Shigella flexneri 2a", "99287.12|Salmonella LT2", "272620.9|Klebsiella MGH 78578" }
        .Select(s => s.Split('|')).Select(s => (s[1], (Func<Task<Genome>>)(() => BvBrcAsync(s[0], s[1])))).ToArray()),
};
foreach (var (genus, pair) in phageGenera)
    sets.Add(($"{genus} phage pair", "phages", pair.Select(a => ($"{genus} {a}", (Func<Task<Genome>>)(() => LoadAsync(a, $"{genus} {a}")))).ToArray()));
if (!nearStarts && !filtered && !stopAnchor && !bands)
{
    sets.Add(("S. pombe vs S. osmophilus", "yeasts", new[] { ("S. pombe", (Func<Task<Genome>>)(() => NcbiAsync(ncbiUrls["GCF_000002945.2"], "S. pombe"))),
        ("S. osmophilus", () => NcbiAsync(ncbiUrls["GCF_027921745.1"], "S. osmophilus")) }));
    sets.Add(("Cryptococcus neoformans H99 (own gene only)", "intron-rich", new[] { ("C. neoformans", (Func<Task<Genome>>)(() => NcbiAsync(ncbiUrls["GCF_000149245.1"], "C. neoformans"))) }));
}

// Models for --filtered, each trained on genomes outside the sets it serves.
var modelOf = new Dictionary<string, Models>(StringComparer.Ordinal);
if (filtered || bands)
{
    var families = new List<(string Family, string Accession)>();
    await using (var command = dataSource.CreateCommand(
        "select r.tax_family, s.accession from sequence_source s join sequence_record r on r.source_id = s.id " +
        "where s.provider = 'BV-BRC' and s.owner_id is null and r.kind = 'bacterium' and r.tax_family is not null and r.tax_order <> 'Enterobacterales' " +
        "and r.length_bp between 2000000 and 6000000 and exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) " +
        "order by md5(r.tax_family || $1), md5(s.accession || $1)"))
    {
        command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync()) families.Add((reader.GetString(0), reader.GetString(1)));
    }
    Console.WriteLine("Training genomes, bacteria:");
    var training = new List<Genome>();
    foreach (var (family, accession) in families.DistinctBy(f => f.Family).Take(trainingBacteria))
    {
        var genome = await BvBrcAsync(accession, $"{family} {accession}");
        training.Add(genome);
        Console.WriteLine($"  {genome.Label,-40} {genome.Records.Values.Sum(r => (long)r.Length),11:N0} bp  {genome.Genes.Count,6:N0} annotated genes");
    }
    modelOf[sets[0].Name] = FitModels(training, "bacteria");
    training.Clear();
    for (int half = 0; half < 2; half++)
    {
        var phages = new List<Genome>();
        for (int p = 0; p < phageGenera.Count; p++)
            if (p % 2 != half)
                foreach (var accession in phageGenera[p].Item2) phages.Add(await LoadAsync(accession, $"{phageGenera[p].Key} {accession}"));
        var model = FitModels(phages, $"phages, half {half}");
        for (int p = 0; p < phageGenera.Count; p++)
            if (p % 2 == half) modelOf[$"{phageGenera[p].Key} phage pair"] = model;
    }
}

var summary = new List<string>();
var ownRows = new List<(string Kind, bool[] PerArm)>();
var orthologRows = new List<(string Kind, bool[] PerArm)>();
var entriesOf = new Dictionary<(string Kind, int Arm), double>();
var attribution = new List<(string Kind, int Rank, bool Upstream, int Codons)>();
var lostToO1 = new Dictionary<string, int>();
string[] armNames = [];
foreach (var (setName, kind, sources) in sets)
{
    var genomes = new List<Genome>();
    foreach (var (label, load) in sources)
    {
        var genome = await load();
        genomes.Add(genome);
        Console.WriteLine($"  {label,-34} {genome.Records.Values.Sum(r => (long)r.Length),11:N0} bp  {genome.Genes.Count,6:N0} annotated genes ({genome.Genes.Count(g => g.Spliced):N0} spliced)");
    }
    var queryGenome = genomes[0];
    var random = new Random(seed);
    var shuffled = queryGenome.Genes.OrderBy(_ => random.Next()).Select(g => (Gene: g, Protein: ZCurveGeneProfile.Translate(g.Dna, code))).ToList();
    var chosen = missCauses ? shuffled.Take(queryCount).Concat(shuffled.Skip(queryCount).Where(q => q.Protein.Length >= ZCurveGeneProfile.LongResidues))
        : stopAnchor ? shuffled.Where(q => q.Protein.Length >= ZCurveGeneProfile.LongResidues)
        : shuffled.Take(queryCount);
    var queries = chosen.Select(q => (q.Gene, q.Protein, Variants: Variants(q.Protein, maxCuts), Stop: StopAnchor.FromProtein(q.Protein))).ToList();
    var orthologs = genomes.Skip(1).Select(t => OrthologsOf(queries.Select(q => q.Protein).ToList(), t)).ToList();
    Console.WriteLine($"\n== {setName}: {queries.Count} queries; orthologs found in " + string.Join(", ", genomes.Skip(1).Select((t, i) => $"{t.Label} {orthologs[i].Count(o => o >= 0)}")));

    var arms = new List<(string Name, Func<Genome, Pool> PoolOf, int Cuts)>
    {
        ("A1 annotated, codon (today)", g => Pool.Of(NearStartGenes(g, 0), translated: false), 0),
    };
    if (nearStarts)
    {
        for (int k = 1; k <= maxCuts; k++)
        {
            int near = k;
            arms.Add(($"N{k} annotated + {k} nearest starts", g => Pool.Of(NearStartGenes(g, near), translated: false), 0));
        }
        for (int k = 1; k <= maxCuts; k++)
            arms.Add(($"Q{k} A1, query cut at {k} inner Met", g => Pool.Of(NearStartGenes(g, 0), translated: false), k));
        arms.Add(("O1 all ORFs/starts, codon", g => Pool.Of(AllStarts(g, kind), translated: false), 0));
    }
    else if (stopAnchor)
    {
        arms.Add((stopArmAnnotated, g => Pool.Of(NearStartGenes(g, 0), translated: false, stopAnchored: true), 0));
        arms.Add((movedArm, g => Pool.Of(MovedGenes(g), translated: false), 0));
        arms.Add((stopArmMoved, g => Pool.Of(MovedGenes(g), translated: false, stopAnchored: true), 0));
    }
    else if (bands)
    {
        var models = modelOf[setName];
        var layers = new Dictionary<Genome, Layer>(ReferenceEqualityComparer.Instance);
        Layer LayerOf(Genome g) => layers.TryGetValue(g, out var layer) ? layer : layers[g] = BuildLayer(g, models);
        Func<Genome, Pool> Filtered(Func<Layer, int, IEnumerable<int>> startsOf, double band) =>
            g => { var layer = LayerOf(g); return Pool.Of(Entries(layer, true, i => startsOf(layer, i)), translated: false, band: band); };
        foreach (double band in bandWidths)
        {
            string tag = BandTag(band);
            if (band != ProteinSearch.LengthBand) arms.Add(($"A1 {tag}", g => Pool.Of(NearStartGenes(g, 0), translated: false, band: band), 0));
            arms.Add(($"M1 {tag}", g => Pool.Of(MovedGenes(g), translated: false, band: band), 0));
            arms.Add(($"FL {tag}", Filtered((l, i) => [l.Orfs[i].Starts[0]], band), 0));
            arms.Add(($"FC1 {tag}", Filtered((l, i) => l.Pooled[i]!.Take(1), band), 0));
            arms.Add(($"FC3 {tag}", Filtered((l, i) => l.Pooled[i]!.Take(3), band), 0));
        }
    }
    else if (filtered)
    {
        var models = modelOf[setName];
        var layers = new Dictionary<Genome, Layer>(ReferenceEqualityComparer.Instance);
        Layer LayerOf(Genome g) => layers.TryGetValue(g, out var layer) ? layer : layers[g] = BuildLayer(g, models);
        Func<Genome, Pool> Arm(bool keptOnly, Func<Layer, int, IEnumerable<int>> startsOf) =>
            g => { var layer = LayerOf(g); return Pool.Of(Entries(layer, keptOnly, i => startsOf(layer, i)), translated: false); };
        arms.Add(("O1 all ORFs/starts, codon", g => Pool.Of(AllStarts(g, kind), translated: false), 0));
        arms.Add(("L every ORF, longest form", Arm(false, (l, i) => [l.Orfs[i].Starts[0]]), 0));
        arms.Add(("F coding ORFs, every start", Arm(true, (l, i) => l.Orfs[i].Starts), 0));
        arms.Add(("FL coding ORFs, longest form", Arm(true, (l, i) => [l.Orfs[i].Starts[0]]), 0));
        arms.Add(("FC1 coding ORFs, best start", Arm(true, (l, i) => l.Pooled[i]!.Take(1)), 0));
        arms.Add(("FC3 coding ORFs, 3 best starts", Arm(true, (l, i) => l.Pooled[i]!.Take(3)), 0));
        arms.Add(("FC3m 3 best distinct starts", Arm(true, (l, i) => l.Merged[i]!.Take(3)), 0));
        arms.Add(("Fm every start, merged", Arm(true, (l, i) => l.Merged[i]!), 0));
        arms.Add(("FS3 3 best starts, own genome", Arm(true, (l, i) => l.Self[i]!.Take(3)), 0));
    }
    else
    {
        arms.Add(("A2 annotated, translated", g => Pool.Of(NearStartGenes(g, 0), translated: true), 0));
        arms.Add(("O1 all ORFs/starts, codon", g => Pool.Of(AllStarts(g, kind), translated: false), 0));
        arms.Add(("O2 all ORFs/starts, translated", g => Pool.Of(AllStarts(g, kind), translated: true), 0));
    }
    armNames = arms.Select(a => a.Name).ToArray();
    int allStartsArm = Array.IndexOf(armNames, "O1 all ORFs/starts, codon");
    if (setName == sets[0].Name) CheckScore(queryGenome, queries.Select(q => q.Variants[0].Profile).ToList());
    var ownByArm = new bool[armNames.Length][];
    var orthologByArm = new List<bool>[armNames.Length];
    Console.WriteLine($"{"arm",-32} {"entries/genome",15} {"kB/genome",10} {"ms/query",9} {"found",7} {"start",7} {"own first",10} {"or tied",8} {"ortholog first",15} {"n",5}");
    for (int arm = 0; arm < armNames.Length; arm++)
    {
        int cuts = arms[arm].Cuts;
        bool stopArm = armNames[arm] is stopArmAnnotated or stopArmMoved;
        IEnumerable<(sbyte[] Profile, int Residues)> QueryOf(int i) => stopArm ? [(queries[i].Stop, queries[i].Protein.Length)] : queries[i].Variants.Take(1 + cuts);
        var watch = Stopwatch.StartNew();
        var pools = genomes.Select(g => arms[arm].PoolOf(g)).ToList();
        double buildSeconds = watch.Elapsed.TotalSeconds;
        watch.Restart();
        var own = Enumerable.Range(0, queries.Count).AsParallel().AsOrdered().Select(i => pools[0].Rank(QueryOf(i), queries[i].Gene.StopKey)).ToArray();
        var ortholog = new List<bool>();
        var cases = new List<(int Target, int Query)>();
        for (int t = 1; t < genomes.Count; t++)
        {
            var targets = orthologs[t - 1];
            var here = Enumerable.Range(0, queries.Count).Where(i => targets[i] >= 0).ToList();
            cases.AddRange(here.Select(i => (t, i)));
            int target = t;
            ortholog.AddRange(here.AsParallel().AsOrdered()
                .Select(i => pools[target].Rank(QueryOf(i), genomes[target].Genes[targets[i]].StopKey).First));
        }
        double msPerQuery = watch.Elapsed.TotalMilliseconds / (queries.Count * (genomes.Count == 1 ? 1 : genomes.Count));
        ownByArm[arm] = own.Select(r => r.First).ToArray();
        orthologByArm[arm] = ortholog;
        if (bands)
            foreach (var q in queries.Where(q => q.Protein.Length < ZCurveGeneProfile.LongResidues))
                rowsRead.Add((kind, armNames[arm], pools[0].Scanned(q.Protein.Length)));
        if (missCauses || bands)
        {
            // Explain must agree with Rank, or the causes describe some other search.
            var ownCauses = Enumerable.Range(0, queries.Count).AsParallel().AsOrdered().Select(i => pools[0].Explain(QueryOf(i).First(), queries[i].Gene.StopKey)).ToList();
            var orthologCauses = cases.AsParallel().AsOrdered().Select(c => pools[c.Target].Explain(QueryOf(c.Query).First(), genomes[c.Target].Genes[orthologs[c.Target - 1][c.Query]].StopKey)).ToList();
            if (ownCauses.Count(c => c.Cause == "first") != own.Count(r => r.First) || orthologCauses.Count(c => c.Cause == "first") != ortholog.Count(o => o))
                throw new InvalidOperationException($"Explain disagrees with Rank on arm {armNames[arm]}.");
            for (int i = 0; i < queries.Count; i++)
                causes.Add((kind, armNames[arm], "own gene", BandOf(queries[i].Protein.Length), ownCauses[i].Cause, ownCauses[i].Off));
            for (int c = 0; c < cases.Count; c++)
                causes.Add((kind, armNames[arm], "ortholog", BandOf(queries[cases[c].Query].Protein.Length), orthologCauses[c].Cause, orthologCauses[c].Off));
        }
        if (nearStarts && arm == allStartsArm)
            for (int c = 0; c < cases.Count; c++)
            {
                if (ortholog[c] == orthologByArm[0][c]) continue;
                if (!ortholog[c]) { lostToO1[kind] = lostToO1.GetValueOrDefault(kind) + 1; continue; }
                var (t, i) = cases[c];
                var gene = genomes[t].Genes[orthologs[t - 1][i]];
                int winner = pools[t].BestBegin(queries[i].Variants[0], gene.StopKey);
                var (strand, begin, end) = genomes[t].Span(gene);
                int index = AlternativeStarts(strand, begin, end).FindIndex(s => s == winner);
                int rank = winner == begin ? 0 : index < 0 ? -1 : index + 1;
                attribution.Add((kind, rank, winner < begin, Math.Abs(winner - begin) / 3));
            }
        double entries = pools.Average(p => p.Count), kilobytes = pools.Average(p => p.Windows) * ZCurveCodonProfile.FeatureCount / 1024.0;
        entriesOf[(kind, arm)] = entriesOf.GetValueOrDefault((kind, arm)) + pools.Sum(p => (double)p.Count);
        double found = genomes.Average(g => g.Genes.Count(x => pools[genomes.IndexOf(g)].Has(x.StopKey)) / (double)Math.Max(1, g.Genes.Count));
        double startFound = genomes.Average(g => g.Genes.Count(x => pools[genomes.IndexOf(g)].HasStart(x.StopKey, g.Span(x).Begin)) / (double)Math.Max(1, g.Genes.Count));
        string orthologCell = ortholog.Count > 0 ? $"{ortholog.Count(o => o) / (double)ortholog.Count,15:P1}" : $"{"-",15}";
        string line = $"{armNames[arm],-32} {entries,15:N0} {kilobytes,10:N0} {msPerQuery,9:F1} {found,7:P1} {startFound,7:P1} {own.Count(r => r.First) / (double)own.Length,10:P1} " +
            $"{own.Count(r => r.FirstOrTied) / (double)own.Length,8:P1} {orthologCell} {ortholog.Count,5}";
        Console.WriteLine(line + $"   (built in {buildSeconds:F0} s)");
        summary.Add($"{kind,-12} {setName,-46} {line}");
        if (queryGenome.Genes.Any(g => g.Spliced) && arm >= 2)
        {
            var spliced = queries.Select((q, i) => (q.Gene.Spliced, own[i].First)).ToList();
            Console.WriteLine($"{"",32}   own first: spliced genes {spliced.Where(s => s.Spliced).Count(s => s.First)}/{spliced.Count(s => s.Spliced)}, " +
                $"unspliced {spliced.Where(s => !s.Spliced).Count(s => s.First)}/{spliced.Count(s => !s.Spliced)}");
        }
    }
    for (int i = 0; i < queries.Count; i++) ownRows.Add((kind, ownByArm.Select(a => a[i]).ToArray()));
    for (int i = 0; i < orthologByArm[0].Count; i++) orthologRows.Add((kind, orthologByArm.Select(a => a[i]).ToArray()));
    GC.Collect();
}

Console.WriteLine("\n== All sets ==");
foreach (var line in summary) Console.WriteLine(line);
Console.WriteLine("\nEach arm against A1, pooled by kind: entries x A1, own gene first, ortholog first and its paired gain (95% bootstrap interval):");
var kinds = orthologRows.Select(r => r.Kind).Distinct().ToList();
foreach (var kind in kinds.Append("all"))
{
    var cases = orthologRows.Where(r => kind == "all" || r.Kind == kind).Select(r => r.PerArm).ToArray();
    var owns = ownRows.Where(r => kind == "all" || r.Kind == kind).Select(r => r.PerArm).ToArray();
    if (cases.Length == 0) continue;
    Console.WriteLine($"  {kind}: {cases.Length} ortholog cases, {owns.Length} own-gene queries");
    for (int arm = 0; arm < armNames.Length; arm++)
    {
        double a1Entries = kinds.Where(k => kind == "all" || k == kind).Sum(k => entriesOf[(k, 0)]);
        double armEntries = kinds.Where(k => kind == "all" || k == kind).Sum(k => entriesOf[(k, arm)]);
        int a = arm;
        double gain = cases.Average(c => (c[a] ? 1 : 0) - (c[0] ? 1 : 0));
        var bootstrap = new Random(seed);
        var gains = Enumerable.Range(0, bootstrapRounds).Select(_ => Enumerable.Range(0, cases.Length)
            .Average(_ => { var c = cases[bootstrap.Next(cases.Length)]; return (double)((c[a] ? 1 : 0) - (c[0] ? 1 : 0)); })).Order().ToArray();
        Console.WriteLine($"    {armNames[arm],-36} x{armEntries / a1Entries,5:F2}  own {owns.Average(o => o[a] ? 1.0 : 0):P1} ({(owns.Average(o => o[a] ? 1.0 : 0) - owns.Average(o => o[0] ? 1.0 : 0)) * 100:+0.0;-0.0})  " +
            $"ortholog {cases.Average(c => c[a] ? 1.0 : 0):P1}  gain {gain * 100:+0.0;-0.0} (CI {gains[(int)(0.025 * bootstrapRounds)] * 100:+0.0;-0.0} to {gains[(int)(0.975 * bootstrapRounds)] * 100:+0.0;-0.0})");
    }
}
if (stopAnchor)
{
    // What stop anchoring buys: the moved-start pool under each anchoring, paired.
    int moved = Array.IndexOf(armNames, movedArm), movedStop = Array.IndexOf(armNames, stopArmMoved);
    Console.WriteLine($"\n{stopArmMoved} against M1, paired (95% bootstrap interval):");
    foreach (var kind in kinds)
        foreach (var (label, rows) in new[] { ("own gene first", ownRows), ("ortholog first", orthologRows) })
        {
            var cases = rows.Where(r => r.Kind == kind).Select(r => r.PerArm).ToArray();
            if (cases.Length == 0) continue;
            double Gain(bool[] c) => (c[movedStop] ? 1 : 0) - (c[moved] ? 1 : 0);
            var bootstrap = new Random(seed);
            var gains = Enumerable.Range(0, bootstrapRounds).Select(_ => Enumerable.Range(0, cases.Length).Average(_ => Gain(cases[bootstrap.Next(cases.Length)]))).Order().ToArray();
            Console.WriteLine($"  {kind,-9} {label,-15} n {cases.Length,4}  A1 {cases.Average(c => c[0] ? 1.0 : 0),6:P1}  M1 {cases.Average(c => c[moved] ? 1.0 : 0),6:P1}  " +
                $"M1s {cases.Average(c => c[movedStop] ? 1.0 : 0),6:P1}  gain {cases.Average(Gain) * 100:+0.0;-0.0} (CI {gains[(int)(0.025 * bootstrapRounds)] * 100:+0.0;-0.0} to {gains[(int)(0.975 * bootstrapRounds)] * 100:+0.0;-0.0})");
        }
}
if (missCauses)
{
    string[] causeOrder = ["first", "tied", "outscored", "outside band", "crossed 500 aa", "too few windows", "not in pool"];
    string[] bandOrder = ["50-99", "100-199", "200-499", "500+", "all"];
    foreach (var caseName in new[] { "own gene", "ortholog" })
    {
        Console.WriteLine($"\nMiss causes, {caseName} first (share of all queries; the not-a-candidate share is of the misses):");
        Console.WriteLine($"  {"arm",-32} {"kind",-9} {"band",-8} {"n",5} " + string.Join(" ", causeOrder.Select(c => $"{c,15}")) + $" {"not-cand./miss",15}");
        foreach (var armName in new[] { armNames[0], movedArm, stopArmMoved })
            foreach (var kind in kinds.Append("all"))
                foreach (var band in bandOrder)
                {
                    var rows = causes.Where(c => c.Arm == armName && c.Case == caseName && (kind == "all" || c.Kind == kind) && (band == "all" || c.Band == band)).ToList();
                    if (rows.Count == 0) continue;
                    int misses = rows.Count(r => r.Cause != "first");
                    int notCandidate = rows.Count(r => r.Cause is "outside band" or "crossed 500 aa" or "too few windows");
                    Console.WriteLine($"  {armName,-32} {kind,-9} {band,-8} {rows.Count,5} " +
                        string.Join(" ", causeOrder.Select(c => $"{rows.Count(r => r.Cause == c) / (double)rows.Count,15:P1}")) +
                        $" {(misses == 0 ? "-" : $"{notCandidate / (double)misses:P0} of {misses}"),15}");
                }
    }
    var outside = causes.Where(c => c.Arm == movedArm && c.Case == "own gene" && c.Cause == "outside band").Select(c => c.Off).Order().ToList();
    if (outside.Count > 0)
        Console.WriteLine($"\nM1 own genes outside the band: the moved gene's length differs by a median {outside[outside.Count / 2]:P0} " +
            $"(90th percentile {outside[(int)(0.9 * (outside.Count - 1))]:P0}) of the query's length; the band is 10%.");
    var m1Misses = causes.Where(c => c.Arm == movedArm && c.Case == "own gene" && c.Cause != "first").ToList();
    int m1NotCandidate = m1Misses.Count(c => c.Cause is "outside band" or "crossed 500 aa" or "too few windows");
    double share = m1NotCandidate / (double)Math.Max(1, m1Misses.Count);
    Console.WriteLine($"\nRule (M1 own-gene misses, all kinds; not a candidate >= 50% -> a start-tolerant length rule gets a card): {m1NotCandidate} of " +
        $"{m1Misses.Count} misses ({share:P1}) weren't candidates: {(share >= 0.5 ? "the length rules are the bottleneck" : "stop, the windows themselves changed")}");
}
if (bands)
{
    string[] families = ["A1", "M1", "FL", "FC1", "FC3"];
    string ArmOf(string family, double band) => family == "A1" && band == ProteinSearch.LengthBand ? armNames[0] : $"{family} {BandTag(band)}";
    List<(string Kind, string Arm, string Case, string Band, string Cause, double Off)> Rows(string arm, string caseName, string kind) =>
        causes.Where(c => c.Arm == arm && c.Case == caseName && (kind == "all" || c.Kind == kind)).ToList();
    double Share(List<(string Kind, string Arm, string Case, string Band, string Cause, double Off)> rows, params string[] which) =>
        rows.Count == 0 ? double.NaN : rows.Count(r => which.Contains(r.Cause)) / (double)rows.Count;
    double Read(string arm, string kind) => rowsRead.Where(r => r.Arm == arm && (kind == "all" || r.Kind == kind)).Average(r => (double)r.Rows);

    Console.WriteLine("\nBands: own gene first and ortholog first (points against the same arm at +-10%), own-gene miss causes, rows read per query under 500 aa:");
    Console.WriteLine($"  {"arm",-30} {"kind",-9} {"own first",10} {"",7} {"ortholog",9} {"",7} {"outscored",10} {"outside",8} {"crossed",8} {"rows read",10} {"x +-10%",8}");
    foreach (var kind in kinds.Append("all"))
        foreach (var family in families)
            foreach (double band in bandWidths)
            {
                string arm = ArmOf(family, band), baseArm = ArmOf(family, ProteinSearch.LengthBand);
                var own = Rows(arm, "own gene", kind);
                var ortholog = Rows(arm, "ortholog", kind);
                double ownFirst = Share(own, "first"), orthologFirst = Share(ortholog, "first");
                double ownDelta = ownFirst - Share(Rows(baseArm, "own gene", kind), "first"), orthologDelta = orthologFirst - Share(Rows(baseArm, "ortholog", kind), "first");
                Console.WriteLine($"  {arm,-30} {kind,-9} {ownFirst,10:P1} {ownDelta * 100,7:+0.0;-0.0;0.0} {orthologFirst,9:P1} {orthologDelta * 100,7:+0.0;-0.0;0.0} " +
                    $"{Share(own, "outscored", "tied"),10:P1} {Share(own, "outside band"),8:P1} {Share(own, "crossed 500 aa"),8:P1} {Read(arm, kind),10:N0} {Read(arm, kind) / Read(baseArm, kind),8:F2}");
            }

    Console.WriteLine("\nMoved genes newly admitted by a wider band (M1, own gene, all kinds): of those outside +-10%, now a candidate, and how they fare:");
    var movedBase = Rows(ArmOf("M1", ProteinSearch.LengthBand), "own gene", "all");
    var admittedShares = new Dictionary<double, double>();
    foreach (double band in bandWidths.Where(b => b != ProteinSearch.LengthBand))
    {
        var now = Rows(ArmOf("M1", band), "own gene", "all");
        var admitted = Enumerable.Range(0, movedBase.Count).Where(i => movedBase[i].Cause == "outside band" && now[i].Cause != "outside band").ToList();
        int outside = movedBase.Count(r => r.Cause == "outside band"), first = admitted.Count(i => now[i].Cause == "first"), lost = admitted.Count(i => now[i].Cause is "outscored" or "tied");
        admittedShares[band] = admitted.Count == 0 ? double.NaN : lost / (double)admitted.Count;
        Console.WriteLine($"  {BandTag(band),-7} admitted {admitted.Count,4} of {outside} outside +-10%: first {first,4} ({first / (double)Math.Max(1, admitted.Count):P1}), " +
            $"outscored or tied {lost,4} ({admittedShares[band]:P1})");
    }

    Console.WriteLine("\nRules (fixed before the run):");
    var survivors = new List<double> { ProteinSearch.LengthBand };
    foreach (double band in bandWidths.Where(b => b != ProteinSearch.LengthBand))
    {
        var reasons = new List<string>();
        foreach (var kind in kinds)
        {
            double ownLoss = Share(Rows(armNames[0], "own gene", kind), "first") - Share(Rows(ArmOf("A1", band), "own gene", kind), "first");
            double orthologDelta = Share(Rows(ArmOf("A1", band), "ortholog", kind), "first") - Share(Rows(armNames[0], "ortholog", kind), "first");
            if (ownLoss > 0.005) reasons.Add($"{kind} own gene first -{ownLoss * 100:F1}");
            if (orthologDelta < 0) reasons.Add($"{kind} ortholog first {orthologDelta * 100:+0.0;-0.0}");
        }
        Console.WriteLine($"  A1 {BandTag(band)}: {(reasons.Count == 0 ? "survives" : "out (" + string.Join(", ", reasons) + ")")}");
        if (reasons.Count == 0) survivors.Add(band);
    }
    double best = survivors.MaxBy(b => Share(Rows(ArmOf("M1", b), "own gene", "all"), "first"));
    double baseOutside = Share(movedBase, "outside band");
    double winBack = (Share(Rows(ArmOf("M1", best), "own gene", "all"), "first") - Share(movedBase, "first")) / baseOutside;
    Console.WriteLine($"  Best surviving band for moved genes: {BandTag(best)}; it wins back {winBack:P0} of M1's band misses at +-10% (rule >= 50%): " +
        $"{(winBack >= 0.5 ? "passes" : "the band alone doesn't work")}");
    if (admittedShares.TryGetValue(0.20, out double lostAt20))
        Console.WriteLine($"  Newly admitted at +-20% outscored or tied: {lostAt20:P0} (rule > 50% -> proportional windows are the limit, step 2): " +
            $"{(lostAt20 > 0.5 ? "step 2 card" : "windows hold")}");
    double readRatio = Read(ArmOf("A1", best), "all") / Read(armNames[0], "all");
    Console.WriteLine($"  Rows read at {BandTag(best)}: {readRatio:F2}x today's (rule > 4x -> a decision, not a build)");
}
if (nearStarts)
{
    Console.WriteLine("\nAttribution: orthologs O1 ranks first and A1 doesn't, by the winning start's rank among the target gene's alternatives:");
    foreach (var kind in kinds)
    {
        var won = attribution.Where(x => x.Kind == kind).ToList();
        if (won.Count == 0) { Console.WriteLine($"  {kind}: none (lost to O1: {lostToO1.GetValueOrDefault(kind)})"); continue; }
        string Share(Func<(string Kind, int Rank, bool Upstream, int Codons), bool> when) => $"{won.Count(when),4} ({won.Count(when) / (double)won.Count,6:P1})";
        var codons = won.Select(x => x.Codons).Order().ToList();
        Console.WriteLine($"  {kind}: {won.Count} won, {lostToO1.GetValueOrDefault(kind)} lost.  rank 0 {Share(x => x.Rank == 0)}  1 {Share(x => x.Rank == 1)}  2 {Share(x => x.Rank == 2)}  " +
            $"3 {Share(x => x.Rank == 3)}  4-10 {Share(x => x.Rank is >= 4 and <= 10)}  >10 {Share(x => x.Rank > 10)}  not found {Share(x => x.Rank < 0)}");
        Console.WriteLine($"  {"",8} upstream (longer) {Share(x => x.Upstream)}, downstream (shorter) {Share(x => !x.Upstream && x.Rank != 0)}; " +
            $"codons moved: median {codons[codons.Count / 2]}, 90th percentile {codons[(int)(0.9 * (codons.Count - 1))]}");
    }
}
return 0;

// The query and its cuts at the first `cuts` inner Met that leave >= 50 aa: what a protein search could try without the DNA.
static List<(sbyte[] Profile, int Residues)> Variants(string protein, int cuts)
{
    var list = new List<(sbyte[], int)> { (ZCurveCodonProfile.QueryFromProtein(protein), protein.Length) };
    for (int m = 1; m < protein.Length && list.Count <= cuts; m++)
        if (protein[m] == 'M' && protein.Length - m >= ZCurveGeneProfile.MinResidues)
            list.Add((ZCurveCodonProfile.QueryFromProtein(protein[m..]), protein.Length - m));
    return list;
}

// Each annotated gene from its own start, plus its k nearest alternative starts (all to the same stop).
static IEnumerable<((string, bool, int) StopKey, string Dna, int Begin)> NearStartGenes(Genome genome, int k)
{
    foreach (var gene in genome.Genes)
    {
        var (strand, begin, end) = genome.Span(gene);
        bool placed = end <= strand.Length && begin >= 0 && string.CompareOrdinal(strand, begin, gene.Dna, 0, gene.Dna.Length) == 0;
        yield return (gene.StopKey, gene.Dna, placed ? begin : -1);
        if (k == 0 || !placed) continue;
        foreach (int alternative in AlternativeStarts(strand, begin, end).Take(k))
            yield return (gene.StopKey, strand.Substring(alternative, end - alternative), alternative);
    }
}

static string BandTag(double band) => $"+-{band * 100:0}%";

static string BandOf(int residues) => residues switch { < 100 => "50-99", < 200 => "100-199", < 500 => "200-499", _ => "500+" };

// Each annotated gene from its nearest alternative start instead of its own (all to the same stop); kept as annotated when it has none.
static IEnumerable<((string, bool, int) StopKey, string Dna, int Begin)> MovedGenes(Genome genome)
{
    foreach (var gene in genome.Genes)
    {
        var (strand, begin, end) = genome.Span(gene);
        bool placed = end <= strand.Length && begin >= 0 && string.CompareOrdinal(strand, begin, gene.Dna, 0, gene.Dna.Length) == 0;
        int alternative = placed ? AlternativeStarts(strand, begin, end).DefaultIfEmpty(-1).First() : -1;
        yield return alternative < 0 ? (gene.StopKey, gene.Dna, placed ? begin : -1) : (gene.StopKey, strand.Substring(alternative, end - alternative), alternative);
    }
}

// In-frame ATG/GTG/TTG around a gene's start by codon distance (upstream first on ties): upstream back to the previous stop,
// downstream while >= 50 aa remain.
static List<int> AlternativeStarts(string strand, int begin, int end)
{
    var found = new List<int>();
    for (int s = begin - 3; s >= 0 && !Codons.IsStop(strand, s); s -= 3)
        if (Codons.IsStart(strand, s, false)) found.Add(s);
    for (int s = begin + 3; (end - 3 - s) / 3 >= ZCurveGeneProfile.MinResidues; s += 3)
        if (Codons.IsStart(strand, s, false)) found.Add(s);
    return found.OrderBy(s => Math.Abs(s - begin)).ThenBy(s => s).ToList();
}

// The scorer here must be ZCurveCodonProfile.Score: stored rows are Quantize(FeaturesFromGene) as the query side, padding lanes aside.
static void CheckScore(Genome genome, List<sbyte[]> queries)
{
    var genes = genome.Genes.Take(200).ToList();
    var profile = ZCurveCodonProfile.FromCodingSequences(genes.Select((g, i) => (0, 10 * i, 10 * i + g.Dna.Length, false, ZCurveGeneProfile.NoFamily, g.Dna)), code);
    double worst = 0;
    for (int q = 0; q < Math.Min(20, queries.Count); q++)
        for (int g = 0; g < profile.Genes.Count; g++)
        {
            var stored = ZCurveCodonProfile.QueryFromGene(genes[g].Dna, code);
            worst = Math.Max(worst, Math.Abs(Pool.Score(queries[q], stored) - profile.Score(queries[q], g)) is var d && double.IsNaN(d) ? 0 : d);
        }
    Console.WriteLine($"  scorer check against ZCurveCodonProfile.Score: largest difference {worst:E1} over {Math.Min(20, queries.Count) * profile.Genes.Count:N0} pairs");
    if (worst > 1e-9) throw new InvalidOperationException("The script's scorer differs from ZCurveCodonProfile.Score.");
}

// For each query protein, the index of the target's annotated gene sharing the largest share (>= 0.3) of its distinct 5-mers, else -1.
static int[] OrthologsOf(List<string> proteins, Genome target)
{
    var index = new Dictionary<string, List<int>>(StringComparer.Ordinal);
    for (int g = 0; g < target.Genes.Count; g++)
    {
        var protein = ZCurveGeneProfile.Translate(target.Genes[g].Dna, code);
        foreach (var word in Enumerable.Range(0, Math.Max(0, protein.Length - kmer + 1)).Select(i => protein.Substring(i, kmer)).Distinct())
        {
            if (!index.TryGetValue(word, out var list)) index[word] = list = new List<int>();
            list.Add(g);
        }
    }
    return proteins.Select(protein =>
    {
        var words = Enumerable.Range(0, Math.Max(0, protein.Length - kmer + 1)).Select(i => protein.Substring(i, kmer)).Distinct().ToList();
        var counts = new Dictionary<int, int>();
        foreach (var word in words)
            if (index.TryGetValue(word, out var list))
                foreach (int g in list) counts[g] = counts.GetValueOrDefault(g) + 1;
        if (counts.Count == 0 || words.Count == 0) return -1;
        var best = counts.MaxBy(c => c.Value);
        return best.Value / (double)words.Count >= orthologMinShare ? best.Key : -1;
    }).ToArray();
}

// Every ORF of >= 50 aa at every in-frame start of the genome, as (stop, gene from that start to the stop).
static IEnumerable<((string, bool, int) StopKey, string Dna, int Begin)> AllStarts(Genome genome, string kind)
{
    bool atgOnly = kind is "yeasts" or "intron-rich";
    foreach (var (id, record) in genome.Records)
        foreach (bool reverse in new[] { false, true })
        {
            var strand = genome.Strand(id, reverse);
            for (int frame = 0; frame < 3; frame++)
            {
                var starts = new List<int>();
                for (int i = frame; i + 3 <= strand.Length; i += 3)
                {
                    if (Codons.IsStop(strand, i))
                    {
                        foreach (int s in starts)
                        {
                            if ((i - s) / 3 < ZCurveGeneProfile.MinResidues) break;
                            var stopKey = reverse ? (id, true, record.Length - (i + 3)) : (id, false, i + 3);
                            yield return (stopKey, strand.Substring(s, i + 3 - s), s);
                        }
                        starts.Clear();
                    }
                    else if (Codons.IsStart(strand, i, atgOnly)) starts.Add(i);
                }
            }
        }
}

// --filtered: the coding score and the start score, fitted on annotated genomes (labels: an ORF ending at an annotated stop; the
// annotated start among its ORF's starts). The cut keeps 99% of the training genomes' annotated stops.
static Models FitModels(List<Genome> genomes, string name)
{
    var orfs = genomes.SelectMany(OrfsOf).ToList();
    var features = new double[orfs.Count][];
    Parallel.For(0, orfs.Count, i => features[i] = CodingFeatures(orfs[i]));
    var labels = orfs.Select(o => o.TrueBegin != notCoding).ToArray();
    var coding = Logistic.Fit(features, labels);
    var codingScores = Enumerable.Range(0, orfs.Count).Where(i => labels[i]).Select(i => coding.Score(features[i])).Order().ToArray();
    double cut = codingScores[(int)((1 - codingKeep) * codingScores.Length)];
    var x = new List<double[]>();
    var y = new List<bool>();
    foreach (var orf in orfs.Where(o => o.Starts.Contains(o.TrueBegin)))
        for (int n = 0; n < orf.Starts.Length; n++)
        {
            x.Add(StartFeatures(orf, n));
            y.Add(orf.Starts[n] == orf.TrueBegin);
        }
    var start = Logistic.Fit([.. x], [.. y]);
    int extra = Enumerable.Range(0, orfs.Count).Count(i => !labels[i] && coding.Score(features[i]) >= cut);
    Console.WriteLine($"  models ({name}): {genomes.Count} genomes, {orfs.Count:N0} ORFs, {labels.Count(l => l):N0} annotated stops; coding cut keeps " +
        $"{codingKeep:P0} of them with {extra / (double)labels.Count(l => l):F2} extra ORFs per gene; start model on {y.Count(v => v):N0} genes, {x.Count:N0} starts");
    return new Models(coding, cut, start);
}

// One genome's ORFs with the filters applied: which pass the coding score, and each passing ORF's starts ranked by the pooled start
// score, by the start score refit on this genome, and ranked with near-duplicates merged.
static Layer BuildLayer(Genome genome, Models models)
{
    var orfs = OrfsOf(genome);
    var kept = new bool[orfs.Count];
    Parallel.For(0, orfs.Count, i => kept[i] = models.Coding.Score(CodingFeatures(orfs[i])) >= models.Cut);
    var pooled = new int[]?[orfs.Count];
    Parallel.For(0, orfs.Count, i => { if (kept[i]) pooled[i] = Order(orfs[i], models.Start); });
    var confident = Enumerable.Range(0, orfs.Count).Where(i => kept[i] && (orfs[i].End - orfs[i].Starts[0]) / 3 - 1 >= selfMinResidues).ToList();
    bool selfTrained = confident.Count >= selfMinOrfs;
    var self = pooled;
    if (selfTrained)
    {
        var model = models.Start;
        for (int round = 0; round < selfRounds; round++)
        {
            var x = new List<double[]>();
            var y = new List<bool>();
            foreach (int i in confident)
            {
                int best = Order(orfs[i], model)[0];
                for (int n = 0; n < orfs[i].Starts.Length; n++)
                {
                    x.Add(StartFeatures(orfs[i], n));
                    y.Add(orfs[i].Starts[n] == best);
                }
            }
            model = Logistic.Fit([.. x], [.. y]);
        }
        self = new int[]?[orfs.Count];
        Parallel.For(0, orfs.Count, i => { if (kept[i]) self[i] = Order(orfs[i], model); });
    }
    var merged = new int[]?[orfs.Count];
    Parallel.For(0, orfs.Count, i => { if (kept[i]) merged[i] = Merge(orfs[i], pooled[i]!); });
    int annotated = orfs.Count(o => o.TrueBegin != notCoding);
    Console.WriteLine($"    {genome.Label}: {orfs.Count:N0} ORFs, {kept.Count(k => k):N0} pass the coding score, keeping " +
        $"{Enumerable.Range(0, orfs.Count).Count(i => kept[i] && orfs[i].TrueBegin != notCoding) / (double)Math.Max(1, annotated):P1} of {annotated:N0} annotated stops; " +
        $"start model {(selfTrained ? $"refit on {confident.Count:N0} ORFs" : $"pooled ({confident.Count} ORFs of {selfMinResidues}+ aa)")}");
    return new Layer(orfs, kept, pooled, self, merged);
}

static IEnumerable<((string, bool, int) StopKey, string Dna, int Begin)> Entries(Layer layer, bool keptOnly, Func<int, IEnumerable<int>> startsOf)
{
    for (int i = 0; i < layer.Orfs.Count; i++)
    {
        if (keptOnly && !layer.Kept[i]) continue;
        var orf = layer.Orfs[i];
        foreach (int s in startsOf(i)) yield return (orf.StopKey, orf.Strand.Substring(s, orf.End - s), s);
    }
}

// Every stop-to-stop ORF with at least one in-frame ATG/GTG/TTG leaving >= 50 aa, both strands, all frames; starts ascending (the first
// is the longest form). TrueBegin: the annotated start if a gene ends at this stop, else notCoding.
static List<Orf> OrfsOf(Genome genome)
{
    var truth = genome.Genes.ToDictionary(g => g.StopKey, g => genome.Span(g).Begin);
    var list = new List<Orf>();
    foreach (var (id, record) in genome.Records)
        foreach (bool reverse in new[] { false, true })
        {
            var strand = genome.Strand(id, reverse);
            for (int frame = 0; frame < 3; frame++)
            {
                int open = frame;
                var starts = new List<int>();
                for (int i = frame; i + 3 <= strand.Length; i += 3)
                {
                    if (Codons.IsStop(strand, i))
                    {
                        var usable = starts.Where(s => (i - s) / 3 >= ZCurveGeneProfile.MinResidues).ToArray();
                        if (usable.Length > 0)
                        {
                            var stopKey = reverse ? (id, true, record.Length - (i + 3)) : (id, false, i + 3);
                            list.Add(new Orf(stopKey, strand, open, i + 3, usable, truth.TryGetValue(stopKey, out int begin) ? begin : notCoding));
                        }
                        starts.Clear();
                        open = i + 3;
                    }
                    else if (Codons.IsStart(strand, i, false)) starts.Add(i);
                }
            }
        }
    return list;
}

// Z1 of gene_finding_check.cs: the 27 codon numbers' window means of the longest form, and ln length.
static double[] CodingFeatures(Orf orf)
{
    var gene = orf.Strand.Substring(orf.Starts[0], orf.End - orf.Starts[0]);
    var windows = ZCurveCodonProfile.FeaturesFromGene(gene, code);
    int count = windows.Length / ZCurveCodonProfile.FeatureCount;
    var features = new double[ZCurveCodonProfile.FeatureCount + 1];
    for (int w = 0; w < count; w++)
        for (int f = 0; f < ZCurveCodonProfile.FeatureCount; f++) features[f] += windows[w * ZCurveCodonProfile.FeatureCount + f] / count;
    features[^1] = Math.Log(gene.Length);
    return features;
}

// C of gene_finding_check.cs --starts, read from the strand: start codon, best match to AGGAGG in -21..-4 and its spacer, AT upstream
// and in codons 2-11, place among the ORF's starts and from its open end, ln length.
static double[] StartFeatures(Orf orf, int index)
{
    const string shineDalgarno = "AGGAGG";
    var strand = orf.Strand;
    int i = orf.Starts[index], best = 0, spacer = 0;
    for (int s = Math.Max(0, i - 21); s + shineDalgarno.Length <= i - 3; s++)
    {
        int matches = 0;
        for (int k = 0; k < shineDalgarno.Length; k++) if (strand[s + k] == shineDalgarno[k]) matches++;
        int gap = i - (s + shineDalgarno.Length);
        if (matches > best || (matches == best && Math.Abs(gap - 7) < Math.Abs(spacer - 7))) (best, spacer) = (matches, gap);
    }
    return
    [
        strand[i] == 'A' ? 1 : 0, strand[i] == 'G' ? 1 : 0, best / 6.0, best >= 5 ? 1 : 0, best >= 4 && spacer is >= 5 and <= 10 ? 1 : 0,
        AtShare(strand, i - 20, i), AtShare(strand, i + 3, Math.Min(orf.End, i + 33)),
        Math.Log(1 + (i - orf.Open) / 3.0), Math.Log(1 + index), index == 0 ? 1 : 0, Math.Log(orf.End - i),
    ];

    static double AtShare(string s, int from, int to)
    {
        (from, to) = (Math.Max(0, from), Math.Min(s.Length, to));
        int at = 0;
        for (int k = from; k < to; k++) if (s[k] is 'A' or 'T') at++;
        return to > from ? at / (double)(to - from) : 0.5;
    }
}

// The ORF's starts, best start score first.
static int[] Order(Orf orf, Logistic model) =>
    [.. Enumerable.Range(0, orf.Starts.Length).OrderByDescending(n => model.Score(StartFeatures(orf, n))).ThenBy(n => n).Select(n => orf.Starts[n])];

// Starts in the given order, dropping one whose windows nearly equal a kept start's: same side of 500 aa, lengths within 3%, mean window
// distance (1 - Score, in sd of the whitened numbers) <= 0.5.
static int[] Merge(Orf orf, int[] order)
{
    var kept = new List<(int Start, sbyte[] Profile, int Residues)>();
    foreach (int s in order)
    {
        var profile = ZCurveCodonProfile.QueryFromGene(orf.Strand.Substring(s, orf.End - s));
        int residues = (orf.End - s) / 3 - 1;
        bool duplicate = kept.Any(k => (k.Residues >= ZCurveGeneProfile.LongResidues) == (residues >= ZCurveGeneProfile.LongResidues)
            && Math.Abs(k.Residues - residues) <= mergeLengthShare * Math.Max(k.Residues, residues)
            && 1 - Pool.Score(profile, k.Profile) <= mergeDistance);
        if (!duplicate) kept.Add((s, profile, residues));
    }
    return [.. kept.Select(k => k.Start)];
}

async Task<Genome> LoadAsync(string accession, string label)
{
    if (genomeCache.TryGetValue(accession, out var cached)) return cached;
    var genome = await BvBrcAsync(accession, label);
    if (filtered) genomeCache[accession] = genome;
    return genome;
}

async Task<Genome> BvBrcAsync(string accession, string label)
{
    var records = new Dictionary<string, string>(StringComparer.Ordinal);
    using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{accession})&limit(10000)", "application/dna+fasta"))
    using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
        foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
            records[id.StartsWith("accn|", StringComparison.Ordinal) ? id[5..].TrimEnd('|') : id] = sequence.ReadToEnd().ToUpperInvariant();
    var genes = new List<Gene>();
    using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{accession}),eq(feature_type,CDS),eq(annotation,PATRIC))" +
        "&select(accession,start,end,strand)&sort(+feature_id)&limit(25000)", "application/json"))
    using (var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync()))
        foreach (var f in document.RootElement.EnumerateArray())
        {
            var record = f.TryGetProperty("accession", out var a) ? a.GetString() ?? "" : "";
            if (!records.TryGetValue(record, out var sequence)) continue;
            int start = f.GetProperty("start").GetInt32() - 1, end = f.GetProperty("end").GetInt32();
            bool reverse = f.TryGetProperty("strand", out var s) && s.GetString() == "-";
            if (start < 0 || end > sequence.Length || end <= start || (end - start) % 3 != 0) continue;
            genes.Add(new Gene(record, reverse ? start : end, reverse, ZCurveGeneProfile.CodingSequence(sequence, start, end, reverse), false));
        }
    return new Genome(label, records, Usable(genes));
}

async Task<Genome> NcbiAsync(string genomeUrl, string label)
{
    const string genomeSuffix = "_genomic.fna.gz";
    var records = new Dictionary<string, string>(StringComparer.Ordinal);
    using (var response = await SendAsync(genomeUrl, "application/octet-stream"))
    await using (var gzip = new GZipStream(await response.Content.ReadAsStreamAsync(), CompressionMode.Decompress))
    using (var reader = new StreamReader(gzip))
        foreach (var (id, description, sequence) in FastaReader.ReadRecordStreams(reader))
        {
            var bases = sequence.ReadToEnd().ToUpperInvariant();
            if (!description.Contains("mitochondri", StringComparison.OrdinalIgnoreCase)) records[id] = bases;
        }
    var attribute = new Regex(@"\[([a-z_]+)=([^\]]*)\]", RegexOptions.Compiled);
    var genes = new List<Gene>();
    using (var response = await SendAsync(genomeUrl[..^genomeSuffix.Length] + "_cds_from_genomic.fna.gz", "application/octet-stream"))
    await using (var gzip = new GZipStream(await response.Content.ReadAsStreamAsync(), CompressionMode.Decompress))
    using (var reader = new StreamReader(gzip))
        foreach (var (id, description, stream) in FastaReader.ReadRecordStreams(reader))
        {
            var dna = stream.ReadToEnd().ToUpperInvariant();
            var fields = attribute.Matches(description).GroupBy(m => m.Groups[1].Value).ToDictionary(g => g.Key, g => g.First().Groups[2].Value);
            if (fields.ContainsKey("pseudo") || fields.ContainsKey("partial") || fields.ContainsKey("exception") || !fields.TryGetValue("location", out var location)) continue;
            int cut = id.IndexOf("_cds_", StringComparison.Ordinal);
            var record = id.StartsWith("lcl|", StringComparison.Ordinal) && cut > 4 ? id[4..cut] : "";
            if (!records.ContainsKey(record) || GenBank.ParseLocation(location, out _) is not { } place) continue;
            genes.Add(new Gene(record, place.Reverse ? place.Start : place.End, place.Reverse, dna, location.Contains("join(", StringComparison.Ordinal)));
        }
    return new Genome(label, records, Usable(genes));
}

// Complete genes of >= 50 aa with no internal stop, one per stop (the longest).
static List<Gene> Usable(List<Gene> genes) => genes
    .Where(g => g.Dna.Length % 3 == 0 && ZCurveGeneProfile.Translate(g.Dna, code) is var p && p.Length >= ZCurveGeneProfile.MinResidues && !p.Contains('*'))
    .GroupBy(g => g.StopKey).Select(g => g.MaxBy(x => x.Dna.Length)!).ToList();

internal sealed record Genome(string Label, Dictionary<string, string> Records, List<Gene> Genes)
{
    private readonly Lazy<Dictionary<string, string>> reverseStrands =
        new(() => Records.ToDictionary(r => r.Key, r => ZCurveGeneProfile.CodingSequence(r.Value, 0, r.Value.Length, true)));

    public string Strand(string record, bool reverse) => reverse ? reverseStrands.Value[record] : Records[record];

    // A gene on its coding strand: [Begin, End) in that strand's coordinates, End just after the stop codon (unspliced genes only).
    public (string Strand, int Begin, int End) Span(Gene gene)
    {
        var record = Records[gene.Record];
        int end = gene.Reverse ? record.Length - gene.Stop : gene.Stop;
        return (Strand(gene.Record, gene.Reverse), end - gene.Dna.Length, end);
    }
}

internal sealed record Gene(string Record, int Stop, bool Reverse, string Dna, bool Spliced)
{
    public (string, bool, int) StopKey => (Record, Reverse, Stop);
}

// Windows of a gene of >= 500 aa counted back from its stop. Start anchoring keeps complete 333-base windows from the start and drops
// the tail; this drops the head instead (whole residues, so within one base of the stop when the leftover is odd) and puts the window
// ending at the stop first, query and stored alike, so two genes that differ only at their N-terminus line up window by window. Under
// 500 aa the 5 windows span the whole gene and the profile is returned unchanged.
internal static class StopAnchor
{
    public static sbyte[] FromGene(string dna, int residues) => residues < ZCurveGeneProfile.LongResidues
        ? ZCurveCodonProfile.QueryFromGene(dna)
        : ReverseWindows(ZCurveCodonProfile.QueryFromGene(dna[(3 * HeadResidues(residues))..]));

    public static sbyte[] FromProtein(string protein) => protein.Length < ZCurveGeneProfile.LongResidues
        ? ZCurveCodonProfile.QueryFromProtein(protein)
        : ReverseWindows(ZCurveCodonProfile.QueryFromProtein(protein[HeadResidues(protein.Length)..]));

    // The residues before the first window when windows end at the stop: half the positions-1-and-2 bases left over, rounded down.
    private static int HeadResidues(int residues)
    {
        int window = ZCurveGeneProfile.WindowOf(residues), bases = 2 * residues;
        return (bases - bases / window * window) / 2;
    }

    private static sbyte[] ReverseWindows(sbyte[] profile)
    {
        int stride = ZCurveCodonProfile.QueryStride, count = profile.Length / stride;
        var reversed = new sbyte[profile.Length];
        for (int w = 0; w < count; w++) Array.Copy(profile, w * stride, reversed, (count - 1 - w) * stride, stride);
        return reversed;
    }
}

// A stop-to-stop ORF on its coding strand: Open just after the previous in-frame stop, End just after its stop, Starts ascending.
internal sealed record Orf((string, bool, int) StopKey, string Strand, int Open, int End, int[] Starts, int TrueBegin);

internal sealed record Layer(List<Orf> Orfs, bool[] Kept, int[]?[] Pooled, int[]?[] Self, int[]?[] Merged);

internal sealed record Models(Logistic Coding, double Cut, Logistic Start);

// Class-balanced logistic regression on standardized features, Newton steps with a small ridge (as gene_finding_check.cs).
internal sealed class Logistic
{
    private const double ridge = 1e-3;
    private const int steps = 25;

    private readonly double[] mean, sd, beta;

    private Logistic(double[] mean, double[] sd, double[] beta) => (this.mean, this.sd, this.beta) = (mean, sd, beta);

    public static Logistic Fit(double[][] x, bool[] y)
    {
        int d = x[0].Length;
        var mean = Enumerable.Range(0, d).Select(j => x.Average(v => v[j])).ToArray();
        var sd = Enumerable.Range(0, d).Select(j => Math.Sqrt(x.Average(v => (v[j] - mean[j]) * (v[j] - mean[j]))) is var s && s > 0 ? s : 1).ToArray();
        int positives = y.Count(v => v);
        double positiveWeight = y.Length / (2.0 * positives), negativeWeight = y.Length / (2.0 * (y.Length - positives));
        var model = new Logistic(mean, sd, new double[d + 1]);
        for (int step = 0; step < steps; step++)
        {
            var gradient = new double[d + 1];
            var hessian = new double[d + 1, d + 1];
            for (int i = 0; i < x.Length; i++)
            {
                var z = model.Design(x[i]);
                double p = 1 / (1 + Math.Exp(-model.Linear(z))), w = y[i] ? positiveWeight : negativeWeight;
                double residual = w * ((y[i] ? 1 : 0) - p), curvature = w * p * (1 - p);
                for (int a = 0; a <= d; a++)
                {
                    gradient[a] += residual * z[a];
                    for (int b = 0; b <= d; b++) hessian[a, b] += curvature * z[a] * z[b];
                }
            }
            for (int a = 0; a <= d; a++) { gradient[a] -= ridge * model.beta[a]; hessian[a, a] += ridge; }
            var delta = Solve(hessian, gradient);
            for (int a = 0; a <= d; a++) model.beta[a] += delta[a];
            if (delta.Max(Math.Abs) < 1e-9) break;
        }
        return model;
    }

    public double Score(double[] values) => Linear(Design(values));

    private double[] Design(double[] values) => [1, .. values.Select((v, j) => (v - mean[j]) / sd[j])];

    private double Linear(double[] z)
    {
        double sum = 0;
        for (int a = 0; a < z.Length; a++) sum += beta[a] * z[a];
        return sum;
    }

    private static double[] Solve(double[,] matrix, double[] vector)
    {
        int n = vector.Length;
        var a = (double[,])matrix.Clone();
        var b = (double[])vector.Clone();
        for (int col = 0; col < n; col++)
        {
            int pivot = Enumerable.Range(col, n - col).MaxBy(r => Math.Abs(a[r, col]));
            for (int k = 0; k < n; k++) (a[col, k], a[pivot, k]) = (a[pivot, k], a[col, k]);
            (b[col], b[pivot]) = (b[pivot], b[col]);
            for (int r = col + 1; r < n; r++)
            {
                double factor = a[r, col] / a[col, col];
                for (int k = col; k < n; k++) a[r, k] -= factor * a[col, k];
                b[r] -= factor * b[col];
            }
        }
        var solution = new double[n];
        for (int r = n - 1; r >= 0; r--)
        {
            double sum = b[r];
            for (int k = r + 1; k < n; k++) sum -= a[r, k] * solution[k];
            solution[r] = sum / a[r, r];
        }
        return solution;
    }
}

internal static class Codons
{
    public static bool IsStart(string s, int i, bool atgOnly) =>
        s[i + 1] == 'T' && s[i + 2] == 'G' && (s[i] == 'A' || (!atgOnly && s[i] is 'G' or 'T'));

    public static bool IsStop(string s, int i) =>
        s[i] == 'T' && ((s[i + 1] == 'A' && s[i + 2] is 'A' or 'G') || (s[i + 1] == 'G' && s[i + 2] == 'A'));
}

// One genome's entries as ProteinSearch reads them, sorted by length so a short query reads only its 10% band. An entry is a gene from
// one start; a gene may have several entries (starts), and its score is its best entry's.
internal sealed class Pool
{
    private readonly ((string, bool, int) StopKey, sbyte[] Profile, int Residues, int Begin)[] entries;
    private readonly HashSet<(string, bool, int)> stops;
    private readonly HashSet<((string, bool, int), int)> starts;
    private readonly double band;

    private Pool(((string, bool, int), sbyte[], int, int)[] entries, double band)
    {
        this.entries = entries;
        this.band = band;
        stops = entries.Select(e => e.Item1).ToHashSet();
        starts = entries.Select(e => (e.Item1, e.Item4)).ToHashSet();
    }

    public int Count => entries.Length;

    public long Windows => entries.Sum(e => (long)e.Profile.Length / ZCurveCodonProfile.QueryStride);

    public static Pool Of(IEnumerable<((string, bool, int) StopKey, string Dna, int Begin)> genes, bool translated, bool stopAnchored = false,
        double band = ProteinSearch.LengthBand)
    {
        var list = genes.AsParallel().Select(g =>
        {
            var protein = ZCurveGeneProfile.Translate(g.Dna, ZCurveGeneProfile.standardCode);
            var profile = translated ? ZCurveCodonProfile.QueryFromProtein(protein)
                : stopAnchored ? StopAnchor.FromGene(g.Dna, protein.Length) : ZCurveCodonProfile.QueryFromGene(g.Dna);
            return (g.StopKey, profile, protein.Length, g.Begin);
        }).Where(e => e.profile.Length > 0).ToList();
        return new Pool([.. list.OrderBy(e => e.Item3).ThenBy(e => e.StopKey.Item1, StringComparer.Ordinal).ThenBy(e => e.StopKey.Item3).ThenBy(e => e.Begin)], band);
    }

    // Entries a query of this length reads under the candidate rule (its band, or every gene of >= 500 aa).
    public int Scanned(int residues) => residues < ZCurveGeneProfile.LongResidues
        ? LowerBound(residues + (int)Math.Floor(band * residues) + 1) - LowerBound(residues - (int)Math.Floor(band * residues))
        : entries.Length - LowerBound(ZCurveGeneProfile.LongResidues);

    public bool Has((string, bool, int) stopKey) => stops.Contains(stopKey);

    public bool HasStart((string, bool, int) stopKey, int begin) => starts.Contains((stopKey, begin));

    // Is the gene ending at `right` the best candidate for this query, trying each of its cuts? A gene's score is its best entry over
    // every cut, each cut with its own candidate rule.
    public (bool First, bool FirstOrTied) Rank(IEnumerable<(sbyte[] Profile, int Residues)> cuts, (string, bool, int) right)
    {
        double own = double.NegativeInfinity, best = double.NegativeInfinity;
        foreach (var (profile, residues) in cuts)
        {
            var scores = Scores(profile, residues, right);
            own = Math.Max(own, scores.Own);
            best = Math.Max(best, scores.Best);
        }
        return own > double.NegativeInfinity ? (own > best, own >= best) : (false, false);
    }

    // Why the gene ending at `right` is or isn't first for this query: first, tied, outscored (scored, another higher), or not a
    // candidate: outside the +-10% band (a query under 500 aa; Off = its nearest entry's length difference over the query's length),
    // crossed 500 aa (a long query, every entry of the gene now shorter), too few windows; or not in the pool.
    public (string Cause, double Off) Explain((sbyte[] Profile, int Residues) query, (string, bool, int) right)
    {
        if (!stops.Contains(right)) return ("not in pool", double.NaN);
        var (own, best, _) = Scores(query.Profile, query.Residues, right);
        if (own > double.NegativeInfinity) return (own > best ? "first" : own == best ? "tied" : "outscored", double.NaN);
        var mine = entries.Where(e => e.StopKey == right).ToList();
        if (query.Residues >= ZCurveGeneProfile.LongResidues)
            return (mine.Any(e => e.Residues >= ZCurveGeneProfile.LongResidues) ? "too few windows" : "crossed 500 aa", double.NaN);
        return ("outside band", mine.Min(e => Math.Abs(e.Residues - query.Residues)) / (double)query.Residues);
    }

    // The start (Begin) of the gene's best-scoring entry for this query.
    public int BestBegin((sbyte[] Profile, int Residues) query, (string, bool, int) right) => Scores(query.Profile, query.Residues, right).OwnBegin;

    // Candidate rule as ProteinSearch.CandidateRule with its bucket read.
    private (double Own, double Best, int OwnBegin) Scores(sbyte[] query, int residues, (string, bool, int) right)
    {
        int windows = query.Length / ZCurveCodonProfile.QueryStride;
        int from, to = entries.Length;
        if (residues < ZCurveGeneProfile.LongResidues)
        {
            from = LowerBound(residues - (int)Math.Floor(band * residues));
            to = LowerBound(residues + (int)Math.Floor(band * residues) + 1);
        }
        else from = LowerBound(ZCurveGeneProfile.LongResidues);
        double own = double.NegativeInfinity, best = double.NegativeInfinity;
        int ownBegin = -1;
        for (int i = from; i < to; i++)
        {
            var (stopKey, profile, length, begin) = entries[i];
            bool fits = residues >= ZCurveGeneProfile.LongResidues
                ? length >= ZCurveGeneProfile.LongResidues && profile.Length / ZCurveCodonProfile.QueryStride >= Math.Min(windows, 3)
                : Math.Abs(length - residues) <= band * residues;
            if (!fits) continue;
            double score = Score(query, profile);
            if (double.IsNaN(score)) continue;
            if (stopKey == right) { if (score > own) { own = score; ownBegin = begin; } }
            else best = Math.Max(best, score);
        }
        return (own, best, ownBegin);
    }

    public static double Score(sbyte[] query, sbyte[] stored)
    {
        int count = Math.Min(query.Length, stored.Length) / ZCurveCodonProfile.QueryStride;
        if (count == 0) return double.NaN;
        double sum = 0;
        for (int w = 0; w < count; w++)
        {
            int squared = 0, at = w * ZCurveCodonProfile.QueryStride;
            for (int f = 0; f < ZCurveCodonProfile.FeatureCount; f++)
            {
                int d = query[at + f] - stored[at + f];
                squared += d * d;
            }
            sum += Math.Sqrt(squared);
        }
        return 1 - ZCurveCodonProfile.Step * sum / count;
    }

    private int LowerBound(int residues)
    {
        int low = 0, high = entries.Length;
        while (low < high)
        {
            int mid = (low + high) / 2;
            if (entries[mid].Residues < residues) low = mid + 1; else high = mid;
        }
        return low;
    }
}
