#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Metric catalogue check (2026-12-31): the catalogue-scale arm of the card "the learned homolog metric" (docs/platform/README.md, steps 1
// and 2 in results/README.md section 2). Does the learned metric A, a 41 x 41 quadratic form on the whitened window differences of homologs,
// still gain as a rescoring stage under the shifted score when the candidates are the whole local catalogue and the truth is the BV-BRC
// PGfam? Steps 1 and 2 ran on 64-genome corpora with an alignment truth: +3.3 on the sets the metric was chosen on, +2.2 (+0.2 to +4.1) on
// the unseen confirm64d. Catalogue scale (about 47,000 sources) was never measured; no platform code changes here.
//
// Queries: whole BV-BRC proteins, never DNA, of stored bacteria and archaea, drawn as residue_catalogue_check.cs draws (genomes in
// md5(accession + seed) order, so the first ones are that script's; up to 5 per length band from each) but only genes the catalogue gives a
// PGfam, and more genomes, because that script's 161 PGfam queries gave an interval of +-2.9 points on a +3.8 gain, too wide for a +2
// effect. --draw writes them once into a git-ignored TSV and refuses to overwrite it, so every run reads the same queries.
// Each query is the platform's own: ProteinQuery.FromProtein on the residue layer, the genes ProteinSearch.CandidateRule accepts, each stored
// row scored in place by ZCurveResidueProfile.ScoreRow, the best 200 kept with their windows (as ProteinSearch.ScoreAsync keeps them) and
// rescored with ShiftedGeneScore at its built-in settings (as ProteinSearch.Rescore does). One pass over the residue table serves every query.
//
// Arms, per tier: 0 the first pass (today's search without shifts); 1 the shifted score on the best 200 (what runs locally today, the
// baseline); 2 the same shifts with each window's distance under A (the stage the card would build); 3 A without shifts on the best 200
// (reported to say where a gain comes from, not gated). A is ProteinMomentCreditBenchmark.FamilyShifted's: both windows whitened and
// centred, multiplied by L^-1 (the Cholesky factor of the second moment of homolog differences with its off-diagonal scaled by 1 - shrink),
// distances scaled by one constant so the shift cost keeps its units; the stored genes' windows are their levels decoded, the query's are in
// double. The second moments are the three corpora's training halves' (confirm64, 64b and 64c, 18,370 differences), shrink 0.1. Nothing is
// refitted or tuned here.
// Tiers: own gene kept (the search as a user runs it; it measures exactness), species removed and genus removed (every record of the
// query's genome and of its NCBI species or genus is left out, so the right family must come from another genus: the cross-genus case).
//
// Rule fixed before the first run (the card's stop: park it if the interval reaches 0). Primary: genus-removed family top-1 over the
// reachable queries (a same-family gene is among the genes left), arm 2 against arm 1, paired, 95% interval from resampling the query
// genomes (10,000). It passes if the gain is at least +2.0 points with the interval above 0 and right gene first with the own gene kept
// (nothing outscores it, ties to it) loses at most 0.5 point. Otherwise the line is parked. The run is a verdict only with at least 1,000
// reachable genus-removed queries from at least 80 genomes (step 2's +2.2 had a half-width of 2.0 at 869 queries); fewer is reported as
// underpowered. Reported, not gated: the species-removed tier, every band and kind, arm 3, the shifted score's own gain over the first pass
// at scale, the stage's time (the card's 100 ms clause).
// Checks that void the run: the distance scale equals the benchmark's 1.0828; the library's unshifted score equals the first pass for every
// rescored gene; this file's recurrence on the platform's own distances equals the library's shifted score for each query's best gene
// (1e-9); ProteinSearch.SearchAsync, on a sample of the queries, returns the same best gene, score and candidate count as arms 0 and 1;
// the own gene is among the first pass's best 200 for at least 99% of queries.
//
// Run from the repo root with SEQUENCE_PLATFORM_DB set (never printed):
//   dotnet run -c Release scripts/platform-checks/metric_catalogue_check.cs -- --draw data/genomes/catalogue_queries/queries.tsv [--bacteria 90] [--archaea 10] [--force]
//     [--offset n] [--per-band n] [--min-aa n] [--max-aa n] [--keep-hypothetical] [--list]: since step 1 of the short-protein card, a second draw can skip the
//     first n genomes of each kind (so it shares none), keep only a length range, change the quota per band and leave out the genes of PGF_08225224, BV-BRC's
//     "hypothetical protein" family, which holds 7.7% of the first draw's queries and is no homology class (--keep-hypothetical keeps them; the first draw did).
//     --list prints the genomes it would take, with no network, and writes nothing.
//   dotnet run -c Release scripts/platform-checks/metric_catalogue_check.cs -- --run data/genomes/catalogue_queries/queries.tsv <moment.csv,...> [output.csv] [--limit n] [--searches n] [--no-time]
const int seed = 20261105, resamples = 10_000, shortlist = ShiftedGeneScore.RescoreTop, maxShift = ShiftedGeneScore.Range, hypotheticalFamily = 8225224;
const int width = ZCurveResidueProfile.FeatureCount, stride = ZCurveResidueProfile.QueryStride, shifts = 2 * maxShift + 1;
const int genomesNeeded = 80, reachableNeeded = 1_000, timedQueries = 40;
const double shrink = 0.1, distanceScale = 1.0828, gainNeeded = 2.0, exactLossAllowed = 0.5;
string[] bandNames = ["50-99 aa", "100-166 aa", "167-332 aa", "333-499 aa", "500+ aa"];
string[] tierNames = ["own gene kept", "species removed", "genus removed"];
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
static int BandOf(int residues) => residues < 100 ? 0 : residues < 167 ? 1 : residues < 333 ? 2 : residues < 500 ? 3 : 4;
string Option(string name, string fallback)
{
    int at = Array.IndexOf(args, name);
    return at >= 0 && at + 1 < args.Length ? args[at + 1] : fallback;
}

if (args.Length < 2 || args[0] is not ("--draw" or "--run") || (args[0] == "--run" && args.Length < 3))
{
    Console.WriteLine("usage: --draw <queries.tsv> [--bacteria n] [--archaea n] [--offset n] [--per-band n] [--min-aa n] [--max-aa n] [--keep-hypothetical] [--list] [--force] | " +
        "--run <queries.tsv> <moment.csv,...> [output.csv] [--limit n] [--searches n] [--no-time]");
    return 1;
}
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

if (args[0] == "--draw")
{
    string target = args[1];
    bool list = args.Contains("--list");
    if (!list && File.Exists(target) && !args.Contains("--force"))
    {
        Console.WriteLine($"{target} exists: the queries stay as drawn; --force draws them again.");
        return 1;
    }
    var counts = new[] { ("bacterium", int.Parse(Option("--bacteria", "90"))), ("archaeon", int.Parse(Option("--archaea", "10"))) };
    int offset = int.Parse(Option("--offset", "0")), perBand = int.Parse(Option("--per-band", "5"));
    int minAa = int.Parse(Option("--min-aa", ZCurveGeneProfile.MinResidues.ToString(CultureInfo.InvariantCulture))), maxAa = int.Parse(Option("--max-aa", "100000"));
    bool keepHypothetical = args.Contains("--keep-hypothetical");
    if (!list) File.WriteAllText(target, "");
    using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(5) };
    http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");
    http.DefaultRequestHeaders.Accept.ParseAdd("application/json");

    async Task<JsonElement> GetAsync(string url)
    {
        for (int attempt = 1; ; attempt++)
        {
            await Task.Delay(1000);
            try
            {
                using var response = await http.GetAsync(url);
                response.EnsureSuccessStatusCode();
                using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync());
                return document.RootElement.Clone();
            }
            catch (Exception e) when (e is HttpRequestException or TaskCanceledException && attempt < 4)
            {
                Console.WriteLine($"  request failed ({e.Message}), retrying");
                await Task.Delay(TimeSpan.FromSeconds(5 * attempt));
            }
        }
    }

    var residueTable = GeneProfiles.TableOf(GeneLayer.Residue);
    int drawn = 0, genomesDrawn = 0, refused = 0, failed = 0;
    var perBandDrawn = new int[bandNames.Length];
    foreach (var (kind, count) in counts)
    {
        var samples = new List<(string Genome, long Id, string Record, string? Order)>();
        await using (var command = dataSource.CreateCommand(
            "select s.accession, r.id, r.record_id, r.tax_order from sequence_record r join sequence_source s on s.id = r.source_id " +
            "where r.kind = $1 and s.provider = 'BV-BRC' and s.owner_id is null and s.accession in (" +
            "  select s2.accession from sequence_source s2 join sequence_record r2 on r2.source_id = s2.id " +
            $"  join {residueTable} g on g.sequence_id = r2.id and g.bucket = 0 " +
            "  where r2.kind = $1 and s2.provider = 'BV-BRC' and s2.owner_id is null group by s2.accession order by md5(s2.accession || $2) limit $3 offset $4) and exists (" +
            $"  select 1 from {residueTable} g where g.sequence_id = r.id)"))
        {
            command.Parameters.AddWithValue(kind);
            command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
            command.Parameters.AddWithValue(count);
            command.Parameters.AddWithValue(offset);
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                samples.Add((reader.GetString(0), reader.GetInt64(1), reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3)));
        }
        if (list)
        {
            foreach (var accession in samples.Select(s => s.Genome).Distinct()) Console.WriteLine($"{kind}\t{accession}");
            continue;
        }

        foreach (var genome in samples.GroupBy(s => s.Genome))
        {
            try
            {
                var records = genome.ToDictionary(s => s.Record);
                var features = await GetAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{genome.Key}),eq(feature_type,CDS)," +
                    $"eq(annotation,PATRIC),ge(aa_length,{minAa}),le(aa_length,{maxAa}))&select(accession,start,end,strand,aa_length,aa_sequence_md5)&sort(+feature_id)&limit(25000)");
                var picker = new Random(seed);
                var picked = features.EnumerateArray()
                    .Where(f => f.TryGetProperty("aa_sequence_md5", out _) && records.ContainsKey(f.GetProperty("accession").GetString()!))
                    .GroupBy(f => BandOf(f.GetProperty("aa_length").GetInt32()))
                    .SelectMany(band => band.OrderBy(_ => picker.Next()).Take(3 * perBand)).ToList();
                if (picked.Count == 0) continue;
                var proteins = new Dictionary<string, string>();
                foreach (var chunk in picked.Select(f => f.GetProperty("aa_sequence_md5").GetString()!).Distinct().Chunk(50))
                    foreach (var p in (await GetAsync($"https://www.bv-brc.org/api/feature_sequence/?in(md5,({string.Join(",", chunk)}))&select(md5,sequence)&limit(1000)")).EnumerateArray())
                        proteins[p.GetProperty("md5").GetString()!] = p.GetProperty("sequence").GetString()!;

                var taken = new int[bandNames.Length];
                var profiles = new Dictionary<long, ZCurveResidueProfile?>();
                var drawnLines = new List<string>();
                foreach (var feature in picked)
                {
                    var record = records[feature.GetProperty("accession").GetString()!];
                    if (!proteins.TryGetValue(feature.GetProperty("aa_sequence_md5").GetString()!, out var protein) || protein.TrimEnd('*').Contains('*')) continue;
                    protein = protein.TrimEnd('*');
                    if (protein.Length < minAa || protein.Length > maxAa) continue;
                    int band = BandOf(protein.Length);
                    if (taken[band] == perBand) continue;
                    if (!profiles.TryGetValue(record.Id, out var profile))
                        profiles[record.Id] = profile = await GeneProfiles.ReadResidueAsync(dataSource, record.Id);
                    int start = feature.GetProperty("start").GetInt32() - 1, end = feature.GetProperty("end").GetInt32();
                    bool reverse = feature.GetProperty("strand").GetString() == "-";
                    int gene = profile is null ? -1 : IndexOf(profile.Genes, start, end, reverse);
                    if (gene < 0 || profile!.Genes[gene].Family == ZCurveGeneProfile.NoFamily || (!keepHypothetical && profile.Genes[gene].Family == hypotheticalFamily)) continue;
                    int geneticCode = record.Order is not null && mycoplasmaOrders.Contains(record.Order) ? ProteinQuery.MycoplasmaCode : ProteinQuery.StandardCode;
                    try
                    {
                        ProteinQuery.FromProtein(protein, geneticCode, GeneLayer.Residue);
                    }
                    catch (ArgumentException)
                    {
                        refused++;
                        continue;
                    }
                    drawnLines.Add(FormattableString.Invariant($"{kind}\t{genome.Key}\t{record.Id}\t{start}\t{end}\t{(reverse ? 1 : 0)}\t{geneticCode}\t{protein.Length}\t{profile.Genes[gene].Family}\t{protein}"));
                    taken[band]++;
                    perBandDrawn[band]++;
                }
                File.AppendAllLines(target, drawnLines);
                drawn += drawnLines.Count;
                genomesDrawn++;
                Console.WriteLine($"{kind} {genome.Key}: {string.Join(" / ", taken)} proteins by band ({drawn} so far)");
            }
            catch (Exception e) when (e is HttpRequestException or TaskCanceledException or InvalidOperationException)
            {
                failed++;
                Console.WriteLine($"{kind} {genome.Key}: left out ({e.Message})");
            }
        }
    }
    if (list) return 0;
    Console.WriteLine($"{drawn} proteins from {genomesDrawn} genomes ({string.Join(" / ", perBandDrawn)} by band), {refused} refused as queries, {failed} genomes left out; written to {target}.");
    return 0;
}

static int IndexOf(IReadOnlyList<ZCurveGeneProfile.Gene> genes, int start, int end, bool reverse) =>
    Enumerable.Range(0, genes.Count).FirstOrDefault(g => genes[g].Start == start && genes[g].End == end && genes[g].Reverse == reverse, -1);

string queryFile = args[1];
var momentFiles = args.Length > 2 ? args[2].Split(',') : [];
var output = args.Length > 3 && !args[3].StartsWith("--") ? args[3] : "MetricCatalogue_Check.csv";
int limit = int.Parse(Option("--limit", "0")), searchesPerBand = int.Parse(Option("--searches", "2"));
bool timing = !args.Contains("--no-time");
var watch = Stopwatch.StartNew();

var taxa = new Dictionary<long, Taxon>();
await using (var command = dataSource.CreateCommand(
    "select r.id, r.source_id, r.tax_species, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        taxa[reader.GetInt64(0)] = new Taxon(reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3),
            reader.GetString(4));

var moment = Metric.Pool(momentFiles, out long fitted);
var factor = Metric.Factor(moment, shrink);
double norm = Metric.Norm(moment, factor);
var scale = ZCurveResidueProfile.Scale.ToArray();
var mean = ZCurveResidueProfile.Mean.ToArray();
var ones = Enumerable.Repeat(1.0, width).ToArray();
Console.WriteLine($"metric fitted on {fitted:N0} window differences of {momentFiles.Length} sets, shrink {shrink}; distance scale {norm:0.0000} (the benchmark's {distanceScale})");

var queries = new List<Query>();
var storedGenes = new Dictionary<long, ZCurveResidueProfile?>();
int gone = 0, moved = 0, notQueries = 0;
foreach (var fields in File.ReadLines(queryFile).Where(l => l.Length > 0).Select(l => l.Split('\t')))
{
    long id = long.Parse(fields[2], CultureInfo.InvariantCulture);
    int start = int.Parse(fields[3], CultureInfo.InvariantCulture), end = int.Parse(fields[4], CultureInfo.InvariantCulture);
    bool reverse = fields[5] == "1";
    int geneticCode = int.Parse(fields[6], CultureInfo.InvariantCulture), family = int.Parse(fields[8], CultureInfo.InvariantCulture);
    string protein = fields[9];
    if (!taxa.TryGetValue(id, out var taxon)) { gone++; continue; }
    if (!storedGenes.TryGetValue(id, out var profile)) storedGenes[id] = profile = await GeneProfiles.ReadResidueAsync(dataSource, id);
    int gene = profile is null ? -1 : IndexOf(profile.Genes, start, end, reverse);
    if (gene < 0) { gone++; continue; }
    if (profile!.Genes[gene].Family != family) { moved++; continue; }
    ProteinQuery asked;
    try
    {
        asked = ProteinQuery.FromProtein(protein, geneticCode, GeneLayer.Residue);
    }
    catch (ArgumentException)
    {
        notQueries++;
        continue;
    }
    queries.Add(new Query(fields[0], BandOf(protein.Length), protein, geneticCode, id, taxon, profile.Genes[gene], ZCurveResidueProfile.QueryFromFeatures(asked.Axes),
        ProteinSearch.CandidateRule(asked), GeneProfiles.BucketsFor(protein.Length, ProteinSearch.LengthBand).ToHashSet(),
        [true, taxon.Species is not null, taxon.Genus is not null]));
}
if (limit > 0 && queries.Count > limit) queries = queries.Take(limit).ToList();
Console.WriteLine($"{queries.Count} queries from {queries.Select(q => q.Taxon.Accession).Distinct().Count()} genomes ({string.Join(" / ", Enumerable.Range(0, bandNames.Length).Select(b => queries.Count(q => q.Band == b)))} by band); " +
    $"{gone} left out because their gene is gone, {moved} because its PGfam changed, {notQueries} refused as queries");

bool Allowed(Query query, Taxon candidate, int tier) => tier switch
{
    0 => true,
    1 => candidate.Source != query.Taxon.Source && (candidate.Species is null || candidate.Species != query.Taxon.Species),
    _ => candidate.Source != query.Taxon.Source && (candidate.Genus is null || candidate.Genus != query.Taxon.Genus),
};

// One pass over the residue rows in the buckets the queries need. Every worker sees every row and keeps its own queries' shortlists, so no
// shortlist is merged and none is held eight times.
var lists = queries.Select(_ => Enumerable.Range(0, tierNames.Length).Select(_ => new Shortlist()).ToArray()).ToArray();
async Task PassAsync()
{
    var needed = queries.SelectMany(q => q.Buckets).Distinct().Select(b => (short)b).ToArray();
    int workerCount = Environment.ProcessorCount;
    var mine = Enumerable.Range(0, workerCount).Select(w => Enumerable.Range(0, queries.Count).Where(q => q % workerCount == w).ToArray()).ToArray();
    var queues = Enumerable.Range(0, workerCount).Select(_ => new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(64)).ToArray();
    var failures = new ConcurrentBag<Exception>();
    var workers = Enumerable.Range(0, workerCount).Select(w => Task.Run(() =>
    {
        var genes = Array.Empty<ZCurveGeneProfile.Gene>();
        long id = 0;
        Taxon candidate = null!;
        int q = 0, payloadAt = 0;
        byte[] row = [];
        var wanted = mine[w].SelectMany(i => queries[i].Buckets).ToHashSet();
        Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
        {
            var query = queries[q];
            var hit = new Hit(id, gene.Start, gene.End, gene.Reverse, gene.Chromosome, gene.Family, score);
            sbyte[]? levels = null;
            for (int t = 0; t < tierNames.Length; t++)
            {
                if (!query.Applies[t] || !Allowed(query, candidate, t)) continue;
                var list = lists[q][t];
                list.Scored++;
                if (gene.Family == query.Truth.Family) list.SameFamily++;
                if (list.Heap.Count >= shortlist && list.Heap.TryPeek(out _, out var worst) && Order.WorseFirst.Compare(hit, worst) <= 0) continue;
                levels ??= ZCurveResidueProfile.QueryFromStored(row.AsSpan(payloadAt + gene.FirstWindow * ZCurveResidueProfile.WindowBytes,
                    gene.WindowCount * ZCurveResidueProfile.WindowBytes));
                var kept = new Entry(hit, levels);
                if (list.Heap.Count < shortlist) list.Heap.Enqueue(kept, hit);
                else list.Heap.EnqueueDequeue(kept, hit);
            }
        };
        foreach (var (rowId, bucket, payload) in queues[w].GetConsumingEnumerable())
        {
            if (!failures.IsEmpty || !wanted.Contains(bucket) || !taxa.TryGetValue(rowId, out candidate!)) continue;
            try
            {
                int geneCount = ZCurveGeneProfile.GeneCountOf(payload);
                if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
                payloadAt = ZCurveResidueProfile.PayloadOffsetOf(payload, genes.AsSpan(0, geneCount));
                (id, row) = (rowId, payload);
                foreach (int i in mine[w])
                {
                    if (!queries[i].Buckets.Contains(bucket)) continue;
                    q = i;
                    ZCurveResidueProfile.ScoreRow(payload, queries[i].Packed, genes, queries[i].Candidate, keep);
                }
            }
            catch (Exception e)
            {
                failures.Add(e);
            }
        }
    })).ToArray();

    long rowsRead = 0;
    try
    {
        await using var command = dataSource.CreateCommand(
            $"select sequence_id, bucket, payload from {GeneProfiles.TableOf(GeneLayer.Residue)} where bucket = any($1) and window_count > 0");
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(needed);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync() && failures.IsEmpty)
        {
            var item = (reader.GetInt64(0), (int)reader.GetInt16(1), reader.GetFieldValue<byte[]>(2));
            foreach (var queue in queues) queue.Add(item);
            if (++rowsRead % 200_000 == 0) Console.WriteLine($"  {rowsRead:N0} rows read, {watch.Elapsed.TotalSeconds:F0} s");
        }
    }
    finally
    {
        foreach (var queue in queues) queue.CompleteAdding();
    }
    await Task.WhenAll(workers);
    if (!failures.IsEmpty) throw new AggregateException(failures);
    Console.WriteLine($"scoring pass: {rowsRead:N0} rows, {watch.Elapsed.TotalSeconds:F0} s since the start");
}
await PassAsync();

// Per query and tier: the shortlist ordered best first, each arm's score for each gene on it, and the winner of each arm.
Outcome Evaluate(int q)
{
    var query = queries[q];
    var outcome = new Outcome();
    var letters = ProteinQuery.Letters(query.Protein);
    string code = query.GeneticCode == ProteinQuery.MycoplasmaCode ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode;
    var atShifts = ShiftedGeneScore.AtShifts(letters, maxShift, code);
    var unshifted = atShifts[maxShift];
    int windows = unshifted.Length / stride;
    var scorer = new ShiftedGeneScore(maxShift, windows);
    var asked = new double[shifts][];
    for (int s = 0; s < shifts; s++)
        asked[s] = Metric.Transform(Metric.Centre(ZCurveResidueProfile.FeaturesFromProtein(ShiftedGeneScore.Shifted(letters, s - maxShift), null, code), scale, mean), ones, factor);
    var table = new double[windows * shifts];
    var platformTable = new double[windows * shifts];
    var decoded = new Dictionary<sbyte[], double[]>(ReferenceEqualityComparer.Instance);
    for (int t = 0; t < tierNames.Length; t++)
    {
        outcome.Applies[t] = query.Applies[t];
        if (!query.Applies[t]) continue;
        var list = lists[q][t];
        outcome.Reachable[t] = list.SameFamily > 0;
        var ordered = list.Heap.UnorderedItems.Select(x => x.Element).OrderByDescending(e => e.Hit, Order.WorseFirst).ToArray();
        var scores = Enumerable.Range(0, Outcome.Arms).Select(_ => new double[ordered.Length]).ToArray();
        for (int i = 0; i < ordered.Length; i++)
        {
            var stored = ordered[i].Windows;
            double first = ordered[i].Hit.Score;
            scores[0][i] = first;
            int common = ShiftedGeneScore.CommonWindows(unshifted, stored);
            if (common == 0)
            {
                // ProteinSearch.Rescore leaves such a gene as it was.
                scores[1][i] = first;
                scores[2][i] = scores[3][i] = double.NegativeInfinity;
                continue;
            }
            scorer.Measure(atShifts, stored, common);
            if (scorer.Unshifted() != first) outcome.LibraryOff = true;
            scores[1][i] = scorer.Score();
            if (!decoded.TryGetValue(stored, out var transformed)) decoded[stored] = transformed = Metric.Transform(Metric.Decode(stored), ones, factor);
            for (int w = 0; w < common; w++)
                for (int s = 0; s < shifts; s++)
                {
                    var window = asked[s];
                    double squared = 0;
                    for (int f = 0; f < width; f++)
                    {
                        double d = window[w * width + f] - transformed[w * width + f];
                        squared += d * d;
                    }
                    table[w * shifts + s] = norm * Math.Sqrt(squared);
                }
            scores[2][i] = Metric.Programme(table, common, shifts, ShiftedGeneScore.PerResidue);
            double plain = 0;
            for (int w = 0; w < common; w++) plain += table[w * shifts + maxShift];
            scores[3][i] = 1 - plain / common;

            if (t == 0 && i == 0)
            {
                // This file's recurrence on the platform's own distances must give the library's shifted score.
                for (int w = 0; w < common; w++)
                    for (int s = 0; s < shifts; s++)
                    {
                        var level = atShifts[s];
                        int codonSquared = 0, residueSquared = 0;
                        for (int f = 0; f < ZCurveResidueProfile.CodonCount; f++)
                        {
                            int d = level[w * stride + f] - stored[w * stride + f];
                            codonSquared += d * d;
                        }
                        for (int n = 0; n < ZCurveResidueProfile.ResidueCount; n++)
                        {
                            int d = level[w * stride + ZCurveResidueProfile.ResidueLane + n] - stored[w * stride + ZCurveResidueProfile.ResidueLane + n];
                            residueSquared += d * d;
                        }
                        platformTable[w * shifts + s] = Math.Sqrt(ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep * codonSquared
                            + ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep * residueSquared);
                    }
                if (Math.Abs(Metric.Programme(platformTable, common, shifts, ShiftedGeneScore.PerResidue) - scores[1][i]) > 1e-9) outcome.ProgrammeOff = true;
            }
        }

        var winners = Enumerable.Range(0, Outcome.Arms).Select(arm => WinnerOf(ordered, scores[arm])).ToArray();
        for (int arm = 0; arm < Outcome.Arms; arm++)
            outcome.FamilyFirst[t][arm] = winners[arm] >= 0 && ordered[winners[arm]].Hit.Family == query.Truth.Family;
        if (t != 0) continue;
        int own = Array.FindIndex(ordered, e => e.Hit.Id == query.SequenceId && e.Hit.Start == query.Truth.Start && e.Hit.End == query.Truth.End
            && e.Hit.Reverse == query.Truth.Reverse);
        outcome.OwnInShortlist = own >= 0;
        outcome.Scored0 = list.Scored;
        if (winners[0] >= 0) outcome.Top0 = ordered[winners[0]].Hit;
        if (winners[1] >= 0) outcome.Top1 = ordered[winners[1]].Hit with { Score = scores[1][winners[1]] };
        for (int arm = 0; arm < Outcome.Arms; arm++)
        {
            // Right gene first: nothing outscores the own gene, ties to it.
            outcome.Exact[arm] = own >= 0 && Enumerable.Range(0, ordered.Length).All(i => i == own || !(scores[arm][i] > scores[arm][own]));
            outcome.FamilyFirst[0][arm] |= outcome.Exact[arm];
        }
    }
    return outcome;
}

// The gene an arm puts first, by the platform's own order on the arm's scores (ProteinSearch's worseFirst); -1 if no score counts.
static int WinnerOf(Entry[] ordered, double[] armScores)
{
    int best = -1;
    for (int i = 0; i < ordered.Length; i++)
    {
        if (double.IsNaN(armScores[i]) || double.IsNegativeInfinity(armScores[i])) continue;
        if (best < 0 || Order.WorseFirst.Compare(ordered[i].Hit with { Score = armScores[i] }, ordered[best].Hit with { Score = armScores[best] }) > 0) best = i;
    }
    return best;
}

var outcomes = new Outcome[queries.Count];
Parallel.For(0, queries.Count, q => outcomes[q] = Evaluate(q));
Console.WriteLine($"arms scored, {watch.Elapsed.TotalSeconds:F0} s since the start");

// ProteinSearch.SearchAsync end to end on a sample, against this file's arms 0 and 1 for the same queries.
var voids = new List<string>();
if (Math.Abs(norm - distanceScale) > 0.0005) voids.Add($"the distance scale is {norm:0.0000}, not the benchmark's {distanceScale}");
if (outcomes.Any(o => o.LibraryOff)) voids.Add($"the library's unshifted score differs from the first pass for {outcomes.Count(o => o.LibraryOff)} queries");
if (outcomes.Any(o => o.ProgrammeOff)) voids.Add($"this file's recurrence differs from the library's shifted score for {outcomes.Count(o => o.ProgrammeOff)} queries");
double ownShare = outcomes.Count(o => o.OwnInShortlist) / (double)Math.Max(1, outcomes.Length);
if (ownShare < 0.99) voids.Add($"the own gene is among the first pass's best 200 for {ownShare:P1} of the queries");
var sample = new List<int>();
foreach (int band in Enumerable.Range(0, bandNames.Length))
{
    var inBand = Enumerable.Range(0, queries.Count).Where(i => queries[i].Band == band).ToList();
    for (int k = 1; k <= searchesPerBand && inBand.Count > 0; k++) sample.Add(inBand[Math.Min(inBand.Count - 1, k * inBand.Count / (searchesPerBand + 1))]);
}
int searchOff = 0;
foreach (int i in sample.Distinct())
{
    var query = queries[i];
    var asked = ProteinQuery.FromProtein(query.Protein, query.GeneticCode, GeneLayer.Residue);
    var plain = await ProteinSearch.SearchAsync(dataSource, asked, top: 1);
    var shiftedSearch = await ProteinSearch.SearchAsync(dataSource, asked, top: 1, protein: query.Protein);
    var o = outcomes[i];
    bool same0 = plain.Hits.Count == 1 && plain.Hits[0].SequenceId == o.Top0.Id && plain.Hits[0].GeneStart == o.Top0.Start && plain.Hits[0].GeneEnd == o.Top0.End
        && plain.Hits[0].Reverse == o.Top0.Reverse && plain.Hits[0].Score == o.Top0.Score && plain.Candidates == o.Scored0;
    bool same1 = shiftedSearch.Hits.Count == 1 && shiftedSearch.Hits[0].SequenceId == o.Top1.Id && shiftedSearch.Hits[0].GeneStart == o.Top1.Start
        && shiftedSearch.Hits[0].GeneEnd == o.Top1.End && shiftedSearch.Hits[0].Reverse == o.Top1.Reverse && Math.Abs(shiftedSearch.Hits[0].Score - o.Top1.Score) < 1e-12;
    if (!same0 || !same1) searchOff++;
    Console.WriteLine($"  search check {bandNames[query.Band]} {query.Protein.Length} aa: first pass {(same0 ? "same" : "DIFFERENT")}, shifted {(same1 ? "same" : "DIFFERENT")}" +
        $" ({plain.Candidates:N0} candidates against {o.Scored0:N0})");
}
if (searchOff > 0) voids.Add($"ProteinSearch.SearchAsync differs from the arms for {searchOff} of {sample.Distinct().Count()} queries");

// The stage's time, one query at a time: the platform's rescoring against the metric's stage, on tier 0's shortlists.
var timings = new List<(double Platform, double Recut, double Added)>();
if (timing)
{
    var pool = Enumerable.Range(0, queries.Count).Where(i => lists[i][0].Heap.Count > 0).ToList();
    int take = Math.Min(timedQueries, pool.Count);
    var picked = Enumerable.Range(0, take).Select(k => pool[k * pool.Count / take]).ToList();
    for (int round = 0; round < 2; round++)
        foreach (int i in picked)
        {
            var query = queries[i];
            var letters = ProteinQuery.Letters(query.Protein);
            string code = query.GeneticCode == ProteinQuery.MycoplasmaCode ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode;
            var ordered = lists[i][0].Heap.UnorderedItems.Select(x => x.Element).OrderByDescending(e => e.Hit, Order.WorseFirst).ToArray();
            var clock = Stopwatch.StartNew();
            var atShifts = ShiftedGeneScore.AtShifts(letters, maxShift, code);
            var unshifted = atShifts[maxShift];
            var scorer = new ShiftedGeneScore(maxShift, unshifted.Length / stride);
            foreach (var e in ordered)
            {
                int common = ShiftedGeneScore.CommonWindows(unshifted, e.Windows);
                if (common == 0) continue;
                scorer.Measure(atShifts, e.Windows, common);
                scorer.Score();
            }
            double platform = clock.Elapsed.TotalMilliseconds;
            clock.Restart();
            var asked = new double[shifts][];
            for (int s = 0; s < shifts; s++)
                asked[s] = Metric.Transform(Metric.Centre(ZCurveResidueProfile.FeaturesFromProtein(ShiftedGeneScore.Shifted(letters, s - maxShift), null, code), scale, mean), ones, factor);
            double recut = clock.Elapsed.TotalMilliseconds;
            clock.Restart();
            var table = new double[(unshifted.Length / stride) * shifts];
            foreach (var e in ordered)
            {
                int common = ShiftedGeneScore.CommonWindows(unshifted, e.Windows);
                if (common == 0) continue;
                var transformed = Metric.Transform(Metric.Decode(e.Windows), ones, factor);
                for (int w = 0; w < common; w++)
                    for (int s = 0; s < shifts; s++)
                    {
                        double squared = 0;
                        for (int f = 0; f < width; f++)
                        {
                            double d = asked[s][w * width + f] - transformed[w * width + f];
                            squared += d * d;
                        }
                        table[w * shifts + s] = norm * Math.Sqrt(squared);
                    }
                Metric.Programme(table, common, shifts, ShiftedGeneScore.PerResidue);
            }
            if (round == 1) timings.Add((platform, recut, clock.Elapsed.TotalMilliseconds));
        }
}

static double Median(IEnumerable<double> values)
{
    var sorted = values.Order().ToArray();
    return sorted.Length == 0 ? double.NaN : sorted.Length % 2 == 1 ? sorted[sorted.Length / 2] : (sorted[sorted.Length / 2 - 1] + sorted[sorted.Length / 2]) / 2;
}
string Percent(int part, int whole) => whole == 0 ? "" : (100.0 * part / whole).ToString("F1", CultureInfo.InvariantCulture);
string Points(double value) => double.IsNaN(value) ? "" : value.ToString("+0.0;-0.0;+0.0", CultureInfo.InvariantCulture);

// Paired difference of two arms in points, with the query genomes resampled with replacement.
(double Delta, double Low, double High) Paired(List<int> cell, Func<int, int, bool> hit, int a, int b)
{
    var byGenome = cell.GroupBy(i => queries[i].Taxon.Accession).Select(g => (Count: g.Count(), Change: g.Sum(i => (hit(i, a) ? 1 : 0) - (hit(i, b) ? 1 : 0)))).ToArray();
    if (byGenome.Length == 0) return (double.NaN, double.NaN, double.NaN);
    double delta = 100.0 * byGenome.Sum(x => x.Change) / byGenome.Sum(x => x.Count);
    var random = new Random(seed);
    var draws = new double[resamples];
    for (int r = 0; r < resamples; r++)
    {
        int count = 0, change = 0;
        for (int i = 0; i < byGenome.Length; i++)
        {
            var (c, d) = byGenome[random.Next(byGenome.Length)];
            count += c;
            change += d;
        }
        draws[r] = count == 0 ? 0 : 100.0 * change / count;
    }
    Array.Sort(draws);
    return (delta, draws[(int)(0.025 * resamples)], draws[(int)(0.975 * resamples) - 1]);
}

var groups = new List<(string Name, Func<Query, bool> Has)> { ("all", _ => true) };
for (int band = 0; band < bandNames.Length; band++)
{
    int b = band;
    groups.Add((bandNames[b], q => q.Band == b));
}
foreach (var kind in queries.Select(q => q.Kind).Distinct().Order())
    groups.Add((kind, q => q.Kind == kind));

var lines = new List<string>
{
    "Measure,Group,Tier,Queries,Reachable,First pass,Shifted,Shifted + A,A no shifts,A minus shifted,CI low,CI high,Shifted minus first pass,CI low,CI high",
};
var ranking = Enumerable.Range(0, queries.Count).ToList();
foreach (int tier in new[] { 2, 1 })
    foreach (var (name, has) in groups)
    {
        var cell = ranking.Where(i => outcomes[i].Applies[tier] && has(queries[i])).ToList();
        var reachable = cell.Where(i => outcomes[i].Reachable[tier]).ToList();
        if (reachable.Count == 0) continue;
        bool Family(int i, int arm) => outcomes[i].FamilyFirst[tier][arm];
        var plusA = reachable.Count >= 30 ? Paired(reachable, Family, 2, 1) : (double.NaN, double.NaN, double.NaN);
        var shiftedGain = reachable.Count >= 30 ? Paired(reachable, Family, 1, 0) : (double.NaN, double.NaN, double.NaN);
        lines.Add(string.Join(",", "family top-1 %", name, tierNames[tier], cell.Count, reachable.Count,
            string.Join(",", Enumerable.Range(0, Outcome.Arms).Select(arm => Percent(reachable.Count(i => Family(i, arm)), reachable.Count))),
            Points(plusA.Item1), Points(plusA.Item2), Points(plusA.Item3), Points(shiftedGain.Item1), Points(shiftedGain.Item2), Points(shiftedGain.Item3)));
    }
foreach (var (name, has) in groups)
{
    var cell = ranking.Where(i => has(queries[i])).ToList();
    if (cell.Count == 0) continue;
    bool Exact(int i, int arm) => outcomes[i].Exact[arm];
    bool Family(int i, int arm) => outcomes[i].FamilyFirst[0][arm];
    foreach (var (measure, hit) in new (string, Func<int, int, bool>)[] { ("right gene first %", Exact), ("right family first %", Family) })
    {
        var plusA = cell.Count >= 30 ? Paired(cell, hit, 2, 1) : (double.NaN, double.NaN, double.NaN);
        var shiftedGain = cell.Count >= 30 ? Paired(cell, hit, 1, 0) : (double.NaN, double.NaN, double.NaN);
        lines.Add(string.Join(",", measure, name, tierNames[0], cell.Count, "",
            string.Join(",", Enumerable.Range(0, Outcome.Arms).Select(arm => Percent(cell.Count(i => hit(i, arm)), cell.Count))),
            Points(plusA.Item1), Points(plusA.Item2), Points(plusA.Item3), Points(shiftedGain.Item1), Points(shiftedGain.Item2), Points(shiftedGain.Item3)));
    }
}
if (timings.Count > 0)
{
    double platform = Median(timings.Select(t => t.Platform)), recut = Median(timings.Select(t => t.Recut)), added = Median(timings.Select(t => t.Added));
    lines.Add(string.Join(",", "stage time ms (median)", "all", tierNames[0], timings.Count, "", $"platform rescoring {platform:F1}", $"A recut {recut:F1}", $"A rest {added:F1}",
        $"A with its own recut {recut + added:F1}", $"A sharing the recut {added:F1}", "", "", "", "", ""));
    Console.WriteLine($"stage time over {timings.Count} queries (one at a time, {shortlist} genes): the platform's rescoring {platform:F1} ms; the metric's stage {added:F1} ms " +
        $"without its own recut of the query, {recut + added:F1} ms with it (the card's clause: at most 100 ms added)");
}

var primary = Enumerable.Range(0, queries.Count).Where(i => outcomes[i].Applies[2] && outcomes[i].Reachable[2]).ToList();
int primaryGenomes = primary.Select(i => queries[i].Taxon.Accession).Distinct().Count();
var gain = Paired(primary, (i, arm) => outcomes[i].FamilyFirst[2][arm], 2, 1);
var exact = Paired(Enumerable.Range(0, queries.Count).ToList(), (i, arm) => outcomes[i].Exact[arm], 2, 1);
bool powered = primary.Count >= reachableNeeded && primaryGenomes >= genomesNeeded;
bool passes = gain.Delta >= gainNeeded && gain.Low > 0 && exact.Delta >= -exactLossAllowed;
lines.Add("");
lines.Add($"Primary: genus-removed family top-1, shifted + A against shifted, {primary.Count} reachable queries from {primaryGenomes} genomes: " +
    $"{Points(gain.Delta)} points (95% CI {Points(gain.Low)} to {Points(gain.High)}); right gene first with the own gene kept {Points(exact.Delta)} " +
    $"({Points(exact.Low)} to {Points(exact.High)}).");
lines.Add($"Rule: pass if >= +{gainNeeded:0.0} points with the CI above 0 and right gene first loses <= {exactLossAllowed} point; needs >= {reachableNeeded:N0} reachable queries from " +
    $">= {genomesNeeded} genomes: " + (voids.Count > 0 ? "RUN VOID: " + string.Join("; ", voids)
        : !powered ? "UNDERPOWERED, no verdict"
        : passes ? "PASSES: the build can be costed" : "PARKED: the gain at catalogue scale does not meet the rule"));
File.WriteAllLines(output, lines);
Console.WriteLine(string.Join(Environment.NewLine, lines));

var queryLines = new List<string> { "Kind,Genome,Record,Band,Residues,Family,genus reachable,genus first/shifted/shifted+A/A,species reachable,species first/shifted/shifted+A/A,own gene exact first/shifted/shifted+A/A,own in best 200" };
for (int i = 0; i < queries.Count; i++)
{
    var q = queries[i];
    var o = outcomes[i];
    string Bits(IEnumerable<bool> bits) => string.Concat(bits.Select(b => b ? '1' : '0'));
    queryLines.Add(string.Join(",", q.Kind, q.Taxon.Accession, q.SequenceId, bandNames[q.Band], q.Truth.Residues, q.Truth.Family,
        o.Applies[2] ? (o.Reachable[2] ? "1" : "0") : "", o.Applies[2] ? Bits(o.FamilyFirst[2]) : "", o.Applies[1] ? (o.Reachable[1] ? "1" : "0") : "", o.Applies[1] ? Bits(o.FamilyFirst[1]) : "",
        Bits(o.Exact), o.OwnInShortlist ? "1" : "0"));
}
File.WriteAllLines(Path.ChangeExtension(output, ".queries.csv"), queryLines);
Console.WriteLine($"done in {watch.Elapsed.TotalMinutes:F1} min");
return voids.Count > 0 ? 2 : 0;

record Taxon(long Source, string? Species, string? Genus, string Accession);

record Query(string Kind, int Band, string Protein, int GeneticCode, long SequenceId, Taxon Taxon, ZCurveGeneProfile.Gene Truth, sbyte[] Packed,
    Func<ZCurveGeneProfile.Gene, bool> Candidate, HashSet<int> Buckets, bool[] Applies);

readonly record struct Hit(long Id, int Start, int End, bool Reverse, int Chromosome, int Family, double Score);

readonly record struct Entry(Hit Hit, sbyte[] Windows);

// ProteinSearch's order: a lower score is worse, then (on a tie) the later record and gene, so the kept shortlist is the same whichever
// worker scored what.
static class Order
{
    public static readonly Comparer<Hit> WorseFirst = Comparer<Hit>.Create((a, b) =>
    {
        int byScore = a.Score.CompareTo(b.Score);
        if (byScore != 0) return byScore;
        int byRecord = b.Id.CompareTo(a.Id);
        if (byRecord != 0) return byRecord;
        int bySequence = b.Chromosome.CompareTo(a.Chromosome);
        return bySequence != 0 ? bySequence : b.Start.CompareTo(a.Start);
    });
}

sealed class Shortlist
{
    public readonly PriorityQueue<Entry, Hit> Heap = new(Order.WorseFirst);
    public int SameFamily;
    public long Scored;
}

sealed class Outcome
{
    public const int Arms = 4;
    public bool[] Applies = new bool[3];
    public bool[] Reachable = new bool[3];
    public bool[][] FamilyFirst = [new bool[Arms], new bool[Arms], new bool[Arms]];
    public bool[] Exact = new bool[Arms];
    public bool OwnInShortlist, LibraryOff, ProgrammeOff;
    public Hit Top0, Top1;
    public long Scored0;
}

// FamilyEvolution's and FamilyShifted's metric (SequenceAnaliseTests/ProteinMomentCreditBenchmark.*), copied: the check above that the distance
// scale equals the benchmark's is what says the copy agrees.
static class Metric
{
    private const int width = ZCurveResidueProfile.FeatureCount, stride = ZCurveResidueProfile.QueryStride;

    // The second moments FamilyFit wrote (first line "count,n", then width rows of width numbers), pooled by their counts.
    public static double[] Pool(string[] files, out long total)
    {
        var pooled = new double[width * width];
        total = 0;
        foreach (var file in files)
        {
            var lines = File.ReadAllLines(file);
            long count = long.Parse(lines[0].Split(',')[1], CultureInfo.InvariantCulture);
            for (int i = 0; i < width; i++)
            {
                var row = lines[1 + i].Split(',');
                for (int j = 0; j < width; j++) pooled[i * width + j] += count * double.Parse(row[j], CultureInfo.InvariantCulture);
            }
            total += count;
        }
        for (int k = 0; k < pooled.Length; k++) pooled[k] /= total;
        return pooled;
    }

    // The Cholesky factor L (row-major) of the second-moment matrix with its off-diagonal scaled by (1 - shrink).
    public static double[] Factor(double[] moment, double shrink)
    {
        var l = new double[width * width];
        for (int i = 0; i < width; i++)
            for (int j = 0; j <= i; j++)
            {
                double sum = i == j ? moment[i * width + i] * (1 + 1e-9) : (1 - shrink) * moment[i * width + j];
                for (int k = 0; k < j; k++) sum -= l[i * width + k] * l[j * width + k];
                if (i == j)
                {
                    if (sum <= 0) throw new InvalidOperationException($"the covariance of homolog differences is not positive definite at number {i}");
                    l[i * width + i] = Math.Sqrt(sum);
                }
                else l[i * width + j] = sum / l[j * width + j];
            }
        return l;
    }

    // The factor that puts A's distances on today's scale: homolog pairs' mean squared distance under A is the trace of S'^-1 M, under today's
    // weights the trace of M.
    public static double Norm(double[] moment, double[] l)
    {
        var inverse = new double[width * width];
        for (int c = 0; c < width; c++)
            for (int i = c; i < width; i++)
            {
                double sum = i == c ? 1 : 0;
                for (int k = c; k < i; k++) sum -= l[i * width + k] * inverse[k * width + c];
                inverse[i * width + c] = sum / l[i * width + i];
            }
        double traceM = 0, traceSM = 0;
        for (int i = 0; i < width; i++) traceM += moment[i * width + i];
        for (int i = 0; i < width; i++)
            for (int j = 0; j < width; j++)
            {
                double entry = 0;
                for (int k = Math.Max(i, j); k < width; k++) entry += inverse[k * width + i] * inverse[k * width + j];
                traceSM += entry * moment[i * width + j];
            }
        return Math.Sqrt(traceM / traceSM);
    }

    // Every window multiplied by `scale`, then by L^-1, so that squared distance is d' S'^-1 d.
    public static double[] Transform(double[] features, double[] scale, double[] l)
    {
        var result = new double[features.Length];
        for (int w = 0; w < features.Length / width; w++)
            for (int i = 0; i < width; i++)
            {
                double sum = scale[i] * features[w * width + i];
                for (int k = 0; k < i; k++) sum -= l[i * width + k] * result[w * width + k];
                result[w * width + i] = sum / l[i * width + i];
            }
        return result;
    }

    // Features whitened and centred, as the stored levels are before they are rounded.
    public static double[] Centre(double[] features, double[] scale, double[] mean)
    {
        var centred = new double[features.Length];
        for (int k = 0; k < features.Length; k++) centred[k] = scale[k % width] * features[k] - mean[k % width];
        return centred;
    }

    // A stored row's levels in query layout as whitened, centred numbers (level times its step), 41 a window.
    public static double[] Decode(sbyte[] row)
    {
        int windows = row.Length / stride;
        var decoded = new double[windows * width];
        for (int w = 0; w < windows; w++)
        {
            for (int f = 0; f < ZCurveResidueProfile.CodonCount; f++) decoded[w * width + f] = row[w * stride + f] * ZCurveResidueProfile.CodonStep;
            for (int i = 0; i < ZCurveResidueProfile.ResidueCount; i++)
                decoded[w * width + ZCurveResidueProfile.CodonCount + i] = row[w * stride + ZCurveResidueProfile.ResidueLane + i] * ZCurveResidueProfile.ResidueStep;
        }
        return decoded;
    }

    // ShiftedGeneScore.Score with every shift allowed (step 1), a free first window and `perResidue` a residue of change: 1 minus the least
    // total of the windows' distances and their shift costs, per window.
    public static double Programme(double[] table, int windows, int shifts, double perResidue)
    {
        var best = new double[shifts];
        var up = new double[shifts];
        var down = new double[shifts];
        for (int s = 0; s < shifts; s++) best[s] = table[s];
        for (int w = 1; w < windows; w++)
        {
            double rising = double.PositiveInfinity, falling = double.PositiveInfinity;
            for (int s = 0; s < shifts; s++)
            {
                rising = Math.Min(best[s], rising + perResidue);
                up[s] = rising;
            }
            for (int s = shifts - 1; s >= 0; s--)
            {
                falling = Math.Min(best[s], falling + perResidue);
                down[s] = falling;
            }
            for (int s = 0; s < shifts; s++) best[s] = table[w * shifts + s] + Math.Min(up[s], down[s]);
        }
        return 1 - best.Min() / windows;
    }
}
