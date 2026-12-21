#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Protein null range check (2026-12-21, the card "fix the protein null"). ProteinScoreNull bins scores on 0..1, but since W3b the codon and
// residue scores are 1 - a mean whitened distance, so the stored nulls hold every pair in bin 0. Before fixing the grid this measures, per
// layer and length bucket, read-only:
// - the real range of the null's scores: real BV-BRC proteins with a family, built as ProteinQuery.FromProtein builds them, against the genes
//   ProteinSearch.CandidateRule accepts that carry another family (the null's own rule), on a fine grid from -40 to 1;
// - where each protein's best same-family gene falls in that null (p = (k + 1) / (N + 1) over its bucket's pairs, E = p x genes scored), with
//   its own genome removed and with its genus removed.
// The sample follows ProteinNullSample (build-protein-null): stored BV-BRC genomes in md5(accession || seed) order, up to 2 proteins per
// bucket per genome, until each bucket has perBucket; the family is the stored gene's.
// Rule (fixed before the run): if in most buckets the median protein's best same-family gene, genome removed, doesn't reach p <= 0.01, E
// can't tell a homolog from noise, and protein hits stop showing p and E instead of the grid being fixed. Otherwise fix the grid.
// Run from the repo root with SEQUENCE_PLATFORM_DB set:
//   dotnet run -c Release scripts/platform-checks/protein_null_range_check.cs
const int seed = 20261121, perBucket = 15, perGenome = 2, maxGenomes = 300;
const double gridLow = -40, gridStep = 0.005;
int gridBins = (int)Math.Round((1 - gridLow) / gridStep) + 1;
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
GeneLayer[] layers = [GeneLayer.Codon, GeneLayer.Residue];
string[] tierNames = ["genome removed", "genus removed"];
int bucketCount = GeneProfiles.MaxBucket + 1;
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(5) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");
http.DefaultRequestHeaders.Accept.ParseAdd("application/json");

async Task<JsonElement> GetAsync(string url)
{
    await Task.Delay(1000);
    using var response = await http.GetAsync(url);
    response.EnsureSuccessStatusCode();
    using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync());
    return document.RootElement.Clone();
}

var taxa = new Dictionary<long, (long Source, string? Genus)>();
await using (var command = dataSource.CreateCommand("select id, source_id, tax_genus from sequence_record"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        taxa[reader.GetInt64(0)] = (reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2));

var genomes = new List<(string Genome, Dictionary<string, (long Id, string? Order)> Records)>();
await using (var command = dataSource.CreateCommand(
    "select s.accession, r.record_id, r.id, r.tax_order from sequence_source s join sequence_record r on r.source_id = s.id " +
    $"where s.provider = 'BV-BRC' and s.owner_id is null and exists (select 1 from {GeneProfiles.TableOf(GeneLayer.Residue)} g where g.sequence_id = r.id) " +
    "order by md5(s.accession || $1), r.id"))
{
    command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync())
    {
        if (genomes.Count == 0 || genomes[^1].Genome != reader.GetString(0)) genomes.Add((reader.GetString(0), new()));
        genomes[^1].Records[reader.GetString(1)] = (reader.GetInt64(2), reader.IsDBNull(3) ? null : reader.GetString(3));
    }
}

var queries = new List<Query>();
var filled = new int[bucketCount];
var picker = new Random(seed);
var watch = Stopwatch.StartNew();
foreach (var (genome, records) in genomes.Take(maxGenomes))
{
    if (filled.All(f => f >= perBucket)) break;
    var features = await GetAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{genome}),eq(feature_type,CDS)," +
        $"eq(annotation,PATRIC),ge(aa_length,{ZCurveGeneProfile.MinResidues}))&select(accession,start,end,strand,aa_length,aa_sequence_md5)&sort(+feature_id)&limit(25000)");
    var picked = features.EnumerateArray()
        .Where(f => f.TryGetProperty("aa_sequence_md5", out _) && records.ContainsKey(f.GetProperty("accession").GetString()!))
        .GroupBy(f => GeneProfiles.BucketOf(f.GetProperty("aa_length").GetInt32()))
        .Where(b => filled[b.Key] < perBucket)
        .SelectMany(b => b.OrderBy(_ => picker.Next()).Take(perGenome)).ToList();
    if (picked.Count == 0) continue;
    var proteins = new Dictionary<string, string>();
    foreach (var chunk in picked.Select(f => f.GetProperty("aa_sequence_md5").GetString()!).Distinct().Chunk(50))
        foreach (var p in (await GetAsync($"https://www.bv-brc.org/api/feature_sequence/?in(md5,({string.Join(",", chunk)}))&select(md5,sequence)&limit(1000)")).EnumerateArray())
            proteins[p.GetProperty("md5").GetString()!] = p.GetProperty("sequence").GetString()!;
    var stored = new Dictionary<long, ZCurveResidueProfile?>();
    foreach (var feature in picked)
    {
        var (id, order) = records[feature.GetProperty("accession").GetString()!];
        if (!proteins.TryGetValue(feature.GetProperty("aa_sequence_md5").GetString()!, out var protein)) continue;
        if (!stored.TryGetValue(id, out var profile)) stored[id] = profile = await GeneProfiles.ReadResidueAsync(dataSource, id);
        if (profile is null) continue;
        int start = feature.GetProperty("start").GetInt32() - 1, end = feature.GetProperty("end").GetInt32();
        bool reverse = feature.GetProperty("strand").GetString() == "-";
        int gene = Enumerable.Range(0, profile.Genes.Count).FirstOrDefault(g => profile.Genes[g].Start == start && profile.Genes[g].End == end && profile.Genes[g].Reverse == reverse, -1);
        if (gene < 0 || profile.Genes[gene].Family == ZCurveGeneProfile.NoFamily) continue;
        int code = order is not null && mycoplasmaOrders.Contains(order) ? ProteinQuery.MycoplasmaCode : ProteinQuery.StandardCode;
        ProteinQuery[] built;
        try { built = layers.Select(l => ProteinQuery.FromProtein(protein.TrimEnd('*'), code, l)).ToArray(); }
        catch (ArgumentException) { continue; }
        int bucket = GeneProfiles.BucketOf(built[0].LengthAa);
        if (filled[bucket] >= perBucket) continue;
        queries.Add(new Query(bucket, built[0].LengthAa, id, taxa[id], profile.Genes[gene],
            [ZCurveCodonProfile.QueryFromFeatures(built[0].Axes), ZCurveResidueProfile.QueryFromFeatures(built[1].Axes)],
            ProteinSearch.CandidateRule(built[0]), GeneProfiles.BucketsFor(built[0].LengthAa, ProteinSearch.LengthBand).ToHashSet()));
        filled[bucket]++;
    }
}
Console.WriteLine($"{queries.Count} proteins with a family in {watch.Elapsed.TotalMinutes:F1} min; buckets filled {filled.Count(f => f >= perBucket)} of {bucketCount}");

int GridBin(double score) => Math.Clamp((int)Math.Floor((score - gridLow) / gridStep), 0, gridBins - 1);
double GridScore(int bin) => gridLow + bin * gridStep;

int stopVotes = 0, bucketsJudged = 0;
foreach (var layer in layers)
{
    watch.Restart();
    var needed = queries.SelectMany(q => q.Buckets).Distinct().Select(b => (short)b).ToArray();
    var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
    var workers = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(() =>
    {
        var counts = Enumerable.Range(0, bucketCount).Select(_ => new long[gridBins]).ToArray();
        var scored = new long[queries.Count];
        var best = new double[queries.Count, tierNames.Length];
        for (int q = 0; q < queries.Count; q++) for (int t = 0; t < tierNames.Length; t++) best[q, t] = double.NegativeInfinity;
        var genes = Array.Empty<ZCurveGeneProfile.Gene>();
        long id = 0;
        int current = 0;
        Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
        {
            var query = queries[current];
            scored[current]++;
            if (id == query.SequenceId && gene.Start == query.Truth.Start && gene.End == query.Truth.End && gene.Reverse == query.Truth.Reverse) return;
            if (gene.Family == ZCurveGeneProfile.NoFamily) return;
            if (gene.Family != query.Truth.Family)
            {
                counts[query.Bucket][GridBin(score)]++;
                return;
            }
            var row = taxa[id];
            if (row.Source == query.Taxon.Source) return;
            if (score > best[current, 0]) best[current, 0] = score;
            if ((query.Taxon.Genus is null || row.Genus != query.Taxon.Genus) && score > best[current, 1]) best[current, 1] = score;
        };
        foreach (var (rowId, bucket, payload) in rows.GetConsumingEnumerable())
        {
            int geneCount = ZCurveGeneProfile.GeneCountOf(payload);
            if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
            id = rowId;
            for (current = 0; current < queries.Count; current++)
            {
                var query = queries[current];
                if (!query.Buckets.Contains(bucket)) continue;
                if (layer == GeneLayer.Codon) ZCurveCodonProfile.ScoreRow(payload, query.Packed[0], genes, query.Candidate, keep);
                else ZCurveResidueProfile.ScoreRow(payload, query.Packed[1], genes, query.Candidate, keep);
            }
        }
        return (counts, scored, best);
    })).ToArray();
    // Public records only, as the null is built.
    await using (var command = dataSource.CreateCommand(
        $"select g.sequence_id, g.bucket, g.payload from {GeneProfiles.TableOf(layer)} g join sequence_record r on r.id = g.sequence_id " +
        "join sequence_source s on s.id = r.source_id where g.bucket = any($1) and g.window_count > 0 and s.owner_id is null"))
    {
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(needed);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync()) rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)));
    }
    rows.CompleteAdding();
    var perWorker = await Task.WhenAll(workers);
    Console.WriteLine($"\n== {layer} layer: scoring pass {watch.Elapsed.TotalMinutes:F1} min ==");

    // Per bucket: the null's exceedance on the fine grid, its quantiles, and the same-family best hits' p and E.
    Console.WriteLine($"{"bucket",6} {"n",3} {"pairs",13} {"min",7} {"1%",7} {"50%",7} {"99%",7} {"99.9%",7} {"max",7} {">=0",7} " +
        $"{"homolog",8} {"med lg p",8} {"p<=.01",7} {"E<=.01",7} {"homolog",8} {"med lg p",8} {"p<=.01",7} {"E<=.01",7}");
    Console.WriteLine($"{"",6} {"",3} {"",13} {"",7} {"",7} {"",7} {"",7} {"",7} {"",7} {"",7} {"genome removed: score, log10 p, shares",-34} {"genus removed: the same",-34}");
    var allLog10P = new List<double>[tierNames.Length];
    for (int t = 0; t < tierNames.Length; t++) allLog10P[t] = [];
    for (int b = 0; b < bucketCount; b++)
    {
        var inBucket = Enumerable.Range(0, queries.Count).Where(q => queries[q].Bucket == b).ToList();
        if (inBucket.Count == 0) continue;
        var histogram = new long[gridBins];
        foreach (var w in perWorker) for (int i = 0; i < gridBins; i++) histogram[i] += w.counts[b][i];
        var exceed = new long[gridBins + 1];
        for (int i = gridBins - 1; i >= 0; i--) exceed[i] = exceed[i + 1] + histogram[i];
        long pairs = exceed[0];
        if (pairs == 0) continue;
        double Quantile(double share)
        {
            long target = (long)Math.Ceiling(share * pairs), seen = 0;
            for (int i = 0; i < gridBins; i++) if ((seen += histogram[i]) >= target) return GridScore(i);
            return GridScore(gridBins - 1);
        }
        int first = Array.FindIndex(histogram, h => h > 0), last = Array.FindLastIndex(histogram, h => h > 0);
        double atOrAboveZero = exceed[GridBin(0)] / (double)pairs;
        var line = $"{b,6} {inBucket.Count,3} {pairs,13:N0} {GridScore(first),7:F2} {Quantile(0.01),7:F2} {Quantile(0.5),7:F2} {Quantile(0.99),7:F2} " +
            $"{Quantile(0.999),7:F2} {GridScore(last),7:F2} {atOrAboveZero,7:P2}";
        for (int t = 0; t < tierNames.Length; t++)
        {
            var hits = inBucket.Select(q => (Q: q, Score: perWorker.Max(w => w.best[q, t]))).Where(h => !double.IsNegativeInfinity(h.Score)).ToList();
            var log10P = hits.Select(h => Math.Log10((exceed[GridBin(h.Score)] + 1.0) / (pairs + 1.0))).ToList();
            var log10E = hits.Select((h, i) => log10P[i] + Math.Log10(Math.Max(1, perWorker.Sum(w => w.scored[h.Q])))).ToList();
            allLog10P[t].AddRange(log10P);
            double medianP = Median(log10P);
            line += $" {Median(hits.Select(h => h.Score)),8:F2} {medianP,8:F2} {log10P.Count(p => p <= -2) / (double)Math.Max(1, inBucket.Count),7:P0} " +
                $"{log10E.Count(e => e <= -2) / (double)Math.Max(1, inBucket.Count),7:P0}";
            if (t == 0)
            {
                bucketsJudged++;
                if (!(medianP <= -2)) stopVotes++;
            }
        }
        Console.WriteLine(line);
    }
    for (int t = 0; t < tierNames.Length; t++)
        Console.WriteLine($"{tierNames[t]}: {allLog10P[t].Count} proteins with a same-family gene left; median log10 p {Median(allLog10P[t]):F2}; " +
            $"p <= 0.01 for {allLog10P[t].Count(p => p <= -2) / (double)Math.Max(1, allLog10P[t].Count):P1}");
    var allScores = perWorker.Select(w => w.counts).ToArray();
    long under = allScores.Sum(c => c.Sum(h => h[0])), total = allScores.Sum(c => c.Sum(h => h.Sum()));
    Console.WriteLine($"Null pairs at the grid's floor ({gridLow}): {under:N0} of {total:N0}");
}
Console.WriteLine($"\nRule: buckets (both layers) whose median protein's best same-family gene, genome removed, misses p <= 0.01: {stopVotes} of {bucketsJudged}. " +
    (stopVotes * 2 > bucketsJudged ? "STOP: E can't tell a homolog from noise; drop p and E from protein hits." : "Fix the grid."));

static double Median(IEnumerable<double> values)
{
    var sorted = values.Order().ToArray();
    return sorted.Length == 0 ? double.NaN : sorted.Length % 2 == 1 ? sorted[sorted.Length / 2] : (sorted[sorted.Length / 2 - 1] + sorted[sorted.Length / 2]) / 2;
}

record Query(int Bucket, int Residues, long SequenceId, (long Source, string? Genus) Taxon, ZCurveGeneProfile.Gene Truth, sbyte[][] Packed,
    Func<ZCurveGeneProfile.Gene, bool> Candidate, HashSet<int> Buckets);
