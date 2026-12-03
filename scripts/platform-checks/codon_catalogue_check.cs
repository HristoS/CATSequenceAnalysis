#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Codon catalogue check (W3b phase 5, 2026-12-03): the codon gene layer (gene_profile_codon, 27 int8 numbers per window) against the
// classic one (gene_profile) on the whole local catalogue, before ProteinSearch:Layer switches. Paired: every query is scored on both
// layers in the same way. Queries: protein_homolog_check.cs's selection unchanged (whole BV-BRC proteins as BV-BRC serves them, never
// DNA, up to 5 per length band from each of 6 bacteria, 2 archaea, 2 plasmids, 3 viruses, seed 20261105), on today's catalogue. Each
// query is compared as ProteinSearch compares it (from 500 aa with the long genes, below that with the genes within 10% of its length),
// with axes from the protein alone (uniform codon weights, the record's genetic code).
// Measured per layer:
// - right gene first: the query's own gene outscored by no other gene (rank = 1 + genes scoring strictly higher), every query;
// - right gene or a stand-in first: outscored by no gene other than stand-ins, genes of the same length (residues) and the same PGfam
//   (or both without one) in a record of the query's genome, species or genus. A protein can't choose between such near-identical
//   congeneric genes (the first run's long-band losses were all of this kind, results/README.md section 2), so the stop rule reads this;
//   the strict measure is reported beside it;
// - family top-1 / top-10 per exclusion tier (gene, genome, species, genus removed), as protein_homolog_check.cs, PGfam queries only;
// - the genus-removed family top-1 difference, codon minus classic, with a 95% interval from resampling the query genomes (10,000);
// - ProteinSearch.SearchAsync end to end on each layer, 3 queries per band, after one warm-up search per layer: median seconds.
// Rule (plan, W3b phase 5; the gain is reported, not a gate, by the author's decision of 2026-11-25): stop (nothing switched) if right
// gene or a stand-in first drops more than 1 point in any band, or the median search time is over 1.5x classic's. Revised 2026-12-03 by
// the author from "right gene first", which the first run failed by 1 and 2 proteins in the two long bands, each beaten by a stand-in.
// Per query (second file, <output>.queries.csv): each layer's own-gene score and the best other gene (record, place, family, residues,
// score, and whether it shares the query's genome, species or genus), to tell a near-identical sister gene from an unrelated one.
// Args: output path (default CodonCatalogue_Check.csv), then optionally --no-timing.
const int seed = 20261105, perBand = 5, topK = 10, timedPerBand = 3, resamples = 10_000;
string[] bandNames = ["50-99 aa", "100-166 aa", "167-332 aa", "333-499 aa", "500+ aa"];
string[] tierNames = ["gene", "genome", "species", "genus"];
string[] layerNames = ["classic", "codon"];
static int BandOf(int residues) => residues < 100 ? 0 : residues < 167 ? 1 : residues < 333 ? 2 : residues < 500 ? 3 : 4;
var genomesPerKind = new Dictionary<string, int> { ["bacterium"] = 6, ["archaeon"] = 2, ["plasmid"] = 2, ["virus"] = 3 };
string[] mycoplasmaOrders = { "Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales" };
var output = args.Length > 0 && !args[0].StartsWith("--") ? args[0] : "CodonCatalogue_Check.csv";
bool timing = !args.Contains("--no-timing");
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

var taxa = new Dictionary<long, Taxon>();
await using (var command = dataSource.CreateCommand(
    "select r.id, r.source_id, r.tax_species, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        taxa[reader.GetInt64(0)] = new Taxon(reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3),
            reader.GetString(4));

// Query selection: protein_homolog_check.cs unchanged, plus the same gene's codon profile and both truths' own scores.
var queries = new List<Query>();
int noCodon = 0;
foreach (var (kind, count) in genomesPerKind)
{
    var samples = new List<(string Genome, long Id, string Record, string? Order)>();
    await using (var command = dataSource.CreateCommand(
        "select s.accession, r.id, r.record_id, r.tax_order from sequence_record r join sequence_source s on s.id = r.source_id " +
        "where r.kind = $1 and s.provider = 'BV-BRC' and s.owner_id is null and s.accession in (" +
        "  select s2.accession from sequence_source s2 join sequence_record r2 on r2.source_id = s2.id " +
        "  join gene_profile g on g.sequence_id = r2.id and g.bucket = 0 " +
        "  where r2.kind = $1 group by s2.accession order by md5(s2.accession || $2) limit $3) and exists (" +
        "  select 1 from gene_profile g where g.sequence_id = r.id)"))
    {
        command.Parameters.AddWithValue(kind);
        command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
        command.Parameters.AddWithValue(count);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync())
            samples.Add((reader.GetString(0), reader.GetInt64(1), reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3)));
    }

    foreach (var genome in samples.GroupBy(s => s.Genome))
    {
        var records = genome.ToDictionary(s => s.Record);
        var features = await GetAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{genome.Key}),eq(feature_type,CDS)," +
            $"eq(annotation,PATRIC),ge(aa_length,{ZCurveGeneProfile.MinResidues}))&select(accession,start,end,strand,aa_length,aa_sequence_md5)&sort(+feature_id)&limit(25000)");
        var picker = new Random(seed);
        var picked = features.EnumerateArray()
            .Where(f => f.TryGetProperty("aa_sequence_md5", out _) && records.ContainsKey(f.GetProperty("accession").GetString()!))
            .GroupBy(f => BandOf(f.GetProperty("aa_length").GetInt32()))
            .SelectMany(band => band.OrderBy(_ => picker.Next()).Take(2 * perBand)).ToList();
        if (picked.Count == 0) continue;
        var proteins = new Dictionary<string, string>();
        foreach (var chunk in picked.Select(f => f.GetProperty("aa_sequence_md5").GetString()!).Distinct().Chunk(50))
            foreach (var p in (await GetAsync($"https://www.bv-brc.org/api/feature_sequence/?in(md5,({string.Join(",", chunk)}))&select(md5,sequence)&limit(1000)")).EnumerateArray())
                proteins[p.GetProperty("md5").GetString()!] = p.GetProperty("sequence").GetString()!;
        var taken = new int[bandNames.Length];
        var profiles = new Dictionary<long, (ZCurveGeneProfile Classic, ZCurveCodonProfile? Codon)>();
        foreach (var feature in picked)
        {
            var record = records[feature.GetProperty("accession").GetString()!];
            if (!proteins.TryGetValue(feature.GetProperty("aa_sequence_md5").GetString()!, out var protein) || protein.TrimEnd('*').Contains('*')) continue;
            protein = protein.TrimEnd('*');
            if (protein.Length < ZCurveGeneProfile.MinResidues) continue;
            int band = BandOf(protein.Length);
            if (taken[band] == perBand) continue;
            if (!profiles.TryGetValue(record.Id, out var profile))
                profiles[record.Id] = profile = ((await GeneProfiles.ReadAsync(dataSource, record.Id))!, await GeneProfiles.ReadCodonAsync(dataSource, record.Id));
            int start = feature.GetProperty("start").GetInt32() - 1, end = feature.GetProperty("end").GetInt32();
            bool reverse = feature.GetProperty("strand").GetString() == "-";
            int gene = IndexOf(profile.Classic.Genes, start, end, reverse);
            if (gene < 0) continue;
            int codonGene = profile.Codon is null ? -1 : IndexOf(profile.Codon.Genes, start, end, reverse);
            if (codonGene < 0)
            {
                // The selection stays protein_homolog_check.cs's; a query the codon layer lacks is counted and left out of both arms.
                noCodon++;
                continue;
            }
            bool mycoplasma = record.Order is not null && mycoplasmaOrders.Contains(record.Order);
            var code = mycoplasma ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode;
            var classicAxes = ZCurveGeneProfile.QueryFromProtein(protein, null, code);
            var codonQuery = ZCurveCodonProfile.QueryFromProtein(protein, null, code);
            queries.Add(new Query(kind, band, protein, mycoplasma ? ProteinQuery.MycoplasmaCode : ProteinQuery.StandardCode, record.Id, taxa[record.Id],
                profile.Classic.Genes[gene], classicAxes, codonQuery,
                [profile.Classic.Score(classicAxes, gene), profile.Codon!.Score(codonQuery, codonGene)],
                GeneProfiles.BucketsFor(protein.Length, ProteinSearch.LengthBand).ToHashSet()));
            taken[band]++;
        }
        Console.WriteLine($"{kind} {genome.Key}: {string.Join(" / ", taken)} proteins by band");
    }
}
Console.WriteLine($"{queries.Count} proteins, {queries.Count(q => q.Truth.Family != ZCurveGeneProfile.NoFamily)} with a PGfam; " +
    $"{noCodon} left out because the codon layer lacks their gene.");

static int IndexOf(IReadOnlyList<ZCurveGeneProfile.Gene> genes, int start, int end, bool reverse) =>
    Enumerable.Range(0, genes.Count).FirstOrDefault(g => genes[g].Start == start && genes[g].End == end && genes[g].Reverse == reverse, -1);

bool Kept(Query query, Taxon candidate, int tier) => tier switch
{
    0 => true,
    1 => candidate.Source != query.Taxon.Source,
    2 => candidate.Source != query.Taxon.Source && (candidate.Species is null || candidate.Species != query.Taxon.Species),
    _ => candidate.Source != query.Taxon.Source && (candidate.Genus is null || candidate.Genus != query.Taxon.Genus),
};
bool StandIn(Query query, Taxon candidate, ZCurveGeneProfile.Gene gene) => gene.Residues == query.Truth.Residues && gene.Family == query.Truth.Family
    && (candidate.Source == query.Taxon.Source || (query.Taxon.Species is not null && candidate.Species == query.Taxon.Species)
        || (query.Taxon.Genus is not null && candidate.Genus == query.Taxon.Genus));
bool TierApplies(Query query, int tier) => tier switch { 2 => query.Taxon.Species is not null, 3 => query.Taxon.Genus is not null, _ => true };
bool Comparable(Query query, ZCurveGeneProfile.Gene gene) => query.Protein.Length >= ZCurveGeneProfile.LongResidues
    ? gene.Residues >= ZCurveGeneProfile.LongResidues
    : gene.Residues < ZCurveGeneProfile.LongResidues && Math.Abs(gene.Residues - query.Protein.Length) <= ProteinSearch.LengthBand * query.Protein.Length;

// One pass over a layer's rows in the buckets the queries need, scored on every core. Per query: genes outscoring its own gene, the best
// other gene, and per tier the same-family count and the top 10 families, its own gene left out.
async Task<QueryTally[][]> PassAsync(int layer)
{
    var needed = queries.SelectMany(q => q.Buckets).Distinct().Select(b => (short)b).ToArray();
    var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
    var watch = Stopwatch.StartNew();
    var workers = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(() =>
    {
        var tallies = queries.Select(_ => new QueryTally(tierNames.Length)).ToArray();
        foreach (var (id, bucket, payload) in rows.GetConsumingEnumerable())
        {
            var candidate = taxa[id];
            IReadOnlyList<ZCurveGeneProfile.Gene> genes;
            Func<int, int, double> score;
            if (layer == 0)
            {
                var profile = ZCurveGeneProfile.FromBinary(payload);
                (genes, score) = (profile.Genes, (q, g) => profile.Score(queries[q].ClassicAxes, g));
            }
            else
            {
                var profile = ZCurveCodonProfile.FromBinary(payload);
                (genes, score) = (profile.Genes, (q, g) => profile.Score(queries[q].CodonQuery, g));
            }
            for (int q = 0; q < queries.Count; q++)
            {
                var query = queries[q];
                if (!query.Buckets.Contains(bucket)) continue;
                for (int g = 0; g < genes.Count; g++)
                {
                    var gene = genes[g];
                    if (!Comparable(query, gene) || (id == query.SequenceId && gene.Start == query.Truth.Start && gene.End == query.Truth.End && gene.Reverse == query.Truth.Reverse)) continue;
                    double s = score(q, g);
                    if (s > query.TruthScores[layer])
                    {
                        tallies[q].Higher++;
                        if (!StandIn(query, candidate, gene)) tallies[q].HigherNotStandIn++;
                    }
                    if (s > tallies[q].BestScore) (tallies[q].BestScore, tallies[q].BestId, tallies[q].BestGene) = (s, id, gene);
                    if (query.Truth.Family == ZCurveGeneProfile.NoFamily) continue;
                    for (int t = 0; t < tierNames.Length; t++)
                    {
                        if (!Kept(query, candidate, t)) continue;
                        var tally = tallies[q].Tiers[t];
                        if (gene.Family == query.Truth.Family) tally.SameFamily++;
                        if (tally.Top.Count < topK) tally.Top.Enqueue(gene.Family, s);
                        else if (tally.Top.TryPeek(out _, out double lowest) && s > lowest) tally.Top.EnqueueDequeue(gene.Family, s);
                    }
                }
            }
        }
        return tallies;
    })).ToArray();
    await using (var command = dataSource.CreateCommand(
        $"select sequence_id, bucket, payload from {(layer == 0 ? "gene_profile" : "gene_profile_codon")} where bucket = any($1) and window_count > 0"))
    {
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(needed);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync()) rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)));
    }
    rows.CompleteAdding();
    var perWorker = await Task.WhenAll(workers);
    Console.WriteLine($"{layerNames[layer]} scoring pass: {watch.Elapsed.TotalSeconds:F0} s.");
    return perWorker;
}

// Per layer and query: right gene first, the best other gene, and per tier whether a same-family gene was left, top-1 and top-10.
var exact = new bool[2][];
var standInFirst = new bool[2][];
var best = new QueryTally[2][];
var families = new (bool Reachable, bool Top1, bool Top10)?[2][][];
for (int layer = 0; layer < 2; layer++)
{
    var perWorker = await PassAsync(layer);
    exact[layer] = new bool[queries.Count];
    standInFirst[layer] = new bool[queries.Count];
    best[layer] = new QueryTally[queries.Count];
    families[layer] = new (bool, bool, bool)?[queries.Count][];
    for (int q = 0; q < queries.Count; q++)
    {
        exact[layer][q] = perWorker.Sum(w => w[q].Higher) == 0;
        standInFirst[layer][q] = perWorker.Sum(w => w[q].HigherNotStandIn) == 0;
        best[layer][q] = perWorker.Select(w => w[q]).MaxBy(t => t.BestScore)!;
        families[layer][q] = new (bool, bool, bool)?[tierNames.Length];
        if (queries[q].Truth.Family == ZCurveGeneProfile.NoFamily) continue;
        for (int t = 0; t < tierNames.Length; t++)
        {
            if (!TierApplies(queries[q], t)) continue;
            var merged = perWorker.SelectMany(w => w[q].Tiers[t].Top.UnorderedItems).OrderByDescending(e => e.Priority).Take(topK).ToList();
            int family = queries[q].Truth.Family;
            families[layer][q][t] = (perWorker.Sum(w => w[q].Tiers[t].SameFamily) > 0, merged.Count > 0 && merged[0].Element == family,
                merged.Any(e => e.Element == family));
        }
    }
}

// Per query: both layers' own-gene score and best other gene.
string Place(ZCurveGeneProfile.Gene gene) => $"{gene.Chromosome}:{gene.Start}-{gene.End}{(gene.Reverse ? "-" : "+")}";
string Shared(Query query, long id) => taxa[id].Source == query.Taxon.Source ? "genome"
    : query.Taxon.Species is not null && taxa[id].Species == query.Taxon.Species ? "species"
    : query.Taxon.Genus is not null && taxa[id].Genus == query.Taxon.Genus ? "genus" : "none";
var queryLines = new List<string> { "Band,Kind,Genome,Record,Gene,Residues,Family," + string.Join(",", layerNames.Select(l =>
    $"{l} first,{l} first or stand-in,{l} own score,{l} best other score,{l} margin,{l} best other record,{l} best other gene,{l} best other residues,{l} best other family,{l} best other shares")) };
for (int q = 0; q < queries.Count; q++)
{
    var query = queries[q];
    var cells = new List<string> { bandNames[query.Band], query.Kind, query.Taxon.Accession, query.SequenceId.ToString(CultureInfo.InvariantCulture), Place(query.Truth),
        query.Truth.Residues.ToString(CultureInfo.InvariantCulture), query.Truth.Family.ToString(CultureInfo.InvariantCulture) };
    for (int layer = 0; layer < 2; layer++)
    {
        var other = best[layer][q];
        bool any = !double.IsNegativeInfinity(other.BestScore);
        cells.AddRange([exact[layer][q] ? "yes" : "no", standInFirst[layer][q] ? "yes" : "no", query.TruthScores[layer].ToString("F5", CultureInfo.InvariantCulture),
            any ? other.BestScore.ToString("F5", CultureInfo.InvariantCulture) : "", any ? (query.TruthScores[layer] - other.BestScore).ToString("F5", CultureInfo.InvariantCulture) : "",
            any ? other.BestId.ToString(CultureInfo.InvariantCulture) : "", any ? Place(other.BestGene) : "", any ? other.BestGene.Residues.ToString(CultureInfo.InvariantCulture) : "",
            any ? other.BestGene.Family.ToString(CultureInfo.InvariantCulture) : "", any ? Shared(query, other.BestId) : ""]);
    }
    queryLines.Add(string.Join(",", cells));
}
File.WriteAllLines(Path.ChangeExtension(output, ".queries.csv"), queryLines);

// The API's path on each layer: one warm-up search per layer dropped, then the same queries on both layers, the first layer alternating so
// that neither always runs on the other's warmed cache.
var timings = new List<(int Band, double[] Seconds)>();
if (timing)
    for (int layer = 0; layer < 2; layer++)
        await ProteinSearch.SearchAsync(dataSource, ProteinQuery.FromProtein(queries[0].Protein, queries[0].GeneticCode, (GeneLayer)layer), top: 50);
foreach (var band in queries.GroupBy(q => q.Band).OrderBy(b => b.Key).Where(_ => timing))
    foreach (var query in band.Take(timedPerBand))
    {
        var seconds = new double[2];
        foreach (int layer in timings.Count % 2 == 0 ? new[] { 0, 1 } : new[] { 1, 0 })
        {
            var watch = Stopwatch.StartNew();
            await ProteinSearch.SearchAsync(dataSource, ProteinQuery.FromProtein(query.Protein, query.GeneticCode, (GeneLayer)layer), top: 50);
            seconds[layer] = watch.Elapsed.TotalSeconds;
        }
        timings.Add((band.Key, seconds));
        Console.WriteLine($"  {bandNames[band.Key]} {query.Protein.Length} aa: classic {seconds[0]:F2} s, codon {seconds[1]:F2} s");
    }

static double Median(IEnumerable<double> values)
{
    var sorted = values.Order().ToArray();
    return sorted.Length == 0 ? double.NaN : sorted.Length % 2 == 1 ? sorted[sorted.Length / 2] : (sorted[sorted.Length / 2 - 1] + sorted[sorted.Length / 2]) / 2;
}
string Percent(int part, int whole) => whole == 0 ? "" : (100.0 * part / whole).ToString("F1", CultureInfo.InvariantCulture);
string Number(double value) => value.ToString("F3", CultureInfo.InvariantCulture);

var lines = new List<string> { "Measure,Band,Tier,Proteins,Reachable,Classic,Codon,Codon minus classic,CI low,CI high" };
var bandsAndAll = Enumerable.Range(0, bandNames.Length).Append(-1).ToList();
var stops = new List<string>();
foreach (var (measure, hits, gates) in new[] { ("right gene first %", exact, false), ("right gene or a stand-in first %", standInFirst, true) })
    foreach (int band in bandsAndAll)
    {
        var cell = Enumerable.Range(0, queries.Count).Where(q => band < 0 || queries[q].Band == band).ToList();
        if (cell.Count == 0) continue;
        int classicHits = cell.Count(q => hits[0][q]), codonHits = cell.Count(q => hits[1][q]);
        double change = 100.0 * (codonHits - classicHits) / cell.Count;
        if (gates && band >= 0 && change < -1) stops.Add($"right gene or a stand-in first {change:F1} points in {bandNames[band]}");
        lines.Add(string.Join(",", measure, band < 0 ? "all" : bandNames[band], "", cell.Count, "",
            Percent(classicHits, cell.Count), Percent(codonHits, cell.Count), change.ToString("F1", CultureInfo.InvariantCulture), "", ""));
    }
foreach (int band in bandsAndAll)
    for (int t = 0; t < tierNames.Length; t++)
    {
        // Reachability is the same on both layers (same genes, same families); the codon arm's is used.
        var cell = Enumerable.Range(0, queries.Count).Where(q => families[1][q][t] is not null && (band < 0 || queries[q].Band == band)).ToList();
        if (cell.Count == 0) continue;
        var reachable = cell.Where(q => families[1][q][t]!.Value.Reachable).ToList();
        foreach (var (measure, pick) in new (string, Func<(bool Reachable, bool Top1, bool Top10), bool>)[] { ("family top-1 %", f => f.Top1), ("family top-10 %", f => f.Top10) })
        {
            int classic = reachable.Count(q => pick(families[0][q][t]!.Value)), codon = reachable.Count(q => pick(families[1][q][t]!.Value));
            string low = "", high = "";
            if (band < 0 && t == 3 && measure == "family top-1 %") (low, high) = Interval(reachable);
            lines.Add(string.Join(",", measure, band < 0 ? "all" : bandNames[band], tierNames[t], cell.Count, reachable.Count,
                Percent(classic, reachable.Count), Percent(codon, reachable.Count),
                reachable.Count == 0 ? "" : (100.0 * (codon - classic) / reachable.Count).ToString("F1", CultureInfo.InvariantCulture), low, high));
        }
    }

// The genus-removed family top-1 difference, resampling the query genomes with replacement.
(string Low, string High) Interval(List<int> reachable)
{
    var byGenome = reachable.GroupBy(q => queries[q].Taxon.Accession)
        .Select(g => (Count: g.Count(), Change: g.Sum(q => (families[1][q][3]!.Value.Top1 ? 1 : 0) - (families[0][q][3]!.Value.Top1 ? 1 : 0)))).ToArray();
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
    return (draws[(int)(0.025 * resamples)].ToString("F1", CultureInfo.InvariantCulture), draws[(int)(0.975 * resamples) - 1].ToString("F1", CultureInfo.InvariantCulture));
}

foreach (int band in bandsAndAll)
{
    var cell = timings.Where(t => band < 0 || t.Band == band).ToList();
    if (cell.Count == 0) continue;
    double classic = Median(cell.Select(t => t.Seconds[0])), codon = Median(cell.Select(t => t.Seconds[1]));
    if (band < 0 && codon > 1.5 * classic) stops.Add($"median search time {codon / classic:F2}x classic");
    lines.Add(string.Join(",", "median search s", band < 0 ? "all" : bandNames[band], "", cell.Count, "", Number(classic), Number(codon),
        (codon / classic).ToString("F2", CultureInfo.InvariantCulture) + "x", "", ""));
}
lines.Add("");
lines.Add("Rule: stop if right gene or a stand-in first drops more than 1 point in any band or the median search time is over 1.5x classic; gain reported," +
    (stops.Count == 0 ? "no stop sign" : "STOP: " + string.Join("; ", stops)));
File.WriteAllLines(output, lines);
Console.WriteLine(string.Join(Environment.NewLine, lines));

record Taxon(long Source, string? Species, string? Genus, string Accession);
record Query(string Kind, int Band, string Protein, int GeneticCode, long SequenceId, Taxon Taxon, ZCurveGeneProfile.Gene Truth,
    double[] ClassicAxes, sbyte[] CodonQuery, double[] TruthScores, HashSet<int> Buckets);

sealed class QueryTally(int tiers)
{
    public long Higher;
    public long HigherNotStandIn;
    public double BestScore = double.NegativeInfinity;
    public long BestId;
    public ZCurveGeneProfile.Gene BestGene;
    public readonly Tally[] Tiers = Enumerable.Range(0, tiers).Select(_ => new Tally()).ToArray();
}

sealed class Tally
{
    public int SameFamily;
    public readonly PriorityQueue<int, double> Top = new();
}
