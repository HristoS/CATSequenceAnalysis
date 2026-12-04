#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Gene name order check (2026-12-04, Open work "Genes"): are names swapped between genes that share a start?
// A record's names are stored as one array read by position in the stored profile's order (GeneProfiles.ReadAsync: buckets combined by
// ZCurveCodonProfile.Combine, sequence then start, and genes sharing a start in bucket order). The gene passes (backfill-genes,
// backfill-genes-ncbi, ingest-ncbi) match names on the profile as built, where genes sharing a start keep the provider's order;
// backfill-gene-names matches on the profile as read back. So names written by a gene pass can sit on the wrong gene of a same-start
// group whose genes lie in different buckets (a frameshift product and its short form, splice isoforms), and nowhere else.
// Stage 1 (database only): every named record's read-back profile; same-start groups spanning buckets, by provider and by the day the
// names were written. Stage 2: for up to N such BV-BRC records per day, BV-BRC's product of each gene by where it lies (feature metadata
// only, no sequence), as backfill-gene-names matches it, against the stored name at that position.
// Args: records per day for stage 2 (default 10).
var perDay = args.Length > 0 ? int.Parse(args[0]) : 10;
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

var records = new List<Named>();
await using (var command = dataSource.CreateCommand(
    "select n.sequence_id, n.source, n.checked_at, r.record_id, s.accession from gene_name n " +
    "join sequence_record r on r.id = n.sequence_id join sequence_source s on s.id = r.source_id order by n.sequence_id"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        records.Add(new Named(reader.GetInt64(0), reader.GetString(1), reader.GetDateTime(2).ToUniversalTime(), reader.GetString(3), reader.GetString(4)));
Console.WriteLine($"{records.Count:N0} records with stored names.");

var watch = Stopwatch.StartNew();
var risky = new ConcurrentBag<(Named Record, List<int[]> Groups, ZCurveCodonProfile Profile)>();
long genes = 0, sameStartGenes = 0;
await Parallel.ForEachAsync(records, new ParallelOptions { MaxDegreeOfParallelism = 8 }, async (record, _) =>
{
    if (await GeneProfiles.ReadAsync(dataSource, record.Id) is not { } profile) return;
    var list = profile.Genes;
    Interlocked.Add(ref genes, list.Count);
    var groups = new List<int[]>();
    for (int g = 0; g < list.Count;)
    {
        int end = g + 1;
        while (end < list.Count && list[end].Chromosome == list[g].Chromosome && list[end].Start == list[g].Start) end++;
        if (end - g > 1)
        {
            Interlocked.Add(ref sameStartGenes, end - g);
            var group = Enumerable.Range(g, end - g).ToArray();
            if (group.Select(i => GeneProfiles.BucketOf(list[i].Residues)).Distinct().Count() > 1) groups.Add(group);
        }
        g = end;
    }
    if (groups.Count > 0) risky.Add((record, groups, profile));
});
Console.WriteLine($"Stage 1, {watch.Elapsed.TotalSeconds:F0} s: {genes:N0} genes, {sameStartGenes:N0} share a start with another gene.");
Console.WriteLine("Records with a same-start group spanning buckets, by provider and day the names were written (UTC):");
foreach (var day in risky.GroupBy(r => (r.Record.Source, r.Record.CheckedAt.Date)).OrderBy(d => d.Key.Source).ThenBy(d => d.Key.Date))
    Console.WriteLine($"  {day.Key.Source,-6} {day.Key.Date:yyyy-MM-dd}  {day.Count(),6:N0} records  {day.Sum(r => r.Groups.Count),7:N0} groups  " +
        $"{day.Sum(r => r.Groups.Sum(g => g.Length)),8:N0} genes");
foreach (var source in records.GroupBy(r => r.Source))
    Console.WriteLine($"  {source.Key}: {risky.Count(r => r.Record.Source == source.Key):N0} of {source.Count():N0} named records at risk; " +
        $"names written {source.Min(r => r.CheckedAt):yyyy-MM-dd HH:mm} to {source.Max(r => r.CheckedAt):yyyy-MM-dd HH:mm} UTC");
Console.WriteLine("NCBI records at risk (names written, UTC):");
foreach (var r in risky.Where(r => r.Record.Source == GeneNames.Ncbi).OrderBy(r => r.Record.CheckedAt))
    Console.WriteLine($"  {r.Record.Genome,-18} {r.Record.CheckedAt:yyyy-MM-dd HH:mm:ss}  {r.Groups.Count,6:N0} groups");
Console.WriteLine("The 25 latest NCBI name writes, at risk or not (UTC):");
foreach (var r in records.Where(r => r.Source == GeneNames.Ncbi).OrderBy(r => r.CheckedAt).TakeLast(25))
    Console.WriteLine($"  {r.Genome,-18} {r.CheckedAt:yyyy-MM-dd HH:mm:ss}");

var sample = risky.Where(r => r.Record.Source == GeneNames.BvBrc).GroupBy(r => r.Record.CheckedAt.Date)
    .SelectMany(d => d.OrderBy(r => r.Record.Id).Take(perDay)).ToList();
var products = await ProductsAsync(sample.Select(r => r.Record.Genome).Distinct().ToList());
var names = await GeneNames.ReadManyAsync(dataSource, sample.Select(r => r.Record.Id).ToList());
Console.WriteLine($"Stage 2: {sample.Count} BV-BRC records, BV-BRC's product by place against the stored name, per same-start group:");
string? example = null;
foreach (var day in sample.GroupBy(r => r.Record.CheckedAt.Date).OrderBy(d => d.Key))
{
    int right = 0, swapped = 0, alike = 0, other = 0, lengthDiffers = 0;
    foreach (var (record, groups, profile) in day)
    {
        var stored = names[record.Id];
        if (stored.Length != profile.Genes.Count) lengthDiffers++;
        var byPlace = new Dictionary<(int, int, bool), string?>();
        foreach (var c in products.GetValueOrDefault(record.Genome) ?? new List<Cds>())
            if (c.Accession == record.RecordId) byPlace.TryAdd((c.Start, c.End, c.Reverse), GeneNames.Clean(c.Product));
        foreach (var group in groups)
        {
            var truth = group.Select(g => byPlace.GetValueOrDefault((profile.Genes[g].Start, profile.Genes[g].End, profile.Genes[g].Reverse))).ToArray();
            var have = group.Select(g => g < stored.Length ? stored[g] : null).ToArray();
            if (truth.Distinct().Count() == 1 && truth.SequenceEqual(have)) alike++;
            else if (truth.SequenceEqual(have)) right++;
            else if (truth.Order().SequenceEqual(have.Order()))
            {
                swapped++;
                example ??= $"record {record.Id} ({record.RecordId}), start {profile.Genes[group[0]].Start}: " + string.Join("; ", group.Select((g, i) =>
                    $"{profile.Genes[g].Residues} aa stored \"{have[i]}\", BV-BRC \"{truth[i]}\""));
            }
            else other++;
        }
    }
    Console.WriteLine($"  named {day.Key:yyyy-MM-dd}: {day.Count()} records; groups right {right}, swapped {swapped}, " +
        $"names alike (can't tell) {alike}, other {other}; name arrays of the wrong length {lengthDiffers}");
}
if (example is not null) Console.WriteLine($"Example swap: {example}");

// BV-BRC's PATRIC coding sequences of these genomes, as BvBrcClient.ListCodingSequencesAsync reads them (start 0-based, end exclusive,
// feature-id order so the first of two at one place wins as in the backfill). Metadata only.
static async Task<Dictionary<string, List<Cds>>> ProductsAsync(IReadOnlyList<string> genomes)
{
    const int chunkSize = 10;
    const int rowLimit = 25000;
    using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(5) };
    http.DefaultRequestHeaders.UserAgent.ParseAdd("sequence-platform-check/1.0");
    var result = new Dictionary<string, List<Cds>>(StringComparer.Ordinal);
    for (int i = 0; i < genomes.Count; i += chunkSize)
    {
        var chunk = string.Join(",", genomes.Skip(i).Take(chunkSize));
        for (int offset = 0; ; offset += rowLimit)
        {
            var url = $"https://www.bv-brc.org/api/genome_feature/?and(in(genome_id,({chunk})),eq(feature_type,CDS),eq(annotation,PATRIC))" +
                      $"&select(genome_id,accession,start,end,strand,product)&sort(+feature_id)&limit({rowLimit},{offset})";
            using var request = new HttpRequestMessage(HttpMethod.Get, url);
            request.Headers.Accept.ParseAdd("application/json");
            using var response = await http.SendAsync(request);
            response.EnsureSuccessStatusCode();
            using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync());
            string? Text(JsonElement e, string name) => e.TryGetProperty(name, out var v) && v.ValueKind == JsonValueKind.String ? v.GetString() : null;
            int rows = 0;
            foreach (var f in document.RootElement.EnumerateArray())
            {
                rows++;
                if (Text(f, "genome_id") is not { } genome || !f.TryGetProperty("start", out var start) || !f.TryGetProperty("end", out var end)) continue;
                (result.TryGetValue(genome, out var list) ? list : result[genome] = new List<Cds>())
                    .Add(new Cds(Text(f, "accession") ?? "", start.GetInt32() - 1, end.GetInt32(), Text(f, "strand") == "-", Text(f, "product")));
            }
            if (rows < rowLimit) break;
        }
    }
    return result;
}

record Named(long Id, string Source, DateTime CheckedAt, string RecordId, string Genome);
record Cds(string Accession, int Start, int End, bool Reverse, string? Product);
