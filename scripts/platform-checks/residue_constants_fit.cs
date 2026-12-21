#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.IO.Compression;
using System.Text.Json;
using System.Text.RegularExpressions;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// L41 build, phase 2 (2026-12-16): ZCurveResidueProfile's Scale and Mean for its 14 residue numbers, fitted on a catalogue sample instead
// of the provisional ones from data/genomes/confirm64. The sample is codon_constants_fit.cs's (seed 20261125): 300 BV-BRC sources with a
// stored gene layer in seeded random order, plus 1 annotated NCBI eukaryote. Each genome's FASTA and PATRIC CDS are read into memory only
// (never written to disk); each CDS of >= 50 aa is translated with its record's code and profiled with ZCurveResidueProfile.ResidueFeatures.
// Only running sums and a seeded reservoir of windows are kept.
//   Scale[f] = 1 / sd of number f over every window; Mean[f] = Scale[f] * its mean. Step stays 0.36 (BitDepth chose it before the run).
// Prints the 14 as C#, the share of reservoir values at the top level (+-7) per number, the same for the 27 at 4 bits, and the largest
// change against the provisional constants.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run scripts/platform-checks/residue_constants_fit.cs
const int seed = 20261125, bacterialSources = 300, eukaryotes = 1, reservoirSize = 1_000_000;
const int features = ZCurveResidueProfile.ResidueCount, codonFeatures = ZCurveResidueProfile.CodonCount;
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
var attribute = new Regex(@"\[([a-z_]+)=([^\]]*)\]", RegexOptions.Compiled);
var geneId = new Regex(@"(?:^|,)GeneID:(\d+)", RegexOptions.Compiled);

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(15) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");

async Task<HttpResponseMessage> SendAsync(string url, string accept)
{
    var request = new HttpRequestMessage(HttpMethod.Get, url);
    request.Headers.Accept.ParseAdd(accept);
    var response = await http.SendAsync(request, HttpCompletionOption.ResponseHeadersRead);
    response.EnsureSuccessStatusCode();
    return response;
}

var sources = new List<(string Accession, Dictionary<string, string> CodeOf, string Kind)>();
await using (var command = dataSource.CreateCommand(
    "select s.accession, array_agg(r.record_id), array_agg(coalesce(r.tax_order, '')), min(r.kind) from sequence_source s " +
    "join sequence_record r on r.source_id = s.id where s.provider = 'BV-BRC' and s.owner_id is null " +
    "and exists (select 1 from gene_profile_codon g join sequence_record x on x.id = g.sequence_id where x.source_id = s.id) " +
    "group by s.id, s.accession order by md5(s.accession || $1) limit $2"))
{
    command.Parameters.AddWithValue(seed.ToString());
    command.Parameters.AddWithValue(bacterialSources);
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync())
    {
        var ids = reader.GetFieldValue<string[]>(1);
        var orders = reader.GetFieldValue<string[]>(2);
        sources.Add((reader.GetString(0), ids.Zip(orders).ToDictionary(p => p.First, p => mycoplasmaOrders.Contains(p.Second)
            ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode, StringComparer.Ordinal), reader.GetString(3)));
    }
}
var eukaryoteUrls = new List<string>();
await using (var command = dataSource.CreateCommand(
    "select s.url from sequence_source s join sequence_record r on r.source_id = s.id where s.provider = 'NCBI' and s.owner_id is null " +
    "and exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) order by md5(s.accession || $1) limit $2"))
{
    command.Parameters.AddWithValue(seed.ToString());
    command.Parameters.AddWithValue(eukaryotes);
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync()) eukaryoteUrls.Add(reader.GetString(0));
}
Console.WriteLine($"{sources.Count} BV-BRC sources (" + string.Join(", ", sources.GroupBy(s => s.Kind).Select(g => $"{g.Count()} {g.Key}")) +
    $"), {eukaryoteUrls.Count} eukaryote");

var sum = new double[features];
var squares = new double[features];
long windows = 0, genes = 0;
// Per reservoir window: the 14 residue numbers, then the 27 whitened with the codon constants (for their 4-bit top-level share).
var reservoir = new float[reservoirSize][];
var random = new Random(seed);
var codonScale = ZCurveCodonProfile.Scale.ToArray();
var codonMean = ZCurveCodonProfile.Mean.ToArray();

void Add(string gene, string code)
{
    var protein = ZCurveGeneProfile.Translate(gene, code);
    if (protein.Length < ZCurveGeneProfile.MinResidues) return;
    var values = ZCurveResidueProfile.ResidueFeatures(protein);
    var codon = ZCurveCodonProfile.FeaturesFromGene(gene, code);
    genes++;
    for (int w = 0; w < values.Length / features; w++, windows++)
    {
        for (int f = 0; f < features; f++)
        {
            double v = values[w * features + f];
            sum[f] += v;
            squares[f] += v * v;
        }
        long slot = windows < reservoirSize ? windows : random.NextInt64(windows + 1);
        if (slot < reservoirSize)
            reservoir[slot] = values.AsSpan(w * features, features).ToArray().Select(v => (float)v)
                .Concat(Enumerable.Range(0, codonFeatures).Select(f => (float)(codonScale[f] * codon[w * codonFeatures + f] - codonMean[f]))).ToArray();
    }
}

for (int n = 0; n < sources.Count; n++)
{
    var (accession, codeOf, kind) = sources[n];
    try
    {
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{accession})&limit(10000)", "application/dna+fasta"))
        using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
            foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
                records[id.StartsWith("accn|", StringComparison.Ordinal) ? id[5..].TrimEnd('|') : id] = sequence.ReadToEnd();
        long before = genes;
        using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{accession}),eq(feature_type,CDS),eq(annotation,PATRIC))" +
            "&select(accession,start,end,strand)&sort(+feature_id)&limit(25000)", "application/json"))
        using (var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync()))
            foreach (var f in document.RootElement.EnumerateArray())
            {
                var record = f.TryGetProperty("accession", out var a) ? a.GetString() ?? "" : "";
                if (!records.TryGetValue(record, out var sequence)) continue;
                int start = f.GetProperty("start").GetInt32() - 1, end = f.GetProperty("end").GetInt32();
                if (start < 0 || end > sequence.Length || end <= start || (end - start) % 3 != 0) continue;
                Add(ZCurveGeneProfile.CodingSequence(sequence, start, end, f.TryGetProperty("strand", out var s) && s.GetString() == "-"),
                    codeOf.GetValueOrDefault(record, ZCurveGeneProfile.standardCode));
            }
        if ((n + 1) % 25 == 0 || n == sources.Count - 1) Console.WriteLine($"{n + 1,3}/{sources.Count} {kind,-9} {genes - before,6:N0} genes; {windows:N0} windows so far");
    }
    catch (Exception e) when (e is HttpRequestException or IOException or TaskCanceledException or JsonException)
    {
        Console.WriteLine($"{n + 1,3}/{sources.Count} {accession} failed: {e.Message}");
    }
}

foreach (var url in eukaryoteUrls)
{
    const string genomeSuffix = "_genomic.fna.gz";
    var longest = new Dictionary<string, string>(StringComparer.Ordinal);
    using var response = await SendAsync(url[..^genomeSuffix.Length] + "_cds_from_genomic.fna.gz", "application/octet-stream");
    await using var gzip = new GZipStream(await response.Content.ReadAsStreamAsync(), CompressionMode.Decompress);
    using var reader = new StreamReader(gzip);
    foreach (var (id, description, stream) in FastaReader.ReadRecordStreams(reader))
    {
        var gene = stream.ReadToEnd();
        var fields = attribute.Matches(description).GroupBy(m => m.Groups[1].Value).ToDictionary(g => g.Key, g => g.First().Groups[2].Value);
        if (fields.ContainsKey("pseudo") || fields.ContainsKey("partial") || fields.ContainsKey("exception")) continue;
        if (fields.TryGetValue("location", out var location) && location.IndexOfAny(['<', '>']) >= 0) continue;
        if (gene.Length == 0 || gene.Length % 3 != 0) continue;
        var key = fields.TryGetValue("db_xref", out var xref) && geneId.Match(xref) is { Success: true } g ? g.Groups[1].Value : id;
        if (!longest.TryGetValue(key, out var kept) || gene.Length > kept.Length) longest[key] = gene;
    }
    long before = genes;
    foreach (var gene in longest.Values) Add(gene, ZCurveGeneProfile.standardCode);
    Console.WriteLine($"eukaryote: {genes - before:N0} genes; {windows:N0} windows in all");
}

var scale = Enumerable.Range(0, features).Select(f => 1 / Math.Sqrt(squares[f] / windows - Math.Pow(sum[f] / windows, 2))).ToArray();
var mean = Enumerable.Range(0, features).Select(f => scale[f] * sum[f] / windows).ToArray();
var sampled = reservoir.Where(r => r is not null).ToArray();
double topEdge = (ZCurveResidueProfile.ResidueLevels - 0.5) * ZCurveResidueProfile.ResidueStep;
var residueTop = Enumerable.Range(0, features).Select(f => sampled.Count(r => Math.Abs(scale[f] * r[f] - mean[f]) >= topEdge) / (double)sampled.Length).ToArray();
var codonTop = Enumerable.Range(0, codonFeatures).Select(f => sampled.Count(r => Math.Abs(r[features + f]) >= topEdge) / (double)sampled.Length).ToArray();

string Row(IEnumerable<double> values) => string.Join(", ", values.Select(v => v.ToString("F4", System.Globalization.CultureInfo.InvariantCulture)));
var provisionalScale = ZCurveResidueProfile.Scale.Skip(codonFeatures).ToArray();
var provisionalMean = ZCurveResidueProfile.Mean.Skip(codonFeatures).ToArray();
Console.WriteLine($"\n{genes:N0} genes, {windows:N0} windows; reservoir {sampled.Length:N0}");
Console.WriteLine($"scale: {Row(scale)},");
Console.WriteLine($"mean:  {Row(mean)},");
Console.WriteLine("at the top level (+-7), the 14: " + string.Join(" ", residueTop.Select(t => t.ToString("P2"))));
Console.WriteLine($"at the top level, the 27: mean {codonTop.Average():P2}, largest {codonTop.Max():P2}; all 41 pooled " +
    $"{(residueTop.Sum() + codonTop.Sum()) / (features + codonFeatures):P2}");
Console.WriteLine($"largest change against the provisional constants: scale {Enumerable.Range(0, features).Max(f => Math.Abs(scale[f] / provisionalScale[f] - 1)):P1}, " +
    $"mean {Enumerable.Range(0, features).Max(f => Math.Abs(mean[f] - provisionalMean[f])):F4} (in sd)");
return 0;
