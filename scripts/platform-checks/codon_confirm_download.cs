#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.IO.Compression;
using System.Text;
using System.Text.Json;
using System.Text.RegularExpressions;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// W3b confirmation, step 1 of 2 (2026-11-24): the genomes for ProteinMomentCreditBenchmark.CodonConfirmation, which judges the
// 27-number codon gene windows (positions 1 and 2 apart + their 9 pair products) against today's 9 on genomes W3 never saw.
// From the catalogue, one genome per genus (seeded order, genera of the 30 bundled bacteria left out, only genomes with a stored gene
// layer): 50 bacteria and 10 archaea from BV-BRC (genome FASTA and PATRIC CDS read into memory, each CDS cut out in coding orientation
// as GeneBackfill does), 2 fungi and 2 plants from NCBI (the cds_from_genomic file, filtered as NcbiGeneLayer does: no pseudo,
// partial or exception, whole codons, longest per gene). Writes per genome a gzip FASTA of CDS DNA and genomes.tsv to the output
// directory. Those files hold DNA, so inside the repository they go only to data/genomes/confirm64, which is git-ignored and kept on
// this machine for repeated checks (the author's decision, 2026-12-16); the platform database never holds them.
// Run from the repo root with SEQUENCE_PLATFORM_DB set:
//   dotnet run scripts/platform-checks/codon_confirm_download.cs [-- [<output dir>] [--seed N] [--exclude <genomes.tsv>]...]
// Defaults: data/genomes/confirm64 and seed 20261124 (W3b's set). --exclude leaves out the genera of an earlier set, so a second set
// (2026-12-16: data/genomes/confirm64b, seed 20261216, excluding confirm64) shares no genus with it. Since 2026-12-03 the gene layer is
// gene_profile_codon (it was gene_profile at 8fdb066).
var positional = new List<string>();
int seed = 20261124;
var excludedGenera = new List<string>();
for (int a = 0; a < args.Length; a++)
{
    if (args[a] == "--seed") seed = int.Parse(args[++a]);
    else if (args[a] == "--exclude") excludedGenera.AddRange(File.ReadAllLines(args[++a]).Skip(1).Select(l => l.Split('\t')[4]));
    else positional.Add(args[a]);
}
string[] bundledGenera = ["Escherichia", "Shigella", "Klebsiella", "Salmonella", "Yersinia", "Pseudomonas", "Vibrio", "Haemophilus",
    "Acinetobacter", "Bacillus", "Staphylococcus", "Listeria", "Streptococcus", "Enterococcus", "Clostridioides", "Mycoplasmoides",
    "Mycobacterium", "Mycolicibacterium", "Streptomyces", "Helicobacter", "Campylobacter", "Borreliella", "Deinococcus", .. excludedGenera];
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
var attribute = new Regex(@"\[([a-z_]+)=([^\]]*)\]", RegexOptions.Compiled);
var geneId = new Regex(@"(?:^|,)GeneID:(\d+)", RegexOptions.Compiled);

var genomesDirectory = Path.GetFullPath(Path.Combine("data", "genomes"));
var output = Path.GetFullPath(positional.Count > 0 ? positional[0] : Path.Combine(genomesDirectory, "confirm64"));
bool keptCorpus = Path.GetDirectoryName(output)!.Equals(genomesDirectory, StringComparison.OrdinalIgnoreCase)
    && Path.GetFileName(output).StartsWith("confirm64", StringComparison.OrdinalIgnoreCase);
if (output.StartsWith(Path.GetFullPath("."), StringComparison.OrdinalIgnoreCase) && !keptCorpus)
{
    Console.Error.WriteLine($"The output holds DNA: inside the repository only {genomesDirectory}{Path.DirectorySeparatorChar}confirm64* (git-ignored) may hold it.");
    return 1;
}
if (File.Exists(Path.Combine(output, "genomes.tsv")))
{
    Console.Error.WriteLine($"{output} already holds a corpus; give another directory.");
    return 1;
}
Console.WriteLine($"Seed {seed}, {excludedGenera.Count} genera of earlier sets excluded.");
Directory.CreateDirectory(output);

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(15) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");

async Task<HttpResponseMessage> SendAsync(string url, string accept)
{
    await Task.Delay(1000);
    var request = new HttpRequestMessage(HttpMethod.Get, url);
    request.Headers.Accept.ParseAdd(accept);
    var response = await http.SendAsync(request, HttpCompletionOption.ResponseHeadersRead);
    response.EnsureSuccessStatusCode();
    return response;
}

async Task<List<Pick>> PickAsync(string provider, string kind, string? kingdom, int count)
{
    await using var command = dataSource.CreateCommand(
        "select accession, kind, genus, phylum, kingdom, ord, url from (" +
        "  select distinct on (r.tax_genus) s.accession, r.kind, r.tax_genus as genus, coalesce(r.tax_phylum, '') as phylum, " +
        "    coalesce(r.tax_kingdom, '') as kingdom, coalesce(r.tax_order, '') as ord, coalesce(s.url, '') as url " +
        "  from sequence_source s join sequence_record r on r.source_id = s.id " +
        "  where s.provider = $1 and s.owner_id is null and r.kind = $2 and r.tax_genus is not null and r.tax_genus <> all($3) " +
        "    and ($4::text is null or r.tax_kingdom = $4) and exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) " +
        "  order by r.tax_genus, md5(s.accession || $5)) t " +
        "order by md5(accession || $5) limit $6");
    command.Parameters.AddWithValue(provider);
    command.Parameters.AddWithValue(kind);
    command.Parameters.AddWithValue(bundledGenera);
    command.Parameters.Add(new NpgsqlParameter { Value = (object?)kingdom ?? DBNull.Value, NpgsqlDbType = NpgsqlTypes.NpgsqlDbType.Text });
    command.Parameters.AddWithValue(seed.ToString());
    command.Parameters.AddWithValue(count);
    var picks = new List<Pick>();
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync())
        picks.Add(new Pick(provider, reader.GetString(0), reader.GetString(1), reader.GetString(2), reader.GetString(3), reader.GetString(4),
            mycoplasmaOrders.Contains(reader.GetString(5)) ? "mycoplasma" : "standard", reader.GetString(6)));
    return picks;
}

var picks = new List<Pick>();
picks.AddRange(await PickAsync("BV-BRC", "bacterium", null, 50));
picks.AddRange(await PickAsync("BV-BRC", "archaeon", null, 10));
picks.AddRange(await PickAsync("NCBI", "eukaryote", "Fungi", 2));
picks.AddRange(await PickAsync("NCBI", "eukaryote", "Viridiplantae", 2));
Console.WriteLine($"{picks.Count} genomes picked: " + string.Join(", ", picks.GroupBy(p => p.Kind + (p.Kingdom == "" ? "" : "/" + p.Kingdom)).Select(g => $"{g.Count()} {g.Key}")));

var table = new List<string> { "file\tprovider\taccession\tkind\tgenus\tphylum\tkingdom\tcode\tcds" };
for (int n = 0; n < picks.Count; n++)
{
    var pick = picks[n];
    var file = $"{n:00}_{Regex.Replace(pick.Accession, "[^A-Za-z0-9._-]", "_")}.cds.fna.gz";
    try
    {
        var genes = pick.Provider == "BV-BRC" ? await BvBrcGenesAsync(pick.Accession) : await NcbiGenesAsync(pick.Url);
        await using (var stream = new GZipStream(File.Create(Path.Combine(output, file)), CompressionLevel.Fastest))
        await using (var writer = new StreamWriter(stream, Encoding.ASCII))
            for (int g = 0; g < genes.Count; g++)
            {
                await writer.WriteLineAsync($">{g}");
                await writer.WriteLineAsync(genes[g]);
            }
        table.Add(string.Join("\t", file, pick.Provider, pick.Accession, pick.Kind, pick.Genus, pick.Phylum, pick.Kingdom, pick.Code, genes.Count));
        Console.WriteLine($"{n + 1,2}/{picks.Count} {pick.Kind,-9} {pick.Genus,-28} {genes.Count,6:N0} CDS");
    }
    catch (Exception e) when (e is HttpRequestException or IOException or TaskCanceledException or InvalidDataException)
    {
        Console.WriteLine($"{n + 1,2}/{picks.Count} {pick.Kind,-9} {pick.Genus,-28} failed: {e.Message}");
    }
}
File.WriteAllLines(Path.Combine(output, "genomes.tsv"), table);
Console.WriteLine($"{table.Count - 1} genomes written to {output}. They hold DNA: keep them only in a git-ignored data/genomes/confirm64* directory.");
return 0;

// The genome is read into memory only; each PATRIC CDS is cut out in coding orientation (0-based start, exclusive end).
async Task<List<string>> BvBrcGenesAsync(string genomeId)
{
    var records = new Dictionary<string, string>(StringComparer.Ordinal);
    using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{genomeId})&limit(10000)", "application/dna+fasta"))
    using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
        foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
            records[id.StartsWith("accn|", StringComparison.Ordinal) ? id[5..].TrimEnd('|') : id] = sequence.ReadToEnd();

    var genes = new List<string>();
    using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{genomeId}),eq(feature_type,CDS),eq(annotation,PATRIC))" +
        "&select(accession,start,end,strand)&sort(+feature_id)&limit(25000)", "application/json"))
    using (var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync()))
        foreach (var f in document.RootElement.EnumerateArray())
        {
            if (!f.TryGetProperty("accession", out var accession) || !records.TryGetValue(accession.GetString() ?? "", out var record)) continue;
            int start = f.GetProperty("start").GetInt32() - 1, end = f.GetProperty("end").GetInt32();
            bool reverse = f.TryGetProperty("strand", out var strand) && strand.GetString() == "-";
            if (start < 0 || end > record.Length || end <= start || (end - start) % 3 != 0) continue;
            genes.Add(ZCurveGeneProfile.CodingSequence(record, start, end, reverse));
        }
    return genes;
}

// Streamed and unzipped in memory; each kept CDS is already spliced and in coding orientation.
async Task<List<string>> NcbiGenesAsync(string fastaUrl)
{
    const string genomeSuffix = "_genomic.fna.gz";
    if (!fastaUrl.EndsWith(genomeSuffix, StringComparison.Ordinal)) throw new InvalidDataException($"not an NCBI genome FASTA URL: {fastaUrl}");
    var longest = new Dictionary<string, string>(StringComparer.Ordinal);
    using var response = await SendAsync(fastaUrl[..^genomeSuffix.Length] + "_cds_from_genomic.fna.gz", "application/octet-stream");
    await using var gzip = new GZipStream(await response.Content.ReadAsStreamAsync(), CompressionMode.Decompress);
    using var reader = new StreamReader(gzip);
    foreach (var (id, description, stream) in FastaReader.ReadRecordStreams(reader))
    {
        var gene = stream.ReadToEnd();
        var fields = new Dictionary<string, string>(StringComparer.Ordinal);
        foreach (Match match in attribute.Matches(description)) fields.TryAdd(match.Groups[1].Value, match.Groups[2].Value);
        if (fields.ContainsKey("pseudo") || fields.ContainsKey("partial") || fields.ContainsKey("exception")) continue;
        if (fields.TryGetValue("location", out var location) && location.IndexOfAny(['<', '>']) >= 0) continue;
        if (gene.Length == 0 || gene.Length % 3 != 0) continue;
        var key = fields.TryGetValue("db_xref", out var xref) && geneId.Match(xref) is { Success: true } g ? "GeneID:" + g.Groups[1].Value
            : fields.TryGetValue("locus_tag", out var tag) ? "locus:" + tag
            : fields.TryGetValue("gene", out var symbol) ? "gene:" + symbol : "id:" + id;
        if (!longest.TryGetValue(key, out var kept) || gene.Length > kept.Length) longest[key] = gene;
    }
    return longest.Values.ToList();
}

internal sealed record Pick(string Provider, string Accession, string Kind, string Genus, string Phylum, string Kingdom, string Code, string Url);
