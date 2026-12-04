#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/ExperimentCorpus.cs
#:property PublishAot=false
using System.Globalization;
using Npgsql;

// P9 corpus: what the shared corpus holds, per group. Every P9 script starts from ExperimentCorpus.LoadAsync, so these counts are the
// denominators behind their results, on the live database as it is now, with the coverage of the inputs round 2 added (6-mers,
// amino-acid 4-mers, gene profiles) and the fingerprint a run records.
//   dotnet run p9_corpus.cs [output.csv]
//   dotnet run p9_corpus.cs --fingerprint      print the per-table hashes and the combined fingerprint
if (args.Contains("--fingerprint"))
{
    await using var target = ExperimentCorpus.OpenLive();
    var tables = await ExperimentCorpus.FingerprintAsync(target);
    foreach (var (table, hash) in tables) Console.WriteLine($"(\"{table}\", \"{hash}\"),");
    Console.WriteLine($"Combined: {ExperimentCorpus.Combine(tables)}");
    return;
}
var output = args.FirstOrDefault(a => !a.StartsWith("--", StringComparison.Ordinal)) ?? "P9_Corpus.csv";

await using var dataSource = ExperimentCorpus.OpenLive();
var fingerprinting = ExperimentCorpus.CorpusFingerprintAsync(dataSource);
var genomes = await ExperimentCorpus.LoadAsync(dataSource);
var inputs = await InputsAsync(dataSource);
var fingerprint = await fingerprinting;

using var csv = File.CreateText(output);
csv.WriteLine("Group, Genomes, Excluded, WithNcbiLineage, WithGtdbLineage, WithProviderGenus, WithHostName, WithCheckm, WithIsolationSource, MedianLengthBp" +
    ", With6mers, WithAminoKmers, WithGeneProfiles, Fingerprint");
foreach (var group in genomes.GroupBy(g => g.Group).OrderBy(g => g.Key, StringComparer.Ordinal))
{
    var lengths = group.Select(g => g.LengthBp).Order().ToArray();
    var line = string.Create(CultureInfo.InvariantCulture,
        $"{group.Key}, {group.Count()}, {group.Count(g => g.Excluded)}, {group.Count(g => g.Ncbi is not null)}, {group.Count(g => g.Gtdb is not null)}, " +
        $"{group.Count(g => g.Provider.Genus is not null)}, {group.Count(g => g.Field("host_name") is not null)}, " +
        $"{group.Count(g => g.Field("checkm_contamination") is not null)}, {group.Count(g => g.Field("isolation_source") is not null)}, {lengths[lengths.Length / 2]}");
    line += $", {group.Count(g => inputs.Kmers6.Contains(g.Id))}, {group.Count(g => inputs.AminoKmers.Contains(g.Id))}, " +
        $"{group.Count(g => inputs.GeneProfiles.Contains(g.Id))}, {fingerprint}";
    csv.WriteLine(line);
    Console.WriteLine(line);
}
Console.WriteLine($"{genomes.Count} genomes, {genomes.Count(g => g.Excluded)} excluded, {ExperimentCorpus.Describe(fingerprint)}.");

static async Task<(HashSet<long> Kmers6, HashSet<long> AminoKmers, HashSet<long> GeneProfiles)> InputsAsync(NpgsqlDataSource dataSource)
{
    async Task<HashSet<long>> IdsAsync(string sql)
    {
        var ids = new HashSet<long>();
        await using var command = dataSource.CreateCommand(sql);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync()) ids.Add(reader.GetInt64(0));
        return ids;
    }
    return (await IdsAsync("select sequence_id from record_kmer where status = 'done'"),
        await IdsAsync("select sequence_id from protein_kmer where status = 'done'"),
        await IdsAsync("select distinct sequence_id from gene_profile_codon"));
}
