#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
// Can an uploaded virus that states no taxid be recognised from its nearest catalogue genomes, well enough to choose its gene finder?
// (2026-12-30, for GeneFinder.) The choice is between the ORF rule (GenePrediction.Families, eukaryote-infecting RNA viruses) and Prodigal
// (every other virus). A stored public virus of known family is the query; its nearest other viruses by log rho* (SignatureIndex's
// distance) with a known family vote, and the majority decides. Two settings: the query's own species left out (a new strain or species of
// a known genus) and its whole genus left out (a new genus). Reads only the database: SEQUENCE_PLATFORM_DB, or the Ingest's appsettings.
//
//   dotnet run scripts/platform-checks/virus_recognition_check.cs [-- --queries 2000]
using Npgsql;
using SequencePlatform.Core;

int queryCount = Array.IndexOf(args, "--queries") is >= 0 and var at ? int.Parse(args[at + 1]) : 2_000;
var settings = Database.ConnectionSettings(Environment.GetEnvironmentVariable("SEQUENCE_PLATFORM_DB") ?? FromIngest());
await using var dataSource = NpgsqlDataSource.Create(settings.ConnectionString);
var viruses = new List<Virus>();
await using (var command = dataSource.CreateCommand(
    "select r.tax_family, coalesce(r.tax_genus, ''), coalesce(r.tax_species, r.ncbi_taxid::text, ''), r.length_bp, r.dinucleotide_counts " +
    "from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null and r.kind = 'virus' " +
    "and r.tax_family is not null and r.dinucleotide_counts is not null order by r.id"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        viruses.Add(new Virus(GenePrediction.Families.Contains(reader.GetString(0)), reader.GetString(1), reader.GetString(2), reader.GetInt64(3),
            SignatureIndex.Signature(reader.GetFieldValue<long[]>(4))));
Console.WriteLine($"{viruses.Count:N0} viruses with a family, {viruses.Count(v => v.InScope):N0} of the rule's families");

var random = new Random(20261230);
// Half the queries from each side, so the smaller side is measured as well as the larger.
var queries = new[] { true, false }.SelectMany(side => viruses.Where(v => v.InScope == side && v.Species.Length > 0 && v.Genus.Length > 0)
    .OrderBy(_ => random.Next()).Take(queryCount / 2)).ToList();
foreach (int k in new[] { 1, 5, 10 })
    foreach (bool genusOut in new[] { false, true })
    {
        var called = queries.AsParallel().AsOrdered().Select(q =>
        {
            var nearest = viruses.Where(v => genusOut ? v.Genus != q.Genus : v.Species != q.Species)
                .Select(v => (v.InScope, Distance: Distance(q.Signature, v.Signature))).OrderBy(v => v.Distance).Take(k).ToList();
            return nearest.Count(n => n.InScope);
        }).ToArray();
        foreach (var share in new[] { 0.5, 0.8 }.Where(s => k > 1 || s == 0.5))
        {
            string Rate(bool side, Func<Virus, bool> of)
            {
                var rows = queries.Select((q, i) => (q, Rule: called[i] > share * k)).Where(r => r.q.InScope == side && of(r.q)).ToList();
                return $"{rows.Count(r => r.Rule == side) / (double)Math.Max(1, rows.Count),7:P1}";
            }
            Console.WriteLine($"k={k,-3} rule when > {share:P0} of them, {(genusOut ? "genus" : "species")} left out: " +
                $"rule's families {Rate(true, _ => true)} right (under 3 kbp {Rate(true, v => v.LengthBp < 3_000)}), others {Rate(false, _ => true)} right " +
                $"(under 3 kbp {Rate(false, v => v.LengthBp < 3_000)})");
        }
    }

static double Distance(double[] a, double[] b)
{
    double sum = 0;
    for (int i = 0; i < a.Length; i++) sum += (a[i] - b[i]) * (a[i] - b[i]);
    return sum;
}

static string FromIngest()
{
    using var document = System.Text.Json.JsonDocument.Parse(File.ReadAllText(Path.Combine("SequencePlatform.Ingest", "appsettings.json")));
    return document.RootElement.GetProperty("ConnectionStrings").GetProperty("SequencePlatform").GetString()!;
}

internal sealed record Virus(bool InScope, string Genus, string Species, long LengthBp, double[] Signature);
