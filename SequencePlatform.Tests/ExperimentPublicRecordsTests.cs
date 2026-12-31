using System.Text;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Experiments;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// Experiment findings are about public records, so a private upload changes no byte of a CSV. The three experiments that read
    /// records themselves run on a catalogue of their own, without any upload and then with near-copies of its records uploaded.
    /// </summary>
    public class ExperimentPublicRecordsTests
    {
        private const int length = 20_000;
        private const int virusTaxid = 910_000, bacteriumTaxid = 920_000;

        private static readonly string queryGene = ProteinSearchTests.RandomGene(620, seed: 4_000);

        // Two genera of one kind, three records each: a record shares most of its bases with the others of its genus.
        private static string Genome(string kind, int genus, int member) =>
            Generator.GetRandomDNA(14_000, seed: 4_100 + 10 * genus + (kind == "virus" ? 0 : 1)) +
            Generator.GetRandomDNA(length - 14_000, seed: 4_200 + 100 * genus + 2 * member + (kind == "virus" ? 0 : 1));

        private static async Task MakeUploadAsync(NpgsqlDataSource dataSource, long sequenceId, long ownerId)
        {
            await using var command = dataSource.CreateCommand("update sequence_source set provider = 'user upload', owner_id = $2 " +
                "where id = (select source_id from sequence_record where id = $1)");
            command.Parameters.AddWithValue(sequenceId);
            command.Parameters.AddWithValue(ownerId);
            await command.ExecuteNonQueryAsync();
        }

        private static async Task<long> StoreAsync(NpgsqlDataSource dataSource, string accession, string kind, int taxid, string dna)
        {
            long id = await ThrowawayDatabase.InsertRecordAsync("rerun", accession, dna.Length, kind, dataSource);
            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await using (var update = new NpgsqlCommand("update sequence_record set ncbi_taxid = $2 where id = $1", connection, transaction))
            {
                update.Parameters.AddWithValue(id);
                update.Parameters.AddWithValue(taxid);
                await update.ExecuteNonQueryAsync();
            }
            await ProfileLevels.InsertAsync(connection, transaction, id, RecordStore.Method, RecordStore.MethodVersion, 1,
                RecordStore.Ladder(new ZCurveWindowedProfile(dna)).Level(1));
            await transaction.CommitAsync();
            return id;
        }

        private static async Task StoreCatalogueAsync(NpgsqlDataSource dataSource)
        {
            foreach (var (kind, firstTaxid) in new[] { ("virus", virusTaxid), ("bacterium", bacteriumTaxid) })
                for (int genus = 0; genus < 2; genus++)
                {
                    await TaxonomyLoader.UpsertTaxaAsync(dataSource, [new NcbiTaxon(firstTaxid + genus, TaxonomyLoader.Current, firstTaxid + genus, null, "species",
                        new Lineage(null, null, null, null, null, null, $"{kind} family {genus}", $"{kind} genus {genus}", null))]);
                    for (int member = 0; member < 3; member++)
                        await StoreAsync(dataSource, $"{kind}-{genus}-{member}", kind, firstTaxid + genus, Genome(kind, genus, member));
                }

            // The stored protein: its own gene, and a relative of its family in another record that changes a quarter of it.
            var (id, genes) = await ProteinSearchTests.StoreGenesAsync("rerun", "own",
                [(queryGene, false, 1), (ProteinSearchTests.RandomGene(620, seed: 4_001), false, 2)], dataSource);
            var relative = queryGene[..1_400] + ProteinSearchTests.RandomGene(620, seed: 4_002)[1_400..];
            await ProteinSearchTests.StoreGenesAsync("rerun", "relative", [(relative, false, 1)], dataSource);
            var protein = ZCurveGeneProfile.Translate(queryGene);
            var fields = new ProteinHomolog.QueryFields("bacterium", protein.Length, genes[0].Start, genes[0].End, false, "codon");
            await ExperimentQueries.ReplaceAsync(dataSource, ProteinHomolog.ExperimentName,
                [ProteinHomolog.ToQuery(id, fields, ProteinQuery.FromProtein(protein).Axes)]);
        }

        // Copies that would win if they were read: a genome of each kind, and the query's own gene under another family.
        private static async Task StoreUploadsAsync(NpgsqlDataSource dataSource)
        {
            var (owner, _) = await Users.CreateAsync(dataSource, "uploader");
            foreach (var (kind, taxid) in new[] { ("virus", virusTaxid), ("bacterium", bacteriumTaxid) })
                await MakeUploadAsync(dataSource, await StoreAsync(dataSource, $"{kind}-upload", kind, taxid, Genome(kind, 0, 0)), owner.Id);
            var (copy, _) = await ProteinSearchTests.StoreGenesAsync("rerun", "gene-upload", [(queryGene, false, 9)], dataSource);
            await MakeUploadAsync(dataSource, copy, owner.Id);
        }

        private static async Task<Dictionary<string, string>> CsvsAsync(NpgsqlDataSource dataSource)
        {
            var csvs = new Dictionary<string, string>();
            foreach (var experiment in new IExperiment[] { new CircularPermutation(), new NeighbourRanking(), new ProteinHomolog() })
            {
                var result = await experiment.RunAsync(dataSource, new ExperimentContext(2, _ => { }), default);
                csvs[experiment.Name] = Encoding.UTF8.GetString(result.Files.Single().Content);
            }
            return csvs;
        }

        [Test]
        public async Task AnUploadChangesNoExperimentsResult()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            await StoreCatalogueAsync(database.DataSource);
            var publicOnly = await CsvsAsync(database.DataSource);

            await StoreUploadsAsync(database.DataSource);
            var withUploads = await CsvsAsync(database.DataSource);

            Assert.Multiple(() =>
            {
                foreach (var (name, csv) in publicOnly) Assert.That(withUploads[name], Is.EqualTo(csv), name);
            });
        }
    }
}
