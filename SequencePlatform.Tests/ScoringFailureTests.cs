using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Experiments;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// A pass over the gene rows that fails (the protein null's build, the protein-homolog experiment) must end with its worker's
    /// error, not wait for good on a queue nobody empties, and must leave what was stored before it.
    /// </summary>
    public class ScoringFailureTests
    {
        private static readonly TimeSpan patience = TimeSpan.FromSeconds(30);

        private static readonly string protein = ZCurveGeneProfile.Translate(ProteinSearchTests.RandomGene(620, seed: 3_100));

        private static ProteinNullQuery NullQuery() => new(ProteinQuery.FromProtein(protein), 1, 0, 0, 0, false);

        // Records whose row of long genes no reader can parse: more of them than the workers and the queue between them hold.
        private static async Task StoreCorruptRowsAsync(NpgsqlDataSource dataSource, int rows)
        {
            await using var command = dataSource.CreateCommand(
                "with s as (insert into sequence_source (provider, url, accession, retrieved_at, raw_sha256, raw_byte_size) " +
                "select 'corrupt', 'test://' || n, n::text, now(), '\\x00', 0 from generate_series(1, $1) n returning id, accession), " +
                "r as (insert into sequence_record (source_id, record_id, name, kind, data_class, length_bp) " +
                "select id, accession, accession, 'bacterium', 'public_microbe', 10000 from s returning id) " +
                "insert into gene_profile_codon (sequence_id, bucket, format_version, gene_count, window_count, payload, byte_size, sha256) " +
                "select id, 0, 4, 1, 1, '\\x00', 1, '\\x00' from r");
            command.Parameters.AddWithValue(rows);
            await command.ExecuteNonQueryAsync();
        }

        // The homolog experiment's stored query: the first gene of a record, among two others.
        private static async Task StoreQuerySetAsync(NpgsqlDataSource dataSource)
        {
            var own = ProteinSearchTests.RandomGene(620, seed: 3_100);
            var (id, genes) = await ProteinSearchTests.StoreGenesAsync("homolog", "query",
                [(own, false, 1), (ProteinSearchTests.RandomGene(620, seed: 3_101), false, 2)], dataSource);
            var fields = new ProteinHomolog.QueryFields("bacterium", protein.Length, genes[0].Start, genes[0].End, false, "codon");
            await ExperimentQueries.ReplaceAsync(dataSource, ProteinHomolog.ExperimentName,
                [ProteinHomolog.ToQuery(id, fields, ProteinQuery.FromProtein(protein).Axes)]);
        }

        private static async Task<long> CountAsync(NpgsqlDataSource dataSource, string sql)
        {
            await using var command = dataSource.CreateCommand(sql);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        [Test]
        public async Task ANullBuildWhoseWorkersAllFailEndsWithTheirError()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            await StoreCorruptRowsAsync(database.DataSource, Environment.ProcessorCount + 400);

            var error = Assert.ThrowsAsync<FormatException>(() => ProteinScoreNull.BuildAsync(database.DataSource, [NullQuery()]).WaitAsync(patience));
            Assert.That(error!.Message, Does.Contain("ZCGP"));
        }

        [Test]
        public async Task ANullWithNothingToCountLeavesTheStoredOne()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            await using (var stored = database.DataSource.CreateCommand(
                "insert into protein_score_null (method_version, bucket, queries, pairs, exceed) values ($1, 0, 1, 1, array[1, 0]::bigint[])"))
            {
                stored.Parameters.AddWithValue(ProteinScoreNull.MethodVersion);
                await stored.ExecuteNonQueryAsync();
            }

            Assert.ThrowsAsync<ArgumentException>(() => ProteinScoreNull.BuildAsync(database.DataSource, []), "no queries");
            Assert.ThrowsAsync<ArgumentException>(() => ProteinScoreNull.BuildAsync(database.DataSource, [NullQuery()]), "no gene to meet");
            Assert.That(await CountAsync(database.DataSource, "select count(*) from protein_score_null"), Is.EqualTo(1));
        }

        [Test]
        public async Task AHomologPassWhoseWorkersAllFailEndsWithTheirError()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            await StoreQuerySetAsync(database.DataSource);
            await StoreCorruptRowsAsync(database.DataSource, 400);

            var error = Assert.ThrowsAsync<FormatException>(() =>
                new ProteinHomolog().RunAsync(database.DataSource, new ExperimentContext(2, _ => { }), default).WaitAsync(patience));
            Assert.That(error!.Message, Does.Contain("ZCGP"));
        }

        [Test]
        public async Task ARecordStoredDuringAHomologPassIsLeftOut()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            await StoreQuerySetAsync(database.DataSource);
            bool stored = false;
            // The experiment reports its queries after it has read the records and before it reads their genes.
            void StoreAnother(string message)
            {
                if (stored) return;
                stored = true;
                ProteinSearchTests.StoreGenesAsync("homolog", "late", [(ProteinSearchTests.RandomGene(620, seed: 3_102), false, 3)], database.DataSource)
                    .GetAwaiter().GetResult();
            }

            var result = await new ProteinHomolog().RunAsync(database.DataSource, new ExperimentContext(2, StoreAnother), default).WaitAsync(patience);

            Assert.That(stored, Is.True);
            Assert.That(result.Files, Has.Count.EqualTo(1));
        }
    }
}
