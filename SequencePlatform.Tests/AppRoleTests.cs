using Npgsql;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    // S6.4: the role the hosted API and worker connect as (migration 0021). The API tests already run as it (ApiHost), which shows it has
    // every right they use; these show it has nothing beyond that.
    public class AppRoleTests
    {
        private const string insufficientPrivilege = "42501";

        [Test]
        public async Task TheApiDataSourceRunsAsTheAppRoleWithoutSuperuser()
        {
            await using var command = ThrowawayDatabase.AppDataSource.CreateCommand(
                "select current_user, (select rolsuper from pg_roles where rolname = current_user)");
            await using var reader = await command.ExecuteReaderAsync();
            Assert.That(await reader.ReadAsync(), Is.True);
            Assert.That(reader.GetString(0), Is.EqualTo(Database.AppRole));
            Assert.That(reader.GetBoolean(1), Is.False);
        }

        [TestCase("select count(*) from sequence_record")]
        [TestCase("select count(*) from gene_profile_codon")]
        [TestCase("select count(*) from app_user")]
        public async Task ItReadsTheCatalogue(string sql)
        {
            await using var command = ThrowawayDatabase.AppDataSource.CreateCommand(sql);
            Assert.That(await command.ExecuteScalarAsync(), Is.GreaterThanOrEqualTo(0L));
        }

        // A sample of what the API never does: write the computed layers or users, change the schema, run a program on the server.
        [TestCase("delete from protein_family")]
        [TestCase("update gene_name_text set name = name")]
        [TestCase("update sequence_record set name = name")]
        [TestCase("delete from sequence_record")]
        [TestCase("insert into app_user (name, api_key_sha256) values ('intruder', sha256('x'))")]
        [TestCase("update app_user set disabled_at = null")]
        [TestCase("delete from score_null")]
        [TestCase("truncate search_run cascade")]
        [TestCase("drop table search_hit")]
        [TestCase("create table intruder (id int)")]
        [TestCase("alter table sequence_record add column intruder int")]
        [TestCase("copy (select 1) to program 'echo intruder'")]
        [TestCase("create role intruder")]
        [TestCase("update app_user set is_admin = true")]
        [TestCase("delete from experiment_job")]
        [TestCase("delete from experiment_query")]
        [TestCase("insert into experiment_run (name, title, question, verdict, snapshot, script, summary) values ('intruder', 't', 'q', 'pass', 's', 'x', '{}')")]
        public async Task ItCannotDoWhatTheApiNeverDoes(string sql)
        {
            await using var command = ThrowawayDatabase.AppDataSource.CreateCommand(sql);
            var error = Assert.ThrowsAsync<PostgresException>(async () => await command.ExecuteNonQueryAsync());
            Assert.That(error!.SqlState, Is.EqualTo(insufficientPrivilege), error.MessageText);
        }

        // Migration 0029 (C4b): it writes gene layers, but only an upload's; a catalogue record's gene rows, names and k-mers are out of its reach.
        [Test]
        public async Task ItWritesTheGeneLayerOfUploadsOnly()
        {
            long owner;
            await using (var user = ThrowawayDatabase.DataSource.CreateCommand(
                "insert into app_user (name, api_key_sha256) values ('gene-layer-owner', sha256(gen_random_uuid()::text::bytea)) returning id"))
                owner = (long)(await user.ExecuteScalarAsync())!;
            long catalogue = await ThrowawayDatabase.InsertRecordAsync("app-role-genes", "AR000001", 3_000, "bacterium");
            long upload = await ThrowawayDatabase.InsertUploadAsync(owner, "ar-upload", 3_000, "bacterium");
            const string insertRow = "insert into gene_profile_codon (sequence_id, bucket, format_version, gene_count, window_count, payload, byte_size, sha256) " +
                "values ($1, 0, 4, 0, 0, '\\x00', 1, '\\x00')";
            const string insertResidueRow = "insert into gene_profile_residue (sequence_id, bucket, format_version, gene_count, window_count, payload, byte_size, sha256) " +
                "values ($1, 0, 6, 0, 0, '\\x00', 1, '\\x00')";
            const string insertName = "insert into gene_name (sequence_id, source, names, named) values ($1, 'upload', '{}', 0)";
            const string insertKmers = "insert into protein_kmer (sequence_id, k, format_version, status) values ($1, 4, 1, 'no_cds')";

            async Task<int> Run(NpgsqlDataSource source, string sql, long id)
            {
                await using var command = source.CreateCommand(sql);
                command.Parameters.AddWithValue(id);
                return await command.ExecuteNonQueryAsync();
            }

            foreach (var sql in new[] { insertRow, insertResidueRow, insertName, insertKmers })
            {
                Assert.That(await Run(ThrowawayDatabase.AppDataSource, sql, upload), Is.EqualTo(1), sql);
                var error = Assert.ThrowsAsync<PostgresException>(() => Run(ThrowawayDatabase.AppDataSource, sql, catalogue));
                Assert.That(error!.SqlState, Is.EqualTo(insufficientPrivilege), sql);
                await Run(ThrowawayDatabase.DataSource, sql, catalogue);   // the Ingest, as the owner, still writes it
            }

            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "delete from gene_profile_codon where sequence_id = $1", catalogue), Is.Zero);
            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "delete from gene_profile_residue where sequence_id = $1", catalogue), Is.Zero);
            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "update protein_kmer set status = 'missing' where sequence_id = $1", catalogue), Is.Zero);
            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "update gene_name set named = 1 where sequence_id = $1", catalogue), Is.Zero);
            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "delete from gene_profile_codon where sequence_id = $1", upload), Is.EqualTo(1));
            Assert.That(await Run(ThrowawayDatabase.AppDataSource, "delete from gene_profile_residue where sequence_id = $1", upload), Is.EqualTo(1));
            await using var left = ThrowawayDatabase.DataSource.CreateCommand(
                "select (select count(*) from gene_profile_codon where sequence_id = $1) + (select count(*) from gene_profile_residue where sequence_id = $1) " +
                "+ (select count(*) from gene_name where sequence_id = $1 and named = 0) + (select count(*) from protein_kmer where sequence_id = $1 and status = 'no_cds')");
            left.Parameters.AddWithValue(catalogue);
            Assert.That(await left.ExecuteScalarAsync(), Is.EqualTo(4L), "the catalogue record's rows are untouched");
            // The placeholder rows aren't real gene profiles: other tests verify every stored row.
            await Run(ThrowawayDatabase.DataSource, "delete from gene_profile_codon where sequence_id = $1", catalogue);
            await Run(ThrowawayDatabase.DataSource, "delete from gene_profile_residue where sequence_id = $1", catalogue);
        }

        // migrate gives the role a login from SEQUENCE_APP_PASSWORD; the password is quoted on the server, so any character is safe.
        // The role belongs to the whole server, so the test takes the login away again.
        [Test]
        public async Task SetAppPasswordLetsTheRoleLogInWithThatPassword()
        {
            var password = $"it's \"{Guid.NewGuid():N}\" \\ %L";
            try
            {
                await Database.SetAppPasswordAsync(ThrowawayDatabase.DataSource, password);
                var settings = new NpgsqlConnectionStringBuilder(ThrowawayDatabase.DataSource.ConnectionString)
                {
                    Username = Database.AppRole,
                    Password = password,
                    Pooling = false,
                };
                await using var connection = new NpgsqlConnection(settings.ConnectionString);
                await connection.OpenAsync();
                await using var command = new NpgsqlCommand("select current_user", connection);
                Assert.That(await command.ExecuteScalarAsync(), Is.EqualTo(Database.AppRole));
            }
            finally
            {
                await using var reset = ThrowawayDatabase.DataSource.CreateCommand($"alter role {Database.AppRole} nologin password null");
                await reset.ExecuteNonQueryAsync();
            }
        }
    }
}
