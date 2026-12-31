global using NUnit.Framework;
using Npgsql;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// C5: every test run gets its own sequence_platform_test_&lt;random&gt; database on the server named by
    /// <see cref="ConnectionString"/>, migrated from scratch and dropped afterwards, so tests never touch
    /// the real catalogue and two runs can't collide.
    /// </summary>
    [SetUpFixture]
    public sealed class ThrowawayDatabase
    {
        private static Separate shared = null!;

        public static NpgsqlDataSource DataSource => shared.DataSource;

        /// <summary>
        /// The same database as <see cref="Database.AppRole"/>, as the hosted API and worker connect (S6.4), so a write the role lacks
        /// fails a test here rather than on the server. The test user switches role at connect (<c>-c role=</c>), which drops its own
        /// powers, so no password is set on the role.
        /// </summary>
        public static NpgsqlDataSource AppDataSource { get; private set; } = null!;

        /// <summary>
        /// One more database, for a test that needs a catalogue to itself: rows no reader can parse, or an answer computed over every
        /// record. Dropped on dispose.
        /// </summary>
        public sealed class Separate : IAsyncDisposable
        {
            private readonly NpgsqlConnectionStringBuilder settings;

            private Separate(NpgsqlConnectionStringBuilder settings)
            {
                this.settings = settings;
                DataSource = NpgsqlDataSource.Create(settings.ConnectionString);
            }

            public NpgsqlDataSource DataSource { get; }

            public string ConnectionString => settings.ConnectionString;

            public static async Task<Separate> CreateAsync(bool migrate = true)
            {
                var settings = Database.ConnectionSettings(Core.ConnectionString.Resolve());
                settings.Database = $"sequence_platform_test_{Guid.NewGuid():N}"[..32];
                await Database.EnsureDatabaseAsync(settings);
                var created = new Separate(settings);
                if (migrate) await Database.MigrateAsync(created.DataSource);
                return created;
            }

            public async ValueTask DisposeAsync()
            {
                await DataSource.DisposeAsync();
                var maintenance = new NpgsqlConnectionStringBuilder(settings.ConnectionString) { Database = "postgres", Pooling = false };
                await using var connection = new NpgsqlConnection(maintenance.ConnectionString);
                await connection.OpenAsync();
                // The name was generated above from hex digits only, so it's safe to splice in.
                await using var drop = new NpgsqlCommand($"drop database if exists {settings.Database} with (force)", connection);
                await drop.ExecuteNonQueryAsync();
            }
        }

        [OneTimeSetUp]
        public async Task CreateAsync()
        {
            shared = await Separate.CreateAsync();
            AppDataSource = NpgsqlDataSource.Create(new NpgsqlConnectionStringBuilder(shared.ConnectionString)
            {
                Options = $"-c role={Database.AppRole}",
            }.ConnectionString);
        }

        [OneTimeTearDown]
        public async Task DropAsync()
        {
            await AppDataSource.DisposeAsync();
            await shared.DisposeAsync();
        }

        // Each test uses its own provider so tests sharing the database can filter to their own rows.
        public static async Task<long> InsertRecordAsync(string provider, string accession, long lengthBp, string kind = "virus",
            NpgsqlDataSource? dataSource = null)
        {
            await using var command = (dataSource ?? DataSource).CreateCommand(
                "with s as (insert into sequence_source (provider, url, accession, retrieved_at, raw_sha256, raw_byte_size) " +
                "values ($1, 'test://' || $2, $2, now(), '\\x00', 0) returning id) " +
                "insert into sequence_record (source_id, record_id, name, kind, data_class, length_bp) " +
                "select id, $2, 'test ' || $2, $3, 'public_microbe', $4 from s returning id");
            command.Parameters.AddWithValue(provider);
            command.Parameters.AddWithValue(accession);
            command.Parameters.AddWithValue(kind);
            command.Parameters.AddWithValue(lengthBp);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        // A user's private upload (D3): provider 'user upload', no URL or accession, an owner.
        public static async Task<long> InsertUploadAsync(long ownerId, string recordId, long lengthBp, string kind = "virus",
            NpgsqlDataSource? dataSource = null)
        {
            await using var command = (dataSource ?? DataSource).CreateCommand(
                "with s as (insert into sequence_source (provider, retrieved_at, raw_sha256, raw_byte_size, owner_id) " +
                "values ('user upload', now(), '\\x00', 0, $1) returning id) " +
                "insert into sequence_record (source_id, record_id, name, kind, data_class, length_bp) " +
                "select id, $2, 'upload ' || $2, $3, 'restricted', $4 from s returning id");
            command.Parameters.AddWithValue(ownerId);
            command.Parameters.AddWithValue(recordId);
            command.Parameters.AddWithValue(kind);
            command.Parameters.AddWithValue(lengthBp);
            return (long)(await command.ExecuteScalarAsync())!;
        }
    }
}
