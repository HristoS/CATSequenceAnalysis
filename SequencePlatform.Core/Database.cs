using System.Reflection;
using Npgsql;

namespace SequencePlatform.Core
{
    /// <summary>
    /// Connection handling and schema migrations, shared by every platform host. Where the
    /// connection string comes from is the host's business (the Ingest and tests:
    /// <see cref="ConnectionString"/>; the API: ASP.NET configuration), so this takes it as given.
    /// </summary>
    public static class Database
    {
        /// <summary>The least-privilege role the API and the worker connect as when hosted (migration 0021).</summary>
        public const string AppRole = "sequence_app";
        public const string AppPasswordVariable = "SEQUENCE_APP_PASSWORD";
        private const string defaultDatabaseName = "sequence_platform";
        // The advisory lock a migration run holds, so that two at once don't apply the same script.
        private const long migrationLock = 7_236_001;

        public static NpgsqlConnectionStringBuilder ConnectionSettings(string connectionString)
        {
            var settings = new NpgsqlConnectionStringBuilder(connectionString);
            if (string.IsNullOrEmpty(settings.Database)) settings.Database = defaultDatabaseName;
            return settings;
        }

        // Creates the platform database if it doesn't exist yet. Connects to the server's
        // maintenance database for that one statement; nothing else on the server is touched.
        public static async Task EnsureDatabaseAsync(NpgsqlConnectionStringBuilder settings)
        {
            var maintenance = new NpgsqlConnectionStringBuilder(settings.ConnectionString) { Database = "postgres" };
            await using var connection = new NpgsqlConnection(maintenance.ConnectionString);
            await connection.OpenAsync();

            await using var exists = new NpgsqlCommand("select 1 from pg_database where datname = $1", connection);
            exists.Parameters.AddWithValue(settings.Database!);
            if (await exists.ExecuteScalarAsync() is not null) return;

            // Identifiers can't be parameters; the name is validated to a plain identifier first.
            if (!System.Text.RegularExpressions.Regex.IsMatch(settings.Database!, "^[a-z_][a-z0-9_]*$"))
                throw new InvalidOperationException($"Refusing to create database with unusual name '{settings.Database}'.");
            await using var create = new NpgsqlCommand($"create database {settings.Database} encoding 'UTF8' template template0", connection);
            await create.ExecuteNonQueryAsync();
            Console.WriteLine($"Created database {settings.Database}.");
        }

        // Applies embedded Migrations/*.sql in name order, each in its own transaction, recording
        // applied versions so re-running is a no-op. Same files for local PG, Supabase and TencentDB.
        public static async Task MigrateAsync(NpgsqlDataSource dataSource)
        {
            await using var connection = await dataSource.OpenConnectionAsync();
            // No time limit, here or on a script: a second run waits for as long as the first one's migrations take.
            await using (var take = new NpgsqlCommand($"select pg_advisory_lock({migrationLock})", connection) { CommandTimeout = 0 })
                await take.ExecuteNonQueryAsync();
            try
            {
                await ApplyPendingAsync(connection);
            }
            finally
            {
                if (connection.State == System.Data.ConnectionState.Open)
                {
                    await using var release = new NpgsqlCommand($"select pg_advisory_unlock({migrationLock})", connection);
                    await release.ExecuteNonQueryAsync();
                }
            }
        }

        /// <summary>
        /// The embedded migrations <c>schema_migration</c> doesn't record, in name order: all of them where the table doesn't exist. It only reads.
        /// Versions the database has and this build doesn't know are no concern of it.
        /// </summary>
        public static async Task<IReadOnlyList<string>> PendingMigrationsAsync(NpgsqlDataSource dataSource)
        {
            var applied = new HashSet<string>(StringComparer.Ordinal);
            await using (var exists = dataSource.CreateCommand("select to_regclass('schema_migration') is not null"))
            {
                if ((bool)(await exists.ExecuteScalarAsync())!)
                {
                    await using var command = dataSource.CreateCommand("select version from schema_migration");
                    await using var reader = await command.ExecuteReaderAsync();
                    while (await reader.ReadAsync()) applied.Add(reader.GetString(0));
                }
            }
            return Scripts().Select(s => s.Version).Where(v => !applied.Contains(v)).ToList();
        }

        private static IEnumerable<(string Version, string Resource)> Scripts()
        {
            const string folder = ".Migrations.";
            return Assembly.GetExecutingAssembly().GetManifestResourceNames()
                .Where(n => n.EndsWith(".sql", StringComparison.Ordinal) && n.Contains(folder))
                .OrderBy(n => n, StringComparer.Ordinal)
                .Select(n => (n.Substring(n.IndexOf(folder, StringComparison.Ordinal) + folder.Length), n));
        }

        private static async Task ApplyPendingAsync(NpgsqlConnection connection)
        {
            await using (var init = new NpgsqlCommand(
                "create table if not exists schema_migration (version text primary key, applied_at timestamptz not null default now())",
                connection))
                await init.ExecuteNonQueryAsync();

            var assembly = Assembly.GetExecutingAssembly();
            foreach (var (version, resource) in Scripts())
            {
                await using (var check = new NpgsqlCommand("select 1 from schema_migration where version = $1", connection))
                {
                    check.Parameters.AddWithValue(version);
                    if (await check.ExecuteScalarAsync() is not null) continue;
                }

                using var reader = new StreamReader(assembly.GetManifestResourceStream(resource)!);
                var sql = await reader.ReadToEndAsync();

                await using var transaction = await connection.BeginTransactionAsync();
                await using (var apply = new NpgsqlCommand(sql, connection, transaction) { CommandTimeout = 0 })
                    await apply.ExecuteNonQueryAsync();
                await using (var record = new NpgsqlCommand("insert into schema_migration (version) values ($1)", connection, transaction))
                {
                    record.Parameters.AddWithValue(version);
                    await record.ExecuteNonQueryAsync();
                }
                await transaction.CommitAsync();
                Console.WriteLine($"Applied migration {version}.");
            }
        }

        /// <summary>
        /// Lets <see cref="AppRole"/> (migration 0021, created without login) log in with this password: the hosted stack's API and worker
        /// connect as it, never as the owner. The password comes from the environment (<see cref="AppPasswordVariable"/>), never the repo.
        /// </summary>
        public static async Task SetAppPasswordAsync(NpgsqlDataSource dataSource, string password)
        {
            if (string.IsNullOrWhiteSpace(password)) throw new ArgumentException($"{AppPasswordVariable} is empty.");
            await using var connection = await dataSource.OpenConnectionAsync();
            // A password can't be a statement parameter; format's %L quotes it as a literal on the server.
            await using var build = new NpgsqlCommand($"select format('alter role {AppRole} login password %L', $1::text)", connection);
            build.Parameters.AddWithValue(password);
            await using var alter = new NpgsqlCommand((string)(await build.ExecuteScalarAsync())!, connection);
            await alter.ExecuteNonQueryAsync();
        }
    }
}
