using Npgsql;

namespace SequencePlatform.Core
{
    /// <summary>
    /// What the residue pass (L41 phase 3b, migration 0030) found for each record stored before 0030, in gene_residue_pass: a record with
    /// an outcome is skipped by a rerun, unless the rerun retries those not <see cref="Done"/>. Records written since 0030 get their
    /// residue rows from the gene passes themselves and never need the pass.
    /// </summary>
    public static class GeneResiduePass
    {
        public const string Done = "done";
        /// <summary>The download isn't the profiled record (SHA-256 or dinucleotide counts differ).</summary>
        public const string Mismatch = "mismatch";
        /// <summary>The download doesn't hold the record.</summary>
        public const string Missing = "missing";
        /// <summary>The provider's coding sequences no longer give the stored codon gene list; nothing written, so gene indices agree across layers.</summary>
        public const string GenesDiffer = "genes_differ";
        /// <summary>An NCBI CDS file whose SHA-256 differs from the one the gene layer recorded.</summary>
        public const string CdsChanged = "cds_changed";

        /// <summary>Records (or replaces) one record's outcome inside the caller's transaction.</summary>
        public static async Task WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, string status, string? detail)
        {
            await using var upsert = new NpgsqlCommand(
                "insert into gene_residue_pass (sequence_id, status, detail) values ($1, $2, $3) " +
                "on conflict (sequence_id) do update set status = excluded.status, detail = excluded.detail, checked_at = now()", connection, transaction);
            upsert.Parameters.AddWithValue(sequenceId);
            upsert.Parameters.AddWithValue(status);
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlTypes.NpgsqlDbType.Text, Value = (object?)detail ?? DBNull.Value });
            await upsert.ExecuteNonQueryAsync();
        }

        /// <summary>How many records have each outcome.</summary>
        public static async Task<Dictionary<string, long>> CountsAsync(NpgsqlDataSource dataSource)
        {
            await using var command = dataSource.CreateCommand("select status, count(*) from gene_residue_pass group by status order by status");
            var counts = new Dictionary<string, long>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) counts[reader.GetString(0)] = reader.GetInt64(1);
            return counts;
        }

        /// <summary>
        /// SQL that is true for a record r the pass still has to judge: it has a codon gene layer (a bucket 0 row) but no residue rows, and
        /// no outcome yet or, when <paramref name="retryParameter"/> (a boolean parameter such as "$4") is true, an outcome other than
        /// <see cref="Done"/>.
        /// </summary>
        public static string PendingSql(string retryParameter) =>
            $"exists (select 1 from {GeneProfiles.Table} g where g.sequence_id = r.id and g.bucket = 0) " +
            $"and not exists (select 1 from {GeneProfiles.ResidueTable} x where x.sequence_id = r.id and x.bucket = 0) and not exists (" +
            $"select 1 from gene_residue_pass p where p.sequence_id = r.id and (p.status = '{Done}' or not {retryParameter}))";
    }
}
