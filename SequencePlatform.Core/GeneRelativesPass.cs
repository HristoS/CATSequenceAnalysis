using Npgsql;
using NpgsqlTypes;

namespace SequencePlatform.Core
{
    /// <summary>What the relatives pass found for one genome (migration 0036); the numbers are null where the pass stopped before them.</summary>
    /// <param name="Relatives">The accessions of the annotated genomes whose proteins were placed.</param>
    /// <param name="Proteins">How many proteins were placed in all.</param>
    /// <param name="Placed">The placements kept after overlaps, before the genes' ends were set: the gate's numerator.</param>
    /// <param name="PlacedPerProtein">The gate's number: <paramref name="Placed"/> over the proteins of one relative (<see cref="RelativesGeneFinder.PlacedPerProtein"/>).</param>
    public sealed record RelativesOutcome(string Status, IReadOnlyList<string> Relatives, int? Proteins = null, int? Placed = null, int? Genes = null,
        double? PlacedPerProtein = null, string? FinderVersion = null, string? Detail = null);

    /// <summary>
    /// What <c>backfill-genes-relatives</c> found for each genome it judged, in gene_relatives_pass: a genome with an outcome is skipped by a
    /// rerun, unless the rerun retries the ones that only lacked a bigger machine or a working miniprot (<see cref="Retryable"/>).
    /// </summary>
    public static class GeneRelativesPass
    {
        public const string Done = "done";
        /// <summary>Too few of the relatives' proteins landed on the genome (<see cref="RelativesGeneFinder.MinPlacedPerProtein"/>); nothing was written.</summary>
        public const string PoorRelative = "poor_relative";
        public const string NoRelative = "no_relative";
        public const string TooLarge = "too_large";
        /// <summary>The genome NCBI serves isn't the record's: its length or dinucleotide counts differ.</summary>
        public const string Mismatch = "mismatch";
        public const string Unsupported = "unsupported";
        public const string Failed = "failed";

        /// <summary>The outcomes a rerun may try again with --retry: nothing about the genome or its relatives changed them, the machine did.</summary>
        public static readonly IReadOnlyList<string> Retryable = [TooLarge, Failed];

        /// <summary>Records (or replaces) one genome's outcome inside the caller's transaction.</summary>
        public static async Task WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, RelativesOutcome outcome)
        {
            await using var upsert = new NpgsqlCommand(
                "insert into gene_relatives_pass (sequence_id, status, relatives, proteins, placed, genes, placed_per_protein, finder_version, detail) " +
                "values ($1, $2, $3, $4, $5, $6, $7, $8, $9) on conflict (sequence_id) do update set status = excluded.status, " +
                "relatives = excluded.relatives, proteins = excluded.proteins, placed = excluded.placed, genes = excluded.genes, " +
                "placed_per_protein = excluded.placed_per_protein, finder_version = excluded.finder_version, detail = excluded.detail, checked_at = now()",
                connection, transaction);
            upsert.Parameters.AddWithValue(sequenceId);
            upsert.Parameters.AddWithValue(outcome.Status);
            upsert.Parameters.AddWithValue(outcome.Relatives.ToArray());
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Integer, Value = (object?)outcome.Proteins ?? DBNull.Value });
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Integer, Value = (object?)outcome.Placed ?? DBNull.Value });
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Integer, Value = (object?)outcome.Genes ?? DBNull.Value });
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Real, Value = outcome.PlacedPerProtein is { } ratio ? (float)ratio : DBNull.Value });
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Text, Value = (object?)outcome.FinderVersion ?? DBNull.Value });
            upsert.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Text, Value = (object?)outcome.Detail ?? DBNull.Value });
            await upsert.ExecuteNonQueryAsync();
        }

        public static async Task<RelativesOutcome?> ReadAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select status, relatives, proteins, placed, genes, placed_per_protein, finder_version, detail from gene_relatives_pass where sequence_id = $1");
            command.Parameters.AddWithValue(sequenceId);
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            if (!await reader.ReadAsync(cancellationToken)) return null;
            return new RelativesOutcome(reader.GetString(0), reader.GetFieldValue<string[]>(1), Int(reader, 2), Int(reader, 3), Int(reader, 4),
                reader.IsDBNull(5) ? null : reader.GetFloat(5), reader.IsDBNull(6) ? null : reader.GetString(6), reader.IsDBNull(7) ? null : reader.GetString(7));
        }

        /// <summary>
        /// The accessions of the genomes a record's genes were placed from; empty unless its layer is the one the pass wrote (a layer an
        /// annotation replaced since stops being a relatives layer, whatever the outcome row still says).
        /// </summary>
        public static async Task<IReadOnlyList<string>> RelativesOfLayerAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select p.relatives from gene_relatives_pass p join gene_name n on n.sequence_id = p.sequence_id " +
                "where p.sequence_id = $1 and p.status = $2 and n.source = $3 and n.finder = $4");
            command.Parameters.AddWithValue(sequenceId);
            command.Parameters.AddWithValue(Done);
            command.Parameters.AddWithValue(GenePrediction.Source);
            command.Parameters.AddWithValue(GeneFinder.MiniprotRelatives);
            return await command.ExecuteScalarAsync(cancellationToken) as string[] ?? [];
        }

        /// <summary>How many genomes have each outcome.</summary>
        public static async Task<Dictionary<string, long>> CountsAsync(NpgsqlDataSource dataSource)
        {
            await using var command = dataSource.CreateCommand("select status, count(*) from gene_relatives_pass group by status order by status");
            var counts = new Dictionary<string, long>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) counts[reader.GetString(0)] = reader.GetInt64(1);
            return counts;
        }

        private static int? Int(NpgsqlDataReader reader, int column) => reader.IsDBNull(column) ? null : reader.GetInt32(column);
    }
}
