using System.Globalization;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// One cell's summary as build-null stored it (migration 0028). Scores are best-alignment scores of unrelated pairs; a quantile q is the
    /// sorted scores' element max(1, ceil(q n)). Above <c>TenthHighest</c> fewer than 10 scores remain, so a p there is only a bound.
    /// </summary>
    public sealed record ScoreNullCellSummary(string Source, int WindowSize, int WindowsBucket, int OffsetsBucket, int SampleCount, float Median,
        float P90, float P99, float P999, float TenthHighest, float MaxScore, DateTime BuiltAt);

    /// <summary>score_null I/O (migration 0007): one row per <see cref="ScoreNullCell"/>, and a CSV export of the same.</summary>
    public static class ScoreNullStore
    {
        public const string Genome = "genome";
        public const string Fragment = "fragment";
        public const string Permuted = "permuted";

        /// <summary>Replaces every cell of this method, version and source in one transaction.</summary>
        public static async Task SaveAsync(NpgsqlDataSource dataSource, string method, string methodVersion, string source,
            IReadOnlyCollection<ScoreNullCell> cells)
        {
            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await using (var delete = new NpgsqlCommand(
                "delete from score_null where method = $1 and method_version = $2 and source = $3", connection, transaction))
            {
                delete.Parameters.AddWithValue(method);
                delete.Parameters.AddWithValue(methodVersion);
                delete.Parameters.AddWithValue(source);
                await delete.ExecuteNonQueryAsync();
            }

            foreach (var cell in cells)
            {
                await using var insert = new NpgsqlCommand(
                    "insert into score_null (method, method_version, source, window_size, windows_bucket, offsets_bucket, scores, " +
                    "sample_count, median, p90, p99, p999, tenth_highest, max_score) " +
                    "values ($1, $2, $3, $4, $5, $6, $7, $8, $9, $10, $11, $12, $13, $14)", connection, transaction);
                var p = insert.Parameters;
                var sorted = cell.SortedScores;
                p.AddWithValue(method);
                p.AddWithValue(methodVersion);
                p.AddWithValue(source);
                p.AddWithValue(cell.WindowSize);
                p.AddWithValue((short)cell.WindowsBucket);
                p.AddWithValue((short)cell.OffsetsBucket);
                p.AddWithValue(sorted);
                p.AddWithValue(sorted.Length);
                foreach (double q in new[] { 0.5, 0.9, 0.99, 0.999 }) p.AddWithValue(Quantile(sorted, q));
                p.AddWithValue(sorted[Math.Max(0, sorted.Length - 10)]);
                p.AddWithValue(sorted[^1]);
                await insert.ExecuteNonQueryAsync();
            }
            await transaction.CommitAsync();
        }

        // As migration 0028 computes it: element max(1, ceil(q n)), one-based.
        private static float Quantile(float[] sorted, double q) => sorted[Math.Max(1, (int)Math.Ceiling(q * sorted.Length)) - 1];

        /// <summary>Every cell's stored summary for this method and version, by source, window size and buckets.</summary>
        public static async Task<List<ScoreNullCellSummary>> SummariesAsync(NpgsqlDataSource dataSource, string method, string methodVersion,
            CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select source, window_size, windows_bucket, offsets_bucket, sample_count, median, p90, p99, p999, tenth_highest, max_score, built_at " +
                "from score_null where method = $1 and method_version = $2 order by source, window_size, windows_bucket, offsets_bucket");
            command.Parameters.AddWithValue(method);
            command.Parameters.AddWithValue(methodVersion);
            var summaries = new List<ScoreNullCellSummary>();
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
                summaries.Add(new ScoreNullCellSummary(reader.GetString(0), reader.GetInt32(1), reader.GetInt16(2), reader.GetInt16(3),
                    reader.GetInt32(4), reader.GetFloat(5), reader.GetFloat(6), reader.GetFloat(7), reader.GetFloat(8), reader.GetFloat(9),
                    reader.GetFloat(10), reader.GetDateTime(11)));
            return summaries;
        }

        /// <summary>
        /// One cell's survival curve: at most <paramref name="points"/> scores, spaced evenly in log p so the tail is drawn as finely as the
        /// bulk, each with log10 p = log10((scores at or above it + 1) / (n + 1)) as <see cref="ScoreNullCell.PValue"/> computes it.
        /// </summary>
        /// <returns>null when the cell doesn't exist.</returns>
        public static async Task<(int SampleCount, List<(float Score, double Log10P)> Curve)?> CurveAsync(NpgsqlDataSource dataSource, string method,
            string methodVersion, string source, int windowSize, int windowsBucket, int offsetsBucket, int points = 200,
            CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select scores from score_null where method = $1 and method_version = $2 and source = $3 and window_size = $4 " +
                "and windows_bucket = $5 and offsets_bucket = $6");
            command.Parameters.AddWithValue(method);
            command.Parameters.AddWithValue(methodVersion);
            command.Parameters.AddWithValue(source);
            command.Parameters.AddWithValue(windowSize);
            command.Parameters.AddWithValue((short)windowsBucket);
            command.Parameters.AddWithValue((short)offsetsBucket);
            if (await command.ExecuteScalarAsync(cancellationToken) is not float[] sorted || sorted.Length == 0) return null;
            int n = sorted.Length;
            // Exceedances k = n - i for the score at index i; take k from n down to 1 on a log scale, so the curve's last points are the tail.
            var indices = Enumerable.Range(0, points)
                .Select(j => n - (int)Math.Round(Math.Pow(n, 1 - j / (double)(points - 1))))
                .Select(i => Math.Clamp(i, 0, n - 1)).Distinct().ToList();
            var curve = indices.Select(i => (sorted[i], Math.Log10((n - i + 1.0) / (n + 1.0)))).ToList();
            return (n, curve);
        }

        /// <returns>null when no cell of this method, version and source has been built.</returns>
        public static async Task<ScoreNull?> LoadAsync(NpgsqlDataSource dataSource, string method, string methodVersion, string source,
            CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select window_size, windows_bucket, offsets_bucket, scores from score_null " +
                "where method = $1 and method_version = $2 and source = $3");
            command.Parameters.AddWithValue(method);
            command.Parameters.AddWithValue(methodVersion);
            command.Parameters.AddWithValue(source);

            var cells = new List<ScoreNullCell>();
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
                cells.Add(new ScoreNullCell(reader.GetInt32(0), reader.GetInt16(1), reader.GetInt16(2), reader.GetFieldValue<float[]>(3)));
            return cells.Count == 0 ? null : new ScoreNull(cells);
        }

        /// <summary>
        /// Source, WindowSize, WindowsBucket, OffsetsBucket, SampleCount, then the sorted scores space-separated: what the
        /// analysis tests read without a database (results/S36_ScoreNull.csv).
        /// </summary>
        public static void WriteCsv(TextWriter writer, IEnumerable<(string Source, ScoreNullCell Cell)> cells)
        {
            writer.WriteLine("Source, WindowSize, WindowsBucket, OffsetsBucket, SampleCount, Scores");
            foreach (var (source, c) in cells)
                writer.WriteLine(string.Join(", ", source, c.WindowSize, c.WindowsBucket, c.OffsetsBucket, c.SortedScores.Length,
                    string.Join(' ', c.SortedScores.Select(s => s.ToString("R", CultureInfo.InvariantCulture)))));
        }
    }
}
