using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>The score null's cells for the current profile method.</summary>
    /// <param name="BuiltAt">When the newest cell was built; null when no null is built.</param>
    public sealed record NullSummaryResponse(string Method, string MethodVersion, DateTime? BuiltAt, IReadOnlyList<NullCellResponse> Cells);

    /// <summary>One cell: which queries it serves, how many scores it holds and how they are spread.</summary>
    /// <param name="MinWindows">The shorter profile's window counts the windows bucket covers (bucket b: from 2^(b/2) up to 2^((b+1)/2)).</param>
    /// <param name="MinOffsets">The offsets-tried counts the offsets bucket covers.</param>
    /// <param name="MinLog10P">The smallest p this cell can give, log10(1 / (n + 1)): a hit beyond every score gets this, as a bound.</param>
    /// <param name="TenthHighest">Above this score fewer than 10 null scores remain, so p is reported as an upper bound.</param>
    public sealed record NullCellResponse(string Source, int WindowSize, int WindowsBucket, int OffsetsBucket, int MinWindows, int MaxWindows,
        int MinOffsets, int MaxOffsets, int SampleCount, double MinLog10P, float Median, float P90, float P99, float P999, float TenthHighest,
        float MaxScore)
    {
        public static NullCellResponse From(ScoreNullCellSummary c)
        {
            var (minWindows, maxWindows) = Covered(c.WindowsBucket);
            var (minOffsets, maxOffsets) = Covered(c.OffsetsBucket);
            return new NullCellResponse(c.Source, c.WindowSize, c.WindowsBucket, c.OffsetsBucket, minWindows, maxWindows, minOffsets, maxOffsets,
                c.SampleCount, Math.Round(Math.Log10(1.0 / (c.SampleCount + 1)), 4), c.Median, c.P90, c.P99, c.P999, c.TenthHighest, c.MaxScore);
        }

        // ScoreNull.Bucket is floor(2 log2 count): the whole counts in [2^(b/2), 2^((b+1)/2)).
        private static (int Min, int Max) Covered(int bucket) =>
            ((int)Math.Ceiling(Math.Pow(2, bucket / 2.0)), (int)Math.Ceiling(Math.Pow(2, (bucket + 1) / 2.0)) - 1);
    }

    /// <summary>One cell's survival curve.</summary>
    /// <param name="Points">Scores ascending, each with log10 of the share of null scores at or above it (as p is computed).</param>
    public sealed record NullCurveResponse(string Source, int WindowSize, int WindowsBucket, int OffsetsBucket, int SampleCount,
        IReadOnlyList<NullCurvePoint> Points);

    public sealed record NullCurvePoint(float Score, double Log10P);
}
