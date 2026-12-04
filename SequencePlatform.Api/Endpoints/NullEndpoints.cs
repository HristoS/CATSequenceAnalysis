using Microsoft.AspNetCore.Http.HttpResults;
using Npgsql;
using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>
    /// The score null behind every p and E of find-similar and localization (migration 0007, summaries 0028): what each cell holds and how
    /// its scores fall off, so a reader can see why a hit's E is what it is, and where it is only a bound. Read-only; scores of unrelated
    /// pairs, no sequences.
    /// </summary>
    internal static class NullEndpoints
    {
        public static void MapNull(this WebApplication app)
        {
            var group = app.MapGroup("/api/null").WithTags("Search");

            group.MapGet("/", SummaryAsync)
                .WithName("GetScoreNull")
                .WithSummary("Every cell of the score null with its size and percentiles")
                .WithDescription("A cell is a source (genome: find-similar; fragment: localization; permuted: a control), a window size, a bucket " +
                    "of the shorter profile's window count and a bucket of offsets tried; minWindows to maxWindows and minOffsets to maxOffsets " +
                    "are the counts each bucket covers. minLog10P is the smallest p the cell can give (1 / (n + 1)); above tenthHighest a p is " +
                    "only an upper bound.");

            group.MapGet("/cell", CellAsync)
                .WithName("GetScoreNullCell")
                .WithSummary("One cell's survival curve: score against log10 p, about 200 points, finest in the tail")
                .ProducesProblem(StatusCodes.Status404NotFound);
        }

        private static async Task<Ok<NullSummaryResponse>> SummaryAsync(NpgsqlDataSource dataSource, CancellationToken cancellationToken)
        {
            var cells = await ScoreNullStore.SummariesAsync(dataSource, RecordStore.Method, RecordStore.MethodVersion, cancellationToken);
            return TypedResults.Ok(new NullSummaryResponse(RecordStore.Method, RecordStore.MethodVersion,
                cells.Count == 0 ? null : cells.Max(c => c.BuiltAt), cells.Select(NullCellResponse.From).ToList()));
        }

        private static async Task<Results<Ok<NullCurveResponse>, ProblemHttpResult>> CellAsync(NpgsqlDataSource dataSource, string source,
            int windowSize, int windowsBucket, int offsetsBucket, CancellationToken cancellationToken)
        {
            var found = await ScoreNullStore.CurveAsync(dataSource, RecordStore.Method, RecordStore.MethodVersion, source, windowSize,
                windowsBucket, offsetsBucket, cancellationToken: cancellationToken);
            if (found is not var (sampleCount, curve))
                return TypedResults.Problem("No such cell in the score null.", statusCode: StatusCodes.Status404NotFound);
            return TypedResults.Ok(new NullCurveResponse(source, windowSize, windowsBucket, offsetsBucket, sampleCount,
                curve.Select(p => new NullCurvePoint(p.Score, Math.Round(p.Log10P, 4))).ToList()));
        }
    }
}
