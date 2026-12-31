using System.Collections.Concurrent;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One protein of the null sample: its expected windows, its BV-BRC family, and its own stored gene, which is left out.</summary>
    /// <param name="Protein">Its letters, in memory for the build only; needed for the null of shifted scores.</param>
    public sealed record ProteinNullQuery(ProteinQuery Query, int Family, long SequenceId, int GeneStart, int GeneEnd, bool Reverse,
        string? Protein = null);

    /// <summary>
    /// p and E for protein hits (P7, migration 0019): per query length bucket (<see cref="GeneProfiles.BucketOf"/>), how often genes of
    /// other BV-BRC families score at least s against real proteins, each compared as <see cref="ProteinSearch"/> compares it. p =
    /// (k + 1) / (N + 1) over those protein-gene pairs, E = p times the genes a search scored. Genes with no family are left out of the
    /// sample. The check before building (results/ProteinNull_Check.csv, 411 proteins): the median protein's best same-family hit is
    /// beyond every other-family score of the rest of its band in every band but 333-499 aa (E 0.025), and the spread between proteins at
    /// a fixed score is 20-41x. Past the sample's top score, p is a bound, as in <see cref="ScoreNullCell"/>.
    /// </summary>
    public sealed class ProteinScoreNull
    {
        // "6" since 2026-12-21: the codon layer's score (ZCurveCodonProfile) on the grid from lowestScore. "3" (W3b, 2026-11-25) binned the
        // same score on 0..1, where every pair fell in bin 0 (results/README.md §2, the protein null's real score range). "1" was the
        // unweighted classic score, "2" the weighted one; migration 0027 deleted their rows. Until build-protein-null runs, hits carry no p or E.
        public const string MethodVersion = "6";
        // "7" since 2026-12-21: the residue layer's score (ZCurveResidueProfile, the mixed layout) on the same grid, built beside "6" by
        // build-protein-null --layer residue. "5" was the same score on 0..1, "4" the all-4-bit layout's (L41, migration 0030).
        public const string ResidueMethodVersion = "7";
        // "8" since 2026-12-30: the residue layer scored with ShiftedGeneScore, where each of the query's windows may slide along the protein at
        // a cost per residue moved. Its own version because the shifts raise unrelated genes' scores too, so "7" would make a shifted hit look
        // rarer than it is. Every pair is scored with shifts, though a search shifts only its best ShiftedGeneScore.RescoreTop genes: a search
        // of few genes shifts nearly all it reads, and for the others p is an upper bound. Built by build-protein-null --layer residue
        // --shifted; until then a shifted search reports no p or E.
        public const string ShiftedResidueMethodVersion = "8";

        /// <summary>The method version a layer's null is stored under; <paramref name="shifted"/> picks the one built for shifted scores.</summary>
        public static string MethodVersionOf(GeneLayer layer, bool shifted = false) => layer switch
        {
            GeneLayer.Codon => MethodVersion,
            GeneLayer.Residue => shifted ? ShiftedResidueMethodVersion : ResidueMethodVersion,
            _ => throw new ArgumentException("Only the codon and residue layers have a protein null.", nameof(layer)),
        };
        public const int Bins = 2000;   // score grid of (1 - lowestScore) / Bins from lowestScore to 1
        // Scores are 1 - a mean whitened distance: other-family pairs span -20.2 to -0.35 on both layers and homologs reach about 1, so the
        // grid starts below every pair measured (protein_null_range_check.cs, 2026-12-21). A score below it counts as reaching the lowest edge.
        private const double lowestScore = -25;
        private const int minEmpiricalExceedances = 10;

        private readonly Dictionary<int, Cell> cells;

        /// <param name="Exceed">Exceed[i]: pairs scoring at least <see cref="LowerEdge"/>(i).</param>
        public sealed record Cell(int Bucket, int Queries, long Pairs, long[] Exceed);

        private ProteinScoreNull(Dictionary<int, Cell> cells) => this.cells = cells;

        public IReadOnlyCollection<Cell> Cells => cells.Values;

        /// <summary>The stored null of the codon layer; null when none is built.</summary>
        public static Task<ProteinScoreNull?> LoadAsync(NpgsqlDataSource dataSource, CancellationToken cancellationToken = default) =>
            LoadAsync(dataSource, GeneLayer.Codon, false, cancellationToken);

        /// <summary>The stored null of a layer, for shifted scores when <paramref name="shifted"/>; null when none is built.</summary>
        public static async Task<ProteinScoreNull?> LoadAsync(NpgsqlDataSource dataSource, GeneLayer layer, bool shifted = false,
            CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand("select bucket, queries, pairs, exceed from protein_score_null where method_version = $1");
            command.Parameters.AddWithValue(MethodVersionOf(layer, shifted));
            var cells = new Dictionary<int, Cell>();
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
                cells[reader.GetInt16(0)] = new Cell(reader.GetInt16(0), reader.GetInt32(1), reader.GetInt64(2), reader.GetFieldValue<long[]>(3));
            return cells.Count == 0 ? null : new ProteinScoreNull(cells);
        }

        /// <summary>p and log10 E of a hit scoring <paramref name="score"/> for a protein of this length; null when its bucket has no cell.</summary>
        public (PValue P, double Log10E)? Assess(int lengthAa, double score, long genesScored)
        {
            if (!cells.TryGetValue(GeneProfiles.BucketOf(lengthAa), out var cell)) return null;
            long k = cell.Exceed[Bin(score)];
            double log10P = Math.Log10((k + 1.0) / (cell.Pairs + 1.0));
            var kind = k >= minEmpiricalExceedances ? PValueKind.Empirical : PValueKind.Bound;
            return (new PValue(log10P, kind), log10P + Math.Log10(Math.Max(1, genesScored)));
        }

        // The grid cell a score falls in; a score in a cell counts as reaching that cell's lower edge, which leans conservative.
        private static int Bin(double score) => Math.Clamp((int)Math.Floor((score - lowestScore) / (1 - lowestScore) * Bins), 0, Bins);

        /// <summary>The lowest score of grid cell <paramref name="bin"/>.</summary>
        public static double LowerEdge(int bin) => lowestScore + bin * (1 - lowestScore) / Bins;

        /// <summary>
        /// Scores every query against the genes a search would compare it with, in one pass over the gene rows of the queries' layer, and
        /// replaces that layer's stored cells: one per bucket that has queries. The queries must all be built for one layer, codon or residue.
        /// </summary>
        /// <param name="shifted">Score every pair with <see cref="ShiftedGeneScore"/> (method version 8): residue queries with their letters.</param>
        /// <exception cref="ArgumentException">No queries, or no gene for any of them to meet: the stored cells are left as they are.</exception>
        public static async Task<IReadOnlyList<Cell>> BuildAsync(NpgsqlDataSource dataSource, IReadOnlyList<ProteinNullQuery> queries,
            Action<string>? log = null, bool shifted = false, CancellationToken cancellationToken = default)
        {
            if (queries.Count == 0) throw new ArgumentException("No queries to build a null from: the stored one is kept.", nameof(queries));
            var layer = queries[0].Query.Layer;
            if (layer is not (GeneLayer.Codon or GeneLayer.Residue) || queries.Any(q => q.Query.Layer != layer))
                throw new ArgumentException("The null is built from queries of one layer, codon or residue.", nameof(queries));
            bool residue = layer == GeneLayer.Residue;
            var letters = shifted ? queries.Select(q => q.Protein is null ? "" : ProteinQuery.Letters(q.Protein)).ToArray() : [];
            if (shifted && (!residue || queries.Where((q, i) => letters[i].Length != q.Query.LengthAa).Any()))
                throw new ArgumentException("The null of shifted scores is built from residue queries with the letters they were built from.", nameof(queries));
            var methodVersion = MethodVersionOf(layer, shifted);
            var atShifts = new ShiftedQuery[letters.Length];
            Parallel.For(0, letters.Length, q => atShifts[q] = ShiftedGeneScore.AtShifts(letters[q], ShiftedGeneScore.Range, ProteinSearch.CodeOf(queries[q].Query.GeneticCode)));
            var codonQueries = residue ? [] : queries.Select(q => ZCurveCodonProfile.QueryFromFeatures(q.Query.Axes)).ToArray();
            var residueQueries = residue ? queries.Select(q => ZCurveResidueProfile.QueryFromFeatures(q.Query.Axes)).ToArray() : [];
            var rules = queries.Select(q => ProteinSearch.CandidateRule(q.Query)).ToArray();
            var buckets = queries.Select(q => GeneProfiles.BucketsFor(q.Query.LengthAa, ProteinSearch.LengthBand).ToHashSet()).ToArray();
            var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
            // A worker that fails stops the reader, which would otherwise wait on a full queue; its own error is what's thrown.
            using var stop = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            long[][] Count()
            {
                var counts = queries.Select(_ => new long[Bins + 1]).ToArray();
                var scorer = shifted ? new ShiftedGeneScore(ShiftedGeneScore.Range, queries.Max(q => q.Query.WindowCount)) : null;
                var windows = Array.Empty<sbyte>();
                foreach (var (id, bucket, payload) in rows.GetConsumingEnumerable(cancellationToken))
                {
                    if (stop.IsCancellationRequested) break;   // another worker or the reader failed, so these counts are dropped
                    var codonProfile = residue ? null : ZCurveCodonProfile.FromBinary(payload);
                    var residueProfile = residue ? ZCurveResidueProfile.FromBinary(payload) : null;
                    var genes = codonProfile?.Genes ?? residueProfile!.Genes;
                    if (shifted)
                    {
                        // The row's windows in query layout, once for all the queries; they are the end of the payload.
                        int size = residueProfile!.WindowCount * ZCurveResidueProfile.QueryStride;
                        if (windows.Length < size) windows = new sbyte[size];
                        ZCurveResidueProfile.QueryFromStored(payload.AsSpan(payload.Length - residueProfile.WindowCount * ZCurveResidueProfile.WindowBytes), windows);
                    }
                    double Shifted(int q, int g)
                    {
                        var stored = windows.AsSpan(genes[g].FirstWindow * ZCurveResidueProfile.QueryStride, genes[g].WindowCount * ZCurveResidueProfile.QueryStride);
                        scorer!.Measure(atShifts[q], stored, ShiftedGeneScore.CommonWindows(atShifts[q][ShiftedGeneScore.Range], stored));
                        return scorer.Score(ShiftedGeneScore.PerResidue, ShiftedGeneScore.StartCost, ShiftedGeneScore.RangeFor(queries[q].Query.LengthAa));
                    }
                    for (int q = 0; q < queries.Count; q++)
                    {
                        if (!buckets[q].Contains(bucket)) continue;
                        var query = queries[q];
                        for (int g = 0; g < genes.Count; g++)
                        {
                            var gene = genes[g];
                            if (gene.Family == ZCurveGeneProfile.NoFamily || gene.Family == query.Family || !rules[q](gene)) continue;
                            if (id == query.SequenceId && gene.Start == query.GeneStart && gene.End == query.GeneEnd && gene.Reverse == query.Reverse) continue;
                            counts[q][Bin(shifted ? Shifted(q, g) : residue ? residueProfile!.Score(residueQueries[q], g) : codonProfile!.Score(codonQueries[q], g))]++;
                        }
                    }
                }
                return counts;
            }
            var workers = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(() =>
            {
                try { return Count(); }
                catch { stop.Cancel(); throw; }
            }, cancellationToken)).ToArray();

            var needed = buckets.SelectMany(b => b).Distinct().Select(b => (short)b).ToArray();
            long read = 0;
            try
            {
                // Public records only: an upload's genes (C4b) carry no family, so they'd be skipped anyway, but the null is the catalogue's.
                await using var command = dataSource.CreateCommand(
                    $"select g.sequence_id, g.bucket, g.payload from {GeneProfiles.TableOf(layer)} g join sequence_record r on r.id = g.sequence_id " +
                    "join sequence_source s on s.id = r.source_id where g.bucket = any($1) and g.window_count > 0 and s.owner_id is null");
                command.Parameters.AddWithValue(needed);
                await using var reader = await command.ExecuteReaderAsync(stop.Token);
                while (await reader.ReadAsync(stop.Token))
                {
                    rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)), stop.Token);
                    if (++read % 100_000 == 0) log?.Invoke($"  {read:N0} gene rows read");
                }
            }
            catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
            {
                // A worker failed; awaiting the workers below throws its error.
            }
            finally
            {
                rows.CompleteAdding();
            }
            var perWorker = await Task.WhenAll(workers);
            cancellationToken.ThrowIfCancellationRequested();

            var cells = new List<Cell>();
            foreach (var group in Enumerable.Range(0, queries.Count).GroupBy(q => GeneProfiles.BucketOf(queries[q].Query.LengthAa)).OrderBy(g => g.Key))
            {
                var exceed = new long[Bins + 1];
                for (int b = Bins; b >= 0; b--)
                    exceed[b] = (b < Bins ? exceed[b + 1] : 0) + group.Sum(q => perWorker.Sum(w => w[q][b]));
                if (exceed[0] > 0) cells.Add(new Cell(group.Key, group.Count(), exceed[0], exceed));
            }
            if (cells.Count == 0)
                throw new ArgumentException("No query met a gene of another family: the stored null is kept.", nameof(queries));

            await using var connection = await dataSource.OpenConnectionAsync(cancellationToken);
            await using var transaction = await connection.BeginTransactionAsync(cancellationToken);
            await using (var delete = new NpgsqlCommand("delete from protein_score_null where method_version = $1", connection, transaction))
            {
                delete.Parameters.AddWithValue(methodVersion);
                await delete.ExecuteNonQueryAsync(cancellationToken);
            }
            foreach (var cell in cells)
            {
                await using var insert = new NpgsqlCommand(
                    "insert into protein_score_null (method_version, bucket, queries, pairs, exceed) values ($1, $2, $3, $4, $5)", connection, transaction);
                insert.Parameters.AddWithValue(methodVersion);
                insert.Parameters.AddWithValue((short)cell.Bucket);
                insert.Parameters.AddWithValue(cell.Queries);
                insert.Parameters.AddWithValue(cell.Pairs);
                insert.Parameters.AddWithValue(cell.Exceed);
                await insert.ExecuteNonQueryAsync(cancellationToken);
            }
            await transaction.CommitAsync(cancellationToken);
            return cells;
        }
    }
}
