using System.Buffers;
using System.Buffers.Binary;
using System.Security.Cryptography;
using System.Text;
using System.Threading.Channels;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// A protein query as a search job keeps it (migration 0015): the expected Z-curve windows of
    /// <see cref="ZCurveCodonProfile.FeaturesFromProtein"/>, the length and the SHA-256 of the letters, never the letters themselves. A job on
    /// the residue layer holds those beside it (search_run.query_protein, migration 0033) until the search has run; see <see cref="SearchLog"/>.
    /// </summary>
    /// <param name="Axes">The expected windows, <see cref="FeaturesPerWindow"/> of its layer per window, before whitening and rounding: 27
    /// for <see cref="GeneLayer.Codon"/>, 41 for <see cref="GeneLayer.Residue"/>; a job queued before migration 0027
    /// (<see cref="GeneLayer.Classic"/>) keeps <see cref="ZCurveGeneProfile.FeatureCount"/>.</param>
    /// <param name="GeneticCode">The NCBI translation table the synonymous codons come from: 11, or 4 (TGA is Trp).</param>
    /// <param name="Layer">The gene layer the windows were built for, and so the one the query is scored against (migrations 0026, 0030).</param>
    public sealed record ProteinQuery(double[] Axes, int LengthAa, byte[]? Sha256, int GeneticCode, GeneLayer Layer = GeneLayer.Codon)
    {
        public const int StandardCode = 11;
        public const int MycoplasmaCode = 4;

        public int WindowCount => Axes.Length / FeaturesPerWindow(Layer);

        /// <summary>How many numbers a window of this layer holds: 9 (classic), 27 (codon) or 41 (residue).</summary>
        public static int FeaturesPerWindow(GeneLayer layer) => layer switch
        {
            GeneLayer.Codon => ZCurveCodonProfile.FeatureCount,
            GeneLayer.Residue => ZCurveResidueProfile.FeatureCount,
            _ => ZCurveGeneProfile.FeatureCount,
        };

        /// <summary>
        /// The 27 codon numbers of each window: the windows themselves for the codon layer, each window's first 27 for the residue layer
        /// (where they come first and unchanged); null for the classic layer, which has none.
        /// </summary>
        public double[]? CodonAxes()
        {
            if (Layer == GeneLayer.Codon) return Axes;
            if (Layer != GeneLayer.Residue) return null;
            const int width = ZCurveResidueProfile.FeatureCount, codon = ZCurveResidueProfile.CodonCount;
            var axes = new double[WindowCount * codon];
            for (int w = 0; w < WindowCount; w++) Array.Copy(Axes, w * width, axes, w * codon, codon);
            return axes;
        }

        /// <summary>
        /// The letters a query is built from: upper case, without white space or one final stop (*). Whoever recuts the query later
        /// (<see cref="ShiftedGeneScore"/>) must start from these, since any other character would move every window after it.
        /// </summary>
        public static string Letters(string protein)
        {
            var letters = new StringBuilder(protein.Length);
            foreach (char c in protein)
                if (!char.IsWhiteSpace(c)) letters.Append(char.ToUpperInvariant(c));
            if (letters.Length > 0 && letters[^1] == '*') letters.Length--;
            return letters.ToString();
        }

        /// <summary>
        /// Takes the protein's <see cref="Letters"/> and checks them: letters only, no internal stop, not DNA,
        /// and <see cref="ProteinSearch.MinLengthAa"/> to <see cref="ProteinSearch.MaxLengthAa"/> long. Codon weights are uniform.
        /// </summary>
        /// <param name="layer">The gene layer to build the windows for: codon (default) or residue.</param>
        public static ProteinQuery FromProtein(string protein, int geneticCode = StandardCode, GeneLayer layer = GeneLayer.Codon)
        {
            if (layer is not (GeneLayer.Codon or GeneLayer.Residue)) throw new ArgumentException("A protein query is built for the codon or the residue layer.", nameof(layer));
            var code = geneticCode switch
            {
                StandardCode => ZCurveGeneProfile.standardCode,
                MycoplasmaCode => ZCurveGeneProfile.mycoplasmaCode,
                _ => throw new ArgumentException($"The genetic code is {StandardCode} (standard) or {MycoplasmaCode} (Mycoplasma and relatives, TGA = Trp)."),
            };
            var text = Letters(protein);

            for (int i = 0; i < text.Length; i++)
                if (text[i] is < 'A' or > 'Z')
                    throw new ArgumentException(text[i] == '*'
                        ? $"The protein has an internal stop (*) at residue {i + 1:N0}; search one reading frame's protein at a time."
                        : $"A protein is amino-acid letters only; residue {i + 1:N0} is '{text[i]}'.");
            if (text.Length > 0 && text.All(c => c is 'A' or 'C' or 'G' or 'T' or 'U' or 'N'))
                throw new ArgumentException("This looks like DNA, not a protein: use find-similar or localize for DNA.");
            if (text.Length < ProteinSearch.MinLengthAa)
                throw new ArgumentException($"A protein under {ProteinSearch.MinLengthAa} aa ({text.Length:N0} here) can't be searched: genes that short " +
                    "aren't kept.");
            if (text.Length > ProteinSearch.MaxLengthAa)
                throw new ArgumentException($"A protein over {ProteinSearch.MaxLengthAa:N0} aa ({text.Length:N0} here) is longer than any known one.");

            var axes = layer == GeneLayer.Residue ? ZCurveResidueProfile.FeaturesFromProtein(text, null, code) : ZCurveCodonProfile.FeaturesFromProtein(text, null, code);
            return new ProteinQuery(axes, text.Length, SHA256.HashData(Encoding.ASCII.GetBytes(text)), geneticCode, layer);
        }

        /// <summary>The windows as search_run.query_profile stores them: little-endian float64.</summary>
        public byte[] AxesToBinary()
        {
            var bytes = new byte[8 * Axes.Length];
            for (int i = 0; i < Axes.Length; i++) BinaryPrimitives.WriteDoubleLittleEndian(bytes.AsSpan(8 * i), Axes[i]);
            return bytes;
        }

        public static double[] AxesFromBinary(ReadOnlySpan<byte> bytes, GeneLayer layer = GeneLayer.Codon)
        {
            if (bytes.Length % (8 * FeaturesPerWindow(layer)) != 0) throw new FormatException("Not a protein query's windows.");
            var axes = new double[bytes.Length / 8];
            for (int i = 0; i < axes.Length; i++) axes[i] = BinaryPrimitives.ReadDoubleLittleEndian(bytes[(8 * i)..]);
            return axes;
        }
    }

    /// <param name="GeneStart">0-based on the record's stored strand, on sequence <paramref name="GeneSequence"/>.</param>
    /// <param name="GeneEnd">Exclusive; the stop codon is inside, as BV-BRC lists it. A spliced gene's span covers its introns.</param>
    /// <param name="Family">The BV-BRC PGfam number, or <see cref="ZCurveGeneProfile.NoFamily"/>.</param>
    /// <param name="P">How often a gene of another family scores this high against a protein of this length (<see cref="ProteinScoreNull"/>);
    /// null before the null is built.</param>
    /// <param name="Log10E">log10 of the expected number of genes from other families scoring this high in this search: p × genes scored.</param>
    /// <param name="GeneSequence">Which of a whole-assembly record's sequences the gene lies on (<see cref="GeneProfiles.SequenceNamesAsync"/>);
    /// 0 for a record whose genes lie on itself.</param>
    public sealed record ProteinHit(long SequenceId, int GeneStart, int GeneEnd, bool Reverse, int Family, double Score, PValue? P = null,
        double? Log10E = null, int GeneSequence = 0);

    /// <param name="Candidates">Genes scored.</param>
    /// <param name="WeakSignal">Always false: no length band from 50 aa found the right family first under 90% of the time
    /// (results/ProteinSearch_CatalogueV2.csv, 100% in every band). Kept because search_run.weak_signal is shared with the other searches.</param>
    public sealed record ProteinSearchResult(IReadOnlyList<ProteinHit> Hits, long Candidates, bool WeakSignal);

    /// <summary>
    /// Which stored genes encode a protein (P7): the query's expected windows (<see cref="ProteinQuery"/>) against the genes of the
    /// records the filter matches (<see cref="GeneProfiles"/>), by <see cref="ZCurveCodonProfile.ScoreRow"/> over the common windows. A
    /// protein of 500 aa or more is compared with the genes that long (333-position windows from the start codon); a shorter one, split
    /// into 5 equal windows as the stored short genes are, only with genes within <see cref="LengthBand"/> of its length, read from the
    /// 2-3 length buckets that band touches (S7.S, results/ShortProtein_*.csv). The buckets are streamed from the database for every
    /// query: one reader, decoding and scoring spread over the cores. Since W3b (migration 0027) only the codon layer is stored; a job queued
    /// for the classic one before that can't run.
    ///
    /// Before S7.S (fixed windows only), right family at rank 1 over the catalogue from the protein alone was 4.3% with one window
    /// (167-332 aa), 84.4% with two and 98.8% with three or more (results/ProteinSearch_Catalogue*.csv).
    /// </summary>
    public static class ProteinSearch
    {
        public const int MinLengthAa = ZCurveGeneProfile.MinResidues;
        public const int MaxLengthAa = 40_000;
        public const double LengthBand = 0.1;
        private const int sharpWindows = 3;
        // Row buffers shared by every search: up to gene rows' size limit, enough per size for the rows a search holds in flight.
        private static readonly ArrayPool<byte> payloads = ArrayPool<byte>.Create(GeneProfiles.MaxRowBytes, 128);

        // Ascending from the worst hit: lower score, then (on a tie) the later record and gene, so the kept top is the same whichever
        // worker scored what.
        private static readonly Comparer<ProteinHit> worseFirst = Comparer<ProteinHit>.Create((a, b) =>
        {
            int byScore = a.Score.CompareTo(b.Score);
            if (byScore != 0) return byScore;
            int byRecord = b.SequenceId.CompareTo(a.SequenceId);
            if (byRecord != 0) return byRecord;
            int bySequence = b.GeneSequence.CompareTo(a.GeneSequence);
            return bySequence != 0 ? bySequence : b.GeneStart.CompareTo(a.GeneStart);
        });

        /// <param name="protein">The query's letters, which the job holds only until this search has run (migration 0033). Given them, the best
        /// <see cref="ShiftedGeneScore.RescoreTop"/> genes are scored again with each of the query's windows free to slide along the protein
        /// (<see cref="ShiftedGeneScore"/>); a rescored gene can only rise, so the winner is always one of them. Without them (a job queued
        /// before 0033, or one whose protein the sweep cleared) and on the codon layer, the search scores as it did before.</param>
        /// <exception cref="ArgumentException">The letters aren't the ones <paramref name="query"/> was built from.</exception>
        public static async Task<ProteinSearchResult> SearchAsync(NpgsqlDataSource dataSource, ProteinQuery query, CatalogueFilter? filter = null,
            int top = 50, string? protein = null, CancellationToken cancellationToken = default)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(top, 1);
            var table = GeneProfiles.TableOf(query.Layer);
            var visible = await Catalogue.IdsAsync(dataSource, filter ?? new CatalogueFilter(), cancellationToken);
            var candidate = CandidateRule(query);
            var scoreRow = RowScorerOf(query);
            // Shifts need the letters and the residue layer's windows; the shortlist is kept wider than the answer, since only a rescored gene can rise.
            bool shifting = protein is not null && query.Layer == GeneLayer.Residue;
            var letters = shifting ? ProteinQuery.Letters(protein!) : "";
            if (shifting && letters.Length != query.LengthAa) throw new ArgumentException("The letters aren't the ones this query was built from.", nameof(protein));
            int keep = shifting ? Math.Max(top, ShiftedGeneScore.RescoreTop) : top;
            int workerCount = Environment.ProcessorCount;
            // Few rows in flight, so the pool's buffers are reused rather than a new array allocated per row.
            var rows = Channel.CreateBounded<(long Id, byte[] Payload, int Length)>(4 * workerCount);
            // A worker that fails stops the reader, which would otherwise wait on a full channel; its own error is what's thrown.
            using var stop = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            var workers = Enumerable.Range(0, workerCount).Select(_ => Task.Run(async () =>
            {
                try { return await ScoreAsync(rows.Reader, scoreRow, candidate, keep, shifting, stop.Token); }
                catch { stop.Cancel(); throw; }
            }, cancellationToken)).ToArray();

            try
            {
                // No per-row SHA-256 here: rows are hashed when written and checked by GeneProfiles.ReadAsync and the Ingest's
                // verify-genes; hashing every row of every search cost as much as decoding it (results/SearchBreakdown_Before.csv).
                await using var command = dataSource.CreateCommand(
                    $"select sequence_id, payload from {table} where bucket = any($1) and window_count > 0");
                command.Parameters.AddWithValue(GeneProfiles.BucketsFor(query.LengthAa, LengthBand).Select(b => (short)b).ToArray());
                await using var reader = await command.ExecuteReaderAsync(System.Data.CommandBehavior.SequentialAccess, stop.Token);
                while (await reader.ReadAsync(stop.Token))
                {
                    long id = reader.GetInt64(0);
                    if (!visible.Contains(id)) continue;
                    int length = checked((int)reader.GetBytes(1, 0, null, 0, 0));
                    var payload = payloads.Rent(length);
                    reader.GetBytes(1, 0, payload, 0, length);
                    await rows.Writer.WriteAsync((id, payload, length), stop.Token);
                }
            }
            catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
            {
                // A worker failed; awaiting the workers below throws its error.
            }
            finally
            {
                rows.Writer.Complete();
            }

            var results = await Task.WhenAll(workers);
            long scored = results.Sum(r => r.Scored);
            // Every worker kept its own best, so the shortlist is cut to the best of all of them first: which genes are scored again must not
            // depend on how many cores there are or which worker read which row.
            var shortlist = results.SelectMany(r => r.Best.UnorderedItems.Select(item => item.Element))
                .OrderByDescending(k => k.Hit, worseFirst).Take(keep).ToList();
            if (shifting) Rescore(shortlist, letters, query);
            // A shifted score is not on the unshifted null's scale, so it reads its own version; with none built yet, hits carry no p or E.
            var nullModel = await ProteinScoreNull.LoadAsync(dataSource, query.Layer, shifting, cancellationToken);
            var hits = shortlist.Select(k => k.Hit)
                .OrderByDescending(h => h, worseFirst).Take(top)
                .Select(h => nullModel?.Assess(query.LengthAa, h.Score, scored) is { } e ? h with { P = e.P, Log10E = e.Log10E } : h).ToList();
            return new ProteinSearchResult(hits, scored, WeakSignal: false);
        }

        // The best RescoreTop genes, which lead the list, scored again with each of the query's windows free to slide along the protein. The
        // query is recut once per shift for all of them, which is most of the time this takes. Shift 0 is always allowed, so no score falls,
        // and none of the genes left as they were can pass one that was scored again.
        private static void Rescore(List<Kept> shortlist, string protein, ProteinQuery query)
        {
            var atShifts = ShiftedGeneScore.AtShifts(protein, ShiftedGeneScore.Range, CodeOf(query.GeneticCode));
            var scorer = new ShiftedGeneScore(ShiftedGeneScore.Range, query.WindowCount);
            var unshifted = atShifts[ShiftedGeneScore.Range];
            int range = ShiftedGeneScore.RangeFor(query.LengthAa);
            for (int i = 0; i < Math.Min(shortlist.Count, ShiftedGeneScore.RescoreTop); i++)
            {
                if (shortlist[i].Windows is not { } windows) continue;
                int windowCount = ShiftedGeneScore.CommonWindows(unshifted, windows);
                if (windowCount == 0) continue;
                scorer.Measure(atShifts, windows, windowCount);
                shortlist[i] = shortlist[i] with { Hit = shortlist[i].Hit with { Score = scorer.Score(ShiftedGeneScore.PerResidue, ShiftedGeneScore.StartCost, range) } };
            }
        }

        internal static string CodeOf(int geneticCode) => geneticCode == ProteinQuery.MycoplasmaCode
            ? ZCurveGeneProfile.mycoplasmaCode
            : ZCurveGeneProfile.standardCode;

        /// <summary>Which genes a query is compared with: from 500 aa the long genes, below that the genes within <see cref="LengthBand"/> of its length.</summary>
        public static Func<ZCurveGeneProfile.Gene, bool> CandidateRule(ProteinQuery query) => query.LengthAa >= ZCurveGeneProfile.LongResidues
            ? gene => gene.WindowCount >= Math.Min(query.WindowCount, sharpWindows)
            : gene => Math.Abs(gene.Residues - query.LengthAa) <= LengthBand * query.LengthAa;

        private delegate void RowScorer(ReadOnlySpan<byte> row, ZCurveGeneProfile.Gene[] genes, Func<ZCurveGeneProfile.Gene, bool> candidate,
            Action<ZCurveGeneProfile.Gene, double> hit);

        // The stored-row scorer of the query's layer, with the query whitened and rounded once per search.
        private static RowScorer RowScorerOf(ProteinQuery query)
        {
            if (query.Layer == GeneLayer.Residue)
            {
                var residue = ZCurveResidueProfile.QueryFromFeatures(query.Axes);
                return (row, genes, candidate, hit) => ZCurveResidueProfile.ScoreRow(row, residue, genes, candidate, hit);
            }
            var codon = ZCurveCodonProfile.QueryFromFeatures(query.Axes);
            return (row, genes, candidate, hit) => ZCurveCodonProfile.ScoreRow(row, codon, genes, candidate, hit);
        }

        // A kept hit, with the gene's own windows when the search will score it again with shifts; the windows are copied out of the row
        // before its pooled buffer goes back, which is the only moment they are in reach.
        private readonly record struct Kept(ProteinHit Hit, sbyte[]? Windows);

        private static async Task<(PriorityQueue<Kept, ProteinHit> Best, long Scored)> ScoreAsync(
            ChannelReader<(long Id, byte[] Payload, int Length)> rows, RowScorer scoreRow, Func<ZCurveGeneProfile.Gene, bool> candidate, int top,
            bool keepWindows, CancellationToken cancellationToken)
        {
            var best = new PriorityQueue<Kept, ProteinHit>(top + 1, worseFirst);
            long scored = 0;
            var genes = Array.Empty<ZCurveGeneProfile.Gene>();
            long id = 0;
            byte[] row = [];
            int payloadAt = 0;
            // One delegate for the worker's lifetime; it reads the current row's id, bytes and where its windows begin.
            Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
            {
                scored++;
                var hit = new ProteinHit(id, gene.Start, gene.End, gene.Reverse, gene.Family, score, GeneSequence: gene.Chromosome);
                if (best.Count >= top && best.TryPeek(out _, out var worst) && worseFirst.Compare(hit, worst) <= 0) return;
                var windows = keepWindows
                    ? ZCurveResidueProfile.QueryFromStored(row.AsSpan(payloadAt + gene.FirstWindow * ZCurveResidueProfile.WindowBytes,
                        gene.WindowCount * ZCurveResidueProfile.WindowBytes))
                    : null;
                if (best.Count < top) best.Enqueue(new Kept(hit, windows), hit);
                else best.EnqueueDequeue(new Kept(hit, windows), hit);
            };
            await foreach (var (rowId, payload, length) in rows.ReadAllAsync(cancellationToken))
            {
                try
                {
                    var bytes = payload.AsSpan(0, length);
                    int geneCount = ZCurveGeneProfile.GeneCountOf(bytes);
                    if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
                    (id, row) = (rowId, payload);
                    if (keepWindows) payloadAt = ZCurveResidueProfile.PayloadOffsetOf(bytes, genes.AsSpan(0, geneCount));
                    scoreRow(bytes, genes, candidate, keep);
                }
                finally
                {
                    payloads.Return(payload);
                }
            }
            return (best, scored);
        }
    }
}
