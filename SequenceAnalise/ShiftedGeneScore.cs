using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SequenceAnalyses
{
    /// <summary>
    /// A protein query scored against a stored gene with each window free to slide along the query, at a cost per residue moved (2026-12-30,
    /// the card "a gene score that forgives insertions and moved starts"). Stored genes don't change: only the query is recut, which a search
    /// can do because the job holds the protein until the search has run.
    ///
    /// Window w of the query at shift s is the query's own window w read s residues later, so shift 0 everywhere reproduces today's score to
    /// the bit (<see cref="Unshifted"/>, which equals <see cref="ZCurveResidueProfile.Score"/>). The shifts are chosen by a dynamic programme
    /// over the windows: the least total of each window's distance plus <see cref="PerResidue"/> for every residue its shift moves from the
    /// window before it, and <see cref="StartCost"/> a residue for the first window's own shift, which is a moved start. That cost stays inside
    /// the score, in the same whitened units as the distances, so a gene that has to be pulled about pays for it.
    ///
    /// The settings are the ones measured on every corpus (results/README.md section 2): cost <see cref="PerResidue"/> a residue, a free first
    /// window (<see cref="StartCost"/> 0), <see cref="Range"/> residues of freedom and the best <see cref="RescoreTop"/> genes of today's search
    /// rescored. A free first window is a free global offset, which every corpus wanted; cheap per-window wandering only suited a search of one
    /// genome and cost the cross-genus case. Right gene first on two unseen fungi 54.9 -> 60.6% and 55.2 -> 60.9%; homolog top-1 on an unseen
    /// cross-genus corpus 72.2 -> 76.7% (+4.4, CI +0.8 to +7.8), with exact top-1 unchanged.
    ///
    /// One instance per thread: <see cref="Measure"/> fills the distance table for a gene, then <see cref="Score"/> reads it.
    /// </summary>
    public sealed class ShiftedGeneScore
    {
        /// <summary>The cost, in whitened score units, of every residue a window's shift moves from the window before it.</summary>
        public const double PerResidue = 0.2;
        /// <summary>The cost a residue of the first window's own shift: free, so a moved start costs nothing.</summary>
        public const double StartCost = 0;
        /// <summary>How far a window may slide, in residues.</summary>
        public const int Range = 50;
        /// <summary>How many of today's best genes are scored again. A rescored gene can only rise, so the winner is always one of them.</summary>
        public const int RescoreTop = 200;
        /// <summary>
        /// Proteins under this many residues use <see cref="ShortRange"/>, not <see cref="Range"/>. At 50-66 residues a range of 50 can slide every window
        /// off the protein, where it reads empty; an empty window is the same point for every query, so the same few genes without a family won for all of
        /// them (right family first with the own gene kept 100.0% on the first pass, 79.8% shifted; results/README.md section 2, 2026-12-31).
        /// </summary>
        public const int ShortResidues = 100;
        /// <summary>How far a window of a protein under <see cref="ShortResidues"/> may slide, in residues: the same results as allowing at most half an empty window, on two draws.</summary>
        public const int ShortRange = 10;

        /// <summary>The range a protein of <paramref name="residues"/> residues slides its windows: pass it to <see cref="Score(double, double, int, int[], int)"/>.</summary>
        public static int RangeFor(int residues) => residues < ShortResidues ? ShortRange : Range;

        private const int stride = ZCurveResidueProfile.QueryStride;

        // Distances come in whole blocks of eight shifts, so a window's row is a little wider than its shifts.
        private readonly int maxShift, shifts, row;
        private readonly double[] distances, best, carry, back;
        private readonly int[] came;
        private int count;

        public ShiftedGeneScore(int maxShift, int maxWindows)
        {
            this.maxShift = maxShift;
            shifts = 2 * maxShift + 1;
            row = (shifts + 7) / 8 * 8;
            distances = new double[maxWindows * row];
            best = new double[shifts];
            carry = new double[shifts];
            back = new double[shifts];
            came = new int[maxWindows * shifts];
        }

        /// <summary>How many windows the measured gene is scored over.</summary>
        public int Windows => count;

        /// <summary>
        /// The query's windows at every shift from -<paramref name="maxShift"/> to +<paramref name="maxShift"/> residues, as levels in query
        /// layout; index <paramref name="maxShift"/> is the unshifted query, equal to what a search builds today. A shift that runs off either
        /// end reads X there, which counts in no group and contributes nothing to an axis, as an unknown residue does everywhere else.
        /// </summary>
        public static ShiftedQuery AtShifts(string protein, int maxShift, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var levels = new sbyte[2 * maxShift + 1][];
            for (int i = 0; i < levels.Length; i++)
                levels[i] = ZCurveResidueProfile.QueryFromProtein(Shifted(protein, i - maxShift), null, geneticCode);
            return new ShiftedQuery(levels);
        }

        /// <summary>
        /// The query laid on its own coordinates at one offset: residue r reads the protein's residue r + <paramref name="shift"/>, X past
        /// either end. Its length is the protein's, so the windows are cut where the unshifted query's are.
        /// </summary>
        public static string Shifted(string protein, int shift) => shift == 0 ? protein : string.Create(protein.Length, (protein, shift), (span, state) =>
        {
            for (int r = 0; r < span.Length; r++)
            {
                int i = state.shift + r;
                span[r] = i >= 0 && i < state.protein.Length ? state.protein[i] : 'X';
            }
        });

        /// <summary>How many windows a query and a gene are compared over, as <see cref="ZCurveResidueProfile.ScoreRow"/> counts them.</summary>
        public static int CommonWindows(sbyte[] query, ReadOnlySpan<sbyte> gene) => Math.Min(query.Length, gene.Length) / stride;

        /// <summary>Every window's distance at every shift, for one gene; read by <see cref="Score"/> until the next call.</summary>
        /// <param name="gene">The gene's stored levels in query layout (<see cref="ZCurveResidueProfile.QueryFromFeatures"/> of its windows).</param>
        public void Measure(ShiftedQuery atShifts, ReadOnlySpan<sbyte> gene, int windows)
        {
            if (atShifts.MaxShift != maxShift) throw new ArgumentException("The query was cut at other shifts than this scorer's.", nameof(atShifts));
            count = windows;
            for (int w = 0; w < count; w++) atShifts.Distances(w, gene, distances.AsSpan(w * row, row));
        }

        /// <summary>
        /// 1 - the least (the windows' distances plus the cost of their shifts) per window, each window's shift free within
        /// <paramref name="range"/> residues of the unshifted query. <paramref name="chosen"/>, if given, takes each window's shift in residues.
        /// </summary>
        /// <param name="step">Shifts are multiples of this many residues (1: every shift). Measured: at 5 residues the gain keeps 93% of itself
        /// on fungi and half across genera, and at 10 it is gone across genera, which is why the job holds the protein rather than finer windows.</param>
        public double Score(double perResidue, double startCost, int range, int[]? chosen = null, int step = 1)
        {
            int reach = Math.Min(range, maxShift) / step * step;
            int from = maxShift - reach, width = 2 * (reach / step) + 1, middle = reach / step;
            double between = step * perResidue;
            for (int s = 0; s < width; s++) best[s] = distances[from + s * step] + startCost * step * Math.Abs(s - middle);
            if (chosen is null)
            {
                // The same programme without the trace, which only a caller asking for the shifts needs: a null scores billions of pairs.
                // References instead of indexing: the loops stay below `width`, which every one of these arrays holds.
                ref double least0 = ref MemoryMarshal.GetArrayDataReference(best), above = ref MemoryMarshal.GetArrayDataReference(carry),
                    below = ref MemoryMarshal.GetArrayDataReference(back);
                for (int w = 1; w < count; w++)
                {
                    // Both directions in one loop: each step waits for the one before it, so two chains take the time of one.
                    double up = double.PositiveInfinity, down = double.PositiveInfinity;
                    for (nint s = 0, r = width - 1; r >= 0; s++, r--)
                    {
                        up = double.MinNative(Unsafe.Add(ref least0, s), up + between);
                        down = double.MinNative(Unsafe.Add(ref least0, r), down + between);
                        Unsafe.Add(ref above, s) = up;
                        Unsafe.Add(ref below, r) = down;
                    }
                    ref double distance = ref distances[w * row + from];
                    nint done = 0;
                    if (step == 1)
                        for (; done <= width - Vector256<double>.Count; done += Vector256<double>.Count)
                            (Vector256.LoadUnsafe(ref distance, (nuint)done)
                                + Vector256.MinNative(Vector256.LoadUnsafe(ref above, (nuint)done), Vector256.LoadUnsafe(ref below, (nuint)done))).StoreUnsafe(ref least0, (nuint)done);
                    for (; done < width; done++)
                        Unsafe.Add(ref least0, done) = Unsafe.Add(ref distance, done * step) + double.MinNative(Unsafe.Add(ref above, done), Unsafe.Add(ref below, done));
                }
                double least = best[0];
                for (int s = 1; s < width; s++) least = Math.Min(least, best[s]);
                return 1 - least / count;
            }
            for (int w = 1; w < count; w++)
            {
                Array.Copy(best, carry, width);
                for (int s = 0; s < width; s++) came[w * shifts + s] = s;
                for (int s = 1; s < width; s++)
                    if (carry[s - 1] + between < carry[s])
                    {
                        carry[s] = carry[s - 1] + between;
                        came[w * shifts + s] = came[w * shifts + s - 1];
                    }
                for (int s = width - 2; s >= 0; s--)
                    if (carry[s + 1] + between < carry[s])
                    {
                        carry[s] = carry[s + 1] + between;
                        came[w * shifts + s] = came[w * shifts + s + 1];
                    }
                for (int s = 0; s < width; s++) best[s] = distances[w * row + from + s * step] + carry[s];
            }
            int end = 0;
            for (int s = 1; s < width; s++) if (best[s] < best[end]) end = s;
            for (int w = count - 1, s = end; w >= 0; w--)
            {
                chosen[w] = (s - middle) * step;
                if (w > 0) s = came[w * shifts + s];
            }
            return 1 - best[end] / count;
        }

        /// <summary>The measured gene at the built-in settings.</summary>
        public double Score(int[]? chosen = null) => Score(PerResidue, StartCost, Range, chosen);

        /// <summary>Today's score of the measured gene: no freedom at all, which equals <see cref="ZCurveResidueProfile.Score"/> to the bit.</summary>
        public double Unshifted() => Score(0, 0, 0);
    }

    /// <summary>
    /// A protein query's windows at every shift from -MaxShift to +MaxShift residues, laid out for <see cref="ShiftedGeneScore.Measure"/>: each
    /// window's numbers in pairs, eight shifts side by side, so one AVX2 pass gives eight shifts' distances. Built once per query, shared by threads.
    /// </summary>
    public sealed class ShiftedQuery
    {
        private const int stride = ZCurveResidueProfile.QueryStride, lane = ZCurveResidueProfile.ResidueLane;
        // The 27 as 14 pairs (the last with the zero lane after it), then the 14 as 7. A pair of 16-bit differences is one multiply-add.
        private const int codonPairs = (ZCurveResidueProfile.CodonCount + 1) / 2, pairs = codonPairs + ZCurveResidueProfile.ResidueCount / 2;
        private const int together = 8;
        private const double codonWeight = ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep;
        private const double residueWeight = ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep;

        private readonly sbyte[][] levels;
        // [window][block of eight shifts][pair][shift in the block][first, second of the pair].
        private readonly short[] packed;

        /// <param name="levels">The query's levels in query layout at each shift, the unshifted query in the middle.</param>
        public ShiftedQuery(sbyte[][] levels)
        {
            this.levels = levels;
            WindowCount = levels[0].Length / stride;
            Blocks = (levels.Length + together - 1) / together;
            packed = new short[WindowCount * Blocks * pairs * 2 * together];
            for (int w = 0; w < WindowCount; w++)
                for (int s = 0; s < levels.Length; s++)
                    for (int p = 0; p < pairs; p++)
                    {
                        int at = ((w * Blocks + s / together) * pairs + p) * 2 * together + 2 * (s % together), f = w * stride + First(p);
                        (packed[at], packed[at + 1]) = (levels[s][f], levels[s][f + 1]);
                    }
        }

        /// <summary>The query's levels at shift index - MaxShift.</summary>
        public sbyte[] this[int index] => levels[index];

        public int WindowCount { get; }
        public int MaxShift => levels.Length / 2;
        internal int Blocks { get; }

        private static int First(int pair) => pair < codonPairs ? 2 * pair : lane + 2 * (pair - codonPairs);

        // Window `w`'s distance from the gene's at every shift, a whole number of blocks: as ZCurveResidueProfile.DistanceSum weighs it, two
        // integer sums of squared level differences in one double expression, so every path agrees with the library's to the last bit.
        internal void Distances(int w, ReadOnlySpan<sbyte> gene, Span<double> into)
        {
            var window = gene.Slice(w * stride, stride);
            if (!Avx2.IsSupported)
            {
                for (int s = 0; s < levels.Length; s++)
                {
                    int codonSquared = 0, residueSquared = 0;
                    for (int p = 0; p < pairs; p++)
                    {
                        int first = levels[s][w * stride + First(p)] - window[First(p)], second = levels[s][w * stride + First(p) + 1] - window[First(p) + 1];
                        if (p < codonPairs) codonSquared += first * first + second * second;
                        else residueSquared += first * first + second * second;
                    }
                    into[s] = Math.Sqrt(codonWeight * codonSquared + residueWeight * residueSquared);
                }
                return;
            }
            Span<Vector256<short>> stored = stackalloc Vector256<short>[pairs];
            for (int p = 0; p < pairs; p++) stored[p] = Vector256.Create((ushort)window[First(p)] | window[First(p) + 1] << 16).AsInt16();
            var codonStep = Vector256.Create(codonWeight);
            var residueStep = Vector256.Create(residueWeight);
            const int block = pairs * 2 * together;
            var rows = packed.AsSpan(w * Blocks * block, Blocks * block);
            ref var number = ref MemoryMarshal.GetReference(stored);
            for (int b = 0; b < Blocks; b++)
            {
                ref short row = ref MemoryMarshal.GetReference(rows.Slice(b * block, block));
                Vector256<int> codon = default, residue = default;
                for (int p = 0; p < codonPairs; p++)
                {
                    var d = Vector256.LoadUnsafe(ref row, (nuint)(p * 2 * together)) - Unsafe.Add(ref number, p);
                    codon += Avx2.MultiplyAddAdjacent(d, d);
                }
                for (int p = codonPairs; p < pairs; p++)
                {
                    var d = Vector256.LoadUnsafe(ref row, (nuint)(p * 2 * together)) - Unsafe.Add(ref number, p);
                    residue += Avx2.MultiplyAddAdjacent(d, d);
                }
                var low = Vector256.Sqrt(codonStep * Avx.ConvertToVector256Double(codon.GetLower()) + residueStep * Avx.ConvertToVector256Double(residue.GetLower()));
                var high = Vector256.Sqrt(codonStep * Avx.ConvertToVector256Double(codon.GetUpper()) + residueStep * Avx.ConvertToVector256Double(residue.GetUpper()));
                low.CopyTo(into.Slice(b * together, together / 2));
                high.CopyTo(into.Slice(b * together + together / 2, together / 2));
            }
        }
    }
}
