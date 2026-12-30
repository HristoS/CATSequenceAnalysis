using SequenceAnalyses;

// A protein query scored against a stored gene with each window free to slide along the query, at a cost per residue moved (the card "a
// gene score that forgives insertions and moved starts", step 1, 2026-12-29). Stored genes don't change: only the query is recut, which a
// search can do because it holds the protein.
//
// Window w of the query at shift s is the query's own window w read s residues later, so shift 0 everywhere reproduces today's score to the
// bit (Unshifted). The shifts are chosen by a dynamic programme over the windows: the least total of each window's distance plus
// `perResidue` for every residue its shift moved from the window before it, with `startCost` a residue for the first window's own shift (a
// moved start). That cost stays inside the score, in the same whitened units as the distances, so a gene that has to be pulled about pays
// for it and the number remains comparable with today's.
//
// One instance per thread: Measure fills the distance table for a gene, then Score reads it for as many cost settings as wanted, which is
// what makes a tuning grid cheap. Linked into SequenceAnaliseTests too, so the fungal check and the cross-genus benchmark score the same way.
internal sealed class ShiftedWindowScore
{
    private const int stride = ZCurveResidueProfile.QueryStride, lane = ZCurveResidueProfile.ResidueLane;
    private const int codonCount = ZCurveResidueProfile.CodonCount, residueCount = ZCurveResidueProfile.ResidueCount;
    private const double codonWeight = ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep;
    private const double residueWeight = ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep;

    private readonly int maxShift, shifts;
    private readonly double[] distances, best, carry;
    private readonly int[] came;
    private int count;

    public ShiftedWindowScore(int maxShift, int maxWindows)
    {
        this.maxShift = maxShift;
        shifts = 2 * maxShift + 1;
        distances = new double[maxWindows * shifts];
        best = new double[shifts];
        carry = new double[shifts];
        came = new int[maxWindows * shifts];
    }

    /// <summary>
    /// The query's windows at every shift from -<paramref name="maxShift"/> to +<paramref name="maxShift"/> residues, as levels in query
    /// layout; index <paramref name="maxShift"/> is the unshifted query, equal to what a search builds today. A shift that runs off either
    /// end reads X there, which counts in no group and contributes nothing to an axis, as an unknown residue does everywhere else.
    /// </summary>
    public static sbyte[][] AtShifts(string protein, int maxShift, string geneticCode = ZCurveGeneProfile.standardCode)
    {
        var levels = new sbyte[2 * maxShift + 1][];
        for (int i = 0; i < levels.Length; i++)
            levels[i] = ZCurveResidueProfile.QueryFromProtein(Shifted(protein, i - maxShift), null, geneticCode);
        return levels;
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

    /// <summary>How many windows a query and a gene are compared over, as the library's scorers count them.</summary>
    public static int CommonWindows(sbyte[] query, sbyte[] gene) => Math.Min(query.Length, gene.Length) / stride;

    /// <summary>How many windows the measured gene is scored over.</summary>
    public int Windows => count;

    /// <summary>Every window's distance at every shift, for one gene; read by <see cref="Score"/> until the next call.</summary>
    /// <param name="gene">The gene's stored levels in query layout (<see cref="ZCurveResidueProfile.QueryFromFeatures"/> of its windows).</param>
    public void Measure(sbyte[][] atShifts, sbyte[] gene, int windows)
    {
        count = windows;
        for (int w = 0; w < count; w++)
            for (int s = 0; s < shifts; s++) distances[w * shifts + s] = Distance(atShifts[s], gene, w);
    }

    /// <summary>
    /// 1 - the least (the windows' distances plus the cost of their shifts) per window, each window's shift free within
    /// <paramref name="range"/> residues of the unshifted query. <paramref name="chosen"/>, if given, takes each window's shift in residues.
    /// </summary>
    /// <param name="step">Shifts are multiples of this many residues (1: every shift). What a job carrying the query as windows of `step`
    /// residues instead of the protein could recut, since Legendre moments recompose exactly from finer windows but only at their boundaries.</param>
    public double Score(double perResidue, double startCost, int range, int[]? chosen = null, int step = 1)
    {
        int reach = Math.Min(range, maxShift) / step * step;
        int from = maxShift - reach, width = 2 * (reach / step) + 1, middle = reach / step;
        double between = step * perResidue;
        for (int s = 0; s < width; s++) best[s] = distances[from + s * step] + startCost * step * Math.Abs(s - middle);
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
            for (int s = 0; s < width; s++) best[s] = distances[w * shifts + from + s * step] + carry[s];
        }
        int end = 0;
        for (int s = 1; s < width; s++) if (best[s] < best[end]) end = s;
        if (chosen is not null)
            for (int w = count - 1, s = end; w >= 0; w--)
            {
                chosen[w] = (s - middle) * step;
                if (w > 0) s = came[w * shifts + s];
            }
        return 1 - best[end] / count;
    }

    /// <summary>Today's score of the measured gene: no freedom at all, which must equal <see cref="ZCurveResidueProfile.Score"/> to the bit.</summary>
    public double Unshifted() => Score(0, 0, 0);

    // Window `w` of both, as ZCurveResidueProfile.DistanceSum weighs it: two integer sums of squared level differences in one double
    // expression, so this agrees with the library's AVX2 and scalar paths to the last bit.
    private static double Distance(sbyte[] query, sbyte[] gene, int w)
    {
        int codonSquared = 0, residueSquared = 0;
        for (int f = 0; f < codonCount; f++)
        {
            int d = query[w * stride + f] - gene[w * stride + f];
            codonSquared += d * d;
        }
        for (int i = 0; i < residueCount; i++)
        {
            int d = query[w * stride + lane + i] - gene[w * stride + lane + i];
            residueSquared += d * d;
        }
        return Math.Sqrt(codonWeight * codonSquared + residueWeight * residueSquared);
    }
}
