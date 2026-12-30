// A whole strand read as genes with nothing given: the chain of ATG..stop genes, each a chain of exons in one frame, with the highest total
// score. Exon interiors are scored by in-frame hexamers, the codon a join splits by a codon table, joins by the site scores, and every gene
// pays GeneCost. An intron pays IntronCost per base, so a chain can't bridge the space between genes for free. Since a hexamer sum is a
// difference of two prefix sums, the best way into each of the three frames is one running maximum, and a strand takes linear time.
// Not representable: an exon without one whole codon of its own, and a stop codon split by an intron.
internal sealed class DecoderModel
{
    public double[] Hexamer = [], Junction = [];
    // SiteBonus moves the site scores' prior from "any GT of the genome" to "a GT inside a gene", where a real one is far likelier.
    public double GeneCost, IntronCost, SiteBonus;
    public int MinIntron;
    // What an intron of each length scores, for the lengths it covers; longer ones go on from its last value at IntronCost a base.
    public double[]? IntronLengths;
    public double[,]? StartPwm;
    public int StartBefore;
    // Instead of StartPwm: a first-order chain over the StartBefore bases before the ATG and the 3 after it, [place, base before, base],
    // and a constant, the ATG's own score, which keeps GeneCost on the same scale.
    public double[,,]? StartChain;
    public double StartConstant;
    // 0: every in-frame hexamer summed at stride 3, so each interior codon's own marginal is counted twice (as built, to 2026-12-29).
    // 1: the same, less each interior codon's log-odds, which is the first-order chain over codons: log P(c0) + sum log P(ck|ck-1).
    // The codons an exon's run begins and ends with are not interior, and a codon split by a join keeps Junction's score as before.
    public int Coding;

    public int Window => IntronLengths?.Length ?? MinIntron;
    public double Tail => IntronLengths is { } l ? l[^1] + IntronCost * (l.Length - 1) : 0;
    public double LengthScore(int length) => length < Window ? IntronLengths![length] : Tail - IntronCost * length;
}

internal sealed record DecodedGene(double Score, (int Start, int End)[] Exons);

internal sealed record ChainScore(double Total, double Coding, double Sites, double Start, string? Reason);

internal static class GeneDecoder
{
    private const double impossible = double.NegativeInfinity;
    // The pending states an exon can complete with 0, 1 or 2 of its own bases.
    private static readonly int[][] statesNeeding = [[0], [.. Enumerable.Range(5, 16)], [.. Enumerable.Range(1, 4)]];

    public static List<DecodedGene> Decode(byte[] s, int[] donors, double[] donorScores, int[] acceptors, double[] acceptorScores, DecoderModel model,
        int from = 0, int to = int.MaxValue)
    {
        int n = Math.Min(to, s.Length);
        var hexamers = HexamerSums(s, model, from, n);
        double Sum(int at) => hexamers[at - from];
        // Each pair pays back the codon it shares with the one before it, so a run's first codon keeps its own log-odds: log P(c0) is the
        // chain's first term and only the strict interior cancels. Added wherever a run opens: at an ATG and after a join.
        double First(int at) => model.Coding != 0 && CodonAt(s, at) is int c && c >= 0 ? model.Junction[c] : 0;
        var nodes = new List<Node>();
        double[] entry = [impossible, impossible, impossible], intron = new double[21];
        int[] entryNode = [-1, -1, -1], intronNode = new int[21];
        Array.Fill(intron, impossible);
        var waitingEntries = new List<(int First, double Value, int Node)>();
        // Donors close enough for their exact length to matter; past the window only the best per state is kept.
        var near = new List<(int At, int State, double Value, int Node)>();
        double[] best = new double[21];
        int[] bestNode = new int[21];
        int window = model.Window;
        double tail = model.Tail;
        double done = 0;
        int doneNode = -1, di = FirstFrom(donors, from), ai = FirstFrom(acceptors, from);

        for (int p = from; p <= n; p++)
        {
            // A stop only counts once its third base is read: a donor inside the codon may still cut it away.
            if (p >= 3 && IsStop(CodonAt(s, p - 3)))
            {
                int r = p % 3;
                if (entry[r] > impossible)
                {
                    double value = entry[r] + Sum(p - 6);
                    if (value > done) { nodes.Add(new Node(entryNode[r], p, value)); done = value; doneNode = nodes.Count - 1; }
                }
                entry[r] = impossible;
            }
            for (int i = waitingEntries.Count - 1; i >= 0; i--)
            {
                var (first, value, node) = waitingEntries[i];
                if (first + 3 > p) continue;
                if (value > entry[first % 3]) { entry[first % 3] = value; entryNode[first % 3] = node; }
                waitingEntries.RemoveAt(i);
            }
            int passed = 0;
            while (passed < near.Count && near[passed].At + window <= p)
            {
                var (at, state, value, node) = near[passed++];
                double far = value + tail + model.IntronCost * at;
                if (far > intron[state]) { intron[state] = far; intronNode[state] = node; }
            }
            if (passed > 0) near.RemoveRange(0, passed);
            if (ai < acceptors.Length && acceptors[ai] == p)
            {
                double site = acceptorScores[ai++] + model.SiteBonus;
                for (int state = 0; state < 21; state++) { best[state] = intron[state] - model.IntronCost * p; bestNode[state] = intronNode[state]; }
                foreach (var (at, state, value, node) in near)
                {
                    if (at + model.MinIntron > p) break;
                    double with = value + model.IntronLengths![p - at];
                    if (with > best[state]) { best[state] = with; bestNode[state] = node; }
                }
                for (int need = 0; need < 3; need++)
                {
                    int first = p + need;
                    if (first + 3 > n || IsStop(CodonAt(s, first))) continue;
                    double top = impossible;
                    int source = -1;
                    foreach (int state in statesNeeding[need])
                    {
                        if (best[state] == impossible) continue;
                        double join = JunctionScore(s, p, state, need, model.Junction);
                        if (best[state] + join > top) { top = best[state] + join; source = state; }
                    }
                    if (source < 0) continue;
                    nodes.Add(new Node(bestNode[source], p, 0, Join: true));
                    waitingEntries.Add((first, top + site - Sum(first) + First(first), nodes.Count - 1));
                }
            }
            if (di < donors.Length && donors[di] == p)
            {
                double site = donorScores[di++] + model.SiteBonus;
                for (int r = 0; r < 3; r++)
                {
                    if (entry[r] == impossible) continue;
                    int left = ((p - r) % 3 + 3) % 3, state = Pending(s, p - left, p);
                    if (state < 0) continue;
                    nodes.Add(new Node(entryNode[r], p, 0, Join: true));
                    near.Add((p, state, entry[r] + Sum(p - left - 3) + site, nodes.Count - 1));
                }
            }
            if (IsAtg(s, p))
            {
                nodes.Add(new Node(doneNode, p, done));
                waitingEntries.Add((p, done - model.GeneCost + StartScore(s, p, model) - Sum(p) + First(p), nodes.Count - 1));
            }
        }
        return Trace(nodes, doneNode);
    }

    // The score of one given chain under the same rules, computed on its own so it can check the decoder; Reason says why it can't be formed.
    public static ChainScore Score(byte[] s, (int Start, int End)[] exons, Func<int, double?> donor, Func<int, double?> acceptor, DecoderModel model)
    {
        static ChainScore No(string reason) => new(double.NaN, 0, 0, 0, reason);
        if (!IsAtg(s, exons[0].Start)) return No("no ATG at the annotated start");
        double coding = 0, sites = 0;
        int state = 0;
        for (int k = 0; k < exons.Length; k++)
        {
            var (from, to) = exons[k];
            if (k > 0)
            {
                int gap = from - exons[k - 1].End;
                if (gap < model.MinIntron) return No("intron under the minimum length");
                if (exons[k - 1].End + 1 >= s.Length || s[exons[k - 1].End] != 2 || s[exons[k - 1].End + 1] != 3 || from < 2 || s[from - 2] != 0 || s[from - 1] != 2)
                    return No("intron not GT..AG");
                if (donor(exons[k - 1].End) is not { } d || acceptor(from) is not { } a) return No("splice site filtered out");
                sites += d + a + 2 * model.SiteBonus + model.LengthScore(gap);
                int need = (3 - PendingLength(state)) % 3;
                if (from + need > to) return No("exon without a whole codon");
                double join = JunctionScore(s, from, state, need, model.Junction);
                if (join == impossible) return No("stop codon split by an intron, or in frame");
                coding += join;
                from += need;
            }
            bool last = k == exons.Length - 1;
            int left = (to - from) % 3, end = to - left;
            if (last)
            {
                if (left != 0 || end - 3 < from || !IsStop(CodonAt(s, end - 3))) return No("no stop at the annotated end");
                end -= 3;
            }
            if (end - from < 3) return No("exon without a whole codon");
            for (int i = from; i < end; i += 3) if (IsStop(CodonAt(s, i))) return No("stop codon split by an intron, or in frame");
            for (int i = from; i + 6 <= end; i += 3) if (HexamerAt(s, i) is int h and >= 0) coding += model.Hexamer[h];
            // The chain form: this exon's run keeps its first codon's own log-odds and every pair pays back the codon it shares with the
            // one before it, so only the strict interior cancels. A run of one codon is then scored by that codon alone.
            if (model.Coding != 0)
            {
                if (CodonAt(s, from) is int c0 and >= 0) coding += model.Junction[c0];
                for (int i = from; i + 6 <= end; i += 3) if (CodonAt(s, i) is int c and >= 0) coding -= model.Junction[c];
            }
            if (!last && (state = Pending(s, end, to)) < 0) return No("unknown base at a join");
        }
        double start = StartScore(s, exons[0].Start, model);
        return new ChainScore(coding + sites + start - model.GeneCost, coding, sites, start, null);
    }

    private static List<DecodedGene> Trace(List<Node> nodes, int at)
    {
        var genes = new List<DecodedGene>();
        while (at >= 0)
        {
            double end = nodes[at].Value;
            var cuts = new List<int> { nodes[at].At };
            int node = nodes[at].Previous;
            while (nodes[node].Join) { cuts.Add(nodes[node].At); node = nodes[node].Previous; }
            cuts.Add(nodes[node].At);
            cuts.Reverse();
            var exons = new (int, int)[cuts.Count / 2];
            for (int i = 0; i < exons.Length; i++) exons[i] = (cuts[2 * i], cuts[2 * i + 1]);
            genes.Add(new DecodedGene(end - nodes[node].Value, exons));
            at = nodes[node].Previous;
        }
        genes.Reverse();
        return genes;
    }

    // Per frame, the running sum of the hexamer at each position; in the chain form each pair also pays back the codon it shares with the
    // next one, so a difference of two sums counts every codon but the run's first once, and the last is added back where the run closes.
    private static double[] HexamerSums(byte[] s, DecoderModel model, int from, int to)
    {
        var sums = new double[to - from + 4];
        for (int i = from; i < to; i++)
        {
            double step = HexamerAt(s, i) is int h and >= 0 ? model.Hexamer[h] : 0;
            if (model.Coding != 0 && CodonAt(s, i) is int c and >= 0) step -= model.Junction[c];
            sums[i - from + 3] = sums[i - from] + step;
        }
        return sums;
    }

    private static int FirstFrom(int[] sorted, int from) => Array.BinarySearch(sorted, from) is int at && at < 0 ? ~at : at;

    private static double StartScore(byte[] s, int at, DecoderModel model)
    {
        double total = 0;
        if (model.StartChain is { } chain)
        {
            int last = 4;
            for (int i = 0; i < chain.GetLength(0); i++)
            {
                int p = at - model.StartBefore + i + (i < model.StartBefore ? 0 : 3), b = p >= 0 && p < s.Length ? s[p] : 4;
                if (b < 4 && (last < 4 || i == 0)) total += chain[i, i == 0 ? 0 : last, b];
                last = b;
            }
            return total + model.StartConstant;
        }
        if (model.StartPwm is not { } pwm) return 0;
        for (int i = 0; i < pwm.GetLength(0); i++)
            if (at - model.StartBefore + i is int p && p >= 0 && p < s.Length && s[p] < 4) total += pwm[i, s[p]];
        return total;
    }

    private static double JunctionScore(byte[] s, int acceptor, int state, int need, double[] junction)
    {
        if (state == 0) return 0;
        int codon = state <= 4 ? state - 1 : state - 5;
        for (int i = acceptor; i < acceptor + need; i++) { if (i >= s.Length || s[i] > 3) return 0; codon = codon * 4 + s[i]; }
        return IsStop(codon) ? impossible : junction[codon];
    }

    // The bases an exon leaves over: 0 for none, 1-4 for one base, 5-20 for two.
    private static int Pending(byte[] s, int from, int to)
    {
        int state = 0;
        for (int i = from; i < to; i++) { if (s[i] > 3) return -1; state = state == 0 ? 1 + s[i] : 5 + (state - 1) * 4 + s[i]; }
        return state;
    }

    private static int PendingLength(int state) => state == 0 ? 0 : state <= 4 ? 1 : 2;

    private static int CodonAt(byte[] s, int i) => i < 0 || i + 2 >= s.Length || s[i] > 3 || s[i + 1] > 3 || s[i + 2] > 3 ? -1 : s[i] * 16 + s[i + 1] * 4 + s[i + 2];

    private static int HexamerAt(byte[] s, int i)
    {
        int a = CodonAt(s, i), b = CodonAt(s, i + 3);
        return a < 0 || b < 0 ? -1 : a * 64 + b;
    }

    private static bool IsStop(int codon) => codon is 48 or 50 or 56;

    private static bool IsAtg(byte[] s, int i) => i + 2 < s.Length && s[i] == 0 && s[i + 1] == 3 && s[i + 2] == 2;

    private readonly record struct Node(int Previous, int At, double Value, bool Join = false);
}
