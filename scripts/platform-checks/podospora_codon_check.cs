#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;

// Podospora codon check (2026-12-29, beside step 1 of the card "does protein search recognise what the fungal decoder misses?"): in a real
// gene selection keeps the protein, so differences between two close genomes pile up at codon position 3; in a stretch that isn't coding
// they fall on the three positions alike. Neither an annotation nor a catalogue is trusted for it.
//   dotnet run -c Release scripts/platform-checks/podospora_codon_check.cs <genes.tsv> [output.csv]
// from the repo root, no database; genes.tsv is what splice_join_check.cs --genome writes beside its CSV.
// Each gene of P. pseudocomata is laid on P. bellae-mahoneyi by 20-mers unique in both, the stretches between them aligned base by base.
// The control is the exact genes' own exon structures dropped at random places clear of annotated and called genes, on either strand.
// Per gene, a log-likelihood ratio of its differences under the exact genes' shares by codon position (learned on half of them, tested on
// the other half) against the control's; the cut is what 5% of the controls pass. A gene with few differences can't be told either way, so
// the share a group would need of real genes to give its pooled position-3 share is printed beside it, with a bootstrap over genes.
// Calls opposite an annotated gene carry that gene's own pattern on their strand and are kept apart.
const int k = 20, flank = 60;
var watch = Stopwatch.StartNew();
string folder = Path.Combine("data", "genomes", "eukaryotes");
Dictionary<string, string> source = [], target = [];
Parallel.Invoke(() => source = GeneStructures.ReadGenome(Path.Combine(folder, "GCF_035222375.1_CBS415.72m_1.0_genomic.fna.gz")),
    () => target = GeneStructures.ReadGenome(Path.Combine(folder, "GCF_035222275.1_CBS112042p_1.0_genomic.fna.gz")));
var structures = GeneStructures.Read(args[0]).Where(g => g.Genome == "Podospora pseudocomata").ToList();

(ulong[] Keys, long[] At, string[] Names) sourceIndex = default, targetIndex = default;
Parallel.Invoke(() => sourceIndex = UniqueKmers(source), () => targetIndex = UniqueKmers(target));
Console.WriteLine($"{source.Values.Sum(s => (long)s.Length):N0} and {target.Values.Sum(s => (long)s.Length):N0} bases, {sourceIndex.Keys.Length:N0} and {targetIndex.Keys.Length:N0} unique {k}-mers ({watch.Elapsed.TotalSeconds:F0} s).");

// Exact structures at random clear places.
var random = new Random(20261229);
var taken = source.ToDictionary(s => s.Key, s => new int[s.Value.Length + 1]);
foreach (var g in structures) { var t = taken[g.SeqId]; for (int i = g.Start; i < g.End; i++) t[i + 1] = 1; }
foreach (var t in taken.Values) for (int i = 1; i < t.Length; i++) t[i] += t[i - 1];
var names = source.Keys.ToArray();
var offsets = new long[names.Length + 1];
for (int i = 0; i < names.Length; i++) offsets[i + 1] = offsets[i] + source[names[i]].Length;
var genes = structures.Where(g => g.Group is not null && g.Bases >= 3 * 50).Select(g => (Gene: g, Group: g.Group == "extra" && g.Reason.Length > 0 ? "extra, opposite a gene" : g.Group!)).ToList();
int unplaced = 0;
foreach (var g in genes.Where(g => g.Group == "exact").Select(g => g.Gene).ToList())
{
    bool placed = false;
    for (int attempt = 0; attempt < 500 && !placed; attempt++)
    {
        long at = random.NextInt64(offsets[^1]);
        int c = Array.FindLastIndex(offsets, o => o <= at), start = (int)(at - offsets[c]), end = start + g.End - g.Start;
        if (end > source[names[c]].Length || taken[names[c]][end] != taken[names[c]][start]) continue;
        genes.Add((g with { SeqId = names[c], Reverse = random.Next(2) == 0, Exons = g.Exons.Select(e => (e.Start - g.Start + start, e.End - g.Start + start)).ToArray(), Product = "" }, "control"));
        placed = true;
    }
    if (!placed) unplaced++;
}
Console.WriteLine($"{unplaced:N0} exact structures found no clear place for a control.");

var results = new Result[genes.Count];
Parallel.For(0, genes.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) }, i => results[i] = Compare(genes[i].Gene, genes[i].Group));
Console.WriteLine($"{results.Length:N0} genes compared ({watch.Elapsed.TotalSeconds:F0} s).");

// Shares by codon position: the exact genes' from one half, the control's from one half; everything below is on the other halves.
bool Learn(Result r) => (r.Gene.Name.Length + r.Gene.Start / 7) % 2 == 0;
var usable = results.Where(r => r.Covered >= 0.8).ToList();
double[] Shares(IEnumerable<Result> rs)
{
    var sums = new double[3];
    foreach (var r in rs) for (int p = 0; p < 3; p++) sums[p] += r.Differences[p];
    return sums.Select(s => s / sums.Sum()).ToArray();
}
var coding = Shares(usable.Where(r => r.Group == "exact" && Learn(r)));
var background = Shares(usable.Where(r => r.Group == "control" && Learn(r)));
Console.WriteLine($"Differences on codon positions 1 / 2 / 3: exact genes {string.Join(" / ", coding.Select(c => c.ToString("P1")))}, control {string.Join(" / ", background.Select(c => c.ToString("P1")))}");
foreach (var r in results) r.Ratio = Enumerable.Range(0, 3).Sum(p => r.Differences[p] * Math.Log(coding[p] / background[p]));
var test = usable.Where(r => r.Group is not ("exact" or "control") || !Learn(r)).ToList();
var controls = test.Where(r => r.Group == "control").Select(r => r.Ratio).OrderDescending().ToArray();
double cut = controls[(int)(0.05 * controls.Length)];
Console.WriteLine($"Cut: ratio above {cut:F2} (5% of {controls.Length:N0} controls)");

double Pool(IReadOnlyCollection<Result> rs) => (Shares(rs)[2] - background[2]) / (coding[2] - background[2]);
string[] differenceBins = ["0-4", "5-9", "10-19", "20-39", "40+"];
int BinOf(Result r) => r.Total < 5 ? 0 : r.Total < 10 ? 1 : r.Total < 20 ? 2 : r.Total < 40 ? 3 : 4;
// The cut holds 5% over all controls, not at every number of differences (controls with 0-4 pass it far more often), so a group's pass
// share is read between the controls' and the exact genes' at the same number of differences.
double[] PassByBin(string group) => Enumerable.Range(0, 5).Select(b => test.Where(r => r.Group == group && BinOf(r) == b).Average(r => r.Ratio > cut ? 1.0 : 0)).ToArray();
double[] exactByBin = PassByBin("exact"), controlByBin = PassByBin("control");
double ByGene(IReadOnlyCollection<Result> rs) => rs.Average(r => ((r.Ratio > cut ? 1 : 0) - controlByBin[BinOf(r)]) / (exactByBin[BinOf(r)] - controlByBin[BinOf(r)]));
Console.WriteLine($"\n{"group",-32} {"genes",6} {"no match",8} {"used",6} {"diff/kb",7} {"pos 3",6} {"past cut",8} {"real share, by gene [95%]",26} {"real share, pooled [95%]",26} {"frame kept",10} {"ORF kept",8}");
void Line(string name, Func<Result, bool> of)
{
    var all = results.Where(of).ToList();
    var used = test.Where(of).ToList();
    if (used.Count < 20) { Console.WriteLine($"{name,-32} {all.Count,6:N0} {all.Count(r => r.Covered < 0.8) / (double)Math.Max(1, all.Count),8:P1} {used.Count,6} too few"); return; }
    var samples = Enumerable.Range(0, 1000).Select(_ => Enumerable.Range(0, used.Count).Select(_ => used[random.Next(used.Count)]).ToList()).ToList();
    double[] draws = samples.Select(Pool).Order().ToArray(), byGene = samples.Select(ByGene).Order().ToArray();
    int inFrame = used.Sum(r => r.GapsInFrame), gaps = used.Sum(r => r.Gaps);
    Console.WriteLine($"{name,-32} {all.Count,6:N0} {all.Count(r => r.Covered < 0.8) / (double)all.Count,8:P1} {used.Count,6:N0} {1000.0 * used.Sum(r => r.Total) / used.Sum(r => r.Aligned),7:F1} {Shares(used)[2],6:P1} " +
        $"{used.Count(r => r.Ratio > cut) / (double)used.Count,8:P1} {ByGene(used),12:P0} [{byGene[25],4:P0} to {byGene[974],4:P0}] {Pool(used),12:P0} [{draws[25],4:P0} to {draws[974],4:P0}] {(gaps == 0 ? double.NaN : inFrame / (double)gaps),10:P0} {used.Count(r => r.OrfKept) / (double)used.Count,8:P1}");
}
Line("exact (test half)", r => r.Group == "exact");
Line("exact, no function", r => r.Group == "exact" && !r.Gene.IsNamed);
Line("exact under 200 aa", r => r.Group == "exact" && r.Gene.Bases < 600);
Line("control (test half)", r => r.Group == "control");
Line("missed", r => r.Group == "missed");
Line("missed, named", r => r.Group == "missed" && r.Gene.IsNamed);
Line("missed, no function", r => r.Group == "missed" && !r.Gene.IsNamed);
Line("missed, scores under zero", r => r.Group == "missed" && r.Gene.Reason.StartsWith("scores under zero"));
Line("missed, outscored", r => r.Group == "missed" && r.Gene.Reason.StartsWith("outscored"));
Line("missed, other strand called", r => r.Group == "missed" && r.Gene.Class.Contains("other strand"));
Line("missed under 100 aa", r => r.Group == "missed" && r.Gene.Bases < 300);
Line("missed, 100 aa and up", r => r.Group == "missed" && r.Gene.Bases >= 300);
Line("extra, clear of genes", r => r.Group == "extra");
Line("extra, opposite a gene", r => r.Group == "extra, opposite a gene");

Console.WriteLine($"\nPast the cut by number of differences (genes):");
Console.WriteLine($"{"",-10}" + string.Concat(new[] { "exact", "control", "missed", "extra" }.Select(g => $"{g,18}")));
for (int b = 0; b < 5; b++)
    Console.WriteLine($"{differenceBins[b],-10}" + string.Concat(new[] { "exact", "control", "missed", "extra" }.Select(g =>
    {
        var of = test.Where(r => r.Group == g && BinOf(r) == b).ToList();
        return $"{(of.Count == 0 ? "-" : (of.Count(r => r.Ratio > cut) / (double)of.Count).ToString("P0")),10} {"(" + of.Count + ")",7}";
    })));
if (args.Length > 1)
    File.WriteAllLines(args[1], results.Select(r => string.Create(CultureInfo.InvariantCulture,
        $"{r.Group}\t{r.Gene.SeqId}\t{r.Gene.Start}\t{r.Gene.End}\t{r.Gene.Bases / 3}\t{r.Covered:F2}\t{r.Differences[0]}\t{r.Differences[1]}\t{r.Differences[2]}\t{r.Ratio:F2}\t{r.Gaps}\t{r.GapsInFrame}\t{r.OrfKept}\t{r.Gene.Name}\t{r.Gene.Product}"))
        .Prepend("group\tseq\tstart\tend\tlength_aa\tcovered\tdiff1\tdiff2\tdiff3\tratio\tgaps\tgaps_in_frame\torf_kept\tname\tproduct"));
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s.");

static (ulong[] Keys, long[] At, string[] Names) UniqueKmers(Dictionary<string, string> genome)
{
    // Canonical k-mers; At = sequence << 33 | position << 1 | (the forward strand's form is the reverse complement).
    var names = genome.Keys.ToArray();
    int total = genome.Values.Sum(s => Math.Max(0, s.Length - k + 1)), n = 0;
    var keys = new ulong[total];
    var at = new long[total];
    const ulong mask = (1UL << (2 * k)) - 1;
    for (int c = 0; c < names.Length; c++)
    {
        var s = genome[names[c]];
        ulong forward = 0, reverse = 0;
        int run = 0;
        for (int i = 0; i < s.Length; i++)
        {
            int d = GeneStructures.Digit(s[i]);
            if (d < 0) { run = 0; continue; }
            forward = ((forward << 2) | (uint)d) & mask;
            reverse = (reverse >> 2) | ((ulong)(3 - d) << (2 * k - 2));
            if (++run < k || forward == reverse) continue;
            keys[n] = Math.Min(forward, reverse);
            at[n++] = ((long)c << 33) | ((long)(i - k + 1) << 1) | (reverse < forward ? 1L : 0);
        }
    }
    Array.Sort(keys, at, 0, n);
    int kept = 0;
    for (int i = 0; i < n;)
    {
        int j = i + 1;
        while (j < n && keys[j] == keys[i]) j++;
        if (j == i + 1) (keys[kept], at[kept++]) = (keys[i], at[i]);
        i = j;
    }
    return (keys[..kept], at[..kept], names);
}

Result Compare(GeneStructure gene, string group)
{
    var s = source[gene.SeqId];
    int from = Math.Max(0, gene.Start - flank), to = Math.Min(s.Length, gene.End + flank);
    // Shared unique k-mers as (source position, target sequence, same strand, target position); a reversed one is indexed by its last base.
    var anchors = new List<(int At, int Sequence, bool Same, int Target)>();
    ulong forward = 0, reverse = 0;
    int run = 0;
    const ulong mask = (1UL << (2 * k)) - 1;
    for (int i = from; i < to; i++)
    {
        int d = GeneStructures.Digit(s[i]);
        if (d < 0) { run = 0; continue; }
        forward = ((forward << 2) | (uint)d) & mask;
        reverse = (reverse >> 2) | ((ulong)(3 - d) << (2 * k - 2));
        if (++run < k || forward == reverse) continue;
        ulong key = Math.Min(forward, reverse);
        int t = Array.BinarySearch(targetIndex.Keys, key);
        if (t < 0 || Array.BinarySearch(sourceIndex.Keys, key) < 0) continue;
        long at = targetIndex.At[t];
        bool same = (at & 1) == (reverse < forward ? 1 : 0);
        int position = (int)((at >> 1) & 0xFFFFFFFF);
        anchors.Add((i - k + 1, (int)(at >> 33), same, same ? position : position + k - 1));
    }
    var map = new int[to - from];
    Array.Fill(map, -1);
    if (anchors.Count == 0) return new Result(gene, group, [0, 0, 0], 0, 0, 0, 0, false);
    // The place most anchors agree on, within 2 kb of the median diagonal, then the longest run in step along it.
    var place = anchors.GroupBy(a => (a.Sequence, a.Same)).MaxBy(g => g.Count())!.ToList();
    bool sameStrand = place[0].Same;
    var targetSequence = target[targetIndex.Names[place[0].Sequence]];
    int DiagonalOf((int At, int Sequence, bool Same, int Target) a) => sameStrand ? a.Target - a.At : a.Target + a.At;
    int middle = place.Select(DiagonalOf).Order().ElementAt(place.Count / 2);
    int step = sameStrand ? 1 : -1, lastAt = int.MinValue, lastTarget = 0;
    foreach (var a in place.Where(a => Math.Abs(DiagonalOf(a) - middle) <= 2000).OrderBy(a => a.At))
    {
        if (lastAt == int.MinValue)
        {
            for (int j = 0; j < k; j++) map[a.At + j - from] = a.Target + step * j;
            (lastAt, lastTarget) = (a.At + k - 1, a.Target + step * (k - 1));
            continue;
        }
        int end = a.At + k - 1, endTarget = a.Target + step * (k - 1);
        int gapSource = a.At - lastAt - 1, gapTarget = step * (a.Target - lastTarget) - 1;
        if (gapSource < 0 || gapTarget < 0)
        {
            // Overlaps the last anchor: extend if on the same diagonal, else skip as out of step.
            if (step * (endTarget - lastTarget) != end - lastAt) continue;
            for (int p = lastAt + 1; p <= end; p++) map[p - from] = lastTarget + step * (p - lastAt);
        }
        else
        {
            AlignGap(s, lastAt + 1, gapSource, targetSequence, lastTarget + step, gapTarget, step, map, from);
            for (int j = 0; j < k; j++) map[a.At + j - from] = a.Target + step * j;
        }
        (lastAt, lastTarget) = (end, endTarget);
    }

    // Along the coding sequence in its own direction.
    var positions = gene.Exons.SelectMany(e => Enumerable.Range(e.Start, e.End - e.Start)).ToArray();
    if (gene.Reverse) Array.Reverse(positions);
    int covered = positions.Count(p => map[p - from] >= 0), offset = 0;
    if (gene.Partial)
        offset = Enumerable.Range(0, 3).FirstOrDefault(o => !GeneStructures.Translate(GeneStructures.CodingSequence(gene, s), o).TrimEnd('*').Contains('*'));
    var differences = new int[3];
    var other = new System.Text.StringBuilder();
    for (int i = 0; i < positions.Length; i++)
    {
        int t = map[positions[i] - from];
        if (t < 0) continue;
        int a = GeneStructures.Digit(s[positions[i]]), b = GeneStructures.Digit(targetSequence[t]);
        if (!sameStrand && b >= 0) b = 3 - b;
        if (a >= 0 && b >= 0 && a != b) differences[(i - offset + 3) % 3]++;
    }
    // Gaps inside exons, either way, and the counterpart's reading frame through the same exons.
    int gaps = 0, inFrame = 0;
    foreach (var e in gene.Exons)
    {
        int lost = 0, last = -1;
        for (int p = e.Start; p < e.End; p++)
        {
            int t = map[p - from];
            if (t < 0) { lost++; continue; }
            if (last >= 0)
            {
                int inserted = Math.Abs(t - last) - 1, change = inserted - lost;
                if (change != 0) { gaps++; if (change % 3 == 0) inFrame++; }
                for (int j = 1; j <= inserted; j++) other.Append(targetSequence[last + step * j]);
            }
            other.Append(targetSequence[t]);
            (last, lost) = (t, 0);
        }
    }
    var text = other.ToString();
    if (!sameStrand) text = string.Concat(text.Select(c => GeneStructures.ReverseComplement(c.ToString())));
    if (gene.Reverse) text = GeneStructures.ReverseComplement(text);
    var protein = covered == positions.Length && text.Length % 3 == 0 ? GeneStructures.Translate(text) : "";
    bool orf = protein.Length > 1 && protein[0] == 'M' && protein[^1] == '*' && protein.IndexOf('*') == protein.Length - 1;
    return new Result(gene, group, differences, covered, covered / (double)positions.Length, gaps, inFrame, orf);
}

// Global alignment of a stretch between two anchors: base against base when both sides are equally long and mostly the same, else affine
// gaps (match 5, mismatch -4, gap -12 then -1 a base). A stretch too long for that stays unaligned.
static void AlignGap(string s, int start, int n, string t, int targetStart, int m, int step, int[] map, int from)
{
    if (n == 0) return;
    int At(int j) { int d = GeneStructures.Digit(t[targetStart + step * j]); return d < 0 ? 9 : step > 0 ? d : 3 - d; }
    if (n == m)
    {
        int wrong = 0;
        for (int i = 0; i < n; i++) if (GeneStructures.Digit(s[start + i]) != At(i)) wrong++;
        if (wrong <= Math.Max(2, 0.25 * n))
        {
            for (int i = 0; i < n; i++) map[start + i - from] = targetStart + step * i;
            return;
        }
    }
    if (m == 0 || (long)n * m > 4_000_000) return;
    const int open = -12, extend = -1, low = -1_000_000;
    int[] match = new int[m + 1], up = new int[m + 1], left = new int[m + 1];
    var trace = new byte[(n + 1) * (m + 1)]; // bits 0-1: where a match came from; 2: up extends; 3: left extends
    for (int j = 1; j <= m; j++) { match[j] = low; up[j] = low; left[j] = open + extend * j; trace[j] = 8; }
    up[0] = left[0] = low;
    for (int i = 1; i <= n; i++)
    {
        int diagonalMatch = match[0], diagonalUp = up[0], diagonalLeft = left[0], a = GeneStructures.Digit(s[start + i - 1]);
        match[0] = low; left[0] = low; up[0] = open + extend * i; trace[i * (m + 1)] = 4;
        for (int j = 1; j <= m; j++)
        {
            int nextMatch = match[j], nextUp = up[j], nextLeft = left[j];
            byte mark = 0;
            int best = diagonalMatch;
            if (diagonalUp > best) (best, mark) = (diagonalUp, 1);
            if (diagonalLeft > best) (best, mark) = (diagonalLeft, 2);
            int opened = Math.Max(nextMatch, nextLeft) + open + extend, extended = nextUp + extend;
            if (extended > opened) mark |= 4;
            up[j] = Math.Max(opened, extended);
            opened = Math.Max(match[j - 1], up[j - 1]) + open + extend; extended = left[j - 1] + extend;
            if (extended > opened) mark |= 8;
            left[j] = Math.Max(opened, extended);
            match[j] = best + (a == At(j - 1) ? 5 : -4);
            trace[i * (m + 1) + j] = mark;
            (diagonalMatch, diagonalUp, diagonalLeft) = (nextMatch, nextUp, nextLeft);
        }
    }
    // Between a gap's opening and the state before it only the better of the two is needed, found again from the marks' order: a gap opens
    // from a match unless the other kind of gap was better there, which these costs make rare enough to treat as a match.
    int state = match[m] >= up[m] && match[m] >= left[m] ? 0 : up[m] >= left[m] ? 1 : 2;
    for (int i = n, j = m; i > 0 && j > 0;)
    {
        byte mark = trace[i * (m + 1) + j];
        if (state == 0)
        {
            map[start + i - 1 - from] = targetStart + step * (j - 1);
            state = mark & 3;
            i--; j--;
        }
        else if (state == 1) { if ((mark & 4) == 0) state = 0; i--; }
        else { if ((mark & 8) == 0) state = 0; j--; }
    }
}

sealed record Result(GeneStructure Gene, string Group, int[] Differences, int Aligned, double Covered, int Gaps, int GapsInFrame, bool OrfKept)
{
    public double Ratio { get; set; }
    public int Total => Differences.Sum();
}
