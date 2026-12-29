#:project ../../SequenceAnalise/SequenceAnalise.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;
using System.Text.RegularExpressions;
using SequenceAnalyses;

// Run from the repo root (genomes in data/genomes/eukaryotes/, the DNAshape table in its shape/ folder); no database. Release:
//   dotnet run -c Release scripts/platform-checks/splice_join_check.cs [folder] [output.csv] [Podospora|Nelumbo]
// Check (f), 2026-11-12: once the candidate cut points are kept (check (e)'s model 3: site score + Z-curve bins + DNA shape bins, at the
// threshold keeping 95% of real sites), can the pieces be joined back into the right gene? Per annotated multi-exon gene (longest
// isoform, canonical GT..AG introns, ATG..stop, no internal stop), given its true start and end, a dynamic programme picks the best chain
// of pieces: every exon in an open reading frame, including the codons split across a join (the ORF rule), scored by the sites' log-odds
// plus w x a coding score: none (frame rule only), the Z-curve phase-specific composition (per codon position base frequencies, the 9
// phase-specific Z-curve parameters) or a 64-codon table (reference). w is tuned on the training genome, results are on its relative.
// "oracle" adds the true sites to the candidates: what's left is the joining's own error.
// Rule fixed before the run: continue only if in Nelumbo, both directions, kept sites, Z-curve score, intron sensitivity >= 50% and exact
// genes >= 20%; otherwise the puzzle-piece path is abandoned. It failed (Nelumbo Z-curve 32.5%), but the 64-codon reference reached 48.3%
// and 56.0% with the true sites added, so the coding score, not the site filter, is what binds.
//
// 2026-12-23, the card "the self-trained coding model in the eukaryote exon joiner" (the author: why not the viral route - ORFs, a
// simulated ribosome, the self-learning model - for eukaryotes?). Of the three, ORF enumeration can't work across introns and the
// simulated ribosome is prokaryotic (the eukaryote equivalent, Kozak scanning, was settled by gene_finding_check.cs --kozak-scan: the
// plain first in-frame ATG picks 92.7%). The third, the per-genome coding model bootstrapped from the genome's own long ORFs with no
// annotation at all, is the piece this joiner never had: both its tables are trained on one genome's annotation and tested on its
// relative, which assumes an annotated relative exists - and for most of the 469 unannotated eukaryotes it does not. Three arms are
// added, so the richer-model effect and the lost-labels effect can be read apart:
//   codon-self     the 64-codon table bootstrapped instead of annotated (what the labels are worth)
//   hexamer        coding hexamers against intron hexamers, from the annotation (what the richer model is worth)
//   hexamer-self   both at once: a 5th-order model, no annotation read. The arm the card is about.
// The bootstrap is CodingModelOf's, ported to this script's byte encoding (CountSelf below). A hexamer spans two codons, so only those
// wholly inside one exon are scored and the codon split across a join keeps its codon-table score, as before. Rules fixed before this
// run: the frame, zcurve and codon arms must reproduce 2026-11-12 (checked against the numbers below, or the run is void); the
// bootstrapped and annotated codon tables must correlate above 0.9 or the bootstrap found no coding statistics; hexamer-self must come
// within 3 points of the annotated codon arm's intron sensitivity on Podospora, or Nelumbo isn't run; and on Nelumbo, both directions,
// kept sites, it must reach intron sensitivity >= 50% and exact genes >= 20%, the 2026-11-12 bar on an arm that needs no annotation.
// What an ORF-only rule could find is already known and is not re-measured here: the single-exon share of the stored genes
// (eukaryote_intron_share.cs, 2026-12-23) is 20.2% and 20.4% for this Podospora pair, 17.6% and 16.4% for Nelumbo.
//
// --branch (2026-12-23, the author: "add the branch point and poly-Y tract to the acceptor model"). The spliceosome reads five signals per
// intron, not two. Model 3 scores the 5' and 3' splice sites and the composition around them, which leaves the branch point unseen
// altogether and the polypyrimidine tract visible only as the mean of the purine/pyrimidine track in the -25..-5 bin. This adds four
// features to the acceptor alone (a donor's copies stay zero):
//   branch score     the best match to a YNYURAY branch PWM with its adenosine 18-40 nt upstream of the 3' site, where U2 snRNP pairs;
//   branch distance  that adenosine's distance from the cut, which real finders weigh;
//   tract run        the longest unbroken run of C or T in -30..-3, which a composition mean cannot express;
//   tract purity     the pyrimidine share between the branch adenosine and the cut, the span U2AF65 actually covers.
// The branch point is not annotated, so its PWM is bootstrapped as a gene finder would: the best match to a degenerate seed inside each
// real intron's window is taken as that intron's branch point, and the PWM is rebuilt from those with Pwm, as the two splice sites' are.
// Because a changed site model changes which candidates pass the 95% recall threshold, it changes every arm's numbers, so it is off by
// default: a plain run stays the control and must still reproduce 2026-11-12 exactly.
// Rules fixed before the run:
//   1. Filter. At the same 95% recall of real acceptors, the share of all AG positions kept must fall by >= 10% of itself in both
//      genomes of a pair (Podospora 0.3796 -> <= 0.3416, 0.3701 -> <= 0.3331). Below that the four features do not sharpen the site model
//      and the line stops here.
//   2. End to end. On the hexamer-self arm, intron sensitivity must not fall by more than 0.5 points in either pair; >= +2 points in
//      either pair is what makes the features worth keeping.
//   3. Sanity. The learned PWM's strongest position must be the adenosine at index 5, and the modal branch distance must land in 18-40 nt;
//      otherwise the bootstrap latched onto something else and the arm is untestable, not failed.
//
// --unannotated (2026-12-29, step A of the cross-species card): a plain run still leans on two things a genome without an annotation
// doesn't have. hexamer-self reads the table bootstrapped from the relative, not from the genome being scored, and the 95% recall cut-offs
// are read off the test genome's own annotated sites. Here the self table is the scored genome's own and the cut-offs come from the
// training genome; only the gene's two ends are still given. "hexamer-self-relative" keeps the relative's table under the new cut-offs, so the two corrections read apart. Only the
// arms the rule needs run, and the test genome only at the weight tuned on the training one. Rule fixed before the run: hexamer-self finds
// >= 50% of introns on Podospora in both directions, or the joiner closes for unannotated genomes.
bool branch = args.Contains("--branch"), unannotated = args.Contains("--unannotated");
var positional = args.Where(a => !a.StartsWith("--", StringComparison.Ordinal)).ToArray();
var folder = positional.Length > 0 ? positional[0] : "data/genomes/eukaryotes";
var output = positional.Length > 1 ? positional[1] : "results/SpliceJoin_Check.csv";
var only = positional.Length > 2 ? positional[2] : null;
var pairs = new[]
{
    ("Podospora", ("Podospora bellae-mahoneyi", "GCF_035222275.1_CBS112042p_1.0"), ("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0")),
    ("Nelumbo", ("Nelumbo nucifera", "GCF_055504915.1_China_Antique-T2T"), ("Nelumbo lutea", "GCF_056320005.1_American_lotus-T2T")),
};
const int negativeSample = 200_000, chunk = 1_000_000, reach = 150, pad = reach + 2, tracks = 7, features = 1 + tracks * 6;
const int donorBefore = 3, donorAfter = 6, acceptorBefore = 14, acceptorAfter = 1, none = int.MaxValue;
const int selfMinCodons = 300, selfSkipCodons = 30;
// The branch point's heptamer, its adenosine's index in it, the window its adenosine is searched in (18-40 nt upstream of the cut, so the
// heptamer starts 23-45 before it), and the span the polypyrimidine tract is read over.
const int branchWidth = 7, branchAdenosine = 5, branchSearchFrom = 45, branchSearchTo = 23, tractFrom = 30, tractTo = 3, acceptorExtras = 4;
const double recall = 0.95, selfCorrelation = 0.9, selfGateMargin = 0.03, filterGain = 0.10;
int width = branch ? features + acceptorExtras : features;
int[] binFrom = [-150, -75, -25, 5, 25, 75], binTo = [-75, -25, -5, 25, 75, 150];
double[] weights = [0.25, 0.5, 1, 2, 4];
var clock = Stopwatch.StartNew();
void Log(string message) => Console.WriteLine($"[{clock.Elapsed:hh\\:mm\\:ss}] {message}");

// ---- shape table (as check (e)) -----------------------------------------------------------------------------------------------------------
static int Code(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };
var shape = new float[1024, 4]; var known = new bool[1024];
foreach (var line in File.ReadLines(Path.Combine(folder, "shape", "pentamers.txt")))
{
    var f = line.Split(' '); int k = 0; foreach (char c in f[0]) k = k * 4 + Code(c);
    float V(int i) => float.Parse(f[1 + i], CultureInfo.InvariantCulture);
    shape[k, 0] = V(0); shape[k, 1] = V(6); shape[k, 2] = V(18); shape[k, 3] = V(24); known[k] = true;
    int rc = 0; for (int i = 4; i >= 0; i--) rc = rc * 4 + (3 - Code(f[0][i]));
    if (!known[rc]) { shape[rc, 0] = V(0); shape[rc, 1] = V(6); shape[rc, 2] = V(15); shape[rc, 3] = V(21); }
}
var shapeMean = new float[4];
for (int t = 0; t < 4; t++) { double sum = 0; for (int k = 0; k < 1024; k++) sum += shape[k, t]; shapeMean[t] = (float)(sum / 1024); }

static TextReader Open(string path) =>
    new StreamReader(new GZipStream(new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read, 1 << 20), CompressionMode.Decompress), bufferSize: 1 << 20);

Genome Load(string label, string prefix)
{
    var g = new Genome { Label = label };
    var range = new Regex(@"(\d+)\.\.(\d+)"); var geneId = new Regex(@"GeneID:(\d+)");
    using (var reader = Open(Path.Combine(folder, prefix + "_cds_from_genomic.fna.gz")))
    {
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] != '>') continue;
            int bar = line.IndexOf('|'), cds = line.IndexOf("_cds_", StringComparison.Ordinal), loc = line.IndexOf("[location=", StringComparison.Ordinal);
            if (bar < 0 || cds < 0 || loc < 0) continue;
            string location = line[loc..line.IndexOf(']', loc)];
            var parts = range.Matches(location).Select(m => (Start: long.Parse(m.Groups[1].Value) - 1, End: long.Parse(m.Groups[2].Value))).OrderBy(p => p.Start).ToList();
            if (parts.Count < 2) continue;
            string id = line[(bar + 1)..cds]; bool complement = location.Contains("complement(");
            if (!g.Cds.TryGetValue(id, out var list)) g.Cds[id] = list = [];
            list.Add((complement, parts));
            if (location.IndexOfAny(['<', '>']) >= 0 || location.Contains("order(") || line.Contains("[partial=")) continue;
            var m2 = geneId.Match(line); string name = m2.Success ? m2.Groups[1].Value : id + ":" + parts[0].Start;
            long length = parts.Sum(p => p.End - p.Start);
            if (!g.Longest.TryGetValue(name, out var current) || length > current.Length) g.Longest[name] = (id, complement, parts, length);
        }
    }
    using (var reader = Open(Path.Combine(folder, prefix + "_genomic.fna.gz")))
        foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
        {
            if (!g.Cds.ContainsKey(id)) { sequence.ReadToEnd(); continue; }
            var bytes = new byte[1 << 24]; int n = 0; var buffer = new char[1 << 16]; int read;
            while ((read = sequence.Read(buffer, 0, buffer.Length)) > 0)
                for (int i = 0; i < read; i++)
                {
                    byte b;
                    switch (buffer[i])
                    {
                        case 'A' or 'a': b = 0; break; case 'C' or 'c': b = 1; break; case 'G' or 'g': b = 2; break; case 'T' or 't': b = 3; break;
                        case '\n' or '\r' or ' ': continue;
                        default: b = 4; break;
                    }
                    if (n == bytes.Length) Array.Resize(ref bytes, bytes.Length * 2);
                    bytes[n++] = b;
                }
            Array.Resize(ref bytes, n);
            g.Sequences[id] = bytes;
        }
    Log($"{label}: {g.Sequences.Count} sequences with spliced CDS, {g.Sequences.Values.Sum(s => (long)s.Length) / 1e6:F1} Mbp, {g.Longest.Count:N0} complete spliced genes");
    return g;
}

static byte[] ReverseComplement(byte[] s) { var r = new byte[s.Length]; for (int i = 0; i < s.Length; i++) r[s.Length - 1 - i] = s[i] == 4 ? (byte)4 : (byte)(3 - s[i]); return r; }
static bool IsGt(byte[] s, int i) => i + 1 < s.Length && s[i] == 2 && s[i + 1] == 3;
static bool IsAg(byte[] s, int i) => i + 1 < s.Length && s[i] == 0 && s[i + 1] == 2;
static int CodonAt(byte[] t, int i) => i < 0 || i + 2 >= t.Length || t[i] > 3 || t[i + 1] > 3 || t[i + 2] > 3 ? -1 : t[i] * 16 + t[i + 1] * 4 + t[i + 2];
static int KmerAt(byte[] t, int i, int k)
{
    if (i < 0 || i + k > t.Length) return -1;
    int index = 0;
    for (int j = 0; j < k; j++) { if (t[i + j] > 3) return -1; index = index * 4 + t[i + j]; }
    return index;
}
static bool IsStopCodon(int c) => c is 48 or 50 or 56; // TAA, TAG, TGA
static bool IsStartCodon(byte[] s, int i) => i + 2 < s.Length && s[i] is 0 or 2 or 3 && s[i + 1] == 3 && s[i + 2] == 2; // ATG, GTG, TTG

// The genome's own coding model, learned with no annotation (gene_finding_check.cs's CodingModelOf, ported to the byte encoding): the
// in-frame hexamers and codons of its long ORFs from codon 30 on, against every hexamer and codon of both strands. One strand per call,
// summed over the tasks in Prepare. The background runs over every offset, so it is rolled rather than re-read per position: at 820 Mbp a
// genome a per-position KmerAt would dominate the pass.
static void CountSelf(byte[] s, PrepareParts part)
{
    int run = 0, hex = 0, codon = 0;
    for (int i = 0; i < s.Length; i++)
    {
        if (s[i] > 3) { run = 0; continue; }
        hex = ((hex << 2) | s[i]) & 0xFFF;
        codon = ((codon << 2) | s[i]) & 0x3F;
        run++;
        if (run >= 6) part.AllHexamer[hex]++;
        if (run >= 3) part.AllCodon[codon]++;
    }
    for (int frame = 0; frame < 3; frame++)
    {
        int open = -1;
        for (int i = frame; i + 3 <= s.Length; i += 3)
        {
            int c = CodonAt(s, i);
            if (c >= 0 && IsStopCodon(c))
            {
                if (open >= 0 && (i - open) / 3 >= selfMinCodons)
                    for (int k = open + 3 * selfSkipCodons; k + 3 <= i; k += 3)
                    {
                        if (KmerAt(s, k, 3) is int c3 and >= 0) part.SelfCodon[c3]++;
                        if (k + 6 <= i && KmerAt(s, k, 6) is int h and >= 0) part.SelfHexamer[h]++;
                    }
                open = -1;
            }
            else if (open < 0 && IsStartCodon(s, i)) open = i;
        }
    }
}

// ln of each k-mer's share among coding k-mers over its share in the background, with add-one counts, as the codon table above and
// gene_finding_check.cs both form it.
static double[] LogOdds(double[] coding, double[] background)
{
    double codingTotal = coding.Sum() + coding.Length, backgroundTotal = background.Sum() + background.Length;
    return coding.Select((c, k) => Math.Log((c + 1) / codingTotal) - Math.Log((background[k] + 1) / backgroundTotal)).ToArray();
}

static double Correlation(double[] a, double[] b)
{
    double meanA = a.Average(), meanB = b.Average(), ab = 0, aa = 0, bb = 0;
    for (int i = 0; i < a.Length; i++) { double x = a[i] - meanA, y = b[i] - meanB; ab += x * y; aa += x * x; bb += y * y; }
    return aa <= 0 || bb <= 0 ? 0 : ab / Math.Sqrt(aa * bb);
}
static int PendLength(int st) => st == 0 ? 0 : st <= 4 ? 1 : 2;
static int Extend(int st, int b) => st == 0 ? 1 + b : st <= 4 ? 5 + (st - 1) * 4 + b : throw new InvalidOperationException();
static int LowerBound(int[] a, int v) { int lo = 0, hi = a.Length; while (lo < hi) { int mid = (lo + hi) >> 1; if (a[mid] < v) lo = mid + 1; else hi = mid; } return lo; }
static double U(ulong k)
{
    k += 0x9E3779B97F4A7C15UL; k = (k ^ (k >> 30)) * 0xBF58476D1CE4E5B9UL; k = (k ^ (k >> 27)) * 0x94D049BB133111EBUL; k ^= k >> 31;
    return (k >> 11) * (1.0 / (1UL << 53));
}

(HashSet<int> Donors, HashSet<int> Acceptors) Truth(Genome g, string id, bool reverse, byte[] s)
{
    var donors = new HashSet<int>(); var acceptors = new HashSet<int>(); int length = s.Length;
    foreach (var (complement, parts) in g.Cds[id])
    {
        if (complement != reverse) continue;
        var exons = parts.Select(p => reverse ? ((int)(length - p.End), (int)(length - p.Start)) : ((int)p.Start, (int)p.End)).OrderBy(e => e.Item1).ToList();
        for (int k = 0; k + 1 < exons.Count; k++)
        {
            int b = exons[k].Item2, a = exons[k + 1].Item1;
            if (IsGt(s, b)) donors.Add(b);
            if (a >= 2 && IsAg(s, a - 2)) acceptors.Add(a);
        }
    }
    return (donors, acceptors);
}

static double[,] Pwm(IEnumerable<int[]> windows, int width, double[] background)
{
    var counts = new double[width, 4]; for (int i = 0; i < width; i++) for (int b = 0; b < 4; b++) counts[i, b] = 1;
    foreach (var w in windows) for (int i = 0; i < width; i++) if (w[i] < 4) counts[i, w[i]]++;
    var pwm = new double[width, 4];
    for (int i = 0; i < width; i++) { double total = Enumerable.Range(0, 4).Sum(b => counts[i, b]); for (int b = 0; b < 4; b++) pwm[i, b] = Math.Log(counts[i, b] / total / background[b]); }
    return pwm;
}
static double Score(double[,] pwm, byte[] s, int from)
{
    int width = pwm.GetLength(0); if (from < 0 || from + width > s.Length) return -20;
    double total = 0; for (int i = 0; i < width; i++) total += s[from + i] == 4 ? -3 : pwm[i, s[from + i]];
    return total;
}

// The degenerate YNYURAY the bootstrap starts from, as a PWM in the same form Pwm gives: Y = C or T, R = A or G, and the adenosine at
// index 5 is the base that attacks the 5' splice site. Bases are A C G T, as Load encodes them.
double[,] SeedBranchPwm(double[] background)
{
    double[][] counts =
    [
        [1, 4, 1, 4],           // Y
        [2.5, 2.5, 2.5, 2.5],   // N
        [1, 4, 1, 4],           // Y
        [1, 1, 1, 7],           // U
        [4, 1, 4, 1],           // R
        [8, 0.67, 0.67, 0.67],  // A, the branch
        [1, 4, 1, 4],           // Y
    ];
    var pwm = new double[branchWidth, 4];
    for (int i = 0; i < branchWidth; i++)
    {
        double total = counts[i].Sum();
        for (int b = 0; b < 4; b++) pwm[i, b] = Math.Log(counts[i][b] / total / background[b]);
    }
    return pwm;
}

// The best branch point for a 3' site cut at `cut`: the highest-scoring heptamer whose adenosine lies 18-40 nt upstream. The adenosine's
// position comes back with the score, since the tract is read from it.
(double Score, int At) BestBranch(byte[] s, int cut, double[,] pwm)
{
    double best = -20; int at = -1;
    for (int p = cut - branchSearchFrom; p <= cut - branchSearchTo; p++)
    {
        if (p < 0 || p + branchWidth > s.Length) continue;
        double score = Score(pwm, s, p);
        if (score > best) { best = score; at = p + branchAdenosine; }
    }
    return (best, at);
}

// The four features of the acceptor alone, written past the shared block. Called only for a site the caller keeps: over a whole genome
// the heptamer scan would otherwise run on every AG position, of which all but a sampled few are thrown away.
void AcceptorExtras(byte[] s, int cut, double[,] branchPwm, double[] x)
{
    var (score, at) = BestBranch(s, cut, branchPwm);
    x[features] = score;
    x[features + 1] = at < 0 ? 0 : cut - at;
    int run = 0, longest = 0;
    for (int i = Math.Max(0, cut - tractFrom); i < cut - tractTo && i < s.Length; i++)
        if (s[i] is 1 or 3) { run++; if (run > longest) longest = run; } else run = 0;
    x[features + 2] = longest;
    int from = Math.Max(0, at < 0 ? cut - tractFrom : at + 1), to = Math.Min(cut - tractTo, s.Length);
    int pyrimidines = 0, counted = 0;
    for (int i = from; i < to; i++, counted++) if (s[i] is 1 or 3) pyrimidines++;
    x[features + 3] = counted == 0 ? 0 : pyrimidines / (double)counted;
}

// Every GT/AG cut in [rangeFrom, rangeTo) of one strand with check (e)'s model 3 features (site score, 18 Z-curve bins, 24 shape bins).
void Sites(byte[] s, int rangeFrom, int rangeTo, double[,] donorPwm, double[,] acceptorPwm, Action<bool, int, double[]> visit)
{
    int length = s.Length, size = Math.Min(chunk, Math.Max(1, rangeTo - rangeFrom)) + 2 * reach + 8;
    var prefix = new double[tracks][]; for (int t = 0; t < tracks; t++) prefix[t] = new double[size];
    var v = new double[tracks]; var x = new double[width];
    for (int start = rangeFrom; start < rangeTo; start += chunk)
    {
        int end = Math.Min(rangeTo, start + chunk), from = Math.Max(0, start - reach - 2), to = Math.Min(length, end + reach + 2), n = to - from;
        for (int i = 0; i < n; i++)
        {
            int p = from + i; byte b = s[p];
            Array.Clear(v);
            if (b < 4) { v[0] = b is 0 or 2 ? 1 : -1; v[1] = b is 0 or 1 ? 1 : -1; v[2] = b is 0 or 3 ? 1 : -1; }
            if (p >= 2 && p + 2 < length)
            {
                int k = 0; bool ok = true;
                for (int j = p - 2; j <= p + 2; j++) { if (s[j] == 4) { ok = false; break; } k = k * 4 + s[j]; }
                if (ok) for (int t = 0; t < 4; t++) v[3 + t] = shape[k, t] - shapeMean[t];
            }
            for (int t = 0; t < tracks; t++) prefix[t][i + 1] = prefix[t][i] + v[t];
        }
        for (int i = Math.Max(start - 2, 0); i < end; i++)
        {
            bool donor = IsGt(s, i); if (!donor && !IsAg(s, i)) continue;
            int cut = donor ? i : i + 2; if (cut < start || cut >= end) continue;
            // The acceptor's own features are filled by the caller, so clear them: x is reused, and a donor must not inherit them.
            if (width > features) Array.Clear(x, features, acceptorExtras);
            x[0] = donor ? Score(donorPwm, s, cut - donorBefore) : Score(acceptorPwm, s, cut - acceptorBefore);
            for (int bin = 0; bin < 6; bin++)
            {
                int lo = Math.Clamp(cut + binFrom[bin], from, to), hi = Math.Clamp(cut + binTo[bin], from, to), w = Math.Max(1, hi - lo);
                for (int t = 0; t < tracks; t++) x[1 + t * 6 + bin] = (prefix[t][hi - from] - prefix[t][lo - from]) / w;
            }
            visit(donor, cut, x);
        }
    }
}

static double[] Fit(List<(double[] X, bool Y)> rows)
{
    int d = rows[0].X.Length + 1;
    var w = new double[d];
    for (int iteration = 0; iteration < 20; iteration++)
    {
        var h = new double[d, d]; var g = new double[d];
        foreach (var (x, y) in rows)
        {
            double z = w[0]; for (int j = 1; j < d; j++) z += w[j] * x[j - 1];
            double p = 1 / (1 + Math.Exp(-z)), weight = Math.Max(p * (1 - p), 1e-9), err = (y ? 1 : 0) - p;
            for (int i = 0; i < d; i++) { double xi = i == 0 ? 1 : x[i - 1]; g[i] += err * xi; double wx = weight * xi; for (int j = i; j < d; j++) h[i, j] += wx * (j == 0 ? 1 : x[j - 1]); }
        }
        for (int i = 0; i < d; i++) for (int j = 0; j < i; j++) h[i, j] = h[j, i];
        for (int i = 0; i < d; i++) { h[i, i] += 1e-3 * rows.Count; g[i] -= 1e-3 * rows.Count * w[i]; }
        var step = Solve(h, g);
        double change = 0; for (int i = 0; i < d; i++) { w[i] += step[i]; change += Math.Abs(step[i]); }
        if (change < 1e-6) break;
    }
    return w;
}
static double[] Solve(double[,] m, double[] v)
{
    int n = v.Length; var a = new double[n, n + 1];
    for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) a[i, j] = m[i, j]; a[i, n] = v[i]; }
    for (int c = 0; c < n; c++)
    {
        int p = Enumerable.Range(c, n - c).MaxBy(r => Math.Abs(a[r, c]));
        for (int j = 0; j <= n; j++) (a[c, j], a[p, j]) = (a[p, j], a[c, j]);
        for (int r = 0; r < n; r++) if (r != c) { double k = a[r, c] / a[c, c]; for (int j = c; j <= n; j++) a[r, j] -= k * a[c, j]; }
    }
    return Enumerable.Range(0, n).Select(i => a[i, n] / a[i, i]).ToArray();
}

// ---- pass 1: genes, PWM windows, coding counts ----------------------------------------------------------------------------------------------
Trained Prepare(Genome g)
{
    var background = new double[4]; long total = 0;
    foreach (var s in g.Sequences.Values) foreach (var b in s) if (b < 4) { background[b]++; total++; }
    for (int b = 0; b < 4; b++) background[b] /= total;
    var seedBranch = SeedBranchPwm(background);
    var ids = g.Sequences.Keys.OrderBy(id => id, StringComparer.Ordinal).ToList();
    var tasks = ids.SelectMany((id, index) => new[] { (Id: id, Index: index, Reverse: false), (Id: id, Index: index, Reverse: true) }).ToArray();
    var parts = new PrepareParts[tasks.Length];
    var byStrand = g.Longest.GroupBy(kv => (kv.Value.SeqId, kv.Value.Complement)).ToDictionary(x => x.Key, x => x.ToList());
    Parallel.For(0, tasks.Length, ti =>
    {
        var (id, _, reverse) = tasks[ti];
        var forward = g.Sequences[id]; var s = reverse ? ReverseComplement(forward) : forward; int length = s.Length;
        var part = new PrepareParts(); parts[ti] = part;
        var (donors, acceptors) = Truth(g, id, reverse, s);
        foreach (int b in donors) if (b - donorBefore >= 0 && b + donorAfter <= length) part.DonorWindows.Add(Enumerable.Range(b - donorBefore, donorBefore + donorAfter).Select(i => (int)s[i]).ToArray());
        foreach (int a in acceptors) if (a - acceptorBefore >= 0 && a + acceptorAfter <= length) part.AcceptorWindows.Add(Enumerable.Range(a - acceptorBefore, acceptorBefore + acceptorAfter).Select(i => (int)s[i]).ToArray());
        for (int i = 0; i + 1 < length; i++) { if (IsGt(s, i)) part.GtCount++; else if (IsAg(s, i)) part.AgCount++; }
        CountSelf(s, part);   // before the return below: the bootstrap reads every strand, annotated genes or not
        if (!byStrand.TryGetValue((id, reverse), out var genes)) return;
        foreach (var (name, (_, _, gp, _)) in genes)
        {
            part.Tried++;
            var exons = gp.Select(p => reverse ? ((int)(length - p.End), (int)(length - p.Start)) : ((int)p.Start, (int)p.End)).OrderBy(e => e.Item1).ToArray();
            bool canonical = true;
            for (int k = 0; k + 1 < exons.Length; k++)
                if (exons[k + 1].Item1 - exons[k].Item2 < 4 || !IsGt(s, exons[k].Item2) || !IsAg(s, exons[k + 1].Item1 - 2)) canonical = false;
            if (!canonical) { part.NonCanonical++; continue; }
            var cds = new List<byte>(); var ends = new List<int>();
            foreach (var (a, b) in exons) { for (int i = a; i < b; i++) cds.Add(s[i]); ends.Add(cds.Count); }
            var c = cds.ToArray();
            bool ok = c.Length % 3 == 0 && c.Length >= 6 && CodonAt(c, 0) == 0 * 16 + 3 * 4 + 2 && IsStopCodon(CodonAt(c, c.Length - 3)) && c.All(b => b < 4);
            for (int i = 0; ok && i + 3 < c.Length; i += 3) if (IsStopCodon(CodonAt(c, i))) ok = false;
            if (!ok) { part.BadFrame++; continue; }
            int sliceStart = Math.Max(0, exons[0].Item1 - pad), sliceEnd = Math.Min(length, exons[^1].Item2 + pad + 3);
            var pend = new int[exons.Length - 1];
            for (int k = 0; k + 1 < exons.Length; k++)
            {
                int lk = ends[k], r = lk % 3, st = 0;
                for (int i = lk - r; i < lk; i++) st = Extend(st, c[i]);
                pend[k] = st;
            }
            part.Genes.Add(new Gene
            {
                Name = name, Slice = s[sliceStart..sliceEnd], G0 = exons[0].Item1 - sliceStart, G1 = exons[^1].Item2 - sliceStart,
                Exons = exons.Select(e => (e.Item1 - sliceStart, e.Item2 - sliceStart)).ToArray(), PendAfter = pend,
            });
            for (int i = 0; i + 3 < c.Length; i += 3) { part.Codon[CodonAt(c, i)]++; for (int j = 0; j < 3; j++) part.Position[j * 4 + c[i + j]]++; }
            // In-frame hexamers of the same coding part, so neither table sees the stop codon.
            for (int i = 0; i + 6 <= c.Length - 3; i += 3) if (KmerAt(c, i, 6) is int h and >= 0) part.Hexamer[h]++;
            foreach (var (a, b) in exons) part.ExonLengths.Add(b - a);
            for (int k = 0; k + 1 < exons.Length; k++)
            {
                int from = exons[k].Item2, to = exons[k + 1].Item1; part.IntronLengths.Add(to - from);
                // The branch point is not annotated: the best seed match inside this intron's window stands in for it, and the PWM is
                // rebuilt from those, so one round of the usual bootstrap.
                if (branch && to - from >= branchSearchFrom)
                {
                    var (_, at) = BestBranch(s, to, seedBranch);
                    if (at - branchAdenosine >= from && at + branchWidth - branchAdenosine <= length)
                    {
                        part.BranchWindows.Add(Enumerable.Range(at - branchAdenosine, branchWidth).Select(i => (int)s[i]).ToArray());
                        part.BranchDistances.Add(to - at);
                    }
                }
                for (int i = from; i + 3 <= to; i++) { int t3 = CodonAt(s, i); if (t3 >= 0) part.Intron3[t3]++; }
                for (int i = from; i + 6 <= to; i++) if (KmerAt(s, i, 6) is int h and >= 0) part.IntronHexamer[h]++;
                for (int i = from; i < to; i++) if (s[i] < 4) part.Intron1[s[i]]++;
            }
        }
    });
    var tr = new Trained { Label = g.Label, Background = background };
    tr.Genes = parts.SelectMany(p => p.Genes).OrderBy(x => x.Name, StringComparer.Ordinal).ToList();
    tr.DonorPwm = Pwm(parts.SelectMany(p => p.DonorWindows), donorBefore + donorAfter, background);
    tr.AcceptorPwm = Pwm(parts.SelectMany(p => p.AcceptorWindows), acceptorBefore + acceptorAfter, background);
    tr.GtCount = parts.Sum(p => p.GtCount); tr.AgCount = parts.Sum(p => p.AgCount);
    if (branch)
    {
        var windows = parts.SelectMany(p => p.BranchWindows).ToList();
        var distances = parts.SelectMany(p => p.BranchDistances).Order().ToArray();
        tr.BranchPwm = Pwm(windows, branchWidth, background);
        var letters = Enumerable.Range(0, branchWidth)
            .Select(i => "ACGT"[Enumerable.Range(0, 4).MaxBy(b => tr.BranchPwm[i, b])]).ToArray();
        int strongest = Enumerable.Range(0, branchWidth).MaxBy(i => Enumerable.Range(0, 4).Max(b => tr.BranchPwm[i, b]));
        int median = distances.Length == 0 ? 0 : distances[distances.Length / 2];
        Log($"{g.Label}: branch point bootstrapped from {windows.Count:N0} introns: consensus {string.Join("", letters)}, " +
            $"strongest position {strongest} (rule: {branchAdenosine}), distance to the 3' site q1/median/q3 " +
            $"{(distances.Length == 0 ? 0 : distances[distances.Length / 4])}/{median}/" +
            $"{(distances.Length == 0 ? 0 : distances[3 * distances.Length / 4])} nt");
        if (strongest != branchAdenosine || median < 18 || median > 40)
            Log($"   SANITY FAILS for {g.Label}: the bootstrap did not land on a branch point, so this arm is untestable, not failed");
    }
    var codon = new double[64]; var position = new double[12]; var intron3 = new double[64]; var intron1 = new double[4];
    foreach (var p in parts) { for (int i = 0; i < 64; i++) { codon[i] += p.Codon[i]; intron3[i] += p.Intron3[i]; } for (int i = 0; i < 12; i++) position[i] += p.Position[i]; for (int i = 0; i < 4; i++) intron1[i] += p.Intron1[i]; }
    double codonTotal = codon.Sum() + 64, intron3Total = intron3.Sum() + 64, intron1Total = intron1.Sum() + 4;
    tr.CodonTable = new double[64]; tr.ZCurveTable = new double[64];
    for (int c = 0; c < 64; c++)
    {
        int[] b = [c / 16, c / 4 % 4, c % 4];
        tr.CodonTable[c] = Math.Log((codon[c] + 1) / codonTotal) - Math.Log((intron3[c] + 1) / intron3Total);
        for (int j = 0; j < 3; j++)
        {
            double positionTotal = position[j * 4] + position[j * 4 + 1] + position[j * 4 + 2] + position[j * 4 + 3] + 4;
            tr.ZCurveTable[c] += Math.Log((position[j * 4 + b[j]] + 1) / positionTotal) - Math.Log((intron1[b[j]] + 1) / intron1Total);
        }
    }
    var hexamer = new double[4096]; var intronHexamer = new double[4096]; var allHexamer = new double[4096]; var selfHexamer = new double[4096];
    var allCodon = new double[64]; var selfCodon = new double[64];
    foreach (var p in parts)
    {
        for (int i = 0; i < 4096; i++) { hexamer[i] += p.Hexamer[i]; intronHexamer[i] += p.IntronHexamer[i]; allHexamer[i] += p.AllHexamer[i]; selfHexamer[i] += p.SelfHexamer[i]; }
        for (int i = 0; i < 64; i++) { allCodon[i] += p.AllCodon[i]; selfCodon[i] += p.SelfCodon[i]; }
    }
    tr.HexamerTable = LogOdds(hexamer, intronHexamer);
    tr.SelfHexamerTable = LogOdds(selfHexamer, allHexamer);
    tr.SelfCodonTable = LogOdds(selfCodon, allCodon);
    var introns = parts.SelectMany(p => p.IntronLengths).Order().ToArray(); var exonLengths = parts.SelectMany(p => p.ExonLengths).Order().ToArray();
    tr.MinIntron = Math.Max(4, introns[(int)(0.01 * introns.Length)]);
    int Q(int[] a, double q) => a[(int)(q * (a.Length - 1))];
    Log($"{g.Label}: genes tried {parts.Sum(p => p.Tried):N0}, kept {tr.Genes.Count:N0} (non-canonical intron {parts.Sum(p => p.NonCanonical):N0}, " +
        $"frame/ATG/stop {parts.Sum(p => p.BadFrame):N0}); exons q1/median/q3 {Q(exonLengths, .25)}/{Q(exonLengths, .5)}/{Q(exonLengths, .75)} bp, " +
        $"introns q1/median/q3 {Q(introns, .25)}/{Q(introns, .5)}/{Q(introns, .75)} bp, 1st percentile {tr.MinIntron} bp, {introns.Count(i => i < 500) / (double)introns.Length:P0} under 500 bp");
    double codonR = Correlation(tr.CodonTable, tr.SelfCodonTable), hexamerR = Correlation(tr.HexamerTable, tr.SelfHexamerTable);
    Log($"{g.Label}: bootstrapped from {selfCodon.Sum() / 1e6:F2} M coding codons of its own long ORFs (>= {selfMinCodons} codons, no annotation); " +
        $"against the annotated tables r = {codonR:F3} (codon, rule >= {selfCorrelation:F2}), {hexamerR:F3} (hexamer)");
    if (codonR < selfCorrelation) Log($"   SANITY FAILS for {g.Label}: the bootstrap found no coding statistics, so the self arms are untestable, not failed");
    tr.Tasks = tasks.Select(t => (t.Id, t.Index, t.Reverse)).ToArray();
    return tr;
}

// ---- pass 2: model 3 over the whole genome (negatives: a uniform sample by hash, so the strands run in parallel) ----------------------------
void Train(Genome g, Trained tr)
{
    double[] keep = [Math.Min(1, 2.0 * negativeSample / tr.GtCount), Math.Min(1, 2.0 * negativeSample / tr.AgCount)];
    var results = new (List<double[]>[] Positives, List<(double U, double[] X)>[] Negatives, long[] Seen)[tr.Tasks.Length];
    Parallel.For(0, tr.Tasks.Length, ti =>
    {
        var (id, index, reverse) = tr.Tasks[ti];
        var forward = g.Sequences[id]; var s = reverse ? ReverseComplement(forward) : forward;
        var (donors, acceptors) = Truth(g, id, reverse, s);
        var positives = new[] { new List<double[]>(), new List<double[]>() }; var negatives = new[] { new List<(double, double[])>(), new List<(double, double[])>() }; var seen = new long[2];
        Sites(s, 0, s.Length, tr.DonorPwm, tr.AcceptorPwm, (donor, cut, x) =>
        {
            int t = donor ? 0 : 1;
            bool real = (donor ? donors : acceptors).Contains(cut);
            double u = 0;
            if (!real)
            {
                seen[t]++;
                u = U(((ulong)index << 40) ^ ((reverse ? 1UL : 0) << 39) ^ ((ulong)t << 38) ^ (ulong)cut);
                if (u >= keep[t]) return;
            }
            // Only now, once the site is being kept: the heptamer scan is far too slow to run on every AG of a genome.
            if (branch && !donor) AcceptorExtras(s, cut, tr.BranchPwm, x);
            if (real) positives[t].Add((double[])x.Clone()); else negatives[t].Add((u, (double[])x.Clone()));
        });
        results[ti] = (positives, negatives, seen);
    });
    for (int t = 0; t < 2; t++)
    {
        var positives = results.SelectMany(r => r.Positives[t]).ToList();
        var negatives = results.SelectMany(r => r.Negatives[t]).OrderBy(n => n.U).Take(negativeSample).Select(n => n.X).ToList();
        long seen = results.Sum(r => r.Seen[t]);
        var rows = positives.Select(x => (x, true)).Concat(negatives.Select(x => (x, false))).ToList();
        var mean = Enumerable.Range(0, width).Select(j => rows.Average(r => r.x[j])).ToArray();
        var sd = Enumerable.Range(0, width).Select(j => { double v = Math.Sqrt(rows.Average(r => (r.x[j] - mean[j]) * (r.x[j] - mean[j]))); return v < 1e-12 ? 1 : v; }).ToArray();
        var standardized = rows.Select(r => (r.x.Select((v, j) => (v - mean[j]) / sd[j]).ToArray(), r.Item2)).ToList();
        var model = new Model(mean, sd, Fit(standardized), Math.Log(negatives.Count / (double)seen));
        if (t == 0) tr.Donor = model; else tr.Acceptor = model;
        Log($"   model 3 {(t == 0 ? "donor" : "acceptor")} trained on {g.Label}: real {positives.Count:N0}, false {seen:N0} (sample {negatives.Count:N0})");
    }
}

static double Logit(Model m, double[] x) { double z = m.W[0]; for (int j = 0; j < x.Length; j++) z += m.W[j + 1] * (x[j] - m.Mean[j]) / m.Sd[j]; return z + m.LogRate; }

// ---- pass 3: site log-odds inside each gene span, under one genome's model -----------------------------------------------------------------
GeneSites[] ScoreGenes(List<Gene> genes, Trained model)
{
    var result = new GeneSites[genes.Count];
    Parallel.For(0, genes.Count, gi =>
    {
        var gene = genes[gi];
        var dp = new List<int>(); var ds = new List<double>(); var ap = new List<int>(); var @as = new List<double>();
        Sites(gene.Slice, gene.G0 + 1, gene.G1, model.DonorPwm, model.AcceptorPwm, (donor, cut, x) =>
        {
            if (donor) { dp.Add(cut); ds.Add(Logit(model.Donor, x)); return; }
            if (branch) AcceptorExtras(gene.Slice, cut, model.BranchPwm, x);
            ap.Add(cut); @as.Add(Logit(model.Acceptor, x));
        });
        result[gi] = new GeneSites(dp.ToArray(), ds.ToArray(), ap.ToArray(), @as.ToArray());
    });
    return result;
}

// ---- the joining: best chain of pieces from the gene's start to its end ------------------------------------------------------------------
ParseResult Parse(Gene gene, int[] dPos, double[] dSc, int[] aPos, double[] aSc, Coding coding, int minIntron)
{
    double[] codon = coding.Interior, hexamer = coding.Hexamer, junction = coding.Junction;
    var t = gene.Slice; int g0 = gene.G0, g1 = gene.G1, m = g1 - g0 + 3;
    var nextStop = new int[m + 3];
    for (int k = m + 2; k >= 0; k--) { int i = g0 + k; int c = CodonAt(t, i); nextStop[k] = c >= 0 && IsStopCodon(c) ? i : k + 3 <= m + 2 ? nextStop[k + 3] : none; }
    var cum = new double[m + 3];
    for (int k = 0; k < m; k++) { int c = CodonAt(t, g0 + k); cum[k + 3] = cum[k] + (c >= 0 && !IsStopCodon(c) ? codon[c] : 0); }
    // The same three interleaved stride-3 prefix sums for a hexamer table, left empty (and so costing nothing) for the codon arms.
    var cumH = hexamer.Length > 0 ? new double[m + 3] : [];
    if (cumH.Length > 0)
        for (int k = 0; k < m; k++) { int h = KmerAt(t, g0 + k, 6); cumH[k + 3] = cumH[k] + (h >= 0 ? hexamer[h] : 0); }
    // A hexamer spans two codons, so a stretch of n in-frame codons holds n - 1 of them wholly inside the exon: the last codon step is
    // left out, and the codon that spans the join keeps its codon-table score (split, below) as before.
    double Hex(int from, int end) => cumH.Length == 0 || end - from < 6 ? 0 : cumH[end - 3 - g0] - cumH[from - g0];
    int na = aPos.Length;
    var v = new double[na, 21]; var bestEnd = new int[na, 21];
    var sm = new double[na + 1, 21]; var smAt = new int[na + 1, 21];
    for (int st = 0; st < 21; st++) { sm[na, st] = double.NegativeInfinity; smAt[na, st] = -1; }
    (double, int) From(int e, int st) { int k = LowerBound(aPos, e + minIntron); return (sm[k, st], smAt[k, st]); }
    int PendAfter(int st, int b, int e)
    {
        int p = PendLength(st), need = (3 - p) % 3;
        if (e - b < need) { for (int i = b; i < e; i++) { if (t[i] > 3) return -1; st = Extend(st, t[i]); } return st; }
        int r = (e - b - need) % 3, ns = 0;
        for (int i = e - r; i < e; i++) { if (t[i] > 3) return -1; ns = Extend(ns, t[i]); }
        return ns;
    }
    (double, int) Best(int b, int st)
    {
        double best = double.NegativeInfinity; int bestE = -1;
        int p = PendLength(st), need = (3 - p) % 3;
        if (need > 0)
            for (int j = LowerBound(dPos, b + 1); j < dPos.Length && dPos[j] < b + need; j++)
            {
                int ns = PendAfter(st, b, dPos[j]); if (ns < 0) continue;
                double value = dSc[j] + From(dPos[j], ns).Item1;
                if (value > best) { best = value; bestE = dPos[j]; }
            }
        if (b + need > g1) return (best, bestE);
        double split = 0;
        if (p > 0)
        {
            int c = 0;
            if (st <= 4) c = st - 1; else c = (st - 5) / 4 * 4 + (st - 5) % 4;
            bool unknown = false;
            for (int i = b; i < b + need; i++) { if (t[i] > 3) unknown = true; else c = c * 4 + t[i]; }
            if (!unknown && IsStopCodon(c)) { if (b + need == g1 && 0 > best) { best = 0; bestE = g1; } return (best, bestE); }
            split = unknown ? 0 : junction[c];
        }
        int f = b + need, stop = nextStop[f - g0];
        if (f + 3 <= g1 && (g1 - f) % 3 == 0 && stop == g1 - 3)
        {
            double value = split + cum[g1 - 3 - g0] - cum[f - g0] + Hex(f, g1 - 3);
            if (value > best) { best = value; bestE = g1; }
        }
        int limit = stop == none ? g1 - 1 : Math.Min(g1 - 1, stop + 2);
        for (int j = LowerBound(dPos, Math.Max(f, b + 1)); j < dPos.Length && dPos[j] <= limit; j++)
        {
            int e = dPos[j], k3 = (e - f) / 3, ns = PendAfter(st, b, e); if (ns < 0) continue;
            double after = From(e, ns).Item1; if (double.IsNegativeInfinity(after)) continue;
            double value = split + cum[f + 3 * k3 - g0] - cum[f - g0] + Hex(f, f + 3 * k3) + dSc[j] + after;
            if (value > best) { best = value; bestE = e; }
        }
        return (best, bestE);
    }
    for (int k = na - 1; k >= 0; k--)
        for (int st = 0; st < 21; st++)
        {
            (v[k, st], bestEnd[k, st]) = Best(aPos[k], st);
            double value = aSc[k] + v[k, st];
            if (value > sm[k + 1, st]) { sm[k, st] = value; smAt[k, st] = k; } else { sm[k, st] = sm[k + 1, st]; smAt[k, st] = smAt[k + 1, st]; }
        }
    var (startValue, startEnd) = Best(g0, 0);
    var predicted = new List<(int, int)>();
    if (!double.IsNegativeInfinity(startValue))
    {
        int b = g0, st = 0, e = startEnd;
        while (true)
        {
            predicted.Add((b, e)); if (e == g1) break;
            int ns = PendAfter(st, b, e); var (_, k) = From(e, ns);
            b = aPos[k]; st = ns; e = bestEnd[k, st];
        }
    }
    // Given the true chain up to each true donor, is the true acceptor the best next piece?
    int acceptorFirst = 0;
    for (int i = 0; i + 1 < gene.Exons.Length; i++)
    {
        int d = gene.Exons[i].End, a = gene.Exons[i + 1].Start, st = gene.PendAfter[i], at = Array.BinarySearch(aPos, a);
        if (at < 0) continue;
        double truth = aSc[at] + v[at, st]; if (double.IsNegativeInfinity(truth)) continue;
        bool first = true;
        for (int k = LowerBound(aPos, d + minIntron); k < na && first; k++) if (k != at && aSc[k] + v[k, st] >= truth) first = false;
        if (first && a >= d + minIntron) acceptorFirst++;
    }
    return new ParseResult(predicted, acceptorFirst);
}

// ---- running one gene set under one model ---------------------------------------------------------------------------------------------------
List<Row> Evaluate(string pair, string set, Trained test, Trained model, Dictionary<string, double>? tuned = null)
{
    var genes = test.Genes;
    var sites = ScoreGenes(genes, model);
    double Threshold(Func<Gene, GeneSites, IEnumerable<double>> pick)
    {
        var scores = genes.Zip(sites).SelectMany(x => pick(x.First, x.Second)).Order().ToArray();
        return scores[(int)((1 - recall) * scores.Length)];
    }
    double thresholdD = Threshold((g, s) => g.Exons[..^1].Select(e => s.DScore[Array.BinarySearch(s.DPos, e.End)]));
    double thresholdA = Threshold((g, s) => g.Exons[1..].Select(e => s.AScore[Array.BinarySearch(s.APos, e.Start)]));
    if (ReferenceEquals(test, model)) (model.DonorCut, model.AcceptorCut) = (thresholdD, thresholdA);
    else if (unannotated)
    {
        (thresholdD, thresholdA) = (model.DonorCut, model.AcceptorCut);
        int real = genes.Sum(g => g.Exons.Length - 1);
        int donorsKept = genes.Zip(sites).Sum(x => x.First.Exons[..^1].Count(e => x.Second.DScore[Array.BinarySearch(x.Second.DPos, e.End)] >= thresholdD));
        int acceptorsKept = genes.Zip(sites).Sum(x => x.First.Exons[1..].Count(e => x.Second.AScore[Array.BinarySearch(x.Second.APos, e.Start)] >= thresholdA));
        Log($"   {test.Label}: the training genome's cut-offs keep {donorsKept / (double)real:P1} of its real donors and {acceptorsKept / (double)real:P1} of its acceptors");
    }
    var self = unannotated ? test : model;
    // An arm scores exon interiors by its own table and the codon spanning a join by a codon table from the same source, so the hexamer
    // arms differ from the codon arms in the interior alone.
    static Coding Scaled(double[] interior, double[] hexamer, double[] junction, double w) =>
        new(interior.Select(c => c * w).ToArray(), hexamer.Select(c => c * w).ToArray(), junction.Select(c => c * w).ToArray());
    var configs = new List<(string Table, double W, Coding Coding)> { ("frame", 0, new Coding(new double[64], [], new double[64])) };
    foreach (double w in weights)
    {
        configs.Add(("zcurve", w, Scaled(model.ZCurveTable, [], model.ZCurveTable, w)));
        configs.Add(("codon", w, Scaled(model.CodonTable, [], model.CodonTable, w)));
        configs.Add(("codon-self", w, Scaled(model.SelfCodonTable, [], model.SelfCodonTable, w)));
        configs.Add(("hexamer", w, Scaled(new double[64], model.HexamerTable, model.CodonTable, w)));
        configs.Add(("hexamer-self", w, Scaled(new double[64], self.SelfHexamerTable, self.SelfCodonTable, w)));
        if (unannotated) configs.Add(("hexamer-self-relative", w, Scaled(new double[64], model.SelfHexamerTable, model.SelfCodonTable, w)));
    }
    if (unannotated)
        configs.RemoveAll(c => c.Table is "zcurve" or "codon-self" or "hexamer"
            || (tuned is null ? c.Table == "hexamer-self-relative" : c.Table != "frame" && c.W != tuned[c.Table]));
    var rows = new List<Row>();
    long spanBp = genes.Sum(g => (long)(g.G1 - g.G0)), allD = sites.Sum(s => (long)s.DPos.Length), allA = sites.Sum(s => (long)s.APos.Length);
    long keptD = sites.Sum(s => (long)s.DScore.Count(x => x >= thresholdD)), keptA = sites.Sum(s => (long)s.AScore.Count(x => x >= thresholdA));
    foreach (bool oracle in unannotated && tuned is null ? new[] { false } : [false, true])
    {
        var candidates = new (int[] D, double[] DS, int[] A, double[] AS, bool AllKept)[genes.Count];
        for (int gi = 0; gi < genes.Count; gi++)
        {
            var g = genes[gi]; var s = sites[gi];
            var trueD = g.Exons[..^1].Select(e => e.End).ToHashSet(); var trueA = g.Exons[1..].Select(e => e.Start).ToHashSet();
            var di = Enumerable.Range(0, s.DPos.Length).Where(i => s.DScore[i] >= thresholdD || (oracle && trueD.Contains(s.DPos[i]))).ToArray();
            var ai = Enumerable.Range(0, s.APos.Length).Where(i => s.AScore[i] >= thresholdA || (oracle && trueA.Contains(s.APos[i]))).ToArray();
            bool allKept = trueD.All(d => s.DScore[Array.BinarySearch(s.DPos, d)] >= thresholdD) && trueA.All(a => s.AScore[Array.BinarySearch(s.APos, a)] >= thresholdA);
            candidates[gi] = (di.Select(i => s.DPos[i]).ToArray(), di.Select(i => s.DScore[i]).ToArray(), ai.Select(i => s.APos[i]).ToArray(), ai.Select(i => s.AScore[i]).ToArray(), allKept);
        }
        foreach (var (table, w, coding) in configs)
        {
            var outcomes = new (bool Parsed, bool Exact, int Introns, int Predicted, int Hit, int AcceptorFirst)[genes.Count];
            Parallel.For(0, genes.Count, gi =>
            {
                var g = genes[gi]; var c = candidates[gi];
                var r = Parse(g, c.D, c.DS, c.A, c.AS, coding, model.MinIntron);
                var trueIntrons = Enumerable.Range(0, g.Exons.Length - 1).Select(i => (g.Exons[i].End, g.Exons[i + 1].Start)).ToHashSet();
                var predictedIntrons = Enumerable.Range(0, Math.Max(0, r.Exons.Count - 1)).Select(i => (r.Exons[i].Item2, r.Exons[i + 1].Item1)).ToList();
                bool exact = r.Exons.Count == g.Exons.Length && r.Exons.Zip(g.Exons).All(x => x.First.Item1 == x.Second.Start && x.First.Item2 == x.Second.End);
                outcomes[gi] = (r.Exons.Count > 0, exact, trueIntrons.Count, predictedIntrons.Count, predictedIntrons.Count(trueIntrons.Contains), r.AcceptorFirst);
            });
            int introns = outcomes.Sum(o => o.Introns), predicted = outcomes.Sum(o => o.Predicted), hit = outcomes.Sum(o => o.Hit);
            double ExactIn(int lo, int hi) { var x = outcomes.Where(o => o.Introns >= lo && o.Introns <= hi).ToList(); return x.Count == 0 ? double.NaN : x.Count(o => o.Exact) / (double)x.Count; }
            rows.Add(new Row(pair, test.Label, model.Label, set, oracle ? "oracle" : "kept", table, w, genes.Count, candidates.Count(c => c.AllKept), outcomes.Count(o => o.Parsed),
                outcomes.Count(o => o.Exact), outcomes.Count(o => o.Exact) / (double)genes.Count, introns, hit / (double)introns, predicted == 0 ? 0 : hit / (double)predicted,
                outcomes.Sum(o => o.AcceptorFirst) / (double)introns, ExactIn(1, 1), ExactIn(2, 4), ExactIn(5, 9), ExactIn(10, int.MaxValue),
                keptD / (double)allD, keptA / (double)allA, (keptD + keptA) / (spanBp / 1000.0)));
        }
        Log($"   {set} {test.Label} under {model.Label} model, {(oracle ? "oracle" : "kept")}: done");
    }
    return rows;
}

var allRows = new List<Row>();
var header = "pair,test,trained_on,set,mode,table,w,chosen,genes,genes_all_sites_kept,genes_parsed,exact_genes,exact_share,introns,intron_sn,intron_sp," +
             "acceptor_first_share,exact_1_intron,exact_2_4,exact_5_9,exact_10_plus,donor_kept_share,acceptor_kept_share,candidates_per_kbp,branch";
void Write()
{
    Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(output))!);
    File.WriteAllLines(output, new[] { header }.Concat(allRows.Select(r => r.Csv())));
}
foreach (var (pair, (labelA, prefixA), (labelB, prefixB)) in pairs)
{
    if (only is not null && !pair.Equals(only, StringComparison.OrdinalIgnoreCase)) continue;
    Trained Learn(string label, string prefix)
    {
        var genome = Load(label, prefix);
        var tr = Prepare(genome);
        Train(genome, tr);
        genome.Sequences.Clear();
        return tr;
    }
    // Each genome is learned on its own, so the two can run together.
    var trained = await Task.WhenAll(Task.Run(() => Learn(labelA, prefixA)), Task.Run(() => Learn(labelB, prefixB)));
    GC.Collect();
    foreach (var (train, test) in new[] { (trained[0], trained[1]), (trained[1], trained[0]) })
    {
        var tune = Evaluate(pair, "tune", train, train);
        var tuned = new Dictionary<string, double>();
        foreach (var table in unannotated ? new[] { "codon", "hexamer-self" } : ["zcurve", "codon", "codon-self", "hexamer", "hexamer-self"])
            tuned[table] = tune.Where(r => r.Mode == "kept" && r.Table == table).OrderByDescending(r => r.ExactShare).ThenByDescending(r => r.IntronSn).First().W;
        if (unannotated) tuned["hexamer-self-relative"] = tuned["hexamer-self"];
        var result = Evaluate(pair, "test", test, train, tuned);
        foreach (var r in result.Where(r => tuned.TryGetValue(r.Table, out double w) && r.W == w)) r.Chosen = true;
        foreach (var r in result.Where(r => r.Table == "frame")) r.Chosen = true;
        foreach (var r in tune.Concat(result)) r.Branch = branch;
        allRows.AddRange(tune); allRows.AddRange(result);
        Write();
        foreach (var r in result.Where(r => r.Chosen))
            Log($"== {r.Test} (trained on {r.TrainedOn}) {r.Mode,-6} {r.Table,-6} w={r.W}: exact {r.ExactShare:P1} of {r.Genes:N0} (all sites kept {r.GenesAllSitesKept / (double)r.Genes:P0}); " +
                $"introns Sn {r.IntronSn:P1} Sp {r.IntronSp:P1}; true acceptor first {r.AcceptorFirstShare:P1}; exact by introns 1 {r.Exact1:P0}, 2-4 {r.Exact2:P0}, 5-9 {r.Exact5:P0}, 10+ {r.Exact10:P0}; {r.CandidatesPerKbp:F1} cut points/kbp");
    }
}
Write();
// The 2026-11-12 chosen test rows (commit f5cb655, results/SpliceJoin_Check.csv). The untouched arms must reproduce them, or the DP
// changed and the run is void.
(string Pair, string Test, string Table, double Exact, double Sn)[] reference =
[
    ("Podospora", "Podospora pseudocomata", "frame", 0.2730, 0.1694), ("Podospora", "Podospora pseudocomata", "zcurve", 0.4358, 0.4734),
    ("Podospora", "Podospora pseudocomata", "codon", 0.5141, 0.5688), ("Podospora", "Podospora bellae-mahoneyi", "frame", 0.2720, 0.1671),
    ("Podospora", "Podospora bellae-mahoneyi", "zcurve", 0.4270, 0.4653), ("Podospora", "Podospora bellae-mahoneyi", "codon", 0.5132, 0.5619),
    ("Nelumbo", "Nelumbo lutea", "frame", 0.1650, 0.0602), ("Nelumbo", "Nelumbo lutea", "zcurve", 0.2706, 0.3254),
    ("Nelumbo", "Nelumbo lutea", "codon", 0.3343, 0.4833), ("Nelumbo", "Nelumbo nucifera", "frame", 0.1667, 0.0597),
    ("Nelumbo", "Nelumbo nucifera", "zcurve", 0.2648, 0.3231), ("Nelumbo", "Nelumbo nucifera", "codon", 0.3306, 0.4812),
];
Log(branch || unannotated
    ? "Against 2026-11-12 (chosen test rows, kept sites). The setup changed, so these are expected to move: this is the measurement."
    : "Regression against 2026-11-12 (chosen test rows, kept sites):");
int drift = 0;
foreach (var (pair, test, table, exact, sn) in reference)
{
    var row = allRows.FirstOrDefault(r => r.Pair == pair && r.Test == test && r.Set == "test" && r.Mode == "kept" && r.Table == table && r.Chosen);
    if (row is null) continue;
    bool same = Math.Abs(row.ExactShare - exact) < 5e-4 && Math.Abs(row.IntronSn - sn) < 5e-4;
    if (!same) drift++;
    Log($"   {test,-26} {table,-6} exact {row.ExactShare:P2} (was {exact:P2}), intron Sn {row.IntronSn:P2} (was {sn:P2}): " +
        $"{(same ? "same" : branch || unannotated ? $"moved {row.IntronSn - sn:+0.0%;-0.0%} Sn" : "DRIFTED")}");
}
if (drift > 0 && !branch && !unannotated) Log($"   {drift} arm(s) DRIFTED: the dynamic programme changed, so this run is void.");

// Rule 1 of the --branch card: at the same 95% recall, does the sharper acceptor model let fewer false AG positions through?
if (branch)
{
    // The control run's own acceptor_kept_share (2026-12-23, this script with --branch off).
    (string Pair, string Test, double Was)[] controlKept =
    [
        ("Podospora", "Podospora pseudocomata", 0.3796), ("Podospora", "Podospora bellae-mahoneyi", 0.3778),
        ("Nelumbo", "Nelumbo lutea", 0.0873), ("Nelumbo", "Nelumbo nucifera", 0.0891),
    ];
    Log($"Rule 1, the filter at {recall:P0} recall: the share of all AG positions kept must fall by {filterGain:P0} of itself.");
    foreach (var (pair, test, was) in controlKept)
    {
        var row = allRows.FirstOrDefault(r => r.Pair == pair && r.Test == test && r.Set == "test" && r.Mode == "kept" && r.Chosen);
        if (row is null) continue;
        bool pass = row.AcceptorKept <= was * (1 - filterGain);
        Log($"   {test,-26} acceptors kept {row.AcceptorKept:P2} (was {was:P2}, bar {was * (1 - filterGain):P2}): {(pass ? "pass" : "fail")}");
    }
}

void Verdict(string pair)
{
    var self = allRows.Where(r => r.Pair == pair && r.Set == "test" && r.Mode == "kept" && r.Table == "hexamer-self" && r.Chosen).ToList();
    var codonArm = allRows.Where(r => r.Pair == pair && r.Set == "test" && r.Mode == "kept" && r.Table == "codon" && r.Chosen).ToList();
    if (self.Count != 2 || codonArm.Count != 2) return;
    foreach (var r in allRows.Where(r => r.Pair == pair && r.Set == "test" && r.Mode == "kept" && r.Chosen).OrderBy(r => r.Test).ThenBy(r => r.Table))
        Log($"   {r.Test,-26} {r.Table,-13} w={r.W,-5} exact {r.ExactShare:P1}  intron Sn {r.IntronSn:P1}  Sp {r.IntronSp:P1}");
    if (branch)
    {
        // Rule 2: the control run's hexamer-self intron sensitivity, 2026-12-23 with --branch off.
        var controlSn = new Dictionary<string, double>
        {
            ["Podospora pseudocomata"] = 0.584, ["Podospora bellae-mahoneyi"] = 0.573,
            ["Nelumbo lutea"] = 0.415, ["Nelumbo nucifera"] = 0.432,
        };
        foreach (var r in self.Where(r => controlSn.ContainsKey(r.Test)))
        {
            double change = r.IntronSn - controlSn[r.Test];
            Log($"   Rule 2 {r.Test,-26} hexamer-self intron Sn {r.IntronSn:P1} against the control's {controlSn[r.Test]:P1}: " +
                $"{change:+0.0%;-0.0%} ({(change >= 0.02 ? "worth keeping" : change < -0.005 ? "a loss past the 0.5-point line" : "no real change")})");
        }
    }
    if (unannotated)
    {
        Log(self.All(r => r.IntronSn >= 0.5)
            ? $"Step A PASSES ({pair}: hexamer-self finds >= 50% of introns in both directions with only the gene's two ends read from the scored genome's annotation)"
            : $"Step A FAILS ({pair}: hexamer-self finds < 50% of introns in a direction once only the gene's two ends are read from the scored genome's annotation)");
        return;
    }
    if (pair == "Podospora")
    {
        bool gate = self.All(r => r.IntronSn >= codonArm.First(c => c.Test == r.Test).IntronSn - selfGateMargin);
        Log(gate
            ? $"Gate PASSES (Podospora: hexamer-self within {selfGateMargin:P0} of the annotated codon arm's intron Sn in both directions): run Nelumbo"
            : $"Gate FAILS (Podospora: hexamer-self more than {selfGateMargin:P0} under the annotated codon arm's intron Sn): self-training does not carry the joiner, Nelumbo is not run");
    }
    else
        Log(self.All(r => r.IntronSn >= 0.5 && r.ExactShare >= 0.2)
            ? "Rule PASSES (Nelumbo, hexamer-self, both directions: intron Sn >= 50% and exact genes >= 20%) on an arm that reads no annotation"
            : "Rule FAILS (Nelumbo, hexamer-self: intron Sn < 50% or exact genes < 20% in a direction)");
}
foreach (var pair in new[] { "Podospora", "Nelumbo" }) Verdict(pair);
Log($"wrote {output}");

sealed record Model(double[] Mean, double[] Sd, double[] W, double LogRate);
// One arm's coding score: Interior over the codons of an exon, Hexamer over the hexamers wholly inside it (empty for a codon arm), and
// Junction for the one codon a join splits.
sealed record Coding(double[] Interior, double[] Hexamer, double[] Junction);
sealed record GeneSites(int[] DPos, double[] DScore, int[] APos, double[] AScore);
sealed record ParseResult(List<(int, int)> Exons, int AcceptorFirst);

sealed class Row(string pair, string test, string trainedOn, string set, string mode, string table, double w, int genes, int genesAllSitesKept, int genesParsed,
    int exactGenes, double exactShare, int introns, double intronSn, double intronSp, double acceptorFirstShare, double exact1, double exact2, double exact5, double exact10,
    double donorKept, double acceptorKept, double candidatesPerKbp)
{
    public string Pair = pair, Test = test, TrainedOn = trainedOn, Set = set, Mode = mode, Table = table;
    public double W = w, ExactShare = exactShare, IntronSn = intronSn, IntronSp = intronSp, AcceptorFirstShare = acceptorFirstShare, Exact1 = exact1, Exact2 = exact2, Exact5 = exact5, Exact10 = exact10, CandidatesPerKbp = candidatesPerKbp;
    public int Genes = genes, GenesAllSitesKept = genesAllSitesKept;
    public bool Chosen;
    public double DonorKept = donorKept, AcceptorKept = acceptorKept;
    public bool Branch;
    public string Csv() => string.Create(CultureInfo.InvariantCulture,
        $"{Pair},{Test},{TrainedOn},{Set},{Mode},{Table},{W},{Chosen},{Genes},{GenesAllSitesKept},{genesParsed},{exactGenes},{ExactShare:F4},{introns},{IntronSn:F4},{IntronSp:F4}," +
        $"{AcceptorFirstShare:F4},{Exact1:F4},{Exact2:F4},{Exact5:F4},{Exact10:F4},{DonorKept:F4},{AcceptorKept:F4},{CandidatesPerKbp:F2},{Branch}");
}

sealed class Gene
{
    public string Name = "";
    public byte[] Slice = [];
    public int G0, G1;
    public (int Start, int End)[] Exons = [];
    public int[] PendAfter = [];
}

sealed class PrepareParts
{
    public List<int[]> DonorWindows = [], AcceptorWindows = [];
    public List<Gene> Genes = [];
    public List<int> IntronLengths = [], ExonLengths = [];
    public long[] Codon = new long[64], Position = new long[12], Intron3 = new long[64], Intron1 = new long[4];
    public long[] Hexamer = new long[4096], IntronHexamer = new long[4096];
    public long[] AllHexamer = new long[4096], AllCodon = new long[64], SelfHexamer = new long[4096], SelfCodon = new long[64];
    public List<int[]> BranchWindows = [];
    public List<int> BranchDistances = [];
    public long GtCount, AgCount;
    public int Tried, NonCanonical, BadFrame;
}

sealed class Trained
{
    public string Label = "";
    public double[] Background = [];
    public List<Gene> Genes = [];
    public double[,] DonorPwm = new double[0, 0], AcceptorPwm = new double[0, 0], BranchPwm = new double[0, 0];
    public Model Donor = null!, Acceptor = null!;
    public double[] CodonTable = [], ZCurveTable = [], HexamerTable = [], SelfCodonTable = [], SelfHexamerTable = [];
    public int MinIntron;
    public double DonorCut, AcceptorCut;
    public long GtCount, AgCount;
    public (string Id, int Index, bool Reverse)[] Tasks = [];
}

sealed class Genome
{
    public string Label = "";
    public Dictionary<string, List<(bool Complement, List<(long Start, long End)> Parts)>> Cds = [];
    public Dictionary<string, (string SeqId, bool Complement, List<(long Start, long End)> Parts, long Length)> Longest = [];
    public Dictionary<string, byte[]> Sequences = [];
}
