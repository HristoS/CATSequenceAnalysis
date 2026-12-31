#:project ../../SequenceAnalise/SequenceAnalise.csproj
#:include shared/GeneDecoder.cs
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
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
//
// --distant (2026-12-29, step B): both Podospora models, under --unannotated, on two fungi of other orders (EukaryoteFiles.Distant). Rule
// fixed before the run: hexamer-self finds >= 50% of introns and gets >= 40% of genes exactly right in all four cases, or the joiner closes
// for unannotated genomes. Each fungus is also scored under its own model ("tune" rows), the ceiling that tells a failed transfer from a
// hard genome.
//
// --genome (2026-12-29, the author: which genes can we find, which can't we, and why?): nothing given. shared/GeneDecoder.cs reads whole
// chromosomes with Podospora bellae-mahoneyi's site models and each genome's own hexamers; the gene cost and the coding weight are tuned on
// that Podospora. Every annotated gene, single-exon ones too, is put in one class (exact, merged, missed, ...), and each miss gets a reason:
// its structure can't be formed, it scores too low to be called, or something else outscored it. The arms add one thing at a time, so what
// is missing reads off the differences. An exploration without a rule: these genomes can't judge a finder improved from it.
//
// --improve (2026-12-29, card "fix and sharpen the fungal decoder"): arm 5 of --genome as it was, then one change at a time on top of the
// last kept one, settings tuned on Podospora bellae-mahoneyi alone and judged on the other three.
//   A  a stretch freed when a call loses to the other strand is decoded again, until nothing changes. Kept if the genes hidden that way
//      (missed, own score over zero, no call across them) fall by >= 80%, exact genes fall in no genome and calls on no annotated gene
//      rise by <= 1 point.
//   B  a start model of 30 bases before the ATG and 3 after as a first-order chain, for the 12 + 3 independent ones, against every ATG of
//      the training genome or against those inside its genes, whichever tunes better there. Kept if exact genes rise by >= 1.0 point in two
//      of three genomes and fall by <= 0.5 in the third.
//   C  a bonus per codon. Kept under B's rule, if calls on no annotated gene also rise by <= 2 points.
// --genome --again: arm 5 alone with A's fix, and the same account of every gene. Since 2026-12-30 it counts each codon once (--coding's chain
// score) and tunes its settings with that; the "coding score a codon" of the account is still the plain hexamer sum, so its bins compare with
// older runs. --as-built gives the runs before that day.
//
// --relatives (2026-12-29, card "relatives' proteins choose between readings, introns and stops only", step 1): the calls of --genome --again,
// then for each call with a relative over its whole length (shared/ProteinRelatives.cs, its own genus left out) one intron added, dropped,
// replaced or moved at one end, the start kept and the stop following; the change is taken if decoder score + w x relative score rises, two
// rounds. w, the form of the relative score and how many relatives are averaged are tuned on Podospora bellae-mahoneyi. Rule fixed before
// the run (--sample: every tenth call only, to try the code out): exact genes rise by >= 2.0 points in two of the three other genomes and fall in none, and for every gene broken four are fixed.
// --relatives --unseen (step 2, the same day): the settings step 1 chose (shared score, one relative, w 160), nothing tuned, on two fungi of
// orders not used before. Rule fixed before the run: exact genes rise by >= 2.0 points on both, or the decoder line closes.
// Since 2026-12-30 --relatives scores each codon once, at --coding's settings (gene cost 10, site bonus 3); --as-built gives the runs above.
// --retune --strand and --retune --flip (2026-12-30, the author: are the rules proven on the + strand alone, so should the DNA be completed
// when it is not read on +?). The decoder reads every chromosome and its reverse complement through the same code, so the question is whether
// the results still differ by strand. --strand splits each judged genome's outcomes by the annotated gene's strand (exact, missed, merged,
// split, start / stop / inside wrong; exact by exon count; calls on no annotated gene) with a 95% interval on + minus - that treats genes as
// independent, so it is a little narrow. --flip is the mirror test: every sequence of the judged genome reverse-complemented and every
// annotated gene moved to the other strand, then the same run. A strand-blind decoder gives identical totals and swapped strand rows; the
// models come from the home genome and the genome's own ORFs, which are read in coding orientation, so nothing trained changes. Neither
// option judges anything against a rule: both are checks that the code is symmetric (--flip) and where a gap lies if it is not (--strand).
bool unseen = args.Contains("--unseen"), relatives = args.Contains("--relatives"), improve = args.Contains("--improve"), again = args.Contains("--again");
bool genomeWide = relatives || improve || args.Contains("--genome");
bool coding = args.Contains("--coding"), once = !args.Contains("--as-built");
bool branch = args.Contains("--branch"), distant = args.Contains("--distant"), unannotated = distant || args.Contains("--unannotated");
genomeWide |= coding || args.Contains("--retune");
var positional = args.Where(a => !a.StartsWith("--", StringComparison.Ordinal)).ToArray();
var folder = positional.Length > 0 ? positional[0] : "data/genomes/eukaryotes";
var output = positional.Length > 1 ? positional[1] : "results/SpliceJoin_Check.csv";
var only = positional.Length > 2 ? positional[2] : null;
(string Label, string Prefix)[] distantGenomes =
    [("Trichoderma semiorbis", "GCA_020045945.2_ASM2004594v2"), ("Venturia effusa", "GCA_007735645.1_ASM773564v1")];
(string Label, string Prefix)[] unseenGenomes = [("Pyricularia oryzae", "GCF_000002495.2_MG8"), ("Aspergillus fumigatus", "GCF_000002655.1_ASM265v1")];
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
    var range = new Regex(@"(\d+)\.\.(\d+)"); var geneId = new Regex(@"GeneID:(\d+)|\[locus_tag=([^\]]+)\]");
    var byPosition = new HashSet<string>(StringComparer.Ordinal);   // names made from a position because the record has no tag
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
            var m2 = geneId.Match(line); string name = m2.Success ? m2.Groups[m2.Groups[1].Success ? 1 : 2].Value : id + ":" + parts[0].Start;
            if (!m2.Success) byPosition.Add(name);
            long length = parts.Sum(p => p.End - p.Start);
            if (!g.Longest.TryGetValue(name, out var current) || length > current.Length) g.Longest[name] = (id, complement, parts, length);
        }
    }
    if (byPosition.Count > 0)
    {
        // No tag on the record: the name is the forward start, so isoforms that differ there are two genes (GeneStructures.KeepLongestPerLocus).
        var loci = GeneStructures.KeepLongestPerLocus(g.Longest, kv => byPosition.Contains(kv.Key), kv => kv.Value.SeqId, kv => kv.Value.Complement,
            kv => kv.Value.Parts.Select(p => (p.Start, p.End)).ToArray(), kv => kv.Value.Length);
        g.Longest = loci.ToDictionary(kv => kv.Key, kv => kv.Value);
    }
    using (var reader = Open(Path.Combine(folder, prefix + "_genomic.fna.gz")))
        foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
        {
            if (!g.Cds.ContainsKey(id)) { sequence.ReadToEnd(); continue; }
            var bytes = new byte[1 << 24]; int n = 0; var buffer = new char[1 << 16]; int read; var masked = new List<int> { 0 };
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
                    if (genomeWide) masked.Add(masked[^1] + (char.IsLower(buffer[i]) ? 1 : 0));
                }
            Array.Resize(ref bytes, n);
            g.Sequences[id] = bytes;
            if (genomeWide) g.Masked[id] = [.. masked];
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
    tr.AnnotatedHexamerTable = LogOdds(hexamer, allHexamer);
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

// ---- --genome: whole chromosomes with nothing given, and what happens to every annotated gene ------------------------------------------------
static (int Start, int End)[] Flip((int Start, int End)[] exons, int length) => [.. exons.Reverse().Select(e => (length - e.End, length - e.Start))];
static int Shared((int Start, int End)[] a, (int Start, int End)[] b)
{
    int total = 0;
    for (int i = 0, j = 0; i < a.Length && j < b.Length;)
    {
        total += Math.Max(0, Math.Min(a[i].End, b[j].End) - Math.Max(a[i].Start, b[j].Start));
        if (a[i].End < b[j].End) i++; else j++;
    }
    return total;
}

// Every gene of the CDS file on a nuclear sequence that was loaded, single-exon and partial ones included.
void LoadAnnotated(Genome g, string prefix)
{
    var organelles = new HashSet<string>(StringComparer.Ordinal);
    foreach (var line in File.ReadLines(Path.Combine(folder, prefix + "_assembly_report.txt")))
        if (!line.StartsWith('#') && line.Split('\t') is { Length: >= 7 } f && f[3] is "Mitochondrion" or "Chloroplast" or "Plastid")
        { organelles.Add(line.Split('\t')[4]); organelles.Add(line.Split('\t')[6]); }
    foreach (var id in organelles) g.Sequences.Remove(id);
    var range = new Regex(@"(\d+)(?:\.\.(\d+))?"); var tag = new Regex(@"GeneID:\d+|\[locus_tag=[^\]]+\]"); var product = new Regex(@"\[protein=([^\]]+)\]");
    var genes = new Dictionary<string, Annotated>(StringComparer.Ordinal);
    var byPosition = new HashSet<string>(StringComparer.Ordinal);   // names made from a position because the record has no tag
    int elsewhere = 0;
    using var reader = Open(Path.Combine(folder, prefix + "_cds_from_genomic.fna.gz"));
    while (reader.ReadLine() is { } line)
    {
        if (line.Length == 0 || line[0] != '>') continue;
        int loc = line.IndexOf("[location=", StringComparison.Ordinal);
        string id = line[(line.IndexOf('|') + 1)..line.IndexOf("_cds_", StringComparison.Ordinal)], location = line[(loc + 10)..line.IndexOf(']', loc)];
        if (!g.Sequences.ContainsKey(id)) { elsewhere++; continue; }
        bool partial = location.IndexOfAny(['<', '>']) >= 0 || location.Contains("order(") || line.Contains("[partial=");
        var exons = range.Matches(location.Replace("<", "").Replace(">", "")).Select(m => (Start: int.Parse(m.Groups[1].Value) - 1,
            End: int.Parse(m.Groups[m.Groups[2].Success ? 2 : 1].Value))).OrderBy(e => e.Start).ToArray();
        string name = tag.Match(line) is { Success: true } t ? t.Value : id + ":" + exons[0].Start;
        if (!tag.IsMatch(line)) byPosition.Add(name);
        var gene = new Annotated(name, id, location.Contains("complement("), exons, partial, product.Match(line) is { Success: true } p ? p.Groups[1].Value : "");
        if (!genes.TryGetValue(name, out var known) || gene.Bases > known.Bases) genes[name] = gene;
    }
    // A record with no tag was named by its forward start, so isoforms that differ there were two genes (GeneStructures.KeepLongestPerLocus).
    var loci = GeneStructures.KeepLongestPerLocus(genes.Values, x => byPosition.Contains(x.Name), x => x.SeqId, x => x.Reverse,
        x => x.Exons.Select(e => ((long)e.Start, (long)e.End)).ToArray(), x => x.Bases);
    if (loci.Count < genes.Count) Log($"{g.Label}: {genes.Count - loci.Count:N0} models share exon bases with a longer one on the same strand and no tag names them; kept the longest");
    g.All = [.. loci.OrderBy(x => x.SeqId, StringComparer.Ordinal).ThenBy(x => x.Exons[0].Start)];
    Log($"{g.Label}: {g.All.Count:N0} nuclear genes ({g.All.Count(x => x.Exons.Length == 1):N0} single-exon, {g.All.Count(x => x.Partial):N0} partial), {elsewhere} CDS on sequences not read");
}

List<Strand> ScoreStrands(Genome g, Trained model)
{
    var tasks = g.Sequences.OrderByDescending(s => s.Value.Length).SelectMany(s => new[] { (s.Key, s.Value, false), (s.Key, s.Value, true) }).ToArray();
    var strands = new Strand[tasks.Length];
    Parallel.For(0, tasks.Length, i =>
    {
        var (id, forward, reverse) = tasks[i];
        var s = reverse ? ReverseComplement(forward) : forward;
        var dp = new List<int>(); var ds = new List<double>(); var ap = new List<int>(); var sa = new List<double>();
        Sites(s, 0, s.Length, model.DonorPwm, model.AcceptorPwm, (donor, cut, x) =>
        {
            if (donor) { dp.Add(cut); ds.Add(Logit(model.Donor, x)); } else { ap.Add(cut); sa.Add(Logit(model.Acceptor, x)); }
        });
        strands[i] = new Strand { Id = id, Reverse = reverse, Bases = s, Donors = [.. dp], DonorScores = [.. ds], Acceptors = [.. ap], AcceptorScores = [.. sa] };
    });
    return [.. strands];
}

static Strand Keep(Strand s, double donorCut, double acceptorCut)
{
    var d = Enumerable.Range(0, s.Donors.Length).Where(i => s.DonorScores[i] >= donorCut).ToArray();
    var a = Enumerable.Range(0, s.Acceptors.Length).Where(i => s.AcceptorScores[i] >= acceptorCut).ToArray();
    return new Strand { Id = s.Id, Reverse = s.Reverse, Bases = s.Bases, Donors = [.. d.Select(i => s.Donors[i])], DonorScores = [.. d.Select(i => s.DonorScores[i])],
        Acceptors = [.. a.Select(i => s.Acceptors[i])], AcceptorScores = [.. a.Select(i => s.AcceptorScores[i])] };
}

static ChainScore TruthOf(Annotated gene, Strand s, DecoderModel model) =>
    GeneDecoder.Score(s.Bases, gene.Reverse ? Flip(gene.Exons, s.Bases.Length) : gene.Exons,
        p => Array.BinarySearch(s.Donors, p) is >= 0 and int i ? s.DonorScores[i] : null,
        p => Array.BinarySearch(s.Acceptors, p) is >= 0 and int i ? s.AcceptorScores[i] : null, model);

// The highest-scoring set of spans that don't overlap.
static List<Called> BestSet(IEnumerable<Called> calls)
{
    var sorted = calls.OrderBy(c => c.Exons[^1].End).ToArray();
    var ends = sorted.Select(c => c.Exons[^1].End).ToArray();
    var best = new double[sorted.Length + 1]; var take = new bool[sorted.Length]; var before = new int[sorted.Length];
    for (int i = 0; i < sorted.Length; i++)
    {
        before[i] = Math.Min(i, LowerBound(ends, sorted[i].Exons[0].Start + 1));
        double with = best[before[i]] + sorted[i].Score;
        take[i] = with > best[i]; best[i + 1] = Math.Max(best[i], with);
    }
    var kept = new List<Called>();
    for (int i = sorted.Length; i > 0;) if (take[i - 1]) { kept.Add(sorted[i - 1]); i = before[i - 1]; } else i--;
    return kept;
}

// The best set of a sequence's calls, and what its two strands hold in the stretches a losing call leaves free, until nothing is gained.
static List<Called> Settle(List<Called> pool, Strand[] both, DecoderModel model)
{
    var kept = BestSet(pool);
    double total = kept.Sum(c => c.Score);
    while (true)
    {
        var free = new List<(int Start, int End)>();
        int at = 0;
        foreach (var c in kept.OrderBy(c => c.Exons[0].Start)) { free.Add((at, c.Exons[0].Start)); at = c.Exons[^1].End; }
        free.Add((at, both[0].Bases.Length));
        var lost = pool.Except(kept).ToList();
        var found = new List<Called>();
        foreach (var s in both)
            foreach (var (start, end) in free)
            {
                if (end - start < 9 || !lost.Any(c => c.Reverse == s.Reverse && c.Exons[0].Start < end && c.Exons[^1].End > start)) continue;
                int n = s.Bases.Length;
                found.AddRange(GeneDecoder.Decode(s.Bases, s.Donors, s.DonorScores, s.Acceptors, s.AcceptorScores, model, s.Reverse ? n - end : start, s.Reverse ? n - start : end)
                    .Select(g => new Called(s.Id, s.Reverse, s.Reverse ? Flip(g.Exons, n) : g.Exons, g.Score)));
            }
        if (found.Count == 0) return kept;
        pool = [.. pool, .. found];
        var next = BestSet(pool);
        double gained = next.Sum(c => c.Score);
        if (gained <= total + 1e-9) return kept;
        (kept, total) = (next, gained);
    }
}

// Each strand is decoded alone, then genes that overlap across strands are settled by score. Dropped holds those that lost.
(List<Called> Kept, HashSet<Called> Dropped) DecodeGenome(List<Strand> strands, DecoderModel model, List<Annotated>? check = null, bool settle = false)
{
    var calls = new List<Called>[strands.Count];
    int wrongScore = 0, belowTruth = 0;
    Parallel.For(0, strands.Count, i =>
    {
        var s = strands[i];
        var genes = GeneDecoder.Decode(s.Bases, s.Donors, s.DonorScores, s.Acceptors, s.AcceptorScores, model);
        calls[i] = [.. genes.Select(g => new Called(s.Id, s.Reverse, s.Reverse ? Flip(g.Exons, s.Bases.Length) : g.Exons, g.Score))];
        if (check is null) return;
        foreach (var c in calls[i])
        {
            var own = TruthOf(new Annotated("", c.SeqId, c.Reverse, c.Exons, false, ""), s, model);
            if (own.Reason is not null || Math.Abs(own.Total - c.Score) > 1e-5) Interlocked.Increment(ref wrongScore);
        }
        var formed = check.Where(g => g.SeqId == s.Id && g.Reverse == s.Reverse).Select(g => (g, TruthOf(g, s, model))).Where(x => x.Item2.Reason is null)
            .Select(x => new Called(s.Id, s.Reverse, x.g.Exons, x.Item2.Total));
        if (BestSet(formed).Sum(c => c.Score) > calls[i].Sum(c => c.Score) + 1e-5) Interlocked.Increment(ref belowTruth);
    });
    if (check is not null)
        Log($"   decoder check: {wrongScore} of {calls.Sum(c => c.Count):N0} genes differ from the independent scorer, {belowTruth} of {strands.Count} strands score under their own annotation" +
            (wrongScore + belowTruth > 0 ? "  <-- THE DECODER IS WRONG, void" : ""));
    var kept = settle
        ? calls.SelectMany(c => c).GroupBy(c => c.SeqId).AsParallel().SelectMany(g => Settle([.. g], [.. strands.Where(s => s.Id == g.Key)], model)).ToList()
        : calls.SelectMany(c => c).GroupBy(c => c.SeqId).AsParallel().SelectMany(BestSet).ToList();
    return (kept, [.. calls.SelectMany(c => c).Except(kept)]);
}

List<Outcome> Classify(Genome g, List<Called> calls)
{
    var called = calls.ToLookup(c => (c.SeqId, c.Reverse)); var genes = g.All.ToLookup(x => (x.SeqId, x.Reverse));
    return [.. g.All.AsParallel().AsOrdered().Select(gene =>
    {
        var over = called[(gene.SeqId, gene.Reverse)].Select(c => (Call: c, Bases: Shared(c.Exons, gene.Exons))).Where(x => x.Bases > 0).OrderByDescending(x => x.Bases).ToList();
        var o = new Outcome { Gene = gene, Best = over.Count > 0 ? over[0].Call : null };
        if (over.Count == 0)
        {
            bool other = called[(gene.SeqId, !gene.Reverse)].Sum(c => Shared(c.Exons, gene.Exons)) >= 0.5 * gene.Bases;
            o.Class = other ? "missed, other strand called" : "missed, nothing called";
            return o;
        }
        var best = over[0].Call;
        bool low = best.Exons[0].Start == gene.Exons[0].Start, high = best.Exons[^1].End == gene.Exons[^1].End;
        bool start = gene.Reverse ? high : low, stop = gene.Reverse ? low : high;
        if (best.Exons.SequenceEqual(gene.Exons)) o.Class = "exact";
        else if (genes[(gene.SeqId, gene.Reverse)].Any(x => x != gene && Shared(x.Exons, best.Exons) >= 0.3 * x.Bases)) o.Class = "merged with a neighbour";
        else if (over.Count(x => x.Bases >= 0.1 * gene.Bases) > 1) o.Class = "split";
        else if (start && stop) o.Class = "both ends right, inside wrong";
        else if (stop) o.Class = "start wrong";
        else if (start) o.Class = "stop wrong";
        else o.Class = "both ends wrong";
        return o;
    })];
}

(double F, string Text) Summary(Genome g, List<Called> calls, List<Outcome> outcomes)
{
    int n = outcomes.Count, exact = outcomes.Count(o => o.Class == "exact"), missed = outcomes.Count(o => o.Class.StartsWith("missed"));
    long shared = 0, annotated = g.All.Sum(x => (long)x.Bases), predicted = calls.Sum(c => c.Exons.Sum(e => (long)e.End - e.Start));
    var genes = g.All.ToLookup(x => (x.SeqId, x.Reverse));
    int extra = 0;
    foreach (var c in calls)
    {
        int bases = genes[(c.SeqId, c.Reverse)].Sum(x => Shared(x.Exons, c.Exons));
        shared += bases; if (bases == 0) extra++;
    }
    return (2.0 * exact / (n + calls.Count), $"exact {exact / (double)n:P1}, touched {1 - missed / (double)n:P1}, missed {missed / (double)n:P1} of {n:N0}; called {calls.Count:N0}, " +
        $"{extra / (double)calls.Count:P1} on no annotated gene; bases Sn {shared / (double)annotated:P1} Sp {shared / (double)predicted:P1}");
}

if (genomeWide)
{
    var labels = unseen ? [pairs[0].Item2, .. unseenGenomes] : new[] { pairs[0].Item2, pairs[0].Item3 }.Concat(distantGenomes).ToArray();
    var ready = await Task.WhenAll(labels.Select(l => Task.Run(() =>
    {
        var genome = Load(l.Item1, l.Item2);
        var model = Prepare(genome);
        if (!relatives || l == labels[0]) Train(genome, model);
        LoadAnnotated(genome, l.Item2);
        return (Genome: genome, Model: model);
    })));
    var (home, source) = ready[0];
    // The scores keeping 95% of the sites a model was trained on.
    (double Donor, double Acceptor) CutsOf(Trained model, double keep = recall)
    {
        var sites = ScoreGenes(model.Genes, model);
        double Cut(Func<Gene, GeneSites, IEnumerable<double>> pick)
        {
            var scores = model.Genes.Zip(sites).SelectMany(x => pick(x.First, x.Second)).Order().ToArray();
            return scores[(int)((1 - keep) * scores.Length)];
        }
        return (Cut((g, s) => g.Exons[..^1].Select(e => s.DScore[Array.BinarySearch(s.DPos, e.End)])), Cut((g, s) => g.Exons[1..].Select(e => s.AScore[Array.BinarySearch(s.APos, e.Start)])));
    }
    List<Strand> KeptStrands(Genome g, Trained model, (double Donor, double Acceptor) cuts) => [.. ScoreStrands(g, model).AsParallel().AsOrdered().Select(s => Keep(s, cuts.Donor, cuts.Acceptor))];
    var sourceCuts = CutsOf(source);

    // The bases around an annotated start, as a site model in the PWM form; and an intron's cost per base from the lengths seen there.
    const int startBefore = 12, startAfter = 6;
    var startWindows = new List<int[]>();
    foreach (var gene in home.All.Where(x => !x.Partial))
    {
        var forward = home.Sequences[gene.SeqId];
        int at = gene.Reverse ? gene.Exons[^1].End : gene.Exons[0].Start;
        if (at < 20 || at > forward.Length - 20) continue;
        startWindows.Add(gene.Reverse ? [.. Enumerable.Range(0, startBefore + startAfter).Select(i => forward[at + startBefore - 1 - i] is var b && b < 4 ? 3 - b : 4)]
            : [.. Enumerable.Range(at - startBefore, startBefore + startAfter).Select(i => (int)forward[i])]);
    }
    var startPwm = Pwm(startWindows, startBefore + startAfter, source.Background);
    var gaps = home.All.SelectMany(x => x.Exons.Zip(x.Exons.Skip(1), (a, b) => b.Start - a.End)).Where(d => d >= source.MinIntron && d < 2000).ToArray();
    double intronCost = 1 / (gaps.Average() - source.MinIntron);
    // How common each intron length is there, smoothed over 5 bases either side and set to 0 at the commonest.
    var intronLengths = new double[600];
    foreach (int gap in gaps) for (int d = -5; d <= 5; d++) if (gap + d is int at && at >= 0 && at < intronLengths.Length) intronLengths[at] += (6 - Math.Abs(d)) / 36.0;
    double commonest = intronLengths.Max() + 0.1;
    for (int i = 0; i < intronLengths.Length; i++) intronLengths[i] = Math.Log((intronLengths[i] + 0.1) / commonest);
    Log($"{home.Label}: start model from {startWindows.Count:N0} starts; mean intron {gaps.Average():F0} bp, cost {intronCost:F4} a base; cut-offs {sourceCuts.Donor:F1} / {sourceCuts.Acceptor:F1}");

    int codingMode = 0;
    DecoderModel Make((double[] Hexamer, double[] Codon) tables, bool starts, bool lengths, (double Weight, double Cost, double Bonus) p) => new()
    {
        Coding = codingMode,
        Hexamer = [.. tables.Hexamer.Select(h => h * p.Weight)], Junction = [.. tables.Codon.Select(c => c * p.Weight)], GeneCost = p.Cost, SiteBonus = p.Bonus,
        IntronCost = intronCost, MinIntron = source.MinIntron, StartPwm = starts ? startPwm : null, StartBefore = startBefore, IntronLengths = lengths ? intronLengths : null,
    };

    // Tuned on the three longest chromosomes of the training genome, on exact genes (F1 against the annotation): one setting at a time over
    // its grid, twice round.
    var tuneIds = home.Sequences.OrderByDescending(s => s.Value.Length).Take(3).Select(s => s.Key).ToHashSet();
    var tuneGenome = new Genome { Label = home.Label, All = [.. home.All.Where(x => tuneIds.Contains(x.SeqId))] };
    double[][] grid = [[0.15, 0.25, 0.35, 0.5, 0.7, 1, 1.4], [-5, 0, 5, 10, 15, 20, 30], [0, 1, 2, 3, 4, 5, 6]];
    (double Weight, double Cost, double Bonus) TuneArm(string name, List<Strand> strands, (double[], double[]) tables, bool starts, bool lengths, bool bonus, int[] at)
    {
        var part = strands.Where(s => tuneIds.Contains(s.Id)).ToList();
        var seen = new Dictionary<(int, int, int), (double F, string Text)>();
        (double F, string Text) Try(int[] i)
        {
            if (seen.TryGetValue((i[0], i[1], i[2]), out var known)) return known;
            var calls = DecodeGenome(part, Make(tables, starts, lengths, (grid[0][i[0]], grid[1][i[1]], grid[2][i[2]]))).Kept;
            return seen[(i[0], i[1], i[2])] = calls.Count == 0 ? (0, "") : Summary(tuneGenome, calls, Classify(tuneGenome, calls));
        }
        at = [.. at];
        for (int round = 0; round < 2; round++)
            foreach (int axis in bonus ? new[] { 2, 1, 0 } : [1, 0])
                foreach (int direction in new[] { 1, -1 })
                    while (at[axis] + direction >= 0 && at[axis] + direction < grid[axis].Length)
                    {
                        int[] next = [.. at]; next[axis] += direction;
                        if (Try(next).F <= Try(at).F) break;
                        at = next;
                    }
        var p = (Weight: grid[0][at[0]], Cost: grid[1][at[1]], Bonus: grid[2][at[2]]);
        Log($"tuned {name}: coding weight {p.Weight}, gene cost {p.Cost}, site bonus {p.Bonus} ({seen.Count} tried); {Try(at).Text}");
        return p;
    }
    if (improve) { Improve(); return; }
    if (relatives) { ChooseByRelatives(); return; }

    void ChooseByRelatives()
    {
        var (library, genera) = ProteinRelatives.Read(Path.Combine(folder, "proteins"), k: 5);
        int step = args.Contains("--sample") ? 10 : 1;
        Log($"{library.Proteins.Length:N0} reference proteins of {genera.Length} genera");
        var residueOf = Enumerable.Range(0, 64).Select(c => ProteinRelatives.Encode(GeneStructures.Translate($"{"ACGT"[c >> 4]}{"ACGT"[c >> 2 & 3]}{"ACGT"[c & 3]}"))[0]).ToArray();
        var cuts = CutsOf(source, 0.99);
        codingMode = once ? 1 : 0;
        const int farther = 3000, longestIntron = 600, kept = 64;
        const double margin = 25;
        var workers = new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, Environment.ProcessorCount - 1) };
        var changes = new List<string> { "genome\tseq\tstrand\tcalled\tchosen\tbefore\tafter\tdecoder\trelative" };

        var sides = ready.Skip(unseen ? 1 : 0).Select(r =>
        {
            var (genome, own) = r;
            var strands = KeptStrands(genome, source, cuts);
            // The settings --genome --again tunes on the training genome, counting codons once or as built.
            var model = Make((own.SelfHexamerTable, own.SelfCodonTable), true, true, once ? (0.5, 10, 3) : (0.5, 15, 2));
            Called[] calls = [.. DecodeGenome(strands, model, settle: true).Kept.OrderBy(c => c.SeqId, StringComparer.Ordinal).ThenBy(c => c.Exons[0].Start)];
            var byStrand = strands.ToDictionary(s => (s.Id, s.Reverse));
            int genus = Array.IndexOf(genera, genome.Label.Split(' ')[0]);
            var before = Classify(genome, [.. calls]);
            Log("");
            Log($"==== {genome.Label}: {Summary(genome, [.. calls], before).Text}");

            byte[] ProteinOf(byte[] s, (int Start, int End)[] exons)
            {
                var cds = exons.SelectMany(e => s[e.Start..e.End]).ToArray();
                var protein = new byte[cds.Length / 3 - 1];
                for (int i = 0; i < protein.Length; i++) protein[i] = CodonAt(cds, 3 * i) is >= 0 and int c ? residueOf[c] : (byte)20;
                return LowComplexity.Mask(protein);
            }
            // How far a call may reach on its own strand: its neighbour, whichever strand that is on.
            int LimitOf(int i)
            {
                var c = calls[i]; int n = byStrand[(c.SeqId, c.Reverse)].Bases.Length;
                int next = c.Reverse ? (i > 0 && calls[i - 1].SeqId == c.SeqId ? n - calls[i - 1].Exons[^1].End : n) : i + 1 < calls.Length && calls[i + 1].SeqId == c.SeqId ? calls[i + 1].Exons[0].Start : n;
                return Math.Min(next, (c.Reverse ? n - c.Exons[0].Start : c.Exons[^1].End) + farther);
            }
            (int Start, int End)[] Sense(Called c) => c.Reverse ? Flip(c.Exons, byStrand[(c.SeqId, true)].Bases.Length) : c.Exons;

            // The exons from a start to the first stop in frame, the given introns cut out as they are reached; null if it runs past the limit.
            static (int Start, int End)[]? Read(byte[] s, int start, List<(int From, int To)> introns, int limit)
            {
                var exons = new List<(int, int)>();
                int at = start, open = start, next = 0, codon = 0, filled = 0;
                while (at < limit)
                {
                    if (next < introns.Count && introns[next].From == at)
                    {
                        exons.Add((open, at));
                        open = at = introns[next++].To;
                        continue;
                    }
                    if (s[at] > 3) return null;
                    codon = codon * 4 + s[at++];
                    if (++filled < 3) continue;
                    if (IsStopCodon(codon)) { exons.Add((open, at)); return [.. exons]; }
                    codon = filled = 0;
                }
                return null;
            }
            double? ScoreOf(Strand s, (int Start, int End)[] exons) => GeneDecoder.Score(s.Bases, exons, p => Array.BinarySearch(s.Donors, p) is >= 0 and int i ? s.DonorScores[i] : null,
                p => Array.BinarySearch(s.Acceptors, p) is >= 0 and int i ? s.AcceptorScores[i] : null, model) is { Reason: null } score ? score.Total : null;
            List<((int Start, int End)[] Exons, double Decoder)> OneChange(Strand s, (int Start, int End)[] exons, int limit, bool skipHopeless = true)
            {
                var introns = exons.Zip(exons.Skip(1), (a, b) => (From: a.End, To: b.Start)).ToList();
                var found = new List<((int Start, int End)[], double)>();
                void Try(List<(int, int)> cut)
                {
                    if (Read(s.Bases, exons[0].Start, cut, limit) is { } read && !read.SequenceEqual(exons) && ScoreOf(s, read) is { } score) found.Add((read, score));
                }
                foreach (var drop in introns) Try([.. introns.Where(x => x != drop)]);
                // Reading a gene through costs its length, so hopeless changes are told first by an estimate from running sums: the coding
                // score of each stretch in each frame, the next stop in frame, and the score of the call up to any of its bases.
                int origin = exons[0].Start, size = Math.Max(limit, exons[^1].End) - origin;
                var sums = new double[size + 4]; var stops = new int[size + 4];
                double Own(int at) => once && CodonAt(s.Bases, at) is >= 0 and int c ? model.Junction[c] : 0;
                for (int i = 0; i < size; i++) sums[i + 3] = sums[i] + (KmerAt(s.Bases, origin + i, 6) is >= 0 and int h ? model.Hexamer[h] : 0) - Own(origin + i);
                Array.Fill(stops, none);
                for (int i = size - 3; i >= 0; i--) stops[i] = CodonAt(s.Bases, origin + i) is >= 0 and int c && IsStopCodon(c) ? origin + i : stops[i + 3];
                var begins = new (double Coding, int Phase)[exons.Length + 1];
                (double Coding, int Phase) Upto(int exon, int at)
                {
                    var (coding, phase) = begins[exon];
                    int whole = exons[exon].Start + (3 - phase) % 3;
                    return (coding + Stretch(whole, at), (phase + at - exons[exon].Start) % 3);
                }
                // The coding score from a codon's first base to the last whole codon before a position. As built it also takes the pair that codon
                // forms with whatever follows; counting codons once, it is GeneDecoder's own score of the run, the call's stop codon left out.
                double Stretch(int whole, int to) => to - whole < 3 ? 0
                    : once ? Own(whole) + sums[whole - origin + (to - whole) / 3 * 3 - 3] - sums[whole - origin] : sums[whole - origin + (to - whole) / 3 * 3] - sums[whole - origin];
                for (int k = 0; k < exons.Length; k++) begins[k + 1] = Upto(k, exons[k].End - (once && k == exons.Length - 1 ? 3 : 0));
                double[] siteScores = [.. introns.Select(x => s.DonorScores[Array.BinarySearch(s.Donors, x.From)] + s.AcceptorScores[Array.BinarySearch(s.Acceptors, x.To)] + 2 * model.SiteBonus + model.LengthScore(x.To - x.From))];
                double Estimate(int from, int to, int over, double sites)
                {
                    int leave = over < 0 ? from : Math.Min(from, introns[over].From), back = over < 0 ? to : Math.Max(to, introns[over].To);
                    int exon = exons.Length - 1;
                    while (exons[exon].Start > leave) exon--;
                    var (coding, phase) = Upto(exon, leave);
                    int whole = leave + (3 - phase) % 3;
                    // A stop before the new intron: the same reading as without it, which is tried as a dropped intron.
                    if (whole < from && stops[whole - origin] is var early && early != none && early + 3 <= from) return double.NegativeInfinity;
                    coding += Stretch(whole, from) + sites - (over < 0 ? 0 : siteScores[over]);
                    phase = (phase + from - leave) % 3;
                    whole = to + (3 - phase) % 3;
                    if (whole - origin >= size) return double.NegativeInfinity;
                    int stop = stops[whole - origin], following = 0;
                    while (following < introns.Count && introns[following].From < back) following++;
                    double end = begins[^1].Coding;
                    if (back < exons[^1].End && Upto(following, back) is var here && here.Phase == (phase + back - to) % 3 && (stop == none || stop + 3 > back))
                        return coding + Stretch(whole, back) + (end - here.Coding) - end;
                    if (stop == none || following < introns.Count && stop + 3 > introns[following].From) return stop == none && following == introns.Count ? double.NegativeInfinity : 0;
                    return coding + Stretch(whole, stop) - siteScores.Skip(following).Sum() - end;
                }
                int firstAcceptor = LowerBound(s.Acceptors, exons[0].Start);
                for (int d = LowerBound(s.Donors, exons[0].Start + 3); d < s.Donors.Length && s.Donors[d] < exons[^1].End; d++)
                    for (int a = firstAcceptor; a < s.Acceptors.Length && s.Acceptors[a] < Math.Min(limit, s.Donors[d] + longestIntron); a++)
                    {
                        int from = s.Donors[d], to = s.Acceptors[a];
                        if (to < from + model.MinIntron) { firstAcceptor = to < from ? a + 1 : firstAcceptor; continue; }
                        int over = -1, overlaps = 0;
                        for (int k = 0; k < introns.Count; k++) if (introns[k].From < to && introns[k].To > from) { over = k; overlaps++; }
                        if (overlaps > 1 || over >= 0 && introns[over] == (from, to)) continue;
                        if (Estimate(from, to, over, s.DonorScores[d] + s.AcceptorScores[a] + 2 * model.SiteBonus + model.LengthScore(to - from)) is var change && change < (skipHopeless ? -margin - 8 : -1e9)) continue;
                        Try([.. introns.Where(x => x.From >= to || x.To <= from).Append((from, to)).Order()]);
                    }
                return found;
            }

            var shuffler = new Random(20261229);
            var shuffled = calls.OrderBy(_ => shuffler.Next()).Take(1000).Select(c => { var p = ProteinOf(byStrand[(c.SeqId, c.Reverse)].Bases, Sense(c)); shuffler.Shuffle(p); return LowComplexity.Mask(p); }).ToArray();
            int cut = shuffled.AsParallel().Select(p => ProteinRelatives.Scores([.. library.Find(p, genus).Select(t => library.Proteins[t].Protein)], p).DefaultIfEmpty(0).Max()).OrderDescending().ElementAt(5);
            // Up to three relatives a call, the closest first, each over 70% of both proteins.
            var found = new byte[calls.Length][][];
            Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, calls.Length, 16), workers, range =>
            {
                for (int i = range.Item1; i < range.Item2; i++)
                {
                    if (i % step != 0) { found[i] = []; continue; }
                    var p = ProteinOf(byStrand[(calls[i].SeqId, calls[i].Reverse)].Bases, Sense(calls[i]));
                    byte[][] near = [.. library.Find(p, genus).Select(t => library.Proteins[t].Protein).Where(t => Math.Min(t.Length, p.Length) >= 0.6 * Math.Max(t.Length, p.Length))];
                    var scores = ProteinRelatives.Scores(near, p); double self = ProteinRelatives.Self(p);
                    found[i] = [.. near.Zip(scores).Where(x => x.Second > cut).OrderByDescending(x => 2 * x.Second / (self + ProteinRelatives.Self(x.First))).Take(3)
                        .Where(x => ProteinRelatives.Covers(p, x.First) is { A: >= 0.7, B: >= 0.7 }).Select(x => x.First)];
                }
            });
            Log($"   calls with a relative over the whole length {found.Count(x => x.Length > 0):N0} of {calls.Length:N0}; cut {cut}");

            Reading[] ReadingsOf(int i, (int Start, int End)[] exons)
            {
                var s = byStrand[(calls[i].SeqId, calls[i].Reverse)];
                double now = ScoreOf(s, exons) ?? throw new InvalidOperationException("A reading the decoder can't form.");
                var near = OneChange(s, exons, LimitOf(i)).Where(x => x.Decoder >= now - margin).OrderByDescending(x => x.Decoder).Take(kept).Prepend((Exons: exons, Decoder: now)).ToArray();
                var proteins = near.Select(x => ProteinOf(s.Bases, x.Exons)).ToArray();
                double[] selves = [.. proteins.Select(p => (double)ProteinRelatives.Self(p))];
                var scores = found[i].Select(t => (Self: (double)ProteinRelatives.Self(t), Scores: ProteinRelatives.Scores(proteins, t))).ToArray();
                return [.. near.Select((x, r) => new Reading(x.Exons, x.Decoder, [.. scores.Select(t => 2 * t.Scores[r] / (selves[r] + t.Self))], [.. scores.Select(t => 2 * t.Scores[r] - selves[r] - t.Self)]))];
            }
            var first = new Reading[calls.Length][];
            Parallel.ForEach(System.Collections.Concurrent.Partitioner.Create(0, calls.Length, 16), workers, range => { for (int i = range.Item1; i < range.Item2; i++) first[i] = found[i].Length > 0 ? ReadingsOf(i, Sense(calls[i])) : []; });
            Log($"   readings one change away: {first.Where(x => x.Length > 0).Average(x => x.Length - 1.0):F0} a call; better than the call for the decoder itself {first.Sum(x => x.Skip(1).Count(y => y.Decoder > x[0].Decoder + 1e-6)):N0}");

            if (step > 1)
            {
                var tested = Enumerable.Range(0, calls.Length).Where(i => found[i].Length > 0).Take(100).AsParallel().Select(i =>
                {
                    var s = byStrand[(calls[i].SeqId, calls[i].Reverse)]; var exons = Sense(calls[i]); double now = ScoreOf(s, exons)!.Value;
                    HashSet<string> Near(bool skip) => [.. OneChange(s, exons, LimitOf(i), skip).Where(x => x.Decoder >= now - margin).Select(x => ExonsText(x.Exons))];
                    HashSet<string> with = Near(true), without = Near(false);
                    return (Without: without.Count, Lost: without.Except(with).Count());
                }).ToArray();
                Log($"   the estimate skips {tested.Sum(x => x.Lost):N0} of {tested.Sum(x => x.Without):N0} readings it should keep");
            }

            // How far the true reading can be reached at all.
            var indexOf = Enumerable.Range(0, calls.Length).ToDictionary(i => calls[i]);
            var target = before.Where(o => o.Class is "both ends right, inside wrong" or "stop wrong" && !o.Gene.Partial).ToList();
            var related = target.Where(o => found[indexOf[o.Best!]].Length > 0).ToList();
            int reachable = related.Count(o => { var i = indexOf[o.Best!]; var truth = o.Gene.Reverse ? Flip(o.Gene.Exons, byStrand[(o.Gene.SeqId, true)].Bases.Length) : o.Gene.Exons; return first[i].Any(x => x.Exons.SequenceEqual(truth)); });
            int all = genome.All.Count;
            Log($"   right start, inside or stop wrong {target.Count:N0} ({100.0 * target.Count / all:F1}% of genes); with a relative {related.Count:N0} ({100.0 * related.Count / all:F1}%); the true reading among the readings {reachable:N0} ({100.0 * reachable / all:F1}%)");

            var second = new System.Collections.Concurrent.ConcurrentDictionary<string, Reading[]>();
            (int Fixed, int Broken, double Exact, string Text) Choose((bool Total, int Relatives, double W) p, bool write)
            {
                double Worth(Reading r) => r.Decoder + p.W * (p.Total ? r.Total : r.Share).Take(p.Relatives).Average();
                var chosen = new Called[calls.Length]; var gain = new double[calls.Length]; var parts = new (double Decoder, double Relative)[calls.Length];
                Parallel.For(0, calls.Length, workers, i =>
                {
                    chosen[i] = calls[i];
                    if (first[i].Length == 0) return;
                    var options = first[i]; var start = options[0]; var best = start;
                    for (int round = 0; round < 2; round++)
                    {
                        var next = options.MaxBy(Worth)!;
                        if (Worth(next) <= Worth(best) + 1e-9) break;
                        best = next;
                        if (round == 0) options = second.GetOrAdd($"{i}:{ExonsText(best.Exons)}", _ => ReadingsOf(i, best.Exons));
                    }
                    if (best == start) return;
                    var c = calls[i];
                    chosen[i] = new Called(c.SeqId, c.Reverse, c.Reverse ? Flip(best.Exons, byStrand[(c.SeqId, true)].Bases.Length) : best.Exons, best.Decoder);
                    gain[i] = Worth(best) - Worth(start); parts[i] = (best.Decoder - start.Decoder, gain[i] - best.Decoder + start.Decoder);
                });
                // Two neighbours can grow into the same gap: the one gaining less goes back.
                for (int i = 0; i + 1 < chosen.Length; i++)
                    if (chosen[i].SeqId == chosen[i + 1].SeqId && chosen[i].Exons[^1].End > chosen[i + 1].Exons[0].Start) { int back = gain[i] < gain[i + 1] ? i : i + 1; chosen[back] = calls[back]; }
                var after = Classify(genome, [.. chosen]);
                int @fixed = 0, broken = 0;
                for (int g = 0; g < after.Count; g++) { if (after[g].Class == "exact" && before[g].Class != "exact") @fixed++; if (after[g].Class != "exact" && before[g].Class == "exact") broken++; }
                int changed = Enumerable.Range(0, calls.Length).Count(i => chosen[i] != calls[i]);
                if (write)
                {
                    foreach (var c in before.Zip(after).Where(x => x.First.Class != x.Second.Class).GroupBy(x => $"{x.First.Class} -> {x.Second.Class}").OrderByDescending(c => c.Count()).Take(12)) Log($"      {c.Count(),5:N0}  {c.Key}");
                    var exactCalls = before.Where(o => o.Class == "exact" && first[indexOf[o.Best!]].Length > 0).ToList();
                    Log($"      exact calls with a relative {exactCalls.Count:N0}, talked into something else {broken:N0} ({100.0 * broken / Math.Max(1, exactCalls.Count):F1}%)");
                    var was = before.Where(o => o.Best is not null).ToLookup(o => o.Best!); var now = after.Where(o => o.Best is not null).ToLookup(o => o.Best!);
                    for (int i = 0; i < calls.Length; i++)
                        if (chosen[i] != calls[i])
                            changes.Add(string.Create(CultureInfo.InvariantCulture, $"{genome.Label}\t{calls[i].SeqId}\t{(calls[i].Reverse ? '-' : '+')}\t{ExonsText(calls[i].Exons)}\t{ExonsText(chosen[i].Exons)}\t{was[calls[i]].FirstOrDefault()?.Class ?? "extra"}\t{now[chosen[i]].FirstOrDefault()?.Class ?? "extra"}\t{parts[i].Decoder:F2}\t{parts[i].Relative:F2}"));
                }
                return (@fixed, broken, 100.0 * (@fixed - broken) / all, $"{changed,5:N0} calls changed, fixed {@fixed,4:N0}, broken {broken,4:N0}, exact genes {100.0 * (@fixed - broken) / all:+0.00;-0.00} points");
            }
            return (genome.Label, Choose: (Func<(bool, int, double), bool, (int Fixed, int Broken, double Exact, string Text)>)Choose);
        }).ToArray();

        static string ExonsText((int Start, int End)[] exons) => string.Join(";", exons.Select(e => $"{e.Start}-{e.End}"));
        if (unseen)
        {
            var results = sides.Select(s => { Log(""); Log($"==== {s.Label}"); var r = s.Choose((false, 1, 160), true); Log($"   {r.Text}; {r.Fixed / Math.Max(1.0, r.Broken):F1} fixed for one broken"); return r; }).ToArray();
            Log($"Step 2 {(results.All(r => r.Exact >= 2.0) ? "PASSES" : "FAILS")}: exact genes {string.Join(" / ", results.Select(r => $"{r.Exact:+0.00;-0.00}"))} points (rule: >= 2.0 on both)");
            if (positional.Length > 1) File.WriteAllLines(output, changes);
            return;
        }
        Log("");
        Log($"==== Tuning on {sides[0].Label}");
        var tried = new List<((bool Total, int Relatives, double W) P, (int Fixed, int Broken, double Exact, string Text) Result)>();
        foreach (bool total in new[] { false, true })
            foreach (int many in new[] { 1, 3 })
                foreach (double w in total ? new[] { 0.01, 0.02, 0.04 } : [5.0, 10, 20, 40, 80, 160, 320, 640])
                {
                    var p = (total, many, w);
                    tried.Add((p, sides[0].Choose(p, false)));
                    Log($"   {(total ? "summed" : "shared")} score, {many} relative(s), w {w,-5}: {tried[^1].Result.Text}");
                }
        // The most exact genes among the settings that keep the rule's four fixed for one broken; without one, the most exact genes.
        var chosen = tried.Where(x => x.Result.Fixed >= 4 * x.Result.Broken).DefaultIfEmpty(tried.MaxBy(x => x.Result.Exact)).MaxBy(x => x.Result.Exact);
        Log($"chosen: {(chosen.P.Total ? "summed" : "shared")} score, {chosen.P.Relatives} relative(s), w {chosen.P.W}");
        var judged = sides[1..].Select(s => { Log(""); Log($"==== {s.Label}"); var r = s.Choose(chosen.P, true); Log($"   {r.Text}; {(r.Broken == 0 ? double.PositiveInfinity : r.Fixed / (double)r.Broken):F1} fixed for one broken"); return r; }).ToArray();
        bool pass = judged.Count(r => r.Exact >= 2.0) >= 2 && judged.All(r => r.Exact >= 0 && r.Fixed >= 4 * r.Broken);
        Log($"Step 1 {(pass ? "PASSES" : "FAILS")}: exact genes {string.Join(" / ", judged.Select(r => $"{r.Exact:+0.00;-0.00}"))} points (rule: >= 2.0 in two of three, a fall in none, four fixed for one broken)");
        if (positional.Length > 1) File.WriteAllLines(output, changes);
    }
    void Improve()
    {
        double[][] axes = [grid[0], grid[1], grid[2], [-0.04, -0.02, 0, 0.02, 0.04, 0.06, 0.08, 0.12, 0.16]];
        var cuts = CutsOf(source, 0.99);
        var part = KeptStrands(home, source, cuts).Where(s => tuneIds.Contains(s.Id)).ToList();
        DecoderModel Build(Trained own, double[,,]? chain, double[] p) => new()
        {
            Hexamer = [.. own.SelfHexamerTable.Select(h => h * p[0] + p[3])], Junction = [.. own.SelfCodonTable.Select(c => c * p[0] + p[3])], GeneCost = p[1], SiteBonus = p[2],
            IntronCost = intronCost, MinIntron = source.MinIntron, IntronLengths = intronLengths, StartPwm = startPwm, StartBefore = chain is null ? startBefore : 30, StartChain = chain,
            StartConstant = startPwm[startBefore, 0] + startPwm[startBefore + 1, 3] + startPwm[startBefore + 2, 2],
        };
        (double[] P, double F) Tune(string name, double[,,]? chain, bool redo, int[] order, params int[][] starts)
        {
            var seen = new Dictionary<string, double>();
            double Try(int[] i)
            {
                string key = string.Join(",", i);
                if (seen.TryGetValue(key, out double known)) return known;
                var calls = DecodeGenome(part, Build(source, chain, [.. i.Select((x, a) => axes[a][x])]), settle: redo).Kept;
                return seen[key] = calls.Count == 0 ? 0 : Summary(tuneGenome, calls, Classify(tuneGenome, calls)).F;
            }
            int[] best = starts[0];
            foreach (var start in starts)
            {
                int[] at = start;
                for (int round = 0; round < 2; round++)
                    foreach (int axis in order)
                        foreach (int direction in new[] { 1, -1 })
                            while (at[axis] + direction >= 0 && at[axis] + direction < axes[axis].Length)
                            {
                                int[] next = [.. at]; next[axis] += direction;
                                if (Try(next) <= Try(at)) break;
                                at = next;
                            }
                if (Try(at) > Try(best)) best = at;
            }
            double[] p = [.. best.Select((x, a) => axes[a][x])];
            Log($"tuned {name}: coding weight {p[0]}, gene cost {p[1]}, site bonus {p[2]}, a codon {p[3]}; F {Try(best):F4} on the training genome ({seen.Count} tried)");
            return (p, Try(best));
        }
        int[] IndexOf(double[] p) => [.. p.Select((v, a) => Array.IndexOf(axes[a], v))];

        // The 30 bases before each ATG and the 3 after it, as chain log-odds of the annotated starts against other ATGs.
        double[,,] ChainAgainst(bool insideOnly)
        {
            const int far = 30, places = far + 3;
            double[,,] real = new double[places, 4, 4], other = new double[places, 4, 4];
            void Count(double[,,] t, byte[] s, int at)
            {
                if (at < far || at + 6 > s.Length) return;
                int last = 4;
                for (int i = 0; i < places; i++)
                {
                    int b = s[at - far + i + (i < far ? 0 : 3)];
                    if (b < 4 && i == 0) for (int a = 0; a < 4; a++) t[0, a, b]++;
                    else if (b < 4 && last < 4) t[i, last, b]++;
                    last = b;
                }
            }
            foreach (var (id, forward) in home.Sequences)
                foreach (bool reverse in new[] { false, true })
                {
                    var s = reverse ? ReverseComplement(forward) : forward;
                    var genes = home.All.Where(g => g.SeqId == id && g.Reverse == reverse && !g.Partial).Select(g => reverse ? Flip(g.Exons, s.Length) : g.Exons).ToList();
                    var starts = genes.Select(g => g[0].Start).ToHashSet();
                    foreach (int at in starts) Count(real, s, at);
                    bool Atg(int i) => i + 2 < s.Length && s[i] == 0 && s[i + 1] == 3 && s[i + 2] == 2;
                    if (insideOnly) { foreach (var g in genes) foreach (var e in g) for (int i = Math.Max(e.Start, g[0].Start + 60); i < e.End - 2; i++) if (Atg(i) && !starts.Contains(i)) Count(other, s, i); }
                    else for (int i = 0; i < s.Length - 2; i++) if (Atg(i) && !starts.Contains(i)) Count(other, s, i);
                }
            var chain = new double[places, 4, 4];
            for (int i = 0; i < places; i++)
                for (int a = 0; a < 4; a++)
                {
                    double sum1 = 0, sum0 = 0;
                    for (int b = 0; b < 4; b++) { sum1 += real[i, a, b] + 0.5; sum0 += other[i, a, b] + 0.5; }
                    for (int b = 0; b < 4; b++) chain[i, a, b] = Math.Log((real[i, a, b] + 0.5) / sum1 / ((other[i, a, b] + 0.5) / sum0));
                }
            return chain;
        }

        var tests = ready[1..];
        var strands = tests.Select(t => KeptStrands(t.Genome, source, cuts)).ToArray();
        (double[] Exact, double[] Extra, int[] Hidden) Judge(string name, double[,,]? chain, double[] p, bool redo)
        {
            double[] exact = new double[tests.Length], extra = new double[tests.Length]; int[] hidden = new int[tests.Length];
            for (int t = 0; t < tests.Length; t++)
            {
                var (genome, own) = tests[t];
                var model = Build(own, chain, p);
                var calls = DecodeGenome(strands[t], model, settle: redo).Kept;
                var outcomes = Classify(genome, calls);
                var byStrand = strands[t].ToDictionary(s => (s.Id, s.Reverse));
                var calledOn = calls.ToLookup(c => c.SeqId);
                int wrong = calls.AsParallel().Count(c => TruthOf(new Annotated("", c.SeqId, c.Reverse, c.Exons, false, ""), byStrand[(c.SeqId, c.Reverse)], model) is var own1 && (own1.Reason is not null || Math.Abs(own1.Total - c.Score) > 1e-5));
                int crossing = calledOn.Sum(g => { var o = g.OrderBy(c => c.Exons[0].Start).ToList(); return o.Zip(o.Skip(1)).Count(x => x.First.Exons[^1].End > x.Second.Exons[0].Start); });
                exact[t] = 100.0 * outcomes.Count(o => o.Class == "exact") / outcomes.Count;
                extra[t] = 100.0 * calls.AsParallel().Count(c => !genome.All.Any(g => g.SeqId == c.SeqId && g.Reverse == c.Reverse && g.Exons[0].Start < c.Exons[^1].End && g.Exons[^1].End > c.Exons[0].Start && Shared(g.Exons, c.Exons) > 0)) / calls.Count;
                hidden[t] = outcomes.AsParallel().Count(o => o.Class.StartsWith("missed") && !o.Gene.Partial && TruthOf(o.Gene, byStrand[(o.Gene.SeqId, o.Gene.Reverse)], model) is { Reason: null, Total: > 0 }
                    && !calledOn[o.Gene.SeqId].Any(c => c.Exons[0].Start < o.Gene.Exons[^1].End && c.Exons[^1].End > o.Gene.Exons[0].Start));
                Log($"   {name,-34} {genome.Label,-24} exact {exact[t],5:F2}%, missed {100.0 * outcomes.Count(o => o.Class.StartsWith("missed")) / outcomes.Count,5:F2}%, start wrong {100.0 * outcomes.Count(o => o.Class == "start wrong") / outcomes.Count,5:F2}%, " +
                    $"extra {extra[t],5:F2}% of {calls.Count:N0} calls, hidden {hidden[t]}{(wrong + crossing > 0 ? $"  <-- VOID: {wrong} scores wrong, {crossing} calls overlap" : "")}");
            }
            return (exact, extra, hidden);
        }

        double[] p5 = Tune("5, as in --genome", null, false, [2, 1, 0], [3, 4, 3, 2]).P;
        var before = Judge("5 as in --genome", null, p5, false);
        var last = before; double[] settings = p5; double[,,]? starter = null; bool redo = false;
        bool Gains((double[] Exact, double[] Extra, int[] Hidden) now, double extraRise)
        {
            var change = now.Exact.Zip(last.Exact, (a, b) => a - b).ToArray();
            return change.Count(c => c >= 1.0) >= 2 && change.All(c => c >= -0.5) && now.Extra.Zip(last.Extra, (a, b) => a - b).All(c => c <= extraRise);
        }

        var a = Judge("A freed stretches decoded again", null, p5, true);
        bool keepA = a.Hidden.Zip(last.Hidden).All(h => h.First <= 0.2 * h.Second) && a.Exact.Zip(last.Exact).All(e => e.First >= e.Second) && a.Extra.Zip(last.Extra).All(e => e.First - e.Second <= 1.0);
        Log($"A: {(keepA ? "KEPT" : "not kept")}");
        if (keepA)
        {
            redo = true; last = a;
            settings = Tune("A", null, true, [2, 1, 0], IndexOf(p5)).P;
            if (!settings.SequenceEqual(p5)) last = Judge("A, tuned again", null, settings, true);
        }

        var candidates = new[] { false, true }.Select(inside => { var chain = ChainAgainst(inside); return (Inside: inside, Chain: chain, Tuned: Tune($"B, against {(inside ? "ATGs inside genes" : "every ATG")}", chain, redo, [1, 2, 0], IndexOf(settings))); }).ToList();
        var chosen = candidates.MaxBy(c => c.Tuned.F);
        var b = Judge($"B 30-base chain, {(chosen.Inside ? "inside ATGs" : "every ATG")}", chosen.Chain, chosen.Tuned.P, redo);
        bool keepB = Gains(b, double.PositiveInfinity);
        Log($"B: {(keepB ? "KEPT" : "not kept")}");
        if (keepB) (last, settings, starter) = (b, chosen.Tuned.P, chosen.Chain);

        int[] at0 = IndexOf(settings);
        int[] From(int codon, int cost) { int[] i = [.. at0]; i[3] = codon; i[1] = Math.Min(axes[1].Length - 1, at0[1] + cost); return i; }
        var c = Tune("C, a bonus per codon", starter, redo, [3, 1, 2, 0], at0, From(4, 1), From(6, 2));
        if (c.P[3] == 0) Log("C: not kept, the training genome wants no bonus");
        else
        {
            var judged = Judge("C bonus per codon", starter, c.P, redo);
            bool keepC = Gains(judged, 2.0);
            Log($"C: {(keepC ? "KEPT" : "not kept")}");
            if (keepC) last = judged;
        }
        Log($"kept: {string.Join(", ", new[] { keepA ? "A" : "", keepB ? "B" : "" }.Where(x => x.Length > 0))}; exact genes against arm 5: " + string.Join(" / ", last.Exact.Zip(before.Exact, (x, y) => $"{x:F2}% ({x - y:+0.00;-0.00})")));
    }

    var homeStrands = KeptStrands(home, source, sourceCuts);
    var homeTables = (source.SelfHexamerTable, source.SelfCodonTable);
    var looseCuts = CutsOf(source, 0.99);
    var homeLoose = KeptStrands(home, source, looseCuts);

    // --coding: the same arm 5 + A, scored two ways. Mode 0 is as built, every in-frame hexamer summed at stride 3, so each interior codon's
    // own marginal is counted twice; mode 1 is the first-order chain over codons, the same hexamers less each interior codon's log-odds.
    // The coding weight is re-tuned per mode on the training genome alone, since the chain form's scale is about half the other's, and the
    // decoder is checked against the independent scorer in every arm. Mode 0 must reproduce arm A's exact genes or the run is void.
    void CodingArms()
    {
        foreach (int mode in (int[])[0, 1])
        {
            codingMode = mode;
            grid[0] = mode == 0 ? [0.15, 0.25, 0.35, 0.5, 0.7, 1, 1.4] : [0.25, 0.35, 0.5, 0.7, 1, 1.4, 2];
            var p = TuneArm($"coding mode {mode}", homeLoose, homeTables, true, true, true, [3, 4, 3]);
            foreach (var (genome, own) in ready[1..])
            {
                var strands = KeptStrands(genome, source, looseCuts);
                var calls = DecodeGenome(strands, Make((own.SelfHexamerTable, own.SelfCodonTable), true, true, p), genome.All, true).Kept;
                var outcomes = Classify(genome, calls);
                double n = outcomes.Count;
                int Count(string c) => outcomes.Count(o => o.Class == c);
                Log($"   mode {mode} {genome.Label,-24} {Summary(genome, calls, outcomes).Text}");
                Log($"      merged {Count("merged with a neighbour") / n:P2}, split {Count("split") / n:P2}, start wrong {Count("start wrong") / n:P2}, inside wrong {Count("both ends right, inside wrong") / n:P2}");
            }
        }
    }
    // --retune (2026-12-30, the author: the extra-call rule is not binding, retune the price on more genomes): the coding weight, the price of
    // a gene and the site bonus are tuned under the chain score on the three longest chromosomes of each of three Sordariomycetes -- the
    // training genome, its pair and Trichoderma -- by mean exact-gene F1, which is what trades exact genes against junk now that the rule is
    // lifted. Judged on the genomes nobody tuned on. Fixed before the run; --price applies a pick from the other batch instead of tuning.
    // Each judge also gets arms 6 and 7 (the genome's own annotated coding table, its own annotated splice sites), which re-measure under the
    // chain score the cap on what any better model of a gene's surroundings could buy.
    string[] tuningLabels = ["Podospora bellae-mahoneyi", "Podospora pseudocomata", "Trichoderma semiorbis"];
    void Retune()
    {
        codingMode = 1;
        grid[0] = [0.25, 0.35, 0.5, 0.7, 1, 1.4, 2];
        var tuning = ready.Where(r => tuningLabels.Contains(r.Genome.Label)).ToArray();
        var judges = ready.Where(r => !tuningLabels.Contains(r.Genome.Label)).ToArray();
        (double Weight, double Cost, double Bonus) p;
        if (args.FirstOrDefault(a => a.StartsWith("--price=", StringComparison.Ordinal)) is { } given)
        {
            var f = given["--price=".Length..].Split(',').Select(x => double.Parse(x, CultureInfo.InvariantCulture)).ToArray();
            p = (f[0], f[1], f[2]);
            Log($"price given, nothing tuned here: coding weight {p.Weight}, gene cost {p.Cost}, site bonus {p.Bonus}");
        }
        else
        {
            var sets = tuning.Select(t =>
            {
                var ids = t.Genome.Sequences.OrderByDescending(s => s.Value.Length).Take(3).Select(s => s.Key).ToHashSet();
                return (Part: KeptStrands(t.Genome, source, looseCuts).Where(s => ids.Contains(s.Id)).ToList(),
                    Sub: new Genome { Label = t.Genome.Label, All = [.. t.Genome.All.Where(x => ids.Contains(x.SeqId))] },
                    Tables: (t.Model.SelfHexamerTable, t.Model.SelfCodonTable));
            }).ToList();
            Log($"tuning on {string.Join(", ", sets.Select(s => $"{s.Sub.Label} ({s.Sub.All.Count:N0} genes)"))}");
            var seen = new Dictionary<(int, int, int), double>();
            double Try(int[] i)
            {
                if (seen.TryGetValue((i[0], i[1], i[2]), out double known)) return known;
                double total = 0;
                foreach (var s in sets)
                {
                    var calls = DecodeGenome(s.Part, Make(s.Tables, true, true, (grid[0][i[0]], grid[1][i[1]], grid[2][i[2]]))).Kept;
                    total += calls.Count == 0 ? 0 : Summary(s.Sub, calls, Classify(s.Sub, calls)).F;
                }
                return seen[(i[0], i[1], i[2])] = total / sets.Count;
            }
            int[] at = [2, 3, 3];
            for (int round = 0; round < 2; round++)
                foreach (int axis in new[] { 2, 1, 0 })
                    foreach (int direction in new[] { 1, -1 })
                        while (at[axis] + direction >= 0 && at[axis] + direction < grid[axis].Length)
                        {
                            int[] next = [.. at]; next[axis] += direction;
                            if (Try(next) <= Try(at)) break;
                            at = next;
                        }
            p = (grid[0][at[0]], grid[1][at[1]], grid[2][at[2]]);
            Log($"POOLED PICK: coding weight {p.Weight}, gene cost {p.Cost}, site bonus {p.Bonus} ({seen.Count} tried, mean F1 {Try(at):F4})");
        }
        foreach (var (genome, own) in ready[1..])
        {
            bool tunedOn = tuningLabels.Contains(genome.Label);
            if (args.Contains("--flip"))
            {
                var lengths = genome.Sequences.ToDictionary(x => x.Key, x => x.Value.Length);
                foreach (var id in genome.Sequences.Keys.ToList()) genome.Sequences[id] = ReverseComplement(genome.Sequences[id]);
                genome.All = [.. genome.All.Select(a => a with { Reverse = !a.Reverse, Exons = Flip(a.Exons, lengths[a.SeqId]) })];
                Log($"   MIRRORED {genome.Label}: {lengths.Count} sequences reverse-complemented, {genome.All.Count:N0} genes moved to the other strand");
            }
            var strands = KeptStrands(genome, source, looseCuts);
            var calls = DecodeGenome(strands, Make((own.SelfHexamerTable, own.SelfCodonTable), true, true, p), genome.All, true).Kept;
            var outcomes = Classify(genome, calls);
            double n = outcomes.Count;
            int Count(string c) => outcomes.Count(o => o.Class == c);
            Log($"   {(tunedOn ? "tuned-on" : "JUDGE  ")} {genome.Label,-24} {Summary(genome, calls, outcomes).Text}");
            Log($"      merged {Count("merged with a neighbour") / n:P2}, split {Count("split") / n:P2}, start wrong {Count("start wrong") / n:P2}, inside wrong {Count("both ends right, inside wrong") / n:P2}");
            if (args.Contains("--strand"))
            {
                var plus = outcomes.Where(o => !o.Gene.Reverse).ToList(); var minus = outcomes.Where(o => o.Gene.Reverse).ToList();
                string Row(string name, List<Outcome> g)
                {
                    double m = g.Count; int C(string c) => g.Count(o => o.Class == c);
                    return $"      {name} {g.Count,6:N0} genes: exact {C("exact") / m:P1}, missed {g.Count(o => o.Class.StartsWith("missed")) / m:P1}, merged {C("merged with a neighbour") / m:P1}, " +
                        $"split {C("split") / m:P1}, start wrong {C("start wrong") / m:P1}, stop wrong {C("stop wrong") / m:P1}, inside wrong {C("both ends right, inside wrong") / m:P1}";
                }
                Log(Row("+", plus)); Log(Row("-", minus));
                double pe = plus.Count(o => o.Class == "exact") / (double)plus.Count, me = minus.Count(o => o.Class == "exact") / (double)minus.Count;
                double se = Math.Sqrt(pe * (1 - pe) / plus.Count + me * (1 - me) / minus.Count);
                Log($"      exact, + minus -: {(pe - me) * 100:+0.0;-0.0} points (95% interval {(pe - me - 1.96 * se) * 100:+0.0;-0.0} to {(pe - me + 1.96 * se) * 100:+0.0;-0.0}; genes treated as independent)");
                foreach (var (label, lo, hi) in new[] { ("1 exon", 1, 1), ("2-3 exons", 2, 3), ("4+ exons", 4, int.MaxValue) })
                {
                    var a = plus.Where(o => o.Gene.Exons.Length >= lo && o.Gene.Exons.Length <= hi).ToList(); var b = minus.Where(o => o.Gene.Exons.Length >= lo && o.Gene.Exons.Length <= hi).ToList();
                    Log($"         {label,-10} +: {a.Count,5:N0} genes, exact {a.Count(x => x.Class == "exact") / (double)a.Count:P1}   -: {b.Count,5:N0} genes, exact {b.Count(x => x.Class == "exact") / (double)b.Count:P1}");
                }
                var genesBy = genome.All.ToLookup(x => (x.SeqId, x.Reverse));
                int Extra(IEnumerable<Called> cs) => cs.Count(c => !genesBy[(c.SeqId, c.Reverse)].Any(x => Shared(x.Exons, c.Exons) > 0));
                var callPlus = calls.Where(c => !c.Reverse).ToList(); var callMinus = calls.Where(c => c.Reverse).ToList();
                Log($"      calls +: {callPlus.Count,6:N0}, {Extra(callPlus) / (double)callPlus.Count:P1} on no annotated gene   -: {callMinus.Count,6:N0}, {Extra(callMinus) / (double)callMinus.Count:P1} on no annotated gene");
            }
            if (tunedOn) continue;
            // The caps: what the genome's own annotation would be worth, under the chain score, to the coding table and to the splice sites.
            var six = DecodeGenome(strands, Make((own.AnnotatedHexamerTable, own.CodonTable), true, true, p), null, true).Kept;
            Log($"      cap 6, its own annotated coding table   {Summary(genome, six, Classify(genome, six)).Text}");
            var ownCuts = CutsOf(own, 0.99);
            var seven = DecodeGenome(KeptStrands(genome, own, ownCuts), Make((own.SelfHexamerTable, own.SelfCodonTable), true, true, p), null, true).Kept;
            Log($"      cap 7, its own annotated splice sites    {Summary(genome, seven, Classify(genome, seven)).Text}");
            if (args.Contains("--sites")) SiteSplit(genome, own, p, outcomes, ownCuts);
        }
    }
    // --sites (2026-12-30, the author: which site carries arm 7's +2.7 points, the donor or the acceptor). Arm 7 swapped both site models and
    // both 99%-recall cut-offs for the genome's own. Here the donor and the acceptor are taken one at a time, each with the source's cut-offs
    // and again with the genome's own, because the filter decides how many candidates the decoder sees. Also one arm the card did not ask
    // for, the source's models under the genome's own cut-offs, so that "the cut-offs" is a measured factor and not a leftover. Same pooled
    // pick as every other arm (--price=0.5,10,3), nothing tuned. Rule fixed before the run: a site carries the gain if its arm alone reaches
    // >= +1.3 points of exact genes on both P. oryzae and A. fumigatus; if neither does, the effect is an interaction or the cut-offs.
    void SiteSplit(Genome genome, Trained own, (double Weight, double Cost, double Bonus) p, List<Outcome> noSwap, (double Donor, double Acceptor) ownCuts)
    {
        double Exact(List<Outcome> o) => o.Count(x => x.Class == "exact") / (double)o.Count;
        void Report(string name, List<Strand> strands)
        {
            var kept = DecodeGenome(strands, Make((own.SelfHexamerTable, own.SelfCodonTable), true, true, p), null, true).Kept;
            var o = Classify(genome, kept);
            double n = o.Count;
            int Count(string c) => o.Count(x => x.Class == c);
            Log($"      {name,-46} {Summary(genome, kept, o).Text}");
            Log($"         exact {(Exact(o) - Exact(noSwap)) * 100:+0.0;-0.0;0.0} points against no swap; merged {Count("merged with a neighbour") / n:P2}, " +
                $"split {Count("split") / n:P2}, start wrong {Count("start wrong") / n:P2}, inside wrong {Count("both ends right, inside wrong") / n:P2}");
        }
        List<Strand> Cut(List<Strand> raw, (double Donor, double Acceptor) c) => [.. raw.AsParallel().AsOrdered().Select(s => Keep(s, c.Donor, c.Acceptor))];
        Trained Mixed(Trained donor, Trained acceptor) => new()
        {
            Label = $"{donor.Label} donor + {acceptor.Label} acceptor", Background = acceptor.Background, DonorPwm = donor.DonorPwm,
            AcceptorPwm = acceptor.AcceptorPwm, Donor = donor.Donor, Acceptor = acceptor.Acceptor,
        };
        Log($"      site split: source cut-offs {looseCuts.Donor:F1} / {looseCuts.Acceptor:F1}, own cut-offs {ownCuts.Donor:F1} / {ownCuts.Acceptor:F1}");
        Report("cut-offs only: source models, own cut-offs", Cut(ScoreStrands(genome, source), ownCuts));
        var ownDonor = ScoreStrands(genome, Mixed(own, source));
        Report("7a own donor, source acceptor, source cut-offs", Cut(ownDonor, looseCuts));
        Report("7a own donor, source acceptor, own cut-offs", Cut(ownDonor, ownCuts));
        var ownAcceptor = ScoreStrands(genome, Mixed(source, own));
        Report("7b source donor, own acceptor, source cut-offs", Cut(ownAcceptor, looseCuts));
        Report("7b source donor, own acceptor, own cut-offs", Cut(ownAcceptor, ownCuts));
    }
    if (args.Contains("--retune")) { Retune(); return; }
    if (coding) { CodingArms(); return; }
    if (again && once) codingMode = 1;

    var p1 = again ? default : TuneArm("1 as in the joiner", homeStrands, homeTables, false, false, false, [3, 3, 0]);
    var p2 = again ? default : TuneArm("2 + site bonus", homeStrands, homeTables, false, false, true, [3, 3, 2]);
    var p3 = again ? default : TuneArm("3 + start model", homeStrands, homeTables, true, false, true, [3, 4, 2]);
    var p4 = again ? default : TuneArm("4 + intron lengths", homeStrands, homeTables, true, true, true, [3, 4, 3]);
    var p5 = TuneArm("5 + sites at the 99% cut-off", homeLoose, homeTables, true, true, true, [3, 4, 3]);

    var csv = new List<string> { "genome,gene,seq,strand,start,end,exons,cds_bases,partial,product,class,reason,coding_per_codon,masked,true_score,called_score" };
    // Every annotated gene and every call with its exons, for the checks that need the sequences themselves (shared/GeneStructures.cs).
    var structures = new List<string> { "genome\tkind\tseq\tstrand\texons\tclass\treason\tpartial\tproduct\tname\tscore\tcoding\tsites\tstart" };
    string ExonText((int Start, int End)[] exons) => string.Join(";", exons.Select(e => $"{e.Start}-{e.End}"));
    for (int index = 1; index < ready.Length; index++)
    {
        var (genome, own) = ready[index];
        Log("");
        Log($"==== {genome.Label}");
        void Arm(string name, List<Strand> on, DecoderModel model)
        {
            if (again) return;
            var called = DecodeGenome(on, model).Kept;
            Log($"   {name,-46} {Summary(genome, called, Classify(genome, called)).Text}");
        }
        var ownTables = (own.SelfHexamerTable, own.SelfCodonTable);
        var first = KeptStrands(genome, source, sourceCuts);
        Arm("1 as in the joiner", first, Make(ownTables, false, false, p1));
        Arm("2 + site bonus", first, Make(ownTables, false, false, p2));
        Arm("3 + start model", first, Make(ownTables, true, false, p3));
        Arm("4 + intron lengths", first, Make(ownTables, true, true, p4));
        var strands = KeptStrands(genome, source, looseCuts);
        var main = Make(ownTables, true, true, p5);
        var (calls, dropped) = DecodeGenome(strands, main, genome.All, again);
        var outcomes = Classify(genome, calls);
        Log($"   {"5 + sites at the 99% cut-off",-46} {Summary(genome, calls, outcomes).Text}");
        Arm("6 = 5 + coding table from its own annotation", strands, Make((own.AnnotatedHexamerTable, own.CodonTable), true, true, p5));
        Arm("7 = 5 + splice sites from its own annotation", KeptStrands(genome, own, CutsOf(own, 0.99)), Make(ownTables, true, true, p5));

        // Why: the annotated structure under the same rules as the calls.
        var byStrand = strands.ToDictionary(s => (s.Id, s.Reverse));
        var droppedAt = dropped.ToLookup(c => (c.SeqId, c.Reverse, c.Exons[0].Start, c.Exons[^1].End));
        Parallel.ForEach(outcomes, o =>
        {
            var gene = o.Gene; var s = byStrand[(gene.SeqId, gene.Reverse)]; var exons = gene.Reverse ? Flip(gene.Exons, s.Bases.Length) : gene.Exons;
            var cds = exons.SelectMany(e => s.Bases[e.Start..e.End]).ToArray();
            double coding = 0; for (int i = 0; i + 6 <= cds.Length - 3; i += 3) if (KmerAt(cds, i, 6) is int h and >= 0) coding += own.SelfHexamerTable[h];
            o.PerCodon = coding / Math.Max(1, cds.Length / 3 - 2);
            var m = genome.Masked[gene.SeqId]; o.Masked = gene.Exons.Sum(e => (double)m[e.End] - m[e.Start]) / gene.Bases;
            if (o.Class == "exact") return;
            o.Truth = TruthOf(gene, s, main);
            o.Reason = gene.Partial ? "annotated as partial" : o.Truth.Reason ?? (o.Truth.Total <= 0 ? "scores under zero: not worth calling"
                : droppedAt[(gene.SeqId, gene.Reverse, gene.Exons[0].Start, gene.Exons[^1].End)].Any(c => c.Exons.SequenceEqual(gene.Exons)) ? "called, then lost to the other strand" : "outscored by another reading");
        });
        double Median(IEnumerable<double> v) { var a = v.Order().ToArray(); return a.Length == 0 ? double.NaN : a[a.Length / 2]; }
        bool Unnamed(Annotated a) => a.Product.Length == 0 || a.Product.Contains("hypothetical", StringComparison.OrdinalIgnoreCase) || a.Product.Contains("uncharacterized", StringComparison.OrdinalIgnoreCase) || a.Product.Contains("unnamed", StringComparison.OrdinalIgnoreCase);
        Log("   What happens to each gene (arm 5): share; median CDS bases, exons, coding score a codon, masked; no known function");
        foreach (var c in outcomes.GroupBy(o => o.Class).OrderByDescending(c => c.Count()))
            Log($"      {c.Key,-30} {c.Count() / (double)outcomes.Count,6:P1}  {Median(c.Select(o => (double)o.Gene.Bases)),6:F0} {Median(c.Select(o => (double)o.Gene.Exons.Length)),3:F0} {Median(c.Select(o => o.PerCodon)),6:F2}  {c.Average(o => o.Masked),5:P0}  {c.Count(o => Unnamed(o.Gene)) / (double)c.Count(),5:P0}");
        Log("   Why the genes that aren't exact aren't:");
        foreach (var c in outcomes.Where(o => o.Class != "exact").GroupBy(o => o.Reason).OrderByDescending(c => c.Count()))
            Log($"      {c.Key,-46} {c.Count() / (double)outcomes.Count,6:P1} of all genes ({c.Count():N0}); of these missed {c.Count(o => o.Class.StartsWith("missed")) / (double)c.Count():P0}");
        void Bins(string name, Func<Outcome, int> bin, string[] names)
        {
            Log($"   By {name}: genes, exact, missed");
            foreach (var b in outcomes.GroupBy(bin).OrderBy(b => b.Key))
                Log($"      {names[b.Key],-14} {b.Count(),6:N0}  {b.Count(o => o.Class == "exact") / (double)b.Count(),6:P1}  {b.Count(o => o.Class.StartsWith("missed")) / (double)b.Count(),6:P1}");
        }
        static int At(double v, params double[] edges) => edges.Count(e => v >= e);
        Bins("exons", o => At(o.Gene.Exons.Length, 2, 3, 4, 6, 10), ["1", "2", "3", "4-5", "6-9", "10+"]);
        Bins("CDS length (aa)", o => At(o.Gene.Bases / 3.0, 100, 200, 300, 500, 1000), ["<100", "100-199", "200-299", "300-499", "500-999", "1000+"]);
        Bins("coding score a codon", o => At(o.PerCodon, 0, 0.1, 0.2, 0.3), ["<0", "0-0.1", "0.1-0.2", "0.2-0.3", "0.3+"]);
        Bins("name", o => Unnamed(o.Gene) ? 0 : 1, ["no function", "named"]);

        // Where the annotated structure lost to another reading of the same gene, which part of the score decided it?
        var lost = outcomes.Where(o => o.Reason == "outscored by another reading" && o.Best is not null && !o.Class.StartsWith("merged") && o.Class != "split")
            .Select(o => (o, Called: TruthOf(new Annotated("", o.Best!.SeqId, o.Best.Reverse, o.Best.Exons, false, ""), byStrand[(o.Best.SeqId, o.Best.Reverse)], main))).ToList();
        if (lost.Count > 0)
            Log($"   Outscored, one call against one gene ({lost.Count:N0}): median margin {Median(lost.Select(x => x.Called.Total - x.o.Truth!.Total)):F1}; mean difference called - true: coding {lost.Average(x => x.Called.Coding - x.o.Truth!.Coding):+0.0;-0.0}, " +
                $"sites {lost.Average(x => x.Called.Sites - x.o.Truth!.Sites):+0.0;-0.0}, start {lost.Average(x => x.Called.Start - x.o.Truth!.Start):+0.0;-0.0}; called has fewer exons {lost.Count(x => x.o.Best!.Exons.Length < x.o.Gene.Exons.Length) / (double)lost.Count:P0}, as many {lost.Count(x => x.o.Best!.Exons.Length == x.o.Gene.Exons.Length) / (double)lost.Count:P0}, more {lost.Count(x => x.o.Best!.Exons.Length > x.o.Gene.Exons.Length) / (double)lost.Count:P0}");

        // The introns, one by one.
        var introns = new List<(string Status, int Length, double Weakest)>();
        var cuts = calls.SelectMany(c => c.Exons.Zip(c.Exons.Skip(1), (a, b) => (c.SeqId, c.Reverse, a.End, b.Start))).ToHashSet();
        var lefts = cuts.Select(c => (c.SeqId, c.Reverse, c.End)).ToHashSet(); var rights = cuts.Select(c => (c.SeqId, c.Reverse, c.Start)).ToHashSet();
        foreach (var o in outcomes)
            foreach (var (a, b) in o.Gene.Exons.Zip(o.Gene.Exons.Skip(1), (a, b) => (a.End, b.Start)))
            {
                var g = o.Gene; var s = byStrand[(g.SeqId, g.Reverse)]; int n = s.Bases.Length;
                int d = Array.BinarySearch(s.Donors, g.Reverse ? n - b : a), c = Array.BinarySearch(s.Acceptors, g.Reverse ? n - a : b);
                bool left = lefts.Contains((g.SeqId, g.Reverse, a)), right = rights.Contains((g.SeqId, g.Reverse, b)), donorRight = g.Reverse ? right : left, acceptorRight = g.Reverse ? left : right;
                string status = cuts.Contains((g.SeqId, g.Reverse, a, b)) ? "found" : d < 0 || c < 0 ? (IsGt(s.Bases, g.Reverse ? n - b : a) && IsAg(s.Bases, (g.Reverse ? n - a : b) - 2) ? "site filtered out" : "not GT..AG") : o.Best is null ? "gene not found"
                    : o.Best.Exons.Any(e => e.Start <= a && e.End >= b) ? "read through as coding" : donorRight ? "acceptor wrong" : acceptorRight ? "donor wrong"
                    : b <= o.Best.Exons[0].Start || a >= o.Best.Exons[^1].End ? "outside the called gene" : "other";
                introns.Add((status, b - a, d < 0 || c < 0 ? double.NaN : Math.Min(s.DonorScores[d], s.AcceptorScores[c])));
            }
        double typical = Median(introns.Where(i => i.Status == "found").Select(i => i.Weakest));
        Log($"   Introns ({introns.Count:N0}): share, median length, length a multiple of 3, median score of the weaker site");
        foreach (var i in introns.GroupBy(i => i.Status).OrderByDescending(i => i.Count()))
            Log($"      {i.Key,-26} {i.Count() / (double)introns.Count,6:P1}  {Median(i.Select(x => (double)x.Length)),5:F0}  {i.Count(x => x.Length % 3 == 0) / (double)i.Count(),4:P0}  {Median(i.Select(x => x.Weakest)),6:F1}");
        var real = introns.Select(i => i.Length).ToArray();
        int inExon = 0; var exonLookup = genome.All.ToLookup(x => (x.SeqId, x.Reverse));
        foreach (var (id, reverse, a, b) in cuts) if (exonLookup[(id, reverse)].Any(x => x.Exons.Any(e => e.Start <= a && e.End >= b))) inExon++;
        Log($"      called introns {cuts.Count:N0}: right {introns.Count(i => i.Status == "found") / (double)cuts.Count:P1}, cut out of an annotated exon {inExon / (double)cuts.Count:P1}");

        // The calls on no annotated gene, and the start error where only the start is wrong.
        var loose = calls.Where(c => !exonLookup[(c.SeqId, c.Reverse)].Any(x => Shared(x.Exons, c.Exons) > 0)).ToList();
        Log($"   Calls on no annotated gene ({loose.Count:N0}): median {Median(loose.Select(c => c.Exons.Sum(e => (double)e.End - e.Start))):F0} CDS bases, score {Median(loose.Select(c => c.Score)):F0} against {Median(calls.Except(loose).Select(c => c.Score)):F0} for the rest; opposite an annotated gene {loose.Count(c => exonLookup[(c.SeqId, !c.Reverse)].Any(x => Shared(x.Exons, c.Exons) > 0)) / (double)Math.Max(1, loose.Count):P0}");
        var moved = outcomes.Where(o => o.Class == "start wrong").Select(o => o.Gene.Reverse ? o.Best!.Exons[^1].End - o.Gene.Exons[^1].End : o.Gene.Exons[0].Start - o.Best!.Exons[0].Start).ToList();
        Log($"   Start wrong ({moved.Count:N0}): called too early {moved.Count(m => m > 0) / (double)Math.Max(1, moved.Count):P0}, median distance {Median(moved.Select(m => (double)Math.Abs(m))):F0} nt");
        csv.AddRange(outcomes.Select(o => string.Create(CultureInfo.InvariantCulture, $"{genome.Label},{o.Gene.Name.Replace(',', ' ')},{o.Gene.SeqId},{(o.Gene.Reverse ? '-' : '+')},{o.Gene.Exons[0].Start},{o.Gene.Exons[^1].End},{o.Gene.Exons.Length},{o.Gene.Bases},{o.Gene.Partial},\"{o.Gene.Product}\",{o.Class.Replace(',', ';')},{o.Reason},{o.PerCodon:F3},{o.Masked:F2},{o.Truth?.Total:F1},{o.Best?.Score:F1}")));
        static string Parts(ChainScore s) => s.Reason is not null ? "\t\t\t" : string.Create(CultureInfo.InvariantCulture, $"{s.Total:F2}\t{s.Coding:F2}\t{s.Sites:F2}\t{s.Start:F2}");
        structures.AddRange(outcomes.Select(o => $"{genome.Label}\tannotated\t{o.Gene.SeqId}\t{(o.Gene.Reverse ? '-' : '+')}\t{ExonText(o.Gene.Exons)}\t{o.Class}\t{o.Reason}\t{o.Gene.Partial}\t{o.Gene.Product.Replace('\t', ' ')}\t{o.Gene.Name}\t{Parts(TruthOf(o.Gene, byStrand[(o.Gene.SeqId, o.Gene.Reverse)], main))}"));
        var extra = loose.ToHashSet();
        structures.AddRange(dropped.Select(c => $"{genome.Label}\tdropped\t{c.SeqId}\t{(c.Reverse ? '-' : '+')}\t{ExonText(c.Exons)}\tlost to the other strand\t\tFalse\t\t\t{Parts(TruthOf(new Annotated("", c.SeqId, c.Reverse, c.Exons, false, ""), byStrand[(c.SeqId, c.Reverse)], main))}"));
        structures.AddRange(calls.Select(c => $"{genome.Label}\tcalled\t{c.SeqId}\t{(c.Reverse ? '-' : '+')}\t{ExonText(c.Exons)}\t{(extra.Contains(c) ? "extra" : "on a gene")}\t{(exonLookup[(c.SeqId, !c.Reverse)].Any(x => Shared(x.Exons, c.Exons) > 0) ? "opposite a gene" : "")}\tFalse\t\t\t{Parts(TruthOf(new Annotated("", c.SeqId, c.Reverse, c.Exons, false, ""), byStrand[(c.SeqId, c.Reverse)], main))}"));
    }
    File.WriteAllLines(output, csv);
    File.WriteAllLines(Path.ChangeExtension(output, ".genes.tsv"), structures);
    Log($"wrote {output}");
    return;
}

var allRows = new List<Row>();
var header = "pair,test,trained_on,set,mode,table,w,chosen,genes,genes_all_sites_kept,genes_parsed,exact_genes,exact_share,introns,intron_sn,intron_sp," +
             "acceptor_first_share,exact_1_intron,exact_2_4,exact_5_9,exact_10_plus,donor_kept_share,acceptor_kept_share,candidates_per_kbp,branch";
void Write()
{
    Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(output))!);
    File.WriteAllLines(output, new[] { header }.Concat(allRows.Select(r => r.Csv())));
}
Trained Learn(string label, string prefix)
{
    var genome = Load(label, prefix);
    var tr = Prepare(genome);
    Train(genome, tr);
    genome.Sequences.Clear();
    return tr;
}
Dictionary<string, double> Tuned(List<Row> tune)
{
    var tuned = new Dictionary<string, double>();
    foreach (var table in unannotated ? new[] { "codon", "hexamer-self" } : ["zcurve", "codon", "codon-self", "hexamer", "hexamer-self"])
        tuned[table] = tune.Where(r => r.Mode == "kept" && r.Table == table).OrderByDescending(r => r.ExactShare).ThenByDescending(r => r.IntronSn).First().W;
    if (unannotated) tuned["hexamer-self-relative"] = tuned["hexamer-self"];
    return tuned;
}
if (distant)
{
    var learned = await Task.WhenAll(new[] { pairs[0].Item2, pairs[0].Item3 }.Concat(distantGenomes).Select(g => Task.Run(() => Learn(g.Item1, g.Item2))));
    foreach (var own in learned[2..])
    {
        var tune = Evaluate("distant", "tune", own, own);
        var tuned = Tuned(tune);
        foreach (var r in tune.Where(r => tuned.TryGetValue(r.Table, out double w) && r.W == w))
            Log($"== ceiling {r.Test} under its own annotation: {r.Table,-13} w={r.W}: introns Sn {r.IntronSn:P1} Sp {r.IntronSp:P1}, exact {r.ExactShare:P1} of {r.Genes:N0}");
        allRows.AddRange(tune);
    }
    foreach (var train in learned[..2])
    {
        var tune = Evaluate("distant", "tune", train, train);
        var tuned = Tuned(tune);
        allRows.AddRange(tune);
        foreach (var test in learned[2..])
        {
            var result = Evaluate("distant", "test", test, train, tuned);
            foreach (var r in result.Where(r => r.Table == "frame" || r.W == tuned[r.Table]))
            {
                r.Chosen = true;
                Log($"== {r.Test} (trained on {r.TrainedOn}) {r.Mode,-6} {r.Table,-21} w={r.W}: introns Sn {r.IntronSn:P1} Sp {r.IntronSp:P1}, exact {r.ExactShare:P1} of {r.Genes:N0}");
            }
            allRows.AddRange(result);
        }
    }
    var cases = allRows.Where(r => r.Set == "test" && r.Mode == "kept" && r.Table == "hexamer-self").ToList();
    Log($"Step B {(cases.Count == 4 && cases.All(r => r.IntronSn >= 0.5 && r.ExactShare >= 0.4) ? "PASSES" : "FAILS")}: hexamer-self at >= 50% of introns " +
        $"and >= 40% exact genes in {cases.Count(r => r.IntronSn >= 0.5 && r.ExactShare >= 0.4)} of {cases.Count} cases");
}
foreach (var (pair, (labelA, prefixA), (labelB, prefixB)) in distant ? [] : pairs)
{
    if (only is not null && !pair.Equals(only, StringComparison.OrdinalIgnoreCase)) continue;
    // Each genome is learned on its own, so the two can run together.
    var trained = await Task.WhenAll(Task.Run(() => Learn(labelA, prefixA)), Task.Run(() => Learn(labelB, prefixB)));
    GC.Collect();
    foreach (var (train, test) in new[] { (trained[0], trained[1]), (trained[1], trained[0]) })
    {
        var tune = Evaluate(pair, "tune", train, train);
        var tuned = Tuned(tune);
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
if (!distant) Log(branch || unannotated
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
    public double[] CodonTable = [], ZCurveTable = [], HexamerTable = [], SelfCodonTable = [], SelfHexamerTable = [], AnnotatedHexamerTable = [];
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
    public Dictionary<string, int[]> Masked = [];
    public List<Annotated> All = [];
}

// A gene as annotated, its longest isoform; exons ascending on the forward strand.
sealed record Annotated(string Name, string SeqId, bool Reverse, (int Start, int End)[] Exons, bool Partial, string Product)
{
    public int Bases => Exons.Sum(e => e.End - e.Start);
}

sealed record Called(string SeqId, bool Reverse, (int Start, int End)[] Exons, double Score);

// One way to read a call: its exons on the coding strand, the decoder's score, and its two forms of relative score, one number a relative.
sealed record Reading((int Start, int End)[] Exons, double Decoder, double[] Share, double[] Total);

sealed class Strand
{
    public string Id = "";
    public bool Reverse;
    public byte[] Bases = [];
    public int[] Donors = [], Acceptors = [];
    public double[] DonorScores = [], AcceptorScores = [];
}

sealed class Outcome
{
    public Annotated Gene = null!;
    public string Class = "", Reason = "";
    public Called? Best;
    public double PerCodon, Masked;
    public ChainScore? Truth;
}
