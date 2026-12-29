#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/EukaryoteFiles.cs
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Can the profile see where a eukaryotic gene begins and ends? (card 2026-12-23, the author: learn from the annotated eukaryotes and move
// to the TSS and the cleavage site.) Every eukaryote number so far was measured with the gene's two ends handed over: splice_join_check.cs
// scores sites only inside [G0, G1], the annotated first exon's start and last exon's end. This asks whether either end is marked in the
// sequence at all.
//
// Labels come from the GFF3, which is the only NCBI file that carries a transcript's own ends: the CDS file starts at the ATG and stops at
// the stop codon, so it labels no UTR. Per transcript the TSS is its exons' 5' end on its own strand and the cleavage site their 3' end;
// an end is a usable label only when the annotation actually placed it, which means a non-zero UTR on that side (otherwise the pipeline
// simply set the transcript end to the CDS end) and no start_range= or end_range= saying that end is incomplete. On Podospora
// bellae-mahoneyi that leaves 4,857 of 11,053 coding transcripts with a TSS and 4,655 with a cleavage site.
//
// Arms, fitted on one genome of a pair and judged on its relative, as the splice check does:
//   control       does coding start to the right (TSS) or stop to the left (cleavage)? The mean in-frame hexamer log-odds over the 300 nt
//                 on the coding side, and the best 300 nt window in the 1,200 beyond it, both taken as the best of the three frames. This
//                 is the confound to beat: an end sits where coding is about to begin, and detecting that is not finding a promoter.
//   motif         control plus a PWM over the window the signal is expected in (TATA-like at -40..-20 for the TSS, AATAAA-like at -40..-10
//                 for the cleavage site), learned from the training genome's own true ends by the same seed-then-rebuild bootstrap the
//                 branch point uses, plus the offset of its best hit.
//   composition   control plus the three Z-curve axes and CpG dinucleotide density, averaged over five bins from -500 to +500.
//   all           all of them.
// The coding model is bootstrapped from the genome being scored, not from its relative: self-training reads no annotation, so in
// deployment it would always be the target genome's own. DNA shape is left out on purpose - splice_twist_check.cs (2026-11-12) measured it
// at +0.002 AUC over a length-only control, and the question here is what the Z-curve profile carries.
//
// Two decoy sets, one decoy per label, so the statistic is paired: near, a position within +-1,000 nt of the true end (but past +-100), and
// far, a random position outside every annotated gene. Reported beside them: the share of ends whose best-scoring position in a +-2,000 nt
// scan lands within +-500 nt, which is what a future finder would get as a search window.
//
// Rules fixed before the run:
//   1. Sanity. AATAAA must sit within 40 nt of the true cleavage site far more often than at the near decoys, and the TATA-like hit must
//      likewise favour true TSSs. If neither signal appears above the decoy rate the labels or the parse are wrong and the run is void.
//   2. Consistency. The GFF's CDS extent must agree with the CDS file's for the same protein in over 99% of transcripts, or the two
//      annotations were not read the same way and the run is void.
//   3. Pass. On the near decoys, in both directions of a pair, the best arm must reach paired AUC >= 0.65 and beat control by >= 0.05.
//   4. Practical, reported not gated: >= 50% of ends with the best-scoring position within +-500 nt.
//
// 2026-12-29: two defects fixed. The TATA seed spelled ATATWAWR, and transcripts were grouped by protein accession, which merges no
// isoforms (Nelumbo has two proteins a gene). The features moved to prefix sums and the loops to all cores; the control and composition
// arms read neither fix on Podospora, which has one protein a gene, so there they must reproduce the 2026-12-23 numbers.
//
// Distant (2026-12-29, step B of the cross-species card): both Podospora models on two fungi of other orders. Rule 3 must hold in all four
// cases. An end with under 500 labels in a genome is untestable there, not failed. Run as: eukaryote_boundary_check.cs [output.csv] Distant
//
// Pwm, Score, Fit, Solve and Logit are copied from splice_join_check.cs rather than shared, so that script's six arms keep reproducing
// 2026-11-12 to four decimals. Run from the repo root with SEQUENCE_PLATFORM_DB set (the GFF is fetched once into the git-ignored corpus):
//   dotnet run -c Release scripts/platform-checks/eukaryote_boundary_check.cs [output.csv] [Podospora|Nelumbo]
var output = args.Length > 0 ? args[0] : null;
var only = args.Length > 1 ? args[1] : null;
const int slice = 2500, nearDecoy = 1000, nearFloor = 100, scanReach = 2000, scanStep = 10, practical = 500;
const int codingNear = 300, codingFar = 1200, tataWidth = 8, polyaWidth = 6, seed = 20261223;
const double aucBar = 0.65, controlMargin = 0.05, consistencyBar = 0.01;
int[] binFrom = [-500, -200, -50, 50, 200], binTo = [-200, -50, 50, 200, 500];
const int tracks = 4, bins = 5, controlFeatures = 2, motifFeatures = 2, compositionFeatures = tracks * bins;
var clock = Stopwatch.StartNew();
void Log(string message) => Console.WriteLine($"[{clock.Elapsed:hh\\:mm\\:ss}] {message}");

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

// ---- the two ends, and where each arm's features sit in one vector ---------------------------------------------------------------------
var ends = new[] { End.Tss, End.Cleavage };
static string Name(End end) => end == End.Tss ? "TSS" : "cleavage";

// ---- loading ---------------------------------------------------------------------------------------------------------------------------
// One genome's nuclear sequences in the 0-3 encoding (4 = anything else), and the transcripts the GFF places an end for.
async Task<Genome> LoadAsync(long id, string label)
{
    var files = await EukaryoteFiles.GetAsync(dataSource, id, label, m => Log($"   {m}"), withGff: true);
    if (files.Gff is null) throw new InvalidOperationException($"{label} has no GFF.");
    var organelle = new HashSet<string>(StringComparer.Ordinal);
    var transcripts = new Dictionary<string, Transcript>(StringComparer.Ordinal);
    var cdsOfProtein = new Dictionary<string, (string Record, int Lo, int Hi)>(StringComparer.Ordinal);
    using (var reader = EukaryoteFiles.Open(files.Gff))
    {
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] == '#') continue;
            var f = line.Split('\t');
            if (f.Length < 9) continue;
            string record = f[0], type = f[2], attributes = f[8];
            if (type == "region")
            {
                if (attributes.Contains("genome=mitochondrion", StringComparison.Ordinal) || attributes.Contains("genome=chloroplast", StringComparison.Ordinal)
                    || attributes.Contains("genome=plastid", StringComparison.Ordinal) || attributes.Contains("genome=apicoplast", StringComparison.Ordinal))
                    organelle.Add(record);
                continue;
            }
            if (type != "exon" && type != "CDS") continue;
            string? parent = Attribute(attributes, "Parent=");
            if (parent is null || !parent.StartsWith("rna-", StringComparison.Ordinal)) continue;
            int lo = int.Parse(f[3], CultureInfo.InvariantCulture) - 1, hi = int.Parse(f[4], CultureInfo.InvariantCulture);
            if (!transcripts.TryGetValue(parent, out var t))
                transcripts[parent] = t = new Transcript { Record = record, Reverse = f[6] == "-", Gene = GeneOf(attributes) ?? parent };
            if (type == "exon") { t.ExonLo = Math.Min(t.ExonLo, lo); t.ExonHi = Math.Max(t.ExonHi, hi); }
            else
            {
                t.CdsLo = Math.Min(t.CdsLo, lo); t.CdsHi = Math.Max(t.CdsHi, hi);
                if (Attribute(attributes, "protein_id=") is { } protein)
                {
                    t.Protein = protein;
                    var span = cdsOfProtein.TryGetValue(protein, out var s) ? s : (Record: record, Lo: int.MaxValue, Hi: -1);
                    cdsOfProtein[protein] = (record, Math.Min(span.Lo, lo), Math.Max(span.Hi, hi));
                }
            }
            // start_range= and end_range= mark an end the annotation could not place; partial= alone does not say which end.
            if (attributes.Contains("start_range=", StringComparison.Ordinal)) t.StartIncomplete = true;
            if (attributes.Contains("end_range=", StringComparison.Ordinal)) t.EndIncomplete = true;
        }
    }
    var kept = transcripts.Values.Where(t => t.CdsHi >= 0 && !organelle.Contains(t.Record)).ToList();
    // One transcript per gene, the longest, as NcbiGeneLayer keeps the longest isoform.
    var byGene = kept.GroupBy(t => (t.Record, t.Gene))
        .Select(g => g.MaxBy(t => t.ExonHi - t.ExonLo)!).ToList();

    var sequences = new Dictionary<string, byte[]>(StringComparer.Ordinal);
    var wanted = byGene.Select(t => t.Record).ToHashSet(StringComparer.Ordinal);
    using (var reader = EukaryoteFiles.Open(files.Fasta))
        foreach (var (recordId, _, sequence) in FastaReader.ReadRecordStreams(reader))
        {
            if (!wanted.Contains(recordId)) { sequence.ReadToEnd(); continue; }
            sequences[recordId] = Encode(sequence);
        }
    var genome = new Genome { Label = label, Sequences = sequences, Transcripts = byGene, Isoforms = kept, CdsOfProtein = cdsOfProtein, Files = files };
    Log($"{label}: {sequences.Count} nuclear sequences, {sequences.Values.Sum(s => (long)s.Length) / 1e6:F1} Mbp, " +
        $"{byGene.Count:N0} genes with a CDS ({kept.Count:N0} transcripts); labels {byGene.Count(t => Position(t, End.Tss) >= 0):N0} TSS, " +
        $"{byGene.Count(t => Position(t, End.Cleavage) >= 0):N0} cleavage");
    return genome;
}

static string? Attribute(string attributes, string key)
{
    int at = attributes.IndexOf(key, StringComparison.Ordinal);
    if (at < 0) return null;
    int from = at + key.Length, to = attributes.IndexOf(';', from);
    return to < 0 ? attributes[from..] : attributes[from..to];
}

// NCBI's gene id, or the locus tag where the annotation has none.
static string? GeneOf(string attributes)
{
    int at = attributes.IndexOf("GeneID:", StringComparison.Ordinal);
    if (at < 0) return Attribute(attributes, "locus_tag=");
    int to = at + 7;
    while (to < attributes.Length && char.IsAsciiDigit(attributes[to])) to++;
    return attributes[at..to];
}

static byte[] Encode(TextReader sequence)
{
    var bytes = new byte[1 << 22];
    int n = 0;
    var buffer = new char[1 << 16];
    int read;
    while ((read = sequence.Read(buffer, 0, buffer.Length)) > 0)
        for (int i = 0; i < read; i++)
        {
            byte b = buffer[i] switch
            {
                'A' or 'a' => 0, 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3,
                '\n' or '\r' or ' ' => 255, _ => 4,
            };
            if (b == 255) continue;
            if (n == bytes.Length) Array.Resize(ref bytes, bytes.Length * 2);
            bytes[n++] = b;
        }
    Array.Resize(ref bytes, n);
    return bytes;
}

// Where an end is, on the forward strand, or -1 when the annotation never placed it: the UTR on that side must be non-zero (else the
// transcript end was simply set to the CDS end) and that end must not be flagged incomplete.
static int Position(Transcript t, End end)
{
    bool fivePrime = end == End.Tss;
    if (fivePrime ? t.StartIncomplete : t.EndIncomplete) return -1;
    if (t.Reverse == fivePrime)
    {
        // The end sits at the high coordinate: the 5' end of a reverse transcript, or the 3' end of a forward one.
        return t.ExonHi > t.CdsHi ? t.ExonHi : -1;
    }
    return t.ExonLo < t.CdsLo ? t.ExonLo : -1;
}

// ---- the genome's own coding model, bootstrapped with no annotation (as splice_join_check.cs's CountSelf) ---------------------------------
static int CodonAt(byte[] t, int i) => i < 0 || i + 2 >= t.Length || t[i] > 3 || t[i + 1] > 3 || t[i + 2] > 3 ? -1 : t[i] * 16 + t[i + 1] * 4 + t[i + 2];
static bool IsStopCodon(int c) => c is 48 or 50 or 56;
static bool IsStartCodon(byte[] s, int i) => i + 2 < s.Length && s[i] is 0 or 2 or 3 && s[i + 1] == 3 && s[i + 2] == 2;
static int KmerAt(byte[] t, int i, int k)
{
    if (i < 0 || i + k > t.Length) return -1;
    int index = 0;
    for (int j = 0; j < k; j++) { if (t[i + j] > 3) return -1; index = index * 4 + t[i + j]; }
    return index;
}
static byte[] ReverseComplement(byte[] s)
{
    var r = new byte[s.Length];
    for (int i = 0; i < s.Length; i++) r[s.Length - 1 - i] = s[i] == 4 ? (byte)4 : (byte)(3 - s[i]);
    return r;
}

double[] CodingModel(Genome genome)
{
    const int minCodons = 300, skipCodons = 30;
    var coding = new double[4096];
    var all = new double[4096];
    var tasks = genome.Sequences.Values.SelectMany(s => new[] { (Forward: s, Reverse: false), (Forward: s, Reverse: true) }).ToArray();
    Parallel.ForEach(tasks, task =>
    {
        var s = task.Reverse ? ReverseComplement(task.Forward) : task.Forward;
        var partCoding = new long[4096];
        var partAll = new long[4096];
        int run = 0, hex = 0;
        for (int i = 0; i < s.Length; i++)
        {
            if (s[i] > 3) { run = 0; continue; }
            hex = ((hex << 2) | s[i]) & 0xFFF;
            if (++run >= 6) partAll[hex]++;
        }
        for (int frame = 0; frame < 3; frame++)
        {
            int open = -1;
            for (int i = frame; i + 3 <= s.Length; i += 3)
            {
                int c = CodonAt(s, i);
                if (c >= 0 && IsStopCodon(c))
                {
                    if (open >= 0 && (i - open) / 3 >= minCodons)
                        for (int k = open + 3 * skipCodons; k + 6 <= i; k += 3)
                            if (KmerAt(s, k, 6) is int h and >= 0) partCoding[h]++;
                    open = -1;
                }
                else if (open < 0 && IsStartCodon(s, i)) open = i;
            }
        }
        lock (coding)
            for (int k = 0; k < 4096; k++) { coding[k] += partCoding[k]; all[k] += partAll[k]; }
    });    double codingTotal = coding.Sum() + coding.Length, allTotal = all.Sum() + all.Length;
    return coding.Select((c, k) => Math.Log((c + 1) / codingTotal) - Math.Log((all[k] + 1) / allTotal)).ToArray();
}

// ---- PWMs, logistic regression: copied from splice_join_check.cs so its baseline cannot move ---------------------------------------------
static double[,] Pwm(IEnumerable<int[]> windows, int width, double[] background)
{
    var counts = new double[width, 4];
    for (int i = 0; i < width; i++) for (int b = 0; b < 4; b++) counts[i, b] = 1;
    foreach (var w in windows) for (int i = 0; i < width; i++) if (w[i] < 4) counts[i, w[i]]++;
    var pwm = new double[width, 4];
    for (int i = 0; i < width; i++)
    {
        double total = Enumerable.Range(0, 4).Sum(b => counts[i, b]);
        for (int b = 0; b < 4; b++) pwm[i, b] = Math.Log(counts[i, b] / total / background[b]);
    }
    return pwm;
}
static double Score(double[,] pwm, byte[] s, int from)
{
    int width = pwm.GetLength(0);
    if (from < 0 || from + width > s.Length) return -20;
    double total = 0;
    for (int i = 0; i < width; i++) total += s[from + i] == 4 ? -3 : pwm[i, s[from + i]];
    return total;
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
            double z = w[0];
            for (int j = 1; j < d; j++) z += w[j] * x[j - 1];
            double p = 1 / (1 + Math.Exp(-z)), weight = Math.Max(p * (1 - p), 1e-9), err = (y ? 1 : 0) - p;
            for (int i = 0; i < d; i++)
            {
                double xi = i == 0 ? 1 : x[i - 1];
                g[i] += err * xi;
                double wx = weight * xi;
                for (int j = i; j < d; j++) h[i, j] += wx * (j == 0 ? 1 : x[j - 1]);
            }
        }
        for (int i = 0; i < d; i++) for (int j = 0; j < i; j++) h[i, j] = h[j, i];
        for (int i = 0; i < d; i++) { h[i, i] += 1e-3 * rows.Count; g[i] -= 1e-3 * rows.Count * w[i]; }
        var step = Solve(h, g);
        double change = 0;
        for (int i = 0; i < d; i++) { w[i] += step[i]; change += Math.Abs(step[i]); }
        if (change < 1e-6) break;
    }
    return w;
}
static double[] Solve(double[,] m, double[] v)
{
    int n = v.Length;
    var a = new double[n, n + 1];
    for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) a[i, j] = m[i, j]; a[i, n] = v[i]; }
    for (int c = 0; c < n; c++)
    {
        int p = Enumerable.Range(c, n - c).MaxBy(r => Math.Abs(a[r, c]));
        for (int j = 0; j <= n; j++) (a[c, j], a[p, j]) = (a[p, j], a[c, j]);
        for (int r = 0; r < n; r++) if (r != c) { double k = a[r, c] / a[c, c]; for (int j = c; j <= n; j++) a[r, j] -= k * a[c, j]; }
    }
    return Enumerable.Range(0, n).Select(i => a[i, n] / a[i, i]).ToArray();
}
static double Logit(double[] w, double[] x)
{
    double z = w[0];
    for (int j = 0; j < x.Length; j++) z += w[j + 1] * x[j];
    return z;
}

// ---- the motif PWMs, seeded then rebuilt from the training genome's own ends ---------------------------------------------------------------
// TATAWAWR around -30, and AATAAA upstream of the cleavage site. Bases are A C G T.
static double[,] SeedPwm(End end, double[] background)
{
    double[][] counts = end == End.Tss
        ?
        [
            [1, 1, 1, 7], [7, 1, 1, 1], [1, 1, 1, 7], [7, 1, 1, 1],   // T A T A
            [4, 1, 1, 4], [7, 1, 1, 1], [4, 1, 1, 4], [4, 1, 4, 1],   // W A W R
        ]
        :
        [
            [7, 1, 1, 1], [7, 1, 1, 1], [1, 1, 1, 7], [7, 1, 1, 1], [7, 1, 1, 1], [7, 1, 1, 1],   // A A T A A A
        ];
    int width = counts.Length;
    var pwm = new double[width, 4];
    for (int i = 0; i < width; i++)
    {
        double total = counts[i].Sum();
        for (int b = 0; b < 4; b++) pwm[i, b] = Math.Log(counts[i][b] / total / background[b]);
    }
    return pwm;
}

// The window a motif is looked for in, as offsets from the end on the transcript's own strand: both are upstream of it.
static (int From, int To) MotifWindow(End end) => end == End.Tss ? (-40, -20) : (-40, -10);

// Best motif hit in that window, as a score and the offset it sat at.
static (double Score, int At) BestMotif(byte[] strand, int at, double[,] pwm, End end)
{
    var (from, to) = MotifWindow(end);
    int width = pwm.GetLength(0);
    double best = -20; int bestAt = 0;
    for (int offset = from; offset <= to; offset++)
    {
        double score = Score(pwm, strand, at + offset);
        if (score > best) { best = score; bestAt = offset; }
    }
    return (best, bestAt);
}

// ---- features -----------------------------------------------------------------------------------------------------------------------------
// One candidate position, read on the transcript's own strand: track.Strand runs 5'->3' and `at` is the candidate's index in it.
void Fill(Track track, int at, double[,] motif, End end, double[] x)
{
    // Control: the best of the three frames, over the 300 nt on the coding side and over the best 300 nt window in the 1,200 beyond it.
    int sign = end == End.Tss ? 1 : -1;
    x[0] = CodingScore(track, at, codingNear, sign);
    double far = -100;
    for (int step = codingNear; step <= codingNear + codingFar; step += codingNear)
        far = Math.Max(far, CodingScore(track, at + sign * step, codingNear, sign));
    x[1] = far;

    var (score, offset) = BestMotif(track.Strand, at, motif, end);
    x[controlFeatures] = score;
    x[controlFeatures + 1] = offset;

    int c = controlFeatures + motifFeatures, length = track.Strand.Length;
    for (int bin = 0; bin < bins; bin++)
    {
        int lo = Math.Clamp(at + binFrom[bin], 0, length), hi = Math.Clamp(at + binTo[bin], 0, length), at0 = c + bin * tracks;
        int counted = track.Known[hi] - track.Known[lo], pairs = hi > lo ? track.Known[hi - 1] - track.Known[lo] : 0;
        x[at0] = counted == 0 ? 0 : (track.X[hi] - track.X[lo]) / (double)counted;
        x[at0 + 1] = counted == 0 ? 0 : (track.Y[hi] - track.Y[lo]) / (double)counted;
        x[at0 + 2] = counted == 0 ? 0 : (track.Z[hi] - track.Z[lo]) / (double)counted;
        x[at0 + 3] = pairs == 0 ? 0 : (track.CpG[hi - 1] - track.CpG[lo]) / (double)pairs;
    }
}

double[] Features(Track track, int at, double[,] motif, End end)
{
    var x = new double[controlFeatures + motifFeatures + compositionFeatures];
    Fill(track, at, motif, end, x);
    return x;
}

// The mean in-frame hexamer log-odds over `length` nt from `at` in direction `sign`, taken as the best of the three frames.
static double CodingScore(Track track, int at, int length, int sign)
{
    int from = sign > 0 ? at : at - length;
    if (from < 0 || from + length + 6 > track.Strand.Length) return -100;
    double best = -100;
    for (int frame = 0; frame < 3; frame++)
    {
        int first = from + frame, past = first + ((length - 6 - frame) / 3 + 1) * 3, n = track.HexamerCount[past] - track.HexamerCount[first];
        if (n > 0) best = Math.Max(best, (track.Hexamer[past] - track.Hexamer[first]) / n);
    }
    return best;
}

// Prefix sums over one window, so a candidate costs a few subtractions: the scan reads 401 candidates in each. The hexamer sums step by
// three, one interleaved series per frame.
static Track Prefix(byte[] strand, double[] hexamer)
{
    int n = strand.Length;
    var track = new Track
    {
        Strand = strand, Known = new int[n + 1], X = new int[n + 1], Y = new int[n + 1], Z = new int[n + 1], CpG = new int[n + 1],
        Hexamer = new double[n + 3], HexamerCount = new int[n + 3],
    };
    for (int i = 0; i < n; i++)
    {
        byte b = strand[i];
        bool known = b < 4;
        track.Known[i + 1] = track.Known[i] + (known ? 1 : 0);
        track.X[i + 1] = track.X[i] + (!known ? 0 : b is 0 or 2 ? 1 : -1);
        track.Y[i + 1] = track.Y[i] + (!known ? 0 : b is 0 or 1 ? 1 : -1);
        track.Z[i + 1] = track.Z[i] + (!known ? 0 : b is 0 or 3 ? 1 : -1);
        track.CpG[i + 1] = track.CpG[i] + (b == 1 && i + 1 < n && strand[i + 1] == 2 ? 1 : 0);
        int h = KmerAt(strand, i, 6);
        track.Hexamer[i + 3] = track.Hexamer[i] + (h >= 0 ? hexamer[h] : 0);
        track.HexamerCount[i + 3] = track.HexamerCount[i] + (h >= 0 ? 1 : 0);
    }
    return track;
}
// The transcript's own strand around one end, and where the end sits in it.
static (byte[] Strand, int At)? Window(Genome genome, string record, int position, bool reverse, int reach)
{
    var sequence = genome.Sequences[record];
    int lo = position - reach, hi = position + reach;
    if (lo < 0 || hi > sequence.Length) return null;
    var piece = new byte[hi - lo];
    Array.Copy(sequence, lo, piece, 0, piece.Length);
    return reverse ? (ReverseComplement(piece), piece.Length - (position - lo)) : (piece, position - lo);
}

// ---- the run -------------------------------------------------------------------------------------------------------------------------------
var rows = new List<Row>();
const int minLabels = 500;
var groups = EukaryoteFiles.Pairs.Select(p => (Name: p[0].Label.Split(' ')[0], Genomes: p, Directions: new[] { (0, 1), (1, 0) }))
    .Append((Name: "Distant", Genomes: [.. EukaryoteFiles.Pairs[0], .. EukaryoteFiles.Distant], Directions: [(0, 2), (1, 2), (0, 3), (1, 3)]));
foreach (var (pairName, pair, directions) in groups)
{
    if (only is null ? pairName == "Distant" : !pairName.Equals(only, StringComparison.OrdinalIgnoreCase)) continue;

    // Pass 1: each genome's own coding model, its labels, and the motif PWMs its relative will be scored with.
    async Task<Prepared> PrepareAsync(long id, string label)
    {
        var genome = await LoadAsync(id, label);
        var background = new double[4];
        long total = 0;
        foreach (var s in genome.Sequences.Values) foreach (var b in s) if (b < 4) { background[b]++; total++; }
        for (int b = 0; b < 4; b++) background[b] /= total;
        var hexamer = CodingModel(genome);
        Log($"{label}: coding model from its own long ORFs, background GC {background[1] + background[2]:P1}");

        var motif = new Dictionary<End, double[,]>();
        var hits = new Dictionary<End, (int True, int Decoy, int Total)>();
        var random = new Random(seed);
        foreach (var end in ends)
        {
            var seedPwm = SeedPwm(end, background);
            var windows = new List<int[]>();
            int trueHits = 0, decoyHits = 0, counted = 0;
            foreach (var t in genome.Transcripts)
            {
                int position = Position(t, end);
                if (position < 0 || Window(genome, t.Record, position, t.Reverse, slice) is not { } w) continue;
                var (best, offset) = BestMotif(w.Strand, w.At, seedPwm, end);
                int from = w.At + offset;
                if (from >= 0 && from + seedPwm.GetLength(0) <= w.Strand.Length)
                    windows.Add(Enumerable.Range(from, seedPwm.GetLength(0)).Select(i => (int)w.Strand[i]).ToArray());
                // Sanity: how often the seed's own consensus sits in the window, true ends against near decoys.
                counted++;
                int decoyAt = w.At + (random.Next(2) == 0 ? -1 : 1) * random.Next(nearFloor, nearDecoy);
                if (best > 0) trueHits++;
                if (decoyAt > slice / 2 && decoyAt < w.Strand.Length - slice / 2 && BestMotif(w.Strand, decoyAt, seedPwm, end).Score > 0) decoyHits++;
            }
            motif[end] = Pwm(windows, seedPwm.GetLength(0), background);
            hits[end] = (trueHits, decoyHits, counted);
            Log($"{label}: {Name(end)} motif bootstrapped from {windows.Count:N0} ends; the seed scores above zero at " +
                $"{trueHits / (double)Math.Max(1, counted):P1} of true ends against {decoyHits / (double)Math.Max(1, counted):P1} of near decoys");
        }

        // Consistency: the GFF's CDS extent against the CDS file's location for the same protein.
        int checkedProteins = 0, differing = 0;
        if (genome.Files.Cds is not null)
            using (var reader = EukaryoteFiles.Open(genome.Files.Cds))
            {
                string? line;
                while ((line = reader.ReadLine()) is not null)
                {
                    if (line.Length == 0 || line[0] != '>') continue;
                    int at = line.IndexOf("[protein_id=", StringComparison.Ordinal);
                    int loc = line.IndexOf("[location=", StringComparison.Ordinal);
                    if (at < 0 || loc < 0) continue;
                    string protein = line[(at + 12)..line.IndexOf(']', at)];
                    string location = line[loc..line.IndexOf(']', loc)];
                    if (!genome.CdsOfProtein.TryGetValue(protein, out var span)) continue;
                    var numbers = System.Text.RegularExpressions.Regex.Matches(location, @"\d+").Select(m => int.Parse(m.Value, CultureInfo.InvariantCulture)).ToList();
                    if (numbers.Count == 0) continue;
                    checkedProteins++;
                    if (numbers.Min() - 1 != span.Lo || numbers.Max() != span.Hi) differing++;
                }
            }
        Log($"{label}: CDS extent agrees with the CDS file for {(checkedProteins - differing) / (double)Math.Max(1, checkedProteins):P2} " +
            $"of {checkedProteins:N0} proteins (rule: over {1 - consistencyBar:P0})");

        return new Prepared { Genome = genome, Hexamer = hexamer, Motif = motif, Background = background, Hits = hits, Checked = checkedProteins, Differing = differing };
    }
    var prepared = await Task.WhenAll(pair.Select(p => Task.Run(() => PrepareAsync(p.Id, p.Label))));

    // Pass 2: each genome is scored under its relative's motif PWMs and its own coding model. Both genomes of a pair stay loaded (1.7 GB
    // for Nelumbo), which is cheaper than reloading one of them per direction and per end.
    foreach (var (trainIndex, testIndex) in directions)
    {
        var train = prepared[trainIndex];
        var test = prepared[testIndex];
        var trainGenome = train.Genome;
        var reloaded = test.Genome;
        var random = new Random(seed);
        var spans = reloaded.Isoforms.GroupBy(t => t.Record, StringComparer.Ordinal)
            .ToDictionary(g => g.Key, g => g.Select(t => (t.ExonLo, t.ExonHi)).OrderBy(s => s.ExonLo).ToList(), StringComparer.Ordinal);

        foreach (var end in ends)
        {
            int labels = reloaded.Transcripts.Count(t => Position(t, end) >= 0);
            if (labels < minLabels)
            {
                Log($"   {Name(end),-9} {test.Genome.Label,-26} UNTESTABLE: {labels:N0} labelled ends, under {minLabels}");
                continue;
            }
            // The decoys are drawn in transcript order, so the draws don't depend on the threads; only the features run in parallel.
            var trainJobs = new List<(byte[] Strand, int At, int Decoy)>();
            var trainRandom = new Random(seed);
            foreach (var t in trainGenome.Transcripts)
            {
                int position = Position(t, end);
                if (position < 0 || Window(trainGenome, t.Record, position, t.Reverse, slice) is not { } w) continue;
                int decoyAt = w.At + (trainRandom.Next(2) == 0 ? -1 : 1) * trainRandom.Next(nearFloor, nearDecoy);
                trainJobs.Add((w.Strand, w.At, decoyAt));
            }
            var trainPairs = trainJobs.AsParallel().AsOrdered().Select(j =>
            {
                var track = Prefix(j.Strand, train.Hexamer);
                return (True: Features(track, j.At, train.Motif[end], end), Decoy: Features(track, j.Decoy, train.Motif[end], end));
            }).ToList();
            List<(double[] X, bool Y)> trainRows = [.. trainPairs.SelectMany(p => new[] { (p.True, true), (p.Decoy, false) })];

            // A far decoy, a position on the same record outside every annotated transcript, is missing where a gene-dense record has no
            // such position. Dropping that end from the far comparison is honest where substituting its near decoy would not be.
            var testJobs = new List<(byte[] Strand, int At, int Decoy, (byte[] Strand, int At)? Far)>();
            foreach (var t in reloaded.Transcripts)
            {
                int position = Position(t, end);
                if (position < 0 || Window(reloaded, t.Record, position, t.Reverse, slice) is not { } w) continue;
                int decoyAt = w.At + (random.Next(2) == 0 ? -1 : 1) * random.Next(nearFloor, nearDecoy);
                var onRecord = spans[t.Record];
                int tries = 0, far = -1;
                while (tries++ < 50)
                {
                    int candidate = random.Next(slice, Math.Max(slice + 1, reloaded.Sequences[t.Record].Length - slice));
                    if (!onRecord.Any(s => candidate >= s.ExonLo - nearDecoy && candidate <= s.ExonHi + nearDecoy)) { far = candidate; break; }
                }
                testJobs.Add((w.Strand, w.At, decoyAt, far >= 0 ? Window(reloaded, t.Record, far, t.Reverse, slice) : null));
            }
            var tested = testJobs.AsParallel().AsOrdered().Select(j =>
            {
                var track = Prefix(j.Strand, test.Hexamer);
                return (True: Features(track, j.At, train.Motif[end], end), Near: Features(track, j.Decoy, train.Motif[end], end),
                    Far: j.Far is { } f ? Features(Prefix(f.Strand, test.Hexamer), f.At, train.Motif[end], end) : null);
            }).ToList();
            var testTrue = tested.Select(r => r.True).ToList();
            var testNear = tested.Select(r => r.Near).ToList();
            var testFar = tested.Select((r, i) => (Index: i, X: r.Far!)).Where(f => f.X is not null).ToList();
            var arms = new (string Name, int[] Columns)[]
            {
                ("control", [.. Enumerable.Range(0, controlFeatures)]),
                ("motif", [.. Enumerable.Range(0, controlFeatures + motifFeatures)]),
                ("composition", [.. Enumerable.Range(0, controlFeatures).Concat(Enumerable.Range(controlFeatures + motifFeatures, compositionFeatures))]),
                ("all", [.. Enumerable.Range(0, controlFeatures + motifFeatures + compositionFeatures)]),
            };
            foreach (var (name, columns) in arms)
            {
                static double[] Pick(double[] x, int[] columns) => columns.Select(c => x[c]).ToArray();
                var fitted = Fit([.. trainRows.Select(r => (Pick(r.X, columns), r.Y))]);
                double[] trueScores = [.. testTrue.Select(x => Logit(fitted, Pick(x, columns)))];
                double[] nearScores = [.. testNear.Select(x => Logit(fitted, Pick(x, columns)))];
                double nearAuc = Paired(trueScores, nearScores);
                double[] farTrue = [.. testFar.Select(f => trueScores[f.Index])];
                double[] farScores = [.. testFar.Select(f => Logit(fitted, Pick(f.X, columns)))];
                double farAuc = Paired(farTrue, farScores);
                rows.Add(new Row(pairName, test.Genome.Label, train.Genome.Label, Name(end), name, trueScores.Length, nearAuc, farAuc,
                    testFar.Count, 0));
                Log($"   {Name(end),-9} {test.Genome.Label,-26} {name,-12} near AUC {nearAuc:F4} ({trueScores.Length:N0} ends)  " +
                    $"far AUC {(testFar.Count < trueScores.Length / 10 ? "too few" : $"{farAuc:F4}")} ({testFar.Count:N0} with an intergenic decoy)");
            }

            // The practical number, on the best arm only: where does its score peak in a +-2,000 nt scan?
            var bestArm = arms[^1];
            var bestFit = Fit([.. trainRows.Select(r => (r.X, r.Y))]);
            int within = 0, scanned = 0;
            Parallel.ForEach(reloaded.Transcripts, () => new double[controlFeatures + motifFeatures + compositionFeatures], (t, _, x) =>
            {
                int position = Position(t, end);
                if (position < 0 || Window(reloaded, t.Record, position, t.Reverse, scanReach + slice) is not { } w) return x;
                var track = Prefix(w.Strand, test.Hexamer);
                double best = double.NegativeInfinity; int bestOffset = 0;
                for (int offset = -scanReach; offset <= scanReach; offset += scanStep)
                {
                    Fill(track, w.At + offset, train.Motif[end], end, x);
                    double score = Logit(bestFit, x);
                    if (score > best) { best = score; bestOffset = offset; }
                }
                Interlocked.Increment(ref scanned);
                if (Math.Abs(bestOffset) <= practical) Interlocked.Increment(ref within);
                return x;
            }, _ => { });
            double share = scanned == 0 ? 0 : within / (double)scanned;            rows[^1] = rows[^1] with { WithinPractical = share };
            Log($"   {Name(end),-9} {test.Genome.Label,-26} best position within +-{practical} nt for {share:P1} of {scanned:N0} ends " +
                $"(rule: 50%, reported not gated)");
        }
    }
    foreach (var p in prepared) p.Genome.Sequences.Clear();
    GC.Collect();
}

// Paired: the share of pairs where the true end outscores its decoy, ties counted half.
static double Paired(double[] t, double[] decoy)
{
    int n = Math.Min(t.Length, decoy.Length);
    if (n == 0) return 0;
    double wins = 0;
    for (int i = 0; i < n; i++) wins += t[i] > decoy[i] ? 1 : t[i] == decoy[i] ? 0.5 : 0;
    return wins / n;
}

Log("");
Log($"Rule 3: on the near decoys, in both directions, the best arm must reach AUC >= {aucBar:F2} and beat control by >= {controlMargin:F2}.");
foreach (var group in rows.GroupBy(r => (r.Pair, r.End)))
{
    // Both conditions hold per direction, so the gain is against the control of the same test genome,
    // never the other direction's: taking the two minima apart would compare an arm with a control the
    // arm never ran against, and could pass a pair where neither direction does.
    var control = group.Where(r => r.Arm == "control").ToDictionary(r => (r.Test, r.TrainedOn), r => r.NearAuc);
    if (control.Count == 0) continue;
    var best = group.Where(r => r.Arm != "control").GroupBy(r => r.Arm)
        .Select(a => (Arm: a.Key, Min: a.Min(r => r.NearAuc), Gain: a.Min(r => r.NearAuc - control[(r.Test, r.TrainedOn)])))
        .MaxBy(a => a.Min);
    if (best.Arm is null) continue;
    bool pass = best.Min >= aucBar && best.Gain >= controlMargin;
    int cases = groups.First(g => g.Name == group.Key.Pair).Directions.Length;
    Log($"   {group.Key.Pair,-10} {group.Key.End,-9} best arm {best.Arm,-12} near AUC {best.Min:F4} (worse direction), " +
        $"gain over its own control {best.Gain:+0.000;-0.000} (worse direction): {(!pass ? "FAIL" : control.Count < cases ? $"PASS where testable, INCOMPLETE ({control.Count} of {cases} cases)" : "PASS")}");
}

if (output is not null)
{
    Directory.CreateDirectory(Path.GetDirectoryName(Path.GetFullPath(output))!);
    File.WriteAllLines(output, new[] { "pair,test,trained_on,end,arm,ends,near_auc,far_auc,far_ends,within_500" }
        .Concat(rows.Select(r => string.Create(CultureInfo.InvariantCulture,
            $"{r.Pair},{r.Test},{r.TrainedOn},{r.End},{r.Arm},{r.Ends},{r.NearAuc:F4},{r.FarAuc:F4},{r.FarEnds},{r.WithinPractical:F4}"))));
    Log($"wrote {output}");
}

internal enum End { Tss, Cleavage }

internal sealed record Row(string Pair, string Test, string TrainedOn, string End, string Arm, int Ends, double NearAuc, double FarAuc,
    int FarEnds, double WithinPractical);

internal sealed class Transcript
{
    public string Record = "";
    public bool Reverse, StartIncomplete, EndIncomplete;
    public string? Protein;
    public string Gene = "";
    public int ExonLo = int.MaxValue, ExonHi = -1, CdsLo = int.MaxValue, CdsHi = -1;
}

internal sealed class Track
{
    public byte[] Strand = [];
    public int[] Known = [], X = [], Y = [], Z = [], CpG = [], HexamerCount = [];
    public double[] Hexamer = [];
}

internal sealed class Genome
{
    public string Label = "";
    public Dictionary<string, byte[]> Sequences = [];
    public List<Transcript> Transcripts = [], Isoforms = [];
    public Dictionary<string, (string Record, int Lo, int Hi)> CdsOfProtein = [];
    public EukaryoteGenome Files = null!;
}

internal sealed class Prepared
{
    public Genome Genome = null!;
    public double[] Hexamer = [];
    public Dictionary<End, double[,]> Motif = [];
    public double[] Background = [];
    public Dictionary<End, (int True, int Decoy, int Total)> Hits = [];
    public int Checked, Differing;
}
