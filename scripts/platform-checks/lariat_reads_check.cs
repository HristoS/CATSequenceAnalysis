#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Diagnostics;
using System.IO.Compression;
using System.Text.RegularExpressions;

// Lariat-spanning RNA reads, step 0: a count and nothing else (docs/platform/README.md, Open work, Genes, the branch-point card's "direct
// proof" line; the author approved the step 2026-12-30). Read-only, no database, no aligner. Run from the repo root:
//   dotnet run -c Release scripts/platform-checks/lariat_reads_check.cs [folder]
//
// What a lariat read looks like, in the intron's own orientation: the RT crosses the 2'-5' linkage, so the read holds a stretch of intron
// that ends at the branch adenosine, then jumps to the intron's 5' end (GU...). Ordinary pre-mRNA reads hold exon and then the same 5' end,
// so what separates a lariat read is that the part before the 5' end is intron body, from after the first 16 nt and before the terminal AG.
// The five Aspergillus fumigatus Af293 runs in data/genomes/eukaryotes/rna/ are 60 nt single-end, so each read is tried both ways round.
//   stage 1  a read holds the first 16 nt of some annotated canonical GT..AG intron, at least 15 nt in from the read's start.
//   stage 2  the 15+ nt before it match that same intron's body, at an offset of 16 or more and ending 3 or more from its 3' end, with at
//            most one mismatch (RT errors cluster at the branch), and the rest of the read after the junction continues the intron's 5'
//            end with at most one mismatch. A read that matches at two offsets is ambiguous and counts toward nothing.
// Controls on the same stage-1 hits, so the real count reads against chance and against composition:
//   decoy 1  the part before the junction is tried against a different intron (the next one in length order).
//   decoy 2  it is tried against the same intron reversed (not complemented), which keeps the composition and any low-complexity runs.
// Rule fixed before the run (the author's stop criterion): step 1 is worth a card only if at least 200 distinct introns carry an
// unambiguous stage-2 read and the larger decoy count is at most 10% of the real one. Otherwise report the yield and stop; no
// extrapolation, no deeper download without a decision. Reported, not gated (added before the run, because a count can pass on junk): the
// share of A at the base just before the junction, read against the share of A over intron bodies; lariats put the branch adenosine
// there, so a hit set without A enrichment is not lariats whatever its size.
// Not printed here, on purpose: where in the intron the junction falls. That is the quantity step 1 would read, and its rule isn't fixed.
const int kmer = 16, minPrefix = 15, maxMismatch = 1, minIntron = 40, maxIntron = 2_000, filterBits = 24;
const int minIntrons = 200;
const double maxDecoyShare = 0.10;
// --dir <name> reads data/genomes/eukaryotes/rna/<name>/ instead of rna/ itself (2026-12-30: rna/total/, the ribo-depleted and poly-A runs of
// PRJNA1399710, 2x150 nt, each mate scanned as its own read). A match of 60 nt or more may carry one mismatch more than a shorter one, since
// a longer stretch collects more sequencing errors; fixed before the new data was looked at, and the pass rule is unchanged.
var dirIndex = Array.IndexOf(args, "--dir");
var subFolder = dirIndex >= 0 && dirIndex + 1 < args.Length ? args[dirIndex + 1] : "";
var positional = args.Where((a, i) => !a.StartsWith("--", StringComparison.Ordinal) && (dirIndex < 0 || i != dirIndex + 1)).ToArray();
var folder = positional.Length > 0 ? positional[0] : "data/genomes/eukaryotes";
const string assembly = "GCF_000002655.1_ASM265v1";
var clock = Stopwatch.StartNew();
void Log(string message) => Console.WriteLine($"[{clock.Elapsed:hh\\:mm\\:ss}] {message}");

var introns = LoadIntrons();
Log($"Aspergillus fumigatus: {introns.Count:N0} canonical GT..AG introns of {minIntron}-{maxIntron} nt (nuclear, longest isoform per gene).");
var coded = introns.Select(Encode).ToArray();
var reversed = coded.Select(c => c.Reverse().ToArray()).ToArray();
var order = Enumerable.Range(0, coded.Length).OrderBy(i => coded[i].Length).ThenBy(i => i).ToArray();
var partner = new int[coded.Length];
for (int i = 0; i < order.Length; i++) partner[order[i]] = order[(i + 1) % order.Length];

var index = new Dictionary<uint, List<int>>();
var filter = new ulong[1 << (filterBits - 6)];
for (int k = 0; k < coded.Length; k++)
{
    uint code = 0;
    for (int j = 0; j < kmer; j++) code = (code << 2) | coded[k][j];
    if (!index.TryGetValue(code, out var list)) index[code] = list = [];
    list.Add(k);
    uint h = Hash(code);
    filter[h >> 6] |= 1UL << (int)(h & 63);
}
Log($"{index.Count:N0} distinct 5' end {kmer}-mers.");

var intronReads = new int[coded.Length];
// --self-test: the detector against reads it must find. Each is 30 nt of one intron's body followed by its first 30 nt, half with one
// mismatch in the body part, half reverse-complemented; a null count on real reads means something only if these are all found.
if (args.Contains("--self-test"))
{
    var random = new Random(1);
    var counts = new Counts("self-test");
    var flags = new Flags();
    int made = 0, found = 0, foundWithMismatch = 0, madeWithMismatch = 0;
    foreach (int k in Enumerable.Range(0, coded.Length).Where(i => coded[i].Length >= 100).Take(4_000))
    {
        var intron = coded[k];
        int end = random.Next(kmer + 30, intron.Length - 1);
        var read = intron[(end - 30)..end].Concat(intron[..30]).ToArray();
        bool mismatch = made % 2 == 1;
        if (mismatch)
        {
            int at = random.Next(0, 30);
            read[at] = (byte)((read[at] + 1) % 4);
        }
        if (made % 4 >= 2) read = [.. read.Reverse().Select(x => (byte)(3 - x))];
        var other = read.Reverse().Select(x => (byte)(3 - x)).ToArray();
        flags.Reset();
        Scan(read, read.Length, counts, flags);
        Scan(other, other.Length, counts, flags);
        made++;
        if (mismatch) madeWithMismatch++;
        if (flags.Real) { found++; if (mismatch) foundWithMismatch++; }
    }
    Log($"Self-test: {found:N0} of {made:N0} synthetic lariat reads found ({foundWithMismatch:N0} of {madeWithMismatch:N0} with a mismatch); " +
        $"the rest are ambiguous or lost to a repeat.");
    return;
}
var files = Directory.GetFiles(Path.Combine(folder, "rna", subFolder), "*.fastq.gz").Order().ToArray();
var results = new Counts[files.Length];
Parallel.For(0, files.Length, new ParallelOptions { MaxDegreeOfParallelism = Math.Min(files.Length, Environment.ProcessorCount) }, f =>
{
    results[f] = Run(files[f]);
    Log($"{Path.GetFileName(files[f])}: {results[f].Reads:N0} reads done.");
});

var total = new Counts("all");
foreach (var r in results) total.Add(r);
Console.WriteLine();
Console.WriteLine("  run                      reads  with a 5' end k-mer   stage 2 (unambiguous)  ambiguous   decoy 1   decoy 2");
foreach (var r in results.Append(total))
    Console.WriteLine($"  {Path.GetFileName(r.Name).Replace(".fastq.gz", ""),-18} {r.Reads,12:N0} {r.Stage1,19:N0} {r.Real,22:N0} {r.Ambiguous,10:N0} {r.Decoy1,9:N0} {r.Decoy2,9:N0}");

int atLeast1 = intronReads.Count(c => c >= 1), atLeast2 = intronReads.Count(c => c >= 2), atLeast5 = intronReads.Count(c => c >= 5);
Console.WriteLine();
Log($"Distinct introns with a stage-2 read: {atLeast1:N0} of {coded.Length:N0} ({atLeast1 / (double)coded.Length:P2}); with two or more: " +
    $"{atLeast2:N0}; with five or more: {atLeast5:N0}. Stage-2 reads per million reads: {total.Real * 1e6 / Math.Max(1, total.Reads):F2}.");
double decoy = Math.Max(total.Decoy1, total.Decoy2) / (double)Math.Max(1, total.Real);
Log($"Decoys against the real count: {total.Decoy1:N0} and {total.Decoy2:N0} against {total.Real:N0}, the larger {decoy:P1} (rule: at most {maxDecoyShare:P0}).");

long all = total.Before.Sum(), allAfter = total.After.Sum();
long bodyA = 0, bodyAll = 0;
foreach (var c in coded) for (int j = kmer; j < c.Length - 2; j++) { bodyAll++; if (c[j] == 0) bodyA++; }
Console.WriteLine();
Console.WriteLine($"  Base at the junction (last base before the jump), stage-2 reads: A {Share(total.Before[0], all):P1}, C {Share(total.Before[1], all):P1}, " +
    $"G {Share(total.Before[2], all):P1}, T {Share(total.Before[3], all):P1}. Intron bodies hold {bodyA / (double)bodyAll:P1} A.");
Console.WriteLine($"  The base after it in the intron (not in the read): A {Share(total.After[0], allAfter):P1}, C {Share(total.After[1], allAfter):P1}, " +
    $"G {Share(total.After[2], allAfter):P1}, T {Share(total.After[3], allAfter):P1}.");

Console.WriteLine();
bool passed = atLeast1 >= minIntrons && decoy <= maxDecoyShare;
Log($"Step 0: {(passed ? "PASSES" : "STOPS")}: {atLeast1:N0} introns (rule: {minIntrons}), decoys {decoy:P1} (rule: {maxDecoyShare:P0}).");
Log(passed
    ? "A card for step 1 (where the junction falls) is worth writing, with its own rule fixed before anything is read."
    : "Yield or specificity is short of the rule: report it and stop. No extrapolation, and no deeper download without a decision.");

// ---- introns --------------------------------------------------------------------------------------------------------------------------
List<string> LoadIntrons()
{
    var organelle = new HashSet<string>();
    foreach (var line in File.ReadLines(Path.Combine(folder, assembly + "_assembly_report.txt")))
    {
        if (line.Length == 0 || line[0] == '#') continue;
        var fields = line.Split('\t');
        if (fields.Length < 8) continue;
        if (fields[7].Contains("non-nuclear", StringComparison.OrdinalIgnoreCase) || fields[3].Contains("Mitochondrion", StringComparison.OrdinalIgnoreCase) ||
            fields[3].Contains("Chloroplast", StringComparison.OrdinalIgnoreCase))
            foreach (var accession in new[] { fields[4], fields[6] }) if (accession.Length > 0 && accession != "na") organelle.Add(accession);
    }
    var range = new Regex(@"(\d+)\.\.(\d+)");
    var geneId = new Regex(@"GeneID:(\d+)|\[locus_tag=([^\]]+)\]");
    var longest = new Dictionary<string, (string SeqId, bool Reverse, (int Start, int End)[] Exons, long Length)>();
    using (var reader = Open(Path.Combine(folder, assembly + "_cds_from_genomic.fna.gz")))
    {
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] != '>') continue;
            int bar = line.IndexOf('|'), cds = line.IndexOf("_cds_", StringComparison.Ordinal), at = line.IndexOf("[location=", StringComparison.Ordinal);
            if (bar < 0 || cds < 0 || at < 0) continue;
            string seqId = line[(bar + 1)..cds];
            if (organelle.Contains(seqId)) continue;
            string location = line[at..line.IndexOf(']', at)];
            if (location.IndexOfAny(['<', '>']) >= 0 || location.Contains("order(") || line.Contains("[partial=")) continue;
            var parts = range.Matches(location).Select(m => (Start: int.Parse(m.Groups[1].Value) - 1, End: int.Parse(m.Groups[2].Value)))
                .OrderBy(p => p.Start).ToArray();
            if (parts.Length < 2) continue;
            var match = geneId.Match(line);
            string name = match.Success ? match.Groups[match.Groups[1].Success ? 1 : 2].Value : seqId + ":" + parts[0].Start;
            long length = parts.Sum(p => (long)(p.End - p.Start));
            if (!longest.TryGetValue(name, out var current) || length > current.Length)
                longest[name] = (seqId, location.Contains("complement("), parts, length);
        }
    }
    var genome = GeneStructures.ReadGenome(Path.Combine(folder, assembly + "_genomic.fna.gz"));
    var found = new List<string>();
    foreach (var (_, (seqId, reverse, exons, _)) in longest)
    {
        if (!genome.TryGetValue(seqId, out var sequence) || exons[^1].End > sequence.Length) continue;
        for (int i = 0; i + 1 < exons.Length; i++)
        {
            string s = sequence[exons[i].End..exons[i + 1].Start].ToUpperInvariant();
            if (reverse) s = GeneStructures.ReverseComplement(s);
            if (s.Length >= minIntron && s.Length <= maxIntron && s.StartsWith("GT", StringComparison.Ordinal) &&
                s.EndsWith("AG", StringComparison.Ordinal) && s.All(c => c is 'A' or 'C' or 'G' or 'T'))
                found.Add(s);
        }
    }
    return found;
}

// ---- reads ----------------------------------------------------------------------------------------------------------------------------
Counts Run(string path)
{
    var counts = new Counts(path);
    var flags = new Flags();
    var forward = new byte[256];
    var backward = new byte[256];
    using var reader = Open(path);
    while (reader.ReadLine() is not null)
    {
        string s = reader.ReadLine()!;
        reader.ReadLine();
        reader.ReadLine();
        int n = s.Length;
        if (n > forward.Length) { forward = new byte[n]; backward = new byte[n]; }
        for (int i = 0; i < n; i++) forward[i] = Code(s[i]);
        for (int i = 0; i < n; i++) backward[i] = forward[n - 1 - i] < 4 ? (byte)(3 - forward[n - 1 - i]) : (byte)4;
        counts.Reads++;
        flags.Reset();
        Scan(forward, n, counts, flags);
        Scan(backward, n, counts, flags);
        if (flags.Stage1) counts.Stage1++;
        if (flags.Real) counts.Real++; else if (flags.Ambiguous) counts.Ambiguous++;
        if (flags.Decoy1) counts.Decoy1++;
        if (flags.Decoy2) counts.Decoy2++;
    }
    return counts;
}

void Scan(byte[] b, int n, Counts counts, Flags flags)
{
    uint code = 0;
    int valid = 0;
    for (int i = 0; i < n; i++)
    {
        if (b[i] > 3) { valid = 0; code = 0; continue; }
        code = (code << 2) | b[i];
        if (++valid < kmer) continue;
        int q = i - kmer + 1;
        if (q < minPrefix) continue;
        uint h = Hash(code);
        if ((filter[h >> 6] & (1UL << (int)(h & 63))) == 0 || !index.TryGetValue(code, out var list)) continue;
        flags.Stage1 = true;
        foreach (int k in list) Evaluate(b, n, q, k, counts, flags);
    }
}

void Evaluate(byte[] b, int n, int q, int k, Counts counts, Flags flags)
{
    var intron = coded[k];
    int m = Math.Min(n - q, intron.Length), mismatches = 0, allowedAfter = Allowed(m - kmer);
    for (int j = kmer; j < m; j++) if (b[q + j] != intron[j] && ++mismatches > allowedAfter) return;
    var prefix = b.AsSpan(0, q);
    int found = Find(intron, prefix, out int at);
    if (found == 1 && !flags.Real)
    {
        flags.Real = true;
        counts.Before[intron[at + q - 1]]++;
        counts.After[intron[at + q]]++;
        Interlocked.Increment(ref intronReads[k]);
    }
    else if (found > 1) flags.Ambiguous = true;
    if (Find(coded[partner[k]], prefix, out _) == 1) flags.Decoy1 = true;
    if (Find(reversed[k], prefix, out _) == 1) flags.Decoy2 = true;
}

// The offsets where the prefix sits inside the intron body: from the 17th base on, ending at least 3 bases before the terminal AG's end.
static int Find(byte[] target, ReadOnlySpan<byte> prefix, out int first)
{
    first = -1;
    int found = 0, q = prefix.Length, allowed = Allowed(q);
    for (int o = kmer; o + q <= target.Length - 2; o++)
    {
        int mismatches = 0;
        for (int j = 0; j < q && mismatches <= allowed; j++) if (target[o + j] != prefix[j]) mismatches++;
        if (mismatches > allowed) continue;
        if (found++ == 0) first = o;
    }
    return found;
}

static int Allowed(int length) => length < 60 ? maxMismatch : maxMismatch + 1;

static uint Hash(uint code) => (code * 2654435761u) >> 8;

static byte Code(char c) => c switch { 'A' or 'a' => 0, 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, _ => 4 };

static byte[] Encode(string s) => [.. s.Select(Code)];

static double Share(long part, long whole) => whole == 0 ? double.NaN : part / (double)whole;

static TextReader Open(string path) => new StreamReader(new GZipStream(new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read,
    1 << 20), CompressionMode.Decompress), bufferSize: 1 << 20);

internal sealed class Flags
{
    public bool Stage1, Real, Ambiguous, Decoy1, Decoy2;

    public void Reset() => Stage1 = Real = Ambiguous = Decoy1 = Decoy2 = false;
}

internal sealed class Counts(string name)
{
    public string Name { get; } = name;
    public long Reads, Stage1, Real, Ambiguous, Decoy1, Decoy2;
    public long[] Before { get; } = new long[4];
    public long[] After { get; } = new long[4];

    public void Add(Counts other)
    {
        Reads += other.Reads; Stage1 += other.Stage1; Real += other.Real; Ambiguous += other.Ambiguous;
        Decoy1 += other.Decoy1; Decoy2 += other.Decoy2;
        for (int i = 0; i < 4; i++) { Before[i] += other.Before[i]; After[i] += other.After[i]; }
    }
}
