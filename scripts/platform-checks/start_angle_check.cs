#:project ../../SequenceAnalise/SequenceAnalise.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;
using System.Numerics;
using SequenceAnalyses;

// Run from the repo root; no database. Release:
//   dotnet run -c Release scripts/platform-checks/start_angle_check.cs [window = 30] [starts]   ("starts" skips the ends)
// The author's question (2026-12-29): align the starts and the ends of annotated genes, measure an angle over the codons before them, learn
// a rule with Markov chains, and see whether the same rotation turns up inside genes (the hope: it doesn't). E. coli K-12 (Shine-Dalgarno),
// F. johnsoniae (mostly without it) and H. volcanii (mostly leaderless). Genomes and GFFs are downloaded once into data/genomes/starts/.
//
// Windows are read on the coding strand and never include the start or stop codon itself (nor does any pentamer reach into it).
//   starts      `window` bases before the start; decoys: before every ATG/GTG/TTG inside a gene, any frame, >= 60 nt from its start
//   end-before  the bases before the stop codon; end-after: the bases after it. Two decoys each: "codon", in-frame codons inside genes (20 a
//               gene; the frame-matched one), and "stop", out-of-frame TAA/TAG/TGA inside genes (a model can win on the frame alone)
// Arms, trained on one half of the genes (blocks of 25 neighbours) and scored on the other, both ways, averaged:
//   composition  base shares, no positions: the control
//   letters      position-specific first-order Markov chain on the bases
//   helix chain  the same chain on 9 states, tertiles of twist x roll of each base step (DNAshape pentamer table, as splice_twist_check.cs)
//   helix logit  logistic on every step's tilt, roll and twist, plus the net bend and phase of the composed rotation
//   Z chain      the same chain on the 8 octants of each base triplet's Z-curve displacement
//   Z logit      logistic on each triplet's direction and on the turning angle between a triplet and the next codon's
//   letters logit, + helix, + Z: one-hot bases in the same logistic, alone and with the angles, so the difference is what angles add
//   pairs logit, + helix (starts only, added after the first run): the same with one-hot neighbouring base pairs, since a helix step sees neighbours too
// Rule fixed before the run: the angle idea is dropped unless an angle arm, in at least 2 of the 3 genomes, beats composition by >= 0.02
// AUC and, at the cutoff that finds half of the real starts, fires on <= 1% of the internal sites.
int window = args.Length > 0 ? int.Parse(args[0], CultureInfo.InvariantCulture) : 30;
bool startsOnly = args.Length > 1 && args[1] == "starts";
const string folder = "data/genomes/starts";
const int guard = 60, minGene = 153, decoyCodonsPerGene = 20, negativesPerPositive = 5;
const double ridge = 1.0;
(string Label, string Path)[] sources =
[
    ("E. coli", "GCF/000/005/845/GCF_000005845.2_ASM584v2"),
    ("F. johnsoniae", "GCF/000/016/645/GCF_000016645.1_ASM1664v1"),
    ("H. volcanii", "GCF/000/025/685/GCF_000025685.1_ASM2568v1"),
];
var clock = Stopwatch.StartNew();
void Log(string message) => Console.WriteLine($"[{clock.Elapsed:mm\\:ss}] {message}");

using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(5) };
Directory.CreateDirectory(folder);
async Task<string> FetchAsync(string path, string suffix)
{
    string name = Path.GetFileName(path) + suffix, target = Path.Combine(folder, name);
    if (!File.Exists(target)) await File.WriteAllBytesAsync(target, await http.GetByteArrayAsync($"https://ftp.ncbi.nlm.nih.gov/genomes/all/{path}/{name}"));
    return target;
}

// ---- helix step parameters per pentamer (the step from its centre base to the next) ---------------------------------------------------
static int Code(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };
var step = new double[1024, 3]; var known = new bool[1024]; // tilt, roll, twist
foreach (var line in File.ReadLines("data/genomes/eukaryotes/shape/pentamers.txt"))
{
    var f = line.Split(' ');
    int k = 0; foreach (char c in f[0]) k = k * 4 + Code(c);
    double V(int i) => double.Parse(f[1 + i], CultureInfo.InvariantCulture);
    step[k, 0] = V(33); step[k, 1] = V(37); step[k, 2] = V(50); known[k] = true;
    int rc = 0; for (int i = 4; i >= 0; i--) rc = rc * 4 + (3 - Code(f[0][i]));
    if (!known[rc]) { step[rc, 0] = -V(32); step[rc, 1] = V(36); step[rc, 2] = V(49); }
}
double[] Column(int j) => Enumerable.Range(0, 1024).Select(k => step[k, j]).Order().ToArray();
int Tertile(double[] sorted, double v) => v < sorted[341] ? 0 : v < sorted[683] ? 1 : 2;
var rolls = Column(1); var twists = Column(2);
var helixState = Enumerable.Range(0, 1024).Select(k => Tertile(twists, step[k, 2]) * 3 + Tertile(rolls, step[k, 1])).ToArray();
var rotation = Enumerable.Range(0, 1024).Select(k => StepRotation(step[k, 0], step[k, 1], step[k, 2])).ToArray();
int helixSteps = window - 4;
static int Pentamer(byte[] w, int i) => (((w[i] * 4 + w[i + 1]) * 4 + w[i + 2]) * 4 + w[i + 3]) * 4 + w[i + 4];

// ---- Z-curve: A (1,1,1), C (-1,1,-1), G (1,-1,-1), T (-1,-1,1); a triplet's displacement has odd coordinates, so it is never zero ------
int[] zx = [1, -1, 1, -1], zy = [1, 1, -1, -1], zz = [1, -1, -1, 1];
var triplet = new (double X, double Y, double Z)[64]; var octant = new int[64];
for (int k = 0; k < 64; k++)
{
    int a = k / 16, b = k / 4 % 4, c = k % 4;
    double x = zx[a] + zx[b] + zx[c], y = zy[a] + zy[b] + zy[c], z = zz[a] + zz[b] + zz[c], n = Math.Sqrt(x * x + y * y + z * z);
    triplet[k] = (x / n, y / n, z / n);
    octant[k] = (x > 0 ? 4 : 0) + (y > 0 ? 2 : 0) + (z > 0 ? 1 : 0);
}
static int Triplet(byte[] w, int i) => (w[i] * 4 + w[i + 1]) * 4 + w[i + 2];
double Turn(int p, int q)
{
    var (a, b) = (triplet[p], triplet[q]);
    return Math.Acos(Math.Clamp(a.X * b.X + a.Y * b.Y + a.Z * b.Z, -1, 1)) * 180 / Math.PI;
}

// ---- features and state sequences ------------------------------------------------------------------------------------------------------
int[] LetterStates(byte[] w) => Array.ConvertAll(w, b => (int)b);
int[] HelixStates(byte[] w) { var s = new int[helixSteps]; for (int i = 0; i < s.Length; i++) s[i] = helixState[Pentamer(w, i)]; return s; }
int[] ZStates(byte[] w) { var s = new int[window - 2]; for (int i = 0; i < s.Length; i++) s[i] = octant[Triplet(w, i)]; return s; }
double[] LetterFeatures(byte[] w)
{
    var f = new double[window * 3];
    for (int i = 0; i < window; i++) if (w[i] < 3) f[i * 3 + w[i]] = 1;
    return f;
}
double[] PairFeatures(byte[] w)
{
    var f = new double[window * 3 + (window - 1) * 9];
    LetterFeatures(w).CopyTo(f, 0);
    for (int i = 0; i < window - 1; i++) if (w[i] < 3 && w[i + 1] < 3) f[window * 3 + i * 9 + w[i] * 3 + w[i + 1]] = 1;
    return f;
}
(double Bend, double Phase) Net(byte[] w)
{
    double[] r = [1, 0, 0, 0, 1, 0, 0, 0, 1];
    for (int i = 0; i < helixSteps; i++) r = Mul(r, rotation[Pentamer(w, i)]);
    return (Math.Acos(Math.Clamp(r[8], -1, 1)) * 180 / Math.PI, Math.Atan2(r[3] - r[1], r[0] + r[4]));
}
double[] HelixFeatures(byte[] w)
{
    var f = new double[helixSteps * 3 + 3];
    for (int i = 0; i < helixSteps; i++) { int k = Pentamer(w, i); for (int j = 0; j < 3; j++) f[i * 3 + j] = step[k, j]; }
    var (bend, phase) = Net(w);
    f[^3] = bend; f[^2] = Math.Cos(phase); f[^1] = Math.Sin(phase);
    return f;
}
double[] ZFeatures(byte[] w)
{
    var f = new double[(window - 2) * 3 + window - 5];
    for (int i = 0; i < window - 2; i++)
    {
        var (x, y, z) = triplet[Triplet(w, i)];
        f[i * 3] = x; f[i * 3 + 1] = y; f[i * 3 + 2] = z;
    }
    for (int i = 0; i < window - 5; i++) f[(window - 2) * 3 + i] = Turn(Triplet(w, i), Triplet(w, i + 3));
    return f;
}

(string Name, bool Angle, Func<List<byte[]>, List<byte[]>, Func<byte[], double>> Train)[] arms =
[
    ("composition", false, TrainComposition),
    ("letters", false, (p, n) => TrainChain(p, n, LetterStates, 4)),
    ("helix chain", true, (p, n) => TrainChain(p, n, HelixStates, 9)),
    ("helix logit", true, (p, n) => TrainLogistic(p, n, HelixFeatures)),
    ("Z chain", true, (p, n) => TrainChain(p, n, ZStates, 8)),
    ("Z logit", true, (p, n) => TrainLogistic(p, n, ZFeatures)),
    ("letters logit", false, (p, n) => TrainLogistic(p, n, LetterFeatures)),
    ("letters + helix", false, (p, n) => TrainLogistic(p, n, w => [.. LetterFeatures(w), .. HelixFeatures(w)])),
    ("letters + Z", false, (p, n) => TrainLogistic(p, n, w => [.. LetterFeatures(w), .. ZFeatures(w)])),
    ("pairs logit", false, (p, n) => TrainLogistic(p, n, PairFeatures)),
    ("pairs + helix", false, (p, n) => TrainLogistic(p, n, w => [.. PairFeatures(w), .. HelixFeatures(w)])),
];

// ---- genomes and sites -----------------------------------------------------------------------------------------------------------------
var all = new List<(string Label, SiteSet Starts, SiteSet[] Ends)>();
foreach (var (label, path) in sources)
{
    string fasta = await FetchAsync(path, "_genomic.fna.gz"), gff = await FetchAsync(path, "_genomic.gff.gz");
    var records = FastaReader.ReadRecords(fasta).ToDictionary(r => r.Id, r => Array.ConvertAll(r.Sequence.ToUpperInvariant().ToCharArray(), c => (byte)Code(c)));
    all.Add(SitesOf(label, records, ReadGenes(gff), window));
    var (starts, ends) = (all[^1].Starts, all[^1].Ends);
    Log($"{label}: {records.Values.Sum(r => (long)r.Length):N0} bp, {starts.Positives.Count:N0} starts ({starts.PositiveFlags.Count(f => f):N0} inside a same-strand gene), " +
        $"{starts.Negatives.Count:N0} internal ATG/GTG/TTG ({starts.NegativeFlags.Count(f => f):N0} in frame); {ends[0].Positives.Count:N0} ends, {ends[1].Negatives.Count:N0} out-of-frame stops");
}

// ---- the check, per set ----------------------------------------------------------------------------------------------------------------
var startScores = new Dictionary<(string, string), Result>();
var ecoliModels = new Dictionary<string, Func<byte[], double>[]>();
string[] setNames = ["starts", "end-before / codon", "end-before / stop", "end-after / codon", "end-after / stop"];
for (int s = 0; s < (startsOnly ? 1 : setNames.Length); s++)
{
    Console.WriteLine();
    Console.WriteLine($"== {setNames[s]} (window {window}; held-out genes; FP = internal sites hit at the cutoff finding half of the real ones)");
    foreach (var genome in all)
    {
        var set = s == 0 ? genome.Starts : genome.Ends[s - 1];
        int count = s == 0 ? arms.Length : arms.Length - 2;
        var results = new Result[count];
        Parallel.For(0, count, new ParallelOptions { MaxDegreeOfParallelism = 4 }, a =>
        {
            var (result, models) = Evaluate(set, arms[a].Train);
            results[a] = result;
            if (s == 0) lock (startScores) { startScores[(genome.Label, arms[a].Name)] = result; if (genome.Label == "E. coli") ecoliModels[arms[a].Name] = models; }
        });
        Console.WriteLine($"  {genome.Label}");
        for (int a = 0; a < count; a++)
            Console.WriteLine($"    {arms[a].Name,-16} AUC {results[a].Auc:F3} (se {results[a].Error:F3})  FP {results[a].FalseShare,6:P1}" +
                (s > 0 ? "" : $"  hits a gene {results[a].FalseShare * set.Negatives.Count / set.Positives.Count,5:F2}  in-frame AUC {results[a].InFrameAuc:F3}  coding-upstream starts AUC {results[a].CodingAuc:F3}"));
    }
    Log("done");
}

Console.WriteLine();
Console.WriteLine("== Rule (starts): an angle arm >= composition + 0.02 AUC and FP <= 1%, in >= 2 of 3 genomes");
foreach (var arm in arms.Where(a => a.Angle))
{
    var verdicts = all.Select(g =>
    {
        var (r, c) = (startScores[(g.Label, arm.Name)], startScores[(g.Label, "composition")]);
        return (g.Label, Gain: r.Auc - c.Auc, r.FalseShare, Pass: r.Auc - c.Auc >= 0.02 && r.FalseShare <= 0.01);
    }).ToList();
    Console.WriteLine($"  {arm.Name,-12} {string.Join("; ", verdicts.Select(v => $"{v.Label} {v.Gain:+0.000;-0.000} / {v.FalseShare:P1} {(v.Pass ? "pass" : "fail")}"))} => {(verdicts.Count(v => v.Pass) >= 2 ? "PASS" : "FAIL")}");
}

// ---- one rule for the three? -----------------------------------------------------------------------------------------------------------
Console.WriteLine();
Console.WriteLine("== Starts, trained on one genome (row), AUC on another (column); the diagonal is held out");
foreach (string name in new[] { "composition", "letters", "helix chain", "Z chain" })
{
    var train = arms.Single(a => a.Name == name).Train;
    foreach (var from in all)
    {
        var model = train(from.Starts.Positives, from.Starts.Negatives);
        Console.WriteLine($"  {name,-12} {from.Label,-14} " + string.Join("  ", all.Select(to => to.Label == from.Label
            ? $"[{startScores[(to.Label, name)].Auc:F3}]" : $" {Auc(Scores(to.Starts.Positives, model), Scores(to.Starts.Negatives, model)):F3} ")));
    }
}

// ---- the angles themselves -------------------------------------------------------------------------------------------------------------
Console.WriteLine();
Console.WriteLine("== The angles before real starts against the same place before internal ATG/GTG/TTG (d = difference in standard deviations)");
var profiles = new List<double[]>();
foreach (var genome in all)
{
    var (real, inside) = (genome.Starts.Positives, genome.Starts.Negatives);
    var realTwist = real.Select(w => Enumerable.Range(0, helixSteps).Sum(i => step[Pentamer(w, i), 2])).ToArray();
    var insideTwist = inside.Select(w => Enumerable.Range(0, helixSteps).Sum(i => step[Pentamer(w, i), 2])).ToArray();
    var realBend = real.Select(w => Net(w).Bend).ToArray(); var insideBend = inside.Select(w => Net(w).Bend).ToArray();
    var realTurn = real.Select(w => Enumerable.Range(0, window - 5).Average(i => Turn(Triplet(w, i), Triplet(w, i + 3)))).ToArray();
    var insideTurn = inside.Select(w => Enumerable.Range(0, window - 5).Average(i => Turn(Triplet(w, i), Triplet(w, i + 3)))).ToArray();
    Console.WriteLine($"  {genome.Label}: {Compare("twist over the window", realTwist, insideTwist)}; {Compare("net bend", realBend, insideBend)}; {Compare("Z-curve turn per codon", realTurn, insideTurn)}");
    var profile = new double[helixSteps * 3];
    for (int i = 0; i < helixSteps; i++) for (int j = 0; j < 3; j++)
        profile[i * 3 + j] = EffectSize(real.Select(w => step[Pentamer(w, i), j]).ToArray(), inside.Select(w => step[Pentamer(w, i), j]).ToArray());
    profiles.Add(profile);
    string[] parameters = ["tilt", "roll", "twist"];
    Console.WriteLine("    largest steps: " + string.Join(", ", Enumerable.Range(0, profile.Length).OrderByDescending(i => Math.Abs(profile[i])).Take(6)
        .Select(i => $"{parameters[i % 3]} at {i / 3 + 2 - window} d {profile[i]:+0.00;-0.00}")));
    var letters = from i in Enumerable.Range(0, window) from b in Enumerable.Range(0, 4)
                  select (i, b, p: real.Count(w => w[i] == b) / (double)real.Count, q: inside.Count(w => w[i] == b) / (double)inside.Count);
    Console.WriteLine("    largest letters: " + string.Join(", ", letters.OrderByDescending(c => c.p - c.q).Take(6).Select(c => $"{"ACGT"[c.b]} at {c.i - window} {c.p:P0} vs {c.q:P0}")));
    // The octants carry signs of (purine - pyrimidine, amino - keto, weak - strong).
    var cells = from i in Enumerable.Range(0, window - 2) from o in Enumerable.Range(0, 8)
                let p = real.Count(w => octant[Triplet(w, i)] == o) / (double)real.Count
                let q = inside.Count(w => octant[Triplet(w, i)] == o) / (double)inside.Count
                select (i, o, p, q);
    Console.WriteLine("    largest Z-curve directions: " + string.Join(", ", cells.OrderByDescending(c => Math.Abs(c.p - c.q)).Take(4)
        .Select(c => $"({((c.o & 4) > 0 ? '+' : '-')}{((c.o & 2) > 0 ? '+' : '-')}{((c.o & 1) > 0 ? '+' : '-')}) at {c.i - window} {c.p:P0} vs {c.q:P0}")));
}
for (int a = 0; a < 3; a++) for (int b = a + 1; b < 3; b++)
    Console.WriteLine($"  helix effect profiles, {all[a].Label} against {all[b].Label}: r = {Correlation(profiles[a], profiles[b]):F2}");

// ---- sanity: internal sites posing as starts must score 0.5 -----------------------------------------------------------------------------
Console.WriteLine();
Console.WriteLine("== Sanity: random internal sites posing as starts (expect 0.50)");
foreach (var genome in all)
{
    var set = genome.Starts; var random = new Random(7);
    var order = Enumerable.Range(0, set.Negatives.Count).ToArray(); random.Shuffle(order);
    var fake = order[..set.Positives.Count]; var rest = order[set.Positives.Count..];
    var posing = new SiteSet([.. fake.Select(i => set.Negatives[i])], [.. fake.Select(i => set.NegativeFolds[i])], [.. fake.Select(_ => false)],
        [.. rest.Select(i => set.Negatives[i])], [.. rest.Select(i => set.NegativeFolds[i])], [.. rest.Select(i => set.NegativeFlags[i])]);
    Console.WriteLine($"  {genome.Label,-14} " + string.Join("  ", arms.Where(a => a.Name is "letters" or "helix chain" or "helix logit" or "Z chain" or "Z logit")
        .Select(a => $"{a.Name} {Evaluate(posing, a.Train).Result.Auc:F3}")));
}

// ---- E. coli starts confirmed by N-terminal sequencing (StartLink authors' set), as in gene_finding_check.cs ----------------------------
Console.WriteLine();
const string verified = "https://raw.githubusercontent.com/gatech-genemark/StartLink-exp/HEAD/data/verified/Escherichia_coli_K_12_substr__MG1655_uid57779/";
var fastaLines = (await http.GetStringAsync(verified + "sequence.fasta")).Split('\n');
if (fastaLines.Count(l => l.StartsWith('>')) != 1) throw new InvalidOperationException("The confirmed set's FASTA holds more than one record.");
var forward = Array.ConvertAll(string.Concat(fastaLines.Where(l => !l.StartsWith('>')).Select(l => l.Trim())).ToUpperInvariant().ToCharArray(), c => (byte)Code(c));
var backward = ReverseComplement(forward);
var foldOf = new Dictionary<string, int>();
for (int i = 0; i < all[0].Starts.Positives.Count; i++) foldOf[string.Concat(all[0].Starts.Positives[i])] = all[0].Starts.PositiveFolds[i];
var confirmed = new List<(byte[] Window, int Fold)>(); int rows = 0, differ = 0;
foreach (var line in (await http.GetStringAsync(verified + "verified.gff")).Split('\n'))
{
    var f = line.TrimEnd('\r').Split('\t');
    if (line.StartsWith('#') || f.Length < 9 || f[2] != "CDS") continue;
    rows++;
    int from = int.Parse(f[3], CultureInfo.InvariantCulture) - 1, to = int.Parse(f[4], CultureInfo.InvariantCulture);
    var (strand, at) = f[6] == "-" ? (backward, backward.Length - to) : (forward, from);
    if (at < window || !IsStart(strand, at)) continue;
    var w = strand[(at - window)..at];
    if (w.Contains((byte)4)) continue;
    bool same = foldOf.TryGetValue(string.Concat(w), out int fold);
    if (!same) differ++;
    confirmed.Add((w, fold));
}
Console.WriteLine($"== E. coli: {confirmed.Count} of {rows} lab-confirmed starts used, {differ} of them not an NCBI start used above; AUC against the held-out half's internal sites");
foreach (var arm in arms)
{
    var models = ecoliModels[arm.Name]; // models[f] was trained on fold f and is scored on the other
    double auc = 0, share = 0;
    for (int f = 0; f < 2; f++)
    {
        var p = Scores(confirmed.Where(c => c.Fold != f).Select(c => c.Window).ToList(), models[f]);
        var n = Scores(all[0].Starts.Negatives.Where((_, i) => all[0].Starts.NegativeFolds[i] != f).ToList(), models[f]);
        auc += Auc(p, n) / 2; share += FalseShare(p, n) / 2;
    }
    Console.WriteLine($"    {arm.Name,-16} AUC {auc:F3}  FP {share:P1}   (annotated: {startScores[("E. coli", arm.Name)].Auc:F3}, {startScores[("E. coli", arm.Name)].FalseShare:P1})");
}
Log("finished");

// ---- sites ---------------------------------------------------------------------------------------------------------------------------------
static List<(string Record, int From, int To, bool Reverse)> ReadGenes(string gff)
{
    using var reader = new StreamReader(new GZipStream(File.OpenRead(gff), CompressionMode.Decompress));
    var parts = new Dictionary<string, List<(string, int, int, bool)>>(); var skipped = new HashSet<string>();
    while (reader.ReadLine() is { } line)
    {
        if (line.StartsWith('#')) continue;
        var f = line.Split('\t');
        if (f.Length < 9 || f[2] != "CDS") continue;
        string id = f[0] + "|" + f[8].Split(';').First(a => a.StartsWith("ID=", StringComparison.Ordinal));
        if (f[8].Contains("pseudo=true", StringComparison.Ordinal) || f[8].Contains("partial=true", StringComparison.Ordinal)) skipped.Add(id);
        if (!parts.TryGetValue(id, out var list)) parts[id] = list = [];
        list.Add((f[0], int.Parse(f[3], CultureInfo.InvariantCulture) - 1, int.Parse(f[4], CultureInfo.InvariantCulture), f[6] == "-"));
    }
    return [.. parts.Where(p => p.Value.Count == 1 && !skipped.Contains(p.Key)).Select(p => p.Value[0])];
}

static (string, SiteSet, SiteSet[]) SitesOf(string label, Dictionary<string, byte[]> records, List<(string Record, int From, int To, bool Reverse)> genes, int window)
{
    var starts = new SiteSet(); SiteSet[] ends = [new(), new(), new(), new()];
    var random = new Random(1);
    int index = 0;
    foreach (var strandGenes in genes.GroupBy(g => (g.Record, g.Reverse)).OrderBy(g => g.Key.Record, StringComparer.Ordinal).ThenBy(g => g.Key.Reverse))
    {
        var forward = records[strandGenes.Key.Record];
        var s = strandGenes.Key.Reverse ? ReverseComplement(forward) : forward;
        var placed = strandGenes.Select(g => g.Reverse ? (From: s.Length - g.To, To: s.Length - g.From) : (g.From, g.To))
            .Where(g => g.From >= window && g.To + window <= s.Length && g.To - g.From >= minGene && (g.To - g.From) % 3 == 0 && IsStart(s, g.From) && IsStop(s, g.To - 3))
            .DistinctBy(g => g.To).OrderBy(g => g.From).ToList();
        var coding = new bool[s.Length];
        foreach (var g in placed) Array.Fill(coding, true, g.From, g.To - g.From);
        var realStarts = placed.Select(g => g.From).ToHashSet(); var realStops = placed.Select(g => g.To - 3).ToHashSet();
        foreach (var (from, to) in placed)
        {
            // Blocks of 25 neighbours on one strand, so most operons stay whole within a fold.
            int fold = index++ / 25 % 2;
            bool upstreamCoding = true;
            for (int i = from - window; i < from; i++) upstreamCoding &= coding[i];
            Add(starts, true, s, from - window, fold, upstreamCoding);
            Add(ends[0], true, s, to - 3 - window, fold, false); Add(ends[1], true, s, to - 3 - window, fold, false);
            Add(ends[2], true, s, to, fold, false); Add(ends[3], true, s, to, fold, false);
            for (int t = from + guard; t < to - guard; t++)
            {
                if (IsStart(s, t) && !realStarts.Contains(t)) Add(starts, false, s, t - window, fold, (t - from) % 3 == 0);
                if ((t - from) % 3 != 0 && IsStop(s, t) && !realStops.Contains(t)) { Add(ends[1], false, s, t - window, fold, false); Add(ends[3], false, s, t + 3, fold, false); }
            }
            int codons = (to - from - 2 * guard) / 3;
            for (int n = 0; n < decoyCodonsPerGene && codons > 0; n++)
            {
                int t = from + guard + 3 * random.Next(codons);
                Add(ends[0], false, s, t - window, fold, true); Add(ends[2], false, s, t + 3, fold, true);
            }
        }
    }
    return (label, starts, ends);

    void Add(SiteSet set, bool positive, byte[] s, int at, int fold, bool flag)
    {
        var w = s[at..(at + window)];
        if (w.Contains((byte)4)) return;
        if (positive) { set.Positives.Add(w); set.PositiveFolds.Add(fold); set.PositiveFlags.Add(flag); }
        else { set.Negatives.Add(w); set.NegativeFolds.Add(fold); set.NegativeFlags.Add(flag); }
    }
}
static bool IsStart(byte[] s, int i) => s[i] is 0 or 2 or 3 && s[i + 1] == 3 && s[i + 2] == 2;
static bool IsStop(byte[] s, int i) => s[i] == 3 && ((s[i + 1] == 0 && s[i + 2] is 0 or 2) || (s[i + 1] == 2 && s[i + 2] == 0));
static byte[] ReverseComplement(byte[] s) { var r = new byte[s.Length]; for (int i = 0; i < s.Length; i++) r[s.Length - 1 - i] = s[i] == 4 ? (byte)4 : (byte)(3 - s[i]); return r; }

// ---- models --------------------------------------------------------------------------------------------------------------------------------
static (Result Result, Func<byte[], double>[] Models) Evaluate(SiteSet set, Func<List<byte[]>, List<byte[]>, Func<byte[], double>> train)
{
    var parts = new Result[2]; var models = new Func<byte[], double>[2];
    for (int f = 0; f < 2; f++)
    {
        models[f] = train([.. set.Positives.Where((_, i) => set.PositiveFolds[i] == f)], [.. set.Negatives.Where((_, i) => set.NegativeFolds[i] == f)]);
        var testP = Enumerable.Range(0, set.Positives.Count).Where(i => set.PositiveFolds[i] != f).ToList();
        var testN = Enumerable.Range(0, set.Negatives.Count).Where(i => set.NegativeFolds[i] != f).ToList();
        var p = Scores([.. testP.Select(i => set.Positives[i])], models[f]); var n = Scores([.. testN.Select(i => set.Negatives[i])], models[f]);
        double auc = Auc(p, n);
        // Hanley and McNeil 1982
        double q1 = auc / (2 - auc), q2 = 2 * auc * auc / (1 + auc);
        double variance = (auc * (1 - auc) + (p.Length - 1) * (q1 - auc * auc) + (n.Length - 1) * (q2 - auc * auc)) / ((double)p.Length * n.Length);
        parts[f] = new Result(auc, variance, FalseShare(p, n), Auc(p, [.. n.Where((_, i) => set.NegativeFlags[testN[i]])]), Auc([.. p.Where((_, i) => set.PositiveFlags[testP[i]])], n));
    }
    return (new Result((parts[0].Auc + parts[1].Auc) / 2, Math.Sqrt(parts[0].Error + parts[1].Error) / 2, (parts[0].FalseShare + parts[1].FalseShare) / 2,
        (parts[0].InFrameAuc + parts[1].InFrameAuc) / 2, (parts[0].CodingAuc + parts[1].CodingAuc) / 2), models);
}
static double[] Scores(List<byte[]> windows, Func<byte[], double> model) => windows.AsParallel().AsOrdered().WithDegreeOfParallelism(4).Select(model).ToArray();
static double Auc(double[] p, double[] n)
{
    if (p.Length == 0 || n.Length == 0) return double.NaN;
    var values = p.Concat(n).ToArray(); var real = new bool[values.Length]; Array.Fill(real, true, 0, p.Length);
    Array.Sort(values, real);
    double ranks = 0;
    for (int i = 0; i < values.Length;)
    {
        int j = i, hits = 0;
        while (j < values.Length && values[j] == values[i]) if (real[j++]) hits++;
        ranks += hits * (i + 1 + j) / 2.0;
        i = j;
    }
    return (ranks - p.Length * (p.Length + 1.0) / 2) / ((double)p.Length * n.Length);
}
static double FalseShare(double[] p, double[] n) { var sorted = p.Order().ToArray(); double cut = sorted[sorted.Length / 2]; return n.Count(v => v >= cut) / (double)n.Length; }

static Func<byte[], double> TrainComposition(List<byte[]> positives, List<byte[]> negatives)
{
    double[] Shares(List<byte[]> ws) { var c = new double[4]; foreach (var w in ws) foreach (byte b in w) c[b]++; double t = c.Sum(); return [.. c.Select(v => v / t)]; }
    var (p, n) = (Shares(positives), Shares(negatives));
    var log = Enumerable.Range(0, 4).Select(b => Math.Log(p[b] / n[b])).ToArray();
    return w => { double s = 0; foreach (byte b in w) s += log[b]; return s; };
}
static Func<byte[], double> TrainChain(List<byte[]> positives, List<byte[]> negatives, Func<byte[], int[]> states, int count)
{
    int length = states(positives[0]).Length;
    double[,,] Fit(List<byte[]> ws)
    {
        var c = new double[length, count, count]; // position, previous state, state; position 0 keeps its marginal in row 0
        foreach (var w in ws) { var s = states(w); c[0, 0, s[0]]++; for (int i = 1; i < length; i++) c[i, s[i - 1], s[i]]++; }
        for (int i = 0; i < length; i++)
        {
            // Rare transitions lean on the position's own state shares, with the weight of `count` observations.
            var share = new double[count]; double total = 0;
            for (int a = 0; a < count; a++) for (int b = 0; b < count; b++) { share[b] += c[i, a, b]; total += c[i, a, b]; }
            for (int b = 0; b < count; b++) share[b] = (share[b] + 0.5) / (total + 0.5 * count);
            for (int a = 0; a < count; a++)
            {
                double row = 0; for (int b = 0; b < count; b++) row += c[i, a, b];
                for (int b = 0; b < count; b++) c[i, a, b] = Math.Log((c[i, a, b] + count * share[b]) / (row + count));
            }
        }
        return c;
    }
    var (p, n) = (Fit(positives), Fit(negatives));
    return w =>
    {
        var s = states(w); double sum = p[0, 0, s[0]] - n[0, 0, s[0]];
        for (int i = 1; i < length; i++) sum += p[i, s[i - 1], s[i]] - n[i, s[i - 1], s[i]];
        return sum;
    };
}
static Func<byte[], double> TrainLogistic(List<byte[]> positives, List<byte[]> negatives, Func<byte[], double[]> features)
{
    var order = Enumerable.Range(0, negatives.Count).ToArray(); new Random(3).Shuffle(order);
    var x = positives.Concat(order.Take(positives.Count * negativesPerPositive).Select(i => negatives[i])).Select(features).ToArray();
    int d = x[0].Length, m = d + 1;
    var mean = new double[d]; var deviation = new double[d];
    for (int j = 0; j < d; j++) { mean[j] = x.Average(r => r[j]); deviation[j] = Math.Max(1e-9, Math.Sqrt(x.Average(r => (r[j] - mean[j]) * (r[j] - mean[j])))); }
    double[] Standard(double[] r) { var z = new double[m]; for (int j = 0; j < d; j++) z[j] = (r[j] - mean[j]) / deviation[j]; z[d] = 1; return z; }
    for (int i = 0; i < x.Length; i++) x[i] = Standard(x[i]);
    var beta = new double[m];
    for (int round = 0; round < 12; round++)
    {
        var h = new double[m][]; for (int j = 0; j < m; j++) h[j] = new double[m];
        var g = new double[m];
        for (int i = 0; i < x.Length; i++)
        {
            double p = 1 / (1 + Math.Exp(-Dot(x[i], beta))), weight = Math.Max(1e-6, p * (1 - p)), error = (i < positives.Count ? 1 : 0) - p;
            for (int j = 0; j < m; j++) { g[j] += error * x[i][j]; AddScaled(h[j], x[i], weight * x[i][j], j + 1); }
        }
        for (int j = 0; j < d; j++) { g[j] -= ridge * beta[j]; h[j][j] += ridge; }
        h[d][d] += 1e-9;
        var change = SolveCholesky(h, g);
        double largest = 0;
        for (int j = 0; j < m; j++) { beta[j] += change[j]; largest = Math.Max(largest, Math.Abs(change[j])); }
        if (largest < 1e-5) break;
    }
    return w => Dot(Standard(features(w)), beta);
}
static double Dot(double[] a, double[] b)
{
    int i = 0; var sum = Vector<double>.Zero;
    for (; i <= a.Length - Vector<double>.Count; i += Vector<double>.Count) sum += new Vector<double>(a, i) * new Vector<double>(b, i);
    double s = Vector.Sum(sum); for (; i < a.Length; i++) s += a[i] * b[i];
    return s;
}
static void AddScaled(double[] target, double[] source, double scale, int length)
{
    int i = 0; var v = new Vector<double>(scale);
    for (; i <= length - Vector<double>.Count; i += Vector<double>.Count) (new Vector<double>(target, i) + v * new Vector<double>(source, i)).CopyTo(target, i);
    for (; i < length; i++) target[i] += scale * source[i];
}
// h holds the lower triangle and is overwritten.
static double[] SolveCholesky(double[][] h, double[] g)
{
    int m = g.Length; var y = (double[])g.Clone();
    for (int i = 0; i < m; i++)
        for (int j = 0; j <= i; j++)
        {
            double s = h[i][j]; for (int k = 0; k < j; k++) s -= h[i][k] * h[j][k];
            h[i][j] = i == j ? Math.Sqrt(s) : s / h[j][j];
        }
    for (int i = 0; i < m; i++) { for (int k = 0; k < i; k++) y[i] -= h[i][k] * y[k]; y[i] /= h[i][i]; }
    for (int i = m - 1; i >= 0; i--) { for (int k = i + 1; k < m; k++) y[i] -= h[k][i] * y[k]; y[i] /= h[i][i]; }
    return y;
}

// ---- geometry and statistics ---------------------------------------------------------------------------------------------------------------
static double[] Mul(double[] a, double[] b)
{
    var r = new double[9];
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) r[i * 3 + j] = a[i * 3] * b[j] + a[i * 3 + 1] * b[3 + j] + a[i * 3 + 2] * b[6 + j];
    return r;
}
static double[] Rz(double deg) { double a = deg * Math.PI / 180, c = Math.Cos(a), s = Math.Sin(a); return [c, -s, 0, s, c, 0, 0, 0, 1]; }
static double[] Ry(double deg) { double a = deg * Math.PI / 180, c = Math.Cos(a), s = Math.Sin(a); return [c, 0, s, 0, 1, 0, -s, 0, c]; }
static double[] StepRotation(double tilt, double roll, double twist) // 3DNA, Lu & Olson 2003
{
    double gamma = Math.Sqrt(tilt * tilt + roll * roll), phi = gamma < 1e-9 ? 0 : Math.Atan2(tilt, roll) * 180 / Math.PI;
    return Mul(Mul(Rz(twist / 2 - phi), Ry(gamma)), Rz(twist / 2 + phi));
}
static double EffectSize(double[] a, double[] b)
{
    double ma = a.Average(), mb = b.Average(), va = a.Average(v => (v - ma) * (v - ma)), vb = b.Average(v => (v - mb) * (v - mb));
    return (ma - mb) / Math.Sqrt((va + vb) / 2);
}
static string Compare(string name, double[] real, double[] inside) => $"{name} {real.Average():F1}° vs {inside.Average():F1}° (d {EffectSize(real, inside):+0.00;-0.00})";
static double Correlation(double[] a, double[] b)
{
    double ma = a.Average(), mb = b.Average();
    return a.Zip(b, (x, y) => (x - ma) * (y - mb)).Sum() / Math.Sqrt(a.Sum(x => (x - ma) * (x - ma)) * b.Sum(y => (y - mb) * (y - mb)));
}

internal sealed record Result(double Auc, double Error, double FalseShare, double InFrameAuc, double CodingAuc);
internal sealed record SiteSet(List<byte[]> Positives, List<int> PositiveFolds, List<bool> PositiveFlags, List<byte[]> Negatives, List<int> NegativeFolds, List<bool> NegativeFlags)
{
    public SiteSet() : this([], [], [], [], [], []) { }
}
