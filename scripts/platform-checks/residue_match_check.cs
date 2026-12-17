#:project ../../SequenceAnalise/SequenceAnalise.csproj
#:property PublishAot=false
using System.IO.Compression;
using System.Text.RegularExpressions;
using SequenceAnalyses;

// Run from the repo root (the genomes in data/genomes/eukaryotes/, kept on disk); no database. Release: dotnet run -c Release.
// L41 phase 5, gene matching (fixed 2026-12-17 before its run). GeneMatching pairs genes as reciprocal best hits (RBH) under the platform's
// candidate rule (>= 500 aa: long genes; else within +-10% of length), each gene's stored windows its own query. Today it reads the codon
// layer's int8 27. Arms, on the same two eukaryote pairs as gene_match_check.cs:
// - int8 27: ZCurveCodonProfile from the CDS (what gene_profile_codon holds), its score;
// - residue 27: ZCurveResidueProfile.ToCodonProfile() (the 4-bit 27 re-encoded as int8), the codon score;
// - residue 41: ZCurveResidueProfile, its own score over all 41 numbers.
// Judged by NCBI protein names: the share of RBH pairs with informative names on both sides that share the normalized name (all lengths).
// Rule: a residue arm passes if its share is >= 70% and at most 1 point under the int8 27's, in both pairs; residue 41 is preferred if it
// passes and is at least the residue 27's in both pairs. Writes ResidueMatch_Check.csv.
var folder = args.Length > 0 ? args[0] : "data/genomes/eukaryotes";
var output = args.Length > 1 ? args[1] : "ResidueMatch_Check.csv";
const double floorShare = 0.70, allowedDrop = 0.01;
var pairs = new[]
{
    ("Podospora", "GCF_035222275.1_CBS112042p_1.0", "GCF_035222375.1_CBS415.72m_1.0"),
    ("Nelumbo", "GCF_055504915.1_China_Antique-T2T", "GCF_056320005.1_American_lotus-T2T"),
};
string[] arms = ["int8 27", "residue 27", "residue 41"];
var rows = new List<string> { "pair,arm,length_class,genes_a,genes_b,rbh,rbh_named,rbh_same_name,share_same_name,pairs_shared_with_int8" };
var shares = new Dictionary<(string Pair, string Arm), double>();
foreach (var (label, a, b) in pairs)
{
    var genesA = Read(Path.Combine(folder, a + "_cds_from_genomic.fna.gz"));
    var genesB = Read(Path.Combine(folder, b + "_cds_from_genomic.fna.gz"));
    Console.WriteLine($"{label}: {genesA.Count} / {genesB.Count} genes >= 50 aa (longest isoform)");
    var codonA = Codon(genesA); var codonB = Codon(genesB);
    var residueA = Residue(genesA); var residueB = Residue(genesB);
    var rebuiltA = residueA.ToCodonProfile(); var rebuiltB = residueB.ToCodonProfile();
    var residues = (genesA.Select(g => g.Residues).ToArray(), genesB.Select(g => g.Residues).ToArray());

    var results = new Dictionary<string, List<(int A, int B)>>();
    foreach (var arm in arms)
    {
        var stopwatch = System.Diagnostics.Stopwatch.StartNew();
        Func<int, Func<int, double>> forward, backward;
        if (arm == "residue 41")
        {
            forward = i => { var q = ZCurveResidueProfile.QueryFromFeatures(residueA.WindowsOf(i)); return j => residueB.Score(q, j); };
            backward = j => { var q = ZCurveResidueProfile.QueryFromFeatures(residueB.WindowsOf(j)); return i => residueA.Score(q, i); };
        }
        else
        {
            var (pa, pb) = arm == "int8 27" ? (codonA, codonB) : (rebuiltA, rebuiltB);
            forward = i => { var q = ZCurveCodonProfile.QueryFromFeatures(pa.WindowsOf(i)); return j => pb.Score(q, j); };
            backward = j => { var q = ZCurveCodonProfile.QueryFromFeatures(pb.WindowsOf(j)); return i => pa.Score(q, i); };
        }
        var ab = BestAll(residues.Item1, residues.Item2, forward);
        var ba = BestAll(residues.Item2, residues.Item1, backward);
        results[arm] = Enumerable.Range(0, genesA.Count).Where(i => ab[i] >= 0 && ba[ab[i]] == i).Select(i => (i, ab[i])).ToList();
        Console.WriteLine($"  {arm}: {results[arm].Count} RBH pairs, {stopwatch.Elapsed.TotalSeconds:F0} s");
    }
    var int8Pairs = results["int8 27"].ToHashSet();
    foreach (var arm in arms)
        foreach (var lengthClass in new[] { "all", "short", "long" })
        {
            bool In(Gene g) => lengthClass == "all" || (lengthClass == "long") == (g.Residues >= ZCurveGeneProfile.LongResidues);
            var rbh = results[arm].Where(p => In(genesA[p.A])).ToList();
            var named = rbh.Where(p => genesA[p.A].Name is not null && genesB[p.B].Name is not null).ToList();
            int same = named.Count(p => genesA[p.A].Name == genesB[p.B].Name);
            double share = named.Count == 0 ? double.NaN : same / (double)named.Count;
            if (lengthClass == "all") shares[(label, arm)] = share;
            var row = $"{label},{arm},{lengthClass},{genesA.Count(In)},{genesB.Count(In)},{rbh.Count},{named.Count},{same},{share:F4},{rbh.Count(int8Pairs.Contains)}";
            rows.Add(row);
            Console.WriteLine("  " + row);
        }
}
var verdicts = new List<string>();
bool Passes(string arm) => pairs.All(p => shares[(p.Item1, arm)] >= floorShare && shares[(p.Item1, arm)] >= shares[(p.Item1, "int8 27")] - allowedDrop);
foreach (var arm in arms.Skip(1))
    verdicts.Add($"{arm} {(Passes(arm) ? "PASSES" : "FAILS")} ({string.Join("; ", pairs.Select(p => $"{p.Item1} {shares[(p.Item1, arm)]:P2} against int8 {shares[(p.Item1, "int8 27")]:P2}"))})");
bool prefer41 = Passes("residue 41") && pairs.All(p => shares[(p.Item1, "residue 41")] >= shares[(p.Item1, "residue 27")]);
var verdict = $"Verdict: {string.Join("; ", verdicts)}. " + (prefer41 ? "Gene matching moves to the residue 41 score."
    : Passes("residue 27") ? "Gene matching moves to the residue 27." : Passes("residue 41") ? "Gene matching moves to the residue 41 score."
    : "Gene matching stays on the int8 27 (gene_profile_codon).");
rows.Add("");
rows.Add(verdict);
File.WriteAllLines(output, rows);
Console.WriteLine(verdict);
Console.WriteLine($"wrote {output}");

static ZCurveCodonProfile Codon(List<Gene> genes) =>
    ZCurveCodonProfile.FromCodingSequences(genes.Select((g, i) => (0, i * 10, i * 10 + g.Dna.Length, false, i, g.Dna)));

static ZCurveResidueProfile Residue(List<Gene> genes) =>
    ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (0, i * 10, i * 10 + g.Dna.Length, false, i, g.Dna)));

// GeneMatching's BestAll: each gene's best candidate under the platform's rule (ties by lower index), or -1.
static int[] BestAll(int[] own, int[] other, Func<int, Func<int, double>> score)
{
    var best = new int[own.Length];
    Parallel.For(0, own.Length, a =>
    {
        var scorer = score(a);
        int r = own[a], top = -1;
        double topScore = double.NegativeInfinity;
        for (int g = 0; g < other.Length; g++)
        {
            bool candidate = r >= ZCurveGeneProfile.LongResidues ? other[g] >= ZCurveGeneProfile.LongResidues
                : other[g] < ZCurveGeneProfile.LongResidues && Math.Abs(other[g] - r) <= 0.1 * r;
            if (candidate && scorer(g) is var s && s > topScore) (topScore, top) = (s, g);
        }
        best[a] = top;
    });
    return best;
}

static List<Gene> Read(string path)
{
    var attribute = new Regex(@"\[(\w+)=([^\]]*)\]");
    var best = new Dictionary<string, Gene>();
    using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress), bufferSize: 1 << 20);
    string? header = null; var dna = new System.Text.StringBuilder();
    void Flush()
    {
        if (header is null) return;
        var fields = new Dictionary<string, string>();
        foreach (Match m in attribute.Matches(header)) fields.TryAdd(m.Groups[1].Value, m.Groups[2].Value);
        if (fields.ContainsKey("pseudo") || fields.ContainsKey("partial") || fields.ContainsKey("exception")) return;
        var sequence = dna.ToString().ToUpperInvariant();
        if (sequence.Length % 3 != 0) return;
        int residues = ZCurveGeneProfile.Translate(sequence).Length;
        if (residues < ZCurveGeneProfile.MinResidues) return;
        var xref = fields.GetValueOrDefault("db_xref", "");
        var key = Regex.Match(xref, @"GeneID:(\d+)") is { Success: true } g ? g.Value : fields.GetValueOrDefault("locus_tag", header);
        var gene = new Gene(sequence, residues, Normalize(fields.GetValueOrDefault("protein")));
        if (!best.TryGetValue(key, out var other) || other.Dna.Length < sequence.Length) best[key] = gene;
    }
    for (string? line; (line = reader.ReadLine()) is not null;)
    {
        if (line.StartsWith('>')) { Flush(); header = line; dna.Clear(); }
        else dna.Append(line.Trim());
    }
    Flush();
    return best.Values.ToList();
}

static string? Normalize(string? name)
{
    if (name is null) return null;
    var n = name.ToLowerInvariant();
    n = n.Replace("low quality protein: ", "");
    n = Regex.Replace(n, @"\s+isoform\s+\S+$", "");
    n = n.Replace("-like", "").Replace("putative ", "").Replace("probable ", "");
    n = Regex.Replace(n, @"\s+homolog$", "");
    n = Regex.Replace(n, @"\s+", " ").Trim();
    return n.Length == 0 || n.StartsWith("uncharacterized") || n.StartsWith("hypothetical") ? null : n;
}

record Gene(string Dna, int Residues, string? Name);
