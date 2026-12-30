#!/usr/bin/env dotnet
#:include shared/GeneStructures.cs
// AUGUSTUS, DNA only, against our fungal decoder on Pyricularia oryzae and Aspergillus fumigatus (2026-12-29).
//
// From the repo root, no database; <work> is any folder outside the repo, as an absolute path:
//   dotnet run -c Release scripts/platform-checks/augustus_check.cs -- prepare <work>   one FASTA per sequence the decoder was run on, and the
//                                                                                       two shell files that run AUGUSTUS in its container
//   docker run --rm -v "<work>:/work" quay.io/biocontainers/augustus:3.6.0--pl5321h256f22f_0-amd64 sh /work/all.sh      about 35 min, 6 at a time
//   dotnet run -c Release scripts/platform-checks/augustus_check.cs -- score <work>     scores <work>/out/<arm>/<genome>/<sequence>.gff
//
// The annotated genes and our calls come from data/genomes/eukaryotes/gene-search/unseen_again.genes.tsv (splice_join_check.cs --genome --again
// --unseen), and Classify below is that script's rule, so both finders are judged on the same genes by the same code.
//
// Arms: "own" = AUGUSTUS's parameters for the species itself (magnaporthe_grisea, aspergillus_fumigatus), its best case, since those were trained
// on genes of these very species; "transfer" = neurospora_crassa on both, the like-for-like arm, since our decoder was trained on Podospora, of
// Neurospora's order. No repeat masking, no hints, one transcript a gene.
//
// RULE, fixed before the run, on exact genes, AUGUSTUS "own" minus our DNA-only decoder (33.2 / 35.9%):
//   >= +10 points on both fungi: AUGUSTUS is clearly ahead, use it to find genes;
//   within 5 points either way on both: level;
//   anything else: reported as in between, no verdict claimed.
// The transfer arm is reported beside it and decides nothing on its own.
// VOID unless: our own calls, rescored here, give the class stored in the file for every gene; the annotation scored as calls is 100% exact; and
// >= 99% of AUGUSTUS's complete genes start with ATG and end with a stop in the coordinates read here.
// RESULT: AUGUSTUS is clearly ahead, 51.5 / 51.3% exact with its own settings (+18.3 / +15.4), 50.6 / 35.1% with neurospora_crassa's. "Ours" is
// the decoder as it was then, every inner codon counted twice; counted once (98ca392) it gets 36.7 / 39.9%, still 14.8 and 11.4 points behind.
using System.Globalization;

CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
string data = "data/genomes/eukaryotes/", mode = args[0], work = args[1];
(string Label, string Short, string File)[] genomes =
[
    ("Pyricularia oryzae", "oryzae", "GCF_000002495.2_MG8_genomic.fna.gz"),
    ("Aspergillus fumigatus", "fumigatus", "GCF_000002655.1_ASM265v1_genomic.fna.gz"),
];
var stored = GeneStructures.Read(data + "gene-search/unseen_again.genes.tsv");
bool isVoid = false;
if (mode == "prepare")
{
    Directory.CreateDirectory(work);
    File.WriteAllText(Path.Combine(work, "one.sh"), Shell.One.ReplaceLineEndings("\n") + "\n");
    File.WriteAllText(Path.Combine(work, "all.sh"), Shell.All.ReplaceLineEndings("\n") + "\n");
}
var verdict = new List<double>();

foreach (var (label, shortName, file) in genomes)
{
    var genes = stored.Where(g => g.Genome == label && !g.Called).ToList();
    var ours = stored.Where(g => g.Genome == label && g.Called).ToList();
    var sequences = genes.Select(g => g.SeqId).ToHashSet();
    var genome = GeneStructures.ReadGenome(data + file).Where(s => sequences.Contains(s.Key)).ToDictionary(s => s.Key, s => s.Value.ToUpperInvariant());
    if (mode == "prepare")
    {
        var folder = Directory.CreateDirectory(Path.Combine(work, "fasta", shortName)).FullName;
        foreach (var (id, s) in genome)
        {
            using var writer = new StreamWriter(Path.Combine(folder, id + ".fa")) { NewLine = "\n" };
            writer.WriteLine(">" + id);
            for (int i = 0; i < s.Length; i += 80) writer.WriteLine(s.AsSpan(i, Math.Min(80, s.Length - i)));
        }
        Console.WriteLine($"{label}: {genome.Count} sequences, {genome.Sum(s => (long)s.Value.Length) / 1e6:F1} Mbp, {genes.Count:N0} annotated genes, {ours.Count:N0} of our calls");
        continue;
    }

    Console.WriteLine($"\n==== {label}: {genes.Count:N0} annotated genes on {genome.Count} sequences");
    var oursClasses = Classify(genes, ours);
    int differ = genes.Where((g, i) => g.Class != oursClasses[i]).Count();
    var selfClasses = Classify(genes, genes);
    // Two annotated genes with overlapping exons can't both be judged a clean match by overlap alone, so only "exact" is required here.
    int selfExact = selfClasses.Count(c => c == "exact");
    Console.WriteLine($"   checks: {differ} of our genes classed differently from the stored file; annotation against itself {selfExact:N0} of {genes.Count:N0} exact");
    if (differ > 0 || selfExact < genes.Count) isVoid = true;
    Report("our decoder, DNA only", genes, ours, oursClasses, null);
    foreach (var arm in new[] { "own", "transfer" })
    {
        var folder = Path.Combine(work, "out", arm, shortName);
        if (!Directory.Exists(folder)) { Console.WriteLine($"   {arm}: not run"); isVoid = true; continue; }
        var calls = new List<GeneStructure>();
        int complete = 0, wellFormed = 0, unfinished = 0;
        foreach (var id in genome.Keys)
        {
            var path = Path.Combine(folder, id + ".gff");
            var text = File.Exists(path) ? File.ReadAllLines(path) : [];
            if (!text.Any(l => l.StartsWith("# command line"))) { unfinished++; continue; }
            foreach (var transcript in text.Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).Where(f => f.Length >= 9 && f[2] is "CDS" or "start_codon" or "stop_codon")
                .GroupBy(f => f[8]))
            {
                var exons = transcript.Where(f => f[2] == "CDS").Select(f => (Start: int.Parse(f[3]) - 1, End: int.Parse(f[4]))).OrderBy(e => e.Start).ToArray();
                if (exons.Length == 0) continue;
                var call = new GeneStructure(label, true, id, transcript.First()[6] == "-", exons, "", "", false, "", transcript.Key);
                calls.Add(call);
                if (!transcript.Any(f => f[2] == "start_codon") || !transcript.Any(f => f[2] == "stop_codon")) continue;
                complete++;
                var cds = GeneStructures.CodingSequence(call, genome[id]);
                if (cds.Length % 3 == 0 && cds.StartsWith("ATG") && GeneStructures.Translate(cds)[^1] == '*') wellFormed++;
            }
        }
        Console.WriteLine($"   {arm}: {calls.Count:N0} transcripts, {complete:N0} complete, {wellFormed / (double)Math.Max(1, complete):P2} of these ATG to stop in frame; {unfinished} sequences unfinished");
        if (unfinished > 0 || wellFormed < 0.99 * complete) isVoid = true;
        var classes = Classify(genes, calls);
        Report($"AUGUSTUS, {arm} settings", genes, calls, classes, oursClasses);
        if (arm == "own") verdict.Add(100.0 * (classes.Count(c => c == "exact") - oursClasses.Count(c => c == "exact")) / genes.Count);
    }
}
if (mode == "score")
{
    Console.WriteLine($"\nAUGUSTUS own settings minus ours, exact genes: {string.Join(" / ", verdict.Select(v => $"{v:+0.0;-0.0}"))} points");
    Console.WriteLine(isVoid ? "VERDICT: VOID, a check failed"
        : verdict.All(v => v >= 10) ? "VERDICT: AUGUSTUS is clearly ahead" : verdict.All(v => Math.Abs(v) <= 5) ? "VERDICT: level" : "VERDICT: in between");
}

static void Report(string name, List<GeneStructure> genes, List<GeneStructure> calls, string[] classes, string[]? against)
{
    int n = genes.Count, exact = classes.Count(c => c == "exact"), missed = classes.Count(c => c.StartsWith("missed"));
    var by = genes.ToLookup(g => (g.SeqId, g.Reverse));
    int extra = calls.AsParallel().Count(c => !by[(c.SeqId, c.Reverse)].Any(g => Shared(g.Exons, c.Exons) > 0));
    var line = $"   {name,-30} exact {100.0 * exact / n,5:F1}%  of calls exact {100.0 * exact / calls.Count,5:F1}%  missed {100.0 * missed / n,5:F1}%  start wrong {100.0 * classes.Count(c => c == "start wrong") / n,5:F1}%  " +
        $"inside wrong {100.0 * classes.Count(c => c.StartsWith("both ends right")) / n,5:F1}%  merged {100.0 * classes.Count(c => c.StartsWith("merged")) / n,4:F1}%  calls {calls.Count,6:N0}  on no gene {100.0 * extra / calls.Count,5:F1}%";
    if (against is not null)
        line += $"  | right here only {classes.Where((c, i) => c == "exact" && against[i] != "exact").Count():N0}, ours only {classes.Where((c, i) => c != "exact" && against[i] == "exact").Count():N0}, both {classes.Where((c, i) => c == "exact" && against[i] == "exact").Count():N0}";
    Console.WriteLine(line);
    var bands = genes.Select((g, i) => (Exons: Math.Min(4, g.Exons.Length), Exact: classes[i] == "exact")).GroupBy(x => x.Exons).OrderBy(x => x.Key);
    Console.WriteLine($"   {"",-30} exact by exons: {string.Join("  ", bands.Select(b => $"{(b.Key == 4 ? "4+" : b.Key.ToString())}: {100.0 * b.Count(x => x.Exact) / b.Count():F1}% of {b.Count():N0}"))}");
}

// splice_join_check.cs's Classify, on GeneStructure; an exact call wins over a longer overlap only if it overlaps most, as there.
static string[] Classify(List<GeneStructure> all, List<GeneStructure> calls)
{
    var called = calls.ToLookup(c => (c.SeqId, c.Reverse)); var genes = all.ToLookup(x => (x.SeqId, x.Reverse));
    return [.. all.AsParallel().AsOrdered().Select(gene =>
    {
        var over = called[(gene.SeqId, gene.Reverse)].Select(c => (Call: c, Bases: Shared(c.Exons, gene.Exons))).Where(x => x.Bases > 0).OrderByDescending(x => x.Bases).ToList();
        if (over.Count == 0)
            return called[(gene.SeqId, !gene.Reverse)].Sum(c => Shared(c.Exons, gene.Exons)) >= 0.5 * gene.Bases ? "missed, other strand called" : "missed, nothing called";
        var best = over[0].Call;
        bool low = best.Exons[0].Start == gene.Exons[0].Start, high = best.Exons[^1].End == gene.Exons[^1].End;
        bool start = gene.Reverse ? high : low, stop = gene.Reverse ? low : high;
        if (best.Exons.SequenceEqual(gene.Exons)) return "exact";
        if (genes[(gene.SeqId, gene.Reverse)].Any(x => x != gene && Shared(x.Exons, best.Exons) >= 0.3 * x.Bases)) return "merged with a neighbour";
        if (over.Count(x => x.Bases >= 0.1 * gene.Bases) > 1) return "split";
        return start && stop ? "both ends right, inside wrong" : stop ? "start wrong" : start ? "stop wrong" : "both ends wrong";
    })];
}

static int Shared((int Start, int End)[] a, (int Start, int End)[] b)
{
    if (a[^1].End <= b[0].Start || b[^1].End <= a[0].Start) return 0;
    int total = 0;
    for (int i = 0, j = 0; i < a.Length && j < b.Length;)
    {
        total += Math.Max(0, Math.Min(a[i].End, b[j].End) - Math.Max(a[i].Start, b[j].Start));
        if (a[i].End < b[j].End) i++; else j++;
    }
    return total;
}

// What runs in the AUGUSTUS container. The stop codon is kept in the coding part, as in our exon coordinates.
static class Shell
{
    public const string One = """
#!/bin/sh
# one.sh <arm> <genome> <sequence>: one AUGUSTUS run, written to a .part file and renamed when done, so a finished file is a whole one.
arm=$1; genome=$2; seq=$3
case "$arm/$genome" in
  own/oryzae) species=magnaporthe_grisea ;;
  own/fumigatus) species=aspergillus_fumigatus ;;
  transfer/*) species=neurospora_crassa ;;
  *) echo "unknown $arm/$genome"; exit 1 ;;
esac
out=/work/out/$arm/$genome
mkdir -p "$out"
[ -s "$out/$seq.gff" ] && exit 0
s=$(date +%s)
augustus --species=$species --softmasking=0 --UTR=off --sample=0 --alternatives-from-sampling=false --stopCodonExcludedFromCDS=false \
  --protein=off --codingseq=off "/work/fasta/$genome/$seq.fa" > "$out/$seq.part" 2> "$out/$seq.err" && mv "$out/$seq.part" "$out/$seq.gff"
echo "$arm $genome $seq $species $(( $(date +%s) - s )) s"
""";

    public const string All = """
#!/bin/sh
# Every sequence of both genomes in both arms, longest first, six at a time.
cd /work/fasta
for f in */*.fa; do
  size=$(wc -c < "$f"); genome=${f%%/*}; seq=${f##*/}; seq=${seq%.fa}
  for arm in own transfer; do echo "$size $arm $genome $seq"; done
done | sort -k1,1nr | cut -d' ' -f2- | xargs -P 6 -n 3 sh /work/one.sh
""";
}
