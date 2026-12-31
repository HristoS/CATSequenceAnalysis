#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using System.IO.Compression;
using System.Text;
using System.Text.RegularExpressions;
using SequenceAnalyses;
using SequencePlatform.Core;

// Genes from relatives (2026-12-31, the author's "connecting the dots"): the annotated proteins of the closest relatives are placed on a genome
// by miniprot 0.18 (Li 2023, MIT), and this script merges the placements and mends their ends. Are those genes good enough for protein search?
// From the repo root, no database; <work> is a folder outside the repo, absolute:
//   dotnet run -c Release scripts/platform-checks/relative_genes_check.cs -- prepare <work> <case>
//   docker run --rm --cpus 3 --memory 5g -v "<work>:/w" quay.io/biocontainers/miniprot:0.18--h577a1d6_0 sh /w/<case>/run.sh
//   dotnet run -c Release scripts/platform-checks/relative_genes_check.cs -- score <work> <case> [threads] [folder]
// Cases: podospora (P. pseudocomata from P. bellae-mahoneyi, same genus), nelumbo (N. nucifera from N. lutea, same genus), pyricularia
// (P. oryzae from the two Podospora, same class but another order), brassicaceae (A. thaliana from C. rubella and E. salsugineum, same family).
// The target's own annotation only judges. [folder] holds a case's NCBI files (genome, CDS file and assembly report of each genome named below),
// by default data/genomes/eukaryotes/; the family case's were downloaded into a folder of their own and deleted after the run.
//
// The test is augustus_search_check.cs's: proteins of a third genus search the target's genes with the platform's buckets, candidate rule and
// residue scorer; the right answer is the annotated gene closest by direct alignment over 70% of both; a call counts as that gene if it holds
// half of its bases. "Keeps" = of the queries the annotated genes answer right, the share the calls answer right too.
//
// RULES, fixed before any score was seen:
//   Result. The arm "placed + ends", which is what would be stored, keeps >= 80% for every query genome in both same-genus cases (Podospora and
//   Nelumbo), or the idea is dropped. Pyricularia is reported against 80% and decides nothing alone. Both same-genus pairs are close species,
//   so a pass says nothing about a genus whose members are as far apart as Aspergillus's.
//   Controls. At least 500 queries answered by the annotated genes in each case; on Pyricularia, AUGUSTUS's own-settings genes keep the recorded
//   85.7% within 3 points (the queries are a random 3,000 proteins of Aspergillus, not all of them), or the scoring differs and the run is void.
//   THE SAME-FAMILY CASE (2026-12-31, the card's next check; the pair was chosen before any score, by a rule fixed in code): families = those of
//   the 103 unannotated eukaryotes whose nearest annotated relative is at family level; pool = NCBI's annotated reference genomes of those families
//   (RefSeq, reference_only), assembly up to 300 Mbp; left out: Aspergillaceae, Pyriculariaceae and Solanaceae (the query genomes' families) and
//   Podosporaceae, Hypocreaceae, Venturiaceae, Nelumbonaceae and Sclerotiniaceae (judged before, or kept unspent); a family qualifies with two genera
//   in the pool; the qualifying family holding the lowest accession is chosen, that accession is the target (its annotation judges) and the lowest
//   accessions of up to two other genera are the relatives. 16 families qualified; it chose Brassicaceae: target Arabidopsis thaliana
//   GCF_000001735.4 (TAIR10.1, Araport's curated annotation), relatives Capsella rubella GCF_000375325.1 and Eutrema salsugineum GCF_000478725.1.
//   Queries: Solanum (confirm64b) and Prunus (confirm64). The rule is the same: "placed + ends" keeps >= 80% for every query genome, or the scope
//   of the idea falls from genus and family to the genus (the card's stop criterion). One family certifies one family, not 103 genomes.
//   THE FUNGAL FAMILY CASE (2026-12-31, the card's second family, the author's go-ahead): the same rule with the plants left out, since the first
//   pair was a plant. Of the 10 fungal families that qualified it chose Ophiostomataceae: target Grosmannia clavigera kw1407 GCF_000143105.1
//   (29.8 Mbp; annotation of the Michael Smith Laboratories, UBC), relative Sporothrix brasiliensis 5110 GCF_000820605.1 (the pool holds one other
//   genus, so one relative). Queries: Pyricularia oryzae and Aspergillus fumigatus, from data/genomes/eukaryotes/. The same decision rule and the same
//   stop: under 80% in a second family cuts the idea's scope to the genus.
//   Not judged: any time. The machine was in use by other work during every run, so wall and CPU times are upper bounds. Peak memory is read.
//   A ceiling, not a rule: the share of answered queries whose gene "placed + ends" has no call for, which is all a gene pass over what is left
//   could win back. Under 10 points, that pass isn't worth its tool.
// SETTINGS, fixed before any score was seen, none tuned:
//   miniprot: -G 3.6 sqrt(genome length), --outs 0.7 (a second copy counts from 70% of the best score), -M 2 from 300 Mbp (half the sampled
//   k-mers, so the index fits in memory; its effect on sensitivity is untested), the whole genome in one run, so a protein's places are compared
//   together and the protein side is read once. One chromosome at a time was started first and stopped before any score; nothing about speed
//   is concluded from the two, since the machine was loaded and the runs differed.
//   Kept placements: 70% of the relative's protein placed, no frameshift, no stop inside. Best score first over the whole genome; one sharing
//   over 10% of its coding bases (or of the kept one's) with a kept placement, on either strand, is dropped.
//   Ends: the in-frame ATG of the first exon (or upstream of it before any stop) nearest to where the relative's first residue would lie, within
//   30 codons of it; the first in-frame stop, within 100 codons past where the relative's last residue would lie. No start or stop: no gene.
CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
const string keptFolder = "data/genomes/eukaryotes/";
string data = args.Length > 4 ? args[4].Replace('\\', '/').TrimEnd('/') + "/" : keptFolder;
var cases = new Dictionary<string, Case>
{
    ["ophiostomataceae"] = new("Grosmannia clavigera", "GCF_000143105.1_Sanger-454-IlluminaPA_2.0", null, ["GCF_000820605.1_S_brasiliensis_5110_v1"], ["Pyricularia oryzae", "Aspergillus fumigatus"]),
    ["brassicaceae"] = new("Arabidopsis thaliana", "GCF_000001735.4_TAIR10.1", null, ["GCF_000375325.1_Caprub1_0", "GCF_000478725.1_Eutsalg1_0"], ["Solanum", "Prunus"]),
    ["podospora"] = new("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0", "genome_again_once.genes.tsv", ["GCF_035222275.1"], ["Pyricularia oryzae", "Aspergillus fumigatus"]),
    ["pyricularia"] = new("Pyricularia oryzae", "GCF_000002495.2_MG8", "unseen_again_once.genes.tsv", ["GCF_035222275.1", "GCF_035222375.1"], ["Aspergillus fumigatus"]),
    ["nelumbo"] = new("Nelumbo nucifera", "GCF_055504915.1_China_Antique-T2T", null, ["GCF_056320005.1_American_lotus-T2T"], ["Solanum"]),
};
string mode = args[0], work = Path.Combine(args[1], args[2]);
var its = cases[args[2]];
var watch = Stopwatch.StartNew();
var workers = new ParallelOptions { MaxDegreeOfParallelism = args.Length > 3 ? int.Parse(args[3]) : 3 };

var genome = GeneStructures.ReadGenome(data + its.File + "_genomic.fna.gz").Where(s => !Organelles(its.File).Contains(s.Key)).ToDictionary(s => s.Key, s => s.Value);
long bases = genome.Values.Sum(s => (long)s.Length);
if (mode == "prepare")
{
    Directory.CreateDirectory(work);
    int n = 0;
    // Batches of at most 1 Gbp: here always one.
    long before = 0;
    foreach (var part in genome.Select(s => (Pair: s, Batch: (before += s.Value.Length) / 1_000_000_001)).GroupBy(s => $"genome{s.Batch}", s => s.Pair))
    {
        using var writer = new StreamWriter(Path.Combine(work, part.Key + ".fa")) { NewLine = "\n" };
        foreach (var (id, s) in part)
        {
            writer.WriteLine(">" + id);
            for (int i = 0; i < s.Length; i += 80) writer.WriteLine(s.AsSpan(i, Math.Min(80, s.Length - i)));
        }
    }
    using (var writer = new StreamWriter(Path.Combine(work, "relatives.faa")) { NewLine = "\n" })
        foreach (var relative in its.Relatives)
            foreach (var protein in relative.Contains('_') && relative.Count(c => c == '_') > 1 ? OwnGenes(relative).Select(g => g.Protein) : Stored(relative))
                writer.Write($">{n++}\n{protein}\n");
    int intron = (int)(3.6 * Math.Sqrt(bases));
    File.WriteAllText(Path.Combine(work, "run.sh"), $"cd {"/w/" + args[2]}\nfor f in *.fa; do\n  miniprot -t3{(bases > 300_000_000 ? " -M 2" : "")} -G {intron} --gff --outs=0.7 \"$f\" relatives.faa > \"$f.part\" 2> \"$f.log\" && mv \"$f.part\" \"$f.gff\"\n" +
        "  echo \"$f $(grep 'Real time' \"$f.log\")\"\ndone\n");
    Console.WriteLine($"{its.Name}: {genome.Count} sequences, {bases / 1e6:F0} Mbp, {n:N0} proteins of relatives, introns up to {intron:N0}; {watch.Elapsed.TotalSeconds:F0} s");
    return;
}

GeneStructure[] annotated = [.. (its.Table is null ? Annotated(its.File, its.Name)
    : GeneStructures.Read(data + "gene-search/" + its.Table).Where(g => g.Genome == its.Name && !g.Called)).Where(g => genome.ContainsKey(g.SeqId))];
var (merged, mended) = Merge(Directory.GetFiles(work, "*.gff"));
var armList = new List<(string Name, GeneStructure[] Genes)> { ("annotated", annotated), ("placed", merged), ("placed + ends", mended) };
if (args[2] == "pyricularia") armList.Add(("AUGUSTUS own", Augustus()));
var arms = armList.ToArray();
Console.WriteLine($"{its.Name}: {annotated.Length:N0} annotated genes; read and merged in {watch.Elapsed.TotalSeconds:F0} s");
foreach (var (name, genes) in arms.Skip(1)) Report(name, annotated, genes);

var layers = arms.Select(a => LayerOf(a.Genes)).ToArray();
var complete = annotated.Select((g, i) => (Index: i, Protein: g.Partial ? null : ProteinOf(g))).Where(x => x.Protein is not null).ToArray();
var library = new ProteinRelatives([.. complete.Select(x => (0, LowComplexity.Mask(ProteinRelatives.Encode(x.Protein!))))]);
var standsFor = arms.Skip(1).Select(arm =>
{
    var at = arm.Genes.Select((c, i) => (c, i)).ToLookup(x => (x.c.SeqId, x.c.Reverse));
    return annotated.AsParallel().AsOrdered().WithDegreeOfParallelism(workers.MaxDegreeOfParallelism).Select(g =>
    {
        var best = at[(g.SeqId, g.Reverse)].Where(x => x.c.Start < g.End && x.c.End > g.Start).Select(x => (x.i, Bases: Shared(x.c.Exons, g.Exons))).DefaultIfEmpty((i: -1, Bases: 0)).MaxBy(x => x.Bases);
        return 2 * best.Bases >= g.Bases ? best.i : -1;
    }).ToArray();
}).ToArray();

var results = new List<(string Source, string Arm, double Share)>();
bool tooFew = false;
foreach (var source in its.Queries)
{
    var random = new Random(20261231);
    // 3,000 queries a genome: about 1 point of standard error on the shares.
    var queries = QueryProteins(source).Where(p => p.Length is >= ProteinSearch.MinLengthAa and <= ProteinSearch.MaxLengthAa).OrderBy(_ => random.Next()).Take(3000).ToArray();
    var shuffled = queries.Take(1000).Select(q => { var p = ProteinRelatives.Encode(q); random.Shuffle(p); return LowComplexity.Mask(p); }).ToArray();
    int cut = shuffled.AsParallel().WithDegreeOfParallelism(workers.MaxDegreeOfParallelism).Select(p => ProteinRelatives.Scores([.. library.Find(p, -1).Select(t => library.Proteins[t].Protein)], p).DefaultIfEmpty(0).Max()).OrderDescending().ElementAt(5);
    var found = new Asked?[queries.Length];
    Parallel.ForEach(Partitioner.Create(0, queries.Length, 16), workers, range =>
    {
        for (int i = range.Item1; i < range.Item2; i++)
        {
            var p = LowComplexity.Mask(ProteinRelatives.Encode(queries[i]));
            var near = library.Find(p, -1);
            var scores = ProteinRelatives.Scores([.. near.Select(t => library.Proteins[t].Protein)], p);
            double self = ProteinRelatives.Self(p);
            foreach (var (t, _) in near.Zip(scores).Where(x => x.Second > cut).OrderByDescending(x => 2 * x.Second / (self + ProteinRelatives.Self(library.Proteins[x.First].Protein))))
                if (ProteinRelatives.Covers(p, library.Proteins[t].Protein) is { A: >= 0.7, B: >= 0.7 })
                {
                    found[i] = new Asked(queries[i].Length, complete[t].Index, new bool[arms.Length], new string?[arms.Length]);
                    break;
                }
            if (found[i] is not { } a) continue;
            var query = ProteinQuery.FromProtein(queries[i], ProteinQuery.StandardCode, GeneLayer.Residue);
            for (int arm = 0; arm < arms.Length; arm++)
            {
                int right = arm == 0 ? a.Truth : standsFor[arm - 1][a.Truth];
                var (first, scored) = Search(layers[arm], query, right);
                a.Right[arm] = right >= 0 && first == right;
                if (arm > 0 && a.Right[0] && !a.Right[arm]) a.Why[arm] = right < 0 ? "no call holds half of the gene" : !scored ? "call outside the length band" : "another call scores higher";
            }
        }
    });
    var asked = found.OfType<Asked>().ToArray();
    Console.WriteLine($"\n==== {source} proteins search {its.Name}: {queries.Length:N0} proteins, {asked.Length:N0} with a relative there over the whole length (cut {cut}; {watch.Elapsed.TotalSeconds:F0} s)");
    int answered = asked.Count(a => a.Right[0]);
    tooFew |= answered < 500;
    Console.WriteLine($"   annotated genes: right gene first {answered / (double)asked.Length:P1}, {answered:N0} answered{(answered < 500 ? "  <-- CONTROL FAILS" : "")}");
    for (int arm = 1; arm < arms.Length; arm++)
    {
        double Kept(Func<Asked, bool> of) => asked.Count(a => of(a) && a.Right[0] && a.Right[arm]) / (double)Math.Max(1, asked.Count(a => of(a) && a.Right[0]));
        double share = Kept(_ => true), error = Math.Sqrt(share * (1 - share) / answered);
        results.Add((source, arms[arm].Name, share));
        Console.WriteLine($"   {arms[arm].Name,-14} right first {asked.Count(a => a.Right[arm]) / (double)asked.Length:P1}; KEEPS {share:P1} [{share - 1.96 * error:P1} to {share + 1.96 * error:P1}]; by length: " +
            string.Join(", ", new[] { (50, 200), (200, 500), (500, int.MaxValue) }.Select(b => $"{b.Item1}+ {Kept(a => a.Length >= b.Item1 && a.Length < b.Item2):P1}")));
        var lost = asked.Where(a => a.Why[arm] is not null).ToArray();
        Console.WriteLine($"   {"",-14} lost {lost.Length:N0}: " + string.Join(", ", lost.GroupBy(a => a.Why[arm]).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count() / (double)lost.Length:P0}")));
        Console.WriteLine($"   {"",-14} no call holds half of the gene: {lost.Count(a => a.Why[arm] == "no call holds half of the gene") / (double)answered:P1} of the answered queries");
    }
}

var placed = results.Where(r => r.Arm == "placed + ends").ToArray();
if (args[2] != "pyricularia")
    Console.WriteLine($"\nRESULT {its.Name}: placed + ends keeps {string.Join(" / ", placed.Select(r => $"{r.Source} {r.Share:P1}"))}, rule 80% on every query genome => " +
        (tooFew ? "VOID, too few answered queries" : placed.All(r => r.Share >= 0.8) ? "PASSES" : "FAILS"));
else
{
    double control = results.First(r => r.Arm == "AUGUSTUS own").Share;
    Console.WriteLine($"\nCONTROL: AUGUSTUS own keeps {control:P1} (recorded 85.7%, within 3 points) => {(Math.Abs(control - 0.857) <= 0.03 && !tooFew ? "holds" : "VOID")}; " +
        $"placed + ends keeps {string.Join(" / ", placed.Select(r => $"{r.Share:P1}"))} (no rule)");
}
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s");

// ---- placements to genes

(GeneStructure[] Merged, GeneStructure[] Mended) Merge(string[] files)
{
    var all = files.SelectMany(Placements).ToList();
    var usable = all.Where(p => p.Whole && p.Clean).OrderByDescending(p => p.Score).ThenBy(p => p.Gene.SeqId, StringComparer.Ordinal).ThenBy(p => p.Gene.Start).ToList();
    var kept = new List<Placement>();
    const int bin = 100_000;
    var near = new Dictionary<(string, int), List<Placement>>();
    foreach (var p in usable)
    {
        var bins = Enumerable.Range(p.Gene.Start / bin, p.Gene.End / bin - p.Gene.Start / bin + 1).Select(b => (p.Gene.SeqId, b)).ToArray();
        if (bins.SelectMany(b => near.GetValueOrDefault(b) ?? []).Distinct().Any(k => Shared(k.Gene.Exons, p.Gene.Exons) > 0.1 * Math.Min(k.Gene.Bases, p.Gene.Bases))) continue;
        kept.Add(p);
        foreach (var b in bins) (near.TryGetValue(b, out var list) ? list : near[b] = []).Add(p);
    }
    var ended = kept.Select(p => Mend(p)).OfType<GeneStructure>().ToArray();
    Console.WriteLine($"{all.Count:N0} placements: {all.Count(p => !p.Whole):N0} hold under 70% of the protein, {all.Count(p => p.Whole && !p.Clean):N0} more have a frameshift or a stop inside; " +
        $"{kept.Count:N0} kept after overlaps, {ended.Length:N0} with both ends");
    // The raw arm needs whole codons too, or no profile can be built.
    return ([.. kept.Select(p => p.Gene).Where(g => g.Bases % 3 == 0)], ended);
}

IEnumerable<Placement> Placements(string path)
{
    string? id = null; string[] head = []; var exons = new List<(int, int)>(); string attributes = "", length = ""; int queryLength = 0;
    Placement Build()
    {
        exons.Sort();
        var target = Regex.Match(attributes, @"Target=\S+ (\d+) (\d+)");
        int from = int.Parse(target.Groups[1].Value), to = int.Parse(target.Groups[2].Value);
        return new Placement(new GeneStructure(its.Name, true, head[0], head[6] == "-", [.. exons], "", "", false, "", id!), int.Parse(head[5]), from, to, queryLength,
            to - from + 1 >= 0.7 * queryLength, !attributes.Contains("Frameshift=") && !attributes.Contains("StopCodon="));
    }
    foreach (var line in File.ReadLines(path))
    {
        // The PAF line before each placement holds the protein's length.
        if (line.StartsWith("##PAF")) { length = line; continue; }
        if (line.Length == 0 || line[0] == '#') continue;
        var f = line.Split('\t');
        if (f[2] == "mRNA")
        {
            if (id is not null) yield return Build();
            (id, head, attributes) = (Regex.Match(f[8], "ID=([^;]+)").Groups[1].Value, f, f[8]);
            queryLength = int.Parse(length.Split('\t')[2]);
            exons.Clear();
        }
        else if (f[2] == "CDS") exons.Add((int.Parse(f[3]) - 1, int.Parse(f[4])));
    }
    if (id is not null) yield return Build();
}

// Works along the gene's own strand: place x there is x on the forward strand, or length - x on the reverse one.
GeneStructure? Mend(Placement p)
{
    var s = genome[p.Gene.SeqId];
    int n = s.Length;
    bool reverse = p.Gene.Reverse;
    char Base(int x) => reverse ? char.ToUpperInvariant(s[n - 1 - x]) switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' } : char.ToUpperInvariant(s[x]);
    bool IsStart(int x) => Base(x) == 'A' && Base(x + 1) == 'T' && Base(x + 2) == 'G';
    bool IsStop(int x) => Base(x) == 'T' && ((Base(x + 1) == 'A' && Base(x + 2) is 'A' or 'G') || (Base(x + 1) == 'G' && Base(x + 2) == 'A'));
    var exons = (reverse ? p.Gene.Exons.Reverse().Select(e => (Start: n - e.End, End: n - e.Start)) : p.Gene.Exons.Select(e => (Start: e.Start, End: e.End))).ToArray();

    int first = exons[0].Start, expected = first - 3 * (p.From - 1), start = -1;
    for (int x = first; x >= Math.Max(0, expected - 90); x -= 3)
    {
        if (IsStop(x)) break;
        if (IsStart(x) && (start < 0 || Math.Abs(x - expected) < Math.Abs(start - expected))) start = x;
    }
    for (int x = first + 3; x + 3 <= Math.Min(exons[0].End, expected + 93); x += 3)
        if (IsStart(x) && (start < 0 || Math.Abs(x - expected) < Math.Abs(start - expected))) start = x;
    if (start < 0) return null;
    exons[0].Start = start;

    // The last exon runs on to its first in-frame stop, unless it already ends with one.
    int end = exons[^1].End;
    if (exons.Sum(e => e.End - e.Start) % 3 != 0) return null;
    if (exons[^1].End - exons[^1].Start < 3 || !IsStop(end - 3))
    {
        int limit = Math.Min(n - 3, end + 3 * (p.Length - p.To + 100)), x = end;
        while (x <= limit && !IsStop(x)) x += 3;
        if (x > limit) return null;
        exons[^1].End = x + 3;
    }
    var gene = p.Gene with { Exons = [.. (reverse ? exons.Reverse().Select(e => (n - e.End, n - e.Start)) : exons.Select(e => (e.Start, e.End)))] };
    return ProteinOf(gene) is null ? null : gene;
}

// ---- inputs

HashSet<string> Organelles(string file, string? folder = null) => [.. File.ReadLines((folder ?? data) + file + "_assembly_report.txt").Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t'))
    .Where(f => Regex.IsMatch(f[3], "Mitochondrion|Chloroplast|Plastid|Apicoplast", RegexOptions.IgnoreCase)).SelectMany(f => new[] { f[4], f[6] })];

IEnumerable<string> Stored(string accession) => Fasta(data + "proteins/" + accession + ".faa.gz").Select(r => r.Sequence);

static IEnumerable<(string Header, string Sequence)> Fasta(string path)
{
    using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress), bufferSize: 1 << 20);
    string? header = null; var sequence = new StringBuilder();
    while (reader.ReadLine() is { } line)
    {
        if (line.StartsWith('>'))
        {
            if (header is not null) yield return (header, sequence.ToString());
            header = line; sequence.Clear();
        }
        else sequence.Append(line);
    }
    if (header is not null) yield return (header, sequence.ToString());
}

// A CDS file's genes, the longest whole isoform of each, with its protein; organelles, partial, pseudo and exception-flagged ones left out.
IEnumerable<(string Header, string Protein)> OwnGenes(string file, string? path = null, string? folder = null)
{
    var organelles = path is null ? Organelles(file, folder) : [];
    return Fasta(path ?? (folder ?? data) + file + "_cds_from_genomic.fna.gz").Where(r => !Regex.IsMatch(r.Header, @"\[(pseudo|partial|exception)=") && !organelles.Contains(Regex.Match(r.Header, @"lcl\|(.+?)_cds_").Groups[1].Value))
        .Select((r, i) => (r.Header, Protein: r.Sequence.Length % 3 == 0 ? GeneStructures.Translate(r.Sequence.ToUpperInvariant()).TrimEnd('*') : "", Key: Regex.Match(r.Header, @"GeneID:\d+|\[locus_tag=[^\]]+\]|\[gene=[^\]]+\]") is { Success: true } m ? m.Value : "#" + i))
        .Where(r => r.Protein.Length >= ZCurveGeneProfile.MinResidues && !r.Protein.Contains('*')).GroupBy(r => r.Key).Select(g => g.MaxBy(r => r.Protein.Length)).Select(r => (r.Header, r.Protein));
}

IEnumerable<GeneStructure> Annotated(string file, string name) => OwnGenes(file).Select(r =>
{
    var location = Regex.Match(r.Header, @"\[location=([^\]]+)\]").Groups[1].Value;
    var exons = Regex.Matches(location, @"(\d+)(?:\.\.(\d+))?").Select(m => (Start: int.Parse(m.Groups[1].Value) - 1, End: int.Parse(m.Groups[2].Success ? m.Groups[2].Value : m.Groups[1].Value))).ToArray();
    return new GeneStructure(name, false, Regex.Match(r.Header, @"lcl\|(.+?)_cds_").Groups[1].Value, location.StartsWith("complement"), exons, "", "", false, "", r.Header);
}).Where(g => g.Exons.Zip(g.Exons.Skip(1)).All(x => x.First.End <= x.Second.Start));

IEnumerable<string> QueryProteins(string source) => source switch
{
    "Solanum" => OwnGenes("", "data/genomes/confirm64b/62_GCF_947179165.1.cds.fna.gz").Select(r => r.Protein),
    "Prunus" => OwnGenes("", "data/genomes/confirm64/62_GCA_050084535.1.cds.fna.gz").Select(r => r.Protein),
    "Pyricularia oryzae" => OwnGenes("GCF_000002495.2_MG8", folder: keptFolder).Select(r => r.Protein),
    _ => OwnGenes("GCF_000002655.1_ASM265v1", folder: keptFolder).Select(r => r.Protein),
};

GeneStructure[] Augustus() => [.. Directory.GetFiles(data + "gene-search/augustus/out/own/oryzae", "*.gff").Order(StringComparer.Ordinal).SelectMany(path =>
    File.ReadLines(path).Where(l => l.Length > 0 && l[0] != '#').Select(l => l.Split('\t')).Where(f => f.Length >= 9 && f[2] == "CDS").GroupBy(f => f[8]).Select(x =>
        new GeneStructure(its.Name, true, x.First()[0], x.First()[6] == "-", [.. x.Select(f => (int.Parse(f[3]) - 1, int.Parse(f[4]))).Order()], "", "", false, "", x.Key)))];

// ---- scoring, as in augustus_search_check.cs and augustus_check.cs

void Report(string name, GeneStructure[] genes, GeneStructure[] calls)
{
    var called = calls.ToLookup(c => (c.SeqId, c.Reverse)); var own = genes.ToLookup(g => (g.SeqId, g.Reverse));
    var classes = genes.AsParallel().AsOrdered().WithDegreeOfParallelism(workers.MaxDegreeOfParallelism).Select(gene =>
    {
        var over = called[(gene.SeqId, gene.Reverse)].Where(c => c.Start < gene.End && c.End > gene.Start).Select(c => (Call: c, Bases: Shared(c.Exons, gene.Exons))).Where(x => x.Bases > 0).OrderByDescending(x => x.Bases).ToList();
        if (over.Count == 0) return "missed";
        var best = over[0].Call;
        if (best.Exons.SequenceEqual(gene.Exons)) return "exact";
        bool start = gene.Reverse ? best.End == gene.End : best.Start == gene.Start, stop = gene.Reverse ? best.Start == gene.Start : best.End == gene.End;
        return start && stop ? "inside wrong" : stop ? "start wrong" : start ? "stop wrong" : "both ends wrong";
    }).ToArray();
    int extra = calls.AsParallel().WithDegreeOfParallelism(workers.MaxDegreeOfParallelism).Count(c => !own[(c.SeqId, c.Reverse)].Any(g => g.Start < c.End && g.End > c.Start && Shared(g.Exons, c.Exons) > 0));
    Console.WriteLine($"   {name,-14} {calls.Length,6:N0} calls; of the annotated genes " + string.Join(", ", classes.GroupBy(c => c).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count() / (double)genes.Length:P1}")) +
        $"; calls on no annotated gene {extra / (double)Math.Max(1, calls.Length):P1}");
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

string? ProteinOf(GeneStructure g)
{
    if (g.Bases % 3 != 0) return null;
    var protein = GeneStructures.Translate(GeneStructures.CodingSequence(g, genome[g.SeqId]).ToUpperInvariant()).TrimEnd('*');
    return protein.Length < ZCurveGeneProfile.MinResidues || protein.Contains('*') ? null : protein;
}

// The stored rows of the genes, one a length bucket; a gene's place in the list travels as its family number.
Dictionary<int, byte[]> LayerOf(GeneStructure[] genes)
{
    var numbers = genome.Keys.Select((id, i) => (id, i)).ToDictionary(x => x.id, x => x.i);
    var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (g, i)).Where(x => x.g.Bases >= 3 * ZCurveGeneProfile.MinResidues)
        .Select(x => (numbers[x.g.SeqId], x.g.Start, x.g.End, x.g.Reverse, x.i, GeneStructures.CodingSequence(x.g, genome[x.g.SeqId]).ToUpperInvariant())));
    return Enumerable.Range(0, profile.Genes.Count).GroupBy(i => GeneProfiles.BucketOf(profile.Genes[i].Residues)).ToDictionary(b => b.Key, b => profile.Select(b).ToBinary());
}

// The best-scoring gene, and whether the right one was compared at all.
static (int First, bool Scored) Search(Dictionary<int, byte[]> layer, ProteinQuery query, int right)
{
    var packed = ZCurveResidueProfile.QueryFromFeatures(query.Axes);
    var candidate = ProteinSearch.CandidateRule(query);
    int first = -1;
    double top = double.NegativeInfinity;
    bool scored = false;
    foreach (int bucket in GeneProfiles.BucketsFor(query.LengthAa, ProteinSearch.LengthBand))
    {
        if (!layer.TryGetValue(bucket, out var row)) continue;
        ZCurveResidueProfile.ScoreRow(row, packed, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)], candidate, (gene, score) =>
        {
            if (gene.Family == right) scored = true;
            if (score > top) (top, first) = (score, gene.Family);
        });
    }
    return (first, scored);
}

sealed record Case(string Name, string File, string? Table, string[] Relatives, string[] Queries);

// One protein of a relative placed on the genome: From and To are the first and last residue placed, of Length.
sealed record Placement(GeneStructure Gene, int Score, int From, int To, int Length, bool Whole, bool Clean);

sealed record Asked(int Length, int Truth, bool[] Right, string?[] Why);
