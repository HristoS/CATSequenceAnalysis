#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using SequenceAnalyses;
using SequencePlatform.Core;

// Step 0 of "a gene score that forgives insertions and moved starts": the ceiling. Everything is official_gene_losses.cs, except that
// the right gene is scored a second time with the query cut along its real alignment - each of the gene's stored windows sees the query
// stretch the alignment puts there, of that window's own length, with X where the query has no residue. Every other gene keeps today's
// score, so this is an upper bound on any per-window shift rule, not a search.
//
// Two extra arms separate the two things that change at once: "recut" keeps shift 0 everywhere (the query cut at the gene's window size
// instead of its own), and "aligned" adds the alignment's shifts on top of it.
//
// Run from the repo root, no database, no download:
//   dotnet run -c Release scripts/platform-checks/aligned_cut_ceiling.cs <genes.tsv> <gene_search.tsv>
// genes.tsv is what splice_join_check.cs --genome --again --unseen writes; gene_search.tsv is predicted_gene_search_check.cs's query list.

const int featureCount = ZCurveResidueProfile.FeatureCount;
var files = new Dictionary<string, string> { ["Pyricularia oryzae"] = "GCF_000002495.2_MG8", ["Aspergillus fumigatus"] = "GCF_000002655.1_ASM265v1" };
var all = GeneStructures.Read(args[0]).Where(g => !g.Called).ToLookup(g => g.Genome);
var genomes = files.ToDictionary(f => f.Key, f => GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", f.Value + "_genomic.fna.gz")));
var asked = File.ReadLines(args[1]).Skip(1).Select(l => l.Split('\t')).ToLookup(f => f[0]);
string Cds(string f, GeneStructure g) => GeneStructures.CodingSequence(g, genomes[f][g.SeqId]).ToUpperInvariant();
byte[] Enc(string protein) => LowComplexity.Mask(ProteinRelatives.Encode(protein));

// The query laid on the gene's residue coordinates at one offset: gene residue g reads query residue shift + g, X past either end. Its
// length is the gene's, so FeaturesFromProtein cuts it into the gene's own windows and window w is the stretch at that offset.
static string Shifted(string protein, int shift, int residues) => string.Create(residues, (protein, shift), (span, state) =>
{
    for (int g = 0; g < span.Length; g++)
    {
        int i = state.shift + g;
        span[g] = i >= 0 && i < state.protein.Length ? state.protein[i] : 'X';
    }
});

foreach (var target in files.Keys)
{
    var source = files.Keys.First(f => f != target);
    var known = all[target].ToArray();
    var byName = known.Select((g, i) => (g, i)).GroupBy(x => x.g.Name).ToDictionary(x => x.Key, x => x.First().i);
    var queries = all[source].GroupBy(g => g.Name).ToDictionary(x => x.Key, x => x.First());
    var ids = genomes[target].Keys.Select((id, i) => (id, i)).ToDictionary(x => x.id, x => x.i);
    var proteins = known.Select(g => GeneStructures.Translate(Cds(target, g)).TrimEnd('*')).ToArray();
    var p = ZCurveResidueProfile.FromCodingSequences(known.Select((g, i) => (g, i)).Where(x => x.g.Bases >= 150)
        .Select(x => (ids[x.g.SeqId], x.g.Start, x.g.End, x.g.Reverse, x.i, Cds(target, x.g))));
    var split = Enumerable.Range(0, p.Genes.Count).ToLookup(i => p.Genes[i].Residues >= 500);
    var rows = new[] { p.Select(split[false]).ToBinary(), p.Select(split[true]).ToBinary() };
    var stored = Enumerable.Range(0, p.Genes.Count).ToDictionary(i => p.Genes[i].Family, i => i);
    var results = asked[target].AsParallel().Select(f =>
    {
        int truth = byName[f[4]];
        var protein = GeneStructures.Translate(Cds(source, queries[f[2]])).TrimEnd('*');
        var q = ProteinQuery.FromProtein(protein, 11, GeneLayer.Residue);
        var row = rows[q.LengthAa >= 500 ? 1 : 0];
        var packed = ZCurveResidueProfile.QueryFromFeatures(q.Axes);
        var scored = new List<(int Gene, double Score)>();
        ZCurveResidueProfile.ScoreRow(row, packed, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)],
            ProteinSearch.CandidateRule(q), (g, s) => scored.Add((g.Family, s)));
        double identity = ProteinRelatives.Align(Enc(protein), Enc(proteins[truth])).Identity;
        double own = scored.Where(x => x.Gene == truth).Select(x => x.Score).DefaultIfEmpty(double.NaN).First();
        if (double.IsNaN(own))
            return (Len: q.LengthAa, Rank: 0, Recut: 0, Aligned: 0, Identity: identity, Windows: 0, Moved: 0, Capped: false, Uneven: false, Mismatch: false);
        var others = scored.Where(x => x.Gene != truth).Select(x => x.Score).ToArray();
        int Rank(double value) => 1 + others.Count(s => s > value);
        int gi = stored[truth];
        var gene = p.Genes[gi];
        var geneProtein = proteins[truth];
        int window = ZCurveGeneProfile.WindowOf(gene.Residues);
        int count = Math.Min(q.WindowCount, gene.WindowCount);
        var (offsets, capped) = Correspondence(protein, geneProtein);
        var cut = new double[count * featureCount];
        var byShift = new Dictionary<int, double[]>();
        int moved = 0;
        for (int w = 0; w < count; w++)
        {
            // The window's first residue whose codon position 1 lies in it: position 2r is in [w * window, (w + 1) * window).
            int anchor = Math.Min((w * window + 1) / 2, geneProtein.Length - 1);
            int shift = offsets[anchor];
            if (shift != 0) moved++;
            if (!byShift.TryGetValue(shift, out var features))
                byShift[shift] = features = ZCurveResidueProfile.FeaturesFromProtein(Shifted(protein, shift, gene.Residues));
            Array.Copy(features, w * featureCount, cut, w * featureCount, featureCount);
        }
        var plain = byShift.TryGetValue(0, out var zero) ? zero : ZCurveResidueProfile.FeaturesFromProtein(Shifted(protein, 0, gene.Residues));
        double recut = p.Score(ZCurveResidueProfile.QueryFromFeatures(plain[..(count * featureCount)]), gi);
        double aligned = p.Score(ZCurveResidueProfile.QueryFromFeatures(cut), gi);
        return (Len: q.LengthAa, Rank: Rank(own), Recut: Rank(recut), Aligned: Rank(aligned), Identity: identity, Windows: count, Moved: moved,
            Capped: capped, Uneven: geneProtein.Length != gene.Residues, Mismatch: p.Score(packed, gi) != own);
    }).ToArray();

    double P(int n, int of) => 100.0 * n / Math.Max(1, of);
    int N = results.Length;
    var compared = results.Where(r => r.Rank > 0).ToArray();
    Console.WriteLine($"\n==== {target}: {N:N0} queries");
    Console.WriteLine($"right gene first: today {P(results.Count(r => r.Rank == 1), N):F1}%, recut at the gene's windows {P(results.Count(r => r.Recut == 1), N):F1}%, " +
        $"cut along the alignment {P(results.Count(r => r.Aligned == 1), N):F1}% (the ceiling; rule 65%)");
    Console.WriteLine($"   compared at all {P(compared.Length, N):F1}% (the ceiling can't pass this), in the top 50: today {P(results.Count(r => r.Rank is > 0 and <= 50), N):F1}%, " +
        $"aligned {P(results.Count(r => r.Aligned is > 0 and <= 50), N):F1}%; top 5 {P(results.Count(r => r.Rank is > 0 and <= 5), N):F1}% -> {P(results.Count(r => r.Aligned is > 0 and <= 5), N):F1}%");
    Console.WriteLine($"   of the compared: the alignment moved {P(compared.Count(r => r.Moved > 0), compared.Length):F1}% of queries ({P(compared.Sum(r => r.Moved), compared.Sum(r => r.Windows)):F1}% of windows); " +
        $"lost first place {compared.Count(r => r.Rank == 1 && r.Aligned != 1):N0}, won it {compared.Count(r => r.Rank != 1 && r.Aligned == 1):N0}");
    Console.WriteLine($"   checks: scores off the stored row {results.Count(r => r.Mismatch):N0}, alignment too large {results.Count(r => r.Capped):N0}, " +
        $"gene protein not the stored length {results.Count(r => r.Uneven):N0}");
    Console.WriteLine("identity  today -> aligned  " + string.Join("  ", new[] { (0.0, 0.3), (0.3, 0.4), (0.4, 0.5), (0.5, 0.6), (0.6, 0.7), (0.7, 0.8), (0.8, 1.01) }.Select(b =>
    {
        var x = results.Where(r => r.Identity >= b.Item1 && r.Identity < b.Item2).ToArray();
        return $"{100 * b.Item1:F0}%+: {P(x.Count(r => r.Rank == 1), x.Length):F0} -> {P(x.Count(r => r.Aligned == 1), x.Length):F0}% of {x.Length:N0}";
    })));
    foreach (var (name, of) in new (string, Func<int, bool>)[] { ("under 500 aa", l => l < 500), ("500 aa and up", l => l >= 500) })
    {
        var x = results.Where(r => of(r.Len)).ToArray();
        Console.WriteLine($"{name} ({x.Length:N0}): first today {P(x.Count(r => r.Rank == 1), x.Length):F1}%, recut {P(x.Count(r => r.Recut == 1), x.Length):F1}%, " +
            $"aligned {P(x.Count(r => r.Aligned == 1), x.Length):F1}%; compared {P(x.Count(r => r.Rank > 0), x.Length):F1}%");
    }
}

// Where each gene residue's query residue is, as the real alignment pairs them: Smith-Waterman with affine gaps (BLOSUM62, 11 + 1 a
// residue, the scheme ProteinRelatives uses) and a traceback, which ProteinRelatives.Align doesn't keep. A gene residue the alignment
// leaves unpaired, inside a gap or outside the block, takes the nearest paired one's offset, so the shift carries on through it. The
// result is the offset query index - gene index at every gene residue. Capped is true when the matrix would be too large and every
// offset is 0.
static (int[] Offsets, bool Capped) Correspondence(string query, string gene)
{
    const int open = 12, extend = 1, floor = int.MinValue / 4, cells = 25_000_000;
    int n = gene.Length, m = query.Length;
    var offsets = new int[n];
    if ((long)n * (m + 1) > cells) return (offsets, true);
    var a = ProteinRelatives.Encode(gene);
    var b = ProteinRelatives.Encode(query);
    var matrix = Blosum62.Matrix;
    var previous = new int[m + 1];
    var current = new int[m + 1];
    var up = new int[m + 1];
    Array.Fill(up, floor);
    var back = new byte[(long)n * (m + 1)];
    int best = 0, bestGene = 0, bestQuery = 0;
    for (int i = 1; i <= n; i++)
    {
        int left = floor;
        long atRow = (long)(i - 1) * (m + 1);
        int scores = 21 * a[i - 1];
        for (int j = 1; j <= m; j++)
        {
            byte flags = 0;
            if (up[j] - extend >= previous[j] - open) flags |= 4;
            up[j] = Math.Max(previous[j] - open, up[j] - extend);
            if (left - extend >= current[j - 1] - open) flags |= 8;
            left = Math.Max(current[j - 1] - open, left - extend);
            int cell = 0, from = 0;
            int diagonal = previous[j - 1] + matrix[scores + b[j - 1]];
            if (diagonal > cell) (cell, from) = (diagonal, 1);
            if (up[j] > cell) (cell, from) = (up[j], 2);
            if (left > cell) (cell, from) = (left, 3);
            current[j] = cell;
            back[atRow + j] = (byte)(flags | from);
            if (cell > best) (best, bestGene, bestQuery) = (cell, i, j);
        }
        (previous, current) = (current, previous);
    }
    if (best == 0) return (offsets, false);

    var paired = new int[n];
    Array.Fill(paired, -1);
    for (int i = bestGene, j = bestQuery, state = 0; i > 0 && j > 0;)
    {
        byte flags = back[(long)(i - 1) * (m + 1) + j];
        if (state == 0)
        {
            int from = flags & 3;
            if (from == 0) break;
            if (from == 1) paired[--i] = --j;
            else state = from - 1;
        }
        else if (state == 1)
        {
            i--;
            state = (flags & 4) != 0 ? 1 : 0;
        }
        else
        {
            j--;
            state = (flags & 8) != 0 ? 2 : 0;
        }
    }

    int carried = int.MinValue;
    for (int i = 0; i < n; i++)
    {
        if (paired[i] >= 0) carried = paired[i] - i;
        offsets[i] = carried;
    }
    int lead = Array.FindIndex(offsets, o => o != int.MinValue);
    for (int i = 0; i < lead; i++) offsets[i] = offsets[lead];
    return (offsets, false);
}

// BLOSUM62 in ProteinRelatives.Residues order, copied from ProteinRelatives (whose own matrix is private); 20 is an unknown or masked
// residue, as Encode writes it.
internal static class Blosum62
{
    private const string rows = """
        4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0
        -1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3
        -2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3
        -2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3
        0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
        -1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2
        -1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2
        0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3
        -2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3
        -1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3
        -1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1
        -1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2
        -1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1
        -2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1
        -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2
        1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2
        0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0
        -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3
        -2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1
        0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4
        """;
    public static readonly int[] Matrix = Read();

    private static int[] Read()
    {
        var found = new int[21 * 21];
        Array.Fill(found, -1);
        var read = rows.Split('\n').Select(r => r.Split(' ', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).Select(int.Parse).ToArray()).ToArray();
        for (int a = 0; a < 20; a++)
            for (int b = 0; b < 20; b++) found[21 * a + b] = read[a][b];
        return found;
    }
}
