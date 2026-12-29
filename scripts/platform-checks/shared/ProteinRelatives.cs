using System.IO.Compression;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

// Proteins to compare with: the ones sharing most k-mers with a query near one diagonal, and their Smith-Waterman scores (BLOSUM62, gap
// 11 + 1 a residue). Residues are indices into Residues, 20 for unknown or masked.
internal sealed class ProteinRelatives
{
    public const string Residues = "ARNDCQEGHILKMFPSTWYV";
    private const int keep = 10, lanes = 16, pastTheEnd = 21;
    private const string blosum = """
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
    private static readonly int[,] matrix = ReadMatrix();
    private static readonly short[] rows = [.. Enumerable.Range(0, 22 * 21).Select(i => i / 21 == pastTheEnd ? (short)-2000 : (short)matrix[i / 21, i % 21])];

    private readonly int k;
    // Every k-mer's places, protein and position, by counting sort; and where each protein starts when all are laid end to end.
    private readonly int[] starts, offsets;
    private readonly (int Protein, int At)[] places;
    [ThreadStatic] private static ushort[]? counts;
    [ThreadStatic] private static Vector256<short>[]? row, gaps;

    public ProteinRelatives((int Genus, byte[] Protein)[] proteins, int k = 4)
    {
        (Proteins, this.k) = (proteins, k);
        int keys = (int)Math.Pow(20, k);
        starts = new int[keys + 1];
        offsets = new int[proteins.Length + 1];
        for (int j = 0; j < proteins.Length; j++) offsets[j + 1] = offsets[j] + proteins[j].Protein.Length;
        foreach (var (_, p) in proteins) for (int i = 0; i + k <= p.Length; i++) if (Key(p, i) is >= 0 and int key) starts[key + 1]++;
        for (int i = 0; i < keys; i++) starts[i + 1] += starts[i];
        places = new (int, int)[starts[^1]];
        var next = starts[..^1].ToArray();
        for (int j = 0; j < proteins.Length; j++) for (int i = 0; i + k <= proteins[j].Protein.Length; i++) if (Key(proteins[j].Protein, i) is >= 0 and int key) places[next[key]++] = (j, i);
    }

    public (int Genus, byte[] Protein)[] Proteins { get; }
    public int Places => places.Length;

    /// <summary>The stored reference set (reference_proteins.cs), masked, and the genus of each file by its index.</summary>
    public static (ProteinRelatives Library, string[] Genera) Read(string folder, int k = 4)
    {
        var files = File.ReadLines(Path.Combine(folder, "index.tsv")).Skip(1).Select(l => l.Split('\t')).Select(f => (File: f[0], Genus: f[1].Split(' ')[0])).ToArray();
        var genera = files.Select(f => f.Genus).Distinct().ToArray();
        return (new ProteinRelatives([.. files.AsParallel().AsOrdered().SelectMany(f =>
        {
            var found = new List<(int, byte[])>();
            var text = new System.Text.StringBuilder();
            void Add() { if (text.Length > 0) found.Add((Array.IndexOf(genera, f.Genus), LowComplexity.Mask(Encode(text.ToString())))); text.Clear(); }
            using var reader = new StreamReader(new GZipStream(File.OpenRead(Path.Combine(folder, f.File)), CompressionMode.Decompress), bufferSize: 1 << 20);
            while (reader.ReadLine() is { } line) if (line.StartsWith('>')) Add(); else text.Append(line);
            Add();
            return found;
        })], k), genera);
    }

    public static byte[] Encode(string protein) => [.. protein.Select(c => Residues.IndexOf(c) is >= 0 and int i ? (byte)i : (byte)20)];
    public static int Self(byte[] protein) { int total = 0; foreach (byte x in protein) if (x < 20) total += matrix[x, x]; return total; }

    /// <summary>The proteins of other genera sharing most k-mers within 16 residues of one diagonal, at least two, best first.</summary>
    public List<int> Find(byte[] query, int ownGenus)
    {
        // Each protein gets its own run of diagonal bins, wide enough for this query; only the touched ones are read and cleared.
        int stride = (query.Length >> 4) + 4, low = (65536 - query.Length) >> 4;
        long size = (offsets[^1] >> 4) + (long)Proteins.Length * stride;
        if (counts is null || counts.Length < size) counts = new ushort[size];
        var touched = new List<(int Bin, int Protein)>();
        for (int i = 0; i + k <= query.Length; i++)
        {
            int key = Key(query, i);
            if (key < 0) continue;
            for (int x = starts[key]; x < starts[key + 1]; x++)
            {
                var (protein, at) = places[x];
                if (Proteins[protein].Genus == ownGenus) continue;
                int bin = (offsets[protein] >> 4) + protein * stride + ((at - i + 65536) >> 4) - low;
                if (counts[bin]++ == 0) touched.Add((bin, protein));
            }
        }
        var shared = touched.Select(t => (t.Protein, Count: (int)counts[t.Bin])).Where(t => t.Count > 1).ToList();
        foreach (var (bin, _) in touched) counts[bin] = 0;
        return [.. shared.OrderByDescending(t => t.Count).Take(3 * keep).Select(t => t.Protein).Distinct().Take(keep)];
    }

    /// <summary>The score of each protein with one other, sixteen at a time; what they begin with in common with the first is aligned once.</summary>
    public static int[] Scores(IReadOnlyList<byte[]> many, byte[] one)
    {
        var scores = new int[many.Count];
        // 16-bit lanes hold every score up to the smaller self-score.
        if (Self(one) > 30_000) { for (int i = 0; i < scores.Length; i++) scores[i] = Score(many[i], one); return scores; }
        int m = one.Length, trunkAt = 0;
        if (row is null || row.Length < 2 * m) { row = new Vector256<short>[2 * m]; gaps = new Vector256<short>[2 * m]; }
        Span<Vector256<short>> h = row.AsSpan(0, m), up = gaps.AsSpan(0, m), trunk = row.AsSpan(m, m), trunkUp = gaps.AsSpan(m, m);
        trunk.Clear(); trunkUp.Clear();
        Span<Vector256<short>> profile = stackalloc Vector256<short>[21];
        Span<short> lane = stackalloc short[lanes];
        var trunkTop = Vector256<short>.Zero;
        var order = Enumerable.Range(0, scores.Length).Select(i => (Index: i, Common: many[i].AsSpan().CommonPrefixLength(many[0]))).OrderBy(x => x.Common).ToArray();
        for (int from = 0; from < scores.Length; from += lanes)
        {
            int used = Math.Min(lanes, scores.Length - from), longest = 0;
            for (int l = 0; l < used; l++) longest = Math.Max(longest, many[order[from + l].Index].Length);
            for (; trunkAt < order[from].Common; trunkAt++)
            {
                for (int r = 0; r < 21; r++) profile[r] = Vector256.Create(rows[many[0][trunkAt] * 21 + r]);
                trunkTop = Vector256.Max(trunkTop, Row(trunk, trunkUp, profile, one));
            }
            trunk.CopyTo(h); trunkUp.CopyTo(up);
            var top = trunkTop;
            for (int i = trunkAt; i < longest; i++)
            {
                for (int r = 0; r < 21; r++)
                {
                    lane.Fill(-2000);
                    for (int l = 0; l < used; l++) { var p = many[order[from + l].Index]; lane[l] = rows[(i < p.Length ? p[i] : pastTheEnd) * 21 + r]; }
                    profile[r] = Vector256.Create<short>(lane);
                }
                top = Vector256.Max(top, Row(h, up, profile, one));
            }
            for (int l = 0; l < used; l++) scores[order[from + l].Index] = top[l];
        }
        return scores;
    }

    // One residue of each lane against the whole other protein; the highest score met in the row.
    private static Vector256<short> Row(Span<Vector256<short>> h, Span<Vector256<short>> up, ReadOnlySpan<Vector256<short>> profile, byte[] one)
    {
        ref var cells = ref MemoryMarshal.GetReference(h); ref var above = ref MemoryMarshal.GetReference(up);
        ref var scores = ref MemoryMarshal.GetReference(profile); ref byte residue = ref MemoryMarshal.GetArrayDataReference(one);
        Vector256<short> open = Vector256.Create((short)12), extend = Vector256.Create((short)1), zero = Vector256<short>.Zero;
        Vector256<short> diagonal = zero, left = zero, before = zero, top = zero;
        for (nint j = 0; j < h.Length; j++)
        {
            var old = Unsafe.Add(ref cells, j);
            var gap = Avx2.Max(Avx2.Subtract(old, open), Avx2.Subtract(Unsafe.Add(ref above, j), extend));
            Unsafe.Add(ref above, j) = gap;
            left = Avx2.Max(Avx2.Subtract(before, open), Avx2.Subtract(left, extend));
            before = Avx2.Max(Avx2.Max(Avx2.Max(zero, Avx2.Add(diagonal, Unsafe.Add(ref scores, (nint)Unsafe.Add(ref residue, j)))), gap), left);
            diagonal = old;
            Unsafe.Add(ref cells, j) = before;
            top = Avx2.Max(top, before);
        }
        return top;
    }
    public static int Score(byte[] a, byte[] b)
    {
        var h = new int[b.Length + 1];
        var up = new int[b.Length + 1];
        int top = 0;
        foreach (byte x in a)
        {
            int diagonal = 0, left = 0, before = 0;
            for (int j = 1; j < h.Length; j++)
            {
                int above = h[j];
                up[j] = Math.Max(above - 12, up[j] - 1);
                left = Math.Max(before - 12, left - 1);
                before = Math.Max(Math.Max(0, diagonal + matrix[x, b[j - 1]]), Math.Max(up[j], left));
                diagonal = above;
                h[j] = before;
                if (before > top) top = before;
            }
        }
        return top;
    }

    /// <summary>The shares of both proteins inside their best local alignment. Score, start in a and start in b travel in one number.</summary>
    public static (double A, double B) Covers(byte[] a, byte[] b)
    {
        const long one = 1L << 32;
        var h = new long[b.Length + 1];
        var up = new long[b.Length + 1];
        long top = 0;
        int endA = 0, endB = 0;
        for (int i = 0; i < a.Length; i++)
        {
            long diagonal = 0, left = 0, before = 0;
            int from = a[i] * 21;
            for (int j = 1; j < h.Length; j++)
            {
                long above = h[j], gap = Math.Max(above - 12 * one, up[j] - one);
                up[j] = gap;
                left = Math.Max(before - 12 * one, left - one);
                long cell = (diagonal >= one ? diagonal : (long)i << 16 | (uint)(j - 1)) + rows[from + b[j - 1]] * one;
                cell = Math.Max(cell, Math.Max(gap, left));
                before = cell >= one ? cell : 0;
                diagonal = above;
                h[j] = before;
                if (before >> 32 > top >> 32) (top, endA, endB) = (before, i + 1, j);
            }
        }
        return top == 0 ? (0, 0) : ((endA - (top >> 16 & 0xFFFF)) / (double)a.Length, (endB - (top & 0xFFFF)) / (double)b.Length);
    }

    // Local alignment with affine gaps; starts and matches are carried along with the scores, so no trace is kept.
    public static Hit Align(byte[] a, byte[] b)
    {
        int m = b.Length;
        var h = new (int Score, int A, int B, int Same, int Length)[m + 1];
        var up = new (int Score, int A, int B, int Same, int Length)[m + 1];
        Array.Fill(up, (-1000, 0, 0, 0, 0));
        (int Score, int A, int B, int Same, int Length) top = default;
        int endA = 0, endB = 0;
        for (int i = 1; i <= a.Length; i++)
        {
            var diagonal = h[0];
            (int Score, int A, int B, int Same, int Length) left = (-1000, 0, 0, 0, 0);
            for (int j = 1; j <= m; j++)
            {
                var above = h[j]; var before = h[j - 1];
                up[j] = above.Score - 12 >= up[j].Score - 1 ? (above.Score - 12, above.A, above.B, above.Same, above.Length + 1) : (up[j].Score - 1, up[j].A, up[j].B, up[j].Same, up[j].Length + 1);
                left = before.Score - 12 >= left.Score - 1 ? (before.Score - 12, before.A, before.B, before.Same, before.Length + 1) : (left.Score - 1, left.A, left.B, left.Same, left.Length + 1);
                int s = matrix[a[i - 1], b[j - 1]], same = a[i - 1] == b[j - 1] ? 1 : 0;
                var cell = diagonal.Score > 0 ? (diagonal.Score + s, diagonal.A, diagonal.B, diagonal.Same + same, diagonal.Length + 1) : (Score: s, A: i - 1, B: j - 1, Same: same, Length: 1);
                if (up[j].Score > cell.Item1) cell = up[j];
                if (left.Score > cell.Item1) cell = left;
                if (cell.Item1 <= 0) cell = default;
                diagonal = above;
                h[j] = cell;
                if (cell.Item1 > top.Score) (top, endA, endB) = (cell, i, j);
            }
        }
        return top.Score == 0 ? new Hit(0, 0, 0, 0) : new Hit(top.Score, top.Same / (double)top.Length, (endA - top.A) / (double)a.Length, (endB - top.B) / (double)m);
    }

    private int Key(byte[] p, int at)
    {
        int key = 0;
        for (int i = at; i < at + k; i++) { if (p[i] > 19) return -1; key = key * 20 + p[i]; }
        return key;
    }

    private static int[,] ReadMatrix()
    {
        var found = new int[21, 21];
        var read = blosum.Split('\n').Select(r => r.Split(' ', StringSplitOptions.RemoveEmptyEntries | StringSplitOptions.TrimEntries).Select(int.Parse).ToArray()).ToArray();
        for (int a = 0; a < 21; a++) for (int b = 0; b < 21; b++) found[a, b] = a == 20 || b == 20 ? -1 : read[a][b];
        for (int a = 0; a < 20; a++) for (int b = 0; b < 20; b++) if (found[a, b] != found[b, a]) throw new InvalidOperationException("The matrix isn't symmetric.");
        return found;
    }
}

internal sealed record Hit(int Score, double Identity, double QueryCover, double TargetCover);
internal static class LowComplexity
{
    public static byte[] Mask(byte[] protein)
    {
        const int window = 12;
        var masked = protein.ToArray();
        Span<int> counts = stackalloc int[21];
        for (int i = 0; i + window <= protein.Length; i++)
        {
            counts.Clear();
            for (int j = i; j < i + window; j++) counts[protein[j]]++;
            double bits = 0;
            foreach (int c in counts) if (c > 0) bits -= c / (double)window * Math.Log2(c / (double)window);
            if (bits < 2.2) masked.AsSpan(i, window).Fill(20);
        }
        return masked;
    }
}
