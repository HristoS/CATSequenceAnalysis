using System.IO.Compression;

// What splice_join_check.cs --genome writes beside its CSV (<output>.genes.tsv): every annotated gene with its outcome, and every call,
// each with its exons on the forward strand (0-based, end exclusive, ascending).
internal sealed record GeneStructure(string Genome, bool Called, string SeqId, bool Reverse, (int Start, int End)[] Exons, string Class,
    string Reason, bool Partial, string Product, string Name)
{
    public int Start => Exons[0].Start;
    public int End => Exons[^1].End;
    public int Bases => Exons.Sum(e => e.End - e.Start);

    public bool IsNamed => Product.Length > 0 && !new[] { "hypothetical", "uncharacterized", "unnamed" }.Any(w => Product.Contains(w, StringComparison.OrdinalIgnoreCase));

    /// <summary>"exact", "missed" (nothing called on it), "extra" (a call on no annotated gene), or null for everything between.</summary>
    public string? Group => Called ? (Class == "extra" ? "extra" : null) : Class == "exact" ? "exact" : Class.StartsWith("missed", StringComparison.Ordinal) ? "missed" : null;
}

internal static class GeneStructures
{
    /// <summary>The annotated genes and the calls; or, asked for by kind, the calls dropped because they lost to the other strand.</summary>
    public static List<GeneStructure> Read(string path, bool dropped = false) => File.ReadLines(path).Skip(1).Select(line => line.Split('\t')).Where(f => f[1] == "dropped" == dropped).Select(f =>
    {
        var exons = f[4].Split(';').Select(e => e.Split('-')).Select(e => (int.Parse(e[0]), int.Parse(e[1]))).ToArray();
        return new GeneStructure(f[0], f[1] == "called", f[2], f[3] == "-", exons, f[5], f[6], bool.Parse(f[7]), f[8], f[9]);
    }).ToList();

    /// <summary>The genome by sequence name (the header's first word), letters as in the file: lower case is soft-masked repeat.</summary>
    public static Dictionary<string, string> ReadGenome(string path)
    {
        var genome = new Dictionary<string, string>();
        using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress), bufferSize: 1 << 20);
        var sequence = new System.Text.StringBuilder();
        string? name = null;
        while (reader.ReadLine() is { } line)
        {
            if (line.Length > 0 && line[0] == '>')
            {
                if (name is not null) genome[name] = sequence.ToString();
                name = line[1..].Split(' ', 2)[0];
                sequence.Clear();
            }
            else sequence.Append(line.Trim());
        }
        if (name is not null) genome[name] = sequence.ToString();
        return genome;
    }

    public static string CodingSequence(GeneStructure gene, string sequence)
    {
        var cds = string.Concat(gene.Exons.Select(e => sequence[e.Start..e.End]));
        return gene.Reverse ? ReverseComplement(cds) : cds;
    }

    public static string ReverseComplement(string s) => string.Create(s.Length, s, (span, source) =>
    {
        for (int i = 0; i < span.Length; i++)
            span[i] = source[^(i + 1)] switch
            {
                'A' => 'T', 'T' => 'A', 'C' => 'G', 'G' => 'C', 'a' => 't', 't' => 'a', 'c' => 'g', 'g' => 'c', _ => 'N',
            };
    });

    /// <summary>Residues from <paramref name="offset"/>, standard code; X for a codon with an ambiguous base, * for a stop.</summary>
    public static string Translate(string cds, int offset = 0)
    {
        const string code = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVV*Y*YSSSS*CWCLFLF"; // codons in A, C, G, T order
        var protein = new char[(cds.Length - offset) / 3];
        for (int i = 0; i < protein.Length; i++)
        {
            int at = offset + 3 * i, a = Digit(cds[at]), b = Digit(cds[at + 1]), c = Digit(cds[at + 2]);
            protein[i] = (a | b | c) < 0 ? 'X' : code[16 * a + 4 * b + c];
        }
        return new string(protein);
    }

    public static int Digit(char c) => c switch { 'A' or 'a' => 0, 'C' or 'c' => 1, 'G' or 'g' => 2, 'T' or 't' => 3, _ => -1 };

    /// <summary>ATG to stop, 50 aa and up, the first ATG after a stop, in DNA clear of annotated and called genes on both strands, mostly unmasked.</summary>
    public static List<(string SeqId, int Start, int End, bool Reverse)> ChanceOrfs(Dictionary<string, string> genome, List<GeneStructure> genes, ref long clear)
    {
        var found = new List<(string, int, int, bool)>();
        foreach (var (id, s) in genome)
        {
            int at = 0;
            foreach (var g in genes.Where(g => g.SeqId == id).OrderBy(g => g.Start).Append(null))
            {
                int end = g?.Start ?? s.Length;
                if (end - at >= 300)
                {
                    clear += end - at;
                    var piece = s[at..end];
                    foreach (bool reverse in new[] { false, true })
                    {
                        var p = reverse ? ReverseComplement(piece) : piece;
                        for (int frame = 0; frame < 3; frame++)
                        {
                            int start = -1;
                            // An ORF counts only after a stop seen in its frame, so its ATG is the first one.
                            bool open = false;
                            for (int i = frame; i + 3 <= p.Length; i += 3)
                            {
                                var residue = Translate(p.Substring(i, 3))[0];
                                if (residue == 'X') { open = false; start = -1; }
                                else if (residue == '*')
                                {
                                    if (start >= 0 && i + 3 - start >= 153 && p.AsSpan(start, i + 3 - start).ToArray().Count(char.IsLower) <= (i + 3 - start) / 2)
                                        found.Add(reverse ? (id, end - i - 3, end - start, true) : (id, at + start, at + i + 3, false));
                                    (open, start) = (true, -1);
                                }
                                else if (residue == 'M' && open && start < 0) start = i;
                            }
                        }
                    }
                }
                if (g is not null) at = Math.Max(at, g.End);
            }
        }
        return found;
    }
}
