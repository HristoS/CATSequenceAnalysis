using System.Globalization;
using System.Text.RegularExpressions;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// One protein of a relative placed on a genome by miniprot: the exons it lies on (0-based, end exclusive, in genome order), the strand,
    /// miniprot's score, and the first and last residue the placement holds of the protein's <paramref name="Length"/>.
    /// </summary>
    public sealed record ProteinPlacement(string Sequence, bool Reverse, (int Start, int End)[] Exons, int Score, int From, int To, int Length)
    {
        public int Start => Exons[0].Start;

        public int End => Exons[^1].End;

        public int Bases { get; } = Exons.Sum(e => e.End - e.Start);
    }

    /// <summary>What a miniprot run placed: all of it, and how much was left out for holding under 70% of its protein or for a frameshift or a stop inside.</summary>
    public sealed record PlacementTally(int Total, int Short, int Flawed)
    {
        public int Usable => Total - Short - Flawed;
    }

    /// <param name="Usable">The placements that hold at least 70% of their protein with no frameshift or stop inside, in miniprot's order.</param>
    /// <param name="Log">The line miniprot ends its log with (real time, CPU time, peak memory), where it gave one.</param>
    public sealed record PlacementSet(List<ProteinPlacement> Usable, PlacementTally Tally, string? Log = null);

    /// <summary>A gene placed from a relative's protein and ended on this genome's own bases: its exons in genome order and its coding sequence in coding orientation, stop codon included.</summary>
    public sealed record RelativeGene(string Sequence, bool Reverse, (int Start, int End)[] Exons, string Gene)
    {
        public int Start => Exons[0].Start;

        public int End => Exons[^1].End;
    }

    /// <summary>Reads miniprot's GFF (<c>--gff</c>) line by line, one placement at a time, and keeps the usable ones.</summary>
    public sealed class PlacementReader
    {
        public const double MinPlacedShare = 0.7;
        private static readonly Regex target = new(@"Target=\S+ (\d+) (\d+)", RegexOptions.Compiled);

        private readonly List<ProteinPlacement> usable = [];
        private readonly List<(int Start, int End)> exons = [];
        private int total;
        private int tooShort;
        private int flawed;
        private int nextLength;
        private string? sequence;
        private bool reverse;
        private bool clean;
        private int score;
        private int from;
        private int to;
        private int length;

        public static PlacementSet Read(IEnumerable<string> lines)
        {
            var reader = new PlacementReader();
            foreach (var line in lines) reader.Add(line);
            return reader.Finish();
        }

        public void Add(string line)
        {
            // The PAF line before each placement holds the protein's length.
            if (line.StartsWith("##PAF", StringComparison.Ordinal))
            {
                nextLength = int.Parse(line.Split('\t')[2], CultureInfo.InvariantCulture);
                return;
            }
            if (line.Length == 0 || line[0] == '#') return;
            var fields = line.Split('\t');
            if (fields.Length < 9) return;
            if (fields[2] == "mRNA")
            {
                Complete();
                var attributes = fields[8];
                var span = target.Match(attributes);
                sequence = fields[0];
                reverse = fields[6] == "-";
                score = int.TryParse(fields[5], NumberStyles.Integer, CultureInfo.InvariantCulture, out var whole)
                    ? whole : (int)Math.Round(double.Parse(fields[5], CultureInfo.InvariantCulture));
                from = int.Parse(span.Groups[1].Value, CultureInfo.InvariantCulture);
                to = int.Parse(span.Groups[2].Value, CultureInfo.InvariantCulture);
                length = nextLength;
                clean = !attributes.Contains("Frameshift=", StringComparison.Ordinal) && !attributes.Contains("StopCodon=", StringComparison.Ordinal);
            }
            else if (fields[2] == "CDS" && sequence is not null)
                exons.Add((int.Parse(fields[3], CultureInfo.InvariantCulture) - 1, int.Parse(fields[4], CultureInfo.InvariantCulture)));
        }

        public PlacementSet Finish()
        {
            Complete();
            return new PlacementSet(usable, new PlacementTally(total, tooShort, flawed));
        }

        private void Complete()
        {
            if (sequence is null) return;
            total++;
            if (to - from + 1 < MinPlacedShare * length) tooShort++;
            else if (!clean) flawed++;
            else
            {
                exons.Sort();
                usable.Add(new ProteinPlacement(sequence, reverse, [.. exons], score, from, to, length));
            }
            sequence = null;
            exons.Clear();
        }
    }

    /// <summary>
    /// Many proteins of relatives land on the same gene, and several genes of a family on one stretch: the placements are taken best score
    /// first, and one that shares more than a tenth of its coding bases with a placement already kept is dropped.
    /// </summary>
    public static class PlacementMerge
    {
        public const double MaxSharedShare = 0.1;
        private const int binBases = 100_000;

        /// <summary>The sharing is counted on either strand, against the smaller of the two placements.</summary>
        public static List<ProteinPlacement> Merge(IEnumerable<ProteinPlacement> usable)
        {
            var kept = new List<ProteinPlacement>();
            var near = new Dictionary<(string, int), List<ProteinPlacement>>();
            foreach (var p in usable.OrderByDescending(p => p.Score).ThenBy(p => p.Sequence, StringComparer.Ordinal).ThenBy(p => p.Start))
            {
                var bins = Enumerable.Range(p.Start / binBases, p.End / binBases - p.Start / binBases + 1).Select(b => (p.Sequence, b)).ToArray();
                if (bins.SelectMany(b => near.GetValueOrDefault(b) ?? []).Any(k => Shared(k.Exons, p.Exons) > MaxSharedShare * Math.Min(k.Bases, p.Bases))) continue;
                kept.Add(p);
                foreach (var b in bins) (near.TryGetValue(b, out var list) ? list : near[b] = []).Add(p);
            }
            return kept;
        }

        /// <summary>Bases two exon lists have in common; both in genome order.</summary>
        internal static int Shared((int Start, int End)[] a, (int Start, int End)[] b)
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
    }

    /// <summary>
    /// A placement holds the middle of a gene well and its ends badly: miniprot aligns the relative's protein, whose first and last residues
    /// often differ from this species'. The start is the in-frame ATG nearest to where the relative's first residue would lie, within 30
    /// codons of it, and the stop the first in-frame stop within 100 codons past where its last residue would lie; a placement with no start
    /// or no stop in reach is no gene. This is what <c>relative_genes_check.cs</c> measured (results/README.md section 2), step for step.
    /// </summary>
    public static class GeneEnds
    {
        private const int startReachBases = 90;
        private const int stopReachCodons = 100;

        /// <summary>
        /// The genes of the placements, found sequence by sequence in <paramref name="records"/> so that only one sequence's bases are in
        /// memory at a time (a sequence with no placement is skipped unread).
        /// </summary>
        /// <param name="records">The genome's sequences by name, their bases uppercase, as <see cref="FastaReader.ReadRecordStreams"/> gives them.</param>
        /// <param name="geneticCode">The translation table the proteins are checked with.</param>
        public static List<RelativeGene> MendAll(IReadOnlyCollection<ProteinPlacement> kept, IEnumerable<(string Name, TextReader Bases)> records, string geneticCode)
        {
            var bySequence = kept.GroupBy(p => p.Sequence, StringComparer.Ordinal).ToDictionary(g => g.Key, g => g.ToList(), StringComparer.Ordinal);
            var genes = new List<RelativeGene>();
            foreach (var (name, reader) in records)
            {
                if (!bySequence.TryGetValue(name, out var placements)) continue;
                var bases = ReadBases(reader);
                foreach (var placement in placements)
                    if (Mend(placement, bases, geneticCode) is { } gene) genes.Add(gene);
            }
            return genes;
        }

        /// <returns>The gene, or null where no start or no stop is in reach, the exons don't add up to whole codons, or the protein is under 50 aa or has a stop inside.</returns>
        public static RelativeGene? Mend(ProteinPlacement placement, byte[] bases, string geneticCode)
        {
            int n = bases.Length;
            if (placement.End > n) return null;
            var strand = new StrandReader(bases, placement.Reverse);
            // Works along the gene's own strand: place x there is x on the forward strand, or n - x on the reverse one.
            var exons = placement.Reverse
                ? placement.Exons.Reverse().Select(e => (Start: n - e.End, End: n - e.Start)).ToArray()
                : placement.Exons.Select(e => (Start: e.Start, End: e.End)).ToArray();

            int first = exons[0].Start, expected = first - 3 * (placement.From - 1), start = -1;
            for (int x = first; x >= Math.Max(0, expected - startReachBases); x -= 3)
            {
                if (strand.IsStop(x)) break;
                if (strand.IsStart(x) && (start < 0 || Math.Abs(x - expected) < Math.Abs(start - expected))) start = x;
            }
            for (int x = first + 3; x + 3 <= Math.Min(exons[0].End, expected + startReachBases + 3); x += 3)
                if (strand.IsStart(x) && (start < 0 || Math.Abs(x - expected) < Math.Abs(start - expected))) start = x;
            if (start < 0) return null;
            exons[0].Start = start;

            // The last exon runs on to its first in-frame stop, unless it already ends with one.
            int end = exons[^1].End;
            if (exons.Sum(e => e.End - e.Start) % 3 != 0) return null;
            if (exons[^1].End - exons[^1].Start < 3 || !strand.IsStop(end - 3))
            {
                int limit = Math.Min(n - 3, end + 3 * (placement.Length - placement.To + stopReachCodons)), x = end;
                while (x <= limit && !strand.IsStop(x)) x += 3;
                if (x > limit) return null;
                exons[^1].End = x + 3;
            }

            var inGenome = placement.Reverse ? exons.Reverse().Select(e => (Start: n - e.End, End: n - e.Start)).ToArray() : exons;
            var gene = Splice(bases, inGenome, placement.Reverse);
            var protein = ZCurveGeneProfile.Translate(gene, geneticCode);
            return protein.Length < ZCurveGeneProfile.MinResidues || protein.Contains('*') ? null : new RelativeGene(placement.Sequence, placement.Reverse, inGenome, gene);
        }

        private static string Splice(byte[] bases, (int Start, int End)[] exons, bool reverse)
        {
            var gene = new char[exons.Sum(e => e.End - e.Start)];
            int at = 0;
            foreach (var (start, end) in exons)
                for (int i = start; i < end; i++) gene[at++] = (char)bases[i];
            if (reverse)
            {
                Array.Reverse(gene);
                for (int i = 0; i < gene.Length; i++) gene[i] = StrandReader.Complement(gene[i]);
            }
            return new string(gene);
        }

        private static byte[] ReadBases(TextReader reader)
        {
            var chunks = new List<byte[]>();
            var buffer = new char[1 << 20];
            long total = 0;
            for (int read = reader.Read(buffer, 0, buffer.Length); read > 0; read = reader.Read(buffer, 0, buffer.Length))
            {
                var chunk = new byte[read];
                for (int i = 0; i < read; i++) chunk[i] = (byte)buffer[i];
                chunks.Add(chunk);
                total += read;
            }
            var bases = GC.AllocateUninitializedArray<byte>(checked((int)total));
            int at = 0;
            foreach (var chunk in chunks)
            {
                chunk.CopyTo(bases, at);
                at += chunk.Length;
            }
            return bases;
        }

        // Past either end of the sequence a base reads as N, which is neither a start nor a stop.
        private readonly struct StrandReader(byte[] bases, bool reverse)
        {
            public static char Complement(char b) => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', _ => 'N' };

            public bool IsStart(int x) => At(x) == 'A' && At(x + 1) == 'T' && At(x + 2) == 'G';

            public bool IsStop(int x) => At(x) == 'T' && ((At(x + 1) == 'A' && At(x + 2) is 'A' or 'G') || (At(x + 1) == 'G' && At(x + 2) == 'A'));

            private char At(int x) => x < 0 || x >= bases.Length ? 'N' : reverse ? Complement((char)bases[bases.Length - 1 - x]) : (char)bases[x];
        }
    }
}
