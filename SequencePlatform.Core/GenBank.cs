using System.IO.Compression;
using System.Text;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One CDS feature as a GenBank file gives it: its location text, /product, /transl_table, and whether it is /pseudo.</summary>
    public sealed record GenBankCds(string Location, string? Product, int? TranslationTable, bool Pseudo);

    /// <param name="Id">VERSION's accession, else the LOCUS name.</param>
    /// <param name="Description">DEFINITION, on one line.</param>
    /// <param name="Sequence">ORIGIN's letters, uppercased; held only while the record is read.</param>
    public sealed record GenBankRecord(string Id, string Description, IReadOnlyList<GenBankCds> CodingSequences, string Sequence);

    /// <summary>What a record's CDS features gave.</summary>
    /// <param name="Layer">Null when no CDS was usable.</param>
    /// <param name="GeneticCode">The NCBI translation table used: the commonest supported one among the record's CDS, 11 when none is given.</param>
    /// <param name="LeftOut">CDS not profiled, by reason: pseudo, partial (a &lt; or &gt; end), join (more than one part, or across the origin),
    /// location (not a location on this sequence), table (another translation table), frame (not a whole number of codons, or outside).</param>
    public sealed record GenBankGenes(RecordGenes? Layer, int CodingSequences, int Kept, int GeneticCode, IReadOnlyDictionary<string, int> LeftOut);

    /// <summary>
    /// GenBank flat files (.gb, .gbk, .gbff; NCBI, Prokka, Bakta and PGAP write them), for uploads with a gene annotation (C4b, 2026-12-10).
    /// Only what the platform keeps is read: the record's id and definition, its CDS features' places, names and translation table, and
    /// its bases, which go to the profile and the gene layer and are then dropped. /translation is skipped: the proteins come from the
    /// bases, as for BV-BRC records. A CDS of more than one part is left out, as the BV-BRC pass leaves them out.
    /// </summary>
    public static class GenBank
    {
        /// <summary>The unpacked size a gzip body may reach: about 4× the largest known prokaryote as GenBank (2.5 bytes a base).</summary>
        public const long MaxUnpackedBytes = 128L * 1024 * 1024;
        public const string Pseudo = "pseudo";
        public const string Partial = "partial";
        public const string Join = "join";
        public const string Location = "location";
        public const string Table = "table";
        public const string Frame = "frame";

        private const int featureKeyColumn = 5;
        private const int qualifierColumn = 21;
        private const int defaultTable = 11;

        /// <summary>The file's text, unpacked first when it starts with gzip's magic bytes.</summary>
        public static TextReader Open(byte[] file)
        {
            Stream stream = new MemoryStream(file, writable: false);
            if (file.Length >= 2 && file[0] == 0x1f && file[1] == 0x8b)
                stream = new LimitedStream(new GZipStream(stream, CompressionMode.Decompress), MaxUnpackedBytes);
            return new StreamReader(stream, Encoding.ASCII);
        }

        public static IEnumerable<GenBankRecord> Read(TextReader reader)
        {
            string? line;
            string? locus = null, version = null;
            var definition = new StringBuilder();
            var codingSequences = new List<GenBankCds>();
            var sequence = new StringBuilder();
            string section = "";
            // The CDS being read, its location (it may run over several lines) and the qualifier being read.
            CdsBuilder? cds = null;
            bool inLocation = false;
            string? qualifier = null;
            var value = new StringBuilder();

            void EndQualifier()
            {
                if (cds is not null && qualifier is not null) cds.Set(qualifier, value.ToString().Trim().Trim('"'));
                qualifier = null;
                value.Clear();
            }

            void EndFeature()
            {
                EndQualifier();
                if (cds is not null) codingSequences.Add(cds.Build());
                cds = null;
            }

            while ((line = reader.ReadLine()) is not null)
            {
                if (line.Length > 0 && line[0] != ' ')
                {
                    if (section == "FEATURES") EndFeature();
                    var keyword = line.Split(' ', 2)[0];
                    if (keyword == "//")
                    {
                        if (locus is null) throw new FormatException("A '//' with no LOCUS line before it.");
                        yield return Finish(locus, version, definition, codingSequences, sequence);
                        (locus, version, section) = (null, null, "");
                        definition.Clear();
                        codingSequences = new List<GenBankCds>();
                        sequence.Clear();
                        continue;
                    }
                    section = keyword;
                    var rest = line.Length > 12 ? line[12..].Trim() : "";
                    switch (keyword)
                    {
                        case "LOCUS":
                            if (locus is not null) throw new FormatException($"Record {locus} has no '//' line before the next LOCUS.");
                            locus = rest.Split(' ', StringSplitOptions.RemoveEmptyEntries).FirstOrDefault()
                                ?? throw new FormatException("A LOCUS line without a name.");
                            break;
                        case "VERSION":
                            version = rest.Split(' ', StringSplitOptions.RemoveEmptyEntries).FirstOrDefault();
                            break;
                        case "DEFINITION":
                            definition.Append(rest);
                            break;
                    }
                    if (locus is null && keyword != "LOCUS" && line.Trim().Length > 0)
                        throw new FormatException("Not a GenBank file: it doesn't start with a LOCUS line.");
                    continue;
                }

                switch (section)
                {
                    case "DEFINITION":
                        definition.Append(' ').Append(line.Trim());
                        break;
                    case "ORIGIN":
                        foreach (char c in line)
                            if (char.IsAsciiLetter(c)) sequence.Append(char.ToUpperInvariant(c));
                        break;
                    case "FEATURES" when line.Length > qualifierColumn:
                        if (line[featureKeyColumn] != ' ')
                        {
                            EndFeature();
                            var key = line[featureKeyColumn..qualifierColumn].Trim();
                            cds = key == "CDS" ? new CdsBuilder(line[qualifierColumn..].Trim()) : null;
                            inLocation = cds is not null;
                        }
                        else if (cds is not null)
                        {
                            var text = line[qualifierColumn..];
                            if (text.StartsWith('/'))
                            {
                                EndQualifier();
                                inLocation = false;
                                int equals = text.IndexOf('=');
                                qualifier = equals < 0 ? text[1..].Trim() : text[1..equals];
                                if (equals >= 0) value.Append(text[(equals + 1)..]);
                            }
                            else if (inLocation) cds.Location += text.Trim();
                            else if (qualifier is not null && qualifier != "translation") value.Append(' ').Append(text.Trim());
                        }
                        break;
                }
            }
            if (locus is not null) throw new FormatException($"Record {locus} ends without its '//' line.");
        }

        private static GenBankRecord Finish(string locus, string? version, StringBuilder definition, List<GenBankCds> codingSequences, StringBuilder sequence)
        {
            var id = version ?? locus;
            if (sequence.Length == 0) throw new FormatException($"Record {id} has no bases (no ORIGIN section, or a CONTIG record).");
            return new GenBankRecord(id, definition.ToString().Trim().TrimEnd('.'), codingSequences, sequence.ToString());
        }

        /// <summary>The record's gene layer from its CDS features, and what was left out.</summary>
        public static GenBankGenes Genes(GenBankRecord record)
        {
            var leftOut = new[] { Pseudo, Partial, Join, Location, Table, Frame }.ToDictionary(r => r, _ => 0);
            var tables = record.CodingSequences.Where(c => !c.Pseudo).Select(c => c.TranslationTable ?? defaultTable).Where(t => CodeOf(t) is not null)
                .GroupBy(t => t).OrderByDescending(t => t.Count()).ThenBy(t => t.Key).Select(t => t.Key).ToList();
            int table = tables.Count > 0 ? tables[0] : defaultTable;
            var placed = new List<PlacedCds>();
            foreach (var cds in record.CodingSequences)
            {
                if (cds.Pseudo) { leftOut[Pseudo]++; continue; }
                var place = ParseLocation(cds.Location, out bool partial);
                if (place is not { } p) { leftOut[partial ? Partial : Location]++; continue; }
                if (p.Bases != p.End - p.Start) { leftOut[Join]++; continue; }
                if ((cds.TranslationTable ?? defaultTable) != table) { leftOut[Table]++; continue; }
                placed.Add(new PlacedCds(p.Start, p.End, p.Reverse, ZCurveGeneProfile.NoFamily, cds.Product));
            }
            var usable = RecordGeneLayer.Usable(placed, record.Sequence.Length);
            leftOut[Frame] += placed.Count - usable.Count;
            var layer = usable.Count == 0 ? null : RecordGeneLayer.FromRecord(record.Sequence, usable, CodeOf(table)!);
            return new GenBankGenes(layer, record.CodingSequences.Count, usable.Count, table, leftOut);
        }

        /// <summary>The 64-letter table for an NCBI translation table the platform translates with (1 and 11 read codons alike; 4: TGA is Trp).</summary>
        public static string? CodeOf(int table) => table switch
        {
            1 or 11 => ZCurveGeneProfile.standardCode,
            4 => ZCurveGeneProfile.mycoplasmaCode,
            _ => null,
        };

        /// <summary>
        /// A GenBank location of exons on one sequence and one strand: a..b, join(a..b,c..d), complement(...) around either, or
        /// complement(a..b) parts inside a join. Null for a partial end (&lt;, &gt;), parts on other sequences or strands, or anything else.
        /// </summary>
        /// <returns>[Start, End) spanning every exon (0-based), the strand and the exons' total length.</returns>
        public static (int Start, int End, bool Reverse, long Bases)? ParseLocation(string location, out bool partial)
        {
            partial = location.IndexOfAny(['<', '>']) >= 0;
            if (partial) return null;
            bool outer = location.StartsWith("complement(", StringComparison.Ordinal) && location.EndsWith(')');
            var body = outer ? location["complement(".Length..^1] : location;
            if (body.StartsWith("join(", StringComparison.Ordinal) && body.EndsWith(')')) body = body["join(".Length..^1];

            long min = long.MaxValue, max = -1, bases = 0;
            bool? strand = null;
            foreach (var raw in body.Split(','))
            {
                var part = raw.Trim();
                bool reverse = outer;
                if (part.StartsWith("complement(", StringComparison.Ordinal) && part.EndsWith(')'))
                {
                    if (outer) return null;
                    (part, reverse) = (part["complement(".Length..^1], true);
                }
                if (strand is not null && strand != reverse) return null;
                strand = reverse;
                int dots = part.IndexOf("..", StringComparison.Ordinal);
                if (dots < 0 || !long.TryParse(part[..dots], out var a) || !long.TryParse(part[(dots + 2)..], out var b) || a < 1 || b < a) return null;
                (min, max, bases) = (Math.Min(min, a), Math.Max(max, b), bases + b - a + 1);
            }
            return strand is null || max > int.MaxValue ? null : ((int)(min - 1), (int)max, strand.Value, bases);
        }

        private sealed class CdsBuilder(string location)
        {
            private string? product;
            private int? table;
            private bool pseudo;

            public string Location { get; set; } = location;

            public void Set(string qualifier, string value)
            {
                switch (qualifier)
                {
                    case "product": product = value; break;
                    case "transl_table": table = int.TryParse(value, out var t) ? t : -1; break;
                    case "pseudo" or "pseudogene": pseudo = true; break;
                }
            }

            public GenBankCds Build() => new(Location, product, table, pseudo);
        }

        // A read-only stream that fails past a byte limit: a small gzip body can unpack to far more than the request limit allowed.
        private sealed class LimitedStream(Stream inner, long limit) : Stream
        {
            private long read;

            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => read; set => throw new NotSupportedException(); }

            public override int Read(byte[] buffer, int offset, int count)
            {
                int n;
                // Core also throws InvalidDataException for a damaged stored row, so only the upload's gzip is turned into a bad request.
                try { n = inner.Read(buffer, offset, count); }
                catch (InvalidDataException e) { throw new FormatException("The gzip body is damaged.", e); }
                read += n;
                if (read > limit) throw new FormatException($"The file unpacks to more than {limit / (1024 * 1024)} MB.");
                return n;
            }

            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();

            protected override void Dispose(bool disposing)
            {
                if (disposing) inner.Dispose();
                base.Dispose(disposing);
            }
        }
    }
}
