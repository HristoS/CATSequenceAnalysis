using System.IO.Compression;
using System.Text;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>One CDS feature to write: a 1-based location as GenBank gives it, and its qualifiers.</summary>
    internal sealed record CdsFeature(string Location, string? Product = null, int? Table = null, bool Pseudo = false);

    /// <summary>GenBank flat files as NCBI lays them out: 12-column keywords, features at column 5, qualifiers at 21, ORIGIN in groups of 10.</summary>
    internal static class GenBankText
    {
        public static string Write(string id, string definition, string dna, IEnumerable<CdsFeature> features)
        {
            var text = new StringBuilder();
            text.Append($"LOCUS       {id,-16} {dna.Length,11} bp    DNA     circular BCT 10-DEC-2026\n");
            int wrap = definition.Length > 60 ? definition.LastIndexOf(' ', 60) : -1;
            text.Append(wrap > 0 ? $"DEFINITION  {definition[..wrap]}\n            {definition[(wrap + 1)..]}.\n" : $"DEFINITION  {definition}.\n");
            text.Append($"ACCESSION   {id}\nVERSION     {id}.1\nKEYWORDS    .\nSOURCE      Testus testii\n  ORGANISM  Testus testii\n            Bacteria.\n");
            text.Append($"FEATURES             Location/Qualifiers\n     source          1..{dna.Length}\n                     /organism=\"Testus testii\"\n");
            foreach (var f in features)
            {
                text.Append($"     gene            {f.Location}\n                     /locus_tag=\"T_{f.Location.GetHashCode():X8}\"\n");
                text.Append($"     CDS             {f.Location}\n");
                if (f.Pseudo) text.Append("                     /pseudo\n");
                if (f.Product is not null)
                {
                    // Long values wrap at a space, as NCBI wraps them.
                    var quoted = $"/product=\"{f.Product}\"";
                    int cut = quoted.Length > 58 ? quoted.LastIndexOf(' ', 58) : -1;
                    text.Append(cut > 0 ? $"                     {quoted[..cut]}\n                     {quoted[(cut + 1)..]}\n" : $"                     {quoted}\n");
                }
                if (f.Table is not null) text.Append($"                     /transl_table={f.Table}\n");
                text.Append("                     /translation=\"MKVLAAGIVGLLLAAGCSSNKPEQ\n                     ALLKAEDTSAQ\"\n");
            }
            text.Append("ORIGIN      \n");
            for (int i = 0; i < dna.Length; i += 60)
            {
                text.Append($"{i + 1,9}");
                for (int g = i; g < Math.Min(i + 60, dna.Length); g += 10) text.Append(' ').Append(dna.Substring(g, Math.Min(10, dna.Length - g)).ToLowerInvariant());
                text.Append('\n');
            }
            text.Append("//\n");
            return text.ToString();
        }

        public static byte[] Gzip(string text)
        {
            using var output = new MemoryStream();
            using (var gzip = new GZipStream(output, CompressionLevel.Fastest)) gzip.Write(Encoding.ASCII.GetBytes(text));
            return output.ToArray();
        }

        /// <summary>A genome with five CDS: three usable (one reverse, one with a long wrapped name), a pseudogene and a two-part join.</summary>
        public static (string Dna, CdsFeature[] Features) Sample(int seed)
        {
            var dna = Generator.GetRandomDNA(12_000, seed);
            CdsFeature[] features =
            [
                new("101..1600", "DNA polymerase III subunit alpha, an unusually long product name that wraps over two lines", 11),
                new("complement(2001..2600)", "ABC transporter permease"),
                new("3001..3300", "hypothetical protein", 11),
                new("4001..4600", "transposase, frameshifted", Pseudo: true),
                new("join(5001..5300,5302..5601)", "peptide chain release factor 2"),
            ];
            return (dna, features);
        }
    }

    public class GenBankTests
    {
        [Test]
        public void AFileGivesItsRecordsDefinitionsFeaturesAndBases()
        {
            var (dna, features) = GenBankText.Sample(5101);
            var second = Generator.GetRandomDNA(3_000, 5102);
            var text = GenBankText.Write("TEST0001", "Testus testii strain 1 chromosome, complete genome, with a definition long enough to wrap", dna, features)
                + GenBankText.Write("TEST0002", "Testus testii plasmid pT1", second, [new CdsFeature("<1..300", "partial protein")]);

            List<GenBankRecord> records;
            using (var reader = GenBank.Open(Encoding.ASCII.GetBytes(text))) records = GenBank.Read(reader).ToList();

            Assert.That(records.Select(r => r.Id), Is.EqualTo(new[] { "TEST0001.1", "TEST0002.1" }));
            Assert.That(records[0].Description, Is.EqualTo("Testus testii strain 1 chromosome, complete genome, with a definition long enough to wrap"));
            Assert.That(records[0].Sequence, Is.EqualTo(dna), "ORIGIN's letters, uppercased");
            Assert.That(records[1].Sequence, Is.EqualTo(second));
            var cds = records[0].CodingSequences;
            Assert.That(cds.Select(c => c.Location), Is.EqualTo(features.Select(f => f.Location)));
            Assert.That(cds[0].Product, Is.EqualTo(features[0].Product), "a wrapped name is joined at its space");
            Assert.That(cds.Select(c => c.TranslationTable), Is.EqualTo(new int?[] { 11, null, 11, null, null }));
            Assert.That(cds.Select(c => c.Pseudo), Is.EqualTo(new[] { false, false, false, true, false }));

            using (var reader = GenBank.Open(GenBankText.Gzip(text)))
                Assert.That(GenBank.Read(reader).Select(r => r.Sequence), Is.EqualTo(records.Select(r => r.Sequence)), "gzip is unpacked by its magic bytes");
        }

        [Test]
        public void ItsGenesAreTheGeneLayerOfTheUsableCdsAndTheRestAreCounted()
        {
            var (dna, features) = GenBankText.Sample(5103);
            GenBankRecord record;
            using (var reader = GenBank.Open(Encoding.ASCII.GetBytes(GenBankText.Write("TEST0003", "Testus", dna, features)))) record = GenBank.Read(reader).Single();

            var genes = GenBank.Genes(record);

            Assert.That((genes.CodingSequences, genes.Kept, genes.GeneticCode), Is.EqualTo((5, 3, 11)));
            Assert.That(genes.LeftOut.Where(r => r.Value > 0), Is.EquivalentTo(new Dictionary<string, int> { [GenBank.Pseudo] = 1, [GenBank.Join] = 1 }));
            // The same rows the BV-BRC pass writes for the same places, from the lowercase bases a provider's FASTA may carry.
            var places = new List<PlacedCds> { new(100, 1600, false, ZCurveGeneProfile.NoFamily, features[0].Product), new(2000, 2600, true, ZCurveGeneProfile.NoFamily, features[1].Product),
                new(3000, 3300, false, ZCurveGeneProfile.NoFamily, features[2].Product) };
            var expected = RecordGeneLayer.FromRecord(dna.ToLowerInvariant(), places, ZCurveGeneProfile.standardCode);
            Assert.That(genes.Layer!.Genes.ToBinary(), Is.EqualTo(expected.Genes.ToBinary()));
            Assert.That(genes.Layer.Names, Is.EqualTo(expected.Names));
            Assert.That(genes.Layer.Names, Does.Contain("ABC transporter permease"));
            Assert.That(genes.Layer.ProteinCounts[4], Is.EqualTo(expected.ProteinCounts[4]));
        }

        [Test]
        public void ACdsOnAnotherTranslationTableThanMostIsLeftOut()
        {
            var dna = Generator.GetRandomDNA(3_000, 5104);
            var record = new GenBankRecord("T", "", [new("1..300", "a", 4, false), new("401..700", "b", 4, false), new("801..1100", "c", 11, false),
                new("1201..1500", "d", 25, false)], dna);
            var genes = GenBank.Genes(record);
            Assert.That((genes.GeneticCode, genes.Kept, genes.LeftOut[GenBank.Table]), Is.EqualTo((4, 2, 2)));
        }

        [TestCase("ID   not genbank\n", "LOCUS")]
        [TestCase("LOCUS       A 10 bp DNA\nORIGIN\n        1 acgtacgtac\n", "'//'")]
        [TestCase("LOCUS       A 10 bp DNA\nFEATURES             Location/Qualifiers\n//\n", "no bases")]
        public void AFileThatIsntGenBankIsRefusedSayingWhy(string text, string reason)
        {
            using var reader = GenBank.Open(Encoding.ASCII.GetBytes(text));
            var error = Assert.Throws<FormatException>(() => GenBank.Read(reader).ToList());
            Assert.That(error!.Message, Does.Contain(reason));
        }
    }
}
