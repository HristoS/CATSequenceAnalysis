using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>Which tool reads an unannotated record's genes by default, and Prodigal's part of it (2026-12-30). The registry itself is in GeneFindersTests.</summary>
    public class GeneFinderTests
    {
        private static readonly GeneFinders noProdigal = GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath()));

        private static string Genome(string file)
        {
            var directory = new DirectoryInfo(AppContext.BaseDirectory);
            while (directory is not null && !File.Exists(Path.Combine(directory.FullName, "SequenceAnalise.sln"))) directory = directory.Parent;
            var path = Path.Combine(directory!.FullName, "data", "genomes", file);
            return FastaReader.OpenSequenceReader(path, FastaReader.ReadHeaders(path).First().Id).ReadToEnd();
        }

        [TestCase("virus", "Picornaviridae", 7_500, GeneFinder.OrfRule)]
        [TestCase("virus", "Picornaviridae", 100_001, GeneFinder.Prodigal)]
        [TestCase("virus", "Straboviridae", 169_000, GeneFinder.Prodigal)]
        [TestCase("virus", null, 40_000, GeneFinder.Prodigal)]
        [TestCase("bacterium", null, 4_600_000, GeneFinder.Prodigal)]
        [TestCase("archaeon", null, 2_000_000, GeneFinder.Prodigal)]
        [TestCase("plasmid", null, 5_000, GeneFinder.Prodigal)]
        [TestCase("eukaryote", null, 12_000_000, null)]
        [TestCase("organelle", null, 16_000, null)]
        public void TheFinderFollowsKindAndFamily(string kind, string? family, long length, string? finder) =>
            Assert.That(noProdigal.Choose(kind, family, length)?.Name, Is.EqualTo(finder));

        [Test]
        public void ProdigalsGffIsReadPerSequenceWithItsOwnTable()
        {
            const string gff = "##gff-version  3\n# Sequence Data: seqnum=1;seqlen=900;seqhdr=\"0\"\n# Model Data: gc_cont=50.79;transl_table=11;uses_sd=1\n" +
                "0\tProdigal_v2.6.3\tCDS\t1\t300\t33.7\t+\t0\t;gc_cont=0.531;\n0\tProdigal_v2.6.3\tCDS\t401\t700\t11.0\t-\t0\tgarbled\n" +
                "# Sequence Data: seqnum=2;seqlen=90;seqhdr=\"1\"\n# Model Data: gc_cont=40.00;transl_table=11;uses_sd=1\n" +
                "# Sequence Data: seqnum=3;seqlen=900;seqhdr=\"2\"\n# Model Data: gc_cont=31.00;transl_table=4;uses_sd=0\n" +
                "2\tProdigal_v2.6.3\tCDS\t4\t303\t20.0\t+\t0\t;\n";

            var found = ProdigalRunner.Parse(gff, 3);

            Assert.That(found[0].Genes.Select(g => (g.Start, g.End, g.Reverse)), Is.EqualTo(new[] { (0, 300, false), (400, 700, true) }), "0-based, end exclusive");
            Assert.That(found[0].Genes.All(g => g.Family == ZCurveGeneProfile.NoFamily && g.Product is null));
            Assert.That(found[1].Genes, Is.Empty);
            Assert.That(found[2].Genes.Single().Start, Is.EqualTo(3));
            Assert.That(found.Select(f => f.GeneticCode),
                Is.EqualTo(new[] { ZCurveGeneProfile.standardCode, ZCurveGeneProfile.standardCode, ZCurveGeneProfile.mycoplasmaCode }));
        }

        [Test]
        public void AMissingProdigalIsAnErrorAndTheOrfRuleDoesWithoutIt()
        {
            var polio = Genome("viral/poliovirus1_NC_002058.3.fna.gz");

            Assert.That(noProdigal.Find(GeneFinder.Prodigal)!.IsAvailable, Is.False);
            Assert.ThrowsAsync<ProdigalException>(() => noProdigal.PredictAsync([new UnannotatedRecord(polio, "virus", GeneFinder.Prodigal)]));
            Assert.That(async () => (await noProdigal.PredictAsync([new UnannotatedRecord(polio, "virus", GeneFinder.OrfRule)]))[0].Layer, Is.Not.Null);
        }

        // One genome per mode, on the program the platform ships. NCBI annotates 73 coding sequences on lambda; G37 reads TGA as Trp, so with
        // the wrong table its genes break into pieces at every TGA.
        [Test]
        public async Task ProdigalReadsAPhageAndAMycoplasmaWithoutWritingTheirBases()
        {
            using var container = new ProdigalContainer();
            var phage = Genome("lambda_phage_GCF_000840245.1.fna.gz");
            var polio = Genome("viral/poliovirus1_NC_002058.3.fna.gz");
            var mycoplasma = Genome("mycoplasma_genitalium_g37_GCF_000027325.1.fna.gz");

            var finders = GeneFinders.Default(container.Runner);
            var viral = finders.PredictAsync(
                [new UnannotatedRecord(phage, "virus", GeneFinder.Prodigal), new UnannotatedRecord(polio, "virus", GeneFinder.OrfRule)]);
            var cellular = finders.PredictAsync([new UnannotatedRecord(mycoplasma, "bacterium", GeneFinder.Prodigal, "Mycoplasmoidales")]);
            var (viruses, bacterium) = (await viral, (await cellular)[0]);

            Assert.That(viruses.Select(v => v.Finder), Is.EqualTo(new[] { GeneFinder.Prodigal, GeneFinder.OrfRule }), "in the order given");
            Assert.That(viruses.Select(v => v.Version), Is.EqualTo(new[] { "2.6.3", "2026-12-30" }), "each layer says what read it: Prodigal's own version, and the rule's");
            Assert.That(viruses[0].Layer!.Genes.Genes, Has.Count.InRange(50, 75));
            Assert.That(viruses[1].Layer!.Genes.Genes.Max(g => g.Residues), Is.EqualTo(2_209), "poliovirus's one polyprotein");
            Assert.That(bacterium.Layer!.Genes.Genes, Has.Count.InRange(440, 560), "about 480 proteins are annotated on G37");
            Assert.That(bacterium.Layer.Proteins, Has.None.Contains("*"), "read with table 4, no gene has a stop inside");
            var files = container.FilesWritten();
            Assert.That(files, Has.Count.EqualTo(1), "the trained model, and no copy of the input");
            for (int i = 0; i + 24 <= mycoplasma.Length; i += 5_000)
                Assert.That(files[0].Text, Does.Not.Contain(mycoplasma.Substring(i, 24)));
        }
    }
}