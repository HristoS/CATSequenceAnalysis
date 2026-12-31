using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// The gene finder layer (2026-12-31): a tool that reads an unannotated record's genes is a class and a rule. The rules choose, a finder is
    /// held to its scope, the name and version it gives are stored with every layer, and a finder added here is chosen and run with no other change.
    /// </summary>
    public class GeneFindersTests
    {
        private static readonly GeneFinders platform = GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath()));

        private static readonly string gene = "ATG" + string.Concat(Enumerable.Repeat("GCTGAAAAACTGTTTCCG", 120)) + "TAA";

        [Test]
        public void RulesAreTriedInOrderAndAFamilyRuleNeedsTheRecordsFamily()
        {
            var a = new TestGeneFinder("finder-a", ["virus"]);
            var b = new TestGeneFinder("finder-b", ["virus"]);
            var finders = new GeneFinders([a, b], [new FinderRule("finder-a", ["Picornaviridae"]), new FinderRule("finder-b")]);

            Assert.That(finders.Choose("virus", "Picornaviridae", 1_000)?.Name, Is.EqualTo("finder-a"));
            Assert.That(finders.Choose("virus", "Straboviridae", 1_000)?.Name, Is.EqualTo("finder-b"));
            Assert.That(finders.Choose("virus", null, 1_000)?.Name, Is.EqualTo("finder-b"), "a rule that names families needs the record's");
            Assert.That(finders.Choose("bacterium", null, 1_000), Is.Null, "no rule fits a kind no finder reads");
            Assert.That(finders.DefaultFor("virus")?.Name, Is.EqualTo("finder-b"), "the last rule that reads the kind, whatever the family");
            Assert.That(finders.DefaultFor("plasmid"), Is.Null);
        }

        [Test]
        public void AFinderIsHeldToItsScopeAndTheRefusalSaysWhy()
        {
            var orfRule = platform.Find(GeneFinder.OrfRule)!;
            var prodigal = platform.Find(GeneFinder.Prodigal)!;

            Assert.That(GeneFinders.Refusal(orfRule, "virus", OrfRuleGeneFinder.MaxBases), Is.Null);
            Assert.That(GeneFinders.Refusal(orfRule, "virus", OrfRuleGeneFinder.MaxBases + 1), Does.Contain("orf-rule").And.Contain("stops at"));
            Assert.That(GeneFinders.Refusal(orfRule, "bacterium"), Does.Contain("orf-rule reads virus records").And.Contain("Shine-Dalgarno"),
                "what the limit rests on goes with it");
            Assert.That(GeneFinders.Refusal(prodigal, "virus", 500_000_000), Is.Null, "no limit on length");
            Assert.That(GeneFinders.Refusal(prodigal, "eukaryote"), Does.Contain("prodigal reads"));
        }

        [Test]
        public void AFinderThatReadsNoBasesIsListedButNeverChosenNamedByARuleOrAskedForBases()
        {
            var relatives = platform.Find(GeneFinder.MiniprotRelatives)!;

            Assert.That(relatives, Is.Not.Null.And.Not.InstanceOf<IRecordGeneFinder>(), "it works from other genomes' genes");
            Assert.That(relatives.Scope.Kinds, Is.EqualTo(new[] { "eukaryote" }));
            Assert.That(platform.Kinds, Does.Not.Contain("eukaryote"), "no rule gives eukaryotes a finder, so what an upload may ask for is unchanged");
            Assert.That(platform.Choose("eukaryote", null, 5_000_000), Is.Null);
            Assert.That(platform.DefaultFor("eukaryote"), Is.Null);
            Assert.That(GeneFinders.Refusal(relatives, "eukaryote"), Does.Contain("other genomes' genes"));
            Assert.That(relatives.Description, Does.Contain("\n\n").And.Contain("within a genus"));
            Assert.That(relatives.Version, Is.Null, "no miniprot on this host, so no version");
            Assert.Throws<ArgumentException>(() => new GeneFinders(platform.All, [new FinderRule(GeneFinder.MiniprotRelatives)]), "a rule can only name a finder that reads bases");
            Assert.ThrowsAsync<ArgumentException>(() => platform.PredictAsync([new UnannotatedRecord("ACGT", "eukaryote", GeneFinder.MiniprotRelatives)]));
        }

        [Test]
        public void TheRelativesFindersVersionIsMiniprotsAndTheDateOfOurRules()
        {
            var runner = new MiniprotRunner(OperatingSystem.IsWindows() ? ["cmd", "/c", "echo", "0.18-r281"] : ["echo", "0.18-r281"]);

            var finder = new RelativesGeneFinder(runner);

            Assert.That(runner.IsAvailable, Is.True);
            Assert.That(runner.Version, Is.EqualTo("0.18-r281"));
            Assert.That(finder.Version, Is.EqualTo($"0.18-r281+{RelativesGeneFinder.RulesVersion}"));
            Assert.That(finder.Version, Does.Match("^[A-Za-z0-9][A-Za-z0-9._+-]{0,39}$"), "what gene_name.finder_version accepts");
            Assert.That(finder.Name, Does.Match("^[a-z0-9][a-z0-9._-]{0,39}$"), "and gene_name.finder");
            Assert.That(new MiniprotRunner(["miniprot-not-installed"]).IsAvailable, Is.False);
            Assert.ThrowsAsync<MiniprotException>(() => new MiniprotRunner(["miniprot-not-installed"]).PlaceAsync("genome.fa", "proteins.faa", 1_000, 1));
        }

        [Test]
        public void TheRegistryRefusesNamesThatCouldNotBeStoredDuplicatesAndRulesWithoutAFinder()
        {
            Assert.Throws<ArgumentException>(() => new GeneFinders([new TestGeneFinder("Bad Name", ["virus"])], []));
            Assert.Throws<ArgumentException>(() => new GeneFinders([new TestGeneFinder(new string('a', 41), ["virus"])], []));
            Assert.Throws<ArgumentException>(() => new GeneFinders([new TestGeneFinder("twice", ["virus"]), new TestGeneFinder("twice", ["virus"])], []));
            Assert.Throws<ArgumentException>(() => new GeneFinders([new TestGeneFinder("one", ["virus"])], [new FinderRule("two")]));
            Assert.DoesNotThrow(() => new GeneFinders([new TestGeneFinder("a.b_c-9", ["virus"])], [new FinderRule("a.b_c-9")]));
        }

        [Test]
        public async Task ANewToolIsAClassAndARuleAndEverythingElseFollows()
        {
            var tool = new TestGeneFinder("test-tool", ["eukaryote"]);
            var down = new TestGeneFinder("down-tool", ["archaeon"], available: false);
            var finders = new GeneFinders([.. platform.All, tool, down],
                [new FinderRule(tool.Name), new FinderRule(down.Name), new FinderRule(GeneFinder.OrfRule, GenePrediction.Families), new FinderRule(GeneFinder.Prodigal)]);
            var dna = Generator.GetRandomDNA(500, 41) + gene + Generator.GetRandomDNA(500, 42);

            Assert.That(finders.Kinds, Is.SupersetOf(new[] { "virus", "bacterium", "archaeon", "plasmid", "eukaryote" }));
            Assert.That(finders.Choose("eukaryote", null, 5_000_000)?.Name, Is.EqualTo("test-tool"), "a kind that had no finder has one");
            Assert.That(finders.Choose("virus", "Picornaviridae", 7_500)?.Name, Is.EqualTo(GeneFinder.OrfRule), "and the others are chosen as before");
            Assert.That(finders.Choose("archaeon", null, 2_000_000)?.Name, Is.EqualTo("down-tool"), "the first rule that fits wins, available or not");
            Assert.That(finders.UnavailableFor(["eukaryote"]).Select(f => f.Name), Is.Empty, "it is the kinds a step reads that decide what must start");
            Assert.That(finders.UnavailableFor(["archaeon"]).Select(f => f.Name), Is.EqualTo(new[] { "down-tool", GeneFinder.Prodigal }),
                "in rule order; Prodigal isn't installed on this host either");

            var layers = await finders.PredictAsync([new UnannotatedRecord(dna, "eukaryote", "test-tool"), new UnannotatedRecord(dna, "virus", GeneFinder.OrfRule),
                new UnannotatedRecord(dna, "eukaryote", "test-tool")]);

            Assert.That(layers.Select(l => (l.Finder, l.Version)), Is.EqualTo(new[] { ("test-tool", "9.9"), (GeneFinder.OrfRule, "2026-12-30"), ("test-tool", "9.9") }),
                "one layer a record, in the order given, each with what read it");
            Assert.That(layers.All(l => l.Layer is not null));
            Assert.ThrowsAsync<ArgumentException>(() => finders.PredictAsync([new UnannotatedRecord(dna, "virus", "no-such-tool")]));
        }

        [Test]
        public async Task AnyWellFormedFinderNameIsStoredWithItsVersionAndOtherNamesAreRefused()
        {
            var dna = Generator.GetRandomDNA(500, 41) + gene + Generator.GetRandomDNA(500, 42);
            long id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "FINDER01", dna.Length);
            var layer = RecordGeneLayer.FromRecord(dna, [new PlacedCds(500, 500 + gene.Length, false, ZCurveGeneProfile.NoFamily, null)], ZCurveGeneProfile.standardCode);

            await WriteAsync(id, layer, "my-tool.2", "1.2.3-rc1");
            Assert.That(await GeneNames.FinderAsync(ThrowawayDatabase.DataSource, id), Is.EqualTo(("my-tool.2", "1.2.3-rc1")), "a tool nobody listed anywhere");

            await WriteAsync(id, layer, GeneFinder.Prodigal, null);
            Assert.That(await GeneNames.FinderAsync(ThrowawayDatabase.DataSource, id), Is.EqualTo((GeneFinder.Prodigal, (string?)null)),
                "a rewrite replaces the version too; a layer written before versions were kept has none");

            foreach (var (name, version) in new[] { ("Bad Name", (string?)null), ("-leading", null), (new string('a', 41), null), ("fine", "has a space"), ("fine", new string('1', 41)) })
                Assert.ThrowsAsync<PostgresException>(() => WriteAsync(id, layer, name, version), $"{name} {version}");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
                Assert.ThrowsAsync<PostgresException>(() => GeneNames.WriteAsync(connection, transaction, id, GeneNames.BvBrc, [null], finderVersion: "1"),
                    "a version with no finder to belong to");
            Assert.That(await GeneNames.FinderAsync(ThrowawayDatabase.DataSource, id), Is.EqualTo((GeneFinder.Prodigal, (string?)null)), "none of the refusals changed it");
        }

        private static async Task WriteAsync(long id, RecordGenes layer, string finder, string? version)
        {
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await RecordGeneLayer.WritePredictedAsync(connection, transaction, id, layer, finder, version);
            await transaction.CommitAsync();
        }
    }

    /// <summary>A finder a test adds: the ORF rule under another name, for the kinds it is given.</summary>
    internal sealed class TestGeneFinder(string name, string[] kinds, bool available = true, string? failure = null) : IRecordGeneFinder
    {
        public string Name => name;

        public string Label => $"the {name} test finder";

        public string? Version => "9.9";

        public FinderScope Scope { get; } = new(kinds);

        public bool IsAvailable => available;

        public string? HowToStart => available ? null : "it never does";

        public string? Choice => $"Predict them: {name}";

        public string Description => "A finder a test added.";

        public Task<PredictedLayer[]> PredictAsync(IReadOnlyList<UnannotatedRecord> records, CancellationToken cancellationToken = default) =>
            failure is null ? Task.FromResult(records.Select(r => new PredictedLayer(Name, GenePrediction.Layer(r.Sequence), Version: Version)).ToArray())
                : throw new ProdigalException(failure);
    }
}
