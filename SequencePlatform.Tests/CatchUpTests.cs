using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    // check and catch-up read counts over the whole throwaway database, which other tests share, so these assert what a change adds.
    public class CatchUpTests
    {
        private static readonly GeneFinders noProdigal = GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath()));

        private static CatchUp Make(bool dryRun = false, int? newSpecies = null, bool retryNcbi = false, GeneFinders? finders = null, bool relatives = false) =>
            new(ThrowawayDatabase.DataSource, new CatchUpOptions(null, 1, newSpecies, retryNcbi, false, [], dryRun, relatives), finders ?? noProdigal);

        private static async Task<Dictionary<string, long>> OwedAsync() =>
            (await Make().CountAllAsync()).ToDictionary(c => c.Name, c => c.Owed);

        [Test]
        public void StepsRunInTheOrderEachReadsTheOneBefore()
        {
            Assert.That(Make(newSpecies: 10, retryNcbi: true).StepNames, Is.EqualTo(new[]
            {
                "ingest-bvbrc", "ingest-ncbi", "genes-bvbrc", "genes-ncbi", "genes-predicted", "residue-bvbrc", "residue-ncbi", "residue-mixed", "gene-names", "kmers", "taxonomy", "origins", "cluster-genes",
                "protein-null", "protein-null-residue", "protein-null-shifted", "score-null", "neighbours", "chromosomes",
            }));
            Assert.That(Make().StepNames, Does.Not.Contain("ingest-bvbrc").And.Not.Contain("ingest-ncbi"), "ingest steps are opt-in");
        }

        [Test]
        public async Task ANewRecordIsOwedItsLayersAndTheRebuildsThatReadIt()
        {
            var before = await OwedAsync();
            var dna = Generator.GetRandomDNA(20_000, seed: 4101);
            var id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "catch-up-new", dna.Length, "bacterium");
            var ladder = RecordStore.Ladder(new ZCurveWindowedProfile(dna));
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                foreach (var factor in ladder.Factors)
                    if (ladder.Level(factor).WindowCount > 0)
                        await ProfileLevels.InsertAsync(connection, transaction, id, RecordStore.Method, RecordStore.MethodVersion, factor, ladder.Level(factor));
                await transaction.CommitAsync();
            }
            await using (var command = ThrowawayDatabase.DataSource.CreateCommand("update sequence_record set ncbi_taxid = 987654321 where id = $1"))
            {
                command.Parameters.AddWithValue(id);
                await command.ExecuteNonQueryAsync();
            }

            var after = await OwedAsync();
            foreach (var step in new[] { "genes-bvbrc", "kmers", "taxonomy", "score-null", "neighbours" })
                Assert.That(after[step], Is.EqualTo(before[step] + 1), step);
            foreach (var step in new[] { "genes-ncbi", "chromosomes", "origins" })
                Assert.That(after[step], Is.EqualTo(before[step]), $"{step}: not a eukaryote, nor a circular chromosome of 500 kbp");
        }

        [Test]
        public async Task ClusterGenesIsOwedOnlyWhileRowsAreOutOfBucketOrder()
        {
            // A short gene's row (bucket 1 and up), then a long gene's (bucket 0) written after it.
            await ProteinSearchTests.StoreGenesAsync("catch-up-cluster", "short", [(ProteinSearchTests.RandomGene(120, seed: 4102), false, 1)]);
            await ProteinSearchTests.StoreGenesAsync("catch-up-cluster", "long", [(ProteinSearchTests.RandomGene(600, seed: 4103), false, 2)]);
            Assert.That((await OwedAsync())["cluster-genes"], Is.GreaterThan(0));

            await GeneProfiles.ClusterAsync(ThrowawayDatabase.DataSource);

            Assert.That((await OwedAsync())["cluster-genes"], Is.EqualTo(0));
        }

        [Test]
        public async Task ADryRunListsCommandsAndChangesNothing()
        {
            await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "catch-up-dry", 5_000, "bacterium");
            var before = await OwedAsync();

            Assert.That(await Make(dryRun: true).RunAsync(), Is.EqualTo(0));

            Assert.That(await OwedAsync(), Is.EqualTo(before));
        }

        [Test]
        public async Task WithoutProdigalThePredictionIsSkippedAndStaysOwed()
        {
            var id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "catch-up-no-prodigal", 5_000, "bacterium");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                foreach (var k in ProteinKmers.Ks) await ProteinKmers.WriteAsync(connection, transaction, id, k, ProteinKmers.NoCds, null, null);
                await transaction.CommitAsync();
            }
            Assert.That((await OwedAsync())["genes-predicted"], Is.GreaterThan(0));

            // Any program that answers with Prodigal's name counts as started; a dry run asks it for nothing else.
            var prodigal = GeneFinders.Default(new ProdigalRunner(OperatingSystem.IsWindows() ? ["cmd", "/c", "echo", "Prodigal"] : ["echo", "Prodigal"], Path.GetTempPath()));
            var with = await OutputAsync(() => Make(dryRun: true, finders: prodigal).RunAsync());
            var without = await OutputAsync(() => Make(dryRun: true).RunAsync());
            var check = await OutputAsync(() => Make().CheckAsync());

            Assert.That(with, Does.Contain("$ backfill-genes-predicted").And.Not.Contain("SKIPPED"));
            Assert.That(without, Does.Not.Contain("$ backfill-genes-predicted").And.Contain("SKIPPED"), "it would download every owed genome for nothing");
            Assert.That(check, Does.Match("genes-predicted +OWED").And.Contain("PRODIGAL DOESN'T START HERE"));
        }

        [Test]
        public async Task TheRelativesPassIsOptInAfterTheNcbiGenePassAndSkippedWhereMiniprotDoesNotStart()
        {
            var steps = Make(relatives: true).StepNames.ToList();
            Assert.That(steps, Does.Contain("genes-relatives"));
            Assert.That(steps.IndexOf("genes-relatives"), Is.GreaterThan(steps.IndexOf("genes-ncbi")).And.LessThan(steps.IndexOf("residue-bvbrc")),
                "after the pass that finds NCBI has annotated nothing, before the layers every gene pass feeds");
            Assert.That(Make().StepNames, Does.Not.Contain("genes-relatives"), "a plain catch-up never runs it: it takes hours");

            string[] echo(string word) => OperatingSystem.IsWindows() ? ["cmd", "/c", "echo", word] : ["echo", word];
            var started = GeneFinders.Default(new ProdigalRunner(echo("Prodigal"), Path.GetTempPath()), new MiniprotRunner(echo("0.18-r281")));
            var with = await OutputAsync(() => Make(dryRun: true, finders: started, relatives: true).RunAsync());
            var without = await OutputAsync(() => Make(dryRun: true, relatives: true).RunAsync());
            var check = await OutputAsync(() => Make().CheckAsync());

            Assert.That(with, Does.Contain("$ backfill-genes-relatives --hours 8").And.Not.Contain("SKIPPED"));
            Assert.That(without, Does.Not.Contain("$ backfill-genes-relatives").And.Match("genes-relatives +SKIPPED: miniprot"), "no miniprot, no command, and the summary says why");
            Assert.That(check, Does.Contain("genes from relatives:").And.Contain("unannotated eukaryotes owed"), "check tells what is owed without it being a step");
        }

        private static async Task<string> OutputAsync(Func<Task<int>> run)
        {
            var console = Console.Out;
            using var written = new StringWriter();
            Console.SetOut(written);
            try { await run(); }
            finally { Console.SetOut(console); }
            return written.ToString();
        }
    }
}
