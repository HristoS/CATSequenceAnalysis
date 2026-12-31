using System.IO.Compression;
using System.Net.Http.Json;
using System.Text;
using System.Text.Json;
using Microsoft.AspNetCore.Mvc.Testing;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// Genes for an unannotated NCBI eukaryote from its relatives (migration 0036, the relatives card, 2026-12-31): the pass over a small
    /// genome whose genes are planted, with NCBI and miniprot stood in for, in the throwaway database. What the genome gets, what it is
    /// refused and why, and that nothing but the layer and the outcome is stored.
    /// </summary>
    public class RelativesBackfillTests
    {
        private const string report =
            "# Assembly name:  Test1\n" +
            "# Sequence-Name\tSequence-Role\tAssigned-Molecule\tAssigned-Molecule-Location/Type\tGenBank-Accn\tRelationship\tRefSeq-Accn\tAssembly-Unit\tSequence-Length\tUCSC-style-name\n" +
            "I\tassembled-molecule\tI\tChromosome\tCM000001.1\t=\tNC_000001.1\tPrimary Assembly\t500000\tna\n" +
            "II\tassembled-molecule\tII\tChromosome\tCM000002.1\t=\tNC_000002.1\tPrimary Assembly\t500000\tna\n" +
            "MT\tassembled-molecule\tMT\tMitochondrion\tna\t<>\tNC_000003.1\tnon-nuclear\t80000\tna\n";

        private const string version = "0.18-r281+2026-12-31";

        private static int counter;
        private static string workRoot = null!;
        private WebApplicationFactory<SequencePlatform.Api.SequencePageResponse> factory = null!;

        [OneTimeSetUp]
        public void Start()
        {
            factory = ApiHost.Create();
            workRoot = Path.Combine(Path.GetTempPath(), $"relatives-test-{Guid.NewGuid():N}");
            Directory.CreateDirectory(workRoot);
        }

        [OneTimeTearDown]
        public void Stop()
        {
            factory.Dispose();
            Directory.Delete(workRoot, recursive: true);
        }

        [Test]
        public void TheSweepLeavesAFolderMiniprotMayStillBeUsing()
        {
            var root = Path.Combine(workRoot, "sweep");
            string Folder(string name, double hoursOld)
            {
                var folder = Directory.CreateDirectory(Path.Combine(root, "relatives-" + name)).FullName;
                Directory.SetLastWriteTimeUtc(folder, DateTime.UtcNow - TimeSpan.FromHours(hoursOld));
                return folder;
            }
            var running = Folder("running", 3);
            var leftover = Folder("leftover", 14);

            RelativesBackfill.SweepStale(root);

            Assert.That((Directory.Exists(running), Directory.Exists(leftover)), Is.EqualTo((true, false)));
        }

        // A genome of two nuclear sequences and a mitochondrion: a forward gene and a spliced one on the first, a reverse one on the second.
        private static readonly string gene1 = ProteinSearchTests.RandomGene(200, seed: 101);
        private static readonly string gene2 = ProteinSearchTests.RandomGene(240, seed: 102);
        private static readonly string gene3 = ProteinSearchTests.RandomGene(180, seed: 103);
        private const int intronAt = 300;
        private const int intronLength = 60;

        private static string ReverseComplement(string dna) =>
            new(dna.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

        // Gene 1 lies at [500, 1103) of the first sequence, gene 2 at [1503, 1803) and [1863, 2286), gene 3 at [500, 1043) of the second (reversed).
        private static readonly string chromosome1 = Generator.GetRandomDNA(500, 1) + gene1 + Generator.GetRandomDNA(400, 2) + gene2[..intronAt] +
            Generator.GetRandomDNA(intronLength, 3) + gene2[intronAt..] + Generator.GetRandomDNA(500, 4);
        private static readonly string chromosome2 = Generator.GetRandomDNA(500, 5) + ReverseComplement(gene3) + Generator.GetRandomDNA(500, 6);
        private static readonly string mitochondrion = Generator.GetRandomDNA(2_000, 7);

        private static byte[] GenomeFile()
        {
            string Wrap(string dna) => string.Join('\n', Enumerable.Range(0, (dna.Length + 69) / 70).Select(i => dna.Substring(i * 70, Math.Min(70, dna.Length - i * 70))));
            var fasta = $">NC_000001.1 Testus exampli chromosome I\n{Wrap(chromosome1)}\n>NC_000002.1 Testus exampli chromosome II\n{Wrap(chromosome2)}\n" +
                $">NC_000003.1 Testus exampli mitochondrion, complete genome\n{Wrap(mitochondrion)}\n";
            using var output = new MemoryStream();
            using (var gzip = new GZipStream(output, CompressionMode.Compress))
                gzip.Write(Encoding.ASCII.GetBytes(fasta));
            return output.ToArray();
        }

        // What miniprot would give for the three genes, each placement missing its first residues and its last ones.
        private static List<ProteinPlacement> Placements() =>
        [
            new("NC_000001.1", false, [(500 + 9, 500 + 3 * 190)], 300, 4, 190, 200),
            new("NC_000001.1", false, [(1503 + 9, 1503 + intronAt), (1503 + intronAt + intronLength, 1503 + intronAt + intronLength + 3 * 230 - intronAt)], 280, 4, 230, 240),
            new("NC_000002.1", true, [(500 + 543 - 3 * 170, 500 + 543 - 9)], 260, 4, 170, 180),
        ];

        private static readonly (int Chromosome, int Start, int End, bool Reverse)[] expected =
            [(0, 500, 1103, false), (0, 1503, 2286, false), (1, 500, 1043, true)];

        private sealed class FakeNcbi(byte[] genome, int proteinsPerRelative = 4, params RelativeGenome[] candidates) : IRelativeGenomes
        {
            public int GenomeOpened { get; private set; }
            public List<string> ProteinsAskedOf { get; } = [];
            public Exception? FailOpening { get; init; }
            public int? Code { get; init; } = 1;
            public string? Genus { get; init; } = "Testus";
            public HashSet<string> Unreadable { get; } = [];

            public Task<int?> GeneticCodeAsync(int taxid) => Task.FromResult(Code);

            public Task<(string? Genus, List<RelativeGenome> Candidates)> CandidatesAsync(int taxid) => Task.FromResult((Genus, candidates.ToList()));

            public Task<List<string>> ProteinsAsync(RelativeGenome relative, string geneticCode)
            {
                ProteinsAskedOf.Add(relative.Accession);
                return Unreadable.Contains(relative.Accession)
                    ? throw new InvalidOperationException($"NCBI returned 404 for {relative.FastaUrl}")
                    : Task.FromResult(Enumerable.Range(0, proteinsPerRelative).Select(i => $"M{relative.Accession}{i}").ToList());
            }

            public Task<string> AssemblyReportAsync(string fastaUrl) => Task.FromResult(report);

            public Task<HttpResponseMessage> OpenGenomeAsync(string fastaUrl)
            {
                GenomeOpened++;
                return FailOpening is { } failure ? throw failure : Task.FromResult(new HttpResponseMessage { Content = new ByteArrayContent(genome) });
            }
        }

        private sealed class FakePlacer(IReadOnlyList<ProteinPlacement> placements, Exception? failure = null) : IProteinPlacer
        {
            public int Calls { get; private set; }
            public string? GenomeHeaders { get; private set; }
            public string? Proteins { get; private set; }
            public bool GenomeExisted { get; private set; }

            public async Task<PlacementSet> PlaceAsync(string genomeFasta, string proteinsFasta, long genomeBases, int threads, CancellationToken cancellationToken = default)
            {
                Calls++;
                GenomeExisted = File.Exists(genomeFasta);
                if (failure is not null) throw failure;
                using (var reader = new StreamReader(new GZipStream(File.OpenRead(genomeFasta), CompressionMode.Decompress)))
                    GenomeHeaders = string.Join(' ', (await reader.ReadToEndAsync(cancellationToken)).Split('\n').Where(l => l.StartsWith('>')));
                Proteins = await File.ReadAllTextAsync(proteinsFasta, cancellationToken);
                return new PlacementSet([.. placements], new PlacementTally(placements.Count + 2, 1, 1), "Real time: 1.0 sec; CPU: 1.0 sec; Peak RSS: 0.1 GB");
            }
        }

        private static RelativeGenome Relative(string accession, string species = "Testus relativus", int level = 2, long n50 = 1_000_000) =>
            new(accession, species, species, level, n50, $"https://example.test/{accession}_genomic.fna.gz");

        private static string NewAccession() => $"GCF_99900{Interlocked.Increment(ref counter):D4}.1";

        /// <summary>A stored NCBI eukaryote no provider annotated: its record, the counts the genome file gives, and the gene pass's no_cds.</summary>
        private static async Task<PendingRelatives> StoreRecordAsync(byte[] genome, string accession, int? taxid = 4242, string? species = "Testus exampli", long? lengthBp = null)
        {
            var (counts, _) = NcbiIngestor.Read(new MemoryStream(genome), levels: false);
            long id = await ThrowawayDatabase.InsertRecordAsync(NcbiIngestor.Provider, accession, lengthBp ?? counts.LengthBp, "eukaryote");
            await using (var update = ThrowawayDatabase.DataSource.CreateCommand(
                "update sequence_record set dinucleotide_counts = $2, ncbi_taxid = $3, tax_species = $4 where id = $1"))
            {
                update.Parameters.AddWithValue(id);
                update.Parameters.AddWithValue(counts.Counts);
                update.Parameters.Add(new NpgsqlParameter { Value = (object?)taxid ?? DBNull.Value, NpgsqlDbType = NpgsqlTypes.NpgsqlDbType.Integer });
                update.Parameters.Add(new NpgsqlParameter { Value = (object?)species ?? DBNull.Value, NpgsqlDbType = NpgsqlTypes.NpgsqlDbType.Text });
                await update.ExecuteNonQueryAsync();
            }
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await ProteinKmers.WriteAsync(connection, transaction, id, 4, ProteinKmers.NoCds, null, null);
                await transaction.CommitAsync();
            }
            return new PendingRelatives(id, accession, $"https://example.test/{accession}_genomic.fna.gz", taxid, species, lengthBp ?? counts.LengthBp, counts.Counts);
        }

        private RelativesBackfill Backfill(IRelativeGenomes source, IProteinPlacer placer, long maxBases = 450_000_000) =>
            new(ThrowawayDatabase.DataSource, source, placer, version, new RelativesOptions(maxBases, WorkDirectory: workRoot));

        private static async Task<string?> KmerStatusAsync(long id)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand("select status from protein_kmer where sequence_id = $1 and k = 4");
            command.Parameters.AddWithValue(id);
            return await command.ExecuteScalarAsync() as string;
        }

        private static async Task<long> CountAsync(string table, long id)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand($"select count(*) from {table} where sequence_id = $1");
            command.Parameters.AddWithValue(id);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        [Test]
        public async Task ARelativesProteinsGiveTheGenomeItsGenesAndNoBaseOrProteinIsStored()
        {
            var genome = GenomeFile();
            var accession = NewAccession();
            var record = await StoreRecordAsync(genome, accession);
            var source = new FakeNcbi(genome, 4, Relative("GCF_1.1", "Testus alpha"), Relative("GCF_2.1", "Testus beta"));
            var placer = new FakePlacer(Placements());
            var backfill = Backfill(source, placer);
            Assert.That((await backfill.PendingAsync(10, accession)).Select(p => p.SequenceId), Is.EqualTo(new[] { record.SequenceId }), "owed before");

            var result = await backfill.RunAsync(record, write: true);

            Assert.That(result.Status, Is.EqualTo(GeneRelativesPass.Done), result.Detail);
            Assert.That(result.Written, Is.True);
            Assert.That(result.Outcome.Genes, Is.EqualTo(3));
            Assert.That(placer.GenomeHeaders, Is.EqualTo(">NC_000001.1 >NC_000002.1"), "miniprot is given the nuclear sequences, not the mitochondrion");
            Assert.That(placer.Proteins, Does.Contain(">7").And.Not.Contain(">8"), "both relatives' four proteins, numbered");
            Assert.That(Directory.GetFileSystemEntries(workRoot), Is.Empty, "the genome and the proteins are deleted");

            var stored = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId))!;
            Assert.That(stored.Genes.Select(g => (g.Chromosome, g.Start, g.End, g.Reverse)), Is.EquivalentTo(expected),
                "the planted genes, each with the start and the stop the relative's protein didn't reach");
            Assert.That(stored.Genes.Select(g => g.Residues), Is.EquivalentTo(new[] { 200, 240, 180 }));
            Assert.That(await CountAsync("gene_profile_residue", record.SequenceId), Is.GreaterThan(0), "both layers, as every gene pass writes them");
            Assert.That(await GeneNames.SourceAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.EqualTo(GenePrediction.Source));
            Assert.That(await GeneNames.FinderAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.EqualTo((GeneFinder.MiniprotRelatives, version)));
            Assert.That((await GeneProfiles.SequenceNamesAsync(ThrowawayDatabase.DataSource, [record.SequenceId]))[record.SequenceId], Is.EqualTo(new[] { "NC_000001.1", "NC_000002.1" }));
            Assert.That(await KmerStatusAsync(record.SequenceId), Is.EqualTo(ProteinKmers.NoCds), "the gene pass's finding stays, so --recheck still looks for an annotation");

            var outcome = (await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId))!;
            Assert.That((outcome.Status, outcome.Relatives, outcome.Proteins, outcome.Placed, outcome.Genes, outcome.FinderVersion),
                Is.EqualTo((GeneRelativesPass.Done, new[] { "GCF_1.1", "GCF_2.1" }, 8, 3, 3, version)));
            Assert.That(outcome.PlacedPerProtein, Is.EqualTo(0.75).Within(1e-6), "3 kept placements for the mean of 4 proteins");
            Assert.That(await GeneRelativesPass.RelativesOfLayerAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.EqualTo(new[] { "GCF_1.1", "GCF_2.1" }));

            Assert.That(await backfill.PendingAsync(10, accession), Is.Empty, "and not owed again");
            await using var scan = ThrowawayDatabase.DataSource.CreateCommand(
                "select annotations::text from sequence_record where id = $1");
            scan.Parameters.AddWithValue(record.SequenceId);
            var annotations = (string)(await scan.ExecuteScalarAsync())!;
            Assert.That(annotations, Does.Not.Contain(gene1[30..60]).And.Not.Contain(chromosome1[..40]), "no base is stored in the record's annotations");
        }

        [Test]
        public async Task TheListOfGenesNamesTheGenomesTheyWerePlacedFromWhileTheLayerIsTheOneThePassWrote()
        {
            var genome = GenomeFile();
            var accession = NewAccession();
            var record = await StoreRecordAsync(genome, accession);
            await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), new FakePlacer(Placements())).RunAsync(record, write: true);
            var (_, client) = await factory.NewClientAsync("relatives-reader");

            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{record.SequenceId}/genes"))!;

            Assert.That((list.GetProperty("nameSource").GetString(), list.GetProperty("finder").GetString(), list.GetProperty("finderVersion").GetString()),
                Is.EqualTo(("predicted", GeneFinder.MiniprotRelatives, version)));
            Assert.That(list.GetProperty("relatives").EnumerateArray().Select(r => r.GetString()), Is.EqualTo(new[] { "GCF_1.1" }));
            Assert.That(list.GetProperty("geneCount").GetInt32(), Is.EqualTo(3));
            Assert.That(list.GetProperty("sequences").EnumerateArray().Select(s => s.GetString()), Is.EqualTo(new[] { "NC_000001.1", "NC_000002.1" }));

            // An annotation that replaces the layer later (backfill-genes-ncbi --recheck) ends the layer's being a relatives one, whatever the outcome row says.
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await GeneNames.WriteAsync(connection, transaction, record.SequenceId, GeneNames.Ncbi, [null, null, null]);
                await transaction.CommitAsync();
            }
            Assert.That(await GeneRelativesPass.RelativesOfLayerAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.Empty);
            var annotated = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{record.SequenceId}/genes"))!;
            Assert.That((annotated.GetProperty("nameSource").GetString(), annotated.TryGetProperty("relatives", out _), annotated.TryGetProperty("finder", out _)),
                Is.EqualTo(("ncbi", false, false)));
        }

        [Test]
        public async Task TooFewPlacementsStoreOnlyThePoorRelativeOutcomeWithTheNumbersThatDecidedIt()
        {
            var genome = GenomeFile();
            var record = await StoreRecordAsync(genome, NewAccession());
            var placer = new FakePlacer([Placements()[0]]);

            var result = await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), placer).RunAsync(record, write: true);

            Assert.That(result.Status, Is.EqualTo(GeneRelativesPass.PoorRelative));
            Assert.That(result.Detail, Does.Contain("per protein").And.Contain("under").And.Contain("Peak RSS"), "the numbers and miniprot's own log are kept");
            var outcome = (await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId))!;
            Assert.That((outcome.Status, outcome.Placed, outcome.Proteins, outcome.Genes), Is.EqualTo((GeneRelativesPass.PoorRelative, 1, 4, (int?)null)));
            Assert.That(outcome.PlacedPerProtein, Is.EqualTo(0.25).Within(1e-6));
            Assert.That(await CountAsync("gene_profile_codon", record.SequenceId), Is.Zero, "no layer");
            Assert.That(await GeneNames.SourceAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.Null);
        }

        [Test]
        public async Task AGenomeWithNoRelativeNoSupportedCodeOrTooLargeAGenomeIsJudgedWithoutPlacingAnything()
        {
            var genome = GenomeFile();
            var placer = new FakePlacer(Placements());

            var noGenus = await StoreRecordAsync(genome, NewAccession());
            var withoutGenus = new FakeNcbi(genome, 4, Relative("GCF_1.1")) { Genus = null };
            var none = await StoreRecordAsync(genome, NewAccession());
            var noCandidates = new FakeNcbi(genome, 4);
            var odd = await StoreRecordAsync(genome, NewAccession());
            var oddCode = new FakeNcbi(genome, 4, Relative("GCF_1.1")) { Code = 4 };
            var noTaxid = await StoreRecordAsync(genome, NewAccession(), taxid: null);
            var big = await StoreRecordAsync(genome, NewAccession());
            var unreadable = await StoreRecordAsync(genome, NewAccession());
            var broken = new FakeNcbi(genome, 4, Relative("GCF_1.1"), Relative("GCF_2.1", "Testus other")) { Unreadable = { "GCF_1.1", "GCF_2.1" } };

            var results = new[]
            {
                (noGenus, await Backfill(withoutGenus, placer).RunAsync(noGenus, true), GeneRelativesPass.NoRelative),
                (none, await Backfill(noCandidates, placer).RunAsync(none, true), GeneRelativesPass.NoRelative),
                (odd, await Backfill(oddCode, placer).RunAsync(odd, true), GeneRelativesPass.Unsupported),
                (noTaxid, await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), placer).RunAsync(noTaxid, true), GeneRelativesPass.NoRelative),
                (big, await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), placer, maxBases: 1_000).RunAsync(big, true), GeneRelativesPass.TooLarge),
                (unreadable, await Backfill(broken, placer).RunAsync(unreadable, true), GeneRelativesPass.NoRelative),
            };

            foreach (var (record, result, status) in results)
            {
                Assert.That(result.Status, Is.EqualTo(status), result.Detail);
                Assert.That((await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId))!.Status, Is.EqualTo(status), "stored, so no run offers it again");
                Assert.That(await CountAsync("gene_profile_codon", record.SequenceId), Is.Zero);
            }
            Assert.That(placer.Calls, Is.Zero, "miniprot was never started");
            Assert.That(results[4].Item2.Detail, Does.Contain("Mbp; this job's memory takes up to"), "the size and the cap are said in Mbp");
            Assert.That(broken.ProteinsAskedOf, Is.EqualTo(new[] { "GCF_1.1", "GCF_2.1" }), "a relative whose files can't be read is passed over for the next");
            Assert.That(results[5].Item2.Detail, Does.Contain("404"));
        }

        [Test]
        public async Task AGenomeTooLargeIsNotDownloadedAndAGenomeThatChangedIsNeverStored()
        {
            var genome = GenomeFile();
            var source = new FakeNcbi(genome, 4, Relative("GCF_1.1"));
            var placer = new FakePlacer(Placements());
            var big = await StoreRecordAsync(genome, NewAccession(), lengthBp: 700_000_000);
            var changed = await StoreRecordAsync(genome, NewAccession(), lengthBp: 1_234);   // NCBI's file no longer is the record's

            var tooLarge = await Backfill(source, placer).RunAsync(big, write: true);
            var mismatch = await Backfill(source, placer).RunAsync(changed, write: true);

            Assert.That(tooLarge.Status, Is.EqualTo(GeneRelativesPass.TooLarge));
            Assert.That(tooLarge.Detail, Does.Contain("700 Mbp").And.Contain("450 Mbp"));
            Assert.That(source.GenomeOpened, Is.EqualTo(1), "only the second was downloaded");
            Assert.That(mismatch.Status, Is.EqualTo(GeneRelativesPass.Mismatch));
            Assert.That(mismatch.Detail, Does.Contain("other dinucleotide counts"));
            Assert.That(placer.Calls, Is.Zero);
            Assert.That(Directory.GetFileSystemEntries(workRoot), Is.Empty, "the file written while counting is deleted too");
        }

        [Test]
        public async Task ADownloadErrorStoresNothingAndAMiniprotFailureIsStoredAsFailed()
        {
            var genome = GenomeFile();
            var down = await StoreRecordAsync(genome, NewAccession());
            var crash = await StoreRecordAsync(genome, NewAccession());

            var network = await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")) { FailOpening = new HttpRequestException("connection reset") }, new FakePlacer(Placements()))
                .RunAsync(down, write: true);
            var crashed = await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), new FakePlacer([], new MiniprotException("miniprot exited with 137: killed")))
                .RunAsync(crash, write: true);

            Assert.That(network.Status, Is.EqualTo(RelativesResult.Retry));
            Assert.That(network.Detail, Does.Contain("connection reset"));
            Assert.That(await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, down.SequenceId), Is.Null, "so the next run offers it again");
            Assert.That((await Backfill(new FakeNcbi(genome), new FakePlacer([])).PendingAsync(10, down.Accession)).Count, Is.EqualTo(1));
            Assert.That(crashed.Status, Is.EqualTo(GeneRelativesPass.Failed));
            Assert.That((await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, crash.SequenceId))!.Detail, Does.Contain("exited with 137"));
            Assert.That(Directory.GetFileSystemEntries(workRoot), Is.Empty);
        }

        [Test]
        public async Task OnlyWhatTheMachineBlockedIsOfferedAgainWithRetryAndNothingTheGenomeDecided()
        {
            var genome = GenomeFile();
            var backfill = Backfill(new FakeNcbi(genome), new FakePlacer([]));
            var accession = NewAccession();
            var record = await StoreRecordAsync(genome, accession);
            Assert.That(await backfill.PendingAsync(10, accession), Has.Count.EqualTo(1));

            foreach (var (status, again) in new[] { (GeneRelativesPass.TooLarge, true), (GeneRelativesPass.Failed, true), (GeneRelativesPass.PoorRelative, false),
                (GeneRelativesPass.NoRelative, false), (GeneRelativesPass.Mismatch, false), (GeneRelativesPass.Unsupported, false), (GeneRelativesPass.Done, false) })
            {
                await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
                await using (var transaction = await connection.BeginTransactionAsync())
                {
                    await GeneRelativesPass.WriteAsync(connection, transaction, record.SequenceId,
                        new RelativesOutcome(status, status == GeneRelativesPass.Done ? new[] { "GCF_1.1" } : Array.Empty<string>(), Genes: status == GeneRelativesPass.Done ? 1 : null));
                    await transaction.CommitAsync();
                }
                Assert.That(await backfill.PendingAsync(10, accession), Is.Empty, $"{status}: a plain run skips it");
                Assert.That((await backfill.PendingAsync(10, accession, retry: true)).Count, Is.EqualTo(again ? 1 : 0), $"{status} with --retry");
            }
            Assert.That(await RelativesBackfill.OwedAsync(ThrowawayDatabase.DataSource), Is.GreaterThanOrEqualTo(0));
        }

        [Test]
        public async Task ASmallerGenomeComesFirstAndARecordWithAGeneLayerOrNoGeneFindingIsNotOwed()
        {
            var genome = GenomeFile();
            var small = await StoreRecordAsync(genome, NewAccession(), lengthBp: 10_000);
            var large = await StoreRecordAsync(genome, NewAccession(), lengthBp: 9_000_000);
            var annotated = await StoreRecordAsync(genome, NewAccession());
            var notAsked = await ThrowawayDatabase.InsertRecordAsync(NcbiIngestor.Provider, NewAccession(), 5_000, "eukaryote");   // the gene pass hasn't asked NCBI
            await using (var update = ThrowawayDatabase.DataSource.CreateCommand("update sequence_record set dinucleotide_counts = $2 where id = $1"))
            {
                update.Parameters.AddWithValue(notAsked);
                update.Parameters.AddWithValue(new long[16]);
                await update.ExecuteNonQueryAsync();
            }
            var dna = Generator.GetRandomDNA(300, 61) + gene1 + Generator.GetRandomDNA(300, 62);
            var layer = RecordGeneLayer.FromRecord(dna, [new PlacedCds(300, 300 + gene1.Length, false, ZCurveGeneProfile.NoFamily, null)], ZCurveGeneProfile.standardCode);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await RecordGeneLayer.WriteAsync(connection, transaction, annotated.SequenceId, layer, GeneNames.Ncbi);
                await transaction.CommitAsync();
            }

            var owed = (await Backfill(new FakeNcbi(genome), new FakePlacer([])).PendingAsync(1_000)).Select(p => p.SequenceId).ToList();

            Assert.That(owed, Does.Contain(small.SequenceId).And.Contain(large.SequenceId));
            Assert.That(owed.IndexOf(small.SequenceId), Is.LessThan(owed.IndexOf(large.SequenceId)), "smallest first, so the fungi come first and a fault shows early");
            Assert.That(owed, Does.Not.Contain(annotated.SequenceId).And.Not.Contain(notAsked), "a genome with genes isn't owed, nor one NCBI hasn't been asked about");
        }

        [Test]
        public async Task ADryRunPlacesAndReportsAndStoresNothing()
        {
            var genome = GenomeFile();
            var record = await StoreRecordAsync(genome, NewAccession());
            var placer = new FakePlacer(Placements());

            var result = await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), placer).RunAsync(record, write: false);

            Assert.That((result.Status, result.Written, result.Outcome.Genes, result.SequenceCount), Is.EqualTo((GeneRelativesPass.Done, false, 3, 2)));
            Assert.That(placer.Calls, Is.EqualTo(1));
            Assert.That(await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.Null);
            Assert.That(await CountAsync("gene_profile_codon", record.SequenceId), Is.Zero);
            Assert.That(await GeneNames.SourceAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.Null);
        }

        [Test]
        public async Task AGenomeThatGotAnAnnotationWhileItsGenesWerePlacedKeepsTheAnnotation()
        {
            var genome = GenomeFile();
            var record = await StoreRecordAsync(genome, NewAccession());
            var dna = Generator.GetRandomDNA(300, 63) + gene1 + Generator.GetRandomDNA(300, 64);
            var layer = RecordGeneLayer.FromRecord(dna, [new PlacedCds(300, 300 + gene1.Length, false, ZCurveGeneProfile.NoFamily, null)], ZCurveGeneProfile.standardCode);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await RecordGeneLayer.WriteAsync(connection, transaction, record.SequenceId, layer, GeneNames.Ncbi);
                await transaction.CommitAsync();
            }

            var result = await Backfill(new FakeNcbi(genome, 4, Relative("GCF_1.1")), new FakePlacer(Placements())).RunAsync(record, write: true);

            Assert.That(result.Status, Is.EqualTo(RelativesResult.Skipped));
            Assert.That(await GeneNames.SourceAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.EqualTo(GeneNames.Ncbi));
            Assert.That(await GeneRelativesPass.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId), Is.Null);
            Assert.That((await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, record.SequenceId))!.Genes, Has.Count.EqualTo(1));
        }

        [Test]
        public void RelativesAreRankedSameSpeciesFirstThenByAssemblyLevelAndN50OnePerSpecies()
        {
            var ranked = RelativesBackfill.Rank(
            [
                Relative("GCF_scaffold", "Testus alpha", level: 1, n50: 9_000_000),
                Relative("GCF_chromosome_small", "Testus beta", level: 2, n50: 1_000_000),
                Relative("GCF_chromosome_big", "Testus gamma", level: 2, n50: 5_000_000),
                Relative("GCF_complete", "Testus delta", level: 3, n50: 100_000),
                Relative("GCF_beta_again", "Testus beta", level: 3, n50: 100_000),
                Relative("GCF_self", "Testus exampli", level: 3, n50: 100_000_000),
                Relative("GCF_same_species", "Testus exampli", level: 0, n50: 10),
            ], species: "Testus exampli", accession: "GCF_self");

            Assert.That(ranked.Select(r => r.Accession), Is.EqualTo(new[] { "GCF_same_species", "GCF_beta_again", "GCF_complete", "GCF_chromosome_big", "GCF_scaffold" }),
                "the target itself is out; its own species first; then by level, then N50; the better beta stands for the species");
            Assert.That(RelativesBackfill.Rank([], "Testus exampli", "GCF_self"), Is.Empty);
        }

        [Test]
        public void ANuclearFastaIsWrittenWhileTheGenomeIsCounted()
        {
            var genome = GenomeFile();
            var plain = NcbiIngestor.Read(new MemoryStream(genome), levels: false);
            using var written = new StringWriter { NewLine = "\n" };

            var copied = NcbiIngestor.Read(new MemoryStream(genome), levels: false, written);

            Assert.That(copied.Counts.Counts, Is.EqualTo(plain.Counts.Counts), "counting is unchanged");
            Assert.That(copied.Counts.LengthBp, Is.EqualTo(chromosome1.Length + chromosome2.Length));
            var lines = written.ToString().Split('\n').Where(l => l.Length > 0).ToList();
            Assert.That(lines.Where(l => l.StartsWith('>')), Is.EqualTo(new[] { ">NC_000001.1", ">NC_000002.1" }), "the mitochondrion is left out");
            Assert.That(lines.Where(l => !l.StartsWith('>')).Max(l => l.Length), Is.EqualTo(80));
            var bases = string.Concat(lines.SkipWhile(l => !l.StartsWith(">NC_000001.1")).Skip(1).TakeWhile(l => !l.StartsWith('>')));
            Assert.That(bases, Is.EqualTo(chromosome1));
        }

        [Test]
        public async Task TheOutcomeTableRefusesWhatCouldNotMeanAnything()
        {
            var record = await ThrowawayDatabase.InsertRecordAsync(NcbiIngestor.Provider, NewAccession(), 5_000, "eukaryote");

            async Task InsertAsync(string status, string[] relatives, int? genes, string? finderVersion = null)
            {
                await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
                await using var transaction = await connection.BeginTransactionAsync();
                await GeneRelativesPass.WriteAsync(connection, transaction, record, new RelativesOutcome(status, relatives, Genes: genes, FinderVersion: finderVersion));
                await transaction.CommitAsync();
            }

            Assert.ThrowsAsync<PostgresException>(() => InsertAsync("bogus", [], null), "a status nobody defined");
            Assert.ThrowsAsync<PostgresException>(() => InsertAsync(GeneRelativesPass.Done, [], 5), "done names the genomes it was placed from");
            Assert.ThrowsAsync<PostgresException>(() => InsertAsync(GeneRelativesPass.Done, ["GCF_1.1"], 0), "and has genes");
            Assert.ThrowsAsync<PostgresException>(() => InsertAsync(GeneRelativesPass.PoorRelative, [], null, "has a space"), "a version as gene_name takes it");
            Assert.DoesNotThrowAsync(() => InsertAsync(GeneRelativesPass.PoorRelative, [], null, version));
            Assert.That(await GeneRelativesPass.CountsAsync(ThrowawayDatabase.DataSource), Does.ContainKey(GeneRelativesPass.PoorRelative));
        }
    }
}
