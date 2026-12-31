using System.Net;
using System.Net.Http.Headers;
using System.Net.Http.Json;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using Microsoft.AspNetCore.Mvc.Testing;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>POST /api/sequences (S4.2b): FASTA and ZCWP uploads become their owner's private records, profile only.</summary>
    public class UploadTests
    {
        private WebApplicationFactory<SequencePlatform.Api.SequencePageResponse> factory = null!;

        [OneTimeSetUp]
        public void Start() => factory = ApiHost.Create();

        [OneTimeTearDown]
        public void Stop() => factory.Dispose();

        private static StringContent Fasta(string text) => new(text, Encoding.ASCII, "text/x-fasta");

        private static ByteArrayContent Zcwp(byte[] bytes)
        {
            var content = new ByteArrayContent(bytes);
            content.Headers.ContentType = new MediaTypeHeaderValue("application/x-zcwp");
            return content;
        }

        private static string Wrap(string dna, int width) =>
            string.Join("\n", Enumerable.Range(0, (dna.Length + width - 1) / width).Select(i => dna.Substring(i * width, Math.Min(width, dna.Length - i * width))));

        private static async Task<long> UploadCountAsync(long ownerId)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from sequence_source where owner_id = $1");
            command.Parameters.AddWithValue(ownerId);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        private static async Task<string?> ProteinKmerStatusAsync(long sequenceId)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand("select status from protein_kmer where sequence_id = $1");
            command.Parameters.AddWithValue(sequenceId);
            return await command.ExecuteScalarAsync() as string;
        }

        // A gene of `codons` sense codons between ATG and TAA, from codons that are never a stop and never ATG, as GenePredictionTests plants them.
        private static string Gene(int codons, int seed)
        {
            var random = new Random(seed);
            const string sense = "GCTGAAAAACTGTTTCCGTGGCATATTAGCACCGTT";
            var gene = new StringBuilder("ATG");
            for (int i = 0; i < codons; i++) gene.Append(sense, 3 * random.Next(sense.Length / 3), 3);
            return gene.Append("TAA").ToString();
        }

        [Test]
        public async Task FastaUploadStoresEachRecordAsTheIngestWouldVisibleToItsOwnerOnly()
        {
            var (_, client) = await factory.NewClientAsync("alice");
            var (_, bob) = await factory.NewClientAsync("bob");
            var dnaA = Generator.GetRandomDNA(12_345, seed: 31);
            var dnaB = Generator.GetRandomDNA(3_000, seed: 32);
            var text = $">contigA first contig\r\n{Wrap(dnaA, 70).Replace("\n", "\r\n")}\r\n>contigB\n{dnaB.ToLowerInvariant()}\n";
            // What the Ingest's path-based reader makes of the same file.
            var path = Path.Combine(TestContext.CurrentContext.WorkDirectory, $"upload-{Guid.NewGuid():N}.fna");
            File.WriteAllText(path, text, Encoding.ASCII);
            List<ProfiledRecord> expected;
            try { expected = RecordStore.Profile(path).ToList(); }
            finally { File.Delete(path); }

            var response = await client.PostAsync("/api/sequences?kind=bacterium&taxid=562", Fasta(text));

            Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Created));
            var records = (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records").EnumerateArray().ToList();
            Assert.That(records.Select(r => (r.GetProperty("recordId").GetString(), r.GetProperty("lengthBp").GetInt64(), r.GetProperty("windowCount").GetInt32())),
                Is.EqualTo(new[] { ("contigA", 12_345L, 24), ("contigB", 3_000L, 6) }));
            var ids = records.Select(r => r.GetProperty("id").GetInt64()).ToList();
            Assert.That(response.Headers.Location!.ToString(), Is.EqualTo($"/api/sequences/{ids[0]}"));

            var detail = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{ids[0]}"))!;
            Assert.That(detail.GetProperty("owned").GetBoolean(), Is.True);
            Assert.That(detail.GetProperty("dataClass").GetString(), Is.EqualTo("restricted"));
            Assert.That(detail.GetProperty("sequence").GetProperty("provider").GetString(), Is.EqualTo("user upload"));
            Assert.That(detail.GetProperty("sequence").GetProperty("name").GetString(), Is.EqualTo("first contig"));
            Assert.That(detail.GetProperty("sequence").GetProperty("ncbiTaxid").GetInt32(), Is.EqualTo(562));
            Assert.That(detail.GetProperty("sequenceSha256").GetString(), Is.EqualTo(Convert.ToHexStringLower(SHA256.HashData(Encoding.ASCII.GetBytes(dnaA)))));
            Assert.That(detail.GetProperty("sequenceSha256").GetString(), Is.EqualTo(Convert.ToHexStringLower(expected[0].SequenceSha256!)));
            var provenance = detail.GetProperty("provenance");
            Assert.That(provenance.TryGetProperty("url", out _), Is.False, "an upload has no URL to fetch again");
            Assert.That(provenance.GetProperty("rawSha256").GetString(), Is.EqualTo(Convert.ToHexStringLower(SHA256.HashData(Encoding.ASCII.GetBytes(text)))));
            Assert.That(provenance.GetProperty("rawByteSize").GetInt64(), Is.EqualTo(text.Length));
            Assert.That(detail.GetProperty("levels").EnumerateArray().Select(l => l.GetProperty("windowSize").GetInt32()), Is.EqualTo(new[] { 500, 2_000, 8_000 }));
            Assert.That(await (await client.GetAsync($"/api/sequences/{ids[0]}/profile")).Content.ReadAsByteArrayAsync(),
                Is.EqualTo(expected[0].Levels[0].Level.ToBinary()), "the same profile the Ingest's path-based reader gives");
            var second = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{ids[1]}"))!;
            Assert.That(second.GetProperty("sequence").GetProperty("name").GetString(), Is.EqualTo("contigB"));
            Assert.That(second.GetProperty("sequenceSha256").GetString(), Is.EqualTo(Convert.ToHexStringLower(SHA256.HashData(Encoding.ASCII.GetBytes(dnaB)))));
            foreach (var id in ids)
                Assert.That((await bob.GetAsync($"/api/sequences/{id}")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task ProfileUploadDerivesItsLadderAndMustMatchItsDeclaredLength()
        {
            var (_, client) = await factory.NewClientAsync("alice");
            var dna = Generator.GetRandomDNA(20_250, seed: 33);
            var fine = new ZCurveWindowedProfile(dna);

            var response = await client.PostAsync("/api/sequences?kind=virus&name=my%20virus&lengthBp=20250", Zcwp(fine.ToBinary()));
            var tooLong = await client.PostAsync("/api/sequences?kind=virus&lengthBp=21000", Zcwp(fine.ToBinary()));
            var noLength = await client.PostAsync("/api/sequences?kind=virus", Zcwp(fine.ToBinary()));
            var coarse = await client.PostAsync("/api/sequences?kind=virus&lengthBp=20250", Zcwp(new ZCurveWindowedProfile(dna, 2_000).ToBinary()));
            var garbage = await client.PostAsync("/api/sequences?kind=virus&lengthBp=20250", Zcwp(Encoding.ASCII.GetBytes("ACGTACGT")));

            Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Created));
            var id = (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0].GetProperty("id").GetInt64();
            var detail = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}"))!;
            Assert.That(detail.GetProperty("sequence").GetProperty("lengthBp").GetInt64(), Is.EqualTo(20_250));
            Assert.That(detail.GetProperty("sequence").GetProperty("name").GetString(), Is.EqualTo("my virus"));
            Assert.That(detail.TryGetProperty("sequenceSha256", out _), Is.False, "a profile carries no sequence to hash");
            Assert.That(detail.GetProperty("levels").EnumerateArray().Select(l => (l.GetProperty("windowSize").GetInt32(), l.GetProperty("windowCount").GetInt32())),
                Is.EqualTo(new[] { (500, 40), (2_000, 10), (8_000, 2) }));
            foreach (var rejected in new[] { tooLong, noLength, coarse, garbage })
            {
                Assert.That(rejected.StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
                Assert.That(rejected.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/problem+json"));
            }
            Assert.That((await tooLong.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("detail").GetString(),
                Is.EqualTo("A length of 21000 bp gives 42 windows of 500 bp, but the profile has 40."));
        }

        [Test]
        public async Task AFastaVirusUploadCanAskForItsGenesToBeReadFromTheBases()
        {
            var (_, client) = await factory.NewClientAsync("alice");
            var dna = Generator.GetRandomDNA(400, seed: 41) + Gene(600, 42) + Generator.GetRandomDNA(400, seed: 43);

            var response = await client.PostAsync("/api/sequences?kind=virus&finder=orf-rule", Fasta($">predicted-virus\n{Wrap(dna, 70)}\n"));

            Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Created));
            var record = (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0];
            var predicted = record.GetProperty("predicted");
            int genes = predicted.GetProperty("genes").GetInt32();
            Assert.That(genes, Is.GreaterThan(0), "the planted gene is among those kept");
            Assert.That(predicted.GetProperty("finder").GetString(), Is.EqualTo(GeneFinder.OrfRule));
            Assert.That(predicted.GetProperty("candidates").GetInt32(), Is.GreaterThanOrEqualTo(genes), "the kept genes come from the candidate ORFs");

            long id = record.GetProperty("id").GetInt64();
            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            Assert.That(list.GetProperty("nameSource").GetString(), Is.EqualTo("predicted"), "the layer says it is predicted, which is what the UI labels");
            Assert.That(list.GetProperty("finder").GetString(), Is.EqualTo(GeneFinder.OrfRule), "and by which tool");
            Assert.That(list.GetProperty("geneCount").GetInt32(), Is.EqualTo(genes));
            foreach (var gene in list.GetProperty("genes").EnumerateArray())
            {
                Assert.That(gene.TryGetProperty("familyId", out _), Is.False, "a predicted gene carries no family, so the protein null skips it");
                Assert.That(gene.TryGetProperty("name", out _), Is.False, "and no name");
            }
            Assert.That(await ProteinKmerStatusAsync(id), Is.EqualTo(ProteinKmers.Predicted),
                "its amino-acid k-mers are stored under the predicted status, which the curated CVTree index filters out");
        }

        [Test]
        public async Task PredictionIsRefusedWhereItCannotBeGiven()
        {
            var (alice, client) = await factory.NewClientAsync("alice");
            var dna = Generator.GetRandomDNA(2_000, seed: 44);
            var fasta = $">r\n{Wrap(dna, 70)}\n";

            var bacterium = await client.PostAsync("/api/sequences?kind=bacterium&finder=orf-rule", Fasta(fasta));
            var eukaryote = await client.PostAsync("/api/sequences?kind=eukaryote&predict=true", Fasta(fasta));
            var unknown = await client.PostAsync("/api/sequences?kind=virus&finder=vgas", Fasta(fasta));
            var contradiction = await client.PostAsync("/api/sequences?kind=virus&finder=prodigal&predict=false", Fasta(fasta));
            var notInstalled = await client.PostAsync("/api/sequences?kind=virus&predict=true", Fasta(fasta));
            var profile = await client.PostAsync("/api/sequences?kind=virus&lengthBp=2000&predict=true", Zcwp(new ZCurveWindowedProfile(dna).ToBinary()));
            var tooLong = await client.PostAsync("/api/sequences?kind=virus&finder=orf-rule",
                Fasta($">big\n{Wrap(Generator.GetRandomDNA(120_000, seed: 45), 70)}\n"));
            var fromRelatives = await client.PostAsync("/api/sequences?kind=virus&finder=miniprot-relatives", Fasta(fasta));
            var eukaryoteFromRelatives = await client.PostAsync("/api/sequences?kind=eukaryote&finder=miniprot-relatives", Fasta(fasta));

            foreach (var (what, refused) in new[] { ("the ORF rule on a bacterium", bacterium), ("a kind without a finder", eukaryote), ("an unknown finder", unknown),
                ("a finder and no prediction", contradiction), ("a profile body", profile), ("a record over the rule's cap", tooLong),
                ("the relatives finder, which reads no upload's bases", fromRelatives), ("the relatives finder on the kind it is for", eukaryoteFromRelatives) })
            {
                Assert.That(refused.StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), what);
                Assert.That(refused.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/problem+json"), what);
            }
            Assert.That(notInstalled.StatusCode, Is.EqualTo(HttpStatusCode.ServiceUnavailable), "asked for, and this host has no Prodigal");
            Assert.That(await UploadCountAsync(alice.Id), Is.Zero, "a refused upload stores nothing, so none of them became a record without genes");
        }

        [Test]
        public async Task AnUploadThatDidNotAskIsStoredWithoutGenesWhenTheFinderCannotRunAndSaysSo()
        {
            var (_, client) = await factory.NewClientAsync("alice");
            var fasta = $">r\n{Generator.GetRandomDNA(2_000, seed: 46)}\n";

            var automatic = await client.PostAsync("/api/sequences?kind=virus", Fasta(fasta));
            var leftOut = await client.PostAsync("/api/sequences?kind=virus&predict=false", Fasta(fasta));

            Assert.That((automatic.StatusCode, leftOut.StatusCode), Is.EqualTo((HttpStatusCode.Created, HttpStatusCode.Created)));
            var predicted = (await automatic.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0].GetProperty("predicted");
            Assert.That((predicted.GetProperty("genes").GetInt32(), predicted.TryGetProperty("finder", out _)), Is.EqualTo((0, false)));
            Assert.That(predicted.GetProperty("problem").GetString(), Does.Contain("without genes"));
            Assert.That((await leftOut.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0].TryGetProperty("predicted", out _), Is.False);
        }

        [Test]
        public async Task ATaxidOfARulesFamilyChoosesTheOrfRuleByItself()
        {
            var (_, client) = await factory.NewClientAsync("alice");
            await using (var taxon = ThrowawayDatabase.DataSource.CreateCommand(
                "insert into taxon (taxid, status, current_taxid, tax_family) values (987001, 'current', 987001, 'Picornaviridae')"))
                await taxon.ExecuteNonQueryAsync();
            var dna = Generator.GetRandomDNA(400, seed: 47) + Gene(600, 48) + Generator.GetRandomDNA(400, seed: 49);

            var response = await client.PostAsync("/api/sequences?kind=virus&taxid=987001", Fasta($">picorna\n{dna}\n"));

            var predicted = (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0].GetProperty("predicted");
            Assert.That(predicted.GetProperty("finder").GetString(), Is.EqualTo(GeneFinder.OrfRule), "no Prodigal on this host, and none needed");
            Assert.That(predicted.GetProperty("genes").GetInt32(), Is.GreaterThan(0));
            Assert.That(predicted.GetProperty("finderVersion").GetString(), Is.EqualTo("2026-12-30"), "and the layer says what read it");
        }

        [Test]
        public async Task TheGeneFindersAreListedWithWhatEachReadsAndWhetherItRunsHere()
        {
            var (_, client) = await factory.NewClientAsync("alice");

            var listed = (await client.GetFromJsonAsync<JsonElement>("/api/gene-finders")).EnumerateArray().ToDictionary(f => f.GetProperty("name").GetString()!);

            Assert.That(listed.Keys, Is.EquivalentTo(new[] { GeneFinder.OrfRule, GeneFinder.Prodigal, GeneFinder.MiniprotRelatives }));
            var relatives = listed[GeneFinder.MiniprotRelatives];
            Assert.That(relatives.GetProperty("fromBases").GetBoolean(), Is.False, "it works from other genomes' genes, so an upload never asks for it");
            Assert.That(relatives.GetProperty("kinds").EnumerateArray().Select(k => k.GetString()), Is.EqualTo(new[] { "eukaryote" }));
            Assert.That(relatives.GetProperty("available").GetBoolean(), Is.False, "no miniprot on this host");
            Assert.That(listed[GeneFinder.Prodigal].GetProperty("fromBases").GetBoolean(), Is.True);
            var orfRule = listed[GeneFinder.OrfRule];
            Assert.That(orfRule.GetProperty("available").GetBoolean(), Is.True);
            Assert.That(orfRule.GetProperty("kinds").EnumerateArray().Select(k => k.GetString()), Is.EqualTo(new[] { "virus" }));
            Assert.That(orfRule.GetProperty("maxBases").GetInt64(), Is.EqualTo(100_000));
            Assert.That(orfRule.GetProperty("choice").GetString(), Is.Not.Empty, "the upload page offers it by hand");
            var prodigal = listed[GeneFinder.Prodigal];
            Assert.That(prodigal.GetProperty("available").GetBoolean(), Is.False, "none is installed on this host");
            Assert.That(prodigal.TryGetProperty("choice", out _), Is.False, "the page leaves it to the automatic choice");
            Assert.That(prodigal.TryGetProperty("maxBases", out _), Is.False, "no limit on length");
            foreach (var finder in listed.Values)
                Assert.That(finder.GetProperty("description").GetString(), Does.Contain("\n\n"), "how the genes were found, and how far to trust them");
        }

        [Test]
        public async Task AFinderAddedByAClassAndARuleIsChosenRunStoredAndListedWithNothingElseChanged()
        {
            var tool = new TestGeneFinder("test-tool", ["eukaryote"]);
            var finders = new GeneFinders([.. GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath())).All, tool],
                [new FinderRule(tool.Name), new FinderRule(GeneFinder.OrfRule, GenePrediction.Families), new FinderRule(GeneFinder.Prodigal)]);
            using var added = ApiHost.Create(finders: finders);
            var (_, client) = await added.NewClientAsync("alice");
            var dna = Generator.GetRandomDNA(400, seed: 51) + Gene(600, 52) + Generator.GetRandomDNA(400, seed: 53);

            var response = await client.PostAsync("/api/sequences?kind=eukaryote", Fasta($">euk\n{Wrap(dna, 70)}\n"));

            Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Created), await response.Content.ReadAsStringAsync());
            var record = (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0];
            var predicted = record.GetProperty("predicted");
            Assert.That((predicted.GetProperty("finder").GetString(), predicted.GetProperty("finderVersion").GetString()), Is.EqualTo(("test-tool", "9.9")),
                "a kind that had no finder, read by one nobody had listed");
            Assert.That(predicted.GetProperty("genes").GetInt32(), Is.GreaterThan(0));
            long id = record.GetProperty("id").GetInt64();
            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            Assert.That((list.GetProperty("nameSource").GetString(), list.GetProperty("finder").GetString(), list.GetProperty("finderVersion").GetString()),
                Is.EqualTo(("predicted", "test-tool", "9.9")), "stored under a name no migration lists");
            Assert.That(await ProteinKmerStatusAsync(id), Is.EqualTo(ProteinKmers.Predicted));

            var listed = (await client.GetFromJsonAsync<JsonElement>("/api/gene-finders")).EnumerateArray().Select(f => f.GetProperty("name").GetString());
            Assert.That(listed, Is.EqualTo(new[] { GeneFinder.OrfRule, GeneFinder.Prodigal, GeneFinder.MiniprotRelatives, "test-tool" }));
            Assert.That((await client.PostAsync("/api/sequences?kind=virus&finder=test-tool", Fasta($">v\n{dna}\n"))).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest),
                "held to its scope like any other");
            Assert.That((await client.PostAsync("/api/sequences?kind=eukaryote&finder=orf-rule", Fasta($">e\n{dna}\n"))).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
            Assert.That((await client.PostAsync("/api/sequences?kind=eukaryote&finder=test-tool", Fasta($">e\n{dna}\n"))).StatusCode, Is.EqualTo(HttpStatusCode.Created),
                "and chosen by hand");
        }

        [Test]
        public async Task AFinderTheCallerAskedForThatFailsIsA503WithItsReason()
        {
            var tool = new TestGeneFinder("failing-tool", ["eukaryote"], failure: "The test finder exited with 3.");
            var finders = new GeneFinders([.. GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath())).All, tool],
                [new FinderRule(tool.Name)]);
            using var added = ApiHost.Create(finders: finders);
            var (alice, client) = await added.NewClientAsync("alice");

            var response = await client.PostAsync("/api/sequences?kind=eukaryote&finder=failing-tool", Fasta($">e\n{Generator.GetRandomDNA(2_000, seed: 54)}\n"));

            Assert.That((response.StatusCode, response.Content.Headers.ContentType!.MediaType), Is.EqualTo((HttpStatusCode.ServiceUnavailable, "application/problem+json")));
            Assert.That((await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("detail").GetString(), Is.EqualTo("The test finder exited with 3."));
            await using var count = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from sequence_source where owner_id = $1");
            count.Parameters.AddWithValue(alice.Id);
            Assert.That((long)(await count.ExecuteScalarAsync())!, Is.Zero);
        }

        [Test]
        public async Task RejectedUploadsStoreNothing()
        {
            var (alice, client) = await factory.NewClientAsync("alice");
            var good = ">a\nACGTACGT\n";

            var cases = new (string Query, HttpContent Body, HttpStatusCode Status)[]
            {
                ("", Fasta(good), HttpStatusCode.BadRequest),                                  // no kind
                ("?kind=fungus", Fasta(good), HttpStatusCode.BadRequest),
                ("?kind=virus&dataClass=secret", Fasta(good), HttpStatusCode.BadRequest),
                ("?kind=virus", new StringContent("{}", Encoding.UTF8, "application/json"), HttpStatusCode.UnsupportedMediaType),
                ("?kind=virus", Fasta(""), HttpStatusCode.BadRequest),                         // no record
                ("?kind=virus", Fasta("ACGT\n>a\nACGT\n"), HttpStatusCode.BadRequest),         // bases before the first header
                ("?kind=virus", Fasta(">a\nACGT\n>a\nACGT\n"), HttpStatusCode.BadRequest),     // a repeated id
                ("?kind=virus", Fasta(">a\n>b\nACGT\n"), HttpStatusCode.BadRequest),           // a record without bases
            };
            foreach (var (query, body, status) in cases)
            {
                var response = await client.PostAsync("/api/sequences" + query, body);
                Assert.That(response.StatusCode, Is.EqualTo(status), query);
                Assert.That(response.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/problem+json"), query);
            }
            Assert.That(await UploadCountAsync(alice.Id), Is.Zero);
        }
    }
}
