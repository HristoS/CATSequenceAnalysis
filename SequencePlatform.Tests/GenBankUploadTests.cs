using System.Net;
using System.Net.Http.Headers;
using System.Net.Http.Json;
using System.Text;
using System.Text.Json;
using Microsoft.AspNetCore.Mvc.Testing;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// GenBank uploads (C4b, migration 0029): a GenBank file is profiled as the same bases sent as FASTA, and its CDS features become the
    /// record's gene layer, which only its owner's searches see. A FASTA upload can get its genes later from a GenBank file holding the
    /// same sequence, and from no other.
    /// </summary>
    public class GenBankUploadTests
    {
        private WebApplicationFactory<SequencePlatform.Api.SequencePageResponse> factory = null!;

        [OneTimeSetUp]
        public void Start() => factory = ApiHost.Create();

        [OneTimeTearDown]
        public void Stop() => factory.Dispose();

        private static ByteArrayContent GenBankBody(byte[] bytes)
        {
            var content = new ByteArrayContent(bytes);
            content.Headers.ContentType = new MediaTypeHeaderValue("application/x-genbank");
            return content;
        }

        private static ByteArrayContent GenBankBody(string text) => GenBankBody(Encoding.ASCII.GetBytes(text));

        private static StringContent Fasta(string id, string dna) => new($">{id}\n{dna}\n", Encoding.ASCII, "text/x-fasta");

        private static async Task<JsonElement> CreatedAsync(HttpResponseMessage response)
        {
            Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Created), await response.Content.ReadAsStringAsync());
            return (await response.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("records")[0];
        }

        [Test]
        public async Task AGenBankUploadIsTheFastaUploadOfItsBasesPlusItsGenes()
        {
            var (_, alice) = await factory.NewClientAsync("alice");
            var (dna, features) = GenBankText.Sample(5201);
            var text = GenBankText.Write("GBU0001", "Testus testii chromosome", dna, features);

            var record = await CreatedAsync(await alice.PostAsync("/api/sequences?kind=bacterium", GenBankBody(text)));
            var fasta = await CreatedAsync(await alice.PostAsync("/api/sequences?kind=bacterium", Fasta("same", dna)));
            var zipped = await CreatedAsync(await alice.PostAsync("/api/sequences?kind=bacterium", GenBankBody(GenBankText.Gzip(text))));

            Assert.That(record.GetProperty("recordId").GetString(), Is.EqualTo("GBU0001.1"));
            var genes = record.GetProperty("genes");
            Assert.That((genes.GetProperty("codingSequences").GetInt32(), genes.GetProperty("kept").GetInt32(), genes.GetProperty("genes").GetInt32(),
                genes.GetProperty("geneticCode").GetInt32()), Is.EqualTo((5, 3, 3, 11)));
            Assert.That(genes.GetProperty("leftOut").GetProperty("pseudo").GetInt32(), Is.EqualTo(1));
            Assert.That(genes.GetProperty("leftOut").GetProperty("join").GetInt32(), Is.EqualTo(1));
            Assert.That(fasta.TryGetProperty("genes", out _), Is.False, "a FASTA upload has no annotation");

            var ids = new[] { record, fasta, zipped }.Select(r => r.GetProperty("id").GetInt64()).ToArray();
            var details = new List<JsonElement>();
            foreach (var id in ids) details.Add(await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}"));
            Assert.That(details.Select(d => d.GetProperty("sequenceSha256").GetString()).Distinct().Count(), Is.EqualTo(1), "the same bases");
            Assert.That(details.Select(d => d.GetProperty("hasGenes").GetBoolean()), Is.EqualTo(new[] { true, false, true }));
            Assert.That(details[0].GetProperty("sequence").GetProperty("name").GetString(), Is.EqualTo("Testus testii chromosome"));
            var profiles = new List<byte[]>();
            foreach (var id in ids) profiles.Add(await (await alice.GetAsync($"/api/sequences/{id}/profile")).Content.ReadAsByteArrayAsync());
            Assert.That(profiles[0], Is.EqualTo(profiles[1]).And.EqualTo(profiles[2]), "the same profile as the FASTA upload");

            var list = await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{ids[0]}/genes");
            Assert.That(list.GetProperty("geneCount").GetInt32(), Is.EqualTo(3));
            Assert.That(list.GetProperty("genes").EnumerateArray().Select(g => g.GetProperty("name").GetString()),
                Is.EquivalentTo(new[] { features[0].Product, features[1].Product, features[2].Product }));
        }

        [Test]
        public async Task ADamagedGzipBodyIsABadRequest()
        {
            var (_, alice) = await factory.NewClientAsync("alice");
            var (dna, features) = GenBankText.Sample(5202);
            var whole = GenBankText.Gzip(GenBankText.Write("GBU0002", "Damaged", dna, features));
            var corrupted = (byte[])whole.Clone();
            corrupted[corrupted.Length / 2] ^= 0xFF;

            foreach (var (body, what) in new[] { (whole[..(whole.Length / 2)], "cut in half"), (corrupted, "one byte corrupted") })
            {
                var response = await alice.PostAsync("/api/sequences?kind=bacterium", GenBankBody(body));
                Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), $"{what}: {await response.Content.ReadAsStringAsync()}");
            }
        }

        [Test]
        public async Task AnUploadsGenesAreFoundOnlyByItsOwnersProteinSearch()
        {
            var (alice, aliceClient) = await factory.NewClientAsync("alice");
            var (bob, _) = await factory.NewClientAsync("bob");
            var (dna, features) = GenBankText.Sample(5202);
            var record = await CreatedAsync(await aliceClient.PostAsync("/api/sequences?kind=bacterium",
                GenBankBody(GenBankText.Write("GBU0002", "Testus", dna, features))));
            long id = record.GetProperty("id").GetInt64();
            var protein = ZCurveGeneProfile.Translate(ZCurveGeneProfile.CodingSequence(dna, 100, 1600, false)).TrimEnd('*').Replace('*', 'X');
            var query = ProteinQuery.FromProtein(protein);

            var own = await ProteinSearch.SearchAsync(ThrowawayDatabase.AppDataSource, query, new CatalogueFilter(ViewerId: alice.Id));
            var others = await ProteinSearch.SearchAsync(ThrowawayDatabase.AppDataSource, query, new CatalogueFilter(ViewerId: bob.Id));

            Assert.That(own.Hits.Select(h => h.SequenceId), Does.Contain(id), "its owner's search finds the gene");
            Assert.That(others.Hits.Select(h => h.SequenceId), Does.Not.Contain(id));
            Assert.That((await (await factory.NewClientAsync("carol")).Client.GetAsync($"/api/sequences/{id}/genes")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task AFastaUploadTakesTheGenesOfAGenBankFileWithItsSequenceOnly()
        {
            var (_, alice) = await factory.NewClientAsync("alice");
            var (_, bob) = await factory.NewClientAsync("bob");
            var (dna, features) = GenBankText.Sample(5203);
            var other = GenBankText.Sample(5204);
            long id = (await CreatedAsync(await alice.PostAsync("/api/sequences?kind=bacterium", Fasta("plain", dna)))).GetProperty("id").GetInt64();
            // A file of two records: the plasmid first, then the matching chromosome.
            var file = GenBankText.Write("GBU0004", "Other", other.Dna, other.Features) + GenBankText.Write("GBU0003", "Testus", dna, features);

            var wrong = await alice.PostAsync($"/api/sequences/{id}/genes", GenBankBody(GenBankText.Write("GBU0004", "Other", other.Dna, other.Features)));
            Assert.That(wrong.StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), "another sequence's genes");
            Assert.That((await bob.PostAsync($"/api/sequences/{id}/genes", GenBankBody(file))).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            long catalogue = await ThrowawayDatabase.InsertRecordAsync("genbank-upload-test", "GBC0001", dna.Length, "bacterium");
            Assert.That((await alice.PostAsync($"/api/sequences/{catalogue}/genes", GenBankBody(file))).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            Assert.That((await alice.PostAsync($"/api/sequences/{id}/genes", Fasta("x", dna))).StatusCode, Is.EqualTo(HttpStatusCode.UnsupportedMediaType));
            Assert.That((await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}")).GetProperty("hasGenes").GetBoolean(), Is.False);

            var added = await alice.PostAsync($"/api/sequences/{id}/genes", GenBankBody(GenBankText.Gzip(file)));
            Assert.That(added.StatusCode, Is.EqualTo(HttpStatusCode.OK), await added.Content.ReadAsStringAsync());
            var body = await added.Content.ReadFromJsonAsync<JsonElement>();
            Assert.That(body.GetProperty("fileRecord").GetString(), Is.EqualTo("GBU0003.1"));
            Assert.That(body.GetProperty("genes").GetProperty("genes").GetInt32(), Is.EqualTo(3));
            Assert.That((await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}")).GetProperty("hasGenes").GetBoolean(), Is.True);
            Assert.That((await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes")).GetProperty("geneCount").GetInt32(), Is.EqualTo(3));

            // Sent again, the layer is replaced, not doubled.
            Assert.That((await alice.PostAsync($"/api/sequences/{id}/genes", GenBankBody(file))).StatusCode, Is.EqualTo(HttpStatusCode.OK));
            Assert.That((await alice.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes")).GetProperty("geneCount").GetInt32(), Is.EqualTo(3));
        }

        [Test]
        public async Task ABadGenBankFileIsRefusedAndStoresNothing()
        {
            var (alice, client) = await factory.NewClientAsync("alice");
            var dna = Generator.GetRandomDNA(3_000, 5205);
            var noEnd = GenBankText.Write("GBU0005", "Testus", dna, []).Replace("//\n", "");
            var twice = GenBankText.Write("GBU0006", "Testus", dna, []) + GenBankText.Write("GBU0006", "Testus", dna, []);
            foreach (var text in new[] { noEnd, twice, "not a genbank file\n" })
                Assert.That((await client.PostAsync("/api/sequences?kind=bacterium", GenBankBody(text))).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
            Assert.That((await client.PostAsync("/api/searches/similar", GenBankBody(GenBankText.Write("GBU0007", "Testus", dna, [])))).StatusCode,
                Is.EqualTo(HttpStatusCode.UnsupportedMediaType), "searches take FASTA or a profile");
            await using var command = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from sequence_source where owner_id = $1");
            command.Parameters.AddWithValue(alice.Id);
            Assert.That((long)(await command.ExecuteScalarAsync())!, Is.Zero);
        }
    }
}
