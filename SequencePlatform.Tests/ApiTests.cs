using System.Net;
using System.Net.Http.Headers;
using System.Net.Http.Json;
using System.Text.Json;
using Microsoft.AspNetCore.Mvc.Testing;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>The API in process over the throwaway database (S4.2a): authentication, visibility, and the catalogue endpoints.</summary>
    public class ApiTests
    {
        private WebApplicationFactory<SequencePlatform.Api.SequencePageResponse> factory = null!;

        [OneTimeSetUp]
        public void Start() => factory = ApiHost.Create();

        [OneTimeTearDown]
        public void Stop() => factory.Dispose();

        private Task<(AppUser User, HttpClient Client)> NewClientAsync(string name) => factory.NewClientAsync(name);

        private static async Task ExecuteAsync(string sql, params object[] values)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand(sql);
            foreach (var value in values) command.Parameters.AddWithValue(value);
            await command.ExecuteNonQueryAsync();
        }

        [Test]
        public async Task RotatingAKeyKeepsTheUserAndRevokesTheOldKey()
        {
            var dataSource = ThrowawayDatabase.DataSource;
            var name = $"rotated-{Guid.NewGuid():N}";
            var (user, oldKey) = await Users.CreateAsync(dataSource, name);

            var newKey = await Users.RotateKeyAsync(dataSource, name);

            Assert.That(newKey, Is.Not.Null.And.Not.EqualTo(oldKey));
            Assert.That(await Users.AuthenticateAsync(dataSource, oldKey), Is.Null);
            Assert.That(await Users.AuthenticateAsync(dataSource, newKey!), Is.EqualTo(user));
            await Users.DisableAsync(dataSource, name);
            Assert.That(await Users.RotateKeyAsync(dataSource, name), Is.Null, "a disabled user stays disabled");
        }

        [Test]
        public async Task EveryEndpointNeedsAnEnabledKey()
        {
            var anonymous = factory.CreateClient();
            var wrong = factory.CreateClient();
            wrong.DefaultRequestHeaders.Authorization = new AuthenticationHeaderValue("Bearer", Users.KeyPrefix + "not-a-key");
            var name = $"revoked-{Guid.NewGuid():N}";
            var (_, apiKey) = await Users.CreateAsync(ThrowawayDatabase.DataSource, name);
            await Users.DisableAsync(ThrowawayDatabase.DataSource, name);
            var revoked = factory.CreateClient();
            revoked.DefaultRequestHeaders.Authorization = new AuthenticationHeaderValue("Bearer", apiKey);

            foreach (var client in new[] { anonymous, wrong, revoked })
                foreach (var route in new[] { "/api/sequences", "/api/sequences/1", "/api/sequences/1/profile" })
                {
                    var response = await client.GetAsync(route);
                    Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.Unauthorized), route);
                    Assert.That(response.Headers.WwwAuthenticate.ToString(), Is.EqualTo("Bearer"));
                }
        }

        [Test]
        public async Task ListPagesThePublicCatalogueAndYourOwnUploadsOnly()
        {
            var (alice, client) = await NewClientAsync("alice");
            var (bob, _) = await NewClientAsync("bob");
            var shared = new List<long>();
            for (int i = 0; i < 3; i++) shared.Add(await ThrowawayDatabase.InsertRecordAsync("api-list", $"apilist-{i}", 12_345));
            var mine = await ThrowawayDatabase.InsertUploadAsync(alice.Id, "apilist-alice", 12_345);
            await ThrowawayDatabase.InsertUploadAsync(bob.Id, "apilist-bob", 12_345);

            var ids = new List<long>();
            long? after = 0;
            while (after is not null)
            {
                var page = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences?name=apilist&limit=2&after={after}"))!;
                ids.AddRange(page.GetProperty("items").EnumerateArray().Select(r => r.GetProperty("id").GetInt64()));
                after = page.TryGetProperty("nextAfter", out var next) ? next.GetInt64() : null;
            }

            Assert.That(ids, Is.EqualTo(shared.Append(mine).ToList()), "public records and Alice's upload, in id order, over two pages");
        }

        [Test]
        public async Task FacetsCountWhatTheCallerCanSee()
        {
            var (alice, client) = await NewClientAsync("alice");
            var (bob, _) = await NewClientAsync("bob");
            foreach (var (accession, kind) in new[] { ("facet-b", "bacterium"), ("facet-a", "archaeon"), ("facet-e", "eukaryote") })
                await ThrowawayDatabase.InsertRecordAsync("api-facets", accession, 1_000_000, kind);
            await ThrowawayDatabase.InsertUploadAsync(alice.Id, "facet-alice", 12_345);
            await ThrowawayDatabase.InsertUploadAsync(bob.Id, "facet-bob", 12_345);

            var facets = (await client.GetFromJsonAsync<JsonElement>("/api/sequences/facets"))!;
            Dictionary<string, long> Counts(string name) => facets.GetProperty(name).EnumerateArray()
                .ToDictionary(f => f.GetProperty("value").GetString()!, f => f.GetProperty("count").GetInt64());
            var (kinds, providers) = (Counts("kinds"), Counts("providers"));
            var group = facets.GetProperty("kindGroups").EnumerateArray().Single(g => g.GetProperty("value").GetString() == "prokaryote");

            Assert.That(providers["api-facets"], Is.EqualTo(3));
            Assert.That(providers["user upload"], Is.EqualTo(1), "Alice's upload, not Bob's");
            Assert.That(kinds["eukaryote"], Is.GreaterThanOrEqualTo(1));
            Assert.That(group.GetProperty("count").GetInt64(), Is.EqualTo(kinds["bacterium"] + kinds["archaeon"]));
            Assert.That(facets.GetProperty("total").GetInt64(), Is.EqualTo(kinds.Values.Sum()).And.EqualTo(providers.Values.Sum()));

            var prokaryotes = (await client.GetFromJsonAsync<JsonElement>("/api/sequences?provider=api-facets&kind=prokaryote"))!;
            Assert.That(prokaryotes.GetProperty("items").EnumerateArray().Select(r => r.GetProperty("kind").GetString()),
                Is.EquivalentTo(new[] { "bacterium", "archaeon" }));
            var several = (await client.GetFromJsonAsync<JsonElement>("/api/sequences?provider=api-facets&kind=archaeon,eukaryote"))!;
            Assert.That(several.GetProperty("items").EnumerateArray().Select(r => r.GetProperty("kind").GetString()),
                Is.EquivalentTo(new[] { "archaeon", "eukaryote" }), "several kinds, comma-separated");
        }

        [Test]
        public async Task GenesListTheGeneLayerAndOneGenesWindows()
        {
            var (alice, client) = await NewClientAsync("alice");
            var (bob, _) = await NewClientAsync("bob");
            var genes = new[] { 60, 300, 700 }.Select(aa => "ATG" + Generator.GetRandomDNA(3 * (aa - 1), 40 + aa).Replace("TAA", "TAC")
                .Replace("TAG", "TAC").Replace("TGA", "TGC") + "TAA").ToArray();
            // The second gene sits on the reverse strand, so the record holds its reverse complement.
            var dna = genes[0] + ZCurveGeneProfile.CodingSequence(genes[1], 0, genes[1].Length, reverse: true) + genes[2];
            int a = genes[0].Length, b = a + genes[1].Length;
            var codon = ZCurveCodonProfile.FromRecord(dna, new[] { (0, a, false, 990_000_101), (a, b, true, 990_000_102), (b, dna.Length, false, -1) });
            // What the endpoints serve: the classic 9 numbers per window rebuilt from the stored 27.
            var profile = codon.ToGeneProfile();
            var id = await ThrowawayDatabase.InsertRecordAsync("api-genes", "genes-1", dna.Length, kind: "bacterium");
            var upload = await ThrowawayDatabase.InsertUploadAsync(bob.Id, "genes-bob", dna.Length);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await ProteinFamilies.AddAsync(connection, transaction, [(990_000_101, "test gyrase")]);
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, codon), Is.True);
                await GeneNames.WriteAsync(connection, transaction, id, GeneNames.BvBrc, ["DNA gyrase subunit A", null, "Phage holin"]);
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, upload, codon), Is.True);
                await transaction.CommitAsync();
            }

            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            var listed = list.GetProperty("genes").EnumerateArray().ToList();
            Assert.That((list.GetProperty("geneCount").GetInt32(), list.GetProperty("windowCount").GetInt32()), Is.EqualTo((3, profile.WindowCount)));
            Assert.That(listed.Select(g => g.GetProperty("residues").GetInt32()), Is.EqualTo(new[] { 60, 300, 700 }));
            Assert.That(listed.Select(g => g.TryGetProperty("familyId", out var f) ? f.GetString() : null), Is.EqualTo(new[] { "PGF_990000101", "PGF_990000102", null }));
            Assert.That(listed[0].GetProperty("product").GetString(), Is.EqualTo("test gyrase"));
            Assert.That(listed[1].GetProperty("strand").GetString(), Is.EqualTo("Reverse"));
            Assert.That(list.GetProperty("meanWindow").EnumerateArray().Select(v => v.GetProperty("value").GetDouble()), Is.EqualTo(profile.MeanWindow()).Within(1e-9));
            // Each gene's hydropathy is codon position 2's -(x + y) window mean (numbers 9 and 10 of the stored 27), averaged over its
            // windows; a bacterium also gets the membrane-like cut.
            double Hydropathy(int gene)
            {
                var w = codon.WindowsOf(gene);
                return Enumerable.Range(0, w.Length / 27).Average(k => -(w[27 * k + 9] + w[27 * k + 10]));
            }
            Assert.That(listed.Select(g => g.GetProperty("hydropathy").GetDouble()), Is.EqualTo(Enumerable.Range(0, 3).Select(Hydropathy)).Within(0.0005));
            Assert.That(list.GetProperty("membraneLikeCut").GetDouble(), Is.EqualTo(GeneProfiles.MembraneLikeCut));
            Assert.That(list.GetProperty("membraneRule").GetString(), Is.EqualTo("mean"));
            Assert.That(listed.Select(g => g.GetProperty("membraneScore").GetDouble()), Is.EqualTo(listed.Select(g => g.GetProperty("hydropathy").GetDouble())),
                "a bacterium's membrane score is its hydropathy");
            // Each gene's own name beside its family's product; absent where the provider gave none.
            Assert.That(listed.Select(g => g.TryGetProperty("name", out var n) ? n.GetString() : null),
                Is.EqualTo(new[] { "DNA gyrase subunit A", null, "Phage holin" }));

            var one = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/1"))!;
            Assert.That(one.GetProperty("windowPositions").GetInt32(), Is.EqualTo(120), "300 aa: 5 windows of 120 positions");
            var two = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/2"))!;
            Assert.That(two.GetProperty("gene").GetProperty("name").GetString(), Is.EqualTo("Phage holin"));
            Assert.That(one.GetProperty("windows").EnumerateArray().SelectMany(w => w.EnumerateArray().Select(v => v.GetDouble())),
                Is.EqualTo(profile.WindowsOf(1)).Within(1e-9));

            // The genome path built from the genes: one point per window after a leading zero, genes in order of start, the reverse-strand
            // gene's stretch adding its coding-orientation sums with x and y negated.
            var path = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/path?origin=true"))!;
            var coordinates = path.GetProperty("coordinates").EnumerateArray().Select(v => v.GetDouble()).ToArray();
            var first = path.GetProperty("firstPoint").EnumerateArray().Select(v => v.GetInt32()).ToArray();
            Assert.That((path.GetProperty("startBp").GetInt64(), coordinates.Length), Is.EqualTo((0L, 3 * (profile.WindowCount + 1))), "no origin: from 0");
            Assert.That(path.GetProperty("geneIndex").EnumerateArray().Select(v => v.GetInt32()), Is.EqualTo(new[] { 0, 1, 2 }));
            Assert.That(first, Is.EqualTo(new[] { 0, profile.Genes[0].WindowCount, profile.Genes[0].WindowCount + profile.Genes[1].WindowCount }));
            var expected = GenePath.Build(profile, dna.Length).Points.SelectMany(p => new[] { p.X, p.Y, p.Z }).ToArray();
            Assert.That(coordinates, Is.EqualTo(expected).Within(0.051), "rounded to 0.1 base");
            var reverse = profile.WindowsOf(1);
            double Sum(int axis) => Enumerable.Range(0, profile.Genes[1].WindowCount).Sum(w => 120 * reverse[9 * w + axis]);
            double Step(int axis) => coordinates[3 * first[2] + axis] - coordinates[3 * first[1] + axis];
            Assert.That((Step(0), Step(1), Step(2)), Is.EqualTo((-Sum(0), -Sum(1), Sum(2))).Using<(double, double, double)>(
                (p, q) => Math.Abs(p.Item1 - q.Item1) < 0.2 && Math.Abs(p.Item2 - q.Item2) < 0.2 && Math.Abs(p.Item3 - q.Item3) < 0.2));
            var detail = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}"))!;
            Assert.That(detail.TryGetProperty("originBp", out _), Is.False, "no origin-rotated levels, no origin");

            Assert.That((await client.GetAsync($"/api/sequences/{id}/genes/3")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            Assert.That((await client.GetAsync($"/api/sequences/{upload}/genes")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound), "Bob's upload");
            var none = (await client.GetFromJsonAsync<JsonElement>(
                $"/api/sequences/{await ThrowawayDatabase.InsertRecordAsync("api-genes", "genes-none", 5_000)}/genes"))!;
            Assert.That(none.GetProperty("geneCount").GetInt32(), Is.Zero);
        }

        [Test]
        public async Task EukaryoteGenePathIsDrawnOneSequenceAtATime()
        {
            var (_, client) = await NewClientAsync("alice");
            string Gene(int aa, int seed) => "ATG" + Generator.GetRandomDNA(3 * (aa - 1), seed).Replace("TAA", "TAC").Replace("TAG", "TAC")
                .Replace("TGA", "TGC") + "TAA";
            // Sequence 1's gene starts before sequence 0's second one: joined, the path still goes sequence by sequence.
            var genes = new[] { (0, 1_000, Gene(80, 61)), (0, 9_000, Gene(120, 62)), (1, 500, Gene(200, 63)) };
            var codon = ZCurveCodonProfile.FromCodingSequences(genes.Select(g => (g.Item1, g.Item2, g.Item2 + g.Item3.Length, false, ZCurveGeneProfile.NoFamily, g.Item3)));
            var profile = codon.ToGeneProfile();
            var id = await ThrowawayDatabase.InsertRecordAsync("api-genes", "eukaryote-1", 50_000, kind: "eukaryote");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, codon), Is.True);
                await GeneProfiles.AnnotateLayerAsync(connection, transaction, id, "{\"sequences\": [\"NC_1.1\", \"NC_2.1\"]}");
                await transaction.CommitAsync();
            }

            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            Assert.That(list.GetProperty("sequences").EnumerateArray().Select(s => s.GetString()), Is.EqualTo(new[] { "NC_1.1", "NC_2.1" }));
            Assert.That(list.GetProperty("genes").EnumerateArray().Select(g => g.GetProperty("sequence").GetInt32()), Is.EqualTo(new[] { 0, 0, 1 }));
            Assert.That(list.GetProperty("genes").EnumerateArray().All(g => g.TryGetProperty("hydropathy", out _)), Is.True);
            Assert.That((list.GetProperty("membraneRule").GetString(), list.GetProperty("membraneLikeCut").GetDouble()), Is.EqualTo(("model", 0.0)),
                "eukaryotes: the model on the whole profile, membrane-like from 0");
            var stored = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(list.GetProperty("genes").EnumerateArray().Select(g => g.GetProperty("membraneScore").GetDouble()),
                Is.EqualTo(Enumerable.Range(0, 3).Select(i => GeneProfiles.MembraneScore(stored, i, "model"))).Within(0.0005));

            var joined = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/path"))!;
            Assert.That(joined.GetProperty("geneIndex").EnumerateArray().Select(v => v.GetInt32()), Is.EqualTo(new[] { 0, 1, 2 }));
            Assert.That(joined.TryGetProperty("sequence", out _), Is.False);

            var second = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/path?sequence=1"))!;
            Assert.That(second.GetProperty("geneIndex").EnumerateArray().Select(v => v.GetInt32()), Is.EqualTo(new[] { 2 }));
            Assert.That((second.GetProperty("geneCount").GetInt32(), second.GetProperty("sequence").GetInt32()), Is.EqualTo((1, 1)));
            var expected = GenePath.Build(profile, 50_000, sequence: 1).Points.SelectMany(p => new[] { p.X, p.Y, p.Z }).ToArray();
            Assert.That(second.GetProperty("coordinates").EnumerateArray().Select(v => v.GetDouble()), Is.EqualTo(expected).Within(0.051));
            Assert.That(expected.Length, Is.EqualTo(3 * (profile.Genes[2].WindowCount + 1)), "only sequence 1's gene, from the axes' origin");

            Assert.That((await client.GetAsync($"/api/sequences/{id}/genes/path?sequence=2")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task AGenesMatchInAnotherRecordIsItsReciprocalBestHit()
        {
            var (_, client) = await NewClientAsync("bob");
            var (carol, _) = await NewClientAsync("carol");
            string Gene(int aa, int seed) => "ATG" + Generator.GetRandomDNA(3 * (aa - 1), seed).Replace("TAA", "TAC").Replace("TAG", "TAC")
                .Replace("TGA", "TGC") + "TAA";
            // Every 50th base changed: the relative's copy of each gene, plus a decoy of about the same length as the first.
            string Mutate(string gene) => string.Concat(gene.Select((b, i) => i % 50 == 25 ? (b == 'A' ? 'C' : 'A') : b));
            var genes = new[] { Gene(80, 71), Gene(120, 72), Gene(600, 73) };
            var copies = new[] { Gene(82, 74), Mutate(genes[0]), Mutate(genes[1]), Mutate(genes[2]) };
            ZCurveCodonProfile Profile(string[] dna) => ZCurveCodonProfile.FromCodingSequences(
                dna.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, ZCurveGeneProfile.NoFamily, g)));
            var a = await ThrowawayDatabase.InsertRecordAsync("api-genes", "match-a", 50_000, kind: "eukaryote");
            var b = await ThrowawayDatabase.InsertRecordAsync("api-genes", "match-b", 50_000, kind: "eukaryote");
            var hidden = await ThrowawayDatabase.InsertUploadAsync(carol.Id, "match-hidden", 50_000);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, a, Profile(genes)), Is.True);
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, b, Profile(copies)), Is.True);
                await transaction.CommitAsync();
            }

            var first = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{a}/genes/0/matches?in={b}"))!;
            var matches = first.GetProperty("matches").EnumerateArray().ToList();
            Assert.That(first.GetProperty("compared").GetInt32(), Is.EqualTo(2), "80 aa: the decoy (82 aa) and the copy, not 120 or 600 aa");
            Assert.That(matches.Select(m => m.GetProperty("gene").GetProperty("index").GetInt32()), Is.EqualTo(new[] { 1, 0 }), "the copy first");
            Assert.That(matches.Select(m => m.GetProperty("reciprocal").GetBoolean()), Is.EqualTo(new[] { true, false }),
                "the decoy's best match back is gene 0 too, but gene 0's best is the copy");
            Assert.That(matches[0].GetProperty("score").GetDouble(), Is.GreaterThan(matches[1].GetProperty("score").GetDouble()));

            var longGene = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{a}/genes/2/matches?in={b}&top=1"))!;
            Assert.That(longGene.GetProperty("compared").GetInt32(), Is.EqualTo(1), "600 aa: long genes only");
            Assert.That(longGene.GetProperty("matches")[0].GetProperty("gene").GetProperty("index").GetInt32(), Is.EqualTo(3));

            var paralogs = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{b}/genes/1/matches?in={b}"))!;
            Assert.That(paralogs.GetProperty("matches").EnumerateArray().Select(m => m.GetProperty("gene").GetProperty("index").GetInt32()),
                Is.EqualTo(new[] { 0 }), "within one record the gene itself is left out");

            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/0/matches")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), "no in=");
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/0/matches?in={b}&top=0")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/3/matches?in={b}")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/0/matches?in={hidden}")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound),
                "someone else's upload");

            // Genome-wide: every gene with its copy, the decoy unpaired, and each pair one that /matches flags as reciprocal.
            var pairs = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{a}/genes/pairs?in={b}"))!;
            var paired = pairs.GetProperty("pairs").EnumerateArray()
                .Select(p => (p.GetProperty("gene").GetProperty("index").GetInt32(), p.GetProperty("other").GetProperty("index").GetInt32())).ToList();
            Assert.That(paired, Is.EqualTo(new[] { (0, 1), (1, 2), (2, 3) }));
            Assert.That((pairs.GetProperty("genes").GetInt32(), pairs.GetProperty("otherGenes").GetInt32()), Is.EqualTo((3, 4)));
            foreach (var (gene, other) in paired)
            {
                var top = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{a}/genes/{gene}/matches?in={b}&top=1"))!.GetProperty("matches")[0];
                Assert.That((top.GetProperty("gene").GetProperty("index").GetInt32(), top.GetProperty("reciprocal").GetBoolean()), Is.EqualTo((other, true)));
            }
            var back = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{b}/genes/pairs?in={a}"))!.GetProperty("pairs").EnumerateArray()
                .Select(p => (p.GetProperty("other").GetProperty("index").GetInt32(), p.GetProperty("gene").GetProperty("index").GetInt32()));
            Assert.That(back, Is.EquivalentTo(paired), "the same pairs from either side");

            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/pairs")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), "no in=");
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/pairs?in={a}")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest), "itself");
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/pairs?in={hidden}")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound),
                "someone else's upload");
        }

        [Test]
        public async Task AnUnnamedGenesNeighboursComeFromItsRecordsNearestGenomes()
        {
            var (_, client) = await NewClientAsync("neighbours");
            // One gene per record and a decoy, as the matching test plants them; the query record's genes carry no name and no family.
            string Gene(int aa, int seed) => "ATG" + Generator.GetRandomDNA(3 * (aa - 1), seed).Replace("TAA", "TAC").Replace("TAG", "TAC")
                .Replace("TGA", "TGC") + "TAA";
            string Mutate(string gene) => string.Concat(gene.Select((b, i) => i % 50 == 25 ? (b == 'A' ? 'C' : 'A') : b));
            var query = Gene(600, 81);
            ZCurveCodonProfile Profile(string[] dna) => ZCurveCodonProfile.FromCodingSequences(
                dna.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, ZCurveGeneProfile.NoFamily, g)));

            long a = await ThrowawayDatabase.InsertRecordAsync("api-neighbours", "nb-query", 50_000);
            long near = await ThrowawayDatabase.InsertRecordAsync("api-neighbours", "nb-near", 50_000);
            long far = await ThrowawayDatabase.InsertRecordAsync("api-neighbours", "nb-far", 50_000);
            // a and near share a distinctive dinucleotide signature, so near is a's closest by log rho*; far is nowhere near it.
            var close = Enumerable.Repeat(777_777L, 16).ToArray();
            var distant = Enumerable.Range(0, 16).Select(i => (long)(i * 500_000 + 1)).ToArray();
            foreach (var (id, counts) in new[] { (a, close), (near, close), (far, distant) })
                await ExecuteAsync("update sequence_record set dinucleotide_counts = $1 where id = $2", counts, id);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await GeneProfiles.WriteAsync(connection, transaction, a, Profile([query]));
                await GeneProfiles.WriteAsync(connection, transaction, near, Profile([Gene(610, 82), Mutate(query)]));
                await GeneProfiles.WriteAsync(connection, transaction, far, Profile([Mutate(query)]));
                await GeneNames.WriteAsync(connection, transaction, near, GeneNames.BvBrc, ["a decoy", "capsid protein"]);
                await GeneNames.WriteAsync(connection, transaction, a, GenePrediction.Source, [null]);
                await transaction.CommitAsync();
            }

            var found = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{a}/genes/0/neighbours?relatives=3&top=3"))!;

            Assert.That(found.GetProperty("nameSource").GetString(), Is.EqualTo(GenePrediction.Source), "the queried layer is predicted");
            Assert.That(found.GetProperty("gene").TryGetProperty("name", out _), Is.False, "the queried gene still has no name of its own");
            Assert.That(found.GetProperty("signature").GetString(), Is.EqualTo(SignatureIndex.Description), "no 4-mers, so the genomes come from log rho*");
            var neighbours = found.GetProperty("neighbours").EnumerateArray().ToList();
            Assert.That(neighbours, Is.Not.Empty, "its nearest genomes hold a copy of the gene");
            var best = neighbours[0];
            Assert.That(best.GetProperty("sequence").GetProperty("id").GetInt64(), Is.EqualTo(near), "the nearest genome by signature comes first");
            Assert.That(best.GetProperty("gene").GetProperty("name").GetString(), Is.EqualTo("capsid protein"), "the neighbour's own name");
            Assert.That(best.GetProperty("reciprocal").GetBoolean(), Is.True, "the copy's best match back is this gene");
            Assert.That(best.GetProperty("nameSource").GetString(), Is.EqualTo(GeneNames.BvBrc), "and the neighbour's layer is annotated, not predicted");

            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/0/neighbours?relatives=2")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/0/neighbours?top=0")).StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
            Assert.That((await client.GetAsync($"/api/sequences/{a}/genes/9/neighbours")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task AEukaryotesChromosomesListAndServeTheirOwnLevels()
        {
            var (_, client) = await NewClientAsync("alice");
            var dna = new[] { Generator.GetRandomDNA(140_000, 91), Generator.GetRandomDNA(100_000, 92) };
            var id = await ThrowawayDatabase.InsertRecordAsync("api-chromosomes", "eukaryote-2", 240_000, kind: "eukaryote");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await ChromosomeLevels.InsertAsync(connection, transaction, id,
                    [new("NC_10.1", dna[0].Length, new ZCurveWindowedProfile(dna[0])), new("NC_11.1", dna[1].Length, new ZCurveWindowedProfile(dna[1]))]);
                await transaction.CommitAsync();
            }

            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/chromosomes"))!;
            var chromosomes = list.GetProperty("chromosomes").EnumerateArray().ToList();
            Assert.That(chromosomes.Select(c => (c.GetProperty("index").GetInt32(), c.GetProperty("name").GetString(), c.GetProperty("lengthBp").GetInt64())),
                Is.EqualTo(new[] { (0, "NC_10.1", 140_000L), (1, "NC_11.1", 100_000L) }));
            Assert.That(chromosomes[1].GetProperty("levels").EnumerateArray().Select(l => (l.GetProperty("windowSize").GetInt32(), l.GetProperty("windowCount").GetInt32())),
                Is.EqualTo(new[] { (500, 200), (32_000, 3) }));

            var bytes = await client.GetByteArrayAsync(chromosomes[1].GetProperty("levels")[0].GetProperty("href").GetString());
            var served = ZCurveWindowedProfile.FromBinary(bytes);
            var expected = new ZCurveWindowedProfile(dna[1]);
            Assert.That((served.WindowSize, served.WindowCount), Is.EqualTo((500, 200)));
            Assert.That(served.Windows.Select(w => w.X), Is.EqualTo(expected.Windows.Select(w => w.X)).Within(1e-3));

            Assert.That((await client.GetAsync($"/api/sequences/{id}/chromosomes/2/profile")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            var none = (await client.GetFromJsonAsync<JsonElement>(
                $"/api/sequences/{await ThrowawayDatabase.InsertRecordAsync("api-chromosomes", "virus-1", 5_000)}/chromosomes"))!;
            Assert.That(none.GetProperty("chromosomes").GetArrayLength(), Is.Zero);
        }

        [Test]
        public async Task DetailCarriesLineagesLevelsAndProvenanceButNoOneElsesUpload()
        {
            var (alice, client) = await NewClientAsync("alice");
            var (bob, _) = await NewClientAsync("bob");
            var id = await ThrowawayDatabase.InsertRecordAsync("api-detail", "detail-1", 40_000, kind: "bacterium");
            await ExecuteAsync("update sequence_record set ncbi_taxid = 99999001, tax_genus = 'OldGenus', " +
                "annotations = '{\"bvbrc\": {\"assembly_accession\": \"GCF_999999001.1\"}}' where id = $1", id);
            await ExecuteAsync("insert into taxon (taxid, status, current_taxid, name, tax_superkingdom, tax_genus) " +
                "values (99999001, 'current', 99999001, 'Testus primus', 'Bacteria', 'Testus') on conflict do nothing");
            await ExecuteAsync("insert into gtdb_taxon (assembly_key, gtdb_accession, release, tax_domain, tax_genus) " +
                "values ('999999001.1', 'RS_GCF_999999001.1', 'v232', 'Bacteria', 'Testus_A') on conflict do nothing");
            var fine = new ZCurveWindowedProfile(Generator.GetRandomDNA(40_000, seed: 21));
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await ProfileLevels.InsertAsync(connection, transaction, id, RecordStore.Method, RecordStore.MethodVersion, 1, fine);
                await ProfileLevels.InsertAsync(connection, transaction, id, RecordStore.Method, RecordStore.MethodVersion, 4, fine.Downsample(4, 0));
                await transaction.CommitAsync();
            }
            var theirs = await ThrowawayDatabase.InsertUploadAsync(bob.Id, "detail-bob", 40_000);

            var detail = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}"))!;

            Assert.That(detail.GetProperty("sequence").GetProperty("providerLineage").GetProperty("genus").GetString(), Is.EqualTo("OldGenus"));
            Assert.That(detail.GetProperty("ncbi").GetProperty("lineage").GetProperty("genus").GetString(), Is.EqualTo("Testus"));
            Assert.That(detail.GetProperty("gtdb").GetProperty("lineage").GetProperty("genus").GetString(), Is.EqualTo("Testus_A"));
            Assert.That(detail.GetProperty("annotations").GetProperty("bvbrc").GetProperty("assembly_accession").GetString(), Is.EqualTo("GCF_999999001.1"));
            Assert.That(detail.GetProperty("levels").EnumerateArray().Select(l => (l.GetProperty("windowSize").GetInt32(), l.GetProperty("windowCount").GetInt32())),
                Is.EqualTo(new[] { (500, 80), (2_000, 20) }));
            Assert.That(detail.GetProperty("provenance").GetProperty("url").GetString(), Is.EqualTo("test://detail-1"));
            Assert.That(detail.GetProperty("owned").GetBoolean(), Is.False);
            Assert.That((await client.GetAsync($"/api/sequences/{theirs}")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            Assert.That((await client.GetAsync("/api/sequences/999999999")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task ProfileIsTheStoredLevelAsZcwpBytes()
        {
            var (alice, client) = await NewClientAsync("alice");
            var (bob, _) = await NewClientAsync("bob");
            var mine = await ThrowawayDatabase.InsertUploadAsync(alice.Id, "profile-alice", 30_000);
            var theirs = await ThrowawayDatabase.InsertUploadAsync(bob.Id, "profile-bob", 30_000);
            var fine = new ZCurveWindowedProfile(Generator.GetRandomDNA(30_000, seed: 22));
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await ProfileLevels.InsertAsync(connection, transaction, mine, RecordStore.Method, RecordStore.MethodVersion, 1, fine);
                await ProfileLevels.InsertAsync(connection, transaction, theirs, RecordStore.Method, RecordStore.MethodVersion, 1, fine);
                await ProfileLevels.InsertAsync(connection, transaction, mine, RecordStore.Method, OriginRotation.RotatedVersion(RecordStore.MethodVersion), 4,
                    fine.Downsample(4, 1));
                await transaction.CommitAsync();
            }
            var rotated = await client.GetAsync($"/api/sequences/{mine}/profile?windowSize=2000&origin=true");
            Assert.That(await rotated.Content.ReadAsByteArrayAsync(), Is.EqualTo(fine.Downsample(4, 1).ToHalfPrecision().ToBinary()), "the origin-rotated level");
            Assert.That((await client.GetAsync($"/api/sequences/{mine}/profile?origin=true")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound),
                "no rotated 500 bp level");

            var response = await client.GetAsync($"/api/sequences/{mine}/profile");
            var missingLevel = await client.GetAsync($"/api/sequences/{mine}/profile?windowSize=32000");

            Assert.That(response.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/x-zcwp"));
            // Stored as float16 (ZCWP version 2), served as version 1.
            Assert.That(await response.Content.ReadAsByteArrayAsync(), Is.EqualTo(fine.ToHalfPrecision().ToBinary()));
            Assert.That(missingLevel.StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
            Assert.That(missingLevel.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/problem+json"));
            Assert.That((await client.GetAsync($"/api/sequences/{theirs}/profile")).StatusCode, Is.EqualTo(HttpStatusCode.NotFound));
        }

        [Test]
        public async Task InvalidFiltersAreProblemDetails()
        {
            var (_, client) = await NewClientAsync("alice");

            var rankAlone = await client.GetAsync("/api/sequences?rank=family");
            var unknownRank = await client.GetAsync("/api/sequences?rank=tribe&taxon=X");
            var pageTooBig = await client.GetAsync("/api/sequences?limit=1001");

            foreach (var response in new[] { rankAlone, unknownRank, pageTooBig })
            {
                Assert.That(response.StatusCode, Is.EqualTo(HttpStatusCode.BadRequest));
                Assert.That(response.Content.Headers.ContentType!.MediaType, Is.EqualTo("application/problem+json"));
            }
            var problem = (await rankAlone.Content.ReadFromJsonAsync<JsonElement>())!;
            Assert.That(problem.GetProperty("detail").GetString(), Does.Contain("Rank and taxon filter go together"));
        }
    }
}
