using System.Net;
using System.Net.Http.Json;
using System.Security.Cryptography;
using System.Text;
using System.Text.Json;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// The codon gene layer (W3b, migrations 0026 and 0027), since 0027 the only one: its rows, protein search on it, a job queued for the
    /// dropped classic layer, the score null, and the endpoints that serve the classic 9 numbers rebuilt from the 27.
    /// </summary>
    public class CodonLayerTests
    {
        private static string RandomGene(int codons, int seed) => ProteinSearchTests.RandomGene(codons, seed);

        // A record holding these genes between random flanks, with its gene rows.
        private static async Task<(long Id, string Dna, List<(int Start, int End, bool Reverse, int Family)> Cds)> StoreAsync(string provider,
            string accession, IReadOnlyList<(string Gene, bool Reverse, int Family)> genes)
        {
            var flank = Generator.GetRandomDNA(300, seed: 92);
            var record = new StringBuilder(flank);
            var cds = new List<(int Start, int End, bool Reverse, int Family)>();
            foreach (var (gene, reverse, family) in genes)
            {
                int start = record.Length;
                record.Append(reverse ? QueryProfile.ReverseComplement(gene) : gene);
                cds.Add((start, record.Length, reverse, family));
                record.Append(flank);
            }
            var dna = record.ToString();
            var id = await ThrowawayDatabase.InsertRecordAsync(provider, accession, dna.Length, "bacterium");
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, ZCurveCodonProfile.FromRecord(dna, cds)), Is.True);
            await transaction.CommitAsync();
            return (id, dna, cds);
        }

        [Test]
        public async Task GeneRowsSplitByBucketAndReadBackGeneForGene()
        {
            var genes = new[] { 60, 300, 700 }.Select((aa, i) => (RandomGene(aa, seed: 1_000 + aa), false, 5 + i)).ToList();
            var (id, dna, cds) = await StoreAsync("codon-rows", "rows", genes);
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();

            var buckets = new List<(short Bucket, int Genes, short Version)>();
            await using (var read = new Npgsql.NpgsqlCommand("select bucket, gene_count, format_version from gene_profile_codon where sequence_id = $1 order by bucket", connection))
            {
                read.Parameters.AddWithValue(id);
                await using var reader = await read.ExecuteReaderAsync();
                while (await reader.ReadAsync()) buckets.Add((reader.GetInt16(0), reader.GetInt32(1), reader.GetInt16(2)));
            }
            Assert.That(buckets.Select(b => (b.Bucket, b.Genes)),
                Is.EqualTo(new[] { ((short)0, 1), ((short)GeneProfiles.BucketOf(60), 1), ((short)GeneProfiles.BucketOf(300), 1) }));
            Assert.That(buckets.Select(b => b.Version), Is.All.EqualTo((short)4), "ZCGP v4: one unspliced stretch per gene");

            var stored = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(stored.Genes, Is.EqualTo(ZCurveCodonProfile.FromRecord(dna, cds).Genes), "same genes, families and windows");
            var (classic, codon) = (await GeneProfiles.ReadRebuiltAsync(ThrowawayDatabase.DataSource, id))!.Value;
            Assert.That((classic.Genes, codon.Genes), Is.EqualTo((stored.Genes, stored.Genes)));
            Assert.That(classic.WindowsOf(1), Is.EqualTo(stored.MixedWindowsOf(1)).Within(2e-3), "the classic 9 rebuilt from the 27, kept as float16");
            Assert.That(await GeneProfiles.ReadRebuiltAsync(ThrowawayDatabase.DataSource, -1), Is.Null);

            var (rows, mismatches) = await GeneProfiles.VerifyAsync(ThrowawayDatabase.DataSource);
            Assert.That((rows >= 3, mismatches.Count), Is.EqualTo((true, 0)));
            Assert.That(async () => await GeneProfiles.ClusterAsync(ThrowawayDatabase.DataSource), Throws.Nothing);
        }

        [Test]
        public async Task AProteinQueryFindsItsGene()
        {
            const string provider = "codon-search";
            var genes = Enumerable.Range(0, 6).Select(i => RandomGene(600 + 40 * i, seed: 1_100 + i)).ToArray();
            var (id, _, cds) = await StoreAsync(provider, "genes", genes.Select((g, i) => (g, i % 2 == 1, 60 + i)).ToList());
            var protein = ZCurveGeneProfile.Translate(genes[3]);

            var query = ProteinQuery.FromProtein(protein);
            var result = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, new CatalogueFilter(Provider: provider));

            Assert.That((query.Layer, query.WindowCount, query.Axes.Length),
                Is.EqualTo((GeneLayer.Codon, ZCurveGeneProfile.QueryFromProtein(protein).Length / ZCurveGeneProfile.FeatureCount, query.WindowCount * ZCurveCodonProfile.FeatureCount)));
            Assert.That((result.Hits[0].SequenceId, result.Hits[0].GeneStart, result.Hits[0].Reverse, result.Hits[0].Family),
                Is.EqualTo((id, cds[3].Start, true, 63)), "the gene the protein came from");
            Assert.That(result.Hits[0].Score, Is.GreaterThan(result.Hits[1].Score));
            Assert.That(result.Candidates, Is.EqualTo(6L));
            var stored = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(result.Hits[0].Score, Is.EqualTo(stored.Score(ZCurveCodonProfile.QueryFromProtein(protein), 3)), "the search's score is the library's");
        }

        [Test]
        public async Task AJobQueuedForTheClassicLayerIsReadableButNotRunnable()
        {
            const string provider = "codon-job";
            var gene = RandomGene(640, seed: 1_300);
            var (id, _, _) = await StoreAsync(provider, "job", new[] { (gene, false, 80), (RandomGene(660, seed: 1_301), false, 81) });
            var request = new SearchRequest(SearchKind.Protein, new CatalogueFilter(Provider: provider), 5, GeneticCode: ProteinQuery.StandardCode);
            var protein = ZCurveGeneProfile.Translate(gene);
            var current = ProteinQuery.FromProtein(protein);
            // As a job queued before migration 0027 kept it: the classic 9 numbers per window.
            var old = current with { Axes = ZCurveGeneProfile.QueryFromProtein(protein), Layer = GeneLayer.Classic };

            var codonJob = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, current);
            var classicJob = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, old);
            var codon = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, codonJob))!;
            var classic = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, classicJob))!;

            Assert.That((codon.Layer, classic.Layer), Is.EqualTo((GeneLayer.Codon, GeneLayer.Classic)));
            Assert.That((codon.Axes, classic.Axes), Is.EqualTo((current.Axes, old.Axes)));
            Assert.That(codon.WindowCount, Is.EqualTo(classic.WindowCount));
            var result = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, codon, request.Filter, request.Top);
            Assert.That(result.Hits[0].SequenceId, Is.EqualTo(id));
            Assert.That(async () => await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, classic, request.Filter, request.Top),
                Throws.InvalidOperationException.With.Message.Contains("0027"));
        }

        [Test]
        public async Task TheScoreNullIsBuiltFromCodonQueries()
        {
            var genes = Enumerable.Range(0, 10).Select(i => RandomGene(620, seed: 1_400 + i)).ToArray();
            var (id, _, cds) = await StoreAsync("codon-null", "null", genes.Select((g, i) => (g, false, 8_200_000 + i)).ToList());
            var queries = Enumerable.Range(0, 3).Select(i => new ProteinNullQuery(ProteinQuery.FromProtein(ZCurveGeneProfile.Translate(genes[i])),
                8_200_000 + i, id, cds[i].Start, cds[i].End, false)).ToList();

            var cells = await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, queries);
            var loaded = (await ProteinScoreNull.LoadAsync(ThrowawayDatabase.DataSource))!;

            var cell = cells.Single(c => c.Bucket == GeneProfiles.LongBucket);
            Assert.That(cell.Pairs, Is.GreaterThanOrEqualTo(3 * 9), "each query meets at least the record's 9 genes of other families");
            Assert.That(loaded.Cells.Single(c => c.Bucket == GeneProfiles.LongBucket).Exceed, Is.EqualTo(cell.Exceed));
            await using var versions = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from protein_score_null where method_version = $1");
            versions.Parameters.AddWithValue(ProteinScoreNull.MethodVersion);
            Assert.That((ProteinScoreNull.MethodVersion, await versions.ExecuteScalarAsync()), Is.EqualTo(("3", (long)cells.Count)));

            var protein = ZCurveGeneProfile.Translate(genes[1]);
            var classic = queries[1] with { Query = queries[1].Query with { Axes = ZCurveGeneProfile.QueryFromProtein(protein), Layer = GeneLayer.Classic } };
            Assert.That(async () => await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, [queries[0], classic]), Throws.ArgumentException);
        }

        [Test]
        public void TheNcbiLayerNumbersSequencesInAssemblyOrder()
        {
            var nuclear = new Dictionary<string, int> { ["NC_2"] = 0, ["NC_1"] = 1 };
            var genes = new[] { RandomGene(700, seed: 1_600), RandomGene(90, seed: 1_601), RandomGene(250, seed: 1_602) };
            var kept = new List<NcbiCds>
            {
                new("NC_1", "a", 100, 100 + genes[0].Length + 400, false, genes[0]),
                new("NC_2", "b", 5_000, 5_000 + genes[1].Length, true, genes[1]),
                new("NC_2", "c", 50, 50 + genes[2].Length + 90, false, genes[2]),
            };

            var layer = NcbiGeneLayer.Compute(kept, nuclear, ZCurveGeneProfile.standardCode, new CdsTally(), new byte[32]);

            Assert.That(layer.Genes.Genes.Select(g => (g.Chromosome, g.Start)), Is.EqualTo(new[] { (0, 50), (0, 5_000), (1, 100) }),
                "NC_2 numbered first as in the assembly report");
            Assert.That(layer.Genes.Genes[2].Introns, Is.Not.Zero, "the spliced gene keeps its introns");
            Assert.That(layer.Proteins, Is.EqualTo(new[] { genes[2], genes[1], genes[0] }.Select(g => ZCurveGeneProfile.Translate(g, ZCurveGeneProfile.standardCode))));
            Assert.That(layer.SequenceNames, Is.EqualTo(new[] { "NC_2", "NC_1" }));
        }

        // W3b phase 6: gene windows are the codon layer's (the 9 rebuilt, the 27 beside them), and a search's query windows are served in both
        // shapes, so the hit view can draw one over the other.
        [Test]
        public async Task GeneAndQueryWindowsComeFromTheCodonLayer()
        {
            const string provider = "codon-windows";
            var genes = new[] { RandomGene(120, seed: 1_400), RandomGene(640, seed: 1_401) };
            var (id, _, _) = await StoreAsync(provider, "windows", genes.Select((g, i) => (g, i == 1, 90 + i)).ToList());
            await using var factory = ApiHost.Create();
            var (_, client) = await factory.NewClientAsync("alice");

            var codon = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            static double[] Flat(JsonElement windows) => windows.EnumerateArray().SelectMany(w => w.EnumerateArray().Select(v => v.GetDouble())).ToArray();
            for (int g = 0; g < 2; g++)
            {
                var gene = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/{g}"))!;
                Assert.That(Flat(gene.GetProperty("codonWindows")), Is.EqualTo(codon.WindowsOf(g)).Within(1e-9), $"gene {g}: the stored 27");
                Assert.That(Flat(gene.GetProperty("windows")), Is.EqualTo(codon.ToGeneProfile().WindowsOf(g)).Within(1e-9), $"gene {g}: the 9 rebuilt");
                Assert.That(Flat(gene.GetProperty("windows")), Is.EqualTo(codon.MixedWindowsOf(g)).Within(2e-3), $"gene {g}: as float16");
            }
            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            Assert.That(list.GetProperty("genes").EnumerateArray().Select(g => g.GetProperty("hydropathy").GetDouble()),
                Is.EqualTo(Enumerable.Range(0, 2).Select(g => GeneProfiles.Hydropathy(codon.ToGeneProfile(), g))).Within(0.0005), "hydropathy from the rebuilt numbers");
            // Gene matching on the codon score: the same genes in another record pair one to one.
            var (twin, _, _) = await StoreAsync(provider, "twin", genes.Select((g, i) => (g, i == 1, 90 + i)).ToList());
            for (int g = 0; g < 2; g++)
            {
                var matches = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/{g}/matches?in={twin}&top=1"))!;
                Assert.That(matches.GetProperty("layer").GetString(), Is.EqualTo("codon"));
                var best = matches.GetProperty("matches")[0];
                Assert.That((best.GetProperty("gene").GetProperty("index").GetInt32(), best.GetProperty("reciprocal").GetBoolean(), best.GetProperty("score").GetDouble()),
                    Is.EqualTo((g, true, 1.0)), $"gene {g}");
            }
            var path = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/path"))!;
            Assert.That(path.GetProperty("coordinates").GetArrayLength(), Is.EqualTo(3 * (codon.WindowCount + 1)));

            var protein = ZCurveGeneProfile.Translate(genes[1]).TrimEnd('*');
            var posted = await client.PostAsync($"/api/searches/protein?provider={provider}", new StringContent(protein, Encoding.ASCII, "text/plain"));
            Assert.That(posted.StatusCode, Is.EqualTo(HttpStatusCode.Accepted), await posted.Content.ReadAsStringAsync());
            var search = (await posted.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("id").GetGuid();
            var query = (await client.GetFromJsonAsync<JsonElement>($"/api/searches/{search}/query"))!;
            var features = ZCurveCodonProfile.FeaturesFromProtein(protein);
            Assert.That(Flat(query.GetProperty("codonWindows")), Is.EqualTo(features).Within(1e-9));
            Assert.That(Flat(query.GetProperty("windows")), Is.EqualTo(ZCurveGeneProfile.QueryFromProtein(protein)).Within(1e-9),
                "the 9 rebuilt from the 27 are the classic query's");
        }

        [Test]
        public async Task SameStartGenesReadBackInBucketOrder()
        {
            // A frameshift-like pair, listed short first as a CDS list can list it: the stored layer reads back long first (bucket order),
            // the order gene indices (names, matches) follow.
            var flank = Generator.GetRandomDNA(300, seed: 93);
            var dna = flank + RandomGene(600, seed: 1_500) + flank;
            var cds = new List<(int Start, int End, bool Reverse, int Family)> { (300, 300 + 3 * 200, false, 90), (300, 300 + 3 * 600, false, 91) };
            var id = await ThrowawayDatabase.InsertRecordAsync("codon-ties", "ties", dna.Length, "bacterium");
            var built = ZCurveCodonProfile.FromRecord(dna, cds);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            {
                await using var transaction = await connection.BeginTransactionAsync();
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, built), Is.True);
                await transaction.CommitAsync();
            }

            var stored = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(built.Genes.Select(g => g.End), Is.EqualTo(new[] { 900, 2_100 }), "built in CDS-list order");
            Assert.That(stored.Genes.Select(g => g.End), Is.EqualTo(new[] { 2_100, 900 }), "read back in bucket order");
            Assert.That(stored.Genes.Select(g => g with { FirstWindow = 0 }), Is.EquivalentTo(built.Genes.Select(g => g with { FirstWindow = 0 })));
        }

        private static StoredGeneRecord Stored(long id, string recordId, string dna)
        {
            using var reader = new SequenceFeatureReader(new StringReader(dna));
            while (reader.Read(new char[4096], 0, 4096) > 0) { }
            var (_, dinucleotides) = reader.Finish();
            return new StoredGeneRecord(id, recordId, SHA256.HashData(Encoding.ASCII.GetBytes(dna)), dinucleotides, true, null);
        }
    }
}
