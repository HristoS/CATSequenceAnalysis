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
    /// The codon gene layer beside the classic one (W3b phase 3, migration 0026): its rows, protein search on it, a job keeping its layer,
    /// its score null, and the codon pass's checks that it rebuilds the stored genes and nothing else.
    /// </summary>
    public class CodonLayerTests
    {
        private static string RandomGene(int codons, int seed) => ProteinSearchTests.RandomGene(codons, seed);

        // A record holding these genes between random flanks, with both layers' rows, or only the classic one.
        private static async Task<(long Id, string Dna, List<(int Start, int End, bool Reverse, int Family)> Cds)> StoreAsync(string provider,
            string accession, IReadOnlyList<(string Gene, bool Reverse, int Family)> genes, bool codon = true)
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
            Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, ZCurveGeneProfile.FromRecord(dna, cds)), Is.True);
            if (codon) Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, ZCurveCodonProfile.FromRecord(dna, cds)), Is.True);
            await transaction.CommitAsync();
            return (id, dna, cds);
        }

        [Test]
        public async Task CodonRowsUseTheClassicBucketsAndReadBackGeneForGene()
        {
            var genes = new[] { 60, 300, 700 }.Select((aa, i) => (RandomGene(aa, seed: 1_000 + aa), false, 5 + i)).ToList();
            var (id, _, _) = await StoreAsync("codon-rows", "rows", genes);
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();

            var buckets = new Dictionary<string, List<(short, int, short)>>();
            foreach (var table in new[] { "gene_profile", "gene_profile_codon" })
            {
                buckets[table] = new();
                await using var read = new Npgsql.NpgsqlCommand($"select bucket, gene_count, format_version from {table} where sequence_id = $1 order by bucket", connection);
                read.Parameters.AddWithValue(id);
                await using var reader = await read.ExecuteReaderAsync();
                while (await reader.ReadAsync()) buckets[table].Add((reader.GetInt16(0), reader.GetInt32(1), reader.GetInt16(2)));
            }
            Assert.That(buckets["gene_profile_codon"].Select(b => (b.Item1, b.Item2)), Is.EqualTo(buckets["gene_profile"].Select(b => (b.Item1, b.Item2))));
            Assert.That(buckets["gene_profile_codon"].Select(b => b.Item3), Is.All.EqualTo((short)4), "ZCGP v4: one unspliced stretch per gene");

            var classic = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            var codon = (await GeneProfiles.ReadCodonAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(codon.Genes, Is.EqualTo(classic.Genes), "same genes, families and windows in both layers");

            var (rows, mismatches) = await GeneProfiles.VerifyAsync(ThrowawayDatabase.DataSource, layer: GeneLayer.Codon);
            Assert.That((rows >= 3, mismatches.Count), Is.EqualTo((true, 0)));
            Assert.That(async () => await GeneProfiles.ClusterAsync(ThrowawayDatabase.DataSource, GeneLayer.Codon), Throws.Nothing);
        }

        [Test]
        public async Task ACodonQueryFindsItsGeneAndReadsOnlyTheCodonLayer()
        {
            const string provider = "codon-search";
            var genes = Enumerable.Range(0, 6).Select(i => RandomGene(600 + 40 * i, seed: 1_100 + i)).ToArray();
            var (id, _, cds) = await StoreAsync(provider, "both", genes.Select((g, i) => (g, i % 2 == 1, 60 + i)).ToList());
            var (classicOnly, _, _) = await StoreAsync(provider, "classic-only", new[] { (RandomGene(650, seed: 1_200), false, 70) }, codon: false);
            var filter = new CatalogueFilter(Provider: provider);
            var protein = ZCurveGeneProfile.Translate(genes[3]);

            var query = ProteinQuery.FromProtein(protein, layer: GeneLayer.Codon);
            var codon = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter);
            var classic = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, ProteinQuery.FromProtein(protein), filter);

            Assert.That((query.WindowCount, query.Axes.Length), Is.EqualTo((ProteinQuery.FromProtein(protein).WindowCount, query.WindowCount * ZCurveCodonProfile.FeatureCount)));
            Assert.That((codon.Hits[0].SequenceId, codon.Hits[0].GeneStart, codon.Hits[0].Reverse, codon.Hits[0].Family),
                Is.EqualTo((id, cds[3].Start, true, 63)), "the gene the protein came from");
            Assert.That(codon.Hits[0].Score, Is.GreaterThan(codon.Hits[1].Score));
            Assert.That(codon.Candidates, Is.EqualTo(6L), "the record without codon rows isn't read");
            Assert.That(classic.Candidates, Is.EqualTo(7L));
            Assert.That(classic.Hits.Any(h => h.SequenceId == classicOnly), Is.True);
            var storedCodon = (await GeneProfiles.ReadCodonAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That(codon.Hits[0].Score, Is.EqualTo(storedCodon.Score(ZCurveCodonProfile.QueryFromProtein(protein), 3)), "the search's score is the library's");
        }

        [Test]
        public async Task AProteinJobKeepsTheLayerItWasBuiltFor()
        {
            const string provider = "codon-job";
            var gene = RandomGene(640, seed: 1_300);
            var (id, _, _) = await StoreAsync(provider, "job", new[] { (gene, false, 80), (RandomGene(660, seed: 1_301), false, 81) });
            var request = new SearchRequest(SearchKind.Protein, new CatalogueFilter(Provider: provider), 5, GeneticCode: ProteinQuery.StandardCode);
            var protein = ZCurveGeneProfile.Translate(gene);

            var codonJob = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, ProteinQuery.FromProtein(protein, layer: GeneLayer.Codon));
            var classicJob = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, ProteinQuery.FromProtein(protein));
            var codon = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, codonJob))!;
            var classic = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, classicJob))!;

            Assert.That((codon.Layer, classic.Layer), Is.EqualTo((GeneLayer.Codon, GeneLayer.Classic)));
            Assert.That(codon.Axes, Is.EqualTo(ProteinQuery.FromProtein(protein, layer: GeneLayer.Codon).Axes));
            Assert.That(codon.WindowCount, Is.EqualTo(classic.WindowCount));
            var result = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, codon, request.Filter, request.Top);
            Assert.That(result.Hits[0].SequenceId, Is.EqualTo(id));
            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, codonJob, result), Is.True);

            await using var stored = ThrowawayDatabase.DataSource.CreateCommand("select gene_layer from search_run where public_id = any($1) order by gene_layer");
            stored.Parameters.AddWithValue(new[] { codonJob, classicJob });
            var layers = new List<string>();
            await using (var reader = await stored.ExecuteReaderAsync())
                while (await reader.ReadAsync()) layers.Add(reader.GetString(0));
            Assert.That(layers, Is.EqualTo(new[] { "classic", "codon" }));
        }

        [Test]
        public async Task TheCodonLayerHasItsOwnScoreNull()
        {
            var genes = Enumerable.Range(0, 10).Select(i => RandomGene(620, seed: 1_400 + i)).ToArray();
            var (id, _, cds) = await StoreAsync("codon-null", "null", genes.Select((g, i) => (g, false, 8_200_000 + i)).ToList());
            var queries = Enumerable.Range(0, 3).Select(i => new ProteinNullQuery(ProteinQuery.FromProtein(ZCurveGeneProfile.Translate(genes[i]), layer: GeneLayer.Codon),
                8_200_000 + i, id, cds[i].Start, cds[i].End, false)).ToList();

            var cells = await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, queries);
            var loaded = (await ProteinScoreNull.LoadAsync(ThrowawayDatabase.DataSource, GeneLayer.Codon))!;

            var cell = cells.Single(c => c.Bucket == GeneProfiles.LongBucket);
            Assert.That(cell.Pairs, Is.GreaterThanOrEqualTo(3 * 9), "each query meets at least the record's 9 genes of other families");
            Assert.That(loaded.Cells.Single(c => c.Bucket == GeneProfiles.LongBucket).Exceed, Is.EqualTo(cell.Exceed));
            await using var versions = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from protein_score_null where method_version = $1");
            versions.Parameters.AddWithValue(ProteinScoreNull.CodonMethodVersion);
            Assert.That(await versions.ExecuteScalarAsync(), Is.EqualTo((long)cells.Count));
            Assert.That(ProteinScoreNull.MethodVersionOf(GeneLayer.Classic), Is.EqualTo(ProteinScoreNull.MethodVersion), "the classic null is untouched");

            var mixed = queries.Take(1).Append(queries[1] with { Query = ProteinQuery.FromProtein(ZCurveGeneProfile.Translate(genes[1])) }).ToList();
            Assert.That(async () => await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, mixed), Throws.ArgumentException);
        }

        [Test]
        public void TheCodonPassRebuildsTheStoredGenesOrRecordsWhyNot()
        {
            var gene = RandomGene(600, seed: 1_500);
            var other = RandomGene(120, seed: 1_501);
            var flank = Generator.GetRandomDNA(1_000, 1_502);
            var dna = flank + gene + flank + QueryProfile.ReverseComplement(other) + flank;
            var cds = new[]
            {
                new BvBrcCds("REC1", 1_000, 1_000 + gene.Length, false, "PGF_00000042", "kept"),
                new BvBrcCds("REC1", 2_000 + gene.Length, 2_000 + gene.Length + other.Length, true, null, null),
                new BvBrcCds("REC1", dna.Length - 10, dna.Length + 20, false, null, null),
            };
            // The classic layer as the S7.R pass stored it, with a family BV-BRC has since changed for the first gene.
            var classic = ZCurveGeneProfile.FromRecord(dna, new[] { (1_000, 1_000 + gene.Length, false, 7), (2_000 + gene.Length, 2_000 + gene.Length + other.Length, true, ZCurveGeneProfile.NoFamily) });
            var shifted = ZCurveGeneProfile.FromRecord(dna, new[] { (1_003, 1_000 + gene.Length, false, 7) });
            var changed = Generator.GetRandomDNA(3_000, 1_503);
            var stored = new[] { Stored(1, "REC1", dna), Stored(2, "MOVED", dna), Stored(3, "CHANGED", changed), Stored(4, "GONE", "ACGT") };
            var download = $">accn|REC1\n{dna}\n>accn|MOVED\n{dna}\n>accn|CHANGED\n{changed[..2999]}{(changed[^1] == 'A' ? 'C' : 'A')}\n";
            var listed = cds.Concat(cds.Select(c => c with { Accession = "MOVED" })).ToList();

            var results = CodonBackfill.Compute(new StringReader(download), stored, listed,
                new Dictionary<long, ZCurveGeneProfile> { [1] = classic, [2] = shifted }).ToDictionary(r => r.SequenceId);

            Assert.That(results[1].Status, Is.EqualTo(GeneCodonPass.Done));
            Assert.That(results[1].Genes!.Genes, Is.EqualTo(classic.Genes), "same genes, and the stored families (7, not BV-BRC's 42 now)");
            Assert.That(results[1].Proteins, Is.EqualTo(new[] { ZCurveGeneProfile.Translate(gene), ZCurveGeneProfile.Translate(other) }));
            Assert.That(results[2].Status, Is.EqualTo(GeneCodonPass.GenesDiffer));
            Assert.That(results[2].Detail, Does.Contain("1 stored genes, 2 rebuilt").And.Contain("gene 1"));
            Assert.That((results[2].Genes, results[3].Status, results[4].Status),
                Is.EqualTo(((ZCurveCodonProfile?)null, GeneCodonPass.Mismatch, GeneCodonPass.Missing)));
        }

        [Test]
        public void TheNcbiCodonLayerNumbersSequencesAsTheClassicOne()
        {
            var nuclear = new Dictionary<string, int> { ["NC_2"] = 0, ["NC_1"] = 1 };
            var genes = new[] { RandomGene(700, seed: 1_600), RandomGene(90, seed: 1_601), RandomGene(250, seed: 1_602) };
            var kept = new List<NcbiCds>
            {
                new("NC_1", "a", 100, 100 + genes[0].Length + 400, false, genes[0]),
                new("NC_2", "b", 5_000, 5_000 + genes[1].Length, true, genes[1]),
                new("NC_2", "c", 50, 50 + genes[2].Length + 90, false, genes[2]),
            };

            var classic = NcbiGeneLayer.Compute(kept, nuclear, ZCurveGeneProfile.standardCode, new CdsTally(), new byte[32]);
            var (codon, proteins) = NcbiGeneLayer.ComputeCodon(kept, nuclear, ZCurveGeneProfile.standardCode);

            Assert.That(codon.Genes, Is.EqualTo(classic.Genes.Genes), "spliced genes, NC_2 numbered first as in the assembly report");
            Assert.That(codon.Genes.Select(g => g.Chromosome), Is.EqualTo(new[] { 0, 0, 1 }));
            Assert.That(proteins, Is.EqualTo(classic.Proteins));
            Assert.That(CodonBackfill.Difference(classic.Genes.Genes, codon.Genes), Is.Null);
        }

        // W3b phase 6: gene windows come from the codon layer when a record has it (the 9 rebuilt, the 27 beside them), and a codon search's
        // query windows are served in both shapes, so the hit view can draw one over the other.
        [Test]
        public async Task GeneAndQueryWindowsComeFromTheCodonLayer()
        {
            const string provider = "codon-windows";
            var genes = new[] { RandomGene(120, seed: 1_400), RandomGene(640, seed: 1_401) };
            var (id, _, _) = await StoreAsync(provider, "windows", genes.Select((g, i) => (g, i == 1, 90 + i)).ToList());
            var (classicOnly, _, _) = await StoreAsync(provider, "classic", new[] { (RandomGene(300, seed: 1_402), false, 92) }, codon: false);
            await using var factory = ApiHost.Create(proteinLayer: "codon");
            var (_, client) = await factory.NewClientAsync("alice");

            var classic = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            var codon = (await GeneProfiles.ReadCodonAsync(ThrowawayDatabase.DataSource, id))!;
            static double[] Flat(JsonElement windows) => windows.EnumerateArray().SelectMany(w => w.EnumerateArray().Select(v => v.GetDouble())).ToArray();
            for (int g = 0; g < 2; g++)
            {
                var gene = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/{g}"))!;
                Assert.That(Flat(gene.GetProperty("codonWindows")), Is.EqualTo(codon.WindowsOf(g)).Within(1e-9), $"gene {g}: the stored 27");
                Assert.That(Flat(gene.GetProperty("windows")), Is.EqualTo(codon.MixedWindowsOf(g)).Within(2e-3), $"gene {g}: the 9 rebuilt (float16)");
                Assert.That(Flat(gene.GetProperty("windows")), Is.EqualTo(classic.WindowsOf(g)).Within(0.05), $"gene {g}: close to the classic rows");
            }
            var plain = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{classicOnly}/genes/0"))!;
            Assert.That(plain.TryGetProperty("codonWindows", out _), Is.False, "no codon layer: classic windows only");
            Assert.That(Flat(plain.GetProperty("windows")), Is.EqualTo((await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, classicOnly))!.WindowsOf(0)).Within(1e-9));
            var list = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes"))!;
            Assert.That(list.GetProperty("genes").EnumerateArray().Select(g => g.GetProperty("hydropathy").GetDouble()),
                Is.EqualTo(Enumerable.Range(0, 2).Select(g => GeneProfiles.Hydropathy(codon.ToGeneProfile(), g))).Within(0.0005), "hydropathy from the rebuilt numbers");
            // Gene matching on the codon score when both records have the layer: the same genes in another record pair one to one.
            var (twin, _, _) = await StoreAsync(provider, "twin", genes.Select((g, i) => (g, i == 1, 90 + i)).ToList());
            for (int g = 0; g < 2; g++)
            {
                var matches = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/{g}/matches?in={twin}&top=1"))!;
                Assert.That(matches.GetProperty("layer").GetString(), Is.EqualTo("codon"));
                var best = matches.GetProperty("matches")[0];
                Assert.That((best.GetProperty("gene").GetProperty("index").GetInt32(), best.GetProperty("reciprocal").GetBoolean(), best.GetProperty("score").GetDouble()),
                    Is.EqualTo((g, true, 1.0)), $"gene {g}");
            }
            var mixed = (await client.GetFromJsonAsync<JsonElement>($"/api/sequences/{id}/genes/0/matches?in={classicOnly}"))!;
            Assert.That(mixed.GetProperty("layer").GetString(), Is.EqualTo("classic"), "one side without the codon layer");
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
        public async Task SameStartGenesInTwoBucketsAreTheSameGenes()
        {
            // A frameshift-like pair, listed short first as a CDS list can list it: a stored layer reads back long first (bucket order).
            var flank = Generator.GetRandomDNA(300, seed: 93);
            var dna = flank + RandomGene(600, seed: 1_500) + flank;
            var cds = new List<(int Start, int End, bool Reverse, int Family)> { (300, 300 + 3 * 200, false, 90), (300, 300 + 3 * 600, false, 91) };
            var id = await ThrowawayDatabase.InsertRecordAsync("codon-ties", "ties", dna.Length, "bacterium");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            {
                await using var transaction = await connection.BeginTransactionAsync();
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, ZCurveGeneProfile.FromRecord(dna, cds)), Is.True);
                Assert.That(await GeneProfiles.WriteAsync(connection, transaction, id, ZCurveCodonProfile.FromRecord(dna, cds)), Is.True);
                await transaction.CommitAsync();
            }

            var classic = (await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!;
            var codon = (await GeneProfiles.ReadCodonAsync(ThrowawayDatabase.DataSource, id))!;
            var rebuilt = ZCurveCodonProfile.FromRecord(dna, cds);

            Assert.That(rebuilt.Genes.Select(g => g.End), Is.EqualTo(new[] { 900, 2_100 }), "built in CDS-list order");
            Assert.That(classic.Genes.Select(g => g.End), Is.EqualTo(new[] { 2_100, 900 }), "read back in bucket order");
            Assert.That(CodonBackfill.Difference(classic.Genes, rebuilt.Genes), Is.Null);
            Assert.That(codon.Genes, Is.EqualTo(classic.Genes), "the codon rows read back in the classic rows' order");
            Assert.That(CodonBackfill.Difference(classic.Genes, rebuilt.Genes.Take(1).ToList()), Is.Not.Null);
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
