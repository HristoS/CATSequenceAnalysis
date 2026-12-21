using System.Net;
using System.Net.Http.Json;
using System.Text;
using System.Text.Json;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>Protein search on the residue gene layer (L41 phase 3c): queries, jobs, scoring, the null and the API's layer setting.</summary>
    public class ResidueSearchTests
    {
        private const string provider = "residue-search";

        private static string RandomGene(int codons, int seed)
        {
            var random = new Random(seed);
            var sense = Enumerable.Range(0, 64).Where(c => ZCurveGeneProfile.standardCode[c] != '*').ToArray();
            const string bases = "TCAG";
            var gene = new StringBuilder("ATG");
            for (int i = 0; i < codons; i++)
            {
                int c = sense[random.Next(sense.Length)];
                gene.Append(bases[c / 16]).Append(bases[c / 4 % 4]).Append(bases[c % 4]);
            }
            return gene.Append("TAA").ToString();
        }

        // A record of `genes`, each its own family, written as the gene passes write it: both layers.
        private static async Task<(long Id, string[] Genes)> StoreAsync(string accession, int count, int seed, int family)
        {
            var genes = Enumerable.Range(0, count).Select(i => RandomGene(i % 2 == 0 ? 640 : 180, seed + i)).ToArray();
            var flank = Generator.GetRandomDNA(200, seed);
            var dna = new StringBuilder(flank);
            var places = new List<PlacedCds>();
            foreach (var (gene, i) in genes.Select((g, i) => (g, i)))
            {
                places.Add(new PlacedCds(dna.Length, dna.Length + gene.Length, false, family + i, null));
                dna.Append(gene).Append(flank);
            }
            var layer = RecordGeneLayer.FromRecord(dna.ToString(), places, ZCurveGeneProfile.standardCode);
            long id = await ThrowawayDatabase.InsertRecordAsync(provider, accession, dna.Length, "bacterium");
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await RecordGeneLayer.WriteAsync(connection, transaction, id, layer, GeneNames.BvBrc);
            await transaction.CommitAsync();
            return (id, genes);
        }

        [Test]
        public async Task AResidueQueryFindsItsOwnGeneWithTheLibrarysScore()
        {
            var (id, genes) = await StoreAsync("RS000001", 6, 400, 9_100);
            var stored = (await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!;
            for (int g = 0; g < genes.Length; g++)
            {
                var protein = ZCurveGeneProfile.Translate(genes[g]);
                var query = ProteinQuery.FromProtein(protein, layer: GeneLayer.Residue);
                Assert.That((query.Layer, query.Axes.Length), Is.EqualTo((GeneLayer.Residue, query.WindowCount * ZCurveResidueProfile.FeatureCount)));
                var result = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, new CatalogueFilter(Provider: provider), top: 1);
                var hit = result.Hits.Single();
                int index = Enumerable.Range(0, stored.Genes.Count).Single(i => stored.Genes[i].Start == hit.GeneStart);
                Assert.That(stored.Genes[index].Family, Is.EqualTo(9_100 + g), $"gene {g} finds itself");
                Assert.That(hit.Score, Is.EqualTo(stored.Score(ZCurveResidueProfile.QueryFromProtein(protein), index)), "the search's score is the library's");

                var codon = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, ProteinQuery.FromProtein(protein),
                    new CatalogueFilter(Provider: provider), top: 1);
                Assert.That(codon.Hits.Single().Family, Is.EqualTo(9_100 + g), "the codon layer still searches as before");
            }
        }

        [Test]
        public async Task AJobKeepsItsResidueQuery()
        {
            var protein = ZCurveGeneProfile.Translate(RandomGene(300, 410));
            var query = ProteinQuery.FromProtein(protein, layer: GeneLayer.Residue);
            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource,
                new SearchRequest(SearchKind.Protein, new CatalogueFilter(Provider: provider), 5, GeneticCode: query.GeneticCode), query);
            var kept = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That((kept.Layer, kept.LengthAa, kept.WindowCount), Is.EqualTo((GeneLayer.Residue, query.LengthAa, query.WindowCount)));
            Assert.That(kept.Axes, Is.EqualTo(query.Axes));
            Assert.That(kept.CodonAxes(), Is.EqualTo(ProteinQuery.FromProtein(protein).Axes), "the 27 lead each window");
        }

        [Test]
        public async Task TheResidueNullIsBuiltAndLoadedApartFromTheCodonOne()
        {
            var (id, genes) = await StoreAsync("RS000002", 8, 420, 9_200);
            var stored = (await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!;
            ProteinNullQuery Query(int g, GeneLayer layer)
            {
                var gene = stored.Genes.Single(x => x.Family == 9_200 + g);
                return new ProteinNullQuery(ProteinQuery.FromProtein(ZCurveGeneProfile.Translate(genes[g]), layer: layer), 9_200 + g, id, gene.Start, gene.End, gene.Reverse);
            }

            var queries = Enumerable.Range(0, 4).Select(g => Query(g, GeneLayer.Residue)).ToList();
            var cells = await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, queries);
            Assert.That(cells, Is.Not.Empty);
            var loaded = (await ProteinScoreNull.LoadAsync(ThrowawayDatabase.DataSource, GeneLayer.Residue))!;
            Assert.That(loaded.Cells.Select(c => c.Pairs), Is.EquivalentTo(cells.Select(c => c.Pairs)));
            await using (var versions = ThrowawayDatabase.DataSource.CreateCommand("select count(*) from protein_score_null where method_version = '7'"))
                Assert.That(await versions.ExecuteScalarAsync(), Is.EqualTo((long)cells.Count));
            Assert.That(ProteinScoreNull.MethodVersionOf(GeneLayer.Residue), Is.EqualTo("7"), "the mixed layout's score on the grid from -25");
            Assert.That(cells.Max(c => c.Exceed.Distinct().Count()), Is.GreaterThan(10), "residue scores spread over the grid, not all in one cell");
            Assert.That(async () => await ProteinScoreNull.BuildAsync(ThrowawayDatabase.DataSource, [queries[0], Query(1, GeneLayer.Codon)]),
                Throws.ArgumentException, "one layer per null");
        }

        [Test]
        public async Task TheApiBuildsProteinSearchesForTheConfiguredLayer()
        {
            await using var factory = ApiHost.Create(proteinLayer: GeneLayer.Residue);
            var (_, client) = await factory.NewClientAsync("residue-layer");
            var protein = ZCurveGeneProfile.Translate(RandomGene(260, 430));
            var posted = await client.PostAsync($"/api/searches/protein?provider={provider}", new StringContent(protein, Encoding.ASCII, "text/plain"));
            Assert.That(posted.StatusCode, Is.EqualTo(HttpStatusCode.Accepted), await posted.Content.ReadAsStringAsync());
            var search = (await posted.Content.ReadFromJsonAsync<JsonElement>()).GetProperty("id").GetGuid();

            var kept = (await SearchLog.ProteinQueryAsync(ThrowawayDatabase.DataSource, search))!;
            Assert.That(kept.Layer, Is.EqualTo(GeneLayer.Residue));
            var query = (await client.GetFromJsonAsync<JsonElement>($"/api/searches/{search}/query"))!;
            var codonWindows = query.GetProperty("codonWindows").EnumerateArray().SelectMany(w => w.EnumerateArray().Select(v => v.GetDouble())).ToArray();
            Assert.That(codonWindows, Is.EqualTo(ZCurveCodonProfile.FeaturesFromProtein(protein)).Within(1e-9), "the 27 of each window");
        }
    }
}
