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
        private static async Task<(long Id, string[] Genes)> StoreAsync(string accession, int count, int seed, int family, string provider = provider, int shortCodons = 180)
        {
            var genes = Enumerable.Range(0, count).Select(i => RandomGene(i % 2 == 0 ? 640 : shortCodons, seed + i)).ToArray();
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

        // The library's own shifted score of a stored gene, by a path the search doesn't take: from the profile, not from the row's bytes.
        private static double ShiftedScore(string protein, ZCurveResidueProfile stored, int gene)
        {
            var atShifts = ShiftedGeneScore.AtShifts(protein, ShiftedGeneScore.Range);
            var windows = ZCurveResidueProfile.QueryFromFeatures(stored.WindowsOf(gene));
            int common = ShiftedGeneScore.CommonWindows(atShifts[ShiftedGeneScore.Range], windows);
            var scorer = new ShiftedGeneScore(ShiftedGeneScore.Range, common);
            scorer.Measure(atShifts, windows, common);
            return scorer.Score(ShiftedGeneScore.PerResidue, ShiftedGeneScore.StartCost, ShiftedGeneScore.RangeFor(protein.Length));
        }

        [Test]
        public async Task AProteinUnderAHundredResiduesSlidesItsWindowsOnlyTenResidues()
        {
            Assert.That((ShiftedGeneScore.RangeFor(50), ShiftedGeneScore.RangeFor(99), ShiftedGeneScore.RangeFor(100), ShiftedGeneScore.RangeFor(640)),
                Is.EqualTo((ShiftedGeneScore.ShortRange, ShiftedGeneScore.ShortRange, ShiftedGeneScore.Range, ShiftedGeneScore.Range)));

            const string own = "residue-short-range";
            var (id, genes) = await StoreAsync("RS000050", 4, 470, 9_500, own, shortCodons: 60);
            var stored = (await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!;
            var protein = ZCurveGeneProfile.Translate(genes[1]);
            Assert.That(protein.Length, Is.InRange(ZCurveGeneProfile.MinResidues, 99));
            var query = ProteinQuery.FromProtein(protein, layer: GeneLayer.Residue);
            var result = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, new CatalogueFilter(Provider: own), protein: protein);

            int gene = Enumerable.Range(0, stored.Genes.Count).Single(i => stored.Genes[i].Family == 9_501);
            Assert.That(result.Hits[0].Family, Is.EqualTo(9_501));
            Assert.That(result.Hits[0].Score, Is.EqualTo(ShiftedScore(protein, stored, gene)), "the search's score is the library's, at the short range");

            // Every other stored gene of this length is scored at the short range too, so no window can have been slid off the protein for any of them.
            var wide = ShiftedGeneScore.AtShifts(protein, ShiftedGeneScore.Range);
            var scorer = new ShiftedGeneScore(ShiftedGeneScore.Range, query.WindowCount);
            foreach (var hit in result.Hits)
            {
                int g = Enumerable.Range(0, stored.Genes.Count).Single(i => stored.Genes[i].Family == hit.Family);
                var windows = ZCurveResidueProfile.QueryFromFeatures(stored.WindowsOf(g));
                int common = ShiftedGeneScore.CommonWindows(wide[ShiftedGeneScore.Range], windows);
                if (common == 0) continue;
                scorer.Measure(wide, windows, common);
                Assert.That(hit.Score, Is.LessThanOrEqualTo(scorer.Score() + 1e-12), "the short range can only lower a score");
            }
        }

        [Test]
        public async Task WithItsLettersAQueryForgivesAMovedStart()
        {
            const string own = "residue-shifted";
            var (id, genes) = await StoreAsync("RS000010", 6, 440, 9_300, own);
            var stored = (await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!;
            // Gene 0 (641 aa) as another annotation might call it, 20 residues further on.
            var protein = ZCurveGeneProfile.Translate(genes[0])[20..];
            var query = ProteinQuery.FromProtein(protein, layer: GeneLayer.Residue);
            var filter = new CatalogueFilter(Provider: own);

            var plain = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter);
            var shifted = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, protein: protein);
            // As a request body may carry them: lower case, Windows line ends, a stop.
            var asSent = await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, protein: protein.ToLowerInvariant().Insert(60, "\r\n") + "*\r\n");

            int gene = Enumerable.Range(0, stored.Genes.Count).Single(i => stored.Genes[i].Family == 9_300);
            var before = plain.Hits.Single(h => h.Family == 9_300).Score;
            Assert.That(shifted.Hits[0].Family, Is.EqualTo(9_300));
            Assert.That(shifted.Hits[0].Score, Is.EqualTo(ShiftedScore(protein, stored, gene)), "the search's score is the library's");
            Assert.That(shifted.Hits[0].Score, Is.GreaterThan(before + 0.5), "the start 20 residues on no longer costs it");
            Assert.That(asSent.Hits, Is.EqualTo(shifted.Hits));
            Assert.That(async () => await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, protein: protein[1..]), Throws.ArgumentException);

            var codon = ProteinQuery.FromProtein(protein);
            Assert.That((await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, codon, filter, protein: protein)).Hits,
                Is.EqualTo((await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, codon, filter)).Hits), "the codon layer has no shifts");
        }

        [Test]
        public async Task OnlyTheBestTwoHundredOfTheWholeSearchAreScoredAgain()
        {
            // 320 genes of 181 aa over four records, so several workers each hold part of the best 200.
            const string own = "residue-shortlist";
            string? protein = null;
            for (int r = 0; r < 4; r++)
            {
                var (_, genes) = await StoreAsync($"RS00002{r}", 160, 10_000 + 1_000 * r, 20_000 + 1_000 * r, own);
                protein ??= ZCurveGeneProfile.Translate(genes[1]);
            }
            var query = ProteinQuery.FromProtein(protein!, layer: GeneLayer.Residue);
            var filter = new CatalogueFilter(Provider: own);
            var plain = (await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, top: 1_000)).Hits;
            var shifted = (await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, top: 1_000, protein: protein)).Hits;
            Assert.That((plain.Count, shifted.Count), Is.EqualTo((320, 320)));

            var scoreOf = shifted.ToDictionary(h => h.Family, h => h.Score);
            Assert.That(plain.Skip(ShiftedGeneScore.RescoreTop).All(h => scoreOf[h.Family] == h.Score), Is.True, "past the shortlist nothing moves");
            Assert.That(plain.Take(ShiftedGeneScore.RescoreTop).All(h => scoreOf[h.Family] >= h.Score), Is.True, "a rescored gene can only rise");
            Assert.That(plain.Take(ShiftedGeneScore.RescoreTop).Count(h => scoreOf[h.Family] > h.Score), Is.GreaterThan(150), "unrelated genes rise too, which is why the null is its own");
            Assert.That(shifted.Select(h => h.Score), Is.Ordered.Descending);
            var top = (await ProteinSearch.SearchAsync(ThrowawayDatabase.DataSource, query, filter, top: 20, protein: protein)).Hits;
            Assert.That(top.Select(h => h.Family), Is.EqualTo(shifted.Take(20).Select(h => h.Family)), "the answer doesn't depend on how many are asked for");
        }

        [Test]
        public async Task TheNullOfShiftedScoresIsItsOwnVersionAndIsWhatAShiftedSearchReads()
        {
            const string own = "residue-shifted-null";
            var (id, genes) = await StoreAsync("RS000030", 8, 460, 9_400, own);
            var stored = (await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!;
            ProteinNullQuery Query(int g, GeneLayer layer = GeneLayer.Residue, bool letters = true)
            {
                var gene = stored.Genes.Single(x => x.Family == 9_400 + g);
                var protein = ZCurveGeneProfile.Translate(genes[g]);
                return new ProteinNullQuery(ProteinQuery.FromProtein(protein, layer: layer), 9_400 + g, id, gene.Start, gene.End, gene.Reverse, letters ? protein : null);
            }
            var dataSource = ThrowawayDatabase.DataSource;
            var queries = new[] { Query(0), Query(1) };   // one long gene, one short: a bucket each
            var plain = await ProteinScoreNull.BuildAsync(dataSource, queries);
            var shifted = await ProteinScoreNull.BuildAsync(dataSource, queries, shifted: true);

            Assert.That(shifted.Select(c => (c.Bucket, c.Pairs)), Is.EqualTo(plain.Select(c => (c.Bucket, c.Pairs))), "the same pairs");
            foreach (var (before, after) in plain.Zip(shifted))
            {
                Assert.That(before.Exceed.Zip(after.Exceed).All(e => e.Second >= e.First), Is.True, "shifts only raise a score");
                Assert.That(after.Exceed, Is.Not.EqualTo(before.Exceed));
            }

            // The short query's cell again, gene by gene from the profiles, over every public record the fixtures stored.
            var ids = new List<long>();
            await using (var command = dataSource.CreateCommand("select distinct g.sequence_id from gene_profile_residue g join sequence_record r on r.id = g.sequence_id " +
                "join sequence_source s on s.id = r.source_id where s.owner_id is null"))
            await using (var reader = await command.ExecuteReaderAsync())
                while (await reader.ReadAsync()) ids.Add(reader.GetInt64(0));
            var short1 = queries[1];
            var rule = ProteinSearch.CandidateRule(short1.Query);
            var buckets = GeneProfiles.BucketsFor(short1.Query.LengthAa, ProteinSearch.LengthBand).ToHashSet();
            var scores = new List<double>();
            foreach (var record in ids)
            {
                var profile = (await GeneProfiles.ReadResidueAsync(dataSource, record))!;
                for (int g = 0; g < profile.Genes.Count; g++)
                    if (profile.Genes[g].Family is var family && family != ZCurveGeneProfile.NoFamily && family != short1.Family
                        && buckets.Contains(GeneProfiles.BucketOf(profile.Genes[g].Residues)) && rule(profile.Genes[g]))
                        scores.Add(ShiftedScore(short1.Protein!, profile, g));
            }
            var cell = shifted.Single(c => c.Bucket == GeneProfiles.BucketOf(short1.Query.LengthAa));
            Assert.That(cell.Pairs, Is.EqualTo(scores.Count));
            double median = scores.Order().ElementAt(scores.Count / 2);
            int bin = Enumerable.Range(0, ProteinScoreNull.Bins + 1).Last(b => ProteinScoreNull.LowerEdge(b) <= median);
            Assert.That(cell.Exceed[bin], Is.EqualTo(scores.Count(s => s >= ProteinScoreNull.LowerEdge(bin))));

            Assert.That(ProteinScoreNull.MethodVersionOf(GeneLayer.Residue, shifted: true), Is.EqualTo("8"));
            var loaded = (await ProteinScoreNull.LoadAsync(dataSource, GeneLayer.Residue, shifted: true))!;
            var filter = new CatalogueFilter(Provider: own);
            var result = await ProteinSearch.SearchAsync(dataSource, short1.Query, filter, protein: short1.Protein);
            Assert.That(result.Hits, Has.Count.GreaterThan(1));
            foreach (var hit in result.Hits)
                Assert.That((hit.P, hit.Log10E), Is.EqualTo(((PValue?)loaded.Assess(short1.Query.LengthAa, hit.Score, result.Candidates)!.Value.P,
                    (double?)loaded.Assess(short1.Query.LengthAa, hit.Score, result.Candidates)!.Value.Log10E)));

            Assert.That(async () => await ProteinScoreNull.BuildAsync(dataSource, [Query(0, letters: false)], shifted: true), Throws.ArgumentException, "no letters");
            Assert.That(async () => await ProteinScoreNull.BuildAsync(dataSource, [Query(0, GeneLayer.Codon)], shifted: true), Throws.ArgumentException, "no shifts on the codon layer");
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
