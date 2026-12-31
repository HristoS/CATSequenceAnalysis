using System.Globalization;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Confirmation of FamilyEvolution's A arm on data/genomes/confirm64c (2026-12-30, after the author's go-ahead). That check found, on
    // confirm64 + confirm64b pooled (820 queries), that scoring by the inverse second-moment matrix of whitened window differences between
    // a query and its homologs, with the off-diagonal scaled by 0.9 (shrink 0.1), gained +4.9 points of homolog top-1 (CI +3.2 to +6.8).
    // The arm is fixed: shrink 0.1. Nothing else is tried here, so confirm64c, which two earlier questions already judged, is judged once.
    //
    // The matrix is fitted on the training halves of confirm64 and confirm64b (FamilyFit, one process each, which writes its set's second
    // moment and its count), pooled by count, and applied unchanged to confirm64c: none of its genomes, and none of its genera, took part.
    // FamilyConfirmation loads confirm64c and waits for both files.
    // Checks that void the run: each set's mean squared difference per number must reproduce what FamilyEvolution printed for it (to two
    // decimals), so the fit here is the one that was judged; L41 int8 must be within 1 point of today's double-precision score.
    // Arms: today (double); A shrink 0.1; L41 int8 (sanity).
    //
    // Rule fixed before the run (the one FamilyEvolution stated): A gains >= 2 points of homolog top-1 on confirm64c with the 95%
    // genome-bootstrap CI above 0 and loses <= 0.5 point of exact top-1. Pass: the metric holds on an unseen set, and a build card
    // (re-encoding the stored layer, a new scorer) can be costed. Otherwise the +4.9 was selection or the two sets' luck, and the line stops.
    // Run: FAMILY_SET=confirm64 and FAMILY_SET=confirm64b with FamilyFit and FamilyConfirmation, three processes. Writes
    // ProteinFamilyMoment_<set>.csv and ProteinFamilyConfirmation.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private static readonly Dictionary<string, double[]> familyExpectedKappa = new()
        {
            ["confirm64"] = ParseKappa("0.89 0.96 0.81 1.10 1.04 1.11 1.24 1.21 1.26 0.65 0.77 0.69 1.00 1.08 1.15 1.14 1.19 1.26 0.97 1.04 1.00 1.03 1.02 1.09 1.08 1.22 1.01 0.61 0.74 0.61 0.76 0.96 1.10 0.85 1.07 1.12 1.23 1.01 1.21 0.92 1.11"),
            ["confirm64b"] = ParseKappa("0.88 0.99 0.78 1.08 1.12 1.18 1.25 1.24 1.28 0.63 0.75 0.68 1.00 1.07 1.12 1.17 1.25 1.23 1.04 1.05 0.94 1.03 1.03 1.08 1.09 1.17 1.01 0.68 0.70 0.70 0.68 1.01 1.11 1.01 1.12 1.20 1.20 1.23 1.23 0.95 1.16"),
        };

        private static double[] ParseKappa(string text) => text.Split(' ').Select(v => double.Parse(v, CultureInfo.InvariantCulture)).ToArray();

        [Test]
        public void FamilyFit()
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            string set = Environment.GetEnvironmentVariable("FAMILY_SET") ?? throw new InvalidOperationException("set FAMILY_SET to confirm64 or confirm64b");
            var directory = Path.Combine(GenomeCatalog.DirectoryPath, set);
            var (_, pool, codeOf, _, _, corpus, training, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory);
            var (moment, count) = FamilyMoment(pool, codeOf, corpus, training, stored);
            var kappa = Enumerable.Range(0, width).Select(f => moment[f * width + f]).ToArray();
            TestContext.Out.WriteLine($"{set}: {count:N0} window differences; mean squared difference per number: " +
                string.Join(" ", kappa.Select(k => k.ToString("0.00", CultureInfo.InvariantCulture))));
            var lines = new List<string> { $"count,{count}" };
            for (int i = 0; i < width; i++)
                lines.Add(string.Join(",", Enumerable.Range(0, width).Select(j => moment[i * width + j].ToString("R", CultureInfo.InvariantCulture))));
            File.WriteAllLines($"ProteinFamilyMoment_{set}.csv.tmp", lines);
            File.Move($"ProteinFamilyMoment_{set}.csv.tmp", $"ProteinFamilyMoment_{set}.csv", true);
            Assert.That(kappa.Zip(familyExpectedKappa[set]).All(p => Math.Abs(p.First - p.Second) <= 0.0051), Is.True,
                "this fit does not reproduce the one FamilyEvolution judged");
        }

        [Test]
        public void FamilyConfirmation()
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            string[] fitSets = ["confirm64", "confirm64b"];
            var directory = Path.Combine(GenomeCatalog.DirectoryPath, "confirm64c");
            var (genomes, pool, codeOf, _, queries, corpus, _, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory);
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var today = scale.Select(s => s * s).ToArray();

            var files = fitSets.Select(s => $"ProteinFamilyMoment_{s}.csv").ToArray();
            var deadline = DateTime.UtcNow.AddMinutes(150);
            while (files.Any(f => !File.Exists(f)))
            {
                Assert.That(DateTime.UtcNow, Is.LessThan(deadline), "the fits did not finish: run FamilyFit for confirm64 and confirm64b");
                Thread.Sleep(15_000);
            }
            var pooledMoment = new double[width * width];
            long total = 0;
            foreach (var file in files)
            {
                var lines = File.ReadAllLines(file);
                long count = long.Parse(lines[0].Split(',')[1], CultureInfo.InvariantCulture);
                for (int i = 0; i < width; i++)
                {
                    var row = lines[1 + i].Split(',');
                    for (int j = 0; j < width; j++) pooledMoment[i * width + j] += count * double.Parse(row[j], CultureInfo.InvariantCulture);
                }
                total += count;
            }
            for (int k = 0; k < pooledMoment.Length; k++) pooledMoment[k] /= total;
            var factor = FamilyFactor(pooledMoment, width, 0.1);
            TestContext.Out.WriteLine($"confirm64c: metric fitted on {total:N0} window differences of confirm64 and confirm64b, shrink 0.1");

            var transformed = new float[pool.Count][];
            var rowsOf = new sbyte[pool.Count][];
            Parallel.For(0, pool.Count, g =>
            {
                transformed[g] = FamilyTransform(stored[g], scale, factor, width).Select(v => (float)v).ToArray();
                rowsOf[g] = ZCurveResidueProfile.QueryFromFeatures(stored[g]);
            });

            string[] arms = ["today (double)", "A covariance of homolog differences, shrink 0.1", "L41 int8 (the platform's, sanity)"];
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                string code = codeOf[query.Genome];
                var asked = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, code);
                var transformedQuery = FamilyTransform(asked, scale, factor, width);
                var int8 = ZCurveResidueProfile.QueryFromProtein(query.Protein, null, code);
                int[] Best(List<int> candidates) =>
                [
                    BestOf(candidates, c => CodonScore(asked, stored[c], width, today)),
                    BestOf(candidates, c => FamilyDistanceScore(transformedQuery, transformed[c], width)),
                    BestOf(candidates, c => MixedLevelScore(int8, rowsOf[c])),
                ];
                var homologCandidates = corpus.Candidates(query);
                var homologBest = Best(homologCandidates);
                var exactBest = Best(SameLengthRule(pool, query).ToList());
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var all = outcomes.ToList();
            var reachable = all.Where(o => o.Reachable).ToList();
            var gain = PairedAgainst(reachable, o => o.Homolog, 1, 0);
            var exact = PairedAgainst(all, o => o.Exact, 1, 0);
            var sanity = PairedAgainst(reachable, o => o.Homolog, 2, 0);
            var output = new List<string>
            {
                $"confirm64c: {reachable.Count} test queries with a homolog of {all.Count}, {all.Select(o => o.Genome).Distinct().Count()} test genomes; " +
                    $"metric fitted on {total:N0} differences of confirm64 + confirm64b",
                "Set,Arm,Homolog top-1,vs today,Exact top-1,vs today",
            };
            for (int arm = 0; arm < arms.Length; arm++)
                output.Add(string.Join(",", "all", arms[arm], Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 0)), Format(all.Count(o => o.Exact[arm]) / (double)all.Count),
                    arm == 0 ? "" : Points(PairedAgainst(all, o => o.Exact, arm, 0))));
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                output.Add($"{bandNames[band]} ({inBand.Count} with a homolog): today {inBand.Count(o => o.Homolog[0]) / (double)Math.Max(1, inBand.Count):P1}, " +
                    $"A {inBand.Count(o => o.Homolog[1]) / (double)Math.Max(1, inBand.Count):P1}");
            }
            foreach (var kind in genomes.Select(g => g.Kind).Distinct())
            {
                var ofKind = reachable.Where(o => genomes[o.Genome].Kind == kind).ToList();
                output.Add($"{kind} ({ofKind.Count} with a homolog): today {ofKind.Count(o => o.Homolog[0]) / (double)Math.Max(1, ofKind.Count):P1}, " +
                    $"A {ofKind.Count(o => o.Homolog[1]) / (double)Math.Max(1, ofKind.Count):P1}");
            }
            bool holds = gain.Delta >= familyGain && gain.Low > 0 && exact.Delta >= -groupExactLoss;
            output.Add($"Rule (>= +2 points of homolog top-1 with the CI above 0; exact loss <= 0.5 point),A shrink 0.1: homolog {Points(gain)}; exact {Points(exact)}: " +
                (holds ? "the metric holds on an unseen set" : "the metric does not hold: the line stops"));
            File.WriteAllLines("ProteinFamilyConfirmation.csv", output);
            foreach (var line in output) TestContext.Out.WriteLine(line);
            Assert.That(Math.Abs(sanity.Delta), Is.LessThanOrEqualTo(0.01), "L41 int8 is not within 1 point of today's double-precision score");
            Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // The second moment of whitened window differences between queries and their alignment-keyed homologs, over the training half only;
        // the code FamilyEvolution runs inline.
        private static (double[] Moment, int Count) FamilyMoment(List<Gene> pool, string[] codeOf, Corpus corpus, HashSet<int> training, List<double[]> stored)
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var trainGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var chooser = new Random(seed + 7);
            var trainQueries = trainGenes.GroupBy(i => (pool[i].Genome, BandOf(pool[i].Protein.Length)))
                .SelectMany(cell => cell.OrderBy(_ => chooser.Next()).Take(familyTrainPerBand)).ToList();
            var perQuery = new List<double[]>[trainQueries.Count];
            Parallel.For(0, trainQueries.Count, n =>
            {
                var query = pool[trainQueries[n]];
                var candidates = corpus.Candidates(query).Where(c => training.Contains(pool[c].Genome)).ToList();
                var key = corpus.Key(query, corpus.Prefiltered(query, candidates));
                var asked = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, codeOf[query.Genome]);
                var rows = new List<double[]>();
                foreach (var homolog in key.Where(k => k.Value.Is).OrderByDescending(k => k.Value.Identity).ThenBy(k => k.Key).Take(familyPairsPerQuery))
                {
                    var gene = stored[homolog.Key];
                    for (int w = 0; w < Math.Min(asked.Length, gene.Length) / width; w++)
                        rows.Add(Enumerable.Range(0, width).Select(f => scale[f] * (asked[w * width + f] - gene[w * width + f])).ToArray());
                }
                perQuery[n] = rows;
            });
            var differences = perQuery.SelectMany(r => r).ToList();
            var moment = new double[width * width];
            foreach (var d in differences)
                for (int i = 0; i < width; i++)
                    for (int j = 0; j < width; j++) moment[i * width + j] += d[i] * d[j] / differences.Count;
            return (moment, differences.Count);
        }
    }
}
