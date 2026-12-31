using System.Globalization;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Does how related genes differ help protein search? (2026-12-30, the author's question: relatives from one group are annotated, align
    // their genes, extract how they evolve, and apply it to the model.) Two readings of that, each an arm family, on the two kept sets
    // data/genomes/confirm64 and confirm64b (nothing downloaded; confirm64c is left for a confirmation if something passes).
    //
    // Base score: today's, in double precision on the 41 residue-layer numbers, whitened by ZCurveResidueProfile.Scale (the "today" arm of
    // ResidueWeights). Queries, length band, genus exclusion, alignment key and genome bootstrap are the harness's, as before.
    //
    // A, how homologs differ, learned: from the training half's genomes only (queries up to 4 per band and genome; their homologs among the
    // other training genomes, by the alignment key, at most 5 by identity) take every window's difference between the query and the homolog in
    // whitened units. S is their second-moment matrix (41 x 41, about 0 since a score measures distance from 0). The score becomes the same
    // 1 - mean root of a window's squared distance, but under S' ^ -1, S' = S with its off-diagonal scaled by (1 - shrink). Shrink 1 is
    // per-number reweighting only (the control: is the covariance worth anything beyond weights?), 0.5 and 0.1 keep more of it.
    //
    // B, the family instead of one gene: the query's top-k hits by today's score are taken as its family (no threshold; a wrong hit is part
    // of what is measured), and every candidate is scored again against it.
    //   B1 centroid: the query's windows replaced by the mean over the query and its k hits, today's weights; k = 2 and 4.
    //   B3 mean of member scores: the mean over the query and its 4 hits of today's score of each against the candidate.
    //   B4 disagreement weights: B1's centroid, each number of each window weighted by today's weight / (1 + s2 / sigma2), s2 the variance
    //   over the members (whitened units), sigma2 half the number's mean squared homolog difference from A's training pairs (the variance of
    //   one homolog around the family, if two homologs differ by 2 sigma2), so numbers the members agree on count more; k = 2 and 4.
    // Sanity arm: L41 int8, the stored layer as the platform scores it. Checks: B1 and B4 with no hit equal today's score; the training pairs
    // number over 1,000 per set.
    //
    // Cap on what these arms can do: every candidate is rescored, so a homolog that today's score ranks far down can be found. A and B1/B4
    // change the score itself; the hits that feed B are today's.
    //
    // Rule fixed before the run (pooled over both sets, the 64 test genomes, paired genome bootstrap, 95%): an arm passes if it gains >= 2 points
    // of homolog top-1 with the CI above 0, loses <= 0.5 point of exact top-1, and is not negative on either set. Eight arms are compared,
    // so a pass is only a candidate: it is to be confirmed once on confirm64c with the arm chosen here, and nothing is built from it.
    // If none passes, both readings are closed for protein search. Per set the test writes ProteinFamilyEvolution_<set>.csv (one row a query);
    // FamilyEvolutionReport pools them into ProteinFamilyEvolution.csv.
    // Run: FAMILY_SET=confirm64 and FAMILY_SET=confirm64b as two processes, then the report. FAMILY_LIMIT=n runs only n queries (a smoke test).
    public partial class ProteinMomentCreditBenchmark
    {
        private const int familyTrainPerBand = 4, familyPairsPerQuery = 5, familyHits = 4, familyArmCount = 10;
        private const double familyGain = 0.02;
        private static readonly string[] familyArms =
        [
            "today (double)", "A per-number weights from homolog differences", "A covariance of homolog differences, shrink 0.5",
            "A covariance of homolog differences, shrink 0.1", "B1 centroid k=2", "B1 centroid k=4", "B3 mean of member scores k=4",
            "B4 disagreement weights k=2", "B4 disagreement weights k=4", "L41 int8 (the platform's, sanity)",
        ];
        private static readonly double[] familyShrink = [1.0, 0.5, 0.1];

        [Test]
        public void FamilyEvolution()
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            string set = Environment.GetEnvironmentVariable("FAMILY_SET") ?? "confirm64";
            int limit = int.TryParse(Environment.GetEnvironmentVariable("FAMILY_LIMIT"), out int parsed) ? parsed : int.MaxValue;
            var directory = Path.Combine(GenomeCatalog.DirectoryPath, set);
            var (_, pool, codeOf, _, queries, corpus, training, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory);
            if (queries.Count > limit) queries = queries.Take(limit).ToList();
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var today = scale.Select(s => s * s).ToArray();

            // A's training pairs: the training half only, so no test genome shapes the metric.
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
            int pairs = perQuery.Sum(r => r.Count);
            var moment = new double[width * width];
            foreach (var d in differences)
                for (int i = 0; i < width; i++)
                    for (int j = 0; j < width; j++) moment[i * width + j] += d[i] * d[j] / differences.Count;
            var kappa = Enumerable.Range(0, width).Select(f => moment[f * width + f]).ToArray();
            var factors = familyShrink.Select(shrink => FamilyFactor(moment, width, shrink)).ToArray();
            TestContext.Out.WriteLine($"{set}: {trainQueries.Count} training queries, {differences.Count:N0} window differences from homolog pairs; " +
                $"mean squared difference per number (whitened): {string.Join(" ", kappa.Select(k => k.ToString("0.00", CultureInfo.InvariantCulture)))}");

            var transformed = factors.Select(_ => new float[pool.Count][]).ToArray();
            var rowsOf = new sbyte[pool.Count][];
            Parallel.For(0, pool.Count, g =>
            {
                for (int a = 0; a < factors.Length; a++)
                    transformed[a][g] = FamilyTransform(stored[g], scale, factors[a], width).Select(v => (float)v).ToArray();
                rowsOf[g] = ZCurveResidueProfile.QueryFromFeatures(stored[g]);
            });

            int unlike = 0;
            // The best candidate of every arm, and the query's top hits by today's score.
            int[] Winners(double[] asked, double[][] transformedQuery, sbyte[] int8, List<int> candidates, out int[] top)
            {
                var winners = new int[familyArmCount];
                var scored = new List<(int Gene, double Score)>(candidates.Count);
                foreach (int c in candidates)
                    if (CodonScore(asked, stored[c], width, today) is double s) scored.Add((c, s));
                scored.Sort((a, b) => b.Score != a.Score ? b.Score.CompareTo(a.Score) : a.Gene.CompareTo(b.Gene));
                var hits = scored.Take(familyHits).Select(x => x.Gene).ToArray();
                top = hits;
                winners[0] = scored.Count == 0 ? -1 : scored[0].Gene;
                for (int a = 0; a < factors.Length; a++)
                {
                    var q = transformedQuery[a];
                    var t = transformed[a];
                    winners[1 + a] = BestOf(candidates, c => FamilyDistanceScore(q, t[c], width));
                }

                (double[] Centroid, double[] Weights) Family(int k)
                {
                    var members = new List<double[]> { asked };
                    members.AddRange(hits.Take(k).Select(g => stored[g]));
                    var centroid = new double[asked.Length];
                    var weights = new double[asked.Length];
                    for (int w = 0; w < asked.Length / width; w++)
                        for (int f = 0; f < width; f++)
                        {
                            var present = members.Where(m => (w + 1) * width <= m.Length).Select(m => m[w * width + f]).ToArray();
                            double mean = present.Average();
                            double variance = present.Length > 1 ? present.Sum(v => (v - mean) * (v - mean)) / (present.Length - 1) : 0;
                            centroid[w * width + f] = mean;
                            weights[w * width + f] = today[f] / (1 + today[f] * variance / (kappa[f] / 2));
                        }
                    return (centroid, weights);
                }

                if (scored.Count > 0)
                {
                    var (one, oneWeights) = Family(0);
                    double? same = FamilyWeightedScore(one, oneWeights, stored[scored[0].Gene], width);
                    if (same is null || Math.Abs(same.Value - scored[0].Score) > 1e-9 || one.Zip(asked).Any(p => p.First != p.Second)) Interlocked.Increment(ref unlike);
                }
                foreach (var (arm, k) in new[] { (4, 2), (5, 4) })
                {
                    var (centroid, _) = Family(k);
                    winners[arm] = BestOf(candidates, c => CodonScore(centroid, stored[c], width, today));
                }
                foreach (var (arm, k) in new[] { (7, 2), (8, 4) })
                {
                    var (centroid, weights) = Family(k);
                    winners[arm] = BestOf(candidates, c => FamilyWeightedScore(centroid, weights, stored[c], width));
                }
                var five = new List<double[]> { asked };
                five.AddRange(hits.Select(g => stored[g]));
                winners[6] = BestOf(candidates, c =>
                {
                    double sum = 0;
                    int count = 0;
                    foreach (var member in five)
                        if (CodonScore(member, stored[c], width, today) is double s) (sum, count) = (sum + s, count + 1);
                    return count == 0 ? (double?)null : sum / count;
                });
                winners[9] = BestOf(candidates, c => MixedLevelScore(int8, rowsOf[c]));
                return winners;
            }

            var outcomes = new CodonOutcome[queries.Count];
            var headroom = new bool[queries.Count][];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                string code = codeOf[query.Genome];
                var asked = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, code);
                var transformedQuery = factors.Select(f => FamilyTransform(asked, scale, f, width)).ToArray();
                var int8 = ZCurveResidueProfile.QueryFromProtein(query.Protein, null, code);
                var homologCandidates = corpus.Candidates(query);
                var homologBest = Winners(asked, transformedQuery, int8, homologCandidates, out var top);
                var exactBest = Winners(asked, transformedQuery, int8, SameLengthRule(pool, query).ToList(), out _);
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Concat(top).Where(g => g >= 0));
                bool Homolog(int g) => g >= 0 && key[g].Is;
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(Homolog).ToArray(), exactBest.Select(g => g == index).ToArray());
                headroom[n] = [top.Length > 0 && Homolog(top[0]), top.Take(2).Any(Homolog), top.Any(Homolog)];
            });

            var lines = new List<string>
            {
                $"# {set}: {trainQueries.Count} training queries, {pairs:N0} window differences, {queries.Count} test queries, {unlike} checks failed",
                "genome,band,reachable,homolog,exact,top1 is homolog,a homolog in top 2,a homolog in top 4",
            };
            for (int n = 0; n < outcomes.Length; n++)
            {
                var o = outcomes[n];
                lines.Add(string.Join(",", o.Genome, o.Band, o.Reachable ? 1 : 0, string.Concat(o.Homolog.Select(h => h ? '1' : '0')),
                    string.Concat(o.Exact.Select(h => h ? '1' : '0')), string.Join(",", headroom[n].Select(h => h ? 1 : 0))));
            }
            File.WriteAllLines($"ProteinFamilyEvolution_{set}.csv", lines);
            var reachable = outcomes.Where(o => o.Reachable).ToList();
            TestContext.Out.WriteLine($"{set}: {reachable.Count} reachable queries of {outcomes.Length}; {unlike} checks failed");
            for (int arm = 0; arm < familyArmCount; arm++)
                TestContext.Out.WriteLine($"  {familyArms[arm],-52} homolog top-1 {reachable.Count(o => o.Homolog[arm]) / (double)Math.Max(1, reachable.Count):P1}" +
                    (arm == 0 || reachable.Count < 2 ? "" : $"  vs today {Points(PairedAgainst(reachable, o => o.Homolog, arm, 0))}") +
                    $"; exact top-1 {outcomes.Count(o => o.Exact[arm]) / (double)outcomes.Length:P1}");
            Assert.That(unlike, Is.EqualTo(0), "B1 / B4 with no hit must equal today's score");
            Assert.That(pairs, Is.GreaterThan(familyTrainPerBand * 100), "too few homolog pairs to learn from");
            if (limit == int.MaxValue) Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        [Test]
        public void FamilyEvolutionReport()
        {
            string[] sets = ["confirm64", "confirm64b"];
            var perSet = new List<(List<CodonOutcome> Outcomes, List<bool[]> Headroom)>();
            for (int s = 0; s < sets.Length; s++)
            {
                string file = $"ProteinFamilyEvolution_{sets[s]}.csv";
                Assume.That(File.Exists(file), $"run FamilyEvolution with FAMILY_SET={sets[s]} first");
                var outcomes = new List<CodonOutcome>();
                var headroom = new List<bool[]>();
                foreach (var line in File.ReadLines(file).Skip(2))
                {
                    var f = line.Split(',');
                    outcomes.Add(new CodonOutcome(1000 * s + int.Parse(f[0], CultureInfo.InvariantCulture), int.Parse(f[1], CultureInfo.InvariantCulture), f[2] == "1",
                        f[3].Select(c => c == '1').ToArray(), f[4].Select(c => c == '1').ToArray()));
                    headroom.Add(f.Skip(5).Select(v => v == "1").ToArray());
                }
                perSet.Add((outcomes, headroom));
            }
            var pooled = perSet.SelectMany(p => p.Outcomes).ToList();
            var reachable = pooled.Where(o => o.Reachable).ToList();
            var lines = new List<string> { $"Pooled over {string.Join(" + ", sets)}: {reachable.Count} test queries with a homolog of {pooled.Count}, " +
                $"{pooled.Select(o => o.Genome).Distinct().Count()} test genomes",
                "Arm,Homolog top-1,vs today,Exact top-1,vs today,Per set homolog vs today" };
            var passing = new List<string>();
            for (int arm = 0; arm < familyArmCount; arm++)
            {
                var homolog = PairedAgainst(reachable, o => o.Homolog, arm, 0);
                var exact = PairedAgainst(pooled, o => o.Exact, arm, 0);
                var sets2 = perSet.Select(p => PairedAgainst(p.Outcomes.Where(o => o.Reachable).ToList(), o => o.Homolog, arm, 0).Delta).ToArray();
                lines.Add(string.Join(",", familyArms[arm], Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count), arm == 0 ? "" : Points(homolog),
                    Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count), arm == 0 ? "" : Points(exact),
                    arm == 0 ? "" : string.Join(" / ", sets2.Select(d => $"{100 * d:+0.0;-0.0}"))));
                if (arm is >= 1 and <= 8 && homolog.Delta >= familyGain && homolog.Low > 0 && exact.Delta >= -groupExactLoss && sets2.All(d => d >= 0))
                    passing.Add($"{familyArms[arm]} ({Points(homolog)})");
            }
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"homolog top-1, {bandNames[band]} ({inBand.Count}): " + string.Join("; ", Enumerable.Range(0, familyArmCount).Select(a =>
                    $"{familyArms[a].Split(' ')[0]}{(a is 5 or 8 ? "4" : a is 4 or 7 ? "2" : "")} {inBand.Count(o => o.Homolog[a]) / (double)Math.Max(1, inBand.Count):P1}")));
            }
            var head = perSet.SelectMany(p => p.Outcomes.Zip(p.Headroom)).Where(x => x.First.Reachable).Select(x => x.Second).ToList();
            lines.Add($"Room for B: of the reachable queries, today's top-1 is a homolog for {head.Count(h => h[0]) / (double)head.Count:P1}, " +
                $"a homolog is among the top 2 for {head.Count(h => h[1]) / (double)head.Count:P1} and among the top 4 for {head.Count(h => h[2]) / (double)head.Count:P1}");
            lines.Add("Rule (>= +2 points of homolog top-1 pooled with the CI above 0; exact loss <= 0.5 point; no set negative)," +
                (passing.Count == 0 ? "no arm passes: both readings are closed for protein search" : "candidates, to confirm once on confirm64c: " + string.Join("; ", passing)));
            File.WriteAllLines("ProteinFamilyEvolution.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
        }

        // The Cholesky factor L (row-major) of the second-moment matrix with its off-diagonal scaled by (1 - shrink).
        private static double[] FamilyFactor(double[] moment, int width, double shrink)
        {
            var l = new double[width * width];
            for (int i = 0; i < width; i++)
                for (int j = 0; j <= i; j++)
                {
                    double sum = i == j ? moment[i * width + i] * (1 + 1e-9) : (1 - shrink) * moment[i * width + j];
                    for (int k = 0; k < j; k++) sum -= l[i * width + k] * l[j * width + k];
                    if (i == j)
                    {
                        if (sum <= 0) throw new InvalidOperationException($"the covariance of homolog differences is not positive definite at number {i}");
                        l[i * width + i] = Math.Sqrt(sum);
                    }
                    else l[i * width + j] = sum / l[j * width + j];
                }
            return l;
        }

        // Every window whitened by Scale, then by L^-1, so that squared distance is d' S'^-1 d.
        private static double[] FamilyTransform(double[] features, double[] scale, double[] l, int width)
        {
            var result = new double[features.Length];
            for (int w = 0; w < features.Length / width; w++)
                for (int i = 0; i < width; i++)
                {
                    double sum = scale[i] * features[w * width + i];
                    for (int k = 0; k < i; k++) sum -= l[i * width + k] * result[w * width + k];
                    result[w * width + i] = sum / l[i * width + i];
                }
            return result;
        }

        private static double? FamilyDistanceScore(double[] query, float[] gene, int width)
        {
            int count = Math.Min(query.Length, gene.Length) / width;
            if (count == 0) return null;
            double total = 0;
            for (int w = 0; w < count; w++)
            {
                double squared = 0;
                for (int f = 0; f < width; f++)
                {
                    double d = query[w * width + f] - gene[w * width + f];
                    squared += d * d;
                }
                total += Math.Sqrt(squared);
            }
            return 1 - total / count;
        }

        // CodonScore's form with a weight for every number of every window.
        private static double? FamilyWeightedScore(double[] query, double[] weights, double[] gene, int width)
        {
            int count = Math.Min(query.Length, gene.Length) / width;
            if (count == 0) return null;
            double total = 0;
            for (int w = 0; w < count; w++)
            {
                double squared = 0;
                for (int f = 0; f < width; f++)
                {
                    double d = query[w * width + f] - gene[w * width + f];
                    squared += weights[w * width + f] * (d * d);
                }
                total += Math.Sqrt(squared);
            }
            return 1 - total / count;
        }
    }
}
