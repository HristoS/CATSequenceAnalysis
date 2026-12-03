namespace SequenceAnaliseTests
{
    // W3c (platform, 2026-11-24): which of the 27 codon-window numbers (CodonPairTerms' arm C) carry its gain, so the rest can be dropped.
    // Numbers 0-8 are position 1's mean, trend and curvature of x, y, z; 9-17 position 2's; 18-26 the pair means x1 x2 ... z1 z2.
    // Dropping a number gives it weight 0 in C's score (1/variance weights on the training genomes).
    //  - Ablation on the test half (W3's 300 queries): each group dropped from the 27, and each group alone, against the full 27 and
    //    against today, with the genome bootstrap. Groups: each position's mean / trend / curvature, each position whole, the pairs,
    //    and every term touching x, y or z.
    //  - Backward elimination on the training half only (up to 60 queries per training genome, seeded): each step removes the number
    //    whose removal costs least homolog top-1, down to 3. The smallest subset within 1 point of the full 27 on training is judged
    //    once on the test half.
    // Rule fixed before the run: that subset is the build candidate if on the test half it keeps >= 90% of the full 27's homolog gain
    // over today (W3: +17.6, so about +15.8) with its CI against today above 0, and loses <= 1 point of exact top-1 against today.
    // Writes ProteinCodonImportance.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int trainingQueriesPerGenome = 60, smallestSubset = 3;
        private const double withinFull = 0.01, keepShare = 0.9;

        private static readonly int[] contextSizes = { 18, 12, 9, 6, 3 };
        private static readonly string[] codonFeatureNames = CodonFeatureNames();

        [Test]
        public void CodonFeatureImportance()
        {
            var corpus = LoadCorpus();
            var pool = corpus.Pool;
            var trainingGenomes = corpus.TrainQueries.Select(q => pool[q].Genome).ToHashSet();
            var codonWeights = InverseVariance(pool.Where(g => trainingGenomes.Contains(g.Genome)).Select(g => g.Codon), codonFeatures);
            var dna = pool.Select(g => g.Codon).ToArray();
            var all = Enumerable.Range(0, codonFeatures).ToArray();
            var lines = new List<string>();

            // Backward elimination on the training half.
            var random = new Random(seed + 1);
            var trainQueries = Enumerable.Range(0, pool.Count).Where(g => trainingGenomes.Contains(pool[g].Genome)).GroupBy(g => pool[g].Genome)
                .SelectMany(genome => genome.OrderBy(_ => random.Next()).Take(trainingQueriesPerGenome)).ToList();
            var candidates = trainQueries.Select(q => corpus.Candidates(pool[q])).ToArray();
            var keys = new Dictionary<int, (bool Is, double Identity)>[trainQueries.Count];
            var fullBest = new int[trainQueries.Count];
            Parallel.For(0, trainQueries.Count, n =>
            {
                var query = pool[trainQueries[n]];
                fullBest[n] = BestByMasks(query.CodonQuery, candidates[n], dna, codonWeights, [all])[0];
                keys[n] = corpus.Key(query, corpus.Prefiltered(query, candidates[n]).Append(fullBest[n]).Where(g => g >= 0));
            });
            var reachable = Enumerable.Range(0, trainQueries.Count).Where(n => keys[n].Values.Any(h => h.Is)).ToArray();
            double TrainTop1(Func<int, int> bestOf) => reachable.Count(n => bestOf(n) >= 0 && keys[n][bestOf(n)].Is) / (double)reachable.Length;
            double fullTrain = TrainTop1(n => fullBest[n]);
            TestContext.Out.WriteLine($"{trainQueries.Count} training queries, {reachable.Length} with a homolog; full 27 top-1 {fullTrain:F4}");

            var curve = new List<(int[] Subset, string Removed, double Top1)> { (all, "", fullTrain) };
            var subset = all;
            while (subset.Length > smallestSubset)
            {
                var current = subset;
                var removalBest = new int[trainQueries.Count][];
                Parallel.For(0, trainQueries.Count, n =>
                {
                    var query = pool[trainQueries[n]];
                    removalBest[n] = BestWithoutEach(query.CodonQuery, candidates[n], dna, codonWeights, current);
                    var missing = removalBest[n].Where(g => g >= 0 && !keys[n].ContainsKey(g)).Distinct().ToList();
                    if (missing.Count > 0)
                        foreach (var (gene, hit) in corpus.Key(query, missing)) keys[n][gene] = hit;
                });
                int chosen = 0;
                double chosenTop1 = double.NegativeInfinity;
                for (int r = 0; r < current.Length; r++)
                {
                    double top1 = TrainTop1(n => removalBest[n][r]);
                    if (top1 > chosenTop1) (chosen, chosenTop1) = (r, top1);
                }
                subset = current.Where((_, r) => r != chosen).ToArray();
                curve.Add((subset, codonFeatureNames[current[chosen]], chosenTop1));
                TestContext.Out.WriteLine($"  {subset.Length,2} left: removed {codonFeatureNames[current[chosen]],-18} training top-1 {chosenTop1:F4}");
            }
            var pick = curve.Where(c => c.Top1 >= fullTrain - withinFull).MinBy(c => c.Subset.Length);

            // Test half: today, the full 27, each group dropped and alone, the picked subset, and context sizes from the curve.
            var arms = new List<(string Name, int[] Features)> { ("full 27", all) };
            foreach (var (name, features) in CodonGroups())
            {
                arms.Add(($"drop {name}", all.Except(features).ToArray()));
                arms.Add(($"only {name}", features));
            }
            arms.Add(($"picked ({pick.Subset.Length})", pick.Subset));
            foreach (int size in contextSizes)
                if (size != pick.Subset.Length) arms.Add(($"elimination {size} (context)", curve.Single(c => c.Subset.Length == size).Subset));
            var masks = arms.Select(a => a.Features).ToArray();

            var queries = corpus.TestQueries;
            var outcomes = new CodonOutcome[queries.Count];
            int scorerMismatches = 0;
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var homologCandidates = corpus.Candidates(query);
                var exactCandidates = SameLengthRule(pool, query).ToList();
                var homologBest = BestByMasks(query.CodonQuery, homologCandidates, dna, codonWeights, masks);
                var exactBest = BestByMasks(query.CodonQuery, exactCandidates, dna, codonWeights, masks);

                // The masked scorer with every number equals CodonPairTerms' arm C (CodonScore), gene for gene.
                if (BestOf(homologCandidates, c => CodonScore(query.CodonQuery, dna[c], codonFeatures, codonWeights)) != homologBest[0])
                    Interlocked.Increment(ref scorerMismatches);

                int todayHomolog = BestOf(homologCandidates, c => CodonScore(query.QueryWindows, pool[c].Windows, F, weights));
                int todayExact = BestOf(exactCandidates, c => CodonScore(query.QueryWindows, pool[c].Windows, F, weights));
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Append(todayHomolog).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    [.. new[] { todayHomolog }.Concat(homologBest).Select(g => g >= 0 && key[g].Is)],
                    [.. new[] { todayExact }.Concat(exactBest).Select(g => g == index)]);
            });
            Assert.That(scorerMismatches, Is.Zero, "masked scorer vs CodonScore on the full 27");

            var testReachable = outcomes.Where(o => o.Reachable).ToList();
            var everyQuery = outcomes.ToList();
            double Share(List<CodonOutcome> set, Func<CodonOutcome, bool[]> hits, int a) => set.Count(o => hits(o)[a]) / (double)set.Count;
            lines.Add($"Arm,Numbers,Bytes per window,Homolog top-1 ({testReachable.Count}),Vs today,Vs full 27,Exact top-1 ({everyQuery.Count}),Vs today,Numbers kept");
            lines.Add($"today,9,18,{Format(Share(testReachable, o => o.Homolog, 0))},,,{Format(Share(everyQuery, o => o.Exact, 0))},,");
            for (int a = 0; a < arms.Count; a++)
            {
                int column = a + 1;
                lines.Add(string.Join(",", arms[a].Name, arms[a].Features.Length, 2 * arms[a].Features.Length,
                    Format(Share(testReachable, o => o.Homolog, column)), Points(PairedAgainst(testReachable, o => o.Homolog, column, 0)),
                    a == 0 ? "" : Points(PairedAgainst(testReachable, o => o.Homolog, column, 1)),
                    Format(Share(everyQuery, o => o.Exact, column)), Points(PairedAgainst(everyQuery, o => o.Exact, column, 0)),
                    arms[a].Features.Length == codonFeatures ? "all" : string.Join(" ", arms[a].Features.Select(f => codonFeatureNames[f]))));
            }

            lines.Add("");
            lines.Add("Backward elimination (training half),Numbers left,Removed,Training homolog top-1");
            foreach (var step in curve) lines.Add($",{step.Subset.Length},{step.Removed},{Format(step.Top1)}");

            int pickColumn = arms.FindIndex(a => a.Name.StartsWith("picked", StringComparison.Ordinal)) + 1;
            var fullGain = PairedAgainst(testReachable, o => o.Homolog, 1, 0);
            var pickGain = PairedAgainst(testReachable, o => o.Homolog, pickColumn, 0);
            var pickExact = PairedAgainst(everyQuery, o => o.Exact, pickColumn, 0);
            bool go = pickGain.Delta >= keepShare * fullGain.Delta && pickGain.Low > 0 && pickExact.Delta >= -0.01;
            lines.Add("");
            lines.Add($"Rule (picked {pick.Subset.Length} keeps >= {keepShare:P0} of the full 27's gain {100 * fullGain.Delta:F1} points with CI above 0, " +
                $"exact top-1 loss <= 1 point),picked {Points(pickGain)}; exact {Points(pickExact)}: {(go ? "go: build candidate" : "no-go: the card keeps C or B")}");

            File.WriteAllLines("ProteinCodonImportance.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(testReachable.Count, Is.GreaterThan(50), "too few test queries with a homolog to judge");
        }

        // Arm a against arm b on the same queries, with genomes drawn with replacement (each brings all its queries).
        private static (double Delta, double Low, double High) PairedAgainst(List<CodonOutcome> outcomes, Func<CodonOutcome, bool[]> hits, int a, int b)
        {
            double Delta(IEnumerable<CodonOutcome> set) => set.Average(o => (hits(o)[a] ? 1.0 : 0) - (hits(o)[b] ? 1.0 : 0));
            var byGenome = outcomes.GroupBy(o => o.Genome).Select(g => g.ToList()).ToList();
            var random = new Random(seed);
            var deltas = new double[bootstrapRounds];
            for (int r = 0; r < bootstrapRounds; r++)
                deltas[r] = Delta(Enumerable.Range(0, byGenome.Count).SelectMany(_ => byGenome[random.Next(byGenome.Count)]).ToList());
            Array.Sort(deltas);
            return (Delta(outcomes), deltas[(int)(0.025 * bootstrapRounds)], deltas[(int)(0.975 * bootstrapRounds) - 1]);
        }

        private static int BestOf(IEnumerable<int> candidates, Func<int, double?> score)
        {
            double best = double.NegativeInfinity;
            int gene = -1;
            foreach (int c in candidates)
                if (score(c) is double s && s > best) (best, gene) = (s, c);
            return gene;
        }

        // Each mask's best candidate, in one pass: per window every number's weighted squared difference once, then each mask sums its
        // own numbers in increasing order (so the full mask adds exactly as CodonScore does).
        private static int[] BestByMasks(double[] query, IEnumerable<int> candidates, double[][] dna, double[] featureWeights, int[][] masks)
        {
            var best = Enumerable.Repeat(double.NegativeInfinity, masks.Length).ToArray();
            var gene = Enumerable.Repeat(-1, masks.Length).ToArray();
            var sums = new double[masks.Length];
            var terms = new double[codonFeatures];
            foreach (int c in candidates)
            {
                var target = dna[c];
                int count = Math.Min(query.Length, target.Length) / codonFeatures;
                if (count == 0) continue;
                Array.Clear(sums);
                for (int w = 0; w < count; w++)
                {
                    for (int f = 0; f < codonFeatures; f++)
                    {
                        double d = query[w * codonFeatures + f] - target[w * codonFeatures + f];
                        terms[f] = featureWeights[f] * (d * d);
                    }
                    for (int m = 0; m < masks.Length; m++)
                    {
                        double squared = 0;
                        foreach (int f in masks[m]) squared += terms[f];
                        sums[m] += Math.Sqrt(squared);
                    }
                }
                for (int m = 0; m < masks.Length; m++)
                {
                    double score = 1 - sums[m] / count;
                    if (score > best[m]) (best[m], gene[m]) = (score, c);
                }
            }
            return gene;
        }

        // For every number r of `subset`, the best candidate when r is dropped: the window's total minus r's term.
        private static int[] BestWithoutEach(double[] query, IEnumerable<int> candidates, double[][] dna, double[] featureWeights, int[] subset)
        {
            int k = subset.Length;
            var best = Enumerable.Repeat(double.NegativeInfinity, k).ToArray();
            var gene = Enumerable.Repeat(-1, k).ToArray();
            var sums = new double[k];
            var terms = new double[k];
            foreach (int c in candidates)
            {
                var target = dna[c];
                int count = Math.Min(query.Length, target.Length) / codonFeatures;
                if (count == 0) continue;
                Array.Clear(sums);
                for (int w = 0; w < count; w++)
                {
                    double total = 0;
                    for (int i = 0; i < k; i++)
                    {
                        int f = subset[i];
                        double d = query[w * codonFeatures + f] - target[w * codonFeatures + f];
                        terms[i] = featureWeights[f] * (d * d);
                        total += terms[i];
                    }
                    for (int i = 0; i < k; i++) sums[i] += Math.Sqrt(Math.Max(0, total - terms[i]));
                }
                for (int i = 0; i < k; i++)
                {
                    double score = 1 - sums[i] / count;
                    if (score > best[i]) (best[i], gene[i]) = (score, c);
                }
            }
            return gene;
        }

        private static string[] CodonFeatureNames()
        {
            string[] axes = { "x", "y", "z" }, moments = { "mean", "trend", "curvature" };
            var names = new List<string>();
            for (int position = 1; position <= 2; position++)
                for (int k = 0; k < 3; k++)
                    for (int axis = 0; axis < 3; axis++)
                        names.Add($"p{position} {moments[k]} {axes[axis]}");
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    names.Add($"{axes[i]}1*{axes[j]}2");
            return names.ToArray();
        }

        private static List<(string Name, int[] Features)> CodonGroups()
        {
            string[] axes = { "x", "y", "z" }, moments = { "mean", "trend", "curvature" };
            var groups = new List<(string Name, int[] Features)>();
            for (int position = 0; position < 2; position++)
                for (int k = 0; k < 3; k++)
                    groups.Add(($"position {position + 1} {moments[k]}", Enumerable.Range(9 * position + 3 * k, 3).ToArray()));
            groups.Add(("position 1 (all 9)", Enumerable.Range(0, 9).ToArray()));
            groups.Add(("position 2 (all 9)", Enumerable.Range(9, 9).ToArray()));
            groups.Add(("pairs (all 9)", Enumerable.Range(18, 9).ToArray()));
            for (int axis = 0; axis < 3; axis++)
            {
                int a = axis;
                groups.Add(($"{axes[a]} terms", Enumerable.Range(0, codonFeatures)
                    .Where(f => f < 18 ? f % 3 == a : (f - 18) / 3 == a || (f - 18) % 3 == a).ToArray()));
            }
            return groups;
        }
    }
}
