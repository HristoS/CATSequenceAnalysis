using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // W3d (platform, 2026-11-24): can the 27-number codon windows (W3's arm C) be compressed before ZCGP v4 is fixed? Each window is
    // whitened (C's 1/variance weights folded in as sqrt(w) * x) and centred, so C's weighted distance becomes a plain Euclidean one
    // and any orthogonal transform leaves it unchanged. Compression comes only from what follows the transform:
    //  - truncation: PCA-k (the k leading eigenvectors of the training windows' covariance, Ordination.SymmetricEigen) and Hadamard-k
    //    (the 32 x 32 Walsh-Hadamard matrix over the 27 padded with zeros, keeping the k rows of largest training variance);
    //  - quantization: int8 with one step per arm (the 99.9th percentile of |value| over training windows / 127), for C-27, PCA-k, and
    //    PCA-k followed by a Hadamard over the k (padded to the next power of 2; it evens the coefficients out before quantizing).
    // Every arm is a d x 27 matrix on the whitened, centred window. Stored side rounded to float16 or int8, queries (from the protein)
    // float, or int8 for the int8 arms (the SIMD scorer quantizes both). Scored as C: 1 - mean over windows of the distance.
    // Training half: W3c's 900 queries pick the arm; test half: W3's 300 queries judge it, against today and W3's C, genome bootstrap.
    // Rule fixed before the run: the smallest bytes per window whose training homolog top-1 is within 1 point of W3's C is judged on
    // the test half, and adopted for W3b if it keeps >= 90% of C's homolog gain over today with CI above 0 and loses <= 1 point of exact
    // top-1. Writes ProteinCodonCompression.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private static readonly int[] compressionKs = { 6, 9, 12, 15, 18, 21, 27 };

        private sealed record CodonTransforms(double[] Scale, double[] Mean, double[][] Pca, double[] PcaVariance, double[][] Hadamard, double[] HadamardVariance);

        private sealed class CompressionArm(string name, double[][] rows, bool int8, int bytes)
        {
            public string Name => name;
            public double[][] Rows => rows;
            public bool Int8 => int8;
            public int Bytes => bytes;
            public double Step { get; set; } = 1;
        }

        [Test]
        public void CodonCompressionAccuracy()
        {
            var corpus = LoadCorpus();
            var pool = corpus.Pool;
            var trainingGenomes = corpus.TrainQueries.Select(q => pool[q].Genome).ToHashSet();
            var trainingGenes = pool.Where(g => trainingGenomes.Contains(g.Genome)).ToList();
            var codonWeights = InverseVariance(trainingGenes.Select(g => g.Codon), codonFeatures);
            var transforms = FitTransforms(trainingGenes, codonWeights);
            AssertHadamardOrthonormal(transforms.Hadamard);
            var lines = new List<string>();
            double cumulative = 0, total = transforms.PcaVariance.Sum();
            lines.Add("PCA component,Variance share,Cumulative," + string.Join(",", Enumerable.Range(1, codonFeatures)));
            lines.Add("," + string.Join(",", transforms.PcaVariance.Select(v => Format(v / total))) + ",");
            lines.Add("," + string.Join(",", transforms.PcaVariance.Select(v => Format((cumulative += v) / total))) + ",");
            lines.Add("Hadamard rows by training variance (share)," + string.Join(",", transforms.HadamardVariance.OrderDescending().Select(v => Format(v / total))));
            TestContext.Out.WriteLine("PCA cumulative variance: " + string.Join(" ", Enumerable.Range(0, codonFeatures)
                .Select(k => $"{k + 1}:{transforms.PcaVariance.Take(k + 1).Sum() / total:F2}")));

            var arms = CompressionArms(transforms);
            foreach (var arm in arms.Where(a => a.Int8))
            {
                var values = trainingGenes.SelectMany(g => Project(g.Codon, transforms, arm.Rows)).Select(Math.Abs).ToArray();
                Array.Sort(values);
                arm.Step = values[(int)(0.999 * (values.Length - 1))] / 127;
            }

            // Training queries and their memoized key as in CodonFeatureImportance; test queries as in CodonPairTerms.
            var random = new Random(seed + 1);
            var trainQueries = Enumerable.Range(0, pool.Count).Where(g => trainingGenomes.Contains(pool[g].Genome)).GroupBy(g => pool[g].Genome)
                .SelectMany(genome => genome.OrderBy(_ => random.Next()).Take(trainingQueriesPerGenome)).ToList();
            var testQueries = corpus.TestQueries;
            var trainCandidates = trainQueries.Select(q => corpus.Candidates(pool[q])).ToArray();
            var testCandidates = testQueries.Select(q => corpus.Candidates(pool[q])).ToArray();
            var testExactCandidates = testQueries.Select(q => SameLengthRule(pool, pool[q]).ToList()).ToArray();

            // Columns: 0 today, 1 W3's C, then the arms.
            int columns = 2 + arms.Count;
            var trainBest = new int[trainQueries.Count][];
            var testBest = new int[testQueries.Count][];
            var testExactBest = new int[testQueries.Count][];
            for (int n = 0; n < trainQueries.Count; n++) trainBest[n] = new int[columns];
            for (int n = 0; n < testQueries.Count; n++) (testBest[n], testExactBest[n]) = (new int[columns], new int[columns]);
            Parallel.For(0, trainQueries.Count, n =>
            {
                var query = pool[trainQueries[n]];
                trainBest[n][1] = BestOf(trainCandidates[n], c => CodonScore(query.CodonQuery, pool[c].Codon, codonFeatures, codonWeights));
            });
            Parallel.For(0, testQueries.Count, n =>
            {
                var query = pool[testQueries[n]];
                double? Today(int c) => CodonScore(query.QueryWindows, pool[c].Windows, F, weights);
                double? Codon(int c) => CodonScore(query.CodonQuery, pool[c].Codon, codonFeatures, codonWeights);
                (testBest[n][0], testBest[n][1]) = (BestOf(testCandidates[n], Today), BestOf(testCandidates[n], Codon));
                (testExactBest[n][0], testExactBest[n][1]) = (BestOf(testExactCandidates[n], Today), BestOf(testExactCandidates[n], Codon));
            });

            for (int a = 0; a < arms.Count; a++)
            {
                var arm = arms[a];
                int column = 2 + a, width = arm.Rows.Length;
                var stored = pool.Select(g => Encode(g.Codon, transforms, arm, stored: true)).ToArray();
                double? Score(float[] query, int c) => ArmScore(query, stored[c], width);
                Parallel.For(0, trainQueries.Count, n =>
                {
                    var query = Encode(pool[trainQueries[n]].CodonQuery, transforms, arm, stored: false);
                    trainBest[n][column] = BestOf(trainCandidates[n], c => Score(query, c));
                });
                Parallel.For(0, testQueries.Count, n =>
                {
                    var query = Encode(pool[testQueries[n]].CodonQuery, transforms, arm, stored: false);
                    testBest[n][column] = BestOf(testCandidates[n], c => Score(query, c));
                    testExactBest[n][column] = BestOf(testExactCandidates[n], c => Score(query, c));
                });
                TestContext.Out.WriteLine($"  scored {arm.Name}");
            }

            // Homolog keys: training reachability fixed by the prefilter and W3's C (as W3c), test by every column's best.
            var trainKeys = new Dictionary<int, (bool Is, double Identity)>[trainQueries.Count];
            Parallel.For(0, trainQueries.Count, n =>
            {
                var query = pool[trainQueries[n]];
                trainKeys[n] = corpus.Key(query, corpus.Prefiltered(query, trainCandidates[n]).Append(trainBest[n][1]).Where(g => g >= 0));
                var reachable = trainKeys[n].Values.Any(h => h.Is);
                foreach (var (gene, hit) in corpus.Key(query, trainBest[n].Where(g => g >= 0 && !trainKeys[n].ContainsKey(g)).Distinct().ToList()))
                    trainKeys[n][gene] = hit;
                if (!reachable) trainKeys[n] = null!;
            });
            var trainReachable = Enumerable.Range(0, trainQueries.Count).Where(n => trainKeys[n] is not null).ToList();
            double TrainTop1(int column) =>
                trainReachable.Count(n => trainBest[n][column] >= 0 && trainKeys[n][trainBest[n][column]].Is) / (double)trainReachable.Count;

            var outcomes = new CodonOutcome[testQueries.Count];
            Parallel.For(0, testQueries.Count, n =>
            {
                int index = testQueries[n];
                var query = pool[index];
                var key = corpus.Key(query, corpus.Prefiltered(query, testCandidates[n]).Concat(testBest[n]).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    testBest[n].Select(g => g >= 0 && key[g].Is).ToArray(), testExactBest[n].Select(g => g == index).ToArray());
            });
            var reachableTest = outcomes.Where(o => o.Reachable).ToList();
            var everyQuery = outcomes.ToList();
            double Share(List<CodonOutcome> set, Func<CodonOutcome, bool[]> hits, int column) => set.Count(o => hits(o)[column]) / (double)set.Count;

            lines.Add("");
            lines.Add($"Arm,Values per window,Bytes per window,Training homolog top-1 ({trainReachable.Count}),Test homolog top-1 ({reachableTest.Count})," +
                $"Vs today,Vs W3 C,Exact top-1 ({everyQuery.Count}),Vs today");
            lines.Add($"today,9,18,,{Format(Share(reachableTest, o => o.Homolog, 0))},,,{Format(Share(everyQuery, o => o.Exact, 0))},");
            var names = new[] { "W3 C (float16, weighted)" }.Concat(arms.Select(a => a.Name)).ToArray();
            var widths = new[] { codonFeatures }.Concat(arms.Select(a => a.Rows.Length)).ToArray();
            var bytes = new[] { 2 * codonFeatures }.Concat(arms.Select(a => a.Bytes)).ToArray();
            for (int i = 0; i < names.Length; i++)
            {
                int column = 1 + i;
                lines.Add(string.Join(",", names[i], widths[i], bytes[i], Format(TrainTop1(column)), Format(Share(reachableTest, o => o.Homolog, column)),
                    Points(PairedAgainst(reachableTest, o => o.Homolog, column, 0)), column == 1 ? "" : Points(PairedAgainst(reachableTest, o => o.Homolog, column, 1)),
                    Format(Share(everyQuery, o => o.Exact, column)), Points(PairedAgainst(everyQuery, o => o.Exact, column, 0))));
            }

            // The rule: smallest bytes within 1 point of W3's C on training (ties: higher training top-1), judged once on test.
            double cTrain = TrainTop1(1);
            int pick = Enumerable.Range(0, arms.Count).Where(a => TrainTop1(2 + a) >= cTrain - withinFull)
                .OrderBy(a => arms[a].Bytes).ThenByDescending(a => TrainTop1(2 + a)).First();
            int pickColumn = 2 + pick;
            var cGain = PairedAgainst(reachableTest, o => o.Homolog, 1, 0);
            var pickGain = PairedAgainst(reachableTest, o => o.Homolog, pickColumn, 0);
            var pickExact = PairedAgainst(everyQuery, o => o.Exact, pickColumn, 0);
            bool go = pickGain.Delta >= keepShare * cGain.Delta && pickGain.Low > 0 && pickExact.Delta >= -confirmExactLoss;
            lines.Add("");
            lines.Add($"Rule (smallest bytes within 1 point of W3 C on training: {arms[pick].Name}, {arms[pick].Bytes} B; keeps >= {keepShare:P0} of C's " +
                $"{100 * cGain.Delta:F1} points with CI above 0, exact loss <= 1 point),homolog {Points(pickGain)}; exact {Points(pickExact)}: " +
                (go ? "go: adopt for W3b" : "no-go: W3b keeps float16 x 27"));

            File.WriteAllLines("ProteinCodonCompression.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachableTest.Count, Is.GreaterThan(50), "too few test queries with a homolog to judge");
        }

        // W3b phase 1: ZCurveCodonProfile's provisional constants, fitted as W3d did (training genomes, whitening by 1/variance, mean of
        // the whitened windows, int8 step = 99.9th percentile of |centred value| / 127), printed as C# for the library. Phase 2 refits them
        // on a catalogue sample.
        [Test]
        public void CodonConstantsFromBundledGenomes()
        {
            var corpus = LoadCorpus();
            var trainingGenomes = corpus.TrainQueries.Select(q => corpus.Pool[q].Genome).ToHashSet();
            var training = corpus.Pool.Where(g => trainingGenomes.Contains(g.Genome)).ToList();
            var t = FitTransforms(training, InverseVariance(training.Select(g => g.Codon), codonFeatures));
            var identity = Enumerable.Range(0, codonFeatures).Select(i => Enumerable.Range(0, codonFeatures).Select(j => i == j ? 1.0 : 0).ToArray()).ToArray();
            var values = training.SelectMany(g => Project(g.Codon, t, identity)).Select(Math.Abs).ToArray();
            Array.Sort(values);
            string Csharp(IEnumerable<double> v) => string.Join(", ", v.Select(x => x.ToString("R", System.Globalization.CultureInfo.InvariantCulture)));
            TestContext.Out.WriteLine($"scale: {Csharp(t.Scale)}");
            TestContext.Out.WriteLine($"mean: {Csharp(t.Mean)}");
            TestContext.Out.WriteLine($"step: {(values[(int)(0.999 * (values.Length - 1))] / 127).ToString("R", System.Globalization.CultureInfo.InvariantCulture)}");
            TestContext.Out.WriteLine($"windows: {values.Length / codonFeatures}");
        }

        // W3b phase 2 check: the library's constants (ZCurveCodonProfile.Scale / Mean / Step, fitted on a catalogue sample) on W3's test
        // half, as int8 x 27, against today and W3's C. Rule fixed before the run: homolog top-1 within 1 point of W3's C, exact top-1
        // no more than 1 point under today's.
        [Test]
        public void LibraryConstantsKeepAccuracy()
        {
            var corpus = LoadCorpus();
            var pool = corpus.Pool;
            var trainingGenes = pool.Where(g => corpus.TrainQueries.Select(q => pool[q].Genome).Contains(g.Genome)).ToList();
            var codonWeights = InverseVariance(trainingGenes.Select(g => g.Codon), codonFeatures);
            var library = new CodonTransforms(ZCurveCodonProfile.Scale.ToArray(), ZCurveCodonProfile.Mean.ToArray(), [], [], [], []);
            var identity = Enumerable.Range(0, codonFeatures).Select(i => Enumerable.Range(0, codonFeatures).Select(j => i == j ? 1.0 : 0).ToArray()).ToArray();
            var arm = new CompressionArm("library int8 x 27", identity, true, codonFeatures) { Step = ZCurveCodonProfile.Step };
            var stored = pool.Select(g => Encode(g.Codon, library, arm, stored: true)).ToArray();

            var queries = corpus.TestQueries;
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var encoded = Encode(query.CodonQuery, library, arm, stored: false);
                Func<int, double?>[] scorers =
                [
                    c => CodonScore(query.QueryWindows, pool[c].Windows, F, weights),
                    c => CodonScore(query.CodonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => ArmScore(encoded, stored[c], codonFeatures),
                ];
                var homologCandidates = corpus.Candidates(query);
                var exactCandidates = SameLengthRule(pool, query).ToList();
                var homologBest = scorers.Select(s => BestOf(homologCandidates, s)).ToArray();
                var exactBest = scorers.Select(s => BestOf(exactCandidates, s)).ToArray();
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var reachable = outcomes.Where(o => o.Reachable).ToList();
            var all = outcomes.ToList();
            double Share(List<CodonOutcome> set, Func<CodonOutcome, bool[]> hits, int a) => set.Count(o => hits(o)[a]) / (double)set.Count;
            var vsC = PairedAgainst(reachable, o => o.Homolog, 2, 1);
            var exactVsToday = PairedAgainst(all, o => o.Exact, 2, 0);
            TestContext.Out.WriteLine($"homolog top-1 ({reachable.Count}): today {Share(reachable, o => o.Homolog, 0):F4}, W3 C {Share(reachable, o => o.Homolog, 1):F4}, " +
                $"library int8 {Share(reachable, o => o.Homolog, 2):F4} ({Points(vsC)} vs C)");
            TestContext.Out.WriteLine($"exact top-1 ({all.Count}): today {Share(all, o => o.Exact, 0):F4}, W3 C {Share(all, o => o.Exact, 1):F4}, " +
                $"library int8 {Share(all, o => o.Exact, 2):F4} ({Points(exactVsToday)} vs today)");
            Assert.That(vsC.Delta, Is.GreaterThanOrEqualTo(-0.01), "homolog top-1 within 1 point of W3's C");
            Assert.That(exactVsToday.Delta, Is.GreaterThanOrEqualTo(-0.01), "exact top-1 no more than 1 point under today's");
        }

        private static CodonTransforms FitTransforms(List<Gene> training, double[] codonWeights)
        {
            var scale = codonWeights.Select(Math.Sqrt).ToArray();
            var mean = new double[codonFeatures];
            long windows = 0;
            foreach (var gene in training)
                for (int w = 0; w < gene.Codon.Length / codonFeatures; w++, windows++)
                    for (int f = 0; f < codonFeatures; f++) mean[f] += scale[f] * gene.Codon[w * codonFeatures + f];
            for (int f = 0; f < codonFeatures; f++) mean[f] /= windows;

            var covariance = new double[codonFeatures, codonFeatures];
            var z = new double[codonFeatures];
            foreach (var gene in training)
                for (int w = 0; w < gene.Codon.Length / codonFeatures; w++)
                {
                    for (int f = 0; f < codonFeatures; f++) z[f] = scale[f] * gene.Codon[w * codonFeatures + f] - mean[f];
                    for (int i = 0; i < codonFeatures; i++)
                        for (int j = 0; j < codonFeatures; j++) covariance[i, j] += z[i] * z[j];
                }
            for (int i = 0; i < codonFeatures; i++)
                for (int j = 0; j < codonFeatures; j++) covariance[i, j] /= windows;

            var (values, vectors) = Ordination.SymmetricEigen(covariance);
            var order = Enumerable.Range(0, codonFeatures).OrderByDescending(c => values[c]).ToArray();
            var pca = order.Select(c => Enumerable.Range(0, codonFeatures).Select(r => vectors[r, c]).ToArray()).ToArray();
            var hadamard = HadamardRows(32, codonFeatures);
            var hadamardVariance = hadamard.Select(row =>
            {
                double sum = 0;
                for (int i = 0; i < codonFeatures; i++)
                    for (int j = 0; j < codonFeatures; j++) sum += row[i] * row[j] * covariance[i, j];
                return sum;
            }).ToArray();
            return new CodonTransforms(scale, mean, pca, order.Select(c => values[c]).ToArray(), hadamard, hadamardVariance);
        }

        // Rows of the size x size Walsh-Hadamard matrix (Sylvester order), scaled to orthonormal, cut to the first `columns` columns.
        private static double[][] HadamardRows(int size, int columns) =>
            Enumerable.Range(0, size).Select(i => Enumerable.Range(0, columns)
                .Select(j => (System.Numerics.BitOperations.PopCount((uint)(i & j)) % 2 == 0 ? 1 : -1) / Math.Sqrt(size)).ToArray()).ToArray();

        private static void AssertHadamardOrthonormal(double[][] rows)
        {
            var full = HadamardRows(rows.Length, rows.Length);
            for (int i = 0; i < full.Length; i++)
                for (int j = 0; j < full.Length; j++)
                {
                    double dot = full[i].Zip(full[j], (a, b) => a * b).Sum();
                    Assert.That(dot, Is.EqualTo(i == j ? 1 : 0).Within(1e-12), "Hadamard rows orthonormal");
                }
        }

        private static List<CompressionArm> CompressionArms(CodonTransforms t)
        {
            var identity = Enumerable.Range(0, codonFeatures).Select(i => Enumerable.Range(0, codonFeatures).Select(j => i == j ? 1.0 : 0).ToArray()).ToArray();
            var hadamardOrder = Enumerable.Range(0, t.Hadamard.Length).OrderByDescending(i => t.HadamardVariance[i]).ToArray();
            var arms = new List<CompressionArm>
            {
                new("C whitened, float16 x 27", identity, false, 2 * codonFeatures),
                new("C whitened, int8 x 27", identity, true, codonFeatures),
                new("Hadamard 32, float16 (all rows: exact)", t.Hadamard, false, 2 * 32),
            };
            foreach (int k in compressionKs)
            {
                var pca = t.Pca.Take(k).ToArray();
                int padded = (int)System.Numerics.BitOperations.RoundUpToPowerOf2((uint)k);
                var mixer = HadamardRows(padded, k);
                var mixed = mixer.Select(row => Enumerable.Range(0, codonFeatures).Select(f => Enumerable.Range(0, k).Sum(r => row[r] * pca[r][f])).ToArray()).ToArray();
                arms.Add(new($"PCA-{k}, float16", pca, false, 2 * k));
                arms.Add(new($"Hadamard-{k}, float16", hadamardOrder.Take(k).Select(i => t.Hadamard[i]).ToArray(), false, 2 * k));
                arms.Add(new($"PCA-{k}, int8", pca, true, k));
                arms.Add(new($"PCA-{k} + Hadamard {padded}, int8", mixed, true, padded));
            }
            return arms;
        }

        // The whitened, centred windows through the arm's rows, before any rounding.
        private static IEnumerable<double> Project(double[] codon, CodonTransforms t, double[][] rows)
        {
            var z = new double[codonFeatures];
            for (int w = 0; w < codon.Length / codonFeatures; w++)
            {
                for (int f = 0; f < codonFeatures; f++) z[f] = t.Scale[f] * codon[w * codonFeatures + f] - t.Mean[f];
                foreach (var row in rows)
                {
                    double y = 0;
                    for (int f = 0; f < codonFeatures; f++) y += row[f] * z[f];
                    yield return y;
                }
            }
        }

        // Stored side: float16 or int8 (in steps); query side: float, or int8 for the int8 arms.
        private static float[] Encode(double[] codon, CodonTransforms t, CompressionArm arm, bool stored)
        {
            var values = Project(codon, t, arm.Rows).ToArray();
            var encoded = new float[values.Length];
            for (int i = 0; i < values.Length; i++)
                encoded[i] = arm.Int8 ? (float)Math.Clamp(Math.Round(values[i] / arm.Step), -127, 127)
                    : stored ? (float)(Half)values[i] : (float)values[i];
            return encoded;
        }

        private static double? ArmScore(float[] query, float[] gene, int width)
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
    }
}
