using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // W2 (platform, 2026-11-24): a Markov chain over windows as a find-similar score. Each 500 bp window gets a state (27: three bins
    // per axis, x and y split at +-t with t the pooled 1/3 quantile of |x| or |y| so a strand flip maps bins onto bins, z at its
    // pooled tertiles; 8: x and y by sign, z at its median), and a genome is its window-to-window transition counts, both strands
    // added (the reverse-complement series is the windows reversed with x and y negated). Compared by Jensen-Shannon divergence of
    // the joint pair distribution ("Markov"), of the state frequencies alone ("States", order-free), and of log(P(i,j) / p(i) p(j))
    // by Euclidean distance ("Order", composition removed, as log rho* does for bases). "Markov shuffled" is the same chain over the
    // genome's windows in random order: it keeps the window values and loses only their order. Bacteria only: a virus keeps 8-80
    // windows, too few for a transition matrix, and a gene 3-6.
    //
    // Rule fixed before the run (27 states): go on to the catalogue only if Markov beats Markov shuffled by >= 0.01 AUC (order
    // carries signal) and Markov, or Markov + Compare, beats Compare by >= 0.01 (same genus or same phylum AUC). Otherwise no-go,
    // which also answers S9.8 F1's question (does window order carry signal?).
    public class WindowMarkovBenchmark
    {
        private const int fineWindowSize = 500;
        private const double ruleDelta = 0.01;
        private const double pseudocount = 0.5;
        private const int shuffleSeed = 20261124;

        private readonly Dictionary<(string Scheme, string Arm), (double Close, double Related)> results = new();
        private readonly Dictionary<(string Scheme, string Arm), double[]> scoresOf = new();

        private sealed record StateScheme(string Name, int Count, Func<(double X, double Y, double Z), int> Of);

        [Test]
        public void MarkovChainOverWindows()
        {
            var genomes = GenomeTaxonomy.Genomes.ToList();
            var loaded = genomes.AsParallel().AsOrdered().Select(g =>
            {
                var sequence = FastaReader.ReadPrimaryRecord(GenomeCatalog.PathTo(g.FileName)).Sequence;
                return (Profile: new ZCurveWindowedProfile(sequence, fineWindowSize),
                    LogRho: GenomeSignatures.KarlinLogRho(GenomeSignatures.DinucleotideCounts(sequence)));
            }).ToList();

            var pairs = new List<(int A, int B, bool Close, bool Related)>();
            for (int a = 0; a < genomes.Count; a++)
                for (int b = a + 1; b < genomes.Count; b++)
                {
                    var level = GenomeTaxonomy.Classify(genomes[a], genomes[b]);
                    pairs.Add((a, b, level is RelationshipLevel.SameSpecies or RelationshipLevel.SameGenus, level is not RelationshipLevel.DifferentPhylum));
                }

            var pooled = loaded.SelectMany(l => l.Profile.Windows).ToList();
            double tx = Quantile(pooled.Select(w => Math.Abs(w.X)), 1.0 / 3), ty = Quantile(pooled.Select(w => Math.Abs(w.Y)), 1.0 / 3);
            double z1 = Quantile(pooled.Select(w => w.Z), 1.0 / 3), z2 = Quantile(pooled.Select(w => w.Z), 2.0 / 3), zMedian = Quantile(pooled.Select(w => w.Z), 0.5);
            static int Three(double v, double t) => v < -t ? 0 : v > t ? 2 : 1;
            var schemes = new[]
            {
                new StateScheme("27", 27, w => 9 * Three(w.X, tx) + 3 * Three(w.Y, ty) + (w.Z < z1 ? 0 : w.Z < z2 ? 1 : 2)),
                new StateScheme("8", 8, w => 4 * (w.X > 0 ? 1 : 0) + 2 * (w.Y > 0 ? 1 : 0) + (w.Z < zMedian ? 0 : 1)),
            };

            var compare = pairs.Select(p => ZCurveWindowedProfile.Compare(loaded[p.A].Profile, loaded[p.B].Profile)).ToArray();
            var meanZ = loaded.Select(l => l.Profile.Windows.Average(w => w.Z)).ToArray();
            var arms = new List<(string Name, double[] Scores)>
            {
                ("Compare (today)", compare),
                ("GC alone", pairs.Select(p => -Math.Abs(meanZ[p.A] - meanZ[p.B])).ToArray()),
                ("log rho*", pairs.Select(p => -Euclidean(loaded[p.A].LogRho, loaded[p.B].LogRho)).ToArray()),
            };

            using var report = File.CreateText("WindowMarkov_Retrieval.csv");
            report.WriteLine("States, Arm, AucClose, AucRelated");
            foreach (var arm in arms) Write("-", arm.Name, arm.Scores);

            foreach (var scheme in schemes)
            {
                var counts = loaded.Select(l => Transitions(l.Profile.Windows, scheme)).ToArray();
                var shuffled = loaded.Select((l, g) =>
                {
                    var windows = l.Profile.Windows.ToArray();
                    new Random(shuffleSeed + g).Shuffle(windows);
                    return Transitions(windows, scheme);
                }).ToArray();

                var joint = counts.Select(Joint).ToArray();
                var jointShuffled = shuffled.Select(Joint).ToArray();
                var states = joint.Select(Marginal).ToArray();
                var order = joint.Select(LogOdds).ToArray();

                var markov = pairs.Select(p => -JensenShannon(joint[p.A], joint[p.B])).ToArray();
                Write(scheme.Name, "Markov", markov);
                Write(scheme.Name, "Markov shuffled", pairs.Select(p => -JensenShannon(jointShuffled[p.A], jointShuffled[p.B])).ToArray());
                Write(scheme.Name, "States", pairs.Select(p => -JensenShannon(states[p.A], states[p.B])).ToArray());
                Write(scheme.Name, "Order", pairs.Select(p => -Euclidean(order[p.A], order[p.B])).ToArray());
                Write(scheme.Name, "Markov + Compare", Standardized(markov).Zip(Standardized(compare), (m, c) => m + c).ToArray());
            }

            Verdict("27");
            Verdict("8");

            // Context, not the verdict: the arms the rule didn't test, against Compare, with a 95% genome bootstrap (genomes drawn
            // with replacement, pairs among the drawn ones, a genome never paired with its own copy). 2 schemes x 5 arms x 2 AUCs were
            // looked at, so the largest of them is expected to look good by chance.
            TestContext.Out.WriteLine($"positive pairs: close {pairs.Count(p => p.Close)}, related {pairs.Count(p => p.Related)} of {pairs.Count}");
            foreach (var key in new[] { ("27", "Markov"), ("27", "Order"), ("8", "Markov"), ("8", "Order"), ("-", "log rho*"), ("-", "GC alone") })
                foreach (var related in new[] { false, true })
                {
                    var (difference, low, high) = BootstrapOverCompare(scoresOf[key], related);
                    TestContext.Out.WriteLine($"states={key.Item1,-2} {key.Item2,-9} {(related ? "related" : "close"),-7} - Compare {difference:+0.0000;-0.0000} " +
                        $"(95% CI {low:+0.000;-0.000} to {high:+0.000;-0.000})");
                }
            Assert.Pass();

            (double Difference, double Low, double High) BootstrapOverCompare(double[] scores, bool related)
            {
                var index = new Dictionary<(int, int), int>();
                for (int i = 0; i < pairs.Count; i++) index[(pairs[i].A, pairs[i].B)] = i;
                double Difference(IEnumerable<int> chosen)
                {
                    var list = chosen.ToList();
                    var labels = list.Select(i => related ? pairs[i].Related : pairs[i].Close).ToList();
                    if (!labels.Contains(true) || !labels.Contains(false)) return double.NaN;
                    return Auc(list.Select((i, k) => (labels[k], scores[i]))) - Auc(list.Select((i, k) => (labels[k], compare[i])));
                }

                var rng = new Random(shuffleSeed);
                var draws = new List<double>();
                for (int r = 0; r < 2000; r++)
                {
                    var drawn = Enumerable.Range(0, genomes.Count).Select(_ => rng.Next(genomes.Count)).ToArray();
                    var chosen = new List<int>();
                    for (int a = 0; a < drawn.Length; a++)
                        for (int b = a + 1; b < drawn.Length; b++)
                            if (drawn[a] != drawn[b]) chosen.Add(index[(Math.Min(drawn[a], drawn[b]), Math.Max(drawn[a], drawn[b]))]);
                    double d = Difference(chosen);
                    if (!double.IsNaN(d)) draws.Add(d);
                }
                draws.Sort();
                return (Difference(Enumerable.Range(0, pairs.Count)), draws[(int)(0.025 * draws.Count)], draws[(int)(0.975 * draws.Count) - 1]);
            }

            (double Close, double Related) Write(string scheme, string name, double[] scores)
            {
                double close = Auc(pairs.Select((p, i) => (p.Close, scores[i])));
                double related = Auc(pairs.Select((p, i) => (p.Related, scores[i])));
                results[(scheme, name)] = (close, related);
                scoresOf[(scheme, name)] = scores;
                report.WriteLine($"{scheme}, {name}, {close}, {related}");
                TestContext.Out.WriteLine($"states={scheme,-2} {name,-18} AUC close={close:F4} related={related:F4}");
                return (close, related);
            }

            void Verdict(string scheme)
            {
                var markov = results[(scheme, "Markov")];
                var shuffledMarkov = results[(scheme, "Markov shuffled")];
                var combined = results[(scheme, "Markov + Compare")];
                var today = results[("-", "Compare (today)")];
                double orderSignal = Math.Max(markov.Close - shuffledMarkov.Close, markov.Related - shuffledMarkov.Related);
                double overCompare = new[]
                {
                    markov.Close - today.Close, markov.Related - today.Related, combined.Close - today.Close, combined.Related - today.Related,
                }.Max();
                bool go = orderSignal >= ruleDelta && overCompare >= ruleDelta;
                TestContext.Out.WriteLine($"states={scheme}: Markov over shuffled {orderSignal:+0.0000;-0.0000}, best over Compare {overCompare:+0.0000;-0.0000} " +
                    $"(rule {ruleDelta} each{(scheme == "27" ? "" : ", context only")}): {(go ? "go on to the catalogue" : "no-go")}");
            }
        }

        // Both strands: the reverse-complement series is the windows in reverse order with x and y negated (z is the same on both).
        private static double[,] Transitions(IReadOnlyList<(double X, double Y, double Z)> windows, StateScheme scheme)
        {
            var counts = new double[scheme.Count, scheme.Count];
            var forward = windows.Select(scheme.Of).ToArray();
            var reverse = windows.Reverse().Select(w => scheme.Of((-w.X, -w.Y, w.Z))).ToArray();
            foreach (var series in new[] { forward, reverse })
                for (int n = 0; n + 1 < series.Length; n++)
                    counts[series[n], series[n + 1]]++;
            return counts;
        }

        private static double[] Joint(double[,] counts)
        {
            int s = counts.GetLength(0);
            var joint = new double[s * s];
            for (int i = 0; i < s; i++)
                for (int j = 0; j < s; j++)
                    joint[i * s + j] = counts[i, j] + pseudocount;
            double total = joint.Sum();
            return joint.Select(v => v / total).ToArray();
        }

        private static double[] Marginal(double[] joint)
        {
            int s = (int)Math.Round(Math.Sqrt(joint.Length));
            var marginal = new double[s];
            for (int i = 0; i < s; i++)
                for (int j = 0; j < s; j++)
                    marginal[i] += joint[i * s + j];
            return marginal;
        }

        // log(P(i,j) / p(i) p(j)): what the order adds beyond the state frequencies (both strands are added, so rows and columns
        // share one marginal up to the series ends).
        private static double[] LogOdds(double[] joint)
        {
            int s = (int)Math.Round(Math.Sqrt(joint.Length));
            var marginal = Marginal(joint);
            var logOdds = new double[joint.Length];
            for (int i = 0; i < s; i++)
                for (int j = 0; j < s; j++)
                    logOdds[i * s + j] = Math.Log(joint[i * s + j] / (marginal[i] * marginal[j]));
            return logOdds;
        }

        private static double JensenShannon(double[] p, double[] q)
        {
            double divergence = 0;
            for (int i = 0; i < p.Length; i++)
            {
                double m = (p[i] + q[i]) / 2;
                divergence += 0.5 * p[i] * Math.Log(p[i] / m) + 0.5 * q[i] * Math.Log(q[i] / m);
            }
            return divergence;
        }

        private static double Euclidean(double[] a, double[] b) => Math.Sqrt(a.Zip(b, (x, y) => (x - y) * (x - y)).Sum());

        private static double[] Standardized(double[] values)
        {
            double mean = values.Average();
            double sd = Math.Sqrt(values.Sum(v => (v - mean) * (v - mean)) / values.Length);
            return values.Select(v => (v - mean) / sd).ToArray();
        }

        private static double Quantile(IEnumerable<double> values, double q)
        {
            var sorted = values.OrderBy(v => v).ToArray();
            return sorted[(int)Math.Clamp(Math.Round(q * (sorted.Length - 1)), 0, sorted.Length - 1)];
        }

        private static double Auc(IEnumerable<(bool Positive, double Score)> rows)
        {
            var list = rows.ToList();
            return RetrievalClassificationBenchmark.ComputeAuc(
                list.Where(r => r.Positive).Select(r => r.Score).ToList(),
                list.Where(r => !r.Positive).Select(r => r.Score).ToList());
        }
    }
}
