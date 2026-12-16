using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // W3 (platform, 2026-11-24): codon-pair terms in gene windows. Today a window averages x, y, z over codon positions 1 and 2 mixed
    // together (9 numbers with P0-P2), so it never records which position-1 base sits with which position-2 base in the same codon,
    // the pairing that nearly fixes the amino acid. The codon Z-curve (each base as 1, x, y, z; a codon as the product over its
    // positions; 64 = 1 + 9 + 27 + 27 terms) keeps it in the position-1 x position-2 terms: x1 x2, x1 y2, ... z1 z2.
    //
    // Per window, 27 numbers: P0-P2 of x, y, z at position 1 alone (9), at position 2 alone (9), and the means of the 9 pair products
    // (9). From the DNA exactly (rounded to float16, as stored); from the protein, each residue's terms averaged over its synonymous
    // codons, product by product. Arms on the test half, all scored as today (1 - mean over windows of the weighted Euclidean distance):
    // A today (library weights); B today + the 9 pair means; C positions apart + pair means (27); "A refit" today's 9 with weights
    // fitted as B's and C's are (context: separates a weights effect from the terms). New weights are 1 / variance over the training
    // genomes' DNA windows. Same corpus, split and homolog key as LogOddsCreditsAgainstEuclidean; also exact top-1 (the query's own
    // gene first among every gene its length rule admits, own genus included), the catalogue's "exact gene first".
    // Rule fixed before the run: B or C gains >= 2 points of homolog top-1 or exact top-1 with the 95% genome-bootstrap interval above
    // 0 -> a card to build it (gene re-download, larger rows); otherwise no-go. Writes ProteinCodonPairs.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int codonFeatures = 27;

        private sealed record CodonOutcome(int Genome, int Band, bool Reachable, bool[] Homolog, bool[] Exact);

        private static readonly string[] codonArms =
            { "A today", "B today + pairs", "C positions apart + pairs", "A refit (context)", "D positions apart, no pairs (context)" };

        [Test]
        public void CodonPairTerms()
        {
            var corpus = LoadCorpus();
            var pool = corpus.Pool;
            // Indexing checks: positions 1 and 2, weighted by how many of the window's bases each holds (an odd window, as 21 bases
            // of a 53 aa gene, holds 11 and 10), give today's mixed mean up to float16 rounding; Met has one codon (ATG), so its
            // expected terms equal the DNA's.
            double largest = pool.Max(g =>
            {
                int window = ZCurveGeneProfile.WindowOf(g.Protein.Length);
                return Enumerable.Range(0, g.Windows.Length / F).Select(w =>
                {
                    int first = (w * window + 1) / 2, firstEnd = ((w + 1) * window + 1) / 2;
                    int n1 = firstEnd - first, n2 = window - n1;
                    return Enumerable.Range(0, 3).Max(axis => Math.Abs(
                        (n1 * g.Codon[w * codonFeatures + axis] + n2 * g.Codon[w * codonFeatures + 9 + axis]) / window - g.Windows[w * F + axis]));
                }).DefaultIfEmpty(0).Max();
            });
            Assert.That(largest, Is.LessThan(0.002), "positions apart vs today's mean");
            Assert.That(SynonymTable(ZCurveGeneProfile.standardCode)['M' - 'A'], Is.EqualTo(Descriptor(BaseAxes('A'), BaseAxes('T'))), "Met's expected terms");

            var trainingGenomes = corpus.TrainQueries.Select(q => pool[q].Genome).ToHashSet();
            var training = pool.Where(g => trainingGenomes.Contains(g.Genome)).ToList();
            var codonWeights = InverseVariance(training.Select(g => g.Codon), codonFeatures);
            var refitWeights = InverseVariance(training.Select(g => g.Windows), F);
            var pairWeights = codonWeights[18..];
            TestContext.Out.WriteLine("1/variance weights, pair terms: " + string.Join(" ", pairWeights.Select(w => w.ToString("F0"))));
            double scale = weights.Sum() / refitWeights.Sum();
            TestContext.Out.WriteLine("today's 9, library: " + string.Join(" ", weights.Select(w => w.ToString("F3"))) +
                "; refit, scaled to the same sum: " + string.Join(" ", refitWeights.Select(w => (w * scale).ToString("F3"))));

            // Per arm: features per window, weights, and how a gene's DNA and query vectors are built.
            var arms = new (int PerWindow, double[] Weights, Func<Gene, double[]> Dna, Func<Gene, double[]> Query)[]
            {
                (F, weights, g => g.Windows, g => g.QueryWindows),
                (F + 9, [.. refitWeights, .. pairWeights], g => Joined(g.Windows, F, g.Codon, 18), g => Joined(g.QueryWindows, F, g.CodonQuery, 18)),
                (codonFeatures, codonWeights, g => g.Codon, g => g.CodonQuery),
                (F, refitWeights, g => g.Windows, g => g.QueryWindows),
                (18, codonWeights[..18], g => Prefix(g.Codon, 18), g => Prefix(g.CodonQuery, 18)),
            };
            int armCount = arms.Length;
            var dna = arms.Select(a => pool.Select(a.Dna).ToArray()).ToArray();

            var queries = corpus.TestQueries;
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var vectors = arms.Select(a => a.Query(query)).ToArray();

                int[] Best(IEnumerable<int> candidates)
                {
                    var best = Enumerable.Repeat(double.NegativeInfinity, armCount).ToArray();
                    var gene = Enumerable.Repeat(-1, armCount).ToArray();
                    foreach (int c in candidates)
                        for (int a = 0; a < armCount; a++)
                            if (CodonScore(vectors[a], dna[a][c], arms[a].PerWindow, arms[a].Weights) is double score && score > best[a])
                                (best[a], gene[a]) = (score, c);
                    return gene;
                }

                var homologCandidates = corpus.Candidates(query);
                var homologBest = Best(homologCandidates);
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest.Where(g => g >= 0)));
                var exactBest = Best(SameLengthRule(pool, query));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var reachable = outcomes.Where(o => o.Reachable).ToList();
            var lines = new List<string> { $"Arm,Homolog top-1 ({reachable.Count} test queries with a homolog),Vs today,Exact top-1 ({outcomes.Length} test queries),Vs today" };
            bool go = false;
            for (int a = 0; a < armCount; a++)
            {
                var homolog = Paired(reachable, o => o.Homolog, a);
                var exact = Paired(outcomes.ToList(), o => o.Exact, a);
                if (a is 1 or 2 && (homolog.Delta >= 0.02 && homolog.Low > 0 || exact.Delta >= 0.02 && exact.Low > 0)) go = true;
                lines.Add(string.Join(",", codonArms[a], Format(reachable.Count(o => o.Homolog[a]) / (double)reachable.Count),
                    a == 0 ? "" : Points(homolog), Format(outcomes.Count(o => o.Exact[a]) / (double)outcomes.Length), a == 0 ? "" : Points(exact)));
            }
            foreach (var band in outcomes.Select(o => o.Band).Distinct().Order())
            {
                var inBand = outcomes.Where(o => o.Band == band).ToList();
                var reachableInBand = inBand.Where(o => o.Reachable).ToList();
                lines.Add($"{bandNames[band]} homolog top-1 ({reachableInBand.Count}) A / B / C / D," + string.Join(" / ", new[] { 0, 1, 2, 4 }.Select(a =>
                    Format(reachableInBand.Count(o => o.Homolog[a]) / (double)Math.Max(1, reachableInBand.Count)))) +
                    $",exact top-1 ({inBand.Count}) A / B / C / D," + string.Join(" / ", new[] { 0, 1, 2, 4 }.Select(a => Format(inBand.Count(o => o.Exact[a]) / (double)inBand.Count))));
            }
            lines.Add($"Rule (B or C >= 2 points of homolog or exact top-1 with the genome-bootstrap CI above 0),{(go ? "go: card to build it" : "no-go")}");
            File.WriteAllLines("ProteinCodonPairs.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(50), "too few test queries with a homolog to judge");
        }

        // Arm a against arm 0 on the same queries, with genomes drawn with replacement (each brings all its queries).
        private static (double Delta, double Low, double High) Paired(List<CodonOutcome> outcomes, Func<CodonOutcome, bool[]> hits, int a)
        {
            double Delta(IEnumerable<CodonOutcome> set) => set.Average(o => (hits(o)[a] ? 1.0 : 0) - (hits(o)[0] ? 1.0 : 0));
            var byGenome = outcomes.GroupBy(o => o.Genome).Select(g => g.ToList()).ToList();
            var random = new Random(seed);
            var deltas = new double[bootstrapRounds];
            for (int r = 0; r < bootstrapRounds; r++)
                deltas[r] = Delta(Enumerable.Range(0, byGenome.Count).SelectMany(_ => byGenome[random.Next(byGenome.Count)]).ToList());
            Array.Sort(deltas);
            return (Delta(outcomes), deltas[(int)(0.025 * bootstrapRounds)], deltas[(int)(0.975 * bootstrapRounds) - 1]);
        }

        private static string Points((double Delta, double Low, double High) d) =>
            $"{100 * d.Delta:+0.0;-0.0} points (95% CI {100 * d.Low:+0.0;-0.0} to {100 * d.High:+0.0;-0.0})";

        // ZCurveGeneProfile.Score's form over any number of features per window.
        private static double? CodonScore(double[] query, double[] gene, int perWindow, double[] featureWeights)
        {
            int count = Math.Min(query.Length, gene.Length) / perWindow;
            if (count == 0) return null;
            double total = 0;
            for (int w = 0; w < count; w++)
            {
                double squared = 0;
                for (int f = 0; f < perWindow; f++)
                {
                    double d = query[w * perWindow + f] - gene[w * perWindow + f];
                    squared += featureWeights[f] * (d * d);
                }
                total += Math.Sqrt(squared);
            }
            return 1 - total / count;
        }

        // The length rule of Corpus.Candidates without the genus filter: every gene a search for this protein would score.
        private static IEnumerable<int> SameLengthRule(List<Gene> pool, Gene query, double band = 0.1)
        {
            int length = query.Protein.Length;
            bool longRule = length >= ZCurveGeneProfile.LongResidues;
            for (int g = 0; g < pool.Count; g++)
            {
                int residues = pool[g].Protein.Length;
                if (longRule ? residues >= ZCurveGeneProfile.LongResidues
                    : residues < ZCurveGeneProfile.LongResidues && Math.Abs(residues - length) <= band * length) yield return g;
            }
        }

        // Window by window, the first window's perWindow features of `first` followed by the `fromSecond`-th onward of `second`.
        private static double[] Joined(double[] first, int perWindow, double[] second, int fromSecond)
        {
            int count = Math.Min(first.Length / perWindow, second.Length / codonFeatures);
            int width = perWindow + codonFeatures - fromSecond;
            var joined = new double[count * width];
            for (int w = 0; w < count; w++)
            {
                Array.Copy(first, w * perWindow, joined, w * width, perWindow);
                Array.Copy(second, w * codonFeatures + fromSecond, joined, w * width + perWindow, codonFeatures - fromSecond);
            }
            return joined;
        }

        // The first `keep` of every window's codonFeatures.
        private static double[] Prefix(double[] codon, int keep)
        {
            int count = codon.Length / codonFeatures;
            var prefix = new double[count * keep];
            for (int w = 0; w < count; w++) Array.Copy(codon, w * codonFeatures, prefix, w * keep, keep);
            return prefix;
        }

        private static double[] InverseVariance(IEnumerable<double[]> vectors, int perWindow)
        {
            var sum = new double[perWindow];
            var squares = new double[perWindow];
            long windows = 0;
            foreach (var vector in vectors)
                for (int w = 0; w < vector.Length / perWindow; w++, windows++)
                    for (int f = 0; f < perWindow; f++)
                    {
                        double v = vector[w * perWindow + f];
                        sum[f] += v;
                        squares[f] += v * v;
                    }
            return Enumerable.Range(0, perWindow).Select(f =>
            {
                double mean = sum[f] / windows;
                return 1 / (squares[f] / windows - mean * mean);
            }).ToArray();
        }

        private static double[] CodonFromGene(string dna, int residues) =>
            CodonWindows(residues, r => Descriptor(BaseAxes(dna[3 * r]), BaseAxes(dna[3 * r + 1]))).Select(v => (double)(Half)v).ToArray();

        private static double[] CodonFromProtein(string protein, string code)
        {
            var table = SynonymTable(code);
            return CodonWindows(protein.Length, r =>
            {
                int letter = char.ToUpperInvariant(protein[r]) - 'A';
                return letter is >= 0 and < 26 && table[letter] is { } descriptor ? descriptor : new double[15];
            });
        }

        // Per amino acid letter, the mean over its synonymous codons (uniform, as QueryFromProtein without usage) of the 15 per-codon
        // terms: position-1 axes, position-2 axes, then the 9 products a1 * b2 (a, b in x, y, z). Products are averaged codon by codon.
        private static double[]?[] SynonymTable(string code)
        {
            const string codonBases = "TCAG";
            var table = new double[]?[26];
            foreach (var codons in Enumerable.Range(0, 64).Where(c => code[c] != '*').GroupBy(c => code[c]))
            {
                var mean = new double[15];
                foreach (int codon in codons)
                {
                    var descriptor = Descriptor(BaseAxes(codonBases[codon / 16]), BaseAxes(codonBases[codon / 4 % 4]));
                    for (int i = 0; i < 15; i++) mean[i] += descriptor[i] / codons.Count();
                }
                table[codons.Key - 'A'] = mean;
            }
            return table;
        }

        private static double[] Descriptor((double X, double Y, double Z) first, (double X, double Y, double Z) second)
        {
            double[] a = [first.X, first.Y, first.Z], b = [second.X, second.Y, second.Z];
            var descriptor = new double[15];
            for (int i = 0; i < 3; i++) (descriptor[i], descriptor[3 + i]) = (a[i], b[i]);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    descriptor[6 + 3 * i + j] = a[i] * b[j];
            return descriptor;
        }

        // Windows of the positions-1-and-2 series exactly as ZCurveGeneProfile.Windows cuts it (WindowOf(residues) bases each, complete
        // windows only). Position p's base of residue r is base 2r + p; its P0-P2 use that base's t in the window, normalized by how many
        // bases of that position the window holds. A residue's pair products belong to the window of its position-1 base. A residue whose
        // descriptor is null is left out of its window.
        private static double[] CodonWindows(int residues, Func<int, double[]?> descriptorAt)
        {
            int window = ZCurveGeneProfile.WindowOf(residues);
            int count = window == 0 ? 0 : 2 * residues / window;
            var result = new double[count * codonFeatures];
            var bases = new int[count * 2];
            for (int r = 0; r < residues; r++)
            {
                if (descriptorAt(r) is not { } descriptor) continue;
                for (int p = 0; p < 2; p++)
                {
                    int i = 2 * r + p, w = i / window;
                    if (w >= count) continue;
                    double t = -1 + 2 * (i - w * window + 0.5) / window;
                    double[] legendre = [1, t, (3 * t * t - 1) / 2];
                    int slot = w * codonFeatures + 9 * p;
                    for (int k = 0; k < 3; k++)
                        for (int axis = 0; axis < 3; axis++)
                            result[slot + 3 * k + axis] += descriptor[3 * p + axis] * legendre[k];
                    bases[2 * w + p]++;
                    if (p == 0)
                        for (int pair = 0; pair < 9; pair++) result[w * codonFeatures + 18 + pair] += descriptor[6 + pair];
                }
            }
            for (int w = 0; w < count; w++)
                for (int f = 0; f < codonFeatures; f++)
                {
                    int position = f < 18 ? f / 9 : 0;
                    int moment = f < 18 ? f % 9 / 3 : 0;
                    result[w * codonFeatures + f] *= Math.Sqrt(2 * moment + 1) / bases[2 * w + position];
                }
            return result;
        }

        // ZCurveProfile.Axes is internal to the library; the same mapping.
        private static (double X, double Y, double Z) BaseAxes(char @base) => char.ToUpperInvariant(@base) switch
        {
            'A' => (1, 1, -1),
            'C' => (-1, 1, 1),
            'G' => (1, -1, 1),
            'T' => (-1, -1, -1),
            _ => (0, 0, 0),
        };
    }
}
