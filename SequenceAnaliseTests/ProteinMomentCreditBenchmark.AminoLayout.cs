using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Two checks on CodonConfirmation's corpus (CODON_CONFIRM_DIR as there; +-10% band, own genus removed), both cards approved
    // 2026-12-16, rules fixed before the run. A number left out gets weight 0, as in W3c (CodonFeatureImportance).
    public partial class ProteinMomentCreditBenchmark
    {
        private const double layoutShare = 0.9, interactionGain = 0.02;
        private const int segmentHalf = 5;
        private static readonly int[] positionOneMeans = [0, 1, 2], positionOneCurvatures = [6, 7, 8], positionTwoCurvatures = [15, 16, 17];
        private static readonly string[] cysteineGroups = ["LVIM", "C", "AGSTP", "FYW", "EDNQ", "KRH"];
        private static readonly string[] chargeGroups = ["LVIMC", "AGSTP", "FYW", "DE", "NQ", "KRH"];
        // Kyte & Doolittle 1982, in blosumOrder (as AminoAcidAxisProperties).
        private static readonly double[] kyteDoolittle = [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2];

        // Which of the 27 + 15 can go (the layout card). Arms: C; C+R5 (42); C+R5 with one group share per moment dropped (39: the shares
        // sum to 1, so the same information); 39 without position 1's means, without position 1's curvatures, without position 2's
        // curvatures (36 each; W3c's dispensable groups); 39 without all three (30, fits today's 32-byte scorer). Plus two interaction arms
        // against C+R5: Cys as its own group (LVIM / C / AGSTP / FYW / EDNQ / KRH) and charge split (LVIMC / AGSTP / FYW / DE / NQ / KRH).
        // Rules: the 30 is the layout if it keeps >= 90% of C+R5's homolog top-1 gain over C and loses <= 0.5 point of exact top-1 against
        // C; else the passing arm of 2-5 with the fewest numbers; else all 15 are stored. An interaction arm is kept only if it gains
        // >= 2 points over C+R5 with the CI above 0 and loses <= 0.5 point of exact top-1. Writes ProteinAminoLayout.csv.
        [Test]
        public void AminoGroupLayout()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation();
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var (r5Of, r5Weights) = Groups(pool, trainingGenes, HardMembership(aminoGroups));
            var (cysOf, cysWeights) = Groups(pool, trainingGenes, HardMembership(cysteineGroups));
            var (chargeOf, chargeWeights) = Groups(pool, trainingGenes, HardMembership(chargeGroups));

            var r4Weights = Masked(r5Weights, Enumerable.Range(0, 3).Select(k => 5 * k + 4));
            double[] Without(params int[][] parts) => Masked(codonWeights, parts.SelectMany(p => p));
            (string Name, int Numbers, double[] CodonWeights, double[] GroupWeights)[] layouts =
            [
                ("C+R5", 42, codonWeights, r5Weights),
                ("C+R4", 39, codonWeights, r4Weights),
                ("C+R4 - position-1 means", 36, Without(positionOneMeans), r4Weights),
                ("C+R4 - position-1 curvatures", 36, Without(positionOneCurvatures), r4Weights),
                ("C+R4 - position-2 curvatures", 36, Without(positionTwoCurvatures), r4Weights),
                ("C+R4 - all three", 30, Without(positionOneMeans, positionOneCurvatures, positionTwoCurvatures), r4Weights),
            ];
            string[] arms = ["C", .. layouts.Select(l => l.Name), "C+R6 Cys", "C+R6 charge"];
            int cysArm = arms.Length - 2, chargeArm = arms.Length - 1;

            var outcomes = Run(pool, codeOf, queries, corpus, (query, codonQuery) =>
            {
                var r5Query = GroupWindows(query.Protein, HardMembership(aminoGroups));
                var cysQuery = GroupWindows(query.Protein, HardMembership(cysteineGroups));
                var chargeQuery = GroupWindows(query.Protein, HardMembership(chargeGroups));
                return
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    .. layouts.Select(l => (Func<int, double?>)(c => PairScore(codonQuery, pool[c].Codon, l.CodonWeights, r5Query, r5Of[c], l.GroupWeights))),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, cysQuery, cysOf[c], cysWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, chargeQuery, chargeOf[c], chargeWeights),
                ];
            });

            var all = outcomes.ToList();
            var lines = Report(genomes, all, arms, 1);
            var reachable = all.Where(o => o.Reachable).ToList();
            (double Delta, double Low, double High) Homolog(int arm, int against) => PairedAgainst(reachable, o => o.Homolog, arm, against);
            (double Delta, double Low, double High) Exact(int arm, int against) => PairedAgainst(all, o => o.Exact, arm, against);
            double full = Homolog(1, 0).Delta;
            bool Passes(int arm) => Homolog(arm, 0).Delta >= layoutShare * full && Exact(arm, 0).Delta >= -groupExactLoss;
            var passing = Enumerable.Range(0, layouts.Length).Where(l => l > 0 && Passes(l + 1)).ToList();
            string layout = passing.Count == 0 ? "store all 15 (C+R5)"
                : layouts[passing.OrderBy(l => layouts[l].Numbers).ThenByDescending(l => Homolog(l + 1, 0).Delta).First()].Name;
            lines.Add($"Layout rule (>= 90% of C+R5's gain {100 * full:+0.0} over C, i.e. >= {100 * layoutShare * full:+0.0}; exact loss <= 0.5)," +
                string.Join("; ", Enumerable.Range(2, layouts.Length - 1).Select(a => $"{arms[a]} {Points(Homolog(a, 0))}")) + $": build {layout}");
            foreach (int arm in new[] { cysArm, chargeArm })
            {
                var gain = Homolog(arm, 1);
                bool keep = gain.Delta >= interactionGain && gain.Low > 0 && Exact(arm, 1).Delta >= -groupExactLoss;
                lines.Add($"Interaction rule ({arms[arm]} >= +2 points over C+R5 with CI above 0; exact loss <= 0.5),{Points(gain)}; exact {Points(Exact(arm, 1))}: " +
                    (keep ? "keep" : "drop"));
            }
            File.WriteAllLines("ProteinAminoLayout.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // Helix and strand periodicity (the interaction card's arm H): hydrophobic residues of a helix packed against the core repeat every
        // 3.6 residues (100 degrees per residue), a strand's every 2 (180 degrees); the hydrophobic moment (Eisenberg et al. 1982) of the
        // 11 residues centred on each residue (fewer at the ends), Kyte-Doolittle values minus the segment's mean so composition is left
        // out, averaged over the residues of each window (assigned by their position-1 base): 2 numbers per window. Arms: C, C+R5,
        // C+R5+H. Rule: H is kept only if it gains >= 2 points of homolog top-1 over C+R5 with the CI above 0 and loses <= 0.5 point of
        // exact top-1. Writes ProteinAminoHelix.csv.
        [Test]
        public void AminoHelixPeriod()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation();
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var (r5Of, r5Weights) = Groups(pool, trainingGenes, HardMembership(aminoGroups));
            var periodOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => periodOf[g] = PeriodWindows(pool[g].Protein));
            var periodWeights = InverseVariance(trainingGenes.Select(g => periodOf[g]), 2);
            var joinedOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => joinedOf[g] = Concatenated(r5Of[g], groupFeatures, periodOf[g], 2));
            double[] joinedWeights = [.. r5Weights, .. periodWeights];
            var helixMeans = trainingGenes.Take(20000).SelectMany(g => periodOf[g].Where((_, i) => i % 2 == 0)).Average();
            var strandMeans = trainingGenes.Take(20000).SelectMany(g => periodOf[g].Where((_, i) => i % 2 == 1)).Average();
            TestContext.Out.WriteLine($"Mean moment per residue, training genes: helix (100 deg) {helixMeans:F3}, strand (180 deg) {strandMeans:F3}");

            string[] arms = ["C", "C+R5", "C+R5+H"];
            var outcomes = Run(pool, codeOf, queries, corpus, (query, codonQuery) =>
            {
                var r5Query = GroupWindows(query.Protein, HardMembership(aminoGroups));
                var joinedQuery = Concatenated(r5Query, groupFeatures, PeriodWindows(query.Protein), 2);
                return
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, r5Query, r5Of[c], r5Weights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, joinedQuery, joinedOf[c], joinedWeights),
                ];
            });

            var all = outcomes.ToList();
            var lines = Report(genomes, all, arms, 1);
            var gain = PairedAgainst(all.Where(o => o.Reachable).ToList(), o => o.Homolog, 2, 1);
            var exact = PairedAgainst(all, o => o.Exact, 2, 1);
            bool keep = gain.Delta >= interactionGain && gain.Low > 0 && exact.Delta >= -groupExactLoss;
            lines.Add($"Rule (C+R5+H >= +2 points over C+R5 with CI above 0; exact loss <= 0.5),{Points(gain)}; exact {Points(exact)}: {(keep ? "keep" : "drop")}");
            File.WriteAllLines("ProteinAminoHelix.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(all.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        private static (double[][] Windows, double[] Weights) Groups(List<Gene> pool, List<int> trainingGenes, double[]?[] membership)
        {
            var windows = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => windows[g] = GroupWindows(pool[g].Protein, membership));
            return (windows, InverseVariance(trainingGenes.Select(g => windows[g]), 3 * membership.First(m => m is not null)!.Length));
        }

        private static double[] Masked(double[] weights, IEnumerable<int> dropped)
        {
            var masked = (double[])weights.Clone();
            foreach (int f in dropped) masked[f] = 0;
            return masked;
        }

        private static double[] Concatenated(double[] first, int firstWidth, double[] second, int secondWidth)
        {
            int count = Math.Min(first.Length / firstWidth, second.Length / secondWidth), width = firstWidth + secondWidth;
            var joined = new double[count * width];
            for (int w = 0; w < count; w++)
            {
                Array.Copy(first, w * firstWidth, joined, w * width, firstWidth);
                Array.Copy(second, w * secondWidth, joined, w * width + firstWidth, secondWidth);
            }
            return joined;
        }

        // Per window, the mean hydrophobic moment at 100 and 180 degrees per residue, windows cut as CodonWindows.
        // `half` is the segment's half-width: 5 for L41's 11 residues, other values only for ResidueContent's arms.
        private static double[] PeriodWindows(string protein, int half = segmentHalf)
        {
            int residues = protein.Length;
            int window = ZCurveGeneProfile.WindowOf(residues);
            int count = window == 0 ? 0 : 2 * residues / window;
            var values = protein.Select(c => blosumOrder.IndexOf(char.ToUpperInvariant(c)) is int i && i >= 0 ? kyteDoolittle[i] : 0).ToArray();
            var result = new double[count * 2];
            var residuesIn = new int[count];
            double[] angles = [100 * Math.PI / 180, Math.PI];
            for (int r = 0; r < residues; r++)
            {
                int w = 2 * r / window;
                if (w >= count) continue;
                int from = Math.Max(0, r - half), to = Math.Min(residues, r + half + 1);
                double mean = 0;
                for (int j = from; j < to; j++) mean += values[j];
                mean /= to - from;
                for (int a = 0; a < 2; a++)
                {
                    double re = 0, im = 0;
                    for (int j = from; j < to; j++)
                    {
                        re += (values[j] - mean) * Math.Cos(angles[a] * j);
                        im += (values[j] - mean) * Math.Sin(angles[a] * j);
                    }
                    result[2 * w + a] += Math.Sqrt(re * re + im * im) / (to - from);
                }
                residuesIn[w]++;
            }
            for (int w = 0; w < count; w++)
                for (int a = 0; a < 2; a++) result[2 * w + a] /= residuesIn[w];
            return result;
        }

        // Every arm's best homolog and best same-length gene per query; the key holds every arm's picks.
        private static CodonOutcome[] Run(List<Gene> pool, string[] codeOf, List<int> queries, Corpus corpus,
            Func<Gene, double[], Func<int, double?>[]> scorersOf)
        {
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var scorers = scorersOf(query, CodonFromProtein(query.Protein, codeOf[query.Genome]));
                var homologCandidates = corpus.Candidates(query).ToList();
                var exactCandidates = SameLengthRule(pool, query).ToList();
                int[] homologBest = scorers.Select(s => BestOf(homologCandidates, s)).ToArray();
                int[] exactBest = scorers.Select(s => BestOf(exactCandidates, s)).ToArray();
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });
            return outcomes;
        }

        // Rows per set and arm: homolog top-1 against C (arm 0) and against `second`, exact top-1 against C; first C's hit count.
        private static List<string> Report(List<(string File, string Kind, string Genus, string Code)> genomes, List<CodonOutcome> all, string[] arms, int second)
        {
            var lines = new List<string>
            {
                $"Sanity: C makes {all.Count(o => o.Reachable && o.Homolog[0])} homolog hits (251 in every run on confirm64)",
                $"Set,Arm,Homolog queries,Homolog top-1,vs C,vs {arms[second]},Exact queries,Exact top-1,vs C",
            };
            void Rows(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                for (int arm = 0; arm < arms.Length; arm++)
                    lines.Add(string.Join(",", name, arms[arm], reachable.Count,
                        Format(reachable.Count == 0 ? double.NaN : reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                        arm == 0 || reachable.Count == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 0)),
                        arm <= second || reachable.Count == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, second)), set.Count,
                        Format(set.Count == 0 ? double.NaN : set.Count(o => o.Exact[arm]) / (double)set.Count),
                        arm == 0 || set.Count == 0 ? "" : Points(PairedAgainst(set, o => o.Exact, arm, 0))));
            }
            Rows("all", all);
            for (int band = 0; band < 5; band++) Rows(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Rows(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());
            return lines;
        }
    }
}
