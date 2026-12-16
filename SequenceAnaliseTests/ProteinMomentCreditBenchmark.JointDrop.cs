using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Which groups can leave L41 together (2026-12-16, approved the same day). L41 = the stored 27 + the group shares LVIMC / AGSTP /
    // FYW / EDNQ with P0-P2 (12) + H, the windowed hydrophobic moment at 100 and 180 degrees (2). LayoutConfirmation found five groups
    // droppable one at a time on both confirm64 and confirm64b; correlated groups can stand in for each other, so they are tested
    // together here. Arms: C (today's 27); L41; L35 (without position 2's trends and curvatures); L33 (without the share trends and
    // curvatures); L31 (without position 2's trends and curvatures and the share curvatures: fits one 32-byte AVX2 load); L26 (without all
    // five: position 2's trends and curvatures, the share trends and curvatures, H helix). Numbers left out get weight 0.
    // Rule fixed before the run: on confirm64 + confirm64b pooled, pick the arm with the fewest numbers whose homolog top-1 is within
    // 1 point of L41's; on confirm64c (unseen: seed 20261217, both sets' genera excluded) it must stay within 1 point of L41, beat C by
    // >= 3 points with the CI above 0, and lose <= 0.5 point of exact top-1 to C. Otherwise L41 is the layout. Writes ProteinJointDrop.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double withinL41 = 0.01;

        [Test]
        public void JointDrop()
        {
            int[] krh = [4, 9, 14];
            int[] Range(int from, int count) => Enumerable.Range(from, count).ToArray();
            int[] positionTwoShape = Range(12, 6), shareTrends = Range(5, 4), shareCurvatures = Range(10, 4);
            (string Name, int Numbers, int[] Codon, int[] Extra)[] layouts =
            [
                ("L41", 41, [], krh),
                ("L35", 35, positionTwoShape, krh),
                ("L33", 33, [], [.. krh, .. shareTrends, .. shareCurvatures]),
                ("L31", 31, positionTwoShape, [.. krh, .. shareCurvatures]),
                ("L26", 26, positionTwoShape, [.. krh, .. shareTrends, .. shareCurvatures, 15]),
            ];
            string[] arms = ["C", .. layouts.Select(l => l.Name)];
            string[] sets = ["confirm64", "confirm64b", "confirm64c"];

            var outcomesOf = new List<CodonOutcome>[sets.Length];
            var lines = new List<string>();
            for (int set = 0; set < sets.Length; set++)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation(corpusDirectory: directory);
                var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
                var hard = HardMembership(aminoGroups);
                var extraOf = new double[pool.Count][];
                Parallel.For(0, pool.Count, g => extraOf[g] = Concatenated(GroupWindows(pool[g].Protein, hard), groupFeatures, PeriodWindows(pool[g].Protein), 2));
                var extraWeights = InverseVariance(trainingGenes.Select(g => extraOf[g]), groupFeatures + 2);
                var weightsOf = layouts.Select(l => (Codon: Masked(codonWeights, l.Codon), Extra: Masked(extraWeights, l.Extra))).ToArray();
                var outcomes = Run(pool, codeOf, queries, corpus, (query, codonQuery) =>
                {
                    var extraQuery = Concatenated(GroupWindows(query.Protein, hard), groupFeatures, PeriodWindows(query.Protein), 2);
                    return
                    [
                        c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                        .. weightsOf.Select(w => (Func<int, double?>)(c => PairScore(codonQuery, pool[c].Codon, w.Codon, extraQuery, extraOf[c], w.Extra))),
                    ];
                });
                // Genome numbers offset per set, so the pooled bootstrap resamples genomes of both sets apart.
                outcomesOf[set] = outcomes.Select(o => o with { Genome = 1000 * set + o.Genome }).ToList();
                var report = Report(genomes, outcomes.ToList(), arms, 1);
                lines.AddRange(report.Select((line, i) => i == 0 ? $"{sets[set]}: {line}" : i == 1 && set > 0 ? null : $"{sets[set]},{line}").OfType<string>());
                TestContext.Out.WriteLine($"{sets[set]} scored: {pool.Count:N0} genes, {outcomes.Count(o => o.Reachable)} reachable queries");
            }

            (double Delta, double Low, double High) Homolog(List<CodonOutcome> set, int arm, int against) =>
                PairedAgainst(set.Where(o => o.Reachable).ToList(), o => o.Homolog, arm, against);
            (double Delta, double Low, double High) Exact(List<CodonOutcome> set, int arm, int against) => PairedAgainst(set, o => o.Exact, arm, against);
            var pooled = outcomesOf[0].Concat(outcomesOf[1]).ToList();
            var unseen = outcomesOf[2];
            lines.Add("Pooled confirm64 + confirm64b,Arm,Numbers,vs L41,vs C");
            for (int l = 0; l < layouts.Length; l++)
                lines.Add($"pooled,{layouts[l].Name},{layouts[l].Numbers},{(l == 0 ? "" : Points(Homolog(pooled, l + 1, 1)))},{Points(Homolog(pooled, l + 1, 0))}");
            int pick = Enumerable.Range(0, layouts.Length).Where(l => l == 0 || Homolog(pooled, l + 1, 1).Delta >= -withinL41)
                .OrderBy(l => layouts[l].Numbers).First();
            lines.Add($"Pick rule (fewest numbers within 1 point of L41 on the two seen sets pooled),{layouts[pick].Name}");

            var againstL41 = Homolog(unseen, pick + 1, 1);
            var againstC = Homolog(unseen, pick + 1, 0);
            var exactAgainstC = Exact(unseen, pick + 1, 0);
            bool holds = pick == 0 || (againstL41.Delta >= -withinL41 && againstC.Delta >= layoutGain && againstC.Low > 0 && exactAgainstC.Delta >= -groupExactLoss);
            lines.Add($"Confirmation on confirm64c ({layouts[pick].Name} within 1 point of L41; >= +3 over C with CI above 0; exact loss <= 0.5)," +
                $"vs L41 {(pick == 0 ? "-" : Points(againstL41))}; vs C {Points(againstC)}; exact vs C {Points(exactAgainstC)}: " +
                (holds ? $"build {layouts[pick].Name}" : "build L41"));
            var l41 = Homolog(unseen, 1, 0);
            lines.Add($"L41 on confirm64c,vs C {Points(l41)}; exact vs C {Points(Exact(unseen, 1, 0))}");
            File.WriteAllLines("ProteinJointDrop.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(unseen.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }
    }
}
