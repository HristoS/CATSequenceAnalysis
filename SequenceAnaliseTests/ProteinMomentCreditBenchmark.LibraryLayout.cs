using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // L41 build, phase 1's check (2026-12-16): does the library's encoding (ZCurveResidueProfile: fixed constants, the 14 fitted on
    // confirm64; int8 at first, 4-bit levels since the same day, BitDepth) keep what the double-precision experiments measured? On
    // data/genomes/confirm64c, the same queries and keys as JointDrop. The arm names say int8; "L41 int8" is whatever the library stores.
    // Arms:
    // - C, the 27 in double with 1/variance weights on the training half (JointDrop's C);
    // - L41, the same for the 41 (JointDrop's L41);
    // - C int8, ZCurveCodonProfile's stored bytes and query;
    // - L41 int8, ZCurveResidueProfile's.
    // Rule fixed before the run: L41 int8 beats C int8 by >= 3 points of homolog top-1 with the CI above 0, loses <= 0.5 of exact top-1,
    // and stays within 1 point of L41 in double. Writes ProteinLibraryLayout.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        [Test]
        public void LibraryLayout()
        {
            var directory = Path.Combine(GenomeCatalog.DirectoryPath, "confirm64c");
            // The 27 from the DNA (they don't depend on the genetic code), the 14 from the protein the harness translated with the genome's code
            // (ZCurveResidueProfile.FeaturesFromGene with that code gives the same; the callback doesn't see the code).
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, stored) =
                LoadConfirmation((dna, protein) => Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures,
                    ZCurveResidueProfile.ResidueFeatures(protein), ZCurveResidueProfile.ResidueCount), directory);
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var hard = HardMembership(aminoGroups);
            var extraOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => extraOf[g] = Concatenated(GroupWindows(pool[g].Protein, hard), groupFeatures, PeriodWindows(pool[g].Protein), 2));
            var extraWeights = Masked(InverseVariance(trainingGenes.Select(g => extraOf[g]), groupFeatures + 2), [4, 9, 14]);

            // The library's stored bytes per gene (as a query of the same layout: identical values, padded).
            var residueRows = new sbyte[pool.Count][];
            var codonRows = new sbyte[pool.Count][];
            Parallel.For(0, pool.Count, g =>
            {
                residueRows[g] = ZCurveResidueProfile.QueryFromFeatures(stored[g]);
                codonRows[g] = ZCurveCodonProfile.QueryFromFeatures(Prefix(stored[g], ZCurveResidueProfile.FeatureCount, codonFeatures));
            });
            int mismatched = Enumerable.Range(0, pool.Count).Count(g => stored[g].Length / ZCurveResidueProfile.FeatureCount != pool[g].Codon.Length / codonFeatures);
            TestContext.Out.WriteLine($"{mismatched} genes whose library windows differ in number from the harness's (expected 0)");

            string[] arms = ["C", "L41", "C int8", "L41 int8"];
            var outcomes = Run(pool, codeOf, queries, corpus, (query, codonQuery) =>
            {
                var extraQuery = Concatenated(GroupWindows(query.Protein, hard), groupFeatures, PeriodWindows(query.Protein), 2);
                var codonInt8 = ZCurveCodonProfile.QueryFromProtein(query.Protein, null, codeOf[query.Genome]);
                var residueInt8 = ZCurveResidueProfile.QueryFromProtein(query.Protein, null, codeOf[query.Genome]);
                return
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, extraQuery, extraOf[c], extraWeights),
                    c => LevelScore(codonInt8, codonRows[c], ZCurveCodonProfile.QueryStride, codonFeatures, ZCurveCodonProfile.Step),
                    c => MixedLevelScore(residueInt8, residueRows[c]),
                ];
            });

            var all = outcomes.ToList();
            var lines = Report(genomes, all, arms, 2);
            lines.Insert(0, $"Corpus: {directory}; {mismatched} window-count mismatches");
            var reachable = all.Where(o => o.Reachable).ToList();
            var gain = PairedAgainst(reachable, o => o.Homolog, 3, 2);
            var exact = PairedAgainst(all, o => o.Exact, 3, 2);
            var againstDouble = PairedAgainst(reachable, o => o.Homolog, 3, 1);
            bool holds = gain.Delta >= layoutGain && gain.Low > 0 && exact.Delta >= -groupExactLoss && againstDouble.Delta >= -withinL41;
            lines.Add($"Rule (L41 int8 >= +3 over C int8 with CI above 0; exact loss <= 0.5; within 1 point of L41 double),{Points(gain)}; exact {Points(exact)}; " +
                $"vs L41 double {Points(againstDouble)}: {(holds ? "the encoding holds" : "the encoding loses")}");
            File.WriteAllLines("ProteinLibraryLayout.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(mismatched, Is.EqualTo(0));
            Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // The first `keep` of every window's `width` numbers.
        private static double[] Prefix(double[] values, int width, int keep)
        {
            int count = values.Length / width;
            var prefix = new double[count * keep];
            for (int w = 0; w < count; w++) Array.Copy(values, w * width, prefix, w * keep, keep);
            return prefix;
        }

        // The libraries' score on rows of levels: 1 - step * the mean over the common windows of the root integer sum of squared differences.
        private static double? LevelScore(sbyte[] query, sbyte[] row, int stride, int width, double step)
        {
            int count = Math.Min(query.Length, row.Length) / stride;
            if (count == 0) return null;
            double sum = 0;
            for (int w = 0; w < count; w++)
            {
                int squared = 0;
                for (int f = 0; f < width; f++)
                {
                    int d = query[w * stride + f] - row[w * stride + f];
                    squared += d * d;
                }
                sum += Math.Sqrt(squared);
            }
            return 1 - step * sum / count;
        }

        // ZCurveResidueProfile's score on query-layout rows: the 27 in lanes 0-26 at the int8 step, the 14 from lane 32 at the 4-bit step.
        private static double? MixedLevelScore(sbyte[] query, sbyte[] row)
        {
            const int stride = ZCurveResidueProfile.QueryStride, lane = ZCurveResidueProfile.ResidueLane;
            int count = Math.Min(query.Length, row.Length) / stride;
            if (count == 0) return null;
            double sum = 0;
            for (int w = 0; w < count; w++)
            {
                int codonSquared = 0, residueSquared = 0;
                for (int f = 0; f < codonFeatures; f++)
                {
                    int d = query[w * stride + f] - row[w * stride + f];
                    codonSquared += d * d;
                }
                for (int i = 0; i < ZCurveResidueProfile.ResidueCount; i++)
                {
                    int d = query[w * stride + lane + i] - row[w * stride + lane + i];
                    residueSquared += d * d;
                }
                sum += Math.Sqrt(ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep * codonSquared
                    + ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep * residueSquared);
            }
            return 1 - sum / count;
        }
    }
}
