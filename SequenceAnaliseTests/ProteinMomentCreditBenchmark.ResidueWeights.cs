using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // How L41's 41 numbers should be weighted against one another (the author's question, 2026-12-17): the library whitens each by
    // ZCurveResidueProfile.Scale (1 / its sd over the catalogue sample), which was adopted to make protein search sharper, back when the
    // profile was the 27 alone. Does it still earn its place now that the 14 residue numbers sit beside them?
    // Scored in double precision, so rounding stays out of it; the step and clip are a separate run. Mean isn't an arm: it cancels in every
    // difference, so it can only move where clipping falls, not a score. Nor is an overall factor, which changes no ranking: only the ratio
    // between the blocks matters, so the arms move the 14 and leave the 27.
    // Arms (each a weight per number in the squared distance; "x k" multiplies that block's differences by k, so its weight by k * k):
    // - today: Scale^2, the shipped constants;
    // - flat: raw units, every number weight 1;
    // - 1 / variance on this corpus's training half, the same form fitted here instead of on the catalogue (does the fit transfer?);
    // - the 14 x0.5, x2 and x4 against the 27.
    // The three kept corpora (data/genomes/confirm64, confirm64b, confirm64c) pooled, with the genome bootstrap; nothing downloaded.
    // Rule fixed before the run: change the weights only at >= +1 point of homolog top-1 on the pool with the CI above 0, exact top-1
    // losing <= 0.5 point, and no corpus negative. Otherwise today's whitening stands. Writes ProteinResidueWeights.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double weightGain = 0.01;

        [Test]
        public void ResidueWeights()
        {
            const int width = ZCurveResidueProfile.FeatureCount, codon = ZCurveResidueProfile.CodonCount;
            var scale = ZCurveResidueProfile.Scale.ToArray();
            double[] Whitened(double residueFactor) =>
                Enumerable.Range(0, width).Select(f => scale[f] * scale[f] * (f < codon ? 1 : residueFactor * residueFactor)).ToArray();
            (string Name, Func<double[], double[]> Weights)[] arms =
            [
                ("today (catalogue 1 / sd)", _ => Whitened(1)),
                ("flat (raw units)", _ => Enumerable.Repeat(1.0, width).ToArray()),
                ("1 / variance on this corpus", fitted => fitted),
                ("the 14 x0.5", _ => Whitened(0.5)),
                ("the 14 x2", _ => Whitened(2)),
                ("the 14 x4", _ => Whitened(4)),
            ];
            string[] names = arms.Select(a => a.Name).ToArray();
            string[] sets = ["confirm64", "confirm64b", "confirm64c"];

            var outcomesOf = new List<CodonOutcome>[sets.Length];
            var lines = new List<string>();
            // One corpus at a time: a set's genes are released before the next is read (41 doubles a window over three corpora at once
            // crashed the test host on this machine, 9.8 GB free).
            (List<CodonOutcome> Outcomes, List<string> Lines) RunSet(int set)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                // The 41 unrounded numbers per window: the 27 from the DNA, the 14 from the protein the harness translated.
                var (genomes, pool, codeOf, _, queries, corpus, training, stored) = LoadConfirmation((dna, protein) =>
                    Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                        ZCurveResidueProfile.ResidueCount), directory);
                var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
                var fitted = InverseVariance(trainingGenes.Select(g => stored[g]), width);
                var weights = arms.Select(a => a.Weights(fitted)).ToArray();
                TestContext.Out.WriteLine($"{sets[set]}: 1 / variance against the catalogue's Scale^2, ratio per number: " +
                    string.Join(" ", Enumerable.Range(0, width).Select(f => (fitted[f] / (scale[f] * scale[f])).ToString("G3"))));

                var outcomes = Run(pool, codeOf, queries, corpus, (query, _) =>
                {
                    var asked = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, codeOf[query.Genome]);
                    return weights.Select(w => (Func<int, double?>)(c => CodonScore(asked, stored[c], width, w))).ToArray();
                });
                var report = Report(genomes, outcomes.ToList(), names, 1);
                return (outcomes.ToList(),
                    report.Select((line, i) => i == 0 ? $"{sets[set]}: {line}" : i == 1 && set > 0 ? null : $"{sets[set]},{line}").OfType<string>().ToList());
            }

            for (int set = 0; set < sets.Length; set++)
            {
                var (outcomes, setLines) = RunSet(set);
                // Genome numbers offset per set, so the pooled bootstrap resamples each set's genomes apart.
                outcomesOf[set] = outcomes.Select(o => o with { Genome = 1000 * set + o.Genome }).ToList();
                lines.AddRange(setLines);
                GC.Collect();
                GC.WaitForPendingFinalizers();
            }

            var pooled = outcomesOf.SelectMany(o => o).ToList();
            var reachable = pooled.Where(o => o.Reachable).ToList();
            lines.Add($"Pooled (three sets),Arm,Homolog queries {reachable.Count},Homolog top-1,vs today,Exact top-1 ({pooled.Count}),vs today,Per set vs today");
            var verdicts = new List<string>();
            for (int arm = 0; arm < arms.Length; arm++)
            {
                var homolog = PairedAgainst(reachable, o => o.Homolog, arm, 0);
                var exact = PairedAgainst(pooled, o => o.Exact, arm, 0);
                var perSet = outcomesOf.Select(o => PairedAgainst(o.Where(x => x.Reachable).ToList(), x => x.Homolog, arm, 0)).ToArray();
                lines.Add(string.Join(",", "pooled", names[arm], "", Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == 0 ? "" : Points(homolog), Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count), arm == 0 ? "" : Points(exact),
                    arm == 0 ? "" : string.Join(" / ", perSet.Select(d => $"{100 * d.Delta:+0.0;-0.0}"))));
                if (arm == 0) continue;
                if (homolog.Delta >= weightGain && homolog.Low > 0 && exact.Delta >= -groupExactLoss && perSet.All(d => d.Delta >= 0))
                    verdicts.Add($"{names[arm]} ({Points(homolog)})");
            }
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"pooled {bandNames[band]} ({inBand.Count})," + string.Join(",", names.Select((a, arm) =>
                    $"{a} {Format(inBand.Count(o => o.Homolog[arm]) / (double)inBand.Count)}")));
            }
            lines.Add("Rule (>= +1 point of homolog top-1 pooled with the CI above 0; exact loss <= 0.5 point; no corpus negative)," +
                (verdicts.Count == 0 ? "no arm passes: today's whitening stands" : "passes: " + string.Join("; ", verdicts)));
            File.WriteAllLines("ProteinResidueWeights.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(300), "too few test queries with a homolog to judge");
        }
    }
}
