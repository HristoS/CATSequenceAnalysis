using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // The 14 residue numbers' 4-bit step and clip, now that the 27 are stored exactly as the codon layer stores them (the mixed layout,
    // 2026-12-17). ZCurveResidueProfile.ResidueStep is 0.36 sd, clipping at +-7 steps (2.52 sd), chosen by BitDepth when every number was
    // 4-bit, where the 27 shared the same step. With the 27 at int8 the 14 are free to be quantized on their own terms: a coarser step
    // reaches further into the tails, a finer one resolves the middle.
    // Arms (the 27 held at int8, step ZCurveCodonProfile.Step, clipped at +-127; each arm quantizes the 14 only):
    // - step 0.30, 0.36 (today), 0.42 and 0.48 at +-7, so the tails are clipped at 2.10, 2.52, 2.94 and 3.36 sd;
    // - 5 bits (step 0.18, +-15, clip 2.70 sd) as context: 41 bytes a window, not 34, so it is not a candidate.
    // The score is the library's: the root of CodonStep^2 times the 27's integer sum plus step^2 times the 14's, per window.
    // The three kept corpora (data/genomes/confirm64, confirm64b, confirm64c) pooled with the genome bootstrap; nothing downloaded.
    // Rule fixed before the run: change the step only at >= +1 point of homolog top-1 on the pool with the CI above 0, exact top-1 losing
    // <= 0.5 point, and no corpus negative, among the 4-bit arms. Otherwise 0.36 stands. Writes ProteinResidueStep.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        [Test]
        public void ResidueStep()
        {
            const int width = ZCurveResidueProfile.FeatureCount, codon = ZCurveResidueProfile.CodonCount;
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var mean = ZCurveResidueProfile.Mean.ToArray();
            (string Name, double Step, int Levels, bool Candidate)[] arms =
            [
                ("step 0.30 (clip 2.10 sd)", 0.30, 7, true),
                ("step 0.36, today (2.52 sd)", ZCurveResidueProfile.ResidueStep, 7, true),
                ("step 0.42 (2.94 sd)", 0.42, 7, true),
                ("step 0.48 (3.36 sd)", 0.48, 7, true),
                ("5 bits: step 0.18 (2.70 sd), 41 B", 0.18, 15, false),
            ];
            string[] names = arms.Select(a => a.Name).ToArray();
            const int reference = 1;

            // The 41 numbers as levels: the 27 at the codon layer's int8 step, the 14 at the arm's. Kept as sbyte, not double: five arms
            // of level arrays over a whole corpus is what matters for memory here, and every level fits (+-127 and +-15).
            sbyte[] LevelsOf(double[] features, int arm)
            {
                var (_, step, levels, _) = arms[arm];
                int count = features.Length / width;
                var result = new sbyte[count * width];
                for (int w = 0; w < count; w++)
                    for (int f = 0; f < width; f++)
                    {
                        double whitened = scale[f] * features[w * width + f] - mean[f];
                        result[w * width + f] = (sbyte)(f < codon
                            ? Math.Clamp(Math.Round(whitened / ZCurveCodonProfile.Step), -127, 127)
                            : Math.Clamp(Math.Round(whitened / step), -levels, levels));
                    }
                return result;
            }

            // ZCurveResidueProfile.Score's form: each block's squared level differences weighted by its step squared.
            double? Score(sbyte[] query, sbyte[] row, int arm)
            {
                double residueStep = arms[arm].Step;
                int count = Math.Min(query.Length, row.Length) / width;
                if (count == 0) return null;
                double sum = 0;
                for (int w = 0; w < count; w++)
                {
                    // Integer sums per block, as the library's scalar and AVX2 paths both do.
                    int codonSquared = 0, residueSquared = 0;
                    for (int f = 0; f < codon; f++)
                    {
                        int d = query[w * width + f] - row[w * width + f];
                        codonSquared += d * d;
                    }
                    for (int f = codon; f < width; f++)
                    {
                        int d = query[w * width + f] - row[w * width + f];
                        residueSquared += d * d;
                    }
                    sum += Math.Sqrt(ZCurveCodonProfile.Step * ZCurveCodonProfile.Step * codonSquared + residueStep * residueStep * residueSquared);
                }
                return 1 - sum / count;
            }

            string[] sets = ["confirm64", "confirm64b", "confirm64c"];
            var outcomesOf = new List<CodonOutcome>[sets.Length];
            var lines = new List<string>();
            // One corpus at a time, and its unrounded numbers dropped once the arms' levels are built: the arms' level arrays are what
            // has to be held, so nothing else stays live beside them.
            (List<CodonOutcome> Outcomes, List<string> Lines) RunSet(int set)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                var (genomes, pool, codeOf, _, queries, corpus, _, stored) = LoadConfirmation((dna, protein) =>
                    Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                        ZCurveResidueProfile.ResidueCount), directory);
                var rows = arms.Select((_, a) => { var r = new sbyte[pool.Count][]; Parallel.For(0, pool.Count, g => r[g] = LevelsOf(stored[g], a)); return r; }).ToArray();
                stored.Clear();                                             // only the levels are scored from here on
                stored.TrimExcess();
                GC.Collect();
                for (int a = 0; a < arms.Length; a++)
                {
                    long clipped = 0, values = 0;
                    foreach (int g in Enumerable.Range(0, Math.Min(pool.Count, 20000)))
                        for (int i = 0; i < rows[a][g].Length; i++)
                            if (i % width >= codon) { values++; if (Math.Abs((int)rows[a][g][i]) == arms[a].Levels) clipped++; }
                    TestContext.Out.WriteLine($"{sets[set]}, {names[a]}: {clipped / (double)values:P2} of the 14's values at the top level");
                }

                var outcomes = Run(pool, codeOf, queries, corpus, (query, _) =>
                {
                    var features = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, codeOf[query.Genome]);
                    var asked = arms.Select((_, a) => LevelsOf(features, a)).ToArray();
                    return arms.Select((_, a) => (Func<int, double?>)(c => Score(asked[a], rows[a][c], a))).ToArray();
                });
                var report = Report(genomes, outcomes.ToList(), names, reference);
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
                var homolog = PairedAgainst(reachable, o => o.Homolog, arm, reference);
                var exact = PairedAgainst(pooled, o => o.Exact, arm, reference);
                var perSet = outcomesOf.Select(o => PairedAgainst(o.Where(x => x.Reachable).ToList(), x => x.Homolog, arm, reference)).ToArray();
                lines.Add(string.Join(",", "pooled", names[arm], "", Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == reference ? "" : Points(homolog), Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count),
                    arm == reference ? "" : Points(exact), arm == reference ? "" : string.Join(" / ", perSet.Select(d => $"{100 * d.Delta:+0.0;-0.0}"))));
                if (arm == reference || !arms[arm].Candidate) continue;
                if (homolog.Delta >= weightGain && homolog.Low > 0 && exact.Delta >= -groupExactLoss && perSet.All(d => d.Delta >= 0))
                    verdicts.Add($"{names[arm]} ({Points(homolog)})");
            }
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"pooled {bandNames[band]} ({inBand.Count})," + string.Join(",", names.Select((a, arm) =>
                    $"{a} {Format(inBand.Count(o => o.Homolog[arm]) / (double)inBand.Count)}")));
            }
            lines.Add("Rule (a 4-bit arm at >= +1 point of homolog top-1 pooled with the CI above 0; exact loss <= 0.5 point; no corpus negative)," +
                (verdicts.Count == 0 ? "no arm passes: step 0.36 stands" : "passes: " + string.Join("; ", verdicts)));
            File.WriteAllLines("ProteinResidueStep.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(300), "too few test queries with a homolog to judge");
        }
    }
}
