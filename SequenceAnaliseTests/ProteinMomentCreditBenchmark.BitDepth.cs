using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // How few bits L41 needs (2026-12-16, before build phase 2). A search reads 1.1-1.6 GB of window bytes today, and that read is most of
    // its time, so bytes per window set storage, transfer and time together. Each number is whitened and centred with
    // ZCurveResidueProfile's constants, then rounded to its arm's step and clipped at the arm's top level:
    // - C int8 (today, 27 B per window) and L41 int8 (41 B), step 0.0335 (127 levels to 4.25 sd);
    // - L41 int6 (30.75 B), int5 (25.6 B), int4 wide (20.5 B) at the same 4.25 sd clip;
    // - L41 int4 tight (20.5 B): step 0.36, clip at 2.52 sd (near the best uniform 16-level quantizer for a normal number);
    // - mixed (34 B): the 27 int8, the 14 int4 tight;
    // - C int4 tight (13.5 B).
    // The score is the libraries' (1 - the mean over the common windows of the root sum of squared differences, in whitened units).
    // Run on confirm64b and confirm64c, where no constant was fitted.
    // Rule fixed before the run: adopt the arm with the fewest bytes whose homolog top-1 is within 0.5 point of L41 int8 on both sets
    // and whose exact top-1 is within 0.5 point of it on both; otherwise keep int8. Writes ProteinBitDepth.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double bitTolerance = 0.005;

        [Test]
        public void BitDepth()
        {
            const int width = ZCurveResidueProfile.FeatureCount, codonWidth = ZCurveResidueProfile.CodonCount;
            double int8 = ZCurveCodonProfile.Step, sd = 127 * int8, tight = ZCurveResidueProfile.ResidueStep;
            double[] Uniform(double step) => Enumerable.Repeat(step, width).ToArray();
            double[] Mixed(double first, double rest) => Enumerable.Range(0, width).Select(f => f < codonWidth ? first : rest).ToArray();
            (string Name, double Bytes, int Width, double[] Steps, int[] Top)[] arms =
            [
                ("C int8", 27, codonWidth, Uniform(int8), Enumerable.Repeat(127, width).ToArray()),
                ("L41 int8", 41, width, Uniform(int8), Enumerable.Repeat(127, width).ToArray()),
                ("L41 int6", 30.75, width, Uniform(sd / 31), Enumerable.Repeat(31, width).ToArray()),
                ("L41 int5", 25.625, width, Uniform(sd / 15), Enumerable.Repeat(15, width).ToArray()),
                ("L41 int4 wide", 20.5, width, Uniform(sd / 7), Enumerable.Repeat(7, width).ToArray()),
                ("L41 int4 tight", 20.5, width, Uniform(tight), Enumerable.Repeat(7, width).ToArray()),
                ("mixed: 27 int8 + 14 int4 tight", 34, width, Mixed(int8, tight), Enumerable.Range(0, width).Select(f => f < codonWidth ? 127 : 7).ToArray()),
                ("C int4 tight", 13.5, codonWidth, Uniform(tight), Enumerable.Repeat(7, width).ToArray()),
            ];
            const int reference = 1;
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var mean = ZCurveResidueProfile.Mean.ToArray();

            // Levels per number: round(whitened / step), clipped at +-top.
            sbyte[] Quantize(double[] features, int arm)
            {
                var (_, _, w, steps, top) = arms[arm];
                int count = features.Length / width;
                var levels = new sbyte[count * w];
                for (int i = 0; i < count; i++)
                    for (int f = 0; f < w; f++)
                        levels[i * w + f] = (sbyte)Math.Clamp(Math.Round((scale[f] * features[i * width + f] - mean[f]) / steps[f]), -top[f], top[f]);
                return levels;
            }
            double? Score(sbyte[] query, sbyte[] row, int arm)
            {
                var (_, _, w, steps, _) = arms[arm];
                int count = Math.Min(query.Length, row.Length) / w;
                if (count == 0) return null;
                double sum = 0;
                for (int i = 0; i < count; i++)
                {
                    double squared = 0;
                    for (int f = 0; f < w; f++)
                    {
                        double d = steps[f] * (query[i * w + f] - row[i * w + f]);
                        squared += d * d;
                    }
                    sum += Math.Sqrt(squared);
                }
                return 1 - sum / count;
            }

            string[] sets = ["confirm64b", "confirm64c"];
            var lines = new List<string>();
            var outcomesOf = new List<CodonOutcome>[sets.Length];
            for (int set = 0; set < sets.Length; set++)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                var (genomes, pool, codeOf, _, queries, corpus, _, stored) = LoadConfirmation((dna, protein) => Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna),
                    codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein), ZCurveResidueProfile.ResidueCount), directory);
                var rows = arms.Select((_, a) => { var r = new sbyte[pool.Count][]; Parallel.For(0, pool.Count, g => r[g] = Quantize(stored[g], a)); return r; }).ToArray();
                int clipped = 0, values = 0;
                foreach (var g in Enumerable.Range(0, Math.Min(pool.Count, 20000)))
                    for (int i = 0; i < rows[5][g].Length; i++) { values++; if (Math.Abs(rows[5][g][i]) == 7) clipped++; }
                TestContext.Out.WriteLine($"{sets[set]}: int4 tight at its top level for {clipped / (double)values:P2} of stored values (first 20,000 genes)");

                var outcomes = Run(pool, codeOf, queries, corpus, (query, _) =>
                {
                    var features = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, codeOf[query.Genome]);
                    var asked = arms.Select((_, a) => Quantize(features, a)).ToArray();
                    return arms.Select((_, a) => (Func<int, double?>)(c => Score(asked[a], rows[a][c], a))).ToArray();
                });
                outcomesOf[set] = outcomes.ToList();
                var report = Report(genomes, outcomesOf[set], arms.Select(a => a.Name).ToArray(), reference);
                lines.AddRange(report.Select((line, i) => i == 1 && set > 0 ? null : $"{sets[set]},{line}").OfType<string>());
            }

            lines.Add("Summary,Arm,Bytes per window,Homolog vs L41 int8 (confirm64b; confirm64c),Exact vs L41 int8 (confirm64b; confirm64c)");
            var passing = new List<int>();
            for (int a = 0; a < arms.Length; a++)
            {
                var homolog = outcomesOf.Select(o => PairedAgainst(o.Where(x => x.Reachable).ToList(), x => x.Homolog, a, reference)).ToArray();
                var exact = outcomesOf.Select(o => PairedAgainst(o, x => x.Exact, a, reference)).ToArray();
                bool passes = homolog.All(h => h.Delta >= -bitTolerance) && exact.All(e => e.Delta >= -bitTolerance);
                if (passes) passing.Add(a);
                lines.Add($"summary,{arms[a].Name},{arms[a].Bytes},{string.Join("; ", homolog.Select(Points))},{string.Join("; ", exact.Select(Points))}");
            }
            int pick = passing.OrderBy(a => arms[a].Bytes).First();
            lines.Add($"Rule (fewest bytes within 0.5 point of L41 int8 in homolog and exact top-1 on both sets),{arms[pick].Name}, {arms[pick].Bytes} B per window");
            File.WriteAllLines("ProteinBitDepth.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
        }
    }
}
