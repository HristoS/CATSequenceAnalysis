using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // W1 (platform, 2026-11-24): should each window see its neighbours a little, at its edges only? Soft edges cross-fade
    // adjacent windows over a band of beta * W on each side of a boundary: window n's weight falls linearly from 1 (beta * W
    // inside) through 0.5 (at the boundary) to 0 (beta * W into the neighbour), so adjacent weights add to 1 at every base, a
    // neighbour never counts more than half, and beta = 0 is today's profile.
    //
    // Exact soft edges need the DNA (a re-ingest for the catalogue). From stored windows they can only be approximated: each
    // 500 bp window taken as uniform over its width, so a coarse level gets its edges from the 500 bp level and the 500 bp level
    // itself gets m' = (1 - 2g) m(n) + g (m(n-1) + m(n+1)) with g = beta / 4. This benchmark measures both on the bundled
    // corpora, as all-pairs AUC at 500 bp and as the per-query AUC of the length band (r = 0.5, SelectBandFactor's level),
    // which is what find-similar ranks by. Rule fixed before the run: stop if neither exact nor post-hoc at beta = 0.25 moves
    // any AUC by >= 0.005; a re-ingest is considered only if exact beats post-hoc by >= 0.005 too. Result: 0.0059 at most, a drop
    // (viral band close), and exact over post-hoc <= 0.002 (results/README.md section 1).
    //
    // Carry (the author's version, same day): window n doesn't start from 0 but from a fraction a of what window n-1 ended with,
    // value(n) = (m(n) + a C(n-1)) / (1 + a N(n-1)), with C(n) = m(n) + a C(n-1) and N(n) = 1 + a N(n-1) carried on, so the
    // memory fades as a^k ("CarryOnce" carries window n-1 alone). One-sided and computed from window totals only, so the stored
    // windows give it exactly, as an ingest would. Rule fixed before the run: go on to the catalogue only if, at a = 0.25
    // (recursive), a fine close or band per-query AUC gains >= 0.005 and no AUC drops by more than 0.005. Result: no-go, +0.0038
    // at best (bacterial fine close) against a 0.0143 drop in viral band close (results/README.md section 1).
    public class SoftEdgeWindowBenchmark
    {
        private const int fineWindowSize = 500;
        private const double bandRatio = 0.5;
        private const int postHocSamples = 64;
        private const double ruleBeta = 0.25;
        private const double ruleFraction = 0.25;
        private const double ruleDelta = 0.005;

        private static readonly double[] betas = { 0.1, 0.25 };
        private static readonly double[] carryFractions = { 0.1, 0.25, 0.5 };

        private sealed record Arm(string Method, double Parameter);

        [Test]
        public void SoftEdgesAgainstHardWindows()
        {
            var bacterial = GenomeTaxonomy.Genomes.ToList();
            var viral = ViralTaxonomy.Genomes.ToList();

            using var report = File.CreateText("SoftEdge_Retrieval.csv");
            report.WriteLine("Corpus, Method, Parameter, FineAucClose, FineAucRelated, BandQueriesClose, BandMeanAucClose, BandQueriesRelated, BandMeanAucRelated");
            using var difference = File.CreateText("SoftEdge_ExactVsPostHoc.csv");
            difference.WriteLine("Corpus, Factor, Beta, Windows, MeanAbsSoftMinusRaw, MeanAbsExactMinusPostHoc");

            var bacterialRows = RunCorpus("Bacterial", bacterial.Select(g => g.FileName).ToList(), (a, b) =>
            {
                var level = GenomeTaxonomy.Classify(bacterial[a], bacterial[b]);
                return (level is RelationshipLevel.SameSpecies or RelationshipLevel.SameGenus, level is not RelationshipLevel.DifferentPhylum);
            }, report, difference);
            var viralRows = RunCorpus("Viral", viral.Select(g => g.FileName).ToList(), (a, b) =>
            {
                var level = ViralTaxonomy.Classify(viral[a], viral[b]);
                return (level is ViralRelationshipLevel.SameGenus, level is not ViralRelationshipLevel.DifferentFamily);
            }, report, difference);

            // Aucs are fine close, fine related, band close, band related; the gain rule reads 0 and 2.
            foreach (var arm in bacterialRows.Select(r => r.Arm).Where(a => a.Method != "Raw"))
            {
                var changes = bacterialRows.Concat(viralRows).Where(r => r.Arm == arm)
                    .SelectMany(r => r.Aucs.Zip(RawOf(r.Corpus).Aucs, (soft, raw) => soft - raw).Select((d, i) => (Index: i, Change: d)))
                    .ToList();
                double gain = changes.Where(c => c.Index is 0 or 2).Max(c => c.Change);
                double drop = -changes.Min(c => c.Change);
                TestContext.Out.WriteLine($"{arm.Method,-9} {arm.Parameter,-4}: best close gain {gain:+0.0000;-0.0000}, largest drop {drop:F4} (rule {ruleDelta})");
            }
            var carryRule = bacterialRows.Concat(viralRows).Where(r => r.Arm == new Arm("Carry", ruleFraction))
                .SelectMany(r => r.Aucs.Zip(RawOf(r.Corpus).Aucs, (soft, raw) => soft - raw).Select((d, i) => (Index: i, Change: d)))
                .ToList();
            bool carryGoes = carryRule.Any(c => c.Index is 0 or 2 && c.Change >= ruleDelta) && carryRule.All(c => c.Change >= -ruleDelta);
            TestContext.Out.WriteLine($"Carry rule at a={ruleFraction}: {(carryGoes ? "go on to the catalogue" : "no-go")}");
            double largest = bacterialRows.Concat(viralRows)
                .Where(r => r.Arm.Method is "Exact" or "PostHoc" && r.Arm.Parameter == ruleBeta)
                .Max(r => r.Aucs.Zip(RawOf(r.Corpus).Aucs).Max(p => Math.Abs(p.First - p.Second)));
            TestContext.Out.WriteLine($"Soft edges beta={ruleBeta}: largest |AUC change| vs raw {largest:F4} (rule {ruleDelta})");
            double exactOverPostHoc = bacterialRows.Concat(viralRows)
                .Where(r => r.Arm == new Arm("Exact", ruleBeta))
                .Max(r => r.Aucs.Zip(bacterialRows.Concat(viralRows).Single(p => p.Corpus == r.Corpus && p.Arm == new Arm("PostHoc", ruleBeta)).Aucs)
                    .Max(p => p.First - p.Second));
            TestContext.Out.WriteLine($"Exact over post-hoc at beta={ruleBeta}: largest AUC gain {exactOverPostHoc:F4} (rule {ruleDelta})");
            Assert.Pass();

            (string Corpus, Arm Arm, double[] Aucs) RawOf(string corpus) =>
                bacterialRows.Concat(viralRows).Single(r => r.Corpus == corpus && r.Arm == new Arm("Raw", 0));
        }

        private static List<(string Corpus, Arm Arm, double[] Aucs)> RunCorpus(
            string corpusName,
            List<string> fileNames,
            Func<int, int, (bool Close, bool Related)> label,
            StreamWriter report,
            StreamWriter difference)
        {
            var factors = ZCurveProfileLadder.DefaultFactors;
            var arms = new List<Arm> { new("Raw", 0) };
            arms.AddRange(betas.Select(b => new Arm("Exact", b)));
            arms.AddRange(betas.Select(b => new Arm("PostHoc", b)));
            arms.AddRange(carryFractions.Select(a => new Arm("Carry", a)));
            arms.AddRange(carryFractions.Select(a => new Arm("CarryOnce", a)));

            // levels[arm][genome][factor index]: every arm's profile at every ladder level, so a pair is scored at the level
            // the raw ladder picks (window counts are the same in every arm).
            var levels = arms.ToDictionary(a => a, _ => new ZCurveWindowedProfile[fileNames.Count][]);
            var ladders = new ZCurveProfileLadder[fileNames.Count];
            Parallel.For(0, fileNames.Count, g =>
            {
                var sequence = FastaReader.ReadPrimaryRecord(GenomeCatalog.PathTo(fileNames[g])).Sequence;
                var fine = new ZCurveWindowedProfile(sequence, fineWindowSize);
                ladders[g] = new ZCurveProfileLadder(fine);
                foreach (var arm in arms)
                    levels[arm][g] = factors.Select(f => arm.Method switch
                    {
                        "Raw" => ladders[g].Level(f),
                        "Exact" => Exact(sequence, fineWindowSize * f, arm.Parameter),
                        "PostHoc" => PostHoc(fine, f, arm.Parameter),
                        "Carry" => Carry(ladders[g].Level(f), arm.Parameter, recursive: true),
                        _ => Carry(ladders[g].Level(f), arm.Parameter, recursive: false),
                    }).ToArray();

                // beta = 0 must give today's profile bit for bit: from the DNA, the constructor at that window size (a ladder level
                // is a Downsample of float-rounded 500 bp means, equal to it only up to float rounding); from the stored windows,
                // the ladder level.
                for (int i = 0; i < factors.Count; i++)
                {
                    AssertSame(new ZCurveWindowedProfile(sequence, fineWindowSize * factors[i]), Exact(sequence, fineWindowSize * factors[i], 0));
                    AssertSame(ladders[g].Level(factors[i]), PostHoc(fine, factors[i], 0));
                    AssertSame(ladders[g].Level(factors[i]), Carry(ladders[g].Level(factors[i]), 0, recursive: true));
                }
            });

            for (int i = 0; i < factors.Count; i++)
                foreach (var beta in betas)
                {
                    double softMinusRaw = 0, exactMinusPostHoc = 0;
                    long values = 0;
                    for (int g = 0; g < fileNames.Count; g++)
                    {
                        var raw = levels[new Arm("Raw", 0)][g][i].Windows;
                        var exact = levels[new Arm("Exact", beta)][g][i].Windows;
                        var postHoc = levels[new Arm("PostHoc", beta)][g][i].Windows;
                        for (int w = 0; w < raw.Count; w++)
                        {
                            softMinusRaw += Math.Abs(exact[w].X - raw[w].X) + Math.Abs(exact[w].Y - raw[w].Y) + Math.Abs(exact[w].Z - raw[w].Z);
                            exactMinusPostHoc += Math.Abs(exact[w].X - postHoc[w].X) + Math.Abs(exact[w].Y - postHoc[w].Y) + Math.Abs(exact[w].Z - postHoc[w].Z);
                        }
                        values += 3L * raw.Count;
                    }
                    difference.WriteLine($"{corpusName}, {factors[i]}, {beta}, {values / 3}, {softMinusRaw / values}, {exactMinusPostHoc / values}");
                    TestContext.Out.WriteLine($"{corpusName,-9} w={fineWindowSize * factors[i],6} beta={beta,-4}  mean |soft - raw|={softMinusRaw / values:F5}  " +
                        $"mean |exact - post-hoc|={exactMinusPostHoc / values:F5}");
                }
            difference.Flush();

            var bandFactors = ladders.Select(l => ZCurveProfileLadder.SelectBandFactor(l, bandRatio)).ToArray();
            var rows = new List<(string Corpus, Arm Arm, double[] Aucs)>();
            foreach (var arm in arms)
            {
                var profiles = levels[arm];
                var finePairs = new List<(bool Close, bool Related, double Score)>();
                for (int a = 0; a < fileNames.Count; a++)
                    for (int b = a + 1; b < fileNames.Count; b++)
                    {
                        var (close, related) = label(a, b);
                        finePairs.Add((close, related, ZCurveWindowedProfile.Compare(profiles[a][0], profiles[b][0])));
                    }

                var band = new List<(int Query, bool Close, bool Related, double Score)>();
                for (int q = 0; q < fileNames.Count; q++)
                {
                    if (bandFactors[q] is not int f) continue;
                    int index = factors.ToList().IndexOf(f);
                    for (int c = 0; c < fileNames.Count; c++)
                    {
                        if (c == q) continue;
                        double qWindows = ladders[q].Fine.WindowCount, cWindows = ladders[c].Fine.WindowCount;
                        if (Math.Min(qWindows, cWindows) < bandRatio * Math.Max(qWindows, cWindows)) continue;
                        var (close, related) = q < c ? label(q, c) : label(c, q);
                        band.Add((q, close, related, ZCurveWindowedProfile.Compare(profiles[q][index], profiles[c][index])));
                    }
                }

                double fineClose = PooledAuc(finePairs.Select(p => (p.Close, p.Score)));
                double fineRelated = PooledAuc(finePairs.Select(p => (p.Related, p.Score)));
                var bandClose = MeanQueryAuc(band, r => r.Close);
                var bandRelated = MeanQueryAuc(band, r => r.Related);
                rows.Add((corpusName, arm, new[] { fineClose, fineRelated, bandClose.Mean, bandRelated.Mean }));

                report.WriteLine($"{corpusName}, {arm.Method}, {arm.Parameter}, {fineClose}, {fineRelated}, " +
                    $"{bandClose.Queries}, {bandClose.Mean}, {bandRelated.Queries}, {bandRelated.Mean}");
                TestContext.Out.WriteLine($"{corpusName,-9} {arm.Method,-9} {arm.Parameter,-4}  fine AUC close={fineClose:F4} related={fineRelated:F4}  " +
                    $"band per-query close={bandClose.Mean:F4} (n={bandClose.Queries}) related={bandRelated.Mean:F4} (n={bandRelated.Queries})");
            }
            report.Flush();
            return rows;
        }

        // Is the carry wired in, and why does AUC barely move? A toy check of the formula, then, at 500 bp over all pairs: how far
        // window values and pair scores move, and how far the order of pairs moves (Spearman against today; AUC reads only order).
        // "CarrySum" is the literal reading "start from a of the previous value": v(n) = m(n) + a v(n-1), added, not averaged.
        [Test]
        public void CarryDiagnostics()
        {
            var toy = Carry(ZCurveWindowedProfile.FromPrecomputedWindows(fineWindowSize, new[] { (1.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0) }), 0.25, recursive: true).Windows;
            // 1; (0 + 0.25 * 1) / (1 + 0.25) = 0.2; (0 + 0.25 * 1.25) ... C(1) = 0.25, N(1) = 1.25: 0.0625 / 1.3125.
            Assert.That(toy.Select(w => w.X), Is.EqualTo(new[] { 1, 0.2, 0.0625 / 1.3125 }).Within(1e-6));

            var bacterial = GenomeTaxonomy.Genomes.ToList();
            var viral = ViralTaxonomy.Genomes.ToList();
            Diagnose("Bacterial", bacterial.Select(g => g.FileName).ToList(), (a, b) =>
            {
                var level = GenomeTaxonomy.Classify(bacterial[a], bacterial[b]);
                return level is RelationshipLevel.SameSpecies or RelationshipLevel.SameGenus;
            });
            Diagnose("Viral", viral.Select(g => g.FileName).ToList(), (a, b) => ViralTaxonomy.Classify(viral[a], viral[b]) is ViralRelationshipLevel.SameGenus);
            Assert.Pass();
        }

        private static void Diagnose(string corpusName, List<string> fileNames, Func<int, int, bool> close)
        {
            var raw = fileNames.AsParallel().AsOrdered()
                .Select(f => new ZCurveWindowedProfile(FastaReader.ReadPrimaryRecord(GenomeCatalog.PathTo(f)).Sequence, fineWindowSize))
                .ToList();
            var arms = new List<(string Name, Func<ZCurveWindowedProfile, ZCurveWindowedProfile> Transform)>
            {
                ("Raw", p => p),
                ("Carry 0.25", p => Carry(p, 0.25, recursive: true)),
                ("Carry 0.9", p => Carry(p, 0.9, recursive: true)),
                ("CarrySum 0.25", p => CarrySum(p, 0.25)),
            };

            var pairs = new List<(int A, int B, bool Close)>();
            for (int a = 0; a < raw.Count; a++)
                for (int b = a + 1; b < raw.Count; b++)
                    pairs.Add((a, b, close(a, b)));
            double[]? rawScores = null;
            foreach (var (name, transform) in arms)
            {
                var profiles = raw.Select(transform).ToList();
                var scores = pairs.Select(p => ZCurveWindowedProfile.Compare(profiles[p.A], profiles[p.B])).ToArray();
                rawScores ??= scores;

                double change = 0;
                long values = 0;
                for (int g = 0; g < raw.Count; g++)
                {
                    var before = raw[g].Windows;
                    var after = profiles[g].Windows;
                    for (int w = 0; w < before.Count; w++)
                        change += Math.Abs(after[w].X - before[w].X) + Math.Abs(after[w].Y - before[w].Y) + Math.Abs(after[w].Z - before[w].Z);
                    values += 3L * before.Count;
                }
                double spread = raw.SelectMany(p => p.Windows).Select(w => w.X).ToList() is var xs ? StdDev(xs) : 0;
                double closeMean = pairs.Select((p, i) => (p, i)).Where(t => t.p.Close).Average(t => scores[t.i]);
                double otherMean = pairs.Select((p, i) => (p, i)).Where(t => !t.p.Close).Average(t => scores[t.i]);
                double auc = PooledAuc(pairs.Select((p, i) => (p.Close, scores[i])));
                TestContext.Out.WriteLine($"{corpusName,-9} {name,-13} mean |window change| {change / values:F4} (raw x sd {spread:F4})  " +
                    $"score close {closeMean:F4} other {otherMean:F4}  Spearman vs raw {Spearman(rawScores, scores):F4}  AUC close {auc:F4}");
            }
        }

        private static double StdDev(List<double> values)
        {
            double mean = values.Average();
            return Math.Sqrt(values.Sum(v => (v - mean) * (v - mean)) / values.Count);
        }

        private static double Spearman(double[] x, double[] y)
        {
            static double[] Ranks(double[] v)
            {
                var order = Enumerable.Range(0, v.Length).OrderBy(i => v[i]).ToArray();
                var ranks = new double[v.Length];
                for (int r = 0; r < order.Length; r++) ranks[order[r]] = r;
                return ranks;
            }
            var (rx, ry) = (Ranks(x), Ranks(y));
            double mx = rx.Average(), my = ry.Average();
            double sxy = 0, sxx = 0, syy = 0;
            for (int i = 0; i < x.Length; i++)
            {
                sxy += (rx[i] - mx) * (ry[i] - my);
                sxx += (rx[i] - mx) * (rx[i] - mx);
                syy += (ry[i] - my) * (ry[i] - my);
            }
            return sxy / Math.Sqrt(sxx * syy);
        }

        // v(n) = m(n) + a v(n-1): the previous value added as a starting value, not averaged in.
        private static ZCurveWindowedProfile CarrySum(ZCurveWindowedProfile level, double fraction)
        {
            var windows = level.Windows;
            var carried = new (double X, double Y, double Z)[windows.Count];
            (double X, double Y, double Z) previous = (0, 0, 0);
            for (int n = 0; n < windows.Count; n++)
            {
                carried[n] = (windows[n].X + fraction * previous.X, windows[n].Y + fraction * previous.Y, windows[n].Z + fraction * previous.Z);
                previous = carried[n];
            }
            return ZCurveWindowedProfile.FromPrecomputedWindows(level.WindowSize, carried);
        }

        private static double PooledAuc(IEnumerable<(bool Positive, double Score)> rows)
        {
            var list = rows.ToList();
            var positives = list.Where(r => r.Positive).Select(r => r.Score).ToList();
            var negatives = list.Where(r => !r.Positive).Select(r => r.Score).ToList();
            return positives.Count == 0 || negatives.Count == 0 ? double.NaN : RetrievalClassificationBenchmark.ComputeAuc(positives, negatives);
        }

        private static (int Queries, double Mean) MeanQueryAuc(
            List<(int Query, bool Close, bool Related, double Score)> rows,
            Func<(int Query, bool Close, bool Related, double Score), bool> isPositive)
        {
            var aucs = rows.GroupBy(r => r.Query)
                .Select(g => PooledAuc(g.Select(r => (isPositive(r), r.Score))))
                .Where(a => !double.IsNaN(a))
                .ToList();
            return (aucs.Count, aucs.Count == 0 ? double.NaN : aucs.Average());
        }

        private static void AssertSame(ZCurveWindowedProfile expected, ZCurveWindowedProfile actual)
        {
            if (!expected.Windows.SequenceEqual(actual.Windows))
                throw new InvalidOperationException($"beta = 0 differs from the raw profile at window size {expected.WindowSize}.");
        }

        // From the DNA: units are bases, sampled at their centres. Windows as the constructor counts them (the trailing partial
        // window is dropped), but the last window's edge band may read into those trailing bases, which exist.
        private static ZCurveWindowedProfile Exact(string sequence, int windowSize, double beta) =>
            SoftEdges(windowSize, sequence.Length / windowSize, sequence.Length, i => BaseAxes(sequence[i]), windowSize, beta, 1);

        // From the stored 500 bp windows: each unit is a fine window taken as uniform over its width, its weight the mean of the
        // ramp over postHocSamples points across it.
        private static ZCurveWindowedProfile PostHoc(ZCurveWindowedProfile fine, int factor, double beta)
        {
            var windows = fine.Windows;
            return SoftEdges(fine.WindowSize * factor, windows.Count / factor, windows.Count, j => windows[j], factor, beta, postHocSamples);
        }

        // Window n spans units [n * groupSize, (n + 1) * groupSize); in unit coordinates u relative to its start, its weight is
        // clamp(min(0.5 + u / 2h, 0.5 + (groupSize - u) / 2h), 0, 1) with h = beta * groupSize, or 1 inside and 0 outside when h = 0.
        // Each window is its weighted mean: weights are renormalized, which matters only at the sequence ends.
        private static ZCurveWindowedProfile SoftEdges(
            int windowSize,
            int windowCount,
            int unitCount,
            Func<int, (double X, double Y, double Z)> unitAt,
            int groupSize,
            double beta,
            int samplesPerUnit)
        {
            double h = beta * groupSize;
            int reach = (int)Math.Ceiling(h);
            var windows = new (double X, double Y, double Z)[windowCount];
            for (int n = 0; n < windowCount; n++)
            {
                int start = n * groupSize;
                double sumX = 0, sumY = 0, sumZ = 0, sumWeight = 0;
                for (int j = Math.Max(0, start - reach); j < Math.Min(unitCount, start + groupSize + reach); j++)
                {
                    double weight = 0;
                    for (int s = 0; s < samplesPerUnit; s++)
                        weight += Ramp(j - start + (s + 0.5) / samplesPerUnit, groupSize, h);
                    weight /= samplesPerUnit;
                    if (weight == 0) continue;

                    var (x, y, z) = unitAt(j);
                    sumX += weight * x;
                    sumY += weight * y;
                    sumZ += weight * z;
                    sumWeight += weight;
                }
                windows[n] = (sumX / sumWeight, sumY / sumWeight, sumZ / sumWeight);
            }
            return ZCurveWindowedProfile.FromPrecomputedWindows(windowSize, windows);
        }

        // Window means stand in for totals (every window has the same width), so C and N count windows, not bases.
        private static ZCurveWindowedProfile Carry(ZCurveWindowedProfile level, double fraction, bool recursive)
        {
            var windows = level.Windows;
            var carried = new (double X, double Y, double Z)[windows.Count];
            double carryX = 0, carryY = 0, carryZ = 0, carryCount = 0;
            for (int n = 0; n < windows.Count; n++)
            {
                var (x, y, z) = windows[n];
                double count = 1 + fraction * carryCount;
                double sumX = x + fraction * carryX, sumY = y + fraction * carryY, sumZ = z + fraction * carryZ;
                carried[n] = (sumX / count, sumY / count, sumZ / count);
                (carryX, carryY, carryZ, carryCount) = recursive ? (sumX, sumY, sumZ, count) : (x, y, z, 1);
            }
            return ZCurveWindowedProfile.FromPrecomputedWindows(level.WindowSize, carried);
        }

        private static double Ramp(double u, int groupSize, double h) =>
            h == 0
                ? (u >= 0 && u < groupSize ? 1 : 0)
                : Math.Clamp(Math.Min(0.5 + u / (2 * h), 0.5 + (groupSize - u) / (2 * h)), 0, 1);

        // ZCurveProfile.Axes is internal to the library; the same mapping.
        private static (double X, double Y, double Z) BaseAxes(char @base) => @base switch
        {
            'A' or 'a' => (1, 1, -1),
            'C' or 'c' => (-1, 1, 1),
            'G' or 'g' => (1, -1, 1),
            'T' or 't' => (-1, -1, -1),
            _ => (0, 0, 0),
        };
    }
}
