using System.Globalization;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Step 1 of the card "the learned homolog metric" (2026-12-30, the author's go-ahead): does FamilyEvolution's metric A still gain when it
    // is applied the way the platform could apply it, as a rescoring stage on the shortlist, on the platform's own stored windows, with the
    // shifted score? Nothing in the platform changes; this only measures.
    //
    // The pipeline is ShiftedWindows's: the first pass is today's int8 score over every candidate (MixedLevelScore), the best 200 are scored
    // again with the shifted score (ShiftedGeneScore, cost 0.2 a residue, free first window, range 50: the library's own settings), and the
    // winner is the best of those. The new arm scores the same 200 genes with the same shifts, but each window's distance is measured under A:
    // both windows are whitened, centred and multiplied by L^-1 (the Cholesky factor of the shrunk second moment of homolog differences, shrink
    // 0.1), and the Euclidean distance there is scaled by one constant so that homolog pairs' mean squared distance equals today's (the shift
    // cost is in today's units). The stored gene's windows are the stored levels decoded (level times step), exactly what a rescoring stage
    // would read; the query is in double, which the stage has, since the job holds the protein. The metric is the one FamilyConfirmation judged:
    // the pooled second moment of confirm64's and confirm64b's training halves (the ProteinFamilyMoment_<set>.csv files FamilyFit wrote), so no
    // test genome took part in the fit. Nothing is fitted or tuned here.
    //
    // Arms: 0 today's first pass (L41 int8, every candidate); 1 the platform's shifted score on the best 200 (the baseline of this step);
    // 2 the same shifts under A on the best 200 (the step-1 arm); 3 A without shifts on the best 200; 4 A on the decoded stored windows over
    // every candidate (the quantization question, with the pool uncapped); 5 A in double over every candidate (FamilyEvolution's arm, with the
    // pooled fit); 6 today's score in double over every candidate (FamilyEvolution's baseline). Also the cap on any shortlist: how often a
    // homolog is among the first pass's best 50, 100 and 200.
    //
    // Rule fixed before the run (the card's), pooled over confirm64 + confirm64b's 64 test genomes with the paired genome bootstrap, 95%:
    // arm 2 against arm 1 passes if it gains >= 2.0 points of homolog top-1 with the CI above 0, loses <= 0.5 point of exact top-1 and is not
    // negative on either set. If its gain is under 3.0 points (about 60% of the full-pool +4.9) the shortlist build stops and a re-encode is
    // a card of its own. Checks that void the run: the library's unshifted score equals the first pass for every rescored gene; this file's
    // programme (the shifted score's recurrence) equals the library's shifted score on each query's best gene; arms 0 and 6 reproduce what
    // FamilyEvolution wrote for the same queries (its L41 int8 and today (double) arms).
    // Run: FAMILY_SET=confirm64 and FAMILY_SET=confirm64b as two processes, then FamilyShiftedReport. FAMILY_LIMIT=n runs n queries (smoke test).
    // Writes ProteinFamilyShifted_<set>.csv and ProteinFamilyShifted.csv.
    //
    // Step 2 of the same card (2026-12-30, the author's go-ahead): the same pipeline arm on data/genomes/confirm64d, a set nothing has seen
    // (seed 20261230, the 192 genera of confirm64, 64b and 64c left out). Fixed before the run: (a) the metric is refitted on the training
    // halves of confirm64, confirm64b and confirm64c (FamilyFitThirdSet writes confirm64c's second moment), pooled by count, shrink 0.1,
    // nothing else tried; none of confirm64d's genomes or genera took part; (b) the queries come from all 64 genomes of confirm64d, since
    // nothing is fitted on it (the earlier sets used their test halves, 32 genomes each); (c) the rule is the card's: arm 2 against arm 1
    // gains >= 2.0 points of homolog top-1 with the 95% CI above 0 and loses <= 0.5 point of exact top-1, otherwise the line stops. The same
    // checks void the run (library and programme agree; FamilyFitThirdSet's per-number mean squared differences within 0.3 of the other
    // two sets'). Run: FAMILY_SET=confirm64c FamilyFitThirdSet; then FAMILY_SET=confirm64d FAMILY_FIT=confirm64,confirm64b,confirm64c
    // FAMILY_ALL_QUERIES=1 FamilyShifted; then FAMILY_REPORT=confirm64d FamilyShiftedReport (writes ProteinFamilyShifted_report_confirm64d.csv).
    public partial class ProteinMomentCreditBenchmark
    {
        private const int famShiftTop = ShiftedGeneScore.RescoreTop, famShiftRange = ShiftedGeneScore.Range, famShiftArmCount = 7;
        private const double famShiftGain = 0.02, famShiftKeep = 0.03;
        private static readonly string[] famShiftArms =
        [
            "today's first pass (L41 int8, every candidate)",
            "shifted score on the best 200 (the platform's)",
            "shifted score under A on the best 200",
            "A without shifts on the best 200",
            "A on decoded stored windows, every candidate",
            "A in double, every candidate (FamilyEvolution's)",
            "today in double, every candidate (FamilyEvolution's)",
        ];

        [Test]
        public void FamilyShifted()
        {
            const int width = ZCurveResidueProfile.FeatureCount, stride = ZCurveResidueProfile.QueryStride, maxShift = famShiftRange, shifts = 2 * maxShift + 1;
            string set = Environment.GetEnvironmentVariable("FAMILY_SET") ?? "confirm64";
            int limit = int.TryParse(Environment.GetEnvironmentVariable("FAMILY_LIMIT"), out int parsed) ? parsed : int.MaxValue;
            var fitSets = (Environment.GetEnvironmentVariable("FAMILY_FIT") ?? "confirm64,confirm64b").Split(',');
            bool allQueries = Environment.GetEnvironmentVariable("FAMILY_ALL_QUERIES") == "1";
            var moment = FamilyShiftedMoment(fitSets, out long fitted);
            var factor = FamilyFactor(moment, width, 0.1);
            double norm = FamilyShiftedNorm(moment, factor, width);
            TestContext.Out.WriteLine($"{set}: metric fitted on {fitted:N0} window differences of {string.Join(" + ", fitSets)}, shrink 0.1; distance scale {norm:0.0000}");
            Assert.That(norm, Is.InRange(0.7, 1.3), "A's distances are not on today's scale");
            if (allQueries) Assert.That(fitSets, Does.Not.Contain(set), "a set judged whole took part in the fit");

            var directory = Path.Combine(GenomeCatalog.DirectoryPath, set);
            var (_, pool, codeOf, _, queries, corpus, _, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory, allQueries);
            if (queries.Count > limit) queries = queries.Take(limit).ToList();
            var scale = ZCurveResidueProfile.Scale.ToArray();
            var mean = ZCurveResidueProfile.Mean.ToArray();
            var ones = Enumerable.Repeat(1.0, width).ToArray();
            var today = scale.Select(s => s * s).ToArray();

            // Every gene's stored levels, those levels decoded and carried through L^-1, and its double features carried through it.
            var rows = new sbyte[pool.Count][];
            var decoded = new float[pool.Count][];
            var exactTransformed = new float[pool.Count][];
            Parallel.For(0, pool.Count, g =>
            {
                rows[g] = ZCurveResidueProfile.QueryFromFeatures(stored[g]);
                decoded[g] = FamilyTransform(FamilyShiftedDecode(rows[g]), ones, factor, width).Select(v => (float)v).ToArray();
                exactTransformed[g] = FamilyTransform(stored[g], scale, factor, width).Select(v => (float)v).ToArray();
            });

            var outcomes = new CodonOutcome[queries.Count];
            var caps = new bool[queries.Count][];
            var libraryOff = new bool[queries.Count];
            var programmeOff = new bool[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                string code = codeOf[query.Genome];
                var atShifts = ShiftedGeneScore.AtShifts(query.Protein, maxShift, code);
                var firstPass = atShifts[maxShift];
                int windows = firstPass.Length / stride;
                var scorer = new ShiftedGeneScore(maxShift, windows);
                var asked = ZCurveResidueProfile.FeaturesFromProtein(query.Protein, null, code);
                var askedTransformed = FamilyTransform(asked, scale, factor, width);
                // The query's windows at every shift, centred as the stored levels are, under L^-1.
                var atShiftsTransformed = new double[shifts][];
                for (int s = 0; s < shifts; s++)
                    atShiftsTransformed[s] = FamilyTransform(FamilyShiftedCentre(
                        ZCurveResidueProfile.FeaturesFromProtein(ShiftedGeneScore.Shifted(query.Protein, s - maxShift), null, code), scale, mean, width), ones, factor, width);
                var table = new double[windows * shifts];
                var platformTable = new double[windows * shifts];

                int[] Winners(List<int> candidates, out int[] shortlist)
                {
                    var winners = new int[famShiftArmCount];
                    var scored = candidates.Select(c => (Gene: c, Score: MixedLevelScore(firstPass, rows[c]))).Where(x => x.Score is not null)
                        .Select(x => (x.Gene, Score: x.Score!.Value)).OrderByDescending(x => x.Score).ThenBy(x => x.Gene).ToArray();
                    shortlist = scored.Take(famShiftTop).Select(x => x.Gene).ToArray();
                    winners[0] = scored.Length == 0 ? -1 : scored[0].Gene;
                    int rescored = shortlist.Length;
                    double bestPlatform = double.NegativeInfinity, bestShiftedA = double.NegativeInfinity, bestPlainA = double.NegativeInfinity;
                    int winnerPlatform = -1, winnerShiftedA = -1, winnerPlainA = -1;
                    for (int r = 0; r < rescored; r++)
                    {
                        int gene = scored[r].Gene;
                        var row = rows[gene];
                        int common = ShiftedGeneScore.CommonWindows(firstPass, row);
                        scorer.Measure(atShifts, row, common);
                        if (scorer.Unshifted() != scored[r].Score) libraryOff[n] = true;
                        double platform = scorer.Score(ShiftedGeneScore.PerResidue, ShiftedGeneScore.StartCost, ShiftedGeneScore.Range);
                        if (platform > bestPlatform) (bestPlatform, winnerPlatform) = (platform, gene);

                        var transformed = decoded[gene];
                        for (int w = 0; w < common; w++)
                            for (int s = 0; s < shifts; s++)
                            {
                                var asked = atShiftsTransformed[s];
                                double squared = 0;
                                for (int f = 0; f < width; f++)
                                {
                                    double d = asked[w * width + f] - transformed[w * width + f];
                                    squared += d * d;
                                }
                                table[w * shifts + s] = norm * Math.Sqrt(squared);
                            }
                        double shiftedA = FamilyShiftedProgramme(table, common, shifts, ShiftedGeneScore.PerResidue);
                        double plainA = 0;
                        for (int w = 0; w < common; w++) plainA += table[w * shifts + maxShift];
                        plainA = 1 - plainA / common;
                        if (shiftedA > bestShiftedA) (bestShiftedA, winnerShiftedA) = (shiftedA, gene);
                        if (plainA > bestPlainA) (bestPlainA, winnerPlainA) = (plainA, gene);

                        if (r == 0)
                        {
                            // This file's recurrence on the platform's own distances must give the library's score.
                            for (int w = 0; w < common; w++)
                                for (int s = 0; s < shifts; s++)
                                {
                                    var q = atShifts[s];
                                    int codonSquared = 0, residueSquared = 0;
                                    for (int f = 0; f < codonFeatures; f++)
                                    {
                                        int d = q[w * stride + f] - row[w * stride + f];
                                        codonSquared += d * d;
                                    }
                                    for (int i = 0; i < ZCurveResidueProfile.ResidueCount; i++)
                                    {
                                        int d = q[w * stride + ZCurveResidueProfile.ResidueLane + i] - row[w * stride + ZCurveResidueProfile.ResidueLane + i];
                                        residueSquared += d * d;
                                    }
                                    platformTable[w * shifts + s] = Math.Sqrt(ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep * codonSquared
                                        + ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep * residueSquared);
                                }
                            if (Math.Abs(FamilyShiftedProgramme(platformTable, common, shifts, ShiftedGeneScore.PerResidue) - platform) > 1e-9) programmeOff[n] = true;
                        }
                    }
                    // A rescored gene can only rise, so the platform's winner is the best rescored one unless a gene outside the shortlist scores higher.
                    double outside = rescored < scored.Length ? scored[rescored].Score : double.NegativeInfinity;
                    winners[1] = bestPlatform > outside ? winnerPlatform : scored.Length > rescored ? scored[rescored].Gene : winnerPlatform;
                    winners[2] = winnerShiftedA;
                    winners[3] = winnerPlainA;
                    winners[4] = BestOf(candidates, c => FamilyDistanceScore(atShiftsTransformed[maxShift], decoded[c], width));
                    winners[5] = BestOf(candidates, c => FamilyDistanceScore(askedTransformed, exactTransformed[c], width));
                    winners[6] = BestOf(candidates, c => CodonScore(asked, stored[c], width, today));
                    return winners;
                }

                var homologCandidates = corpus.Candidates(query);
                var homologBest = Winners(homologCandidates, out var shortlist);
                var exactBest = Winners(SameLengthRule(pool, query).ToList(), out _);
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Concat(shortlist.Take(4)).Where(g => g >= 0));
                bool Homolog(int g) => g >= 0 && key[g].Is;
                // The cap: a homolog among the first pass's best k. These alignments widen no arm's reachable set (the key above is what decides it).
                var more = corpus.Key(query, shortlist.Where(g => !key.ContainsKey(g)));
                bool InTop(int k) => shortlist.Take(k).Any(g => key.TryGetValue(g, out var h) ? h.Is : more[g].Is);
                caps[n] = [InTop(50), InTop(100), InTop(200)];
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(Homolog).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var lines = new List<string>
            {
                $"# {set}: {queries.Count} queries, metric fitted on {fitted:N0} differences of {string.Join("+", fitSets)}, distance scale {norm.ToString("0.0000", CultureInfo.InvariantCulture)}, " +
                    $"{libraryOff.Count(x => x)} library checks failed, {programmeOff.Count(x => x)} programme checks failed",
                "genome,band,reachable,homolog,exact,in best 50,in best 100,in best 200",
            };
            for (int n = 0; n < outcomes.Length; n++)
            {
                var o = outcomes[n];
                lines.Add(string.Join(",", o.Genome, o.Band, o.Reachable ? 1 : 0, string.Concat(o.Homolog.Select(h => h ? '1' : '0')),
                    string.Concat(o.Exact.Select(h => h ? '1' : '0')), string.Join(",", caps[n].Select(c => c ? 1 : 0))));
            }
            File.WriteAllLines($"ProteinFamilyShifted_{set}.csv", lines);

            var reachable = outcomes.Where(o => o.Reachable).ToList();
            TestContext.Out.WriteLine($"{set}: {reachable.Count} reachable queries of {outcomes.Length}; {libraryOff.Count(x => x)} library and {programmeOff.Count(x => x)} programme checks failed");
            for (int arm = 0; arm < famShiftArmCount; arm++)
                TestContext.Out.WriteLine($"  {famShiftArms[arm],-52} homolog top-1 {reachable.Count(o => o.Homolog[arm]) / (double)Math.Max(1, reachable.Count):P1}" +
                    (arm <= 1 || reachable.Count < 2 ? "" : $"  vs the platform's shifted score {Points(PairedAgainst(reachable, o => o.Homolog, arm, 1))}") +
                    $"; exact top-1 {outcomes.Count(o => o.Exact[arm]) / (double)outcomes.Length:P1}");

            // Reproduce FamilyEvolution's per-query outcomes for the arms that are the same code: its arm 9 (L41 int8) and arm 0 (today, double).
            string evolution = $"ProteinFamilyEvolution_{set}.csv";
            int reproduced = 0, compared = 0;
            if (limit == int.MaxValue && File.Exists(evolution))
            {
                var theirs = File.ReadLines(evolution).Skip(2).Select(l => l.Split(',')).ToList();
                Assert.That(theirs.Count, Is.EqualTo(outcomes.Length), "FamilyEvolution ran other queries than this");
                for (int n = 0; n < outcomes.Length; n++)
                {
                    compared++;
                    bool same = theirs[n][3][9] == (outcomes[n].Homolog[0] ? '1' : '0') && theirs[n][4][9] == (outcomes[n].Exact[0] ? '1' : '0')
                        && theirs[n][3][0] == (outcomes[n].Homolog[6] ? '1' : '0') && theirs[n][4][0] == (outcomes[n].Exact[6] ? '1' : '0');
                    if (!same) reproduced++;
                }
                TestContext.Out.WriteLine($"{set}: {reproduced} of {compared} queries differ from FamilyEvolution's L41 int8 and today (double) outcomes");
            }
            Assert.That(libraryOff.Count(x => x), Is.EqualTo(0), "the library's unshifted score differs from the first pass");
            Assert.That(programmeOff.Count(x => x), Is.EqualTo(0), "this file's programme differs from the library's shifted score");
            Assert.That(reproduced, Is.EqualTo(0), "arms 0 and 6 do not reproduce FamilyEvolution");
            if (limit == int.MaxValue) Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        [Test]
        public void FamilyShiftedReport()
        {
            var reported = Environment.GetEnvironmentVariable("FAMILY_REPORT");
            string[] sets = (reported ?? "confirm64,confirm64b").Split(',');
            var perSet = new List<(List<CodonOutcome> Outcomes, List<bool[]> Caps)>();
            for (int s = 0; s < sets.Length; s++)
            {
                string file = $"ProteinFamilyShifted_{sets[s]}.csv";
                Assume.That(File.Exists(file), $"run FamilyShifted with FAMILY_SET={sets[s]} first");
                var outcomes = new List<CodonOutcome>();
                var caps = new List<bool[]>();
                foreach (var line in File.ReadLines(file).Skip(2))
                {
                    var f = line.Split(',');
                    outcomes.Add(new CodonOutcome(1000 * s + int.Parse(f[0], CultureInfo.InvariantCulture), int.Parse(f[1], CultureInfo.InvariantCulture), f[2] == "1",
                        f[3].Select(c => c == '1').ToArray(), f[4].Select(c => c == '1').ToArray()));
                    caps.Add(f.Skip(5).Select(v => v == "1").ToArray());
                }
                perSet.Add((outcomes, caps));
            }
            var pooled = perSet.SelectMany(p => p.Outcomes).ToList();
            var reachable = pooled.Where(o => o.Reachable).ToList();
            var lines = new List<string>
            {
                $"Pooled over {string.Join(" + ", sets)}: {reachable.Count} test queries with a homolog of {pooled.Count}, {pooled.Select(o => o.Genome).Distinct().Count()} test genomes",
                "Arm,Homolog top-1,vs today's first pass,vs the platform's shifted score,Exact top-1,vs the platform's shifted score",
            };
            for (int arm = 0; arm < famShiftArmCount; arm++)
                lines.Add(string.Join(",", famShiftArms[arm], Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 0)),
                    arm == 1 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 1)),
                    Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count), arm == 1 ? "" : Points(PairedAgainst(pooled, o => o.Exact, arm, 1))));

            var gain = PairedAgainst(reachable, o => o.Homolog, 2, 1);
            var exact = PairedAgainst(pooled, o => o.Exact, 2, 1);
            var perSetGain = perSet.Select(p => PairedAgainst(p.Outcomes.Where(o => o.Reachable).ToList(), o => o.Homolog, 2, 1).Delta).ToArray();
            var fullPool = PairedAgainst(reachable, o => o.Homolog, 5, 6);
            var decodedLoss = PairedAgainst(reachable, o => o.Homolog, 4, 5);
            var shiftsAlone = PairedAgainst(reachable, o => o.Homolog, 2, 3);
            lines.Add($"Full-pool gain of A in double (arm 5 against 6), the +4.9 of FamilyEvolution with the pooled fit,{Points(fullPool)}");
            lines.Add($"Decoding the stored windows costs A (arm 4 against 5),{Points(decodedLoss)}");
            lines.Add($"The shortlist costs A with no shifts (arm 3 against 4: best 200 only against every candidate),{Points(PairedAgainst(reachable, o => o.Homolog, 3, 4))}");
            lines.Add($"Shifts under A (arm 2 against 3),{Points(shiftsAlone)}");
            var cap = perSet.SelectMany(p => p.Outcomes.Zip(p.Caps)).Where(x => x.First.Reachable).Select(x => x.Second).ToList();
            lines.Add($"Cap: of the reachable queries a homolog is among today's best 50 for {cap.Count(c => c[0]) / (double)cap.Count:P1}, best 100 for " +
                $"{cap.Count(c => c[1]) / (double)cap.Count:P1} and best 200 for {cap.Count(c => c[2]) / (double)cap.Count:P1}; today's top-1 is one for " +
                $"{reachable.Count(o => o.Homolog[0]) / (double)reachable.Count:P1}");
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"homolog top-1, {bandNames[band]} ({inBand.Count}): " + string.Join("; ", new[] { 0, 1, 2, 5 }.Select(a =>
                    $"arm {a} {inBand.Count(o => o.Homolog[a]) / (double)Math.Max(1, inBand.Count):P1}")));
            }
            bool passes = gain.Delta >= famShiftGain && gain.Low > 0 && exact.Delta >= -groupExactLoss && perSetGain.All(d => d >= 0);
            lines.Add($"Rule (arm 2 against arm 1: >= +2.0 points of homolog top-1 with the CI above 0; exact loss <= 0.5 point; no set negative),homolog {Points(gain)} " +
                $"(per set {string.Join(" / ", perSetGain.Select(d => $"{100 * d:+0.0;-0.0}"))}); exact {Points(exact)}: " +
                (reported is not null
                    ? passes ? "the metric holds on an unseen set: the shortlist build can be costed" : "the metric does not hold on an unseen set: the line stops"
                    : !passes ? "the step fails: the shortlist build stops" : gain.Delta >= famShiftKeep
                        ? "passes and keeps at least +3.0 points: confirm once on an unseen set"
                        : "passes but under +3.0 points (about 60% of the full pool): the shortlist build stops and a re-encode is a card of its own"));
            File.WriteAllLines(reported is null ? "ProteinFamilyShifted.csv" : $"ProteinFamilyShifted_report_{string.Join("+", sets)}.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
        }

        // FamilyFit for confirm64c, whose second moment FamilyConfirmation never needed (it judged confirm64c, it did not fit on it): the same
        // FamilyMoment over its training half, with no earlier print to reproduce, so the check is that each number's mean squared difference
        // lies within 0.3 of the pooled one of the two sets already fitted.
        [Test]
        public void FamilyFitThirdSet()
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            string set = Environment.GetEnvironmentVariable("FAMILY_SET") ?? "confirm64c";
            var directory = Path.Combine(GenomeCatalog.DirectoryPath, set);
            var (_, pool, codeOf, _, _, corpus, training, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory);
            var (moment, count) = FamilyMoment(pool, codeOf, corpus, training, stored);
            var kappa = Enumerable.Range(0, width).Select(f => moment[f * width + f]).ToArray();
            TestContext.Out.WriteLine($"{set}: {count:N0} window differences; mean squared difference per number: " +
                string.Join(" ", kappa.Select(k => k.ToString("0.00", CultureInfo.InvariantCulture))));
            var earlier = FamilyShiftedMoment(["confirm64", "confirm64b"], out _);
            var lines = new List<string> { $"count,{count}" };
            for (int i = 0; i < width; i++)
                lines.Add(string.Join(",", Enumerable.Range(0, width).Select(j => moment[i * width + j].ToString("R", CultureInfo.InvariantCulture))));
            File.WriteAllLines($"ProteinFamilyMoment_{set}.csv.tmp", lines);
            File.Move($"ProteinFamilyMoment_{set}.csv.tmp", $"ProteinFamilyMoment_{set}.csv", true);
            var apart = Enumerable.Range(0, width).Where(f => Math.Abs(kappa[f] - earlier[f * width + f]) > 0.3).ToList();
            Assert.That(apart, Is.Empty, $"this fit differs from the two earlier sets' in numbers {string.Join(", ", apart)}");
            Assert.That(count, Is.GreaterThan(3_000), "too few window differences to fit on");
        }

        // The second moments FamilyFit wrote for these sets, pooled by their counts.
        private static double[] FamilyShiftedMoment(string[] sets, out long total)
        {
            const int width = ZCurveResidueProfile.FeatureCount;
            var pooled = new double[width * width];
            total = 0;
            foreach (var set in sets)
            {
                string file = $"ProteinFamilyMoment_{set}.csv";
                Assume.That(File.Exists(file), $"run FamilyFit with FAMILY_SET={set} first");
                var lines = File.ReadAllLines(file);
                long count = long.Parse(lines[0].Split(',')[1], CultureInfo.InvariantCulture);
                for (int i = 0; i < width; i++)
                {
                    var row = lines[1 + i].Split(',');
                    for (int j = 0; j < width; j++) pooled[i * width + j] += count * double.Parse(row[j], CultureInfo.InvariantCulture);
                }
                total += count;
            }
            for (int k = 0; k < pooled.Length; k++) pooled[k] /= total;
            return pooled;
        }

        // The factor that puts A's distances on today's scale: homolog pairs' mean squared distance under A is the trace of S'^-1 M, under
        // today's weights the trace of M (M the second moment, S' its shrunk form, L its Cholesky factor).
        private static double FamilyShiftedNorm(double[] moment, double[] l, int width)
        {
            var inverse = new double[width * width];
            for (int c = 0; c < width; c++)
                for (int i = c; i < width; i++)
                {
                    double sum = i == c ? 1 : 0;
                    for (int k = c; k < i; k++) sum -= l[i * width + k] * inverse[k * width + c];
                    inverse[i * width + c] = sum / l[i * width + i];
                }
            double traceM = 0, traceSM = 0;
            for (int i = 0; i < width; i++) traceM += moment[i * width + i];
            for (int i = 0; i < width; i++)
                for (int j = 0; j < width; j++)
                {
                    double entry = 0;
                    for (int k = Math.Max(i, j); k < width; k++) entry += inverse[k * width + i] * inverse[k * width + j];
                    traceSM += entry * moment[i * width + j];
                }
            return Math.Sqrt(traceM / traceSM);
        }

        // A stored row's levels as whitened, centred numbers (level times its step), 41 a window.
        private static double[] FamilyShiftedDecode(sbyte[] row)
        {
            const int stride = ZCurveResidueProfile.QueryStride, width = ZCurveResidueProfile.FeatureCount;
            int windows = row.Length / stride;
            var decoded = new double[windows * width];
            for (int w = 0; w < windows; w++)
            {
                for (int f = 0; f < codonFeatures; f++) decoded[w * width + f] = row[w * stride + f] * ZCurveResidueProfile.CodonStep;
                for (int i = 0; i < ZCurveResidueProfile.ResidueCount; i++)
                    decoded[w * width + codonFeatures + i] = row[w * stride + ZCurveResidueProfile.ResidueLane + i] * ZCurveResidueProfile.ResidueStep;
            }
            return decoded;
        }

        // Features whitened and centred, as the levels are before they are rounded.
        private static double[] FamilyShiftedCentre(double[] features, double[] scale, double[] mean, int width)
        {
            var centred = new double[features.Length];
            for (int k = 0; k < features.Length; k++) centred[k] = scale[k % width] * features[k] - mean[k % width];
            return centred;
        }

        // ShiftedGeneScore.Score with every shift allowed (step 1), a free first window and `perResidue` a residue of change: 1 minus the
        // least total of the windows' distances and their shift costs, per window.
        private static double FamilyShiftedProgramme(double[] table, int windows, int shifts, double perResidue)
        {
            var best = new double[shifts];
            var up = new double[shifts];
            var down = new double[shifts];
            for (int s = 0; s < shifts; s++) best[s] = table[s];
            for (int w = 1; w < windows; w++)
            {
                double rising = double.PositiveInfinity, falling = double.PositiveInfinity;
                for (int s = 0; s < shifts; s++)
                {
                    rising = Math.Min(best[s], rising + perResidue);
                    up[s] = rising;
                }
                for (int s = shifts - 1; s >= 0; s--)
                {
                    falling = Math.Min(best[s], falling + perResidue);
                    down[s] = falling;
                }
                for (int s = 0; s < shifts; s++) best[s] = table[w * shifts + s] + Math.Min(up[s], down[s]);
            }
            return 1 - best.Min() / windows;
        }
    }
}
