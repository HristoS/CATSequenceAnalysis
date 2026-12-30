using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // The shifted gene score across genera (2026-12-29, the card "a gene score that forgives insertions and moved starts", step 1; the
    // fungal half is scripts/platform-checks/shifted_gene_score_check.cs). Stored genes don't change: the query's windows may each slide
    // along the protein at a cost per residue moved (ShiftedWindowScore, shared with that script), and only the best `top` genes of today's
    // search are scored again, so a rescored gene can only rise.
    // Arms: L41 int8, the stored residue layer exactly as MixedLevelScore reads it today; then one arm per grid cell of (cost per residue,
    // cost of the first window's own shift, how far a window may move, how many genes are rescored).
    // The grid is walked on confirm64, which L41 was chosen on, and the cell that wins there is judged once on confirm64c, which it wasn't.
    // Rule fixed before the run (the card): on confirm64c the chosen cell gains >= 2 points of homolog top-1 with the 95% genome-bootstrap CI
    // above 0 and loses <= 0.5 point of exact top-1. Writes ProteinShiftedWindows.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double shiftGain = 0.02;

        [Test]
        public void ShiftedWindows()
        {
            // SHIFT_GRID=fine refines around cost 0.05 with a charged start, where the coarse run left the fungal and the cross-genus corpora
            // closest; SHIFT_SEEN_ONLY=1 walks confirm64 and stops, so a search for one setting never touches confirm64c; SHIFT_PICK=
            // cost/start/range/top judges confirm64c at a setting chosen elsewhere instead of at this grid's winner.
            bool fine = Environment.GetEnvironmentVariable("SHIFT_GRID") == "fine";
            bool seenOnly = Environment.GetEnvironmentVariable("SHIFT_SEEN_ONLY") == "1";
            var forced = Environment.GetEnvironmentVariable("SHIFT_PICK")?.Split('/')
                .Select(v => double.Parse(v, System.Globalization.CultureInfo.InvariantCulture)).ToArray();
            var quantize = Environment.GetEnvironmentVariable("SHIFT_QUANTIZE")?.Split(',').Select(int.Parse).ToArray();
            (double PerResidue, double StartCost, int Range, int Step)[] settings = quantize is not null && forced is not null
                ? [.. quantize.Select(q => (forced[0], forced[1], (int)forced[2], q))]
                : fine
                ?
                [
                    .. from cost in new[] { 0.03, 0.05, 0.07, 0.1 }
                       from share in new[] { 0.5, 1.0, 1.5 }
                       from range in new[] { 15, 20, 25, 30, 35, 40, 50 }
                       select (cost, share * cost, range, 1),
                ]
                :
                [
                    .. from cost in new[] { 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5 }
                       from start in new[] { 0.0, 1.0 }
                       from range in new[] { 15, 50 }
                       select (cost, start * cost, range, 1),
                ];
            int[] tops = fine ? [200] : [50, 100, 200];
            string Name((double PerResidue, double StartCost, int Range, int Step) s, int top) =>
                $"cost {s.PerResidue:0.###} start {s.StartCost:0.###} range {s.Range} top {top}" + (s.Step > 1 ? $" shifts every {s.Step} aa" : "");

            // Searching for one setting runs on both sets L41 was chosen on, pooled as JointDrop pools them: 64 test genomes instead of 32,
            // because the bootstrap resamples genomes and 32 of them cannot certify a gain of 2 to 3 points. confirm64c is never touched here.
            string[] seenSets = seenOnly ? ["confirm64", "confirm64b"] : ["confirm64"];
            var seenOutcomes = new List<CodonOutcome>();
            var seenGenomes = new List<(string File, string Kind, string Genus, string Code)>();
            int seenMismatched = 0;
            if (forced is null || seenOnly)
                for (int set = 0; set < seenSets.Length; set++)
                {
                    var part = Measure(Path.Combine(GenomeCatalog.DirectoryPath, seenSets[set]), settings, tops);
                    seenOutcomes.AddRange(part.Outcomes.Select(o => o with { Genome = 1000 * set + o.Genome }));
                    seenGenomes.AddRange(part.Genomes);
                    seenMismatched += part.Mismatched;
                    TestContext.Out.WriteLine($"{seenSets[set]}: {part.Outcomes.Count(o => o.Reachable)} reachable queries, {part.Mismatched} off today's");
                }
            var reachable = seenOutcomes.Where(o => o.Reachable).ToList();
            var cells = (from s in Enumerable.Range(0, settings.Length) from t in Enumerable.Range(0, tops.Length) select (Setting: s, Top: t)).ToArray();
            double Share(List<CodonOutcome> set, Func<CodonOutcome, bool[]> hits, int arm) => set.Count(o => hits(o)[arm]) / (double)set.Count;

            var lines = new List<string>();
            var chosen = forced is not null ? (PerResidue: forced[0], StartCost: forced[1], Range: (int)forced[2], Step: 1) : default;
            int chosenTop = forced is not null ? (int)forced[3] : 0;
            if (reachable.Count > 0)
            {
                lines.Add($"{string.Join(" + ", seenSets)} grid: L41 int8 homolog top-1 {Format(Share(reachable, o => o.Homolog, 0))} over " +
                    $"{reachable.Count} reachable queries of {seenOutcomes.Count} in {seenGenomes.Count} genomes; {seenMismatched} unshifted scores off today's");
                lines.Add("Cost per residue,Start cost,Range,Shift step,Rescored,Homolog top-1,vs today,Exact top-1");
                foreach (var (c, cell) in cells.Select((cell, c) => (c, cell)).OrderByDescending(x => Share(reachable, o => o.Homolog, 1 + x.c)))
                    lines.Add(string.Join(",", Format(settings[cell.Setting].PerResidue), Format(settings[cell.Setting].StartCost), settings[cell.Setting].Range, settings[cell.Setting].Step,
                        tops[cell.Top], Format(Share(reachable, o => o.Homolog, 1 + c)), Points(PairedAgainst(reachable, o => o.Homolog, 1 + c, 0)),
                        Format(Share(seenOutcomes, o => o.Exact, 1 + c))));
                int pick = Enumerable.Range(0, cells.Length).OrderByDescending(c => Share(reachable, o => o.Homolog, 1 + c))
                    .ThenBy(c => tops[cells[c].Top]).ThenBy(c => settings[cells[c].Setting].Range).First();
                if (forced is null) (chosen, chosenTop) = (settings[cells[pick].Setting], tops[cells[pick].Top]);
                lines.Add($"Pick (best homolog top-1 on confirm64; fewest genes rescored and shortest range break a tie),{Name(settings[cells[pick].Setting], tops[cells[pick].Top])}");
                TestContext.Out.WriteLine($"confirm64 picks {Name(settings[cells[pick].Setting], tops[cells[pick].Top])}: homolog top-1 " +
                    $"{Format(Share(reachable, o => o.Homolog, 0))} -> {Format(Share(reachable, o => o.Homolog, 1 + pick))}");
            }
            if (seenOnly)
            {
                File.WriteAllLines("ProteinShiftedWindows_Grid.csv", lines);
                foreach (var line in lines) TestContext.Out.WriteLine(line);
                Assert.That(seenMismatched, Is.EqualTo(0), "unshifted scores that differ from today's");
                return;
            }

            var unseen = Measure(Path.Combine(GenomeCatalog.DirectoryPath, "confirm64c"), [chosen], [chosenTop]);
            string[] arms = ["L41 int8", "L41 int8 + shifts"];
            lines.Add("");
            lines.AddRange(Report(unseen.Genomes, unseen.Outcomes, arms, 1).Select(line => $"confirm64c,{line}"));
            var unseenReachable = unseen.Outcomes.Where(o => o.Reachable).ToList();
            var gain = PairedAgainst(unseenReachable, o => o.Homolog, 1, 0);
            var exact = PairedAgainst(unseen.Outcomes, o => o.Exact, 1, 0);
            bool holds = gain.Delta >= shiftGain && gain.Low > 0 && exact.Delta >= -groupExactLoss;
            lines.Add($"Rule (on confirm64c: >= +2 points of homolog top-1 with the CI above 0, exact top-1 losing <= 0.5),{Name(chosen, chosenTop)}: " +
                $"homolog {Points(gain)}; exact {Points(exact)}: {(holds ? "the shifted score holds" : "the shifted score loses")}");
            lines.Add($"confirm64c windows moved,{Format(unseen.Moved / (double)unseen.Outcomes.Count)} of queries had their best gene's windows moved," +
                $"{unseen.Mismatched} unshifted scores off today's");

            File.WriteAllLines("ProteinShiftedWindows.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(unseenReachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
            Assert.That(unseen.Mismatched + seenMismatched, Is.EqualTo(0), "unshifted scores that differ from today's");
            Assert.That(chosenTop, Is.GreaterThan(0), "no setting to judge");
        }

        // Arm 0 is today's score over every candidate; the rest rescore the best `tops[t]` of that pass with each setting's shifts. A
        // rescored gene can only rise, so the winner is the best rescored score when it beats the best score left outside the shortlist,
        // and otherwise the best gene outside it.
        private static (List<CodonOutcome> Outcomes, List<(string File, string Kind, string Genus, string Code)> Genomes, int Mismatched, int Moved) Measure(
            string directory, (double PerResidue, double StartCost, int Range, int Step)[] settings, int[] tops)
        {
            var (genomes, pool, codeOf, _, queries, corpus, _, stored) = LoadConfirmation((dna, protein) =>
                Concatenated(ZCurveCodonProfile.FeaturesFromGene(dna), codonFeatures, ZCurveResidueProfile.ResidueFeatures(protein),
                    ZCurveResidueProfile.ResidueCount), directory);
            var rows = new sbyte[pool.Count][];
            Parallel.For(0, pool.Count, g => rows[g] = ZCurveResidueProfile.QueryFromFeatures(stored[g]));
            int maxShift = settings.Max(s => s.Range), mostRescored = tops.Max(), cells = settings.Length * tops.Length;

            var outcomes = new CodonOutcome[queries.Count];
            var mismatched = new bool[queries.Count];
            var moved = new bool[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var atShifts = ShiftedWindowScore.AtShifts(query.Protein, maxShift, codeOf[query.Genome]);
                var today = atShifts[maxShift];
                int windows = today.Length / ZCurveResidueProfile.QueryStride;
                var scorer = new ShiftedWindowScore(maxShift, windows);
                var chosen = new int[windows];

                int[] Best(List<int> candidates)
                {
                    var scored = candidates.Select(c => (Gene: c, Score: MixedLevelScore(today, rows[c])))
                        .Where(x => x.Score is not null).Select(x => (x.Gene, Score: x.Score!.Value))
                        .OrderByDescending(x => x.Score).ThenBy(x => x.Gene).ToArray();
                    var winners = new int[1 + cells];
                    winners[0] = scored.Length == 0 ? -1 : scored[0].Gene;
                    int rescored = Math.Min(mostRescored, scored.Length);
                    var shifted = new double[rescored, settings.Length];
                    for (int r = 0; r < rescored; r++)
                    {
                        scorer.Measure(atShifts, rows[scored[r].Gene], ShiftedWindowScore.CommonWindows(today, rows[scored[r].Gene]));
                        if (scorer.Unshifted() != scored[r].Score) mismatched[n] = true;
                        for (int s = 0; s < settings.Length; s++)
                            shifted[r, s] = scorer.Score(settings[s].PerResidue, settings[s].StartCost, settings[s].Range, null, settings[s].Step);
                    }
                    for (int cell = 0; cell < cells; cell++)
                    {
                        int setting = cell / tops.Length, kept = Math.Min(tops[cell % tops.Length], rescored);
                        double outside = kept < scored.Length ? scored[kept].Score : double.NegativeInfinity, bestIn = double.NegativeInfinity;
                        int winner = -1;
                        for (int r = 0; r < kept; r++) if (shifted[r, setting] > bestIn) (bestIn, winner) = (shifted[r, setting], scored[r].Gene);
                        winners[1 + cell] = bestIn > outside ? winner : scored.Length > kept ? scored[kept].Gene : winner;
                    }
                    return winners;
                }

                var homologCandidates = corpus.Candidates(query);
                var homologBest = Best(homologCandidates);
                var exactBest = Best(SameLengthRule(pool, query).ToList());
                if (cells == 1 && homologBest[1] >= 0)
                {
                    scorer.Measure(atShifts, rows[homologBest[1]], ShiftedWindowScore.CommonWindows(today, rows[homologBest[1]]));
                    scorer.Score(settings[0].PerResidue, settings[0].StartCost, settings[0].Range, chosen, settings[0].Step);
                    moved[n] = chosen.Take(scorer.Windows).Any(v => v != 0);
                }
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });
            return (outcomes.ToList(), genomes, mismatched.Count(x => x), moved.Count(x => x));
        }
    }
}
