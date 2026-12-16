using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // The length band across genera (card 2026-12-15): translation_layer_check.cs --bands found a band of +-20% for queries under 500 aa
    // (today +-10%) gains 1.5 points of ortholog first on close relatives at no cost to own gene first; this is the cross-genus test on
    // CodonConfirmation's corpus (64 genomes, one per genus; own genus removed; CODON_CONFIRM_DIR as there). Arms: C (the stored 27,
    // CodonConfirmation's weights) at +-10%, +-20%, +-30%, +-40%, the harness's length rule otherwise unchanged (short queries never see
    // genes of 500+ aa). A wider band makes more queries reachable, so reachability is fixed once for every arm: a homolog among any
    // band's prefiltered candidates or any arm's best; a homolog only a wider band reaches is a miss at +-10%, as in production. Sanity:
    // +-10% on the old denominator (reachable at +-10%) must give gate A's C, 66.1%. Rule fixed before the run: go (a build card) if the
    // best of +-20% / +-30% gains >= 1 point of homolog top-1 with the 95% genome-bootstrap CI above 0 and loses <= 0.5 point of exact
    // top-1 overall and in every length band; stop if the CI includes 0 or exact top-1 loses more anywhere; a gain with its CI above 0 but
    // under 1 point is the author's decision. Writes ProteinLengthBand.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double bandGain = 0.01, bandExactLoss = 0.005;
        private static readonly double[] lengthBands = [0.10, 0.20, 0.30, 0.40];

        [Test]
        public void BandConfirmation()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, _, _) = LoadConfirmation();
            var outcomes = new CodonOutcome[queries.Count];
            var narrowReachable = new bool[queries.Count];
            var narrowHomolog = new bool[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var codonQuery = CodonFromProtein(query.Protein, codeOf[query.Genome]);
                double? Codon(int c) => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights);

                var homologOf = lengthBands.Select(b => corpus.Candidates(query, b)).ToList();
                int[] homologBest = homologOf.Select(c => BestOf(c, Codon)).ToArray();
                int[] exactBest = lengthBands.Select(b => BestOf(SameLengthRule(pool, query, b), Codon)).ToArray();
                var prefiltered = homologOf.Select(c => corpus.Prefiltered(query, c).ToList()).ToList();
                var key = corpus.Key(query, prefiltered.SelectMany(p => p).Concat(homologBest).Where(g => g >= 0));
                bool IsHomolog(int g) => g >= 0 && key[g].Is;
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(IsHomolog).ToArray(), exactBest.Select(g => g == index).ToArray());
                narrowReachable[n] = prefiltered[0].Append(homologBest[0]).Any(IsHomolog);
                narrowHomolog[n] = IsHomolog(homologBest[0]);
            });

            var all = outcomes.ToList();
            int narrowCount = narrowReachable.Count(r => r);
            int widened = Enumerable.Range(0, queries.Count).Count(n => outcomes[n].Reachable && !narrowReachable[n]);
            TestContext.Out.WriteLine($"Sanity: +-10% on the old denominator {narrowHomolog.Where((_, n) => narrowReachable[n]).Count(h => h) / (double)narrowCount:P1} " +
                $"of {narrowCount} reachable (gate A's C: 66.1% of 380); reachable at any band {all.Count(o => o.Reachable)}, {widened} of them only through a wider band");

            string ArmName(int arm) => $"+-{lengthBands[arm] * 100:0}%";
            var lines = new List<string> { "Set,Arm,Homolog queries,Homolog top-1,vs +-10%,Exact queries,Exact top-1,vs +-10%" };
            (double Delta, double Low, double High) Homolog(List<CodonOutcome> set, int arm) => PairedAgainst(set.Where(o => o.Reachable).ToList(), o => o.Homolog, arm, 0);
            (double Delta, double Low, double High) Exact(List<CodonOutcome> set, int arm) => PairedAgainst(set, o => o.Exact, arm, 0);
            void Rows(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                for (int arm = 0; arm < lengthBands.Length; arm++)
                    lines.Add(string.Join(",", name, ArmName(arm), reachable.Count,
                        Format(reachable.Count == 0 ? double.NaN : reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                        arm == 0 || reachable.Count == 0 ? "" : Points(Homolog(set, arm)), set.Count,
                        Format(set.Count == 0 ? double.NaN : set.Count(o => o.Exact[arm]) / (double)set.Count), arm == 0 || set.Count == 0 ? "" : Points(Exact(set, arm))));
            }

            Rows("all", all);
            for (int band = 0; band < 5; band++) Rows(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Rows(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());

            int best = new[] { 1, 2 }.MaxBy(arm => Homolog(all, arm).Delta);
            var gain = Homolog(all, best);
            var exactLosses = Enumerable.Range(0, 5).Select(band => all.Where(o => o.Band == band).ToList()).Where(set => set.Count > 0)
                .Select(set => Exact(set, best).Delta).Append(Exact(all, best).Delta).ToList();
            bool exactHolds = exactLosses.All(d => d >= -bandExactLoss);
            string verdict = !exactHolds || gain.Low <= 0 ? "stop" : gain.Delta >= bandGain ? "go: a build card" : "the author's decision (gain under 1 point)";
            lines.Add($"Rule (best of +-20% / +-30% >= +1 point homolog top-1 with CI above 0; exact top-1 loss <= 0.5 point overall and in every band)," +
                $"{ArmName(best)}: homolog {Points(gain)}; exact {Points(Exact(all, best))}; worst band exact {100 * exactLosses.Min():+0.0;-0.0} points: {verdict}");
            File.WriteAllLines("ProteinLengthBand.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(all.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }
    }
}
