using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Query cuts, gate A (card 2026-12-15): does searching a protein also cut at its first inner Met find homologs of other genera better?
    // translation_layer_check.cs --near-starts measured +2.3 / +3.2 points of ortholog first within a genus (bacteria / phages); this is
    // the cross-genus test on CodonConfirmation's corpus (64 genomes, one per genus; own genus removed; CODON_CONFIRM_DIR as there).
    // Arms, all on C (the stored 27, CodonConfirmation's weights): C the protein alone; Q1 and Q2 the protein and its cuts at the first
    // 1 or 2 inner Met leaving >= 50 aa, each cut with its own length rule, a gene scoring its best over the cuts; Q2in Q2 with every cut
    // kept to the genes the whole protein's length rule admits (no extra rows read). Rule fixed before the run: Q2 gains >= 2 points of
    // homolog top-1 with the 95% genome-bootstrap CI above 0, and loses <= 0.5 point of exact top-1 overall and at 500+ aa; otherwise
    // stop. Writes ProteinQueryCuts.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double cutGain = 0.02, cutExactLoss = 0.005;
        private static readonly string[] cutArms = ["C protein alone", "Q1 + 1 cut", "Q2 + 2 cuts", "Q2in cuts inside the band"];

        [Test]
        public void QueryCutConfirmation()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, _, _) = LoadConfirmation();
            var outcomes = new CodonOutcome[queries.Count];
            var cutsMade = new int[queries.Count];
            var firstCut = new int[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var cuts = Cuts(query.Protein, 2);
                cutsMade[n] = cuts.Count - 1;
                firstCut[n] = cuts.Count > 1 ? cuts[1] : -1;
                var forms = cuts.Select(c => (Gene: query with { Protein = query.Protein[c..] }, Codon: CodonFromProtein(query.Protein[c..], codeOf[query.Genome]))).ToList();

                var homologOf = forms.Select(f => corpus.Candidates(f.Gene)).ToList();
                var exactOf = forms.Select(f => SameLengthRule(pool, f.Gene).ToList()).ToList();
                int Best(List<List<int>> candidatesOf, int formCount, HashSet<int>? within)
                {
                    var best = new Dictionary<int, double>();
                    for (int f = 0; f < Math.Min(formCount, forms.Count); f++)
                        foreach (int c in candidatesOf[f])
                        {
                            if (f > 0 && within is not null && !within.Contains(c)) continue;
                            if (CodonScore(forms[f].Codon, pool[c].Codon, codonFeatures, codonWeights) is double score
                                && (!best.TryGetValue(c, out double old) || score > old)) best[c] = score;
                        }
                    return best.Count == 0 ? -1 : best.MaxBy(b => b.Value).Key;
                }

                var homologBand = homologOf[0].ToHashSet();
                var exactBand = exactOf[0].ToHashSet();
                int[] homologBest = [Best(homologOf, 1, null), Best(homologOf, 2, null), Best(homologOf, 3, null), Best(homologOf, 3, homologBand)];
                int[] exactBest = [Best(exactOf, 1, null), Best(exactOf, 2, null), Best(exactOf, 3, null), Best(exactOf, 3, exactBand)];
                var key = corpus.Key(query, corpus.Prefiltered(query, homologOf[0]).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var positions = firstCut.Where(c => c > 0).Order().ToList();
            TestContext.Out.WriteLine($"{queries.Count} queries: no cut {cutsMade.Count(c => c == 0)}, 1 cut {cutsMade.Count(c => c == 1)}, 2 cuts {cutsMade.Count(c => c == 2)}; " +
                $"first cut at residue median {positions[positions.Count / 2] + 1}, 90th percentile {positions[(int)(0.9 * (positions.Count - 1))] + 1}");

            var lines = new List<string> { "Set,Arm,Homolog queries,Homolog top-1,vs C,Exact queries,Exact top-1,vs C" };
            (double Delta, double Low, double High) Homolog(List<CodonOutcome> set, int arm) => PairedAgainst(set.Where(o => o.Reachable).ToList(), o => o.Homolog, arm, 0);
            (double Delta, double Low, double High) Exact(List<CodonOutcome> set, int arm) => PairedAgainst(set, o => o.Exact, arm, 0);
            void Rows(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                for (int arm = 0; arm < cutArms.Length; arm++)
                    lines.Add(string.Join(",", name, cutArms[arm], reachable.Count,
                        Format(reachable.Count == 0 ? double.NaN : reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                        arm == 0 || reachable.Count == 0 ? "" : Points(Homolog(set, arm)), set.Count,
                        Format(set.Count == 0 ? double.NaN : set.Count(o => o.Exact[arm]) / (double)set.Count), arm == 0 ? "" : Points(Exact(set, arm))));
            }

            var all = outcomes.ToList();
            Rows("all", all);
            for (int band = 0; band < 5; band++) Rows(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Rows(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());

            var gain = Homolog(all, 2);
            var exact = Exact(all, 2);
            var longExact = Exact(all.Where(o => o.Band == 4).ToList(), 2);
            bool go = gain.Delta >= cutGain && gain.Low > 0 && exact.Delta >= -cutExactLoss && longExact.Delta >= -cutExactLoss;
            lines.Add($"Rule (Q2 >= +2 points homolog top-1 with CI above 0; exact top-1 loss <= 0.5 point overall and at 500+ aa)," +
                $"homolog {Points(gain)}; exact {Points(exact)}; 500+ aa exact {Points(longExact)}: {(go ? "go: gate B" : "stop")}");
            File.WriteAllLines("ProteinQueryCuts.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(all.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // Where the protein's forms start: 0, then its first `count` inner Met that leave >= 50 aa.
        private static List<int> Cuts(string protein, int count)
        {
            var cuts = new List<int> { 0 };
            for (int m = 1; m < protein.Length && cuts.Count <= count; m++)
                if (protein[m] == 'M' && protein.Length - m >= minResidues) cuts.Add(m);
            return cuts;
        }
    }
}
