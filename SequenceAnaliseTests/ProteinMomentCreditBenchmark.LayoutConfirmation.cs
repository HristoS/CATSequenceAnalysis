using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // The 38-number gene layout on genomes none of the day's checks saw (2026-12-16, approved the same day): CODON_CONFIRM_DIR =
    // data/genomes/confirm64b (seed 20261216, confirm64's genera excluded), then again on confirm64 to replicate the importance part.
    // L38 = the 27 without position 1's curvatures (24), the group shares LVIMC / AGSTP / FYW / EDNQ with P0-P2 (12; KRH left out, the
    // shares sum to 1), and H, the windowed hydrophobic moment at 100 and 180 degrees (2). Numbers left out get weight 0; weights are
    // 1 / variance on the training half.
    // Arms: C (today's 27), L38, C+R5+H (44, the day's best before the layout pick), L41 (L38 with position 1's curvatures back), and
    // L38 without each group: position-1 means / trends, position-2 means / trends / curvatures, the 9 pairs, the group shares' means /
    // trends / curvatures, H's helix or strand number, and every z (strong/weak) term.
    // Rules fixed before the run:
    // - confirmation (on confirm64b only): L38 gains >= 3 points of homolog top-1 over C with the CI above 0 and loses <= 0.5 point of
    //   exact top-1 -> a build card; otherwise stop;
    // - a group may be dropped only if leaving it out of L38 costs <= 0.5 point of homolog top-1 and <= 0.5 of exact top-1 on both sets.
    // Per number (diagnostic, no rule): for each reachable query, L38's best homolog against its best-scoring non-homolog; the mean over
    // queries of (weighted squared window difference to the non-homolog - to the homolog). Positive means the number pushes the homolog
    // ahead. Writes ProteinLayoutConfirmation.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const double layoutGain = 0.03, dropLoss = 0.005;

        [Test]
        public void LayoutConfirmation()
        {
            var directory = Environment.GetEnvironmentVariable("CODON_CONFIRM_DIR") ?? "";
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation();
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var hard = HardMembership(aminoGroups);
            var extraOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => extraOf[g] = Concatenated(GroupWindows(pool[g].Protein, hard), groupFeatures, PeriodWindows(pool[g].Protein), 2));
            const int extraWidth = groupFeatures + 2;
            var extraWeights = InverseVariance(trainingGenes.Select(g => extraOf[g]), extraWidth);
            var names = codonFeatureNames.Concat(Enumerable.Range(0, groupFeatures).Select(f => $"share {aminoGroups[f % 5]} {new[] { "mean", "trend", "curvature" }[f / 5]}"))
                .Concat(["H helix", "H strand"]).ToArray();

            // Arms as (codon numbers left out, extra numbers left out); extra numbers: 0-14 the shares (5 per moment), 15 helix, 16 strand.
            int[] krh = [4, 9, 14];
            int[] Range(int from, int count) => Enumerable.Range(from, count).ToArray();
            var l38Codon = Range(6, 3);
            (string Name, int[] Codon, int[] Extra)[] layouts =
            [
                ("L38", l38Codon, krh),
                ("C+R5+H (44)", [], []),
                ("L41 (+ position-1 curvatures)", [], krh),
                ("L38 - position-1 means", [.. l38Codon, .. Range(0, 3)], krh),
                ("L38 - position-1 trends", [.. l38Codon, .. Range(3, 3)], krh),
                ("L38 - position-2 means", [.. l38Codon, .. Range(9, 3)], krh),
                ("L38 - position-2 trends", [.. l38Codon, .. Range(12, 3)], krh),
                ("L38 - position-2 curvatures", [.. l38Codon, .. Range(15, 3)], krh),
                ("L38 - pairs", [.. l38Codon, .. Range(18, 9)], krh),
                ("L38 - share means", l38Codon, [.. krh, .. Range(0, 4)]),
                ("L38 - share trends", l38Codon, [.. krh, .. Range(5, 4)]),
                ("L38 - share curvatures", l38Codon, [.. krh, .. Range(10, 4)]),
                ("L38 - H helix", l38Codon, [.. krh, 15]),
                ("L38 - H strand", l38Codon, [.. krh, 16]),
                ("L38 - z terms", [.. l38Codon, 2, 5, 11, 14, 17, 20, 23, 24, 25, 26], krh),
            ];
            var weightsOf = layouts.Select(l => (Codon: Masked(codonWeights, l.Codon), Extra: Masked(extraWeights, l.Extra))).ToArray();
            string[] arms = ["C", .. layouts.Select(l => l.Name)];
            const int l38Arm = 1;

            var margins = new List<double[]>();
            var marginLock = new object();
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var codonQuery = CodonFromProtein(query.Protein, codeOf[query.Genome]);
                var extraQuery = Concatenated(GroupWindows(query.Protein, hard), groupFeatures, PeriodWindows(query.Protein), 2);
                Func<int, double?>[] scorers =
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    .. weightsOf.Select(w => (Func<int, double?>)(c => PairScore(codonQuery, pool[c].Codon, w.Codon, extraQuery, extraOf[c], w.Extra))),
                ];
                var homologCandidates = corpus.Candidates(query).ToList();
                var exactCandidates = SameLengthRule(pool, query).ToList();
                int[] homologBest = scorers.Select(s => BestOf(homologCandidates, s)).ToArray();
                int[] exactBest = scorers.Select(s => BestOf(exactCandidates, s)).ToArray();
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());

                // The per-number margin under L38: its best homolog against its best non-homolog (aligning down L38's ranking as needed).
                var l38 = scorers[l38Arm];
                var homologs = key.Where(k => k.Value.Is).Select(k => k.Key).ToList();
                if (homologs.Count == 0) return;
                int homolog = BestOf(homologs, l38);
                if (homolog < 0) return;
                int impostor = -1;
                foreach (int c in homologCandidates.Select(c => (c, Score: l38(c))).Where(x => x.Score is not null).OrderByDescending(x => x.Score).Take(20).Select(x => x.c))
                {
                    if (!key.ContainsKey(c)) foreach (var entry in corpus.Key(query, [c])) key[entry.Key] = entry.Value;
                    if (!key[c].Is) { impostor = c; break; }
                }
                if (impostor < 0) return;
                var toHomolog = Contributions(codonQuery, pool[homolog].Codon, extraQuery, extraOf[homolog], weightsOf[0].Codon, weightsOf[0].Extra);
                var toImpostor = Contributions(codonQuery, pool[impostor].Codon, extraQuery, extraOf[impostor], weightsOf[0].Codon, weightsOf[0].Extra);
                lock (marginLock) margins.Add(toImpostor.Zip(toHomolog, (i, h) => i - h).ToArray());
            });

            var all = outcomes.ToList();
            var lines = Report(genomes, all, arms, l38Arm);
            lines.Insert(0, $"Corpus: {directory}");
            var reachable = all.Where(o => o.Reachable).ToList();
            var gain = PairedAgainst(reachable, o => o.Homolog, l38Arm, 0);
            var exact = PairedAgainst(all, o => o.Exact, l38Arm, 0);
            bool go = gain.Delta >= layoutGain && gain.Low > 0 && exact.Delta >= -groupExactLoss;
            lines.Add($"Confirmation rule (L38 >= +3 points over C with CI above 0; exact loss <= 0.5; judged on confirm64b),{Points(gain)}; exact {Points(exact)}: " +
                (go ? "go: a build card" : "stop"));
            for (int arm = 4; arm < arms.Length; arm++)
            {
                var loss = PairedAgainst(reachable, o => o.Homolog, arm, l38Arm);
                var exactLoss = PairedAgainst(all, o => o.Exact, arm, l38Arm);
                lines.Add($"Drop rule ({arms[arm]} costs <= 0.5 point of homolog and exact top-1 against L38; must hold on both sets),{Points(loss)}; exact {Points(exactLoss)}: " +
                    (loss.Delta >= -dropLoss && exactLoss.Delta >= -dropLoss ? "droppable on this set" : "keep"));
            }
            lines.Add($"Per-number margin under L38 ({margins.Count} queries with a homolog and a non-homolog),Number,Mean margin,SE,Share of queries where it helps");
            for (int f = 0; f < names.Length; f++)
            {
                bool used = f < codonFeatures ? weightsOf[0].Codon[f] > 0 : weightsOf[0].Extra[f - codonFeatures] > 0;
                if (!used) continue;
                var values = margins.Select(m => m[f]).ToList();
                double mean = values.Average(), sd = Math.Sqrt(values.Sum(v => (v - mean) * (v - mean)) / (values.Count - 1));
                lines.Add($"margin,{names[f]},{mean:F4},{sd / Math.Sqrt(values.Count):F4},{values.Count(v => v > 0) / (double)values.Count:F3}");
            }
            File.WriteAllLines("ProteinLayoutConfirmation.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // Per number, its weighted squared difference averaged over the common windows (codon numbers first, then the extra ones).
        private static double[] Contributions(double[] codonQuery, double[] codon, double[] extraQuery, double[] extra, double[] codonWeights, double[] extraWeights)
        {
            int extraWidth = extraWeights.Length;
            int count = Math.Min(Math.Min(codonQuery.Length, codon.Length) / codonFeatures, Math.Min(extraQuery.Length, extra.Length) / extraWidth);
            var result = new double[codonFeatures + extraWidth];
            for (int w = 0; w < count; w++)
            {
                for (int f = 0; f < codonFeatures; f++)
                {
                    double d = codonQuery[w * codonFeatures + f] - codon[w * codonFeatures + f];
                    result[f] += codonWeights[f] * d * d / count;
                }
                for (int f = 0; f < extraWidth; f++)
                {
                    double d = extraQuery[w * extraWidth + f] - extra[w * extraWidth + f];
                    result[codonFeatures + f] += extraWeights[f] * d * d / count;
                }
            }
            return result;
        }
    }
}
