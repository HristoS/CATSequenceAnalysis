using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Amino-acid groups and a substitution table across genera (the author's idea, card 2026-12-16), on CodonConfirmation's corpus (64
    // genomes, one per genus; own genus removed; CODON_CONFIRM_DIR as there), with the +-10% band and the harness's length rule. Arms:
    // - C: the stored 27 (CodonConfirmation's weights), the query from the protein as translated;
    // - CM: C with the query's first residue M, as a protein database gives it (GTG/TTG starts translate to V/L here);
    // - S: the first codon left out of both sides' windows (same window cut, so a 50 aa gene keeps its 5 windows);
    // - R5: per window P0-P2 of the shares of 5 groups, LVIMC / AGSTP / FYW / EDNQ / KRH (Murphy, Wallqvist & Levy 2000's 4-letter
    //   alphabet, Protein Eng 13:149, with its charged-polar group split into acid/amide and basic, as their 8-letter alphabet keeps them),
    //   from the protein on both sides;
    // - C+R5: both, one distance over the 27 + 15 numbers;
    // - R5-M: R5 with each residue's membership spread over the groups by BLOSUM62 (NCBI's matrix, half bits): residue i counts in group h
    //   as sum over j in h of p_j 2^(s_ij / 2), normalized, with p the training half's amino-acid composition. The Euclidean distance on the
    //   spread shares is a quadratic form on the hard shares whose matrix says which groups substitute for each other.
    // Weights are 1 / variance on the training half's genes for every arm. Rule fixed before the run: go (a build card) if the best of R5,
    // C+R5 and R5-M gains >= 2 points of homolog top-1 against C with the 95% genome-bootstrap CI above 0 and loses <= 0.5 point of exact
    // top-1; otherwise stop. S is adopted only if it gains >= 0.5 point against CM with its CI above 0. Writes ProteinAminoGroups.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int groupFeatures = 15;
        private const double groupGain = 0.02, groupExactLoss = 0.005, startGain = 0.005;
        private const string blosumOrder = "ARNDCQEGHILKMFPSTWYV";
        private static readonly string[] aminoGroups = ["LVIMC", "AGSTP", "FYW", "EDNQ", "KRH"];
        private static readonly string[] groupArms = ["C", "CM", "S", "R5", "C+R5", "R5-M"];

        // BLOSUM62 from https://ftp.ncbi.nlm.nih.gov/blast/matrices/BLOSUM62 (fetched 2026-12-16), the 20 standard rows in blosumOrder.
        private static readonly int[][] blosum62 =
        [
            [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0],
            [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3],
            [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3],
            [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3],
            [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1],
            [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2],
            [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2],
            [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3],
            [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3],
            [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3],
            [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1],
            [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2],
            [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1],
            [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1],
            [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2],
            [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2],
            [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0],
            [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3],
            [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1],
            [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4],
        ];

        [Test]
        public void AminoGroupConfirmation()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, afterStart) = LoadConfirmation((dna, protein) =>
                CodonWindows(protein.Length, r => r == 0 ? null : Descriptor(BaseAxes(dna[3 * r]), BaseAxes(dna[3 * r + 1]))).Select(v => (double)(Half)v).ToArray());

            var hard = HardMembership();
            var soft = SoftMembership(pool.Where(g => training.Contains(g.Genome)).Select(g => g.Protein));
            var hardOf = new double[pool.Count][];
            var softOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g => (hardOf[g], softOf[g]) = (GroupWindows(pool[g].Protein, hard), GroupWindows(pool[g].Protein, soft)));
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var startWeights = InverseVariance(trainingGenes.Select(g => afterStart[g]), codonFeatures);
            var hardWeights = InverseVariance(trainingGenes.Select(g => hardOf[g]), groupFeatures);
            var softWeights = InverseVariance(trainingGenes.Select(g => softOf[g]), groupFeatures);
            TestContext.Out.WriteLine("Soft membership (rows: residue; columns: " + string.Join(" / ", aminoGroups) + "): " +
                string.Join("; ", blosumOrder.Select(a => $"{a} " + string.Join(" ", soft[a - 'A']!.Select(v => v.ToString("F2"))))));

            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                string code = codeOf[query.Genome];
                var codonQuery = CodonFromProtein(query.Protein, code);
                var metQuery = CodonFromProtein("M" + query.Protein[1..], code);
                var synonyms = SynonymTable(code);
                var startQuery = CodonWindows(query.Protein.Length, r => r == 0 ? null : synonyms[char.ToUpperInvariant(query.Protein[r]) - 'A'] ?? new double[15]);
                var hardQuery = GroupWindows(query.Protein, hard);
                var softQuery = GroupWindows(query.Protein, soft);
                Func<int, double?>[] scorers =
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => CodonScore(metQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => CodonScore(startQuery, afterStart[c], codonFeatures, startWeights),
                    c => CodonScore(hardQuery, hardOf[c], groupFeatures, hardWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, hardQuery, hardOf[c], hardWeights),
                    c => CodonScore(softQuery, softOf[c], groupFeatures, softWeights),
                ];

                var homologCandidates = corpus.Candidates(query).ToList();
                var exactCandidates = SameLengthRule(pool, query).ToList();
                int[] homologBest = scorers.Select(s => BestOf(homologCandidates, s)).ToArray();
                int[] exactBest = scorers.Select(s => BestOf(exactCandidates, s)).ToArray();
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var all = outcomes.ToList();
            var lines = new List<string> { "Set,Arm,Homolog queries,Homolog top-1,vs C,Exact queries,Exact top-1,vs C" };
            (double Delta, double Low, double High) Homolog(List<CodonOutcome> set, int arm, int against = 0) =>
                PairedAgainst(set.Where(o => o.Reachable).ToList(), o => o.Homolog, arm, against);
            (double Delta, double Low, double High) Exact(List<CodonOutcome> set, int arm, int against = 0) => PairedAgainst(set, o => o.Exact, arm, against);
            void Rows(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                for (int arm = 0; arm < groupArms.Length; arm++)
                    lines.Add(string.Join(",", name, groupArms[arm], reachable.Count,
                        Format(reachable.Count == 0 ? double.NaN : reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                        arm == 0 || reachable.Count == 0 ? "" : Points(Homolog(set, arm)), set.Count,
                        Format(set.Count == 0 ? double.NaN : set.Count(o => o.Exact[arm]) / (double)set.Count), arm == 0 || set.Count == 0 ? "" : Points(Exact(set, arm))));
            }

            Rows("all", all);
            for (int band = 0; band < 5; band++) Rows(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Rows(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());

            int best = new[] { 3, 4, 5 }.MaxBy(arm => Homolog(all, arm).Delta);
            var gain = Homolog(all, best);
            var exact = Exact(all, best);
            string verdict = gain.Delta >= groupGain && gain.Low > 0 && exact.Delta >= -groupExactLoss ? "go: a build card" : "stop";
            lines.Add($"Rule (best of R5 / C+R5 / R5-M >= +2 points homolog top-1 against C with CI above 0; exact top-1 loss <= 0.5 point)," +
                $"{groupArms[best]}: homolog {Points(gain)}; exact {Points(exact)}: {verdict}");
            var start = Homolog(all, 2, 1);
            lines.Add($"Rule (S >= +0.5 point homolog top-1 against CM with CI above 0),S vs CM: homolog {Points(start)}; exact {Points(Exact(all, 2, 1))}; " +
                $"CM vs C: homolog {Points(Homolog(all, 1))}: {(start.Delta >= startGain && start.Low > 0 ? "adopt" : "not adopted")}");
            File.WriteAllLines("ProteinAminoGroups.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(all.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // Does C+R5's gain need storage (2026-12-16, the control of AminoGroupConfirmation's build card; same corpus and CODON_CONFIRM_DIR)?
        // The groups' window means are nearly a function of the stored 27: the four bases' (1, x, y, z) vectors are orthogonal, so a
        // window's position-1 and position-2 means and pair means give the 16 (position 1, position 2) base-pair frequencies, and each
        // pair's 4 codons share it among the groups (TT: Phe/Leu, TG: Cys/Trp, AG: Ser/Arg straddle two). Their trends and curvatures are
        // not in the 27. Arms: C; C+R5 (the reproduction); C+R5 P0 only, from the protein; C+D5 (group means rebuilt from the 27 on both
        // sides: no storage); C+D5q (rebuilt on the stored side, from the protein on the query side: no storage either). Rule fixed before
        // the run: C+R5 must reproduce >= +2 points, else stop; if the better no-storage arm reaches >= 2/3 of C+R5's gain, build that
        // (a scoring change); otherwise the build card stores all 15. Writes ProteinAminoGroupControl.csv.
        [Test]
        public void AminoGroupStorageControl()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation();
            var hard = HardMembership();
            var pairGroups = codeOf.Distinct().ToDictionary(code => code, PairGroups);
            var r5Of = new double[pool.Count][];
            var r5MeanOf = new double[pool.Count][];
            var derivedOf = new double[pool.Count][];
            Parallel.For(0, pool.Count, g =>
            {
                r5Of[g] = GroupWindows(pool[g].Protein, hard);
                r5MeanOf[g] = GroupMeans(r5Of[g]);
                derivedOf[g] = DerivedGroups(pool[g].Codon, pairGroups[codeOf[pool[g].Genome]]);
            });
            var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
            var r5Weights = InverseVariance(trainingGenes.Select(g => r5Of[g]), groupFeatures);
            var meanWeights = InverseVariance(trainingGenes.Select(g => r5MeanOf[g]), aminoGroups.Length);
            var derivedWeights = InverseVariance(trainingGenes.Select(g => derivedOf[g]), aminoGroups.Length);
            var agreement = trainingGenes.Take(20000).SelectMany(g => r5MeanOf[g].Zip(derivedOf[g], (a, b) => Math.Abs(a - b))).ToList();
            TestContext.Out.WriteLine($"Group means rebuilt from the 27 against the protein's, training genes: mean |difference| {agreement.Average():F4}, " +
                $"99th percentile {agreement.Order().ElementAt((int)(0.99 * agreement.Count)):F4}");

            string[] arms = ["C", "C+R5", "C+R5 P0", "C+D5", "C+D5q"];
            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var codonQuery = CodonFromProtein(query.Protein, codeOf[query.Genome]);
                var r5Query = GroupWindows(query.Protein, hard);
                var meanQuery = GroupMeans(r5Query);
                var derivedQuery = DerivedGroups(codonQuery, pairGroups[codeOf[query.Genome]]);
                Func<int, double?>[] scorers =
                [
                    c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, r5Query, r5Of[c], r5Weights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, meanQuery, r5MeanOf[c], meanWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, derivedQuery, derivedOf[c], derivedWeights),
                    c => PairScore(codonQuery, pool[c].Codon, codonWeights, meanQuery, derivedOf[c], derivedWeights),
                ];
                var homologCandidates = corpus.Candidates(query).ToList();
                var exactCandidates = SameLengthRule(pool, query).ToList();
                int[] homologBest = scorers.Select(s => BestOf(homologCandidates, s)).ToArray();
                int[] exactBest = scorers.Select(s => BestOf(exactCandidates, s)).ToArray();
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var all = outcomes.ToList();
            var lines = new List<string> { "Set,Arm,Homolog queries,Homolog top-1,vs C,vs C+R5,Exact queries,Exact top-1,vs C" };
            void Rows(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                for (int arm = 0; arm < arms.Length; arm++)
                    lines.Add(string.Join(",", name, arms[arm], reachable.Count,
                        Format(reachable.Count == 0 ? double.NaN : reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                        arm == 0 || reachable.Count == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 0)),
                        arm < 2 || reachable.Count == 0 ? "" : Points(PairedAgainst(reachable, o => o.Homolog, arm, 1)), set.Count,
                        Format(set.Count == 0 ? double.NaN : set.Count(o => o.Exact[arm]) / (double)set.Count),
                        arm == 0 || set.Count == 0 ? "" : Points(PairedAgainst(set, o => o.Exact, arm, 0))));
            }
            Rows("all", all);
            for (int band = 0; band < 5; band++) Rows(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Rows(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());

            var reachableAll = all.Where(o => o.Reachable).ToList();
            var full = PairedAgainst(reachableAll, o => o.Homolog, 1, 0);
            int cheap = new[] { 3, 4 }.MaxBy(arm => PairedAgainst(reachableAll, o => o.Homolog, arm, 0).Delta);
            var cheapGain = PairedAgainst(reachableAll, o => o.Homolog, cheap, 0);
            string verdict = full.Delta < groupGain ? "stop: C+R5 not reproduced"
                : cheapGain.Delta >= 2.0 / 3 * full.Delta ? $"build {arms[cheap]}: a scoring change, no storage" : "build card: store all 15";
            lines.Add($"Rule (C+R5 >= +2 points, else stop; better of C+D5 / C+D5q >= 2/3 of C+R5's gain -> no storage),C+R5 {Points(full)}; " +
                $"{arms[cheap]} {Points(cheapGain)}; {verdict}");
            File.WriteAllLines("ProteinAminoGroupControl.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachableAll.Count, Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // R5's P0 block: the window means of the 5 group shares.
        private static double[] GroupMeans(double[] r5)
        {
            int count = r5.Length / groupFeatures;
            var means = new double[count * aminoGroups.Length];
            for (int w = 0; w < count; w++) Array.Copy(r5, w * groupFeatures, means, w * aminoGroups.Length, aminoGroups.Length);
            return means;
        }

        // Per (position 1, position 2) base pair in TCAG order, the share of each group among its codons that aren't stops.
        private static double[][] PairGroups(string code)
        {
            var shares = new double[16][];
            for (int pair = 0; pair < 16; pair++)
            {
                shares[pair] = new double[aminoGroups.Length];
                var letters = Enumerable.Range(0, 4).Select(third => code[4 * pair + third]).Where(a => a != '*').ToList();
                foreach (char a in letters) shares[pair][Array.FindIndex(aminoGroups, g => g.Contains(a))] += 1.0 / letters.Count;
            }
            return shares;
        }

        // The group means of each window from its 27: the base-pair frequencies f(b1, b2) = 1/16 sum over a, c in {1, x, y, z} of
        // v(b1)_a v(b2)_c E[a1 c2], then the pairs' group shares.
        private static double[] DerivedGroups(double[] codon, double[][] pairGroups)
        {
            const string codonBases = "TCAG";
            var vectors = codonBases.Select(b => { var (x, y, z) = BaseAxes(b); return new[] { 1.0, x, y, z }; }).ToArray();
            int count = codon.Length / codonFeatures;
            var result = new double[count * aminoGroups.Length];
            var moments = new double[4, 4];
            for (int w = 0; w < count; w++)
            {
                int o = w * codonFeatures;
                moments[0, 0] = 1;
                for (int axis = 0; axis < 3; axis++)
                {
                    moments[1 + axis, 0] = codon[o + axis];
                    moments[0, 1 + axis] = codon[o + 9 + axis];
                    for (int other = 0; other < 3; other++) moments[1 + axis, 1 + other] = codon[o + 18 + 3 * axis + other];
                }
                for (int b1 = 0; b1 < 4; b1++)
                    for (int b2 = 0; b2 < 4; b2++)
                    {
                        double frequency = 0;
                        for (int a = 0; a < 4; a++)
                            for (int c = 0; c < 4; c++) frequency += vectors[b1][a] * vectors[b2][c] * moments[a, c];
                        frequency /= 16;
                        for (int g = 0; g < aminoGroups.Length; g++) result[w * aminoGroups.Length + g] += frequency * pairGroups[4 * b1 + b2][g];
                    }
            }
            return result;
        }

        // One distance over both feature sets: per window the weighted squares of the 27 and the group numbers together.
        private static double? PairScore(double[] codonQuery, double[] codon, double[] codonWeights, double[] groupQuery, double[] group, double[] groupWeights)
        {
            int groupWidth = groupWeights.Length;
            int count = Math.Min(Math.Min(codonQuery.Length, codon.Length) / codonFeatures, Math.Min(groupQuery.Length, group.Length) / groupWidth);
            if (count == 0) return null;
            double total = 0;
            for (int w = 0; w < count; w++)
            {
                double squared = 0;
                for (int f = 0; f < codonFeatures; f++)
                {
                    double d = codonQuery[w * codonFeatures + f] - codon[w * codonFeatures + f];
                    squared += codonWeights[f] * (d * d);
                }
                for (int f = 0; f < groupWidth; f++)
                {
                    double d = groupQuery[w * groupWidth + f] - group[w * groupWidth + f];
                    squared += groupWeights[f] * (d * d);
                }
                total += Math.Sqrt(squared);
            }
            return 1 - total / count;
        }

        private static double[]?[] HardMembership() => HardMembership(aminoGroups);

        private static double[]?[] HardMembership(string[] groups)
        {
            var table = new double[]?[26];
            for (int g = 0; g < groups.Length; g++)
                foreach (char a in groups[g])
                {
                    table[a - 'A'] = new double[groups.Length];
                    table[a - 'A']![g] = 1;
                }
            return table;
        }

        private static double[]?[] SoftMembership(IEnumerable<string> proteins)
        {
            var counts = new double[blosumOrder.Length];
            foreach (var protein in proteins)
                foreach (char c in protein)
                    if (blosumOrder.IndexOf(c) is int j && j >= 0) counts[j]++;
            double total = counts.Sum();
            var table = new double[]?[26];
            for (int i = 0; i < blosumOrder.Length; i++)
            {
                var membership = new double[aminoGroups.Length];
                for (int j = 0; j < blosumOrder.Length; j++)
                {
                    int group = Array.FindIndex(aminoGroups, g => g.Contains(blosumOrder[j]));
                    membership[group] += counts[j] / total * Math.Pow(2, blosum62[i][j] / 2.0);
                }
                double sum = membership.Sum();
                table[blosumOrder[i] - 'A'] = membership.Select(m => m / sum).ToArray();
            }
            return table;
        }

        // CodonWindows' cut (WindowOf(residues) bases of the positions-1-and-2 series, complete windows only), with a residue's group
        // shares counted half at each of its two bases, so a window holds the residues its bases belong to.
        private static double[] GroupWindows(string protein, double[]?[] membership)
        {
            int groups = membership.First(m => m is not null)!.Length, width = 3 * groups;
            int residues = protein.Length;
            int window = ZCurveGeneProfile.WindowOf(residues);
            int count = window == 0 ? 0 : 2 * residues / window;
            var result = new double[count * width];
            var weight = new double[count];
            for (int r = 0; r < residues; r++)
            {
                int letter = char.ToUpperInvariant(protein[r]) - 'A';
                if (letter is < 0 or >= 26 || membership[letter] is not { } shares) continue;
                for (int p = 0; p < 2; p++)
                {
                    int i = 2 * r + p, w = i / window;
                    if (w >= count) continue;
                    double t = -1 + 2 * (i - w * window + 0.5) / window;
                    double[] legendre = [1, t, (3 * t * t - 1) / 2];
                    for (int k = 0; k < 3; k++)
                        for (int g = 0; g < groups; g++)
                            result[w * width + groups * k + g] += 0.5 * shares[g] * legendre[k];
                    weight[w] += 0.5;
                }
            }
            for (int w = 0; w < count; w++)
                for (int f = 0; f < width; f++)
                    result[w * width + f] *= Math.Sqrt(2 * (f / groups) + 1) / weight[w];
            return result;
        }
    }
}
