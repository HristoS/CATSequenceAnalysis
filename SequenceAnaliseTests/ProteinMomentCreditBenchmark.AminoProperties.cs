namespace SequenceAnaliseTests
{
    // A gene profile from the protein's physicochemical properties (the author's idea, card 2026-12-16): the four forces that hold a fold,
    // as continuous per-residue values on the protein's own windows. Instead of the codon Z-curve's x, y, z, each residue maps to
    // - hydropathy: Kyte & Doolittle (1982), the hydrophobic force;
    // - hydrogen bonds: the side chain's donor and acceptor roles, 0-2, from IMGT's "hydrogen donor or acceptor atoms" classes (Pommie et al.
    //   2004, J Mol Recognit 17:17; imgt.org IMGTclasses, read 2026-12-16): donor R K W, acceptor D E, both N Q H S T Y, none the rest;
    // - charge: +1 R H K, -1 D E, 0 the rest (IMGT's charge classes), the ionic bonds;
    // - Cys: 1 for C, 0 the rest, the disulfide bridges.
    // Per window P0-P2 of each (12 numbers, "P12"), with GroupWindows' cut, so the windows are the 27's; "P14" adds H, L41's hydrophobic
    // moments at 100 and 180 degrees. Arms: C (the stored 27); L41; C+P14 (41 numbers, the size of L41, properties in place of the shares);
    // P12; P14; P14 without each property; each property alone (3 numbers). Weights 1 / variance on the training half; a number left out
    // gets weight 0. Run on the three kept corpora (confirm64, confirm64b, confirm64c), pooled with the genome bootstrap.
    // Rules fixed before the run, on the pool: P14 replaces the 27 only if it reaches C's homolog top-1 (delta >= 0, CI low >= -1 point)
    // losing <= 0.5 point of exact top-1; C+P14 replaces L41's shares only at >= +2 points over L41 with the CI above 0. Otherwise L41
    // stands and the arms are reported as information (which property carries what). Writes ProteinAminoProperties.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int propertyCount = 4, propertyFeatures = 3 * propertyCount, profileFeatures = propertyFeatures + 2;
        private const double propertyMatch = -0.01;
        private static readonly string[] propertyNames = ["hydropathy", "H-bond", "charge", "Cys"];

        [Test]
        public void AminoPropertyProfile()
        {
            int[] krh = [4, 9, 14];
            int[] helixStrand = [propertyFeatures, propertyFeatures + 1];
            int[] Of(int property) => [property, propertyCount + property, 2 * propertyCount + property];
            int[] AllBut(int property) => Enumerable.Range(0, profileFeatures).Except(Of(property)).ToArray();
            var properties = PropertyTable();

            // Arms over the property windows alone: the numbers each leaves out.
            (string Name, int[] Dropped)[] alone =
            [
                ("P12", helixStrand),
                ("P14", []),
                .. Enumerable.Range(0, propertyCount).Select(p => ($"P14 - {propertyNames[p]}", Of(p))),
                .. Enumerable.Range(0, propertyCount).Select(p => ($"{propertyNames[p]} alone", AllBut(p))),
            ];
            string[] arms = ["C", "L41", "C+P14", .. alone.Select(a => a.Name)];
            string[] sets = ["confirm64", "confirm64b", "confirm64c"];

            var outcomesOf = new List<CodonOutcome>[sets.Length];
            var lines = new List<string>();
            for (int set = 0; set < sets.Length; set++)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                var (genomes, pool, codeOf, codonWeights, queries, corpus, training, _) = LoadConfirmation(corpusDirectory: directory);
                var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
                var hard = HardMembership(aminoGroups);
                var extraOf = new double[pool.Count][];
                var profileOf = new double[pool.Count][];
                Parallel.For(0, pool.Count, g =>
                {
                    var period = PeriodWindows(pool[g].Protein);
                    extraOf[g] = Concatenated(GroupWindows(pool[g].Protein, hard), groupFeatures, period, 2);
                    profileOf[g] = Concatenated(GroupWindows(pool[g].Protein, properties), propertyFeatures, period, 2);
                });
                var l41Weights = Masked(InverseVariance(trainingGenes.Select(g => extraOf[g]), groupFeatures + 2), krh);
                var profileWeights = InverseVariance(trainingGenes.Select(g => profileOf[g]), profileFeatures);
                var aloneWeights = alone.Select(a => Masked(profileWeights, a.Dropped)).ToArray();
                TestContext.Out.WriteLine($"{sets[set]} property weights (1 / variance): " + string.Join(" ", profileWeights.Select(w => w.ToString("G3"))));

                var outcomes = Run(pool, codeOf, queries, corpus, (query, codonQuery) =>
                {
                    var period = PeriodWindows(query.Protein);
                    var extraQuery = Concatenated(GroupWindows(query.Protein, hard), groupFeatures, period, 2);
                    var profileQuery = Concatenated(GroupWindows(query.Protein, properties), propertyFeatures, period, 2);
                    return
                    [
                        c => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights),
                        c => PairScore(codonQuery, pool[c].Codon, codonWeights, extraQuery, extraOf[c], l41Weights),
                        c => PairScore(codonQuery, pool[c].Codon, codonWeights, profileQuery, profileOf[c], profileWeights),
                        .. aloneWeights.Select(w => (Func<int, double?>)(c => CodonScore(profileQuery, profileOf[c], profileFeatures, w))),
                    ];
                });
                // Genome numbers offset per set, so the pooled bootstrap resamples each set's genomes apart.
                outcomesOf[set] = outcomes.Select(o => o with { Genome = 1000 * set + o.Genome }).ToList();
                var report = Report(genomes, outcomes.ToList(), arms, 1);
                lines.AddRange(report.Select((line, i) => i == 0 ? $"{sets[set]}: {line}" : i == 1 && set > 0 ? null : $"{sets[set]},{line}").OfType<string>());
                TestContext.Out.WriteLine($"{sets[set]} scored: {pool.Count:N0} genes, {outcomes.Count(o => o.Reachable)} reachable queries");
            }

            var pooled = outcomesOf.SelectMany(o => o).ToList();
            var reachable = pooled.Where(o => o.Reachable).ToList();
            (double Delta, double Low, double High) Homolog(int arm, int against) => PairedAgainst(reachable, o => o.Homolog, arm, against);
            (double Delta, double Low, double High) Exact(int arm, int against) => PairedAgainst(pooled, o => o.Exact, arm, against);
            lines.Add($"Pooled (three sets),Arm,Homolog queries {reachable.Count},Homolog top-1,vs C,vs L41,Exact top-1 ({pooled.Count}),vs C");
            for (int arm = 0; arm < arms.Length; arm++)
                lines.Add(string.Join(",", "pooled", arms[arm], "", Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == 0 ? "" : Points(Homolog(arm, 0)), arm <= 1 ? "" : Points(Homolog(arm, 1)),
                    Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count), arm == 0 ? "" : Points(Exact(arm, 0))));
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"pooled {bandNames[band]} ({inBand.Count})," + string.Join(",", arms.Select((a, arm) =>
                    $"{a} {Format(inBand.Count(o => o.Homolog[arm]) / (double)inBand.Count)}")));
            }

            int p14 = 4, withProperties = 2;
            var replace = Homolog(p14, 0);
            var replaceExact = Exact(p14, 0);
            lines.Add("Rule 1 (P14 replaces the 27: delta >= 0 and CI low >= -1 point against C; exact loss <= 0.5 point)," +
                $"P14 vs C {Points(replace)}; exact {Points(replaceExact)}: " +
                (replace.Delta >= 0 && replace.Low >= propertyMatch && replaceExact.Delta >= -groupExactLoss ? "candidate" : "no"));
            var beside = Homolog(withProperties, 1);
            lines.Add("Rule 2 (C+P14 replaces L41's shares: >= +2 points over L41 with CI above 0)," +
                $"C+P14 vs L41 {Points(beside)}; exact vs C {Points(Exact(withProperties, 0))}: " +
                (beside.Delta >= groupGain && beside.Low > 0 ? "candidate" : "no: L41 stands"));
            for (int p = 0; p < propertyCount; p++)
                lines.Add($"Property {propertyNames[p]},drop from P14 {Points(Homolog(5 + p, p14))}; alone vs P14 {Points(Homolog(5 + propertyCount + p, p14))}");
            File.WriteAllLines("ProteinAminoProperties.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(300), "too few test queries with a homolog to judge");
        }

        // Per residue letter the four property values, in propertyNames' order; other letters null (skipped by GroupWindows).
        private static double[]?[] PropertyTable()
        {
            const string donors = "RKW", acceptors = "DE", both = "NQHSTY", positive = "RHK", negative = "DE";
            var table = new double[]?[26];
            for (int i = 0; i < blosumOrder.Length; i++)
            {
                char a = blosumOrder[i];
                double hydrogenBonds = both.Contains(a) ? 2 : donors.Contains(a) || acceptors.Contains(a) ? 1 : 0;
                double charge = positive.Contains(a) ? 1 : negative.Contains(a) ? -1 : 0;
                table[a - 'A'] = [kyteDoolittle[i], hydrogenBonds, charge, a == 'C' ? 1 : 0];
            }
            return table;
        }
    }
}
