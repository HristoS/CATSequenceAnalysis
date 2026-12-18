using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    // Step 4 of the L41 tuning (card given 2026-12-18, the author's go the same day): what might be *added* to the 14 residue numbers.
    // JointDrop settled what can be removed (nothing), but it never asked what is missing, and two ideas were never tested in the form
    // they deserve:
    // - *Charge beside the groups.* AminoProperties found charge the strongest of the four physicochemical properties (dropping it cost
    //   9.0 points), but it was only ever tested inside a 14-number block that *replaced* the group shares, where that block lost 2.0
    //   points to L41. The groups do carry charge information (EDNQ acidic, KRH basic), so the two may be redundant; this arm asks
    //   whether net charge per window, with its trend and curvature, adds anything the shares don't already have. The "positive inside"
    //   rule makes a charge trend along a membrane protein meaningful, so P1 is the number to watch.
    // - *The moment's segment.* H is measured over the 11 residues centred on each residue (about 3 turns of an alpha helix). A longer
    //   segment catches longer amphipathic stretches; a shorter one is sharper but noisier. Neither 19 nor 7 was ever measured.
    // Arms (every one scored by a single distance over the same 51 numbers per window, the others' weights zeroed):
    // - C, the 27 alone (context: the gain over it is already published at about +7 points, so it is this run's sanity check);
    // - L41, the reference: the 27, 12 group shares (KRH implied) and H at 100 and 180 degrees over 11 residues;
    // - L41 + charge P0-P2 (44 numbers, 3 bytes a window more);
    // - L41 + H over 19 residues (43 numbers), keeping H over 11;
    // - L41 with H over 7 residues instead of 11 (41 numbers, the same count as today).
    // Weights are 1 / variance on each corpus's training half over all 51, as AminoProperties and JointDrop weight their arms, so the
    // content is what differs between arms and not the weighting. Step 2 showed the catalogue's whitening and a refit here agree.
    // The three kept corpora (data/genomes/confirm64, confirm64b, confirm64c) pooled with the genome bootstrap; nothing downloaded.
    // Rule fixed before the run: adopt an arm only at >= +1 point of homolog top-1 over L41 on the pool with the CI above 0, exact
    // top-1 losing <= 0.5 point, and no corpus negative. Anything that passes still needs a fourth, unseen corpus before it ships,
    // since all three of these have now been used for choices. Writes ProteinResidueContent.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        // 27 codon + 15 group (3 of them KRH, always masked) + 2 H@11 + 3 charge + 2 H@19 + 2 H@7.
        private const int contentWidth = codonFeatures + groupFeatures + 2 + 3 + 2 + 2;
        private const int chargeAt = codonFeatures + groupFeatures + 2, longMomentAt = chargeAt + 3, shortMomentAt = longMomentAt + 2;

        [Test]
        public void ResidueContent()
        {
            var hard = HardMembership(aminoGroups);
            var charge = ChargeMembership();
            // Every arm's numbers in one array per gene; an arm is a mask over them.
            double[] Content(double[] codon, string protein) =>
                Concatenated(Concatenated(Concatenated(Concatenated(Concatenated(
                    codon, codonFeatures, GroupWindows(protein, hard), groupFeatures),
                    codonFeatures + groupFeatures, PeriodWindows(protein), 2),
                    chargeAt, GroupWindows(protein, charge), 3),
                    longMomentAt, PeriodWindows(protein, 9), 2),
                    shortMomentAt, PeriodWindows(protein, 3), 2);

            int[] krh = [codonFeatures + 4, codonFeatures + 9, codonFeatures + 14];
            int[] momentAt11 = [chargeAt - 2, chargeAt - 1];
            // What each arm drops from the 51. The KRH shares are never kept: L41 stores four shares and implies the fifth.
            (string Name, int Numbers, int[] Dropped)[] arms =
            [
                ("C (the 27 alone)", codonFeatures, [.. Enumerable.Range(codonFeatures, contentWidth - codonFeatures)]),
                ("L41", 41, [.. krh, .. Enumerable.Range(chargeAt, contentWidth - chargeAt)]),
                ("L41 + charge P0-P2", 44, [.. krh, .. Enumerable.Range(longMomentAt, contentWidth - longMomentAt)]),
                ("L41 + H over 19 residues", 43, [.. krh, .. Enumerable.Range(chargeAt, 3), .. Enumerable.Range(shortMomentAt, 2)]),
                ("L41, H over 7 instead of 11", 41, [.. krh, .. momentAt11, .. Enumerable.Range(chargeAt, 5)]),
            ];
            string[] names = arms.Select(a => $"{a.Name} ({a.Numbers})").ToArray();
            const int reference = 1;
            string[] sets = ["confirm64", "confirm64b", "confirm64c"];

            var outcomesOf = new List<CodonOutcome>[sets.Length];
            var lines = new List<string>();
            // One corpus at a time: 51 doubles a window over three corpora at once would not fit (the weights run's 41 already crashed
            // the test host when all three were live).
            (List<CodonOutcome> Outcomes, List<string> Lines) RunSet(int set)
            {
                var directory = Path.Combine(GenomeCatalog.DirectoryPath, sets[set]);
                var (genomes, pool, codeOf, _, queries, corpus, training, stored) = LoadConfirmation(
                    (dna, protein) => Content(ZCurveCodonProfile.FeaturesFromGene(dna), protein), directory);
                var trainingGenes = Enumerable.Range(0, pool.Count).Where(g => training.Contains(pool[g].Genome)).ToList();
                var fitted = InverseVariance(trainingGenes.Select(g => stored[g]), contentWidth);
                var weights = arms.Select(a => Masked(fitted, a.Dropped)).ToArray();

                var outcomes = Run(pool, codeOf, queries, corpus, (query, _) =>
                {
                    var asked = Content(ZCurveCodonProfile.FeaturesFromProtein(query.Protein, null, codeOf[query.Genome]), query.Protein);
                    return weights.Select(w => (Func<int, double?>)(c => CodonScore(asked, stored[c], contentWidth, w))).ToArray();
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
            lines.Add($"Pooled (three sets),Arm,Homolog queries {reachable.Count},Homolog top-1,vs L41,Exact top-1 ({pooled.Count}),vs L41,Per set vs L41");
            var verdicts = new List<string>();
            for (int arm = 0; arm < arms.Length; arm++)
            {
                var homolog = PairedAgainst(reachable, o => o.Homolog, arm, reference);
                var exact = PairedAgainst(pooled, o => o.Exact, arm, reference);
                var perSet = outcomesOf.Select(o => PairedAgainst(o.Where(x => x.Reachable).ToList(), x => x.Homolog, arm, reference)).ToArray();
                lines.Add(string.Join(",", "pooled", names[arm], "", Format(reachable.Count(o => o.Homolog[arm]) / (double)reachable.Count),
                    arm == reference ? "" : Points(homolog), Format(pooled.Count(o => o.Exact[arm]) / (double)pooled.Count),
                    arm == reference ? "" : Points(exact), arm == reference ? "" : string.Join(" / ", perSet.Select(d => $"{100 * d.Delta:+0.0;-0.0}"))));
                if (arm == reference || arm == 0) continue;
                if (homolog.Delta >= weightGain && homolog.Low > 0 && exact.Delta >= -groupExactLoss && perSet.All(d => d.Delta >= 0))
                    verdicts.Add($"{names[arm]} ({Points(homolog)})");
            }
            for (int band = 0; band < 5; band++)
            {
                var inBand = reachable.Where(o => o.Band == band).ToList();
                lines.Add($"pooled {bandNames[band]} ({inBand.Count})," + string.Join(",", names.Select((a, arm) =>
                    $"{a} {Format(inBand.Count(o => o.Homolog[arm]) / (double)inBand.Count)}")));
            }
            lines.Add("Rule (>= +1 point of homolog top-1 over L41 pooled with the CI above 0; exact loss <= 0.5 point; no corpus negative)," +
                (verdicts.Count == 0 ? "no arm passes: L41's 14 stand" : "passes, needs a fourth unseen corpus: " + string.Join("; ", verdicts)));
            File.WriteAllLines("ProteinResidueContent.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(reachable.Count, Is.GreaterThan(300), "too few test queries with a homolog to judge");
        }

        // One "group" per residue: its charge, +1 R H K, -1 D E, 0 the rest (IMGT's classes, as AminoProperties uses them). Every one of
        // the 20 letters is present, so a neutral residue still counts in its window's divisor and the window's mean charge is the share
        // of positive minus the share of negative.
        private static double[]?[] ChargeMembership()
        {
            const string positive = "RHK", negative = "DE";
            var table = new double[]?[26];
            foreach (char a in blosumOrder) table[a - 'A'] = [positive.Contains(a) ? 1 : negative.Contains(a) ? -1 : 0];
            return table;
        }
    }
}
