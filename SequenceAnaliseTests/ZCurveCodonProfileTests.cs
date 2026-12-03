using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    public class ZCurveCodonProfileTests
    {
        private const string codonBases = "TCAG";
        private const int features = ZCurveCodonProfile.FeatureCount;

        // A start codon, `codons` random sense codons, and a stop: a gene in coding orientation.
        private static string RandomGene(int codons, int seed)
        {
            var rng = new Random(seed);
            var sense = Enumerable.Range(0, 64).Where(c => ZCurveGeneProfile.standardCode[c] != '*').ToArray();
            var gene = new System.Text.StringBuilder("ATG");
            for (int i = 0; i < codons; i++)
                gene.Append(Codon(sense[rng.Next(sense.Length)]));
            return gene.Append("TAA").ToString();
        }

        private static string Codon(int index) =>
            new string(new[] { codonBases[index / 16], codonBases[index / 4 % 4], codonBases[index % 4] });

        private static string Translate(string gene) => ZCurveGeneProfile.Translate(gene);

        private static (double X, double Y, double Z) Axes(char @base) => @base switch
        {
            'A' => (1, 1, -1),
            'C' => (-1, 1, 1),
            'G' => (1, -1, 1),
            _ => (-1, -1, -1),
        };

        private static double Axis((double X, double Y, double Z) axes, int axis) => axis == 0 ? axes.X : axis == 1 ? axes.Y : axes.Z;

        // The window's numbers counted directly: position p's bases are 2r + p of the positions-1-and-2 series; a codon's pair belongs to
        // the window of its position-1 base.
        private static double[] Direct(string gene, int w)
        {
            int residues = gene.Length / 3 - 1;
            int window = ZCurveGeneProfile.WindowOf(residues);
            var result = new double[features];
            var counts = new int[2];
            for (int r = 0; r < residues; r++)
                for (int p = 0; p < 2; p++)
                {
                    int i = 2 * r + p;
                    if (i / window != w) continue;
                    var axes = Axes(gene[3 * r + p]);
                    double t = -1 + 2 * (i - w * window + 0.5) / window;
                    double[] legendre = [1, Math.Sqrt(3) * t, Math.Sqrt(5) * (3 * t * t - 1) / 2];
                    for (int k = 0; k < 3; k++)
                        for (int axis = 0; axis < 3; axis++) result[9 * p + 3 * k + axis] += Axis(axes, axis) * legendre[k];
                    counts[p]++;
                    if (p == 0)
                        for (int a = 0; a < 3; a++)
                            for (int b = 0; b < 3; b++) result[18 + 3 * a + b] += Axis(axes, a) * Axis(Axes(gene[3 * r + 1]), b);
                }
            for (int f = 0; f < features; f++) result[f] /= counts[f < 18 ? f / 9 : 0];
            return result;
        }

        [Test]
        public void NumbersEqualADirectCountOfEachWindow()
        {
            foreach (var gene in new[] { RandomGene(700, 1), RandomGene(53, 2), RandomGene(212, 3) })
            {
                var computed = ZCurveCodonProfile.FeaturesFromGene(gene);
                for (int w = 0; w < computed.Length / features; w++)
                    Assert.That(computed.AsSpan(w * features, features).ToArray(), Is.EqualTo(Direct(gene, w)).Within(1e-12), $"window {w}");
            }
        }

        // Positions 1 and 2, weighted by how many of the window's bases each holds (a 53 aa gene's 21-base windows hold 11 and 10),
        // give the mixed mean ZCurveGeneProfile stores.
        [Test]
        public void WeightedPositionMeansGiveTheMixedMean()
        {
            foreach (var gene in new[] { RandomGene(53, 4), RandomGene(700, 5) })
            {
                var codon = ZCurveCodonProfile.FeaturesFromGene(gene);
                var mixed = ZCurveGeneProfile.QueryFromGene(gene);
                int window = ZCurveGeneProfile.WindowOf(gene.Length / 3 - 1);
                for (int w = 0; w < mixed.Length / ZCurveGeneProfile.FeatureCount; w++)
                {
                    int n1 = ((w + 1) * window + 1) / 2 - (w * window + 1) / 2, n2 = window - n1;
                    for (int axis = 0; axis < 3; axis++)
                        Assert.That((n1 * codon[w * features + axis] + n2 * codon[w * features + 9 + axis]) / window,
                            Is.EqualTo(mixed[w * ZCurveGeneProfile.FeatureCount + axis]).Within(1e-12));
                }
            }
        }

        // Both positions' moments are taken on the mixed window's coordinate, so trend and curvature rebuild as exactly as the mean.
        [Test]
        public void MixedMomentsGiveTheClassicWindows()
        {
            foreach (var gene in new[] { RandomGene(53, 4), RandomGene(700, 5), RandomGene(1_234, 7) })
            {
                var protein = Translate(gene).TrimEnd('*');
                Assert.That(ZCurveCodonProfile.MixedMoments(ZCurveCodonProfile.FeaturesFromGene(gene), protein.Length),
                    Is.EqualTo(ZCurveGeneProfile.QueryFromGene(gene)).Within(1e-12), "from the gene");
                Assert.That(ZCurveCodonProfile.MixedMoments(ZCurveCodonProfile.FeaturesFromProtein(protein), protein.Length),
                    Is.EqualTo(ZCurveGeneProfile.QueryFromProtein(protein)).Within(1e-12), "from the protein");
            }
            Assert.That(() => ZCurveCodonProfile.MixedMoments(new double[2 * features], 53), Throws.ArgumentException, "53 aa has 5 windows");
        }

        // From stored rows the rebuild carries the int8 rounding (half a step in whitened units per number) and the classic float16, except
        // where a position's number was clipped at +-127 steps (short windows' curvature can pass 4 sd), which is left out of the bound.
        [Test]
        public void StoredRowsRebuildTheClassicProfile()
        {
            var genes = new[] { RandomGene(80, 11), RandomGene(400, 12), RandomGene(900, 13) };
            var flank = Generator.GetRandomDNA(200, seed: 14);
            var record = new System.Text.StringBuilder(flank);
            var cds = new List<(int Start, int End, bool Reverse, int Family)>();
            foreach (var gene in genes)
            {
                cds.Add((record.Length, record.Length + gene.Length, false, cds.Count));
                record.Append(gene).Append(flank);
            }
            var classic = ZCurveGeneProfile.FromRecord(record.ToString(), cds);
            var codon = ZCurveCodonProfile.FromBinary(ZCurveCodonProfile.FromRecord(record.ToString(), cds).ToBinary());
            var rebuilt = codon.ToGeneProfile();

            Assert.That(rebuilt.Genes, Is.EqualTo(classic.Genes));
            const int mixedCount = ZCurveGeneProfile.FeatureCount;
            var bound = Enumerable.Range(0, mixedCount)
                .Select(f => ZCurveCodonProfile.Step / 2 * Math.Max(1 / ZCurveCodonProfile.Scale[f], 1 / ZCurveCodonProfile.Scale[9 + f]) + 2e-3).ToArray();
            bool Clipped(double value, int f) =>
                Math.Abs(Math.Round((ZCurveCodonProfile.Scale[f] * value - ZCurveCodonProfile.Mean[f]) / ZCurveCodonProfile.Step)) >= 127;
            int compared = 0;
            for (int g = 0; g < classic.Genes.Count; g++)
            {
                double[] want = classic.WindowsOf(g), got = rebuilt.WindowsOf(g), stored = codon.WindowsOf(g);
                Assert.That(got, Is.EqualTo(ZCurveCodonProfile.MixedMoments(stored, codon.Genes[g].Residues)).Within(2e-3), $"gene {g}: float16 of the mix");
                for (int i = 0; i < want.Length; i++)
                {
                    int w = i / mixedCount, f = i % mixedCount;
                    if (Clipped(stored[w * features + f], f) || Clipped(stored[w * features + 9 + f], 9 + f)) continue;
                    Assert.That(got[i], Is.EqualTo(want[i]).Within(bound[f]), $"gene {g}, number {i}");
                    compared++;
                }
            }
            Assert.That(compared, Is.GreaterThan(0.9 * classic.WindowCount * mixedCount), "clipping is the exception");
        }

        [Test]
        public void ProteinQueryWithOneCodonPerAminoAcidEqualsItsBackTranslation()
        {
            var protein = Translate(RandomGene(900, 6));
            var usage = new long[64];
            var chosen = Enumerable.Range(0, 64).Where(c => ZCurveGeneProfile.standardCode[c] != '*')
                .GroupBy(c => ZCurveGeneProfile.standardCode[c]).ToDictionary(g => g.Key, g => g.Last());
            foreach (var codon in chosen.Values) usage[codon] = 1;
            var backTranslated = string.Concat(protein.Select(a => Codon(chosen[a])));

            Assert.That(ZCurveCodonProfile.FeaturesFromProtein(protein, usage), Is.EqualTo(ZCurveCodonProfile.FeaturesFromGene(backTranslated)).Within(1e-12));
        }

        [Test]
        public void QueryFromStoredFeaturesEqualsTheProteinsQuery()
        {
            var protein = Translate(RandomGene(700, 16));
            Assert.That(ZCurveCodonProfile.QueryFromFeatures(ZCurveCodonProfile.FeaturesFromProtein(protein)),
                Is.EqualTo(ZCurveCodonProfile.QueryFromProtein(protein)));
            Assert.That(() => ZCurveCodonProfile.QueryFromFeatures(new double[features + 1]), Throws.ArgumentException);
        }

        // A pair term from the protein is the mean product over the synonyms, not the product of the mean axes. Ser (TCN, AGT, AGC) moves
        // both positions together: y1 y2 is -1 for every codon (T, C and A, G), while the mean y1 (-1/3) times the mean y2 (+1/3) is -1/9.
        [Test]
        public void PairTermsFromAProteinAreMeanProductsOverSynonyms()
        {
            var fromProtein = ZCurveCodonProfile.FeaturesFromProtein(new string('S', 100));
            var serine = Enumerable.Range(0, 64).Where(c => ZCurveGeneProfile.standardCode[c] == 'S').Select(Codon).ToArray();
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                {
                    double expected = serine.Average(c => Axis(Axes(c[0]), a) * Axis(Axes(c[1]), b));
                    Assert.That(fromProtein[18 + 3 * a + b], Is.EqualTo(expected).Within(1e-12), $"pair {a}{b}");
                }
            Assert.That(fromProtein[18 + 4], Is.EqualTo(-1).Within(1e-12), "y1 y2 of Ser");
            double y1 = serine.Average(c => Axes(c[0]).Y), y2 = serine.Average(c => Axes(c[1]).Y);
            Assert.That(y1 * y2, Is.EqualTo(-1.0 / 9).Within(1e-12), "the product of the means would say -1/9");
        }

        [Test]
        public void StoredValuesAreWithinHalfAStepOfTheNumbers()
        {
            var gene = RandomGene(1200, 7);
            var profile = ZCurveCodonProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) });
            var exact = ZCurveCodonProfile.FeaturesFromGene(gene);
            var stored = profile.WindowsOf(0);
            for (int i = 0; i < exact.Length; i++)
            {
                double whitened = ZCurveCodonProfile.Scale[i % features] * exact[i] - ZCurveCodonProfile.Mean[i % features];
                if (Math.Abs(whitened) < 126 * ZCurveCodonProfile.Step)
                    Assert.That(stored[i], Is.EqualTo(exact[i]).Within(ZCurveCodonProfile.Step / 2 / ZCurveCodonProfile.Scale[i % features] + 1e-12), $"value {i}");
            }
        }

        [Test]
        public void ProteinQueryFindsItsOwnGeneAmongRandomGenes()
        {
            var genes = Enumerable.Range(0, 200).Select(i => RandomGene(500, 100 + i)).ToArray();
            int offset = 0;
            var coordinates = genes.Select(g => { var c = (offset, offset + g.Length, false, ZCurveGeneProfile.NoFamily); offset += g.Length; return c; }).ToArray();
            var profile = ZCurveCodonProfile.FromRecord(string.Concat(genes), coordinates);

            for (int q = 0; q < 20; q++)
            {
                var query = ZCurveCodonProfile.QueryFromProtein(Translate(genes[q]));
                Assert.That(Enumerable.Range(0, genes.Length).MaxBy(g => profile.Score(query, g)), Is.EqualTo(q), $"query {q}");
            }
        }

        // The score in whitened units, from the stored bytes with plain integer arithmetic: what both the AVX2 and the scalar path
        // must return to the last bit.
        [Test]
        public void ScoresEqualAPlainIntegerComputationBitForBit()
        {
            var genes = new[] { RandomGene(1500, 8), RandomGene(60, 9), RandomGene(700, 10), RandomGene(130, 11) };
            var profile = ZCurveCodonProfile.FromCodingSequences(genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, i, g)));
            var bytes = profile.ToBinary();
            var payload = bytes.AsSpan(bytes.Length - profile.WindowCount * features).ToArray();
            foreach (var query in new[] { ZCurveCodonProfile.QueryFromProtein(Translate(genes[0])), ZCurveCodonProfile.QueryFromGene(genes[1]) })
                for (int g = 0; g < genes.Length; g++)
                {
                    var gene = profile.Genes[g];
                    int count = Math.Min(query.Length / ZCurveCodonProfile.QueryStride, gene.WindowCount);
                    if (count == 0) continue;
                    double sum = 0;
                    for (int w = 0; w < count; w++)
                    {
                        int squared = 0;
                        for (int f = 0; f < features; f++)
                        {
                            int d = query[w * ZCurveCodonProfile.QueryStride + f] - (sbyte)payload[(gene.FirstWindow + w) * features + f];
                            squared += d * d;
                        }
                        sum += Math.Sqrt(squared);
                    }
                    double expected = 1 - ZCurveCodonProfile.Step * sum / count;
                    Assert.That(BitConverter.DoubleToInt64Bits(profile.Score(query, g)), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)), $"gene {g}");
                }
        }

        [Test]
        public void ScoreRowEqualsDecodingThenScoringBitForBit()
        {
            var genes = new[] { RandomGene(700, 20), RandomGene(120, 21), RandomGene(1200, 22), RandomGene(60, 23), RandomGene(130, 24) };
            var unspliced = ZCurveCodonProfile.FromCodingSequences(genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, i % 2 == 1, i, g)));
            var spliced = ZCurveCodonProfile.FromCodingSequences(genes.Select((g, i) => (i % 3, 7_000 * i, 7_000 * i + g.Length + 100 * i, i % 2 == 0, i, g)));
            var queries = new[]
            {
                ZCurveCodonProfile.QueryFromGene(genes[2]), ZCurveCodonProfile.QueryFromProtein(Translate(genes[0])),
                ZCurveCodonProfile.QueryFromProtein(Translate(genes[1])), ZCurveCodonProfile.QueryFromGene(genes[3]),
            };
            foreach (var profile in new[] { unspliced, spliced })
            {
                var bytes = profile.ToBinary();
                var decoded = ZCurveCodonProfile.FromBinary(bytes);
                Assert.That(decoded.Genes, Is.EqualTo(profile.Genes));
                foreach (var query in queries)
                {
                    var expected = Enumerable.Range(0, decoded.Genes.Count).Where(g => decoded.Genes[g].Residues >= 100)
                        .Select(g => (decoded.Genes[g], decoded.Score(query, g))).ToList();
                    var actual = new List<(ZCurveGeneProfile.Gene, double)>();
                    ZCurveCodonProfile.ScoreRow(bytes, query, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(bytes)],
                        g => g.Residues >= 100, (g, score) => actual.Add((g, score)));

                    Assert.That(actual.Select(a => a.Item1), Is.EqualTo(expected.Select(e => e.Item1)));
                    Assert.That(actual.Select(a => BitConverter.DoubleToInt64Bits(a.Item2)), Is.EqualTo(expected.Select(e => BitConverter.DoubleToInt64Bits(e.Item2))));
                }
            }
            Assert.That(BitConverter.ToUInt16(unspliced.ToBinary(), 4), Is.EqualTo(4));
            Assert.That(BitConverter.ToUInt16(spliced.ToBinary(), 4), Is.EqualTo(5));
        }

        [Test]
        public void SelectAndCombineSplitAndRejoinARecordsGenes()
        {
            var genes = new[] { RandomGene(700, 13), RandomGene(100, 14), RandomGene(300, 15) };
            var record = string.Concat(genes);
            int a = genes[0].Length, b = a + genes[1].Length;
            var profile = ZCurveCodonProfile.FromRecord(record, new[] { (0, a, false, 1), (a, b, false, 2), (b, record.Length, false, 3) });

            var parts = new[] { profile.Select(new[] { 1 }), profile.Select(new[] { 2, 0 }) };
            var joined = ZCurveCodonProfile.Combine(parts.Select(p => ZCurveCodonProfile.FromBinary(p.ToBinary())));

            Assert.That(parts.Select(p => p.Genes.Select(g => g.Family)), Is.EqualTo(new[] { new[] { 2 }, new[] { 1, 3 } }));
            Assert.That(joined.Genes, Is.EqualTo(profile.Genes));
            Assert.That(joined.WindowsOf(2), Is.EqualTo(profile.WindowsOf(2)));
        }

        [Test]
        public void GenesMatchTheClassicLayersGenes()
        {
            var genes = new[] { RandomGene(700, 30), RandomGene(40, 31), RandomGene(150, 32) };
            var record = string.Concat(genes);
            int a = genes[0].Length, b = a + genes[1].Length;
            var coordinates = new[] { (0, a, false, 1), (a, b, false, 2), (b, record.Length, true, 3) };

            Assert.That(ZCurveCodonProfile.FromRecord(record, coordinates).Genes, Is.EqualTo(ZCurveGeneProfile.FromRecord(record, coordinates).Genes),
                "same genes, same 50 aa floor, same windows per gene");
        }

        [Test]
        public void EachFormatRejectsTheOther()
        {
            var gene = RandomGene(700, 40);
            var codon = ZCurveCodonProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) }).ToBinary();
            var classic = ZCurveGeneProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) }).ToBinary();

            Assert.Throws<FormatException>(() => ZCurveCodonProfile.FromBinary(classic));
            Assert.Throws<FormatException>(() => ZCurveGeneProfile.FromBinary(codon));
            Assert.Throws<FormatException>(() => ZCurveCodonProfile.FromBinary(codon.AsSpan(0, codon.Length - 1)));
            Assert.That(ZCurveGeneProfile.GeneCountOf(codon), Is.EqualTo(1));
        }
    }
}
