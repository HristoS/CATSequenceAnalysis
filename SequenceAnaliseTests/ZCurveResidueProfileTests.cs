using System.Numerics;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    public class ZCurveResidueProfileTests
    {
        private const string codonBases = "TCAG";
        private const int features = ZCurveResidueProfile.FeatureCount;
        private const int codonFeatures = ZCurveResidueProfile.CodonCount;
        private const int residueFeatures = ZCurveResidueProfile.ResidueCount;
        private static readonly string[] groups = ["LVIMC", "AGSTP", "FYW", "EDNQ", "KRH"];
        private const string hydropathyOrder = "ARNDCQEGHILKMFPSTWYV";
        private static readonly double[] kyteDoolittle = [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2];

        // A start codon, `codons` random sense codons, and a stop: a gene in coding orientation.
        private static string RandomGene(int codons, int seed)
        {
            var rng = new Random(seed);
            var sense = Enumerable.Range(0, 64).Where(c => ZCurveGeneProfile.standardCode[c] != '*').ToArray();
            var gene = new System.Text.StringBuilder("ATG");
            for (int i = 0; i < codons; i++) gene.Append(Codon(sense[rng.Next(sense.Length)]));
            return gene.Append("TAA").ToString();
        }

        private static string Codon(int index) => new(new[] { codonBases[index / 16], codonBases[index / 4 % 4], codonBases[index % 4] });

        private static string Translate(string gene) => ZCurveGeneProfile.Translate(gene);

        // Window w's 14 numbers counted directly: a residue's group counts half at each of its bases 2r and 2r + 1 with that base's t;
        // the hydrophobic moment of the 11 residues around r (complex sum, segment mean taken off) belongs to the window of base 2r.
        private static double[] Direct(string protein, int w)
        {
            int window = ZCurveGeneProfile.WindowOf(protein.Length);
            var result = new double[residueFeatures];
            double counted = 0;
            int centred = 0;
            for (int r = 0; r < protein.Length; r++)
            {
                int group = Array.FindIndex(groups, g => g.Contains(protein[r]));
                for (int p = 0; p < 2 && group >= 0; p++)
                {
                    int i = 2 * r + p;
                    if (i / window != w) continue;
                    counted += 0.5;
                    if (group == 4) continue;
                    double t = -1 + 2 * (i - w * window + 0.5) / window;
                    double[] legendre = [1, Math.Sqrt(3) * t, Math.Sqrt(5) * (3 * t * t - 1) / 2];
                    for (int k = 0; k < 3; k++) result[4 * k + group] += 0.5 * legendre[k];
                }
                if (2 * r / window != w) continue;
                int from = Math.Max(0, r - 5), to = Math.Min(protein.Length, r + 6);
                double[] h = Enumerable.Range(from, to - from).Select(j => hydropathyOrder.IndexOf(protein[j]) is int a && a >= 0 ? kyteDoolittle[a] : 0).ToArray();
                double m = h.Average();
                for (int a = 0; a < 2; a++)
                {
                    double angle = a == 0 ? 100 * Math.PI / 180 : Math.PI;
                    var sum = Complex.Zero;
                    for (int j = from; j < to; j++) sum += (h[j - from] - m) * Complex.FromPolarCoordinates(1, angle * j);
                    result[12 + a] += sum.Magnitude / (to - from);
                }
                centred++;
            }
            for (int f = 0; f < 12; f++) result[f] /= counted;
            for (int a = 0; a < 2; a++) result[12 + a] /= centred;
            return result;
        }

        [Test]
        public void ResidueNumbersEqualADirectCountOfEachWindow()
        {
            foreach (var gene in new[] { RandomGene(700, 1), RandomGene(53, 2), RandomGene(212, 3), RandomGene(1_234, 4) })
            {
                var protein = Translate(gene);
                var computed = ZCurveResidueProfile.ResidueFeatures(protein);
                Assert.That(computed.Length / residueFeatures, Is.EqualTo(ZCurveCodonProfile.FeaturesFromGene(gene).Length / codonFeatures), "same windows");
                for (int w = 0; w < computed.Length / residueFeatures; w++)
                    Assert.That(computed.AsSpan(w * residueFeatures, residueFeatures).ToArray(), Is.EqualTo(Direct(protein, w)).Within(1e-12), $"window {w}");
            }
        }

        // The 27 come first and unchanged as numbers. Stored at 4 bits, they give the codon profile back within the two roundings.
        [Test]
        public void TheFirst27AreTheCodonProfilesNumbers()
        {
            var genes = new[] { RandomGene(700, 5), RandomGene(80, 6), RandomGene(1500, 7) };
            var record = string.Concat(genes);
            int a = genes[0].Length, b = a + genes[1].Length;
            var coordinates = new[] { (0, a, false, 1), (a, b, true, 2), (b, record.Length, false, 3) };

            var gene = genes[0];
            var joined = ZCurveResidueProfile.FeaturesFromGene(gene);
            var codon = ZCurveCodonProfile.FeaturesFromGene(gene);
            for (int w = 0; w < codon.Length / codonFeatures; w++)
                Assert.That(joined.AsSpan(w * features, codonFeatures).ToArray(), Is.EqualTo(codon.AsSpan(w * codonFeatures, codonFeatures).ToArray()), $"window {w}");

            var residue = ZCurveResidueProfile.FromRecord(record, coordinates);
            var direct = ZCurveCodonProfile.FromRecord(record, coordinates);
            var rebuilt = ZCurveCodonProfile.FromBinary(residue.ToCodonProfile().ToBinary());
            Assert.That(residue.Genes, Is.EqualTo(direct.Genes));
            Assert.That(rebuilt.Genes, Is.EqualTo(direct.Genes));
            Assert.That(ZCurveResidueProfile.Scale.Take(codonFeatures), Is.EqualTo(ZCurveCodonProfile.Scale));
            Assert.That(ZCurveResidueProfile.Mean.Take(codonFeatures), Is.EqualTo(ZCurveCodonProfile.Mean));
            for (int g = 0; g < direct.Genes.Count; g++)
            {
                double[] want = direct.WindowsOf(g), got = rebuilt.WindowsOf(g);
                for (int i = 0; i < want.Length; i++)
                {
                    int f = i % codonFeatures;
                    double whitened = ZCurveCodonProfile.Scale[f] * want[i] - ZCurveCodonProfile.Mean[f];
                    if (Math.Abs(whitened) >= (ZCurveResidueProfile.Levels - 0.5) * ZCurveResidueProfile.Step) continue;
                    double bound = (ZCurveResidueProfile.Step + 2 * ZCurveCodonProfile.Step) / 2 / ZCurveCodonProfile.Scale[f] + 1e-12;
                    Assert.That(got[i], Is.EqualTo(want[i]).Within(bound), $"gene {g}, value {i}");
                }
            }
        }

        // The residue numbers need no expectation over codons: a gene and its protein give the same 14.
        [Test]
        public void AGeneAndItsProteinGiveTheSameResidueNumbers()
        {
            foreach (var gene in new[] { RandomGene(600, 8), RandomGene(77, 9) })
            {
                var fromGene = ZCurveResidueProfile.FeaturesFromGene(gene);
                var fromProtein = ZCurveResidueProfile.FeaturesFromProtein(Translate(gene));
                for (int w = 0; w < fromGene.Length / features; w++)
                    Assert.That(fromProtein.AsSpan(w * features + codonFeatures, residueFeatures).ToArray(),
                        Is.EqualTo(fromGene.AsSpan(w * features + codonFeatures, residueFeatures).ToArray()), $"window {w}");
            }
        }

        [Test]
        public void SharesAndMomentsReadAsTheirResidues()
        {
            var leucine = ZCurveResidueProfile.ResidueFeatures(new string('L', 100));
            Assert.That(leucine.Take(4), Is.EqualTo(new double[] { 1, 0, 0, 0 }).Within(1e-12), "all LVIMC");
            Assert.That(leucine[12], Is.EqualTo(0).Within(1e-12), "one residue type has no moment");

            var lysine = ZCurveResidueProfile.ResidueFeatures(new string('K', 100));
            Assert.That(lysine.Take(4), Is.EqualTo(new double[] { 0, 0, 0, 0 }).Within(1e-12), "KRH is the share not stored");

            // Hydrophobic at i, i+3, i+4, i+7 ... (an amphipathic helix) against strict alternation (a strand facing one side).
            var helix = new string(Enumerable.Range(0, 180).Select(i => i % 18 is 0 or 3 or 4 or 7 or 11 or 14 or 15 ? 'L' : 'K').ToArray());
            var strand = new string(Enumerable.Range(0, 180).Select(i => i % 2 == 0 ? 'V' : 'K').ToArray());
            double[] h = ZCurveResidueProfile.ResidueFeatures(helix), s = ZCurveResidueProfile.ResidueFeatures(strand);
            Assert.That(h[12], Is.GreaterThan(h[13]), "the helix pattern peaks at 100 degrees");
            Assert.That(s[13], Is.GreaterThan(s[12]), "the alternation peaks at 180 degrees");
        }

        [Test]
        public void StoredValuesAreWithinHalfAStepOfTheNumbers()
        {
            var gene = RandomGene(1200, 10);
            var profile = ZCurveResidueProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) });
            var exact = ZCurveResidueProfile.FeaturesFromGene(gene);
            var stored = profile.WindowsOf(0);
            for (int i = 0; i < exact.Length; i++)
            {
                int f = i % features;
                double whitened = ZCurveResidueProfile.Scale[f] * exact[i] - ZCurveResidueProfile.Mean[f];
                if (Math.Abs(whitened) < (ZCurveResidueProfile.Levels + 0.5) * ZCurveResidueProfile.Step)
                    Assert.That(stored[i], Is.EqualTo(exact[i]).Within(ZCurveResidueProfile.Step / 2 / ZCurveResidueProfile.Scale[f] + 1e-12), $"value {i}");
                else
                    Assert.That(Math.Abs(ZCurveResidueProfile.Scale[f] * stored[i] - ZCurveResidueProfile.Mean[f]),
                        Is.EqualTo(ZCurveResidueProfile.Levels * ZCurveResidueProfile.Step).Within(1e-9), $"value {i} clipped at the top level");
            }
        }

        [Test]
        public void ProteinQueryFindsItsOwnGeneAmongRandomGenes()
        {
            var genes = Enumerable.Range(0, 200).Select(i => RandomGene(500, 100 + i)).ToArray();
            int offset = 0;
            var coordinates = genes.Select(g => { var c = (offset, offset + g.Length, false, ZCurveGeneProfile.NoFamily); offset += g.Length; return c; }).ToArray();
            var profile = ZCurveResidueProfile.FromRecord(string.Concat(genes), coordinates);
            for (int q = 0; q < 20; q++)
            {
                var query = ZCurveResidueProfile.QueryFromProtein(Translate(genes[q]));
                Assert.That(Enumerable.Range(0, genes.Length).MaxBy(g => profile.Score(query, g)), Is.EqualTo(q), $"query {q}");
            }
        }

        // The score in whitened units, from the stored bytes unpacked by hand (number f: byte f / 2, low nibble first, minus 8) with plain
        // integer arithmetic: what both the AVX2 and the scalar path must return to the last bit.
        [Test]
        public void ScoresEqualAPlainIntegerComputationBitForBit()
        {
            var genes = new[] { RandomGene(1500, 11), RandomGene(60, 12), RandomGene(700, 13), RandomGene(130, 14) };
            var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, i, g)));
            var bytes = profile.ToBinary();
            var payload = bytes.AsSpan(bytes.Length - profile.WindowCount * ZCurveResidueProfile.WindowBytes).ToArray();
            int Level(int window, int f)
            {
                byte b = payload[window * ZCurveResidueProfile.WindowBytes + f / 2];
                return (f % 2 == 0 ? b & 0x0F : b >> 4) - 8;
            }
            Assert.That(ZCurveResidueProfile.WindowBytes, Is.EqualTo(21));
            Assert.That(Enumerable.Range(0, profile.WindowCount).All(w => payload[w * 21 + 20] >> 4 == 8), "the spare nibble is level 0");
            foreach (var query in new[] { ZCurveResidueProfile.QueryFromProtein(Translate(genes[0])), ZCurveResidueProfile.QueryFromGene(genes[1]) })
                for (int g = 0; g < genes.Length; g++)
                {
                    var gene = profile.Genes[g];
                    int count = Math.Min(query.Length / ZCurveResidueProfile.QueryStride, gene.WindowCount);
                    if (count == 0) continue;
                    double sum = 0;
                    for (int w = 0; w < count; w++)
                    {
                        int squared = 0;
                        for (int f = 0; f < features; f++)
                        {
                            int d = query[w * ZCurveResidueProfile.QueryStride + f] - Level(gene.FirstWindow + w, f);
                            squared += d * d;
                        }
                        sum += Math.Sqrt(squared);
                    }
                    double expected = 1 - ZCurveResidueProfile.Step * sum / count;
                    Assert.That(BitConverter.DoubleToInt64Bits(profile.Score(query, g)), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)), $"gene {g}");
                }
        }

        [Test]
        public void ScoreRowEqualsDecodingThenScoringBitForBit()
        {
            var genes = new[] { RandomGene(700, 20), RandomGene(120, 21), RandomGene(1200, 22), RandomGene(60, 23), RandomGene(130, 24) };
            var unspliced = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, i % 2 == 1, i, g)));
            var spliced = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (i % 3, 7_000 * i, 7_000 * i + g.Length + 100 * i, i % 2 == 0, i, g)));
            var queries = new[]
            {
                ZCurveResidueProfile.QueryFromGene(genes[2]), ZCurveResidueProfile.QueryFromProtein(Translate(genes[0])),
                ZCurveResidueProfile.QueryFromProtein(Translate(genes[1])), ZCurveResidueProfile.QueryFromGene(genes[3]),
            };
            foreach (var profile in new[] { unspliced, spliced })
            {
                var bytes = profile.ToBinary();
                var decoded = ZCurveResidueProfile.FromBinary(bytes);
                Assert.That(decoded.Genes, Is.EqualTo(profile.Genes));
                foreach (var query in queries)
                {
                    var expected = Enumerable.Range(0, decoded.Genes.Count).Where(g => decoded.Genes[g].Residues >= 100)
                        .Select(g => (decoded.Genes[g], decoded.Score(query, g))).ToList();
                    var actual = new List<(ZCurveGeneProfile.Gene, double)>();
                    ZCurveResidueProfile.ScoreRow(bytes, query, new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(bytes)],
                        g => g.Residues >= 100, (g, score) => actual.Add((g, score)));
                    Assert.That(actual.Select(x => x.Item1), Is.EqualTo(expected.Select(e => e.Item1)));
                    Assert.That(actual.Select(x => BitConverter.DoubleToInt64Bits(x.Item2)), Is.EqualTo(expected.Select(e => BitConverter.DoubleToInt64Bits(e.Item2))));
                }
            }
            Assert.That(BitConverter.ToUInt16(unspliced.ToBinary(), 4), Is.EqualTo(6));
            Assert.That(BitConverter.ToUInt16(spliced.ToBinary(), 4), Is.EqualTo(7));
        }

        [Test]
        public void SelectAndCombineSplitAndRejoinARecordsGenes()
        {
            var genes = new[] { RandomGene(700, 30), RandomGene(100, 31), RandomGene(300, 32) };
            var record = string.Concat(genes);
            int a = genes[0].Length, b = a + genes[1].Length;
            var profile = ZCurveResidueProfile.FromRecord(record, new[] { (0, a, false, 1), (a, b, false, 2), (b, record.Length, false, 3) });
            var parts = new[] { profile.Select(new[] { 1 }), profile.Select(new[] { 2, 0 }) };
            var joined = ZCurveResidueProfile.Combine(parts.Select(p => ZCurveResidueProfile.FromBinary(p.ToBinary())));
            Assert.That(joined.Genes, Is.EqualTo(profile.Genes));
            Assert.That(joined.WindowsOf(2), Is.EqualTo(profile.WindowsOf(2)));
        }

        [Test]
        public void EachFormatRejectsTheOther()
        {
            var gene = RandomGene(700, 40);
            var residue = ZCurveResidueProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) }).ToBinary();
            var codon = ZCurveCodonProfile.FromRecord(gene, new[] { (0, gene.Length, false, 1) }).ToBinary();
            Assert.Throws<FormatException>(() => ZCurveResidueProfile.FromBinary(codon));
            Assert.Throws<FormatException>(() => ZCurveCodonProfile.FromBinary(residue));
            Assert.Throws<FormatException>(() => ZCurveGeneProfile.FromBinary(residue));
            Assert.Throws<FormatException>(() => ZCurveResidueProfile.FromBinary(residue.AsSpan(0, residue.Length - 1)));
        }
    }
}
