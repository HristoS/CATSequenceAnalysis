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

        // What a search does when it scores a shortlisted gene again with shifts (ShiftedGeneScore, 2026-12-30): it takes the gene's windows
        // out of the stored row rather than rebuilding a profile, and with no shift the answer must be the stored row's own score, to the bit.
        [Test]
        public void StoredWindowsReadAsAQueryGiveTheSameScoreAsTheRow()
        {
            var genes = Enumerable.Range(0, 6).Select(i => RandomGene(120 + 40 * i, seed: 700 + i)).ToList();
            var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (0, 1000 * i, 1000 * i + g.Length, false, i, g)));
            var row = profile.ToBinary();
            var scratch = new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(row)];
            int payloadAt = ZCurveResidueProfile.PayloadOffsetOf(row, scratch);
            var query = ZCurveResidueProfile.QueryFromProtein(Translate(genes[2]).TrimEnd('*'));

            for (int g = 0; g < scratch.Length; g++)
            {
                var gene = scratch[g];
                var fromRow = ZCurveResidueProfile.QueryFromStored(row.AsSpan(payloadAt + gene.FirstWindow * ZCurveResidueProfile.WindowBytes,
                    gene.WindowCount * ZCurveResidueProfile.WindowBytes));
                Assert.That(fromRow, Is.EqualTo(ZCurveResidueProfile.QueryFromFeatures(profile.WindowsOf(g))), $"gene {g}'s windows as a query");

                int windows = ShiftedGeneScore.CommonWindows(query, fromRow);
                if (windows == 0) continue;
                var scorer = new ShiftedGeneScore(ShiftedGeneScore.Range, query.Length / ZCurveResidueProfile.QueryStride);
                scorer.Measure(ShiftedGeneScore.AtShifts(Translate(genes[2]).TrimEnd('*'), ShiftedGeneScore.Range), fromRow, windows);
                Assert.That(scorer.Unshifted(), Is.EqualTo(profile.Score(query, g)), $"gene {g} unshifted against the stored row");
                Assert.That(scorer.Score(), Is.GreaterThanOrEqualTo(profile.Score(query, g)), $"gene {g}: a shift can only raise the score");
            }
        }

        // The dynamic programme against every pair of neighbouring shifts tried in turn, at several costs and steps, with and without the trace.
        [Test]
        public void TheShiftedScoreIsTheLeastCostOverEveryWayToShift()
        {
            const int reach = 12, stride = ZCurveResidueProfile.QueryStride;
            var protein = Translate(RandomGene(900, seed: 720));
            var gene = ZCurveResidueProfile.QueryFromGene(RandomGene(860, seed: 721));
            var atShifts = ShiftedGeneScore.AtShifts(protein, reach);
            int windows = ShiftedGeneScore.CommonWindows(atShifts[reach], gene);
            Assert.That(windows, Is.EqualTo(5));
            var scorer = new ShiftedGeneScore(reach, windows);
            // Counted number by number, where the library takes eight shifts at a time.
            double Distance(int w, int shift)
            {
                double Squared(int from, int count) => Enumerable.Range(w * stride + from, count).Sum(f => Math.Pow(atShifts[reach + shift][f] - gene[f], 2));
                return Math.Sqrt(ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep * Squared(0, codonFeatures)
                    + ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep * Squared(ZCurveResidueProfile.ResidueLane, residueFeatures));
            }

            foreach (var (cost, start, step) in new[] { (0.2, 0.0, 1), (0.02, 0.02, 1), (0.05, 0.1, 3), (0.0, 0.0, 1) })
            {
                var shifts = Enumerable.Range(-reach / step, 2 * (reach / step) + 1).Select(i => i * step).ToArray();
                var least = shifts.Select(s => Distance(0, s) + start * Math.Abs(s)).ToArray();
                for (int w = 1; w < windows; w++)
                    least = shifts.Select(s => Distance(w, s) + shifts.Select((from, i) => least[i] + cost * Math.Abs(s - from)).Min()).ToArray();

                scorer.Measure(atShifts, gene, windows);
                var chosen = new int[windows];
                double score = scorer.Score(cost, start, reach, null, step);
                Assert.That(score, Is.EqualTo(1 - least.Min() / windows).Within(1e-12), $"cost {cost}, start {start}, step {step}");
                Assert.That(scorer.Score(cost, start, reach, chosen, step), Is.EqualTo(score), "the trace doesn't change the score");
                double paid = Enumerable.Range(0, windows).Sum(w => Distance(w, chosen[w]) + (w == 0 ? start * Math.Abs(chosen[0]) : cost * Math.Abs(chosen[w] - chosen[w - 1])));
                Assert.That(1 - paid / windows, Is.EqualTo(score).Within(1e-12), "the shifts reported are the ones paid for");
            }
        }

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

        // The 27 come first and unchanged, as numbers and as stored bytes: the codon profile comes back byte for byte.
        [Test]
        public void TheFirst27AreTheCodonProfilesBytes()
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

            Assert.That(ZCurveResidueProfile.Scale.Take(codonFeatures), Is.EqualTo(ZCurveCodonProfile.Scale));
            Assert.That(ZCurveResidueProfile.Mean.Take(codonFeatures), Is.EqualTo(ZCurveCodonProfile.Mean));
            Assert.That(ZCurveResidueProfile.CodonStep, Is.EqualTo(ZCurveCodonProfile.Step));
            var residue = ZCurveResidueProfile.FromRecord(record, coordinates);
            var direct = ZCurveCodonProfile.FromRecord(record, coordinates);
            Assert.That(residue.ToCodonProfile().ToBinary(), Is.EqualTo(direct.ToBinary()));
            for (int g = 0; g < direct.Genes.Count; g++)
            {
                double[] want = direct.WindowsOf(g), got = residue.WindowsOf(g);
                for (int w = 0; w < want.Length / codonFeatures; w++)
                    Assert.That(got.AsSpan(w * features, codonFeatures).ToArray(), Is.EqualTo(want.AsSpan(w * codonFeatures, codonFeatures).ToArray()), $"gene {g}, window {w}");
            }
        }

        // A row of the 4-bit layout of 2026-12-16 (every number a nibble, 21 bytes a window), made from a mixed row: its gene list, and the
        // 14's nibbles where they sat then. Numbers 0-26 get level 3, which the conversion must not read.
        private static byte[] LegacyRow(ZCurveResidueProfile profile, ushort version)
        {
            var bytes = profile.ToBinary();
            int windows = profile.WindowCount, header = bytes.Length - windows * ZCurveResidueProfile.WindowBytes;
            var legacy = new byte[header + windows * 21];
            bytes.AsSpan(0, header).CopyTo(legacy);
            BitConverter.TryWriteBytes(legacy.AsSpan(4), version);
            for (int w = 0; w < windows; w++)
            {
                var levels = new int[42];
                Array.Fill(levels, 3);
                levels[41] = 0;
                for (int i = 0; i < residueFeatures; i++)
                {
                    byte b = bytes[header + w * ZCurveResidueProfile.WindowBytes + codonFeatures + i / 2];
                    levels[codonFeatures + i] = (i % 2 == 0 ? b & 0x0F : b >> 4) - 8;
                }
                for (int k = 0; k < 21; k++) legacy[header + w * 21 + k] = (byte)((levels[2 * k] + 8) | (levels[2 * k + 1] + 8) << 4);
            }
            return legacy;
        }

        // The conversion of stored rows: the codon row's 27 and the 4-bit row's 14 give the mixed row of the same DNA, unspliced and spliced.
        [Test]
        public void CodonAndLegacyRowsGiveTheMixedRowOfTheSameDna()
        {
            var genes = new[] { RandomGene(700, 50), RandomGene(120, 51), RandomGene(1200, 52), RandomGene(60, 53) };
            var unspliced = genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, i % 2 == 1, i, g)).ToArray();
            var spliced = genes.Select((g, i) => (i % 3, 7_000 * i, 7_000 * i + g.Length + 100 * i, i % 2 == 0, i, g)).ToArray();
            foreach (var (coding, legacyVersion) in new[] { (unspliced, (ushort)6), (spliced, (ushort)7) })
            {
                var mixed = ZCurveResidueProfile.FromCodingSequences(coding);
                var codon = ZCurveCodonProfile.FromCodingSequences(coding);
                var converted = ZCurveResidueProfile.FromCodonAndLegacy(codon, LegacyRow(mixed, legacyVersion));
                Assert.That(converted.ToBinary(), Is.EqualTo(mixed.ToBinary()), $"version {legacyVersion}");
            }
            var other = ZCurveCodonProfile.FromCodingSequences(unspliced.Take(3));
            var row = LegacyRow(ZCurveResidueProfile.FromCodingSequences(unspliced), 6);
            Assert.Throws<InvalidDataException>(() => ZCurveResidueProfile.FromCodonAndLegacy(other, row), "different genes");
            Assert.Throws<FormatException>(() => ZCurveResidueProfile.FromCodonAndLegacy(other, ZCurveResidueProfile.FromCodingSequences(unspliced).ToBinary()),
                "a mixed row isn't a 4-bit one");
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
                double step = ZCurveResidueProfile.StepOf(f);
                int levels = f < codonFeatures ? ZCurveResidueProfile.CodonLevels : ZCurveResidueProfile.ResidueLevels;
                double whitened = ZCurveResidueProfile.Scale[f] * exact[i] - ZCurveResidueProfile.Mean[f];
                if (Math.Abs(whitened) < (levels + 0.5) * step)
                    Assert.That(stored[i], Is.EqualTo(exact[i]).Within(step / 2 / ZCurveResidueProfile.Scale[f] + 1e-12), $"value {i}");
                else
                    Assert.That(Math.Abs(ZCurveResidueProfile.Scale[f] * stored[i] - ZCurveResidueProfile.Mean[f]),
                        Is.EqualTo(levels * step).Within(1e-9), $"value {i} clipped at the top level");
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

        // The score in whitened units, from the stored bytes unpacked by hand (the 27: signed bytes 0-26; the 14: byte 27 + i / 2, low
        // nibble first, minus 8) with plain integer sums: what both the AVX2 and the scalar path must return to the last bit.
        [Test]
        public void ScoresEqualAPlainIntegerComputationBitForBit()
        {
            var genes = new[] { RandomGene(1500, 11), RandomGene(60, 12), RandomGene(700, 13), RandomGene(130, 14) };
            var profile = ZCurveResidueProfile.FromCodingSequences(genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, i, g)));
            var bytes = profile.ToBinary();
            const int windowBytes = 34, stride = ZCurveResidueProfile.QueryStride, residueLane = 32;
            var payload = bytes.AsSpan(bytes.Length - profile.WindowCount * windowBytes).ToArray();
            int Level(int window, int f)
            {
                if (f < codonFeatures) return (sbyte)payload[window * windowBytes + f];
                byte b = payload[window * windowBytes + codonFeatures + (f - codonFeatures) / 2];
                return ((f - codonFeatures) % 2 == 0 ? b & 0x0F : b >> 4) - 8;
            }
            Assert.That(ZCurveResidueProfile.WindowBytes, Is.EqualTo(windowBytes));
            foreach (var query in new[] { ZCurveResidueProfile.QueryFromProtein(Translate(genes[0])), ZCurveResidueProfile.QueryFromGene(genes[1]) })
            {
                for (int w = 0; w < query.Length / stride; w++)
                    Assert.That(query.Skip(w * stride + codonFeatures).Take(residueLane - codonFeatures).Concat(query.Skip(w * stride + residueLane + residueFeatures).Take(stride - residueLane - residueFeatures)),
                        Is.All.EqualTo(0), "padding lanes are zero");
                for (int g = 0; g < genes.Length; g++)
                {
                    var gene = profile.Genes[g];
                    int count = Math.Min(query.Length / stride, gene.WindowCount);
                    if (count == 0) continue;
                    double sum = 0;
                    for (int w = 0; w < count; w++)
                    {
                        int codonSquared = 0, residueSquared = 0;
                        for (int f = 0; f < codonFeatures; f++)
                        {
                            int d = query[w * stride + f] - Level(gene.FirstWindow + w, f);
                            codonSquared += d * d;
                        }
                        for (int i = 0; i < residueFeatures; i++)
                        {
                            int d = query[w * stride + residueLane + i] - Level(gene.FirstWindow + w, codonFeatures + i);
                            residueSquared += d * d;
                        }
                        sum += Math.Sqrt(ZCurveCodonProfile.Step * ZCurveCodonProfile.Step * codonSquared + 0.36 * 0.36 * residueSquared);
                    }
                    double expected = 1 - sum / count;
                    Assert.That(BitConverter.DoubleToInt64Bits(profile.Score(query, g)), Is.EqualTo(BitConverter.DoubleToInt64Bits(expected)), $"gene {g}");
                }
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
            Assert.That(BitConverter.ToUInt16(unspliced.ToBinary(), 4), Is.EqualTo(8));
            Assert.That(BitConverter.ToUInt16(spliced.ToBinary(), 4), Is.EqualTo(9));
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
