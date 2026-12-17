using System;
using System.Buffers.Binary;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.InteropServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;

namespace SequenceAnalyses
{
    /// <summary>
    /// The codon-structured gene profile (platform W3b, 2026-11-24): the successor of <see cref="ZCurveGeneProfile"/>'s 9 window numbers.
    /// Same genes, same window rule and same gene list; per window 27 numbers instead of 9:
    /// <list type="bullet">
    /// <item>0-8: codon position 1 alone, Legendre P0, P1, P2 of x, y, z (3 * order + axis);</item>
    /// <item>9-17: codon position 2 alone, the same;</item>
    /// <item>18-26: the mean over the window's codons of the product of position 1's axis a and position 2's axis b (18 + 3a + b), which
    /// records which bases sit together in a codon, the pairing that nearly fixes the amino acid.</item>
    /// </list>
    /// They are the codon Z-curve's terms (each base as 1, x, y, z; a codon as the product over its positions) for positions 1 and 2.
    /// Homolog top-1 (own genus removed) 38.2% -> 65.7% on 64 new genomes (results/README.md section 2, W3 / W3b).
    ///
    /// Stored as int8: each number is whitened (times <see cref="Scale"/>, so the weighted distance becomes Euclidean), centred
    /// (minus <see cref="Mean"/>) and rounded to steps of <see cref="Step"/>, clipped at +-127, which changed no test hit (W3d). Rows
    /// are window-major, 27 bytes per window; a query is padded to 32 per window, and the AVX2 scorer masks the 5 extra stored lanes.
    /// The score is 1 - the mean over the common windows of the Euclidean distance in whitened units. Integer sums make the vector and
    /// scalar paths bit-identical.
    /// </summary>
    public sealed class ZCurveCodonProfile
    {
        public const int FeatureCount = 27;
        public const int QueryStride = 32;
        public const int PairOffset = 18;

        private const ushort singleSequenceVersion = 4;
        private const ushort splicedVersion = 5;
        private const string codonBases = "TCAG";
        // Per codon: position 1's x, y, z, position 2's x, y, z, then the 9 products a1 * b2.
        private const int descriptorLength = 15;

        /// <summary>
        /// The whitening factor of each number, 1 / its standard deviation over the catalogue's gene windows. Fitted 2026-11-25 (W3b
        /// phase 2, scripts/platform-checks/codon_constants_fit.cs, seed 20261125): 300 BV-BRC sources with a gene layer in seeded random
        /// order (200 viruses, 94 bacteria, 5 archaea, 1 plasmid) and 1 NCBI eukaryote; 448,528 genes, 2,181,384 windows. Changing
        /// <see cref="Scale"/>, <see cref="Mean"/> or <see cref="Step"/> changes every stored row and query, so it means re-encoding the layer.
        /// </summary>
        public static readonly IReadOnlyList<double> Scale = Array.AsReadOnly(new[]
        {
            5.2801, 5.5600, 3.8259, 6.2324, 6.0490, 6.3213, 6.3014, 6.1543, 6.4659,
            4.9896, 5.2266, 4.4122, 6.2174, 6.2366, 6.2992, 6.2925, 6.3517, 6.4614,
            5.4990, 5.5744, 5.3185, 5.6568, 5.2751, 5.5270, 5.6141, 5.5570, 5.5750,
        });

        /// <summary>The mean of each whitened number over the same windows (<see cref="Scale"/> times the raw mean).</summary>
        public static readonly IReadOnlyList<double> Mean = Array.AsReadOnly(new[]
        {
            1.1354, -0.2195, 0.8784, -0.0568, -0.0602, 0.0773, 0.0541, 0.0819, -0.1106,
            -0.3679, 0.2213, -0.5775, 0.0772, 0.0531, 0.0351, -0.0365, -0.0441, -0.0443,
            0.2790, 0.7709, -0.0890, -0.0595, -0.2952, -0.3914, 0.4040, 0.2086, 0.2855,
        });

        /// <summary>
        /// One int8 step in whitened units: the 99.9th percentile of |whitened, centred value| over a seeded reservoir of 1,000,000 of
        /// those windows (all 27 numbers pooled), / 127.
        /// </summary>
        public const double Step = 0.0335;

        private static readonly double[] scale = Scale.ToArray();
        private static readonly double[] mean = Mean.ToArray();
        // The 27 stored lanes of a 32-byte load; the 5 after them belong to the next window (or past the row) and are zeroed.
        private static readonly Vector256<sbyte> storedLanes = Vector256.Create(Enumerable.Range(0, QueryStride).Select(i => i < FeatureCount ? (sbyte)-1 : (sbyte)0).ToArray());

        private readonly ZCurveGeneProfile.Gene[] genes;
        // Window-major, FeatureCount per window, every gene's windows in gene order.
        private readonly sbyte[] values;

        public IReadOnlyList<ZCurveGeneProfile.Gene> Genes => genes;

        public int WindowCount => values.Length / FeatureCount;

        /// <summary>The ZCGP version <see cref="ToBinary"/> writes: 4 while every gene is one unspliced stretch of the record, else 5.</summary>
        public int BinaryFormatVersion => genes.Any(g => g.Chromosome != 0 || g.Introns != 0) ? splicedVersion : singleSequenceVersion;

        private ZCurveCodonProfile(ZCurveGeneProfile.Gene[] genes, sbyte[] values)
        {
            this.genes = genes;
            this.values = values;
        }

        // Genes with their stored int8 bytes, FeatureCount per window (ZCurveResidueProfile.ToCodonProfile: its 27 are these bytes).
        internal static ZCurveCodonProfile FromStored(ZCurveGeneProfile.Gene[] genes, sbyte[] values) => new(genes, values);

        // The stored int8 bytes, window-major (ZCurveResidueProfile.FromCodonAndLegacy).
        internal ReadOnlySpan<byte> StoredBytes() => MemoryMarshal.AsBytes(values.AsSpan());

        /// <summary>As <see cref="ZCurveGeneProfile.FromRecord"/>: every coding sequence of one record of at least 50 aa, in order of start.</summary>
        public static ZCurveCodonProfile FromRecord(string record, IEnumerable<(int Start, int End, bool Reverse, int Family)> codingSequences,
            string geneticCode = ZCurveGeneProfile.standardCode) =>
            FromCodingSequences(codingSequences.Select(c => (0, c.Start, c.End, c.Reverse, c.Family,
                ZCurveGeneProfile.CodingSequence(record, c.Start, c.End, c.Reverse))), geneticCode);

        /// <summary>As <see cref="ZCurveGeneProfile.FromCodingSequences"/>: genes in coding orientation and spliced, with where each lies.</summary>
        public static ZCurveCodonProfile FromCodingSequences(
            IEnumerable<(int Chromosome, int Start, int End, bool Reverse, int Family, string Gene)> codingSequences,
            string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var parts = new List<(ZCurveGeneProfile.Gene Gene, sbyte[] Values)>();
            foreach (var (chromosome, start, end, reverse, family, gene) in codingSequences.OrderBy(c => c.Chromosome).ThenBy(c => c.Start))
            {
                int introns = end - start - gene.Length;
                if (chromosome < 0 || introns < 0) throw new ArgumentException($"A coding sequence of {gene.Length} bp can't lie on [{start}, {end}).");
                int residues = ZCurveGeneProfile.Residues(gene, geneticCode);
                if (residues < ZCurveGeneProfile.MinResidues) continue;
                var stored = Quantize(FeaturesFromGene(gene, geneticCode), FeatureCount);
                parts.Add((new ZCurveGeneProfile.Gene(start, end, reverse, family, 0, stored.Length / FeatureCount, residues, chromosome, introns), stored));
            }
            return Build(parts);
        }

        /// <summary>The genes at <paramref name="indices"/> (a storage bucket), with their windows, kept in order of start.</summary>
        public ZCurveCodonProfile Select(IEnumerable<int> indices) =>
            Build(indices.Order().Select(g => (genes[g], StoredOf(g))).ToList());

        /// <summary>The genes of several profiles of one record (its storage buckets) as one profile, in order of chromosome, then start.</summary>
        public static ZCurveCodonProfile Combine(IEnumerable<ZCurveCodonProfile> parts) =>
            Build(parts.SelectMany(p => Enumerable.Range(0, p.genes.Length).Select(g => (p.genes[g], p.StoredOf(g))))
                .OrderBy(g => g.Item1.Chromosome).ThenBy(g => g.Item1.Start).ToList());

        private static ZCurveCodonProfile Build(List<(ZCurveGeneProfile.Gene Gene, sbyte[] Values)> parts)
        {
            var genes = new ZCurveGeneProfile.Gene[parts.Count];
            var values = new sbyte[parts.Sum(p => p.Values.Length)];
            int first = 0;
            for (int g = 0; g < parts.Count; g++)
            {
                genes[g] = parts[g].Gene with { FirstWindow = first };
                parts[g].Values.CopyTo(values, first * FeatureCount);
                first += parts[g].Gene.WindowCount;
            }
            return new ZCurveCodonProfile(genes, values);
        }

        private sbyte[] StoredOf(int gene) =>
            values.AsSpan(genes[gene].FirstWindow * FeatureCount, genes[gene].WindowCount * FeatureCount).ToArray();

        /// <summary>A gene's 27 numbers per window before whitening and rounding, from its DNA in coding orientation.</summary>
        public static double[] FeaturesFromGene(string gene, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            int residues = ZCurveGeneProfile.Residues(gene, geneticCode);
            return Windows(residues, r => Descriptor(ZCurveGeneProfile.Axes(gene[3 * r]), ZCurveGeneProfile.Axes(gene[3 * r + 1])));
        }

        /// <summary>
        /// A protein's 27 numbers per window: each residue's 15 codon terms are their mean over its synonymous codons, weighted by
        /// <paramref name="codonUsage"/> (64 counts in TCAG order; uniform when null or when it has none of the synonyms), product by
        /// product, so the pair terms are the expected products, not products of expected axes.
        /// </summary>
        public static double[] FeaturesFromProtein(string protein, long[]? codonUsage = null, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var table = SynonymTable(codonUsage, geneticCode);
            return Windows(protein.Length, r =>
            {
                int letter = char.ToUpperInvariant(protein[r]) - 'A';
                return letter is >= 0 and < 26 && table[letter] is { } descriptor ? descriptor : new double[descriptorLength];
            });
        }

        /// <summary>A gene's windows as a query (whitened, rounded, <see cref="QueryStride"/> per window), from its DNA in coding orientation.</summary>
        public static sbyte[] QueryFromGene(string gene, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Quantize(FeaturesFromGene(gene, geneticCode), QueryStride);

        /// <summary>A protein's windows as a query (<see cref="FeaturesFromProtein"/>, whitened, rounded, <see cref="QueryStride"/> per window).</summary>
        public static sbyte[] QueryFromProtein(string protein, long[]? codonUsage = null, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Quantize(FeaturesFromProtein(protein, codonUsage, geneticCode), QueryStride);

        /// <summary>
        /// Features already computed (<see cref="FeaturesFromProtein"/> or <see cref="FeaturesFromGene"/>, <see cref="FeatureCount"/> per
        /// window) as a query: what a stored search job keeps becomes the query its worker scores with.
        /// </summary>
        public static sbyte[] QueryFromFeatures(double[] features)
        {
            if (features.Length % FeatureCount != 0) throw new ArgumentException($"Features come {FeatureCount} per window.", nameof(features));
            return Quantize(features, QueryStride);
        }

        /// <summary>Gene <paramref name="gene"/>'s windows as stored, back in feature units (within half a step of the unrounded numbers).</summary>
        public double[] WindowsOf(int gene)
        {
            var (first, count) = (genes[gene].FirstWindow, genes[gene].WindowCount);
            var windows = new double[count * FeatureCount];
            for (int w = 0; w < count; w++)
                for (int f = 0; f < FeatureCount; f++)
                    windows[w * FeatureCount + f] = (values[(first + w) * FeatureCount + f] * Step + mean[f]) / scale[f];
            return windows;
        }

        /// <summary>
        /// <see cref="ZCurveGeneProfile"/>'s 9 numbers per window rebuilt from these 27 (<see cref="FeatureCount"/> per window, as
        /// <see cref="FeaturesFromGene"/>, <see cref="FeaturesFromProtein"/> or <see cref="WindowsOf"/> give them) for a gene or protein of
        /// <paramref name="residues"/> amino acids: each order's moment is position 1's and position 2's weighted by how many of the
        /// window's bases each holds. Exact for the mean, trend and curvature alike, since both positions are measured on the mixed
        /// window's coordinate; only <see cref="WindowsOf"/>'s int8 rounding is left.
        /// </summary>
        public static double[] MixedMoments(ReadOnlySpan<double> features, int residues)
        {
            if (features.Length % FeatureCount != 0) throw new ArgumentException($"Features come {FeatureCount} per window.", nameof(features));
            int window = ZCurveGeneProfile.WindowOf(residues), count = features.Length / FeatureCount;
            if (count > 0 && (window == 0 || count != 2 * residues / window))
                throw new ArgumentException($"{count} windows don't fit {residues} residues.", nameof(residues));
            const int mixedCount = ZCurveGeneProfile.FeatureCount;
            var mixed = new double[count * mixedCount];
            for (int w = 0; w < count; w++)
            {
                // Position 1 holds the even positions-1-and-2 bases of [w * window, (w + 1) * window).
                int first = ((w + 1) * window + 1) / 2 - (w * window + 1) / 2, second = window - first;
                for (int f = 0; f < mixedCount; f++)
                    mixed[w * mixedCount + f] = (first * features[w * FeatureCount + f] + second * features[w * FeatureCount + 9 + f]) / window;
            }
            return mixed;
        }

        /// <summary>Gene <paramref name="gene"/>'s <see cref="ZCurveGeneProfile"/> windows rebuilt from its stored ones (<see cref="MixedMoments"/>).</summary>
        public double[] MixedWindowsOf(int gene) => MixedMoments(WindowsOf(gene), genes[gene].Residues);

        /// <summary>
        /// The same genes as a <see cref="ZCurveGeneProfile"/> with <see cref="MixedWindowsOf"/>'s windows, for what reads the classic 9
        /// numbers (gene curves, the gene path, hydropathy and the membrane rules) once only this layer is stored.
        /// </summary>
        public ZCurveGeneProfile ToGeneProfile() =>
            ZCurveGeneProfile.FromWindows(Enumerable.Range(0, genes.Length).Select(g => (genes[g], MixedWindowsOf(g))));

        /// <summary>1 - the mean over the common windows of the Euclidean distance, in whitened units, between a query and gene <paramref name="gene"/>.</summary>
        public double Score(sbyte[] query, int gene)
        {
            int count = Math.Min(query.Length / QueryStride, genes[gene].WindowCount);
            if (count == 0) return double.NaN;
            return 1 - Step * DistanceSum(query, MemoryMarshal.AsBytes(values.AsSpan(genes[gene].FirstWindow * FeatureCount)), count) / count;
        }

        /// <summary>
        /// Version 4: version 2's header and gene list (<see cref="ZCurveGeneProfile.ToBinary"/>), then windowCount * 27 int8 values,
        /// window-major. Version 5: version 3's spliced gene list, the same payload. Never any bases.
        /// </summary>
        public byte[] ToBinary()
        {
            int version = BinaryFormatVersion;
            var header = ZCurveGeneProfile.GeneList(genes, version == splicedVersion);
            var bytes = new byte[ZCurveGeneProfile.binaryHeaderSize + header.Count + values.Length];
            var span = bytes.AsSpan();
            BinaryPrimitives.WriteUInt32LittleEndian(span, ZCurveGeneProfile.binaryMagic);
            BinaryPrimitives.WriteUInt16LittleEndian(span[4..], (ushort)version);
            BinaryPrimitives.WriteInt32LittleEndian(span[8..], genes.Length);
            BinaryPrimitives.WriteInt32LittleEndian(span[12..], WindowCount);
            header.CopyTo(bytes, ZCurveGeneProfile.binaryHeaderSize);
            MemoryMarshal.AsBytes(values.AsSpan()).CopyTo(span[(ZCurveGeneProfile.binaryHeaderSize + header.Count)..]);
            return bytes;
        }

        /// <summary>Inverse of <see cref="ToBinary"/>.</summary>
        public static ZCurveCodonProfile FromBinary(ReadOnlySpan<byte> bytes)
        {
            var genes = new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(bytes)];
            var (offset, n) = ReadGenes(bytes, genes);
            return new ZCurveCodonProfile(genes, MemoryMarshal.Cast<byte, sbyte>(bytes.Slice(offset, n * FeatureCount)).ToArray());
        }

        /// <summary>
        /// <see cref="Score"/> for every gene of a stored row that <paramref name="candidate"/> accepts, read in place: no profile is built,
        /// and scores equal <see cref="FromBinary"/> then <see cref="Score"/> bit for bit.
        /// </summary>
        /// <param name="genes">Scratch for the row's genes, at least <see cref="ZCurveGeneProfile.GeneCountOf"/> long; reused across rows.</param>
        public static void ScoreRow(ReadOnlySpan<byte> bytes, sbyte[] query, ZCurveGeneProfile.Gene[] genes,
            Func<ZCurveGeneProfile.Gene, bool> candidate, Action<ZCurveGeneProfile.Gene, double> hit)
        {
            int geneCount = ZCurveGeneProfile.GeneCountOf(bytes);
            var (offset, _) = ReadGenes(bytes, genes.AsSpan(0, geneCount));
            var payload = bytes[offset..];
            int queryWindows = query.Length / QueryStride;
            for (int g = 0; g < geneCount; g++)
            {
                var gene = genes[g];
                if (!candidate(gene)) continue;
                int count = Math.Min(queryWindows, gene.WindowCount);
                hit(gene, count == 0 ? double.NaN : 1 - Step * DistanceSum(query, payload[(gene.FirstWindow * FeatureCount)..], count) / count);
            }
        }

        // The sum over `count` windows of the Euclidean distance in steps: per window the integer sum of squared differences, so the AVX2
        // path (sign-extend to 16 bits, MultiplyAddAdjacent) and the scalar one agree exactly. A window less than 32 bytes from the end of
        // `stored` (the row's last ones) is read scalar, so nothing past the row is touched.
        private static double DistanceSum(sbyte[] query, ReadOnlySpan<byte> stored, int count)
        {
            double sum = 0;
            for (int w = 0; w < count; w++)
            {
                var window = stored[(w * FeatureCount)..];
                var q = query.AsSpan(w * QueryStride, QueryStride);
                int squared = 0;
                if (Avx2.IsSupported && window.Length >= QueryStride)
                {
                    var gene = Vector256.Create(MemoryMarshal.Cast<byte, sbyte>(window[..QueryStride])) & storedLanes;
                    var asked = Vector256.Create((ReadOnlySpan<sbyte>)q);
                    var low = Avx2.ConvertToVector256Int16(asked.GetLower()) - Avx2.ConvertToVector256Int16(gene.GetLower());
                    var high = Avx2.ConvertToVector256Int16(asked.GetUpper()) - Avx2.ConvertToVector256Int16(gene.GetUpper());
                    squared = Vector256.Sum(Avx2.MultiplyAddAdjacent(low, low) + Avx2.MultiplyAddAdjacent(high, high));
                }
                else
                    for (int f = 0; f < FeatureCount; f++)
                    {
                        int d = q[f] - (sbyte)window[f];
                        squared += d * d;
                    }
                sum += Math.Sqrt(squared);
            }
            return sum;
        }

        private static (int Offset, int WindowCount) ReadGenes(ReadOnlySpan<byte> bytes, Span<ZCurveGeneProfile.Gene> genes)
        {
            var version = BinaryPrimitives.ReadUInt16LittleEndian(bytes[4..]);
            if (version != singleSequenceVersion && version != splicedVersion)
                throw new FormatException($"Unsupported ZCGP codon format version {version}.");
            var (offset, n) = ZCurveGeneProfile.ReadGeneList(bytes, genes, version == splicedVersion);
            if (bytes.Length != offset + (long)FeatureCount * n) throw new FormatException("ZCGP header does not match the payload length.");
            return (offset, n);
        }

        // Whitened, centred and rounded to int8 steps; `stride` per window (27 stored, 32 for a query, the rest zero).
        private static sbyte[] Quantize(double[] features, int stride)
        {
            int windows = features.Length / FeatureCount;
            var result = new sbyte[windows * stride];
            for (int w = 0; w < windows; w++)
                for (int f = 0; f < FeatureCount; f++)
                    result[w * stride + f] = (sbyte)Math.Clamp(Math.Round((scale[f] * features[w * FeatureCount + f] - mean[f]) / Step), -127, 127);
            return result;
        }

        // Windows of the positions-1-and-2 series cut as ZCurveGeneProfile cuts it (WindowOf(residues) bases each, complete windows only).
        // Position p's base of residue r is base 2r + p; its P0-P2 use that base's t in the window, normalized by how many bases of that
        // position the window holds. A residue's pair products belong to the window of its position-1 base.
        private static double[] Windows(int residues, Func<int, double[]> descriptorAt)
        {
            int window = ZCurveGeneProfile.WindowOf(residues);
            int count = window == 0 ? 0 : 2 * residues / window;
            var result = new double[count * FeatureCount];
            var bases = new int[count * 2];
            for (int r = 0; r < residues; r++)
            {
                double[]? descriptor = null;
                for (int p = 0; p < 2; p++)
                {
                    int i = 2 * r + p, w = i / window;
                    if (w >= count) continue;
                    descriptor ??= descriptorAt(r);
                    double t = -1 + 2 * (i - w * window + 0.5) / window;
                    double p2 = (3 * t * t - 1) / 2;
                    int slot = w * FeatureCount + 9 * p;
                    for (int axis = 0; axis < 3; axis++)
                    {
                        double a = descriptor[3 * p + axis];
                        result[slot + axis] += a;
                        result[slot + 3 + axis] += a * t;
                        result[slot + 6 + axis] += a * p2;
                    }
                    bases[2 * w + p]++;
                    if (p == 0)
                        for (int pair = 0; pair < 9; pair++) result[w * FeatureCount + PairOffset + pair] += descriptor[6 + pair];
                }
            }
            for (int w = 0; w < count; w++)
                for (int f = 0; f < FeatureCount; f++)
                {
                    int position = f < PairOffset ? f / 9 : 0;
                    int order = f < PairOffset ? f % 9 / 3 : 0;
                    result[w * FeatureCount + f] *= Math.Sqrt(2 * order + 1) / bases[2 * w + position];
                }
            return result;
        }

        private static double[] Descriptor((double X, double Y, double Z) first, (double X, double Y, double Z) second)
        {
            double[] a = [first.X, first.Y, first.Z], b = [second.X, second.Y, second.Z];
            var descriptor = new double[descriptorLength];
            for (int i = 0; i < 3; i++) (descriptor[i], descriptor[3 + i]) = (a[i], b[i]);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++)
                    descriptor[6 + 3 * i + j] = a[i] * b[j];
            return descriptor;
        }

        // Per amino acid letter, the usage-weighted mean of its synonymous codons' 15 terms (as ZCurveGeneProfile.ExpectedAxes weights).
        private static double[]?[] SynonymTable(long[]? codonUsage, string geneticCode)
        {
            var table = new double[]?[26];
            foreach (var codons in Enumerable.Range(0, 64).Where(c => geneticCode[c] != '*').GroupBy(c => geneticCode[c]))
            {
                long total = codonUsage is null ? 0 : codons.Sum(c => codonUsage[c]);
                int synonyms = codons.Count();
                var expected = new double[descriptorLength];
                foreach (int codon in codons)
                {
                    double weight = total > 0 ? codonUsage![codon] / (double)total : 1.0 / synonyms;
                    var descriptor = Descriptor(ZCurveGeneProfile.Axes(codonBases[codon / 16]), ZCurveGeneProfile.Axes(codonBases[codon / 4 % 4]));
                    for (int i = 0; i < descriptorLength; i++) expected[i] += weight * descriptor[i];
                }
                table[codons.Key - 'A'] = expected;
            }
            return table;
        }
    }
}
