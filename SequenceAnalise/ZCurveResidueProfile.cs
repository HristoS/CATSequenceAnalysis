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
    /// The gene layout L41 (2026-12-16): <see cref="ZCurveCodonProfile"/>'s 27 numbers per window, unchanged and first, then 14 numbers of
    /// the protein the gene encodes. Same genes, same window rule, same gene list.
    /// <list type="bullet">
    /// <item>27-38: the shares of four residue groups, LVIMC / AGSTP / FYW / EDNQ, as P0, P1, P2 (27 + 4 * order + group). These are
    /// Murphy, Wallqvist and Levy's (2000) 4-letter alphabet with its charged and polar group split into EDNQ and KRH. KRH's share isn't
    /// stored, because the five shares sum to 1. A residue counts half at each of its two positions-1-and-2 bases.</item>
    /// <item>39, 40: the hydrophobic moment (Eisenberg et al. 1982) at 100 degrees per residue (an alpha helix) and at 180 (a beta strand),
    /// of the 11 residues centred on each residue, fewer at the ends. Kyte-Doolittle values minus the segment's mean, so composition is
    /// left out. Averaged over the residues whose position-1 base lies in the window.</item>
    /// </list>
    /// Homolog top-1 across genera +8.3 points over the 27 alone on 64 genomes no choice was made on (results/README.md section 2,
    /// JointDrop), with exact top-1 unchanged. Leaving out any group, alone or together, lost on at least one corpus.
    ///
    /// Stored mixed (2026-12-17, the author's choice for phase 5): the 27 as <see cref="ZCurveCodonProfile"/> stores them, int8 at
    /// <see cref="CodonStep"/>, byte for byte, so whatever reads the 27 reads them unchanged; the 14 at 4 bits, rounded to steps of
    /// <see cref="ResidueStep"/> and clipped at +-<see cref="ResidueLevels"/> (2.52 sd). BitDepth (results/README.md section 2) measured this
    /// layout +1.0 / +0.2 points of homolog top-1 against int8 throughout on two unseen corpora. Every number is first whitened (times
    /// <see cref="Scale"/>) and centred (minus <see cref="Mean"/>). A window is <see cref="WindowBytes"/> bytes: the 27 int8, then the 14
    /// levels + 8 as nibbles, number 27 + i in byte 27 + i / 2, low nibble first. A query is <see cref="QueryStride"/> levels per window:
    /// the 27 in lanes 0-26, the 14 in lanes 32-45, the rest zero. The distance per window is the root of CodonStep^2 times the 27's integer
    /// sum of squared differences plus ResidueStep^2 times the 14's, so the AVX2 and scalar paths agree to the last bit. The 4-bit layout
    /// of 2026-12-16 (versions 6 and 7, every number at 4 bits) is read only by <see cref="FromCodonAndLegacy"/>, to convert its rows.
    /// </summary>
    public sealed class ZCurveResidueProfile
    {
        public const int CodonCount = ZCurveCodonProfile.FeatureCount;
        public const int ShareCount = 4;
        public const int ResidueCount = 3 * ShareCount + 2;
        public const int FeatureCount = CodonCount + ResidueCount;
        public const int WindowBytes = CodonCount + ResidueCount / 2;
        public const int QueryStride = 48;
        public const int ResidueLane = 32;
        public const int HelixOffset = CodonCount + 3 * ShareCount;
        public const double CodonStep = ZCurveCodonProfile.Step;
        public const int CodonLevels = 127;
        /// <summary>One 4-bit level of the 14 in whitened units, near the best 16-level uniform quantizer for a normal number (BitDepth).</summary>
        public const double ResidueStep = 0.36;
        public const int ResidueLevels = 7;

        private const ushort singleSequenceVersion = 8;
        private const ushort splicedVersion = 9;
        private const ushort legacySingleSequenceVersion = 6;
        private const ushort legacySplicedVersion = 7;
        private const int legacyWindowBytes = (FeatureCount + 1) / 2;
        private const int nibbleOffset = 8;
        // The 14 nibble bytes sit at 27-33; a 16-byte load from 18 ends at the window's last byte, and a 9-byte shift brings them to lane 0.
        private const int nibbleLoad = WindowBytes - 16;
        private const double codonWeight = CodonStep * CodonStep;
        private const double residueWeight = ResidueStep * ResidueStep;
        private const int segmentHalf = 5;
        private const string hydropathyOrder = "ARNDCQEGHILKMFPSTWYV";

        // The groups; the last (KRH) is counted in each window's total but not stored.
        private static readonly string[] groups = ["LVIMC", "AGSTP", "FYW", "EDNQ", "KRH"];
        // Kyte and Doolittle 1982, in hydropathyOrder.
        private static readonly double[] kyteDoolittle = [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2];
        private static readonly double[] periods = [100 * Math.PI / 180, Math.PI];

        /// <summary>
        /// The whitening factor of each number, 1 / its standard deviation over gene windows: the codon profile's 27, then the 14.
        /// The 14 were fitted on 2026-12-16 (L41 phase 2, scripts/platform-checks/residue_constants_fit.cs) on the codon constants' own
        /// catalogue sample (seed 20261125: 300 BV-BRC sources with a gene layer, 200 viruses, 94 bacteria, 5 archaea, 1 plasmid, and 1
        /// NCBI eukaryote; 448,465 genes, 2,181,081 windows). They differ from the provisional fit on confirm64 by at most 2.3% in scale
        /// and 0.045 sd in mean. At <see cref="ResidueStep"/> 3.06% of all 41 numbers' values sat at the top level. Changing them means
        /// re-encoding the layer; the first 27 are the codon profile's and must stay equal to them.
        /// </summary>
        public static readonly IReadOnlyList<double> Scale = Array.AsReadOnly<double>(
        [
            .. ZCurveCodonProfile.Scale,
            12.3262, 9.7553, 19.5691, 12.9652, 14.5262, 13.0005, 23.4817, 16.2683, 14.6494, 13.4214, 23.9068, 16.7515, 5.2417, 4.6350,
        ]);

        /// <summary>The mean of each whitened number over the same windows (<see cref="Scale"/> times the raw mean).</summary>
        public static readonly IReadOnlyList<double> Mean = Array.AsReadOnly<double>(
        [
            .. ZCurveCodonProfile.Mean,
            3.2556, 3.3673, 1.5166, 2.3769, -0.1057, 0.0240, 0.0215, 0.0424, 0.0798, -0.0428, -0.0275, -0.0317, 4.5281, 3.2975,
        ]);

        private static readonly double[] scale = Scale.ToArray();
        private static readonly double[] mean = Mean.ToArray();
        // The 27 int8 lanes of a 32-byte load (the 5 after them are nibble bytes) and the 14 unpacked nibble lanes of 16.
        private static readonly Vector256<sbyte> codonLanes = Vector256.Create(Enumerable.Range(0, 32).Select(i => i < CodonCount ? (sbyte)-1 : (sbyte)0).ToArray());
        private static readonly Vector128<sbyte> residueLanes = Vector128.Create(Enumerable.Range(0, 16).Select(i => i < ResidueCount ? (sbyte)-1 : (sbyte)0).ToArray());
        private static readonly int[] groupOfLetter = Enumerable.Range(0, 26).Select(l => Array.FindIndex(groups, g => g.Contains((char)('A' + l)))).ToArray();

        private readonly ZCurveGeneProfile.Gene[] genes;
        // Window-major, WindowBytes per window (27 int8, then 14 packed nibbles), every gene's windows in gene order.
        private readonly byte[] values;

        public IReadOnlyList<ZCurveGeneProfile.Gene> Genes => genes;

        public int WindowCount => values.Length / WindowBytes;

        /// <summary>The ZCGP version <see cref="ToBinary"/> writes: 8 while every gene is one unspliced stretch of the record, else 9.</summary>
        public int BinaryFormatVersion => genes.Any(g => g.Chromosome != 0 || g.Introns != 0) ? splicedVersion : singleSequenceVersion;

        private ZCurveResidueProfile(ZCurveGeneProfile.Gene[] genes, byte[] values)
        {
            this.genes = genes;
            this.values = values;
        }

        /// <summary>As <see cref="ZCurveCodonProfile.FromRecord"/>: every coding sequence of one record of at least 50 aa, in order of start.</summary>
        public static ZCurveResidueProfile FromRecord(string record, IEnumerable<(int Start, int End, bool Reverse, int Family)> codingSequences,
            string geneticCode = ZCurveGeneProfile.standardCode) =>
            FromCodingSequences(codingSequences.Select(c => (0, c.Start, c.End, c.Reverse, c.Family,
                ZCurveGeneProfile.CodingSequence(record, c.Start, c.End, c.Reverse))), geneticCode);

        /// <summary>As <see cref="ZCurveCodonProfile.FromCodingSequences"/>: genes in coding orientation and spliced, with where each lies.</summary>
        public static ZCurveResidueProfile FromCodingSequences(
            IEnumerable<(int Chromosome, int Start, int End, bool Reverse, int Family, string Gene)> codingSequences,
            string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var parts = new List<(ZCurveGeneProfile.Gene Gene, byte[] Values)>();
            foreach (var (chromosome, start, end, reverse, family, gene) in codingSequences.OrderBy(c => c.Chromosome).ThenBy(c => c.Start))
            {
                int introns = end - start - gene.Length;
                if (chromosome < 0 || introns < 0) throw new ArgumentException($"A coding sequence of {gene.Length} bp can't lie on [{start}, {end}).");
                int residues = ZCurveGeneProfile.Residues(gene, geneticCode);
                if (residues < ZCurveGeneProfile.MinResidues) continue;
                var stored = Pack(Quantize(FeaturesFromGene(gene, geneticCode), FeatureCount));
                parts.Add((new ZCurveGeneProfile.Gene(start, end, reverse, family, 0, stored.Length / WindowBytes, residues, chromosome, introns), stored));
            }
            return Build(parts);
        }

        /// <summary>
        /// The mixed rows of a record from what the two older layers store, with no DNA: the 27 int8 bytes of <paramref name="codon"/> and
        /// the 14 4-bit levels of <paramref name="legacy"/>, a row of the 4-bit layout of 2026-12-16 (ZCGP version 6 or 7) with the same
        /// genes in the same order. The result equals <see cref="FromCodingSequences"/> on the genes' DNA byte for byte, since both layers
        /// were encoded from it with these constants.
        /// </summary>
        public static ZCurveResidueProfile FromCodonAndLegacy(ZCurveCodonProfile codon, ReadOnlySpan<byte> legacy)
        {
            var version = BinaryPrimitives.ReadUInt16LittleEndian(legacy[4..]);
            if (version != legacySingleSequenceVersion && version != legacySplicedVersion)
                throw new FormatException($"Not a 4-bit residue row: ZCGP version {version}.");
            var genes = new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(legacy)];
            var (offset, n) = ZCurveGeneProfile.ReadGeneList(legacy, genes, version == legacySplicedVersion);
            if (legacy.Length != offset + (long)legacyWindowBytes * n) throw new FormatException("ZCGP header does not match the payload length.");
            if (!genes.AsSpan().SequenceEqual(codon.Genes.ToArray())) throw new InvalidDataException("The 4-bit row's genes aren't the codon row's.");
            var codonBytes = codon.StoredBytes();
            var values = new byte[n * WindowBytes];
            for (int w = 0; w < n; w++)
            {
                codonBytes.Slice(w * CodonCount, CodonCount).CopyTo(values.AsSpan(w * WindowBytes));
                var old = legacy.Slice(offset + w * legacyWindowBytes, legacyWindowBytes);
                for (int i = 0; i < ResidueCount; i++)
                {
                    int f = CodonCount + i;
                    int nibble = (f & 1) == 0 ? old[f >> 1] & 0x0F : old[f >> 1] >> 4;
                    values[w * WindowBytes + CodonCount + i / 2] |= (byte)(nibble << 4 * (i & 1));
                }
            }
            return new ZCurveResidueProfile(genes, values);
        }

        // Levels (FeatureCount per window) as WindowBytes per window: the 27 as int8 bytes, then the 14 as nibbles.
        private static byte[] Pack(sbyte[] levels)
        {
            int count = levels.Length / FeatureCount;
            var packed = new byte[count * WindowBytes];
            for (int w = 0; w < count; w++)
            {
                for (int f = 0; f < CodonCount; f++) packed[w * WindowBytes + f] = (byte)levels[w * FeatureCount + f];
                for (int i = 0; i < ResidueCount; i++)
                    packed[w * WindowBytes + CodonCount + i / 2] |= (byte)((levels[w * FeatureCount + CodonCount + i] + nibbleOffset) << 4 * (i & 1));
            }
            return packed;
        }

        // Number f's level in a stored window: an int8 byte for the 27, a nibble for the 14.
        private static int LevelAt(ReadOnlySpan<byte> window, int f)
        {
            if (f < CodonCount) return (sbyte)window[f];
            int i = f - CodonCount;
            byte b = window[CodonCount + i / 2];
            return ((i & 1) == 0 ? b & 0x0F : b >> 4) - nibbleOffset;
        }

        /// <summary>The genes at <paramref name="indices"/> (a storage bucket), with their windows, kept in order of start.</summary>
        public ZCurveResidueProfile Select(IEnumerable<int> indices) =>
            Build(indices.Order().Select(g => (genes[g], StoredOf(g))).ToList());

        /// <summary>The genes of several profiles of one record (its storage buckets) as one profile, in order of chromosome, then start.</summary>
        public static ZCurveResidueProfile Combine(IEnumerable<ZCurveResidueProfile> parts) =>
            Build(parts.SelectMany(p => Enumerable.Range(0, p.genes.Length).Select(g => (p.genes[g], p.StoredOf(g))))
                .OrderBy(g => g.Item1.Chromosome).ThenBy(g => g.Item1.Start).ToList());

        private static ZCurveResidueProfile Build(List<(ZCurveGeneProfile.Gene Gene, byte[] Values)> parts)
        {
            var genes = new ZCurveGeneProfile.Gene[parts.Count];
            var values = new byte[parts.Sum(p => p.Values.Length)];
            int first = 0;
            for (int g = 0; g < parts.Count; g++)
            {
                genes[g] = parts[g].Gene with { FirstWindow = first };
                parts[g].Values.CopyTo(values, first * WindowBytes);
                first += parts[g].Gene.WindowCount;
            }
            return new ZCurveResidueProfile(genes, values);
        }

        private byte[] StoredOf(int gene) =>
            values.AsSpan(genes[gene].FirstWindow * WindowBytes, genes[gene].WindowCount * WindowBytes).ToArray();

        /// <summary>
        /// The same genes as a <see cref="ZCurveCodonProfile"/>: its int8 bytes are this profile's 27, copied, so it equals the codon
        /// profile built from the same DNA byte for byte.
        /// </summary>
        public ZCurveCodonProfile ToCodonProfile()
        {
            var codon = new sbyte[WindowCount * CodonCount];
            for (int w = 0; w < WindowCount; w++)
                for (int f = 0; f < CodonCount; f++) codon[w * CodonCount + f] = (sbyte)values[w * WindowBytes + f];
            return ZCurveCodonProfile.FromStored(genes.ToArray(), codon);
        }

        /// <summary>A gene's 41 numbers per window before whitening and rounding, from its DNA in coding orientation.</summary>
        public static double[] FeaturesFromGene(string gene, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Joined(ZCurveCodonProfile.FeaturesFromGene(gene, geneticCode), ResidueFeatures(ZCurveGeneProfile.Translate(gene, geneticCode)));

        /// <summary>
        /// A protein's 41 numbers per window: the 27 as <see cref="ZCurveCodonProfile.FeaturesFromProtein"/> gives them (expected over
        /// synonymous codons), then the 14, which come from the residues themselves and need no expectation.
        /// </summary>
        public static double[] FeaturesFromProtein(string protein, long[]? codonUsage = null, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Joined(ZCurveCodonProfile.FeaturesFromProtein(protein, codonUsage, geneticCode), ResidueFeatures(protein));

        /// <summary>A gene's windows as a query (whitened, rounded to levels, <see cref="QueryStride"/> per window), from its DNA in coding orientation.</summary>
        public static sbyte[] QueryFromGene(string gene, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Quantize(FeaturesFromGene(gene, geneticCode), QueryStride);

        /// <summary>A protein's windows as a query (<see cref="FeaturesFromProtein"/>, whitened, rounded, <see cref="QueryStride"/> per window).</summary>
        public static sbyte[] QueryFromProtein(string protein, long[]? codonUsage = null, string geneticCode = ZCurveGeneProfile.standardCode) =>
            Quantize(FeaturesFromProtein(protein, codonUsage, geneticCode), QueryStride);

        /// <summary>Features already computed (<see cref="FeatureCount"/> per window) as a query.</summary>
        public static sbyte[] QueryFromFeatures(double[] features)
        {
            if (features.Length % FeatureCount != 0) throw new ArgumentException($"Features come {FeatureCount} per window.", nameof(features));
            return Quantize(features, QueryStride);
        }

        /// <summary>
        /// The 14 numbers per window of a protein of <paramref name="protein"/>.Length residues, cut as the codon profile cuts its windows.
        /// Letters outside the 20 amino acids count in no group and as hydropathy 0.
        /// </summary>
        public static double[] ResidueFeatures(string protein)
        {
            int residues = protein.Length;
            int window = ZCurveGeneProfile.WindowOf(residues);
            int count = window == 0 ? 0 : 2 * residues / window;
            var result = new double[count * ResidueCount];
            if (count == 0) return result;
            var counted = new double[count];
            var centred = new int[count];
            var hydropathy = protein.Select(c => hydropathyOrder.IndexOf(char.ToUpperInvariant(c)) is int i && i >= 0 ? kyteDoolittle[i] : 0).ToArray();
            for (int r = 0; r < residues; r++)
            {
                int letter = char.ToUpperInvariant(protein[r]) - 'A';
                int group = letter is >= 0 and < 26 ? groupOfLetter[letter] : -1;
                if (group >= 0)
                    for (int p = 0; p < 2; p++)
                    {
                        int i = 2 * r + p, w = i / window;
                        if (w >= count) continue;
                        counted[w] += 0.5;
                        if (group >= ShareCount) continue;
                        double t = -1 + 2 * (i - w * window + 0.5) / window;
                        int slot = w * ResidueCount + group;
                        result[slot] += 0.5;
                        result[slot + ShareCount] += 0.5 * t;
                        result[slot + 2 * ShareCount] += 0.5 * ((3 * t * t - 1) / 2);
                    }

                int home = 2 * r / window;
                if (home >= count) continue;
                int from = Math.Max(0, r - segmentHalf), to = Math.Min(residues, r + segmentHalf + 1);
                double segmentMean = 0;
                for (int j = from; j < to; j++) segmentMean += hydropathy[j];
                segmentMean /= to - from;
                for (int a = 0; a < periods.Length; a++)
                {
                    double re = 0, im = 0;
                    for (int j = from; j < to; j++)
                    {
                        re += (hydropathy[j] - segmentMean) * Math.Cos(periods[a] * j);
                        im += (hydropathy[j] - segmentMean) * Math.Sin(periods[a] * j);
                    }
                    result[home * ResidueCount + 3 * ShareCount + a] += Math.Sqrt(re * re + im * im) / (to - from);
                }
                centred[home]++;
            }
            for (int w = 0; w < count; w++)
            {
                for (int f = 0; f < 3 * ShareCount; f++)
                    result[w * ResidueCount + f] = counted[w] == 0 ? 0 : result[w * ResidueCount + f] * Math.Sqrt(2 * (f / ShareCount) + 1) / counted[w];
                for (int a = 0; a < periods.Length; a++)
                    result[w * ResidueCount + 3 * ShareCount + a] /= centred[w];
            }
            return result;
        }

        // The 27 and the 14 of each window, side by side.
        private static double[] Joined(double[] codon, double[] residue)
        {
            int count = codon.Length / CodonCount;
            if (residue.Length != count * ResidueCount) throw new InvalidOperationException("The codon and residue windows differ in number.");
            var joined = new double[count * FeatureCount];
            for (int w = 0; w < count; w++)
            {
                Array.Copy(codon, w * CodonCount, joined, w * FeatureCount, CodonCount);
                Array.Copy(residue, w * ResidueCount, joined, w * FeatureCount + CodonCount, ResidueCount);
            }
            return joined;
        }

        /// <summary>
        /// Gene <paramref name="gene"/>'s windows as stored, back in feature units: within half a step of the unrounded numbers (an int8
        /// step for the 27, a 4-bit one for the 14), except where a number was clipped.
        /// </summary>
        public double[] WindowsOf(int gene)
        {
            var (first, count) = (genes[gene].FirstWindow, genes[gene].WindowCount);
            var windows = new double[count * FeatureCount];
            for (int w = 0; w < count; w++)
            {
                var window = values.AsSpan((first + w) * WindowBytes, WindowBytes);
                for (int f = 0; f < FeatureCount; f++)
                    windows[w * FeatureCount + f] = (LevelAt(window, f) * StepOf(f) + mean[f]) / scale[f];
            }
            return windows;
        }

        /// <summary>The whitened step of number <paramref name="f"/>: <see cref="CodonStep"/> for the 27, <see cref="ResidueStep"/> for the 14.</summary>
        public static double StepOf(int f) => f < CodonCount ? CodonStep : ResidueStep;

        /// <summary>
        /// Where a stored row's windows begin, with <paramref name="genes"/> filled as <see cref="ScoreRow"/> fills it. A search that scores a
        /// row and then wants one gene's windows back (<see cref="ShiftedGeneScore"/>) reads this once per row instead of per gene.
        /// </summary>
        public static int PayloadOffsetOf(ReadOnlySpan<byte> bytes, Span<ZCurveGeneProfile.Gene> genes) => ReadGenes(bytes, genes).Offset;

        /// <summary>
        /// Stored windows (<see cref="WindowBytes"/> each, as a row holds them) as query-layout levels (<see cref="QueryStride"/> each): the
        /// same numbers, moved into the lanes a query uses, so a gene can be compared with a query by the same arithmetic either way.
        /// </summary>
        public static sbyte[] QueryFromStored(ReadOnlySpan<byte> windows)
        {
            var levels = new sbyte[windows.Length / WindowBytes * QueryStride];
            QueryFromStored(windows, levels);
            return levels;
        }

        /// <summary>The same into a buffer of at least <see cref="QueryStride"/> per window; the lanes no number uses are zeroed.</summary>
        public static void QueryFromStored(ReadOnlySpan<byte> windows, Span<sbyte> levels)
        {
            int count = windows.Length / WindowBytes;
            levels[..(count * QueryStride)].Clear();
            for (int w = 0; w < count; w++)
            {
                var window = windows.Slice(w * WindowBytes, WindowBytes);
                for (int f = 0; f < CodonCount; f++) levels[w * QueryStride + f] = (sbyte)window[f];
                for (int i = 0; i < ResidueCount; i++) levels[w * QueryStride + ResidueLane + i] = (sbyte)LevelAt(window, CodonCount + i);
            }
        }

        /// <summary>1 - the mean over the common windows of the Euclidean distance, in whitened units, between a query and gene <paramref name="gene"/>.</summary>
        public double Score(sbyte[] query, int gene)
        {
            int count = Math.Min(query.Length / QueryStride, genes[gene].WindowCount);
            if (count == 0) return double.NaN;
            return 1 - DistanceSum(query, values.AsSpan(genes[gene].FirstWindow * WindowBytes), count) / count;
        }

        /// <summary>
        /// Version 8: version 2's header and gene list (<see cref="ZCurveGeneProfile.ToBinary"/>), then windowCount * 34 bytes (27 int8, 7
        /// bytes of 4-bit levels), window-major. Version 9: version 3's spliced gene list, the same payload. Never any bases.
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
            values.CopyTo(span[(ZCurveGeneProfile.binaryHeaderSize + header.Count)..]);
            return bytes;
        }

        /// <summary>Inverse of <see cref="ToBinary"/>.</summary>
        public static ZCurveResidueProfile FromBinary(ReadOnlySpan<byte> bytes)
        {
            var genes = new ZCurveGeneProfile.Gene[ZCurveGeneProfile.GeneCountOf(bytes)];
            var (offset, n) = ReadGenes(bytes, genes);
            return new ZCurveResidueProfile(genes, bytes.Slice(offset, n * WindowBytes).ToArray());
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
                hit(gene, count == 0 ? double.NaN : 1 - DistanceSum(query, payload[(gene.FirstWindow * WindowBytes)..], count) / count);
            }
        }

        // The sum over `count` windows of the Euclidean distance in whitened units. Per window two integer sums of squared level
        // differences, the 27's and the 14's, weighted by their steps squared in one double expression, so the AVX2 path and the scalar one
        // agree exactly. AVX2: the 27 from one 32-byte load with the 5 nibble bytes after them masked, sign-extended to 16 bits; the 14 from
        // a 16-byte load ending at the window's last byte, shifted down 9 bytes and unpacked. Neither load reaches past the window.
        private static double DistanceSum(sbyte[] query, ReadOnlySpan<byte> stored, int count)
        {
            var nibble = Vector128.Create((byte)0x0F);
            var offset = Vector128.Create((sbyte)nibbleOffset);
            double sum = 0;
            for (int w = 0; w < count; w++)
            {
                var window = stored.Slice(w * WindowBytes, WindowBytes);
                var q = query.AsSpan(w * QueryStride, QueryStride);
                int codonSquared = 0, residueSquared = 0;
                if (Avx2.IsSupported)
                {
                    var gene = Vector256.Create(MemoryMarshal.Cast<byte, sbyte>(window[..32])) & codonLanes;
                    var asked = Vector256.Create((ReadOnlySpan<sbyte>)q[..32]);
                    var low = Avx2.ConvertToVector256Int16(asked.GetLower()) - Avx2.ConvertToVector256Int16(gene.GetLower());
                    var high = Avx2.ConvertToVector256Int16(asked.GetUpper()) - Avx2.ConvertToVector256Int16(gene.GetUpper());
                    codonSquared = Vector256.Sum(Avx2.MultiplyAddAdjacent(low, low) + Avx2.MultiplyAddAdjacent(high, high));

                    var packed = Sse2.ShiftRightLogical128BitLane(Vector128.Create(window[nibbleLoad..]), CodonCount - nibbleLoad);
                    var levels = (Sse2.UnpackLow(packed & nibble, Vector128.ShiftRightLogical(packed, 4) & nibble).AsSByte() - offset) & residueLanes;
                    var d = Avx2.ConvertToVector256Int16(Vector128.Create((ReadOnlySpan<sbyte>)q[ResidueLane..])) - Avx2.ConvertToVector256Int16(levels);
                    residueSquared = Vector256.Sum(Avx2.MultiplyAddAdjacent(d, d));
                }
                else
                {
                    for (int f = 0; f < CodonCount; f++)
                    {
                        int d = q[f] - (sbyte)window[f];
                        codonSquared += d * d;
                    }
                    for (int i = 0; i < ResidueCount; i++)
                    {
                        int d = q[ResidueLane + i] - LevelAt(window, CodonCount + i);
                        residueSquared += d * d;
                    }
                }
                sum += Math.Sqrt(codonWeight * codonSquared + residueWeight * residueSquared);
            }
            return sum;
        }

        private static (int Offset, int WindowCount) ReadGenes(ReadOnlySpan<byte> bytes, Span<ZCurveGeneProfile.Gene> genes)
        {
            var version = BinaryPrimitives.ReadUInt16LittleEndian(bytes[4..]);
            if (version != singleSequenceVersion && version != splicedVersion)
                throw new FormatException($"Unsupported ZCGP residue format version {version}.");
            var (offset, n) = ZCurveGeneProfile.ReadGeneList(bytes, genes, version == splicedVersion);
            if (bytes.Length != offset + (long)WindowBytes * n) throw new FormatException("ZCGP header does not match the payload length.");
            return (offset, n);
        }

        // Whitened, centred and rounded: the 27 to int8 steps exactly as ZCurveCodonProfile rounds them, the 14 to 4-bit steps. `stride`
        // per window: FeatureCount before packing; QueryStride for a query, the 14 then starting at ResidueLane, the rest zero.
        private static sbyte[] Quantize(double[] features, int stride)
        {
            int windows = features.Length / FeatureCount;
            int residueAt = stride == QueryStride ? ResidueLane : CodonCount;
            var result = new sbyte[windows * stride];
            for (int w = 0; w < windows; w++)
            {
                for (int f = 0; f < CodonCount; f++)
                    result[w * stride + f] = (sbyte)Math.Clamp(Math.Round((scale[f] * features[w * FeatureCount + f] - mean[f]) / CodonStep), -CodonLevels, CodonLevels);
                for (int i = 0; i < ResidueCount; i++)
                {
                    int f = CodonCount + i;
                    result[w * stride + residueAt + i] =
                        (sbyte)Math.Clamp(Math.Round((scale[f] * features[w * FeatureCount + f] - mean[f]) / ResidueStep), -ResidueLevels, ResidueLevels);
                }
            }
            return result;
        }
    }
}
