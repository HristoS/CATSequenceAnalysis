using System.Diagnostics;
using System.Runtime.CompilerServices;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    using P = ProteinBackTranslationFeasibility;

    // W3d, speed half (2026-11-24): how fast each stored form of the 27-number windows is scored, single thread, warm, as one
    // ProteinSearch worker scores: W3's 300 test queries against every gene their length rule admits, keeping a top 50 per query.
    //  S1  float16 x 27, feature-major (ZCGP's layout), decoded through a 65,536-entry table, weights multiplied: W3b as it stands.
    //  S2  weights folded in, float32 x 27 padded to 32, window-major, Vector256 (4 loads per window).
    //  S3  int8, window-major, 16 or 32 bytes per window, AVX2 sign-extend + MultiplyAddAdjacent (PCA-12 + Hadamard 16, and C x 27).
    //  S4  S3 at 16 bytes with an exact early stop: a gene is dropped once its partial distance sum can no longer beat the 50th best.
    // Each vector scorer is checked against a scalar scorer over the same values (top 50 per query, largest score difference).
    // Rule fixed before the run: a vector scorer is adopted for W3b if it is >= 2x faster than S1 with the same top 50 as its scalar
    // reference on every test query. Run in Release: dotnet test SequenceAnaliseTests -c Release -- 'NUnit.Where=test =~ /CodonScoringSpeed/'.
    // Writes ProteinCodonScoringSpeed.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int speedTop = 50, speedRepetitions = 3;
        private static readonly double[] halfTable = Enumerable.Range(0, 1 << 16).Select(bits => (double)BitConverter.UInt16BitsToHalf((ushort)bits)).ToArray();

        // One stored form: every gene's values in one array (start per gene), and the queries in the same form.
        private sealed record SpeedForm(string Name, int BytesPerWindow, int[] Start, Array Genes, Array[] Queries);

        [Test]
        public void CodonScoringSpeed()
        {
            var corpus = LoadCorpus();
            var pool = corpus.Pool;
            var trainingGenomes = corpus.TrainQueries.Select(q => pool[q].Genome).ToHashSet();
            var trainingGenes = pool.Where(g => trainingGenomes.Contains(g.Genome)).ToList();
            var codonWeights = InverseVariance(trainingGenes.Select(g => g.Codon), codonFeatures);
            var transforms = FitTransforms(trainingGenes, codonWeights);
            var arms = CompressionArms(transforms);
            var narrow = arms.Single(a => a.Name == "PCA-12 + Hadamard 16, int8");
            var wide = arms.Single(a => a.Name == "C whitened, int8 x 27");
            foreach (var arm in new[] { narrow, wide })
            {
                var values = trainingGenes.SelectMany(g => Project(g.Codon, transforms, arm.Rows)).Select(Math.Abs).ToArray();
                Array.Sort(values);
                arm.Step = values[(int)(0.999 * (values.Length - 1))] / 127;
            }

            var queries = corpus.TestQueries;
            var candidates = queries.Select(q => SameLengthRule(pool, pool[q]).ToArray()).ToArray();
            var windowsOf = pool.Select(g => g.Codon.Length / codonFeatures).ToArray();
            var start = new int[pool.Count];
            for (int g = 1; g < pool.Count; g++) start[g] = start[g - 1] + windowsOf[g - 1];
            int totalWindows = start[^1] + windowsOf[^1];

            // S1: float16 bits, feature-major per gene (block f holds the gene's windows), as a ZCGP row lays them out.
            var halfBits = new ushort[totalWindows * codonFeatures];
            for (int g = 0; g < pool.Count; g++)
                for (int f = 0; f < codonFeatures; f++)
                    for (int w = 0; w < windowsOf[g]; w++)
                        halfBits[start[g] * codonFeatures + f * windowsOf[g] + w] = BitConverter.HalfToUInt16Bits((Half)pool[g].Codon[w * codonFeatures + f]);
            // S2: whitened, centred float32, 32 per window.
            var floats = new float[totalWindows * 32];
            var identity = arms.Single(a => a.Name == "C whitened, float16 x 27");
            for (int g = 0; g < pool.Count; g++)
                Pad(Encode(pool[g].Codon, transforms, identity, stored: true), codonFeatures, 32).CopyTo(floats, start[g] * 32);
            // S3: int8, 16 and 32 per window.
            var bytes16 = new sbyte[totalWindows * 16];
            var bytes32 = new sbyte[totalWindows * 32];
            for (int g = 0; g < pool.Count; g++)
            {
                Pad(Encode(pool[g].Codon, transforms, narrow, stored: true), 16, 16).Select(v => (sbyte)v).ToArray().CopyTo(bytes16, start[g] * 16);
                Pad(Encode(pool[g].Codon, transforms, wide, stored: true), codonFeatures, 32).Select(v => (sbyte)v).ToArray().CopyTo(bytes32, start[g] * 32);
            }
            var queryFloats = queries.Select(q => Pad(Encode(pool[q].CodonQuery, transforms, identity, stored: false), codonFeatures, 32)).ToArray();
            var query16 = queries.Select(q => Pad(Encode(pool[q].CodonQuery, transforms, narrow, stored: false), 16, 16).Select(v => (sbyte)v).ToArray()).ToArray();
            var query32 = queries.Select(q => Pad(Encode(pool[q].CodonQuery, transforms, wide, stored: false), codonFeatures, 32).Select(v => (sbyte)v).ToArray()).ToArray();

            // Scorers: (query index, gene, top-50 bound as the largest distance sum still kept, or +inf) -> distance sum, or NaN if dropped.
            var scorers = new (string Name, int Bytes, Func<int, int, double, double> Sum, string Reference)[]
            {
                ("S1 float16 x 27, feature-major, scalar", 2 * codonFeatures, (n, g, _) =>
                {
                    var query = pool[queries[n]].CodonQuery;
                    int count = Math.Min(query.Length / codonFeatures, windowsOf[g]), block = start[g] * codonFeatures;
                    double sum = 0;
                    for (int w = 0; w < count; w++)
                    {
                        double squared = 0;
                        for (int f = 0; f < codonFeatures; f++)
                        {
                            double d = query[w * codonFeatures + f] - halfTable[halfBits[block + f * windowsOf[g] + w]];
                            squared += codonWeights[f] * d * d;
                        }
                        sum += Math.Sqrt(squared);
                    }
                    return sum;
                }, ""),
                ("S2 float32 x 32, window-major, Vector256", 4 * 32, (n, g, _) => SumFloat(queryFloats[n], floats, start[g], Math.Min(queryFloats[n].Length / 32, windowsOf[g]), vector: true), "S2 scalar"),
                ("S2 scalar", 4 * 32, (n, g, _) => SumFloat(queryFloats[n], floats, start[g], Math.Min(queryFloats[n].Length / 32, windowsOf[g]), vector: false), ""),
                ("S3 int8 x 16, window-major, AVX2", 16, (n, g, _) => SumInt8(query16[n], bytes16, start[g], Math.Min(query16[n].Length / 16, windowsOf[g]), 16, double.PositiveInfinity, vector: true), "S3 int8 x 16 scalar"),
                ("S3 int8 x 16 scalar", 16, (n, g, _) => SumInt8(query16[n], bytes16, start[g], Math.Min(query16[n].Length / 16, windowsOf[g]), 16, double.PositiveInfinity, vector: false), ""),
                ("S3 int8 x 32, window-major, AVX2", 32, (n, g, _) => SumInt8(query32[n], bytes32, start[g], Math.Min(query32[n].Length / 32, windowsOf[g]), 32, double.PositiveInfinity, vector: true), "S3 int8 x 32 scalar"),
                ("S3 int8 x 32 scalar", 32, (n, g, _) => SumInt8(query32[n], bytes32, start[g], Math.Min(query32[n].Length / 32, windowsOf[g]), 32, double.PositiveInfinity, vector: false), ""),
                ("S4 int8 x 16, AVX2, early stop", 16, (n, g, bound) => SumInt8(query16[n], bytes16, start[g], Math.Min(query16[n].Length / 16, windowsOf[g]), 16, bound, vector: true), "S3 int8 x 16 scalar"),
            };

            // S1 scores equal CodonScore's (same values, same order of operations), so the timing measures the real formula.
            for (int n = 0; n < queries.Count; n++)
                foreach (int g in candidates[n].Take(200))
                    if (CodonScore(pool[queries[n]].CodonQuery, pool[g].Codon, codonFeatures, codonWeights) is double expected)
                    {
                        int count = Math.Min(pool[queries[n]].CodonQuery.Length / codonFeatures, windowsOf[g]);
                        Assert.That(1 - scorers[0].Sum(n, g, double.PositiveInfinity) / count, Is.EqualTo(expected).Within(1e-12), "S1 vs CodonScore");
                    }

            var lines = new List<string> { $"Scorer,Bytes per window,Gene-windows scored,Best of {speedRepetitions} ms,ns per gene-window,Speed-up vs S1,Windows computed,Queries whose top 50 differs from its reference,Largest score difference" };
            var tops = new Dictionary<string, List<(int Gene, double Score)>[]>();
            double s1Nanoseconds = double.NaN;
            var timings = new List<(string Name, int Bytes, string Reference, long Windows, double Best, double Nanoseconds, long Computed)>();
            foreach (var scorer in scorers)
            {
                long windows = 0, computed = 0;
                List<(int Gene, double Score)>[] Run(bool count)
                {
                    var result = new List<(int Gene, double Score)>[queries.Count];
                    for (int n = 0; n < queries.Count; n++)
                    {
                        var kept = new PriorityQueue<int, double>(speedTop + 1);
                        int queryWindows = pool[queries[n]].CodonQuery.Length / codonFeatures;
                        var scores = new Dictionary<int, double>();
                        foreach (int g in candidates[n])
                        {
                            int c = Math.Min(queryWindows, windowsOf[g]);
                            if (c == 0) continue;
                            double bound = kept.Count < speedTop ? double.PositiveInfinity : (1 - scores[kept.Peek()]) * c;
                            double sum = scorer.Sum(n, g, bound);
                            if (count) windows += c;
                            if (double.IsNaN(sum)) continue;
                            double score = 1 - sum / c;
                            if (kept.Count < speedTop) { kept.Enqueue(g, score); scores[g] = score; }
                            else if (score > scores[kept.Peek()]) { scores.Remove(kept.Dequeue()); kept.Enqueue(g, score); scores[g] = score; }
                        }
                        result[n] = scores.OrderByDescending(s => s.Value).ThenBy(s => s.Key).Select(s => (s.Key, s.Value)).ToList();
                    }
                    return result;
                }
                (countingWindows, computedWindows) = (true, 0);
                tops[scorer.Name] = Run(count: true);
                (countingWindows, computed) = (false, computedWindows);
                var times = new List<double>();
                for (int r = 0; r < speedRepetitions; r++)
                {
                    var watch = Stopwatch.StartNew();
                    Run(count: false);
                    times.Add(watch.Elapsed.TotalMilliseconds);
                }
                double best = times.Min(), nanoseconds = best * 1e6 / windows;
                if (double.IsNaN(s1Nanoseconds)) s1Nanoseconds = nanoseconds;
                timings.Add((scorer.Name, scorer.Bytes, scorer.Reference, windows, best, nanoseconds, computed));
                TestContext.Out.WriteLine($"{scorer.Name}: {nanoseconds:F2} ns per gene-window");
            }

            // Each scorer against its scalar reference, once every scorer has run.
            foreach (var (name, bytes, referenceName, windows, best, nanoseconds, computed) in timings)
            {
                string differs = "", largest = "";
                if (referenceName != "")
                {
                    var reference = tops[referenceName];
                    differs = Enumerable.Range(0, queries.Count).Count(n => !tops[name][n].Select(h => h.Gene).ToHashSet().SetEquals(reference[n].Select(h => h.Gene))).ToString();
                    largest = Enumerable.Range(0, queries.Count).SelectMany(n => tops[name][n].Join(reference[n], a => a.Gene, b => b.Gene, (a, b) => Math.Abs(a.Score - b.Score)))
                        .DefaultIfEmpty(0).Max().ToString("G3", System.Globalization.CultureInfo.InvariantCulture);
                }
                lines.Add(string.Join(",", name, bytes, windows, Format(best), Format(nanoseconds), Format(s1Nanoseconds / nanoseconds),
                    name.StartsWith("S4", StringComparison.Ordinal) ? Format(computed / (double)windows) : "", differs, largest));
                TestContext.Out.WriteLine(lines[^1]);
            }
            lines.Add($"AVX2,{Avx2.IsSupported}");
            File.WriteAllLines("ProteinCodonScoringSpeed.csv", lines);
        }

        // W3b phase 1: the library's ZCurveCodonProfile.ScoreRow against today's ZCurveGeneProfile.ScoreRow on the same stored rows, as one
        // ProteinSearch worker runs them: 10 bundled bacteria, one row per genome with all its genes, 100 protein queries each scored against
        // every gene its length rule admits. Single thread, Release, best of 3. Prints ns per gene-window and the row bytes of each layer.
        [Test]
        public void LibraryScoreRowSpeed()
        {
            var files = P.Corpus().Where(c => c.Group == "Bacteria").Select(c => c.FileName).Take(10).ToList();
            var classicRows = new List<byte[]>();
            var codonRows = new List<byte[]>();
            var proteins = new List<string>();
            var random = new Random(seed);
            foreach (var file in files)
            {
                var sequence = FastaReader.ReadPrimaryRecord(GenomeCatalog.PathTo(file)).Sequence;
                var genes = GeneLevelSignatureBenchmark.CallGenes(sequence, P.standardCode, 3 * minResidues)
                    .Where(g => !ZCurveGeneProfile.Translate(g).Contains('*')).ToList();
                var coding = genes.Select((g, i) => (0, 10_000 * i, 10_000 * i + g.Length, false, ZCurveGeneProfile.NoFamily, g)).ToList();
                classicRows.Add(ZCurveGeneProfile.FromCodingSequences(coding).ToBinary());
                codonRows.Add(ZCurveCodonProfile.FromCodingSequences(coding).ToBinary());
                proteins.AddRange(genes.OrderBy(_ => random.Next()).Take(10).Select(g => ZCurveGeneProfile.Translate(g)));
            }

            static Func<ZCurveGeneProfile.Gene, bool> Rule(int residues) => residues >= ZCurveGeneProfile.LongResidues
                ? g => g.Residues >= ZCurveGeneProfile.LongResidues
                : g => g.Residues < ZCurveGeneProfile.LongResidues && Math.Abs(g.Residues - residues) <= 0.1 * residues;
            var scratch = new ZCurveGeneProfile.Gene[classicRows.Max(r => ZCurveGeneProfile.GeneCountOf(r))];
            (double Best, long Windows) Time(Action<byte[], string, Func<ZCurveGeneProfile.Gene, bool>, Action<ZCurveGeneProfile.Gene, double>> score, List<byte[]> rows)
            {
                long windows = 0;
                double sink = 0;
                var times = new List<double>();
                for (int r = 0; r <= speedRepetitions; r++)
                {
                    var watch = Stopwatch.StartNew();
                    foreach (var protein in proteins)
                    {
                        var rule = Rule(protein.Length);
                        int queryWindows = 2 * protein.Length / Math.Max(1, ZCurveGeneProfile.WindowOf(protein.Length));
                        foreach (var row in rows)
                            score(row, protein, rule, (g, s) => { sink += s; if (r == 0) windows += Math.Min(queryWindows, g.WindowCount); });
                    }
                    if (r > 0) times.Add(watch.Elapsed.TotalMilliseconds);
                }
                GC.KeepAlive(sink);
                return (times.Min(), windows);
            }

            var classicQueries = proteins.ToDictionary(p => p, p => ZCurveGeneProfile.QueryFromProtein(p));
            var codonQueries = proteins.ToDictionary(p => p, p => ZCurveCodonProfile.QueryFromProtein(p));
            var classic = Time((row, p, rule, hit) => ZCurveGeneProfile.ScoreRow(row, classicQueries[p], scratch, rule, hit), classicRows);
            var codon = Time((row, p, rule, hit) => ZCurveCodonProfile.ScoreRow(row, codonQueries[p], scratch, rule, hit), codonRows);
            TestContext.Out.WriteLine($"{proteins.Count} queries over {classicRows.Count} rows, {classic.Windows:N0} gene-windows scored per pass; AVX2 {Avx2.IsSupported}");
            TestContext.Out.WriteLine($"classic 9 x float16: {classic.Best:F1} ms, {classic.Best * 1e6 / classic.Windows:F2} ns per gene-window, rows {classicRows.Sum(r => r.Length):N0} bytes");
            TestContext.Out.WriteLine($"codon 27 x int8:     {codon.Best:F1} ms, {codon.Best * 1e6 / codon.Windows:F2} ns per gene-window, rows {codonRows.Sum(r => r.Length):N0} bytes");
        }

        // The windows SumInt8 actually computed, counted only in the untimed pass (single-threaded by design).
        private static bool countingWindows;
        private static long computedWindows;

        private static float[] Pad(float[] values, int width, int padded)
        {
            int windows = values.Length / width;
            var result = new float[windows * padded];
            for (int w = 0; w < windows; w++) Array.Copy(values, w * width, result, w * padded, width);
            return result;
        }

        private static double SumFloat(float[] query, float[] genes, int geneStart, int count, bool vector)
        {
            double sum = 0;
            ref float q = ref query[0];
            ref float g = ref genes[geneStart * 32];
            for (int w = 0; w < count; w++)
            {
                float squared = 0;
                if (vector && Vector256.IsHardwareAccelerated)
                {
                    var acc = Vector256<float>.Zero;
                    for (int b = 0; b < 32; b += 8)
                    {
                        var d = Vector256.LoadUnsafe(ref q, (nuint)(w * 32 + b)) - Vector256.LoadUnsafe(ref g, (nuint)(w * 32 + b));
                        acc += d * d;
                    }
                    squared = Vector256.Sum(acc);
                }
                else
                    for (int f = 0; f < 32; f++)
                    {
                        float d = Unsafe.Add(ref q, w * 32 + f) - Unsafe.Add(ref g, w * 32 + f);
                        squared += d * d;
                    }
                sum += Math.Sqrt(squared);
            }
            return sum;
        }

        // Distance sum over int8 windows of `width` (16 or 32); NaN once the partial sum passes `bound` (S4's exact early stop).
        private static double SumInt8(sbyte[] query, sbyte[] genes, int geneStart, int count, int width, double bound, bool vector)
        {
            double sum = 0;
            ref sbyte q = ref query[0];
            ref sbyte g = ref genes[geneStart * width];
            for (int w = 0; w < count; w++)
            {
                int squared = 0;
                if (vector && Avx2.IsSupported)
                {
                    for (int b = 0; b < width; b += 16)
                    {
                        var d = Avx2.ConvertToVector256Int16(Vector128.LoadUnsafe(ref q, (nuint)(w * width + b))) -
                            Avx2.ConvertToVector256Int16(Vector128.LoadUnsafe(ref g, (nuint)(w * width + b)));
                        squared += Vector256.Sum(Avx2.MultiplyAddAdjacent(d, d));
                    }
                }
                else
                    for (int f = 0; f < width; f++)
                    {
                        int d = Unsafe.Add(ref q, w * width + f) - Unsafe.Add(ref g, w * width + f);
                        squared += d * d;
                    }
                sum += Math.Sqrt(squared);
                if (countingWindows) computedWindows++;
                if (sum > bound) return double.NaN;
            }
            return sum;
        }
    }
}
