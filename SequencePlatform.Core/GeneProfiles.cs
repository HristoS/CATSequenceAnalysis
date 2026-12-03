using System.Security.Cryptography;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// Which stored gene profile: <see cref="Classic"/>, <see cref="ZCurveGeneProfile"/>'s 9 numbers per window in gene_profile (0017), or
    /// <see cref="Codon"/>, <see cref="ZCurveCodonProfile"/>'s 27 in gene_profile_codon (0026, W3b), which replaces it after the switch.
    /// </summary>
    public enum GeneLayer
    {
        Classic,
        Codon,
    }

    /// <summary>
    /// A record's gene profile (S7.S, migration 0017): <see cref="ZCurveGeneProfile.ToBinary"/> rows in gene_profile, one per length bucket
    /// (<see cref="BucketOf"/>), so a protein search reads only the buckets it compares with (<see cref="BucketsFor"/>). Before 0017 the
    /// whole profile was one profile_level row of method 'zcurve-cds'; 0018 removed the last of them.
    /// </summary>
    public static class GeneProfiles
    {
        public const int LongBucket = 0;
        private const string over = " over codon positions 1 and 2 in a window";

        /// <summary>The 9 window features in stored order (3 * order + axis), with what each measures.</summary>
        public static readonly IReadOnlyList<(string Name, string Meaning)> Features =
        [
            ("x mean", "purine (A, G) minus pyrimidine (C, T)" + over),
            ("y mean", "amino (A, C) minus keto (G, T)" + over),
            ("z mean", "strong (C, G) minus weak (A, T)" + over),
            ("x trend", "how x changes from the window's 5' end to its 3' end (Legendre P1, scaled)"),
            ("y trend", "how y changes from the window's 5' end to its 3' end (Legendre P1, scaled)"),
            ("z trend", "how z changes from the window's 5' end to its 3' end (Legendre P1, scaled)"),
            ("x curvature", "whether x bulges or dips in the window's middle (Legendre P2, scaled)"),
            ("y curvature", "whether y bulges or dips in the window's middle (Legendre P2, scaled)"),
            ("z curvature", "whether z bulges or dips in the window's middle (Legendre P2, scaled)"),
        ];

        /// <summary>
        /// The -(x + y) mean above which a bacterial or archaeal gene's profile is membrane-like (2026-11-22,
        /// scripts/platform-checks/gene_class_check.cs --transfer, results/README.md section 2): the best balanced accuracy for membrane
        /// against soluble genes over 736,651 genes of 1,000 bacteria labelled by family name (0.894). It holds in archaea (0.918) and in
        /// every third of bacterial GC (0.879-0.903), but marks 13% of soluble genes in GC-rich bacteria against 3% in GC-poor ones.
        /// </summary>
        public const double MembraneLikeCut = 0.038;

        /// <summary>
        /// The <see cref="HydropathyPeak"/> above which a virus gene is membrane-like (2026-11-23, gene_class_check.cs --transfer --live
        /// --peak): set on the same bacteria, it gives viruses AUC 0.898 and balanced accuracy 0.844 (genes named by their own names,
        /// membrane mostly holins), where the mean gave 0.640.
        /// </summary>
        public const double MembraneLikePeakCut = 0.168;

        /// <summary>
        /// The eukaryote membrane score's weights (2026-11-23, gene_class_check.cs --transfer --live --peak, arm 3, refitted on 220,376
        /// named genes of 96 NCBI eukaryotes): intercept, then the 9 window features averaged over the gene's windows
        /// (<see cref="Features"/> order), ln residues and <see cref="HydropathyPeak"/>. Membrane-like from 0. Held out by genome it
        /// reached balanced accuracy 0.869 (plants 0.861, animals 0.902), where one -(x + y) cut reached 0.843.
        /// </summary>
        private static readonly double[] eukaryoteMembraneWeights =
        [
            -7.8418721949496835, -12.85687249335593, -16.64457695432388, -2.7839683578536145, -4.775443037248389, -1.9453241543375637,
            -1.9896651686498772, 1.8862252857344113, 2.592405494052271, 1.1823139258183804, 1.1744764260448965, 3.8047062026757734,
        ];

        /// <summary>
        /// How a record's genes are judged membrane-like, by the record's kind, each the best rule its check found; null for kinds that
        /// weren't tested (plasmids and the rest). <c>Score</c> names what <see cref="MembraneScore"/> returns: "mean" (the mean -(x + y),
        /// <see cref="Hydropathy"/>), "peak" (<see cref="HydropathyPeak"/>) or "model" (the eukaryote weights).
        /// </summary>
        public static (string Score, double Cut)? MembraneRule(string kind) => kind switch
        {
            "bacterium" or "archaeon" => ("mean", MembraneLikeCut),
            "virus" => ("peak", MembraneLikePeakCut),
            "eukaryote" => ("model", 0),
            _ => null,
        };

        /// <summary>The gene's score under <see cref="MembraneRule"/>'s score name: membrane-like at or above the rule's cut.</summary>
        public static double MembraneScore(ZCurveGeneProfile profile, int gene, string score) => score switch
        {
            "mean" => Hydropathy(profile, gene),
            "peak" => HydropathyPeak(profile, gene),
            "model" => EukaryoteMembraneScore(profile, gene),
            _ => throw new ArgumentOutOfRangeException(nameof(score), score, "mean, peak or model"),
        };

        private static double EukaryoteMembraneScore(ZCurveGeneProfile profile, int gene)
        {
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / ZCurveGeneProfile.FeatureCount;
            if (count == 0) return eukaryoteMembraneWeights[0];
            double score = eukaryoteMembraneWeights[0];
            for (int f = 0; f < ZCurveGeneProfile.FeatureCount; f++)
            {
                double sum = 0;
                for (int w = 0; w < count; w++) sum += windows[w * ZCurveGeneProfile.FeatureCount + f];
                score += eukaryoteMembraneWeights[f + 1] * sum / count;
            }
            return score + eukaryoteMembraneWeights[ZCurveGeneProfile.FeatureCount + 1] * Math.Log(profile.Genes[gene].Residues)
                + eukaryoteMembraneWeights[ZCurveGeneProfile.FeatureCount + 2] * HydropathyPeak(profile, gene);
        }

        /// <summary>
        /// A gene's -(x + y) window mean averaged over its windows: how water-repelling its protein is, read from codon positions 1 and 2
        /// (x + y tracks Kyte-Doolittle hydropathy at r = -0.84 per window). Compared with <see cref="MembraneLikeCut"/>.
        /// </summary>
        public static double Hydropathy(ZCurveGeneProfile profile, int gene)
        {
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / ZCurveGeneProfile.FeatureCount;
            double sum = 0;
            for (int w = 0; w < count; w++) sum -= windows[w * ZCurveGeneProfile.FeatureCount] + windows[w * ZCurveGeneProfile.FeatureCount + 1];
            return count == 0 ? 0 : sum / count;
        }

        /// <summary>The most water-repelling window's -(x + y): a short gene's 5 windows can isolate one membrane helix, as in holins.</summary>
        public static double HydropathyPeak(ZCurveGeneProfile profile, int gene)
        {
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / ZCurveGeneProfile.FeatureCount;
            double peak = double.NegativeInfinity;
            for (int w = 0; w < count; w++)
                peak = Math.Max(peak, -(windows[w * ZCurveGeneProfile.FeatureCount] + windows[w * ZCurveGeneProfile.FeatureCount + 1]));
            return count == 0 ? 0 : peak;
        }

        public const int MaxBucket = 25;
        // Gene rows have no object-storage path, unlike genome levels (ProfileLevels.MaxInlineBytes, 1 MB). The largest vertebrate
        // proteomes put 1-1.5 MB of long genes in one bucket (2026-11-09, S7.T), so gene rows get their own limit (your choice).
        public const int MaxRowBytes = 4 << 20;
        private const double bucketRatio = 1.1;

        /// <summary>The bucket of a gene of this many residues: <see cref="LongBucket"/> from 500 aa, else 1 + floor(log1.1(L / 50)).</summary>
        public static int BucketOf(int residues) => residues >= ZCurveGeneProfile.LongResidues ? LongBucket
            : 1 + (int)Math.Floor(Math.Log(residues / (double)ZCurveGeneProfile.MinResidues, bucketRatio));

        /// <summary>The buckets holding every gene within <paramref name="band"/> of a protein of this length, as a search compares it.</summary>
        public static int[] BucketsFor(int residues, double band)
        {
            if (residues >= ZCurveGeneProfile.LongResidues) return new[] { LongBucket };
            int low = BucketOf(Math.Max(ZCurveGeneProfile.MinResidues, (int)Math.Floor(residues * (1 - band))));
            int high = BucketOf(Math.Min(ZCurveGeneProfile.LongResidues - 1, (int)Math.Ceiling(residues * (1 + band))));
            return Enumerable.Range(low, high - low + 1).ToArray();
        }

        /// <summary>
        /// Replaces the record's gene profile inside the caller's transaction: a row per bucket that has genes, and always a
        /// <see cref="LongBucket"/> row (it marks the record done).
        /// </summary>
        /// <returns>false, with nothing written, when a bucket's payload is over <see cref="MaxRowBytes"/>.</returns>
        public static Task<bool> WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, ZCurveGeneProfile profile) =>
            WriteRowsAsync(connection, transaction, sequenceId, GeneLayer.Classic, Rows(profile.Genes, indices => profile.Select(indices),
                part => (part.BinaryFormatVersion, part.Genes.Count, part.WindowCount, part.ToBinary())));

        /// <summary>As the classic <see cref="WriteAsync(NpgsqlConnection, NpgsqlTransaction, long, ZCurveGeneProfile)"/>, into gene_profile_codon.</summary>
        public static Task<bool> WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, ZCurveCodonProfile profile) =>
            WriteRowsAsync(connection, transaction, sequenceId, GeneLayer.Codon, Rows(profile.Genes, indices => profile.Select(indices),
                part => (part.BinaryFormatVersion, part.Genes.Count, part.WindowCount, part.ToBinary())));

        /// <summary>The stored rows of a profile split by bucket (<see cref="BucketOf"/>), always with a <see cref="LongBucket"/> row, as both layers keep them.</summary>
        public static List<(int Bucket, int FormatVersion, int GeneCount, int WindowCount, byte[] Payload)> Rows<TProfile>(
            IReadOnlyList<ZCurveGeneProfile.Gene> genes, Func<IEnumerable<int>, TProfile> select,
            Func<TProfile, (int FormatVersion, int GeneCount, int WindowCount, byte[] Payload)> encode)
        {
            var buckets = Enumerable.Range(0, genes.Count).GroupBy(g => BucketOf(genes[g].Residues)).ToDictionary(b => b.Key, b => (IEnumerable<int>)b);
            buckets.TryAdd(LongBucket, Array.Empty<int>());
            return buckets.OrderBy(b => b.Key).Select(b =>
            {
                var (formatVersion, geneCount, windowCount, payload) = encode(select(b.Value));
                return (b.Key, formatVersion, geneCount, windowCount, payload);
            }).ToList();
        }

        private static async Task<bool> WriteRowsAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, GeneLayer layer,
            List<(int Bucket, int FormatVersion, int GeneCount, int WindowCount, byte[] Payload)> rows)
        {
            if (rows.Any(r => r.Payload.Length > MaxRowBytes)) return false;
            string table = TableOf(layer);
            await using (var delete = new NpgsqlCommand($"delete from {table} where sequence_id = $1", connection, transaction))
            {
                delete.Parameters.AddWithValue(sequenceId);
                await delete.ExecuteNonQueryAsync();
            }
            foreach (var row in rows)
            {
                await using var insert = new NpgsqlCommand(
                    $"insert into {table} (sequence_id, bucket, format_version, gene_count, window_count, payload, byte_size, sha256) " +
                    "values ($1, $2, $3, $4, $5, $6, $7, $8)", connection, transaction);
                var p = insert.Parameters;
                p.AddWithValue(sequenceId);
                p.AddWithValue((short)row.Bucket);
                p.AddWithValue((short)row.FormatVersion);
                p.AddWithValue(row.GeneCount);
                p.AddWithValue(row.WindowCount);
                p.AddWithValue(row.Payload);
                p.AddWithValue(row.Payload.Length);
                p.AddWithValue(SHA256.HashData(row.Payload));
                await insert.ExecuteNonQueryAsync();
            }
            return true;
        }

        /// <summary>The table a layer's rows are in: gene_profile (0017) or gene_profile_codon (0026), same columns.</summary>
        public static string TableOf(GeneLayer layer) => layer switch
        {
            GeneLayer.Classic => "gene_profile",
            GeneLayer.Codon => "gene_profile_codon",
            _ => throw new ArgumentOutOfRangeException(nameof(layer), layer, null),
        };

        /// <summary>
        /// Records a whole-assembly record's gene layer in its annotations, as ncbi.gene_layer: where the genes came from and, under
        /// "sequences", the names of the sequences its genes lie on, in the order <see cref="ZCurveGeneProfile.Gene.Chromosome"/> numbers them.
        /// </summary>
        public static async Task AnnotateLayerAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, string layerJson)
        {
            await using var update = new NpgsqlCommand(
                "update sequence_record set annotations = annotations || " +
                "jsonb_build_object('ncbi', coalesce(annotations -> 'ncbi', '{}'::jsonb) || jsonb_build_object('gene_layer', $2::jsonb)) where id = $1",
                connection, transaction);
            update.Parameters.AddWithValue(sequenceId);
            update.Parameters.AddWithValue(layerJson);
            if (await update.ExecuteNonQueryAsync() != 1) throw new InvalidOperationException($"No record {sequenceId}.");
        }

        /// <summary>For each of these records that has them, the names of the sequences its genes lie on (see <see cref="AnnotateLayerAsync"/>).</summary>
        public static async Task<Dictionary<long, string[]>> SequenceNamesAsync(NpgsqlDataSource dataSource, IReadOnlyCollection<long> ids,
            CancellationToken cancellationToken = default)
        {
            var names = new Dictionary<long, string[]>();
            if (ids.Count == 0) return names;
            await using var command = dataSource.CreateCommand(
                "select id, annotations #>> '{ncbi,gene_layer,sequences}' from sequence_record " +
                "where id = any($1) and annotations #> '{ncbi,gene_layer,sequences}' is not null");
            command.Parameters.AddWithValue(ids.ToArray());
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
                names[reader.GetInt64(0)] = JsonSerializer.Deserialize<string[]>(reader.GetString(1)) ?? [];
            return names;
        }

        /// <summary>
        /// Every gene row checked against its stored SHA-256, the check <see cref="ProteinSearch"/> no longer makes on each search
        /// (it cost as much as decoding, results/SearchBreakdown_Before.csv). <see cref="ReadAsync"/> still checks the rows it reads.
        /// </summary>
        /// <returns>Rows checked, and the (record, bucket) of every row that doesn't match.</returns>
        public static async Task<(long Rows, List<(long SequenceId, int Bucket)> Mismatches)> VerifyAsync(NpgsqlDataSource dataSource,
            Action<long>? progress = null, GeneLayer layer = GeneLayer.Classic, CancellationToken cancellationToken = default)
        {
            var mismatches = new List<(long, int)>();
            long rows = 0;
            await using var command = dataSource.CreateCommand($"select sequence_id, bucket, sha256, payload from {TableOf(layer)}");
            await using var reader = await command.ExecuteReaderAsync(System.Data.CommandBehavior.SequentialAccess, cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
            {
                long sequenceId = reader.GetInt64(0);
                int bucket = reader.GetInt16(1);
                var sha256 = reader.GetFieldValue<byte[]>(2);
                if (!SHA256.HashData(reader.GetFieldValue<byte[]>(3)).AsSpan().SequenceEqual(sha256)) mismatches.Add((sequenceId, bucket));
                if (++rows % 100_000 == 0) progress?.Invoke(rows);
            }
            return (rows, mismatches);
        }

        /// <summary>
        /// Rewrites gene_profile, and its TOAST table with it, in bucket order, so the 2-3 buckets a protein search reads lie together
        /// instead of spread over the table record by record: locally the read took 17-18% less (2026-11-10,
        /// results/GeneProfileOrder_Check.csv). Takes an exclusive lock for the rewrite (minutes) and needs free disk about the table's
        /// size; new records are appended unsorted, so run it again after a large ingest. Order changes no result.
        /// </summary>
        public static async Task ClusterAsync(NpgsqlDataSource dataSource, GeneLayer layer = GeneLayer.Classic, CancellationToken cancellationToken = default)
        {
            // Then vacuum, which can't share a transaction with the cluster: it sets the rewritten pages' visibility hints once, which
            // the first searches would otherwise write while reading.
            string table = TableOf(layer);
            foreach (var sql in new[] { $"cluster {table} using {table}_bucket", $"vacuum (analyze) {table}" })
            {
                await using var command = dataSource.CreateCommand(sql);
                command.CommandTimeout = 0;
                await command.ExecuteNonQueryAsync(cancellationToken);
            }
        }

        /// <summary>The record's whole gene profile, its buckets combined; null when it has none.</summary>
        public static async Task<ZCurveGeneProfile?> ReadAsync(NpgsqlDataSource dataSource, long sequenceId)
        {
            var parts = await ReadPayloadsAsync(dataSource, sequenceId, GeneLayer.Classic);
            return parts.Count == 0 ? null : ZCurveGeneProfile.Combine(parts.Select(p => ZCurveGeneProfile.FromBinary(p)));
        }

        /// <summary>The record's whole codon gene profile (gene_profile_codon), its buckets combined; null when it has none.</summary>
        public static async Task<ZCurveCodonProfile?> ReadCodonAsync(NpgsqlDataSource dataSource, long sequenceId)
        {
            var parts = await ReadPayloadsAsync(dataSource, sequenceId, GeneLayer.Codon);
            return parts.Count == 0 ? null : ZCurveCodonProfile.Combine(parts.Select(p => ZCurveCodonProfile.FromBinary(p)));
        }

        /// <summary>
        /// The record's genes with the classic 9 numbers per window, for what draws or reads them (W3b phase 6): rebuilt from the codon layer
        /// when the record has it (<see cref="ZCurveCodonProfile.ToGeneProfile"/>; same genes in the same order), else its classic rows;
        /// with the codon profile itself when there is one. Null when the record has neither.
        /// </summary>
        public static async Task<(ZCurveGeneProfile Profile, ZCurveCodonProfile? Codon)?> ReadPreferringCodonAsync(NpgsqlDataSource dataSource, long sequenceId)
        {
            if (await ReadCodonAsync(dataSource, sequenceId) is { } codon) return (codon.ToGeneProfile(), codon);
            return await ReadAsync(dataSource, sequenceId) is { } classic ? (classic, null) : null;
        }

        private static async Task<List<byte[]>> ReadPayloadsAsync(NpgsqlDataSource dataSource, long sequenceId, GeneLayer layer)
        {
            await using var command = dataSource.CreateCommand($"select payload, sha256 from {TableOf(layer)} where sequence_id = $1 order by bucket");
            command.Parameters.AddWithValue(sequenceId);
            var parts = new List<byte[]>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
            {
                var payload = reader.GetFieldValue<byte[]>(0);
                if (!SHA256.HashData(payload).AsSpan().SequenceEqual(reader.GetFieldValue<byte[]>(1)))
                    throw new InvalidDataException($"Gene profile of record {sequenceId} ({TableOf(layer)}) doesn't match its SHA-256.");
                parts.Add(payload);
            }
            return parts;
        }
    }
}
