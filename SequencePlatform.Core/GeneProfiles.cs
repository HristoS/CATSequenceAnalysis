using System.Security.Cryptography;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// The gene layer a protein query's windows were built for: <see cref="Codon"/>, <see cref="ZCurveCodonProfile"/>'s 27 numbers per
    /// window in gene_profile_codon (0026, W3b); <see cref="Residue"/>, <see cref="ZCurveResidueProfile"/>'s 41 in gene_profile_residue
    /// (0030, L41); <see cref="Classic"/>, <see cref="ZCurveGeneProfile"/>'s 9, only for search jobs and query sets made before 0027
    /// dropped gene_profile: readable, not runnable.
    /// </summary>
    public enum GeneLayer
    {
        Classic,
        Codon,
        Residue,
    }

    /// <summary>
    /// A record's gene profile: <see cref="ZCurveCodonProfile.ToBinary"/> rows in gene_profile_codon (W3b, migration 0026), one per length
    /// bucket (<see cref="BucketOf"/>), so a protein search reads only the buckets it compares with (<see cref="BucketsFor"/>). The classic
    /// <see cref="ZCurveGeneProfile"/> rows (gene_profile, S7.S, 0017) were dropped by 0027 (2026-12-03); what reads the classic 9 numbers per
    /// window gets them rebuilt exactly from the 27 (<see cref="ReadRebuiltAsync"/>).
    /// </summary>
    public static class GeneProfiles
    {
        public const int LongBucket = 0;
        /// <summary>The table the gene rows are in (migration 0026).</summary>
        public const string Table = "gene_profile_codon";
        /// <summary>
        /// The residue layer's rows (<see cref="ZCurveResidueProfile"/>, migration 0030, L41 phase 3): written beside <see cref="Table"/>'s
        /// by every gene pass and upload, same genes in the same order, same buckets.
        /// </summary>
        public const string ResidueTable = "gene_profile_residue";
        /// <summary>Both gene-row tables, for what checks or reorders every row (verify-genes, cluster-genes).</summary>
        public static readonly IReadOnlyList<string> Tables = [Table, ResidueTable];

        /// <summary>The table a searchable layer's rows are in; the classic layer has none since migration 0027.</summary>
        public static string TableOf(GeneLayer layer) => layer switch
        {
            GeneLayer.Codon => Table,
            GeneLayer.Residue => ResidueTable,
            _ => throw new InvalidOperationException("The classic gene layer was dropped by migration 0027; search the protein again."),
        };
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

        // Where codon position 2's 9 numbers start in each window of the codon layer (ZCurveCodonProfile: position 1's 9, then position 2's).
        private const int position2 = ZCurveGeneProfile.FeatureCount;

        /// <summary>
        /// The <see cref="Hydropathy"/> (codon position 2's -(x + y) mean) above which a bacterial or archaeal gene's profile is
        /// membrane-like (2026-12-04, scripts/platform-checks/gene_class_check.cs --codon-position and --transfer --live --codon-position,
        /// results/README.md section 2): the best balanced accuracy for membrane against soluble genes over 736,651 genes of 1,000 bacteria
        /// labelled by family name, 0.930 (held out by family and phylum 0.913, against 0.871 for positions 1 and 2 merged, the rule before).
        /// Archaea 0.945. GC-rich bacteria: 8.5% of soluble genes marked (13.8% before), 2.6% in GC-poor ones. Like every shipped cut,
        /// the midpoint between the fitted cut (one gene's own score) and the next lower score seen, so no gene sits on it and the
        /// platform's summing order (2e-16 from the script's) can't move one across: the script and the platform then agree on every gene.
        /// </summary>
        public const double MembraneLikeCut = 0.19108746048283703;

        /// <summary>
        /// The <see cref="HydropathyPeak"/> above which a virus gene is membrane-like (2026-12-04, gene_class_check.cs --transfer --live
        /// --codon-position): set on the same bacteria, it gives viruses AUC 0.943 and balanced accuracy 0.908 (genes named by their own
        /// names, membrane mostly holins), against 0.844 for the merged peak, the rule before.
        /// </summary>
        public const double MembraneLikePeakCut = 0.41807032902343433;

        /// <summary>
        /// The eukaryote membrane score's weights (2026-12-04, gene_class_check.cs --transfer --live --codon-position, arm 4b, refitted on
        /// 220,376 named genes of NCBI eukaryotes): intercept, then the codon layer's 27 numbers averaged over the gene's windows
        /// (<see cref="ZCurveCodonProfile"/> order), ln residues and <see cref="HydropathyPeak"/>. Membrane-like from 0. Held out by genome
        /// it reached balanced accuracy 0.910 (plants 0.910, animals 0.933), against 0.869 for the model on the merged 9 numbers before.
        /// </summary>
        private static readonly double[] eukaryoteMembraneWeights =
        [
            -12.009424006522003, 3.5038589817073067, 0.7290694966207344, -4.030355674277308, -2.2856664367240387, -0.6768422239682751,
            -0.9422382436485117, 0.8654586422265979, 0.4683688097935729, 1.6198956981844637, -7.798058993668726, -4.88500335466411,
            -0.5258046844760258, -1.8463980566447458, -1.1863484869821321, -0.9619199391271237, 0.7383654523265514, 2.25859082778448,
            0.09029521358572003, -2.2187176747960486, -1.2455212384700685, 10.215629191268146, -0.08425491361954235, -4.120475961368705,
            -4.0450199473658985, 7.441812666042206, -3.6021920903592886, 0.4449388453357509, 1.4411570153652138, 4.791346890519677,
        ];

        /// <summary>
        /// How a record's genes are judged membrane-like, by the record's kind, each the best rule its check found; null for kinds that
        /// weren't tested (plasmids and the rest). <c>Score</c> names what <see cref="MembraneScore"/> returns: "mean" (codon position 2's
        /// mean -(x + y), <see cref="Hydropathy"/>), "peak" (<see cref="HydropathyPeak"/>) or "model" (the eukaryote weights).
        /// </summary>
        public static (string Score, double Cut)? MembraneRule(string kind) => kind switch
        {
            "bacterium" or "archaeon" => ("mean", MembraneLikeCut),
            "virus" => ("peak", MembraneLikePeakCut),
            "eukaryote" => ("model", 0),
            _ => null,
        };

        /// <summary>The gene's score under <see cref="MembraneRule"/>'s score name: membrane-like at or above the rule's cut.</summary>
        public static double MembraneScore(ZCurveCodonProfile profile, int gene, string score) => score switch
        {
            "mean" => Hydropathy(profile, gene),
            "peak" => HydropathyPeak(profile, gene),
            "model" => EukaryoteMembraneScore(profile, gene),
            _ => throw new ArgumentOutOfRangeException(nameof(score), score, "mean, peak or model"),
        };

        private static double EukaryoteMembraneScore(ZCurveCodonProfile profile, int gene)
        {
            const int features = ZCurveCodonProfile.FeatureCount;
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / features;
            if (count == 0) return eukaryoteMembraneWeights[0];
            double score = eukaryoteMembraneWeights[0];
            for (int f = 0; f < features; f++)
            {
                double sum = 0;
                for (int w = 0; w < count; w++) sum += windows[w * features + f];
                score += eukaryoteMembraneWeights[f + 1] * sum / count;
            }
            return score + eukaryoteMembraneWeights[features + 1] * Math.Log(profile.Genes[gene].Residues)
                + eukaryoteMembraneWeights[features + 2] * HydropathyPeak(profile, gene);
        }

        /// <summary>
        /// A gene's codon position 2 -(x + y) window mean averaged over its windows: how water-repelling its protein is. The second base
        /// fixes most of an amino acid's hydropathy (x + y at position 2 tracks Kyte-Doolittle at r = -0.86 over the 20 amino acids);
        /// position 1 carries little of it, so merging the two diluted the mark (gene_class_check.cs --codon-position, 2026-12-04).
        /// Compared with <see cref="MembraneLikeCut"/>.
        /// </summary>
        public static double Hydropathy(ZCurveCodonProfile profile, int gene)
        {
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / ZCurveCodonProfile.FeatureCount;
            double sum = 0;
            for (int w = 0; w < count; w++) sum -= windows[w * ZCurveCodonProfile.FeatureCount + position2] + windows[w * ZCurveCodonProfile.FeatureCount + position2 + 1];
            return count == 0 ? 0 : sum / count;
        }

        /// <summary>
        /// The most water-repelling window's codon position 2 -(x + y): a short gene's 5 windows can isolate one membrane helix, as in
        /// holins.
        /// </summary>
        public static double HydropathyPeak(ZCurveCodonProfile profile, int gene)
        {
            var windows = profile.WindowsOf(gene);
            int count = windows.Length / ZCurveCodonProfile.FeatureCount;
            double peak = double.NegativeInfinity;
            for (int w = 0; w < count; w++)
                peak = Math.Max(peak, -(windows[w * ZCurveCodonProfile.FeatureCount + position2] + windows[w * ZCurveCodonProfile.FeatureCount + position2 + 1]));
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
        public static Task<bool> WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, ZCurveCodonProfile profile) =>
            WriteRowsAsync(connection, transaction, sequenceId, Table, Rows(profile.Genes, indices => profile.Select(indices),
                part => (part.BinaryFormatVersion, part.Genes.Count, part.WindowCount, part.ToBinary())));

        /// <summary>
        /// Writes both layers of a record in the caller's transaction: the codon rows (<see cref="Table"/>) and the residue rows
        /// (<see cref="ResidueTable"/>), whose genes must be the codon profile's, in its order.
        /// </summary>
        /// <returns>false, with nothing written, when a bucket's payload in either layer is over <see cref="MaxRowBytes"/>.</returns>
        public static async Task<bool> WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, ZCurveCodonProfile profile,
            ZCurveResidueProfile residues)
        {
            if (!residues.Genes.SequenceEqual(profile.Genes))
                throw new ArgumentException($"Record {sequenceId}'s residue profile doesn't hold the codon profile's genes in its order.", nameof(residues));
            var codonRows = Rows(profile.Genes, indices => profile.Select(indices), part => (part.BinaryFormatVersion, part.Genes.Count, part.WindowCount, part.ToBinary()));
            var residueRows = ResidueRows(residues);
            if (codonRows.Concat(residueRows).Any(r => r.Payload.Length > MaxRowBytes)) return false;
            return await WriteRowsAsync(connection, transaction, sequenceId, Table, codonRows)
                && await WriteRowsAsync(connection, transaction, sequenceId, ResidueTable, residueRows);
        }

        /// <summary>Writes only a record's residue rows (the residue pass, for records whose codon rows are already stored).</summary>
        public static Task<bool> WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, ZCurveResidueProfile residues) =>
            WriteRowsAsync(connection, transaction, sequenceId, ResidueTable, ResidueRows(residues));

        private static List<(int Bucket, int FormatVersion, int GeneCount, int WindowCount, byte[] Payload)> ResidueRows(ZCurveResidueProfile residues) =>
            Rows(residues.Genes, indices => residues.Select(indices), part => (part.BinaryFormatVersion, part.Genes.Count, part.WindowCount, part.ToBinary()));

        /// <summary>The stored rows of a profile split by bucket (<see cref="BucketOf"/>), always with a <see cref="LongBucket"/> row.</summary>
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

        /// <summary>
        /// The profile in the order <see cref="ReadAsync"/> gives it back after <see cref="WriteAsync"/>: its buckets combined, so genes
        /// sharing a start (a frameshift product and its short form, isoforms) come in bucket order rather than the provider's. What is
        /// indexed by gene and stored beside the profile (names) must be built on this order; the stored rows are the same either way.
        /// </summary>
        public static ZCurveCodonProfile InStoredOrder(ZCurveCodonProfile profile) =>
            ZCurveCodonProfile.Combine(Enumerable.Range(0, profile.Genes.Count).GroupBy(g => BucketOf(profile.Genes[g].Residues))
                .OrderBy(b => b.Key).Select(b => profile.Select(b)));

        /// <summary>As <see cref="InStoredOrder(ZCurveCodonProfile)"/>: the residue profile in the order its stored rows give it back.</summary>
        public static ZCurveResidueProfile InStoredOrder(ZCurveResidueProfile profile) =>
            ZCurveResidueProfile.Combine(Enumerable.Range(0, profile.Genes.Count).GroupBy(g => BucketOf(profile.Genes[g].Residues))
                .OrderBy(b => b.Key).Select(b => profile.Select(b)));

        private static async Task<bool> WriteRowsAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, string table,
            List<(int Bucket, int FormatVersion, int GeneCount, int WindowCount, byte[] Payload)> rows)
        {
            if (rows.Any(r => r.Payload.Length > MaxRowBytes)) return false;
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

        /// <summary>Whether the record has a stored gene layer.</summary>
        public static async Task<bool> ExistsAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand($"select exists (select 1 from {Table} where sequence_id = $1)");
            command.Parameters.AddWithValue(sequenceId);
            return (bool)(await command.ExecuteScalarAsync(cancellationToken))!;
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
        /// <param name="table">One of <see cref="Tables"/>; the codon rows by default.</param>
        public static async Task<(long Rows, List<(long SequenceId, int Bucket)> Mismatches)> VerifyAsync(NpgsqlDataSource dataSource,
            Action<long>? progress = null, CancellationToken cancellationToken = default, string table = Table)
        {
            if (!Tables.Contains(table)) throw new ArgumentOutOfRangeException(nameof(table), table, "Not a gene-row table.");
            var mismatches = new List<(long, int)>();
            long rows = 0;
            await using var command = dataSource.CreateCommand($"select sequence_id, bucket, sha256, payload from {table}");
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
        /// Rewrites the gene rows' table, and its TOAST table with it, in bucket order, so the 2-3 buckets a protein search reads lie together
        /// instead of spread over the table record by record: locally the read took 17-18% less (2026-11-10,
        /// results/GeneProfileOrder_Check.csv). Takes an exclusive lock for the rewrite (minutes) and needs free disk about the table's
        /// size; new records are appended unsorted, so run it again after a large ingest. Order changes no result.
        /// </summary>
        /// <param name="table">One of <see cref="Tables"/>; the codon rows by default.</param>
        public static async Task ClusterAsync(NpgsqlDataSource dataSource, CancellationToken cancellationToken = default, string table = Table)
        {
            if (!Tables.Contains(table)) throw new ArgumentOutOfRangeException(nameof(table), table, "Not a gene-row table.");
            // Then vacuum, which can't share a transaction with the cluster: it sets the rewritten pages' visibility hints once, which
            // the first searches would otherwise write while reading.
            foreach (var sql in new[] { $"cluster {table} using {table}_bucket", $"vacuum (analyze) {table}" })
            {
                await using var command = dataSource.CreateCommand(sql);
                command.CommandTimeout = 0;
                await command.ExecuteNonQueryAsync(cancellationToken);
            }
        }

        /// <summary>The record's whole gene profile, its buckets combined; null when it has none.</summary>
        public static async Task<ZCurveCodonProfile?> ReadAsync(NpgsqlDataSource dataSource, long sequenceId)
        {
            var parts = await ReadPayloadsAsync(dataSource, sequenceId);
            return parts.Count == 0 ? null : ZCurveCodonProfile.Combine(parts.Select(p => ZCurveCodonProfile.FromBinary(p)));
        }

        /// <summary>
        /// The record's gene profile with, beside it, the classic 9 numbers per window rebuilt exactly from its 27
        /// (<see cref="ZCurveCodonProfile.ToGeneProfile"/>; same genes in the same order), for what draws or reads those (W3b phase 6).
        /// Null when the record has no gene profile.
        /// </summary>
        public static async Task<(ZCurveGeneProfile Profile, ZCurveCodonProfile Codon)?> ReadRebuiltAsync(NpgsqlDataSource dataSource, long sequenceId) =>
            await ReadAsync(dataSource, sequenceId) is { } codon ? (codon.ToGeneProfile(), codon) : null;

        /// <summary>The record's residue profile (<see cref="ResidueTable"/>), its buckets combined; null when it has none.</summary>
        public static async Task<ZCurveResidueProfile?> ReadResidueAsync(NpgsqlDataSource dataSource, long sequenceId)
        {
            var parts = await ReadPayloadsAsync(dataSource, sequenceId, ResidueTable);
            return parts.Count == 0 ? null : ZCurveResidueProfile.Combine(parts.Select(p => ZCurveResidueProfile.FromBinary(p)));
        }

        private static async Task<List<byte[]>> ReadPayloadsAsync(NpgsqlDataSource dataSource, long sequenceId, string table = Table)
        {
            await using var command = dataSource.CreateCommand($"select payload, sha256 from {table} where sequence_id = $1 order by bucket");
            command.Parameters.AddWithValue(sequenceId);
            var parts = new List<byte[]>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
            {
                var payload = reader.GetFieldValue<byte[]>(0);
                if (!SHA256.HashData(payload).AsSpan().SequenceEqual(reader.GetFieldValue<byte[]>(1)))
                    throw new InvalidDataException($"Gene profile of record {sequenceId} doesn't match its SHA-256.");
                parts.Add(payload);
            }
            return parts;
        }
    }
}
