using System.Security.Cryptography;
using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// Rewrites the residue rows of the 4-bit layout (ZCGP versions 6 and 7, 2026-12-16) as the mixed layout (8 and 9, 2026-12-17) from
    /// what the database holds, with no download: each row's 27 are the codon row's int8 bytes for the same record and bucket, and its 14
    /// keep their 4-bit levels (<see cref="ZCurveResidueProfile.FromCodonAndLegacy"/>). One transaction per record, so a stopped run
    /// resumes; a record whose codon rows are missing, fail their SHA-256 or hold other genes keeps its old rows and is reported.
    /// </summary>
    public static class ResidueConversion
    {
        private static readonly short[] legacyVersions = [6, 7];

        /// <summary>Records with at least one residue row still in the 4-bit layout.</summary>
        public static async Task<List<long>> PendingAsync(NpgsqlDataSource dataSource, int limit = int.MaxValue)
        {
            await using var command = dataSource.CreateCommand(
                $"select distinct sequence_id from {GeneProfiles.ResidueTable} where format_version = any($1) order by sequence_id limit $2");
            command.Parameters.AddWithValue(legacyVersions);
            command.Parameters.AddWithValue(limit);
            var ids = new List<long>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) ids.Add(reader.GetInt64(0));
            return ids;
        }

        /// <summary>Converts every pending record; returns how many were converted and the failures with their reason.</summary>
        public static async Task<(int Converted, List<(long SequenceId, string Reason)> Failed)> ConvertAsync(NpgsqlDataSource dataSource,
            int parallel = 1, int limit = int.MaxValue, Action<int>? progress = null, CancellationToken cancellationToken = default)
        {
            var pending = await PendingAsync(dataSource, limit);
            int converted = 0;
            var failed = new List<(long, string)>();
            await Parallel.ForEachAsync(pending, new ParallelOptions { MaxDegreeOfParallelism = parallel, CancellationToken = cancellationToken },
                async (sequenceId, token) =>
                {
                    try
                    {
                        await ConvertRecordAsync(dataSource, sequenceId, token);
                        if (Interlocked.Increment(ref converted) % 1000 == 0) progress?.Invoke(converted);
                    }
                    catch (Exception e) when (e is InvalidDataException or FormatException)
                    {
                        lock (failed) failed.Add((sequenceId, e.Message));
                    }
                });
            return (converted, failed);
        }

        /// <summary>One record's residue rows rewritten in place; throws <see cref="InvalidDataException"/> when its codon rows can't serve.</summary>
        public static async Task ConvertRecordAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default)
        {
            await using var connection = await dataSource.OpenConnectionAsync(cancellationToken);
            await using var transaction = await connection.BeginTransactionAsync(cancellationToken);
            var codon = new Dictionary<int, byte[]>();
            await using (var read = new NpgsqlCommand($"select bucket, payload, sha256 from {GeneProfiles.Table} where sequence_id = $1", connection, transaction))
            {
                read.Parameters.AddWithValue(sequenceId);
                await using var reader = await read.ExecuteReaderAsync(cancellationToken);
                while (await reader.ReadAsync(cancellationToken))
                {
                    var payload = reader.GetFieldValue<byte[]>(1);
                    if (!SHA256.HashData(payload).AsSpan().SequenceEqual(reader.GetFieldValue<byte[]>(2)))
                        throw new InvalidDataException($"Record {sequenceId}'s codon row in bucket {reader.GetInt16(0)} fails its SHA-256.");
                    codon[reader.GetInt16(0)] = payload;
                }
            }
            var legacy = new List<(int Bucket, byte[] Payload)>();
            await using (var read = new NpgsqlCommand(
                $"select bucket, payload from {GeneProfiles.ResidueTable} where sequence_id = $1 and format_version = any($2) for update", connection, transaction))
            {
                read.Parameters.AddWithValue(sequenceId);
                read.Parameters.AddWithValue(legacyVersions);
                await using var reader = await read.ExecuteReaderAsync(cancellationToken);
                while (await reader.ReadAsync(cancellationToken)) legacy.Add((reader.GetInt16(0), reader.GetFieldValue<byte[]>(1)));
            }
            foreach (var (bucket, payload) in legacy)
            {
                if (!codon.TryGetValue(bucket, out var codonPayload)) throw new InvalidDataException($"Record {sequenceId} has no codon row in bucket {bucket}.");
                var mixed = ZCurveResidueProfile.FromCodonAndLegacy(ZCurveCodonProfile.FromBinary(codonPayload), payload);
                var bytes = mixed.ToBinary();
                if (bytes.Length > GeneProfiles.MaxRowBytes) throw new InvalidDataException($"Record {sequenceId}'s bucket {bucket} would be {bytes.Length:N0} bytes.");
                await using var update = new NpgsqlCommand(
                    $"update {GeneProfiles.ResidueTable} set format_version = $3, payload = $4, byte_size = $5, sha256 = $6 where sequence_id = $1 and bucket = $2",
                    connection, transaction);
                var p = update.Parameters;
                p.AddWithValue(sequenceId);
                p.AddWithValue((short)bucket);
                p.AddWithValue((short)mixed.BinaryFormatVersion);
                p.AddWithValue(bytes);
                p.AddWithValue(bytes.Length);
                p.AddWithValue(SHA256.HashData(bytes));
                await update.ExecuteNonQueryAsync(cancellationToken);
            }
            await transaction.CommitAsync(cancellationToken);
        }
    }
}
