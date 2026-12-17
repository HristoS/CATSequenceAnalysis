using System.Security.Cryptography;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// The residue rows of the 4-bit layout (ZCGP 6 and 7, 2026-12-16) rewritten as the mixed layout from the codon rows
    /// (<see cref="ResidueConversion"/>): the result is what the gene pass writes from the DNA today.
    /// </summary>
    public class ResidueConversionTests
    {
        private static string Gene(int codons, int seed)
        {
            var random = new Random(seed);
            const string sense = "GCTGAAAAACTGTTTCCGTGGCATATTGATAGCACC";
            var gene = new System.Text.StringBuilder("ATG");
            for (int i = 0; i < codons; i++) gene.Append(sense, 3 * random.Next(sense.Length / 3), 3);
            return gene.Append("TAA").ToString();
        }

        // A mixed row as the 4-bit layout stored it: the same gene list under version 6 or 7, every number a nibble (21 bytes a window).
        // The 14 keep their levels; the 27 get level 0, which the conversion must not read.
        private static byte[] LegacyRow(byte[] mixed, int windows)
        {
            const int mixedBytes = ZCurveResidueProfile.WindowBytes, codon = ZCurveResidueProfile.CodonCount;
            int header = mixed.Length - windows * mixedBytes;
            var legacy = new byte[header + windows * 21];
            mixed.AsSpan(0, header).CopyTo(legacy);
            BitConverter.TryWriteBytes(legacy.AsSpan(4), (ushort)(BitConverter.ToUInt16(mixed, 4) - 2));
            for (int w = 0; w < windows; w++)
            {
                var levels = new int[42];
                for (int i = 0; i < ZCurveResidueProfile.ResidueCount; i++)
                {
                    byte b = mixed[header + w * mixedBytes + codon + i / 2];
                    levels[codon + i] = (i % 2 == 0 ? b & 0x0F : b >> 4) - 8;
                }
                for (int k = 0; k < 21; k++) legacy[header + w * 21 + k] = (byte)((levels[2 * k] + 8) | (levels[2 * k + 1] + 8) << 4);
            }
            return legacy;
        }

        private static async Task<long> RecordWithLayerAsync(string accession, int seed)
        {
            string[] genes = [Gene(650, seed), Gene(120, seed + 1), Gene(300, seed + 2), Gene(70, seed + 3)];
            var flank = Generator.GetRandomDNA(400, seed + 4);
            var dna = flank + string.Join(flank, genes) + flank;
            var places = new List<PlacedCds>();
            int at = flank.Length;
            foreach (var gene in genes)
            {
                places.Add(new(at, at + gene.Length, false, -1, null));
                at += gene.Length + flank.Length;
            }
            var layer = RecordGeneLayer.FromRecord(dna, RecordGeneLayer.Usable(places, dna.Length), ZCurveGeneProfile.standardCode);
            long id = await ThrowawayDatabase.InsertRecordAsync("residue-conversion", accession, dna.Length, "bacterium");
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await RecordGeneLayer.WriteAsync(connection, transaction, id, layer, GeneNames.BvBrc);
            await transaction.CommitAsync();
            return id;
        }

        // The record's residue rows by bucket; with `toLegacy`, each replaced by its 4-bit form first (as the 2026-12-16 code stored it).
        private static async Task<Dictionary<short, (short Version, byte[] Payload)>> ResidueRowsAsync(long id, bool toLegacy = false)
        {
            var rows = new Dictionary<short, (short, byte[])>();
            await using (var read = ThrowawayDatabase.DataSource.CreateCommand(
                "select bucket, format_version, window_count, payload from gene_profile_residue where sequence_id = $1"))
            {
                read.Parameters.AddWithValue(id);
                await using var reader = await read.ExecuteReaderAsync();
                while (await reader.ReadAsync())
                {
                    var payload = reader.GetFieldValue<byte[]>(3);
                    rows[reader.GetInt16(0)] = (reader.GetInt16(1), toLegacy ? LegacyRow(payload, reader.GetInt32(2)) : payload);
                }
            }
            if (!toLegacy) return rows;
            foreach (var (bucket, (version, legacy)) in rows)
            {
                await using var update = ThrowawayDatabase.DataSource.CreateCommand(
                    "update gene_profile_residue set format_version = $3, payload = $4, byte_size = $5, sha256 = $6 where sequence_id = $1 and bucket = $2");
                update.Parameters.AddWithValue(id);
                update.Parameters.AddWithValue(bucket);
                update.Parameters.AddWithValue((short)(version - 2));
                update.Parameters.AddWithValue(legacy);
                update.Parameters.AddWithValue(legacy.Length);
                update.Parameters.AddWithValue(SHA256.HashData(legacy));
                await update.ExecuteNonQueryAsync();
            }
            return rows;
        }

        [Test]
        public async Task LegacyRowsBecomeTheMixedRowsTheGenePassWrites()
        {
            long id = await RecordWithLayerAsync("RC000001", 10);
            var written = await ResidueRowsAsync(id);
            Assert.That(written.Values.Select(r => r.Version), Is.All.EqualTo(8), "the gene pass writes the mixed layout");
            await ResidueRowsAsync(id, toLegacy: true);
            Assert.That(await ResidueConversion.PendingAsync(ThrowawayDatabase.DataSource), Does.Contain(id));
            Assert.Throws<FormatException>(() => _ = GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id).GetAwaiter().GetResult(),
                "a 4-bit row isn't read as the mixed layout");

            await ResidueConversion.ConvertRecordAsync(ThrowawayDatabase.DataSource, id);

            var converted = await ResidueRowsAsync(id);
            Assert.That(converted.Keys, Is.EquivalentTo(written.Keys));
            foreach (var (bucket, row) in written)
                Assert.That(converted[bucket].Payload, Is.EqualTo(row.Payload), $"bucket {bucket}");
            Assert.That(await ResidueConversion.PendingAsync(ThrowawayDatabase.DataSource), Does.Not.Contain(id));
            Assert.That((await GeneProfiles.VerifyAsync(ThrowawayDatabase.DataSource, table: GeneProfiles.ResidueTable)).Mismatches, Is.Empty);
            var codon = await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id);
            var residue = await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id);
            Assert.That(residue!.ToCodonProfile().ToBinary(), Is.EqualTo(codon!.ToBinary()), "the 27 are the codon layer's bytes");
        }

        [Test]
        public async Task ARecordWithoutItsCodonRowsKeepsItsLegacyRows()
        {
            long id = await RecordWithLayerAsync("RC000002", 20);
            await ResidueRowsAsync(id, toLegacy: true);
            await using (var delete = ThrowawayDatabase.DataSource.CreateCommand("delete from gene_profile_codon where sequence_id = $1"))
            {
                delete.Parameters.AddWithValue(id);
                await delete.ExecuteNonQueryAsync();
            }
            try
            {
                var before = await ResidueRowsAsync(id);
                Assert.ThrowsAsync<InvalidDataException>(() => ResidueConversion.ConvertRecordAsync(ThrowawayDatabase.DataSource, id));
                var after = await ResidueRowsAsync(id);
                foreach (var (bucket, row) in before)
                    Assert.That(after[bucket].Payload, Is.EqualTo(row.Payload), $"bucket {bucket} unchanged");
                Assert.That(after.Values.Select(r => r.Version), Is.All.EqualTo(6));
            }
            finally
            {
                // The other tests share this database, and whatever reads every residue row (the protein null) can't read 4-bit ones.
                await using var delete = ThrowawayDatabase.DataSource.CreateCommand("delete from gene_profile_residue where sequence_id = $1");
                delete.Parameters.AddWithValue(id);
                await delete.ExecuteNonQueryAsync();
            }
        }
    }
}
