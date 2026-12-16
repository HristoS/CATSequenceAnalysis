using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>The residue gene layer (L41 phase 3, migration 0030): written beside the codon rows from the same bases, read back, verified.</summary>
    public class ResidueLayerTests
    {
        private static string Gene(int codons, int seed)
        {
            var random = new Random(seed);
            const string sense = "GCTGAAAAACTGTTTCCGTGGCATATTGATAGCACC";
            var gene = new System.Text.StringBuilder("ATG");
            for (int i = 0; i < codons; i++) gene.Append(sense, 3 * random.Next(sense.Length / 3), 3);
            return gene.Append("TAA").ToString();
        }

        [Test]
        public async Task ARecordsLayerWritesBothProfilesWithTheSameGenes()
        {
            string[] genes = [Gene(650, 1), Gene(120, 2), Gene(300, 3)];
            var flank = Generator.GetRandomDNA(500, 4);
            var dna = flank + genes[0] + flank + genes[1] + flank + genes[2] + flank;
            int a = 500, b = a + genes[0].Length + 500, c = b + genes[1].Length + 500;
            var places = new List<PlacedCds>
            {
                new(a, a + genes[0].Length, false, 7, "first"), new(b, b + genes[1].Length, false, -1, "second"), new(c, c + genes[2].Length, false, 9, null),
            };
            var layer = RecordGeneLayer.FromRecord(dna, RecordGeneLayer.Usable(places, dna.Length), ZCurveGeneProfile.standardCode);
            Assert.That(layer.Residues.Genes, Is.EqualTo(layer.Genes.Genes), "same genes, same order");

            long id = await ThrowawayDatabase.InsertRecordAsync("residue-layer", "RL000001", dna.Length, "bacterium");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await RecordGeneLayer.WriteAsync(connection, transaction, id, layer, GeneNames.BvBrc);
                await transaction.CommitAsync();
            }

            var codon = await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id);
            var residue = await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id);
            Assert.That(residue!.Genes, Is.EqualTo(codon!.Genes), "read back in the same order");
            for (int g = 0; g < residue.Genes.Count; g++)
                Assert.That(residue.WindowsOf(g), Is.EqualTo(layer.Residues.WindowsOf(g)), $"gene {g}'s windows");
            Assert.That(residue.ToBinary(), Is.EqualTo(GeneProfiles.InStoredOrder(layer.Residues).ToBinary()));

            await using (var buckets = ThrowawayDatabase.DataSource.CreateCommand(
                "select array_agg(bucket order by bucket) from gene_profile_residue where sequence_id = $1"))
            {
                buckets.Parameters.AddWithValue(id);
                var codonBuckets = layer.Genes.Genes.Select(g => (short)GeneProfiles.BucketOf(g.Residues)).Append((short)0).Distinct().Order();
                Assert.That(await buckets.ExecuteScalarAsync(), Is.EqualTo(codonBuckets.ToArray()), "the codon layer's buckets");
            }
            foreach (var table in GeneProfiles.Tables)
                Assert.That((await GeneProfiles.VerifyAsync(ThrowawayDatabase.DataSource, table: table)).Mismatches, Is.Empty, table);
        }

        [Test]
        public async Task ProfilesOfDifferentGenesAreRefused()
        {
            var dna = Gene(400, 5) + Generator.GetRandomDNA(300, 6) + Gene(200, 7);
            var codon = ZCurveCodonProfile.FromRecord(dna, [(0, 1_206, false, -1)]);
            var residue = ZCurveResidueProfile.FromRecord(dna, [(0, 1_206, false, -1), (1_506, dna.Length, false, -1)]);
            long id = await ThrowawayDatabase.InsertRecordAsync("residue-layer", "RL000002", dna.Length, "bacterium");
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            Assert.ThrowsAsync<ArgumentException>(() => GeneProfiles.WriteAsync(connection, transaction, id, codon, residue));
        }
    }
}
