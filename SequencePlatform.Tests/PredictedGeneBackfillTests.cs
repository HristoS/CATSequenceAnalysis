using System.Security.Cryptography;
using System.Text;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// The predicted gene pass with --again (2026-12-30): after the nested-gene rule it takes the records that already have a predicted
    /// layer, reads how many genes they hold, and writes the layer anew over the stored one. And which records the plain pass is owed.
    /// </summary>
    public class PredictedGeneBackfillTests
    {
        private static readonly string gene = "ATG" + string.Concat(Enumerable.Repeat("GCTGAAAAACTGTTTCCG", 120)) + "TAA";

        private static readonly GeneFinders noProdigal = GeneFinders.Default(new ProdigalRunner(["prodigal-not-installed"], Path.GetTempPath()));

        private static async Task<long> InsertAsync(string accession, string? genesFrom, string family = "Picornaviridae",
            string? finder = null)
        {
            var flank = Generator.GetRandomDNA(500, 41);
            var dna = flank + gene + flank;
            long id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, accession, dna.Length);
            await using (var command = ThrowawayDatabase.DataSource.CreateCommand("update sequence_record set tax_family = $2 where id = $1"))
            {
                command.Parameters.AddWithValue(id);
                command.Parameters.AddWithValue(family);
                await command.ExecuteNonQueryAsync();
            }
            if (genesFrom is null)
            {
                await SetKmerStatusAsync(id, ProteinKmers.NoCds);
                return id;
            }
            var layer = RecordGeneLayer.FromRecord(dna, [new PlacedCds(500, 500 + gene.Length, false, ZCurveGeneProfile.NoFamily, null)], ZCurveGeneProfile.standardCode);
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await RecordGeneLayer.WriteAsync(connection, transaction, id, layer, genesFrom, finder);
            await transaction.CommitAsync();
            return id;
        }

        private static async Task SetKmerStatusAsync(long id, string status)
        {
            await using var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            foreach (var k in ProteinKmers.Ks) await ProteinKmers.WriteAsync(connection, transaction, id, k, status, null, null);
            await transaction.CommitAsync();
        }

        /// <summary>A further record on the source another one lies on: a genome of several records.</summary>
        private static async Task<long> InsertOnSameGenomeAsync(long sibling, string recordId, string kind)
        {
            await using var command = ThrowawayDatabase.DataSource.CreateCommand(
                "insert into sequence_record (source_id, record_id, name, kind, data_class, length_bp) " +
                "select source_id, $2, 'test ' || $2, $3, 'public_microbe', 5000 from sequence_record where id = $1 returning id");
            command.Parameters.AddWithValue(sibling);
            command.Parameters.AddWithValue(recordId);
            command.Parameters.AddWithValue(kind);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        [Test]
        public async Task AgainTakesPredictedLayersOnlyAndTheOldestFirst()
        {
            await InsertAsync("AGAIN01", GenePrediction.Source, finder: GeneFinder.OrfRule);
            long old = await InsertAsync("AGAIN02", GenePrediction.Source, finder: GeneFinder.OrfRule);
            await InsertAsync("AGAIN03", GeneNames.BvBrc);
            await InsertAsync("AGAIN04", null);
            await InsertAsync("AGAIN05", GenePrediction.Source, family: "Straboviridae", finder: GeneFinder.Prodigal);
            await using (var command = ThrowawayDatabase.DataSource.CreateCommand("update gene_name set checked_at = now() - interval '2 days' where sequence_id = $1"))
            {
                command.Parameters.AddWithValue(old);
                await command.ExecuteNonQueryAsync();
            }

            using var client = new BvBrcClient(null);
            var owed = await new PredictedGeneBackfill(ThrowawayDatabase.DataSource, client, noProdigal).PendingGenomesAsync(1_000_000, null);
            var again = await new PredictedGeneBackfill(ThrowawayDatabase.DataSource, client, noProdigal, again: true).PendingGenomesAsync(1_000_000, null);
            Assert.That(owed.Where(a => a.StartsWith("AGAIN")), Is.EquivalentTo(new[] { "AGAIN04" }), "without --again only the record with no layer is owed");
            Assert.That(again.Where(a => a.StartsWith("AGAIN")), Is.EqualTo(new[] { "AGAIN02", "AGAIN01" }),
                "--again takes the ORF rule's layers, the one rewritten longest ago first, and never an annotated layer, a record with none, or Prodigal's");
        }

        [Test]
        public async Task APredictionIsOwedOnlyWhereTheProviderWasAskedAndAnnotatesNothing()
        {
            await InsertAsync("OWED01", null, family: "Straboviridae");
            await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "OWED02", 5_000);
            await SetKmerStatusAsync(await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "OWED03", 5_000), ProteinKmers.NoPrediction);
            await SetKmerStatusAsync(await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "OWED04", 5_000, "eukaryote"), ProteinKmers.NoCds);
            await SetKmerStatusAsync(await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "OWED05", 5_000, "bacterium"), ProteinKmers.NoCds);
            long annotated = await InsertAsync("OWED06", GeneNames.BvBrc);
            await SetKmerStatusAsync(await InsertOnSameGenomeAsync(annotated, "OWED06-plasmid", "plasmid"), ProteinKmers.NoCds);

            using var client = new BvBrcClient(null);
            var owed = await new PredictedGeneBackfill(ThrowawayDatabase.DataSource, client, noProdigal).PendingGenomesAsync(1_000_000, null);

            Assert.That(owed.Where(a => a.StartsWith("OWED")), Is.EqualTo(new[] { "OWED01", "OWED05" }),
                "not one the gene pass hasn't asked about, one already predicted without a gene, a eukaryote, or a plasmid of an annotated genome");
        }

        [Test]
        public async Task ARecordWithoutAPredictedGeneIsMarkedAndNotOwedAgain()
        {
            // No ATG on either strand, so no ORF can start.
            var dna = string.Concat(Enumerable.Repeat("GCC", 400));
            long id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "NOGENE01", dna.Length);
            await SetKmerStatusAsync(id, ProteinKmers.NoCds);
            using var client = new BvBrcClient(null);
            var backfill = new PredictedGeneBackfill(ThrowawayDatabase.DataSource, client, noProdigal);
            Assert.That(await backfill.PendingGenomesAsync(1_000_000, null), Does.Contain("NOGENE01"));

            var computed = await PredictedGeneBackfill.ComputeAsync(new StringReader($">accn|REC1\n{dna}\n"), [Stored(id, "REC1", dna)], noProdigal);
            await backfill.WriteAsync(computed);

            Assert.That((computed.Single().Result.Status, computed.Single().Layer), Is.EqualTo(("none", (RecordGenes?)null)));
            Assert.That(await backfill.PendingGenomesAsync(1_000_000, null), Does.Not.Contain("NOGENE01"));
            Assert.That(await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id), Is.Null);
        }

        [Test]
        public async Task AgainWritesTheNewLayerOverTheStoredOne()
        {
            // The host alone is what longest-first predicted; the nested gene inside it is what the new rule adds.
            var dna = GenePredictionTests.Host(100, GenePredictionTests.Nested(120, 3), 200);
            long id = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "AGAINWRITE", dna.Length);
            var old = RecordGeneLayer.FromRecord(dna, [new PlacedCds(0, dna.Length, false, ZCurveGeneProfile.NoFamily, null)], ZCurveGeneProfile.standardCode);
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await RecordGeneLayer.WriteAsync(connection, transaction, id, old, GenePrediction.Source, GeneFinder.OrfRule);
                await transaction.CommitAsync();
            }

            using var client = new BvBrcClient(null);
            var backfill = new PredictedGeneBackfill(ThrowawayDatabase.DataSource, client, noProdigal, again: true);
            var counts = await backfill.StoredGeneCountsAsync([id]);
            Assert.That(counts[id], Is.EqualTo(1), "the stored layer holds the host only");

            var all = await PredictedGeneBackfill.ComputeAsync(new StringReader($">accn|REC1\n{dna}\n"), [Stored(id, "REC1", dna)], noProdigal, counts);
            var computed = all.Single();
            Assert.That((computed.Result.Status, computed.Result.Genes, computed.Result.StoredGenes), Is.EqualTo((ProteinKmers.Done, 2, 1)));

            await backfill.WriteAsync(all);

            Assert.That((await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id))!.Genes, Has.Count.EqualTo(2), "the profile rows were replaced, not added to");
            Assert.That((await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id))!.Genes, Has.Count.EqualTo(2), "both layers");
            await using var names = ThrowawayDatabase.DataSource.CreateCommand(
                "select n.source, cardinality(n.names), k.gene_count, k.status, n.finder from gene_name n join protein_kmer k on k.sequence_id = n.sequence_id and k.k = 4 where n.sequence_id = $1");
            names.Parameters.AddWithValue(id);
            await using var reader = await names.ExecuteReaderAsync();
            Assert.That(await reader.ReadAsync(), "one name row and one 4-mer row");
            Assert.That((reader.GetString(0), reader.GetInt32(1), reader.GetInt32(2), reader.GetString(3), reader.GetString(4)),
                Is.EqualTo((GenePrediction.Source, 2, 2, ProteinKmers.Predicted, GeneFinder.OrfRule)), "names and k-mers follow the new genes");
            Assert.That(await reader.ReadAsync(), Is.False);
        }

        [Test]
        public async Task AgainWithoutStoredCountsReportsZeroStoredGenes()
        {
            var dna = GenePredictionTests.Host(100, GenePredictionTests.Nested(120, 3), 200);
            var computed = (await PredictedGeneBackfill.ComputeAsync(new StringReader($">accn|REC1\n{dna}\n"), [Stored(7, "REC1", dna)], noProdigal)).Single();
            Assert.That((computed.Result.Genes, computed.Result.StoredGenes), Is.EqualTo((2, 0)), "the plain pass doesn't read them");
        }

        private static StoredGeneRecord Stored(long id, string recordId, string dna)
        {
            using var reader = new SequenceFeatureReader(new StringReader(dna));
            while (reader.Read(new char[4096], 0, 4096) > 0) { }
            var (_, dinucleotides) = reader.Finish();
            return new StoredGeneRecord(id, recordId, SHA256.HashData(Encoding.ASCII.GetBytes(dna)), dinucleotides, false, null, "virus", "Picornaviridae");
        }
    }
}
