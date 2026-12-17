using System.Security.Cryptography;
using System.Text;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>The residue pass (L41 phase 3b): records stored before migration 0030 get residue rows of exactly their stored codon genes.</summary>
    public class ResidueBackfillTests
    {
        private static readonly string gene = "ATG" + string.Concat(Enumerable.Repeat("GCTGAAAAACTGTTTCCG", 120)) + "TAA";

        // The stored codon genes of a record, as the gene pass built and stored them (read back through the buckets).
        private static IReadOnlyList<ZCurveGeneProfile.Gene> StoredCodon(string dna, IEnumerable<BvBrcCds> cds) =>
            GeneBackfillTests.ReadBack(RecordGeneLayer.FromRecord(dna, RecordGeneLayer.Usable(cds.Select(GeneBackfill.Placed), dna.Length),
                ZCurveGeneProfile.standardCode).Genes).Genes;

        [Test]
        public void AMatchingRecordGetsResidueRowsOfItsStoredGenes()
        {
            var flank = Generator.GetRandomDNA(800, 31);
            var dna = flank + gene + flank + gene[..363] + "TAA" + flank;
            BvBrcCds[] cds =
            [
                new("REC1", 800, 800 + gene.Length, false, "PGF_00421071", "first"),
                new("REC1", 1_600 + gene.Length, 1_600 + gene.Length + 366, false, null, "second"),
            ];
            var stored = StoredCodon(dna, cds);

            var result = ResidueBackfill.Compute(new StringReader($">accn|REC1\n{dna}\n"), [Stored(1, "REC1", dna)], cds,
                new Dictionary<long, IReadOnlyList<ZCurveGeneProfile.Gene>> { [1] = stored }).Single();

            Assert.That(result.Status, Is.EqualTo(GeneResiduePass.Done));
            Assert.That(result.Residues!.Genes, Is.EqualTo(stored), "the stored codon genes, families and order included");
            Assert.That(result.Residues.WindowsOf(0), Is.EqualTo(ZCurveResidueProfile.FromRecord(dna, [(800, 800 + gene.Length, false, 421071)]).WindowsOf(0)));
        }

        [Test]
        public void ChangedCodingSequencesWriteNothing()
        {
            var flank = Generator.GetRandomDNA(800, 32);
            var dna = flank + gene + flank + gene + flank;
            BvBrcCds[] then = [new("REC1", 800, 800 + gene.Length, false, null, null), new("REC1", 1_600 + gene.Length, 1_600 + 2 * gene.Length, false, null, null)];
            BvBrcCds[] now = [then[0]];

            var result = ResidueBackfill.Compute(new StringReader($">accn|REC1\n{dna}\n"), [Stored(1, "REC1", dna)], now,
                new Dictionary<long, IReadOnlyList<ZCurveGeneProfile.Gene>> { [1] = StoredCodon(dna, then) }).Single();

            Assert.That((result.Status, result.Residues), Is.EqualTo((GeneResiduePass.GenesDiffer, (ZCurveResidueProfile?)null)));
            Assert.That(result.Detail, Does.Contain("2 stored genes, 1 rebuilt"));
        }

        [Test]
        public void MismatchedAndMissingRecordsAreRecorded()
        {
            var kept = Generator.GetRandomDNA(3_000, 33);
            var changed = Generator.GetRandomDNA(3_000, 34);
            var download = $">accn|CHANGED\n{changed[..2999]}{(changed[^1] == 'A' ? 'C' : 'A')}\n";
            var results = ResidueBackfill.Compute(new StringReader(download), [Stored(2, "CHANGED", changed), Stored(3, "GONE", kept)], [],
                new Dictionary<long, IReadOnlyList<ZCurveGeneProfile.Gene>>()).ToDictionary(r => r.SequenceId);
            Assert.That((results[2].Status, results[3].Status), Is.EqualTo((GeneResiduePass.Mismatch, GeneResiduePass.Missing)));
        }

        // A frameshift product and its short form share a start; BV-BRC lists them in one order now and listed them in the other when the
        // codon layer was stored. The residue genes come back in the stored order, so gene indices agree across the layers.
        [Test]
        public void GenesSharingAStartKeepTheStoredOrder()
        {
            var flank = Generator.GetRandomDNA(800, 35);
            var dna = flank + gene + flank;
            BvBrcCds shortForm = new("REC1", 800, 800 + 363, false, null, "short"), longForm = new("REC1", 800, 800 + gene.Length, false, null, "long");
            var stored = StoredCodon(dna, [longForm, shortForm]);
            var residues = ResidueBackfill.InStoredOrder(stored,
                new[] { shortForm, longForm }.Select(c => (0, c.Start, c.End, c.Reverse, ZCurveGeneProfile.CodingSequence(dna, c.Start, c.End, c.Reverse))).ToList(),
                ZCurveGeneProfile.standardCode).Residues;
            Assert.That(residues!.Genes, Is.EqualTo(stored));
            Assert.That(GeneProfiles.InStoredOrder(residues).Genes, Is.EqualTo(stored), "and so when read back");
        }

        // Splice isoforms of a eukaryote gene often share their start, end and strand: one skips an exon (fewer residues, more intron), or two
        // differ only in where an exon lies (same residues and introns). Each stored gene must get its own isoform's sequence, the full ties
        // in CDS order as the codon layer kept them (the local pass, 2026-12-16: 17 NCBI records came out genes_differ before this).
        [Test]
        public void IsoformsSharingASpanEachKeepTheirOwnSequence()
        {
            string Codons(int seed) => string.Concat(Generator.GetRandomDNA(450, seed).Chunk(3).Select(c => new string(c))
                .Select(c => c is "TAA" or "TAG" or "TGA" ? "TCA" : c));
            string first = Codons(37), second = Codons(38), other = Codons(39);
            string full = "ATG" + first + second + "TAA", skipped = "ATG" + first + "TAA", shifted = "ATG" + other + second + "TAA";
            const int start = 1_000;
            int end = start + full.Length + 600;
            var coding = new[] { full, skipped, shifted }.Select(g => (0, start, end, false, g)).ToList();
            var stored = GeneProfiles.InStoredOrder(ZCurveCodonProfile.FromCodingSequences(
                coding.Select(c => (c.Item1, c.start, c.end, c.Item4, ZCurveGeneProfile.NoFamily, c.g)))).Genes;

            var residues = ResidueBackfill.InStoredOrder(stored, coding, ZCurveGeneProfile.standardCode).Residues;

            Assert.That(residues!.Genes, Is.EqualTo(stored));
            var expected = stored.Select(g => g.Residues < stored.Max(s => s.Residues) ? skipped : null).ToArray();
            var fullLength = Enumerable.Range(0, stored.Count).Where(g => expected[g] is null).ToArray();
            (expected[fullLength[0]], expected[fullLength[1]]) = (full, shifted);
            for (int g = 0; g < stored.Count; g++)
                Assert.That(residues.WindowsOf(g), Is.EqualTo(ZCurveResidueProfile.FromCodingSequences([(0, start, end, false, ZCurveGeneProfile.NoFamily, expected[g]!)]).WindowsOf(0)),
                    $"gene {g} is built from its own isoform");
        }

        [Test]
        public async Task PendingAreRecordsWithCodonRowsOnly()
        {
            var flank = Generator.GetRandomDNA(500, 36);
            var dna = flank + gene + flank;
            var layer = RecordGeneLayer.FromRecord(dna, [new PlacedCds(500, 500 + gene.Length, false, -1, null)], ZCurveGeneProfile.standardCode);
            long codonOnly = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "RESPEND01", dna.Length, "bacterium");
            long both = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "RESPEND02", dna.Length, "bacterium");
            long judged = await ThrowawayDatabase.InsertRecordAsync(GenomeIngestor.Provider, "RESPEND03", dna.Length, "bacterium");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await GeneProfiles.WriteAsync(connection, transaction, codonOnly, layer.Genes);
                await GeneProfiles.WriteAsync(connection, transaction, both, layer.Genes, layer.Residues);
                await GeneProfiles.WriteAsync(connection, transaction, judged, layer.Genes);
                await GeneResiduePass.WriteAsync(connection, transaction, judged, GeneResiduePass.GenesDiffer, "test");
                await transaction.CommitAsync();
            }

            using var client = new BvBrcClient(null);
            var pending = await new ResidueBackfill(ThrowawayDatabase.DataSource, client, retry: false).PendingGenomesAsync(1_000_000, null);
            var retried = await new ResidueBackfill(ThrowawayDatabase.DataSource, client, retry: true).PendingGenomesAsync(1_000_000, null);
            Assert.That(pending.Where(a => a.StartsWith("RESPEND")), Is.EquivalentTo(new[] { "RESPEND01" }));
            Assert.That(retried.Where(a => a.StartsWith("RESPEND")), Is.EquivalentTo(new[] { "RESPEND01", "RESPEND03" }), "--retry takes the judged ones not done again");

            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await GeneProfiles.WriteAsync(connection, transaction, codonOnly, layer.Residues);
                await GeneResiduePass.WriteAsync(connection, transaction, codonOnly, GeneResiduePass.Done, null);
                await transaction.CommitAsync();
            }
            var after = await new ResidueBackfill(ThrowawayDatabase.DataSource, client, retry: true).PendingGenomesAsync(1_000_000, null);
            Assert.That(after.Where(a => a.StartsWith("RESPEND")), Is.EquivalentTo(new[] { "RESPEND03" }));
            Assert.That((await GeneResiduePass.CountsAsync(ThrowawayDatabase.DataSource))[GeneResiduePass.Done], Is.GreaterThanOrEqualTo(1));
        }

        private static StoredGeneRecord Stored(long id, string recordId, string dna)
        {
            using var reader = new SequenceFeatureReader(new StringReader(dna));
            while (reader.Read(new char[4096], 0, 4096) > 0) { }
            var (_, dinucleotides) = reader.Finish();
            return new StoredGeneRecord(id, recordId, SHA256.HashData(Encoding.ASCII.GetBytes(dna)), dinucleotides, true, null);
        }
    }
}
