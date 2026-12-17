using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>What the residue pass found for one record; Residues is the profile written when the status is done.</summary>
    internal sealed record RecordResidueResult(long SequenceId, string Status, string? Detail, ZCurveResidueProfile? Residues);

    /// <summary>
    /// The residue gene layer (L41 phase 3b, migration 0030) for BV-BRC records stored before 0030, which have codon rows only. Each genome
    /// is downloaded again and checked against what was profiled (same SHA-256 and dinucleotide counts); its coding sequences are listed
    /// again and filtered by <see cref="RecordGeneLayer.Usable"/>, and the record's genes are profiled as <see cref="ZCurveResidueProfile"/>.
    /// The rebuilt gene list must equal the stored codon one, gene for gene and in its order, so gene indices (names, matching, hits) mean
    /// the same in both layers; when it doesn't, nothing but the outcome is written (<see cref="GeneResiduePass.GenesDiffer"/>). One
    /// transaction per genome; the file is deleted as soon as it's read; no base and no protein is stored. Modelled on W3b's codon pass
    /// (CodonBackfill, commit df4e35f).
    /// </summary>
    internal sealed class ResidueBackfill
    {
        private readonly NpgsqlDataSource dataSource;
        private readonly BvBrcClient client;
        private readonly bool retry;

        /// <param name="retry">Also judge again the records whose outcome wasn't done.</param>
        public ResidueBackfill(NpgsqlDataSource dataSource, BvBrcClient client, bool retry)
        {
            this.dataSource = dataSource;
            this.client = client;
            this.retry = retry;
        }

        /// <summary>BV-BRC genomes with a public record still pending; with a seed, in a fixed random order (a trial sample).</summary>
        public async Task<List<string>> PendingGenomesAsync(int limit, int? seed)
        {
            await using var command = dataSource.CreateCommand(
                "select s.accession from sequence_source s where s.provider = $1 and s.owner_id is null and exists (" +
                "  select 1 from sequence_record r where r.source_id = s.id and " + GeneResiduePass.PendingSql("$2") + ") " +
                (seed is null ? "order by s.id " : "order by md5(s.accession || $4) ") + "limit $3");
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(retry);
            command.Parameters.AddWithValue(limit);
            if (seed is not null) command.Parameters.AddWithValue(seed.Value.ToString());
            var genomes = new List<string>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) genomes.Add(reader.GetString(0));
            return genomes;
        }

        public Task<Dictionary<string, List<BvBrcCds>>> CodingSequencesAsync(IReadOnlyCollection<string> genomeIds) =>
            client.ListCodingSequencesAsync(genomeIds);

        /// <returns>One result per pending record of the genome.</returns>
        public async Task<List<RecordResidueResult>> BackfillAsync(string genomeId, IReadOnlyList<BvBrcCds> codingSequences)
        {
            var stored = await StoredAsync(genomeId);
            if (stored.Count == 0) return new List<RecordResidueResult>();
            var codon = new Dictionary<long, IReadOnlyList<ZCurveGeneProfile.Gene>>();
            foreach (var record in stored)
                if (await GeneProfiles.ReadAsync(dataSource, record.SequenceId) is { } profile) codon[record.SequenceId] = profile.Genes;

            var file = await client.DownloadFastaAsync(genomeId);
            List<RecordResidueResult> results;
            try
            {
                using var fasta = File.OpenText(file.Path);
                results = Compute(fasta, stored, codingSequences, codon);
            }
            finally
            {
                File.Delete(file.Path);
            }

            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            foreach (var result in results)
            {
                if (result.Status == GeneResiduePass.Done && !await GeneProfiles.WriteAsync(connection, transaction, result.SequenceId, result.Residues!))
                    throw new InvalidOperationException($"A residue gene profile bucket of record {result.SequenceId} is over {GeneProfiles.MaxRowBytes:N0} bytes.");
                await GeneResiduePass.WriteAsync(connection, transaction, result.SequenceId, result.Status, result.Detail);
            }
            await transaction.CommitAsync();
            return results;
        }

        /// <summary>
        /// Reads every record of the FASTA once. A stored record whose download matches it gets its residue profile, done when its genes are
        /// the stored codon ones in their order. One that doesn't match is mismatch, one missing from the file is missing.
        /// </summary>
        public static List<RecordResidueResult> Compute(TextReader fasta, IReadOnlyList<StoredGeneRecord> stored, IReadOnlyList<BvBrcCds> codingSequences,
            IReadOnlyDictionary<long, IReadOnlyList<ZCurveGeneProfile.Gene>> codon)
        {
            var byId = stored.ToDictionary(s => s.RecordId, StringComparer.Ordinal);
            var onRecord = codingSequences.GroupBy(c => c.Accession, StringComparer.Ordinal).ToDictionary(g => g.Key, g => g.OrderBy(c => c.Start).ToList(), StringComparer.Ordinal);
            var results = new List<RecordResidueResult>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (headerId, _, stream) in FastaReader.ReadRecordStreams(fasta))
            {
                var sequence = stream.ReadToEnd();
                var recordId = GenomeIngestor.RecordId(headerId);
                if (!byId.TryGetValue(recordId, out var record) || !seen.Add(recordId)) continue;
                if (!GeneBackfill.MatchesStored(sequence, record).Same)
                {
                    results.Add(new(record.SequenceId, GeneResiduePass.Mismatch, null, null));
                    continue;
                }

                var usable = RecordGeneLayer.Usable((onRecord.GetValueOrDefault(recordId) ?? new List<BvBrcCds>()).Select(GeneBackfill.Placed), sequence.Length);
                var coding = usable.Select(c => (0, c.Start, c.End, c.Reverse, ZCurveGeneProfile.CodingSequence(sequence, c.Start, c.End, c.Reverse))).ToList();
                var (residues, difference) = InStoredOrder(codon.GetValueOrDefault(record.SequenceId) ?? [], coding, GeneBackfill.GeneticCodeOf(record.TaxOrder));
                results.Add(residues is null
                    ? new(record.SequenceId, GeneResiduePass.GenesDiffer, difference, null)
                    : new(record.SequenceId, GeneResiduePass.Done, null, residues));
            }
            results.AddRange(stored.Where(s => !seen.Contains(s.RecordId)).Select(s => new RecordResidueResult(s.SequenceId, GeneResiduePass.Missing, null, null)));
            return results;
        }

        /// <summary>
        /// The residue profile of a record's coding sequences, its genes in exactly the stored codon order, each keeping the stored gene's
        /// family; or null and where the gene lists part. The genes are rebuilt from every coding sequence first and compared in one full
        /// order (<see cref="Difference"/>); then the profile is built from the stored genes' own sequences in their stored order, so genes
        /// sharing a start (a frameshift product and its short form, isoforms) keep the codon layer's order whatever order the provider lists
        /// them in today.
        /// </summary>
        internal static (ZCurveResidueProfile? Residues, string? Difference) InStoredOrder(IReadOnlyList<ZCurveGeneProfile.Gene> stored,
            IReadOnlyList<(int Chromosome, int Start, int End, bool Reverse, string Gene)> coding, string geneticCode)
        {
            var families = new Dictionary<(int, int, int, bool), int>();
            foreach (var g in stored) families.TryAdd((g.Chromosome, g.Start, g.End, g.Reverse), g.Family);
            int FamilyOf((int Chromosome, int Start, int End, bool Reverse, string Gene) c) =>
                families.GetValueOrDefault((c.Chromosome, c.Start, c.End, c.Reverse), ZCurveGeneProfile.NoFamily);

            var rebuilt = ZCurveResidueProfile.FromCodingSequences(coding.Select(c => (c.Chromosome, c.Start, c.End, c.Reverse, FamilyOf(c), c.Gene)), geneticCode);
            if (Difference(stored, rebuilt.Genes) is { } difference) return (null, difference);

            // Splice isoforms can share a span, so a gene's sequence is found by its span and introns together (which fix its length);
            // isoforms equal in both (exons in other places) are taken in CDS order, the order the codon layer kept them in. Anything else
            // that comes back out of order fails the check below.
            var sequencesAt = new Dictionary<(int, int, int, bool, int), Queue<string>>();
            foreach (var c in coding)
            {
                var key = (c.Chromosome, c.Start, c.End, c.Reverse, c.End - c.Start - c.Gene.Length);
                if (!sequencesAt.TryGetValue(key, out var sequences)) sequencesAt[key] = sequences = new Queue<string>();
                sequences.Enqueue(c.Gene);
            }
            var ordered = GeneProfiles.InStoredOrder(ZCurveResidueProfile.FromCodingSequences(
                stored.Select(g => (g.Chromosome, g.Start, g.End, g.Reverse, g.Family,
                    sequencesAt[(g.Chromosome, g.Start, g.End, g.Reverse, g.Introns)].Dequeue())).ToList(), geneticCode));
            return ordered.Genes.SequenceEqual(stored) ? (ordered, null) : (null, "the same genes, but they don't come back in the stored order");
        }

        /// <summary>Where a rebuilt gene list departs from the stored codon one, in words; null when they hold the same genes.</summary>
        internal static string? Difference(IReadOnlyList<ZCurveGeneProfile.Gene> storedGenes, IReadOnlyList<ZCurveGeneProfile.Gene> rebuiltGenes)
        {
            // Genes sharing a start are ordered by the CDS list in a freshly built profile but by storage bucket in one read back, so the
            // lists are compared in one full order.
            var stored = Canonical(storedGenes);
            var rebuilt = Canonical(rebuiltGenes);
            int common = Math.Min(stored.Count, rebuilt.Count);
            for (int g = 0; g < common; g++)
                if (stored[g] != rebuilt[g])
                    return $"{stored.Count:N0} stored genes, {rebuilt.Count:N0} rebuilt; first difference at gene {g + 1:N0}: " +
                        $"stored {Describe(stored[g])}, rebuilt {Describe(rebuilt[g])}";
            return stored.Count == rebuilt.Count ? null : $"{stored.Count:N0} stored genes, {rebuilt.Count:N0} rebuilt; the first {common:N0} agree";
        }

        private static List<ZCurveGeneProfile.Gene> Canonical(IReadOnlyList<ZCurveGeneProfile.Gene> genes) =>
            genes.Select(g => g with { FirstWindow = 0 }).OrderBy(g => g.Chromosome).ThenBy(g => g.Start).ThenBy(g => g.End).ThenBy(g => g.Reverse)
                .ThenBy(g => g.Residues).ThenBy(g => g.Introns).ThenBy(g => g.WindowCount).ThenBy(g => g.Family).ToList();

        private static string Describe(ZCurveGeneProfile.Gene gene) =>
            $"{gene.Chromosome}:{gene.Start}-{gene.End}{(gene.Reverse ? " reverse" : "")} {gene.Residues} aa, {gene.WindowCount} windows";

        private async Task<List<StoredGeneRecord>> StoredAsync(string genomeId)
        {
            await using var command = dataSource.CreateCommand(
                "select r.id, r.record_id, r.sequence_sha256, r.dinucleotide_counts, r.tax_order " +
                "from sequence_record r join sequence_source s on s.id = r.source_id where s.provider = $1 and s.accession = $2 and " +
                GeneResiduePass.PendingSql("$3"));
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(genomeId);
            command.Parameters.AddWithValue(retry);
            var stored = new List<StoredGeneRecord>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                stored.Add(new StoredGeneRecord(reader.GetInt64(0), reader.GetString(1),
                    reader.IsDBNull(2) ? null : reader.GetFieldValue<byte[]>(2), reader.IsDBNull(3) ? null : reader.GetFieldValue<long[]>(3),
                    HasHexamers: true, reader.IsDBNull(4) ? null : reader.GetString(4)));
            return stored;
        }
    }
}
