using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>
    /// What the codon pass found for one record. Proteins, one per gene in the profile's order, are kept only in memory, for the trial's
    /// self-search check.
    /// </summary>
    internal sealed record RecordCodonResult(long SequenceId, string Status, string? Detail, ZCurveCodonProfile? Genes, List<string> Proteins);

    /// <summary>One protein of the codon pass's self-search check: its record's codon profile and its gene there. Memory only.</summary>
    internal sealed record CodonCheck(string Source, long SequenceId, ZCurveCodonProfile Genes, int Gene, string Protein);

    /// <summary>
    /// The codon gene layer for BV-BRC records that have the classic one (W3b phase 3, 2026-11-25; the author's decision: the codon profile
    /// becomes the only gene profile). Each genome is downloaded again and checked against what was profiled (same SHA-256 and dinucleotide
    /// counts); its coding sequences are listed again and filtered by the same rule as <see cref="GeneBackfill"/>, and the record's genes are
    /// profiled as <see cref="ZCurveCodonProfile"/>. The rebuilt gene list must equal the stored classic one, gene for gene, so gene indices
    /// (and with them gene names, matching and hits) mean the same in both layers; when it doesn't, nothing but the outcome is written
    /// (<see cref="GeneCodonPass.GenesDiffer"/>). One transaction per genome; the file is deleted as soon as it's read; no base and no
    /// protein is stored.
    /// </summary>
    internal sealed class CodonBackfill
    {
        private readonly NpgsqlDataSource dataSource;
        private readonly BvBrcClient client;
        private readonly bool retry;

        /// <param name="retry">Also judge again the records whose outcome wasn't done.</param>
        public CodonBackfill(NpgsqlDataSource dataSource, BvBrcClient client, bool retry)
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
                "  select 1 from sequence_record r where r.source_id = s.id and " + GeneCodonPass.PendingSql("$2") + ") " +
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
        public async Task<List<RecordCodonResult>> BackfillAsync(string genomeId, IReadOnlyList<BvBrcCds> codingSequences)
        {
            var stored = await StoredAsync(genomeId);
            if (stored.Count == 0) return new List<RecordCodonResult>();
            var classic = new Dictionary<long, ZCurveGeneProfile>();
            foreach (var record in stored)
                if (await GeneProfiles.ReadAsync(dataSource, record.SequenceId) is { } profile) classic[record.SequenceId] = profile;

            var file = await client.DownloadFastaAsync(genomeId);
            List<RecordCodonResult> results;
            try
            {
                using var fasta = File.OpenText(file.Path);
                results = Compute(fasta, stored, codingSequences, classic);
            }
            finally
            {
                File.Delete(file.Path);
            }

            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            foreach (var result in results)
            {
                if (result.Status == GeneCodonPass.Done && !await GeneProfiles.WriteAsync(connection, transaction, result.SequenceId, result.Genes!))
                    throw new InvalidOperationException($"A codon gene profile bucket of record {result.SequenceId} is over {GeneProfiles.MaxRowBytes:N0} bytes.");
                await GeneCodonPass.WriteAsync(connection, transaction, result.SequenceId, result.Status, result.Detail);
            }
            await transaction.CommitAsync();
            return results;
        }

        /// <summary>
        /// Reads every record of the FASTA once. A stored record whose download matches it gets its codon profile, each gene keeping the
        /// family of the stored classic gene at the same place, and is done when the gene list equals the classic one. One that doesn't
        /// match is mismatch, one missing from the file is missing.
        /// </summary>
        public static List<RecordCodonResult> Compute(TextReader fasta, IReadOnlyList<StoredGeneRecord> stored, IReadOnlyList<BvBrcCds> codingSequences,
            IReadOnlyDictionary<long, ZCurveGeneProfile> classic)
        {
            var byId = stored.ToDictionary(s => s.RecordId, StringComparer.Ordinal);
            var onRecord = codingSequences.GroupBy(c => c.Accession, StringComparer.Ordinal).ToDictionary(g => g.Key, g => g.OrderBy(c => c.Start).ToList(), StringComparer.Ordinal);
            var results = new List<RecordCodonResult>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (headerId, _, stream) in FastaReader.ReadRecordStreams(fasta))
            {
                var sequence = stream.ReadToEnd();
                var recordId = GenomeIngestor.RecordId(headerId);
                if (!byId.TryGetValue(recordId, out var record) || !seen.Add(recordId)) continue;
                if (!GeneBackfill.MatchesStored(sequence, record).Same)
                {
                    results.Add(Failed(record.SequenceId, GeneCodonPass.Mismatch, null));
                    continue;
                }

                var code = GeneBackfill.GeneticCodeOf(record.TaxOrder);
                var usable = GeneBackfill.UsableCodingSequences(onRecord.GetValueOrDefault(recordId) ?? new List<BvBrcCds>(), sequence.Length);
                var old = classic.GetValueOrDefault(record.SequenceId);
                var families = new Dictionary<(int, int, bool), int>();
                foreach (var g in old?.Genes ?? []) families.TryAdd((g.Start, g.End, g.Reverse), g.Family);
                var genes = ZCurveCodonProfile.FromRecord(sequence,
                    usable.Select(c => (c.Start, c.End, c.Reverse, families.GetValueOrDefault((c.Start, c.End, c.Reverse), ZCurveGeneProfile.NoFamily))), code);
                if (Difference(old?.Genes ?? [], genes.Genes) is { } difference)
                {
                    results.Add(Failed(record.SequenceId, GeneCodonPass.GenesDiffer, difference));
                    continue;
                }

                var proteinAt = new Dictionary<(int, int, bool), string>();
                foreach (var c in usable)
                    proteinAt.TryAdd((c.Start, c.End, c.Reverse), ZCurveGeneProfile.Translate(ZCurveGeneProfile.CodingSequence(sequence, c.Start, c.End, c.Reverse), code));
                results.Add(new RecordCodonResult(record.SequenceId, GeneCodonPass.Done, null, genes,
                    genes.Genes.Select(g => proteinAt[(g.Start, g.End, g.Reverse)]).ToList()));
            }
            results.AddRange(stored.Where(s => !seen.Contains(s.RecordId)).Select(s => Failed(s.SequenceId, GeneCodonPass.Missing, null)));
            return results;
        }

        /// <summary>Where a rebuilt gene list departs from the stored classic one, in words; null when they hold the same genes.</summary>
        internal static string? Difference(IReadOnlyList<ZCurveGeneProfile.Gene> storedGenes, IReadOnlyList<ZCurveGeneProfile.Gene> rebuiltGenes)
        {
            // Genes sharing a start (a frameshift product and its short form, two isoforms) are ordered by the CDS list in a freshly built
            // profile but by storage bucket in one read back (Combine), so the lists are compared in one full order. The codon rows read back
            // through the same Combine and buckets, so they come out in the classic rows' order.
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

        private static RecordCodonResult Failed(long sequenceId, string status, string? detail) => new(sequenceId, status, detail, null, new List<string>());

        private async Task<List<StoredGeneRecord>> StoredAsync(string genomeId)
        {
            await using var command = dataSource.CreateCommand(
                "select r.id, r.record_id, r.sequence_sha256, r.dinucleotide_counts, r.tax_order " +
                "from sequence_record r join sequence_source s on s.id = r.source_id where s.provider = $1 and s.accession = $2 and " +
                GeneCodonPass.PendingSql("$3"));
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
