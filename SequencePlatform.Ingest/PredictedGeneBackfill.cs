using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>What the predicted gene pass did to one record.</summary>
    internal sealed record PredictedGeneResult(long SequenceId, string RecordId, string Status, int Genes, int Candidates);

    /// <summary>
    /// A gene layer for stored records whose provider annotates none (2026-12-22, after the --orf-finding and --kozak-scan checks;
    /// results/README.md §2). Each genome is downloaded again and checked against what was profiled, the same guard
    /// <see cref="GeneBackfill"/> and <see cref="KmerBackfill"/> use (same SHA-256 and dinucleotide counts), then
    /// <see cref="GenePrediction"/> reads its genes from the bases and the record gets, in one transaction per genome, its gene profile
    /// rows (codon and residue) and a gene_name row marking the layer predicted. The file is deleted as soon as it is read; no base is
    /// stored.
    /// <para>
    /// Only public BV-BRC virus records of <see cref="GenePrediction.Families"/> are in scope, because that is where the rule was
    /// measured. Amino-acid k-mer counts go in under <see cref="ProteinKmers.Predicted"/> (migration 0032), which every reader of the
    /// curated CVTree index filters out, so the signatures, relatives and trees keep reading curated proteins and a predicted vector is
    /// served only as the suggested view. The predicted genes carry no family, so the protein null skips them too; what they do join is
    /// protein search, gene matching and the suggested relatives.
    /// </para>
    /// </summary>
    internal sealed class PredictedGeneBackfill
    {
        private readonly NpgsqlDataSource dataSource;
        private readonly BvBrcClient client;

        public PredictedGeneBackfill(NpgsqlDataSource dataSource, BvBrcClient client)
        {
            this.dataSource = dataSource;
            this.client = client;
        }

        /// <summary>
        /// What a record in scope still owes: no gene profile at all, or a predicted layer whose amino-acid k-mers were never written
        /// (migration 0032 gave them their own status; the layers written before it have none). Both halves must read the same here and
        /// in <see cref="StoredAsync"/>, or the pass would keep offering a genome it then does nothing for.
        /// </summary>
        private const string owed =
            "(not exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) " +
            " or (exists (select 1 from gene_name n where n.sequence_id = r.id and n.source = 'predicted') " +
            "     and not exists (select 1 from protein_kmer p where p.sequence_id = r.id and p.k = 4 and p.status = 'predicted')))";

        /// <summary>BV-BRC genomes with a public in-scope record that still owes a predicted layer; with a seed, in a fixed random order.</summary>
        public async Task<List<string>> PendingGenomesAsync(int limit, int? seed)
        {
            await using var command = dataSource.CreateCommand(
                "select s.accession from sequence_source s where s.provider = $1 and s.owner_id is null and exists (" +
                "  select 1 from sequence_record r where r.source_id = s.id and r.kind = 'virus' and r.tax_family = any($2) " +
                "  and " + owed + ") " +
                (seed is null ? "order by s.id " : "order by md5(s.accession || $4) ") + "limit $3");
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(GenePrediction.Families);
            command.Parameters.AddWithValue(limit);
            if (seed is not null) command.Parameters.AddWithValue(seed.Value.ToString());
            var genomes = new List<string>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) genomes.Add(reader.GetString(0));
            return genomes;
        }

        /// <param name="dryRun">Predict and report, writing nothing.</param>
        public async Task<List<PredictedGeneResult>> BackfillAsync(string genomeId, bool dryRun = false)
        {
            var stored = await StoredAsync(genomeId);
            if (stored.Count == 0) return [];
            var file = await client.DownloadFastaAsync(genomeId);
            List<(PredictedGeneResult Result, RecordGenes? Layer)> computed;
            try
            {
                using var fasta = File.OpenText(file.Path);
                computed = Compute(fasta, stored);
            }
            finally
            {
                File.Delete(file.Path);
            }

            if (dryRun) return computed.Select(c => c.Result).ToList();
            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            foreach (var (result, layer) in computed.Where(c => c.Layer is not null))
                await RecordGeneLayer.WriteAsync(connection, transaction, result.SequenceId, layer!, GenePrediction.Source);
            await transaction.CommitAsync();
            return computed.Select(c => c.Result).ToList();
        }

        /// <summary>
        /// Reads every record of the FASTA once. A stored record whose download matches it gets its predicted layer: done when the rule
        /// found a gene, none when it found no ORF to keep. One that doesn't match is mismatch, and one missing from the file is missing;
        /// neither is written.
        /// </summary>
        public static List<(PredictedGeneResult Result, RecordGenes? Layer)> Compute(TextReader fasta, IReadOnlyList<StoredGeneRecord> stored)
        {
            var byId = stored.ToDictionary(s => s.RecordId, StringComparer.Ordinal);
            var results = new List<(PredictedGeneResult, RecordGenes?)>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (headerId, _, stream) in FastaReader.ReadRecordStreams(fasta))
            {
                var sequence = stream.ReadToEnd();
                var recordId = GenomeIngestor.RecordId(headerId);
                if (!byId.TryGetValue(recordId, out var record) || !seen.Add(recordId)) continue;
                if (!GeneBackfill.MatchesStored(sequence, record).Same)
                {
                    results.Add((new PredictedGeneResult(record.SequenceId, recordId, ProteinKmers.Mismatch, 0, 0), null));
                    continue;
                }
                // Eukaryotic viruses read their host's nuclear code; the Mycoplasma table is only for the bacteria that use it.
                var layer = GenePrediction.Layer(sequence);
                results.Add((new PredictedGeneResult(record.SequenceId, recordId, layer is null ? "none" : ProteinKmers.Done,
                    layer?.Genes.Genes.Count ?? 0, GenePrediction.Candidates(sequence).Count), layer));
            }
            results.AddRange(stored.Where(s => !seen.Contains(s.RecordId))
                .Select(s => ((PredictedGeneResult, RecordGenes?))(new PredictedGeneResult(s.SequenceId, s.RecordId, ProteinKmers.Missing, 0, 0), null)));
            return results;
        }

        private async Task<List<StoredGeneRecord>> StoredAsync(string genomeId)
        {
            await using var command = dataSource.CreateCommand(
                "select r.id, r.record_id, r.sequence_sha256, r.dinucleotide_counts, false, r.tax_order " +
                "from sequence_record r join sequence_source s on s.id = r.source_id " +
                "where s.provider = $1 and s.accession = $2 and r.kind = 'virus' and r.tax_family = any($3) and " + owed);
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(genomeId);
            command.Parameters.AddWithValue(GenePrediction.Families);
            var stored = new List<StoredGeneRecord>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                stored.Add(new StoredGeneRecord(reader.GetInt64(0), reader.GetString(1),
                    reader.IsDBNull(2) ? null : reader.GetFieldValue<byte[]>(2), reader.IsDBNull(3) ? null : reader.GetFieldValue<long[]>(3),
                    reader.GetBoolean(4), reader.IsDBNull(5) ? null : reader.GetString(5)));
            return stored;
        }
    }
}
