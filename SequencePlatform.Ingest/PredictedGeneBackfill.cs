using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>
    /// What the predicted gene pass did to one record. Finder is the tool chosen for it (<see cref="GeneFinders"/>) and FinderVersion what it
    /// read the record with; Candidates the ORFs the ORF rule chose from, 0 for a finder that doesn't say; StoredGenes how many genes its stored
    /// layer had, read only with --again.
    /// </summary>
    internal sealed record PredictedGeneResult(long SequenceId, string RecordId, string Status, int Genes, int Candidates, int StoredGenes = 0,
        string? Finder = null, string? FinderVersion = null);

    /// <summary>
    /// A gene layer for stored records whose provider annotates none (2026-12-22; every virus and unannotated cellular genome since
    /// 2026-12-30). Each genome is downloaded again and checked against what was profiled, the same guard <see cref="GeneBackfill"/> and
    /// <see cref="KmerBackfill"/> use (same SHA-256 and dinucleotide counts), then <see cref="GeneFinder"/>'s tool for it reads its genes from
    /// the bases (Prodigal, or our ORF rule for the RNA virus families it was measured on) and the record gets, in one transaction per
    /// genome, its gene profile rows (codon and residue) and a gene_name row marking the layer predicted and naming the tool. The file is
    /// deleted as soon as it is read; no base is stored.
    /// <para>
    /// A record is owed this only once the gene pass has asked BV-BRC and got no coding sequence (status no_cds): predicting sooner would put
    /// a guess where an annotation belongs, and the gene pass would then never replace it. A bacterium, archaeon or plasmid is owed it only
    /// when BV-BRC annotates nothing on its whole genome, because an annotated genome's small contig without genes is a finding. A record in
    /// which the tool finds no gene gets the status no_prediction, so it isn't downloaded again.
    /// </para>
    /// <para>
    /// Amino-acid k-mer counts go in under <see cref="ProteinKmers.Predicted"/> (migration 0032), which every reader of the
    /// curated CVTree index filters out, so the signatures, relatives and trees keep reading curated proteins and a predicted vector is
    /// served only as the suggested view. The predicted genes carry no family, so the protein null skips them too; what they do join is
    /// protein search, gene matching and the suggested relatives.
    /// </para>
    /// <para>
    /// With <c>again</c> (2026-12-30, after the nested-gene rule) the pass takes the records whose layer our ORF rule read and
    /// writes them anew: the profile writers delete a record's rows before inserting and the names and k-mers are upserts, so the layer is
    /// replaced in the same transaction. Annotated layers and Prodigal's are never taken, since only a change of our rule calls for it. A
    /// record where the rule now keeps no ORF keeps its old layer and is reported as <c>none</c>. Genomes come oldest rewrite first, so a
    /// run with a limit moves on to the records the last one didn't reach.
    /// </para>
    /// </summary>
    internal sealed class PredictedGeneBackfill
    {
        private readonly NpgsqlDataSource dataSource;
        private readonly BvBrcClient client;
        private readonly GeneFinders finders;
        private readonly bool again;
        private readonly string wanted;

        public PredictedGeneBackfill(NpgsqlDataSource dataSource, BvBrcClient client, GeneFinders finders, bool again = false)
        {
            this.dataSource = dataSource;
            this.client = client;
            this.finders = finders;
            this.again = again;
            wanted = again ? ruleLayer : owed;
        }

        /// <summary>The kinds of record BV-BRC gives, which this pass reads; it is for the rules to say what reads each.</summary>
        internal static readonly string[] Kinds = ["virus", "bacterium", "archaeon", "plasmid"];

        /// <summary>
        /// What a record still owes: a layer at all, or a predicted layer whose amino-acid k-mers were never written (migration 0032 gave
        /// them their own status; the layers written before it have none). Read the same here and in <see cref="StoredAsync"/>, or the pass
        /// would keep offering a genome it then does nothing for.
        /// </summary>
        private static readonly string owed =
            $"((exists (select 1 from protein_kmer p where p.sequence_id = r.id and p.k = {ProteinKmers.Ks.Max()} and p.status = 'no_cds') " +
            "  and (r.kind = 'virus' or not exists (select 1 from sequence_record o join gene_name n on n.sequence_id = o.id " +
            "       where o.source_id = r.source_id and n.source <> 'predicted'))) " +
            " or (exists (select 1 from gene_name n where n.sequence_id = r.id and n.source = 'predicted') " +
            $"     and not exists (select 1 from protein_kmer p where p.sequence_id = r.id and p.k = {ProteinKmers.Ks.Max()} and p.status = 'predicted')))";

        /// <summary>What --again takes: a record whose layer our ORF rule read, finished or not.</summary>
        private const string ruleLayer = "exists (select 1 from gene_name n where n.sequence_id = r.id and n.finder = '" + GeneFinder.OrfRule + "')";

        private const string oldestRewriteFirst =
            "(select min(n.checked_at) from sequence_record r2 join gene_name n on n.sequence_id = r2.id " +
            " where r2.source_id = s.id and n.finder = '" + GeneFinder.OrfRule + "'), s.id";

        /// <summary>
        /// BV-BRC genomes with a public record that still owes a predicted layer (with <c>again</c>, that has one of our rule's); with a
        /// seed, in a fixed random order.
        /// </summary>
        public async Task<List<string>> PendingGenomesAsync(int limit, int? seed)
        {
            await using var command = dataSource.CreateCommand(
                "select s.accession from sequence_source s where s.provider = $1 and s.owner_id is null and exists (" +
                "  select 1 from sequence_record r where r.source_id = s.id and r.kind = any($2) and " + wanted + ") " +
                "order by " + (seed is not null ? "md5(s.accession || $4) " : again ? oldestRewriteFirst + " " : "s.id ") + "limit $3");
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(Kinds);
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
            var storedGenes = again ? await StoredGeneCountsAsync(stored.Select(s => s.SequenceId).ToArray()) : null;
            var file = await client.DownloadFastaAsync(genomeId);
            List<(PredictedGeneResult Result, RecordGenes? Layer)> computed;
            try
            {
                using var fasta = File.OpenText(file.Path);
                computed = await ComputeAsync(fasta, stored, finders, storedGenes);
            }
            finally
            {
                File.Delete(file.Path);
            }

            if (!dryRun) await WriteAsync(computed);
            return computed.Select(c => c.Result).ToList();
        }

        internal async Task WriteAsync(IReadOnlyList<(PredictedGeneResult Result, RecordGenes? Layer)> computed)
        {
            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            foreach (var (result, layer) in computed)
            {
                if (layer is not null)
                    await RecordGeneLayer.WritePredictedAsync(connection, transaction, result.SequenceId, layer, result.Finder!, result.FinderVersion);
                else if (result.Status == none && !again)
                    foreach (var k in ProteinKmers.Ks)
                        await ProteinKmers.WriteAsync(connection, transaction, result.SequenceId, k, ProteinKmers.NoPrediction, null, null);
            }
            await transaction.CommitAsync();
        }

        private const string none = "none";

        /// <summary>
        /// Reads every record of the FASTA once. A stored record whose download matches it gets its predicted layer: done when its tool
        /// found a gene, none when it found none. One that doesn't match is mismatch, and one missing from the file is missing;
        /// neither is written. The matching records of a cellular genome are read together (<see cref="ProdigalGeneFinder"/>).
        /// </summary>
        public static async Task<List<(PredictedGeneResult Result, RecordGenes? Layer)>> ComputeAsync(TextReader fasta, IReadOnlyList<StoredGeneRecord> stored,
            GeneFinders finders, IReadOnlyDictionary<long, int>? storedGenes = null)
        {
            int Was(long sequenceId) => storedGenes?.GetValueOrDefault(sequenceId) ?? 0;
            var byId = stored.ToDictionary(s => s.RecordId, StringComparer.Ordinal);
            var results = new List<(PredictedGeneResult, RecordGenes?)>();
            var matched = new List<(StoredGeneRecord Record, UnannotatedRecord Bases)>();
            var seen = new HashSet<string>(StringComparer.Ordinal);
            foreach (var (headerId, _, stream) in FastaReader.ReadRecordStreams(fasta))
            {
                var recordId = GenomeIngestor.RecordId(headerId);
                if (!byId.TryGetValue(recordId, out var record) || !seen.Add(recordId)) continue;
                var sequence = stream.ReadToEnd();
                if (GeneBackfill.MatchesStored(sequence, record).Same)
                    matched.Add((record, new UnannotatedRecord(sequence, record.Kind,
                        finders.Choose(record.Kind, record.TaxFamily, sequence.Length)?.Name
                            ?? throw new InvalidOperationException($"No gene finder reads a {record.Kind} of {sequence.Length:N0} bases ({recordId})."), record.TaxOrder)));
                else
                    results.Add((new PredictedGeneResult(record.SequenceId, recordId, ProteinKmers.Mismatch, 0, 0, Was(record.SequenceId)), null));
            }

            var predicted = await finders.PredictAsync(matched.Select(m => m.Bases).ToList());
            for (int m = 0; m < matched.Count; m++)
            {
                var (record, layer) = (matched[m].Record, predicted[m].Layer);
                results.Add((new PredictedGeneResult(record.SequenceId, record.RecordId, layer is null ? none : ProteinKmers.Done,
                    layer?.Genes.Genes.Count ?? 0, predicted[m].Candidates ?? 0, Was(record.SequenceId), predicted[m].Finder, predicted[m].Version), layer));
            }
            results.AddRange(stored.Where(s => !seen.Contains(s.RecordId))
                .Select(s => ((PredictedGeneResult, RecordGenes?))(new PredictedGeneResult(s.SequenceId, s.RecordId, ProteinKmers.Missing, 0, 0, Was(s.SequenceId)), null)));
            return results;
        }

        /// <summary>How many genes each record's stored layer holds, over its codon gene profile rows.</summary>
        internal async Task<Dictionary<long, int>> StoredGeneCountsAsync(long[] sequenceIds)
        {
            await using var command = dataSource.CreateCommand(
                "select sequence_id, sum(gene_count)::int from gene_profile_codon where sequence_id = any($1) group by sequence_id");
            command.Parameters.AddWithValue(sequenceIds);
            var counts = new Dictionary<long, int>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) counts[reader.GetInt64(0)] = reader.GetInt32(1);
            return counts;
        }

        private async Task<List<StoredGeneRecord>> StoredAsync(string genomeId)
        {
            await using var command = dataSource.CreateCommand(
                "select r.id, r.record_id, r.sequence_sha256, r.dinucleotide_counts, false, r.tax_order, r.kind, r.tax_family " +
                "from sequence_record r join sequence_source s on s.id = r.source_id " +
                "where s.provider = $1 and s.accession = $2 and r.kind = any($3) and " + wanted);
            command.Parameters.AddWithValue(GenomeIngestor.Provider);
            command.Parameters.AddWithValue(genomeId);
            command.Parameters.AddWithValue(Kinds);
            var stored = new List<StoredGeneRecord>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                stored.Add(new StoredGeneRecord(reader.GetInt64(0), reader.GetString(1),
                    reader.IsDBNull(2) ? null : reader.GetFieldValue<byte[]>(2), reader.IsDBNull(3) ? null : reader.GetFieldValue<long[]>(3),
                    reader.GetBoolean(4), reader.IsDBNull(5) ? null : reader.GetString(5), reader.GetString(6),
                    reader.IsDBNull(7) ? null : reader.GetString(7)));
            return stored;
        }
    }
}
