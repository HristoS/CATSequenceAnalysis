using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One record whose genes are to be predicted. The bases live only in the caller's memory.</summary>
    /// <param name="Finder">From <see cref="GeneFinder.For"/>, or the caller's own choice.</param>
    /// <param name="TaxOrder">Its NCBI order when known, which decides the genetic code of a cellular genome.</param>
    public sealed record UnannotatedRecord(string Sequence, string Kind, string Finder, string? TaxOrder = null);

    /// <summary>What prediction made of one record.</summary>
    /// <param name="Layer">Its gene layer; null when no gene of 50 aa or more was found.</param>
    /// <param name="Candidates">The ORFs the ORF rule chose from; null for Prodigal, which doesn't say.</param>
    public sealed record PredictedLayer(string Finder, RecordGenes? Layer, int? Candidates = null);

    /// <summary>
    /// Which tool reads the genes of a record nobody annotated, and the layer it gives (the author's decision, 2026-12-30: proven free tools
    /// rather than a gene finder of our own). Shared by the Ingest's backfill and FASTA uploads. Measured in results/README.md §2:
    /// <list type="bullet">
    /// <item>Bacteria, archaea and plasmids: Prodigal, right gene first 96.0% and 90.0%.</item>
    /// <item>Phages and other viruses: Prodigal; on 100 RefSeq phages it found 96.4% of the genes, 87.3% with the annotated start, against
    /// Vgas's 84.1% and 66.3%.</item>
    /// <item>The eukaryote-infecting RNA virus families of <see cref="GenePrediction.Families"/>: our ORF rule, ahead of Prodigal there.</item>
    /// <item>Eukaryotes: nothing, since no finder is adopted for them.</item>
    /// </list>
    /// A virus of unknown family gets Prodigal. Its nearest catalogue genomes aren't asked: they put only 80% of the rule's families and 90%
    /// of the others on the right side (scripts/platform-checks/virus_recognition_check.cs).
    /// </summary>
    public static class GeneFinder
    {
        // As stored in gene_name.finder (migration 0034).
        public const string OrfRule = "orf-rule";
        public const string Prodigal = "prodigal";
        /// <summary>
        /// The longest record the ORF rule reads: well above the longest genome it was measured for (about 41 kbp, a coronavirus), and its
        /// cost grows with the square of the ORFs.
        /// </summary>
        public const int MaxOrfRuleBases = 100_000;
        /// <summary>Prodigal trains on a genome from this size up, as in our measurement; a smaller one uses its stored models.</summary>
        private const int minTrainingBases = 20_000;
        // NCBI orders whose members read TGA as Trp (translation table 4).
        private static readonly string[] mycoplasmaOrders = { "Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales" };

        /// <summary>The kinds a finder is chosen for.</summary>
        public static readonly string[] Kinds = ["virus", "bacterium", "archaeon", "plasmid"];

        /// <returns>The finder for a record; null for a kind none is adopted for.</returns>
        public static string? For(string kind, string? family, long lengthBp) =>
            !Kinds.Contains(kind) ? null
            : kind == "virus" && family is not null && GenePrediction.Families.Contains(family) && lengthBp <= MaxOrfRuleBases ? OrfRule
            : Prodigal;

        /// <summary>The translation table of a cellular record by its NCBI order: 4 (TGA is Trp) for the Mycoplasma orders, else 11.</summary>
        public static string GeneticCodeOf(string? taxOrder) =>
            taxOrder is not null && mycoplasmaOrders.Contains(taxOrder) ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode;

        /// <summary>
        /// Family and order of a taxid as the platform already knows them: NCBI's current lineage, else that of a catalogue record with the
        /// same taxid. Nothing is asked of NCBI, so an upload's taxid stays here.
        /// </summary>
        public static async Task<(string? Family, string? Order)> LineageAsync(NpgsqlDataSource dataSource, int taxid, CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand(
                "select tax_family, tax_order from (" +
                " select 1 as n, tax_family, tax_order from taxon where taxid = $1 or current_taxid = $1" +
                " union all (select 2, r.tax_family, r.tax_order from sequence_record r join sequence_source s on s.id = r.source_id " +
                "  where r.ncbi_taxid = $1 and s.owner_id is null limit 1)) x " +
                "where tax_family is not null or tax_order is not null order by n limit 1");
            command.Parameters.AddWithValue(taxid);
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            return await reader.ReadAsync(cancellationToken)
                ? (reader.IsDBNull(0) ? null : reader.GetString(0), reader.IsDBNull(1) ? null : reader.GetString(1))
                : (null, null);
        }

        /// <summary>
        /// The layers of one genome's or one upload's records, in the order given. Cellular records are read together, chromosome and plasmids
        /// as one genome, so Prodigal trains on all of it; each virus is read alone with Prodigal's stored models.
        /// </summary>
        /// <exception cref="ProdigalException">Prodigal was needed and isn't installed, or failed.</exception>
        public static async Task<PredictedLayer[]> PredictAsync(ProdigalRunner prodigal, IReadOnlyList<UnannotatedRecord> records,
            CancellationToken cancellationToken = default)
        {
            var layers = new PredictedLayer[records.Count];
            for (int r = 0; r < records.Count; r++)
                if (records[r].Finder == OrfRule)
                    layers[r] = new PredictedLayer(OrfRule, GenePrediction.Layer(records[r].Sequence), GenePrediction.Candidates(records[r].Sequence).Count);

            foreach (var group in Enumerable.Range(0, records.Count).Where(r => records[r].Finder == Prodigal).GroupBy(r => records[r].Kind == "virus"))
            {
                var indices = group.ToList();
                var sequences = indices.Select(r => records[r].Sequence).ToList();
                // Plasmids alone are read with the stored models, as Prodigal's manual advises: they are too short and mixed to train on.
                bool single = indices.Any(r => records[r].Kind is "bacterium" or "archaeon") && sequences.Sum(s => (long)s.Length) >= minTrainingBases;
                var order = indices.Select(r => records[r].TaxOrder).FirstOrDefault(o => o is not null);
                var found = await prodigal.GenesAsync(sequences, single, GeneticCodeOf(order), cancellationToken);
                for (int i = 0; i < indices.Count; i++) layers[indices[i]] = new PredictedLayer(Prodigal, Layer(sequences[i], found[i]));
            }
            return layers;
        }

        private static RecordGenes? Layer(string sequence, ProdigalGenes found)
        {
            var usable = RecordGeneLayer.Usable(found.Genes, sequence.Length);
            if (usable.Count == 0) return null;
            var layer = RecordGeneLayer.FromRecord(sequence, usable, found.GeneticCode);
            return layer.Genes.Genes.Count == 0 ? null : layer;
        }
    }
}
