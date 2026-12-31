using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One record whose genes are to be predicted. The bases live only in the caller's memory.</summary>
    /// <param name="Finder">The name of the finder that reads it: from <see cref="GeneFinders.Choose"/>, or the caller's own choice.</param>
    /// <param name="TaxOrder">Its NCBI order when known, which decides the genetic code of a cellular genome.</param>
    public sealed record UnannotatedRecord(string Sequence, string Kind, string Finder, string? TaxOrder = null);

    /// <summary>What prediction made of one record.</summary>
    /// <param name="Layer">Its gene layer; null when no gene of 50 aa or more was found.</param>
    /// <param name="Candidates">The ORFs the ORF rule chose from; null for a finder that doesn't say.</param>
    /// <param name="Version">What the finder read it with (<see cref="IGeneFinder.Version"/>).</param>
    public sealed record PredictedLayer(string Finder, RecordGenes? Layer, int? Candidates = null, string? Version = null);

    /// <summary>
    /// What the finders of a record nobody annotated have in common: the names stored today (gene_name.finder, migrations 0034 and 0035), the
    /// genetic code of a cellular genome by its NCBI order, and a taxid's lineage as the platform already knows it. Which finder reads a record
    /// is <see cref="GeneFinders"/>' rules, and how, the finder's own class (the author's decision, 2026-12-30: proven free tools).
    /// </summary>
    public static class GeneFinder
    {
        public const string OrfRule = "orf-rule";
        public const string Prodigal = "prodigal";
        /// <summary>Genes placed from the proteins of a genome's closest annotated relatives (<see cref="RelativesGeneFinder"/>).</summary>
        public const string MiniprotRelatives = "miniprot-relatives";
        // NCBI orders whose members read TGA as Trp (translation table 4).
        private static readonly string[] mycoplasmaOrders = { "Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales" };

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
    }
}
