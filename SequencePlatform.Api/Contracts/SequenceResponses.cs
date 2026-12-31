using System.Text.Json;
using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>A taxonomic lineage, domain down to species; ranks the source doesn't give are absent.</summary>
    public sealed record LineageResponse(string? Superkingdom, string? Realm, string? Kingdom, string? Phylum, string? Class,
        string? Order, string? Family, string? Genus, string? Species)
    {
        internal static LineageResponse From(Lineage l) => new(l.Superkingdom, l.Realm, l.Kingdom, l.Phylum, l.Class, l.Order, l.Family, l.Genus, l.Species);
    }

    /// <summary>One catalogue record, as listed. A record holds no DNA: only its Z-curve profile levels are stored.</summary>
    /// <param name="Accession">The source's versioned accession; null for an upload.</param>
    /// <param name="RecordId">The FASTA record id within the source.</param>
    /// <param name="ProviderLineage">The lineage as the provider gave it; the detail adds NCBI's and GTDB's current ones.</param>
    public sealed record SequenceSummaryResponse(long Id, string Provider, string? Accession, string RecordId, string? Name, string Kind,
        long LengthBp, float? GcFraction, int? NcbiTaxid, LineageResponse ProviderLineage)
    {
        internal static SequenceSummaryResponse From(CatalogueRecord r) =>
            new(r.Id, r.Provider, r.SourceAccession, r.RecordId, r.Name, r.Kind, r.LengthBp, r.GcFraction, r.NcbiTaxid, LineageResponse.From(r.Lineage));
    }

    /// <summary>One filter value and how many records the caller can see with it.</summary>
    public sealed record FacetCountResponse(string Value, long Count);

    /// <summary>A kind filter value that stands for several kinds (prokaryote: bacterium and archaeon).</summary>
    public sealed record KindGroupResponse(string Value, IReadOnlyList<string> Kinds, long Count);

    /// <summary>What the caller's catalogue holds, for filter choices: public records plus the caller's own uploads, largest first.</summary>
    public sealed record SequenceFacetsResponse(long Total, IReadOnlyList<FacetCountResponse> Kinds, IReadOnlyList<KindGroupResponse> KindGroups,
        IReadOnlyList<FacetCountResponse> Providers)
    {
        internal static SequenceFacetsResponse From(CatalogueFacets f) =>
            new(f.Kinds.Sum(k => k.Count), f.Kinds.Select(k => new FacetCountResponse(k.Value, k.Count)).ToList(),
                f.KindGroups.Select(g => new KindGroupResponse(g.Value, g.Kinds, g.Count)).ToList(),
                f.Providers.Select(p => new FacetCountResponse(p.Value, p.Count)).ToList());
    }

    /// <summary>A page of the catalogue, in id order.</summary>
    /// <param name="NextAfter">Pass as <c>after</c> for the next page; absent on the last page.</param>
    public sealed record SequencePageResponse(IReadOnlyList<SequenceSummaryResponse> Items, long? NextAfter);

    /// <summary>Where a record's profile came from. The downloaded file was deleted after profiling; its hash and size remain.</summary>
    /// <param name="Url">Absent for an upload.</param>
    /// <param name="RawSha256">SHA-256 of the downloaded or uploaded file, hex.</param>
    public sealed record ProvenanceResponse(string? Url, DateTimeOffset RetrievedAt, string RawSha256, long RawByteSize, string? License);

    /// <summary>NCBI's current name and lineage of the record's taxid.</summary>
    public sealed record NcbiTaxonResponse(string? Name, LineageResponse Lineage);

    /// <summary>GTDB's lineage of the record's assembly; GTDB has no realm or kingdom, and its domain is given as superkingdom.</summary>
    public sealed record GtdbTaxonResponse(string Release, string Accession, LineageResponse Lineage);

    /// <summary>One stored profile level.</summary>
    /// <param name="MethodVersion">"1" as profiled; "1-origin" for a circular chromosome laid out from its replication origin.</param>
    /// <param name="Href">Where to download it as ZCWP bytes; absent for rotated levels, which only searches use.</param>
    public sealed record ProfileLevelResponse(string MethodVersion, int WindowSize, int WindowCount, long ByteSize, string? Href);

    /// <summary>Everything the platform knows about one record. It never stores the DNA.</summary>
    /// <param name="SequenceSha256">SHA-256 of the normalized sequence (uppercase letters only), hex: equal hashes mean identical sequences.</param>
    /// <param name="Owned">The record is your own upload; uploads are visible only to their owner.</param>
    /// <param name="Annotations">Free-form provider metadata (host, isolation source, assembly accession, ...).</param>
    /// <param name="OriginBp">Where the record's "1-origin" levels start in its own coordinates (its replication origin); absent when it
    /// has none.</param>
    /// <param name="HasGenes">A gene layer is stored (/genes lists it).</param>
    public sealed record SequenceDetailResponse(SequenceSummaryResponse Sequence, string DataClass, string? SequenceSha256, bool Owned,
        ProvenanceResponse Provenance, NcbiTaxonResponse? Ncbi, GtdbTaxonResponse? Gtdb, IReadOnlyList<ProfileLevelResponse> Levels,
        JsonElement Annotations, long? OriginBp = null, bool HasGenes = false)
    {
        internal static SequenceDetailResponse From(CatalogueDetail d)
        {
            using var annotations = JsonDocument.Parse(d.AnnotationsJson);
            return new SequenceDetailResponse(
                SequenceSummaryResponse.From(d.Record), d.DataClass, d.SequenceSha256 is null ? null : Convert.ToHexStringLower(d.SequenceSha256), d.Owned,
                new ProvenanceResponse(d.SourceUrl, d.RetrievedAt, Convert.ToHexStringLower(d.RawSha256), d.RawByteSize, d.License),
                d.NcbiLineage is null ? null : new NcbiTaxonResponse(d.NcbiName, LineageResponse.From(d.NcbiLineage)),
                d.Gtdb is null ? null : new GtdbTaxonResponse(d.Gtdb.Release, d.Gtdb.Accession, LineageResponse.From(d.Gtdb.Lineage)),
                d.Levels.Select(l => new ProfileLevelResponse(l.MethodVersion, l.WindowSize, l.WindowCount, l.ByteSize,
                    l.MethodVersion == RecordStore.MethodVersion ? $"/api/sequences/{d.Record.Id}/profile?windowSize={l.WindowSize}" : null)).ToList(),
                annotations.RootElement.Clone());
        }
    }

    /// <summary>One record of an upload.</summary>
    /// <param name="RecordId">Its FASTA header id, or the recordId given with a profile.</param>
    /// <param name="WindowCount">Its 500 bp windows; 0 for a record shorter than one window, which is stored but can't be searched.</param>
    /// <param name="Href">The record in the catalogue, visible to you only.</param>
    /// <param name="Genes">GenBank uploads only: what its CDS features gave.</param>
    /// <param name="Predicted">FASTA uploads of a kind with a gene finder: what reading the genes from the bases gave.</param>
    public sealed record UploadedRecordResponse(long Id, string RecordId, long LengthBp, int WindowCount, string Href, UploadedGenesResponse? Genes = null,
        PredictedGenesResponse? Predicted = null);

    /// <summary>
    /// A record's gene layer read from its bases alone (<see cref="GeneFinder"/>), because a FASTA file carries no annotation: a prediction,
    /// so every gene has no family and no name. How far to trust each tool is in results/README.md section 2.
    /// </summary>
    /// <param name="Finder">The tool's name (<see cref="GeneFinderResponse.Name"/>), such as "prodigal", or "orf-rule" for the eukaryote-infecting
    /// RNA viruses (<see cref="GenePrediction"/>); absent when none ran.</param>
    /// <param name="Genes">Genes stored (50 aa and up).</param>
    /// <param name="Candidates">orf-rule only: the ORFs of 50 aa and up it chose from, on both strands.</param>
    /// <param name="Problem">Why the record has no genes, when the finder could not run.</param>
    /// <param name="FinderVersion">What the tool read the record with; absent where it doesn't say.</param>
    public sealed record PredictedGenesResponse(string? Finder, int Genes, int? Candidates = null, string? Problem = null, string? FinderVersion = null);

    /// <summary>A record's gene layer from its GenBank CDS features.</summary>
    /// <param name="CodingSequences">CDS features in the file.</param>
    /// <param name="Kept">Those profiled: one part, whole codons, one translation table.</param>
    /// <param name="Genes">Genes stored (50 aa and up).</param>
    /// <param name="GeneticCode">The NCBI translation table used.</param>
    /// <param name="LeftOut">CDS not profiled, by reason: pseudo, partial, join (more than one part), location, table, frame.</param>
    public sealed record UploadedGenesResponse(int CodingSequences, int Kept, int Genes, int GeneticCode, IReadOnlyDictionary<string, int> LeftOut)
    {
        internal static UploadedGenesResponse From(GenBankGenes g) =>
            new(g.CodingSequences, g.Kept, g.Layer?.Genes.Genes.Count ?? 0, g.GeneticCode, g.LeftOut);
    }

    /// <summary>The gene layer added to an upload from a GenBank file whose record has its sequence.</summary>
    /// <param name="FileRecord">The id of the file's record that matched.</param>
    public sealed record UploadGenesResponse(long Id, string FileRecord, UploadedGenesResponse Genes);

    /// <summary>The records an upload created, in file order.</summary>
    public sealed record UploadResponse(IReadOnlyList<UploadedRecordResponse> Records);
}
