using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>One stored gene of a record (the gene layer, P7): where it is, its protein's length and its BV-BRC family. No bases.</summary>
    /// <param name="Index">Its position in the record's gene list, in order of start; the key of <c>/genes/{index}</c>.</param>
    /// <param name="StartBp">0-based on the record's stored strand.</param>
    /// <param name="EndBp">Exclusive; the stop codon is included when the annotation has one.</param>
    /// <param name="Residues">The protein's length in amino acids, without the stop.</param>
    /// <param name="Windows">How many windows it has: 5 for 50–499 aa, one per 333 codon positions 1 and 2 from 500 aa.</param>
    /// <param name="Sequence">The record's sequence the gene lies on, an index into <see cref="GeneListResponse.Sequences"/>; always 0 for a
    /// single-sequence record. StartBp and EndBp are on that sequence.</param>
    /// <param name="Product">The protein family's product, as BV-BRC names the family.</param>
    /// <param name="Hydropathy">Codon position 2's -(x + y) averaged over the gene's windows: how water-repelling its protein is, from the
    /// stored profile (<see cref="GeneProfiles.Hydropathy"/>; positions 1 and 2 merged before 2026-12-04). Set in the gene list only.</param>
    /// <param name="Name">The gene's own name as its provider gives it (BV-BRC's product, NCBI's protein name; <see cref="GeneNames"/>), also
    /// for genes without a family; absent where none was given or the record's names aren't stored yet.</param>
    /// <param name="MembraneScore">The score <see cref="GeneListResponse.MembraneRule"/> names, compared with
    /// <see cref="GeneListResponse.MembraneLikeCut"/>; in the gene list of a kind with a rule only.</param>
    public sealed record GeneResponse(int Index, int StartBp, int EndBp, Strand Strand, int Residues, int Windows, string? FamilyId, string? Product,
        int Sequence = 0, double? Hydropathy = null, string? Name = null, double? MembraneScore = null);

    /// <summary>A record's genes and its mean gene window: the 9 window features averaged over every window of every gene.</summary>
    /// <param name="MeanWindow">Mean, trend and curvature of x, y and z over codon positions 1 and 2; in the dinucleotide signature's format.</param>
    /// <param name="Sequences">For an NCBI eukaryote, the accessions of the sequences its genes lie on, in assembly order; empty for a
    /// single-sequence record.</param>
    /// <param name="MembraneLikeCut">The <see cref="GeneResponse.MembraneScore"/> from which a gene's profile is membrane-like; null for kinds
    /// without a tested rule (<see cref="GeneProfiles.MembraneRule"/>).</param>
    /// <param name="MembraneRule">Which score the record's kind uses, all read at codon position 2: "mean" (bacteria, archaea: the mean
    /// -(x + y), equal to Hydropathy), "peak" (viruses: the most water-repelling window's -(x + y)) or "model" (eukaryotes: weights on
    /// the whole 27-number profile, membrane-like from 0).</param>
    /// <param name="NameSource">Where the layer comes from (<see cref="GeneNames"/>): "bvbrc", "ncbi" or "upload" for a provider's
    /// annotation, "predicted" for genes read from the bases alone because no provider annotates any (<see cref="GeneFinder"/>), which
    /// is a prediction and not an annotation. Absent for a record whose names aren't stored.</param>
    /// <param name="Finder">The tool that read a predicted layer, by its name in <see cref="GeneFinderResponse"/>; absent for an annotated one.</param>
    /// <param name="FinderVersion">What it read it with; absent for a layer written before versions were kept.</param>
    /// <param name="Relatives">For a layer placed from relatives' proteins (finder "miniprot-relatives"), the accessions of the annotated genomes
    /// whose proteins were placed; absent for any other layer.</param>
    public sealed record GeneListResponse(long Id, int GeneCount, int WindowCount, IReadOnlyList<SignatureValueResponse> MeanWindow,
        IReadOnlyList<GeneResponse> Genes, IReadOnlyList<string> Sequences, double? MembraneLikeCut = null, string? MembraneRule = null,
        string? NameSource = null, string? Finder = null, string? FinderVersion = null, IReadOnlyList<string>? Relatives = null);

    /// <summary>One tool that finds the genes of a record nobody annotated (<see cref="IGeneFinder"/>).</summary>
    /// <param name="Name">What a layer stores and a caller sends as finder=.</param>
    /// <param name="Version">What it reads with here: a program's version, or the date a rule last changed; absent where unknown.</param>
    /// <param name="Kinds">The kinds of record it reads.</param>
    /// <param name="MaxBases">The longest record it reads; absent for no limit.</param>
    /// <param name="Available">Whether it can run on this server. Where it can't, an upload that asks for it is refused with 503.</param>
    /// <param name="Choice">The upload page's wording for choosing it by hand; absent where it is left to the automatic choice.</param>
    /// <param name="Description">How its genes were found and how far to trust them: paragraphs, each separated by a blank line.</param>
    /// <param name="FromBases">Whether it reads the bases of a record it is handed, as an upload's: false for a finder that works from other
    /// genomes' genes and is run on the catalogue's public genomes only (an upload can't ask for it).</param>
    public sealed record GeneFinderResponse(string Name, string Label, string? Version, IReadOnlyList<string> Kinds, long? MaxBases, bool Available,
        string? Choice, string Description, bool FromBases = true);

    /// <summary>One gene's stored windows, from which its Z-curve over codon positions 1 and 2 can be redrawn without any bases.</summary>
    /// <param name="WindowPositions">Codon positions 1 and 2 per window.</param>
    /// <param name="Windows">Per window, 9 values in <see cref="GeneProfiles.Features"/> order: x, y, z mean, then trend, then curvature,
    /// each a Legendre moment scaled by sqrt(2k + 1). Inside a window of W positions, the running sum of an axis at t in [-1, 1] is
    /// W / 2 * (m0 (t + 1) + sqrt(3) m1 (t^2 - 1) / 2 + sqrt(5) m2 (t^3 - t) / 2). Rebuilt exactly from <c>CodonWindows</c> when the
    /// record has the codon layer (up to its int8 rounding), else the classic layer's.</param>
    /// <param name="CodonWindows">Per window, the codon layer's 27 values (ZCurveCodonProfile): codon position 1's 9 as above, position 2's 9,
    /// then the 9 means of position 1's axis a times position 2's axis b (3a + b, x y z); null for a record without the codon layer.</param>
    public sealed record GeneWindowsResponse(long Id, GeneResponse Gene, int WindowPositions, IReadOnlyList<IReadOnlyList<double>> Windows,
        IReadOnlyList<IReadOnlyList<double>>? CodonWindows = null);

    /// <summary>
    /// A record's Z-curve path built from its gene layer alone (<see cref="GenePath"/>): genes in chromosome order from <c>StartBp</c>,
    /// each window one step of window positions times its means over codon positions 1 and 2, reverse-strand genes flipped onto the
    /// forward strand; intergenic DNA left out.
    /// </summary>
    /// <param name="Coordinates">The points flattened, x, y, z per point, rounded to 0.1 base; the first point is the axes' origin.</param>
    /// <param name="GeneIndex">The genes in path order, by their index in <c>/genes</c>.</param>
    /// <param name="FirstPoint">Where each of those genes' stretch starts; it ends where the next one starts.</param>
    /// <param name="Sequence">The one sequence drawn, when asked for; absent when the path runs over all of them.</param>
    /// <param name="GeneCount">Genes on the path: the record's, or the asked sequence's.</param>
    public sealed record GenePathResponse(long Id, long StartBp, int GeneCount, IReadOnlyList<double> Coordinates, IReadOnlyList<int> GeneIndex,
        IReadOnlyList<int> FirstPoint, int? Sequence = null);

    /// <summary>One of a gene's best matches among another record's genes (<see cref="GeneMatching"/>).</summary>
    /// <param name="Score">1 - the mean per-window distance between the two genes' stored windows; 1 is identical.</param>
    /// <param name="Reciprocal">A reciprocal best hit: the first match, and its own best match back in the first record is the queried gene.</param>
    public sealed record GeneMatchResponse(GeneResponse Gene, double Score, bool Reciprocal);

    /// <summary>A gene's best matches in record <c>In</c>, best first.</summary>
    /// <param name="Compared">How many of <c>In</c>'s genes were comparable: from 500 aa its long genes, below that those within ±10% of the length.</param>
    /// <param name="Layer">The gene layer the scores come from: "codon" when both records have it, else "classic"; scores of the two aren't
    /// on one scale.</param>
    public sealed record GeneMatchListResponse(long Id, GeneResponse Gene, long In, int Compared, IReadOnlyList<GeneMatchResponse> Matches,
        string Layer = "classic");

    /// <summary>One neighbour of a gene: the best-matching gene in one of the record's nearest genomes.</summary>
    /// <param name="Sequence">The genome the neighbour lies in.</param>
    /// <param name="SignatureDistance">How far that genome is from this one by the signature <see cref="GeneNeighbourListResponse.Signature"/>
    /// names; smaller is closer.</param>
    public sealed record GeneNeighbourResponse(GeneResponse Gene, double Score, bool Reciprocal, SequenceSummaryResponse Sequence,
        double SignatureDistance, int Compared, string? NameSource = null);

    /// <summary>
    /// A gene's best matches among the genes of its record's nearest genomes, best first: what a gene without a name or a family can still
    /// be told about. Each neighbour is a gene somewhere else that this gene's stored windows score well against, by the same codon score
    /// and length rule as <c>/genes/{index}/matches</c>; a reciprocal best hit is how orthologs are usually paired. Nothing is stored, and a
    /// neighbour's name and family stay the neighbour's: they are never copied onto this gene.
    /// </summary>
    /// <param name="Signature">What ranked the genomes searched (<see cref="Relatives.Signature"/>).</param>
    /// <param name="Genomes">Nearest genomes that had a gene layer to search.</param>
    public sealed record GeneNeighbourListResponse(long Id, GeneResponse Gene, string Signature, int Genomes,
        IReadOnlyList<GeneNeighbourResponse> Neighbours, string? NameSource = null);

    /// <summary>One reciprocal best pair: a gene of record <c>Id</c> and its reciprocal best hit in record <c>In</c>.</summary>
    /// <param name="Score">As <see cref="GeneMatchResponse.Score"/>, gene against other.</param>
    public sealed record GenePairResponse(GeneResponse Gene, GeneResponse Other, double Score);

    /// <summary>
    /// Every reciprocal best pair between two records' genes (<see cref="GeneMatching.ReciprocalPairs"/>), in record <c>Id</c>'s gene order:
    /// the genome-wide form of <see cref="GeneMatchListResponse"/>'s reciprocal flag.
    /// </summary>
    /// <param name="Genes">Record <c>Id</c>'s stored genes.</param>
    /// <param name="OtherGenes">Record <c>In</c>'s stored genes.</param>
    public sealed record GenePairListResponse(long Id, long In, int Genes, int OtherGenes, IReadOnlyList<GenePairResponse> Pairs);

    /// <summary>A protein search's query as the windows it was compared with: the protein's expected Z-curve, never its letters.</summary>
    /// <param name="Windows">Per window, the same 9 values as <see cref="GeneWindowsResponse.Windows"/> (rebuilt from the 27 for a codon search).</param>
    /// <param name="CodonWindows">For a search on the codon layer, the 27 values it was compared with, as
    /// <see cref="GeneWindowsResponse.CodonWindows"/>; null for a classic search.</param>
    public sealed record ProteinQueryWindowsResponse(Guid SearchId, int LengthAa, int WindowPositions, IReadOnlyList<IReadOnlyList<double>> Windows,
        IReadOnlyList<IReadOnlyList<double>>? CodonWindows = null);
}
