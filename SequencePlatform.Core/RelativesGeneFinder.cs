namespace SequencePlatform.Core
{
    /// <summary>
    /// Genes for a genome nobody annotated, placed from the annotated proteins of its closest relatives (the author's idea of 2026-12-31,
    /// "connecting the dots"): miniprot (<see cref="MiniprotRunner"/>) aligns the relatives' proteins to the genome, <see cref="PlacementMerge"/>
    /// keeps the best placement of each stretch, and <see cref="GeneEnds"/> sets each gene's start and stop on this genome's own bases. Measured
    /// by <c>relative_genes_check.cs</c> (results/README.md section 2): within a genus the layers keep 85-88% of the answers the annotation gives
    /// in protein search; in one fungal family only 65-67%, so the platform uses it within a genus only, and only where
    /// <see cref="MinPlacedPerProtein"/> says the relatives' proteins land on the genome.
    /// <para>
    /// It isn't an <see cref="IRecordGeneFinder"/>: it needs other genomes' genes, which a record handed to a finder doesn't bring, so no rule
    /// chooses it and an upload never asks for it. Only the Ingest's backfill-genes-relatives runs it, on public NCBI genomes.
    /// </para>
    /// </summary>
    public sealed class RelativesGeneFinder(MiniprotRunner miniprot) : IGeneFinder
    {
        /// <summary>The date the merge or the end rules last changed; stored beside miniprot's version, as the ORF rule stores its date.</summary>
        public const string RulesVersion = "2026-12-31";

        /// <summary>
        /// The least number of kept placements per protein of a relative (the mean of the two relatives' proteomes when there are two) for a
        /// layer to be stored: 0.86, 1.07 and 0.97 where the check passed, 0.63 and 0.54 where it failed. Set from the first four of those
        /// five points, before the fungal family that fell on the side it predicted.
        /// </summary>
        public const double MinPlacedPerProtein = 0.7;

        public string Name => GeneFinder.MiniprotRelatives;

        public string Label => "miniprot, from the proteins of relatives";

        public string? Version => miniprot.Version is { } version ? $"{version}+{RulesVersion}" : null;

        public FinderScope Scope { get; } = new(["eukaryote"], null,
            "It works from the annotated genomes of the same genus, which only the catalogue's NCBI eukaryotes can have, and reads a public genome from NCBI.");

        public bool IsAvailable => miniprot.IsAvailable;

        public string? HowToStart => $"use the ingest image, or set {MiniprotRunner.CommandVariable}";

        public string? Choice => null;

        public string Description =>
            "NCBI has annotated no genes on this genome, so they were placed from the closest annotated genomes of its genus: miniprot aligned their " +
            "proteins to the bases, the best placement of each stretch was kept, and each gene's start and stop were set to the nearest in-frame " +
            "start codon and the first stop. It is a prediction, not an annotation, and only genes the relatives have can be found.\n\n" +
            "In two pairs of close species (a fungus and a lotus) the genes kept 85-88% of the answers the real annotation gives in protein search, " +
            "and about two in three came out exactly as annotated, with the same start, stop and exons. 14-20% of the annotated genes had no call " +
            "at all, among them the genes only this species has. Across genera the method fell short: 91% in one plant family, 65-67% in a fungal " +
            "one, 74% across orders. That is why it is used within a genus only, and only where the relatives' proteins land on the genome " +
            $"(at least {MinPlacedPerProtein:0.0} placements per protein). Expect missing genes and some starts and exon borders other than " +
            "an annotator's.";

        /// <summary>Kept placements per protein of a relative: the mean of the relatives' protein counts is the divisor.</summary>
        public static double PlacedPerProtein(int placed, IReadOnlyCollection<int> proteinsPerRelative) =>
            proteinsPerRelative.Count == 0 || proteinsPerRelative.Sum() == 0 ? 0 : placed / (proteinsPerRelative.Sum() / (double)proteinsPerRelative.Count);
    }
}
