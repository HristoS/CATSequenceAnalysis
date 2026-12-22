using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>One relative: a genome and how far its signature is from the query's (in the units of the response's signature).</summary>
    public sealed record RelativeResponse(double Distance, SequenceSummaryResponse Sequence, string Href);

    /// <summary>A record's nearest genomes, nearest first, by amino-acid CVTree or by dinucleotide signature.</summary>
    /// <param name="Group">cellular (bacteria and archaea) or viral: relatives come from the query's own group.</param>
    /// <param name="Signature">What was compared.</param>
    public sealed record RelativesResponse(long Id, string Group, string Signature, IReadOnlyList<RelativeResponse> Items);

    /// <summary>One guessed host genus.</summary>
    /// <param name="Family">The genus's commonest provider family among its stored genomes.</param>
    /// <param name="Distance">From the virus's 6-mer frequencies to the genus's nearest stored genome's; smaller is closer.</param>
    public sealed record HostGuessResponse(string Genus, string? Family, double Distance)
    {
        internal static HostGuessResponse From(HostGuess g) => new(g.Genus, g.Family, Math.Round(g.Distance, 6));
    }

    /// <summary>A virus's likely host genera by 6-mer composition, nearest first (P9 E2b's arm A6), computed on request.</summary>
    /// <param name="Hosts">Stored bacterial and archaeal genomes compared.</param>
    /// <param name="Genera">Their genera: the guesses come from these.</param>
    public sealed record HostGuessesResponse(long Id, string Method, int Hosts, int Genera, IReadOnlyList<HostGuessResponse> Guesses);

    /// <summary>One value of a signature view.</summary>
    /// <param name="Ratio">Karlin view only: rho* itself, observed / expected (below 1: the pair is avoided).</param>
    public sealed record SignatureValueResponse(string Name, double Value, string Meaning, double? Ratio)
    {
        internal static SignatureValueResponse From(SignatureValue v) => new(v.Name, v.Value, v.Meaning, v.Ratio);
    }

    /// <summary>
    /// A record's dinucleotide signature. The two views are the same 16 numbers in two coordinate systems: zcurve gives the
    /// coefficients on the Z-curve axes of neighbouring bases (the complete second-order Z-curve), karlin the per-dinucleotide log rho*.
    /// </summary>
    public sealed record SignatureResponse(long Id, string View, string Signature, IReadOnlyList<SignatureValueResponse> Values);

    /// <summary>A tree of genomes, from amino-acid CVTree vectors or dinucleotide signatures.</summary>
    /// <param name="Newick">Leaf labels are record ids.</param>
    /// <param name="Leaves">The records at the leaves, in id order.</param>
    /// <param name="WithoutCvTree">Leaves without an amino-acid CVTree vector (no gene layer) that made a tree of bacteria, archaea or viruses
    /// fall back to the dinucleotide signature; leaving them out gives a CVTree tree. Empty when CVTree was used.</param>
    /// <param name="Suggested">Leaves whose vector came from a predicted gene layer rather than an annotation, so the tree is a suggestion
    /// where they sit. With two or more of them the tree also compares one guess with another, which nothing has measured.</param>
    public sealed record TreeResponse(string Method, string Signature, string Newick, IReadOnlyList<SequenceSummaryResponse> Leaves,
        IReadOnlyList<long> WithoutCvTree, IReadOnlyList<long> Suggested);

    /// <summary>One dinucleotide's weight on a map axis.</summary>
    public sealed record LandscapeLoadingResponse(string Dinucleotide, double Weight);

    /// <summary>One axis of the map.</summary>
    /// <param name="ExplainedVariance">The axis's share of the signatures' total variance.</param>
    /// <param name="TopLoadings">The dinucleotides that weigh most on it, heaviest first.</param>
    public sealed record LandscapeAxisResponse(double ExplainedVariance, IReadOnlyList<LandscapeLoadingResponse> TopLoadings);

    /// <summary>
    /// The public catalogue on two axes, one genome per species. Parallel arrays with one entry per genome, because a map holds thousands;
    /// a taxon is an index into its list, -1 when the genome has none.
    /// </summary>
    /// <param name="Group">all, cellular (bacteria and archaea) or viral.</param>
    /// <param name="Signature">What was mapped.</param>
    public sealed record LandscapeResponse(string Group, string Signature, long[] Ids, string[] Names, double[] X, double[] Y, double[] Z, double[] Gc, long[] LengthBp,
        string[] Domains, int[] Domain, string[] Phyla, int[] Phylum, string[] Families, int[] Family, string[] Genera, int[] Genus,
        IReadOnlyList<LandscapeAxisResponse> Axes)
    {
        private const int coordinateDecimals = 5;
        private const int gcDecimals = 4;

        internal static LandscapeResponse From(LandscapeMap map)
        {
            var points = map.Points;
            var (domains, domain) = Indexed(points.Select(p => p.Domain));
            var (phyla, phylum) = Indexed(points.Select(p => p.Phylum));
            var (families, family) = Indexed(points.Select(p => p.Family));
            var (genera, genus) = Indexed(points.Select(p => p.Genus));
            return new LandscapeResponse(map.Group, SignatureIndex.Description,
                points.Select(p => p.Id).ToArray(), points.Select(p => p.Name).ToArray(),
                points.Select(p => Math.Round(p.X, coordinateDecimals)).ToArray(), points.Select(p => Math.Round(p.Y, coordinateDecimals)).ToArray(),
                points.Select(p => Math.Round(p.Z, coordinateDecimals)).ToArray(),
                points.Select(p => Math.Round(p.Gc, gcDecimals)).ToArray(), points.Select(p => p.LengthBp).ToArray(),
                domains, domain, phyla, phylum, families, family, genera, genus,
                map.Axes.Select(a => new LandscapeAxisResponse(a.ExplainedVariance,
                    a.TopLoadings.Select(l => new LandscapeLoadingResponse(l.Dinucleotide, l.Weight)).ToList())).ToList());
        }

        private static (string[] Names, int[] Indexes) Indexed(IEnumerable<string?> taxa)
        {
            var values = taxa.ToList();
            var names = values.OfType<string>().Distinct().Order(StringComparer.Ordinal).ToArray();
            var positions = names.Select((name, i) => (name, i)).ToDictionary(x => x.name, x => x.i);
            return (names, values.Select(t => t is null ? -1 : positions[t]).ToArray());
        }
    }
}
