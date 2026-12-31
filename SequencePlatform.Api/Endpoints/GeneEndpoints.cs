using System.Security.Claims;
using Microsoft.AspNetCore.Http.HttpResults;
using Microsoft.AspNetCore.Mvc;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>
    /// A record's gene layer (P7): its genes with their BV-BRC families, its mean gene window, and one gene's windows for drawing its
    /// Z-curve. Read from that record's gene_profile_codon rows (about 150 KB for a bacterium), with the classic 9 numbers per window rebuilt
    /// exactly from the 27 (<see cref="GeneProfiles.ReadRebuiltAsync"/>); visibility is the catalogue's.
    /// </summary>
    internal static class GeneEndpoints
    {
        public static void MapGenes(this WebApplication app)
        {
            var sequences = app.MapGroup("/api/sequences").WithTags("Genes");

            app.MapGet("/api/gene-finders", Finders)
                .WithTags("Genes")
                .WithName("GetGeneFinders")
                .WithSummary("The tools that read the genes of a record nobody annotated")
                .WithDescription("What an upload's finder= can name and what a predicted layer's finder is: its name, the kinds of record and the longest it reads, " +
                    "the version it reads with on this server, and whether it can run here (where it can't, an upload that asks for genes from it is refused " +
                    "with 503, and one that doesn't ask is stored without genes and says so). description is the genes page's account of how the genes were " +
                    "found and how far to trust them. fromBases is false for a finder that works from other genomes' genes (miniprot-relatives): it " +
                    "is run on the catalogue's public NCBI genomes by the operator and never by an upload, so finder= refuses it.");

            sequences.MapGet("/{id:long}/genes", ListAsync)
                .WithName("GetGenes")
                .WithSummary("A record's stored genes and its mean gene window")
                .WithDescription("Genes of at least 50 aa that BV-BRC annotates on the record, with family and product, or that NCBI annotates on " +
                    "a eukaryote's nuclear sequences (no family), or that an upload's GenBank file gives (no family), in order of sequence and " +
                    "start. nameSource says which, and \"predicted\" marks a layer read from the bases alone where no provider annotates any: " +
                    "a prediction, not an annotation, with no family and no name per gene; finder names the tool (see /api/gene-finders: prodigal, " +
                    "orf-rule for eukaryote-infecting RNA viruses, or miniprot-relatives for an NCBI eukaryote nobody annotated, whose genes were placed " +
                    "from the proteins of the annotated genomes of its genus, named in relatives) and finderVersion what it read with. Records without a gene layer " +
                    "(eukaryotes with no annotated relative, uploads sent with predict=false) answer with no genes. Each gene carries its hydropathy, -(x + y) over its windows. For bacteria, " +
                    "archaea, viruses and eukaryotes each gene also carries membraneScore, membrane-like from membraneLikeCut; membraneRule " +
                    "names the score: mean -(x + y) (bacteria, archaea), the most water-repelling window (viruses) or a model on the whole " +
                    "profile (eukaryotes) (results/README.md section 2).")
                .ProducesProblem(StatusCodes.Status404NotFound);

            sequences.MapGet("/{id:long}/genes/path", PathAsync)
                .WithName("GetGenePath")
                .WithSummary("The record's Z-curve path built from its genes alone, in chromosome order")
                .WithDescription("origin=true starts at the replication origin when the record has one (as the 1-origin levels do), else at 0. " +
                    "sequence=N draws only the genes on the record's sequence N (an index into /genes' sequences; a eukaryote's chromosomes " +
                    "are drawn one at a time, never joined); without it the sequences follow one another. " +
                    "Each gene window is one step: window positions times its means of x, y, z over codon positions 1 and 2; reverse-strand " +
                    "genes are flipped onto the forward strand, and intergenic DNA is left out. Records without genes answer with no points.")
                .ProducesProblem(StatusCodes.Status404NotFound);

            sequences.MapGet("/{id:long}/genes/{index:int}", WindowsAsync)
                .WithName("GetGeneWindows")
                .WithSummary("One gene's stored windows: mean, trend and curvature of x, y and z over codon positions 1 and 2")
                .WithDescription("windows: 9 numbers per window, rebuilt exactly from the stored codon layer. codonWindows: that layer's 27 " +
                    "(positions 1 and 2 apart, then their 9 pair products).")
                .ProducesProblem(StatusCodes.Status404NotFound);

            sequences.MapGet("/{id:long}/genes/{index:int}/matches", MatchesAsync)
                .WithName("GetGeneMatches")
                .WithSummary("A gene's best matches among another record's genes, by the Z-curve gene score, flagged when reciprocal")
                .WithDescription("in=ID is the record searched; top (1–20, default 5) how many matches. Genes from 500 aa are compared with that " +
                    "record's long genes, shorter ones with its genes within ±10% of their length. A reciprocal best hit (the match's own best " +
                    "match back is this gene) is how orthologs are usually paired; between same-genus eukaryotes 93–99.8% of them carry the same " +
                    "protein name (results/GeneMatch_Check.csv). For records without families, such as NCBI eukaryotes. With in=ID equal to " +
                    "the gene's own record, the gene itself is left out, so the matches are its closest paralogs.")
                .ProducesValidationProblem()
                .ProducesProblem(StatusCodes.Status404NotFound);

            sequences.MapGet("/{id:long}/genes/{index:int}/neighbours", NeighboursAsync)
                .WithName("GetGeneNeighbours")
                .WithSummary("A gene's best matches among the genes of its record's nearest genomes")
                .WithDescription("For a gene with no name and no protein family — a predicted gene, or an NCBI eukaryote's — this is what can " +
                    "still be said about it: the best-matching gene in each of the record's nearest genomes (as /relatives ranks them), by the " +
                    "same codon score and length rule as /genes/{index}/matches, best first. relatives (3–25, default 10) how many genomes to " +
                    "search, top (1–20, default 5) how many neighbours to return. A reciprocal best hit is how orthologs are usually paired. " +
                    "A neighbour's name and family are the neighbour's: nothing is copied onto this gene, and nothing is stored. Note that for a " +
                    "record without amino-acid k-mers the genomes come from the dinucleotide signature, which is weak for small viruses, so a " +
                    "homolog may simply not be among them.")
                .ProducesValidationProblem()
                .ProducesProblem(StatusCodes.Status404NotFound);

            sequences.MapGet("/{id:long}/genes/pairs", PairsAsync)
                .WithName("GetGenePairs")
                .WithSummary("Every reciprocal best pair between this record's genes and another record's, by the Z-curve gene score")
                .WithDescription("in=ID is the other record. A pair is a gene and the other record's gene that are each other's best match, by the " +
                    "same score and length rule as /genes/{index}/matches: the usual way orthologs are paired, for records without shared families " +
                    "too. About 1 s on one core for two E. coli genomes, 4.5 s for two 11,000-gene fungi (2026-12-10). Refused when the two gene " +
                    "counts multiply past 200 million (large plant genomes): pick genes one at a time there.")
                .ProducesValidationProblem()
                .ProducesProblem(StatusCodes.Status404NotFound);
        }

        private static async Task<Results<Ok<GeneListResponse>, ProblemHttpResult>> ListAsync(NpgsqlDataSource dataSource, ClaimsPrincipal user,
            long id, CancellationToken cancellationToken)
        {
            var detail = await Catalogue.DetailAsync(dataSource, id, user.UserId(), cancellationToken);
            if (detail is null) return TypedResults.Problem($"No sequence {id}.", statusCode: StatusCodes.Status404NotFound);
            // The mean window reads the 9 numbers rebuilt from the codon layer; hydropathy and the membrane marks read codon position 2
            // in the codon layer itself (2026-12-04, gene_class_check.cs --codon-position: a sharper mark for every kind).
            if (await GeneProfiles.ReadRebuiltAsync(dataSource, id) is not (var profile, var codon))
                return TypedResults.Ok(new GeneListResponse(id, 0, 0, [], [], []));

            var products = await ProteinFamilies.ProductsAsync(dataSource,
                profile.Genes.Where(g => g.Family != ZCurveGeneProfile.NoFamily).Select(g => g.Family).Distinct().ToList(), cancellationToken);
            var names = await GeneProfiles.SequenceNamesAsync(dataSource, [id], cancellationToken);
            var geneNames = await GeneNames.ReadAsync(dataSource, id, cancellationToken);
            var mean = profile.MeanWindow();
            var rule = GeneProfiles.MembraneRule(detail.Record.Kind);
            var (finder, finderVersion) = await GeneNames.FinderAsync(dataSource, id, cancellationToken);
            var relatives = finder == GeneFinder.MiniprotRelatives ? await GeneRelativesPass.RelativesOfLayerAsync(dataSource, id, cancellationToken) : null;
            return TypedResults.Ok(new GeneListResponse(id, profile.Genes.Count, profile.WindowCount,
                GeneProfiles.Features.Select((f, i) => new SignatureValueResponse(f.Name, mean[i], f.Meaning, null)).ToList(),
                profile.Genes.Select((g, i) => Gene(g, i, products, geneNames) with
                {
                    Hydropathy = Math.Round(GeneProfiles.Hydropathy(codon, i), 3),
                    MembraneScore = rule is { } r ? Math.Round(GeneProfiles.MembraneScore(codon, i, r.Score), 3) : null,
                }).ToList(),
                names.GetValueOrDefault(id) ?? [],
                rule?.Cut, rule?.Score, await GeneNames.SourceAsync(dataSource, id, cancellationToken), finder, finderVersion, relatives is { Count: > 0 } ? relatives : null));
        }

        private static Ok<IReadOnlyList<GeneFinderResponse>> Finders(GeneFinders finders) =>
            TypedResults.Ok<IReadOnlyList<GeneFinderResponse>>([.. finders.All.Select(f => new GeneFinderResponse(f.Name, f.Label, f.Version, f.Scope.Kinds,
                f.Scope.MaxBases, f.IsAvailable, f.Choice, f.Description, f is IRecordGeneFinder))]);

        private static async Task<Results<Ok<GenePathResponse>, ProblemHttpResult>> PathAsync(NpgsqlDataSource dataSource, ClaimsPrincipal user,
            long id, bool origin = false, int? sequence = null, CancellationToken cancellationToken = default)
        {
            var detail = await Catalogue.DetailAsync(dataSource, id, user.UserId(), cancellationToken);
            if (detail is null) return TypedResults.Problem($"No sequence {id}.", statusCode: StatusCodes.Status404NotFound);
            if (await GeneProfiles.ReadRebuiltAsync(dataSource, id) is not (var profile, _))
                return TypedResults.Ok(new GenePathResponse(id, 0, 0, [], [], [], sequence));
            if (sequence is { } s && !profile.Genes.Any(g => g.Chromosome == s))
                return TypedResults.Problem($"Sequence {id} has no genes on its sequence {s}.", statusCode: StatusCodes.Status404NotFound);

            // A replication origin is a single circular chromosome's; one sequence of a eukaryote is drawn from its start.
            long lengthBp = detail.Record.LengthBp;
            long startBp = origin && sequence is null ? await OriginRotation.OriginBpAsync(dataSource, id, lengthBp) ?? 0 : 0;
            var path = GenePath.Build(profile, lengthBp, startBp, sequence);
            var coordinates = new double[3 * path.Points.Count];
            for (int i = 0; i < path.Points.Count; i++)
                (coordinates[3 * i], coordinates[3 * i + 1], coordinates[3 * i + 2]) =
                    (Math.Round(path.Points[i].X, 1), Math.Round(path.Points[i].Y, 1), Math.Round(path.Points[i].Z, 1));
            return TypedResults.Ok(new GenePathResponse(id, path.StartBp, path.Genes.Count, coordinates,
                path.Genes.Select(g => g.Gene).ToList(), path.Genes.Select(g => g.FirstPoint).ToList(), sequence));
        }

        private static async Task<Results<Ok<GeneWindowsResponse>, ProblemHttpResult>> WindowsAsync(NpgsqlDataSource dataSource, ClaimsPrincipal user,
            long id, int index, CancellationToken cancellationToken)
        {
            if (!await Catalogue.IsVisibleAsync(dataSource, id, user.UserId(), cancellationToken))
                return TypedResults.Problem($"No sequence {id}.", statusCode: StatusCodes.Status404NotFound);
            if (await GeneProfiles.ReadRebuiltAsync(dataSource, id) is not (var profile, var codon) || index < 0 || index >= profile.Genes.Count)
                return TypedResults.Problem($"Sequence {id} has no gene {index}.", statusCode: StatusCodes.Status404NotFound);

            var gene = profile.Genes[index];
            var products = gene.Family == ZCurveGeneProfile.NoFamily ? [] : await ProteinFamilies.ProductsAsync(dataSource, [gene.Family], cancellationToken);
            var geneNames = await GeneNames.ReadAsync(dataSource, id, cancellationToken);
            return TypedResults.Ok(new GeneWindowsResponse(id, Gene(gene, index, products, geneNames), ZCurveGeneProfile.WindowOf(gene.Residues),
                Split(profile.WindowsOf(index), ZCurveGeneProfile.FeatureCount),
                Split(codon.WindowsOf(index), ZCurveCodonProfile.FeatureCount)));
        }

        /// <summary>Window-major values as one list per window.</summary>
        internal static List<IReadOnlyList<double>> Split(double[] values, int perWindow) =>
            Enumerable.Range(0, values.Length / perWindow).Select(w => (IReadOnlyList<double>)values[(w * perWindow)..((w + 1) * perWindow)]).ToList();

        private static async Task<Results<Ok<GeneMatchListResponse>, ValidationProblem, ProblemHttpResult>> MatchesAsync(NpgsqlDataSource dataSource,
            ClaimsPrincipal user, long id, int index, [FromQuery(Name = "in")] long? other, int top = 5, CancellationToken cancellationToken = default)
        {
            if (other is not { } target)
                return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["in"] = ["Give the record to search, as in=ID."] });
            if (top is < 1 or > 20) return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["top"] = ["top is 1 to 20."] });
            foreach (var record in new[] { id, target })
                if (!await Catalogue.IsVisibleAsync(dataSource, record, user.UserId(), cancellationToken))
                    return TypedResults.Problem($"No sequence {record}.", statusCode: StatusCodes.Status404NotFound);
            if (await GeneProfiles.ReadAsync(dataSource, id) is not { } profile || index < 0 || index >= profile.Genes.Count)
                return TypedResults.Problem($"Sequence {id} has no gene {index}.", statusCode: StatusCodes.Status404NotFound);
            var searched = target == id ? profile : await GeneProfiles.ReadAsync(dataSource, target);
            if (searched is null) return TypedResults.Problem($"Sequence {target} has no stored genes.", statusCode: StatusCodes.Status404NotFound);

            // The codon score: the same share of same-named reciprocal pairs as the classic one, 2-3% more of them (gene_match_check.cs, 2026-12-03).
            var (matches, compared) = GeneMatching.Find(profile, index, searched, top, sameRecord: target == id);
            var families = matches.Select(m => searched.Genes[m.Gene].Family).Append(profile.Genes[index].Family)
                .Where(f => f != ZCurveGeneProfile.NoFamily).Distinct().ToList();
            var products = families.Count == 0 ? new Dictionary<int, string>() : await ProteinFamilies.ProductsAsync(dataSource, families, cancellationToken);
            var geneNames = await GeneNames.ReadManyAsync(dataSource, [id, target], cancellationToken);
            return TypedResults.Ok(new GeneMatchListResponse(id, Gene(profile.Genes[index], index, products, geneNames.GetValueOrDefault(id)), target, compared,
                matches.Select(m => new GeneMatchResponse(Gene(searched.Genes[m.Gene], m.Gene, products, geneNames.GetValueOrDefault(target)),
                    Math.Round(m.Score, 6), m.Reciprocal)).ToList(), "codon"));
        }

        /// <summary>
        /// A gene's best match in each of its record's nearest genomes. For a gene the provider never named — a predicted one above all —
        /// this is what can still be said about it, and it is said as a neighbour: the hit's name and family stay the hit's. Bounded work,
        /// so it answers on request: a virus of three genes against ten relatives is a few thousand window comparisons.
        /// </summary>
        private static async Task<Results<Ok<GeneNeighbourListResponse>, ValidationProblem, ProblemHttpResult>> NeighboursAsync(
            NpgsqlDataSource dataSource, SignatureIndex signatures, ClaimsPrincipal user, long id, int index, int relatives = 10, int top = 5,
            CancellationToken cancellationToken = default)
        {
            if (relatives is < 3 or > 25)
                return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["relatives"] = ["relatives is 3 to 25."] });
            if (top is < 1 or > 20) return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["top"] = ["top is 1 to 20."] });
            var detail = await Catalogue.DetailAsync(dataSource, id, user.UserId(), cancellationToken);
            if (detail is null) return TypedResults.Problem($"No sequence {id}.", statusCode: StatusCodes.Status404NotFound);
            if (await GeneProfiles.ReadAsync(dataSource, id) is not { } profile || index < 0 || index >= profile.Genes.Count)
                return TypedResults.Problem($"Sequence {id} has no gene {index}.", statusCode: StatusCodes.Status404NotFound);
            if (SignatureIndex.GroupOf(detail.Record.Kind) is not string group)
                throw new ArgumentException($"Sequence {id} is a {detail.Record.Kind}: its genomes aren't ranked by signature, so it has no nearest genomes to search.");
            var (_, counts) = (await SignatureIndex.ReadCountsAsync(dataSource, [id], cancellationToken))[id];
            if (counts is null)
                throw new ArgumentException($"Sequence {id} was uploaded as a profile, so it has no dinucleotide counts and no nearest genomes.");

            await signatures.RefreshAsync(cancellationToken);
            var nearest = await signatures.RelativesAsync(id, counts, group, user.UserId(), relatives, cancellationToken);
            // One match per neighbouring genome, so a single gene-rich genome can't fill the list; the best across them are kept.
            var found = new List<(Relative Relative, GeneMatching.Match Match, ZCurveCodonProfile Other, int Compared)>();
            foreach (var relative in nearest.Items)
            {
                if (await GeneProfiles.ReadAsync(dataSource, relative.Id) is not { } other) continue;
                var (matches, compared) = GeneMatching.Find(profile, index, other, 1);
                if (matches.Count > 0) found.Add((relative, matches[0], other, compared));
            }
            var best = found.OrderByDescending(f => f.Match.Score).ThenBy(f => f.Relative.Id).Take(top).ToList();

            var records = await Catalogue.ByIdsAsync(dataSource, best.Select(b => b.Relative.Id).ToList(), cancellationToken);
            var families = best.Select(b => b.Other.Genes[b.Match.Gene].Family).Append(profile.Genes[index].Family)
                .Where(f => f != ZCurveGeneProfile.NoFamily).Distinct().ToList();
            var products = families.Count == 0 ? new Dictionary<int, string>() : await ProteinFamilies.ProductsAsync(dataSource, families, cancellationToken);
            var names = await GeneNames.ReadManyAsync(dataSource, best.Select(b => b.Relative.Id).Append(id).ToHashSet(), cancellationToken);
            var sources = await GeneNames.SourcesAsync(dataSource, best.Select(b => b.Relative.Id).Append(id).ToHashSet(), cancellationToken);
            return TypedResults.Ok(new GeneNeighbourListResponse(id, Gene(profile.Genes[index], index, products, names.GetValueOrDefault(id)),
                nearest.Signature, found.Count,
                best.Where(b => records.ContainsKey(b.Relative.Id)).Select(b => new GeneNeighbourResponse(
                    Gene(b.Other.Genes[b.Match.Gene], b.Match.Gene, products, names.GetValueOrDefault(b.Relative.Id)),
                    Math.Round(b.Match.Score, 6), b.Match.Reciprocal, SequenceSummaryResponse.From(records[b.Relative.Id]),
                    Math.Round(b.Relative.Distance, 6), b.Compared, sources.GetValueOrDefault(b.Relative.Id))).ToList(),
                sources.GetValueOrDefault(id)));
        }

        // Half the cores, as the CVTree index builds: a pairing shouldn't hold up the searches and pages the API serves meanwhile.
        private static async Task<Results<Ok<GenePairListResponse>, ValidationProblem, ProblemHttpResult>> PairsAsync(NpgsqlDataSource dataSource,
            ClaimsPrincipal user, long id, [FromQuery(Name = "in")] long? other, CancellationToken cancellationToken = default)
        {
            if (other is not { } target)
                return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["in"] = ["Give the other record, as in=ID."] });
            if (target == id)
                return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["in"] = ["Give another record: a record's genes pair with themselves."] });
            foreach (var record in new[] { id, target })
                if (!await Catalogue.IsVisibleAsync(dataSource, record, user.UserId(), cancellationToken))
                    return TypedResults.Problem($"No sequence {record}.", statusCode: StatusCodes.Status404NotFound);
            var profiles = new ZCurveCodonProfile[2];
            foreach (var (record, i) in new[] { (id, 0), (target, 1) })
                if (await GeneProfiles.ReadAsync(dataSource, record) is { } read) profiles[i] = read;
                else return TypedResults.Problem($"Sequence {record} has no stored genes.", statusCode: StatusCodes.Status404NotFound);
            var (profile, searched) = (profiles[0], profiles[1]);
            if ((long)profile.Genes.Count * searched.Genes.Count > GeneMatching.MaxGeneProduct)
                return TypedResults.ValidationProblem(new Dictionary<string, string[]> { ["in"] = [$"{profile.Genes.Count:N0} × {searched.Genes.Count:N0} " +
                    "genes is too many to pair at once; pick genes one at a time with /genes/{index}/matches."] });

            var pairs = await Task.Run(() => GeneMatching.ReciprocalPairs(profile, searched, Math.Max(1, Environment.ProcessorCount / 2)), cancellationToken);
            var families = pairs.SelectMany(p => new[] { profile.Genes[p.Gene].Family, searched.Genes[p.Other].Family })
                .Where(f => f != ZCurveGeneProfile.NoFamily).Distinct().ToList();
            var products = families.Count == 0 ? new Dictionary<int, string>() : await ProteinFamilies.ProductsAsync(dataSource, families, cancellationToken);
            var geneNames = await GeneNames.ReadManyAsync(dataSource, [id, target], cancellationToken);
            return TypedResults.Ok(new GenePairListResponse(id, target, profile.Genes.Count, searched.Genes.Count,
                pairs.Select(p => new GenePairResponse(Gene(profile.Genes[p.Gene], p.Gene, products, geneNames.GetValueOrDefault(id)),
                    Gene(searched.Genes[p.Other], p.Other, products, geneNames.GetValueOrDefault(target)), Math.Round(p.Score, 6))).ToList()));
        }

        private static GeneResponse Gene(ZCurveGeneProfile.Gene g, int index, Dictionary<int, string> products, string?[]? names = null) =>
            new(index, g.Start, g.End, g.Reverse ? Strand.Reverse : Strand.Forward, g.Residues, g.WindowCount,
                g.Family == ZCurveGeneProfile.NoFamily ? null : ProteinFamilies.Format(g.Family), products.GetValueOrDefault(g.Family), g.Chromosome,
                Name: names is not null && index < names.Length ? names[index] : null);
    }
}
