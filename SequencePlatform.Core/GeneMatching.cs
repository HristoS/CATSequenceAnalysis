using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// A gene's best matches among another record's stored genes, by the Z-curve gene score alone (the query being the gene's own stored
    /// windows), each gene compared only with genes of its own kind: from 500 aa the other long genes (windows of 333 positions from the
    /// start codon), below that the genes within ±10% of its length (5 windows each). A match is reciprocal when it is the best and its own
    /// best match back in the first record is the gene: the usual way orthologs are paired. Scored on the codon layer
    /// (<see cref="ZCurveCodonProfile.Score"/>). Between two Podospora and two Nelumbo genomes, 99.7% and 92.9% of reciprocal pairs with
    /// named proteins on both sides carry the same NCBI protein name, against 0.5% and 0.2% by chance, as good as amino-acid 4-mers and the
    /// classic score, which the codon score beats by 2-3% more such pairs at the same share (gene_match_check.cs, results/GeneMatch_Check.csv). Between distant species it hasn't been measured. Used where no family
    /// is annotated, as on NCBI eukaryotes. Within one record a gene isn't its own match, so the matches are its closest paralogs.
    /// </summary>
    public static class GeneMatching
    {
        /// <param name="Gene">Its index in the other record's genes.</param>
        /// <param name="Reciprocal">A reciprocal best hit: the best match, and its own best match back in the first record is the queried gene.</param>
        public sealed record Match(int Gene, double Score, bool Reciprocal);

        /// <param name="Gene">Its index in the first record's genes.</param>
        /// <param name="Other">Its reciprocal best hit's index in the other record's genes.</param>
        /// <param name="Score">The pair's score, gene against other (as <see cref="Find"/> gives it).</param>
        public sealed record Pair(int Gene, int Other, double Score);

        /// <summary>The most gene pairs one <see cref="ReciprocalPairs"/> call may compare: two 11,000-gene Podospora genomes are 121 M
        /// (4.5 s on one thread, 2.0 s on 8; rbh_timing, 2026-12-10), two 35,000-gene plants about 1.2 G, which is left to a job.</summary>
        public const long MaxGeneProduct = 200_000_000;

        /// <summary>
        /// Every reciprocal best hit between two records: gene a's best match in <paramref name="other"/> is b, and b's best match back in
        /// <paramref name="profile"/> is a, by the same score, kinds and tie-break (lower index) as <see cref="Find"/>. Each direction's best
        /// matches are computed once, so this is two passes over the comparable pairs, not one <see cref="Find"/> per gene.
        /// </summary>
        /// <returns>The pairs in the first record's gene order.</returns>
        public static IReadOnlyList<Pair> ReciprocalPairs(ZCurveCodonProfile profile, ZCurveCodonProfile other, int maxDegreeOfParallelism = 1)
        {
            if ((long)profile.Genes.Count * other.Genes.Count > MaxGeneProduct)
                throw new ArgumentException($"{profile.Genes.Count:N0} × {other.Genes.Count:N0} genes is more than one pairing compares at once.");
            var forward = BestAll(profile, other, maxDegreeOfParallelism);
            var backward = BestAll(other, profile, maxDegreeOfParallelism);
            var pairs = new List<Pair>();
            for (int a = 0; a < forward.Length; a++)
                if (forward[a].Gene is var b and >= 0 && backward[b].Gene == a) pairs.Add(new Pair(a, b, forward[a].Score));
            return pairs;
        }

        // Each gene's best match in `other` (-1 when no gene of its kind there), its query built once.
        private static (int Gene, double Score)[] BestAll(ZCurveCodonProfile own, ZCurveCodonProfile other, int maxDegreeOfParallelism)
        {
            var best = new (int Gene, double Score)[own.Genes.Count];
            Parallel.For(0, own.Genes.Count, new ParallelOptions { MaxDegreeOfParallelism = Math.Max(1, maxDegreeOfParallelism) }, a =>
            {
                var query = ZCurveCodonProfile.QueryFromFeatures(own.WindowsOf(a));
                var candidate = Comparable(own.Genes[a].Residues);
                int top = -1;
                double topScore = double.NegativeInfinity;
                for (int g = 0; g < other.Genes.Count; g++)
                    if (candidate(other.Genes[g]) && other.Score(query, g) is var s && s > topScore) (topScore, top) = (s, g);
                best[a] = (top, topScore);
            });
            return best;
        }

        /// <summary>Each gene's stored 27 numbers per window are its query.</summary>
        /// <returns>The <paramref name="top"/> best matches, best first, and how many genes of <paramref name="other"/> were compared.</returns>
        public static (IReadOnlyList<Match> Matches, int Compared) Find(ZCurveCodonProfile profile, int gene, ZCurveCodonProfile other, int top,
            bool sameRecord = false) =>
            Find(profile.Genes, gene, other.Genes,
                a => { var query = ZCurveCodonProfile.QueryFromFeatures(profile.WindowsOf(a)); return b => other.Score(query, b); },
                b => { var query = ZCurveCodonProfile.QueryFromFeatures(other.WindowsOf(b)); return a => profile.Score(query, a); }, top, sameRecord);

        // forward(a) builds gene a's query once and scores it against the other record's genes; backward(b) the other way.
        private static (IReadOnlyList<Match> Matches, int Compared) Find(IReadOnlyList<ZCurveGeneProfile.Gene> genes, int gene,
            IReadOnlyList<ZCurveGeneProfile.Gene> otherGenes, Func<int, Func<int, double>> forward, Func<int, Func<int, double>> backward, int top,
            bool sameRecord)
        {
            ArgumentOutOfRangeException.ThrowIfNegative(gene);
            ArgumentOutOfRangeException.ThrowIfGreaterThanOrEqual(gene, genes.Count);
            var ranked = Rank(genes[gene], otherGenes, forward(gene), sameRecord ? gene : -1, out int compared);
            var matches = ranked.Take(top).Select((m, rank) =>
                new Match(m.Gene, m.Score, rank == 0 && Best(otherGenes[m.Gene], genes, backward(m.Gene), sameRecord ? m.Gene : -1) == gene)).ToList();
            return (matches, compared);
        }

        // Every candidate of `other` with its score, best first (ties by index); `skip` is a gene of `other` left out.
        private static List<(int Gene, double Score)> Rank(ZCurveGeneProfile.Gene own, IReadOnlyList<ZCurveGeneProfile.Gene> other,
            Func<int, double> score, int skip, out int compared)
        {
            var candidate = Comparable(own.Residues);
            var scored = new List<(int Gene, double Score)>();
            for (int g = 0; g < other.Count; g++)
                if (g != skip && candidate(other[g]) && score(g) is var s && !double.IsNaN(s)) scored.Add((g, s));
            compared = scored.Count;
            scored.Sort((a, b) => b.Score != a.Score ? b.Score.CompareTo(a.Score) : a.Gene.CompareTo(b.Gene));
            return scored;
        }

        private static Func<ZCurveGeneProfile.Gene, bool> Comparable(int residues) => residues >= ZCurveGeneProfile.LongResidues
            ? gene => gene.Residues >= ZCurveGeneProfile.LongResidues
            : gene => gene.Residues < ZCurveGeneProfile.LongResidues && Math.Abs(gene.Residues - residues) <= ProteinSearch.LengthBand * residues;

        private static int Best(ZCurveGeneProfile.Gene own, IReadOnlyList<ZCurveGeneProfile.Gene> other, Func<int, double> score, int skip)
        {
            var candidate = Comparable(own.Residues);
            int best = -1;
            double top = double.NegativeInfinity;
            for (int g = 0; g < other.Count; g++)
                if (g != skip && candidate(other[g]) && score(g) is var s && s > top) (top, best) = (s, g);
            return best;
        }
    }
}
