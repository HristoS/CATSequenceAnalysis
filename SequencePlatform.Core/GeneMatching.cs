using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// A gene's best matches among another record's stored genes, by the Z-curve gene score alone (the query being the gene's own stored
    /// windows), each gene compared only with genes of its own kind: from 500 aa the other long genes (windows of 333 positions from the
    /// start codon), below that the genes within ±10% of its length (5 windows each). A match is reciprocal when it is the best and its own
    /// best match back in the first record is the gene: the usual way orthologs are paired. Scored on the codon layer
    /// (<see cref="ZCurveCodonProfile.Score"/>) when both records have it, else on the classic one (<see cref="ZCurveGeneProfile.Score"/>).
    /// Between two Podospora and two Nelumbo genomes, 99.7% and 92.9% of reciprocal pairs with named proteins on both sides carry the same
    /// NCBI protein name, against 0.5% and 0.2% by chance, as good as amino-acid 4-mers; the codon score finds 2-3% more such pairs at the
    /// same share (gene_match_check.cs, results/GeneMatch_Check.csv). Between distant species it hasn't been measured. Used where no family
    /// is annotated, as on NCBI eukaryotes. Within one record a gene isn't its own match, so the matches are its closest paralogs.
    /// </summary>
    public static class GeneMatching
    {
        /// <param name="Gene">Its index in the other record's genes.</param>
        /// <param name="Reciprocal">A reciprocal best hit: the best match, and its own best match back in the first record is the queried gene.</param>
        public sealed record Match(int Gene, double Score, bool Reciprocal);

        /// <returns>The <paramref name="top"/> best matches, best first, and how many genes of <paramref name="other"/> were compared.</returns>
        public static (IReadOnlyList<Match> Matches, int Compared) Find(ZCurveGeneProfile profile, int gene, ZCurveGeneProfile other, int top,
            bool sameRecord = false) =>
            Find(profile.Genes, gene, other.Genes,
                a => { var query = profile.WindowsOf(a); return b => other.Score(query, b); },
                b => { var query = other.WindowsOf(b); return a => profile.Score(query, a); }, top, sameRecord);

        /// <summary>The same on the codon layer: each gene's stored 27 numbers per window as the query.</summary>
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
