using Npgsql;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One coding sequence on a record: [Start, End) 0-based, its strand, its protein family (or <see cref="ZCurveGeneProfile.NoFamily"/>) and its name.</summary>
    public sealed record PlacedCds(int Start, int End, bool Reverse, int Family, string? Product);

    /// <summary>
    /// A record's gene layer, built from its bases: the codon gene profile in stored order, each stored gene's protein and name in that
    /// order, and the amino-acid k-mer counts of every usable coding sequence (short ones included, as CVTree reads them). Residues is the
    /// residue gene profile (L41, migration 0030) of the same genes in the same order.
    /// </summary>
    public sealed record RecordGenes(ZCurveCodonProfile Genes, List<string> Proteins, Dictionary<int, int[]> ProteinCounts, string?[] Names,
        int CleanTranslations, ZCurveResidueProfile Residues);

    /// <summary>
    /// The gene layer of one record whose coding sequences are given by place, shared by the BV-BRC gene pass (Ingest backfill-genes) and
    /// GenBank uploads (C4b): the same rows from the same bases and places, whichever path wrote them. The bases live only in memory.
    /// </summary>
    public static class RecordGeneLayer
    {
        /// <summary>The coding sequences a gene layer profiles: inside the record and a whole number of codons; the rest are left out.</summary>
        public static List<PlacedCds> Usable(IEnumerable<PlacedCds> codingSequences, int recordLength) =>
            codingSequences.Where(c => c.Start >= 0 && c.End <= recordLength && c.End > c.Start && (c.End - c.Start) % 3 == 0).ToList();

        /// <param name="usable">From <see cref="Usable"/>.</param>
        /// <param name="geneticCode">A 64-letter translation table, as <see cref="ZCurveGeneProfile.standardCode"/>.</param>
        public static RecordGenes FromRecord(string sequence, IReadOnlyList<PlacedCds> usable, string geneticCode)
        {
            var places = usable.Select(c => (c.Start, c.End, c.Reverse, c.Family)).ToList();
            var genes = GeneProfiles.InStoredOrder(ZCurveCodonProfile.FromRecord(sequence, places, geneticCode));
            var residues = GeneProfiles.InStoredOrder(ZCurveResidueProfile.FromRecord(sequence, places, geneticCode));
            if (!residues.Genes.SequenceEqual(genes.Genes)) throw new InvalidOperationException("The residue profile's genes differ from the codon profile's.");
            var proteins = usable.Select(c => ZCurveGeneProfile.Translate(ZCurveGeneProfile.CodingSequence(sequence, c.Start, c.End, c.Reverse), geneticCode)).ToList();
            var proteinAt = new Dictionary<(int, int, bool), string>();
            for (int c = 0; c < usable.Count; c++) proteinAt.TryAdd((usable[c].Start, usable[c].End, usable[c].Reverse), proteins[c]);
            return new RecordGenes(genes, genes.Genes.Select(g => proteinAt[(g.Start, g.End, g.Reverse)]).ToList(),
                ProteinKmers.Ks.ToDictionary(k => k, k => AminoAcidKmers.Count(proteins, k)),
                GeneNames.Match(genes.Genes, ProductsByPlace(usable)).Names, proteins.Count(p => !p.Contains('*')), residues);
        }

        /// <summary>Each coding sequence's name by where it lies (the first where two share a place), keyed as <see cref="GeneNames.Match"/> wants.</summary>
        public static Dictionary<(int Sequence, int Start, int End, bool Reverse), string?> ProductsByPlace(IEnumerable<PlacedCds> codingSequences)
        {
            var byPlace = new Dictionary<(int, int, int, bool), string?>();
            foreach (var c in codingSequences) byPlace.TryAdd((0, c.Start, c.End, c.Reverse), c.Product);
            return byPlace;
        }

        /// <summary>
        /// The status a layer's amino-acid k-mer counts are stored under: the one place that decides it. A predicted layer
        /// (<see cref="GenePrediction"/>) gets <see cref="ProteinKmers.Predicted"/>, which every reader of the curated CVTree index filters
        /// out, so the signatures, relatives and trees that rank genomes by protein content stay on curated proteins and a predicted vector
        /// is served only as the suggested view (migration 0032).
        /// </summary>
        public static string KmerStatusOf(string nameSource) => nameSource == GenePrediction.Source ? ProteinKmers.Predicted : ProteinKmers.Done;

        /// <summary>A layer an <see cref="IGeneFinder"/> predicted: written as any other, under the predicted source and naming its tool.</summary>
        public static Task WritePredictedAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, RecordGenes layer,
            string finder, string? finderVersion = null) => WriteAsync(connection, transaction, sequenceId, layer, GenePrediction.Source, finder, finderVersion);

        /// <summary>
        /// Writes a finished layer in the caller's transaction, replacing any the record had: its gene profile rows (codon and residue),
        /// its names from <paramref name="nameSource"/> and its amino-acid k-mer counts.
        /// </summary>
        public static async Task WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, RecordGenes layer,
            string nameSource, string? finder = null, string? finderVersion = null)
        {
            if (!await GeneProfiles.WriteAsync(connection, transaction, sequenceId, layer.Genes, layer.Residues))
                throw new InvalidOperationException($"A gene profile bucket of record {sequenceId} is over {GeneProfiles.MaxRowBytes:N0} bytes.");
            await GeneNames.WriteAsync(connection, transaction, sequenceId, nameSource, layer.Names, finder: finder, finderVersion: finderVersion);
            var status = KmerStatusOf(nameSource);
            foreach (var k in ProteinKmers.Ks)
                await ProteinKmers.WriteAsync(connection, transaction, sequenceId, k, status, layer.Genes.Genes.Count, layer.ProteinCounts[k]);
        }
    }
}
