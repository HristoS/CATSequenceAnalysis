namespace SequencePlatform.Core
{
    /// <summary>
    /// Prodigal 2.6.3 (<see cref="ProdigalRunner"/>) as a finder: the platform's tool for bacteria, archaea, plasmids and every virus the ORF
    /// rule doesn't take. Cellular records are read together, a chromosome and its plasmids as one genome, so Prodigal trains on all of it; each
    /// virus is read alone with Prodigal's stored models.
    /// </summary>
    public sealed class ProdigalGeneFinder(ProdigalRunner prodigal) : IRecordGeneFinder
    {
        // Prodigal trains on a genome from this size up, as in our measurement; a smaller one uses its stored models.
        private const int minTrainingBases = 20_000;

        public string Name => GeneFinder.Prodigal;

        public string Label => "Prodigal";

        public string? Version => prodigal.Version;

        public FinderScope Scope { get; } = new(["virus", "bacterium", "archaeon", "plasmid"]);

        public bool IsAvailable => prodigal.IsAvailable;

        public string? HowToStart => $"use the ingest image, or set {ProdigalRunner.CommandVariable}";

        public string? Choice => null;

        public string Description =>
            "No provider annotates genes on this record, so Prodigal read them from the bases alone. It is the usual gene finder for bacteria, " +
            "archaea and phages.\n\n" +
            "On 100 annotated phages (Prodigal 2.6.3) it found 96.4% of the genes, 96.0% of its calls were annotated genes, and 87.3% of the genes " +
            "got the annotated start. On 100 other viruses it found 93.4%, but only 63.1% with the annotated start. So expect a few genes to be " +
            "missing, a few to be spurious, and some to start earlier or later than a curator would put them, most of all in viruses of eukaryotes.";

        public async Task<PredictedLayer[]> PredictAsync(IReadOnlyList<UnannotatedRecord> records, CancellationToken cancellationToken = default)
        {
            var layers = new PredictedLayer[records.Count];
            foreach (var group in Enumerable.Range(0, records.Count).GroupBy(r => records[r].Kind == "virus"))
            {
                var indices = group.ToList();
                var sequences = indices.Select(r => records[r].Sequence).ToList();
                // Plasmids alone are read with the stored models, as Prodigal's manual advises: they are too short and mixed to train on.
                bool single = indices.Any(r => records[r].Kind is "bacterium" or "archaeon") && sequences.Sum(s => (long)s.Length) >= minTrainingBases;
                var order = indices.Select(r => records[r].TaxOrder).FirstOrDefault(o => o is not null);
                var found = await prodigal.GenesAsync(sequences, single, GeneFinder.GeneticCodeOf(order), cancellationToken);
                for (int i = 0; i < indices.Count; i++) layers[indices[i]] = new PredictedLayer(Name, Layer(sequences[i], found[i]), Version: Version);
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
