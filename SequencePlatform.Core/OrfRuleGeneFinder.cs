namespace SequencePlatform.Core
{
    /// <summary>
    /// Our ORF rule (<see cref="GenePrediction"/>) as a finder, for the eukaryote-infecting RNA viruses it was measured on, where it beats Prodigal
    /// (results/README.md section 2).
    /// </summary>
    public sealed class OrfRuleGeneFinder : IRecordGeneFinder
    {
        // Well above the longest genome it was measured for (about 41 kbp, a coronavirus), and its cost grows with the square of the ORFs.
        public const int MaxBases = 100_000;

        public string Name => GeneFinder.OrfRule;

        public string Label => "the ORF rule for RNA viruses";

        // The date its rule last changed (nested genes): the layers read before it were rewritten with it, by backfill-genes-predicted --again.
        public string? Version => "2026-12-30";

        public FinderScope Scope { get; } = new(["virus"], MaxBases,
            "It was measured on eukaryote-infecting RNA viruses, whose genomes and segments are tens of kbp; bacteria, archaea and phages start at a " +
            "Shine-Dalgarno sequence, where Prodigal is far better.");

        public bool IsAvailable => true;

        public string? HowToStart => null;

        public string? Choice => "Predict them: RNA virus of a eukaryote";

        public string Description =>
            "No provider annotates genes on this record, so they were read from the bases alone: every ORF of 50 aa and up, from its first in-frame " +
            "ATG to its stop, kept longest first. One buried in a longer gene is kept only when it starts near that gene's start.\n\n" +
            "On 466 annotated genomes of eukaryote-infecting RNA viruses the rule found 98.1% of the genes, with 0.33 extra calls for every real " +
            "gene, and gave 92.2% of them the annotated start. So expect a few genes to be spurious, and some to start earlier or later than a " +
            "curator would put them.";

        public Task<PredictedLayer[]> PredictAsync(IReadOnlyList<UnannotatedRecord> records, CancellationToken cancellationToken = default) =>
            Task.FromResult(records.Select(r => new PredictedLayer(Name, GenePrediction.Layer(r.Sequence), GenePrediction.Candidates(r.Sequence).Count, Version)).ToArray());
    }
}
