using SequenceAnalyses;

namespace SequencePlatform.Ingest
{
    /// <summary>An annotated genome of the target's genus whose proteins may be placed on it; its CDS file and assembly report sit beside its FASTA.</summary>
    /// <param name="Species">The first two words of its organism's name.</param>
    /// <param name="LevelRank">3 for a complete genome, 2 chromosome level, 1 scaffolds, 0 contigs.</param>
    internal sealed record RelativeGenome(string Accession, string Organism, string Species, int LevelRank, long ContigN50, string FastaUrl);

    /// <summary>What the relatives pass reads from NCBI, apart from the database: the target's genus, its annotated relatives, their proteins and its genome.</summary>
    internal interface IRelativeGenomes
    {
        /// <summary>The primary nuclear translation table NCBI gives a taxon; null where it gives none.</summary>
        Task<int?> GeneticCodeAsync(int taxid);

        /// <returns>The taxon's genus (null where it has none) and the annotated reference genomes of that genus, in no order.</returns>
        Task<(string? Genus, List<RelativeGenome> Candidates)> CandidatesAsync(int taxid);

        /// <summary>
        /// The proteins of a relative's annotated genes (the longest isoform of each, nuclear, whole, 50 aa or more).
        /// </summary>
        /// <exception cref="InvalidOperationException">NCBI doesn't serve one of its files.</exception>
        Task<List<string>> ProteinsAsync(RelativeGenome relative, string geneticCode);

        Task<string> AssemblyReportAsync(string fastaUrl);

        /// <summary>The genome's gzip FASTA, as NCBI serves it, for the caller to read and dispose.</summary>
        Task<HttpResponseMessage> OpenGenomeAsync(string fastaUrl);
    }

    /// <summary><see cref="IRelativeGenomes"/> from NCBI's Datasets API and FTP tree, with the same client the other eukaryote passes use.</summary>
    internal sealed class NcbiRelativeGenomes(NcbiGenomeClient client) : IRelativeGenomes
    {
        private const string reportSuffix = "_assembly_report.txt";
        private const string cdsSuffix = "_cds_from_genomic.fna.gz";

        public async Task<int?> GeneticCodeAsync(int taxid) =>
            (await client.GeneticCodesAsync([taxid])).TryGetValue(taxid, out var code) ? code : null;

        public async Task<(string? Genus, List<RelativeGenome> Candidates)> CandidatesAsync(int taxid)
        {
            if (await client.GenusAsync(taxid) is not { } genus) return (null, []);
            var found = await client.AnnotatedReferencesAsync(genus.Id);
            return (genus.Name, [.. found.Select(c => new RelativeGenome(c.Assembly.Accession, c.Assembly.Organism, c.Species, c.LevelRank, c.ContigN50,
                NcbiGenomeClient.FastaUrl(c.Assembly)))]);
        }

        public async Task<List<string>> ProteinsAsync(RelativeGenome relative, string geneticCode)
        {
            var nuclear = NcbiGeneLayer.NuclearSequences(new StringReader(await AssemblyReportAsync(relative.FastaUrl)));
            using var response = await client.OpenFastaAsync(NcbiGenomeClient.SiblingUrl(relative.FastaUrl, cdsSuffix));
            await using var body = await response.Content.ReadAsStreamAsync();
            var (kept, _, _) = await Task.Run(() => NcbiGeneLayer.Read(body, nuclear));
            return ProteinsOf(kept, geneticCode);
        }

        public Task<string> AssemblyReportAsync(string fastaUrl) => client.ReadTextAsync(NcbiGenomeClient.SiblingUrl(fastaUrl, reportSuffix));

        public Task<HttpResponseMessage> OpenGenomeAsync(string fastaUrl) => client.OpenFastaAsync(fastaUrl);

        // Protein search reads 50 aa and up, and a stop inside would be a pseudogene or a frame the annotation kept for a reason; miniprot is told neither.
        internal static List<string> ProteinsOf(IEnumerable<NcbiCds> kept, string geneticCode) =>
            [.. kept.Select(c => ZCurveGeneProfile.Translate(c.Gene, geneticCode)).Where(p => p.Length >= ZCurveGeneProfile.MinResidues && !p.Contains('*'))];
    }
}
