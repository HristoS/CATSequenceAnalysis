using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>
    /// Which gene layer new protein searches are built for and scored against (configuration section "ProteinSearch"). Codon until the
    /// residue layer (migration 0030, L41) is filled and its checks pass; then Residue. A queued job keeps the layer it was built for, so
    /// changing the setting never changes a job's result.
    /// </summary>
    public sealed class ProteinSearchOptions
    {
        public GeneLayer Layer { get; set; } = GeneLayer.Codon;
    }
}
