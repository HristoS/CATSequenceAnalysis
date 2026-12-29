#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using Npgsql;
using SequencePlatform.Core;

// Eukaryote intron share, stage 0 of the card "a predicted gene layer for eukaryotes" (2026-12-23). Read-only, no download.
// GenePrediction's rule reads each gene as one ORF from its first in-frame ATG to its stop, so on a eukaryote it can find only the
// genes with no intron. The stored gene layer of every annotated eukaryote records the bases a gene's introns leave out (Introns,
// ZCGP v3/v5; 0 = single-exon), so the share of single-exon genes is the most the unchanged rule could ever find there. The stored genes
// are NCBI's longest complete isoform per GeneID, at least 50 aa.
// Per genome and per group (NCBI kingdom: Fungi, Viridiplantae, Metazoa, else other), the single-exon share of all genes and of genes
// of 300 aa or more. Stop rule fixed before the run: if the median share is under 25% in every group, skip stage 1.
// Args: optional output CSV (default: none).
var output = args.Length > 0 ? args[0] : null;
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

var genomes = new List<Genome>();
await using (var command = dataSource.CreateCommand(
    "select r.id, s.accession, coalesce(t.tax_species, r.tax_species, r.name), coalesce(t.tax_kingdom, r.tax_kingdom), " +
    "coalesce(t.tax_phylum, r.tax_phylum) from sequence_record r join sequence_source s on s.id = r.source_id " +
    "left join taxon t on t.taxid = r.ncbi_taxid " +
    "where r.kind = 'eukaryote' and exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) order by r.id"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        genomes.Add(new Genome(reader.GetInt64(0), reader.GetString(1), reader.IsDBNull(2) ? "?" : reader.GetString(2),
            Group(reader.IsDBNull(3) ? null : reader.GetString(3)), reader.IsDBNull(4) ? "?" : reader.GetString(4)));
Console.WriteLine($"{genomes.Count} eukaryotes with a gene layer.");

var watch = Stopwatch.StartNew();
var rows = new ConcurrentBag<Row>();
await Parallel.ForEachAsync(genomes, new ParallelOptions { MaxDegreeOfParallelism = 4 }, async (genome, _) =>
{
    if (await GeneProfiles.ReadAsync(dataSource, genome.Id) is not { } profile) return;
    var genes = profile.Genes;
    int single = genes.Count(g => g.Introns == 0), longGenes = genes.Count(g => g.Residues >= 300);
    int longSingle = genes.Count(g => g.Residues >= 300 && g.Introns == 0);
    rows.Add(new Row(genome, genes.Count, single, longGenes, longSingle));
});
Console.WriteLine($"Read in {watch.Elapsed.TotalSeconds:F0} s.");

var ordered = rows.OrderBy(r => r.Genome.Group).ThenBy(r => r.SingleShare).ToList();
Console.WriteLine();
Console.WriteLine("Per group: genomes, genes, single-exon share of all genes (Q1 / median / Q3, pooled), of genes >= 300 aa (median, pooled)");
foreach (var group in ordered.GroupBy(r => r.Genome.Group))
{
    var shares = group.Select(r => r.SingleShare).OrderBy(s => s).ToList();
    var longShares = group.Where(r => r.LongGenes > 0).Select(r => r.LongSingleShare).OrderBy(s => s).ToList();
    double pooled = (double)group.Sum(r => r.Single) / group.Sum(r => r.Genes);
    double longPooled = (double)group.Sum(r => r.LongSingle) / Math.Max(1, group.Sum(r => r.LongGenes));
    Console.WriteLine($"  {group.Key,-14} {group.Count(),4}  {group.Sum(r => r.Genes),10:N0}  " +
        $"{Quantile(shares, 0.25),6:P1} / {Quantile(shares, 0.5),6:P1} / {Quantile(shares, 0.75),6:P1}, pooled {pooled,6:P1}   " +
        $">= 300 aa: {Quantile(longShares, 0.5),6:P1}, pooled {longPooled,6:P1}");
}
var allShares = ordered.Select(r => r.SingleShare).OrderBy(s => s).ToList();
Console.WriteLine($"  {"all",-14} {ordered.Count,4}  {ordered.Sum(r => r.Genes),10:N0}  median {Quantile(allShares, 0.5):P1}, " +
    $"pooled {(double)ordered.Sum(r => r.Single) / ordered.Sum(r => r.Genes):P1}");

Console.WriteLine();
Console.WriteLine("Per genome (group, phylum, accession, species, genes, single-exon share, share at >= 300 aa):");
foreach (var r in ordered)
    Console.WriteLine($"  {r.Genome.Group,-14} {r.Genome.Phylum,-18} {r.Genome.Accession,-16} {r.Genome.Species,-34} {r.Genes,7:N0}  " +
        $"{r.SingleShare,6:P1}  {r.LongSingleShare,6:P1}");

bool stop = ordered.GroupBy(r => r.Genome.Group).All(g => Quantile(g.Select(r => r.SingleShare).OrderBy(s => s).ToList(), 0.5) < 0.25);
Console.WriteLine();
Console.WriteLine(stop
    ? "Stop rule: the median single-exon share is under 25% in every group. Skip stage 1."
    : "Stop rule: at least one group's median single-exon share is 25% or more. Stage 1 goes ahead.");

if (output is not null)
{
    using var csv = new StreamWriter(output);
    csv.WriteLine("Id, Accession, Species, Group, Phylum, Genes, SingleExon, Genes300, SingleExon300");
    foreach (var r in ordered)
        csv.WriteLine($"{r.Genome.Id}, {r.Genome.Accession}, \"{r.Genome.Species}\", {r.Genome.Group}, {r.Genome.Phylum}, {r.Genes}, {r.Single}, " +
            $"{r.LongGenes}, {r.LongSingle}");
}

static string Group(string? kingdom) => kingdom switch
{
    "Fungi" => "Fungi",
    "Viridiplantae" => "Viridiplantae",
    "Metazoa" => "Metazoa",
    _ => "other"
};

static double Quantile(IReadOnlyList<double> sorted, double q)
{
    if (sorted.Count == 0) return double.NaN;
    double position = q * (sorted.Count - 1);
    int low = (int)Math.Floor(position), high = (int)Math.Ceiling(position);
    return sorted[low] + (sorted[high] - sorted[low]) * (position - low);
}

internal sealed record Genome(long Id, string Accession, string Species, string Group, string Phylum);

internal sealed record Row(Genome Genome, int Genes, int Single, int LongGenes, int LongSingle)
{
    public double SingleShare => Genes == 0 ? 0 : (double)Single / Genes;
    public double LongSingleShare => LongGenes == 0 ? 0 : (double)LongSingle / LongGenes;
}
