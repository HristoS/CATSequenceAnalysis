#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.IO.Compression;

// Reference proteins (2026-12-29, the author: "store a set of reference proteins"): the annotated proteins of the fungi whose coding
// sequences are on disk, translated once and kept in data/genomes/eukaryotes/proteins/ (git-ignored), one FASTA a fungus and index.tsv.
// No download, no database: these are research files on this machine, and the platform itself still stores profiles only.
//   dotnet run -c Release scripts/platform-checks/reference_proteins.cs
// Kept: complete reading frames of 50 residues and up (the CDS translates with the standard code and has no stop inside); of proteins that
// are letter for letter the same in one fungus, the first. Header: accession|number|length|product, the product where the source names one.
const int minResidues = 50;
string root = Path.Combine("data", "genomes"), folder = Path.Combine(root, "eukaryotes", "proteins");
var sources = new (string Species, string Accession, string Path)[]
{
    ("Podospora pseudocomata", "GCF_035222375.1", Path.Combine(root, "eukaryotes", "GCF_035222375.1_CBS415.72m_1.0_cds_from_genomic.fna.gz")),
    ("Podospora bellae-mahoneyi", "GCF_035222275.1", Path.Combine(root, "eukaryotes", "GCF_035222275.1_CBS112042p_1.0_cds_from_genomic.fna.gz")),
    ("Trichoderma semiorbis", "GCA_020045945.2", Path.Combine(root, "eukaryotes", "GCA_020045945.2_ASM2004594v2_cds_from_genomic.fna.gz")),
    ("Venturia effusa", "GCA_007735645.1", Path.Combine(root, "eukaryotes", "GCA_007735645.1_ASM773564v1_cds_from_genomic.fna.gz")),
    ("Histoplasma", "GCA_051312685.1", Path.Combine(root, "confirm64", "60_GCA_051312685.1.cds.fna.gz")),
    ("Pneumocystis", "GCA_017301755.1", Path.Combine(root, "confirm64", "61_GCA_017301755.1.cds.fna.gz")),
    ("Rhodotorula", "GCA_051805495.1", Path.Combine(root, "confirm64b", "60_GCA_051805495.1.cds.fna.gz")),
    ("Somion", "GCA_964035595.1", Path.Combine(root, "confirm64b", "61_GCA_964035595.1.cds.fna.gz")),
    ("Insectozyma", "GCA_987538045.1", Path.Combine(root, "confirm64c", "60_GCA_987538045.1.cds.fna.gz")),
    ("Malassezia", "GCF_029542925.1", Path.Combine(root, "confirm64c", "61_GCF_029542925.1.cds.fna.gz")),
};
Directory.CreateDirectory(folder);
var index = new string[sources.Length];
Parallel.For(0, sources.Length, i =>
{
    var (species, accession, path) = sources[i];
    int read = 0, broken = 0, tooShort = 0, repeated = 0, kept = 0;
    long residues = 0;
    var seen = new HashSet<string>(StringComparer.Ordinal);
    string file = accession + ".faa.gz", target = Path.Combine(folder, file);
    using (var writer = new StreamWriter(new GZipStream(File.Create(target + ".part"), CompressionLevel.Optimal)))
        foreach (var (header, cds) in Records(path))
        {
            read++;
            var protein = GeneStructures.Translate(cds);
            if (protein.EndsWith('*')) protein = protein[..^1];
            if (protein.Contains('*')) { broken++; continue; }
            if (protein.Length < minResidues) { tooShort++; continue; }
            if (!seen.Add(protein)) { repeated++; continue; }
            int at = header.IndexOf("[protein=", StringComparison.Ordinal);
            string product = at < 0 ? "" : header[(at + 9)..header.IndexOf(']', at)].Replace('|', ' ');
            writer.Write($">{accession}|{read}|{protein.Length}|{product}\n{protein}\n");
            kept++;
            residues += protein.Length;
        }
    File.Move(target + ".part", target, overwrite: true);
    index[i] = $"{file}\t{species}\t{accession}\t{read}\t{kept}\t{residues}\t{broken}\t{tooShort}\t{repeated}";
});
File.WriteAllLines(Path.Combine(folder, "index.tsv"), index.Prepend("file\tspecies\taccession\tcds_read\tproteins_kept\tresidues\tstop_inside\tunder_50\trepeated"));
foreach (var line in File.ReadLines(Path.Combine(folder, "index.tsv"))) Console.WriteLine(line);

static IEnumerable<(string Header, string Cds)> Records(string path)
{
    using var reader = new StreamReader(new GZipStream(File.OpenRead(path), CompressionMode.Decompress), bufferSize: 1 << 20);
    var cds = new System.Text.StringBuilder();
    string? header = null;
    while (reader.ReadLine() is { } line)
    {
        if (line.Length == 0 || line[0] != '>') { cds.Append(line); continue; }
        if (header is not null) yield return (header, cds.ToString());
        header = line[1..];
        cds.Clear();
    }
    if (header is not null) yield return (header, cds.ToString());
}
