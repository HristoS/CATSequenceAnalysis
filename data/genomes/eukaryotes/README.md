# Eukaryote genomes for the cheap checks

Kept on this machine only (the files are git-ignored), so a check reads them from disk instead of downloading them again. Fetch them with

```
dotnet run scripts/platform-checks/fetch_eukaryotes.cs      # from the repo root, SEQUENCE_PLATFORM_DB set
```

and read them in a check through `scripts/platform-checks/shared/EukaryoteFiles.cs` (`#:include shared/EukaryoteFiles.cs`), which also
fetches anything missing. Each genome is the file the platform profiled: its SHA-256 must equal the stored `raw_sha256` (the CDS file's
the gene layer's `cds_sha256`), or it isn't kept. The platform database never holds these sequences.

Checks train on one genome of a pair and test on its relative, so the genomes come in pairs (`EukaryoteFiles.Pairs`, 2026-11-11):

| Pair | Records | Size | Why |
|---|---|---|---|
| *Podospora bellae-mahoneyi* / *P. pseudocomata* | 28677 / 31652 | ~35 Mbp each | compact fungus, genes ~1.5 kbp, short introns |
| *Nelumbo nucifera* / *N. lutea* | 61826 / 53150 | ~820 Mbp each | plant, long introns, ~5% of windows coding |

Two fungi of other orders are kept as test genomes for the *Podospora* models (`EukaryoteFiles.Distant`, 2026-12-29):

| Genome | Record | Size | Why |
|---|---|---|---|
| *Trichoderma semiorbis* | 27085 | 42 Mbp | same class as *Podospora*, another order |
| *Venturia effusa* | 25321 | 45 Mbp | another class; its annotation has no UTRs |

Two more fungi were unseen test genomes for the gene decoder (2026-12-29, `splice_join_check.cs --relatives --unseen`); after that run they are used up for
choosing settings. They were downloaded from NCBI by hand and checked against its MD5 only, so `fetch_eukaryotes.cs` doesn't know them:

| Genome | Accession | Size | Why |
|---|---|---|---|
| *Pyricularia oryzae* 70-15 | GCF_000002495.2 | ~41 Mbp | lowest-numbered annotated reference genome in a new genus of *Podospora*'s class |
| *Aspergillus fumigatus* Af293 | GCF_000002655.1 | ~29 Mbp | lowest-numbered annotated reference genome in Eurotiomycetes |

Per genome: `*_genomic.fna.gz` (NCBI genome FASTA), `*_cds_from_genomic.fna.gz` (annotated coding sequences, spliced), `*_genomic.gff.gz` (transcript ends) and
`*_assembly_report.txt` (which sequences are nuclear), all from NCBI's FTP tree.

`gene-search/` holds the inputs and outcome of `predicted_gene_search_check.cs` (2026-12-29: genes and calls, the relatives step's changes, one line a query) and the two scratch
scripts that took its losses apart, `genes_or_search.cs` and `official_gene_losses.cs`. Kept on this machine only.

`proteins/` holds the reference proteins (2026-12-29): 83,170 annotated proteins of ten fungi, one `<accession>.faa.gz` each and `index.tsv`.
Nothing is downloaded for them; they are translated from the coding sequences here and in `confirm64*/`:

```
dotnet run -c Release scripts/platform-checks/reference_proteins.cs      # from the repo root, no database
```

Complete reading frames of 50 residues and up, exact repeats within a fungus dropped. They are research files on this machine; the platform
database holds no protein sequences. Leave a query's own genus out when comparing.
