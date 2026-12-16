# Cross-genus confirmation corpus (64 genomes)

Kept on this machine only (the files are git-ignored), so protein-search checks read it from disk instead of downloading it again
(the author's decision, 2026-12-16). The platform database never holds these sequences. Fetch it with

```
dotnet run scripts/platform-checks/codon_confirm_download.cs      # from the repo root, SEQUENCE_PLATFORM_DB set
```

It is W3b's confirmation corpus: one genome per genus from the catalogue (seeded order 20261124, the bundled bacteria's genera left
out, only genomes with a stored gene layer). That is 50 bacteria and 10 archaea from BV-BRC, and 2 fungi and 2 plants from NCBI:
304,890 genes of 50 aa and up. Per genome there is a gzip FASTA of its CDS in coding orientation. `genomes.tsv` lists file,
provider, accession, kind, genus, phylum, kingdom, genetic code and CDS count.

`ProteinMomentCreditBenchmark.LoadConfirmation` reads it here by default; `CODON_CONFIRM_DIR` points it elsewhere. The checks using
it are `CodonConfirmation`, `QueryCutConfirmation`, `BandConfirmation`, `AminoGroupConfirmation`, `AminoGroupStorageControl`,
`AminoGroupLayout` and `AminoHelixPeriod` (`results/README.md` §2).

The genome choice depends on the catalogue's contents. A later download can pick different genomes, so record which copy a result
came from. The copy of 2026-12-16 gave C (the stored 27) 251 homolog hits in every check that day.
