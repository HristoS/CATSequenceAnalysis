# Second cross-genus corpus (64 genomes, no genus shared with confirm64)

Kept on this machine only (the files are git-ignored), like `../confirm64/`. The platform database never holds these sequences. Made
on 2026-12-16 with

```
dotnet run scripts/platform-checks/codon_confirm_download.cs -- data/genomes/confirm64b --seed 20261216 --exclude data/genomes/confirm64/genomes.tsv
```

It holds one genome per genus, seeded order 20261216, with confirm64's 64 genera and the bundled bacteria's genera left out: 50
bacteria and 10 archaea from BV-BRC, and 2 fungi and 2 plants from NCBI, 261,928 genes of 50 aa and up. The layout is the same as
confirm64's. Point `CODON_CONFIRM_DIR` at this directory to use it.

Its first use was `LayoutConfirmation`, the confirmation of the 38-number gene layout on genomes no earlier check had seen. On this
copy, C (the stored 27) makes 286 homolog hits of 417 reachable queries.
