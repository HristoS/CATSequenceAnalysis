# Third cross-genus corpus (64 genomes, no genus shared with confirm64 or confirm64b)

Kept on this machine only (the files are git-ignored), like `../confirm64/`. The platform database never holds these sequences. Made
on 2026-12-16 with

```
dotnet run scripts/platform-checks/codon_confirm_download.cs -- data/genomes/confirm64c --seed 20261217 --exclude data/genomes/confirm64/genomes.tsv --exclude data/genomes/confirm64b/genomes.tsv
```

It holds one genome per genus, seeded order 20261217, with the 128 genera of the two earlier sets and the bundled bacteria's genera
left out: 50 bacteria and 10 archaea from BV-BRC, and 2 fungi and 2 plants from NCBI, 280,470 genes of 50 aa and up. The layout is
the same as confirm64's.

It was the unseen set of `JointDrop`, which chose the gene layout L41 (`results/README.md` §2). On this copy, C (the stored 27) makes
263 homolog hits of 410 reachable queries.
