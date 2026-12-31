# Fourth cross-genus corpus (64 genomes, no genus shared with confirm64, confirm64b or confirm64c)

Kept on this machine only (the files are git-ignored), like `../confirm64/`. The platform database never holds these sequences. Made
on 2026-12-30 with

```
dotnet run scripts/platform-checks/codon_confirm_download.cs -- data/genomes/confirm64d --seed 20261230 --exclude data/genomes/confirm64/genomes.tsv --exclude data/genomes/confirm64b/genomes.tsv --exclude data/genomes/confirm64c/genomes.tsv
```

It holds one genome per genus, seeded order 20261230, with the 192 genera of the three earlier sets and the bundled bacteria's genera
left out: 50 bacteria and 10 archaea from BV-BRC, and 2 fungi and 2 plants from NCBI (314,650 CDS before the 50 aa cut). The layout is
the same as confirm64's.

It is the unseen set of step 2 of the card "the learned homolog metric" (`docs/platform/README.md`): nothing was fitted or chosen on it, and
it is to be judged once. Do not use it to choose between variants; a second question needs a fifth set.
