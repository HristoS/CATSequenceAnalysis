# Catalogue-scale metric check: drawn proteins and fitted moments

Used by `scripts/platform-checks/metric_catalogue_check.cs` (the card "the learned homolog metric", `docs/platform/README.md`). Everything
here except this file is git-ignored.

- `queries.tsv`: whole BV-BRC proteins of stored bacterial and archaeal genomes, up to 5 per length band from each, only genes the
  catalogue gives a PGfam. Written by `--draw`, then left as it is: `--draw` refuses to overwrite it without `--force`, so every run of the
  check reads the same queries. Proteins, never DNA. One line per query: kind, genome accession, record id, gene start, gene end, reverse
  (0/1), genetic code, residues, PGfam, protein.
- `moment_confirm64.csv`, `moment_confirm64b.csv`, `moment_confirm64c.csv`: the second moments of homolog window differences from the
  training halves of three cross-genus corpora, which `ProteinMomentCreditBenchmark.FamilyFit` and `FamilyFitThirdSet` write as
  `ProteinFamilyMoment_<set>.csv` in `SequenceAnaliseTests/bin/Debug/net10.0/`. Copied here on 2026-12-31 so a clean build doesn't lose them
  (each takes about 11 minutes to refit). First line `count,<n>`, then 41 rows of 41 numbers.

Judged once on `data/genomes/confirm64d` (2026-12-30); this check reads the catalogue instead, with PGfam as the truth.
