# CATSequenceAnalysis

Research code for a PhD project on alignment-free DNA sequence profiles. It began with **CAT**, a GPS-trilateration-inspired
similarity profile (Gancheva & Stoev, 2019; [Genes 2024, 15(3), 341](https://www.mdpi.com/2073-4425/15/3/341)), and now centres on:

- the **windowed Z-curve profile** of a genome: fixed-size windows, each summarized by its local Z-curve, compared by sliding the shorter
  profile along the longer. It fixes CAT's collapse at large lengths and builds by streaming at genome scale;
- a **gene profile** per coding sequence, anchored at the start codon, which lets a protein be searched against stored genes from the
  protein alone;
- a **DNA-free sequence catalogue** built on both: find-similar, fragment localization and protein search over stored profiles, with
  the DNA itself never kept.

Manuscripts are in preparation. The numbers behind them are summarized in [results/README.md](results/README.md), with the CSVs a paper
cites.

## Layout

- `SequenceAnalise/` — the library (no NuGet dependencies): `ZCurveProfile.cs` (the genome profile and its ladder), the gene profiles
  (`ZCurveGeneProfile`, `ZCurveCodonProfile`, `ZCurveResidueProfile`), `WindowedProfile` (k-mer windows, a comparison point),
  `FastaReader`, `Phylogeny`, `GenomeSignatures`, `Ordination`, `NeedlemanWunsch` and `Generator`.
- `SequenceAnaliseTests/` — NUnit tests. Fast correctness tests, plus long-running benchmarks that are really data-generation jobs.
- `SequencePlatform.*` — the catalogue: `Core` (PostgreSQL storage, search, nulls), `Api` (HTTP API and web UI), `Ingest` (BV-BRC and
  NCBI crawler, derived layers), `Experiments`, `AppHost` (server publish) and `Tests`.
- `hosting/` — the local Docker stack and the hosted server's configuration.
- `scripts/platform-checks/` — measurement scripts behind the platform's results.
- `data/genomes/` — 30 bacterial and 31 viral reference genomes used by the tests (see its README).
- `results/` — result summaries and the cited CSVs.

## Running

```
dotnet build SequenceAnalise.sln
dotnet test SequenceAnaliseTests --filter "FullyQualifiedName~ZCurveWindowedProfileTests"     # one test class
dotnet test SequenceAnaliseTests -- 'NUnit.Where=test =~ /BuildTime\(20000\)/'                # one parameterized case
```

`--filter "Name=Foo(123)"` doesn't select parameterized cases with this adapter; use `NUnit.Where`. The `*Benchmark*`,
`Trilateration*` and `GenomeScaleStreaming` suites are experiments, and some cases run for tens of minutes (up to a synthetic
3.1 Gbp genome), so don't run the whole suite expecting quick feedback. Their CSVs are written to
`SequenceAnaliseTests/bin/Debug/net10.0/`.

The platform runs in Docker:

```
docker compose -f hosting/local/docker-compose.yaml build
docker compose -f hosting/local/docker-compose.yaml up -d
```

See [hosting/local/README.md](hosting/local/README.md), [SequencePlatform.Api/README.md](SequencePlatform.Api/README.md) and
[SequencePlatform.Ingest/README.md](SequencePlatform.Ingest/README.md).

> **Note:** in locales where the CSV separator is `;` and the decimal separator is `,` (German, for example), Excel misreads these
> CSVs; [see this thread](https://answers.microsoft.com/en-us/msoffice/forum/all/power-query-how-to-import-a-csv-file-that-does-not/e19fe942-80ad-4ac1-a164-061e7cac9486).

## From CAT to the windowed Z-curve profile

CAT compressed a DNA sequence into a single point by trilateration against three fixed reference cycles. Any such single-point
compression converges, as length grows, to a function of base composition, so unrelated sequences with similar composition become
indistinguishable (phiX174 against lambda phage scored about 0.99). Keeping a vector of local window summaries, whose count grows with
the sequence, fixes that. The CAT implementation was removed from this repository and is in git history, last present in commit
`e152aa4`.
