# CLAUDE.md

Guidance for Claude Code in this repository. Two more files load when you work in those folders: `SequenceAnalise/CLAUDE.md` (the profile classes) and `SequencePlatform.Core/CLAUDE.md` (search, gene layers, gene finders, nulls).

## What this repo is

Research code for a PhD project on alignment-free DNA profiles. It began with **CAT** (https://www.mdpi.com/2073-4425/15/3/341), which was superseded by a **windowed Z-curve profile** (`ZCurveWindowedProfile`) and removed; it is in git history, last at commit `e152aa4`. Don't reintroduce it. On top of the
method sits a **sequence platform** (catalogue, search, web UI) that never stores DNA. This is experiment code behind manuscripts in preparation, not a library with a stable API: many NUnit `[Test]` methods are long data-generation jobs.

**Why windows:** CAT reduced a sequence to three scalars, one point. Any such compression converges, with length, to base composition alone, so unrelated sequences of similar composition look identical (phiX174 against lambda scored ~0.99). A vector of local summaries whose count grows with the sequence is what fixes it.

## Commands

```
dotnet build SequenceAnalise.sln          # every project
dotnet build SequencePlatform.slnf        # platform projects only
dotnet test SequenceAnaliseTests --filter "FullyQualifiedName~ZCurveWindowedProfileTests"   # one class
dotnet test SequenceAnaliseTests -- 'NUnit.Where=test =~ /BuildTime\(20000\)/'             # one parameterized case; --filter "Name=Foo(123)" doesn't work
dotnet test SequencePlatform.Tests        # platform tests; need a reachable PostgreSQL
docker compose -f hosting/local/docker-compose.yaml build                    # the platform's images, built inside Docker
docker compose -f hosting/local/docker-compose.yaml up -d                    # PostgreSQL, migrate, API, search worker, experiment worker
docker compose -f hosting/local/docker-compose.yaml run --rm ingest check    # any Ingest command
```

- **Never run the whole `SequenceAnaliseTests` suite.** `*Benchmark*.cs`, `Trilateration*.cs` and `GenomeScaleStreamingTests.cs` are experiments, some tens of minutes long. The fast correctness tests are `ZCurveProfileTests`, `ZCurveWindowedProfileTests`, `ZCurveGeneProfileTests`, `ZCurveCodonProfileTests`,
  `ZCurveResidueProfileTests`, `WindowedProfileTests`, `FastaReaderTests`, `GeneratorTests`, `PhylogenyTests`, `GenomeSignaturesTests`, `OrdinationTests` and `RealGenomeProfileTests`.
- Target framework: net10.0 everywhere. The connection string comes from `SEQUENCE_PLATFORM_DB`, else the git-ignored `SequencePlatform.Ingest/appsettings.json`; **never commit it**. The local database is `sequence_platform` in the Docker stack, `localhost:5433`.
- The repo-level `nuget.config` restricts restore to nuget.org, because the machine-wide config has an unreachable private feed.

## Hard rules

- **The platform never stores DNA**, in the database, logs or left-over files. `NoDnaTests` checks it. A protein query's letters are held only until its search has run.
- **Migrations** (`SequencePlatform.Core/Migrations/*.sql`) are append-only once applied. Only `Ingest migrate` applies them, and the local stack's `up` runs it, so an image built from this tree applies your unfinished migration to the local catalogue.
- **`SequenceAnalise` has no NuGet dependencies.** The platform projects use Npgsql.
- **`Generator`'s base order (A, T, C, G) is fixed:** changing it changes every seeded sequence and every committed result.
- Exactly one search worker and one experiment worker. PostgreSQL is the queue; no broker.
- On this machine the platform runs only in Docker, with no dotnet process for it on the host (the security team's requirement).
- `docs/` is git-ignored on purpose, so it exists only on the author's machine and git can't restore it.
- Measurements under load aren't results: other sessions share this machine and this working tree.

## Where things are

| Folder | What it holds |
|---|---|
| `SequenceAnalise/` | The method: genome and gene profiles, FASTA reading, phylogeny, signatures, Needleman–Wunsch |
| `SequenceAnaliseTests/` | Correctness tests and the library's experiments; CSVs go to its `bin/Debug/net10.0/` |
| `SequencePlatform.Core/` | Database, migrations, search, gene layers, gene finders |
| `SequencePlatform.Api/` | Minimal API, workers and the web UI in `wwwroot/`; endpoints in its README. Every page follows `UI-LAYOUT.md` |
| `SequencePlatform.Ingest/` | Crawler and every derived layer; commands in its README. After any ingest or deploy: `check`, then `catch-up` |
| `SequencePlatform.Experiments/` | P9 experiments that rerun from the database alone (`IExperiment`), each giving its script's CSV byte for byte |
| `SequencePlatform.AppHost/`, `.ServiceDefaults/` | Aspire, for the server's publish only; output in the git-ignored `deploy/` |
| `SequencePlatform.Tests/` | NUnit 4; each run creates and drops `sequence_platform_test_<random>`, and runs the API as `sequence_app` |
| `hosting/local/`, `hosting/tencent/` | The local Docker stack and the server, each with a README. Both build from the root `Dockerfile` |
| `scripts/platform-checks/` | Measurement scripts, run from the repo root; its README is the index, removed scripts included |
| `data/genomes/` | Bundled genomes and the git-ignored research corpora. **Read its README before proposing a download** |
| `results/` | `README.md` holds every result, `experiments.json` the experiments page's registry. Only CSVs that a paper, the README or the registry cites are kept; others are at commit `f5cb655` |
| `docs/platform/README.md` | The platform plan: status, open work, closed lines, decisions. Start with `/platform-session` |
| `docs/article/` | Article plans and paper material |

One home per fact: measurements in `results/README.md`, status and decisions in the platform plan, usage in the project READMEs, rules and traps here. Link instead of copying.

## Don't retry without a new idea

Evidence is in `results/README.md`; the full list is in the platform plan, Closed lines.

- **Our own gene finder**, for any kind of DNA (author's decision). Use the provider's annotation, Prodigal, or miniprot from relatives. Our ORF rule stays only for its eukaryote-infecting RNA virus families.
- **Another gene score:** per-moment comparison, learned or hand-made credits, a learned covariance metric, a wider length band than ±10%, query cuts, a property-only profile, retuning the residue profile's weights, step or content.
- **Another genome window:** int16 sums (slower), dropping an axis, Legendre moments on unanchored windows, soft window edges.
- **A gain on the 64-genome corpora isn't a gain yet.** Check it over the catalogue first (`metric_catalogue_check.cs`): the shifted score's +4.4 points of homolog top-1 there became +1.1 of family top-1, and the residue profile's +8.3 became +3.8.

## Scale

A .NET `string` holds at most about 1.07 billion characters ([`gcAllowVeryLargeObjects`](https://learn.microsoft.com/en-us/dotnet/framework/configure-apps/file-schema/runtime/gcallowverylargeobjects-element) doesn't raise that). A chromosome fits (human chr1 is about 249 Mbp); a whole human genome
([about 3.05 Gbp](https://pmc.ncbi.nlm.nih.gov/articles/PMC9186530/)) doesn't. `ZCurveWindowedProfile.FromStream` never materializes the sequence and was exercised at a synthetic 3.1 Gbp (`GenomeScaleStreamingTests`); the string constructors, `WindowedProfile` and `NeedlemanWunsch` stay bounded by the cap.
