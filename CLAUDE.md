# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this repo is

Research code for a PhD project. It began with **CAT** (a GPS-trilateration-inspired method for profiling DNA
sequences so similarity search is roughly O(n) instead of pairwise O(n·m) alignment), published as
https://www.mdpi.com/2073-4425/15/3/341. CAT has since been superseded by a **windowed Z-curve profile**
(`ZCurveWindowedProfile`), and the CAT implementation (`CATProfile`, `Benchmark*`, `DNA`, the `Search`
collision/permutation harness, KMP baseline) has been **removed** from the codebase — it's in git history, last
present in commit `e152aa4`. Don't reintroduce it; check out that commit if old CAT figures need reproducing.

This is experiment/benchmark code supporting a manuscript in preparation, not a library with a stable public
API — expect NUnit `[Test]` methods that are actually long-running data-generation jobs rather than correctness
assertions.

## Commands

```
dotnet build SequenceAnalise.sln          # build every project
dotnet test SequenceAnaliseTests --filter "FullyQualifiedName~ZCurveWindowedProfileTests"   # one class
dotnet test SequenceAnaliseTests -- 'NUnit.Where=test =~ /BuildTime\(20000\)/'             # one parameterized case
dotnet build SequencePlatform.slnf        # platform projects only (library, Core, Api, Ingest, Tests)
dotnet test SequencePlatform.Tests        # platform tests, ~1 s; need a reachable PostgreSQL (see below)
docker compose -f hosting/local/docker-compose.yaml build      # the platform's images, built inside Docker (no host dotnet)
docker compose -f hosting/local/docker-compose.yaml up -d      # PostgreSQL, migrate, API, search worker, experiment worker
docker compose -f hosting/local/docker-compose.yaml run --rm ingest stats   # any Ingest command
```

- Open `SequenceAnalise.sln` in Visual Studio and use Test Explorer for more visibility into per-case progress.
- **Warning:** the `*Benchmark*.cs`, `Trilateration*.cs`, and `GenomeScaleStreamingTests.cs` suites are
  experiments, not fast checks — some cases run tens of minutes (up to a synthetic 3.1 Gbp reference). Don't run
  the full suite expecting CI-style feedback. The fast deterministic correctness tests are
  `ZCurveProfileTests`, `ZCurveWindowedProfileTests`, `ZCurveGeneProfileTests`, `ZCurveCodonProfileTests`, `ZCurveResidueProfileTests`,
  `WindowedProfileTests`, `FastaReaderTests`, `GeneratorTests`, `PhylogenyTests`, `GenomeSignaturesTests`, `OrdinationTests`, and
  `RealGenomeProfileTests`.
- `--filter "Name=Foo(123)"` does not work for parameterized cases with this adapter; use `NUnit.Where` as above.
- All experiment output (`.csv`) is written to `SequenceAnaliseTests/bin/Debug/net10.0/`. `results/README.md` summarizes every
  result; only CSVs a paper or this file cites are committed in `results/`. The rest were removed on 2026-11-12 and are at commit
  `f5cb655` (`git show f5cb655:results/<name>.csv`), which is what older code comments citing a CSV refer to. The 14 platform-check
  scripts of the classic gene layer (`protein_*_check.cs`, `codon_catalogue_check.cs`, `search_breakdown.cs` and others) were removed on
  2026-12-04 and are at commit `df4e35f`, the last with both gene layers; code comments and `results/README.md` citing them refer to it.
  On 2026-12-23 the `results/README.md` entries of closed lines were condensed and nine more scripts of closed lines removed
  (`translation_layer_check.cs`, the three L41 phase-5 consumer checks, and others); both are at commit `5c31530`. A code comment or
  README line naming a removed script refers to whichever commit its own batch names; `scripts/platform-checks/README.md` lists both.
- Target framework is net10.0 for every project. The library (`SequenceAnalise`) has no NuGet dependencies; the
  platform projects use Npgsql.

## Architecture

**`SequenceAnalise/`** (library)
- `ZCurveProfile.cs`
  - `ZCurveProfile`: maps each base onto three biochemical dichotomies (purine/pyrimidine, amino/keto,
    strong/weak H-bond) and samples the running average at `CheckpointCount` points. With one checkpoint it's
    pure composition, so it can't separate same-composition sequences — kept as the "endpoint" baseline.
  - `ZCurveWindowedProfile`: **the main method.** Fixed-size windows (default 500 bp), each summarized by its
    local Z-curve (x,y,z) average; compared by sliding the shorter profile along the longer (`BestAlignment` →
    score + window offset, `Compare` → symmetric score). Fixed window *size* (not count) keeps each window's
    noise floor constant, which is what avoids the large-N collapse that single-point methods (including CAT)
    hit. Storage is structure-of-arrays `float[]` per axis and `BestAlignment` is explicitly SIMD-vectorized
    (two shapes: wide query vectorizes across windows, narrow query across offsets) — see the in-code
    comments before touching the layout; scalar/interleaved alternatives were measured slower.
    `FromStream` builds from a `TextReader` without materializing a string (genome scale, past the .NET string
    cap); `FromPrecomputedWindows` rehydrates a cached profile. `Downsample(factor, phase)` derives the
    `WindowSize*factor` profile from an existing one (equal to building it from DNA up to float rounding), which is
    what `MultiResolutionBenchmark` uses. What matters is the *shorter* sequence's window count, not the window size:
    AUC holds while it keeps about 4–8+ windows, and at 0 windows `Compare` returns 0 (looks "unrelated").
    `ZCurveProfileLadder` (same file) stores 500 bp / 2 / 8 / 32 kbp levels and compares at the coarsest level keeping ≥ 8
    windows, returning null when not comparable. Scores from different levels aren't on a common scale, so a search uses
    `CompareForQuery` (one level chosen by the query; too-short candidates go to a separate short list). The viral test corpus is
    `data/genomes/viral/` (taxonomy: `SequenceAnaliseTests/ViralTaxonomy.cs`). int16-sum storage was
    prototyped and was *slower* (0.94x), so don't retry it without a new idea.
- `ZCurveGeneProfile.cs` — the classic 9-number gene profile (S7.R, S7.S). No longer stored (migration 0027), but still the shape gene
  windows and the gene path read, rebuilt exactly from the codon profile. It holds the rules all three gene profiles share: each CDS in
  coding orientation, codon positions 1 and 2, Legendre moments P0–P2 of x, y, z per window, windows anchored at the start codon (from
  500 aa, windows of 333 such bases; 50–499 aa, 5 equal windows, compared only with genes within ±10% of the query's length; under 50 aa
  not kept), and the ZCGP gene-list header (v2; v3 adds the sequence a gene lies on and its introns, for NCBI eukaryotes). Queries come
  from a gene or a protein (expected axes over synonymous codons). Moments work only because windows are anchored at the start codon;
  on the unanchored genome ladder they hurt (`results/GenomeMoments_*.csv`), so `ZCurveWindowedProfile` keeps means. Scores are a
  weighted Euclidean distance: per-moment comparisons and learned or hand-made credits all lost to it, and a wider length band loses
  homologs across genera (`results/README.md` §2), so don't change either without a new idea.
- `ZCurveCodonProfile.cs` — the codon gene profile, in `gene_profile_codon` (migration 0026; it replaced the classic one in W3b, locally
  2026-12-03 and on the server 2026-12-09). Per window 27 numbers: P0–P2 of codon position 1 and of position 2 apart, plus the 9
  position-1 × position-2 axis products (the codon Z-curve's pair terms). Stored as int8 after whitening and centring (`Scale`, `Mean`,
  `Step`, fitted on a catalogue sample by `scripts/platform-checks/codon_constants_fit.cs`; changing them means re-encoding the layer), as
  ZCGP v4/v5, and scored by an AVX2 `ScoreRow` bit-identical to its scalar path. Homolog top-1 38.2% → 65.7% over the classic profile on
  64 new genomes; 8 bits lost nothing, PCA/Hadamard truncation lost accuracy. The score is 1 − a whitened distance, negative for
  unrelated genes, so the protein null's grid runs from −25 to 1 (method version 6; versions 3–5 binned it on 0..1 and are stale). Gene
  windows and the gene path read the classic 9 rebuilt exactly from the 27 (`ToGeneProfile`, `GeneProfiles.ReadRebuiltAsync`);
  hydropathy and the membrane marks read codon position 2 in the 27 (held-out balanced accuracy in bacteria 0.871 → 0.913,
  `gene_class_check.cs --codon-position`).
- `ZCurveResidueProfile.cs` — L41, the residue gene profile, in `gene_profile_residue` (migration 0030); local protein search runs on it
  (`ProteinSearch:Layer`), the server still on codon. Per window the 27 as `ZCurveCodonProfile`'s own int8 bytes, plus 14 residue numbers
  at 4 bits (step 0.36, ±7): P0–P2 of the shares of four amino-acid groups (LVIMC, AGSTP, FYW, EDNQ; KRH is the rest) and the helix and
  strand hydrophobic moments. 34 B a window, ZCGP 8 / 9, protein null method version 7. `ToCodonProfile()` is a byte copy, so readers of
  the 27 get identical numbers. Homolog top-1 +8.3 points over the 27 on an unseen cross-genus corpus (`data/genomes/confirm64c`); no
  group could leave, and tuning the weights, the step and the content changed nothing (`results/README.md` §2). Same genes and buckets as
  the codon layer, and every gene pass writes both. Moving the 27's readers here and dropping `gene_profile_codon` is open.
- `WindowedProfile.cs` — same windowed/sliding-alignment structure, but each window is a sparse k-mer frequency
  vector (default k=4) compared by cosine. Richer signal, heavier memory; used as a comparison point.
- `FastaReader.cs` — gzip-transparent FASTA parser for the real genomes in `data/genomes/`. Passes IUPAC
  ambiguity codes through unchanged (both profile types treat them as zero-contribution).
- `Phylogeny.cs` — neighbour-joining (midpoint-rooted for display) and UPGMA trees, Newick, leaf order, and per-taxon
  clade recovery judged on the unrooted tree (P5). Validated on the textbook examples in `PhylogenyTests`.
- `GenomeSignatures.cs` — whole-genome composition signatures (P5 baselines): window summary, Z-curve mean, Zheng-style
  curve, Natural Vector, Karlin ρ\*/δ\*, and the second-order Z-curve (lag-1 axis correlations: dinucleotides in Z-curve form;
  `SecondOrderLog` is the interaction part of log ρ\* in Z-curve axes). `ToZCurveBasis` rotates any dinucleotide vector into Z-curve
  coordinates exactly; with all 16 coefficients the Z-curve form equals Karlin, while the interaction-only forms trail it (they drop
  neighbour information, not composition). The profile-derived ones solve each window's base counts from its Z-curve averages.
- `Ordination.cs` — PCA and a general symmetric eigen-decomposition (cyclic Jacobi), used by the P5 map and `GenomeSignatures`.
- `NeedlemanWunsch.cs` — global alignment (match +2 / mismatch −1 / gap −2), O(min(len)) space via two rolling
  rows. Returns matches / min(len1, len2), not a standard identity ratio. Used as accuracy ground truth at
  lengths where O(n·m) is affordable (`TrilaterationAccuracyBenchmarks` calibrates that).
- `Generator.cs` — random DNA via `Random.Shared`, or seeded (`GetRandomDNA(length, seed)` /
  `GetRandomDNA(length, Random)`) for reproducible experiments. Base order (A,T,C,G) is fixed — changing it
  changes every seeded sequence and therefore every committed result.

**Platform** (`docs/database-decision.md` rev 2). **The platform never stores DNA sequences.**
- `SequencePlatform.Core/` (library, Npgsql): `Database` (connection settings, create-if-missing, migrations), the schema
  as embedded `Migrations/*.sql` (append-only once applied; versions are the file names), `ProfileLevels` (ladder levels as
  ZCWP bytes inline up to 1 MB: insert in the caller's transaction, read one, stream one level of all sequences; written as ZCWP
  version 2, float16, from `RecordStore.Ladder`, which rounds every level so a query's ladder equals the stored one),
  `Catalogue` (keyset-paged record listing with kind/rank/length/provider/name filters), `ConnectionString`, `ProfileCache`
  (one level, optionally one length range, in memory, refreshed incrementally), `SimilaritySearch` (find-similar: only records
  of length [rL, L/r], default r = 0.5, at one level, both query strands; unbanded scores measure containment, not
  similarity; virus candidates are scored wrapped around their end (`WrapAround`: circularly permuted phages, `results/CircularPermutation_Check.csv`), and the null scores them so too; each hit carries an empirical p and E from `score_null`, built by `ScoreNullBuilder` / `build-null`; the top
  100 are re-ranked by shared top-20 neighbours from `neighbour_list` (`NeighbourGraph` / `build-neighbours`), else by score), `Localization` (localize a fragment ≥ 4 kbp over all records at least as long: coarsest level leaving it 4 windows,
  every query phase, both strands, top 100 refined at 500 bp; shorter fragments only inside a named record), `OriginRotation`
  (circular bacterial chromosomes ≥ 500 kbp laid out from their replication origin, found from the stored profile's cumulative GC
  skew; their 2/8/32 kbp levels stored under method version `1-origin` by `build-origins`; find-similar and the genome null score
  both versions of a record and of the query and keep the best; localization stays unrotated), `SearchLog` (a search as an asynchronous job, migration 0009: keeps both strands' fine query profile and
  SHA-256, never DNA; result lists ranked / identical / not_comparable; D7 expiry after 30 days or on DELETE keeps only hashes,
  length and summary), `GeneProfiles` / `ProteinKmers` (the gene layer: `ZCurveCodonProfile` rows in `gene_profile_codon` and
  `ZCurveResidueProfile` rows in `gene_profile_residue`, the same genes, written together, by length bucket, 0 for genes of 500 aa and
  up and 1–25 for 50 · 1.1^b aa; amino-acid 4-mer counts (3-mers dropped by 0016: `ProteinKmers.Shorter` derives them); BV-BRC protein
  families; all filled by `backfill-genes`, and for annotated NCBI eukaryotes by `backfill-genes-ncbi` from the CDS file, with the
  sequences genes lie on listed in `annotations.ncbi.gene_layer` and kept on protein hits as `search_hit.gene_sequence`, migration 0020),
  `ProteinSearch` (P7, migrations 0015 and 0017: a protein ≥ 50 aa, as expected Z-curve windows, compared with the long
  genes or with the genes within ±10% of its length, on the layer `ProteinSearch:Layer` names, reading only those buckets from the
  database and scoring them in place (the layer's `ScoreRow`, no decode and no per-query hash: `verify-genes` checks the rows; since then PostgreSQL's transfer is most of a query, `results/SearchBreakdown_*.csv`, and `cluster-genes` keeps each bucket's rows together); each hit carries p and E against genes of other families, `ProteinScoreNull`, migration 0019, built by `build-protein-null`). On the residue layer the best 200 genes are scored again by `ShiftedGeneScore` (`SequenceAnalise/`, 2026-12-30: each query window may slide ±50 residues along the protein at 0.2 a residue, the first window free, but only ±10 for a protein under 100 aa (`ShiftedGeneScore.RangeFor`, 2026-12-31: at 50–66 aa a range of 50 slid every window off the protein, where it reads empty, and a few genes without a family won for every query); right gene first +5.7 points on two fungi, homolog top-1 +4.4 on confirm64c), so the job holds the protein in `search_run.query_protein` (migration 0033) until it has run, when the statement that ends it deletes the letters; those scores have their own null, method version 8 (`--layer residue --shifted`). `GeneMatching` pairs a gene with its reciprocal best hit in another record by the same codon score, for genes without a family (NCBI eukaryotes; `results/GeneMatch_Check.csv`), served on demand, nothing stored. `GeneNames` (migration
  0025) keeps each gene's name as its provider gives it (BV-BRC product, NCBI `[protein=]`), one int array per record in gene-profile order;
  the gene passes write it and `backfill-gene-names` fills older records.
  `GenePrediction` (migration 0031, 2026-12-22) reads genes from the bases alone where a provider annotates none: every ORF of 50 aa or more
  from its first in-frame ATG to its stop, kept longest first with buried ones dropped unless nested (since 2026-12-30: across from a kept
  gene no overlap at all; on its strand, a buried ORF of 75 aa or more starting within 200 nt of its host's start is kept, one per host),
  written by `backfill-genes-predicted` and marked by
  `gene_name.source` = 'predicted'. **Only** for the eukaryote-infecting RNA virus families in `GenePrediction.Families`, where it was
  measured (90.9% right gene first against Prodigal's 85.8%, `results/README.md` §2). Bacteria, archaea and phages start at a
  Shine-Dalgarno sequence, where Prodigal is far better than every start picker we built (94.8% of lab-confirmed starts against our best
  87.3%), so don't extend the rule there without a new idea. `GeneFinders` (Core, 2026-12-31; the registry that replaced the static
  `GeneFinder.For`) picks the tool for a record nobody annotated: a tool is an `IGeneFinder` (name, version, scope, availability, description) and, where
  it reads the bases it is handed, an `IRecordGeneFinder` (`PredictAsync`; `OrfRuleGeneFinder`, `ProdigalGeneFinder`), and one rules table in
  `GeneFinders.Default` chooses by kind, length and family, first match winning:
  that rule for its families up to 100,000 bases, **Prodigal 2.6.3** for every other virus, bacteria, archaea and plasmids, nothing for
  eukaryotes. `gene_name.finder` (free text of a fixed shape, migration 0035) keeps which and `finder_version` what it read with; changing a tool is
  a row, adding one a class and a row, with no migration, and the upload page and genes page read `GET /api/gene-finders`. We build no gene finder
  of our own (the author's decision). `RelativesGeneFinder` (2026-12-31, migration 0036) is the one finder no rule names, because it needs other
  genomes' genes: `backfill-genes-relatives` gives an NCBI eukaryote nobody annotated (`protein_kmer` `no_cds`) a layer placed from the proteins of up to
  two annotated reference genomes of its genus (`MiniprotRunner` starts miniprot 0.18, built from its tag in the `Dockerfile`; `PlacementMerge` keeps
  the best placement of each stretch; `GeneEnds` sets each start and stop on the genome's own bases: the steps `relative_genes_check.cs` measured,
  `results/README.md` §2). It kept 85–88% of the annotation's protein-search answers in two same-genus pairs and 65–67% in a fungal family, so it is
  for the genus only (121 of the 469 genomes) and stores a layer only where at least 0.7 placements per protein of a relative survive
  (`MinPlacedPerProtein`; else `poor_relative` in `gene_relatives_pass`, with `too_large`, `no_relative`, `mismatch`, `unsupported`, `failed`). The layer
  is `predicted` with finder `miniprot-relatives`, stores no 4-mers (the record keeps `no_cds`), and the genome goes to a temporary file miniprot
  reads (no pipe), checked against the record and deleted. Eukaryote uploads stay without genes. On the server it is `cat-deploy job start
  gene-relatives` (one core, lowest weight, 3 GB), not part of `catch-up` unless `--relatives`.
  `ProdigalRunner` starts it as a child process fed on standard input; it is installed in the images (root `Dockerfile`, which
  the server's publish builds from too since 2026-12-31), and `catch-up` skips the prediction where it doesn't start. A genome is read in Prodigal's trained mode, split into a training run and a predicting run with `-c` in both, because one
  run would copy its input to a file: keep it so. A record in which no gene is found gets the k-mer status `no_prediction`. Predicted genes carry no family, so the protein null skips them. Their amino-acid k-mers go in under their own status (`ProteinKmers.Predicted`, migration 0032;
  `RecordGeneLayer.KmerStatusOf` is the one place that decides it), which every reader of the curated CVTree index filters out, so the
  signatures, relatives and trees stay on curated proteins and a predicted vector is served only as the suggested view. What predicted genes
  join is protein search, gene matching, `/genes/{index}/neighbours` and that suggested view. A FASTA upload of those kinds is predicted automatically (its `taxid` chooses the tool when the platform knows it, else Prodigal;
  `finder=` overrides, `predict=false` leaves genes out, and where Prodigal can't run the upload is stored without genes and says so), and
  `/genes` reports `nameSource`, `finder` and `finderVersion`, which the UI shows as a dashed "Predicted" badge.
- `SequencePlatform.Api/`: ASP.NET Core minimal API on localhost:5080 (P4; see its README). Per-user API keys (`Users` in Core,
  only the SHA-256 stored); `CatalogueFilter.ViewerId` makes an upload visible to its owner only, and no viewer means public records
  only. The neighbour graph and score null are built from public records only. Uploads (`POST /api/sequences`) take the raw
  FASTA, GenBank or ZCWP body, never multipart (`IFormFile` buffers to a temp file); FASTA streams through `FastaReader.ReadRecordStreams`.
  A GenBank body (plain or gzip, `GenBank` in Core, since 2026-12-10, C4b) is read one record at a time, its bases held only in memory;
  its CDS features become the record's gene layer through `RecordGeneLayer`, the code the BV-BRC gene pass uses too, and
  `POST /api/sequences/{id}/genes` adds one to a FASTA upload from a GenBank record with the same SHA-256. Migration 0029 lets
  `sequence_app` write gene rows, names and amino-acid k-mers for uploads only (row-level security, `sequence_is_upload`); protein
  search already drops rows its viewer can't see, and the protein null reads public records only.
  Searches (`/api/searches/similar`, `/localize`, `/protein`) are `SearchLog` jobs: 202 + `Location`, then GET pages the hit lists.
  `SignatureIndex` (Core) serves `GET /api/sequences/{id}/relatives`, `/signature?view=zcurve|karlin` and `GET /api/trees`
  synchronously from an in-memory table of dinucleotide signatures (log ρ\* = complete second-order Z-curve; P5 S5.5) and, since
  2026-11-22, amino-acid CVTree vectors (`CvTreeSignature`: stored 4-mers hashed to 8,192, 16-bit, built in the background after
  startup), which relatives and trees use for bacteria, archaea and viruses with a gene layer (+13 to +16 points of same genus among
  the 10 nearest); everything else, and everything until the vectors are built, uses log ρ\*. Since 2026-12-22 a record whose genes were
  predicted carries a second vector from those predicted proteins, used as a **query** vector only (never a candidate, so no answer compares
  two guesses) and always named `CvTreeSignature.SuggestedDescription`, which the UI shows as a dashed "Suggested" badge; a tree lists such
  leaves in `suggested`. It gains +29.2 points of same genus over log ρ\* and is level with a vector from the record's own annotated
  proteins (`results/README.md` §4, Checks A and B). `PhageHostIndex` (Core, 2026-12-10)
  serves `GET /api/sequences/{id}/host-guess` from an in-memory table of the host genomes' 6-mer frequencies (E2b's arm A6, 124 MB), for
  uploaded viruses; `p9_e2b_phage_host.cs` folds and measures with the same code.
  `SearchWorker` (a hosted service in the API) claims them with `for update skip locked`, wakes on `LISTEN search_queued`, runs
  one at a time, and requeues jobs left running at startup (single worker until P6). Tests run the API in process
  (`ApiTests`, `UploadTests`, `SearchApiTests` with the worker off; `WorkerTests` with it on). `NoDnaTests` runs it on Kestrel
  and scans every column, log entry and temp file for a planted marker after upload and search (S4.4). `Scenario.http` is the
  end-to-end walk-through; `scripts/platform-checks/e2e_scenario.ps1` makes its bodies (`prepare`) and replays it with checks (`run`).
  `Landscape` (Core) serves `GET /api/landscape`: PCA of the signature, public records only, one genome per species per group, or `all`
  (exactly what `SignatureIndex` holds), one map per group because the Z-curve and Karlin views are a rotation. `ExperimentStore` (Core,
  migration 0012) holds P9 experiment results that `scripts/platform-checks/p9_*.cs --publish` computed and published. Since 2026-11-25 the scripts read
  the live database with no frozen copy and no id cut-off, and record the corpus fingerprint they read instead of enforcing one; the
  published round-1 and round-2 numbers came from the archive dumps `sequence_platform_2026-11-03_P9.dump` / `…_2026-11-12_P9b.dump` (shared loader `scripts/platform-checks/shared/ExperimentCorpus.cs`, via `#:include`); `/api/experiments` reads them.
  Experiments that need only the database rerun on it (migration 0024): `SequencePlatform.Experiments/` (library: `IExperiment`, the ports
  `GcStratum`, `ProteinHomolog`, `Habitat`, `PhageHost`, `CircularPermutation` and `NeighbourRanking`, each giving its script's CSV byte for
  byte; `Corpus`, the P9 scripts' genome selection; `ExperimentQueries` for a stored query set, profiles only, and `ExperimentRunner`), queued by an admin
  (`app_user.is_admin`) as `experiment_job`, run by `ExperimentWorker` and published as the `server` run beside the article's; row-level
  security keeps `sequence_app` off article runs. The web UI is `SequencePlatform.Api/wwwroot/`: static files in front of the API, React 18.3.1
  and htm vendored with no build step and no Node (React 19 has no UMD builds), hash routes, `default-src 'self'`, served `no-cache`
  (revalidated by ETag) so an update never mixes old and new modules. Every page follows `SequencePlatform.Api/UI-LAYOUT.md` (page shell,
  five templates, controls beside what they control, lists beside the views they drive); its components are in `wwwroot/app/html.js`.
- `hosting/local/` (since 2026-11-25): the local platform, all in Docker (the security team's requirement: no dotnet processes on this
  machine). `Dockerfile` at the root builds two images in the SDK image (`api`, also run as the search and experiment workers; `ingest`, for
  migrate and every Ingest command, with the repository mounted read-only). The catalogue is in the stack's own `postgres:17` on
  `127.0.0.1:5433`, because a container reading the Windows PostgreSQL through Docker Desktop's forwarding made protein search 3.6–16× slower.
  The settings mirror the AppHost's; see its README.
- `SequencePlatform.AppHost/` and `SequencePlatform.ServiceDefaults/` (P6): Aspire, for the server's publish only (the run-mode branch was
  removed on 2026-12-04). Publish builds the images from the root `Dockerfile` and writes Docker Compose with its own empty `postgres:17`: `migrate`, then `api`, `worker` and
  `experiments` (the experiment worker, waiting while searches are pending) as processes of the API project, where the API and
  workers connect as the least-privilege role `sequence_app` (migration 0021: reads all, writes only uploads and search jobs; `migrate` sets its
  generated password; the platform tests run the API as it, via `-c role=`). No broker:
  PostgreSQL stays the queue. Exactly one search worker and one experiment worker. Generated output goes to the git-ignored `deploy/` (its `.env` holds a password).
- `SequencePlatform.Ingest/`: console app that fills the DB from BV-BRC and NCBI: download → profile (`FromStream`, never a whole
  string) → store ladder levels and annotations → delete the file. `ingest-bvbrc --per-species` adds one genome per species not yet stored;
  `ingest-ncbi` is the eukaryote pilot: one record per assembly with summed nuclear dinucleotide counts and no profile levels, streamed
  with no temp file, human refused in code; annotated assemblies also get the gene layer (no 6-mers: those would need the genome again).
  Since migration 0022 (2026-11-11) each nuclear sequence of at least 100 kbp keeps its own 500 bp and 32 kbp levels in `chromosome_level`
  (`ChromosomeLevels` in Core), built in the same pass, for drawing one chromosome at a time; nothing searches them, and a eukaryote's
  chromosomes are never joined. `backfill-chromosomes` re-downloads older genomes and keeps levels only if length and dinucleotide counts
  match. Every command is in its README and at the top of `Program.cs`; `check` / `catch-up` run every derived layer in dependency
  order (what's owed, then run it; on the server `cat-deploy check` and `cat-deploy job start catch-up`).
  6-mer counts per record (`record_kmer`, migration 0013, D8 widened 2026-11-04) are stored at ingest; `backfill-kmers` re-downloads older
  records and stores counts only where the SHA-256 matches. Measurement scripts for the platform's
  `results/` rows: `scripts/platform-checks/` (run from the repo root with `SEQUENCE_PLATFORM_DB` set).
- `SequencePlatform.Tests/` (NUnit 4): each run creates `sequence_platform_test_<random>`, migrates it, and drops it.
- Connection string from the `SEQUENCE_PLATFORM_DB` env var, else the git-ignored `SequencePlatform.Ingest/appsettings.json`
  (`ConnectionStrings:SequencePlatform`; the test project links the same file); never commit it. Local development DB:
  `sequence_platform` in the local Docker stack's PostgreSQL 17 (`localhost:5433`, `hosting/local/`). A repo-level `nuget.config` restricts restore to nuget.org, because the
  machine-wide config has an unreachable private feed.
- Platform work is planned in one file, `docs/platform/README.md` (git-ignored, local only): status, rules, open work, decisions in
  force; start sessions with `/platform-session`. Article plans and paper material are in `docs/article/` (also local only).

**`SequenceAnaliseTests/`** — NUnit 4. Besides the correctness tests listed above: `Trilateration*` (build/compare
/localization timing, NW-ground-truth accuracy grid, known-mutation reliability at scale), `GenomeScaleStreaming`
(3.1 Gbp streaming build, planted-gene localization, storage footprint), `RealGenomeDistanceMatrix` /
`RetrievalClassification` / `WindowSizeSensitivity` / `ExternalBaselineComparison` (30-genome real-data
evaluation, incl. Mash/FastANI from committed TSVs in `results/raw/`), `WindowingStrategy` and
`DistanceMetricComparison` (design-choice evidence). Shared helpers: `BenchmarkTiming`, `AccuracyBenchmarkShared`,
`GenomeCatalog`, `GenomeTaxonomy`, `ExternalBaselineData`.

## Background: why CAT was replaced

Found empirically before the removal, kept here because the Z-curve design choices only make sense against it:
CAT walked the sequence against three period-4 benchmark strings and reduced it to three scalars → one point.
Any such single-point compression converges, as length grows, to a function of base composition only, so
unrelated sequences with similar composition become indistinguishable (real phiX174 vs lambda phage scored
~0.99). Per-position tweaks to the 3-scalar profile didn't fix it. Windowing — keeping a vector of local summaries
whose count grows with the sequence — is what does.

## Scale: can this process real DNA sequences?

Researched (not assumed) because the current implementation stores sequences as `string`/`char` and indexes
with `int` throughout (`ZCurveWindowedProfile`'s string constructor, `WindowedProfile`, `NeedlemanWunsch`):

- **.NET string capacity:** capped at ~1.07 billion UTF-16 characters (2GB object limit ÷ 2 bytes/char).
  `gcAllowVeryLargeObjects` raises the array-length cap but explicitly does *not* raise the string cap.
- **Real sequence sizes, for scale:**
  - Typical virus: 7-20 kbp; smallest (circoviruses) ~1.8-4.5 kb; largest ("giant viruses" like Pandoravirus)
    up to ~2.5 Mbp.
  - Bacteria: ~0.5 Mbp to >10 Mbp typically (*E. coli* ~4.6 Mbp); largest known prokaryote genome
    (*Ktedonobacter racemifer*) ~13.7 Mbp.
  - Human: largest chromosome (chr1) ~249 Mbp; full genome ~3.05 Gbp gapless (T2T-CHM13) to ~3.24 Gbp
    (GRCh38.p10, with gaps) — **this already exceeds the .NET string capacity by ~3x**, so a whole human genome
    cannot be loaded into a single `string` with the current design, only a chromosome-at-a-time.
  - Largest known genome (2024 record): the fork fern *Tmesipteris oblanceolata*, ~160 Gbp — over 100x the
    .NET string cap.
  - Sequencer read lengths (the more immediate practical unit, since raw reads are what's actually processed
    before assembly): Illumina short reads 50-300 bp; PacBio HiFi ~10-25 kb; Oxford Nanopore from short up to
    ultra-long (>4 Mb reported), with typical N50 around 35 kb on PromethION.
- **Net takeaway:** chromosome-scale or smaller (up to ~250M bases) fits comfortably in a `string`.
  Whole-large-genome scale (multi-Gbp) is handled by `ZCurveWindowedProfile.FromStream`, which never
  materializes the sequence (exercised at a synthetic 3.1 Gbp in `GenomeScaleStreamingTests`); the
  string-based constructors, `WindowedProfile`, and `NeedlemanWunsch` remain bounded by the string cap.

Sources: [Human genome — Wikipedia](https://en.wikipedia.org/wiki/Human_genome),
[The complete sequence of a human genome (T2T) — PMC](https://pmc.ncbi.nlm.nih.gov/articles/PMC9186530/),
[Chromosome 1 — Jeen Health](https://jeen.health/library/chromosomes/1/),
[gcAllowVeryLargeObjects — Microsoft Learn](https://learn.microsoft.com/en-us/dotnet/framework/configure-apps/file-schema/runtime/gcallowverylargeobjects-element),
[Genome size — Wikipedia](https://en.wikipedia.org/wiki/Genome_size),
[Daily briefing: tiny fork fern has the biggest genome ever found — Nature](https://www.nature.com/articles/d41586-024-01674-5),
[Short, long, or ultra-long read length — Oxford Nanopore](https://nanoporetech.com/blog/short-long-or-ultra-long-which-read-length-is-right-for-you),
[PacBio HiFi vs Nanopore vs Illumina — CD Genomics](https://www.cd-genomics.com/resource-pacbio-hifi-vs-nanopore-vs-illumina.html),
[E. coli genome size — Biology Insights](https://biologyinsights.com/what-is-the-e-coli-genome-size/),
[Virus Genome — ScienceDirect](https://www.sciencedirect.com/topics/immunology-and-microbiology/virus-genome).
