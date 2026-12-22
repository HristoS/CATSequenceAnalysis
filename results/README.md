# Results

What the windowed Z-curve profile, the gene profile and the platform built on them have shown, with the numbers. The CSVs kept
here back a manuscript table, a claim in `docs/article/plan.md`, a limit in `docs/article/method-scope.md`, or a statement in
`CLAUDE.md`.

**Removed files.** On 2026-11-12, 114 CSVs, the Newick trees under `trees/`, and the long per-file README were deleted. Their
numbers are summarized below. They are still in git at commit `f5cb655`:

```
git show f5cb655:results/README.md            # the full per-file descriptions
git show f5cb655:results/S34_BandedSearch.csv # any deleted file
git ls-tree --name-only f5cb655 results/      # what was there
```

Code comments that cite a removed CSV refer to that commit.

**Removed scripts.** On 2026-12-04, the 14 platform-check scripts that read the classic gene layer (dropped by migration 0027) were
deleted, among them `protein_*_check.cs`, `codon_catalogue_check.cs`, `codon_rebuild_check.cs`, `search_breakdown.cs`,
`origin_dnaa_check.cs` and `p9_e2b_check.cs`. Where this file names one, it is at commit `df4e35f`
(`git show df4e35f:scripts/platform-checks/<name>.cs`); run it from that commit against an archive dump. The full list is in
`scripts/platform-checks/README.md`.

**Reproducing.** Library results come from `SequenceAnaliseTests` (output in `SequenceAnaliseTests/bin/Debug/net10.0/`, copied
here by hand). Platform results come from `scripts/platform-checks/` or `SequencePlatform.Ingest` on the local database, so they
depend on what the database held that day, and many can no longer be reproduced exactly (the downloads were deleted after ingest).
`raw/` holds the Mash and FastANI outputs that `ExternalBaselineComparisonBenchmark` reads (see `raw/README.md`).

Machine: i7-10510U, 4 cores / 8 threads. Corpora: 30 bundled bacteria (`data/genomes/`), 31 bundled viruses
(`data/genomes/viral/`), and the local catalogue (BV-BRC, about 61,600 records by 2026-11).

## 1. The method on genomes (Paper A, genome part)

Files behind the TCBB manuscript's tables (section numbers are the manuscript's):

| File | § | Content |
|---|---|---|
| `ReportTrilaterationBuildTime.csv` | 8.1 | Profile build time, 20 kbp to 10.24 Mbp: 23.2–40.9 M bases/s in this table (the manuscript quoted 39.6–49.7 from an earlier run) |
| `ReportTrilaterationCompareTime_WholeSequence.csv` | 8.2 | Whole-vs-whole compare: 0.050 ms at 10.24 Mbp in this table (manuscript: 0.064, an earlier run) |
| `ReportTrilaterationLocalizationTime.csv` | 8.2 | `BestAlignment` fragment search: 1.38 ms at 10.24 Mbp in this table (manuscript: 2.38, an earlier run) |
| `ReportReliabilityAtScale_*.csv` | 8.3 | Score against known mutation rate, 5 seeds per length |
| `ReportTrilaterationAccuracy_*.csv`, `ReportNWCalibration.csv` | 8.4 | Against Needleman–Wunsch, 500 bp to 20 kbp |
| `GenomeScale*_3100000000.csv` | 8.2, 8.3, 8.5 | Synthetic 3.1 Gbp streaming build, planted-fragment search 141.4 ms (manuscript: 141.7), profile 74.4 MB (83:1 against the sequence) |
| `RealGenomeDistanceMatrix_*.csv` | 8.6 | 435 pairs of the 30 bacteria; means 0.8187 / 0.7914 / 0.7573 / 0.6063 for same species / genus / phylum / different phylum |
| `ExternalBaseline_*.csv` | 8.7 | Mash and FastANI on the same pairs. Mash saturates for distant pairs while the Z-curve stays graded; r = 0.39 on the 22 pairs above Mash's floor. FastANI returns nothing for most pairs |
| `ReportRetrievalClassification.csv`, `ReportRetrievalOperatingPoint.csv` | 8.8 | **Mash ranks better**: AUC 0.969 vs 0.835 (same genus) and 0.802 vs 0.789 (same phylum); best F1 0.480 vs 0.229 |
| `WindowSizeSensitivity.csv` | 8.9 | 250 / 500 / 1,000 / 2,000 bp windows |
| `ReportPhageMotivatingExample.csv` | 2.3 | CAT scores phiX174 against lambda at about 0.99: the single-point ceiling (CAT removed; commit `e152aa4`) |
| `ReportWindowingStrategy.csv`, `ReportRegionalStructureDetection.csv` | 5.1, 5.3 | Fixed window size, not fixed count, keeps unrelated pairs from drifting together with length |

Caveats carried into the article plan: the timing tables were taken in a Debug build (A4: rerun in Release), and the 3.1 Gbp
compare and reliability rows predate the SIMD rewrite (upper bounds).

Measured after the manuscript:
- **Window count, not window size, decides quality** (`MultiResolution_WindowCount.csv`). Bacteria lose no AUC down to a median of
  about 4 windows in the shorter genome (500 bp → 512 kbp windows: 0.835 → 0.851). Viral same-genus AUC falls gently, 0.881 (18
  windows) → 0.850 (2). Viral families are weak at every level (about 0.60). With 0 windows `Compare` returns 0.
- **The ladder** (`MultiResolution_LadderRule.csv`): 500 bp / 2 / 8 / 32 kbp derived by `Downsample`, compared at the coarsest level
  keeping ≥ 8 windows. Bacteria: same AUC (0.853 / 0.783), all pairs in 8.6 ms instead of 23.5 s. Scores from different levels
  aren't on one scale, so a search ranks at one level per query (0 of 1,485 ranked scores changed).
- Coarse-to-fine localization works when the fragment spans at least 2 coarse windows. Weighting GC by 0.5 nudged AUC up (0.837 /
  0.806); dropping GC collapses it (0.606 / 0.709). int16 window sums were 0.94× (slower) and were removed.
- **GC alone gets close** (`GcBaseline_Retrieval.csv`): GC-only AUC 0.852 vs 0.835 at genus (only 8 positive pairs, CI about ±0.17),
  0.769 vs 0.789 at phylum. On 437 catalogue genomes (`S51_GcStratumCheck.csv`), 1 − `Compare` has Spearman 0.993 with |ΔGC|;
  on same-GC pairs it ties GC at genus (0.614 vs 0.610) and beats it at family (+0.074) and phylum (+0.10 to +0.14).
- **Strand and rotation** (`C3_StrandRotation.csv`): E. coli K-12 against its own reverse complement, half rotation, or both scores
  0.815 / 0.814 / 0.819 at 500 bp, the same as against O157:H7 (0.819). For diverged pairs orientation moves the score by ≤ 0.016.
  The profile-level flip is exact only at lengths that are multiples of 500.
- **Replication origin from the profile** (`C3_OriginRotation.csv`): the minimum of the cumulative GC skew (x − y) finds K-12's oriC.
  Rotating there restores K-12 against itself rotated by half from 0.932 to 0.998 (32 kbp).
- **Moments only where windows are anchored** (`GenomeMoments_*.csv`): Legendre moments on the 500 bp genome ladder leave retrieval
  unchanged (0.830 / 0.794) but drop arbitrary-phase localization from 94.5% to 63.7%. x and y alone cost retrieval (0.606 / 0.709).
  The genome ladder keeps means.
- **Every axis earns its place: x, y, z all stay** (2026-12-16, `MultiResolutionBenchmark.AxisSubsets`, the author's question, 10 min;
  `MultiResolution_AxisSubsets.csv` not kept).
  - *Setup:* each subset of the three axes, the others zeroed on both sides, so the production `Compare` / `BestAlignment` score it.
    - Retrieval: AUC on the 30 bundled bacteria (same genus / same phylum) and 31 viruses (same genus / same family).
    - Localization: 200 random-start fragments per cell, in their own genome; a hit is within one window of the true start.
  - x, y, z are the three yes/no splits of four bases, so together they describe a window's base composition exactly. Each one is
    composition the other two can't give.

  | Axes | Bacteria | Viruses | 2 kbp exact / 10% subst. | 10 kbp exact / 10% subst. |
  |---|---|---|---|---|
  | **x y z** | **0.835 / 0.789** | **0.881 / 0.594** | **60.0 / 40.5%** | **99.5 / 100%** |
  | x z | 0.821 / 0.775 | 0.865 / 0.589 | 41.0 / 17.0% | 98.5 / 97.0% |
  | y z | 0.810 / 0.762 | 0.817 / 0.564 | 37.5 / 22.0% | 99.0 / 94.5% |
  | x y | 0.606 / 0.709 | 0.730 / 0.547 | 40.5 / 18.5% | 97.0 / 95.0% |
  | z (GC) | 0.794 / 0.745 | 0.761 / 0.544 | 14.5 / 3.5% | 85.0 / 56.5% |
  | x | 0.521 / 0.664 | 0.706 / 0.553 | 11.5 / 1.5% | 83.0 / 77.0% |
  | y | 0.643 / 0.677 | 0.534 / 0.401 | 10.5 / 4.5% | 79.0 / 68.0% |

  - Retrieval rests on z (GC), as `GcAxisWeight` showed. But one axis alone loses 0.04–0.12 AUC, and two axes lose 0.01–0.06.
  - Localization needs all three. One axis finds 4–15% of 2 kbp fragments against 60%. The best pair finds 41% against 60%, and
    under 10% substitution 17–22% against 40.5%.
  - A single axis would make the comparison arithmetic 3× cheaper and the levels a third of the size, at a cost in every column.
    Not adopted.
- Triangle inequality: 0 of 12,180 violations on the 30 bacteria, but 2.1% of 41.4 M on 437 catalogue genomes.
- **Soft window edges** (W1, 2026-11-24, `SoftEdgeWindowBenchmark`, 3 min; no CSV kept). Each window cross-faded with its neighbours
  over β·W on each side of a boundary: weight 1 → 0.5 at the boundary → 0, adjacent weights sum to 1, a neighbour never over half.
  It is computed exactly from DNA, or post-hoc from the stored 500 bp windows, each taken as uniform. At β = 0.25 against today:
  - bacteria: fine AUC 0.835 / 0.789 → 0.836–0.838 / 0.788; band per-query unchanged (0.853 / 0.745);
  - viruses: fine AUC 0.881 / 0.594 → 0.882–0.884 / 0.595–0.599; band per-query close 0.912 → 0.906, related 0.735 → 0.731
    (17 / 27 queries); β = 0.1 is the same within 0.002.
  - Exact beats post-hoc by ≤ 0.002 AUC. Post-hoc equals exact from 8 kbp up (mean per-value difference ≤ 0.0004, against 0.003–0.009
    at 500 bp–2 kbp), so a re-ingest for soft edges buys nothing.
  - *Carry* (the author's version): window n starts from a fraction a of what window n−1 ended with, recursively, so memory fades
    as aᵏ. It depends only on window totals, so stored windows give it exactly, as an ingest would. At a = 0.25: bacteria fine close
    0.835 → 0.839, viruses fine close 0.881 → 0.885 and family 0.594 → 0.603, but viral band per-query close 0.912 → 0.897
    (related 0.735 → 0.726). a = 0.5 goes further both ways (+0.006 / −0.015); carrying window n−1 alone is the same.
  - **No-go** by the rules fixed before the run (carry: a gain ≥ 0.005 with no drop over 0.005). Every variant trades a little
    all-pairs AUC for a loss on the length-band ranking that find-similar uses. Bundled corpora only (13 / 17 band queries), the
    catalogue wasn't run. Don't retry window blending without a new idea.
  - *Why so small* (`CarryDiagnostics`, 2.5 min). The formula passes a hand-computed toy check. Carry at a = 0.25 moves window values
    by 0.015 on average (window x sd 0.09) and raises pair scores by 0.01–0.02. But it raises every pair alike: Spearman of pair scores
    against today's is 0.9998 (bacteria) and 0.998 (viruses), so AUC barely moves. Even a = 0.9 (values moved 0.053) keeps 0.997 /
    0.966 (AUC +0.012 / −0.003). The literal "add a of the previous value" form (v = m + a·v₋₁) lowers every score by about 0.04 but
    keeps the order (0.9998 / 0.998). Blending works on a genome's own window-to-window noise; the order of pairs comes from what
    differs between genomes, mostly composition (1 − `Compare` vs |ΔGC|: Spearman 0.993), which blending keeps.
- **Markov chain over windows** (W2, 2026-11-24, `WindowMarkovBenchmark`, 40 s; no CSV kept). Each 500 bp window is a state (27:
  three bins per axis; 8: halves). A genome is its window-to-window transitions, both strands, compared by Jensen–Shannon. 30 bundled
  bacteria, 435 pairs, 8 same-genus and 105 same-phylum positives. Viruses (8–80 windows) and genes (3–6) have too few windows for
  a transition matrix.
  - **27 states, the rule's arm: no-go.** Markov 0.836 / 0.786 against `Compare` 0.835 / 0.789 (+0.001 at best, rule +0.01).
    Order carries a little: the same chain over shuffled windows gets 0.827 / 0.772 (+0.014).
  - Context arms, not tested by the rule, against `Compare` with 95% genome-bootstrap intervals:
    - Markov with 8 states: close +0.040 (−0.027 to +0.139);
    - composition-removed order, 27 states: close +0.040 (−0.007 to +0.114);
    - composition-removed order, 8 states: related +0.046 (−0.027 to +0.104).
    All include 0, and GC alone (+0.016) and log ρ\* (+0.015 / +0.025) land in the same range. Twenty comparisons on 8 close
    positives can't tell these apart.

## 2. Gene profile and protein search (Paper A, gene part)

How the profile was found:
- **R6 → R6d, no-go** (`R6b_GeneAligned_Summary.csv`, `R6d_Pooled_Summary.csv`). Back-translating a protein and localizing it in
  genome windows reaches ≤ 3.3% top-1 (bacteria). Per-gene profiles over codon positions 1 and 2 reach 75.2% in one genome, but
  pooled over 30 bacteria only 42.5% at 1.5 kbp and 13.2% at 999 bp.
- **R6e/R6f**: the protein turned straight into an expected profile (mean over synonymous codons, exact for 17 amino acids) reaches
  50.2% at 1.5 kbp, which extrapolates to 31% at catalogue scale. Means alone stop there.
- **CDS sweep, the profile adopted** (`CdsSweep_Homolog.csv`, `CdsFollowUp_Search.csv`): per CDS, codon positions 1 and 2, windows
  of 500 bp of gene from the start codon, Legendre moments P0–P2 of x, y, z (9 numbers). From the protein alone: top-1 91.5% among
  16k genes (means: 50.2%), extrapolated 75.7% at catalogue scale (means: 8.1%). Orthologs 97.8 / 94.8 / 88.7 / 87.3% in O157:H7,
  Shigella, Salmonella, Klebsiella. 300 random species (225,827 genes): 97.0% top-1.
- **Storage** (`CdsPrecision_Search.csv`): 16-bit halves change no number (largest difference 0.0001); 8-bit costs 1.8–5.9 points.
- **Short genes** (`ShortProtein_Windows.csv`, `ShortProtein_Homologs.csv`): 50–499 aa get 5 equal windows, compared only with genes
  within ±10% of the length. Orthologs 84–90%. Under 50 aa (`ShortProtein_Under50*.csv`): exact gene 97.2 / 97.0% at 20–34 / 35–49
  aa, orthologs 81.1 / 70.4%; wider bands change nothing. Passes, not built (needs a BV-BRC re-download).

On the catalogue (58,141 BV-BRC records plus 131 annotated eukaryotes, 64.3M genes ≥ 50 aa, 6.14 GB of profiles):
- `ProteinSearch_CatalogueV2.csv`: 301 proteins, from the protein alone. Right family (PGfam) first in 100% in every length band;
  exact gene first 95.0 / 95.2 / 90.0 / 88.1 / 71.7% at 50–99 / 100–166 / 167–332 / 333–499 / 500+ aa. Through the API, median
  5.9 s; hosted (2 vCPU) median 7.4 s with the same accuracy. The first check (`ProteinSearch_Catalogue.csv`) spent 19.6 s of
  20.7 s reading and decoding.
- `ProteinNull_Check.csv`: p and E per hit from 411 real proteins scored against genes of other families. Rerun with the weighted
  score (2026-11-20): rule still met (167–332 aa: median E 0, spread 27x, was 37x); E < 0.01 at the best same-family hit 63–71% per
  band (333–499 aa 46%, was 40%). The unweighted run is at commit 9f75afe.
- `S7T_FullPass.csv`: eukaryotes from their CDS files, 2.25M genes, 209 MB; self-search 96.4% first or tied (yeast 100%).
- `SearchBreakdown_*.csv`: reading rows into pooled buffers and scoring in place cut the time above the transfer floor by 58%
  (end to end −12%, 2.8–7.8 s); PostgreSQL's transfer is now 74–92% of a query. Clustering rows by bucket: read −17–18%. Two exact
  CPU cuts (`_EarlyStop`) gave nothing and were reverted.
  - From a Linux container to the host's PostgreSQL (2026-11-24, `search_breakdown.cs` run natively and inside
    `dotnet/sdk:10.0` on Docker Desktop, `host.docker.internal`; same hits): transfer drops from 68–366 to 13–21 MB/s. End to end,
    protein search is 3.6–16× slower (3.2–7.2 s → 13–59 s), streamed localization 1.7–5.8×, cached localization 1.2–2.0×. Docker
    Desktop's host forwarding is the bottleneck, so running the local platform in containers stopped at its 1.5× rule. No CSV kept.
    PostgreSQL in Docker too (same day, a 1.14 GB table of 9 KB random bytea rows read with `\copy ... (format binary)`, median of
    warm runs): container → container 5.7 s, native Windows → Windows 6.0 s, Windows → container's published port 10.0 s (1.7×),
    container → `host.docker.internal` 47 s (7.9×, step 0b's path). So a database inside Docker reads at native speed from the services.
  - After the move (2026-11-25: catalogue dumped, 22 min, 12 GB, 4 jobs; restored into the local stack's `postgres:17`, 15 min + 2 min
    analyze; every table's row count and the 8 corpus table hashes identical), `search_breakdown.cs` in a container on the stack's
    network, same hits as native: protein search end to end 0.45–0.75× native (3.2–7.2 s → 1.7–4.1 s; transfer 143–428 MB/s against
    68–366), streamed localization 0.70–0.88×, cached localization 0.92–1.18× (CPU only). The local platform runs in Docker since. No CSV.
- `GeneMatch_Check.csv`: reciprocal best hits by gene score alone, for genes without a family. Same-name agreement 99.7% (Podospora)
  and 92.9% (Nelumbo) against 0.5% and 0.2% by chance, with the weighted score (2026-11-20; unweighted 99.8% and 92.9%, at commit
  f5cb655). The weights find 0.5–0.75% fewer reciprocal pairs. Codon arm (`zcodon`, W3b 6c, 2026-12-03): same-name 99.73% and 92.94%
  against classic's 99.72% and 92.92%, with 1.6% and 2.6% more reciprocal pairs (9,023 / 18,039 against 8,879 / 17,588), scoring
  3–4× faster. Rule fixed before (≥ 70% and ≤ 1 point under classic in both pairs): pass, so `GeneMatching` scores on the codon
  layer when both records have it.
  All genes at once (2026-12-10, scratch `rbh_timing.cs`, local, 8 cores; agrees with `Find` on 50 of 50 genes per pair): E. coli K-12
  × O157 Sakai (4,274 × 5,305 genes) 1.03 s on one thread, 0.23 s on 8, 3,566 reciprocal pairs; K-12 × B. subtilis 0.73 / 0.15 s, 1,000
  pairs; two Podospora (10,880 × 11,168) 4.48 / 2.01 s, 9,006 pairs. Served synchronously as `GET /genes/pairs` (Compare's "Gene pairs"),
  refused past 200 M gene × gene (about 1.2 G for two 35,000-gene plants).
- **A GenBank upload fits one request** (2026-12-10, C4b check 1, scratch `gbff_check.cs`, prototype reader, Release, local). E. coli K-12
  RefSeq `.gbff` (GCF_000005845.2, 4.64 Mbp): 3.4 MB gzip, 11.5 MB unpacked (2.5 bytes a base, so a 13.7 Mbp genome is about 34 MB:
  over the 32 MB limit unpacked, about 10 MB gzip). Parse 0.24–0.30 s, profile 0.46–0.68 s, gene layer as `GeneBackfill.Compute`
  0.88–1.24 s: 1.6–2.2 s in all (stop: 10 s). Of 4,318 CDS, 4,297 kept; 18 pseudo and 3 `join` skipped. Stored: levels 148 KB, gene rows
  563 KB, protein 4-mers 116 KB. The built reader (`GenBank` in Core, scratch `gbff_core.cs`) gives the same counts, 4,136 genes of 50 aa
  and up, all named, in 1.4–1.6 s. Check 2, row-level security (migration 0029) against protein search's bucket read as `sequence_app`,
  inside PostgreSQL, 8 alternating rounds: with it 598 / 704 ms (bucket 0 / buckets 10–12), without 627 / 728 ms; no cost (stop: 5%).
- **Predicted genes don't stand in for annotated ones: the start codon decides** (2026-12-11, `gene_finding_check.cs`, local; no CSV
  kept). Target: the 2,869 BV-BRC viruses with no CDS (`no_cds`). Sample: 40 annotated BV-BRC genomes drawn by the smallest
  md5(accession ‖ 20261211): 20 viruses at 20–100 kbp, 5 at 5–20 kbp, 5 under 5 kbp, 8 bacteria, 2 archaea; 34,452 PATRIC genes, and
  3,980 PATRIC proteins searched (up to 250 per genome). Scoring is ProteinSearch's (candidate rule, codon `Score`), against a pool of
  the sample's genes. Rules fixed before the run, in the card.
  - *Check A, a wrong start* (pool: every PATRIC gene; only the query's own gene moved). Right gene first:
    - true start 98.6% (or tied 99.9%; viruses 98.8%);
    - next in-frame start downstream (median 15 codons) **55.6%**;
    - next start upstream (median 9 codons) **65.5%**;
    - 50–99 aa: 36.5% / 38.4%; 500+ aa: 67.8% / 82.5%.

    The rule (≥ 5 points lost) fires: windows anchored at the start make a moved start a different gene. This sizes the "whole genes
    from the start codon" limit for Paper A.
  - *Check B, predicted layers* (half B, alternating within each stratum: 14 viruses, 4 bacteria, 1 archaeon; 13,712 genes, 1,907
    queries). PATRIC stops found / same start / extra per gene / right gene first:

    | Arm | Stops found | Same start | Extra per gene | Right gene first |
    |---|---|---|---|---|
    | PATRIC itself (sanity) | 100% | 100% | 0 | 98.2% |
    | Prodigal 2.6.3 (viruses `-p meta`, else single, `-c`) | 97.6% | 94.9% | 0.010 | **89.4%** (viruses **79.0%**, bacteria 96.0%, archaea 90.0%) |
    | Z2: logistic, 27 window means + position 3 + ln length | 84.1% | 51.0% | 0.153 | 64.5% |
    | Z1: the 27 + ln length | 82.4% | 50.1% | 0.157 | 63.5% |
    | GC + ln length | 43.4% | 24.9% | 0.119 | 34.6% |

    The classifiers' cut was set on half A at 0.10 extra per gene; on half B they gave 0.15.
  - Prodigal on all 30 viruses: stop 92.1%, start too 80.9% (bacteria 98.1% / 95.5%, archaea 93.5% / 91.8%).
  - **Both routes stop by their rules:**
    - Prodigal gives 79.0% < 90% on viruses (the target). Its losses are mostly starts, as Check A predicts;
    - our classifier finds 84.1% < 95% of stops and is 25 points under Prodigal.
    - Z1 is within 1 point of Z2, so the 27 numbers carry nearly all the coding signal a window mean can give. Choosing the start is
      what such a classifier lacks.
  - Caveat: PATRIC is itself a prediction, not a verified truth, so a start that disagrees with it isn't proven wrong. But a protein
    query comes from some annotation, and any disagreement costs it the hit.
  - Prodigal ran from the v2.6.3 source built on Alpine (musl). That build garbles GFF's attribute column, so `-c` replaced the
    `partial=` filter.
- **Every annotated gene's first window carries the start ramp; it doesn't pick the start** (2026-12-11, `gene_finding_check.cs
  --starts`, same 40 genomes; no CSV kept). Rules from the card, fixed before.
  - *The pattern:* each window minus its gene's own mean, in sd of that number. On 28,712 bacterial and archaeal genes of 50–499 aa,
    window 1 stands out on codon position 1:
    - z₁ trend +0.48 sd, z₁ curvature −0.44 (t = 92 / −87): GC (z) low at the very start, rising within the first window, so
      AT-rich 5' codons;
    - y₁ trend −0.40 and curvature +0.35 (amino bases A/C at position 1 early);
    - x₂ mean −0.24 (position 2 pyrimidine-leaning in window 1);
    - windows 2–5 within ±0.16.
  - The same numbers and signs hold in viruses (1,361 genes: z₁ trend +0.52, curvature −0.47, y₁ trend −0.40). Genes of 500+ aa show
    it weaker (z₁ curvature −0.31, t = −24), diluted in 333-base windows.
  - This is the known 5' AT-rich, N-terminal codon bias, and the stored profile already holds it: it is window 1's trend and
    curvature.
  - *Start picking* (11,197 genes, 181,714 candidate in-frame starts, median 12 per gene; logistic on half A; on half B, share of
    PATRIC's start picked):

    | Arm | All | Bacteria | Viruses | Archaea |
    |---|---|---|---|---|
    | Longest ORF | 60.1% | 64.1% | 58.4% | 46.4% |
    | W: window order (window 1 minus the rest, 27 numbers) | 25.7% | 22.2% | 43.8% | 26.8% |
    | C: start region from the DNA (Shine-Dalgarno match to AGGAGG and spacer, start codon, AT upstream and in codons 2–11, place among candidates) | 76.4% | 79.6% | 79.5% | 62.9% |
    | W + C | 77.4% | 80.0% | 81.0% | 65.3% |
    | Prodigal (genes whose stop it found) | 96.0% | 97.6% | 83.3% | 97.6% |

    W is a property of every real start's neighbourhood: a moved start keeps most of the ramp, so W can't tell the candidates apart.
    It adds 1 point to C. Rule (W under Prodigal → no usable start clue) fires. Prodigal's per-genome training beats a pooled model by
    16 points in bacteria.
  - *Viral genes Prodigal misses* (all 30 viruses): 117 of 1,480 (7.9%), 113 of them in phages of 20+ kbp and 87 of 50–99 aa. 93 have
    neither a same-strand Prodigal call nor an overlapping PATRIC gene. One phage (3028139.3) holds 30. These are short phage genes
    that Prodigal's length penalty drops, not RNA viruses (the guess in the card was wrong).
  - *Several starts per predicted gene* (Prodigal's plus W+C's two best others, 2.9 versions per gene; the best version counts):

    | | Right gene first, before | After |
    |---|---|---|
    | Viruses | 79.0% | **85.2%** |
    | Bacteria | 96.0% | 96.6% |
    | Archaea | 90.0% | 92.0% |
    | All | 89.4% | 92.1% |

    Same start somewhere among the versions: viruses 73.8% → 85.7%. One re-picked start instead is worse (viruses 75.6%, all 81.8%).
    The +5-point rule passes for several starts, but viruses stay under 90%, so predicted layers stay stopped. What's left on viruses:
    starts that none of the three versions has (about 14%), and the short genes missed.
- **L41 doesn't predict genes either** (2026-12-21, `gene_finding_check.cs --l41` and `--starts --l41`, the same 40 genomes and halves;
  no CSV kept). Every 2026-12-11 number above reproduced exactly. Rules fixed before the run: an L arm needs ≥ 95% of stops and right
  gene first within 3 points of Prodigal; W41+C needs ≥ 90% of starts (and +2 over W+C for the 14 to count).

  | Arm (half B) | Stops found | Right gene first (codon / residue scorer) | PATRIC start picked |
  |---|---|---|---|
  | Prodigal | 97.6% | 89.4% / 89.3% (viruses 79.0% / 78.8%) | 96.0% (stops it found) |
  | Z2: 27 + position 3 + ln length | 84.1% | 64.5% / 64.5% | |
  | L1: 41 window means + ln length | 84.5% | 63.9% / 63.9% | |
  | L2: 41 + position 3 + ln length | 86.2% | 65.2% / 65.2% | |
  | W+C (27, from 2026-12-11) | | | 77.4% |
  | W41 / W41+C | | | 26.0% / 77.6% |

  Both rules fire: the 14 add 2.1 points of stops (L1 over Z1, L2 over Z2) and 0.2 of starts. They describe the protein, and a moved
  start changes only its first window. On a pool of 19 genomes the residue scorer gives every classifier arm the same right-gene-first
  share as the codon scorer.
- **The 14 have a start pattern, but it doesn't pick the start** (2026-12-21, `gene_finding_check.cs --residue-pattern`, the author's
  idea: find the 14's pattern, then use it to choose the start; same genes and halves, 181,714 candidate starts; no CSV kept).
  - *Pattern:* window 1 of annotated genes is hydrophobic at its very start: LVIMC curvature +0.38 sd, trend −0.34, mean +0.25
    (t = 73 / −63 / 50, bacteria and archaea, 50–499 aa). Viruses are the same (+0.50 / −0.42 / +0.30). EDNQ (acidic and amide) is
    low (−0.14). The helix and strand moments show nothing (|t| ≤ 1.1). It's the hydrophobic N-terminus, the protein side of the 27's
    AT-rich start ramp.
  - *True start against its neighbours* (paired AUC on half B, direction from half A). The best number against the next start up- or
    downstream is the lead's most hydrophobic 11-residue stretch, at **0.556** (rule 0.65). Against every start of the ORF, the best is
    w1 LVIMC curvature at 0.603. The next start upstream does look like translated non-coding DNA (KRH share +0.60 sd, hydropathy
    −0.32), but it lies a median 9 codons away, so its first 30 residues are mostly the true protein's.
  - *Pickers* (PATRIC's start picked, half B, all): C 76.4%; C+lead **77.0%**; C+lead+w1 14 **77.2%** (rule +3 for a card, under +2
    stops); W41+C 77.6%. "Predict the 14, then match" templates pick 15.2% (lead) and 25.8% (w1 14), under the longest ORF's 60.1%:
    every start of a real gene sits close to the expected profile.
  - Stopped by both rules. Like the 27's ramp, the pattern describes the neighbourhood of every real start, not the start itself.
- **Picking the start by catalogue homology helps only with a same-genus relative; the protein null turned out to be broken**
  (2026-12-21, `gene_finding_check.cs --homology-starts`, the author's idea: find the protein first, then build the gene). Every
  candidate start of 1,157 half-B genes (up to 100 per genome, 15,042 starts) was searched against the local residue layer, as
  protein search compares it, with the genome's own species (tier 1) or genus (tier 2) left out. One pass over 983,014 rows took
  121 min. No CSV kept.
  - *Rules fixed before the run:* on covered genes (some start with a hit at E ≤ 0.01), homology must pick ≥ C + 3 points of
    PATRIC's starts. A card for a combined route needs ≥ 90% on covered genes and ≥ 50% of viral genes covered.
  - *The rules couldn't be applied:* coverage came out 0.0% and the median E at PATRIC's start was 10^6.3. The protein null is
    degenerate. Since W3b (2026-11-25), `Score` has been 1 − a mean whitened distance, which is negative for almost every pair, while
    `ProteinScoreNull`'s grid covers 0 to 1. In the stored nulls ("3" codon, "4", "5" residue), all 3.1 billion pairs fall in bin 0,
    so any hit scoring under 0.0005 gets p ≈ 1, and anything above gets the bound 1/(N+1). The p and E on protein-search hits have
    meant nothing since then (`docs/platform/README.md`, Open work).
  - *Best score as the picker, all genes* (PATRIC's start picked, half B):

    | | longest ORF | C | homology, species removed | homology, genus removed |
    |---|---|---|---|---|
    | virus (657) | 58.4% | 79.5% | **88.4%** | 79.5% |
    | bacterium (400) | 65.0% | 79.2% | 76.7% | 76.2% |
    | archaeon (100) | 43.0% | 59.0% | 81.0% | 69.0% |
    | all (1,157) | 59.4% | 77.6% | **83.8%** | 77.4% |

  - Homology picks better starts than the DNA start region C only while a relative from the same genus is in the catalogue:
    +6.2 points overall and +8.9 on viruses. Without one, the gain is gone (−0.2). Even the better tier stays under 90%.
    Bacteria lose in both tiers.
- **The protein null's real score range: homologs separate, the grid was wrong** (2026-12-21, `protein_null_range_check.cs`, the card
  "fix the protein null"; read-only; 390 BV-BRC proteins with a family, 15 per bucket; 1.56 billion other-family pairs per layer on a
  grid from −40 to 1 in steps of 0.005; 9 min; no CSV kept).
  - *Null range:* no pair reaches 0. Pairs span −18.6 to −0.35 (codon) and −20.2 to −0.6 (residue). The null's median rises with
    length: codon −11.9 at 50–55 aa, −3.8 at 500+ aa; residue about 1–2 units lower. That's why the 0..1 grid held every pair in bin 0.
  - *Homologs:* a protein's best same-family gene scores a median −0.2 to −2.5 with its own genome removed, beyond the null's 99.9%
    point in every bucket. Median log10 p is −7.6 (genome removed) and −7.0 (genus removed). p ≤ 0.01 holds for 98.6% / 97.2%, on
    both layers alike.
  - *E has a floor:* E ≤ 0.01 is reached by 0% in every bucket. Most homologs lie beyond every null pair, so p is the bound
    1/(N+1), and E = p × genes scored ≈ 1 / (proteins in the bucket's sample). Here that's 1/15. In the stored null (30 per bucket)
    it's about 0.03. So a corrected E reads "< 0.03" for nearly every homolog. Going lower needs a much bigger sample or a fitted tail.
  - Rule (fixed before the run; stop if most buckets' median homolog misses p ≤ 0.01): **0 of 52 buckets miss. Fix the grid.**
- **Starts by catalogue homology, rerun with the fixed null: better than Prodigal on viral genes that have a relative, but too few
  have one** (2026-12-21, `gene_finding_check.cs --homology-starts`, the same 1,157 half-B genes, 15,042 candidate starts; 120 min; the
  per-candidate scores are kept in the scratchpad only).
  - *Rules fixed before the run* (genus removed). Covered = some start has a hit at E ≤ 0.1, and the picker takes the lowest E.
    - On covered viral genes: ≥ 90% and ≥ Prodigal + 3.
    - The combined route (Prodigal's start, homology's where covered): ≥ 90% of viral starts, ≥ Prodigal + 5, ≥ 50% covered.
  - *PATRIC's start picked, genus removed:*

    | | Covered | Homology, lowest E (covered) | Homology, best score (covered) | Prodigal (covered) | Prodigal (all) | Combined (all) |
    |---|---|---|---|---|---|---|
    | Viruses (657) | 45.4% | 85.6% | **90.3%** | 79.5% | 73.8% | 76.6% |
    | Bacteria (400) | 16.3% | 83.1% | 86.2% | 98.5% | 94.8% | 92.2% |
    | Archaea (100) | 20.0% | 65.0% | 80.0% | 95.0% | 94.0% | 88.0% |

    With only the species removed, 84.2% of viral genes are covered, and homology by best score picks 92.8% of their starts.
  - **Both rules fail:** covered viral 85.6% (+6.1 over Prodigal, rule 90%); combined 76.6% (+2.8, coverage 45.4%).
  - Exploratory, picker chosen after the run: best score where covered, else Prodigal, gives 78.5% on viral genes (Prodigal 73.8%).
    This is the first signal that beats Prodigal on viral starts, but only where a relative from another genus is stored. Bacteria and
    archaea should keep Prodigal's starts.
  - Prodigal's start counts as wrong here when Prodigal has no gene on PATRIC's stop, so its viral 73.8% is below the 83.3% of
    2026-12-11, which counted only genes whose stop it found.
- **The ribosome's clues: the Shine-Dalgarno sequence and an open fold mark real starts, but they add only 1–3 points** (2026-12-21,
  `gene_finding_check.cs --start-signals`, the author's questions; the same 181,714 candidates; RNAfold 2.6.4 for 754,393 windows in 6.8
  min; 11 min in all). Shine-Dalgarno (SD) = the best ungapped duplex of the 22 nt upstream with the 16S rRNA 3' end (Turner 2004 stacks).
  - *At PATRIC's starts* against the other candidates:

    | | ATG / GTG / TTG | SD ΔG, spacer 5–10 (median) | SD ΔG ≤ −5 | Fold ±30 nt (median) |
    |---|---|---|---|---|
    | Viruses (1,480) | 91 / 7 / 2% | −8.6 vs −3.5 | 74% vs 30% | −10.1 vs −15.4 |
    | Bacteria (7,717) | 89 / 7 / 4% | −7.6 vs −3.5 | 62% vs 28% | −6.8 vs −13.8 |
    | Archaea (2,000) | 82 / 17 / 1% | −4.4 vs −3.7 | 41% vs 32% | −15.2 vs −19.8 |

    Real starts carry a Shine-Dalgarno sequence at the right spacing far more often than other candidates, and they sit in markedly
    less folded RNA. Both differ in every kind. These archaea barely use an SD.
  - *Start picking* (half B, PATRIC's start picked):
    - C: viruses 79.5%, bacteria 79.6%, archaea 62.9%.
    - C+SD: 81.1 / 80.9 / 63.9%.
    - C+SD+fold: 80.4 / 82.1 / 66.5%.
    - Per genome, fitted on half the genome's own genes (a ceiling): bacteria 86.4%, archaea 74.2%, viruses 75.5% (too few genes to fit).
    - Host model: C+SD+fold fitted on 2 genomes of the host genus (6 phages, 366 genes): 83.3%, against the pooled 85.8% on the same
      genes.
    - Prodigal: 73.8 / 95.4 / 95.6%.
  - Rule (fixed before the run; the best deployable arm must pick ≥ 85% of viral starts): pooled 80.4%, host model 83.3%.
    **Dropped.** The host's ribosome model doesn't beat a pooled one.
  - Even fitted on a genome's own genes, these clues stay 9 points under Prodigal in bacteria (86.4% vs 95.4%). So Prodigal's lead isn't
    only per-genome training. A likely missing piece is the coding score of the stretch between two candidate starts, which Prodigal
    weighs (unchecked).
- **The coding model between starts and a simulated ribosome both fail; Prodigal is right on starts confirmed in the lab** (2026-12-22,
  `gene_finding_check.cs --start-model`, the author: "build both, then decide which branch to take"; 14 min).
  - *Arms:*
    - Coding: each genome's own hexamer coding model, learned from its long ORFs without annotation. Per candidate, the log-odds from it
      to the most downstream candidate, plus means over 20 codons after it and 12 before.
    - Binding: RBS-Calculator form, with constants as recalled. RNAcofold of the 35 nt upstream with the 16S tail ACCUCCUUA, plus RNAfold
      of what lies downstream of the ribosome's footprint, minus RNAfold of the ±35 nt; then the start codon's and the spacer's energies.
      The first run let the tail pair anywhere in the ±35 nt and gave "binding alone" 31% on E. coli; this corrected run gives 69%.
    - The test sets: the 40-genome half B (PATRIC's starts), and the StartLink authors' starts confirmed by N-terminal sequencing
      (github.com/gatech-genemark/StartLink-exp, read into memory; 2,832 genes in five genomes, median 17 candidates per gene).
  - *Starts picked:*

    | | Viruses (PATRIC) | Bacteria (PATRIC) | E. coli (confirmed) | M. tuberculosis | H. salinarum | All 5 confirmed |
    |---|---|---|---|---|---|---|
    | C+SD+fold | 80.4% | 82.1% | 86.2% | 74.2% | 73.2% | 79.9% |
    | + coding | 81.6% | 80.6% | 83.4% | 74.0% | 75.0% | 79.2% |
    | + binding | 80.5% | 81.9% | 86.7% | 75.6% | 72.3% | 80.2% |
    | Coding alone | 59.8% | 61.9% | 71.9% | 72.3% | 77.8% | 74.6% |
    | Binding alone (unfitted) | 60.3% | 53.1% | 69.3% | 34.7% | 30.0% | 48.0% |
    | Prodigal | 73.8% | 95.4% | 97.7% | 88.4% | 97.2% | 94.8% |
    | NCBI annotation | – | – | 100% | 100% | 99.8% | 99.2% |

  - Rules (fixed before the run, on the fitted arms): (1) viral ≥ 85% and ≥ C+SD+fold + 3; (2) E. coli confirmed ≥ C+SD+fold + 3 and
    ≥ Prodigal − 3. Coding: 81.6% / 83.4%; binding: 80.5% / 86.7%. **Both fail both rules.**
  - **Prodigal's lead is real.** It picks 88–98% of starts confirmed in the lab, so its 95% against PATRIC wasn't self-agreement.
    NCBI's 99% isn't independent: its annotation was curated with these same lab data.
  - The simulated ribosome alone reaches 69% in E. coli and 35% or less in the two archaea, which mostly start without an SD. In
    the fitted model it adds 0.5 points over the SD duplex and fold it largely repeats.
  - The coding model alone is the best of our arms in the archaea (78–86%), and helps nowhere else.
  - Our own start picking stays about 15 points under Prodigal in bacteria and archaea, with or without these two.
- **One self-trained start model for every kind: 87.2% of the lab-confirmed starts, and it reads each genome's mode correctly, but it
  fails on eukaryotic viruses** (2026-12-22, `gene_finding_check.cs --unified-starts`, the author: "one mechanism for all kinds of DNA,
  not only bacteria and phages"; 8,274 judged genes, 10,300 training ORFs, 391,434 start sites, RNAfold 322,307 windows in 15.1 min;
  26 min). Shine-Dalgarno (SD) and Kozak are one mechanism with two arrival steps and a shared choosing step, so the model is
  `coding + log Σ_m π_m · P_m(start)`: two arrival components per genome, over one shared discrete description of a start (the bases
  at −30..+14, so Kozak's −3/+4 and a leaderless upstream box both fall in it; the start codon; the SD duplex and its spacer; the fold
  of ±30 nt; the distance to the nearest upstream stop; the start's place among the ORF's starts; its distance from the strand's 5′ end).
  **No annotation is used:** each genome starts from its own long coding ORFs and runs EM until its picks stop changing; genomes with
  under 300 training ORFs borrow their group's counts.
  - *Starts picked:*

    | | Half B viruses | Half B bacteria | Half B archaea | E. coli (confirmed) | All 5 confirmed | Eukaryotic RNA viruses |
    |---|---|---|---|---|---|---|
    | Longest ORF | 58.4% | 63.3% | 51.3% | 64.2% | 59.5% | 73.5% |
    | Coding alone | 59.8% | 65.4% | 76.8% | 74.2% | 73.5% | 35.3% |
    | First ATG in a Kozak context | 68.9% | 56.1% | 61.5% | 60.4% | 57.0% | **82.4%** |
    | **Unified** | **75.2%** | 86.1% | 80.2% | 92.4% | **87.2%** | 41.2% |
    | Prodigal | 73.8% | 94.6% | 95.5% | 97.7% | 94.8% | 69.1% |

  - Rules (fixed before the run): stage 1 ≥ 86% of the confirmed starts to go on and ≥ 91.8% (Prodigal − 3) for a card: **87.2%, so it
    goes on without a card.** Stage 2 ≥ 90% and ≥ Prodigal meta + 5 on eukaryotic RNA viruses: **41.2% vs 69.1%, fail.**
  - **It is the best start picker we have built: +7 points on the confirmed starts over C+SD+fold+binding (80.2%), and the first to beat
    Prodigal on viruses (75.2% vs 73.8%).** Self-training without labels also beat training on labels (86.4% in bacteria, 2026-12-21).
  - **The mode detection works.** The SD component's weight per genome: E. coli 77%, R. denitrificans 61%, M. tuberculosis 53%,
    H. salinarum 39%, N. pharaonis 35% — the two haloarchaea are the known leaderless genomes, and M. tuberculosis the known mixture.
    Where the SD weight is low, the coding model alone is the strongest single arm (76.8% in half B's archaea, 86.3% in N. pharaonis).
  - **Why stage 2 fails:** these genomes are 1.5–32 kbp, giving a median of 6 training ORFs each, so almost nothing is learned and the
    coding term, worth 35.3% alone, misleads. Pooling gave every one of them the same 25% SD weight.
  - *Exploratory* (an arm not named in the rule): the scanning rule **first ATG in a Kozak context reaches 82.4% on eukaryotic RNA
    viruses, over Prodigal meta's 69.1% and the longest ORF's 73.5%**, and it needs no training at all. For a card it would need its own
    rule and a larger sample than 68 genes.
  - Within one ORF's candidates, "first from the 5′ end" is always the most upstream start, so that arm equals the longest ORF exactly;
    only the Kozak context tells them apart.
  - **Chasing the remaining 7.6 points failed: neither piece is worth anything** (`--unified-starts --chase`, the author: "then lets
    chase the 7.6 points"; 31 min). The two pieces Prodigal has and this model lacked, each fitted alone and together: "+ length" bins the
    gene's length in codons against the quantiles of the genome's own long ORFs; "+ neighbour" bins how the start sits against the nearest
    gene called upstream on its strand in pass 1 (gap over 50 nt, gap, short overlap as in an ATGA, deep overlap), which is what calling a
    whole genome at once buys over one ORF at a time.

    | Confirmed starts | unified | + length | + neighbour | + both | Prodigal |
    |---|---|---|---|---|---|
    | All 5 genomes | **87.2%** | 86.9% | 87.1% | 86.8% | 94.8% |
    | E. coli | 92.4% | 92.4% | 92.4% | 92.4% | 97.7% |
    | Half B, all kinds | 83.9% | 83.8% | 83.8% | 83.7% | 93.1% |

    Every difference is within ±0.4 points and all three are slightly negative, so the gap to Prodigal is neither the gene-length
    distribution nor the neighbouring gene. The guess behind this run was wrong.
  - The best remaining hypothesis, untested: the model treats the upstream positions as independent (naive Bayes), which cannot represent
    a contiguous motif that moves, such as an SD at a variable spacing. The thermodynamic SD energy only partly stands in for it; Prodigal
    instead learns a table of RBS motif strings against spacer bins, per genome.
- **Scanning picks eukaryotic viral starts, but the Kozak context filter hurts: the plain first ATG wins at 92.7% against Prodigal's
  72.4%** (2026-12-22, `gene_finding_check.cs --kozak-scan`, the author: "first give the Kozak scanning rule its own proper check";
  200 BV-BRC genomes of eukaryote-infecting RNA virus families with a codon gene layer, 505 genes, 24,861 in-frame starts, median 21 per
  gene; 232 test genes after splitting the genomes by parity; 8 min). Each arm takes the first in-frame ATG from the strand's 5′ end that
  passes its test, else the first ATG.
  - **The truth here is curated, not predicted:** PATRIC's viral CDS are identical to a RefSeq CDS for 502 of 505 genes (99.4%), unlike
    the bacterial case, where PATRIC's own calls come from a predictor.
  - *The Kozak consensus is in the data.* Annotated starts against the other in-frame ATGs: at −3 **A 55% vs 31%** (and G 20% vs 31%, so
    it is A, not any purine), at −4 C 32% vs 22%, at −1 A 35% vs 25%. 97.6% of annotated starts are ATG and **92.5% are the most upstream
    in-frame ATG**, which is the ceiling for plain scanning.
  - *The annotated start picked* (test half / all 505 genes):

    | Longest ORF | First ATG | Kozak −3 | Kozak +4 | −3 or +4 | −3 and +4 | Learned matrix | Prodigal |
    |---|---|---|---|---|---|---|---|
    | 72.4% / 72.1% | **92.7% / 92.5%** | 78.4% / 76.6% | 48.7% / 54.5% | 84.9% / 84.2% | 47.8% / 52.3% | 92.2% / fitted | 72.4% / 70.7% |

  - Rule (unchanged from `--unified-starts` stage 2, so the bar was not moved after the 82.4% of that run): the best scanning arm must
    pick ≥ 90% and ≥ Prodigal + 5: **92.7% against 72.4%, +20.3 points. Pass.** The pre-registered secondary question (≥ Prodigal + 5 on
    ≥ 500 genes) stays unanswered: these viruses are mostly single-gene segments, so 200 genomes gave only 232 test genes.
  - **Every context filter loses to no filter at all.** Only 55% of annotated starts have A at −3, so a −3 test rejects nearly half of
    them and pushes the pick downstream; the learned matrix survives only because its fitted threshold keeps 95% of all ATGs, which makes
    it the plain first ATG again. The scanning *mechanism* is right; the leaky part of it, skipping a weak context, is not worth modelling
    here. This corrects the 2026-12-22 `--unified-starts` entry, where "first ATG in a Kozak context" at 82.4% on 68 genes looked like the
    winning arm.
  - As in every start check here, the ORF is given (PATRIC's stop), so this measures start choice within an ORF, not finding the ORF.
- **Finding the ORFs too: length with overlaps dropped passes, beating Prodigal, and the catalogue adds nothing** (2026-12-22,
  `gene_finding_check.cs --orf-finding`, the author: "probbaly we shold find a way to find ORF"; the same 200 genomes, 505 annotated genes,
  3,191 candidate ORFs, median 13 per genome; catalogue scan 983,014 rows in 13.2 min; 31 min). A candidate is any ORF of ≥ 50 aa on either
  strand in any frame, read from its first in-frame ATG to its stop; one with no in-frame ATG is not a candidate.
  - **The ceiling:** 99.6% of annotated genes are among the candidates by stop and **91.7% with the same start too**, which matches
    `--kozak-scan`'s 92.5% and caps every arm below.
  - *Test genomes:*

    | Arm | Found | Same start | Extra per gene | Right gene first |
    |---|---|---|---|---|
    | Every ORF | 99.1% | 91.4% | 5.45 | **95.7%** |
    | Longest per record | 39.7% | 37.5% | 0.03 | 38.8% |
    | ≥ 150 codons (cut fitted on the training genomes) | 89.2% | 84.1% | 0.27 | 87.5% |
    | **Greedy by length, overlaps dropped** | **93.5%** | **86.6%** | 0.38 | **90.9%** |
    | Prodigal (anonymous) | 90.5% | 72.4% | 0.17 | 85.8% |
    | Catalogue hit at E ≤ 0.1, species removed | 22.8% | 22.0% | 0.04 | 22.8% |
    | Catalogue hit, genus removed | 10.8% | 9.9% | 0.03 | 10.8% |
    | Hit or ≥ 150 codons, genus removed | 90.9% | 85.3% | 0.28 | 89.2% |

  - Rule (fixed before the run): ≥ 90% found at ≤ 0.5 extra per gene and ≥ 85% right gene first, homology judged with the genus removed.
    **Greedy by length: 93.5% found, 0.38 extra, 90.9% right gene first. Pass.**
  - **It beats Prodigal on the same genomes** by 14 points of right starts (86.6% vs 72.4%) and 5 of right gene first, and it needs no
    external tool, no model and no catalogue — only ORF lengths and overlap resolution.
  - **The catalogue arm fails badly**, 10.8% with the genus removed: most genes of these viruses have no relative stored at E ≤ 0.1, since
    the catalogue is bacteria-heavy. Added to the length cut it gains 1.7 points, still under greedy alone. The expectation in the card,
    that catalogue homology would be the strongest signal here, was wrong.
  - **Extra predictions barely hurt retrieval:** every ORF, at 5.45 extra genes per real one, still gives the best right gene first
    (95.7%), because a spurious gene rarely outscores the real one. A permissive layer retrieves better and browses worse, so how strict to
    be is a product choice, not an accuracy one.
- **A translation layer: every ORF at every start finds orthologs better, but is 30× the rows; translated windows change nothing**
  (2026-12-11, `translation_layer_check.cs`, the author's idea; no CSV kept). The script's scorer equals `ZCurveCodonProfile.Score`
  exactly (largest difference 0 over 4,000 pairs).
  - *Sets:*
    - E. coli K-12 against O157:H7 Sakai, Shigella flexneri 2a, Salmonella LT2 and Klebsiella MGH 78578;
    - 3 tailed-phage genus pairs (Ghunavirus, Rogunavirus, Hinxtonvirus);
    - S. pombe against S. osmophilus;
    - Cryptococcus neoformans H99 (6,857 of 7,073 genes spliced), own gene only.
  - *Queries:* up to 300 annotated proteins of the first genome. Ortholog = the target gene sharing the most distinct amino-acid 5-mers
    (≥ 0.3). A gene counts as found by any entry ending at its stop.

  | Arm | Entries per genome | Own gene first | Ortholog first |
  |---|---|---|---|
  | A1 annotated, codon (today) | bacteria 4,861 | 98.3%; phages 100%; S. pombe 98.7%; Cryptococcus 99.0% | bacteria 90.4%; phages 89.1%; yeast 92.4% |
  | A2 annotated, translated (`QueryFromProtein` of the gene's protein) | same | same | 90.5% / 89.1% / 93.3% |
  | O1 every ORF ≥ 50 aa at every ATG/GTG/TTG (ATG only in fungi), codon | bacteria 142,201 (29×, 18.5 MB against 623 kB); phages 816–1,382 (16–28×) | 98.3%; phages 97.9–100%; S. pombe 57.7%; Cryptococcus 3.7% | **95.0%**; phages **95.3%**; yeast 54.3% |
  | O2 same, translated | same | same ± 0.3 | 94.8% / 95.3% / 54.3% |

  - **(a) Translated windows: not adopted.** Ortholog first +0.2 points (CI +0.0 to +0.5; rule ≥ +3). Expected in hindsight: codon
    positions 1 and 2 are fixed by the amino acid for 17 of 20, so the stored 27 numbers already are almost exactly the protein's own.
    Only Leu, Arg and Ser differ.
  - **(b) Every ORF at every start: accurate, too large.**
    - In bacteria and phages, own gene first is unchanged with 29× more entries: the decoys don't outrank real genes.
    - Ortholog first *rises* by 4.6 points (bacteria) and about 6 (phages). An ortholog's other starts absorb N-terminal differences
      between the two genomes' genes, the start problem of `gene_finding_check.cs` seen from the annotated side.
    - It fails the storage condition (≤ 10× today's rows): about 30× rows and bytes, and about 30× the rows a search reads. Extrapolated,
      the catalogue would be about 280 GB against 9.3 GB.
    - Eukaryotes: only intronless genes (S. pombe unspliced 168 / 172 first, spliced 5 / 128; Cryptococcus 3.7%), as expected.
    - *Where the 29× comes from* (2026-12-15, a count on E. coli K-12 MG1655, same rule, 129,425 entries; scratch script, not kept).
      It's two factors multiplied together: about 5× from frames and about 5.5× from starts.
      - *ORFs:* 23,346 stop-to-stop ORFs of ≥ 50 aa across the 6 frames, against about 4,300 genes. 15,693 of them are 50–99 aa,
        mostly in the wrong frame or on the wrong strand, and they average 1.9 starts each.
      - *Starts:* ATG, GTG and TTG are 3 of the 64 codons, so a real gene has an in-frame start about every 21 codons. Starts per ORF
        rise with length: 5.2 at 100–199 aa, 23 at 300–499 aa and 42 at ≥ 500 aa. The 2,148 ORFs of ≥ 300 aa, mostly real genes,
        give 61,192 entries alone.
      - *Windows:* 645,576 at every start against 116,613 for each ORF's longest form. Size per entry stays about 130 bytes, so bytes
        follow the entry count.
- **Near starts recover most of the every-start gain; cutting the query recovers enough of it with no storage** (2026-12-15,
  `translation_layer_check.cs --near-starts`, card approved the same day; no CSV kept).
  - *Sets:* the same E. coli set and 10 tailed-phage genus pairs; the first 3 pairs are the earlier run's.
  - *Arms:*
    - N*k*: annotated genes plus their *k* nearest in-frame ATG/GTG/TTG, upstream back to the previous stop, downstream keeping ≥ 50 aa.
    - Q*k*: the annotated layer, with the query also searched cut at its first *k* inner Met. Each cut keeps its own candidate rule,
      and a gene scores its best over the cuts.
  - *Rules fixed before the run:*
    - stop if no *k* ≤ 3 gains ≥ 3 points in both kinds, or own gene first drops more than 0.5;
    - build Q instead if a Q arm reaches ⅔ of the best N arm's gain.

  | Arm | Rows × today | Own first, bacteria / phages | Ortholog first, bacteria (861) | Phages (498) |
  |---|---|---|---|---|
  | A1 annotated (today) | 1.00 | 98.3% / 100% | 90.4% | 90.2% |
  | N1 | 1.97 / 1.89 | same | +1.6 (CI +0.8 to +2.6) | +2.8 (+1.4 to +4.2) |
  | N2 | 2.91 / 2.67 | same | +3.0 (+2.0 to +4.2) | +3.8 (+2.2 to +5.6) |
  | N3 | 3.80 / 3.35 | same; phages 99.9% | +3.5 (+2.4 to +4.9) | +4.6 (+2.8 to +6.4) |
  | Q1 | 1.00 | same; phages 99.9% | +1.6 (+0.8 to +2.6) | +2.8 (+1.4 to +4.4) |
  | Q2 | 1.00 | same | +2.3 (+1.4 to +3.4) | +3.2 (+1.8 to +4.8) |
  | Q3 | 1.00 | same | +2.4 (+1.5 to +3.5) | +3.2 (+1.8 to +4.8) |
  | O1 every ORF, every start | 29.3 / 19.8 | 98.3% / 99.6% | +4.6 (+3.4 to +6.2) | +6.0 (+3.8 to +8.2) |

  - *Attribution:* of the orthologs every-start ranks first and today's layer doesn't (bacteria 40, phages 32; 0 and 2 the other way),
    the winning start is one of the 3 nearest in 62.5% / 56%, 4th–10th in 32.5% / 37.5%, farther in about 5%. It sits upstream in
    40% / 47%, median 30–34 codons from the annotated start. Annotations of related genomes disagree on starts often and by a lot.
  - *Verdict by the rules:* N2 and N3 pass (+3.0 / +3.8 and +3.5 / +4.6). Q3 reaches ⅔ of N3 in both kinds (2.4 ≥ 2.33; 3.2 ≥ 3.07),
    so **Q is the one to build**: no rows added, 2 cuts give nearly all of it.
  - Q's own gain in bacteria (+2.4) is under the +3 that N needed. Q only helps when the query is longer than its ortholog's
    annotation: a protein can be cut but not extended at its front.
- **Query cuts don't help across genera: stopped** (2026-12-15, gate A of the query-cuts card,
  `ProteinMomentCreditBenchmark.QueryCutConfirmation`, 5.4 min; no CSV kept).
  - *Corpus:* W3b's 64 genomes, one per genus, 304,890 genes. They were downloaded again by `codon_confirm_download.cs` (from 8fdb066,
    reading `gene_profile_codon`), and the files were deleted after the run.
  - *Queries:* 640 test queries, 380 of them with a homolog outside their own genus. 515 have at least one cut; the first cut falls at
    residue 39 (median), 127 at the 90th percentile.
  - *Sanity:* C, the protein alone, gives 66.1% homolog top-1, against W3b's 65.7% on 382 queries.
  - *Result:* the rule needed Q2 ≥ +2 points with the CI above 0.

    | Arm | Homolog top-1 (380) | Exact top-1 (640) |
    |---|---|---|
    | C protein alone | 66.1% | 98.4% |
    | Q1 + 1 cut | +0.8 (CI −1.2 to +2.8) | +0.0 |
    | **Q2 + 2 cuts** | **+0.3 (−2.1 to +2.6): stop** | +0.0 |
    | Q2 with cuts inside the protein's band | −0.5 (−2.7 to +1.5) | +0.0 |

    - By band, Q2 gains +1.5 to +1.9 at 100–499 aa and loses 4.6 at 500+ aa (CI −14.1 to +4.2).
    - By group: bacteria +1.0, archaea −4.5, eukaryotes +6.7 (only 15 queries).
  - *Reading (a hypothesis, not tested):* within a genus, orthologs differ mostly by where their annotation starts, and a cut lines
    the starts up. Across genera, the differences are spread over the whole protein, and the extra forms give unrelated genes more
    chances to outscore the homolog.
  - Gate B (search time) wasn't run: with gate A stopped there's no build to time. Its script was written but deleted unrun.
- **Filtering the every-start layer at ingest: no arm passes; the coding filter and the start score each cost more than they save**
  (2026-12-15, `translation_layer_check.cs --filtered`, card approved the same day, 12 min; no CSV kept). The author's design: enumerate
  every frame and every start in memory while the DNA is there, at ingest or upload, then store only what the filters keep.
  - *Sets:* the near-starts run's, the same 300 queries each. Bacteria 861 ortholog cases, phages 498 (10 pairs).
  - *Models,* each fitted on genomes outside the set it scores: 6 annotated bacteria of other orders (72,394 ORFs) for the E. coli set,
    the other half of the phage pairs for each pair. Z1 = the 27 window means of the ORF's longest form + ln length; C = the DNA start
    region (start codon, Shine-Dalgarno match and spacer, AT around the start, place among the ORF's starts). The coding cut was set to
    keep 99% of the training genomes' annotated stops, which admits 0.98 extra ORFs per gene in bacteria, 1.5 in phages.
  - *Rules fixed before the run:* ≤ 10× A1's rows, own gene first ≥ 95% in both kinds, and ortholog first ≥ A1 − 2 points per kind.

  | Arm | Rows × A1, bacteria / phages | Annotated stops kept | At the annotated start | Own gene first, bacteria / phages | Ortholog first, bacteria | Phages |
  |---|---|---|---|---|---|---|
  | A1 annotated (today) | 1.00 | 100% | 100% | 98.3% / 100% | 90.4% | 90.2% |
  | O1 every ORF, every start | 29.3 / 19.8 | 100% | 100% | 98.3% / 99.6% | +4.6 | +6.0 |
  | L every ORF, longest form | 5.40 / 3.89 | 100% | 60.4% | 85.7% / 84.7% | −8.0 | −7.8 |
  | F coding ORFs, every start | 21.9 / 16.6 | 97.1% | 97.1% | 95.3% / 98.6% | +3.7 | +5.8 |
  | FL coding ORFs, longest form | 2.09 / 2.67 | 97.1% | 58.7% | 83.3% / 84.0% | −8.6 | −7.8 |
  | FC1 coding ORFs, best start | 2.09 / 2.67 | 97.1% | 72.8% | 86.3% / 91.3% | −5.3 | −1.8 |
  | **FC3 coding ORFs, 3 best starts** | **5.36 / 6.36** | 97.1% | 92.0% | **93.3%** / 98.4% | **+2.1** (CI +0.6 to +3.7) | **+4.8** |
  | FC3m the 3 best distinct starts | 5.36 / 6.36 | 97.1% | 91.9% | 93.3% / 98.4% | +2.1 | +4.8 |
  | Fm every start, near-duplicates merged | 21.7 / 16.5 | 97.1% | 97.0% | 95.3% / 98.6% | +3.7 | +5.8 |
  | FS3 3 best starts, C refit per genome | 5.36 / 6.36 | 97.1% | 91.9% | 93.7% / 98.4% | +1.9 | +4.8 |

  - **No arm passes.** The only ones under 10× rows (FC3, FC3m, FS3) give 93.3% own gene first in bacteria, 1.7 points under the rule;
    the ones that keep accuracy (F, Fm) are 16–22× rows. The layer stays stopped.
  - *Where the two filters' cost comes from:*
    - The coding score is the cheaper one: dropping its ORFs loses 2.9% of annotated stops in bacteria, so every F arm's own gene first
      is capped at 97.1%. But it only halves the layer (23,335 ORFs → 9,115), because the entries are concentrated in the long ORFs,
      which are the real genes.
    - The start score is what fails. The annotated start is C's best for 72.8% of bacterial genes and among its 3 best for 92.0%, against
      the 96–98% the near-starts arms held by construction. Those 8% cost 5 points of own gene first, which is check A's
      penalty for a moved start (33–43 points) applied to 8% of genes.
  - *Merging near-duplicate starts does nothing:* 0.7% of F's rows (106,334 → 105,583), far under the 20% rule. Starts that are close
    enough to merge are already few: alternative starts are a median 30 codons apart, and windows are anchored, so even 30 codons move
    every window. It is not adopted.
  - *Refitting the start score on each genome (FS3, the author's addition)* changes nothing against the pooled C: +0.4 points of own gene
    first in bacteria, −0.3 of ortholog first. The refit ran on 2,000–3,000 ORFs of 300+ aa per bacterium; every phage fell back to the
    pooled model (13–22 such ORFs, rule 100), which is why phage arms are identical. Prodigal's 16-point per-genome advantage doesn't
    reproduce here with pseudo-labels, as opposed to its own iterative training.
  - *Reading:* the every-start layer's gain is real but can't be bought cheaply, because the starts that help are not the ones a start
    score can find. What C ranks highly is the start a careful annotator would also pick, which is the one A1 already has; what adds
    ortholog first is the other starts, and keeping only 3 of them discards most.
- **Windows counted back from the stop: free on annotated genes, but recover under half of a moved start's loss** (2026-12-15,
  `translation_layer_check.cs --stop-anchor`, the control of the stop-anchoring card; no CSV kept).
  - *The idea:* genes of ≥ 500 aa get fixed 333-base windows from the start, so a moved start shifts every window. Counted back from
    the stop (the head dropped in place of the tail, the window ending at the stop first, query and stored alike), every start of an
    ORF would share one grid. Under 500 aa the 5 windows span the whole gene and nothing changes, so only long genes are queried.
  - *Sets:* the near-starts corpus. Queries: every annotated gene of ≥ 500 aa of each set's first genome: 572 in E. coli (1,826
    ortholog cases), 69 in the 10 phage pairs (62).
  - *Arms:* A1 today; A1s stop-anchored; M1 every gene (pool and target) moved to its nearest alternative start, start-anchored;
    M1s the same, stop-anchored.
  - *Rules fixed before the run:* A1s losing > 2 points of own gene first or ortholog first in either kind → stop-anchoring is dead;
    if it passes but M1s recovers under half of M1's own-gene-first loss in bacteria → it buys nothing, closed too.

  | Arm | Own gene first, bacteria / phages | Ortholog first, bacteria | Phages |
  |---|---|---|---|
  | A1 start-anchored (today) | 100% / 100% | 92.3% | 93.5% |
  | A1s stop-anchored | 100% / 100% | **94.2%** (+1.9, CI +0.9 to +2.9) | 95.2% (+1.6, CI −4.8 to +6.5) |
  | M1 moved start, start-anchored | 89.5% / 87.0% | 80.9% | 87.1% |
  | M1s moved start, stop-anchored | 93.7% / 89.9% | 87.7% | 87.1% |

  - **The control passes:** stop-anchoring costs nothing on annotated genes, and in bacteria it *gains* 1.9 points of ortholog first
    on long genes. Orthologs' annotations disagree on the start (the near-starts attribution: median 30 codons), and lining up their
    stops absorbs that. Phages agree but with only 62 cases.
  - **The benefit rule fails, so the card closes:** M1s recovers 4.2 of M1's 10.5-point own-gene-first loss in bacteria (40%, rule
    50%; CI of the recovery +2.6 to +5.9). It recovers more of ortholog first, 6.8 of 11.4 (60%), but the rule was set on own gene
    first.
  - *Why it doesn't recover more (a hypothesis, not tested):* a moved start can carry a gene across 500 aa. Then it changes window rule
    and leaves the long candidates altogether, which no anchoring can fix; the ±10% length band does the same to short genes. Both
    are rules of the search, not of the windows.
  - *For the annotated layer itself:* +1.9 points on genes of ≥ 500 aa is about 13% of genes (572 of 4,271 in E. coli), so about
    +0.3 points of ortholog first overall. It would mean re-encoding the 66.5 M gene rows from re-downloaded genomes. Recorded under
    Open work, not proposed.
- **A moved start is lost to the length rules, not to the windows** (2026-12-15, `translation_layer_check.cs --miss-causes`; no CSV
  kept). Every miss of the stop-anchor arms classified, on the 300 seeded queries plus every gene of ≥ 500 aa (bacteria 839 queries,
  2,585 ortholog cases; phages 733, 498). A diagnostic recomputing "first" had to agree with the ranking exactly, and did.
  - *Rule fixed before the run,* on M1's own-gene misses (today's windows, every gene at its nearest alternative start), all kinds:
    under half "not a candidate" → the line stays closed; half or more → a start-tolerant length rule gets a card.
  - **341 of 372 misses (91.7%) weren't candidates at all.** The windows were never compared.

  | M1, own gene first, all kinds | Queries | First | Outscored or tied | Outside ±10% | Crossed 500 aa |
  |---|---|---|---|---|---|
  | 50–99 aa | 296 | 59.5% | 0.3% | **40.2%** | – |
  | 100–199 aa | 323 | 60.7% | 0.3% | **39.0%** | – |
  | 200–499 aa | 312 | 82.1% | 0.9% | **17.0%** | – |
  | ≥ 500 aa | 641 | 89.2% | 4.1% | – | **6.7%** |
  | all | 1,572 | 76.3% | 2.0% | 19.0% | 2.7% |

  - A moved gene outside the band differs from the query by a median 19% of its length (90th percentile 38%).
  - *With stop-anchored windows (M1s)* the ≥ 500 aa "outscored" misses go from 4.1% to 0.0%: every remaining long-gene miss is a crossing
    of 500 aa. So for long genes, stop-anchoring fixes the windows completely, and the 500-aa switch is all that's left.
  - **Correction:** check A's worst band (50–99 aa: 36.5% / 38.4% right gene first with the next start) was read as proportional windows
    failing. It is almost all the ±10% band. When a moved short gene is still a candidate, it is still found first.
  - *Today's annotated layer has the same problem with orthologs:* 70% of A1's ortholog misses aren't candidates (3.5% of cases outside
    the band, 2.4% crossed 500 aa, against 2.4% outscored). Related genomes annotate different starts, so their proteins differ in
    length. Up to 5.9 points of ortholog first sit behind the length rules, as an upper bound: a candidate isn't automatically first.
- **A wider length band: free for today's search (+1.5 points of ortholog first at ±20%), not enough for moved starts** (2026-12-15,
  `translation_layer_check.cs --bands`, step 1 of the start-tolerant length rule card; no CSV kept).
  - *Setup:* the band for queries under 500 aa at ±10% (today), ±20%, ±30%, ±40%, on today's layer (A1), every gene at its nearest
    alternative start (M1) and the filtered layers (FL, FC1, FC3, models as in `--filtered`). The 300 seeded queries; the ±10% arms
    reproduce the earlier runs exactly (A1 98.3% / 90.4%, FC3 93.3% / 92.5%), and the scorer check gives 0.
  - *Rules fixed before the run:* (1) a band losing > 0.5 points of own gene first or any ortholog first on A1 is out; (2) the best
    surviving band must win back ≥ half of M1's band misses; (3) > half of the moved genes newly admitted at ±20% outscored → step 2
    (fixed stop-anchored windows); (4) > 4× today's rows read → a decision.

  | Today's layer (A1) | Own gene first | Ortholog first, bacteria | Phages | All | Rows read per short query |
  |---|---|---|---|---|---|
  | ±10% (today) | 99.5% | 90.4% | 90.2% | 90.3% | 1.00× |
  | **±20%** | 99.5% | **+1.0** (CI +0.5 to +1.9) | **+2.4** (+1.2 to +3.8) | **+1.5** (+1.0 to +2.2) | 1.97× |
  | ±30% | 99.5% | +0.8 | +3.0 | +1.6 | 2.93× |
  | ±40% | 99.5% | +0.7 | +3.0 | +1.5 | 3.86× |

  | Moved starts (M1), own gene first, all | ±10% | ±20% | ±30% | ±40% |
  |---|---|---|---|---|
  | First | 69.5% | 80.1% | **81.5%** | 80.3% |
  | Outscored or tied | 0.8% | 6.0% | 11.8% | 16.5% |
  | Outside the band | 28.8% | 13.1% | 5.8% | 2.3% |
  | Of the newly admitted: first / outscored | – | 69% / 31% | 53% / 47% | 43% / 57% |

  - **(1) Every band survives on today's layer:** no own-gene loss, and ortholog first *rises*. ±20% takes most of it (+1.5 points)
    at 2× the rows read; ±30% and ±40% add nothing more.
  - **(2) The band alone doesn't fix moved starts:** the best band (±30%) wins back 42% of M1's band misses (rule 50%).
  - **(3) Windows hold at ±20%** (31% of the newly admitted outscored, rule 50%), so step 2 isn't triggered by its rule. But they
    degrade with the length difference: 47% at ±30%, 57% at ±40%. Proportional windows are what caps the band beyond ±20%, as the
    geometry said (a 19% length difference shifts the first boundary by about a window).
  - **(4)** ±20% reads 1.97× today's rows, ±30% 2.93×: under the 4× line.
  - *Filtered layers:* FC3 reaches 94.0% own gene first in bacteria at ±30% (rule 95%), 98.5% in phages; FL at ±40% 85.3% / 91.5%.
    No translation-layer arm passes with a wider band either.
  - *Caveat:* these orthologs are close relatives (≥ 30% shared 5-mers: Enterobacteriaceae, phages within a genus). Gate A showed
    distant homologs behaving differently, so a production change needs W3b's cross-genus corpus first. It was run the same day and
    the band **hurts** there (next entry).
- **Across genera a wider length band loses homologs: ±10% stays** (2026-12-15, `ProteinMomentCreditBenchmark.BandConfirmation`,
  14.8 min; no CSV kept). W3b's 64 genomes (one per genus, 304,890 genes) were downloaded again by `codon_confirm_download.cs` (from
  8fdb066, reading `gene_profile_codon`); the files and the script were deleted after the run.
  - *Setup:* the stored 27 at ±10%, ±20%, ±30%, ±40% for queries under 500 aa; 640 test queries, own genus removed. Reachability fixed
    once for every arm (a homolog among any band's prefiltered candidates or any arm's best): 424 queries, 47 of them reachable only
    through a wider band, so a homolog only a wider band reaches is a miss at ±10%.
  - *Sanity:* ±10% on the old denominator gives 66.6% of 377 reachable, the same 251 hits as gate A's C (66.1% of 380, whose key also
    held its cut arms' picks).
  - *Rule fixed before the run:* the best of ±20% / ±30% gains ≥ 1 point of homolog top-1 with the genome-bootstrap CI above 0, exact
    top-1 losing ≤ 0.5 point overall and in every band → a build card; CI including 0 → stop.

  | Band | Homolog top-1 (424) | vs ±10% | Exact top-1 (640) |
  |---|---|---|---|
  | ±10% (today) | 59.2% | – | 98.4% |
  | ±20% | 56.8% | **−2.4** (CI −4.6 to +0.0) | 98.4% |
  | ±30% | 53.3% | −5.9 (−8.4 to −3.5) | 98.4% |
  | ±40% | 52.1% | −7.1 (−10.0 to −4.4) | 98.4% |

  - **Stop.** Every wider band loses homologs, in every group (bacteria −1.8 at ±20%, archaea −4.2, eukaryotes −4.8 on 21 queries) and
    in every band from 100 aa (−2.4 to −4.3 at ±20%, −6 to −11 at ±30%). Exact top-1 doesn't move: the query's own gene still wins.
  - *Reading:* the same split as query cuts. Close relatives differ mostly by where their annotation puts the start, so a looser
    length rule finds them; distant homologs are weakly similar, so every extra candidate is another chance for an unrelated gene to
    outscore them. The ±10% band works as a filter for distant homology, not only as a speed rule.
  - The 47 homologs only a wider band can reach are mostly lost anyway: the wider bands also admit their competitors.
- **Amino-acid groups beside the 27 find distant homologs better: +5.1 points across genera** (2026-12-16,
  `ProteinMomentCreditBenchmark.AminoGroupConfirmation`, the author's idea, 9.5 min; no CSV kept). Same 64 genomes, downloaded again
  the same way; the files and the script were deleted after the run. ±10% band, 640 test queries, own genus removed.
  - *Arms:*
    - C: the stored 27.
    - CM: C with the query's first residue M, as a protein database gives it.
    - S: the first codon left out of both sides' windows, with the same window cut.
    - R5: per window P0–P2 of the shares of 5 groups, LVIMC / AGSTP / FYW / EDNQ / KRH, from the protein on both sides. These are
      Murphy, Wallqvist & Levy's 4-letter alphabet (Protein Eng 2000, 13:149) with its charged-polar group split in two, as their
      8-letter alphabet splits it. A 5-letter Murphy alphabet isn't in the sources checked (Biopython lists 4, 8, 10 and 15).
    - C+R5: one weighted Euclidean distance over the 27 + 15.
    - R5-M: each residue spread over the groups by BLOSUM62 (NCBI's matrix), weighted by the training half's amino-acid composition.
  - Weights are 1 / variance on the training half for every arm.
  - *Sanity:* C makes the same 251 hits as gate A and BandConfirmation. Its denominator is 396 here because the key holds every arm's
    picks.
  - *Rules fixed before the run:*
    - go (a build card) if the best of R5, C+R5 and R5-M gains ≥ 2 points of homolog top-1 against C with the CI above 0, losing
      ≤ 0.5 point of exact top-1;
    - S adopted only at ≥ +0.5 against CM with its CI above 0.

  | Arm | Homolog top-1 (396) | vs C | Exact top-1 (640) |
  |---|---|---|---|
  | C (today) | 63.4% | – | 98.4% |
  | CM, query starting with M | 63.4% | +0.0 | 98.4% |
  | S, first codon left out | 63.1% | −0.3 (CI −0.8 to +0.0) | 98.4% |
  | R5 groups alone | 56.8% | −6.6 (−10.3 to −3.1) | 98.4% |
  | **C+R5** | **68.4%** | **+5.1 (+2.1 to +8.1)** | 98.4% |
  | R5-M groups, BLOSUM62-spread | 60.6% | −2.8 (−7.3 to +1.3) | 98.4% |

  - **C+R5: go, by the rule.** By band: 50–99 aa +2.9, 100–166 aa +0.0, 167–332 aa +2.8, 333–499 aa +4.6, **500+ aa +13.9** (CI +5.7 to
    +23.2, 79 queries). By group: bacteria +6.4 (+3.6 to +9.6, 312 queries), archaea +0.0 (68), eukaryotes +0.0 (16).
  - **The start codon: S not adopted.** The query's M at a GTG/TTG start changes no hit (CM = C exactly), so the mismatch costs
    nothing, and leaving the first codon out costs 0.3.
  - The groups alone are worse than the 27, and the BLOSUM62 spread is worse than hard groups. What helps is the groups *beside*
    the 27.
  - *Not yet known:* whether this is new information or a re-weighting. Hard group shares are nearly a linear function of the 27's
    pair terms (positions 1 and 2 fix the amino acid except for Leu, Ser and Arg). But the stored pair terms are window means only,
    so the groups' trends and curvatures (P1, P2) are not in the 27.
  - *The control: the gain needs storage* (2026-12-16, `AminoGroupStorageControl`, 13.8 min with the same download, deleted after).
    - C+D5 rebuilds each window's group means from its 27: the 16 position-1/position-2 base-pair frequencies are exact, from the
      orthogonal (1, x, y, z) base vectors, and each pair is shared among the groups by its codons. That makes it a re-weighting of the
      stored numbers. On training genes it is within 0.022 of the protein's means on average (99th percentile 0.10).
    - Rule fixed before the run: C+R5 must reproduce ≥ +2, else stop; a no-storage arm at ≥ ⅔ of C+R5's gain would be built instead.

    | Arm | Homolog top-1 (391) | vs C | 500+ aa (75) | Exact top-1 |
    |---|---|---|---|---|
    | C (same 251 hits) | 64.2% | – | 73.3% | 98.4% |
    | C+R5 | 69.3% | **+5.1** (CI +2.1 to +8.2) | **+14.7** (+6.2 to +24.3) | 98.4% |
    | C+R5 means only, from the protein | 68.0% | +3.8 (+1.2 to +6.3) | +4.0 | 98.4% |
    | C+D5, means rebuilt from the 27 (no storage) | 65.7% | +1.5 (−1.0 to +4.3) | +2.7 | 98.4% |
    | C+D5q, rebuilt on the stored side, protein on the query side | 65.7% | +1.5 (−1.2 to +4.3) | +5.3 | 98.1% |

    - **The rule says store all 15**: the better no-storage arm reaches 1.5 of the ⅔ × 5.1 = 3.4 needed.
    - Two parts are new information:
      - the exact amino acids behind TT, TG and AG (Phe/Leu, Cys/Trp, Ser/Arg): +3.8 for the protein's means against +1.5 rebuilt;
      - the groups' trends and curvatures, which add 1.3 points overall and 10.7 at 500+ aa (CI −22.5 to −1.3 for means only against
        all 15).
    - Bacteria hold the gain (+6.5, CI +3.6 to +9.7, 308 queries). Archaea are +0.0 (67 queries), and eukaryotes are 16 queries.
  - *Which numbers can go* (2026-12-16, `AminoGroupLayout`, 13.1 min; same download, since kept in `data/genomes/confirm64/`).
    - A number left out gets weight 0, as in W3c. R4 is R5 without the KRH share in each moment: the shares sum to 1, so it carries
      the same information.
    - Rules fixed before the run:
      - the 30-number layout if it keeps ≥ 90% of C+R5's gain (≥ +4.6) and loses ≤ 0.5 point of exact top-1;
      - otherwise the passing arm with the fewest numbers;
      - otherwise all 15.

    | Arm | Numbers | Homolog top-1 (393) | vs C | vs C+R5 | 500+ aa vs C+R5 | Exact |
    |---|---|---|---|---|---|---|
    | C (251 hits) | 27 | 63.9% | – | | | 98.4% |
    | C+R5 | 42 | 69.0% | +5.1 (+2.1 to +8.1) | – | – | 98.4% |
    | C+R4 | 39 | 68.2% | +4.3 | −0.8 | −5.2 | 98.4% |
    | C+R4 − position-1 means | 36 | 67.2% | +3.3 | −1.8 | +0.0 | 98.4% |
    | **C+R4 − position-1 curvatures** | **36** | **69.7%** | **+5.9 (+2.8 to +8.9)** | +0.8 | −3.9 | 98.3% |
    | C+R4 − position-2 curvatures | 36 | 68.4% | +4.6 | −0.5 | −7.8 (−15.4 to −2.4) | 98.4% |
    | C+R4 − all three | 30 | 67.4% | +3.6 (+0.0 to +7.0) | −1.5 | −2.6 | 98.3% |

    - **By the rule, the layout is C+R4 without position 1's curvatures: 36 numbers.** The 30-number layout fails (+3.6 < +4.6).
    - The ranking among the 36-number arms is within noise: their differences against C+R5 have CIs of about ±3 points.
    - Dropping one share costs 0.8 (5.2 at 500+ aa), although it carries the same information. Leaving a share out changes the
      metric, because each share is weighted on its own.
    - Position 2's curvatures matter on long genes once the groups are in (−7.8 at 500+ aa). W3c found them dispensable without
      the groups.
  - *Interaction arms* (same run; the interaction card's rule: ≥ +2 over C+R5 with the CI above 0):
    - Cys as its own group: +0.5 (CI −1.0 to +2.1). Dropped.
    - Charge split, D/E against N/Q: +0.8 (−1.4 to +2.9). Dropped.
  - **Helix and strand periodicity: kept** (2026-12-16, `AminoHelixPeriod`, 10.8 min, same corpus).
    - H adds 2 numbers per window. Each residue gets the hydrophobic moment of the 11 residues centred on it, at 100° per residue
      (α-helix) and 180° (β-strand), with Kyte–Doolittle values minus the segment's mean so composition is left out. Each window
      then averages its residues' moments.
    - On training genes the mean moment is 0.87 at the helix angle and 0.71 at the strand angle.
    - Rule fixed before: ≥ +2 points over C+R5 with the CI above 0 and ≤ 0.5 point of exact top-1 lost.

    | Arm | Homolog top-1 (390) | vs C | vs C+R5 | Exact |
    |---|---|---|---|---|
    | C (251 hits) | 64.4% | – | | 98.4% |
    | C+R5 | 69.5% | +5.1 | – | 98.4% |
    | **C+R5+H** | **72.1%** | **+7.7 (+4.5 to +11.2)** | **+2.6 (+0.8 to +4.2)** | 98.4% |

    - H gains at 100–499 aa: +3.1, +3.7 and +3.7 over C+R5. It gains nothing at 50–99 aa or at 500+ aa, where C+R5 is already
      89%. By group: bacteria +2.0 (+0.3 to +3.6), archaea +5.9 (+1.4 to +10.9).
    - It is the first fold-level signal in the gene profile: how regularly hydrophobic residues repeat, which composition can't show.
  - *Caveat for all three runs:* every arm was scored on the same 64 genomes' test half. The rules were fixed beforehand, but picking
    the best of several arms on one test set flatters it. The combined layout (36 + 2) hasn't been run as one arm.
  - **Confirmed on 64 new genomes; the pick of 36 was the noise the caveat warned of** (2026-12-16, `LayoutConfirmation`, 16.7 min
    on `data/genomes/confirm64b`, then 15.8 min again on `confirm64`).
    - `confirm64b`: seed 20261216, confirm64's genera excluded, 261,928 genes; C makes 286 hits of 417.
    - L38 = the 27 without position 1's curvatures, + R4 + H.
    - The rule, judged on confirm64b: L38 ≥ +3 over C with the CI above 0, exact top-1 losing ≤ 0.5. Group drops from L38 had to cost
      ≤ 0.5 point on both sets.

    | Arm | Numbers | confirm64b: vs C | vs L38 | confirm64: vs C | vs L38 |
    |---|---|---|---|---|---|
    | L38 | 38 | **+4.8 (+1.7 to +7.9): go** | – | +4.7 (+1.7 to +7.8) | – |
    | L41 = L38 + position-1 curvatures | 41 | **+5.8 (+2.5 to +9.5)** | +1.0 | **+7.4 (+5.0 to +10.0)** | +2.7 (+0.0 to +5.3) |
    | C+R5+H | 44 | +5.8 | +1.0 | +7.4 | +2.7 |

    - Exact top-1 is unchanged on confirm64b (99.4%); on confirm64 L38 loses 0.2 and L41 nothing.
    - **Position 1's curvatures come back.** L41 beats L38 on both sets, and at 500+ aa by +4.5 and +7.0 (CI +2.4 to +11.9). W3c had
      called them dispensable, and the layout check picked their removal on one test half. L41 equals C+R5+H on both sets, so the
      fifth share adds nothing once the curvatures are in.
    - *Leaving out one group from L38* (vs L38; confirm64b / confirm64):

      | Group | Numbers | confirm64b | confirm64 | Rule |
      |---|---|---|---|---|
      | position-1 means | 3 | −1.0 | +1.5 | keep |
      | position-1 trends | 3 | −1.0 | −0.2 | keep |
      | position-2 means | 3 | −1.0 | −1.5 | keep |
      | position-2 trends | 3 | +0.0 | +0.2 | droppable on both |
      | position-2 curvatures | 3 | +0.5 | +1.5 | droppable on both |
      | **pairs** | 9 | **−3.8 (−5.7 to −1.9)** | **−5.9 (−8.6 to −3.4)** | keep: the most needed |
      | share means | 4 | −2.2 | −2.2 (−4.4 to −0.2) | keep |
      | share trends | 4 | −0.5 | −0.5 | droppable on both, at the limit |
      | share curvatures | 4 | +0.0 | −0.2 | droppable on both |
      | H helix | 1 | −0.2 | +0.2 | droppable on both |
      | H strand | 1 | −1.9 (−3.9 to +0.0) | +1.0 | keep |
      | every z term | 10 | −1.7 | +1.7 | keep |

    - *Per number,* the margin under L38: the weighted squared window difference to the best non-homolog minus that to the best
      homolog, so positive means the number pushes the homolog ahead. 385 / 362 queries.
      - Clearly positive on both sets: p1 mean x (0.25 / 0.23), p2 means x and y (0.30, 0.21 / 0.10, 0.14), most pairs (x1·x2,
        x1·z2, y1·x2, y1·y2, y1·z2: 0.13–0.24 / 0.11–0.18), the FYW share mean (**0.38 / 0.24**, the largest), the LVIMC share
        mean (0.28 / 0.12), the FYW curvature (0.32 / 0.14), and H helix and strand (0.37, 0.25 / 0.12, 0.16).
      - Near 0 or negative on at least one set: p1 mean z (0.03 / −0.02), p1 trend z (0.08 / −0.01), p2 trend z (0.08 / −0.10),
        p2 curvature z (0.00 / −0.09), z1·x2 and z1·y2 (−0.05, −0.01 on confirm64), the AGSTP trend (0.11 / −0.24) and
        curvature, and the EDNQ trend.
      - Margins are smaller on confirm64, the harder set (C 62.0% against 68.6%).
    - *Reading:*
      - Every single-group difference above is within about ±2 points, noise for one group at a time. Only the pairs and the share
        means are clearly needed.
      - Correlated groups stand in for each other: H helix tops the per-number margins on confirm64b, yet leaving it out costs 0.2,
        because H strand carries much of the same signal. So drops that pass one at a time can fail together.
      - The z axis (strong/weak) is the weakest throughout, as in W3c. Its moments, not its pairs, are the candidates.
      - Both sets have now been used for choosing, so a reduced layout needs a third, unseen set to confirm.
  - **Nothing can leave L41 together: L41 is the layout** (2026-12-16, `JointDrop`, 27.4 min over three sets).
    - The third set is `data/genomes/confirm64c`: seed 20261217, the 128 genera of the two earlier sets excluded, 280,470 genes; C
      makes 263 hits of 410.
    - Rule fixed before the run:
      - on confirm64 + confirm64b pooled, pick the arm with the fewest numbers within 1 point of L41;
      - on confirm64c it must stay within 1 point of L41, beat C by ≥ 3 with the CI above 0, and lose ≤ 0.5 of exact top-1;
      - otherwise build L41.

    | Arm | Numbers | Pooled (two seen sets): vs L41 | confirm64c (unseen): vs L41 | confirm64c: vs C |
    |---|---|---|---|---|
    | **L41** | 41 | – | – | **+8.3 (+5.4 to +11.3)** |
    | L35: − position-2 trends and curvatures | 35 | −0.7 (−2.6 to +1.0): picked | **−1.5** (−4.1 to +1.0): fails | +6.8 |
    | L33: − share trends and curvatures | 33 | −1.7 | −2.0 | +6.3 |
    | L31: − both position-2 shapes and the share curvatures | 31 | −1.7 | −2.2 | +6.1 |
    | L26: − all five groups | 26 | **−7.8** (−10.5 to −5.0) | **−10.0** (−14.0 to −6.4) | −1.7 |

    - **Build L41.**
    - L41 over C on each set: confirm64 +7.5 (+5.1 to +10.1), confirm64b +5.8 (+2.6 to +9.6), confirm64c **+8.3**. Exact top-1 is
      unchanged on all three.
    - On the unseen set: 500+ aa +11.6 (+4.5 to +18.9), bacteria +8.1, archaea +12.5 (64 queries). Eukaryotes have too few queries to
      judge (13 to 17 per set).
    - Every reduced arm loses most at 500+ aa: L35 −4.7, L33 −8.1, L31 −7.0 on the unseen set. So the shape numbers (trends and
      curvatures) of position 2 and of the shares matter on long genes. The one-group-at-a-time drops couldn't show that.
    - L26 falls below today's 27. Groups that were each droppable alone stand in for one another; removing all five removes the
      shape information they share.
- **A profile of the protein's physicochemical properties loses to the 27: L41 stands** (2026-12-16,
  `ProteinMomentCreditBenchmark.AminoPropertyProfile`, the author's idea, 44 min on the kept `confirm64`, `confirm64b`, `confirm64c`
  pooled; no CSV kept).
  - *The profile:* the four forces that hold a fold, per residue:
    - hydropathy (Kyte–Doolittle);
    - side-chain hydrogen-bond roles, 0–2 (IMGT's classes, Pommié et al. 2004: donor RKW, acceptor DE, both NQHSTY);
    - charge, +1 RHK / −1 DE (IMGT);
    - Cys, for disulfide bridges.
  - Per window P0–P2 of each, on the 27's windows (P12), plus L41's helix/strand moments (P14). Weights are 1 / variance on the
    training half; a number left out gets weight 0.
  - Rules fixed before the run: P14 replaces the 27 only if it reaches C (CI low ≥ −1 point, exact loss ≤ 0.5); C+P14 (41 numbers,
    L41's size) replaces L41's shares only at ≥ +2 points over L41 with the CI above 0.

  | Arm | Numbers | Homolog top-1 (1,229) | vs C | vs L41 | Exact top-1 (1,920) |
  |---|---|---|---|---|---|
  | C, the 27 | 27 | 65.1% | – | | 99.0% |
  | L41 | 41 | 72.3% | +7.2 (+5.4 to +9.0) | – | 99.0% |
  | C+P14 | 41 | 70.3% | +5.2 | **−2.0 (−3.7 to −0.2)** | 99.0% |
  | P14 | 14 | 56.2% | **−8.9 (−11.4 to −6.5)** | −16.0 | 99.0% |
  | P12 | 12 | 52.0% | −13.1 | −20.3 | 99.0% |

  - **Both rules: no.** The property profile is smaller but loses 8.9 points of homolog top-1 to the 27, in every length band
    (50–99 aa 63 against 72%, 500+ aa 61 against 67%). Beside the 27 it does 2.0 points worse than the hard groups.
  - It finds the query's own gene as well as the 27 does (99.0%). What it loses is distant homologs: 4 numbers per residue can't
    tell apart the amino acids a codon profile keeps apart.
  - *Which properties matter* (leaving one out of P14 / that property alone, against P14):

    | Property | Leave out | Alone (3 numbers) |
    |---|---|---|
    | charge | **−9.0** (−11.3 to −6.7) | 20.8% |
    | hydropathy | **−6.4** (−8.1 to −4.9) | 26.4% |
    | Cys | −1.7 (−3.5 to +0.1) | 10.4% (exact top-1 63%) |
    | hydrogen bonds | −1.5 (−3.1 to +0.2) | 13.7% |

    - Charge and hydropathy carry the profile. Cys and hydrogen bonds add little (CIs reach 0); hydrogen-bond roles mostly
      repeat polarity, which hydropathy and charge already give.
    - No single property works alone (10–26%). So the new profile would need at least charge and hydropathy, and still trails the 27.
  - Fits the earlier results: translated windows changed nothing (+0.2), the 5 groups alone lost 6.6, and here continuous scales alone
    lose 8.9. The 27's pair terms already separate most amino acids. Properties help only beside them, and hard groups help more.
    Don't retry a property-only gene profile without a new idea.
  - **The library's int8 L41 keeps the gain** (2026-12-16, build phase 1, `LibraryLayout`, 9.4 min on confirm64c).
    - `ZCurveResidueProfile` stores the 27 exactly as the codon profile does (same constants, same bytes), then the 14 residue numbers.
      Their Scale and Mean are provisional, fitted on confirm64's 1,480,391 windows; at the shared Step 0.08–0.36% of them clip.
    - 0 genes with a different window count from the harness.
    - Rule fixed before the run: int8 L41 ≥ +3 over int8 C with the CI above 0, exact top-1 losing ≤ 0.5, and within 1 point of L41
      in double.

    | Arm | Homolog top-1 (401) | vs C int8 | Exact |
    |---|---|---|---|
    | C, double, 1/variance weights | 65.6% | | 99.1% |
    | L41, double | 74.1% | | 99.1% |
    | C int8 (`ZCurveCodonProfile`) | 65.8% | – | 99.1% |
    | **L41 int8 (`ZCurveResidueProfile`)** | **73.8%** | **+8.0 (+5.4 to +10.8)** | 99.1% |

    - **The encoding holds:** −0.2 points against double (CI −1.3 to +0.8).
    - By band, against C int8: 100–166 aa +8.0, 167–332 aa +8.8, 333–499 aa +8.7, 500+ aa +8.6 (double +12.3 there, so int8 leaves
      2.4 at 500+ aa, within noise), 50–99 aa +2.5. Archaea +12.9, bacteria +7.4.
    - Library tests: `ZCurveResidueProfileTests` 11/11 (a direct count of each window, the first 27 equal to the codon profile's
      bytes, the AVX2 scorer bit-identical to integer arithmetic), and `ZCurveCodonProfileTests` 13/13 unchanged.
  - **Four bits are enough for L41: 20.5 bytes per window, less than today's 27** (2026-12-16, `BitDepth`, 33.4 min on confirm64b and
    confirm64c, alongside another session's test).
    - *Why bytes:* the gene layer is about 9 GB, nearly all window bytes (345 M windows × 27 B). A search reads 1.1 GB (bucket 0,
      500+ aa) to 1.6 GB (three short-length buckets), and that read was 74–92% of its time.
    - *Method:* whitened and centred with `ZCurveResidueProfile`'s constants, then rounded per arm. Rule fixed before the run: the
      fewest bytes within 0.5 point of L41 int8 in homolog and exact top-1 on both sets.

    | Arm | Bytes per window | Homolog vs L41 int8 (b; c) | vs today's C int8 (b; c) |
    |---|---|---|---|
    | L41 int8 | 41 | – | +6.5; +7.9 |
    | L41 int6 (clip 4.25 sd) | 30.75 | +0.2; +0.0 | +6.8; +7.9 |
    | L41 int5 | 25.6 | −1.0; −0.5 | +5.6; +7.4 |
    | L41 int4 wide (clip 4.25 sd) | 20.5 | −1.7; −0.7 | +4.8; +7.1 |
    | **L41 int4 tight (step 0.36, clip 2.52 sd)** | **20.5** | **+1.2; −0.5** | **+7.7; +7.4** |
    | 27 int8 + 14 int4 tight | 34 | +1.0; +0.2 | +7.5; +8.1 |
    | C int4 tight (today's 27 at 4 bits) | 13.5 | −7.0; −8.6 | −0.5; −0.7 |

    - **Rule: L41 int4 tight.** Its −0.5 on confirm64c is exactly at the limit. Exact top-1 is unchanged on both sets. At 500+ aa:
      +2.4 and +0.0 against L41 int8.
    - 2.6–2.8% of int4-tight values sit at the top level (±7).
    - The tight step beats the wide one at the same bytes. A normal number is best served by finer steps that clip its tails.
    - Today's 27 alone also survive 4 bits (−0.5 / −0.7 against int8, CIs include 0).
    - *What it means if built:* about 7.1 GB for the layer, against 9.3 GB today and 14.1 GB for int8 L41. A search reads about 24%
      less than today.
    - *What it costs:* the 27 are no longer byte-identical to the codon layer, so `ToCodonProfile` would carry 4-bit rounding into
      what reads the 27 (gene windows, membrane marks, gene matching). Those consumers need their own check, or the int8 codon table
      kept for them. The 27 int8 + 14 int4 layout (34 B) keeps the 27 exact.
  - **Built at 4 bits, the author's choice (a)** (2026-12-16). `ZCurveResidueProfile` now stores levels −7..7 at step 0.36 as
    nibbles, 21 B per window. The AVX2 scorer unpacks 32 + 16 nibbles and masks past 41, bit-identical to integer arithmetic; tests
    11/11 and 13/13.
    - *Acceptance* (`LibraryLayout` rerun through the library's 4-bit code, 7.6 min, confirm64c): L41 4-bit **+7.5 over C int8 (CI
      +4.7 to +10.6)**, −0.7 against L41 in double (CI −2.7 to +1.3), exact top-1 unchanged. The rule holds; 500+ aa +8.5, bacteria
      +6.7, archaea +12.9.
    - *Speed* (scratch `scorer_speed.cs`, Release, one thread, 2,000 rows of 25 random genes, 20 queries):
      - ScoreRow 34.8 ns per gene-window against the codon layer's 25.6 (1.36×), on 21% fewer row bytes (6.0 against 7.6 MB, gene
        lists included);
      - with reading rows 74–92% of a search, fewer bytes should outweigh the slower scoring. The end-to-end time is phase 4's check.
      - *A 256-bit `DistanceSum`* (2026-12-17, scratch `distance256.cs`, 1 M random windows): one 32-byte load a window, the query
        offset by 8 once per search, 8-bit differences squared with `maddubs`. Integer sums identical to the scalar path on every gene.
        1.2–1.3× faster per window (best times; a noisy machine, rounds varied up to 4×). Square roots 4 at a time were slower
        (0.75–0.94×). With scoring 8–26% of a search, that's 2–5% of a search: not adopted.
  - **The 14's constants fitted on the catalogue** (2026-12-16, build phase 2, `scripts/platform-checks/residue_constants_fit.cs`, in
    memory only).
    - The sample is the codon constants' own (seed 20261125): 300 BV-BRC sources (200 viruses, 94 bacteria, 5 archaea, 1 plasmid) and
      1 NCBI eukaryote; 448,465 genes, 2,181,081 windows.
    - They differ from the provisional confirm64 fit by at most 2.3% in scale and 0.045 sd in mean.
    - At step 0.36, 3.06% of all 41 numbers' values sit at the top level (the 14: 2.4–3.5%; the 27: mean 3.03%).
    - Acceptance rerun (`LibraryLayout`, confirm64c): the same hits as with the provisional constants, +7.5 over C int8 (CI +4.7 to
      +10.5), −0.7 against double. Tests 24/24.
  - **The residue layer on the whole local catalogue: the card's three rules pass** (2026-12-17, build phase 4,
    `scripts/platform-checks/residue_catalogue_check.cs`, no CSV kept).
    - *Pass:* 58,344 records done, 66.5 M genes. The first NCBI run put 17 eukaryotes at `genes_differ`: splice isoforms sharing a
      span got one isoform's sequence each. The rebuild was fixed (span and introns; `IsoformsSharingASpanEachKeepTheirOwnSequence`)
      and `--retry` finished all 17. `verify-genes` covered 1,982,468 rows in both tables: 0 mismatches.
    - *Queries:* `codon_catalogue_check.cs`'s selection (seed 20261105), 301 proteins, 157 with a PGfam, each scored on both layers
      as the API scores it.
    - *Right family first* (the own gene included): 100% on both layers in every band. Rule: no band loses more than 0.5 point.
    - *Genus-removed family top-1:* **73.3% → 77.0%, +3.7 points (CI 0.0 to +7.9, 135 reachable queries)**. Rule: at least +3. It
      passes, but the interval touches 0, and the gain is half the library's +7.5 on confirm64c. By band: +18.2 / +7.1 / +6.7 /
      −3.3 / 0.0, from 11 to 36 queries each.
    - *Right gene first:* 88.0% → 93.4% (+5.3), and +13.3 at 500+ aa (73.3% → 86.7%). Right gene or a stand-in first: 98.7% →
      99.7%. Reported, not gated.
    - *Search time:* median 13.4 s on codon against 10.4 s on residue, **0.78×** (every band 0.61–0.88×). Rule: at most 1.6×. Fewer row
      bytes outweigh the slower scorer, as the phase 1 speed check predicted.
  - **The mixed layout: the 27 exact, only the 14 at 4 bits** (2026-12-17, the author's choice to settle phase 5; `LibraryLayout`
    through the rebuilt library, 11.6 min on confirm64c; no CSV kept). The 27 are now `ZCurveCodonProfile`'s own int8 bytes, byte for
    byte, and the 14 keep step 0.36 at ±7: 34 B a window against 21, ZCGP versions 8 and 9.
    - *Why:* `ToCodonProfile()` becomes a byte copy, so the membrane marks, gene matching and the gene drawing read exactly the numbers
      they read today. `BitDepth` had already measured this layout at +1.0 / +0.2 points of homolog top-1 against int8 throughout.
    - *Acceptance* (phase 1's rule): **+7.5 points over C int8 (CI +4.9 to +10.4)**, exact top-1 unchanged (99.06%), −0.7 against L41
      in double (CI −2.1 to +0.5). All three conditions hold. By band +2.5 / +8.0 / +9.8 / +6.8 / +8.5; archaea +12.9, bacteria +7.0.
    - On this corpus it measures the same as the all-4-bit layout did (+7.5, −0.7 against double), so the exactness of the 27 is bought
      for 13 bytes a window and no accuracy either way.
    - *Cost:* a protein search reads 1.62× the bytes of the 4-bit layout, about 1.26× the codon layer's (extrapolated from phase 4's
      0.78× at 21/27 of its bytes). The author accepted that for the cleaner phase 5, with a faster search to be found another way.
    - *Built on the local catalogue and accepted* (2026-12-18, the author's go; `convert-residue-mixed`, no download: the 27 come from
      the codon rows and the 14 nibbles carry over, which `ResidueConversionTests` asserts equals a build from DNA). 58,344 records in
      721 s, 0 failed; the layer is wholly ZCGP 8 (987,783 rows) and 9 (3,451), 10.4 GB of row bytes against the 4-bit layer's 7.0 GB.
      `cluster-genes` 341 s on codon and 552 s on residue (the table 18 → 12 GB, the conversion's dead tuples reclaimed; the database 35
      → 29 GB), `verify-genes` **1,982,468 rows, 0 mismatches**, the residue protein null (method version 5) 26 buckets in 3.9 min, and
      `check` then reports nothing owed.
    - *The card's stop criteria, measured* (`scripts/platform-checks/residue_catalogue_check.cs`, 161 BV-BRC proteins, the whole local
      catalogue, paired on both layers; no CSV kept). **No stop sign: all three pass.**
      - Right family first: 100.0% in every band on both layers, so the 0.5-point clause is untouched.
      - Median search time **1.20× codon's** (14.6 s against 17.6 s; by band 1.14–1.27×), rule at most 1.6×. The byte-ratio
        extrapolation had said about 1.26×, so the measured cost is a little lower than the one the author accepted.
      - Genus-removed family top-1 **73.7% → 77.4%, +3.8 points (CI +0.9 to +6.7)**, rule at least +3. It also lands within a point of
        the 4-bit layer's 77.0%, the card's other clause.
      - Not gated but worth the note: right gene first 88.4% → 93.7% (+5.3), and right gene or a stand-in first 98.7% → 99.7%.
  - **The whitening earns its place and the catalogue's fit transfers: `Scale` stands** (2026-12-18, `ProteinMomentCreditBenchmark.ResidueWeights`,
    29.7 min over the three kept corpora, `ProteinResidueWeights.csv`, not committed). The author asked whether `Scale` and `Mean`, adopted to
    sharpen protein search when the profile was the 27 alone, now make it looser beside the 14.
    - *`Mean` isn't an arm.* It cancels in every difference, so it cannot change a score, only where clipping falls. Nor is an overall
      factor, which changes no ranking: only the ratio between the blocks matters.
    - *Method:* the 41 numbers in double, so rounding stays out of it; 1,219 homolog queries and 1,920 exact pooled over confirm64,
      confirm64b and confirm64c with the genome bootstrap. Rule fixed before the run: change the weights only at ≥ +1 point of homolog
      top-1 pooled with the CI above 0, exact top-1 losing ≤ 0.5, and no corpus negative.

    | Arm | Homolog top-1 (1,219) | vs today | Per set |
    | --- | --- | --- | --- |
    | **today (catalogue 1 / sd)** | **72.85%** | – | – |
    | flat (raw units) | 70.63% | **−2.2 (−3.9 to −0.5)** | −1.8 / −0.7 / −4.1 |
    | 1 / variance refit on this corpus | 72.85% | +0.0 (−0.7 to +0.6) | +0.8 / +0.0 / −0.7 |
    | the 14 ×0.5 | 69.40% | −3.4 (−4.9 to −2.0) | −3.0 / −2.7 / −4.6 |
    | the 14 ×2 | 69.81% | −3.0 (−4.4 to −1.6) | −5.0 / −2.4 / −1.7 |
    | the 14 ×4 | 65.14% | −7.7 (−9.5 to −5.9) | −9.5 / −6.3 / −7.3 |

    - **No arm passes: today's whitening stands.** Exact top-1 is 98.96% in every arm (±0.1).
    - *Whitening is worth 2.2 points.* Raw units lose on all three corpora, most at 500+ aa (77.5% against 81.5%), where the numbers'
      spreads differ most. So `Scale` has not gone stale: it still earns its place beside the 14.
    - *The catalogue's fit transfers.* Refitting 1 / variance on each corpus's own training half lands exactly on today's number, so
      the constants fitted on the catalogue sample are not the limiting factor.
    - *The blocks are already balanced.* Moving the 14 either way hurts, so one weight per sd is at or near the best ratio; the loss
      grows with the move (×4 −7.7), which is what a near-optimum looks like.
  - **The 14's 4-bit step barely matters: 0.36 stands** (2026-12-18, `ProteinMomentCreditBenchmark.ResidueStep`, 30.1 min over the
    three kept corpora, `ProteinResidueStep.csv`, not committed). With the 27 now held exactly at the codon layer's int8, the 14 are
    free to be quantized on their own terms; `ResidueStep` 0.36 at ±7 was chosen by `BitDepth` when all 41 shared one step.
    - *Method:* the 27 at `ZCurveCodonProfile.Step` clipped at ±127, each arm quantizing the 14 only, scored by the library's form
      (each block's integer sum weighted by its step squared). 1,208 homolog queries and 1,920 exact pooled, genome bootstrap. Rule
      fixed before the run: change the step only at ≥ +1 point pooled with the CI above 0, exact top-1 losing ≤ 0.5, and no corpus
      negative, among the 4-bit arms.

    | Arm | Bytes a window | Homolog top-1 (1,208) | vs today | Per set |
    | --- | --- | --- | --- | --- |
    | step 0.30 (clip 2.10 sd) | 34 | 73.34% | +0.2 (−0.6 to +1.1) | +0.3 / −0.2 / +0.7 |
    | **step 0.36, today (2.52 sd)** | **34** | **73.10%** | – | – |
    | step 0.42 (2.94 sd) | 34 | 73.59% | +0.5 (−0.5 to +1.6) | +1.5 / −1.0 / +1.0 |
    | step 0.48 (3.36 sd) | 34 | 73.18% | +0.1 (−1.0 to +1.1) | −0.3 / −0.5 / +1.0 |
    | 5 bits: step 0.18 (2.70 sd), context only | 41 | 73.76% | +0.7 (−0.2 to +1.6) | +1.5 / −0.7 / +1.2 |

    - **No arm passes: step 0.36 stands.** Exact top-1 is 98.96–99.01% throughout.
    - *The 14 are insensitive to their step.* Every arm lands within 0.7 point of today and every CI straddles 0, over a clip from
      2.10 to 3.36 sd. So the clipping the virus membrane cut was blamed on is not where accuracy lives.
    - *More bits for the 14 buy nothing either.* Doubling their levels (5 bits, 41 B a window) gains +0.7 at best, CI straddling 0,
      which settles the quantization question for the 14 as `BitDepth` settled it for the 27.
    - At 500+ aa step 0.42 reaches 84.4% against today's 81.2%, the one sizeable difference, but it is not consistent across corpora
      (−1.0 on confirm64b), which is why the rule asks for no corpus negative.
  - **Nothing worth adding to the 14 either: L41's content stands** (2026-12-18, `ProteinMomentCreditBenchmark.ResidueContent`, 45.1 min
    over the three kept corpora, `ProteinResidueContent.csv`, not committed). `JointDrop` settled what can leave the 14; this asks what
    is missing. Two ideas had never been tested in the form they deserved: charge *beside* the group shares (in `AminoProperties` it only
    ever replaced them, inside a block that lost 2.0 points to L41), and the hydrophobic moment over a segment other than 11 residues.
    - *Method:* one array of 51 numbers a window holds every arm's content (27 codon, 15 group shares, H at 11, charge P0–P2, H at 19,
      H at 7) and each arm is a mask over it, so the arms differ in content alone, not in the score form or the weighting. Weights are
      1 / variance on each corpus's training half over all 51, as `AminoProperties` and `JointDrop` weight theirs. 1,206 homolog queries
      and 1,920 exact pooled, genome bootstrap. Charge is IMGT's classes (+1 R H K, −1 D E) with all 20 letters counted, so P0 is the
      window's mean charge and P1 its trend. Rule fixed before the run: adopt only at ≥ +1 point over L41 pooled with the CI above 0,
      exact top-1 losing ≤ 0.5, and no corpus negative.

    | Arm | Numbers | Homolog top-1 (1,206) | vs L41 | Per set |
    | --- | --- | --- | --- | --- |
    | C (the 27 alone) | 27 | 66.33% | −7.3 (−9.1 to −5.5) | −7.7 / −5.9 / −8.4 |
    | **L41** | **41** | **73.63%** | – | – |
    | L41 + charge P0–P2 | 44 | 74.21% | +0.6 (−0.7 to +1.8) | +0.3 / −0.2 / **+1.7** |
    | L41 + H over 19 residues | 43 | 73.22% | −0.4 (−1.4 to +0.5) | −1.3 / +0.5 / −0.5 |
    | L41, H over 7 instead of 11 | 41 | 73.13% | −0.5 (−1.4 to +0.3) | −0.3 / −0.7 / −0.5 |

    - **No arm passes: L41's 14 stand.** Exact top-1 is 98.96% in every arm.
    - *The harness reproduces its reference exactly.* C makes 251 homolog hits on confirm64, the number every earlier run made, and L41
      over C comes out +7.7 / +5.9 / +8.4 against the +7.5 / +5.8 / +8.3 of the layout runs. So these nulls are the arms, not the setup.
    - *Charge is redundant with the group shares.* +0.6 pooled with the CI straddling 0, and negative on confirm64b. Its +1.7 on
      confirm64c (CI −0.2 to +3.8) is the kind of single-corpus result the "no corpus negative" clause exists to catch. EDNQ and KRH
      already split acidic from basic, so the three charge numbers mostly repeat them; at 50–99 aa it does reach 79.5% against 75.9%,
      the only place worth a second look if the question returns.
    - *The 11-residue segment is right.* Both 19 and 7 lose, so about three helix turns is the useful scale; nothing is won by looking
      wider or narrower.
    - With `JointDrop` (nothing can leave) and this (nothing is worth adding), **the 14's content is closed.**
  - **The 27's consumers on the residue layer: agreement fails, gene matching's accuracy holds** (2026-12-17, build phase 5, no CSV
    kept). Can what reads the codon layer's 27 (membrane marks, gene matching, drawing) read them from the residue rows
    (`ToCodonProfile()`, the 4-bit 27 as int8) instead?
    - *Agreement* (`scripts/platform-checks/codon_from_residue_check.cs`, seed 20261217): 260 BV-BRC records and 6 NCBI eukaryotes,
      stored int8 against residue-derived. The 27 move 0.099 sd on average (99th percentile 0.436), the classic 9 for drawing
      0.08–0.11 sd; hydropathy r 0.995.
      - Membrane-like flips: bacteria 1.14%, archaea 0.68%, viruses 1.74%, eukaryotes 1.29% (rule ≤ 1%); share moves −0.19 to +0.32
        point (rule ≤ 0.5).
      - Reciprocal pairs kept: 76–89% in BV-BRC kinds, 96.7% in eukaryotes (rule ≥ 98%); pair counts +0.4 to +5.5%.
      - **Fails.** But it measures agreement with the int8 values, not accuracy, so it can't tell worse from different.
    - *Gene matching accuracy* (`scripts/platform-checks/residue_match_check.cs`, `gene_match_check.cs`'s two eukaryote pairs): RBH
      pairs whose NCBI protein names agree, int8 27 / residue 27 / residue 41 (all 41 numbers, the residue score).
      - Podospora: **99.73% / 99.77% / 99.73%** (9,023 / 9,024 / 9,035 pairs).
      - Nelumbo: **92.94% / 92.96% / 92.94%** (18,039 / 18,034 / 17,997 pairs). The int8 arm reproduces `GeneMatching`'s cited
        99.7% and 92.9%.
      - Rule (≥ 70% and at most 1 point under int8, in both pairs): both residue arms pass. The 41 add nothing to matching, so the
        residue 27 is the one to use. The pairs that change swap right pairs for right pairs.
    - *Membrane marks' accuracy* (`scripts/platform-checks/membrane_residue_check.cs`, 267 s, seed 20261217): the shipped rules and
      cuts on the int8 27 and on the residue-derived 27, judged against each gene's own stored name (`gene_class_check.cs --live`'s
      labels: membrane (b) against machinery + enzyme), 95% CI over 1,000 resamples of records.

      | Kind (records; membrane / soluble genes) | Balanced accuracy int8 → residue | Marked that are membrane | AUC |
      |---|---|---|---|
      | bacteria (300; 37,502 / 174,702) | 0.929 → 0.929, +0.0001 (−0.0003 to +0.0005) | 0.769 → 0.772 | 0.951 = |
      | archaea (150; 7,890 / 61,965) | 0.967 → 0.966, −0.0006 (−0.0015 to +0.0002) | 0.809 = | 0.984 = |
      | viruses (3,000; 1,624 / 12,683) | **0.904 → 0.888, −0.016 (−0.021 to −0.011)** | **0.644 → 0.633** | 0.938 → 0.936 |
      | eukaryotes (40; 11,709 / 81,634) | 0.907 → 0.904, −0.003 (−0.004 to −0.002) | 0.652 → 0.648 | 0.949 = |

      - Rule (fixed before the run): balanced accuracy and marked-that-are-membrane each at most 1 point under int8 in every kind.
        **Fails on viruses only**, so the marks keep reading `gene_profile_codon`. The flips the agreement check counted are
        harmless in bacteria, archaea and eukaryotes.
      - The viral rule is the peak window's −(x₂ + y₂), and its AUC barely moves (−0.002). So the ranking survives and the fixed cut
        is what's off. Probable cause, not tested: the 4-bit clip at 2.52 sd lowers the most hydrophobic windows.
    - *Virus cut refit on the residue values* (`membrane_residue_check.cs --virus-cut`, 286 s; arm (c) of the approved design, rule
      fixed before the run: held-out balanced accuracy at most 1 point under the shipped int8 mark's). 9,627 viruses, halves by md5
      order; half A 2,608 membrane / 20,782 soluble genes, half B 2,546 / 20,936. The refit cut is 0.3792, against 0.4181 shipped.

      | Arm, on half B | Balanced accuracy | Marked that are membrane | Membrane marked | Soluble marked |
      |---|---|---|---|---|
      | (a) int8, shipped cut | 0.907 | 0.649 | 0.871 | 0.057 |
      | (b) residue, shipped cut | 0.890 | 0.636 | 0.839 | 0.058 |
      | (c) residue, refit cut | 0.906 | **0.563** | 0.896 | **0.084** |

      - **(c) passes the rule:** −0.0012 against (a) (CI −0.0048 to +0.0023).
      - It costs precision, which the rule doesn't gate: 8.6 points fewer marked genes are membrane, because 8.4% of soluble viral
        genes get marked against 5.7%. The lower cut wins back sensitivity that the clip took.
      - Not run: arm (d) (a logistic model on the 41), and the GC-third and kingdom gates for bacteria and eukaryotes. Their arm (b)
        passed overall with the cuts unchanged.
- **The window metric: weighted Euclidean stays** (2026-11-22, three checks, no CSV kept). Is the weighted Euclidean distance the
  right way to compare the 9 window numbers, or should each moment get its own comparison and the results be combined?
  - *Each moment on its own* (`protein_family_diagnostic.cs --moments` at commit f7c796e, removed after; G4's tuning half, 576 proteins; family top-1 with the own genus
    removed; today 62.3%).
    - Moments alone: P0 21.0%, P1 19.3%, P2 17.7%; one axis of one moment 1–4%.
    - Removing the offset from P0: −8.3 points (CI −12.0 to −4.6).
    - Correlation instead of difference: P1 −5.0, P2 −3.8 points.
    - Sign agreement: −17.0 / −15.3 points, with tied genes sharing the credit. A first run that broke ties by today's score showed
      +8; that came from the tie-break.
  - *Credits learned from the data* (`ProteinMomentCreditBenchmark.LogOddsCreditsAgainstEuclidean`; G9's corpus and alignment key,
    genomes split into training (1,982 homolog pairs, 60,000 unrelated) and test (204 queries with a homolog); today 43.1%). Log-odds
    log P(d | homolog) / P(d | unrelated) per feature, like BLOSUM:
    - 1-D tables 40.2% (−2.9, CI −7.8 to +2.0);
    - 2-D tables over (query, gene) values 34.3% (−8.8, CI −14.2 to −3.9);
    - fitted normals 42.2% (−1.0, CI −4.9 to +2.9).
  - *The author's hand-made credits, combined* (`HandCreditCombinations`; same corpus; 202 test queries; today 43.6%). Mean and
    curvature earn max(0, 1 − |d|·√W / c); the trend the same, or full credit for the same sign. c, the moment weights and a bonus
    were fitted on the training half:
    - credits alone 39.1% (−4.5, CI −8.4 to −1.0);
    - with full credit for the same sign 34.2% (−9.4);
    - today + credits 42.6% (−1.0);
    - today + sign agreement equal to today.
    - No arm of 132 beat today on the test half.
  - *Why:*
    - In noise units (d·√W), unrelated genes' P1 and P2 differences have sd 1.33–1.44, about √2, as two random sequences would.
      Homologs narrow that only to 1.04–1.17. P0 separates more (homolog 1.10–1.72 against unrelated 1.79–2.94).
    - The differences are close to normal, and for normal differences the optimal credit is a weighted squared distance, which is
      today's score.
    - Magnitude carries the signal: sign and correlation lose. The composition level is signal too: removing the offset loses.
  - What still loses homologs is low identity and indels (G9: top-1 13% under 40% identity, 98% from 80%), which no window metric
    reaches. The AUC over all same-family pairs is 0.49–0.53 for every score: almost all of them are remote members the profile
    doesn't see. Don't retry the metric without a new idea.
- **Codon structure in the gene windows: passes** (W3, 2026-11-24, `ProteinMomentCreditBenchmark.CodonPairTerms`, 2.5 min; no CSV
  kept).
  - *The gap:* today's 9 numbers average x, y, z over codon positions 1 and 2 mixed together. They lose which position-1 base goes
    with which position-2 base, the pairing that nearly fixes the amino acid.
  - *The terms:* the codon Z-curve (each base as 1, x, y, z; a codon as the product over its positions; 64 = 1 + 9 + 27 + 27 terms)
    keeps that pairing in the 9 products x₁x₂ … z₁z₂.
  - *Setup:* G9's corpus, split and alignment key; queries from the protein, with the products averaged codon by codon over
    synonyms; weights 1/variance on the training genomes; genome bootstrap.
  - *Homolog top-1, own genus removed (199 test queries):*
    - today 44.2%;
    - + the 9 pair means (18 numbers) 57.3% (+13.1, CI +7.1 to +19.5);
    - positions 1 and 2 apart with P0–P2 (18) 55.8% (+11.6, +4.7 to +19.3);
    - both (27) **61.8% (+17.6, +8.9 to +27.1)**.
    - Every length band gains, e.g. 36.9 → 58.3% at 167–332 aa.
  - *Exact top-1 (own gene first, 300 queries):* 97.0% → 96.3–96.7% (CIs include 0). This 113k-gene pool can't show the catalogue's
    500+ aa band (71.7%).
  - *Rule* (B or C ≥ 2 points, CI above 0): **go**; a build card comes next. Arm B first ran with library weights mixed with raw
    1/variance (pairs about 25× overweighted, 41.5%); fixed before the numbers above.
  - *Which of the 27 matter* (W3c, `CodonFeatureImportance`, 9.5 min).
    - *Dropping one group*, homolog top-1 against all 27 (59.7%, 206 test queries):
      - not needed: position-1 mean (+0.0, CI −3.4 to +4.0), position-1 curvature (+1.9), position-2 curvature (+0.0);
      - position-1 trend −1.0, position-2 trend −1.9, position-2 mean −3.4 (CI to +1.4);
      - needed: the pairs −5.8 (−10.8 to −1.4), all of position 2 −10.2;
      - by axis: x terms −9.2, y terms −8.3, z terms −2.4 (n.s.). The strong/weak axis matters least, as at position 2 before.
    - No group works alone: position-1 mean scores 17%, its exact top-1 72%.
    - *Backward elimination* on 616 training queries: flat from 27 to about 18 numbers (69–70%), then 12 → 63%, 9 → 60%, 6 → 53%.
    - *Rule:* the picked 18 keeps +15.0 of +17.0 points (88%, needed 90%), CI +7.3 to +22.9, exact −0.3. **No-go by 0.3 points**,
      so C or B stay the build candidates. Combinations of the dispensable groups were picked by looking at the test half, so they
      need declared arms in a confirmation on new genomes.
  - The author kept all 27 (2026-11-24).
  - *Confirmation on new genomes: passes* (W3b, `CodonConfirmation` with `scripts/platform-checks/codon_confirm_download.cs`, 9 min;
    no CSV kept).
    - *Corpus:* 64 catalogue genomes, one per genus, bundled genera left out: 50 bacteria, 10 archaea, 2 fungi, 2 plants; 304,890
      genes.
    - *Method:* weights from the training half; 640 test queries from the protein, 4 per length band per genome. The CDS DNA was
      held in a scratch directory for the run and deleted after.
    - *Homolog top-1, own genus removed (382 queries):* today 38.2% → C **65.7% (+27.5, CI +23.7 to +31.3)**:
      - by band: 50–99 aa +20.0, 100–166 aa +36.4, 167–332 aa +26.2, 333–499 aa +23.1, 500+ aa +31.8 (51.5 → 83.3%);
      - by group: bacteria +27.2, archaea +30.4, eukaryotes +20.0 (6.7 → 26.7%, only 15 queries).
    - *Exact top-1 (640):* 98.3 → 98.4%; 500+ aa 100% both. A 305k-gene pool can't show the catalogue's 71.7% band at 64M genes.
    - *Rule* (≥ +5 points with CI above 0, exact loss ≤ 1 point overall and at 500+ aa): **go** for the build (W3b).
  - **Compression and speed of the 27** (W3d, 2026-11-24, `CodonCompressionAccuracy` 6.4 min and `CodonScoringSpeed`, Release; no CSV
    kept).
    - *Setup:* the weights are folded in (√w · x), and the values centred.
    - *Truncation fails.* After whitening the 27 barely overlap: PCA's first component holds 7.7% of the variance, 12 components
      58%, 18 components 79%. Test homolog top-1 against the full 27 (60.0%, 205 queries):
      - PCA-21 −2.9, PCA-18 −4.4, PCA-15 −8.3, PCA-12 −11.7, PCA-9 −14.6;
      - Hadamard-k (rows by variance) is no better (−11.7 at 12, −4.9 at 18);
      - Hadamard after PCA before int8 changes nothing.
    - *8 bits are free.* int8 with one step (the 99.9th percentile of |value| / 127, fitted on training) keeps every test hit:
      C int8 × 27 60.0% (+0.0), exact top-1 97.0% (W3's C 96.3%, today 97.0%). The rule's pick was PCA-27 int8 (+0.2 on training);
      C int8 × 27 is equivalent and needs no stored matrix. **27 B per window instead of 54** (today 18).
    - *Speed* (single thread, 13.7M gene-windows, W3's 300 test queries against their length-rule candidates, top 50 kept):
      - scalar float16 × 27, as `ScoreRow` does it: 58.5 ns per gene-window;
      - float32 Vector256: 17.0 ns (3.4×);
      - **int8 × 27 padded to 32, AVX2 sign-extend + `MultiplyAddAdjacent`: 11.8 ns (4.95×)**, top 50 identical to its scalar
        version on every query;
      - int8 × 16: 9.4 ns;
      - an exact early stop on top of it computes 88% of windows and adds only 1.13×, so it isn't worth the code.
      - Rule (≥ 2×, same top 50): **go**.
  - **The library layer** (W3b phases 1–2, 2026-11-24/25):
    - `ZCurveCodonProfile`'s `ScoreRow` on the same stored rows as today's (`LibraryScoreRowSpeed`, 10 bundled genomes, 100 protein
      queries, Release): 69.7 against 77.9 ns per scored gene-window. Decoding each row's gene list and the length rule dominate, so
      the arithmetic's 5× doesn't show end to end. Rows 1.47× today's.
    - Constants fitted on a catalogue sample (`codon_constants_fit.cs`: 300 BV-BRC sources plus 1 eukaryote, 2.18M windows; step
      0.0335).
    - With them, on W3's test half (`LibraryConstantsKeepAccuracy`): homolog top-1 63.3% (W3's float16 C 61.8%, today 44.2%), exact
      top-1 96.7% (today 97.0%).
  - **Backfill trial: passes** (W3b phase 4, 2026-12-02, `backfill-genes --codon --limit 50 --sample 20261125 --check-search 2
    --parallel 4` in the `ingest` container, 0.7 min plus the self-search; log `.logs/codon-trial-2026-12-02.log`; no CSV):
    - 50 BV-BRC genomes, 77 records, all `done` (0 `genes_differ` / `cds_changed`), 72,813 genes, 0.83 s per genome at 4 in parallel;
    - self-search from the protein alone through `ProteinSearch` on the codon layer, 612 proteins: right gene first 99.5% (99.2–100%
      per band), first or tied 99.8%; median 0.09 s per search (on a layer of 77 records, so not a speed measurement);
    - rows 1.46× the same records' classic ones (10.1 MB against 6.9 MB).
    - Extrapolated to the 43,727 BV-BRC genomes (58,081 records) still pending: about 10 h and about 9.3 GB (1.46 × 6.37 GB). The 134
      NCBI eukaryotes come from their CDS files and weren't in the trial.
    - Stop rules (right gene first ≥ 97%, ≤ 2% `genes_differ` / `cds_changed`, ≤ 15 GB and ≤ 2 days): none hit.
  - **Full backfill** (W3b phase 4, 2026-12-02; logs `.logs/codon-full-2026-12-02/`; no CSV): 43,727 BV-BRC genomes in 5.4 h (0.44 s
    each at 4 in parallel), 134 NCBI eukaryotes from their CDS files in 83 min. 58,291 of 58,292 classic records got a codon layer:
    66.6 M genes, 9.28 GB, 1.46× the same records' classic rows (the trial's ratio). The one left out is S. pombe, whose CDS file NCBI
    has replaced. The first pass marked 260 records (0.45%; NCBI 20 of 134) `genes_differ`, all the check's false alarm on genes
    sharing a start (built in CDS-list order, read back in bucket order); after the fix every one was `done`. `verify-genes --codon`:
    0 mismatches in 990,858 rows.
  - **Catalogue check before the switch: stop rule hit** (W3b phase 5, 2026-12-03, `scripts/platform-checks/codon_catalogue_check.cs`,
    about 15 min; CSV `.logs/CodonCatalogue_Check.csv`, not committed). Paired on both layers: `protein_homolog_check.cs`'s 301 BV-BRC
    proteins (157 with a PGfam), from the protein alone, over the whole local catalogue.
    - Right gene first (outscored by no other gene), classic → codon: 50–99 aa 95.0 → 96.7%, 100–166 93.5 → 95.2%, 167–332 88.3 →
      90.0%, **333–499 86.4 → 84.7% (−1.7, one protein of 59)**, **500+ 76.7 → 73.3% (−3.3, two of 60)**; all 88.0 → 88.0%.
    - Family top-1 with the own genus removed: 64.4 → 73.3% (+8.9, 95% CI +4.6 to +14.0 over query genomes, 135 reachable); top-10
      78.5 → 88.9%. Gene tier 83.9 → 87.1%.
    - `ProteinSearch.SearchAsync` end to end, 3 queries per band, codon run second each time: median 10.2 → 13.5 s (1.33×); per band
      1.21–1.66×.
    - Rule fixed before the run: stop if right gene first drops more than 1 point in any band, or the median time is over 1.5×.
      **Stopped** on the 333–499 and 500+ bands; nothing switched. With about 60 proteins per band, a single protein is 1.7 points.
    - Second look (same day, script reviewed, rerun with per-query output `.logs/CodonCatalogue_Check2.queries.csv`): accuracy numbers
      identical; timing with the first layer alternating 9.5 → 13.1 s (1.38×). In the two long bands the layers disagree on 9 proteins,
      3 to codon and 6 to classic. In all 9, what outscores the right gene is a gene of the **same length, in a genome of the same
      genus** (one of the same species), and of the same PGfam wherever there is one. Three of classic's 6 "wins" are exact ties
      (margin 0.00000: the float16 means can't tell the two genes apart, and the strict rule counts a tie as first); codon separates
      them by their synonymous codons, which a protein query can't choose between. Every long-band miss on either layer (classic 22,
      codon 25) is outscored by a same-family gene where the query has a family (15 / 15, 14 / 14), from the same genus in all but 2.
      Reading: the loss is in picking one near-identical congeneric gene over another, not a scoring bug.
    - Revised rule (author, 2026-12-03: *right gene or a stand-in first*, a stand-in being a gene of the same length and family in a
      record of the query's genome, species or genus; `.logs/CodonCatalogue_Check3.csv`): classic → codon 100 → 100% (50–99 aa),
      98.4 → 100% (100–166), 100 → 100% (167–332), 98.3 → 98.3% (333–499), **96.7 → 95.0% (500+, −1.7: one protein)**; all 98.7 →
      98.7%. The one protein (545 aa, record 34921) has a stand-in as its best other gene on both layers, but on codon some gene that
      isn't a stand-in also outscores it (not identified: the per-query file keeps only the best other gene). Still a stop by the rule's
      letter; the author switched protein search to the codon layer with this known (local stack, 2026-12-03).
  - **The classic numbers rebuilt from the codon layer** (W3b phase 6, 2026-12-03). Both codon positions' moments are taken on the mixed
    window's coordinate, so each classic number (mean, trend and curvature alike) is position 1's and position 2's weighted by their
    share of the window's bases: exact (`ZCurveCodonProfile.MixedMoments`, tested to 1e-12 from a gene and from a protein). On every
    stored record (`scripts/platform-checks/codon_rebuild_check.cs`, 58,291 records, 324 M windows, 12 min; no CSV): gene lists
    identical; rebuilt against the classic float16 rows, mean absolute difference 0.7–0.9% of each feature's spread (largest 0.09–0.25,
    where int8 clipped a short window's extreme). Membrane call changed on 0.087% of archaeal genes, 0.165% bacterial, 0.167%
    eukaryote (model), 0.284% viral (peak); rule fixed before (≤ 0.5% per kind): **pass**, so the marks read the rebuilt numbers with
    no refit.
  - **protein-homolog rerun on the codon layer** (W3b 6d, 2026-12-03): the stored query set re-seeded for codon (301 proteins, 157 with
    a PGfam); the port's 48 family cells equal `codon_catalogue_check.cs`'s codon column exactly. Server run (local): genus-removed
    top-1 73.3%, top-10 88.9%, gene tier 87.1%, scoring pass 120 s.
  - **The classic layer dropped** (W3b 6f, 2026-12-03, migration 0027; no CSV). Before it, S. pombe (GCF_000002945.2, the one record
    without codon rows: NCBI had replaced its CDS file) was rerun through the codon-only gene pass: 5,058 genes on 3 sequences, 10 of 10
    self-searched proteins right gene first. After it: `verify-genes` 990,884 codon rows, 0 mismatches; `stats` 58,292 records, 66.6 M
    genes, 9.28 GB; the protein-homolog rerun (`run-experiment protein-homolog`, 92 s) wrote a CSV byte-identical to server run 324's
    from before the drop. Inside Docker the database freed the classic table (6,781 MB with indexes and TOAST, as PostgreSQL reports it); Docker Desktop's virtual disk on C:
    gives the space back to Windows only when compacted. Platform tests 198 / 198. Scripts that read `gene_profile`
    (`scripts/platform-checks/`, the classic measurements above) run on the archive dumps or a catalogue at commit `df4e35f` or earlier;
    the corpus fingerprint (`shared/ExperimentCorpus.cs`) now hashes `gene_profile_codon`, so it differs from every fingerprint recorded
    before.
- **Gene names on genes that share a start** (2026-12-04, `scripts/platform-checks/gene_name_order_check.cs`, 3 min plus BV-BRC feature
  metadata; no CSV). Names are read by position in the stored profile's order, where genes sharing a start come in bucket order; the gene
  passes match names on the profile as built, where they keep the provider's order. So a gene pass can swap the names of a same-start
  group spanning buckets; `backfill-gene-names` matches on the read-back profile and can't.
  - Exposure: 120,020 of 66.6 M genes share a start. Groups spanning buckets: 479 in 429 of 58,158 BV-BRC records (970 genes), and 11,062
    in 28 of 134 NCBI eukaryotes (28,846 genes; isoforms).
  - Stored names: every at-risk record was named by `backfill-gene-names` (2026-11-22, 20:48–23:47 UTC). The four eukaryotes named by a
    gene pass since (the three overnight retries and S. pombe on 2026-12-03) have no such group. Against BV-BRC's product by place, all
    429 BV-BRC records: 345 groups right, 134 with identical names (can't tell), **0 swapped**.
  - So no stored name is wrong today, but the gene passes would have swapped names for new records with such groups (about one
    eukaryote in five).
  - Fixed the same day: the passes build on `GeneProfiles.InStoredOrder`, the read-back order. Tests in `GeneBackfillTests` and
    `NcbiGeneLayerTests` failed before the fix and pass after it.
- **What the axes mean for the protein** (2026-11-22, `AminoAcidAxisProperties`, under 1 s; no CSV kept). Each amino acid's expected
  axes at codon positions 1 and 2, over the 20 amino acids, against residue properties (permutation p, n = 20):
  - position 2 x + y (A against T): Kyte–Doolittle hydropathy **r = −0.86** (Spearman −0.83, p < 0.001). x alone −0.72, y alone −0.64.
  - position 2 z (strong/weak): nothing (−0.02). This is the axis the 1/variance weights cut most, at 0.333.
  - position 1: nothing significant; the largest are y with charge (+0.47, p 0.09) and z with volume (Spearman −0.47).
  - So the profile's x and y at codon position 2 are a DNA-level hydropathy signal. A window's mean is the stretch's mean hydropathy,
    and its trend and curvature are how hydropathy rises, falls or bulges across about 166 residues.
  - **On real windows** (`WindowAxesTrackWindowHydropathy`, 2 s): 22,451 genes called on 6 bundled bacteria, windows from the DNA as
    stored, against the same moments of the window's Kyte–Doolittle series. x + y r is:
    - mean −0.84, trend −0.77, curvature −0.75 at 500+ aa (8,887 windows);
    - −0.82, −0.75, −0.75 at 50–499 aa (100,905 windows);
    - z −0.10 to +0.06 in every moment and band.
    - The reading fixed before the run (|r| ≥ 0.5) holds: stored windows are a DNA-level hydropathy profile, even with codon
      positions 1 and 2 mixed in each window.
    - This follows from the genetic code, so it holds for any coding sequence. That homologs conserve the profile is the separate,
      literature claim.
- **A "table" for genes: the profile predicts membrane vs soluble, for unseen families and phyla** (2026-11-22,
  `gene_class_check.cs`, round-2 corpus (fingerprint verified), 66 s; no CSV kept). This is the gene version of S9.7 T1.
  - *Data:* one genome per GTDB genus, 1,000 genomes. 184,337 genes labelled from BV-BRC product names, fixed before the run:
    - membrane: permease, transmembrane, symporter, ... (91,601 genes, 5,055 families);
    - soluble: ribosomal proteins, tRNA synthetases, RNA polymerase, elongation factors, chaperones (92,736 genes, 1,030 families).
  - *Method:* logistic regression on each gene's 9 window numbers, averaged, plus log length. Trained on half the PGfams within half
    the GTDB phyla, tested on the other families within the other phyla. 95% CIs from a bootstrap over test families.
  - *Result:*
    - full profile AUC **0.983** (0.971–0.991);
    - P0 x + y alone, unfitted, **0.977** (0.962–0.986);
    - GC + length 0.696.
    - Rule (lower bound ≥ 0.80, ≥ 0.10 above GC + length): **pass**.
    - Swapped halves, family-only and phylum-only splits: 0.985–0.992.
  - *What it means:* nearly all of the signal is the one hydropathy number, a DNA-level GRAVY. That is the classic hydropathy result
    (Kyte & Doolittle 1982) surviving 166-residue windows stored as DNA profiles. It is not new biology.
  - *Harder contrast, membrane vs ordinary enzymes* (C1, `--contrast enzymes`, 2 min):
    - enzyme class (fixed before the run): kinase, dehydrogenase, synthase, transferase, hydrolase, reductase and similar;
      membrane-complex names dropped;
    - four kinds were also dropped after reading the 30 commonest names, before scoring: sensor histidine kinases,
      serine/threonine protein kinases, glycosyltransferases, PlsC;
    - 531,190 enzyme genes in 20,073 families.
    - Rule split: full profile AUC **0.955** (0.932–0.971), x + y alone 0.930 (0.901–0.952), GC + length 0.534 (0.501–0.566):
      **pass**. Other splits 0.956–0.968.
    - So it holds for typical proteins, not only for the two ends of the range.
  - *Family centroids vs genes:* x + y AUC over family means 0.958 / 0.906 against 0.983 / 0.939 over genes. That's within the 0.05
    the plot check allowed, so a family map is a fair picture.
  - *Limits:* membrane proteins with a single helix can't be labelled from names, so they aren't measured.
  - *One cut for a per-gene mark* (C2, `--transfer`, 53 s; rules fixed before the run):
    - The cut on −(x + y) is set on 1,000 bacteria: ≥ 0.038, balanced accuracy 0.894, AUC 0.944. It marks 85.7% of membrane genes
      and 6.9% of soluble ones; 65% of marked labelled genes are membrane.
    - Archaea at the same cut: AUC 0.968, balanced accuracy 0.918: **holds**.
    - Bacterial GC thirds: balanced accuracy 0.879 / 0.903 / 0.894, so the ≥ 0.80 rule **holds**. But soluble genes marked rise from
      2.7% to 13.0% (precision 0.80 to 0.54): GC shifts x + y.
    - Viruses: only 123 named membrane genes in 3,000 genomes, **not testable**. Eukaryote genes store no names, also not testable.
    - Built for bacteria and archaea only: `GeneProfiles.MembraneLikeCut`, a hydropathy value per gene in `/genes`, and a mark in
      the record page's gene list.
  - *The same cut on eukaryotes and viruses, labelled from each gene's own stored name* (2026-11-23, `--transfer --live` on the live
    database after migration 0025; rules fixed before the run, names read before scoring; no CSV kept):
    - membrane = names stating a membrane function (permease, symporter, antiporter, transporter, holin), without soluble transporter
      parts. Dropped after reading the names: plant receptor-like kinases and autotransporters;
    - eukaryotes (96 genomes, 28,864 membrane, 191,512 soluble genes): AUC **0.911** (0.905–0.917), balanced accuracy at the
      bacterial cut **0.810** (0.803–0.817). It marks 67% of membrane genes (bacteria 86%) and 4.9% of soluble ones. The ranking
      holds; the cut sits too high for eukaryotes;
    - viruses (5,152 membrane genes, 90% holins; 41,505 soluble): AUC **0.760**, balanced accuracy 0.640. Holins are short, so a
      166-residue window dilutes their one to three helices;
    - with generic "transmembrane" names added (context): eukaryotes 0.876, viruses 0.757;
    - rule (both within 0.05 of the bacteria's 0.944 and 0.894): **no mark** for either group. Eukaryotes miss on balanced accuracy only
      (0.810 against 0.844).
  - *A eukaryote cut of their own* (2026-11-23, `--fit-eukaryotes`, rules fixed before the run; no CSV kept): fitted on half the genomes
    (by MD5 of the accession), judged on the other half.
    - The cut is −0.026 (bacteria 0.038). Held-out balanced accuracy is **0.843** (0.832–0.855) against the 0.844 needed: **no mark**, missed
      by 0.001. Kingdoms: plants 0.829, animals 0.882; fungi too few in the test half. Swapped halves (context): 0.857.
    - The full profile (logistic, 10 features) reaches 0.866 and 0.874 on the two halves (AUC 0.917 / 0.925). GC12 + length reaches
      0.62.
    - *Which side moved:*
      - soluble genes barely shift: mean −(x + y) −0.121 in eukaryotes against −0.109 in bacteria;
      - membrane genes drop to about half: 0.066 against 0.148. They are also longer: median 523 aa against 335.
      - Fungi, plants and animals all show it (0.055–0.071), and GC12 hardly differs between the classes, so codon usage isn't the
        cause.
      - First reading: dilution by non-membrane windows. The peak check below doesn't support it.
  - *The most hydrophobic window ("peak") and full profile + peak* (2026-11-23, `--peak`, rules fixed before the run; no CSV kept). Arms
    are taken in order; the first that passes for a group is the one to ship.
    - Arm 1, the peak with one cut set on bacteria (−(x + y) ≥ 0.168):
      - bacteria: balanced accuracy 0.892 (mean score 0.894), every GC tertile ≥ 0.889. But it marks 11.0% of soluble genes (mean
        score 6.9%), so precision drops from 0.65 to about 0.55;
      - archaea 0.922: **yes**;
      - viruses: AUC **0.898**, balanced accuracy **0.844**: **yes**, by 0.002. The mean score gave 0.760 and 0.640. It now marks 77% of
        membrane genes against 29%; viruses without holins aren't testable;
      - eukaryotes 0.788: no.
    - Arm 2, the peak with a eukaryote cut: 0.815 on the held-out half, **no**.
    - Arm 3, full profile + peak (logistic): held-out **0.869** (0.859–0.878); plants 0.861, animals 0.902; fungi too few. Swapped halves
      0.878. **Pass.** The peak adds only 0.003 over the full profile alone (0.866, context), so this is the full profile's result.
    - *Dilution check, negative:*
      - the peak doesn't close the gap: membrane peak 0.223 in eukaryotes against 0.307 in bacteria, a gap of 0.084, the same as for
        the mean (0.082). Soluble peaks are equal (0.030 against 0.027);
      - a likely confound, not checked: the window rule. Genes under 500 aa get 5 windows of 10–100 aa, longer genes windows of
        166 aa. Short windows give more extreme peaks: virus membrane genes, which are short, peak at 0.326. Bacterial membrane genes
        (median 335 aa) mostly have short windows; eukaryote ones (median 523) mostly long windows.
    - *Shipped* (the author's choice, the best rule per organism, `GeneProfiles.MembraneRule`):
      - bacteria and archaea keep the mean;
      - viruses use the peak at 0.168;
      - eukaryotes use arm 3, refitted on all 220,376 named eukaryote genes: balanced accuracy 0.875 on the genes it was fitted on.
        The held-out figure is 0.869.
  - *Codon position 2 alone* (2026-12-04, `--codon-position`, arm 1 of the membrane-genes rerun on the 27 numbers, rule fixed before the
    run; live database, fingerprint `6ef2ad5d…`, 117 s; no CSV kept). The mark's −(x + y) merges codon positions 1 and 2; hydropathy is
    fixed at position 2. C2's bacteria and labels (1,000 genera; 96,348 membrane and 640,303 soluble genes). Each arm's cut is fitted on
    families A within phyla A and judged on families B within phyla B:

    | Arm | Cut | AUC | Balanced accuracy (95% CI) | Marked genes that are membrane | GC thirds | GC-rich third, marked that are membrane |
    |---|---|---|---|---|---|---|
    | merged −(x + y), today | 0.063 | 0.935 | 0.871 (0.865–0.878) | 0.781 | 0.831 / 0.879 / 0.900 | 0.722 |
    | **position 2, −(x₂ + y₂)** | 0.229 | **0.964** | **0.913** (0.908–0.918) | **0.833** | 0.875 / 0.920 / 0.940 | **0.801** |
    | position 1, −(x₁ + y₁), context | −0.221 | 0.672 | 0.617 | 0.190 | 0.650 / 0.611 / 0.585 | 0.175 |

    - Difference: +0.041 (CI +0.039 to +0.044 over 1,000 resamples of test genomes). **Pass** (rule: ≥ +0.010, CI above 0, every GC third
      ≥ 0.80).
    - Swapped halves (context): 0.887 → 0.926 (+0.038).
    - In-sample, as C2: today 0.894 (C2's number, reproduced on the live database), position 2 **0.930**.
    - Position 1 carries little hydropathy, so merging it in dilutes the mark.
    - Arms 2–4 (same day, `--transfer --live --codon-position`, rules fixed before the run, 618 s; no CSV kept). Corpus bacteria and
      archaea by family name; live eukaryotes and viruses by their own stored names (set (b)). **All pass:**

      | Kind | Rule | Today | Position 2 | Marked genes that are membrane |
      |---|---|---|---|---|
      | Archaea (188 genomes) | mean, bacterial cut | 0.921 at −(x + y) ≥ 0.035 | **0.945** at −(x₂ + y₂) ≥ 0.191 (AUC 0.977) | 0.769 → 0.737 |
      | Viruses (9,618 genomes) | peak, bacterial cut | 0.844 at peak ≥ 0.171 (margin over the bar 0.003) | **0.908** at peak₂ ≥ 0.418 (AUC 0.943, margin 0.030) | 0.544 → 0.650 |
      | Eukaryotes, held-out half B | (a) one position-2 cut fitted on A | today's model refit here 0.869 | **0.875** at 0.095 (bar 0.844; plants 0.870, animals 0.903; fungi too few on B) | 0.539 → 0.547 |
      | Eukaryotes, held-out half B | (b) model on the 27 + ln length + peak₂ | 0.869 | **0.910** (bar 0.879; plants 0.910, animals 0.933) | 0.539 → 0.660 |

      - Swapped halves (context): (a) 0.882, (b) 0.914, today's model 0.878.
      - Position 2's mean is poor for viruses (0.705); its peak is what works, as with today's rule.
      - By the card's order (a) passes first and would replace the model. (b) passes its own bar too and is better by 0.035. Which to
        ship is the author's call.
    - **Shipped locally (2026-12-04; eukaryotes (b), the author's choice).** `GeneProfiles` reads codon position 2 in the codon layer:
      - bacteria and archaea: mean −(x₂ + y₂) ≥ 0.191. In-sample on the 1,000 bacteria: 91% of membrane genes marked, 5% of soluble
        ones, 73% of marks membrane. GC-rich third: 8.5% of soluble genes marked, 13.8% before;
      - viruses: peak ≥ 0.418. 87% of membrane genes marked, 6% of soluble, 65% of marks membrane (77% / 8% / 54% before);
      - eukaryotes: the model on the 27 means, ln length and peak₂, refitted on all 220,376 named genes. In-sample 0.913 (held out
        0.910); 89% of membrane genes marked, 7% of soluble, 67% of marks membrane.
      - Shipped cuts and the model's intercept sit at the midpoint to the next lower observed score. The fitted cut is one gene's own
        score, and the platform's summing order differs from the script's by 2 × 10⁻¹⁶, which moved that one bacterial gene across it.
      - Platform against script, gene by gene, on 1.09 M genes (bacteria, archaea, viruses, eukaryotes): largest score difference
        1.4 × 10⁻¹⁴, **0 marks differing**.
      - Platform tests 199 / 200; the failure is the relatives timing flake (262 ms against its 100 ms limit, with the script running
        alongside). Gene, API and codon-layer tests 31 / 31 with the final constants.
      - `codon_rebuild_check.cs` calls the earlier membrane functions; run it at commit `1989b45`.
  - *The script read the wrong numbers after migration 0027.* `GeneProfiles.ReadAsync` gives the 27-number profile since 0027, and
    `gene_class_check.cs` averaged it with the 9-number stride. It now reads the 9 rebuilt numbers and the 27 apart (`MeansOf`).
    Nothing published was affected: every earlier run predates 0027.
  - *GC-adjusted position-2 cut* (2026-12-04, `--codon-position --gc-cut`, a measurement with its rule fixed before the run; no CSV kept).
    The cut is a + b · (genome GC − mean GC), with b fitted on the training half (best 0.36 on A, 0.43 on B). Held out:

    | | Fixed cut | GC-adjusted cut |
    |---|---|---|
    | Balanced accuracy, A / B | 0.913 / 0.926 | **0.937 / 0.944** |
    | GC-rich third, marked genes that are membrane, A / B | 0.801 / 0.541 | 0.781 / 0.785 |
    | Low-GC third, balanced accuracy, A | 0.875 | 0.931 |

    - Rule, judged on A: GC-rich precision +0.05 and balanced accuracy not lower. **Keep the fixed cut.** GC-rich precision fell on A.
    - The gain is in sensitivity in GC-poor genomes, which the rule didn't target. Adopting it for that needs its own card and rule.
  - *Organizing by family:* still no. Same-family pairs give AUC 0.49–0.53 (above), so families don't form cells. The profile places
    a gene on a physicochemical axis, not in a table of families.
- **Gene names, how many are informative** (2026-11-22, N1 check before migration 0025; no CSV kept). Rule fixed before the check: store
  a group's names only if ≥ 40% of its genes without a protein family get an informative name (not empty, hypothetical,
  uncharacterized, unknown function, "Phage protein").
  - *BV-BRC*, random genomes from the catalogue, products from the feature list:
    - viruses (200 genomes, 15,165 CDS): 83.6% have no family; 21.7% of those get an informative name (33.3% counting PLfam);
    - bacteria (100, 395,218): 17.8% no family; 18.0% of those named;
    - plasmid genomes (100, 494,160): 18.4% no family; 15.2% named;
    - archaea (50, 145,187): 32.7% no family; 9.1% named.
    - A first sample of 40 consecutive virus genomes gave 58%; it was a run of poxviruses.
  - *NCBI eukaryotes*, `[protein=]` in all 131 annotated CDS files (3.03M CDS, 646 s): **54.7%** informative (RefSeq 81.2% over 34
    assemblies, other annotators 30.7% over 97; 72 assemblies ≥ 40%).
  - Rule: passes for eukaryotes only. **The author chose to store names for every group** (Decisions, D8).
  - First runs: 50 virus records (549 genes) and 2 eukaryotes (17,880 genes), every stored gene matched by place (0 unmatched). Names
    compress well: 17,880 ids in 16 kB.
- **The moment values are pinned by tests** (2026-11-22, `ZCurveGeneProfileTests`):
  - hand-computed exact values for constant, step and middle-bump windows: mean 1 / 0, trend 0 / −√3/2, curvature −√5/(2W²) / −3√5/8;
  - an independent prefix-sum computation of all 9 numbers on random long and short genes, to 1e−9.

## 3. The catalogue as a system (Paper B)

- **Bulk load** (`S25_BulkLoad.csv`): 21,946 BV-BRC genomes, 19,964 stored, 1,982 duplicates skipped (12.6% of viruses), 0 failed;
  8.6 h active (1.46 s per genome). Duplicates are found by provider md5 before download and SHA-256 after (identical grouping).
- **Find-similar** compares only lengths within [L/2, 2L] (without the band, scores measure containment: E. coli's top hits were
  270 kbp phages). Warm search 19–76 ms; the band also cuts the cache from 837 MB to 24 MB.
- **Significance is reported, not ranked by.** Empirical p and E from a stored score null; parametric tails were 2–14× off.
  - *A larger null* (2026-12-04, measurement, local). A hit that beats every null score gets E = ranked / (n + 1), so the cell size n
    sets a floor.
    - Before: 1,489 cells, median 1,500 scores, 150 at the 10,000 cap. SARS-CoV-2's top hits all showed E 3.6.
    - `build-null --per-cell 50000 --genome-draws 40000000 --fragment-draws 20000000`: 1,579 cells, median **12,386** (8.3×; genome
      cells 30,921, fragment 10,908, permuted 8,090), 316 at the cap; 31.7 M scores in 32 min.
    - The same SARS-CoV-2 query now shows log₁₀ E ≤ −0.6, that is **E ≤ 0.25** (its cell about 39,500 scores, about 10.5× before).
    - Card's stop rule (cells ≥ 5× larger, build under an hour): passed. These are `build-null`'s defaults since the same day
      (`ScoreNullOptions`), so every caller builds the larger null: the runbook, the server's `job start build-null`, the seeding guide.
    - On the 8 GB server (2 vCPU) the defaults thrashed the machine (2026-12-09, restart); it was rebuilt at the old sizes in 223 s, so
      the server keeps the small null and its E floor.
- **Shared-neighbour re-ranking** (`S34b_NeighbourRanking.csv`): same-genus precision@10 0.131 → 0.195 for bacteria (p = 0.002),
  0.462 → 0.491 for viruses (300 queries).
- **Origin rotation** (`S32_RotationProduction.csv`): circular chromosomes scored as stored and from their origin, best kept.
  Bacterial precision@10 0.131 → 0.169 by score, 0.195 → 0.231 with neighbours. Warm E. coli search 76 → 382 ms.
- **Origin validated at scale** (2026-11-20, no CSV kept; `origin_dnaa_check.cs` 34 s, then `origin_doric_check.py`, since ported to `.ps1`). All 11,304
  rotated chromosomes; windows of 32 kbp, the level they are scored at; stop line 80% within ±5.
  - *dnaA key* (BV-BRC DnaA start, 9,842 with one copy): 58.2% / 74.3% within ±1 / ±5 (chance 1.9% / 9.7%), under the line. The misses
    sit in Bacteroidota (6.6%) and Cyanobacteriota (5.1%), consistent within a genus (Flavobacterium 0.20–0.26 of the ring).
  - *DoriC 12.0 key* (Ori-Finder oriC, Zenodo 10888581; 3,797 matched by chromosome accession): **85.1% / 96.5%**, median 2.3 kbp.
    Bacteroidota 96.9%, Cyanobacteriota 100%, Pseudomonadota 97.1%; lowest Deinococcota 73.9% (n = 23) and weak skews (3–5 bp/kbp)
    88.5%. dnaA itself is 86.2% from DoriC: in those two phyla dnaA lies far from oriC, so the skew was right and the key wrong.
  - *Experimentally verified oriCs* (17 matched, independent of Ori-Finder's skew): skew origin 14 within ±1 window, 17 within ±5;
    dnaA 14 within ±5 (misses Synechococcus elongatus, Cytophaga, Chlamydia, 0.4–1.1 Mbp off).
  - Rotation stays on every clear-skew chromosome; no confident subset needed.
- **Wrap-around for viruses** (`CircularPermutation_Check.csv`, `WrapAround_Search.csv`): many phages are circularly permuted. Scoring
  a virus candidate as its windows followed by themselves raises same-genus vs other-family AUC 0.904 → 0.934 and precision@10
  0.597 → 0.670, at 1.15× the time. Skipping neighbour re-ranking for viruses was checked and not taken (`VirusRerank_Check.csv`).
- **Localization** over the whole catalogue at the coarsest level leaving ≥ 4 coarse windows, all query phases, both strands
  (`S35_LocalizeCheckMin4_Summary.csv`, `S35_LocalizeEval_Summary.csv`): source in the top 100 in 30/30 at 10–200 kbp, 23–26/30 at
  4 kbp. Cached 0.17–1.14 s per fragment. On the bundled genomes (`S37_LocalizationValidation.csv`): true start 40/40 at 10 and 50 kbp
  on both strands, 14/20 at 2 kbp inside a named record.
- **Platform equals the library**: find-similar through the database reproduces the library's AUCs exactly once its two designed
  differences (both strands, length band) are added.
- **API**: warm find-similar 150–650 ms POST to done, localization 0.9–2.3 s streamed; the end-to-end scenario passes 10/10 on an
  empty database; `NoDnaTests` finds no trace of a planted marker in any column, log or temp file. Hosted on 2 vCPU / 8 GB:
  find-similar 5 s, localization 19 s.
- **Experiment reruns** (2026-11-21, no CSV kept; migration 0024, `SequencePlatform.Experiments`): the platform's ports of two article
  experiments write the same CSV as their scripts on the same database, byte for byte. `gc-stratum`: 454 genomes today (437 in the
  article run), 21–39 s; same-GC genus AUC 0.662 vs GC 0.607. `protein-homolog` from its stored query set (301 proteins as 12,924
  profile numbers, 108 kB, no sequence): scoring pass 450–491 s on 8 threads, so about half an hour on the 2-vCPU server (extrapolated);
  weighted score own genus removed 64.4% top-1 (65.9% in the unweighted article run), rule still passes.
  Phase 2 (2026-11-22), four more, each byte for byte against its script on the live database (line endings aside); local times on
  4 cores / 8 threads, server about 4× (extrapolated). `e5-habitat` 3–5 s: 82 / 26 genera, also identical to the round-1 CSV.
  `e2-phage-host` predictor A 18 s: 7,461 phages (4,419 in round 1), top-1 0.057 vs GC 0.023 vs the commonest host 0.128.
  `wrap-around` 27–30 s: AUC 0.904 → 0.934, identical to the article CSV. `neighbour-ranking` 195 s, peak 823 MB (its own profile cache):
  today's search (rotation and wrap-around added since) bacteria precision@10 0.229 → 0.293 re-ranked (51 better, 11 worse), viruses
  0.679 → 0.679 with reciprocal rank 0.921 → 0.862 (25 / 34), as `VirusRerank_Check.csv` found.
- **Storage**: database 7.7 GB before the short-gene layer (about 45% of the DNA as 2-bit), 12.2 GB after it. Genome levels as float16 halved the logical size but saved only
  54 MB on disk (TOAST already compressed float32). 85.8% of gene profiles are distinct, so deduplication doesn't pay.

## 4. Organizing organisms (Paper B section, or a note)

- **Whole-genome first-order Z-curve trees are GC trees.** They beat permuted labels, but NJ lays the bacteria out by GC.
- **Karlin ρ\* beats the Z-curve for trees and relatives**: genus AUC 0.966 vs 0.876 for window summaries; UPGMA recovers 76 / 37 / 8
  GTDB genera / families / phyla of 150 / 99 / 24 against 25 / 16 / 6. Within a family Spearman with GTDB distance 0.616 vs 0.543.
- **The complete second-order Z-curve equals Karlin exactly** (`S52e_GapDecomposition.csv`, `S52c_*.csv`): Z-curve means and lag-1
  covariances rebuild the dinucleotide table; log ρ\* in Z-curve axes is a rotation (same trees, map |r| = 1.000000). Dropping the 7
  neighbour coefficients is what made the incomplete form trail. Windowing it adds nothing.
- **Relatives service** (`S55_RelativesCheck.csv`): E. coli K-12's 10 relatives 9/10 Escherichia/Shigella, SARS-CoV-2's 10/10
  coronaviruses, 4–9 ms per query.
- **Map, not a periodic table**: 2-D PCA separates phyla somewhat better than GC + length (kNN purity 0.516 vs 0.465) but not genera.
- **Amino-acid CVTree** tracks GTDB far better than Karlin (within-family Spearman 0.842 vs 0.586, 320 bacteria). Hashed to 8,192
  dimensions it keeps that accuracy.
- **CVTree as the relatives signal** (2026-11-22, `cvtree_relatives_check.cs`, the 10 nearest for 500 queries per group among the
  public index genomes with amino-acid 4-mers): same-genus share CVTree vs log ρ\* 0.520 vs 0.387 for bacteria and archaea (GTDB;
  +13.3 points, 95% CI 11.3–15.3; family 0.664 vs 0.481), 0.607 vs 0.451 for viruses (NCBI; +15.6, CI 13.3–18.0). Removing the
  query's own species keeps the gap (+13.9, +15.9). Rounding to 16-bit changes almost nothing (identical lists 498 / 500 and
  487 / 500). Vectors for 15,314 + 28,570 genomes built in 51 + 81 s on 4 threads (server about 102 + 162 s, extrapolated), 0.25 +
  0.47 GB at 16 bits; one brute-force query 58 / 93 ms on one thread in this script. Built into `SignatureIndex` the same day
  (`CvTreeSignature`, 16-bit fixed point): the same shares to the fourth decimal, 10-nearest lists identical to float32 for 499 / 500
  and 493 / 500 (overlap 100.0%); in the index all 43,883 vectors (one virus row holds no word) build in 115 s on 4 threads (0.74 GB managed), and one relatives
  query takes 18 ms (bacteria and archaea) or 31 ms (viruses) median with AVX2, 150–170 ms before the AVX2 dot product and top-k scan.
- **CVTree gains most where the genome is smallest** (2026-12-22, `cvtree_relatives_check.cs --by-genes`, Check A of the predicted-CVTree
  card; 28,638 public virus vectors as the pool, 400 queries a band, NCBI genus, own species kept). Same-genus share among the 10 nearest,
  CVTree vs log ρ\*, by stored gene count: **1–2 genes 0.468 vs 0.286 (+18.2, CI 14.9–21.4; 9,924 records), 3–5 genes 0.586 vs 0.269
  (+31.7, CI 28.5–35.1; 3,468), 6–20 genes 0.666 vs 0.423 (+24.3, CI 21.5–27.3), over 20 genes 0.682 vs 0.631 (+5.1, CI 3.2–7.0;
  12,188)**. Family share follows (1–2 genes 0.550 vs 0.391; 3–5 genes 0.737 vs 0.434). So a composition vector over two or three
  proteins is not noise: it is log ρ\* that collapses on small viruses (0.27–0.29), while CVTree holds, and the two converge only on
  large genomes where log ρ\* has enough dinucleotide statistics of its own. The check's own prediction — that CVTree would be worthless
  with so few proteins — was wrong, and the opposite is true. Caveat: `protein_kmer.gene_count` counts stored genes (50 aa and up) while
  the k-mers are counted over every usable CDS, so a band's vectors may rest on more proteins than its label says.
- **A CVTree vector from predicted proteins ranks like one from annotated proteins** (2026-12-22, `gene_finding_check.cs
  --cvtree-predicted`, Check B of the same card; 160 records of the 200 annotated eukaryote-infecting RNA virus genomes, ranked over the
  28,638 public viral vectors, own record and own species excluded). Same-genus share among the 10 nearest: **annotated 0.572, predicted
  0.597, the record's own stored vector 0.572, log ρ\* 0.305**; same-family 0.655 / 0.686 / 0.662 / 0.482. So the predicted vector beats
  the fallback by **+29.2 points** and is level with the annotated one (+2.6, no CI computed, so read the two as equal on this sample).
  With the species kept, the predicted vector puts the record's **own curated vector first for 97.5%** of records and in the 10 nearest
  for 100%: it points at its own genome. Prediction finds more ORFs than PATRIC's judged set (median 2 against 1 per record), which is why
  it is not behind. The `stored` arm ranking identically to `annotated` (0.572 both) shows the short-CDS caveat above changes the vector
  but not the ranking.
- **Eukaryote pilot**: on 297 assemblies (one per family) the signature keeps classes and orders together (5-nearest purity 0.53 and
  0.21 against shuffles 0.08 and 0.014) and beats GC + length at every rank.

## 5. What the profile can't do (P9; `docs/article/method-scope.md`)

| Question | Result | File |
|---|---|---|
| E1: flag mislabelled or contaminated genomes | **Fail.** AUC 0.476–0.545, no better than GC + length; flags are endosymbionts and extreme GC | — |
| E1b: the same on amino-acid CVTree, keys fixed (round 2) | **Pass, mostly thanks to the key.** GTDB family differs, minority families only (388 / 7,788): CVTree AUC 0.759 (0.730–0.785), log ρ\* 0.727, GC + length 0.667; top-1% precision 60% vs 19% vs 1% (enrichment 12.0 / 3.9 / 0.3). CheckM poor fails for all arms (0.536–0.553). Genus-isolated positives (102, context): 0.826 / 0.835 / 0.746, enrichment 37 / 7.9 / 0. 74 of the top 200 still have GC < 0.35 or > 0.65 | `p9_e1b_cvtree.cs` |
| E2: a phage's host genus | **Weak pass.** Top-1 0.057 vs GC 0.024, but always guessing Escherichia gives 0.110. Shared-sequence localization: 0/200 | `P9_E2_*.csv` |
| E2 follow-up: longer k-mers | 6-mers lift host top-1 from 0.150 to 0.256; 6-mer counts are now stored | `P9_KmerCheck.csv` |
| E2b arm A6: host from 6-mer frequencies (round 2) | **Pass.** 7,461 phages, 228 host genera, 2,542 stored genera. Top-1 genus: 6-mers 0.212, log ρ\* 0.057, GC 0.023, always the commonest host 0.128, shuffled labels ≤ 0.024. Macro over 86 host genera with ≥ 5 phages: 0.192 / 0.060 / 0.009 / 0.012. 6-mers minus log ρ\* +0.155 (CI 0.146 to 0.165), macro +0.132 (0.114 to 0.154); 6-mers now also beat the commonest host (+0.084, CI 0.076 to 0.092). 2 min. Served on request since 2026-12-10 (C4a, `GET /api/sequences/{id}/host-guess`, for uploads): `PhageHostIndex` (Core), which the script now uses for folding and distance, gives the same five genera in the same order and the same distances for all 11,895 published findings; 14,490 host genomes in 124 MB, loaded in 33 s | `p9_e2b_phage_host.cs` |
| E2b arm C: shared genes through gene profiles | **Dropped before the run** (`p9_e2b_check.cs`, 200 phages, one per host genus): 14.8% of phage genes have a protein family (stop under 20%), and scoring every phage gene against every cellular gene of its length would take about 16.5 h for 200 phages (limit 2 h). Context: shared families alone guess the host genus in 0.150 of the 200, log ρ\* 0.060 | — |
| E3: genomic islands | **Fail.** Window detector F1 0.128 vs 0.153 for GC alone; x and y dilute GC | `P9_E3_Islands.csv` |
| Inserts between two genomes | 72.5% of inserts ≥ 10 kbp at 2.27 false calls per Mbp; same-GC donors missed | `P9_InsertCheck.csv` |
| E4: CpG depletion from stored counts | **Pass.** Vertebrates' ρ\*(CG) Q3 0.494 below insects' Q1 0.950 and fungi's 0.822. Rerun on all 603 stored eukaryotes (2026-12-04, server run; 41 vertebrates, 29 insects, 180 fungi): still pass, 0.492 below 0.923 and 0.809 | `P9_E4_CpG_*.csv` |
| E5: habitat beyond genus and GC | **Pass.** 82 of 108 genera above the within-genus shuffle (p 3·10⁻⁸) | `P9_E5_Habitat.csv` |
| E5b: the same with richer signatures (round 2) | **No challenger beats log ρ\*; E5 stands.** Same 108 genera (3,744 genomes), same shuffles for every arm. Excess over the shuffle > 0 in: log ρ\* 81, 6-mers 83, amino-acid composition 80, CVTree 82, GC 73. Paired against log ρ\* (better / worse, sign test, pass p < 0.017): 6-mers 52 / 54 (p 0.62), amino-acid 61 / 47 (0.11), CVTree 65 / 43 (0.021; mean excess +0.010). On GTDB genus (79 genera, context) CVTree's edge shrinks to 43 / 36 (p 0.25, +0.002): what it adds is mostly finer ancestry. 80 s | `p9_e5b_habitat.cs` |
| Somatic mutations (tumour vs normal) | Invisible: 100 per Mbp moves the score by 0.00028, 9–620× below the closest strain pair | `SomaticMutationRate.csv` |
| Protein search by back-translation | No-go (section 2) | `R6b_*`, `R6d_*` |

Summary: 500 bp windows give identity only over many windows (≥ 10 kbp, localization). Below that they give composition.

Round 2 corpus (S9.9, 2026-11-12): live database, records ≤ 61,841, fingerprint `9a0baea856543d97f121ba45900d82c5` (eight table
hashes, checked by every round-2 script, about 40 s; archive `sequence_platform_2026-11-12_P9b.dump`). 47,306 genomes, 170 excluded
as partial: cellular 15,314 (all with 6-mers, amino-acid 4-mers and gene profiles), viral 31,405 (all 6-mers; 28,570 with genes),
eukaryotic 587 (no 6-mers; 131 with genes). Since 2026-11-25 there is no frozen corpus: the scripts read the live database (every
public record) and record its fingerprint, so a rerun gives similar numbers, not the same; these round-2 numbers stay reproducible from
the archive dump. That day the live corpus was 47,364 genomes (`1db863b5…`, hashed in UTC), unchanged for ids ≤ 61,841 except one annotation key no
experiment reads. `p9_corpus.cs` writes `P9_Corpus.csv` (not committed).

E1b checks (`p9_e1b_check.cs`, 2026-11-12, round-2 corpus, provider families with ≥ 5 genomes). **E1's GTDB key was mostly
renames**: 87.0% of its 3,030 positives sit in provider families where most genomes are positive (Lysobacteraceae vs Xanthomonadaceae,
Corynebacteriaceae vs Mycobacteriaceae, ...), which no neighbour score can flag; 388 positives in 68 families are a minority in
theirs, and 102 in 33 families are a minority in their genus too (genus-wide moves such as Bacillaceae splits drop out). CheckM poor:
3.9% wholesale, 1,161 minority positives in 203 families. Viral NCBI family differs: 322 positives, 202 minority but in 11 families
(Pestivirus out of Flaviviridae alone is 152), 33 isolated: not testable. Timing at 2,000 genomes (hashed CVTree 8,192, k = 10 cosine,
4 threads): cellular 0.9 s read / 9.8 s build / 9.8 s kNN, viral 0.5 / 8.3 / 9.8 s; extrapolated 10.9 min cellular, 35.3 min viral.

Group-contrast runner for visitors ("can log ρ\* tell A from B?", kNN share AUC with bootstrap CI, shuffle null, GC + length
baseline; `contrast_check.cs`, 2026-11-12): **stopped.** Statistics sound: E5 replay passes (46 genera, excess > 0 in 40, < 0 in 6,
p 1.6·10⁻⁷) and random halves of 121 genera never "separate" (0 %; "beyond GC" alone fires in 5 %, so it must require "separates").
But 2,000 vs 2,000 takes 4.4 s at 4 and at 2 threads (limit 2 s; the sequential bootstrap and shuffles dominate, not the kNN), and only
about 7 real contrasts reach 50 genomes per side: 3 within-genus habitat pairs, 3 phage host-genus pairs; the other 22 counted are
Microviridae sample animals and a common name ("Tomato"). Per-contrast power is low: 6 of 46 replay genera separate on their own.
