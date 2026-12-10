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
