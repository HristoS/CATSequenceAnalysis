# Results

What the windowed Z-curve profile, the gene profiles and the platform built on them have shown, with the numbers. The CSVs kept
here back a manuscript table, a claim in `docs/article/`, a statement in `CLAUDE.md`, or an entry of the experiments page (`experiments.json`).

**How to read this file.** §1 genomes, §2 genes and protein search, §3 the catalogue as a system, §4 organizing organisms, §5 what the profile
can't do. §2 starts with an index; search for `### 2.` to jump. Code comments cite these section numbers, so keep them.

**Full text of condensed entries.** §2 was condensed on 2026-12-31 to rule, verdict, final numbers and limits. Every table and intermediate run is at
commit `e29646f`:

```
git show e29646f:results/README.md             # §2 in full
git show 5c31530:results/README.md             # lines closed before 2026-12-23, in full
git show f5cb655:results/README.md             # the per-file descriptions of the CSVs removed on 2026-11-12
git show f5cb655:results/S34_BandedSearch.csv  # any of those CSVs or trees
```

Code comments and documents that cite a CSV not in this folder refer to `f5cb655`. A script that isn't in the repository is at the commit that
`scripts/platform-checks/README.md` gives for it. "Scratch" scripts were never committed.

**Reproducing.** Library results come from `SequenceAnaliseTests` (output in `SequenceAnaliseTests/bin/Debug/net10.0/`, copied
here by hand). Platform results come from `scripts/platform-checks/` or `SequencePlatform.Ingest` on the local database, so they
depend on what the database held that day, and many can no longer be reproduced exactly (the downloads were deleted after ingest).
`raw/` holds the Mash and FastANI outputs that `ExternalBaselineComparisonBenchmark` reads (see `raw/README.md`).

Machine: i7-10510U, 4 cores / 8 threads. Corpora: 30 bundled bacteria (`data/genomes/`), 31 bundled viruses
(`data/genomes/viral/`), the cross-genus sets confirm64, 64b, 64c and 64d (`data/genomes/README.md`), and the local catalogue (BV-BRC and NCBI,
about 61,600 records by 2026-11). Intervals are 95%, from resampling genomes unless said otherwise. "Rule" means a pass rule fixed before the run.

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
| `ReportRetrievalClassification.csv`, `ReportRetrievalOperatingPoint.csv` | 8.8 | **Mash ranks better than the windowed profile**: AUC 0.969 vs 0.835 (same genus) and 0.802 vs 0.789 (same phylum); best F1 0.480 vs 0.229. **The second-order Z-curve is level with Mash** (added 2026-12-30): 0.948 and 0.872, best F1 0.625 and 0.672 |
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
- **The Mash rows were checked for bugs and have none** (2026-12-30, scratch script, no CSV). An independent scalar rewrite gives `Compare`'s
  score on all 435 pairs (largest difference 7.4e-8). Whole assemblies instead of the longest record, 8 kbp windows, either strand, a circular
  layout or the mean over offsets raise the AUC by at most 0.013 / 0.003. Mash's lead at genus is 0.133 (interval 0.006 to 0.322, 8 positive
  pairs) and at phylum 0.013 (-0.141 to 0.171), a tie. The second-order Z-curve against Mash, on whole assemblies (0.947 / 0.868): -0.022 (-0.095
  to 0.025) and +0.066 (-0.077 to 0.216), so neither is ahead. It reads the same dinucleotides as Karlin's signature, and it has no positions.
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
- **Soft window edges and carry: no-go** (W1, 2026-11-24, `SoftEdgeWindowBenchmark`, `CarryDiagnostics`; no CSV kept). Cross-fading
  each window with its neighbours (β = 0.1 / 0.25 of W), or carrying a fraction a of the previous window into the next (the author's
  version, a = 0.1–0.5), raises all-pairs AUC by ≤ 0.006 but lowers viral length-band ranking, find-similar's metric, by 0.006–0.015.
  Blending raises every pair alike (Spearman 0.998–0.9998 against today's pair scores): the order of pairs comes from composition,
  which blending keeps. From stored windows it is within 0.002 of a build from DNA, so no re-ingest is ever needed for it. Don't retry
  window blending without a new idea.
- **Markov chain over windows: no-go** (W2, 2026-11-24, `WindowMarkovBenchmark`; no CSV kept). 27 window states, transitions on both
  strands, Jensen–Shannon, 30 bundled bacteria: 0.836 / 0.786 against `Compare`'s 0.835 / 0.789 (rule +0.01). Window order is worth
  +0.014 over shuffled windows. The 8-state and composition-removed arms reach +0.04, with intervals including 0 (8 close pairs).
  Viruses (8–80 windows) and genes (3–6) have too few windows for a transition matrix.

## 2. Gene profile and protein search (Paper A, gene part)

| Entry | Status | In one line |
|---|---|---|
| 2.1 How the profile was found | done | Start-anchored windows with moments; means alone fail at catalogue scale |
| 2.2 The classic 9-number layer | **retired** 2026-12-03 | Paper A's accuracy numbers belong to it |
| 2.3 Codon profile, 27 numbers (W3) | built | Homolog top-1 38.2 → 65.7% on 64 new genomes |
| 2.4 Residue profile, 41 numbers (L41) | built, tuning closed | +8.3 points on an unseen set, +3.8 over the catalogue |
| 2.5 Shifted gene score | built, local only | +4.4 on confirm64c, +1.1 over the catalogue |
| 2.6 Learned homolog metric | parked | +4.9 where chosen, +0.9 over the catalogue |
| 2.7 Shifts for proteins under 100 aa | built | ±10 residues instead of ±50 restores the right family |
| 2.8 The protein null | built | E has a floor of about 0.03 |
| 2.9 What the axes mean | done | Codon position 2 x + y is hydropathy, r = −0.86 |
| 2.10 Membrane marks | built | Balanced accuracy 0.875–0.945 by kind of organism |
| 2.11 Gene names; storage order | built | Names informative for 54.7% of family-less eukaryote genes, 9–22% elsewhere |
| 2.12 Search speed, gene matching, GenBank uploads | built | PostgreSQL's transfer is most of a query |
| 2.13 Which gene finder for which record | built | Prodigal, except for eukaryote-infecting RNA viruses |
| 2.14 The RNA-virus ORF rule | built | 98.1% of genes found, 95.5% right gene first |
| 2.15 Genes from relatives (miniprot) | built | 85–88% of protein-search answers kept within a genus |
| 2.16 Our own start pickers | **closed** | Best 87.3% of lab-confirmed starts, Prodigal 94.8% |
| 2.17 Our own eukaryote gene finder | **closed** 2026-12-30 | 36.7 / 39.9% exact genes, AUGUSTUS 51% |
| 2.18 Start-tolerant layers, property profile, window metric | **closed** | None beats what is built |

### 2.1 How the profile was found

- **R6 → R6d, no-go** (`R6b_GeneAligned_Summary.csv`, `R6d_Pooled_Summary.csv`). Back-translating a protein and localizing it in
  genome windows reaches ≤ 3.3% top-1 (bacteria). Per-gene profiles over codon positions 1 and 2 reach 75.2% in one genome, but
  pooled over 30 bacteria only 42.5% at 1.5 kbp and 13.2% at 999 bp.
- **R6e/R6f**: the protein turned straight into an expected profile (mean over synonymous codons, exact for 17 amino acids) reaches
  50.2% at 1.5 kbp, which extrapolates to 31% at catalogue scale. Means alone stop there.
- **CDS sweep, the profile adopted** (`CdsSweep_Homolog.csv`, `CdsFollowUp_Search.csv`): per CDS, codon positions 1 and 2, windows
  of 500 bp of gene from the start codon, Legendre moments P0–P2 of x, y, z (9 numbers). From the protein alone: top-1 91.5% among
  16k genes (means: 50.2%), extrapolated 75.7% at catalogue scale (means: 8.1%). Orthologs 97.8 / 94.8 / 88.7 / 87.3% in O157:H7,
  Shigella, Salmonella, Klebsiella. 300 random species (225,827 genes): 97.0% top-1.
- **Storage** (`CdsPrecision_Search.csv`): 16-bit halves change no number (largest difference 0.0001); 8-bit costs 1.8–5.9 points
  (on these 9 raw numbers; whitened, 8 bits are free, 2.3).
- **Short genes** (`ShortProtein_Windows.csv`, `ShortProtein_Homologs.csv`): 50–499 aa get 5 equal windows, compared only with genes
  within ±10% of the length. Orthologs 84–90%. Under 50 aa (`ShortProtein_Under50*.csv`): exact gene 97.2 / 97.0% at 20–34 / 35–49
  aa, orthologs 81.1 / 70.4%; wider bands change nothing. Passes, not built (needs a BV-BRC re-download).
- **The moment values are pinned by tests** (`ZCurveGeneProfileTests`): hand-computed values for constant, step and middle-bump windows, and an
  independent prefix-sum computation of all 9 numbers to 1e−9.

### 2.2 The classic 9-number layer (retired; Paper A's current numbers)

Measured on 58,141 BV-BRC records plus 131 annotated eukaryotes, 64.3M genes ≥ 50 aa, 6.14 GB. The layer was dropped by migration 0027 on
2026-12-03, so these numbers describe neither today's local search (residue layer with shifts) nor the server's (codon layer).

- `ProteinSearch_CatalogueV2.csv`: 301 proteins, from the protein alone. Right family (PGfam) first in 100% in every length band, **counting the
  query's own gene**; exact gene first 95.0 / 95.2 / 90.0 / 88.1 / 71.7% at 50–99 / 100–166 / 167–332 / 333–499 / 500+ aa. Through the API, median
  5.9 s (2.3–8.0 s); hosted (2 vCPU) median 7.4 s with the same accuracy. The first check (`ProteinSearch_Catalogue.csv`) spent 19.6 s of
  20.7 s reading and decoding.
- `S7T_FullPass.csv`: eukaryotes from their CDS files, 2.25M genes, 209 MB; self-search 96.4% first or tied (yeast 100%).
- **Homologs, own genes left out** (`ProteinHomolog_Check.csv`, 157 proteins with a PGfam): own gene removed 84.5%; own genus removed 65.9% top-1,
  79.3% top-10 (55.6–86.7% by band).
- **G4, tuning the family search: rule failed, tuning stopped** (`ProteinFamily_Diagnostic*.csv`; 1,143 proteins of 64 genomes, 989 with a family
  outside their genus). Family top-1 **64.1%**. The best choice, "best hit with a family", gains +3.1 points on the test half (CI +1.6 to +5.0; rule
  +5) and +1.4 (+0.8 to +2.0) on new genomes. P0 alone 21.8%, P0 + P1 52.8%, so P2 carries signal. Of the 355 misses, the right family is at rank
  2–10 for 139, 11–200 for 150, below for 66; the top hit has no family for 93.
- **G7, weights 1 / variance: +1.3 points of exact top-1** (85.3 → 86.6%, CI +0.4 to +2.3; 1,268 proteins of 57 new genomes;
  `ProteinWeights_Confirm*.csv`), under the rule's +2; family top-1 −0.5 (−1.8 to +0.7) from 61.4%. Adopted anyway on 2026-11-20 by the author's
  decision, for a small and consistent gain. The paper has to say so.
- **G8, offsets** (`ProteinOffset_*.csv`): 341 of the 355 misses have both proteins from BV-BRC; the true pair is a divergent homolog (identity quartiles 33 /
  48 / 62%), 77% with inner indels, 26% with an N-terminal offset of 10 aa or more. 47.8% of misses flip at the best offset but 45.7% already at offset 0
  (regression to the mean), so offsets add only 0.7–1.4 points. Moving to the best offset lowers the true pair's d² of P1 by 28%, of P2 by 34%, of P0
  by 12%: an offset damages the moments, not the means. z separates least (59% against 65% for x and y).
- **G9, homologs in the library** (`ProteinHomologRanking.csv`; 300 proteins of the 30 bundled bacteria, homology by alignment: Rost's HSSP curve + 5 points
  over ≥ 60% of the shorter protein; 215 with a homolog): homolog top-1 48.4%, top-10 65.6%. **By the best homolog's identity: under 40% 13%, 40–60%
  32%, 60–80% 83%, 80–100% 98%.** Free shifts of ±30 aa lose 6.0 points (−11.2 to −0.9) over every gene (rescoring a short list is another matter, 2.5).
- **G10, why the own gene isn't first** (`ProteinExactMiss_*.csv`, G4's proteins): own gene first 83.1%, top 10 96.4%; **right protein first (own gene or an identical or
  near-identical protein) 97.5%**, 99.2% weighted. Of 193 misses, 58 are identical proteins (≥ 99% over ≥ 95%), 106 near-identical (≥ 90%), 18 homologs, 7
  unrelated; 159 winners sit in the same genus. 192 queries (17%) tie exactly. 500+ aa is the weak band: own gene 66.1%, right protein 90.3%.
- **G11, a symmetric homolog key at catalogue scale** (`ProteinHomologKey_*.csv`, 989 proteins, weighted): PGfam top-1 **64.2%** (59.2–69.0%), homolog top-1
  **72.2%** (67.3–76.7%; by band 80.0 / 70.3 / 78.5 / 76.9 / 59.8%). The same-PGfam gene isn't detectably homologous for 0.9% of hits and 17.8% of misses (+16.9
  points, +12.1 to +21.4), so misses are partly label noise. By identity: under 40% 40%, 40–60% 51%, 60–80% 82%, 80–95% 98%, 95%+ 100%; the low bins are optimistic
  by construction, so use G9's there.
- **PGF_08225224 is "hypothetical protein"**, a catch-all family. Every PGfam-based figure here and in 2.3–2.4 counts it as a family; only 2.6 and 2.7 were
  recomputed or drawn without it. To clear it, rerun `protein-homolog` without that family.

### 2.3 Codon profile: 27 numbers per window (W3, W3b; built, `ZCurveCodonProfile`)

The 9 numbers average codon positions 1 and 2 together and lose which position-1 base goes with which position-2 base, the pairing that nearly
fixes the amino acid. The 27 are P0–P2 of each position apart, plus the 9 position-1 × position-2 axis products.

- **W3, the terms** (2026-11-24, `ProteinMomentCreditBenchmark.CodonPairTerms`, G9's corpus, own genus removed, 199 queries): homolog top-1 44.2% for the 9;
  57.3% with the pair means, 55.8% with the positions apart, **61.8% with both (+17.6, +8.9 to +27.1)**. Exact top-1 unchanged (97.0 → 96.3–96.7%).
- **W3b, confirmed on 64 new genomes** (confirm64, `CodonConfirmation`, 382 queries): **38.2 → 65.7% (+27.5, +23.7 to +31.3)**, every band +20 to +36, bacteria +27.2,
  archaea +30.4, eukaryotes 6.7 → 26.7% (15 queries). Exact top-1 98.3 → 98.4%. Rule ≥ +5: go.
- **W3c, which of the 27 matter** (`CodonFeatureImportance`): the pairs (−5.8) and position 2 (−10.2) are needed; by axis x −9.2, y −8.3, z −2.4. A picked 18
  keeps 88% of the gain (rule 90%): no-go. The author kept all 27.
- **W3d, compression** (`CodonCompressionAccuracy`, `CodonScoringSpeed`): truncation fails (PCA-21 −2.9, PCA-18 −4.4, PCA-12 −11.7; Hadamard no better). **8 bits
  are free after whitening**: 27 B a window. AVX2 int8 scores 11.8 ns a gene-window against 58.5 for scalar float16 (4.95×), top 50 identical. Decoding rows and
  the length rule dominate end to end, so whole rows gain little (69.7 against 77.9 ns).
- **Constants** fitted on a catalogue sample (`codon_constants_fit.cs`: 300 BV-BRC sources plus 1 eukaryote, 2.18M windows; step 0.0335). Changing them means
  re-encoding the layer.
- **The whole catalogue** (2026-12-02): 58,291 records, 66.6 M genes, 9.28 GB (1.46× classic), 5.4 h for 43,727 BV-BRC genomes and 83 min for 134 eukaryotes;
  `verify-genes` 0 mismatches. Trial self-search: right gene first 99.5% of 612 proteins.
- **Catalogue check: its stop rule was hit and the author switched knowing it** (2026-12-03, `codon_catalogue_check.cs`, 301 proteins, 157 with a PGfam). Genus-removed
  family top-1 **64.4 → 73.3% (+8.9, +4.6 to +14.0)**, top-10 78.5 → 88.9%. Right gene first 88.0% on both, but −1.7 at 333–499 aa and −3.3 at 500+ aa (1 and 2
  proteins; rule ≤ 1 point). In all 9 disagreements a same-length gene of the same genus outscores the own gene. Right gene *or a stand-in* first: 98.7% on both. Time
  1.33–1.38× the classic layer's (13.1–13.5 against 9.5–10.2 s).
- **The classic 9 are rebuilt exactly from the 27** (`MixedMoments`, tested to 1e-12). On 58,291 stored records the difference is 0.7–0.9% of each feature's spread.
  The classic table was then dropped (migration 0027); the `protein-homolog` rerun gave a byte-identical CSV. The corpus fingerprint hashes
  `gene_profile_codon` since, so it differs from every one recorded before.

### 2.4 Residue profile: 41 numbers per window (L41; built, `ZCurveResidueProfile`; tuning closed)

The 27 as `ZCurveCodonProfile`'s own int8 bytes, plus 14 numbers at 4 bits: P0–P2 of the shares of four amino-acid groups (LVIMC, AGSTP, FYW, EDNQ; KRH is the
rest) and the helix and strand hydrophobic moments. 34 B a window.

- **The groups help beside the 27, not alone** (2026-12-16, `AminoGroupConfirmation`, confirm64, 396 queries): the 27 63.4%, groups alone 56.8%, **both 68.4%
  (+5.1, +2.1 to +8.1)**, exact top-1 unchanged; 500+ aa +13.9. Spreading residues by BLOSUM62 is worse (60.6%); leaving out the first codon gains nothing (−0.3).
- **They have to be stored** (`AminoGroupStorageControl`): means rebuilt from the 27 reach only +1.5 of the +5.1. New information: the exact amino acids behind TT, TG
  and AG, and the groups' trends and curvatures (10.7 points at 500+ aa).
- **Helix and strand moments: +2.6 more (+0.8 to +4.2)** (`AminoHelixPeriod`): the hydrophobic moment of 11 residues at 100° and 180°. Cys as its own group (+0.5) and a
  charge split (+0.8) were dropped.
- **The layout** (`LayoutConfirmation` on confirm64b, `JointDrop` on confirm64c, unseen). L41 over the 27: confirm64 +7.5, confirm64b +5.8, **confirm64c +8.3 (+5.4 to
  +11.3)**; 500+ aa +11.6, bacteria +8.1, archaea +12.5; eukaryotes too few. **Nothing can leave together:** 35 numbers lose 1.5 on the unseen set, 26 lose 10.0. Groups that
  look droppable one at a time stand in for each other. The pairs are the most needed group (−3.8 / −5.9).
- **Bits** (`BitDepth`): all 41 at a tight 4 bits (step 0.36, clip 2.52 sd) match int8 within 0.5 to 1.2 points. **Built as the mixed layout** (2026-12-17, `LibraryLayout`): the
  27 stay exact int8, so `ToCodonProfile()` is a byte copy and every reader of the 27 gets identical numbers. **+7.5 over the 27 (+4.9 to +10.4)**, −0.7 against double.
  An all-4-bit layer changed the readers (membrane marks in viruses 0.904 → 0.888), which is why it was left.
- **Constants** of the 14 fitted on the codon constants' sample (`residue_constants_fit.cs`), within 2.3% of the confirm64 fit.
- **Over the whole local catalogue** (2026-12-18, `residue_catalogue_check.cs`, 161 BV-BRC proteins, codon against mixed residue): genus-removed family top-1 **73.7 → 77.4%,
  +3.8 (+0.9 to +6.7)**, about half the corpora's gain; right family first 100% on both; right gene first 88.4 → 93.7%; median time 14.6 → 17.6 s (1.20×, rule 1.6×). The earlier
  all-4-bit layer: +3.7 (0.0 to +7.9), 13.4 → 10.4 s. 58,344 records, 1,982,468 rows, 10.4 GB, 0 mismatches.
- **Tuning is closed** (2026-12-18, three corpora pooled, about 1,200 homolog queries; rule ≥ +1 point with the CI above 0, no corpus negative). Nobody passed:
  - *weights* (`ResidueWeights`): raw units −2.2 (−3.9 to −0.5); refitting on each corpus +0.0; the 14 × 0.5 −3.4, × 2 −3.0, × 4 −7.7;
  - *the 14's step* (`ResidueStep`): 0.30–0.48 within +0.1 to +0.5; 5 bits +0.7 (−0.2 to +1.6);
  - *content* (`ResidueContent`): charge beside the groups +0.6 (−0.7 to +1.8), moments over 19 or 7 residues −0.4 / −0.5. The 27 alone −7.3.

### 2.5 Shifted gene score (built, `ShiftedGeneScore`; local only)

The best 200 genes of a search are scored again with each query window free to slide along the protein: cost 0.2 a residue moved relative to the window before, the
first window free, range ±50 (±10 under 100 aa, 2.7). Stored genes don't change. Null method version 8.

- **The ceiling** (`aligned_cut_ceiling.cs`, step 0): cutting the query along its true alignment puts the right gene first for 67.9 / 68.8% on *P. oryzae* / *A. fumigatus*, from 54.9 / 55.2%.
  Another 15 / 16% are never compared, because of the length band.
- **What the settled setting gains** (2026-12-29, `shifted_gene_score_check.cs`, `ProteinMomentCreditBenchmark.ShiftedWindows`, each unseen set judged once):
  - two unseen fungi: right gene first 54.9 → **60.6%** and 55.2 → **60.9%** (+5.7 each, rule +5);
  - confirm64c: homolog top-1 72.2 → **76.7%** (**+4.4, +0.8 to +7.8**), exact top-1 unchanged at 99.06%;
  - **the catalogue: +1.1 (+0.1 to +2.3)** of genus-removed family top-1 (2.6, step 3), +1.8 from 100 aa up.
- **Why this shape.** A free first shift is a moved start; dear wandering keeps impostors down among many candidates. Cheap wandering (cost 0.02) gains +7.1 / +7.3 on the fungi and
  loses 0.8 on confirm64, so a setting tuned on one genome is too generous for a catalogue.
- **The job holds the protein** (`search_run.query_protein`, deleted when it ends), because recutting from stored 5-residue windows would keep 93% of the fungal gain but half of the
  cross-genus one (+1.0, −1.0 to +3.1).
- **Time:** 28.2 ms a query, 22.4 of it rebuilding the windows per shift; negligible beside the catalogue read.
- **Traps in the benchmark.** Baselines move between runs (0.6858 / 0.6944 / 0.7209 on confirm64; 72.2 and 73.3% on confirm64c), because a query counts as reachable only if some arm's
  winner was aligned: compare paired gains within one run only. 32 test genomes can't certify 2 to 3 points (±3.5); pool two sets.
- *Limits:* a query much longer than the gene can't be reached by ±50; archaea lost 1.6 points on 62 queries at the earlier setting.

### 2.6 A metric learned from how homologs differ (parked 2026-12-31)

The author asked whether how related genes evolve can be learned. The metric A is the second moment of whitened window differences between homologs (41 × 41, off-diagonal × 0.9), and the
score is taken under its inverse (`ProteinMomentCreditBenchmark.FamilyEvolution`, `.FamilyConfirmation`, `.FamilyShifted`; `metric_catalogue_check.cs`).

| Step | Queries with a homolog | Gain of A |
|---|---|---|
| Every candidate, the sets it was chosen on (confirm64 + 64b) | 820 | +4.9 (+3.2 to +6.8) |
| The same, confirm64c | 409 | +4.9 (+1.8 to +8.3) |
| Step 1: over the shifted score on the best 200, chosen sets | 825 | +3.3 (+1.5 to +5.1), to 76.6% |
| Step 2: the same, confirm64d, unseen | 869 | +2.2 (+0.2 to +4.1), 76.3 → 78.5% |
| **Step 3: the same, over the catalogue** (genus-removed family top-1) | 1,953 | **+0.9 (−0.1 to +1.9)**, 85.0 → 85.9%: under the bar of +2.0 |

- **Parked by its rule.** Each estimate is smaller than the one before. Without the 186 queries of the "hypothetical protein" family (PGF_08225224) it is +0.6 (−0.3 to +1.5).
- Only 50–99 aa gains clearly (+2.8, +0.4 to +5.4), where the shifted score itself went wrong (2.7).
- On confirm64d the shifted score gains +3.1 (+1.1 to +5.2) over the first pass, and the whole pipeline +5.3 (+3.1 to +7.6).
- The covariance carries the gain (per-number weights: +0.6, −0.7 to +1.9). **Scoring against the top hits' family fails**: k = 2 about 0, k = 4 about −6 with exact top-1 −3 to −4.
- The short list of 200 costs nothing: it holds a homolog for 95.3–96.0% of the queries that have one. The stage's time wasn't the obstacle (7.3 to 22.0 ms).
- *Reproduce:* 2,401 drawn proteins of 100 genomes in `data/genomes/catalogue_queries/queries.tsv`. Anything chosen on them, or on confirm64c or 64d, needs a fresh draw. First-pass 83.9% here isn't
  comparable with 77.4% in 2.4 (another query set).

### 2.7 Shifts for proteins under 100 aa (built 2026-12-31, commit `e29646f`)

- **The defect** (found in 2.6's step 3): with the exact gene in the catalogue, right family first fell from 99.6 to 93.1% at 50–99 aa under ±50 shifts. A range of ±50 slides every window off a 50–66 aa
  protein, where it reads empty, and an empty window is the same point for every query, so a few genes without a family won. In 28 of 28 losses the winner read 89.8% of each window from outside the
  protein, the own gene none. 35.8% of queries at 50–59 aa lost their own gene, 6.7% at 60–66 aa, none from 67 aa.
- **The fix, chosen on a fresh draw** (`short_protein_fix_check.cs`, 1,136 proteins of 100 other genomes, no hypothetical proteins):

  | 50–99 aa | Right family first, own gene kept | Genus removed, family top-1 (713) |
  |---|---|---|
  | First pass, no shifts | 99.9% | 80.8% |
  | ±50, as before | 94.2% (−5.7, −7.0 to −4.5) | 79.1% (−1.7, −3.8 to +0.4) |
  | **±10** (the same result as "at most half a window empty") | **99.9%** | **83.0% (+2.2, +0.5 to +4.0)** |

  At 50–66 aa alone right family first was 79.8% under ±50 (−20.2, −24.6 to −16.1), as in the first draw (−20.3). From 100 aa no fix changed any query's outcome.
- **Built:** `ShiftedGeneScore.RangeFor`; null version 8 rebuilt (26 buckets, 82.3 min under load). A rerun of the finished search reproduced the table, and 12 of 12 `ProteinSearch.SearchAsync` replays matched.
- *Limits:* ±10 was chosen on that draw and there is no third one. A strict ban on reading outside the protein would also stop what shifts are for, a moved start. Fungal starts move further than ±10. Whether
  the impostors carried a significant E wasn't measured.

### 2.8 The protein null

- **Classic layer** (`ProteinNull_Check.csv`, retired): p and E from 411 real proteins scored against genes of other families. E < 0.01 at the best same-family hit for 63–71% per band (333–499 aa
  46%). This was the classic score on a 0..1 scale; it does **not** hold for the layers in use.
- **Codon and residue layers** (2026-12-21, `protein_null_range_check.cs`, 390 proteins, 1.56 billion other-family pairs a layer). Versions 3–5 binned the score on 0..1, where every pair fell in bin 0, so they
  are stale; the score is 1 − a whitened distance, and pairs span −18.6 to −0.35 (codon) and −20.2 to −0.6 (residue). The grid now runs from −25 to 1: versions 6 (codon), 7 (residue), 8 (shifted).
- **Homologs separate:** p ≤ 0.01 for 98.6 / 97.2% with the genome / genus removed, median log10 p −7.6 / −7.0; 0 of 52 buckets miss the rule.
- **E has a floor:** most homologs lie beyond every null pair, so E ≈ 1 / (proteins in the bucket's sample), about 0.03 with the stored 30. E ≤ 0.01 is reached by none. Lower needs a much bigger sample or a
  fitted tail.

### 2.9 What the axes mean for the protein

2026-11-22, `AminoAcidAxisProperties` and `WindowAxesTrackWindowHydropathy`; no CSV kept.

- Over the 20 amino acids, codon position 2's expected x + y (A against T) tracks Kyte–Doolittle hydropathy: **r = −0.86** (Spearman −0.83, p < 0.001); x alone −0.72, y alone −0.64, z −0.02. Position 1:
  nothing significant.
- On real windows (22,451 genes, 6 bundled bacteria): mean −0.84, trend −0.77, curvature −0.75 at 500+ aa; −0.82 / −0.75 / −0.75 at 50–499 aa; z −0.10 to +0.06.
- So a window's mean is the stretch's hydropathy, and its trend and curvature are how it changes over about 166 residues. This follows from the genetic code and holds for any coding sequence; that homologs
  conserve the profile is the literature's claim.

### 2.10 Membrane marks (built, `GeneProfiles.MembraneRule`)

`gene_class_check.cs`; classes from BV-BRC product names, fixed before scoring; trained on half of the protein families within half of the phyla, tested on the others.

- **The profile separates membrane from soluble proteins for unseen families and phyla** (1,000 genomes, one per GTDB genus, classic 9 numbers): against translation machinery AUC **0.983** (0.971–0.991), x + y alone
  0.977, GC + length 0.696; against ordinary enzymes (531,190 genes) **0.955** (0.932–0.971), 0.930 and 0.534 (`GeneClass_*.csv`). Nearly all of it is one hydropathy number: Kyte & Doolittle's result surviving
  166-residue windows, not new biology.
- **Read at codon position 2 alone** it is better (2026-12-04, held out): bacteria 0.871 → **0.913** balanced accuracy (difference +0.041, +0.039 to +0.044). Position 1 carries little (0.617) and only dilutes it. **Shipped
  rules**, each the best its check found:

  | Kind | Rule | Balanced accuracy, before → now | Marked genes that are membrane |
  |---|---|---|---|
  | Bacteria | mean −(x₂ + y₂) ≥ 0.191 | 0.871 → 0.913 | 0.833 at the cut fitted on half the families |
  | Archaea | the bacterial cut | 0.921 → 0.945 | 0.737 |
  | Viruses | peak window ≥ 0.418 | 0.844 → 0.908 | 0.650 |
  | Eukaryotes | model on the 27 means, ln length and the peak | 0.869 → 0.910 | 0.660 |

  Shipped cuts are refitted on all labelled genes. Platform against script on 1.09 M genes: 0 marks differ.
- **A GC-adjusted cut** gains 0.913 → 0.937 but lowers precision in GC-rich genomes (0.801 → 0.781), so by its rule the fixed cut stays. Adopting it for GC-poor genomes needs its own card.
- **On the classic 9 numbers, before that** (Paper A quotes these): archaea at the bacterial cut AUC 0.968, balanced accuracy 0.918; eukaryotes AUC 0.911 (0.905–0.917), 0.810 at that cut and 0.869 with
  their own fit; viruses AUC 0.898 by the peak window, balanced accuracy 0.844. GC-rich bacteria: 8.5% of soluble genes marked, 13.8% on the 9 numbers.
- **Not families:** same-family pairs give AUC 0.49–0.53, so the profile places a gene on a physicochemical axis, not in a table of families.
- *Limits:* single-helix membrane proteins can't be labelled from names; labels come from names; eukaryote membrane genes score about half as hydrophobic as bacterial ones (0.066 against 0.148), and why isn't known
  (dilution by other windows was checked and doesn't explain it); 90% of the viral membrane genes are holins.
- *Trap:* since migration 0027 `GeneProfiles.ReadAsync` returns the 27; scripts that average with the 9-number stride read the wrong numbers.

### 2.11 Gene names and stored order

- **How many names say something** (2026-11-22; rule: store a group's names if ≥ 40% of its family-less genes get an informative one): viruses 21.7%, bacteria 18.0%, plasmids 15.2%, archaea 9.1%, NCBI eukaryotes **54.7%**
  (RefSeq 81.2%, others 30.7%). The rule passed for eukaryotes only; the author chose to store names for all (D8). No family at all: 83.6% of viral genes, 17.8% bacterial, 18.4% plasmid, 32.7% archaeal.
- **Genes that share a start** (2026-12-04): names are read by position in the stored profile's order, and a gene pass could swap them within a group spanning length buckets (970 BV-BRC genes, 28,846
  eukaryote genes at risk). No stored name was wrong (345 groups checked right, 0 swapped), and the passes now build on `GeneProfiles.InStoredOrder`.

### 2.12 Search speed, gene matching, GenBank uploads

- **Where a query's time goes** (`SearchBreakdown_*.csv`, classic layer, native Windows): pooled buffers and scoring in place cut the time above the transfer floor by 58% (end to end −12%, 2.8–7.8 s); PostgreSQL's
  transfer is 74–92% of a query. Clustering rows by bucket: read −17–18%. An exact early stop gained nothing (`_EarlyStop`, reverted).
- **Keep the database in Docker with the services.** A container reading the host's PostgreSQL through Docker Desktop gets 13–21 MB/s against 68–366: protein search 3.6–16× slower, streamed localization 1.7–5.8×, cached 1.2–2.0×.
  Container to container a 1.14 GB table reads in 5.7 s, native 6.0 s, Windows to container 10.0 s, container to host 47 s. After the move protein search took 1.7–4.1 s (classic layer).
- **Median protein-search times measured since** are for other layers and a busier machine, so they don't form a series: codon 13.4 s and all-4-bit residue 10.4 s (2026-12-17); codon 14.6 s and mixed residue 17.6 s
  (2026-12-18). No idle-machine figure exists for the current layer with shifts.
- **Gene matching by reciprocal best hits** (`GeneMatch_Check.csv`), for genes without a family. Same-name agreement 99.7% (*Podospora*) and 92.9% (*Nelumbo*) against 0.5 and 0.2% by chance; on the codon layer 99.73 and
  92.94% with 1.6 and 2.6% more pairs, 3–4× faster. All pairs at once: E. coli K-12 × O157 0.23 s on 8 threads (3,566 pairs), K-12 × B. subtilis 0.15 s, two *Podospora* 2.01 s; refused past 200 M gene × gene.
- **A GenBank upload fits one request** (2026-12-10): E. coli K-12's `.gbff` (3.4 MB gzip, 11.5 MB unpacked) takes 1.4–2.2 s in all; 4,297 of 4,318 CDS kept (18 pseudo and 3 `join` skipped). About 2.5 bytes a base unpacked, so
  a 13.7 Mbp genome exceeds the 32 MB limit unless gzipped. Row-level security (migration 0029) costs protein search nothing (598 / 704 against 627 / 728 ms).

### 2.13 Which gene finder for a record nobody annotated (built, `GeneFinders`)

- **Prodigal beats Vgas on phages; on other viruses they split** (2026-12-30, RefSeq genomes drawn at random, genes ≥ 50 aa, Prodigal 2.6.3 `-p meta`, Vgas 2020 conda build with ATG starts; found / precision / exact start):

  | | Prodigal | Vgas |
  |---|---|---|
  | 100 phages, 9,233 genes | **96.4 / 96.0 / 87.3%** | 84.1 / 87.4 / 66.3% |
  | 99 other viruses, 1,613 genes, pooled | 93.4 / 63.7 / 63.1% | 94.9 / 53.0 / **79.6%** |
  | the same, mean per genome (found / precision) | 95.6 / 91.9% | 88.8 / 85.1% |

  Vgas's BLAST step helps it on phages (87.0% found on 30 genomes) but not past Prodigal. *Limits:* RefSeq phage genes are often software calls, which may favour Prodigal; Vgas ran without GTG and TTG starts. Vgas states no licence,
  so it stays a measurement.
- **Predicted genes don't replace annotated ones for protein search: the start codon decides** (2026-12-11, `gene_finding_check.cs`, 40 annotated genomes, 3,980 proteins). A gene moved to its next in-frame start drops right gene first
  from **98.6% to 55.6% (downstream) / 65.5% (upstream)**, mostly through the ±10% length band. Prodigal's layers give 89.4% right gene first (viruses 79.0%, bacteria 96.0%, archaea 90.0%); a Z-curve ORF classifier finds 82–84% of stops
  and gives 64%. Several starts per predicted gene lift viruses from 79.0 to 85.2%; 87 of Prodigal's 117 viral misses are 50–99 aa.
- **Prodigal runs without the bases reaching a file.** Meta mode reads standard input. Trained mode copies a piped input to a file because it reads it twice, so `ProdigalRunner` splits it into a training run (`-t`) and a predicting run,
  `-c` in both: same genes and scores as a normal run on *E. coli* K-12 (4,318), *B. subtilis* 168 (4,227) and *D. radiodurans* (3,136), about 5 s each. Without `-c` in training a few genes differ.
- **An uploaded virus can't be recognised well enough from its nearest genomes** (`virus_recognition_check.cs`, 2,000 viruses, 5 nearest by log ρ\*): right side for 80.5 / 90.0% with its own species left out, 68.9 / 83.9% with its genus out. So `GeneFinders` goes
  by the taxid when known, else the uploader's choice, else Prodigal.
- **The catalogue's unannotated viruses have predicted genes** (`backfill-genes-predicted`, 2026-12-30, 34.5 min): 2,540 genomes, none mismatched; 2,322 records got 141,495 genes, 218 hold no complete gene of 50 aa (207 under 1,000 bases). All 2,056 records of
  10 kbp and more got genes, median 1.39 per kbp. No annotation exists for them, so none of the calls is scored. (An earlier count gave 2,544 records without a gene layer; the 4 that differ weren't traced.)

### 2.14 The RNA-virus ORF rule (built, `GenePrediction`)

For the eukaryote-infecting RNA virus families in `GenePrediction.Families`: every ORF ≥ 50 aa from its first in-frame ATG to its stop, longest first; no overlap with a kept gene on the other strand; one buried by a kept gene on its own strand stays only
as that gene's first nested gene, with ≥ 75 aa and a start within 200 nt of the host's.

- **The start: plain first ATG, no context filter** (`gene_finding_check.cs --kozak-scan`; 200 BV-BRC genomes, 505 genes, 232 on the test half). First ATG **92.7%**, Prodigal 72.4%, longest ORF 72.4%, Kozak −3 78.4%, +4 48.7%, either 84.9%, both 47.8%, a
  learned matrix 92.2%. The Kozak consensus is in the data (A at −3 in 55% of starts against 31%), but filtering on it rejects nearly half of the real starts. The truth is curated: 99.4% of these CDS equal a RefSeq CDS.
- **Finding the ORFs, first version** (`--orf-finding`, test half; found / right start / extra calls per gene / right gene first): longest first **93.5 / 86.6% / 0.38 / 90.9%**; every ORF 99.1 / 91.4% / 5.45 / 95.7%; ≥ 150 codons 89.2 / 84.1% / 0.27 / 87.5%;
  Prodigal 90.5 / 72.4% / 0.17 / 85.8%; Vgas 91.8 / 85.3% / 0.21 / 89.2%. A catalogue hit at E ≤ 0.1 finds only 22.8% (10.8% with the genus removed), because the catalogue is bacteria-heavy. Extra calls barely hurt retrieval.
- **A baseline, not a new method.** Against Vgas right gene first is +1.7 (+0.4 to +3.5) on the test half and +0.6 (−0.4 to +1.7) over all 200, a tie, with more extra calls; 548 of Vgas's 556 genes are also ours. The lead over Prodigal holds (+5.2, +1.5 to +9.1), a tool outside its purpose.
- **The nested-gene exception** (2026-12-30, `--nested`; fitted on 433 genomes, 305 settings, judged on 466 others with 1,150 genes):

  | | Found | Right start | Extra per gene | Right gene first |
  |---|---|---|---|---|
  | Longest first (before) | 93.0% | 87.6% | 0.326 | 90.6% |
  | **Shipped** | **98.1%** | **92.2%** | 0.328 | **95.5%** (+4.9, +3.6 to +6.3) |
  | Vgas | 92.8% | 87.4% | 0.201 | 90.4% |

  It holds on genera absent from fitting (+2.8, +0.6 to +5.0), without its best family (+3.1), and for each family judged by settings fitted on the others (+3.1, +2.5 to +3.8). The start is now at its ceiling (92.8% of annotated starts are the first in-frame ATG).
- *Limits:* not uniform (extra calls rise in Spinareoviridae, Caliciviridae, Coronaviridae); the extra 0.33 calls per gene are ORFs the annotation lacks, not shown to be false; an annotation may itself follow a first-ATG convention.
- **Stored:** the 329 layers were rewritten on 2026-12-30: 947 → 921 genes (58 nested added, 84 short antisense ORFs dropped).

### 2.15 Genes from relatives, by miniprot (built, `RelativesGeneFinder`, commit `613b1cb`)

2026-12-31, `relative_genes_check.cs`; no CSV kept. The annotated proteins of up to two closest relatives are placed on the genome by miniprot 0.18, merged (best score first, over 10% shared bases dropped) and given ends (nearest in-frame ATG within 30 codons, first
in-frame stop). "Keeps" = of the protein searches the annotated genes answer right, the share these calls answer too. Rule: ≥ 80% for every query genome.

| Target, from | Distance | Placed per relative protein | Keeps [95%], by query genome | Exact genes |
|---|---|---|---|---|
| *P. pseudocomata*, from *P. bellae-mahoneyi* | same genus | 0.86 | **87.4%** [85.3–89.5], **88.2%** [85.9–90.4]: pass | 63.5% |
| *N. nucifera*, from *N. lutea* | same genus | 1.07 | **85.1%** [83.2–87.0]: pass | 66.4% |
| *A. thaliana*, from *C. rubella* and *E. salsugineum* | same family | 0.97 | **90.9%** [89.3–92.5], **90.8%** [88.8–92.7]: pass | 64.8% |
| *G. clavigera*, from *S. brasiliensis* | same family | 0.63 | 67.4% [63.9–70.8], 64.9% [61.2–68.7]: **fail** | 30.2% |
| *P. oryzae*, from two *Podospora* | same class, reported only | 0.54 | 73.9% [70.9–76.8] | 28% |
| *P. oryzae*, AUGUSTUS with its own settings (control) | | | 87.3% [85.1–89.5] | 51.5% |

- **The genus is the scope:** a second family under 80% met the stop criterion. The placed share separates pass from fail, so the build stores a layer only at ≥ 0.7 (`MinPlacedPerProtein`): five points, one of them out of sample, and never part of a rule.
- **The ends step** costs 1.4–3.3 points of search answers within a genus and buys exact genes (+1.9 / +2.9; +20.6 across orders). Untested: keep the raw placement when no ends are found.
- **A gene pass over the DNA left over** could win back at most 4.5–6.3 points within a genus (raw placements), 0.7–1.0 in the plant family, 17.2–18.3 in the fungal one (line set at 10).
- **Memory:** 0.55 GB (35 Mbp) to 1.10 GB (119 Mbp), 4.34 GB for 815 Mbp with `-M 2`; about 6–7 bytes a base plus 0.4 GB. Times were taken on a busy machine and aren't results.
- **The platform's code** reproduces the script's counts (11,117 placements, 9,427 kept, 9,116 genes). A rehearsal on two unannotated yeasts gave 4,174 genes at 0.82 and 3,617 at 0.72 placed per protein; nothing says how right they are.
- *Limits:* both same-genus pairs are close species annotated together, and NCBI's annotation uses protein alignments, which favours the method (*Arabidopsis*' is curated); one plant and one fungal family; animals untested; placements with a frameshift or stop inside are
  left out, so a pseudogene can't become a gene. The reproduction steps are in the script's header and at `e29646f`.

### 2.16 Closed: our own start pickers for bacteria and phages

2026-12-11 to 12-30, `gene_finding_check.cs` (`--starts`, `--l41`, `--start-signals`, `--unified-starts [--chase]` and others); no CSV kept. Truth: PATRIC's starts on half B of 40 genomes, and 2,832 starts confirmed by N-terminal sequencing in five genomes (the StartLink authors' sets).

| Picker | Half B | Lab-confirmed |
|---|---|---|
| Longest ORF | 60.1% | 59.5% |
| The codon profile's first window alone | 25.7% | |
| DNA start signals (SD, start codon, AT, place) | 76.4% | |
| … with the codon / residue window | 77.4 / 77.6% | |
| … with SD pairing energy and RNA folding | 80.4% viruses, 82.1% bacteria | 79.9% |
| Catalogue homology, species / genus removed | 83.8 / 77.4% | |
| **Our best: self-trained, two components (SD or none)** | 72.3% viruses, 87.2% bacteria | **87.3%** |
| **Prodigal** | 96.0% of the genes it found | **94.8%** |

- **Every arm failed its rule.** Prodigal picks 88–98% of the lab-confirmed starts, so its lead isn't self-agreement. The start ramp and the hydrophobic N-terminus mark the neighbourhood of every start and can't tell candidates apart.
- **Homology** beats Prodigal only where a relative is stored: 90.3 against 79.5% on viral genes with one outside their genus, which is 45.4% of them; the combined route gives 76.6% (rule 90%).
- **As a gene classifier** the residue profile finds 86.2% of stops and the codon profile 84.1% (rule 95%).
- **Correction, 2026-12-30:** the self-trained model had counted inner codons twice and scored a place in the list as odds. Fixed, it is 87.3% (87.2% before), and **the claim that it beats Prodigal on viruses is withdrawn** (72.3 against 73.8%). On eukaryotic RNA viruses it fails (20.6 against 69.1%).
- **One weight on the coding term fails** (+0.78 on the confirmed starts, rule +1.0). How much a genome's starts lean on coding evidence follows its SD use, not its domain (Spearman −0.57 over 54 genomes, p 0.0002), but using that gains +0.38 (−0.07 to +0.84). Don't retry a weight on this
  term without a new idea.
- Untested: Prodigal's per-genome table of RBS motifs against spacer bins, which a model of independent positions can't hold.

### 2.17 Closed: our own gene finder for eukaryotes

Closed on 2026-12-30 by the author's decision: use proven free tools. What was learned, in order; no CSVs kept unless named. Scripts: `splice_join_check.cs` (with `shared/GeneDecoder.cs`), `eukaryote_boundary_check.cs`, `branch_point_check.cs`, `augustus_check.cs`,
`augustus_search_check.cs`, `predicted_gene_search_check.cs`, `short_gene_homology_check.cs` and the others named below.

**The verdict in one table** (*P. oryzae* / *A. fumigatus*, both unseen by our tuning):

| | Exact genes | Protein-search answers kept (rule 80%) |
|---|---|---|
| Our decoder, codons counted once | 36.7 / 39.9% | with the relatives step **72.7 / 68.0%: fail** |
| AUGUSTUS 3.6.0, the species' own settings | 51.5 / 51.3% | **85.7 / 81.6%: pass** |
| AUGUSTUS, *Neurospora crassa* settings | 50.6 / 35.1% | 85.3 / 66.0% |
| AUGUSTUS on *A. fumigatus*, same-genus settings (*A. nidulans*) | 48.9% | **80.8%** [79.3–82.2]: narrow pass |
| AUGUSTUS on *A. fumigatus*, same class, other order (*Coccidioides*) | 41.8% | 71.7% [70.0–73.3] |

AUGUSTUS's own settings were trained on these species, so none of this is held out. Of the 123 fungi without a gene layer, its settings reach 6 at the genus, 4 at the family, 50 at the order, 43 at the class and 20 not at all (partly from memory). Outputs:
`data/genomes/eukaryotes/gene-search/augustus/out/`.

**What an ORF rule could reach** (`eukaryote_intron_share.cs`, 2.33 M genes of 134 genomes). Median single-exon share: fungi 27.7%, plants 19.9%, animals 7.2%. Budding yeasts, microsporidia and small green algae are 65–98% single-exon, filamentous fungi about 20%, basidiomycetes 3–12%.

**Joining exons, the gene's two ends given** (introns found / exact genes, trained on the other species of the genus):

| Coding score | *P. pseudocomata* (introns 62 bp) | *N. lutea* (285–290 bp) |
|---|---|---|
| Z-curve | 47.3 / 43.6% | 32.5 / 27.1% |
| 64 codons | 56.9 / 51.4% | 48.3 / 33.4% |
| Hexamers | 65.8 / 56.7% | 49.8 / 35.0% |
| Hexamers, self-trained without annotation | 58.4 / 50.7% | 41.5 / 32.0% (*N. nucifera* 43.2 / 32.1%) |

- The rule (≥ 50% of introns in *Nelumbo*) failed with every score, even with the true sites added for the self-trained one (47.7 / 49.4%): the route works for short introns only. The coding score is the lever, not the site filter (`results/SpliceJoin_Check.csv` at `f5cb655`).
- With nothing taken from the scored genome's annotation *Podospora* holds (58.1 / 57.6% of introns, 50.5 / 50.2% of genes). Across orders the coding table has to be the genome's own: 60.1–60.3 / 54.1–54.2% in *T. semiorbis* and 52.5–52.6 / 42.2–42.3% in *V. effusa*, 12 and 17 points over a borrowed one.
- This table predates the double-count fix below.

**Whole genomes, nothing given** (exact genes, *P. pseudocomata* / *T. semiorbis* / *V. effusa*, then unseen *P. oryzae* / *A. fumigatus*):

| Step | Three fungi that shaped it | Unseen |
|---|---|---|
| Calibrated decoder (site bonus, start model, intron lengths), freed stretches decoded again | 44.2 / 50.2 / 41.7% | 33.2 / 35.9% |
| **Each codon counted once** (`98ca392`) | **47.8 / 56.7 / 47.1%** | **36.7 / 39.9%** |
| Relatives' proteins correcting introns and stops, before that fix | 46.4 / 54.1 / 45.5% | 37.1 / 39.2% |

- **The double count was a defect:** adjacent hexamers share a codon, so inner codons entered twice. Fixing it is worth +3.5 to +5.5 points, lowers the tuned gene price from 15 to 10, and trades merged calls for split ones (*V. effusa* 3.99 → 7.69% split). The pooled retuning over three genomes picks the
  same setting (coding weight 0.5, gene price 10, site bonus 3).
- **What binds is the splice-site model of the genome being read:** its own annotated sites are worth +0.3 / **+2.7 / +2.7** (*V. effusa* / *P. oryzae* / *A. fumigatus*), the acceptor +0.9 / +1.9 / +1.8 alone and the donor +0.4 / +0.9 / +1.7. No way without annotation was found to get them: selecting introns by
  restored reading frames has 0.05–0.10% precision, by `TACTAAC` 0.003–0.368%, by hexamer score 0.56 and 0.45%, against a need of near-perfect separation among 45–78 million candidates.
- **GC..AG introns** make 1.1–1.9% of genes unreachable, but admitting them lowers exact genes by 0.8 to 1.1 points on all five fungi.
- **No strand is favoured:** +0.5 points (−0.3 to +1.4) over five fungi, and a mirrored genome gives identical totals.
- **Over-splitting, the named failure:** nothing penalises cutting a gene in two. Never tried: a merge pass, or a price on adjacent in-frame calls with a plausible intron between them, using the decoder's own intron score (a perfect merge is worth +0.5 to +1.8 points at gene price 12).
- **Other changes that missed their rule:** a longer start model (+1.27 / +0.81 / +0.77, rule 1.0 in two of three), a bonus per codon (0 chosen).

**The genes it misses.** They are short (median 126–201 aa) and look ordinary but diluted. In *P. pseudocomata* only 41–45% of missed genes evolve like coding sequence (codon-position test, `podospora_codon_check.cs`), so part of the annotation itself is doubtful; dropping those would lift exact genes from 43 to about 48%. In
*Trichoderma* the missed genes look mostly real. 707 of 2,970 have a relative over their whole length, 202 of them under 150 aa. Shine-Dalgarno is absent, the Kozak `CA` at −4, −3 is there, and real genes avoid C after the stop (7–10% against 24–27%).

**Relatives as evidence.** They judge introns and stops well (the annotated reading wins 86–95% where only the inside is wrong) and starts badly (44% in *P. pseudocomata*). Correcting calls with them gained +2.3 / +3.9 / +3.8, and +3.9 / +3.2 on the unseen fungi. This led to 2.15.

**Why protein search loses predicted genes.** Before the fix the calls kept 69.2 / 64.8% of the answers: exact calls keep 98%, the others 48.2 / 41.5%; at 100–199 aa 43–48% are kept, under 100 aa 10–31%. Direct alignment on the same calls finds 84.4 / 82.8%, so the profile doesn't forgive call errors. On *annotated* genes the profile puts the
right gene first for 54.9 / 55.2% of queries from the other fungus: 9 / 13% under 30% identity, 53 / 55% at 40–50%, 90 / 89% from 80%.

**Signals inside introns and at gene ends:**
- *Branch point.* Features of it and of the polypyrimidine tract add +0.1 to +0.2 points of introns to the acceptor model (*Podospora* only; never run on a plant). `TACTAAC` is in only 0.1–1.4% of these fungi's introns; the U-rich medium separates at AUC 0.59–0.64; the distance window holds an A for 99.8% of anything.
- *Locating it inside a known intron works* (`branch_point_check.cs`): `TRAY` adenosines 11–25 nt from the 3′ cut are enriched **2.85–3.61×** over a dinucleotide shuffle, and conserved between the two *Podospora* genomes (their changes at 0.086 of the background rate, 0.067–0.112), most of all at 10–14 nt (0.099). That may be a 3′-splice-site element instead; the
  U-rich rule runs backwards (AUC 0.444–0.469).
- *Lariat reads:* 108.8 M reads of seven public *A. fumigatus* runs hold none (`lariat_reads_check.cs`; the detector finds 2,235 of 2,240 synthetic ones). It would take RNA made to hold lariats.
- *Transcript ends* (`eukaryote_boundary_check.cs`): true ends rank above nearby positions with AUC 0.77–0.80 (start) and 0.85–0.87 (cleavage), in the plant too, mostly by composition. The best position in ±2,000 nt is within ±500 nt for 40–68%. Across orders it still ranks near positions (0.75 / 0.86) but not random intergenic ones (0.52–0.55), so
  it can't find genes.
- *DNA's 3-D geometry* adds at most +0.002 AUC over plain length (`splice_twist_check.cs`).

**Traps.** GCA_020045945.2 (*T. semiorbis*) has no gene tags, so isoforms counted as separate genes until `KeepLongestPerLocus`: 278 duplicates; tables older than 2026-12-30 that quote it are slightly off, and several weren't rerun (list at `e29646f`). *Botrytis* is held out: don't spend it on choosing settings.

### 2.18 Closed: start-tolerant layers, a property profile, other window metrics

- **Every-start translation layers and start-tolerant search** (2026-12-11 to 12-15, `translation_layer_check.cs`, `QueryCutConfirmation`, `BandConfirmation`).
  - Every ORF at every start: ortholog first +4.6 (bacteria) / +6.0 (phages), at 29× the rows (about 280 GB, extrapolated). The k nearest starts: +3.0 / +3.8 for k = 2 at 2.7–3.8× the rows. Filtering at ingest: no arm passes.
  - Query cuts at inner Met: +2.3–2.4 / +3.2 within a genus, **+0.3 across genera** (−2.1 to +2.6). Windows counted from the stop recover 40% of a moved start's loss (rule 50%).
  - *Why moved starts are lost:* 91.7% of own-gene misses were never candidates, being outside the ±10% band or across 500 aa.
  - **A wider length band loses homologs across genera:** ±20% −2.4 (−4.6 to +0.0), ±30% −5.9, ±40% −7.1. The ±10% band stays.
- **A profile of physicochemical properties** (`AminoPropertyProfile`): 14 numbers reach 56.2% homolog top-1 against the 27's 65.1% and L41's 72.3%; beside the 27 it is 2.0 points under L41. Don't retry a property-only profile without a new idea.
- **The window metric: weighted Euclidean stays** (G12, 2026-11-22). Comparing each moment on its own loses 4–17 points of family top-1 (offset removal −8.3, correlation −5.0 / −3.8, sign agreement −17 / −15); learned log-odds credits lose 1–9 points of homolog top-1; hand-made credits 1–9 (132 arms). Window differences are
  close to normal (unrelated genes' P1 and P2 differ by about √2 noise units, homologs by 1.04–1.17), and for normal differences the optimal credit is a weighted squared distance. Low identity and indels are what still loses homologs. Don't retry the metric without a new idea; the learned one is 2.6.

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
- **Karlin ρ\* beats the first-order Z-curve for trees and relatives, and is level with the second-order one**
  (`S52c_SecondOrderGlobal.csv`, 437 genomes). Genus AUC: Karlin 0.966, second-order Z-curve 0.970 (difference +0.004, -0.001 to +0.011), window
  summaries 0.876. Family: 0.897, 0.910 (+0.013, +0.001 to +0.026) and 0.766. Against window summaries, Karlin's UPGMA recovers 76 / 37 / 8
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
| E2: a phage's host genus | **Weak pass.** Top-1 0.057 vs GC 0.024, but always guessing Escherichia gives 0.110 (round 1, 4,419 phages; 0.128 on round 2's 7,461). Shared-sequence localization: 0/200 | `P9_E2_*.csv` |
| E2 follow-up: longer k-mers | On a sample of 207 phages and 69 host genera, 6-mers lift host top-1 from 0.150 to 0.256; 6-mer counts are now stored | `P9_KmerCheck.csv` |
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
