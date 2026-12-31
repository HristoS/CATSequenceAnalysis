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
(`git show df4e35f:scripts/platform-checks/<name>.cs`); run it from that commit against an archive dump.

On 2026-12-23 nine more went, the checks of lines since closed: `translation_layer_check.cs`, `codon_from_residue_check.cs`,
`residue_match_check.cs`, `membrane_residue_check.cs`, `protein_null_range_check.cs`, `gene_name_order_check.cs`, `contrast_check.cs`,
`p9_e1b_check.cs` and `splice_twist_check.cs`. Where this file names one, it is at commit `5c31530`. Both lists, with why each went, are
in `scripts/platform-checks/README.md`.

**Condensed entries.** On 2026-12-23 the entries of closed lines (window blending and Markov chains, our own start pickers,
translation layers and start-tolerant search, the property profile, the 4-bit consumers check, the window metric) were cut to their
verdict and key numbers. Their full text, with every table, is at commit `5c31530` (`git show 5c31530:results/README.md`).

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
- **Predicted genes don't stand in for annotated ones: the start codon decides** (2026-12-11, `gene_finding_check.cs`; no CSV kept;
  40 annotated BV-BRC genomes, 3,980 proteins searched against their genes).
  - *Check A, a wrong start:* moving a gene to its next in-frame start (a median 15 codons downstream, 9 upstream) drops right gene
    first from 98.6% to 55.6% / 65.5% (50–99 aa: 36.5% / 38.4%). This sizes Paper A's "whole genes from the start codon" limit. Most
    of the loss is the ±10% length band, not the windows ("Why moved starts are lost", under "Every-start translation layers" below).
  - *Check B, predicted layers:* Prodigal 2.6.3 gives 89.4% right gene first (viruses 79.0%, bacteria 96.0%, archaea 90.0%; rule 90% on
    viruses). A logistic ORF classifier on the 27 window means (± position 3, ln length) finds 82–84% of stops (rule 95%) and puts the
    right gene first for 64%. PATRIC is itself a prediction, so a start that disagrees with it isn't proven wrong; but a query that comes
    from some annotation loses the hit either way.
- **Prodigal can annotate the catalogue's unannotated viruses without the bases touching a disk, in meta mode** (2026-12-30, scratch script, no CSV).
  20 viruses drawn from the 2,544 without a gene layer (18 of them marine phages of one study): each downloaded sequence matches the stored SHA-256,
  and none has a CDS at BV-BRC (any annotation) or in its GenBank feature table. Prodigal 2.6.3 `-p meta -c` on stdin, read-only file system and no
  network: 42–73 genes of 50 aa and more in 19, covering 80–96% of the genome, and 1 gene in the 7 kbp record, 0.5–2.9 s each. `-p single` fails
  there ("can't copy stdin to file") and works with a tmpfs working directory.
- **On phages Prodigal beats Vgas by a wide margin; on other viruses the two split** (2026-12-30, scratch script run by the author, no CSV, no
  intervals). 100 RefSeq phages and 100 other RefSeq viruses drawn at random (the others from the first 9,999 records NCBI returned; 67
  single-stranded), genes of 50 aa and more. Found and precision go by stop and strand, exact start is a share of all annotated genes. Prodigal
  2.6.3 `-p meta`; Vgas (2020 conda build) with its default ATG starts, and with its BLAST step (`-b`) on 30 genomes a group.

  | | Annotated genes | Tool | Found | Precision | Exact start | Found, mean per genome | Precision, mean per genome |
  |---|---|---|---|---|---|---|---|
  | Phages, 100 | 9,233 | Prodigal | **96.4%** | **96.0%** | **87.3%** | 96.3% | 96.0% |
  | | | Vgas | 84.1% | 87.4% | 66.3% | 82.8% | 86.2% |
  | Phages, 30 | 2,776 | Prodigal | 95.3% | 96.7% | 85.9% | 95.6% | 97.5% |
  | | | Vgas | 80.9% | 86.1% | 63.4% | 78.8% | 84.5% |
  | | | Vgas `-b` | 87.0% | 86.2% | 67.5% | 86.0% | 85.1% |
  | Other viruses, 99 | 1,613 | Prodigal | 93.4% | 63.7% | 63.1% | 95.6% | 91.9% |
  | | | Vgas | 94.9% | 53.0% | **79.6%** | 88.8% | 85.1% |
  | Other viruses, 30 | 93 | Prodigal | 91.4% | 90.4% | 73.1% | 96.5% | 91.5% |
  | | | Vgas | 82.8% | 80.2% | 69.9% | 85.0% | 83.4% |
  | | | Vgas `-b` | 87.1% | 81.8% | 74.2% | 86.8% | 83.5% |

  - **Other viruses:** the pooled rows lean on a few gene-rich genomes (precision 63.7% pooled against 91.9% per genome). Prodigal finds more and
    invents less in the average genome; Vgas gets more starts right pooled. Exact start per genome was not printed, so which tool is better on
    starts in a typical small virus is open.
  - **Limits:** RefSeq phage genes are often software calls, which may favour Prodigal; Vgas ran without GTG and TTG starts, which can explain part
    of its exact-start gap on phages; its `-b` database may hold these genomes' proteins. One genome failed in Vgas and is left out of its group.
    Nothing here measures protein search. `-b` took 2,453 s for 60 genomes, four at a time, against 56 s for 200 without it.
- **Prodigal's trained mode runs without its input reaching a file** (2026-12-30, scratch script, no CSV). `-p single` copies a piped input to a
  file because it reads it twice; run instead as a training run (`-t`, which writes 558 kB of parameters and no sequence) and a predicting run
  with that model, `-c` in both, it gives the same genes with the same scores as a normal run on *E. coli* K-12 (4,318 genes), *B. subtilis* 168
  (4,227) and *D. radiodurans* (3,136), as a non-root user on a read-only file system, about 5 s a run. Without `-c` in the training run a few
  genes differ. `ProdigalRunner` does this.
- **An uploaded virus can't be recognised well enough from its nearest genomes to choose its gene finder** (2026-12-30,
  `virus_recognition_check.cs`, 2,000 stored viruses, half of them from the ORF rule's RNA virus families, the nearest 5 by log ρ\* voting).
  Right side for 80.5% of the rule's families and 90.0% of the others with the query's own species left out, 68.9% and 83.9% with its genus left
  out. So `GeneFinder` goes by the taxid when the platform knows it, by the uploader's choice, and otherwise takes Prodigal.
- **The catalogue's unannotated viruses now have predicted genes** (`backfill-genes-predicted`, 2026-12-30, local database, 34.5 min at 4 at a time).
  2,540 genomes downloaded again, none mismatched or failed: Prodigal gave 2,322 records 141,495 genes; 218 records hold no complete gene of 50 aa
  (207 under 1,000 bases, the longest 1,828). All 2,056 records of 10 kbp and more got genes, median 1.39 per kbp (5th to 95th percentile
  1.01–1.79). The 21 under 0.5 per kbp are mostly RNA viruses of eukaryotes with one or a few very long genes (endornaviruses, an iflavirus, *Ebola*)
  that Prodigal read because their family is unknown or outside `GenePrediction.Families`. No annotation exists for these records, so none of the
  calls is scored.
- **Our own start pickers for bacteria and phages: none reaches Prodigal** (2026-12-11 to 12-22, `gene_finding_check.cs` with `--starts`,
  `--l41`, `--residue-pattern`, `--homology-starts`, `--start-signals`, `--start-model` and `--unified-starts [--chase]`; no CSV kept). The
  share of PATRIC's starts picked on half B of the 40 genomes, and of 2,832 starts confirmed by N-terminal sequencing in five genomes
  (the StartLink authors' sets, read into memory):

  | Picker | Half B | Lab-confirmed (5 genomes) |
  |---|---|---|
  | Longest ORF | 60.1% | 59.5% |
  | W: window 1 against the rest (the 5′ AT-rich start ramp, z₁ trend +0.48 sd) | 25.7% | |
  | C: the DNA start region (SD match and spacer, start codon, AT, place among candidates) | 76.4% | |
  | W + C / W41 + C (the 14 added) | 77.4% / 77.6% | |
  | C + the 14's hydrophobic N-terminus (LVIMC curvature +0.38 sd) | 77.0–77.2% | |
  | C + SD duplex energy + fold (RNAfold ±30 nt) | viruses 80.4%, bacteria 82.1% | 79.9% |
  | … + a coding model between starts / + a simulated ribosome | viruses 81.6% / 80.5% | 79.2% / 80.2% |
  | Catalogue homology, best score (species / genus removed) | 83.8% / 77.4% | |
  | Unified self-trained model (SD and Kozak as one mechanism, EM, no labels), corrected 2026-12-30 | viruses 72.3%, bacteria 87.2% | **87.3%** |
  | … as first built, with two errors | viruses 75.2%, bacteria 86.1% | 87.2% |
  | Prodigal | 96.0% (genes whose stop it found) | **94.8%** |

  - Every arm failed its rule, fixed before its run. The start ramp and the 14's pattern describe the neighbourhood of every real start,
    so they can't tell the candidates apart. With L41 the ORF classifier finds 86.2% of stops and 65.2% right gene first (the 27:
    84.1% / 64.5%).
  - Real starts do stand out: an SD at spacer 5–10 with ΔG ≤ −5 at 74% of viral and 62% of bacterial starts, against 30% / 28% of other
    candidates, and less folded RNA (viruses −10.1 against −15.4 kcal/mol). But they add only 1–3 points, and a host-genus model (83.3%)
    doesn't beat a pooled one (85.8%) on the same phage genes.
  - Homology picks better starts only while a same-genus relative is stored. Rerun with the fixed protein null, it beats Prodigal on the
    viral genes that have a relative outside their genus (90.3% against 79.5%), but only 45.4% have one, so the combined route gives
    76.6% (rule 90%). The first run found the protein null degenerate (next entry).
  - **Prodigal picks 88–98% of the lab-confirmed starts**, so its lead over PATRIC's labels is real, not self-agreement. The unified model
    is our best: +7 points over C + SD + fold + binding, and it reads each genome's mode (SD weight 78% in E. coli, 34–41% in the two
    leaderless haloarchaea, 55% in M. tuberculosis). A per-genome length model and neighbour calls lower it by 0.6–0.7.
  - **Two errors in the unified model, corrected 2026-12-30** (`--unified-starts --chase`, 13 min; the old form reproduces every earlier
    figure). The coding term counted every inner codon twice, and the start's place in the list was scored as odds, not as a probability.
    Both were corrected because they were wrong, not for the score:

    | Starts picked | As built | Codons only | Place only | **Both** | Prodigal |
    |---|---|---|---|---|---|
    | Lab-confirmed, 2,832 | 87.2% | 85.2% | 88.2% | **87.3%** | 94.8% |
    | Half B, viruses, 657 | 75.2% | 71.7% | 74.4% | **72.3%** | 73.8% |
    | Half B and confirmed, bacteria, 5,708 | 86.1% | 86.4% | 86.1% | **87.2%** | 94.6% |
    | Half B and confirmed, archaea, 1,841 | 80.2% | 74.4% | 82.2% | **78.5%** | 95.5% |
    | Eukaryotic RNA viruses, 68 | 41.2% | 20.6% | 42.6% | **20.6%** | 69.1% |

    **So the earlier claim that it beats Prodigal on viruses is withdrawn.** Counting codons twice gave the coding term more weight, which
    helped the archaea by accident. It isn't what helped the viruses: with each codon counted once, more weight lowers them (next entry), and
    the reason is open. "Place only" scores highest on the confirmed starts, but choosing it for that would be fitting the test set.
  - **One weight on the coding term: fails, stays at 1** (2026-12-30, the author's idea; scratch script, no CSV, 19 min). Nine weights from 0.5
    to 10, chosen on half A by the mean of the three kinds: 1.5. Against weight 1 it gains +0.78 points on the lab-confirmed starts (rule
    +1.0; worst genome -0.57) and +0.10 on half B. The best weight read off the confirmed starts themselves, 2, reaches 88.6%. Half B's
    viruses fall from 72.3% at 1 to 70.0% at 2 and 57.8% at 10.
  - **How much a genome's starts lean on coding evidence follows its SD use, not its domain** (2026-12-30, scratch script, no CSV, 9 min; rules
    fixed before the run). 54 new catalogue genomes, 30 bacteria (one per phylum) and 24 archaea (one per order), 500 genes each, PATRIC's
    starts as truth, no RNA folding in any arm. The five confirmed genomes keep their order without folding.

    | Gain from weight 2 over 1, points | Bacteria | Archaea |
    |---|---|---|
    | SD share 70% or more (10 / 9 genomes) | -0.1 | -1.6 |
    | SD share under 50% (9 / 8 genomes) | +1.6 | +1.6 |
    | All (30 / 24) | +0.3 | +0.1 |

    - *Pattern:* Spearman of that gain with the model's own SD share is -0.57 over all (p 0.0002), -0.72 within archaea (p 0.0003) and -0.33
      within bacteria (p 0.08, a trend only). GC follows it too (+0.52 over all), so SD use may not be the only cause.
    - *Not evolution, as far as this can tell:* archaea don't gain more than bacteria (difference -1.18 to +0.63). Protein 4-mer distance from
      *Roseobacter* shows no link (p 0.12 over all), a weak test, because nearly all distances lie between 0.45 and 0.49.
    - *No use for scoring:* 1 for bacteria and 2 for archaea gains +0.02 points (-0.31 to +0.37), and 1 / 2 / 3 by SD share +0.38 (-0.07 to
      +0.84), against a rule of +1.0. Don't retry a weight on this term without a new idea.
  - Untested: Prodigal's per-genome table of RBS motifs against spacer bins,
    which a model of independent positions can't hold.
  - On eukaryotic RNA viruses the unified model fails (20.6%, 41.2% as first built, against Prodigal meta's 69.1%): a median of 6 training ORFs per genome.
    Its exploratory arm, the first ATG in a Kozak context, reached 82.4% on those 68 genes, which led to the scanning check below.
  - Several starts per predicted gene (Prodigal's plus W + C's two best) lift viral right gene first from 79.0% to 85.2%. Prodigal's
    viral misses are short phage genes (87 of 117 at 50–99 aa).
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
- **Against a gene finder made for viruses, the RNA-virus rule is about level: a baseline, not a new method** (2026-12-30,
  `gene_finding_check.cs --orf-finding --vgas`). Vgas (Zhang et al. 2019, a Z-curve finder; the 2020 conda build) on the same 200 genomes
  and 505 genes, BLAST off because its bundled viral proteins may include the answers. Its option set was picked on the training half
  (the default won). Test half, 100 genomes and 232 genes:

  | | Found | Right start | Extra per gene | Right gene first |
  |---|---|---|---|---|
  | Our rule | 93.5% | 86.6% | 0.38 | 90.9% |
  | Vgas | 91.8% | 85.3% | 0.21 | 89.2% |
  | Prodigal | 90.5% | 72.4% | 0.17 | 85.8% |

  - **Ours minus Vgas, right gene first** (paired bootstrap over genomes, 95%): +1.7 points (+0.4 to +3.5) on the test half, about 4 genes;
    +0.6 (−0.4 to +1.7) on all 200 genomes, a tie. Right starts tie on both. Ours makes more extra calls on both (+0.17 and +0.13 per gene).
  - **The two make nearly the same calls:** 548 of Vgas's 556 genes are also among our 622, all 548 with the same start.
  - **The lead over Prodigal holds with intervals:** right starts +14.2 points (+9.5 to +19.3), right gene first +5.2 (+1.5 to +9.1), on the
    test half. Prodigal was built for prokaryotes, so this is a tool outside its purpose.
  - **Limits:** the test half had already been used to compare our own rules, and the annotated starts may themselves follow a first-ATG
    convention (not checked). Four genomes whose only gene layer is now a predicted one are left out of the draw; the published rows above
    then reproduce exactly. Vgas states no licence, so it stays a measurement and does not go into the platform.
- **A nested-gene exception lifts the RNA-virus rule from 93.0% to 98.1% of genes found, at the same extra calls** (2026-12-30,
  `gene_finding_check.cs --orf-finding --nested`, about 13 min; no CSV kept). The genes both Vgas and our rule missed in the 200 genomes
  were mostly nested: an ORF in another frame inside a longer gene on the same strand (a paramyxovirus's C protein, the bunyavirus NSs,
  P0 and the movement proteins of Solemoviridae and Tombusviridae, the triple gene block), which longest-first drops for lying more than
  half inside it, and Vgas drops by default too (with `-o` it finds them at 3.9 extra calls per gene). The new rule
  (`GenePrediction.Genes`): an ORF on the other strand of a kept gene may not overlap it at all; one a kept gene buries is kept as that
  gene's first nested gene when it has ≥ 75 aa and starts within 200 nt of the host's start.
  - **Design.** The idea came from reading those 200 genomes' misses, so they are fitting data. 1,000 genomes were drawn; the 200 plus a
    third of the 233 more taxon ids fit (433 genomes, 1,087 genes), the rest confirm (466 genomes, 1,150 genes, 31 families; a taxon id is a
    species or a strain, so a species can sit on both sides). A grid of 305 settings, the best found within the longest-first rule's
    extra calls on the fitting genomes (0.279) chose: more than half buried, within 200 nt, ≥ 75 aa, one per host (98.2% found at 0.274
    there). `GenePrediction.Genes` makes the same calls as those settings in all 1,000 genomes.
  - **Result on the 466 confirming genomes:**

    | | Found | Right start | Extra per gene | Right gene first |
    |---|---|---|---|---|
    | Longest first (before) | 93.0% | 87.6% | 0.326 | 90.6% |
    | Strand rule only | 93.3% | 87.8% | 0.251 | 90.9% |
    | **Strand rule + nested genes (shipped)** | **98.1%** | **92.2%** | 0.328 | **95.5%** |
    | Vgas | 92.8% | 87.4% | 0.201 | 90.4% |

  - **Paired intervals (95%, genomes resampled), shipped minus longest first:** found +5.0 points (+3.7 to +6.4), right start +4.6
    (+3.3 to +6.0), right gene first +4.9 (+3.6 to +6.3), extra per gene +0.002 (−0.020 to +0.024), a tie. Minus Vgas: right gene first
    +5.0 (+3.7 to +6.5), at +0.127 (+0.101 to +0.154) more extra calls per gene.
  - **The strand rule alone is free:** extra calls −0.075 per gene (−0.092 to −0.058) with found, right start and right gene first tied
    (+0.3 points, +0.0 to +0.6).
  - **Stress checks, right gene first against longest first.** Genera absent from the fitting genomes (62 genomes, 179 genes): +2.8
    (+0.6 to +5.0), extra calls tied. Without Solemoviridae, the family that gains most: +3.1 (+2.2 to +4.0). Every family judged by
    settings fitted on the other 31 (899 genomes, 2,237 genes): +3.1 (+2.5 to +3.8), extra calls tied (+0.008, −0.008 to +0.023); 25 of
    the 32 families picked the same settings as the shipped ones.
  - **Not uniform.** Extra calls rise in some families under the leave-one-out settings: Spinareoviridae 2 → 10, Caliciviridae 5 → 11,
    Coronaviridae 122 → 156, Paramyxoviridae 31 → 39, Partitiviridae 0 → 3; they fall in Tombusviridae (69 → 61), Flaviviridae (35 → 26),
    Arenaviridae (8 → 2). Found rises most in Solemoviridae (56 → 73 of 92), Tombusviridae (97 → 113 of 114) and Peribunyaviridae (55 → 67 of 67).
  - **The 58 genes gained on the confirming genomes are named proteins, not noise:** 53 are called something specific by BV-BRC (C protein,
    "nonstructural protein short", P0, movement proteins, p19, triple gene block, ORF4a/8b/9b, NS7a) and 5 "hypothetical protein".
  - **The ceiling is now the start:** 92.2% of the confirming genes have the annotated start, against a ceiling of 92.8% (annotated
    genes whose start is the first in-frame ATG, over all 1,000 genomes), so what is left needs more than the ORF.
  - **Limits:** the 0.33 extra calls per gene are ORFs the annotation lacks, not shown to be false; a gene the annotation misses counts
    against us. The genus check has 62 genomes. Settings near the chosen one were looked at once, on the confirming genomes, in a scratch
    run that was not kept: 300 or 400 nt found the same 98.1% (extra 0.336, 0.350), 100 aa 97.3%, 100 nt 96.7%, so 200 nt and 75 aa sit at
    the start of a plateau.
  - **On the 329 stored layers** (`backfill-genes-predicted --again --dry-run`, 2026-12-30, 2.9 min, nothing written; these are the records
    BV-BRC annotates none on, so there is no truth to score): 947 genes stored, 921 predicted; 33 records get more genes, 51 fewer, 245 the
    same number. A scratch comparison that was not kept (it reproduces the 947 with the earlier rule) shows why the total falls: the new
    rule adds 58 genes (nested, median 89 aa) and drops 84, all of them ORFs that overlap a kept gene on the other strand (median 67 aa,
    longest 202 aa; 31 in Flaviviridae, mostly short antisense ORFs inside the one polyprotein). On the annotated genomes that strand rule
    lost no annotated gene in any family (found +0.3 points, +0.0 to +0.6) and cut extra calls by 0.075 per gene.
  - **Rewritten** (`backfill-genes-predicted --again --limit 1000`, 2026-12-30, 4.6 min, no genome failed): the same 921 genes and the same
    33 / 51 / 245 split. Afterwards: `verify-genes` 1,984,188 rows in both tables, 0 mismatches (5.3 min); codon and residue rows of these
    records 872 → 860 each; their 4-mer rows (status `predicted`) hold 921 genes and their name rows 921 slots; `check` owes the one step it
    owed before, `cluster-genes`, now 1,008 gene rows out of bucket order (904 before: the rewritten rows were appended).
- **How far an ORF rule could reach in eukaryotes: a fifth of the genes in a fungus or a plant, a fourteenth in an animal** (2026-12-23,
  `eukaryote_intron_share.cs`, read-only over the stored gene layer, 9 s; no CSV kept). Stage 0 of the card asking whether the predicted
  gene layer's rule can be one rule for all DNA. `GenePrediction` reads a gene as one ORF from its first in-frame ATG, so on a eukaryote it
  can only find a gene with no intron; the stored gene list records how many bases each gene's introns leave out, so the single-exon share
  of the 134 annotated eukaryotes' 2.33 M genes is the ceiling for any such rule.

  | Group | Genomes | Genes | Single-exon share Q1 / median / Q3 | Pooled | Genes ≥ 300 aa, pooled |
  |---|---|---|---|---|---|
  | Fungi | 57 | 490,015 | 19.8% / **27.7%** / 53.7% | 30.8% | 29.6% |
  | Viridiplantae | 53 | 1,321,808 | 17.2% / **19.9%** / 25.2% | 23.0% | 17.3% |
  | Metazoa | 24 | 514,266 | 6.2% / **7.2%** / 9.3% | 8.0% | 6.8% |

  - Only fungi pass the stop rule fixed before the run (median ≥ 25% in some group), so the line went on to the exon joiner rather than to
    an ORF-only layer.
  - **Each group splits sharply inside.** Budding yeasts, microsporidia and the small green algae are 65–98% single-exon (*Encephalitozoon
    cuniculi* 98.5%, *Komagataella phaffii* 89.3%, *Ostreococcus tauri* 81.7%), filamentous fungi about 20%, basidiomycetes 3–12%
    (*Cryptococcus neoformans* 3.1%), land plants 15–25%. So an ORF-only layer is not uniformly useless: for a yeast-like genome it would
    find nearly every gene.
  - Verified by hand: counting `join(` locations for the longest isoform per GeneID in *Podospora bellae-mahoneyi*'s CDS file gives 20.3%
    against the script's 20.2% (10,908 genes of ≥ 50 aa against 10,880 stored).
  - It also settles whether a coding model can be bootstrapped without annotation: *Podospora* has about 2,200 single-exon genes and
    *Nelumbo* about 4,000, which is enough to count hexamers from long ORFs.
- **Eukaryote genes as a chain of exons: the joining is what fails, and the coding score is what binds** (2026-11-12,
  `splice_join_check.cs`, check (f); CSV at commit `f5cb655`, `results/SpliceJoin_Check.csv`; never summarized here until 2026-12-23).
  Candidate GT/AG cuts are kept by check (e)'s model 3 (site score, 18 Z-curve bins, 24 DNA-shape bins) at the threshold keeping 95% of
  real sites, leaving about 34 candidate cuts per kbp in *Podospora* and 8% of its GT positions. A dynamic programme then picks the best
  chain of exons in one reading frame, scored by the sites' log-odds plus a coding score. Each model is trained on one genome of a pair and
  tested on its relative, so it assumes an annotated relative exists.

  | Test genome, kept sites | Coding score | Introns found | Exact genes |
  |---|---|---|---|
  | *Nelumbo lutea* | frame rule only | 6.0% | 16.5% |
  | *Nelumbo lutea* | Z-curve composition | **32.5%** | 27.1% |
  | *Nelumbo lutea* | 64-codon table | 48.3% | 33.4% |
  | *Nelumbo lutea*, true sites added | 64-codon table | 56.0% | 40.6% |
  | *Podospora pseudocomata* | Z-curve composition | 47.3% | 43.6% |
  | *Podospora pseudocomata* | 64-codon table | 56.9% | 51.4% |

  - **The rule fired** (fixed before the run, on the Z-curve arm in *Nelumbo*, both directions: introns found ≥ 50% and exact genes ≥ 20%):
    32.5% against 50%.
  - **Where the loss sits.** The site filter costs about 7 points (kept → true sites added) and the coding score about 16 (Z-curve → codon
    table). So the bottleneck is the joining, not finding candidate cuts, and the coding score is the lever. The 64-codon arm misses the bar
    by under two points and passes it once the sites are given.
  - Exact genes falls with the number of introns, as a chain of independent choices would: in *Podospora*, 67.2% for a one-intron gene and
    5.2% for 5–9.
- **A self-trained hexamer coding model in the exon joiner: it carries a fungus and not a plant, so the rule fails** (2026-12-23,
  `splice_join_check.cs` with three new arms, 4.5 min on *Podospora* and 27.5 min on *Nelumbo*; no CSV kept). The author's question — why
  not give eukaryotes the viral route (ORFs, a simulated ribosome, the self-learning model)? Of the three, ORF enumeration cannot cross an
  intron and the simulated ribosome is prokaryotic (Kozak scanning was already settled by `--kozak-scan`), but the third, the per-genome
  coding model bootstrapped from the genome's own long ORFs with **no annotation**, is the piece this joiner never had: both its 2026-11-12
  tables are trained on one genome's annotation and tested on its relative, which assumes an annotated relative exists. Three arms were
  added — `codon-self` (bootstrapped instead of annotated), `hexamer` (coding against intron hexamers, annotated) and `hexamer-self`
  (both at once) — so the richer-model effect and the lost-labels effect read apart. Introns found / exact genes, test genomes, kept sites:

  | Coding score | *P. pseudocomata* | *P. bellae-mahoneyi* | *N. lutea* | *N. nucifera* |
  |---|---|---|---|---|
  | frame rule only | 16.9% / 27.3% | 16.7% / 27.2% | 6.0% / 16.5% | 6.0% / 16.7% |
  | Z-curve composition (2026-11-12's gated arm) | 47.3% / 43.6% | 46.5% / 42.7% | 32.5% / 27.1% | 32.3% / 26.5% |
  | 64-codon, annotated | 56.9% / 51.4% | 56.2% / 51.3% | 48.3% / 33.4% | 48.1% / 33.1% |
  | 64-codon, bootstrapped | 51.3% / 48.7% | 56.1% / 48.1% | 44.5% / 32.4% | 45.4% / 32.5% |
  | hexamer, annotated | **65.8% / 56.7%** | **65.0% / 56.2%** | 49.8% / 35.0% | 49.7% / 34.8% |
  | **hexamer, bootstrapped** | **58.4% / 50.7%** | **57.3% / 50.2%** | **41.5% / 32.0%** | **43.2% / 32.1%** |

  - **The rules, fixed before each run.** The six pre-existing arms reproduce 2026-11-12 to four decimals on both pairs, so the dynamic
    programme is intact. The bootstrapped and annotated codon tables correlate 0.993–0.996, so the bootstrap found coding statistics (it
    counted 3.9–14.7 M coding codons from each genome's own ORFs of ≥ 300 codons). The *Podospora* gate — `hexamer-self` within 3 points of
    the annotated codon arm — **passes, and by more than it asked**. The *Nelumbo* rule — `hexamer-self` ≥ 50% of introns and ≥ 20% exact
    genes, both directions — **fails at 41.5% and 43.2%** (exact genes passes at 32%).
  - **Where the richer model pays, and where it stops.** Codon → hexamer, both annotation-trained, is worth **+8.9 and +8.8 points** of
    intron sensitivity in *Podospora* but only **+1.5 and +1.6** in *Nelumbo*. The difference is intron length: *Podospora*'s are 62 bp at
    the median with 99% under 500 bp, *Nelumbo*'s 285–290 bp with the third quartile past 1.4 kbp. A hexamer model tells coding from
    non-coding over a few codons; it does not help the chain reach an acceptor thousands of bases away.
  - **Self-training costs less than the richer model gains, in the fungus only.** Dropping the labels costs 7.4 and 7.7 points in
    *Podospora* and 8.3 and 6.5 in *Nelumbo*. In *Podospora* the bootstrapped hexamer model still **beats the annotation-trained codon
    table** (58.4% against 56.9%), so there the richer model more than pays for the labels — which matters, since most unannotated
    eukaryotes have no annotated relative to train on. In *Nelumbo* it does not.
  - **The site filter is not the remaining fix.** With the true sites added, `hexamer-self` reaches only 47.7% and 49.4% in *Nelumbo*,
    still under the bar. *Nelumbo* also keeps all of a gene's real sites for 66% of genes against *Podospora*'s 85%.
  - **Multi-intron genes stay wrong in both.** `hexamer-self` gets 65–75% of one-intron genes exactly right, 40–42% at 2–4 introns, 8–9%
    at 5–9 and 1% past 10. Exactness is a chain of independent choices, and nothing here changes that.
  - *Reading:* the route works where introns are short and fails where they are long, so "one rule for all DNA" does not reach eukaryotes
    as a class. Both *Podospora* genomes have now been used for choosing, so a fungus-scoped card would need its own rule fixed in advance
    and an unseen compact-genome pair to confirm on.
  - **Without the relative's table and the scored genome's own cut-offs, the *Podospora* result stands** (2026-12-29, `--unannotated`,
    2.2 min; no CSV kept). The table above leans on two things an unannotated genome lacks: `hexamer-self` used the table bootstrapped from
    the *relative*, and the 95% recall cut-offs were read off the *scored* genome's annotated sites. With the scored genome's own table and
    the training genome's cut-offs it finds **58.1% / 57.6%** of introns and gets 50.5% / 50.2% of genes exactly right (rule fixed before
    the run: ≥ 50% of introns, both directions; pass). The cut-offs carry over almost exactly (94.8–95.2% of real sites kept), and keeping
    the relative's table under them gives 58.5% / 57.3%. The gene's two ends are still given, and this is still one genus. A plain run
    reproduces 2026-11-12 on all six reference rows. *Nelumbo* was not rerun this way.
  - **It carries to fungi of other orders, as long as the coding table is the genome's own** (step B, 2026-12-29, `--distant`, 1.7 min; no
    CSV kept). Both *Podospora* site models, under `--unannotated`, on two unseen genomes picked by rule before any sequence was read (lowest
    record id among annotated filamentous ascomycetes): *Trichoderma semiorbis* (same class, Hypocreales) and *Venturia effusa* (another
    class, Venturiales). Rule fixed before the run: ≥ 50% of introns and ≥ 40% exact genes in all four cases. **Pass, 4 of 4.** Introns found
    / exact genes, the two *Podospora* models:

    | Arm | *T. semiorbis* | *V. effusa* |
    |---|---|---|
    | **own bootstrapped hexamers, *Podospora* sites** | **60.1–60.3% / 54.1–54.2%** | **52.5–52.6% / 42.2–42.3%** |
    | *Podospora*'s bootstrapped hexamers | 48.1–48.5% / 44.9–45.3% | 35.4–35.6% / 28.2–28.5% |
    | *Podospora*'s annotated codon table | 46.7–46.8% / 45.6–45.7% | 36.7–37.1% / 32.4–32.7% |
    | ceiling: sites trained on its own annotation | 62.3% / 58.0% | 58.4% / 48.2% |

    Within a genus the choice of table made no difference; across orders the genome's own is worth 12 points and 17. The borrowed sites cost
    2 points and 6 against the ceiling, and *Podospora*'s cut-offs keep 95.6–96.6% and 92.5–93.6% of real sites. *Limits:* the gene's two
    ends are given, only complete spliced genes are scored, all four genomes are filamentous ascomycetes with short introns (medians
    55–67 bp), and *Venturia* passes by 2.5 points. It says nothing about long introns.
- **Whole fungal genomes with nothing given: 41–50% of genes exact, 83–94% touched, and what was missing was calibration, not better
  models** (2026-12-29, `splice_join_check.cs --genome` with `shared/GeneDecoder.cs`, 2.8 min; an exploration without a rule, no CSV kept).
  The joiner is told each gene's two ends; this decodes whole chromosomes. *Podospora bellae-mahoneyi* gives the splice-site, start and
  intron-length models and the tuning (three chromosomes, exact-gene F1); each genome learns its own hexamers. Every nuclear gene counts,
  single-exon ones too. The decoder's scores match an independent scorer on every gene, and no strand scores under its own annotation.

  | Exact genes / missed altogether | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | 1 the joiner's scores as they were | 35.8% / 14.5% | 43.9% / 7.1% | 32.3% / 4.3% |
  | 2 + site bonus | 38.4% / 17.0% | 45.7% / 9.4% | 32.2% / 6.7% |
  | 3 + start model (12 nt before, 6 after) | 40.6% / 16.9% | 47.1% / 9.9% | 36.7% / 6.5% |
  | **4 + intron lengths** | **43.5% / 17.0%** | **50.1% / 10.1%** | **41.1% / 6.1%** |
  | 5 + sites at a 99% cut-off | 43.1% / 17.6% | 48.9% / 11.5% | 41.1% / 6.7% |
  | 6 = 5 + coding table from its own annotation | 43.8% | 49.0% | 42.7% |
  | 7 = 5 + splice sites from its own annotation | 43.0% | 50.3% | 40.4% |

  - **Every real intron was overcharged.** The site score carries the odds that any GT or AG of the genome is real (about 1 in 230), but
    inside a gene it is far likelier. Before the fix the wrong reading beat the true one by 6–9 units on sites alone and had fewer exons
    61–64% of the time. A bonus of 2 a site, tuned on *Podospora*, fixes most of it. The joiner has the same fault.
  - **Annotation would add little:** the genome's own annotated coding table or splice sites change exact genes by −0.7 to +1.6 points.
    A second round that relearns both from the genome's own first calls doesn't help (−2.5 / −2.1 / −7.3 points with both) and was removed.
  - **Which genes are found (arm 5):** single-exon 64–73% exact, two exons 43–57%, 4–5 exons 20–30%, ten or more 0–6%. Length decides
    whether a gene is seen at all: under 100 aa 53–83% are missed, from 1,000 aa at most 1.1%.
  - **Why the rest aren't exact:** another reading outscored the true one for 33–47% of all genes, by a median of only 3.5–3.8 units; 6–16%
    score under zero (short or weakly coding); 4–7% can't be formed under the rules (non-GT..AG introns, filtered sites and the like).
    The commonest visible error is the start (12–18% of genes, a median 209–231 nt off), then a wrong inside with both ends right (10–15%).
  - **Some misses may not be genes.** In *P. pseudocomata* 92% of the genes with nothing called have no known function (70% of the exact
    ones), and their coding score is 0.07 a codon against 0.27; named genes are missed 7.0% of the time, unnamed 21.1%. In the same way 7–14%
    of calls lie on no annotated gene. For *P. pseudocomata* the next entry settles both sides, on average if not gene by gene.
  - *Limits:* ends of transcripts aren't modelled, genes that overlap across strands are settled by score, and all four are filamentous
    ascomycetes. The arms were chosen while looking at these genomes, so **a finder built from this needs unseen genomes to be judged on**.
- **The coding score counted every interior codon twice; counting it once is worth +3.5 to +5.5 points of exact genes on five fungi**
  (2026-12-30, `splice_join_check.cs --coding` with `shared/GeneDecoder.cs`, 3 min a batch; no CSV kept). `SelfHexamerTable` is a log-odds per
  in-frame 6-mer, and both the decoder and its independent scorer summed it at stride 3; adjacent hexamers share a codon, so each interior
  codon's own marginal entered twice while the context between pairs entered once. The first-order chain over codons is
  log P(c₀) + Σ [hexamer − the codon it shares with the one before it], and the discount table was already in the model: `Junction`, the same
  codon log-odds. The coding weight is re-tuned per form on *P. bellae-mahoneyi* alone. Mode 0 reproduces arm A on all five genomes, and the
  decoder matches its independent scorer on every gene of every arm (0 of 13,105 / 14,779 / 17,180 / 15,432 / 10,576).

  | as built / counted once | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | **Exact genes** | 44.2 / **47.8%** | 51.2 / **56.7%** | 41.7 / **47.1%** | 33.2 / **36.7%** | 35.9 / **39.9%** |
  | Missed altogether | 15.3 / 13.0% | 8.1 / 4.9% | 4.3 / 2.9% | 26.5 / 23.7% | 16.4 / 13.8% |
  | Calls on no annotated gene | 7.0 / 8.2% | 13.9 / 14.8% | 9.9 / **14.7%** | 11.3 / 13.0% | 2.4 / 2.6% |
  | Merged with a neighbour | 2.73 / 0.75% | 2.23 / 0.41% | 3.83 / 0.50% | 1.91 / 0.44% | 4.93 / 0.76% |
  | Split | 0.52 / 1.46% | 1.42 / 3.21% | 3.99 / **7.69%** | 0.71 / 2.39% | 0.71 / 2.22% |

  - The *T. semiorbis* column was corrected on 2026-12-30 (exact 50.2 / 55.7%, merged 5.82 / 4.10%, split 1.29 / 2.95% before): its truth set
    held 278 duplicate gene models. The gain on it is +5.5 either way; see the correction entry after the retuning one.
  - *P. oryzae* and *A. fumigatus* were never tuned on and gain +3.5 and +4.0, so this is a defect fix, not a setting. Missed genes fall on all five.
  - **The tuner lowers the price of a gene by itself**, 15 → 10 with the site bonus 2 → 3: the double count had been propping up an inflated
    `GeneCost`, which is also why a cheaper gene bought so much on 2026-12-29.
  - **It trades fusion for fission.** Merged calls collapse and split calls rise on all five, so over-splitting grows rather than shrinking
    (*V. effusa* 7.69%). Starts barely move, and *A. fumigatus*'s worsen (start wrong 21.05 → 24.09%).
  - **Not yet a clean pass:** *V. effusa*'s calls on no annotated gene rise 4.8 points against the standing rule's 2. The cheaper gene buys the
    recall and the junk together, and the price was tuned on one genome.
  - Untested: non-overlapping hexamers (stride 6). A run's pairing then depends on where it starts modulo 6, which the per-frame prefix sums
    can't express without reworking the dynamic programme; it was the weaker of the two forms where it was reported.
  - *Provenance:* the author gave the result as a hint; this run verified it independently and reproduced all five numbers to the decimal. The
    first attempt was void (124–185 genes differed from the independent scorer) — the fault was in this check's scorer, which credited nothing
    for a run of one codon, not in the decoder, whose two forms are algebraically identical; the corrected run changed no call.
- **The price of a gene survives pooled retuning, and the splice-site models turn out not to transfer across genera** (2026-12-30,
  `splice_join_check.cs --retune`, 2 min a batch; no CSV kept). The author lifted the ≤ 2-point rule on extra calls for this line and asked for
  the price to be retuned on more genomes. The coding weight, gene price and site bonus were tuned under the chain score on the three longest
  chromosomes of *P. bellae-mahoneyi*, *P. pseudocomata* and *T. semiorbis* by mean exact-gene F1 (which is what now trades exact genes against
  junk), then applied unchanged to the genomes nobody tuned on. Decoder matched its independent scorer on every gene of every arm.
  - **The pick does not move: coding weight 0.5, gene price 10, site bonus 3**, identical to the single-genome pick, mean F1 0.5015 in 7 grid
    points (0.5007 before the 2026-12-30 loader correction, same pick). So the price was not an artefact of one genome, and *V. effusa*'s 14.7% of calls on no annotated gene is the accepted cost of the recall.
  - **Arm 7 again, the cap on any model of a gene's surroundings** — the genome's own annotated splice sites in place of the transferred ones:

    | exact genes | *V. effusa* | *P. oryzae* | *A. fumigatus* |
    |---|---|---|---|
    | as now (sites trained on *P. bellae-mahoneyi*) | 47.1% | 36.7% | 39.9% |
    | its own annotated splice sites | 47.4% (+0.3) | 39.4% (**+2.7**) | 42.6% (**+2.7**) |

    The cap is small where the site models transfer (*Venturia*, and −0.1 / +1.4 / −0.7 in the 2026-12-29 arms, all within *Podospora*'s reach)
    and **+2.7 points on the two fungi of other classes**, which were never measured this way before. So what is capped is a *better* site
    model; what is not capped is a site model **of the genome being read**. The coding table is already bootstrapped per genome, the site
    models still are not. That is the lever, not the branch point or the tract (both bootstrapped correctly and worth +0.1 to +0.2).
  - *Arm 6, the genome's own annotated coding table, is far worse under the chain score* (−2.2 / −7.9 / −15.5 points): the bootstrapped table
    beats the annotation's own. *Caveat:* the chain form's discount must be the marginal of the same model, and arm 6 pairs an annotated
    hexamer table with the annotated codon table; if those two are not formed against the same background the arm is distorted and its size
    means nothing. Arm 7 has no such confound, since it changes only which sites are kept.
- **Correction: *T. semiorbis*'s truth set held 278 duplicate gene models, because its CDS file has no gene tags; fixed in the loaders, and the
  tables that could be rerun were** (2026-12-30, `splice_join_check.cs --coding` and `--retune`, `branch_point_check.cs`, new
  `GeneStructures.KeepLongestPerLocus`; a few minutes each, no CSV kept). A split of the five fungi by strand showed *T. semiorbis* merging
  6.1% of its + genes with a neighbour against 2.1% on −, which the decoder cannot cause: it reads each chromosome and its reverse complement
  through the same code.
  - **Cause.** No record of GCA_020045945.2's CDS file carries a `GeneID` or `locus_tag` (the other four genomes of the five tag every record).
    The loaders then name a gene `sequence:lowest forward coordinate`, so two isoforms that differ at that coordinate became two genes. That
    coordinate is the 5′ end on + and the 3′ end on −, which is why + suffered more: 409 + genes (7.7%) and 133 − genes (2.5%) shared exon bases
    with a gene on the same strand, the pairs differing at the low forward coordinate and sharing the high one. The loader held 10,525 genes
    against NCBI's 10,247.
  - **Fix.** For records named by position, keep per sequence and strand the longest model and drop any that shares exon bases with a kept one.
    Tagged records pass through untouched. It gives 10,247 genes, and 7,924 complete spliced genes in training (8,167 before). It sits in both
    loaders of `splice_join_check.cs` and in `branch_point_check.cs`; `lariat_reads_check.cs` has the same naming rule but reads only
    *A. fumigatus*, which is fully tagged, and was left alone.
  - **What moved, *T. semiorbis* only.** The four tagged genomes reproduce every row of the counted-once table to the decimal. Counted once:
    exact 55.7 → 56.7%, merged 4.10 → 0.41% (+: 6.1 → 0.5%, −: 2.1 → 0.3%), split 2.95 → 3.21%, base specificity 88.3 → 85.5% (the duplicates
    had counted the same bases twice); missed and calls on no annotated gene are unchanged. The gain from counting once is +5.5 either way,
    so "+3.5 to +5.5 points" stands, and the pooled retuning picks the same price (0.5 / 10 / 3). The branch-point numbers move by 0.05 to
    0.08× on the ratios and 0.003 on the AUC; every verdict is as before ((a) 5 of 5, (b) 0 of 5, (c) passes).
  - **Not rerun, so on the old gene set.** (1) The seven-arm `--genome` table of 2026-12-29 and every entry that reads its gene list: the
    missed-gene, relative-protein and protein-search entries that quote *T. semiorbis*
    (`decoder_combination_check.cs`, `fungal_gene_evidence_check.cs`, `short_gene_homology_check.cs`, `missed_gene_signals_check.cs` read it). (2) The GC..AG rule's table: its `--gcag` option is in neither the committed script nor its history. (3) The tables of the GC..AG size,
    restored-frame ORF, UACUAAC and U-rich entries: their scripts (`gcag_size.cs`, `orf_introns.cs`, `branch_select.cs`, `urich.cs`) were never
    committed, and their *T. semiorbis* columns presumably count duplicate isoforms too. Expect their cells to move by about the amounts above;
    that is not measured. Other scripts read the CDS files with their own fallbacks (a transcript id, the header); what those do for an untagged
    genome was not examined.
- **The decoder does not favour a strand: exact genes differ by +0.5 points between + and − over five fungi, and a mirrored genome gives the
  same totals to the digit** (2026-12-30, `splice_join_check.cs --retune --price=0.5,10,3 --strand`, and the same with `--flip`, 3 to 8 min a
  batch; no CSV kept). The author asked whether the rules were proven on the + strand alone, so that the DNA should be completed
  (reverse-complemented) when it is not read on +. The decoder already reads every chromosome and its reverse complement through one code
  path, so what was open is whether the results differ by strand. The five genomes of the counted-once table, at the pooled price, with the
  loader as corrected above; outcomes split by the annotated gene's strand.

  | exact genes | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | on + (genes) | 48.1% (5,635) | 57.5% (5,068) | 48.0% (5,409) | 36.3% (6,402) | 40.1% (4,960) |
  | on − (genes) | 47.6% (5,673) | 56.0% (5,179) | 46.2% (5,411) | 37.1% (6,401) | 39.7% (4,863) |
  | **+ minus −, points** | **+0.5** | **+1.5** | **+1.8** | **−0.8** | **+0.4** |
  | 95% interval | −1.3 to +2.3 | −0.4 to +3.4 | 0.0 to +3.7 | −2.5 to +0.8 | −1.6 to +2.3 |
  | single-exon genes, + / − | 70.4 / 69.5% | 81.7 / 78.6% | 78.5 / 83.7% | 66.3 / 66.5% | 65.5 / 59.9% |
  | genes of 4+ exons, + / − | 29.0 / 29.0% | 30.9 / 28.6% | 21.2 / 18.3% | 15.5 / 14.3% | 20.8 / 22.2% |
  | merged with a neighbour, + / − | 0.6 / 0.9% | 0.5 / 0.3% | 0.6 / 0.4% | 0.5 / 0.4% | 0.8 / 0.7% |
  | calls on no annotated gene, + / − | 8.9 / 7.5% | 14.8 / 14.8% | 15.3 / 14.1% | 12.7 / 13.2% | 2.3 / 2.9% |

  - **No strand is favoured.** Pooled, 45.6% of 27,474 genes on + against 45.1% of 27,527 on −: **+0.5 points (−0.3 to +1.4**, worked from the
    table's rounded rates; genes are treated as independent, so the interval is a little narrow). + leads in four genomes and − in one, and no
    interval excludes 0 (*V. effusa*'s touches it). Single-exon genes sit about 5 points apart in *V. effusa* (− ahead) and *A. fumigatus*
    (+ ahead), in opposite directions, which looks like noise in small groups. Genes of 4+ exons favour + in three genomes (by 2.9, 2.3 and
    1.2 points), tie in one and favour − by 1.4 in the fifth.
  - **The mirror test, `--flip`.** Every sequence of the judged genome is reverse-complemented and every annotated gene moved to the other
    strand, then the same run. A strand-blind decoder gives identical totals and swapped strand rows, and that is what came out on all five:
    exact, missed, merged, split, calls, base accuracy and arms 6 and 7 are identical to the digit; each plain run's + row is its mirror's
    − row, as are the exon-count rows and the call rows, so every + minus − only changes sign (−0.5, −1.5, −1.8, +0.8, −0.4). A preference for +
    in the decoder's code would have broken that swap.
  - *Limits:* the mirror flips only the genome being judged. The models come from *P. bellae-mahoneyi* and from the genome's own long ORFs,
    and both are fitted on genes read in coding orientation (a − gene is reverse-complemented first), so a strand preference could not have
    entered there. Five filamentous ascomycetes; plants and animals, which the decoder is not built for, were not tried. The one strand gap
    this check first showed, *T. semiorbis* merging 6.1% of its + genes against 2.1% of its −, came from the loader and is the correction
    above (0.5 / 0.3% now).
- **The acceptor carries arm 7's +2.7 points, not the donor — but the donor is not nothing in *A. fumigatus*** (2026-12-30,
  `splice_join_check.cs --retune --sites`, 3 min a batch; no CSV kept). Arm 7 swapped both site models and both 99%-recall cut-offs, so its
  +2.7 was never split. Here the donor and the acceptor are taken one at a time, each with the source's cut-offs and again with the genome's
  own, in the same setting (coding weight 0.5, gene price 10, site bonus 3, nothing tuned); the decoder matched its independent scorer on
  every gene. **The run reproduces the reference to the decimal** (no swap 47.1 / 36.7 / 39.9%, arm 7 47.4 / 39.4 / 42.6%). Rule fixed before
  the run: a site carries the gain if its arm alone reaches ≥ +1.3 points of exact genes on *both* *P. oryzae* and *A. fumigatus*.

  | Exact genes (points against no swap) | *V. effusa* (control) | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|
  | no swap | 47.1% | 36.7% | 39.9% |
  | arm 7, both own | 47.4% (+0.3) | 39.4% (+2.7) | 42.6% (+2.7) |
  | source models, **own cut-offs only** (not asked for) | 47.1% (0.0) | 36.7% (0.0) | 39.9% (−0.1) |
  | 7a own donor, source acceptor, source cut-offs | 47.5% (+0.4) | 37.6% (+0.9) | 41.7% (+1.7) |
  | 7a ... own cut-offs | 47.5% (+0.4) | 37.6% (+0.9) | 41.6% (+1.7) |
  | **7b source donor, own acceptor, source cut-offs** | 48.0% (+0.9) | 38.6% (**+1.9**) | 41.8% (**+1.8**) |
  | **7b ... own cut-offs** | 48.0% (+0.9) | 38.5% (**+1.8**) | 41.8% (**+1.8**) |

  - **Rule: the acceptor carries it, the donor does not.** 7b clears +1.3 on both genomes under both cut-offs (+1.9 / +1.8 and +1.8 / +1.8);
    7a clears it on *A. fumigatus* (+1.7) and fails on *P. oryzae* (+0.9), so it fails the "both" clause. The author's guess, that the donor is
    a short conserved motif that transfers and the acceptor follows the genome, holds for *P. oryzae* and *V. effusa* and only half holds for
    *A. fumigatus*, where the donor is worth +1.7 and so does not transfer as well.
  - **The cut-offs are not a hidden factor.** Source models under the genome's own cut-offs change nothing (0.0 / 0.0 / −0.1), and swapping
    the cut-offs inside 7a or 7b moves the result by at most 0.1 point. The filter decides how many candidates the decoder sees, but not here.
  - **The two parts overlap, they do not add.** On *P. oryzae* the parts sum to +2.8 against arm 7's +2.7, but on *A. fumigatus* to +3.5
    against +2.7, so the donor's +1.7 and the acceptor's +1.8 partly buy the same genes. This is why a site can "carry" it without the other
    being worth nothing.
  - **No junk bought.** Calls on no annotated gene stay within 0.5 point of no swap (*P. oryzae* 13.0 → 12.8 / 13.0%, *A. fumigatus* 2.6 → 2.7 /
    2.7–2.8%, *V. effusa* 14.7 → 15.0–15.2%, arm 7 itself 15.9%). Split falls (*P. oryzae* 2.39 → 2.14–2.25%, *A. fumigatus* 2.22 → 1.65–1.77%)
    and merged rises a little (*A. fumigatus* 0.76 → 0.89–0.93%).
  - **What it means for step 4, and what it does not.** Step 4 narrows to an annotation-free *acceptor* model, the target the three failed
    selectors never aimed at alone. It does not reopen the line: the +1.8 to +1.9 points are what an acceptor trained on the genome's own
    *annotation* buys, and nothing measured finds the annotation's introns without the annotation (reading frames, the branch point and the
    hexamer score all failed, the best at 0.56% precision). A 0.4-point gap to the bar on *P. oryzae* is also small beside the corpus, which
    cannot certify one or two points (Rules for every session).
- **GC..AG introns make 1.1 to 1.9% of genes unrepresentable, and every one of them fails today** (2026-12-30, `gcag_size.cs`, 15 s, read-only;
  no CSV kept). The decoder only ever considers GT..AG, so genes with a GC..AG intron cannot be formed at all — they are the "non-canonical
  intron" genes the training set has always discarded. Counted from the annotated structures and the genome's bases:

  | | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | GT..AG / GC..AG share of introns | 97.25 / 0.76% | 98.95 / 1.04% | 99.36 / 0.64% | 99.15 / 0.85% | 99.34 / 0.55% |
  | Genes reachable only by adding GC..AG | 125 | 204 | 127 | 181 | 107 |
  | ... as a share of all genes | 1.11% | 1.94% | 1.17% | 1.41% | 1.09% |
  | ... of those, not exact today | 100% | 100% | 100% | 100% | 100% |

  - Beyond GC..AG the remainder is 0.00–0.27%, except *P. pseudocomata*'s 3.48% (GA..AG, GT..GG, GT..AA at about 0.14% each, which look like
    annotation noise), so GC..AG alone takes nearly all of what is available.
  - **The risk, which decides whether it pays:** GC is about as common in the genome as GT, so admitting it roughly doubles the candidate
    donors while real GC donors are under 1% of real ones — a hundredfold worse prior. Without a class-specific prior (about −4.6 beside
    `SiteBonus`) and the donor PWM retrained over the +2 position it has never seen as C, the dynamic programme floods with false candidates.
- **Introns cannot be bootstrapped from restored reading frames: the rule finds half of them and a thousand false ones for each** (2026-12-30,
  `orf_introns.cs`, 3 min, read-only; no CSV kept). The first try at a per-genome splice-site model without the annotation and without the
  decoder's own calls, so that it cannot amplify the decoder's mistakes. An ORF-restoring candidate is a GT..AG pair whose removal joins two
  stop-free stretches of 150 nt that the genomic sequence does not join: stop-free up to the GT in one of the three phases, stop-free after the
  AG in the spliced frame, and the unspliced continuation hitting a stop within the intron plus 150 nt.

  | | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | Annotated introns | 17,291 | 19,666 | 20,734 | 21,624 | 20,291 |
  | Candidates | 20.5 M | 15.0 M | 14.3 M | 20.2 M | 10.9 M |
  | Right | 9,367 | 10,846 | 11,172 | 10,759 | 10,675 |
  | **Precision / recall** | 0.05 / 54.2% | 0.07 / 55.2% | 0.08 / 53.9% | 0.05 / 49.8% | 0.10 / 52.6% |

  - **The signal is real but has no specificity.** Half the annotated introns satisfy the rule, so it is not blind; but a stop-free run of
    150 nt is common (a stop every 21 codons by chance), so joining two of them by removing some GT..AG happens 11 to 20 million times in a
    40 Mbp genome. A training set that is 99.9% noise cannot fit a PWM.
  - **Requiring the donor to have exactly one acceptor does not purify it:** precision 0.03–0.08%, recall 0.2–0.5%. Ambiguity is not the problem.
  - *A first run scored 0.0% precision and 0.1% recall because of two defects of the check, both fixed here* (only phase-0 introns were allowed,
    and the uniqueness filter was applied before counting). They cost recall, which rose to 50–55%; precision never moved, so the verdict is the
    rule's and not the defects'.
  - *Reading:* stop codons are 3 of 64, far too weak to select introns. The signal that does separate coding from non-coding is the
    bootstrapped hexamer score, which is what the decoder already uses — so a per-genome site model has to be built on that, not on reading frames.
- **UACUAAC is a budding-yeast rule, not a filamentous-fungus one: it is in 0.1 to 1.4% of these genomes' real introns, so it cannot select
  them** (2026-12-30, `branch_select.cs`, 1 min, read-only; no CSV kept). The author asked whether the branch point was used, biology holding it
  strict in fungi. It was, on 2026-12-23, but as features *added to the acceptor model*; this asks the untested question, whether it can
  **select** candidate introns well enough to bootstrap a site model. For every GT..AG pair of 40–600 bp, a branch heptamer is sought 18–40 nt
  upstream of the 3′ site, and the result judged against an annotation the rule never reads.

  | | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | Candidate GT..AG pairs | 142 M | 160 M | 194 M | 156 M | 116 M |
  | `TACTAAC` exact: share of real introns | 0.3% | 0.4% | **0.1%** | 1.4% | 0.2% |
  | ... enrichment over chance | 7.5× | 3.5× | **0.2×** | 26.5× | 3.0× |
  | ... precision | 0.091% | 0.043% | 0.003% | 0.368% | 0.053% |
  | `TACTAAC` one mismatch: recall / precision | 4.5 / 0.046% | 5.7 / 0.029% | 2.1 / 0.005% | 12.7 / 0.114% | 3.5 / 0.033% |
  | `TTCTGAC` (bootstrapped) exact: recall / precision | 0.4 / 0.033% | 0.3 / 0.034% | 0.2 / 0.022% | 0.6 / 0.073% | 0.4 / 0.041% |

  - **The strictness is real in *Saccharomyces* and absent here.** All five are filamentous ascomycetes, where the branch point is degenerate;
    this repo's own bootstrap found `TTCTGAC`, not `TACTAAC`, with the adenosine at index 5 (searched only 18–40 nt from the 3′ site). Neither
    spelling reaches 1.5% recall exactly, so no heptamer rule can gather a training set.
  - **In *V. effusa* the yeast motif is *depleted*** (0.2× chance, precision 0.003%), and in *P. oryzae* it is enriched 26.5× — the widest
    spread of any signal measured on these genomes, and unexplained.
  - Together with the ORF-restoring failure above, both annotation-free ways of selecting introns are out: one has recall without specificity,
    the other has neither.
  - **The distance window alone excludes nothing** (2026-12-30, `distance.cs`, 35 s; the author asked, the branch adenosine having to sit
    15–45 nt from the 3′ site because the chain cannot bend nearer). Both earlier tests imposed the window *together with* a motif; alone it is
    not a filter. At least one A in −45..−15: **99.87 / 99.96 / 99.98 / 99.94 / 99.91% of real acceptors and 99.82 / 99.88 / 99.95 / 99.79 /
    99.91% of candidates**, so it throws away 0.05–0.21% of candidates and loses 0.02–0.13% of real sites. The window holds 7.4 to 8.6
    adenosines on average, as a 31 nt window at this A content must. The constraint is real and carries no information.
    - Adding a pyrimidine either side of the A excludes 14.4–20.2% of candidates while losing 6.2–9.7% of real sites: about twice as many
      candidates as real sites, far short of a filter.
    - *Corrected 2026-12-30:* that rule was called the least negotiable part of the core, and it is the wrong motif. In `YNYURAY` the base
      just before the branch A is a **purine**; the core is `TRAY` (T two before, purine before, pyrimidine after). A pyrimidine on both
      sides rejects the branch A of both `TACTAAC` and the bootstrapped `TTCTGAC`, so the 6.2–9.7% says only how many introns have *some*
      A that fits, not how often the branch point does. `TRAY` alone was not measured; at equal base frequencies it occurs about 0.5 times
      by chance in a 31 nt window, so it would not select introns either (computed, not measured).
    - So for **selecting introns** the branch point is settled on all three counts: the motif is too degenerate here (0.1–1.4%), the U-rich
      medium separates at AUC 0.59–0.64, and the distance window is satisfied by everything. **Locating** it inside an annotated intron is a
      different question, measured on 2026-12-30 (`branch_point_check.cs`, below): there it is enriched 2.9–3.6× and 11× conserved between
      the two *Podospora* genomes, which changes nothing here, since selection needs orders of magnitude and not a factor of three.
    - *Corrected 2026-12-30:* the branch distances of q1/median/q3 21/27/34 nt were cited here as confirming the biology. They don't: the
      bootstrap searched only 18–40 nt from the cut, where a uniformly random pick gives 23/29/35.
- **The hexamer score cannot select introns either, so per-genome splice-site models have no way in** (2026-12-30, `hexselect.cs`, 40 s,
  read-only; no CSV kept). Step 4's last route, on the two genomes the card named. A candidate GT..AG pair is eligible if both flanks of 90 nt
  are open frames, and is ranked by how much better they read as one coding stretch spliced than unspliced, under the genome's own
  bootstrapped hexamer table — no annotation, no gene-level decision of the decoder's. The top N are taken, N being the number of real introns.

  | | *P. oryzae* | *A. fumigatus* |
  |---|---|---|
  | Eligible candidates | 77.5 M | 44.8 M |
  | Right in the top ~21,000 | 121 | 92 |
  | Expected at random | 6.0 | 9.2 |
  | **Precision / recall** | **0.56 / 0.56%** | **0.45 / 0.45%** |

  - **Enriched 20× and 10× over chance, and still 99.5% noise.** The signal is genuine, which the two earlier routes could not claim, but a
    PWM cannot be fitted to a set where 199 of every 200 members are false.
  - *The base rate is what defeats it:* 45 to 78 million eligible pairs against about 20,000 real introns, roughly 1 in 3,000. Enrichment of
    one or two orders of magnitude leaves precision under a percent, and selection here needs three or four.
  - *A first run scored exactly at chance (1 right against 1 expected) because the upstream flank's term cancelled algebraically out of the
    score, so nothing required it to be coding; fixed here, together with requiring both flanks to be open frames.*
  - **With this, step 4 is closed.** Reading frames give recall without specificity (0.05–0.10%), the branch point gives neither (0.003–0.368%),
    and the coding score gives real but insufficient enrichment (0.45–0.56%). The +2.7 points that the genome's *annotated* sites are worth
    stay an oracle: there is no annotation-free way to reach them with any signal measured on these genomes.
- **GC..AG introns cost about a point of exact genes on all five fungi, so the rule fails and the line stops** (2026-12-30,
  `splice_join_check.cs --retune --gcag`, 2.5 min a batch; no CSV kept). Built as step 3 of the reopening card. `IsGt` is one chokepoint, so
  the minor class entered the annotated donors, the candidates offered to the decoder and the gene filter together; `DecoderModel.AllowGcAg`
  lets the independent scorer form them too. The prior was **learned, not set**: the donor window covers the dinucleotide, so with GC donors
  among the positives the PWM's +2 column scores C about 4.6 below T. Rule, fixed before the run: ≥ +0.8 points of exact genes on four of the
  five, a fall on none, and ≤ +2 points of calls on no annotated gene.

  | GT..AG only / with GC..AG | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | **Exact genes** | 47.8 / **47.0%** | 55.7 / **54.7%** | 47.1 / **46.0%** | 36.7 / **35.7%** | 39.9 / **38.9%** |
  | Change | −0.8 | −1.0 | −1.1 | −1.0 | −1.0 |
  | Missed | 13.0 / 13.5% | 4.9 / 5.2% | 2.9 / 3.1% | 23.7 / 23.9% | 13.8 / 14.3% |
  | Calls on no annotated gene | 8.2 / 8.1% | 14.8 / 14.6% | 14.7 / 14.4% | 13.0 / 12.8% | 2.6 / 2.5% |
  | Split | 1.46 / 1.47% | 2.95 / 3.16% | 7.69 / 7.98% | 2.39 / 2.68% | 2.22 / 2.34% |

  - **Fails on all five, not four.** Nothing to salvage by the rule as written.
  - **The mechanism worked; the arithmetic did not.** Genes dropped from training for a non-canonical intron fall from 456 / 445 / 206 / 127 /
    183 / 255 to 333 / 320 / 2 / 0 / 0 / 20, so GC..AG was indeed almost all of what was being discarded, and those genes are now trainable and
    formable. They still do not become exact calls, while GC candidates take calls the GT-only decoder got right: missed and split both rise.
  - **The predicted risk did not happen.** Calls on no annotated gene *fell* slightly on every genome, so the learned prior stopped the
    flooding the hand-set −4.6 was meant to prevent. The failure is competition among donors, not junk: roughly twice the candidate donors, and
    the ones that win wrongly cost more than the newly reachable genes pay.
  - *Left untested:* a harsher prior than the data's own, which would trade back some of the 1.1–1.9% of genes that are now formable. The
    stop rule did not provide for it, so it needs a new card.
- **A U-rich medium at a measured distance marks the 3′ site only weakly here, as the 2026-12-23 reading implied** (2026-12-30, `urich.cs`,
  1.5 min, read-only; no CSV kept). The author asked whether the plant approach — locating the branch point by distance and pyrimidine context
  rather than by a strict heptamer — would carry. Real acceptors against candidate AGs that have a GT 40–600 bp upstream, each signal alone, so
  this is separation and not a fitted model.

  | AUC | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | Pyrimidine share −30..−3 | 0.598 | 0.612 | 0.587 | 0.631 | 0.607 |
  | U share −30..−3 | 0.617 | 0.623 | **0.508** | 0.631 | 0.636 |
  | Longest pyrimidine run | 0.508 | 0.527 | 0.488 | 0.557 | 0.517 |
  | Branch A 18–40 nt up, in a pyrimidine context | 0.587 | 0.561 | 0.546 | 0.551 | 0.572 |

  - **The signal is real and small.** Real acceptors run 51.9–53.9% pyrimidine against 47.8–48.7% for candidates, and 26.8–30.0% U against
    22.9–26.9%. At AUC 0.59–0.64 it cannot select introns: against roughly 7,000 candidate AGs per real one, selection needs near-perfect
    separation, which is why the 7-mer at 14 bits already failed and a 3-to-5-bit composition rule is weaker still.
  - ***V. effusa* has no U signal at all** (0.508) while its pyrimidine share still separates at 0.587, so what it carries is C, not U.
  - This is consistent with 2026-12-23, where the tract's purity, its longest pyrimidine run and the branch distance were all already features
    of the acceptor model and together moved intron sensitivity by +0.1 and +0.2 points.
- **Inside an annotated intron the branch point *can* be located: candidates are enriched 2.9–3.6× over a dinucleotide-shuffled control and
  11× conserved between the two *Podospora* genomes — but the U-rich rule is backwards here, so it drops** (2026-12-30,
  `branch_point_check.cs`, 1 min, read-only; no CSV kept). The card's three marks, rules fixed before the run
  (`docs/platform/README.md`, Open work, Genes). This is *locating*, not *finding*: the intron is given, which is the question the 2026-12-30
  selector failures above left open. Nuclear spliceosomal GT..AG introns of the longest complete isoform (16,597–21,061 a genome, 95.9–99.2%
  of all introns, mitochondrial sequences left out); a candidate is an A 10–80 nt from the 3′ cut with `TRAY` around it and no AG between it
  and the intron's own AG bar the first 10 nt; ranked by Turner 2004 nearest-neighbour pairing energy with U2's `GUAGUA`, the A bulged out
  (NNDB tables, cited in the script, not typed from memory). The control is an Altschul–Erikson doublet shuffle of each intron's interior,
  which keeps all 16 dinucleotide counts and both splice sites. Band 11–25 nt, chosen on *P. bellae-mahoneyi* alone at 3.61× and applied
  unchanged. The *T. semiorbis* column was rerun on 2026-12-30 after the loader correction (see the correction entry after the 2026-12-30
  retuning entry): it had counted duplicate isoforms as separate genes, and no verdict changes.

  | Band 11–25 nt | *P. pseudocomata* | *T. semiorbis* | *V. effusa* | *P. oryzae* | *A. fumigatus* |
  |---|---|---|---|---|---|
  | Candidates per intron, real / shuffled | 0.948 / 0.263 | 0.957 / 0.304 | 0.845 / 0.278 | 0.768 / 0.248 | 0.839 / 0.294 |
  | **(a) ratio** | **3.61×** | **3.15×** | **3.04×** | **3.10×** | **2.85×** |
  | ... strict rule 3 | 4.04× | 3.61× | 3.48× | 3.55× | 3.19× |
  | ... over 15–25 nt only (report) | 2.95× | 2.85× | **1.53×** | 3.37× | 2.25× |
  | **(b) upstream U share, AUC** | **0.444** | **0.464** | **0.462** | **0.459** | **0.469** |
  | Introns with no candidate, real / shuffled | 18.5 / 76.5% | 19.3 / 73.4% | 25.8 / 75.3% | 34.2 / 77.7% | 28.3 / 73.9% |

  - **(a) passes 5 of 5** (rule: ≥ 2× in four of five), and survives the strictest reading: on the strict form of rule 3 it rises to
    3.2–4.0×, and restricted to the author's ≥ 15 nt soft limit it still passes four of five, *V. effusa* falling to 1.53×.
  - **Where the enrichment sits is a caution, and it is reported rather than re-banded.** The ratio falls monotonically with distance on the
    training genome — 4.35× at 10–14 nt, 3.54× at 15–19, 2.30× at 20–24, 1.54× at 25–29, 1.04× at 35–39 and below 1 past 40 — so it peaks
    nearer the 3′ cut than the biology expects, and 24.7–66.6% of a genome's candidates in the band sit at ≤ 14 nt, where **rule 3 as written
    can reject nothing** (its scan runs from the A + 11 to the intron's last base but three, which is empty there). What drives it is
    composition the shuffle cannot keep: real introns are 30.1% A and 25.9% T at 10–14 nt from the cut against the shuffle's 24.5% and 29.1%,
    and by 45–49 nt that has reversed to 19.5% A / 31.6% T against 22.7% / 29.2%. The doublet shuffle keeps all 16 counts but not where they
    sit, so it spreads the 3′ region's own composition over the whole intron.
  - **(b) fails 0 of 5, and not narrowly — it is reversed.** The top candidates' upstream U share is 26.7–29.3% against the shuffled 28.1–30.7%
    (AUC 0.444–0.469, bar 0.55). The cause is visible in the same composition profile: in these genomes the T-rich stretch lies 5′ of the
    A-rich zone the candidates fall in, so a window 6–25 nt upstream of a candidate is *less* T-rich than a shuffle that spreads T evenly.
    Consistent with `urich.cs` above, where the tract was read −30..−3, mostly downstream, and with *V. effusa* carrying C rather than U.
    Per the card's stop criterion the U-rich rule drops.
  - **(c) passes, and the obvious confound does not explain it.** 7,077 one-to-one protein pairs between the two *Podospora* genomes gave
    11,886 aligned intron pairs. The top candidate's A changed in 28 of 10,304 (0.27%) and the T two before it in 28 of 10,304 (0.27%),
    against 3.00% for every other A and 3.26% for every other T in the same introns: **pooled ratio 0.086 (95% CI 0.067–0.112**, bar 0.8 with
    the CI under 1). Against the same letters *at the same 11–25 nt distances*, where the 3′ end's own constraint applies to both, the ratio is
    0.089 (0.068–0.116), so this is not "the 3′ end is conserved". The A and the T changed together in only 6 of the 28, so the two are
    largely independent events. Positions inside one intron are not independent, so the CI is optimistic.
  - **What the kept candidates look like:** rank 1 at a median 13–18 nt from the cut and 42–63 nt from the 5′ site, mean pairing energy −6.5 to
    −7.4 kcal/mol (a perfect `TACTA`-A-`C` is −9.22); 9.7–13.8% of introns carry a second candidate, at −2.9 to −3.1.
  - **What this does and does not show.** The annotation marks no branch point, so this is enrichment and conservation, never that a given A is
    the one. Nothing in the platform needs a branch point, and the selector line above stays closed: a signal that is 3× enriched inside a
    given intron is nowhere near the three or four orders of magnitude that finding introns needs. Direct proof would be RNA reads crossing the
    lariat junction; whether the five *Aspergillus* runs hold any is still unchecked.
  - **Follow-up, conservation by distance: the constraint is strongest *nearest* the 3′ cut and decays away from it, and the 10–14 nt bin is
    real** (2026-12-30, `branch_point_check.cs --by-distance`, exploratory, approved after the marks were read and changing none of them).
    Rank 1 taken per intron inside each bin, over the same 11,886 aligned pairs; the background is the same letters at the distances the two
    positions occupy (other A over the bin, other T over the bin plus two). Fixed before the run: 10–14 nt counts as real only if the upper
    95% limit is below 0.5.

    | Bin | Introns | Branch A | Branch T | Branch rate | Other rate | Ratio (95% CI) |
    |---|---|---|---|---|---|---|
    | **10–14 nt** | 5,843 | 19 | 18 | 0.32% | 3.19% | **0.099 (0.071–0.138)** real by the fixed rule |
    | 15–19 nt | 4,192 | 27 | 27 | 0.64% | 3.01% | 0.214 (0.162–0.282) |
    | 20–24 nt | 1,986 | 27 | 25 | 1.31% | 3.01% | 0.434 (0.329–0.574), CI spans the bar |
    | 25–29 nt | 972 | 16 | 25 | 2.11% | 2.92% | 0.722 (0.530–0.984) |

    - **The 10–14 nt zone is not an artefact of rule 3 going vacuous there.** It is the most conserved bin of the four, at a distance-matched
      background of 3.19%, and it holds the most introns. Skipping 4 nt after the A instead of 10 — so that rule 3 bites in that zone too —
      reproduces it: 0.107 (0.076–0.150), 0.234, 0.424, 0.794 across the four bins. Whatever sits there is under purifying selection.
    - **The gradient runs the wrong way for the textbook branch point**, which would put it at 18–40 nt: conservation decays monotonically
      with distance and is weak by 25–29 nt, where the CI nearly reaches 1. So the author's ≥ 15 nt soft limit excludes the most constrained
      of the four bins measured.
    - *What it cannot settle:* the annotation marks no branch point, so this locates **constrained `TRAY` adenosines**, not branch points. At
      10–14 nt they sit just 5′ of the acceptor's own pyrimidine region, so a 3′-splice-site element is as good an explanation as a branch
      point, and nothing here separates the two.
  - **Lariat-spanning RNA reads, step 0: the five *Aspergillus* runs hold none, so the direct test stops** (2026-12-30,
    `lariat_reads_check.cs`, 53 s, count only; no CSV kept). The five Af293 runs (`DRR101031/36/41/42/47`) are 60 nt single-end, 54,754,881
    reads in all. A lariat read is intron body ending at the branch adenosine followed by the intron's own 5′ end, so each read was tried
    both ways round for the first 16 nt of any of 19,803 canonical GT..AG introns, at least 15 nt in, and then for 15+ nt before it matching
    *that intron's body* (offset 16 or more, ending 3 or more from its 3′ end, one mismatch allowed). Rule fixed before the run, the author's
    stop criterion: at least 200 distinct introns with an unambiguous such read and decoys at most 10% of it.
    - **Stage 1 is plentiful and is not lariats:** 82,123 reads (0.15%) carry an intron's 5′ end well into the read, which is unspliced
      pre-mRNA with exon before it. **Stage 2 gives 186 reads on 6 introns** (3.4 per million reads; 3 introns with two or more reads, 2 with
      five or more), against 200 required. Decoys: 0 against a different intron, **25 against the same intron reversed, 13.4% of 186**, over
      the 10% limit. Both clauses fail.
    - **The 186 are not lariats either.** The base just before the jump is **G in 96.2% and T in 3.8%, A in none**, against 24.4% A across
      intron bodies, and the intron's next base is G in 89.2%. A branch adenosine would put A there. Most come from one run (`DRR101036`,
      144 of 186) and a handful of G-rich introns: a repeat, not a branch.
    - **The control that makes the null count:** 2,235 of 2,240 synthetic lariat reads (30 nt of an intron's body then its first 30 nt, half
      with a mismatch, half reverse-complemented) are found, 1,118 of 1,120 of the mismatched ones. So the detector would have seen real
      lariats at this length, and these runs hold essentially none.
    - *Not known:* how the five libraries were prepared. A poly-A-selected library carries no lariats, since they have no tail, and that
      would explain this; a search on the accession found no record, and nothing on disk says. So this says nothing about *Aspergillus*
      lariats in general, only about these runs.
    - **Consequence:** whether the conserved 10–14 nt zone is a branch point or a 3′-splice-site element stays open. The one direct test
      would need ribo-depleted total RNA with far more depth, which is a new download and a decision for the author, not a step of this card.
      No distance distribution was read, by design.
    - **The pilot on rRNA-depleted and total-RNA runs finds none either** (2026-12-30, `lariat_reads_check.cs --dir total`, 75 s). One run each
      of the two small studies that name rRNA depletion in their methods: `SRR18430054` (PRJNA818612, 24,377,569 reads of 50 nt) and
      `SRR12036538` (PRJNA640098, stranded, RiboZero-depleted, 29,657,301 reads of 65 nt), 54.0 M reads in all. The detector passes its
      self-test again (2,235 of 2,240 synthetic lariat reads). **4 introns carry a stage-2 read against a rule of 200, and the decoys are 27.1%
      of the real count against 10%.** The hits are not lariats: the base before the jump is G in 84.1% and T in 15.3%, A in 0.6%, and 167 of the 170
      come from one intron in one run. The libraries are not empty of unspliced RNA (51,140 reads in the stranded run carry an intron's 5′ end
      in the body of the read, 0.17%), so this is not a library with no pre-mRNA; it holds no lariats at this depth.
    - **So 108.8 M reads across seven public *A. fumigatus* runs, poly-A or depleted, give no lariat.** The direct test of whether the conserved
      10–14 nt zone is a branch point cannot be made with public data of this kind at this depth; a larger set from the same studies would
      only be worth pulling on a reason this pilot does not give. What would be needed is RNA made to hold lariats (for example a
      debranching-enzyme mutant or nuclear RNA), which is general knowledge here and not something checked for this species.
  - *Three choices the card left open, fixed in the script and reported:* `GG/UU` uses the measured +0.47 rather than the −0.5 the NNDB prints
    for structure prediction; the `GGUC/CUGG` three-stack special case and the per-G·U-end term are left out; and a stack whose two pairs are
    not both Watson–Crick or G·U has no table entry and contributes nothing. Introns too short to span the band (0.0–0.6%) are truncated, not
    excluded, so both arms share a denominator and the ratio is unaffected.
- **More than half of the *Podospora* genes the decoder misses don't behave like coding sequence; protein search is too weak a judge to say so
  for every fungus** (2026-12-29, `podospora_codon_check.cs`, 20 s, and `fungal_gene_evidence_check.cs`, 70 s; no CSV kept). Queries are the
  decoder's exact genes, misses and calls on no annotated gene (≥ 50 aa).
  - **Codon position, *P. pseudocomata* laid on *P. bellae-mahoneyi*** (no annotation or catalogue trusted). Real genes put their
    differences on codon position 3, noncoding DNA on all three alike. Exact genes 65%, their exon structures dropped at random clear places
    33%. The real share of a group is read between those two, from pooled differences and gene by gene at equal numbers of differences:

    | | Genes | Differences on position 3 | Real share, pooled [95%] | Real share, by gene [95%] |
    |---|---|---|---|---|
    | Exact, no known function | 3,414 | 60.9% | 87% [84–90] | 94% [91–96] |
    | **Missed** | 1,958 | 47.4% | **45% [42–48]** | **41% [37–44]** |
    | Missed, named | 196 | 70.0% | 116% [106–125] | 98% [90–105] |
    | Missed, no known function | 1,762 | 45.4% | 39% [35–42] | 34% [30–37] |
    | Missed, scores under zero | 1,385 | 42.9% | 31% [27–34] | 29% [24–33] |
    | Missed, outscored by another reading | 280 | 61.0% | 88% [80–95] | 93% [86–99] |
    | Missed, under 100 aa | 519 | 38.8% | 18% [11–24] | 17% [11–25] |
    | **Extra calls, clear of genes** | 630 | 40.4% | **23% [13–35]** | **17% [10–24]** |

    65% of the extra calls have no counterpart that could be aligned (absent or repeated; 9% of misses, 3% of exact genes), so their row rests
    on 221. If the misses that don't look coding were dropped from the annotation, exact genes would go from 43% to about 48%.
  - **Protein search, step 0 fails its rule.** Best score on the residue layer against 57 annotated fungi, own genus left out, with the cut at
    5% of decoys per length band. Exact genes past it: 60.9% / 67.0% / **45.4%** (*Podospora* / *Trichoderma* / *Venturia*; rule 50% in all
    three). Likely why: *Venturia*'s class has 3 other genera in the catalogue, the other two's class 9. The pass in the first two also leans
    on pooling the decoys: against opposite-strand decoys alone it is 44% / 49% / 18%.
  - *Read as description only, since step 0 failed:* misses pass at 0.36 / 0.84 / 0.78 of the rate of exact genes of the same lengths, extra
    calls at 0.10 / 0.35 / 0.15. So the *Podospora* finding on misses isn't general: *Trichoderma*'s look mostly real.
  - **The two methods agree:** *Podospora* misses with a homolog have 64% of their differences on position 3, those without 43%.
  - *Limits:* a real gene evolving without constraint looks noncoding here, so no single gene is proven false, and only one genus was tested.
    The per-gene cut passes 5% of controls overall but 21–34% of those with under ten differences, hence the correction.
- **Lined up at the start codon, the missed genes show the ordinary Kozak context and the ordinary codon pattern, only diluted; no
  Shine-Dalgarno and no pattern of their own** (2026-12-29, `missed_gene_signals_check.cs`, 15 s; an exploration without a rule, no CSV kept).
  The control is chance ORFs (≥ 50 aa, first ATG after a stop) in DNA clear of genes. "Share" places a group's mean score between the
  control's and the exact genes'.

  | Missed genes | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | Genes; ATG, stop, no stop inside | 1,953; 100% | 1,178; 99.8% | 722; 100% |
  | Kozak: A or G at −3 (exact / chance ORFs) | 75% (95 / 52) | 83% (93 / 49) | 87% (91 / 52) |
  | Kozak share [95%] | 53% [50–55] | 78% [75–81] | 82% [79–86] |
  | Shine-Dalgarno 4-mer at −20..−5 / same span at −60..−45 | 8.8% / 8.0% | 6.1% / 7.1% | 4.3% / 6.5% |
  | Codon share [95%] | 53% [51–55] | 85% [82–88] | 94% [91–97] |
  | Codon preferences against the exact genes': correlation, slope | 0.96, 0.52 | 0.98, 0.85 | 0.94, 0.92 |
  | AUC against chance ORFs, 49 codons: exact genes' table / table trained on the missed | 0.825 / 0.836 | 0.918 / 0.917 | 0.927 / 0.937 |

  - The Kozak consensus is the fungal one, `CA` at −4, −3 and G at +4. Shine-Dalgarno is absent from the exact genes too (5.2% against 5.0%),
    as expected: eukaryotic ribosomes don't use it.
  - **The missed are a mixture.** Those with a homolog look like ordinary genes (Kozak 86–97%, codons 89–108%), and so do those outscored
    by another reading (84–93%, 95–107%). Those without a homolog are at 43% / 43% in *Podospora*, 56% / 59% in *Trichoderma*, 75% / 86% in *Venturia*.
  - **Why a real signal still isn't enough:** *Podospora*'s clear DNA holds 48,262 chance ORFs of ≥ 50 aa and 9,473 of ≥ 100 aa.
  - *Limits:* the share is biased both ways (our exact genes were partly chosen by these scores; the annotation's own predictor favours
    ORFs that have them). For *Podospora* the codon-position test, which has neither bias, says 41–45%.
- **Half to two thirds of the misses "outscored by another reading" come from a defect in our decoder, not from a better reading**
  (2026-12-29, `decoder_combination_check.cs`, 10 s; the cheap checks behind a card, no rule, no CSV kept).
  - **What outscored them.** Of 280 / 444 / 289 such misses (*Podospora* / *Trichoderma* / *Venturia*), 188 / 224 / 139 score a median 22–25 and
    have no call lying across them. In all 551 a longer call on their own strand had covered them, lost to a call on the other strand, and
    the freed stretch was never decoded again. The rest lost to an opposite-strand call, itself on an annotated gene 55–62% of the time.
  - **They are the small part.** Outscored genes are 33% / 37% / 47% of all genes; those missed altogether 2.5% / 4.2% / 2.7%. The others are
    called with the wrong structure, behind by a median 4.1–4.6 units.
  - **A codon table trained on the misses doesn't complete the ordinary one; it stands in for gene length.** Held-out misses against chance
    ORFs, AUC: exact genes' table 0.749 / 0.862 / 0.960, with the misses' table added (logistic) 0.905 / 0.872 / 0.958, with length
    added instead **0.924 / 0.980 / 0.990**. At 5% of chance ORFs the misses' table alone adds 17.5% / 3.0% / 3.8% of the misses. In *Podospora*
    it lifts the misses that don't evolve like coding sequence as much as those that do (+14 and +15 points). *Limit:* chance ORFs are short
    by nature, so length helps here more than it would between two readings of one gene.
  - **A longer start model is better.** Real starts of all annotated genes against ATGs inside coding sequence, AUC: the decoder's 12 bases
    before the start 0.842 / 0.858 / 0.860; 30 bases 0.857 / 0.880 / 0.880; 30 bases as a first-order letter chain **0.866 / 0.890 / 0.883**. At
    the cut finding half of the starts, inside ATGs passing fall from 6.3 / 5.5 / 6.0% to 4.2 / 2.9 / 3.8%.
- **The decoder's defect is fixed (+0.6 to +1.3 points of exact genes, misses down 2.3–3.4); a longer start model misses its rule and a bonus
  per codon isn't wanted** (2026-12-29, `splice_join_check.cs --improve`, 3 min; card "fix and sharpen the fungal decoder", rules fixed before
  the run and written in the script; no CSV kept). Tuned on *P. bellae-mahoneyi* only, one change at a time.

  | Exact genes / missed / calls on no annotated gene | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | Arm 5, as above | 43.10 / 17.59 / 7.01% | 48.91 / 11.49 / 14.00% | 41.10 / 6.73 / 9.72% |
  | **A freed stretches decoded again: kept** | **44.19 / 15.28 / 7.00%** | **50.20 / 8.10 / 13.94%** | **41.68 / 4.26 / 9.94%** |
  | B = A + 30-base start chain: not kept | 45.46 / 14.26 / 7.29% | 51.01 / 7.16 / 14.88% | 42.45 / 3.48 / 12.82% |
  | C = A + bonus per codon: not kept | the training genome picks 0 | | |

  - *A* brings the hidden genes from 188 / 224 / 139 to 0 in all three, and no call's score differs from the independent scorer.
  - *B* gains 1.27 / 0.81 / 0.77 points; the rule asked for 1.0 in two of three. It finds more genes but doesn't mend starts: the start is
    wrong as often as before (18.0 / 12.4 / 18.3% of genes). *C*'s length effect, strong against chance ORFs, vanishes between readings.
  - **Why starts stay wrong (arm 5):** a median 3–7 units separate the readings. Only 46 / 40 / 31% are another ATG in the same first exon, which
    a start model could mend. In 46 / 47 / 40% the call begins further in, nearly always with fewer exons: the first exon or exons are lost.
  - The confirmation on unseen fungi asked for +2.0 points on both. Arm A alone gives at most 1.3 here, so it wasn't run.
  - **What is still missed with A** (`--genome --again`, then `missed_gene_signals_check.cs`): 1,723 / 823 / 455 complete genes whose letters are
    ordinary. All but 2 of the 3,001 start with ATG, their stops and G+C are close to the exact genes', and 96.8 / 98.5 / 99.6% of their introns are GT..AG.
    They are short: a median 136 / 201 / 126 aa against 424 / 416 / 395. 71% score under zero; an intron that isn't GT..AG explains 3%.
  - **After the stop codon, real genes avoid C** (same script): C follows it in 7 / 9 / 10% of exact genes and 24–27% of chance ORFs, A or G in
    66–69% and 49–50%. Missed genes with a homolog look like the exact ones (C 5–9%). The signal is weak: the 30 bases after the stop tell exact
    genes from chance ORFs by 1.8 / 0.8 / 0.6 bits, the start context by 3.8 / 3.1 / 2.8. Misses found at 1% of chance ORFs: codons alone 22.0 /
    46.9 / 37.6%, with the start 26.7 / 53.6 / 58.2%, with the stop too 29.6 / 54.1 / 61.8%. Not tried in the decoder: the stronger start chain already missed its rule.
  - **Stop codon and next base as one signal,** which is what the release factor touches: TGA+C is the most avoided or nearly so, 3 / 2 / 5% of
    exact genes against 13 / 11 / 10% of chance ORFs. The favourites differ by genome (TAA+G, TAA+A, TAG+A). The pair says little more than its
    two parts: AUC 0.669 / 0.648 / 0.624 against 0.661 / 0.645 / 0.615. A weak letter signal, learned per genome.
  - **The signals as a yes-or-no pattern** (A or G at −3, ATG to stop, no C after it): 88 / 85 / 81% of exact genes pass, and so do 18,913 / 18,064 /
    15,949 chance ORFs. Start, stop and 49 codons as weights, cut to pass as many exact genes, let through 472 / 609 / 767. Asking for GCC, GAC, GAG or
    AAG as the second codon keeps only 13–16% of exact genes: the four are 12–15% of a gene's codons all along it, against 7% by chance.
- **Aligned with the annotated proteins of the other fungi on disk, 707 of the 2,970 genes still missed have a relative over their whole length, but only
  202 of those are short** (2026-12-29, `short_gene_homology_check.cs`, 6 min, no CSV kept; the cheap check behind a card, no rule).
  Smith-Waterman against 7 to 8 fungi of other genera, low-complexity stretches masked, the cut set by shuffled proteins (0.5% pass); "whole
  length" is 70% of both proteins.

  | | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | Missed genes with a hit / over the whole length | 473 / 244 of 1,692 | 494 / 343 of 823 | 194 / 120 of 455 |
  | Of these under 150 aa, whole length (share of all genes) | 79 (0.7%) | 72 (0.7%) | 51 (0.5%) |
  | All lengths, whole length (share of all genes) | 2.2% | 3.3% | 1.1% |
  | Exact genes of the same lengths, whole length | 56% | 52% | 40% |
  | Chance ORFs in the genome, hit / whole length (estimate) | 325 / 0 | 476 / 12 | 198 / 0 |

  - Whole-length relatives are nearly free of chance hits, so what they find can be trusted. A median 51–57% of residues are the same.
  - Missing the relative is common even for exact genes, so having none proves nothing.
  - *Limits:* the gene's exons were given, so these are ceilings for a search of the DNA. An annotation made with protein evidence would favour genes with relatives.
- **Relatives judge introns and stops well and starts badly, so as a judge of every wrongly called gene they fail the rule** (2026-12-29,
  `short_gene_homology_check.cs --readings`, 20 min, no CSV kept; step 1 of the card "relatives' proteins as evidence"). For each gene called with
  the wrong structure, the annotated reading and ours are aligned with the same relative; residues left over on either side cost. Rule, fixed
  before the run: annotated reading wins ≥ 70% of the decided pairs, those ≥ 30% of the genes, in all three genomes.

  | Annotated reading wins (decided genes) | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | All wrongly called genes | **63.0%** (1,906): fail | 79.4% (2,248) | 82.9% (2,461) |
  | Decided, share of those genes | 41.7% | 51.8% | 42.2% |
  | Both ends right, inside wrong | 86.0% (442) | 94.6% (596) | 91.2% (705) |
  | Stop wrong | 81.4% (323) | 89.0% (546) | 89.0% (490) |
  | Start wrong | 44.1% (844) | 68.1% (583) | 82.2% (758) |

  - Step 2, the search of the DNA, wasn't run. The score favours the shorter reading (the annotated one wins 78 / 81 / 88% when shorter, 54 / 77 / 75%
    when longer), so part of the start result may be the score's doing.
  - **Wrong introns and stops are usually one step from right.** Of the genes with the right start but a wrong inside or stop (16.4 / 19.6 / 25.3% of
    all), 73 / 63 / 64% differ by one intron: missing, extra, replaced or with one end moved. A missing one is the commonest (35 / 28 / 30%).
- **A relative's protein corrects the decoder's introns and stops: exact genes +2.3 / +3.9 / +3.8 points, step 1 passed** (2026-12-29,
  `splice_join_check.cs --relatives`, 25 min, no CSV kept). For each call with a relative over its whole length, one intron is added,
  dropped, replaced or moved at one end, the start kept and the stop following, up to two rounds; a change is taken if decoder score + w x relative
  score rises. Rule, fixed before the run: exact genes ≥ +2.0 points in two of three genomes, a fall in none, four genes fixed for one broken.

  | | *P. pseudocomata* | *T. semiorbis* | *V. effusa* |
  |---|---|---|---|
  | Exact genes before / after | 44.2 / 46.4% | 50.2 / 54.1% | 41.7 / 45.5% |
  | Genes fixed / broken | 302 / 46 | 440 / 30 | 441 / 35 |
  | Exact calls with a relative, share broken | 1.4% | 0.8% | 1.4% |
  | Calls with a relative over the whole length | 5,754 of 10,206 | 6,167 of 10,999 | 5,053 of 11,810 |
  | Right start, inside or stop wrong, of all genes | 16.4% | 19.6% | 25.3% |
  | ... with a relative | 9.0% | 11.4% | 12.6% |
  | ... and the true reading among those tried | 5.5% | 7.0% | 7.2% |

  - Settings from *P. bellae-mahoneyi* alone: the score 2 x alignment / (sum of the self-alignments), the one closest relative, w 160 (+2.63 points there,
    335 fixed, 45 broken). Averaging three relatives tied with it; twice the weight breaks three times as many genes, four times loses.
  - About half of the reachable genes are fixed. The larger loss comes before: nearly half of the wrong genes have no relative over the whole length.
  - The candidate scores are the decoder's own (no reading one change away beats a call at w 0), and the quick estimate that skips hopeless changes
    lost none of 142,000 readings on a sample.
  - *Limits:* the two error classes were chosen after seeing these three genomes, and an annotation made with protein evidence would favour the relative.
    Step 2 below tests the first of these, not the second.
- **Confirmed on two unseen fungi: exact genes +3.9 / +3.2 points with nothing tuned, step 2 passed** (2026-12-29, `splice_join_check.cs --relatives --unseen`,
  12 min, no CSV kept). Settings as step 1 chose them. Rule, fixed before the run: exact genes ≥ +2.0 points on both.

  | | *Pyricularia oryzae* | *Aspergillus fumigatus* |
  |---|---|---|
  | Exact genes before / after | 33.2 / 37.1% | 35.9 / 39.2% |
  | Genes fixed / broken | 538 / 33 | 377 / 60 |
  | Exact calls with a relative, share broken | 1.2% | 2.2% |
  | Genes missed before | 26.5% | 16.4% |

  - The gain carries over, but the decoder itself does worse here than on the three fungi that shaped it (42 to 50% exact), so 33 to 36% before and
    37 to 39% after is the fairer picture for a new fungus.
  - *How they were chosen:* lowest accession among annotated reference genomes, in a new genus of Sordariomycetes and in Eurotiomycetes, before any
    sequence was read. The decoder's own scores on them were known before this run; no setting of the relatives step was tuned on them. An annotation
    made with known proteins is still possible here.
- **The decoder's genes aren't good enough for protein search: they answer 69 / 65% of what the annotated genes answer, the rule asked for 80%**
  (2026-12-29, `predicted_gene_search_check.cs`, 12 min, no CSV kept). The proteins of *Aspergillus fumigatus* and *Pyricularia oryzae* search each other's genes by
  the residue profile with the platform's buckets, candidate rule and scorer. The right answer is the annotated gene closest to the query by direct alignment
  over the whole length; a call holding at least half of its coding bases counts as it. Neither fungus is in the reference set of the relatives step.
  Rules, fixed before the run: annotated genes right first for ≥ 50% of queries (control), and our calls for ≥ 80% of those, on both.

  | Genes searched | Queries from | Annotated, right gene first | Our calls, right gene first | Of what annotated genes answer |
  |---|---|---|---|---|
  | ***P. oryzae*** | *A. fumigatus* (5,252) | 54.9% | 41.6% | **69.2%**: fail |
  | ***A. fumigatus*** | *P. oryzae* (5,199) | 55.2% | 39.5% | **64.8%**: fail |
  | *P. pseudocomata*, no rule | both | 51.2 / 63.2% | 46.0 / 55.4% | 80.3 / 80.6% |
  | *T. semiorbis*, no rule | both | 55.7 / 63.4% | 45.1 / 52.3% | 76.3 / 78.4% |
  | *V. effusa*, no rule | both | 55.9 / 54.2% | 45.0 / 42.9% | 73.9 / 71.2% |

  - Read as a ratio of the two rates instead, it is 76 and 72%: the same verdict.
  - **Length decides:** on the two judged fungi 71 to 76% are kept from 500 aa, 43 to 48% at 100-199 aa and 10 to 31% under 100 aa.
  - **Why an answer is lost** (judged fungi): the call is outside the 10% length band 38 to 39%, no call holds half of the gene 30 to 35%, another call scores higher 27 to 31%.
  - The relatives step adds 2 to 4 points of the last column. The three fungi that shaped the decoder do better than the unseen ones, as for exact genes.
  - **The genes or the search? Both, and the search loses more** (scratch follow-up the same day, no rule, *P. oryzae* / *A. fumigatus* as targets). On the same calls direct
    alignment puts the right gene first for 84.4 / 82.8% of queries (a random quarter of them), the profile for 41.6 / 39.5%; on the annotated genes the profile reaches 54.9 / 55.2%,
    where alignment is right by definition. So the calls would serve an alignment search; the profile doesn't forgive their errors: where the annotated gene
    is found and we have a call, exact calls keep 98.0 / 97.9% of the answers and the others 48.2 / 41.5%.
- **AUGUSTUS passes the 80% rule where our corrected decoder fails it, and our own eukaryotic gene finder is closed on that** (2026-12-30,
  `augustus_check.cs` and `augustus_search_check.cs`, the latter about 6.5 min, no CSV kept). AUGUSTUS 3.6.0, DNA only, no masking, on *P. oryzae* /
  *A. fumigatus*: exact genes 51.5 / 51.3% with the species' own settings and 50.6 / 35.1% with *Neurospora crassa*'s, against 33.2 / 35.9% for our
  decoder as then scored (36.7 / 39.9% after the codon fix). Protein search, of what the annotated genes answer: AUGUSTUS own settings **85.7 /
  81.6%** (pass), *Neurospora* settings 85.3 / 66.0% (no rule: it needs settings from a close species), our decoder with the relatives step
  72.7 / 68.0% (fail). AUGUSTUS's own settings were trained on genes of these species and both fungi had been used before, so none of this is a
  held-out result.
  - *Another call scores higher* means our call lost score, not that a false gene won: the call scores under the annotated gene in 86 / 90% of these cases (median -2.15 to
    -3.11, the winner -2.53, on *P. oryzae*), and only 16 / 15% of the winners would have beaten the annotated gene. A 20% length band adds 2 to 3 points to both kinds of genes.
  - **Why annotated genes fail too** (same follow-up; *P. oryzae* / *A. fumigatus* as targets): right gene first 54.9 / 55.2%, in the first 50 72.1 / 73.4%, never compared because of its length
    15.7 / 15.3%. An unrelated gene comes first for 22.4 / 21.8% of queries, one related to the query for 7.0 / 7.8%. By identity: 9 / 13% under 30%, 53 / 55% at 40-50%, 81 / 79% at 60-70%, 90 / 89% from 80%.
    By length difference, under 500 aa: 87 / 87% right within 2%, 68 / 69% at 2-10%; from 500 aa 79 / 78% and 48 / 45%. More distant genes also differ more in length, so
    this doesn't yet say how much is the windows shifting.
  - *Limits:* one genome searched at a time, not the catalogue; ascomycetes of two classes, so distant relatives; relatives and trees not tested.
- **AUGUSTUS with settings from the same genus passes the 80% rule, from the same class it fails, and its species reach few of our unannotated
  fungi** (2026-12-30, no CSV kept). The author's idea was that the rules for finding genes follow the organism's kind. *A. fumigatus* again, same
  flags and image as the entry above, with two more settings. Rule, fixed before the run, on the *A. nidulans* arm only: keeps ≥ 80% of what the
  annotated genes answer. 5,199 *P. oryzae* proteins as queries, 2,868 of them answered by the annotated genes; intervals over those queries.

  | Settings | Relation | Exact genes | Missed | Merged with a neighbour | Search answers kept [95%] |
  |---|---|---|---|---|---|
  | `aspergillus_fumigatus` | itself | 51.3% | 5.6% | 11.2% | 81.6% [80.2–83.0] |
  | `aspergillus_nidulans` | same genus | 48.9% | 6.2% | 8.8% | **80.8%** [79.3–82.2]: pass |
  | `coccidioides_immitis`, no rule | same class, another order | 41.8% | 4.1% | 23.4% | 71.7% [70.0–73.3] |
  | `neurospora_crassa`, no rule | another class | 35.1% | 14.1% | 11.7% | 66.0% [64.2–67.7] |

  - **A narrow pass:** the interval reaches below 80%. Against the species' own settings it is level (−0.8 points, −2.1 to +0.4).
  - **The same class isn't enough.** *P. oryzae* with *Neurospora*'s settings, also same class and another order, kept 85.3%, so it is one pass and one
    fail. The *Coccidioides* settings merge twice as many genes as the species' own, and in 58% of the lost answers the call is outside the length
    band; that the merging causes this is likely but wasn't checked.
  - **Reach: the 123 fungi without a gene layer** (6.6 Gbp), by the closest AUGUSTUS 3.6.0 settings: same genus 6, family 4, order 50, class only 43,
    nothing in the class 20. Same family and same order were not measured. The lineages of the fungi are the catalogue's; those of AUGUSTUS's
    species were mostly written from memory, so one or two fungi may sit a row off.
  - *Controls:* the recorded 81.6 / 66.0% and the old decoder's 64.8% came out again, and our own calls were classed as stored for every gene.
  - *Limits:* one genome, used before.
  - *Reproduce:* the outputs are in `data/genomes/eukaryotes/gene-search/augustus/out/genus` and `/class`. They were scored by scratch copies of
    `augustus_check.cs` and `augustus_search_check.cs` with those two folders as extra arms and only *A. fumigatus* searched (5.5 min).
- **Genes placed from a close relative's proteins by miniprot keep 85–88% of the protein-search answers within a genus and 91% in one plant family,
  but only 65–67% in one fungal family and 74% across orders of one class** (2026-12-31, `relative_genes_check.cs`, no CSV kept). The author's "connecting the dots": the annotated proteins of the closest
  relatives are placed on the genome by miniprot 0.18 (MIT, Li 2023), placements are merged (best score first, one sharing over 10% of its bases
  with a kept one is dropped) and their ends mended (nearest in-frame ATG within 30 codons, first in-frame stop). The test is
  `augustus_search_check.cs`'s: proteins of a third genus search the target's genes by the residue profile; "keeps" = of the queries the annotated
  genes answer right, the share these calls answer right too. Rules and settings fixed before any score (the script's header): the arm "placed +
  ends", the one that would be stored, keeps ≥ 80% for every query genome in both same-genus cases, or the idea is dropped. **Both pass.** The
  same-family pair came next, chosen by a rule fixed in code before any score (the header: of the 16 families with two genera among NCBI's annotated
  reference genomes up to 300 Mbp, left out the query genomes' and the already judged ones, the one holding the lowest accession, *Brassicaceae*;
  that accession is the target and the lowest of up to two other genera the relatives), with the same rule, and **passes too**. A second family,
  fungal, chosen the same way with the plants left out (*Ophiostomataceae*, first of 10 fungal families that qualified: target *Grosmannia
  clavigera*, relative *Sporothrix brasiliensis*, the one other genus in the pool), **fails**. That meets the card's stop criterion, a second
  family under 80%, so the scope of the idea falls from genus and family to the genus. Controls hold: 616 to 1,314 queries answered in each case
  (rule 500), and AUGUSTUS with its own settings keeps 87.3% on *P. oryzae* (recorded 85.7%, within 3).

  | Target, from | Queries | Annotated right first (answered) | Raw placements keep | **Placed + ends keep** [95%] | No call at all, raw / + ends |
  |---|---|---|---|---|---|
  | *P. pseudocomata*, from *P. bellae-mahoneyi* (same genus) | *P. oryzae* | 64.4% (985) | 90.3% | **87.4%** [85.3–89.5] | 6.3 / 9.2% |
  | the same | *A. fumigatus* | 49.1% (803) | 91.5% | **88.2%** [85.9–90.4] | 4.5 / 7.8% |
  | *N. nucifera*, from *N. lutea* (same genus) | *Solanum* | 56.3% (1,314) | 86.5% | **85.1%** [83.2–87.0] | 5.8 / 7.9% |
  | *A. thaliana*, from *C. rubella* and *E. salsugineum* (same family) | *Solanum* | 57.1% (1,262) | 91.0% | **90.9%** [89.3–92.5] | 0.7 / 2.9% |
  | the same | *Prunus* | 52.2% (866) | 91.2% | **90.8%** [88.8–92.7] | 1.0 / 2.7% |
  | *G. clavigera*, from *S. brasiliensis* (same family, another genus), **fails** | *P. oryzae* | 56.6% (711) | 69.3% | **67.4%** [63.9–70.8] | 17.2 / 24.2% |
  | the same | *A. fumigatus* | 45.2% (616) | 68.3% | **64.9%** [61.2–68.7] | 18.3 / 25.6% |
  | *P. oryzae*, from the two *Podospora* (another order, same class), reported only | *A. fumigatus* | 53.7% (876) | 75.6% | **73.9%** [70.9–76.8] | 11.5 / 21.9% |
  | *P. oryzae*, AUGUSTUS own settings (control) | *A. fumigatus* | | | 87.3% [85.1–89.5] | 0.3% |

  - **Distance decides.** Kept placements per protein of one relative (with two, the average of their proteomes): 0.86 (*Podospora*) and 1.07
    (*Nelumbo*) within a genus, 0.97 in the plant family (24,840 kept of 25,614), 0.63 in the fungal family (5,676 of 9,072), 0.54 across orders
    (6,048 of 11,130); across orders 59% of the annotated genes get no call and 28% are exactly right (AUGUSTUS own: 51.5%), in the fungal family
    41.7% get none and 30.2% are right. Exact genes (placed + ends): 63.5% and 66.4% within a genus, 64.8% in the plant family, against 37–40% for
    the corrected decoder and 51% for AUGUSTUS with its own settings, which were measured on other fungi. **The five cases line up on that one number**:
    the three that pass sit at 0.86 to 1.07, the two that fail at 0.63 and 0.54. A gate at 0.7, written into the plan before the fungal run (from the
    other four), would have refused both: five points, one of them out of sample, and the gate was never part of a rule.
  - **The ends step costs search answers and buys exact genes.** Raw placements keep 1.4 to 3.3 points more than mended ones within a genus and
    1.7 across orders, where at 50–199 aa the share falls from 65.4 to 47.4%; in exchange exact genes rise 1.9 and 2.9 points within a genus
    (61.6 → 63.5%, 63.5 → 66.4%) and 20.6 across orders. In the family pair it cost nothing (91.0 → 90.9%, 91.2 → 90.8%) and exact genes rose from
    49.5 to 64.8%; in the fungal family it cost 1.9 and 3.4 points (69.3 → 67.4%, 68.3 → 64.9%) and raised exact genes from 12.6 to 30.2%. A mended
    gene needs a start and a stop near where the relative's protein ends; one without is dropped. Untested: keep the raw placement when no ends
    are found.
  - **What a gene pass over the DNA left over could win back** is the last column, at most: 4.5 to 6.3 points of answered queries (raw placements)
    within a genus and 0.7 to 1.0 in the plant family, but **17.2 and 18.3 in the fungal family**. The annotated genes with no overlapping call are
    13.6 to 20.3% of them (35.5% in the fungal family). The pre-set line was 10 points: the genus cases and the plant family are under it, the fungal
    family over. In the plant family most of the answers lost are to another call that scores higher (60 to 80%), which is paralogs, not missing
    genes; in the fungal family 56 to 58% of the answers lost (raw) are to genes with no call at all.
  - **Memory** (peak resident set in miniprot's own log): 0.55 GB (35 Mbp, 11,000 proteins), 0.66 GB (41 Mbp, 22,000), 0.71 GB (30 Mbp, 9,000),
    1.10 GB (119 Mbp, 51,000), **4.34 GB (815 Mbp, 22,000, `-M 2`)**: about 6 to 7 bytes a base at the default sampling and 5 with `-M 2`, plus
    about 0.4 GB. **Times are not results**: wall and CPU seconds (98 / 266, 905 / 2,149, 868 / 1,727, 123 / 244 and 1,032 / 2,052 s) were
    taken while another session's check held the machine at 100% CPU and my own runs overlapped, so they are upper bounds and were not compared. A first
    attempt, one chromosome at a time, was stopped before any score; nothing about speed follows from it.
  - *Limits:* (1) Both same-genus pairs are close species sequenced and annotated together; a catalogue genus can be wider. The two family pairs are
    one plant family that passes (*Arabidopsis* against two closely related genera) and one fungal family that fails (*Grosmannia* against
    *Sporothrix*: one relative, a scaffold assembly of 289 sequences, and a distance nobody measured here beyond the placed fraction); with one of
    each, whether the difference is the kingdom or the age of the genera isn't known, and a plant family with older relatives is untested. The other-order case,
    which also fails, is the only other probe of greater distance. (2) The truth of *Podospora* and *Nelumbo* is NCBI's
    annotation, made with protein alignments to related species (the *Nelumbo* file's `model_evidence` says "similarity to N Protein"), so a
    relative's genes may be in it by construction, which favours the method. *Arabidopsis*' is TAIR and Araport's curated annotation (NCBI's metadata
    names them as its provider), which takes that circularity away for the family pair but isn't independent of homology either; no independent
    truth was tried. (3) 3,000 random proteins a query genome (seed 20261231); one plant pair per rule, with one or two query genomes; animals not
    tested. (4) 11.4% of the plant calls (15.6% raw) lie where the target's annotation has no complete
    gene of 50 aa or more; not traced (pseudogenes, partial genes, genes NCBI left out, or false calls); 1.2% in *Podospora*, 0.7% in *Pyricularia*.
    (5) `-M 2` (half the sampled k-mers) for the 815 Mbp genome: its effect on sensitivity is untested. (6) Placements with a frameshift or a stop
    inside were left out (5% to 34% of all placements), by rule, so a relative's pseudogene copy can't become a gene.
  - *Reproduce:* `relative_genes_check.cs prepare`, then miniprot in `quay.io/biocontainers/miniprot:0.18--h577a1d6_0` as the script's header says
    (`-t3 -G 3.6·sqrt(length) --outs=0.7 --gff`, `-M 2` over 300 Mbp), then `score`; the genomes and proteins are the files on disk in
    `data/genomes/eukaryotes/`, `confirm64/` and `confirm64b/`. The family cases' files (the target's genome, and the CDS file and assembly report
    of each genome: 76.5 MB for *Brassicaceae*, 18 MB for *Ophiostomataceae*, each checked against NCBI's `md5checksums.txt`) were downloaded into
    a folder of their own, given to the script as its last argument, and deleted after the run. The miniprot output was kept only in the session's
    scratch folder.
  - *The platform's code* (2026-12-31; `PlacementReader`, `PlacementMerge` and `GeneEnds` in Core, which `backfill-genes-relatives` runs): on the saved
    *Podospora* miniprot output it gives the script's counts exactly, 11,117 placements, 9,427 kept after overlaps and 9,116 genes with both ends. A rehearsal
    in a throwaway database, miniprot 0.18-r281 built from its tag in the platform's image, in a container held to one core and 3 GB, with the machine in
    use (so its times are upper bounds, not results): *[Cyberlindnera] hibernica* (GCA_049863605.1, 11.5 Mbp, relative *Williopsis jadinii*) kept 4,470 of
    5,458 proteins' placements = 0.82 per protein and gave 4,174 genes on 7 sequences, peak memory 0.20 GB; *Candidozyma chanthaburiensis* (GCA_059995325.1,
    13.1 Mbp, genetic code 12, two relatives of its genus) kept 3,770 of 10,457 = 0.72, just over the gate, and gave 3,617 genes on 8 sequences, 0.22 GB.
    Nothing says yet how right those genes are: there is no annotation of these two to compare with.
- **A query cut along its real alignment puts the right gene first for 68 / 69%, so the shifted windows are most of the loss: step 0 of the
  insertion-tolerant score passes its 65% rule** (2026-12-29, `aligned_cut_ceiling.cs`, 2.3 min, no CSV kept). The ceiling of any per-window
  shift rule, on the annotated genes of *P. oryzae* and *A. fumigatus* searched by each other's proteins: every gene keeps today's score
  except the right one, whose query is laid on the gene's residue coordinates and cut so that each stored window sees the query stretch a
  Smith-Waterman alignment (BLOSUM62, 11 + 1) puts there, of that window's own length, X where the query has no residue. The number of
  windows compared stays today's. Rule, fixed before the run: stop under 65% on either fungus.
  - **Right gene first 54.9 → 67.9% and 55.2 → 68.8%** (+13.0 / +13.6 points), against a cap of 84.3 / 84.7%, the share whose right gene the
    length band compares at all. So the cut recovers 44% of the gap to that cap. In the first 50: 72.1 → 79.6% and 73.4 → 80.8%, so the gain
    is not only a reordering of today's top 50; in the first 5, 64.5 → 74.4% and 63.7 → 75.6%. First place is lost for 50 / 54 queries and
    won for 733 / 762.
  - **The alignment is what pays, not the window size.** A control that recuts the query at the gene's window size with no shift *loses* 4.5
    / 4.2 points (50.4 / 51.0%). It is a no-op from 500 aa (same 333-base windows) and costs 8.3 / 8.4 points under 500 aa, where the five
    equal windows scale with the query's own length: any rule that recuts a short query at the gene's size starts that far behind.
  - **The gain sits where the loss was**, at distance: by identity 9 → 19% and 13 → 23% under 30%, 53 → 71% and 55 → 71% at 40-50%, 90 → 92%
    and 89 → 92% from 80%. By length: under 500 aa 57.5 → 65.7% and 59.8 → 67.8%, from 500 aa 51.8 → 70.4% and 50.5 → 69.8%. The alignment
    moved 95.5% of queries and 87% of windows, so a real rule has to find those shifts, not merely allow them.
  - *Checks:* the unshifted arm reproduces `official_gene_losses.cs` to the digit (54.9 / 55.2%) and its scores match the stored row's for
    every query; no gene protein differed from its stored length; 2 / 4 queries fell back to no shift because the alignment matrix was capped.
  - *Limits:* a ceiling, not a search — the right gene alone is given the freedom and the alignment hands it the answer. It bounds step 1
    from above and says nothing about how much of the 13 points a profile search can find on its own. The 15 / 16% never compared need the
    length band, which this card doesn't touch.
- **The shifted score finds most of that ceiling without the answer, every rule of the card passes, and one setting serves both corpora: a free
  global offset with dear per-window wandering** (2026-12-29, `shifted_gene_score_check.cs` and
  `ProteinMomentCreditBenchmark.ShiftedWindows`; about 2 h of runs over seven grids and four judgements; no CSV kept). Step 1 of the
  insertion-tolerant score. Stored genes don't change;
  the query's windows may each slide along the protein, chosen by a dynamic programme over the windows that pays `cost` for every residue a
  window's shift moves from the window before it and `start` for the first window's own shift, with the cost inside the score, in the same
  whitened units as the distances (`SequenceAnalise/ShiftedGeneScore.cs` since the build of 2026-12-30, used by both harnesses and by the platform). Only the best `top`
  genes of today's search are scored again; since shift 0 is always allowed, a rescored gene can only rise, so the winner is always one of them.
  - **The fungal rule passes: right gene first 54.9 → 62.0% and 55.2 → 62.4%** (+7.1 / +7.3 points, rule +5 on both), on the annotated genes of
    *P. oryzae* and *A. fumigatus* searched by each other's proteins — 55% of step 0's ceiling of +13.0 / +13.6, found without the alignment.
    Setting (cost 0.02, start 0.02, range ±50, top 200) tuned on *P. pseudocomata*, *T. semiorbis* and *V. effusa* searching each other, a
    different gene set *and* different query proteins (31,112 queries; pooled 56.3 → 62.7%). The gain is largest at 500+ aa (+10.8 / +10.2
    points) and smallest under 100 aa (+1.9 / 0.0). Our own decoder's calls in place of the annotated genes gain nearly as much: 41.6 → 48.4%
    and 39.5 → 45.9% (+6.9 / +6.4), still short of what annotated genes answer.
  - **The cross-genus rule passes on confirm64c: homolog top-1 73.3 → 77.1%** (+3.7 points, 95% CI +1.2 to +6.2, rule +2 with the CI above 0),
    exact top-1 99.06% unchanged (+0.0, rule −0.5). By kind: bacteria +4.3 (CI +1.6 to +7.1), archaea −1.6 (62 queries), eukaryotes +14.3 (14
    queries, too few). Setting (cost 0.2, start 0.2, range ±15, top 200) tuned on confirm64.
  - **Neither corpus's own pick serves the other.** The fungal pick scores 67.8% on confirm64 against today's 68.6%, a loss of 0.8 points; the
    confirm64 pick gains only +2.4 on the fungal corpus, under its +5 bar. The fungal corpus is one genome's genes in a narrow length band (about
    11,000 candidates), confirm64 is 304,890 genes of 64 genomes, and with 25× the candidates cheap freedom helps the impostors more than the
    right gene. So a setting tuned on one genome is optimistic about how much freedom a catalogue of 1.98M genes can afford.
  - **One setting does serve both, and it is a free global offset with dear per-window wandering: cost 0.2 a residue, no charge for the first
    window's own shift, range ±50, top 200** (searched on the seen corpora only, then confirmed once on each unseen set).
    - *Unseen fungi:* right gene first 54.9 → **60.6%** and 55.2 → **60.9%** (+5.7 / +5.7, rule +5 on both).
    - *confirm64c:* homolog top-1 72.2 → **76.7%** (**+4.4 points, 95% CI +0.8 to +7.8**, rule +2 with the CI above 0), exact top-1 99.06%
      unchanged (+0.0, rule −0.5).
    - It costs 1.4 points of the fungal gain against that corpus's own pick (+7.1 / +7.3 → +5.7 / +5.7) and buys a cross-genus gain the cheap
      setting could not reach. Both unseen results came out *above* the seen estimates (+5.4 fungal, +2.0 cross-genus), so the zero margin on
      the seen cross-genus bar did not carry over.
    - **Why this shape.** A free first-window shift is a free global offset — exactly the moved start — while cost 0.2 makes each further
      residue of per-window wandering expensive. Both corpora want the offset; only the fungal corpus wanted the wandering, and the wandering is
      what cost the catalogue-like case. The windows still move for 86.7 / 87.5% of the compared fungal queries and 94.1% of confirm64c's, and
      the ±50 edge binds for 0.7–1.0%, so the range is not what is doing the work — the cost is.
  - *Finding the setting took two corrections to the search.* Today's confirm64 baseline moves between runs (0.6858, 0.6944, 0.7209 over three
    grids) because a query counts as reachable only if some arm's winner was aligned, and the arms differ per grid — so only within-run paired
    gains compare, which is what the bootstrap uses. And 32 test genomes cannot certify a gain of 2 to 3 points at all (±3.5 points at 400
    queries); confirm64 and confirm64b pooled give 64 test genomes and 808 to 817 reachable queries, narrowing it to about ±2.2, as `JointDrop`
    pooled them for the same reason.
  - **Timing: a fixed 28.2 ms a query** (median, 200 genes rescored, one query at a time), of which 22.4 ms is rebuilding the query's windows
    once per shift and 5.8 ms is scoring the shortlist. Against a catalogue protein search of 2.8–7.8 s (`SearchBreakdown_*.csv`) that is
    1.004–1.010×, inside the 1.5× rule; against this harness's own in-memory search of one genome (0.17 ms) it is 171×. The 22.4 ms is an
    implementation cost, not an intrinsic one: a residue's contribution doesn't depend on the shift, so an incremental aggregation would build
    all 101 shifted window sets for about the cost of a few.
  - *Checks:* with the range set to 0 the shifted arm reproduces today's arm exactly on both fungi (54.9 / 55.2%, every band to the digit), and
    no rescored gene anywhere had an unshifted score differing from the score it was shortlisted by — the fungal harness checks every one
    against the library's own `ScoreRow`, the benchmark against `MixedLevelScore`. The right gene's windows moved for 92–93% of the compared fungal
    queries and 80% of confirm64c's, and the widest shift sat at the ±50 edge for only 2.4–4.0%, so the range binds rarely.
  - **Step 2's check: finer query windows in place of the protein would cost at least half of the cross-genus gain** (2026-12-30, both
    harnesses with the shifts restricted to multiples of q residues, on the seen corpora only; 27 + 7 min). A search job holds the query's windows
    and never the protein, and the worker is a different process from the API, so a built score must recut the query from what the job carries.
    Legendre moments recompose exactly from finer windows, so the only loss is that shifts become multiples of the fine window. At the settled
    setting, with q = 1 reproducing it as a control:

    | Shifts every | Fungal trio (31,112 queries, today 56.34%) | confirm64 + confirm64b pooled (808 queries, today 72.90%) |
    |---|---|---|
    | 1 residue (control) | +5.4 | +2.0 (CI +0.0 to +4.1) |
    | 5 residues | **+5.0** (93% kept) | **+1.0** (half kept, CI −1.0 to +3.1) |
    | 10 residues | +4.5 (83%) | −0.5 |
    | 20 residues | +3.3 (61%) | +0.6 (30%) |
    | 41 residues | +1.7 (31%) | −1.2 |

    - **q = 5 is the only granularity keeping half the gain on both**, and across genera only just, so a stored query would be windows of 5 residues: about 33× more windows,
      33 kB for a 500 aa protein against 1 kB today, which is small in itself. From 10 residues the cross-genus gain is gone.
    - The cross-genus column is read off a small signal — the whole effect is +2.0 and every CI from q = 5 on reaches below 0, which is also
      why it isn't monotone in q (20 beats 10). The fungal column, 31,112 queries on one genome's genes each, is the steadier of the two.
    - So the build on offer is not the +4.4 headline: it is the fungal gain nearly whole and half of the cross-genus gain, for a
      33× query and a new stored format. Keeping all of it needs the query protein in the job, which
      the author chose the same day, held only until the search has run.
    - *Corrected 2026-12-30:* the cross-genus column first showed each row's best of 50, 100 and 200 genes rescored (+2.1, +1.4, +0.1, +0.9,
      −0.4) instead of the settled 200.
  - *Limits:* a query much longer than a gene would need a shift far beyond ±50 to reach the matching stretch, which this mechanism can't do;
    and archaea lost 1.6 points on 62 queries.
- **A metric learned from how homologs differ gains +4.9 points of homolog top-1 over the Euclidean score on the sets it was chosen on; applied
  to the best 200 genes after the shifted score it gains +3.3 there, +2.2 (+0.2 to +4.1) on an unseen 64-genome set and +0.9 (−0.1 to +1.9) of
  genus-removed family top-1 over the whole catalogue, where the rule parks it** (2026-12-30 and 2026-12-31,
  `ProteinMomentCreditBenchmark.FamilyEvolution`, `.FamilyConfirmation` and
  `.FamilyShifted`, about 40 min a set each, and `scripts/platform-checks/metric_catalogue_check.cs`; no CSV kept, the outputs are in
  `SequenceAnaliseTests/bin/Debug/net10.0/`). The author asked
  whether how related genes evolve can be learned and used. Nothing is built and the line is parked (step 3 below; the plan's Closed lines).
  - **The metric (A).** The second moment of the whitened window differences between a query and its alignment-keyed homologs (41 × 41, 12,638
    differences from the training halves of confirm64 and confirm64b, off-diagonal scaled by 0.9: "shrink 0.1"). The score is today's
    `1 − mean root of a window's squared distance`, taken under its inverse; the same as one linear map per window, y = L⁻¹x, then today's
    distance.
  - **Search (confirm64 + confirm64b pooled, 820 queries with a homolog, 64 test genomes, the score in double over every candidate).** Rule
    fixed beforehand: ≥ +2 points with the CI above 0, exact loss ≤ 0.5, no set negative. Per-number weights from the same differences +0.6 (CI
    −0.7 to +1.9), so the covariance carries the gain; shrink 0.5 +2.6 (+1.2 to +4.0); **shrink 0.1 +4.9 (+3.2 to +6.8)**, per set +5.7 / +4.1, exact
    top-1 −0.1 (−0.3 to +0.0). Scoring the query against its top hits' family instead (centroid, mean of scores, disagreement weights) fails: k = 2
    about 0, k = 4 about −6 with exact top-1 −3 to −4, since a wrong hit drags the family. The grid ended at shrink 0.1 with the trend still
    rising; shrink 0 was not tried.
  - **Confirmed once on confirm64c, with the metric unchanged:** 73.4 → 78.2%, **+4.9 (+1.8 to +8.3)**, 409 queries, 32 genomes, exact top-1
    99.06% in both. By length and kind it is not uniform: 100–166 aa 65.3 → 64.0 (75 queries), archaea 84.1 → 82.5 (63), eukaryotes 21.4 → 35.7 (14,
    too few). The run's own guard tripped: the platform's int8 scorer was 1.5 points under the double score on this set (−1.5, CI −2.8 to −0.3,
    guard 1 point), against +0.1 (−1.0 to +1.3) on the first two sets. It is counted here on the author's go-ahead for step 1.
  - **Step 1 of the build card: on the platform's own pipeline, applied to the best 200 genes only, it keeps +3.3 of the +4.8.** Same two sets,
    the first pass the stored int8 / 4-bit windows score today, the best 200 scored again by the shifted score at the library's setting, and
    the new arm scoring the same 200 with the same shifts but each window's distance under A, on the stored levels decoded and the query in
    double. Distances are scaled by one constant (1.080) so homolog pairs' mean squared distance equals today's, which keeps the shift cost's
    units. 825 queries with a homolog, 64 test genomes:

    | | Homolog top-1 | vs the shifted score | Exact top-1 |
    |---|---|---|---|
    | Today's first pass (L41 int8) | 71.4% | −1.9 (−4.1 to +0.0) | 98.91% |
    | Shifted score on the best 200 (the platform's) | 73.3% | — | 98.91% |
    | **Shifted score under A on the best 200** | **76.6%** | **+3.3 (+1.5 to +5.1)**, per set +4.9 / +1.7 | 98.91% (+0.0, −0.2 to +0.2) |
    | A without shifts on the best 200 | 74.2% | +0.8 (−1.1 to +2.8) | 98.98% |
    | A on the decoded windows, every candidate | 74.2% | +0.8 (−1.1 to +2.8) | 98.98% |
    | A in double, every candidate (the search above) | 76.1% | +2.8 (+0.7 to +4.9) | 98.83% |
    | Today in double, every candidate | 71.3% | −2.1 (−4.1 to −0.1) | 98.91% |

    - **The rule of the card passes:** ≥ +2.0 with the CI above 0, exact loss ≤ 0.5, no set negative, and at least +3.0 (about 60% of the
      full pool's +4.8, which this run reproduces: A in double against today in double, +4.8, +3.0 to +6.8).
    - **Why 3.3 and not 4.8:** decoding the stored levels costs A 1.9 points (−3.2 to −0.8), and the shifts, which the full-pool search
      didn't have, add 2.4 under A (+0.8 to +4.0). The two gains are about additive: shifts +1.9, A alone +2.8 (+0.8 to +4.7), both +5.2
      (+3.1 to +7.2) over the first pass.
    - **The shortlist costs nothing:** A on the best 200 and A on every candidate pick the same gene for every query (+0.0, +0.0 to +0.0). A
      homolog is among the first pass's best 50 for 91.9% of the queries that have one, best 100 for 93.5% and best 200 for 95.3%; today's top-1 is
      one for 71.4%.
    - By length, shifted → shifted + A: 50–99 aa 76.7 → 76.7; 100–166 73.9 → 76.1; 167–332 67.6 → 71.3; 333–499 75.7 → 78.0; 500+ 75.6 → 81.8. None
      is negative.
    - *Checks, which void the run:* the library's unshifted score equals the first pass for every rescored gene; the harness's recurrence
      equals the library's shifted score on each query's best gene (1e-9); the L41 int8 and double-score arms equal FamilyEvolution's per-query
      outcomes (0 of 1,280 differ).
  - **Limits:** A, its shrink and the choice among eight arms were made on these two sets, so +3.3 is not a clean estimate; the unseen set
    decides, and confirm64c is spent on it. confirm64b alone gains +1.7 (−0.5 to +4.0). The query was scored in double, which the build can do
    since the job holds the protein. Not measured: the time of the stage, its protein null (the shifted score's is version 8, 108 min on 6
    threads), and the gain at catalogue scale.
  - **Step 2, on a set nothing has seen: the pipeline arm gains +2.2 (+0.2 to +4.1), and the rule passes by little.** (`FamilyFitThirdSet`
    11 min, `FamilyShifted` with `FAMILY_FIT` and `FAMILY_ALL_QUERIES` 39 min, `FamilyShiftedReport` with `FAMILY_REPORT`; no CSV kept.)
    `data/genomes/confirm64d` was downloaded for it (seed 20261230, 64 genomes of 64 genera that no earlier set has: 50 bacteria, 10 archaea,
    2 fungi, 2 plants; 314,650 CDS before the 50 aa cut) and is judged once. Fixed before the run: the metric refitted on the training
    halves of confirm64, 64b and 64c (18,370 window differences: 6,163 + 6,475 + 5,732), shrink 0.1, nothing else tried; the queries from
    all 64 genomes, since nothing is fitted on them (1,280 queries, 869 with a homolog); the card's rule, ≥ +2.0 points with the CI above 0
    and exact loss ≤ 0.5. Checks that void the run held: the library's unshifted score equals the first pass and the recurrence equals the
    library's shifted score (0 of 1,280 differ on each), and confirm64c's 41 mean squared differences lay within 0.3 of the other two sets'.

    | | Homolog top-1 | vs the shifted score | Exact top-1 |
    |---|---|---|---|
    | Today's first pass (L41 int8) | 73.2% | −3.1 (−5.2 to −1.1) | 98.91% |
    | Shifted score on the best 200 (the platform's) | 76.3% | — | 98.91% |
    | **Shifted score under A on the best 200** | **78.5%** | **+2.2 (+0.2 to +4.1)** | 98.83% (−0.1, −0.2 to +0.0) |
    | A without shifts on the best 200 | 75.9% | −0.3 (−2.5 to +1.8) | 98.91% |
    | A on the decoded windows, every candidate | 75.9% | −0.3 (−2.5 to +1.8) | 98.91% |
    | A in double, every candidate | 77.1% | +0.8 (−1.4 to +2.9) | 98.83% |
    | Today in double, every candidate | 73.4% | −2.9 (−5.3 to −0.6) | 98.91% |

    - **The rule passes: +2.2 against the bar of +2.0, and the CI starts at +0.2.** That is less than the +3.3 on the sets A was chosen on, as
      the limits above warned; the metric alone over every candidate (A in double against today in double) fell from +4.8 to +3.7 (+1.8 to
      +5.4) too. Over today's first pass the whole pipeline gains +5.3 (+3.1 to +7.6): the shifted score +3.1 (+1.1 to +5.2), the metric +2.2.
    - **Where it comes from:** the shifts under A add +2.5 (+0.6 to +4.4); A alone on the stored windows does not beat the shifted score (−0.3).
      Decoding the stored levels costs A 1.2 points (−2.3 to +0.0). The shortlist costs 0.0 again: a homolog is among the first pass's best
      50 for 92.8% of the queries that have one, best 100 for 94.4% and best 200 for 96.0%, and today's top-1 is one for 73.2%. The int8
      layer lost 0.2 to double here (it lost 1.5 on confirm64c).
    - By length, shifted → shifted + A: 50–99 aa 83.8 → 87.5 (80 queries); 100–166 78.0 → 77.4 (159); 167–332 73.1 → 76.4 (212);
      333–499 75.8 → 74.9 (227); 500+ 75.9 → 82.2 (191). Two middle bands lost 0.6 and 0.9 points, on 159 and 227 queries; whether that is
      noise is not known. The gain is largest at 500+ aa (+6.3).
  - **Limits:** one set of 64 genomes, and the interval's floor is near zero. Not measured: the time of the stage, its protein null
    (version 9), and the gain at catalogue scale (a pool of 58,000 records, not 64 genomes). The per-query file of the run was overwritten by
    the report (the same file name, fixed afterwards), so the numbers above are the report's, from its log and `ProteinFamilyShifted_report_confirm64d.csv`;
    rerunning `FamilyShifted` for confirm64d (39 min) restores it.
  - **Step 3, at catalogue scale: the stage gains +0.9 (−0.1 to +1.9) of genus-removed family top-1, under the bar of +2.0, and the rule parks
    the line.** (`scripts/platform-checks/metric_catalogue_check.cs`: 10 min to draw, 46 min to run; no CSV kept.) The author asked for the
    catalogue-scale check of the card. The 301 stored `protein-homolog` queries keep only their axes and 157 have a PGfam, too few for a +2
    effect (the L41 check's 161 queries gave a half-width of 2.9 on a +3.8), so the script draws its own: whole BV-BRC proteins of 90 bacteria and
    10 archaea (genomes in md5 order, so the first are `residue_catalogue_check.cs`'s), up to 5 per length band from each, only genes with a PGfam:
    **2,401 queries from 100 genomes** (448 / 476 / 484 / 496 / 497 by band), kept with their proteins, never DNA, in
    `data/genomes/catalogue_queries/queries.tsv` (git-ignored). Each query is the platform's own search on the residue layer: all 1,027,925 rows
    scored in one pass, the best 200 kept with their windows (as `ProteinSearch` keeps them) and rescored with the shifted score at its settings,
    then again with the same shifts under A (the three corpora's second moments, shrink 0.1, nothing refitted). Tiers: own gene kept, species
    removed, genus removed. Fixed before the first run (a 40-query smoke test ran first and changed nothing): genus-removed family top-1 over the
    reachable queries, shifted + A against shifted, paired, 95% interval from resampling the query genomes (10,000); a pass is ≥ +2.0 with the
    interval above 0 and right gene first, own gene kept, losing ≤ 0.5; a verdict only with ≥ 1,000 reachable queries from ≥ 80 genomes. It is
    powered (1,953 reachable queries from 93 genomes). Checks that void the run all held: the distance scale is the benchmark's 1.0828; the
    library's unshifted score equals the first pass and the recurrence equals the library's shifted score for every query;
    `ProteinSearch.SearchAsync` returns the same best gene, score and candidate count as the first-pass and shifted arms for 10 queries (2 per
    band, both modes); the own gene is among the first pass's best 200 for 99.3%.

    | Genus removed, 1,953 reachable queries | Family top-1 | Paired difference |
    |---|---|---|
    | First pass (residue layer, no shifts) | 83.9% | — |
    | Shifted score on the best 200 (the platform's) | 85.0% | +1.1 (+0.1 to +2.3) over the first pass |
    | **Shifted score under A on the best 200** | **85.9%** | **+0.9 (−0.1 to +1.9)** over the shifted score |
    | A without shifts on the best 200 | 84.7% | |

    - **Parked.** +0.9 is under the bar and the interval reaches 0. It is the fourth estimate and each is smaller than the one before: +4.9 and
      +3.3 on the sets A was chosen on, +2.2 on an unseen 64-genome set, +0.9 here. With species removed the same arms give 92.0 / 92.6 / 92.9%
      (+0.3, −0.3 to +0.9). The stage's time would not have stopped it: median over 40 queries, one at a time, the platform's rescoring 15.5 ms,
      the metric's stage 7.3 ms when it shares that recut of the query and 22.0 ms with its own (the card's clause: at most 100 ms added). Taken
      on a shared machine, so upper bounds: the smoke run on the same code measured the platform's rescoring at 26.0 ms.
    - **The second clause also fails as written, and is not read as a loss.** Right gene first with the own gene kept is 92.5 / 91.3 / 87.3% for
      the first pass, shifted and shifted + A: −4.0 (−5.4 to −2.6) against shifted, rule ≤ 0.5. At catalogue scale that counts another copy of the
      family (the same protein in another strain, a paralog) outscoring the own gene as a miss, and right family first moves the other way, 99.8 /
      98.6 / 99.6% (+1.0, +0.6 to +1.5). `residue_catalogue_check.cs` gated on right family first for that reason. The clause was carried over from
      the 64-genome steps, where no other strain's copy is in the pool: a flaw of the rule as written. The verdict doesn't rest on it, since the
      primary bar fails alone. Whether the outscoring genes are identical copies was not measured (that script's stand-ins were not computed).
    - **Where the +0.9 comes from.** Only the 50–99 aa band gains clearly, +2.8 (+0.4 to +5.4) on 284 queries; from 100 aa the stage adds +0.6
      (−0.4 to +1.7) on 1,669. By band, A against shifted: +2.8, +0.3, −0.2, +1.6, +0.7; archaea +1.5 (−1.9 to +5.5), bacteria +0.9 (−0.1 to +1.9).
      The 50–99 band is where the shifted score itself goes wrong, next.
    - **The shifted score loses the right family for proteins of 50–99 aa** (a finding about the stage the platform runs locally, not about A).
      With the exact gene in the catalogue, right family first is 99.6% on the first pass and 93.1% with shifts (−6.5, −8.9 to −4.2; 448 queries),
      and genus-removed family top-1 falls 77.1 → 74.3% (−2.8, −7.1 to +1.5); A restores both (99.1%, 77.1%). No other band loses; 100–166 aa has
      99.6% in both. Checked on the platform's own code: for 5 queries of 51–57 aa, taken from the 27 in this band whose own gene is first on the
      first pass, outscored under shifts and first again under A, `ProteinSearch.SearchAsync` put only genes without a PGfam in its top 3 under
      shifts, scoring −0.43 to −0.55 for four of the queries and −1.06 to −1.42 for the fifth, against the own gene's −1.1 to −3.5 on the first pass.
      The same few genes recur: record 40061 (*Aeromonas taiwanensis*) is in the top 3 of all five, record 28871 (*Romboutsia* sp.) of four, record
      9754 (*Pseudescherichia vulneris*) of two. Shifts are local only; the server has none.
    - **Why: the winner reads empty windows (step 0 of the card, 2026-12-31, a read-only script, not kept).** For the 28 queries that lose and
      could be joined (all 50–66 aa; the 29th matched two lines of the query file), the winner under shifts is a gene without a PGfam in 28 of 28.
      Its unshifted score against the query is −9.2 to −11.5; the shifts move every window by about the range (+43 to +50 or −50 residues, all five
      together) and lift it by +9.5 on average, to −0.4 to −2.4 and twice above 0. In the alignment it chose, 89.8% of each window reads from outside
      the protein, against 0.0% for the own gene, which doesn't move (+0.00 from shifts); every winner has a window at least half empty, and for
      most four of the five are 100% empty. An empty window is the same point for every query, so the same few family-less genes win for all of them.
      Forbidding any window to read outside the protein sends the winner back to −8.9 to −10.8, and the own gene beats it in 28 of 28; so does limiting
      the shifts to ±10 (winner −7.2 to −9.7) or to ±25 (−4.0 to −6.7). The library's recurrence reproduced its shifted score for all 56 genes. This
      tests that one winner against the own gene, not whether another gene would win in its place, and is a diagnosis, not an evaluation of a fix.
      **The defect is confined to the shortest proteins:** 24 of 67 queries of 50–59 aa (35.8%) lose their own gene to shifts, 5 of 75 at 60–66 aa
      (6.7%), none of 112 at 67–79 aa and none of 193 at 80–99 aa. ±50 residues is as long as a 50–66 aa protein, so every window can be slid off it.
      A strict ban on reading outside would also stop what shifts are for, a moved start (the first window then reads a few residues before the
      protein): `WithItsLettersAQueryForgivesAMovedStart` shifts a 641 aa protein's windows 20 residues.
    - **At catalogue scale the shifted score gains less than on the corpora:** +1.1 (+0.1 to +2.3) of genus-removed family top-1 over the first pass
      (+3.1 on confirm64d, +4.4 on confirm64c), +1.8 (85.0 → 86.8%) from 100 aa up.
    - **Step 1 of the short-protein card (2026-12-31, `scripts/platform-checks/short_protein_fix_check.cs`, 12 min; no CSV kept): three fixes restore the
      right family, and the rule takes the simplest, no shifts under 100 aa.** The same drawn queries from 50 to 332 aa, without the 105 hypothetical proteins
      (1,303 queries from 100 genomes, 414 / 441 / 448 by band). Each arm scores the best 200 of the first pass as `ProteinSearch.Rescore` does, with the
      library's own recurrence and some shifts forbidden (with none forbidden it reproduced the library's shifted score for every gene): the first pass
      alone, which is what "no shifts under 100 aa" gives; today's shifted score; shifted with no window entirely empty; shifted with at most half of a window
      empty; and a ±10 control. The rule for choosing was fixed in the script's header before the run. Six replays through `ProteinSearch.SearchAsync` gave
      the same best gene and score as the arms.

      | 50–99 aa | Right family first, own gene kept (414) | Genus removed, family top-1 (252) |
      |---|---|---|
      | First pass, no shifts | 99.5% | 80.6% |
      | Shifted, today | 93.0% (−6.5, −9.1 to −4.1) | 78.6% (−2.0, −6.4 to +2.5) |
      | No window entirely empty | 99.5% | 82.5% (+2.0 against the first pass, −1.8 to +6.0) |
      | At most half of a window empty | 99.5% | 83.7% (+3.2, 0.0 to +6.9) |
      | ±10 (control) | 99.5% | 83.7% (+3.2, 0.0 to +6.9) |

      - **The loss is large at 50–66 aa and absent from 67 aa.** At 50–66 aa (133 queries) right family first is 99.2% on the first pass and 78.9% with today's
        shifts (−20.3, −27.6 to −13.5), and genus-removed family top-1 goes 85.1 → 71.6% (−13.4, −22.9 to −5.5; 67 queries). At 67–99 aa (281 queries) right family
        first is 99.6% in every arm, and genus removed goes 78.9% (first pass), 81.1% (today's shifts), 82.7% (the three fixes: +3.8 against the first pass, −0.6 to
        +8.7, and +1.6 over today's, 0.0 to +3.6; 185 queries).
      - **From 100 aa nothing changes under any fix:** every query's outcome is the same as with today's shifts, which help there (genus removed 100–166 aa 84.0 →
        85.5%, +1.5, −0.9 to +3.9; 167–332 aa 85.4 → 88.3%, +2.9, +0.8 to +5.2; 338 and 376 queries).
      - **The rule's outcome.** Eligible: the first pass, no window entirely empty, and at most half empty (the ±10 control is never one). Chosen: the first pass,
        no shifts under 100 aa, because neither of the others beats it at 67–99 aa with the interval above 0 (+3.8, −0.6 to +8.7). "Not entirely empty" is the weaker
        rule: at 50–66 aa it leaves genus-removed family top-1 at 82.1% against 85.1%, so nearly empty windows still pay. "At most half" and the ±10 control give the
        same result in every group and the best point estimates (genus removed, 50–99 aa: +3.2 over the first pass, and +5.2, +2.4 to +8.4, over today's); they keep
        shifts for short proteins at the cost of rebuilding the short buckets of null version 8. The ±10 form is only a smaller range at the call site, since
        `ShiftedGeneScore.Score` already takes one.
      - *Limits:* chosen on the draw that showed the defect, so a fresh draw is the test (step 2); 185 queries at 67–99 aa cannot tell the first pass from the other
        fixes; right gene first is confounded as before (other copies of the family); the family truth leaves out hypothetical proteins.
    - **Step 2 of the short-protein card, on a fresh draw (2026-12-31, `short_protein_fix_check.cs`, 5 min; no CSV kept): the loss replicates, and the rule now keeps
      the shifts, restricted.** 1,136 whole proteins of 50–99 aa from 100 genomes that share none with the first draw (`metric_catalogue_check.cs --draw --offset 100
      --min-aa 50 --max-aa 99 --per-band 12`, 6 min; 1,033 bacterial and 103 archaeal; 321 at 50–66 aa and 815 at 67–99 aa; no hypothetical proteins, which `--draw` now leaves
      out), the same rule, unchanged since step 1. Three `ProteinSearch.SearchAsync` replays matched the arms.

      | 50–99 aa, fresh draw | Own gene kept, right family first (1,136) | Genus removed, family top-1 (713) | 67–99 aa alone, genus removed (561) |
      |---|---|---|---|
      | First pass, no shifts | 99.9% | 80.8% | 82.2% |
      | Shifted, today | 94.2% (−5.7, −7.0 to −4.5) | 79.1% (−1.7, −3.8 to +0.4) | 83.1% (+0.9, −1.3 to +3.0) |
      | No window entirely empty | 99.9% | 82.2% (+1.4, −0.4 to +3.2) | 84.3% (+2.1, +0.3 to +4.0) |
      | At most half of a window empty | 99.9% | 83.0% (+2.2, +0.5 to +4.0) | 84.3% (+2.1, +0.3 to +4.0) |
      | ±10 (control) | 99.9% | 83.0% (+2.2, +0.5 to +4.0) | 84.3% (+2.1, +0.3 to +4.0) |

      (Differences are against the first pass.)
      - **The loss replicates.** At 50–66 aa (321 queries) right family first is 100.0% on the first pass and 79.8% with today's shifts (−20.2, −24.6 to −16.1), against −20.3
        in step 1; genus removed 75.7 → 64.5% (−11.2, −17.0 to −5.8; 152 queries). At 67–99 aa the own gene is first in 99.9% under every arm.
      - **Every fix restores it, and the interval is clear of the card's bar:** over today's shifts right family first gains +5.7 (+4.5 to +7.0) at 50–99 aa, and right gene first
        93.9% on the first pass, 88.3% today, 93.8% under the fixes.
      - **The shifts pay at 67–99 aa when they are restricted.** Both empty-window rules beat the first pass there by +2.1 (+0.3 to +4.0) of genus-removed family top-1 (step 1:
        +3.8, −0.6 to +8.7, on 185 queries) and today's unrestricted shifts by +1.2 (+0.4 to +2.2), so the rule's condition for keeping them (≥ +1.0 with the interval above 0)
        is met, and the first pass, step 1's choice, is not chosen. At 50–66 aa "at most half empty" and ±10 give 78.3% against the first pass's 75.7% (+2.6, −1.4 to +6.8); "not
        entirely empty" gives 74.3%, so it is the weaker form. **"At most half empty" and ±10 are the same result in every group on both draws;** the script's printed pick, "no window
        entirely empty", is only the first of a tie at 67–99 aa and is worse than the other two at 50–66 aa. Species removed, 50–99 aa: first pass 89.1%, today's 85.6%
        (−3.5, −5.1 to −1.9), "at most half" and ±10 89.7% (+4.1, +3.0 to +5.3 over today's).
      - **The card's stop criteria:** (1) the loss reproduces (−20.2, interval wholly below 0); (2) the best fix gains +5.7 (+4.5 to +7.0) of right family first over today's, ends 0.0
        from the first pass, and leaves genus removed +2.2 above it; (3) searches of 100 aa or more were measured only in step 1, where no fix changed any outcome. None triggers.
      - *Limits:* the choice between the first pass and a restricted range was made on this draw's 67–99 aa queries, with step 1's the same direction but not alone significant; there is no
        third draw. The range is measured only as ±10 for proteins under 100 aa (and, in step 1, as a control on 100–332 aa, where it changed no outcome); other lengths and the
        fungi, whose moved starts are larger, were not measured, and a range of ±10 would not suit them.
      - **Built the same day (the author's go-ahead; not committed):** `ShiftedGeneScore.RangeFor` gives ±10 for a protein under 100 aa, used by `ProteinSearch.Rescore` and the shifted
        null's builder, with one new test (`AProteinUnderAHundredResiduesSlidesItsWindowsOnlyTenResidues`). Null version 8 was rebuilt in full (`build-protein-null --layer residue
        --shifted`, 26 buckets in 82.3 min, under load): the same 780 queries and pairs per bucket as before; buckets 1–8 changed (929 to 1,414 of 2,001 cells each), bucket 0 and
        buckets 9–25 are cell for cell identical to the old rows. `SequencePlatform.Tests` 315 passed.
        **Rerun after the build (2026-12-31, the same 1,136 fresh queries, 8 min under load):** no void check fired, so for every shortlisted gene of every query the library's
        short-range score equals the ±10 arm to 1e-9 (the check added to `short_protein_fix_check.cs`), and 12 of 12 `ProteinSearch.SearchAsync` replays, first pass and shifted,
        returned the arms' best gene and score. Every table figure above is unchanged, which is expected, since the arms are the same code: the finished search now gives the
        ±10 row (50–99 aa right family first 99.9%, genus removed 83.0%, +2.2, +0.5 to +4.0 over the first pass). Not measured: whether the impostor hits carried a significant E, and
        the p and E of the rebuilt null against them.
  - **A flaw in the truth, found afterwards: PGF_08225224 is "hypothetical protein".** It holds 186 of the 2,401 queries (7.7%, 75 genomes, 51 to
    1,433 aa), so for those "right family first" only asks for some hypothetical protein, which is no homology at all. BV-BRC's own family table
    names it (one public API request). Without it (1,773 reachable genus-removed queries, 93 genomes): first pass 86.6%, shifted 87.5%, shifted + A
    88.1%, **A against shifted +0.6 (−0.3 to +1.5)**, and +0.6 (−0.2 to +1.5) without any family shared by five or more queries; the 180 queries
    of that family alone gave +4.4 (−0.5 to +9.4), which is what lifted the headline from +0.6 to +0.9. From 100 aa up A adds +0.1 (−0.8 to +1.1)
    and the shifted score +1.4; at 50–99 aa A adds +3.2 (+0.4 to +6.2) and the shifted score −2.0. The verdict and the rule's outcome are the same;
    the +0.9 above is the pre-registered figure and is a little optimistic. The earlier PGfam-based catalogue checks (L41's, the `protein-homolog`
    experiment's, and any "right family first" figure) count this family too, which nobody has recomputed.
  - **Limits of step 3:** one draw, of bacteria and archaea (viruses, plasmids and eukaryotes have few PGfams), and a PGfam says which family,
    not how near, and for a hypothetical protein nothing at all (above). A and the shifted score's settings were fitted on other data. The first
    pass's 83.9% is not comparable with the 77.4% of the L41 check, whose 161 queries came from 13 genomes including plasmids and viruses. Anything
    chosen on these queries needs a fresh draw. The summary and per-query outputs were scratch files and are not kept.
- **The branch point and the polypyrimidine tract are real in the sequence and add nothing to the model: the composition around them already
  carried it** (2026-12-23, `splice_join_check.cs --branch`, 5 min on *Podospora*; no CSV kept). The author asked to work through the five
  signals that mark an intron. Two were already modelled (the 5′ and 3′ site PWMs) and the enhancers are out of reach, so this adds the
  other two: the branch point (`YNYURAY`, where U2 snRNP binds, 18–40 nt upstream of the 3′ site) and the tract U2AF65 reads. Four features
  join the acceptor model only — the best branch score in the −45…−23 window, its distance to the site, the longest pyrimidine run and the
  tract's purity over −30…−3 — bootstrapped seed-then-rebuild from the training genome's own introns, exactly as the site PWMs are. The flag
  defaults to off and the feature vector is then sized at the old width, so `Solve`'s pivot order cannot move: with it off all twelve
  pre-existing arms reproduce to the digit.
  - **Sanity: the bootstrap found a textbook branch point.** Consensus `TTCTGAC` from 15,487 and 15,857 introns, the strongest position is
    the adenosine at index 5 as the rule required, and the distance to the 3′ site is q1/median/q3 21–22 / 27 / 34 nt. *Podospora* is an
    ascomycete and the yeast-like `TACTAAC` core shows through, so the features measure what they claim to.
    *Corrected 2026-12-30: this check is weaker than it reads.* The search window was 18–40 nt, so the rule that the median fall in 18–40
    could not fail, and a uniformly random pick there gives 23/29/35. The seed was `YNYURAY` with the A weighted highest, so the consensus
    partly returns the seed.
  - **Rule 1 (fixed before the run): the acceptor filter at 95% recall must keep 10% fewer of all AG positions. Fail.** 36.85% against the
    control's 37.96%, and 36.97% against 37.78% — a 2.1–2.9% relative sharpening where the bar was 10% (34.16% and 34.00%).
  - **Rule 2: +0.1 and +0.2 points of intron sensitivity** (`hexamer-self` 58.5% from 58.4%, 57.5% from 57.3%) — no real change. *Nelumbo*
    was not run, as the rule says.
  - *Reading:* the model already binned composition over −25…−5 and −75…−25 on all seven tracks, purine/pyrimidine included, and a branch
    point is a pyrimidine-rich stretch ending in `A`. What the motif adds on top is position, and position is not what separated the real
    sites from the false ones. Not tested directly: dropping the −25…−5 bin and re-running would settle it.
  - The filter was never the binding constraint anyway — with the true sites handed to the joiner, `hexamer-self` still reached only 47.7%
    and 49.4% in *Nelumbo*, so even a perfect acceptor model does not reach the bar.
- **The DNA's 3-D geometry does not mark splice sites: it is length** (2026-11-12, `splice_twist_check.cs`, check (g); CSV at commit
  `f5cb655`; never summarized here until 2026-12-23). Each base step's six parameters (tilt, roll, twist, shift, slide, rise) come from the
  DNAshape Monte Carlo pentamer table and are composed as in 3DNA, so every base gets a frame and a position; the features are the summed
  rotation and displacement from the gene's ATG to each candidate site. Every test carries a length-only control (an ideal helix with the
  genome's mean step parameters, plus log length), trained on one genome and judged on its relative.
  - **Rule (fixed before the run): the angles are worth using only at AUC ≥ 0.55 and ≥ 0.02 over the control, in both *Nelumbo* directions.
    Fail.** Twist or the full 3-D form adds at most **+0.002** AUC over the control in every test (*Nelumbo* donors 0.5605 → 0.5626).
  - The high AUCs in the table are the control's: *Nelumbo* exon spans 0.917, *Podospora* intron spans 0.904. Summed geometry is mostly a
    restatement of distance, and distance does separate real spans from decoys.
  - Real spans are measurably straighter and more compact (*Podospora* intron spans: median bend 16° against 35°, compaction 0.99 against
    0.96), but the control captures all of it.
- **Both ends of a eukaryotic gene are findable from the sequence, and it is mostly composition that finds them, not motifs — the first result in
  this line that carries the plant too** (2026-12-23, `eukaryote_boundary_check.cs`; corrected and rerun 2026-12-29, 47 s on *Podospora* and 3.3 min on *Nelumbo*;
  no CSV kept). Every intron number above assumes correct boundaries, because the joiner is handed the gene's true start and stop; this asks
  whether the boundaries themselves are visible. Labels are the transcript's own ends from `_genomic.gff.gz`, which nothing in the repo read
  before (`EukaryoteFiles.GetAsync` gained an optional GFF, fetched once beside the genome): longest isoform per gene, nuclear sequences
  only, and an end is kept only where that side has a non-zero UTR and carries no `start_range=` / `end_range=` flag. One model per end is
  fitted on the relative and scored on the test genome, paired against one decoy per end — *near*, a position within ±1,000 nt in the same
  flank, and *far*, a random intergenic position. The coding model is bootstrapped from the genome **being scored**, since self-training
  reads no annotation. `Pwm`, `Score`, `Fit`, `Solve` and `Logit` are copied from `splice_join_check.cs` rather than shared, so that
  script's committed baseline cannot move. Paired near AUC, test genome:

  | End | Arm | *P. pseudocomata* | *P. bellae-mahoneyi* | *N. lutea* | *N. nucifera* |
  |---|---|---|---|---|---|
  | TSS | control (coding onset) | 0.6051 | 0.5930 | 0.6645 | 0.6860 |
  | TSS | + motif (TATA-like, −40…−20) | 0.6088 | 0.5888 | 0.7106 | 0.7018 |
  | TSS | + composition (x, y, z, CpG over ±500) | 0.7689 | **0.7741** | 0.7727 | 0.7896 |
  | TSS | all | **0.7697** | 0.7713 | **0.7984** | **0.7994** |
  | cleavage | control | 0.7447 | 0.7404 | 0.5952 | 0.5928 |
  | cleavage | + motif (`AATAAA`-like, −40…−10) | 0.7863 | 0.7761 | 0.7034 | 0.6792 |
  | cleavage | + composition | **0.8570** | 0.8522 | 0.8448 | 0.8329 |
  | cleavage | all | 0.8540 | **0.8530** | **0.8694** | **0.8485** |

  - **Rule 2, consistency: the GFF and the CDS file agree for 100.00% of proteins** in all four genomes (11,053 / 11,321 / 46,910 / 46,111),
    so the two annotations are read the same way and the labels are not a parsing artefact.
  - **Rule 1, sanity: the poly(A) signal is there; TATA is there in the plant only, and weakly.** The `AATAAA` seed scores above zero at
    96.6% of true cleavage sites against 89.4–89.9% of near decoys in *Podospora*, and at 98.1–98.5% against 95.9–96.1% in *Nelumbo*. The
    TATA seed shows next to nothing in *Podospora* (61.7% against 61.3%, 65.8% against 65.0%) and a modest enrichment in *Nelumbo* (89.6%
    against 85.4%, 93.9% against 88.0%).
  - **Rule 3 (fixed before the run): AUC ≥ 0.65 and ≥ 0.05 over control, in both directions. Pass on both ends of both pairs.** TSS
    *Podospora* 0.7697 at +0.165 and *Nelumbo* 0.7984 at +0.113; cleavage *Podospora* 0.8530 at +0.109 and *Nelumbo* 0.8485 at +0.256.
  - **It is mostly composition.** Composition alone is within 0.003 of the best arm in *Podospora* and within 0.026 in *Nelumbo*. Over the
    control, the motif is worth +0.04 at the *Podospora* cleavage site and +0.09 to +0.11 at the *Nelumbo* one; at the TSS nothing in
    *Podospora* (−0.004 and +0.004) and +0.016 and +0.046 in *Nelumbo*.
  - **Rule 4, the practical number (reported, not gated): the best-scoring position in a ±2,000 nt window lands within ±500 nt** for 48.7%
    and 47.0% of *Podospora* TSSs, 63.5% and 62.3% of its cleavage sites, 68.0% and 65.1% of *Nelumbo* TSSs, and 40.1% and 41.2% of its
    cleavage sites. The inversion between the pairs is real and untraced: the rankings agree across all four genomes while the argmax over
    401 competing positions does not, so what differs is how sharply the signal is localized, not which end is easier to rank.
  - **The far decoys split by direction in *Podospora*, also untraced.** Against random intergenic positions the TSS composition arm reaches
    0.8177 in one direction and 0.6736 in the other, while the near AUCs are 0.7689 and 0.7741 — so one of the two models separates true ends
    from intergenic sequence much worse than from nearby sequence. In *Nelumbo* far exceeds near in every arm (0.8169–0.8787 for the full model).
  - **Label quality differs sharply between the pairs, in *Nelumbo*'s favour.** This annotation style carries no `five_prime_UTR` features,
    so a UTR is exon-minus-CDS; 48% of *Podospora bellae-mahoneyi*'s coding transcripts have no annotated 5′ UTR and 52% no 3′ UTR, against
    5.1% and 4.5% in *Nelumbo nucifera*. The *Podospora* numbers therefore rest on the better-expressed half of its genes and the *Nelumbo*
    ones on nearly all of them. Non-zero 5′ UTRs run to a median 410 nt in *Podospora* and 389 nt in *Nelumbo*, so a TSS label is not the
    start codon in disguise.
  - *Reading:* the profile does carry both ends, and unlike the exon joiner it carries them in the plant as well — so if the eukaryote line
    resumes, the boundary is the part that works and the exon chain is the part that does not. Nothing here is storable: `PlacedCds` has no
    UTR field and gene windows are anchored at the start codon, so a predicted end changes no stored number. All four genomes have now been
    used for choosing, and this is still the same-genus case (of the 469 unannotated eukaryotes, 14 share a genus with an annotated one, 28 a
    family and 198 only an order), so cross-species transfer is untested and is what a build would need first.
  - **Across orders the ends still rank above nearby positions, but not above random intergenic ones** (step B, 2026-12-29, `Distant`, 18 s).
    Both *Podospora* models on *Trichoderma semiorbis*: TSS 0.7529 / 0.7456 (+0.226 / +0.219 over control), cleavage 0.8618 / 0.8554 (+0.177 /
    +0.171), which passes rule 3; within ±500 nt for 53.6–55.3% and 59.6–60.6%. *Venturia effusa*'s annotation has no UTRs at all, so it
    is untestable and **the rule, set for both fungi, is met on one only.** Against random intergenic positions the full model falls to
    0.52–0.55, near chance, where *Nelumbo* within its genus gave 0.82–0.88. A model from another order can place an end near a known gene; it
    can't find genes in a genome.
  - *Corrected 2026-12-29, verdicts unchanged:* the TATA seed had spelled `ATATWAWR`, and transcripts were grouped by protein accession, so
    *Nelumbo*'s two isoforms a gene (46,910 proteins, 23,380 genes) were counted apart. Every number here is from the corrected run. It
    moved the *Nelumbo* columns and the TSS motif, and it replaces the first version's finding that the motif is worth nothing at any TSS.
    The rewrite to prefix sums is checked by *Podospora*'s control and composition arms, which use neither fix and reproduce the first run
    to four decimals. Earlier the rule-3 report was also changed to judge each direction against its own control.
- **Every-start translation layers and start-tolerant search: closed** (2026-12-11 to 12-15, `translation_layer_check.cs` and
  `ProteinMomentCreditBenchmark.QueryCutConfirmation` / `BandConfirmation`; no CSV kept). Sets: E. coli K-12 against four
  Enterobacteriaceae, 3–10 tailed-phage genus pairs, two yeasts; the ortholog is the target gene sharing the most amino-acid 5-mers.
  Today's annotated layer: own gene first 98.3% in bacteria, ortholog first 90.4% (bacteria) and 89–90% (phages).
  - *Translated windows* (the protein's expected windows instead of the codons): +0.2 points. Positions 1 and 2 are fixed by the amino
    acid except for Leu, Arg and Ser, so the 27 already are the protein's.
  - *Every ORF at every start:* own gene first unchanged, ortholog first +4.6 (bacteria) / +6.0 (phages), because other starts absorb
    N-terminal differences between orthologs. But 29× the rows (18.5 MB per E. coli against 623 kB; about 280 GB for the catalogue,
    extrapolated). Eukaryotes find only intronless genes.
  - *Annotated genes plus their k nearest starts:* +3.0 / +3.8 points (k = 2) and +3.5 / +4.6 (k = 3) at 2.7–3.8× the rows. A third of
    the every-start gain comes from starts 4th–10th by distance, a median 30 codons away.
  - *Query cuts at the first 2–3 inner Met* (no rows added): +2.3–2.4 / +3.2 within a genus, but **+0.3 across genera** (CI −2.1 to
    +2.6; W3b's 64 genomes; rule +2) and −4.6 at 500+ aa. Stopped.
  - *Filtering the every-start layer at ingest* (a coding score, then a start score): no arm passes. Under 10× the rows the best keeps
    93.3% own gene first in bacteria (rule 95%), at +2.1 / +4.8 ortholog first; the arms that keep accuracy are 16–22× the rows. The
    start score holds the annotated start among its 3 best for only 92.0% of genes. Merging near-duplicate starts saves 0.7% of rows,
    and a per-genome refit changes nothing.
  - *Windows counted back from the stop:* free on annotated genes and +1.9 points of ortholog first at ≥ 500 aa in bacteria (CI +0.9 to
    +2.9; about +0.3 overall), but they recover only 40% of a moved start's loss (rule 50%).
  - *Why moved starts are lost:* 341 of 372 own-gene misses (91.7%) were never candidates: outside the ±10% band (19% of queries, about
    40% at 50–199 aa) or across 500 aa (2.7%). Today's layer loses orthologs the same way (70% of its ortholog misses).
  - *A wider length band:* ±20% gains +1.5 points of ortholog first within a genus at 2× the rows read, and wins back 42% of moved-start
    band misses (rule 50%). **Across genera it loses homologs:** ±20% −2.4 (CI −4.6 to +0.0), ±30% −5.9, ±40% −7.1, in every group and
    every band from 100 aa, with exact top-1 unchanged. The ±10% band filters distant homology, not only work. It stays.
  - The pattern: start disagreement between close relatives is fixable; distant homology isn't helped by more candidates or more forms.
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
      - *A 256-bit `DistanceSum`* (2026-12-17, scratch `distance256.cs`): bit-identical to the scalar path and 1.2–1.3× faster per
        window, which is 2–5% of a search. Not adopted.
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
  - **The 27's consumers on the 4-bit residue layer** (2026-12-17, build phase 5, `codon_from_residue_check.cs`,
    `residue_match_check.cs`, `membrane_residue_check.cs`; no CSV kept). Moot since the mixed layout keeps the 27 exact. Agreement with
    the int8 27 failed its rules (membrane flips 0.68–1.74% per kind, rule ≤ 1%; 76–97% of reciprocal pairs kept, rule ≥ 98%), so
    accuracy was measured instead. Gene matching held (same-name pairs: Podospora 99.73% int8, 99.77% residue; Nelumbo 92.94% /
    92.96%; all 41 numbers add nothing). The membrane marks held in bacteria, archaea and eukaryotes (within 0.003 balanced accuracy) but
    not in viruses (0.904 → 0.888). A virus cut refit on the residue values (0.379) passed on balanced accuracy, but marked 8.4% of
    soluble viral genes against 5.7%.
- **A profile of the protein's physicochemical properties loses to the 27: L41 stands** (2026-12-16,
  `ProteinMomentCreditBenchmark.AminoPropertyProfile`, the three kept corpora pooled; no CSV kept). Per window P0–P2 of hydropathy,
  hydrogen-bond roles, charge and Cys, plus L41's helix and strand moments (14 numbers): homolog top-1 56.2% against the 27's 65.1%
  (−8.9, CI −11.4 to −6.5) and L41's 72.3%. Beside the 27 (41 numbers) it is 2.0 points under L41 (CI −3.7 to −0.2). Exact top-1 is
  equal (99.0%). Charge (−9.0 when left out) and hydropathy (−6.4) carry it; no property works alone (10–26%). Don't retry a
  property-only gene profile without a new idea.
- **The window metric: weighted Euclidean stays** (2026-11-22, `protein_family_diagnostic.cs --moments` at commit `f7c796e`,
  `ProteinMomentCreditBenchmark.LogOddsCreditsAgainstEuclidean` and `HandCreditCombinations`; no CSV kept). Comparing each moment on its
  own loses 4–17 points of family top-1 (offset removal on P0 −8.3, correlation −5.0 / −3.8, sign agreement −17 / −15). Learned
  log-odds credits per feature lose 1–9 points of homolog top-1, and the author's hand-made credits with fitted weights 1–9 (no arm of
  132 beat today). Window differences are close to normal, and for normal differences the optimal credit is a weighted squared
  distance, today's score. What still loses homologs is low identity and indels (G9: top-1 13% under 40% identity, 98% from 80%), which
  no window metric reaches. Don't retry the metric without a new idea.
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
