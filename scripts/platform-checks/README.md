# Platform checks

File-based C# apps (and Windows PowerShell 5.1 scripts; no Python, sh or curl) behind the platform results in `results/README.md`. Most read the local catalogue
built by `SequencePlatform.Ingest`, so their numbers depend on what that database held when they ran. Analysis-library measurements
live in `SequenceAnaliseTests` instead.

Kept here: scripts that produce a result a paper or `CLAUDE.md` cites, the P9 experiments (they publish to the UI), operational
checks, and current work. One-off checks whose decision is made were removed on 2026-11-12 and are at commit `f5cb655`
(`git show f5cb655:scripts/platform-checks/<name>`).

Run from the repository root with the connection string in the environment (file-based apps don't see
`SequencePlatform.Ingest/appsettings.json`):

```powershell
$env:SEQUENCE_PLATFORM_DB = "Host=localhost;Port=5432;Username=...;Password=...;Database=sequence_platform"
dotnet run -c Release scripts/platform-checks/localize_eval.cs
```

**Scripts of the classic gene layer, removed on 2026-12-04.** Migration 0027 (2026-12-03) dropped `gene_profile`. 14 scripts that read
it no longer compiled, or stopped at their first query. Their decisions are made and their numbers are in `results/README.md`, so they
were removed:
- `codon_catalogue_check`, `codon_rebuild_check`, `codon_confirm_download`;
- `protein_exact_miss_check`, `protein_family_diagnostic`, `protein_homolog_check`, `protein_homolog_key_check`, `protein_null_check`,
  `protein_offset_check`, `protein_search_check`, `protein_search_check_v2`;
- `search_breakdown`, `origin_dnaa_check`, `p9_e2b_check`.

Each is at commit `df4e35f`, the last commit with both gene layers (`git show df4e35f:scripts/platform-checks/<name>.cs`). To reproduce a
number, check out that commit and point the connection at an archive dump (`sequence_platform_2026-11-12_P9b.dump` or older).
`codon_constants_fit` was kept, since it is how the codon profile's constants are refitted; it now selects its sample from
`gene_profile_codon`.

| Script | Result | What it does |
|---|---|---|
| `e2e_scenario.ps1` | — | The API's end-to-end scenario: `prepare` writes FASTA bodies into `SequencePlatform.Api/scenario/`; `run BASE_URL KEY_FILE` replays `Scenario.http` and checks every answer |
| `worker_smoke.ps1` | — | POST and POST-to-Done times through a running API and worker. Needs an API key file |
| `column_audit.ps1` | — | Lists migration columns no platform code references; optional repository root (default: the current folder) |
| `localize_check.cs` | `S35_LocalizeCheckMin4_Summary.csv` | Coarse-to-fine localization of bundled-genome fragments over the catalogue (needs `data/genomes/`) |
| `localize_eval.cs` | `S35_LocalizeEval_Summary.csv` | The same fragments through `Localization.LocalizeAsync` |
| `neighbour_eval.cs` | `S34b_NeighbourRanking.csv` | Find-similar with and without the stored neighbour graph, 300 queries |
| `rotation_eval.cs` | `S32_RotationProduction.csv` | Find-similar ranking with circular chromosomes rotated to their origin |
| `origin_doric_check.ps1` | — (summary in `results/README.md`) | Skew-minimum origins against DoriC 12.0 and experimentally verified oriCs (Zenodo 10888581, coordinates only); reads the CSV of `origin_dnaa_check.cs`, removed 2026-12-04 (at `df4e35f`) |
| `circular_permutation_check.cs` | `CircularPermutation_Check.csv` | Wrap-around scoring for circularly permuted viruses, pairwise |
| `wrap_search_eval.cs` | `WrapAround_Search.csv` | Wrap-around through `SimilaritySearch`, 300 virus queries |
| `virus_rerank_check.cs` | `VirusRerank_Check.csv` | Whether to skip neighbour re-ranking for viruses |
| `gc_stratum_check.cs` | `S51_GcStratumCheck.csv` | AUC of 1 − `Compare` and GC per GTDB rank and \|ΔGC\| stratum, 437 genomes; runs `SequencePlatform.Experiments/GcStratum.cs` since 2026-11-21 |
| `second_order_global.cs` | `S52c_SecondOrderGlobal*.csv` | Second-order Z-curve against Karlin δ\* on the same sample |
| `gap_decomposition.cs` | `S52e_GapDecomposition.csv` | Where the second-order Z-curve's gap to Karlin comes from |
| `relatives_check.cs` | `S55_RelativesCheck.csv` | `SignatureIndex`: load time, relatives, query and tree times |
| `cvtree_relatives_check.cs` | — (summary in `results/README.md`) | The 10 nearest relatives on hashed CVTree vs log ρ\*, per group; build time, 16-bit memory, query time |
| `gene_match_check.cs` | `GeneMatch_Check.csv` | Reciprocal best hits by gene score between two related eukaryotes |
| `membrane_codon_publish.cs` | — (experiments page, `membrane-genes` server run) | Publishes the membrane rerun on codon position 2 (2026-12-04) from `gene_class_check.cs`'s `_CodonPosition.csv` and `_CodonArms.csv`, beside the article run |
| `gene_name_order_check.cs` | — (summary in `results/README.md` §2) | Stored gene names on genes that share a start, against BV-BRC's product by place (2026-12-04) |
| `overnight_catalogue.ps1` | — | The overnight catalogue run (2026-11-22): gene names, NCBI retries and rechecks, new BV-BRC species, the rebuilds after an ingest, then chromosome levels; logs to `.logs\overnight-*` |
| `gene_class_check.cs` | `GeneClass_*.csv` (experiments page `membrane-genes`) | Membrane vs soluble genes from the stored gene profile, on families and phyla held out from training (round-2 corpus); `--contrast enzymes` the harder contrast, `--names-only` the label check, `--transfer` the per-gene cut across bacteria, archaea and viruses; `--transfer --live` the same cut on eukaryote and virus genes labelled from their stored names (live database); `--codon-position` codon position 2's −(x₂ + y₂) against the merged −(x + y) on held-out bacteria (2026-12-04) |
| `fetch_eukaryotes.cs` | — | Downloads the eukaryote pairs the splice and gene checks use into `data/genomes/eukaryotes/` (git-ignored), checked against the stored SHA-256 |
| `splice_join_check.cs`, `splice_twist_check.cs` | — | Current work (2026-11-12): splice sites from Z-curve and DNA shape; no database |
| `p9_corpus.cs`, `p9_e1_outliers.cs` … `p9_e5_habitat.cs` | `P9_*.csv` | P9 experiments on the live database (`shared/ExperimentCorpus.cs`: every public record, fingerprint recorded, not enforced); `--publish` writes them to `ExperimentStore` |
| `p9_corpus.cs` | `P9_Corpus.csv` | The corpus every P9 script reads, per group, with input coverage and the fingerprint; `--fingerprint` prints the eight table hashes |
| `p9_e1b_check.cs`, `p9_e1b_cvtree.cs` | `P9_E1b_*.csv` | S9.10: E1's keys checked for wholesale renames and the run timed; then E1b on hashed amino-acid CVTree neighbours (round 2) |
| `p9_e2b_phage_host.cs` | `P9_E2b_*.csv` | S9.11 arm A6: phage host from both-strand 6-mer frequencies (round 2). Arm C's gate, `p9_e2b_check.cs`, was removed 2026-12-04 (at `df4e35f`) |
| `contrast_check.cs` | `ContrastCheck_*.csv` | Group-contrast runner for visitors (E5 replay, random-halves control, timing, coverage); stopped, kept for its result line |
| `p9_kmer_check.cs`, `insert_check.cs` | `P9_KmerCheck.csv`, `P9_InsertCheck.csv` | P9 follow-ups: longer k-mers for phage host; inserts between two genomes |
| `residue_constants_fit.cs` | — (summary in `results/README.md` §2) | L41 phase 2: `ZCurveResidueProfile`'s Scale and Mean for its 14 residue numbers, from `codon_constants_fit.cs`'s catalogue sample |
| `residue_catalogue_check.cs` | — (summary in `results/README.md` §2) | L41 phase 4: the residue gene layer against the codon one on the whole catalogue, paired, before `ProteinSearch:Layer` switches: right family first per band, family top-1 per exclusion tier, `SearchAsync` time. Adapted from `codon_catalogue_check.cs` (at `df4e35f`); run after `cluster-genes` |
| `codon_from_residue_check.cs` | — (summary in `results/README.md` §2) | L41 phase 5: the codon layer's stored 27 against the 27 read from the residue rows (`ToCodonProfile()`), read-only. Change in sd units, hydropathy, membrane-mark flips and reciprocal pairs kept per kind. It measures agreement, not accuracy |
| `residue_match_check.cs` | — (summary in `results/README.md` §2) | L41 phase 5: gene matching's accuracy (same-name reciprocal pairs on `gene_match_check.cs`'s two eukaryote pairs) on the int8 27, the residue 27 and all 41 residue numbers. No database |
| `membrane_residue_check.cs` | — (summary in `results/README.md` §2) | L41 phase 5: the membrane-like mark's accuracy on the 27 read from the residue rows, against each gene's stored name (`gene_class_check.cs --live`'s labels), cuts unchanged; `--virus-cut` refits the virus peak cut on half the viruses and judges it on the other half |
