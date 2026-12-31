# Platform checks

File-based C# apps, and a few Windows PowerShell 5.1 scripts, behind the platform results in `results/README.md`. **Each script's header holds its
usage, options, corpus and the rule fixed before the run; this file is the index.** Results are in `results/README.md` §2 unless a CSV is named. Library measurements
live in `SequenceAnaliseTests`.

Kept here: scripts behind a result a paper or `CLAUDE.md` cites, the P9 experiments (they publish to the UI), operational checks, and current work.

Run from the repository root with the connection string in the environment (file-based apps don't see `SequencePlatform.Ingest/appsettings.json`; the
local Docker stack's PostgreSQL is on port 5433):

```powershell
$env:SEQUENCE_PLATFORM_DB = "Host=localhost;Port=5433;Username=...;Password=...;Database=sequence_platform"
dotnet run -c Release scripts/platform-checks/localize_eval.cs
```

Most read the live local catalogue, so their numbers depend on what it held that day. Code that several scripts include is in `shared/`
(`EukaryoteFiles.cs`, `GeneStructures.cs`, `ProteinRelatives.cs`).

## Operational

| Script | What it does |
|---|---|
| `e2e_scenario.ps1` | The API end to end: `prepare` writes FASTA bodies into `SequencePlatform.Api/scenario/`; `run BASE_URL KEY_FILE` replays `Scenario.http` and checks every answer |
| `worker_smoke.ps1` | POST and POST-to-Done times through a running API and worker. Needs an API key file |
| `column_audit.ps1` | Migration columns no platform code references |
| `overnight_catalogue.ps1` | The overnight catalogue run of 2026-11-22: names, NCBI retries, new species, rebuilds, chromosome levels; logs to `.logs\overnight-*` |

## Genome search and organizing

| Script | Result | What it does |
|---|---|---|
| `localize_check.cs`, `localize_eval.cs` | `S35_LocalizeCheckMin4_Summary.csv`, `S35_LocalizeEval_Summary.csv` | Coarse-to-fine localization of bundled-genome fragments, by the check's own code and through `Localization.LocalizeAsync` |
| `neighbour_eval.cs` | `S34b_NeighbourRanking.csv` | Find-similar with and without the neighbour graph, 300 queries |
| `rotation_eval.cs` | `S32_RotationProduction.csv` | Ranking with circular chromosomes rotated to their origin |
| `origin_doric_check.ps1` | §3 | Skew-minimum origins against DoriC 12.0; reads the CSV of the removed `origin_dnaa_check.cs` |
| `circular_permutation_check.cs`, `wrap_search_eval.cs` | `CircularPermutation_Check.csv`, `WrapAround_Search.csv` | Wrap-around scoring for viruses, pairwise and through `SimilaritySearch` |
| `virus_rerank_check.cs` | `VirusRerank_Check.csv` | Whether to skip neighbour re-ranking for viruses |
| `gc_stratum_check.cs` | `S51_GcStratumCheck.csv` | AUC of 1 − `Compare` and GC per GTDB rank and \|ΔGC\| stratum; runs `SequencePlatform.Experiments/GcStratum.cs` |
| `second_order_global.cs`, `gap_decomposition.cs` | `S52c_SecondOrderGlobal*.csv`, `S52e_GapDecomposition.csv` | The second-order Z-curve against Karlin δ\*, and where the gap comes from |
| `relatives_check.cs` | `S55_RelativesCheck.csv` | `SignatureIndex`: load, relatives, query and tree times |
| `cvtree_relatives_check.cs` | §4 | The 10 nearest relatives on hashed CVTree against log ρ\*, per group |

## Genes and protein search

| Script | What it does |
|---|---|
| `gene_match_check.cs` | Reciprocal best hits between two related eukaryotes (`GeneMatch_Check.csv`) |
| `gene_class_check.cs` | Membrane against soluble genes (`GeneClass_*.csv`); `--transfer --live --codon-position` refits the shipped cuts. `membrane_codon_publish.cs` publishes its rerun |
| `codon_constants_fit.cs`, `residue_constants_fit.cs` | Fit the profiles' `Scale`, `Mean` and `Step`. Changing them means re-encoding the layer |
| `codon_confirm_download.cs` | Downloads a 64-genome cross-genus corpus into `data/genomes/confirm64*` only (`--seed`, `--exclude`; `data/genomes/README.md`) |
| `residue_catalogue_check.cs` | The residue layer against the codon layer over the whole catalogue. Run after `cluster-genes` |
| `metric_catalogue_check.cs` | **The catalogue-scale check for any protein-search change.** `--draw` fetches whole BV-BRC proteins once; `--run` scores first pass, shifts and the learned metric (needs the three `moment_*.csv` beside it, 46 min) |
| `short_protein_fix_check.cs` | Shifts for proteins under 100 aa, on the same queries (12 min) |
| `shifted_gene_score_check.cs`, `aligned_cut_ceiling.cs` | The shifted score on two unseen fungi, and the ceiling an exact alignment would give |

## Gene finding

The files in `data/genomes/eukaryotes/` are git-ignored; `fetch_eukaryotes.cs` downloads them, checked by SHA-256, except the pentamer table `shape/pentamers.txt`, which `splice_join_check.cs` needs.

| Script | What it does |
|---|---|
| `gene_finding_check.cs` | Gene prediction without annotation: cost of a wrong start, Prodigal, start pickers, `--kozak-scan`, `--orf-finding`, `--nested` (the rule `GenePrediction` ships), `--vgas` (needs `cat-vgas:each`, built from `vgas/`), `--cvtree-predicted`. Kept whole: three arms back built features |
| `virus_recognition_check.cs` | Can a virus without a taxid be recognised from its nearest genomes? It can't, so `GeneFinders` doesn't ask |
| `relative_genes_check.cs` | Genes placed from relatives' proteins by miniprot (built as `RelativesGeneFinder`). `prepare` and `score`; the family cases need NCBI files, not kept |
| `eukaryote_intron_share.cs` | The single-exon share of every annotated eukaryote: the ceiling of any ORF-only rule |

Behind the **closed** eukaryote line (`results/README.md` §2.17), kept because their numbers are cited there:

| Script | What it does |
|---|---|
| `splice_join_check.cs` | The exon joiner and, with `--genome` (`shared/GeneDecoder.cs`), the whole-genome decoder. `--as-built` reproduces the numbers from before the double-count fix; `--retune --sites` (not in its header) splits the model into its own donor and its own acceptor |
| `augustus_check.cs`, `augustus_search_check.cs` | AUGUSTUS against the decoder: exact genes, and protein-search answers kept |
| `predicted_gene_search_check.cs`, `reference_proteins.cs` | Whether decoder genes serve protein search; the reference proteins it and `--relatives` use |
| `fungal_gene_evidence_check.cs`, `podospora_codon_check.cs`, `missed_gene_signals_check.cs`, `short_gene_homology_check.cs`, `decoder_combination_check.cs` | What the genes the decoder misses look like, and whether relatives can judge them |
| `eukaryote_boundary_check.cs`, `branch_point_check.cs`, `lariat_reads_check.cs` | Transcript ends, the branch point, lariat reads |
| `start_angle_check.cs` | Helix and Z-curve angles before starts and after stops |

## P9 experiments

They read the live database through `shared/ExperimentCorpus.cs` (every public record; the fingerprint is recorded, not enforced). `--publish` writes them to `ExperimentStore`.

| Script | Result |
|---|---|
| `p9_corpus.cs` | The corpus every P9 script reads, and its fingerprint (`P9_Corpus.csv`, not committed) |
| `p9_e1_outliers.cs`, `p9_e2_phage_host.cs`, `p9_e3_islands.cs`, `p9_e4_cpg.cs`, `p9_e5_habitat.cs` | Round 1, `P9_*.csv` |
| `p9_e1b_cvtree.cs`, `p9_e2b_phage_host.cs`, `p9_e5b_habitat.cs` | Round 2, `P9_E1b_*.csv`, `P9_E2b_*.csv`, E5b |
| `p9_kmer_check.cs`, `insert_check.cs` | Follow-ups, `P9_KmerCheck.csv`, `P9_InsertCheck.csv` |

## Removed scripts

`git show <commit>:scripts/platform-checks/<name>`. This is the only list; other documents point here.

| Commit | Removed | Scripts |
|---|---|---|
| `f5cb655` | 2026-11-12 | One-off checks whose decision was made |
| `df4e35f` | 2026-12-04 | The classic gene layer's 14, which read the dropped `gene_profile`: `codon_catalogue_check`, `codon_rebuild_check`, `codon_confirm_download` (back since 2026-12-16), `protein_exact_miss_check`, `protein_family_diagnostic`, `protein_homolog_check`, `protein_homolog_key_check`, `protein_null_check`, `protein_offset_check`, `protein_search_check`, `protein_search_check_v2`, `search_breakdown`, `origin_dnaa_check`, `p9_e2b_check`. To reproduce a number, check out that commit and use an archive dump (`sequence_platform_2026-11-12_P9b.dump` or older) |
| `5c31530` | 2026-12-23 | Closed lines: `translation_layer_check`, `codon_from_residue_check`, `residue_match_check`, `membrane_residue_check`, `protein_null_range_check`, `gene_name_order_check`, `contrast_check`, `p9_e1b_check`, `splice_twist_check` |
| `80ad578` | 2026-12-31 | `genemark/`: a container recipe for GeneMark-ES, never run; its line is closed |
