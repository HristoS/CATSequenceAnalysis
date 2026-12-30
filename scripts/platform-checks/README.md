# Platform checks

File-based C# apps (and Windows PowerShell 5.1 scripts; no Python, sh or curl) behind the platform results in `results/README.md`. Most read the local catalogue
built by `SequencePlatform.Ingest`, so their numbers depend on what that database held when they ran. Analysis-library measurements
live in `SequenceAnaliseTests` instead.

Kept here: scripts that produce a result a paper or `CLAUDE.md` cites, the P9 experiments (they publish to the UI), operational
checks, and current work. One-off checks whose decision is made were removed on 2026-11-12 and are at commit `f5cb655`
(`git show f5cb655:scripts/platform-checks/<name>`).

**Checks of closed lines, removed on 2026-12-23.** Each is at commit `5c31530`
(`git show 5c31530:scripts/platform-checks/<name>.cs`), and each line's numbers are in `results/README.md`:
- `translation_layer_check.cs` — the every-start translation layer and the start-tolerant length rule, closed 2026-12-15;
- `codon_from_residue_check.cs`, `residue_match_check.cs`, `membrane_residue_check.cs` — L41 phase 5's consumer checks, moot since the
  mixed layout keeps the 27 exact (2026-12-17);
- `protein_null_range_check.cs` — the diagnostic behind the protein null's grid, fixed 2026-12-21 (versions 6 and 7);
- `gene_name_order_check.cs` — same-start gene names, fixed the day it ran (2026-12-04, `GeneProfiles.InStoredOrder`);
- `contrast_check.cs` — the group-contrast runner for visitors, stopped 2026-11-12;
- `p9_e1b_check.cs` — E1b's gate (wholesale renames, run timing), spent once E1b ran;
- `splice_twist_check.cs` — the DNA's 3-D geometry at splice sites, closed 2026-12-23 (+0.002 AUC over a length-only control).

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
`gene_profile_codon`. `codon_confirm_download` came back on 2026-12-16 (the author's decision), because the cross-genus corpora it
downloads are kept for repeated protein-search checks.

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
| `overnight_catalogue.ps1` | — | The overnight catalogue run (2026-11-22): gene names, NCBI retries and rechecks, new BV-BRC species, the rebuilds after an ingest, then chromosome levels; logs to `.logs\overnight-*` |
| `gene_class_check.cs` | `GeneClass_*.csv` (experiments page `membrane-genes`) | Membrane vs soluble genes from the stored gene profile, on families and phyla held out from training (round-2 corpus); `--contrast enzymes` the harder contrast, `--names-only` the label check, `--transfer` the per-gene cut across bacteria, archaea and viruses; `--transfer --live` the same cut on eukaryote and virus genes labelled from their stored names (live database); `--codon-position` codon position 2's −(x₂ + y₂) against the merged −(x + y) on held-out bacteria (2026-12-04) |
| `fetch_eukaryotes.cs` | — | Downloads the eukaryote pairs and the two distant fungi the splice and gene checks use into `data/genomes/eukaryotes/` (git-ignored), checked against the stored SHA-256. The DNAshape pentamer table `shape/pentamers.txt` that `splice_join_check.cs` needs is not fetched here: it is kept beside them |
| `eukaryote_intron_share.cs` | — (summary in `results/README.md` §2) | The single-exon share of every annotated eukaryote's stored genes, per genome and kingdom: the ceiling for any ORF-only gene rule (2026-12-23). Read-only |
| `splice_join_check.cs` | — (summary in `results/README.md` §2) | Eukaryote genes as a chain of exons: candidate GT/AG cuts from Z-curve and DNA shape, then a dynamic programme joining them in frame. Coding score per arm: Z-curve composition, a 64-codon table, and since 2026-12-23 a hexamer table and the bootstrapped (no-annotation) forms of both. `--branch` adds the branch point and polypyrimidine tract to the acceptor model (2026-12-23; off by default, and off it reproduces every pre-existing arm to the digit). `--unannotated` scores a genome with its own bootstrapped table and the training genome's cut-offs, and `--distant` does so with *Podospora*'s models on two fungi of other orders (2026-12-29). `--genome` decodes whole fungal chromosomes with nothing given (`shared/GeneDecoder.cs`) and traces every annotated gene it misses to a cause (2026-12-29); beside its CSV it writes `<output>.genes.tsv`, every gene and call with its exons and scores. `--improve` tests three changes to that decoder under fixed rules (2026-12-29; decoding freed stretches again is kept, a 30-base start chain and a bonus per codon are not); `--genome` stays as it was, without the fix, so its numbers reproduce, and `--genome --again` gives the same account with the fix. `--retune` re-measures arms 6 and 7 under the chain score, and with `--sites` (2026-12-30) splits arm 7 into its own donor and its own acceptor, each under the source's cut-offs and the genome's own, plus the source's models under the genome's own cut-offs. `--relatives` lets the protein of a relative (`shared/ProteinRelatives.cs`, the set of `reference_proteins.cs`) choose between readings of a call one intron apart (2026-12-29, passed; `--unseen` is its confirmation on two fungi of new orders, `--sample` tries every tenth call). Needs `data/genomes/eukaryotes/` and its `shape/pentamers.txt`; no database. `[folder] [output.csv] [Podospora\|Nelumbo]` |
| `branch_point_check.cs` | — (summary in `results/README.md` §2) | Locating the branch point inside annotated introns (2026-12-30): per nuclear spliceosomal GT..AG intron of six fungi, every A 10–80 nt from the 3′ cut with `TRAY` around it and no AG after it, ranked by Turner 2004 nearest-neighbour pairing energy with U2's `GUAGUA` (NNDB tables, cited in the script). Against an Altschul–Erikson doublet shuffle of each intron's interior, which keeps all 16 dinucleotide counts and both splice sites, and against conservation between the two *Podospora* genomes (one-to-one protein orthologs, then aligned introns). The band is chosen on *P. bellae-mahoneyi* and applied unchanged to the other five; (c) is skipped when (a) fails. `--by-distance` adds the exploratory follow-up: (c) again per 5 nt bin from 10 to 29 nt, with rule 3 as run and skipping 4 nt. Needs `data/genomes/eukaryotes/`; no database. `[folder] [output.csv]` |
| `lariat_reads_check.cs` | — (summary in `results/README.md` §2) | Step 0 of the lariat-read test of the branch point (2026-12-30), count only: reads of the five *Aspergillus fumigatus* runs in `data/genomes/eukaryotes/rna/` that hold an intron's first 16 nt after 15+ nt of that same intron's body, against two decoys. No aligner, no database. `--self-test` runs the detector on synthetic lariat reads first. Stopped: 6 introns against a rule of 200. `[folder]` |
| `fungal_gene_evidence_check.cs` | — (summary in `results/README.md` §2) | Do the genes the fungal decoder misses, and its calls on no annotated gene, have homologs? Best residue-layer score against the annotated fungi, own genus left out, with the cut from shuffled and opposite-strand decoys (2026-12-29; step 0 failed on *Venturia*). Needs the database and `data/genomes/eukaryotes/`. `<genes.tsv from splice_join_check.cs --genome> [output.tsv]` |
| `podospora_codon_check.cs` | — (summary in `results/README.md` §2) | Do differences between the two *Podospora* genomes fall on codon position 3, as in real genes? For the decoder's exact genes, misses and extra calls, against exon structures dropped at random places (2026-12-29). No database. `<genes.tsv from splice_join_check.cs --genome> [output.tsv]` |
| `missed_gene_signals_check.cs` | — (summary in `results/README.md` §2) | Do the fungal genes the decoder misses have an ORF, a Kozak context, a Shine-Dalgarno motif and a codon pattern, lined up at the start codon, against the exact genes and chance ORFs; and does a codon table trained on them find a pattern of their own (2026-12-29)? No database. `<genes.tsv> [evidence.tsv] [podospora_codon.tsv]`, the outputs of the three checks above |
| `decoder_combination_check.cs` | — (summary in `results/README.md` §2) | The cheap checks behind the fungal decoder card: does a codon table trained on the misses add to the ordinary one, or only length; is a 30-base start chain better than the decoder's 12 bases; and which calls outscored the outscored misses (2026-12-29). No database. `<genes.tsv from splice_join_check.cs --genome> [podospora_codon.tsv]` |
| `short_gene_homology_check.cs` | — (summary in `results/README.md` §2) | How many of the genes the fungal decoder still misses have a relative among the annotated proteins of the other fungi on disk, by direct alignment, against exact genes of the same lengths, chance ORFs and shuffled proteins (2026-12-29). No database, no download; needs `data/genomes/eukaryotes/` and the fungi of `confirm64*/`. `--readings` asks whether a relative prefers the annotated reading of a wrongly called gene to ours (step 1 of the card, failed 2026-12-29). `<genes.tsv from splice_join_check.cs --genome --again> [output.tsv]` |
| `reference_proteins.cs` | — | Translates the annotated coding sequences of the ten fungi on disk into the reference protein set `data/genomes/eukaryotes/proteins/` (git-ignored, 2026-12-29). No database, no download |
| `predicted_gene_search_check.cs` | — (summary in `results/README.md` §2) | Do the fungal decoder's genes serve protein search? Proteins of one fungus search another's annotated genes and our calls by the residue profile, against the closest gene by alignment (2026-12-29, failed its rule). No database. `<genes.tsv,...> <changes.tsv,...> [output.tsv]`, both from `splice_join_check.cs` (`--genome --again`, `--relatives`, each also with `--unseen`) |
| `eukaryote_boundary_check.cs` | — (summary in `results/README.md` §2) | Can the profile see where a eukaryotic gene begins and ends: the transcript's own ends from `_genomic.gff.gz` against near (±1,000 nt) and far (intergenic) decoys, arms control / motif / composition / all, trained on one genome of a pair and scored on the other (2026-12-23; seed and isoform grouping fixed 2026-12-29; `Distant` scores two fungi of other orders with *Podospora*'s models). Fetches the GFF through `shared/EukaryoteFiles.cs` on first use; needs `data/genomes/eukaryotes/`, no database and no pentamer table. Its `Pwm`, `Score`, `Fit`, `Solve` and `Logit` are copied from `splice_join_check.cs` on purpose, so that script's committed baseline cannot move. `[output.csv] [Podospora\|Nelumbo]` |
| `p9_corpus.cs`, `p9_e1_outliers.cs` … `p9_e5_habitat.cs` | `P9_*.csv` | P9 experiments on the live database (`shared/ExperimentCorpus.cs`: every public record, fingerprint recorded, not enforced); `--publish` writes them to `ExperimentStore` |
| `p9_corpus.cs` | `P9_Corpus.csv` | The corpus every P9 script reads, per group, with input coverage and the fingerprint; `--fingerprint` prints the eight table hashes |
| `p9_e1b_cvtree.cs` | `P9_E1b_*.csv` | S9.10: E1b, misplaced genomes on hashed amino-acid CVTree neighbours (round 2). Its gate, `p9_e1b_check.cs`, was removed 2026-12-23 (at `5c31530`) |
| `p9_e2b_phage_host.cs` | `P9_E2b_*.csv` | S9.11 arm A6: phage host from both-strand 6-mer frequencies (round 2). Arm C's gate, `p9_e2b_check.cs`, was removed 2026-12-04 (at `df4e35f`) |
| `p9_kmer_check.cs`, `insert_check.cs` | `P9_KmerCheck.csv`, `P9_InsertCheck.csv` | P9 follow-ups: longer k-mers for phage host; inserts between two genomes |
| `codon_constants_fit.cs` | — (the constants live in the library) | Fits `ZCurveCodonProfile`'s `Scale`, `Mean` and `Step` on a seeded catalogue sample, downloaded in memory and dropped. Changing them means re-encoding the gene layer |
| `residue_constants_fit.cs` | — (summary in `results/README.md` §2) | L41 phase 2: `ZCurveResidueProfile`'s Scale and Mean for its 14 residue numbers, from `codon_constants_fit.cs`'s catalogue sample |
| `codon_confirm_download.cs` | — (the corpora themselves) | Downloads a cross-genus corpus of 64 genomes' CDS into `data/genomes/confirm64*` only, `--seed` and `--exclude` picking a set that shares no genus with the earlier ones (author, 2026-12-16) |
| `residue_catalogue_check.cs` | — (summary in `results/README.md` §2) | L41 phase 4: the residue gene layer against the codon one on the whole catalogue, paired, before `ProteinSearch:Layer` switches: right family first per band, family top-1 per exclusion tier, `SearchAsync` time. Adapted from `codon_catalogue_check.cs` (at `df4e35f`); run after `cluster-genes` |
| `virus_recognition_check.cs` | — (summary in `results/README.md` §2) | Can an uploaded virus without a taxid be recognised from its nearest catalogue genomes, well enough to choose its gene finder? 2,000 stored viruses, own species or own genus left out (2026-12-30; it can't, so `GeneFinder` doesn't ask) |
| `gene_finding_check.cs` | — (summary in `results/README.md` §2) | Gene prediction without annotation, many arms: the cost of a wrong start, predicted layers against Prodigal, start pickers (window order, the DNA start region, the 14, catalogue homology, Shine-Dalgarno and folding, a simulated ribosome, one self-trained model for every kind), `--kozak-scan` and `--orf-finding` (the rule `GenePrediction` ships; `--vgas` compares it with Vgas and Prodigal with paired intervals and needs `cat-vgas:each` built from `vgas/`; `--nested` fits and confirms the nested-gene exception on 1,000 genomes, 13 min), and `--cvtree-predicted` (Check B). Kept whole: three of its arms back built features |
