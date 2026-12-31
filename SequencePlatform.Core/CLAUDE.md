# SequencePlatform.Core: how the platform's pieces fit

Decisions and open work: `docs/platform/README.md`. Commands: `SequencePlatform.Ingest/README.md`. Endpoints and workers: `SequencePlatform.Api/README.md`. Evidence: `results/README.md`.

**Migrations** are embedded `Migrations/*.sql`, append-only once applied; versions are the file names. `sequence_app` (0021) is the hosted API's role: it reads all and writes only uploads, search jobs and server reruns, held by row-level security (0024, 0029).

## Genome search

- `ProfileLevels`: ladder levels as ZCWP bytes, float16 (version 2). `RecordStore.Ladder` rounds every level the same way, **so a query's ladder equals the stored one** and an identical sequence scores exactly 1.
- `SimilaritySearch` (find-similar): only records of length [r·L, L/r], r = 0.5, at one level, both query strands. **Unbanded scores measure containment, not similarity.** Virus candidates are scored wrapped around their end (`WrapAround`), and circular chromosomes both as stored and from their origin (`OriginRotation`, method version
  `1-origin`). **The score null scores pairs the same way, so a change here needs `build-null`.** p and E come from `score_null`; the top 100 are re-ranked by shared top-20 neighbours (`NeighbourGraph`).
- `Localization`: fragments ≥ 4 kbp over all records at least as long, at the coarsest level leaving 4 windows, every phase, both strands, the top 100 refined at 500 bp. Shorter ones only inside a named record. Origin rotation doesn't apply.
- `SearchLog`: a search as an asynchronous job, claimed with `for update skip locked`. It keeps the query's profile and SHA-256, never DNA. Expiry after 30 days or on DELETE.
- `Catalogue`: `CatalogueFilter.ViewerId` makes an upload visible to its owner only; **no viewer means public records only**. The neighbour graph and nulls read public records only.

## Gene layers

- `RecordGeneLayer` builds a record's layer for every source (BV-BRC, NCBI, GenBank uploads, predicted). Every pass writes the codon and residue rows, the names (`GeneNames`) and the 4-mers together, the same genes in the same order and length buckets: bucket 0 from 500 aa, buckets 1–25 for 50 · 1.1^b aa.
- `ProteinSearch`: a protein ≥ 50 aa against the genes of its buckets, on the layer `ProteinSearch:Layer` names (local: residue; server: codon). Rows are streamed and scored in place, **without checking their hash**: `verify-genes` does that. PostgreSQL's transfer is most of the time, and `cluster-genes` keeps each bucket's rows together. On the
  residue layer the best 200 are scored again by `ShiftedGeneScore`, which needs the letters: `search_run.query_protein` (0033) holds them until the statement that ends the job deletes them.
- `ProteinScoreNull` method versions: **6 codon, 7 residue, 8 residue with shifts**, on a grid from −25 to 1. Versions 3–5 are stale. A build replaces a whole version. A change of a score or its shift range needs its version rebuilt.
- `GeneProfiles.MembraneRule`: one rule per kind, read at codon position 2; refit with `gene_class_check.cs --transfer --live --codon-position`. **Trap:** `GeneProfiles.ReadAsync` returns the 27; code that averages with the 9-number stride reads the wrong numbers.
- `GeneMatching`: reciprocal best hits by the codon score, for genes without a family. Nothing stored.
- `ProteinKmers`: amino-acid 4-mers (3-mers derived by `Shorter`). `RecordGeneLayer.KmerStatusOf` is the one place that decides a layer's status.

## Genes for records nobody annotated

- `GeneFinders.Default` is a table of rules by kind, length and family, the first match winning: our ORF rule (`GenePrediction`, for the RNA virus families in `Families`, up to 100,000 bases), Prodigal 2.6.3 for every other virus, bacterium, archaeon and plasmid, nothing for eukaryotes. A tool is an `IGeneFinder`; one that reads the bases it is
  handed is an `IRecordGeneFinder`. Changing a tool is a row, adding one a class and a row, with no migration.
- **Don't extend the ORF rule** to bacteria, archaea or phages: they start at a Shine-Dalgarno sequence, where Prodigal is far better (94.8% of lab-confirmed starts against our best 87.3%).
- `ProdigalRunner` feeds a child process on standard input. **A genome is read in two runs, training and predicting, with `-c` in both:** one run would copy its input to a file. Keep it so.
- `RelativesGeneFinder` is the one finder no rule names, because it needs other genomes' genes: `backfill-genes-relatives` places the proteins of up to two annotated genomes of the genus with miniprot (`MiniprotRunner`), merges (`PlacementMerge`) and sets the ends (`GeneEnds`), and stores a layer only at ≥ 0.7 placements per protein
  (`MinPlacedPerProtein`). No 4-mers are stored: the record keeps `no_cds`, so a later annotation is still found.
- **Predicted genes carry no family**, so the protein null skips them, and their 4-mers have their own status (`ProteinKmers.Predicted`), which every reader of the curated CVTree index filters out.

## Organizing organisms

- `SignatureIndex` serves relatives, signatures and trees from memory. Bacteria, archaea and viruses with a gene layer use amino-acid CVTree (`CvTreeSignature`); everything else, and everything until those vectors are built, uses log ρ\* (= the complete second-order Z-curve).
- A record with predicted genes carries a CVTree vector used as a **query only, never as a candidate**, and named `CvTreeSignature.SuggestedDescription`, so no answer compares two guesses.
- `PhageHostIndex`: an uploaded virus's host guess from 6-mers; `p9_e2b_phage_host.cs` measures with the same code.
- `Landscape`: PCA of the signature, public records only.
- `ChromosomeLevels` (0022): eukaryote sequences ≥ 100 kbp, for drawing only. Nothing searches them, and chromosomes are never joined.

## Experiments

`ExperimentStore` holds what `scripts/platform-checks/p9_*.cs --publish` and `publish-experiments` publish. The scripts read the live database and record its fingerprint, so a result is a measurement at a date; published numbers came from the archive dumps named in the plan.
