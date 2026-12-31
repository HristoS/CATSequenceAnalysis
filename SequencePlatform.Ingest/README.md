# SequencePlatform.Ingest

The console app that fills the platform database (`docs/database-decision.md` rev 2) from
[BV-BRC](https://www.bv-brc.org/) and NCBI, and runs every derived layer (`check` / `catch-up`). For each genome it downloads the FASTA, profiles it, stores the profile,
then deletes the download. **The DNA sequence is never stored.** What goes into the database:

- `sequence_source`: provider, API URL, BV-BRC genome id, retrieval time, SHA-256 and size of the downloaded file, licence note.
- `sequence_record` (one per FASTA record: chromosome, plasmid or viral segment): kind, length, GC fraction derived from the
  profile, NCBI taxid, lineage (superkingdom → species; realm for viruses), and BV-BRC annotations (host, disease,
  isolation source, assembly/RefSeq accessions, CheckM, …) in `annotations` jsonb. Also the two D8 opt-ins, computed in
  the same streaming pass as the profile (`SequenceFeatureReader` in Core): `sequence_sha256` (SHA-256 of the record's
  letters, uppercased, nothing else) and `dinucleotide_counts` (16 adjacent A/C/G/T pair counts, AA…TT). Plus BV-BRC's
  own `sequence_md5` as `provider_md5`, which is used for de-duplication.
- `record_kmer` (migration 0013, D8 widened 2026-11-04): the record's 6-mer counts, 4,096 on one strand (AAAAAA … TTTTTT, other
  letters break a run), counted in the same pass. Every shorter k sums out of them. The eukaryote pilot doesn't store them yet.
- `profile_level`: `ZCurveWindowedProfile` ladder levels 500 bp / 2 / 8 / 32 kbp in the ZCWP binary format
  (`ZCurveWindowedProfile.ToBinary`). Levels with zero windows aren't stored.

## Usage

On this machine, run every command in the local Docker stack's `ingest` container (`hosting/local/README.md`): no dotnet on the host,
and the stack's own PostgreSQL. The commands below take the same arguments there:

```powershell
docker compose -f hosting/local/docker-compose.yaml run --rm ingest ingest-bvbrc --group viruses --limit 100
```

`dotnet run`, as below, still works wherever dotnet is allowed. On the server, commands go through the `migrate` image instead
(`hosting/tencent/README.md`).

The connection string comes from the `SEQUENCE_PLATFORM_DB` environment variable or, when that's unset, from
`SequencePlatform.Ingest/appsettings.json`. That file is git-ignored (it holds a password) and copied to the build output:

```json
{ "ConnectionStrings": { "SequencePlatform": "Host=localhost;Port=5432;Username=...;Password=...;Database=sequence_platform" } }
```

```powershell
$env:SEQUENCE_PLATFORM_DB = "Host=localhost;Port=5432;Username=...;Password=...;Database=sequence_platform"   # optional, overrides the file
dotnet run --project SequencePlatform.Ingest -- migrate
dotnet run --project SequencePlatform.Ingest -- ingest-bvbrc --group viruses --limit 100
dotnet run --project SequencePlatform.Ingest -- ingest-bvbrc --group bacteria --limit 30 --offset 30
dotnet run -c Release --project SequencePlatform.Ingest -- ingest-bvbrc --group viruses --per-species --limit 100
dotnet run -c Release --project SequencePlatform.Ingest -- ingest-ncbi --taxon fungi --limit 100 --dry-run
dotnet run --project SequencePlatform.Ingest -- stats
dotnet run --project SequencePlatform.Ingest -- list --kind bacterium --rank phylum --taxon Pseudomonadota --limit 20
dotnet run --project SequencePlatform.Ingest -- list --min-length 1000000 --name borrel --after 120
dotnet run -c Release --project SequencePlatform.Ingest -- search-similar --fasta query.fna.gz --top 20
dotnet run --project SequencePlatform.Ingest -- profile --fasta query.fna.gz --out query.zcwp
dotnet run -c Release --project SequencePlatform.Ingest -- search-similar --profile query.zcwp --kind virus
dotnet run -c Release --project SequencePlatform.Ingest -- localize --fasta fragment.fna --kind bacterium
dotnet run -c Release --project SequencePlatform.Ingest -- localize --fasta read.fna --record 1234
```

- `migrate` creates the database if it's missing and applies `SequencePlatform.Core/Migrations/*.sql` in order, recorded in
  `schema_migration`. Every command runs this first.
- `list` pages the catalogue by id: each page ends with the `--after` value for the next one. Filters: `--kind`,
  `--rank` with `--taxon` (superkingdom, realm, kingdom, phylum, class, order, family, genus, species), `--min-length`,
  `--max-length`, `--provider`, `--name` (case-insensitive substring). `--limit` is 1–1000, default 50.
- Database access, migrations, profile-level storage, the catalogue query and the provider-independent profile-and-store
  step (`RecordStore`) live in `SequencePlatform.Core`; this project is the BV-BRC crawler and CLI on top of it. Platform tests: `dotnet test SequencePlatform.Tests`.
- `--group bacteria` and `--group archaea` select complete genomes marked Reference or Representative (6,036 and 374 on
  2026-10-19). `--group viruses` selects complete Reference genomes (15,536).
- `--per-species` widens the catalogue instead of filling it: from all of a group's complete genomes (71,364 bacteria, 1,387 archaea, 10.3 M
  viruses on 2026-10-30), one genome for each species not yet stored, Reference or Representative first, in a fixed random order, up to
  `--limit`. Bacteria and archaea are listed once and picked from. Viruses can't be listed, so each missing species is one request as the
  run reaches it, and an interrupted run loses at most one batch of 50. BV-BRC refuses quoted species names with an apostrophe or brackets
  (400); since 2026-12-04 those are asked for unquoted as a wildcard pattern, and only rows whose species is exactly the name count
  (`BvBrcClient.SpeciesPattern`; 48 of 48 such names found). A species counts as missing when no stored record carries BV-BRC's current
  name for it. Most such names belong to genomes already handled: stored under a name BV-BRC has since changed, or skipped as a duplicate.
  The run skips those without a download (2026-12-04: 777 of 777). `--dry-run` (viruses) looks up every missing name, reading only, and
  says which are new, which already handled and which BV-BRC can't find. Item groups are `<group>-species`, so failed items are retried
  with `--retry-failed --group viruses-species`.
- `publish-experiments --explain-only` merges the registry's `selfPublished` texts (`method` and `explain`) into the runs those scripts
  publish themselves (e1-outliers, e2b-phage-host, e4-cpg), without recomputing anything.
- `--contact you@example.org` adds a contact address to the User-Agent. Recommended for large runs.
- `ingest-ncbi --taxon fungi|plants|animals --limit N [--max-bp B] [--parallel P] [--retry-failed] [--registered-only] [--dry-run]` is the eukaryote pilot: reference assemblies at chromosome
  level or better, one per family in a fixed random order, up to `B` bases each (default 2 Gbp). `--parallel P` streams `P` genomes at once,
  default 1. A stream dropped midway marks that genome failed, and only `--retry-failed` fetches it again. `--dry-run` prints what would be
  fetched, by class. The FASTA streams from NCBI's FTP tree through hash, gzip and `SequenceFeatureReader` with no temp file, so the DNA never
  reaches the disk. A genome becomes one record, `kind = 'eukaryote'`, `data_class = 'public_eukaryote'`, holding its nuclear dinucleotide counts
  summed and no profile levels: it has relatives and is on the map and in trees, but find-similar and localize can't score it, and in a
  length band it appears in the Not comparable list. Since migration 0022 the same pass also stores each nuclear sequence of at least
  100 kbp as chromosome levels (see `backfill-chromosomes`). Organelles are left out by their FASTA description. Human assemblies are refused in
  code. `--limit` and `--max-bp` decide what is picked, so resume a run with the same values. NCBI's FTP gave about 0.5 MB/s
  (1.6 Mbp/s) per connection on 2026-10-30, so size a run by bases rather than genomes. Since S7.T, each genome stored also gets its
  gene layer, as `backfill-genes-ncbi` builds it. `Pick` draws again whenever NCBI's list grows, so a rerun could pick other assemblies for
  families already stored; `--registered-only` (2026-11-22) takes only the taxon's crawl items already registered and not stored
  (pending, failed) and draws nothing new, which is how failed genomes are retried.
- `backfill-genes-ncbi [--limit N] [--accession A] [--dry-run] [--check-search N] [--recheck]` (P7 S7.T, migration 0020) builds the gene layer for
  NCBI eukaryotes without downloading a genome (the codon layer, as `backfill-genes`). For each record with no 4-mer row (or with 4-mers done
  and no gene rows, as S. pombe after NCBI replaced its CDS file) it looks the assembly's annotation and nuclear genetic
  code up in NCBI Datasets, then streams the assembly report (which sequences are nuclear) and `*_cds_from_genomic.fna.gz` (each coding
  sequence already spliced, in coding orientation, with its location). Per gene (GeneID) it keeps the longest isoform and leaves out
  partial, pseudo and `exception`-flagged coding sequences, since the windows are anchored at the start codon. It stores the
  `gene_profile_codon` rows (ZCGP version 5 where genes lie on several sequences or are spliced), amino-acid 4-mers, and under
  `annotations.ncbi.gene_layer` the CDS file's URL and SHA-256, the annotation's name and release, the counts left out and the names of
  the sequences the genes lie on, which protein hits refer to, and each gene's `[protein=]` name (`gene_name`, migration 0025). An assembly
  with no annotation gets `no_cds` and is skipped by later runs; `--recheck` tries those again, since NCBI may have annotated them since.
  Genetic codes 1 and 12 (CUG-Ser yeasts) are read; any other is skipped and stays pending. Nothing of the DNA or the proteins is kept.
  `--dry-run` builds and reports without writing (the largest bucket row against gene rows' 4 MB limit, `GeneProfiles.MaxRowBytes`; genome levels keep 1 MB); `--check-search N` then searches
  N proteins of each assembly through `ProteinSearch` over the whole catalogue. On 2026-11-06, 131 of the 587 stored eukaryotes
  were annotated: 4–38 s per assembly; a 3 Gbp mammal kept 20,457 genes of 47,953 coding sequences (26,268 other isoforms).
- `backfill-genes-predicted [--limit N] [--sample SEED] [--parallel P] [--again] [--dry-run]` (migrations 0031, 0032, 0034) gives a gene layer
  to public BV-BRC records nobody annotated, by reading the genes from the bases. The rules in `GeneFinders.Default` (Core) pick the tool: our
  ORF rule (`GenePrediction`) for the eukaryote-infecting RNA virus families it was measured on, up to 100,000 bases, and Prodigal 2.6.3 for
  every other virus, bacterium, archaeon and plasmid (`results/README.md` §2). Eukaryotes get nothing. Changing a tool is a row of that
  table, and adding one a class implementing `IGeneFinder` and a row (migration 0035 keeps any name, with the version it read with).
  - *Which records:* those the gene pass has asked BV-BRC about and got no coding sequence for (`protein_kmer.status` = `no_cds`), so run
    `backfill-genes` first. A bacterium, archaeon or plasmid only when nothing on its whole genome is annotated.
  - *What it does:* the genome is downloaded again and must match what was profiled (same SHA-256 and dinucleotide counts), then the record
    gets its codon and residue gene rows, a `gene_name` row with source `predicted` and the tool in `finder`, and its amino-acid 4-mers under
    status `predicted`, which only the Suggested CVTree view reads. The genes carry no family, so the protein null skips them. The file is
    deleted as soon as it is read; Prodigal gets the bases on standard input and writes none of them to a file. A record in which no gene is
    found gets the status `no_prediction` and isn't downloaded again. To undo, delete a record's gene rows and its `gene_name` row, and set
    its k-mer status back to `no_cds`.
  - *Prodigal* is in the `ingest` image, locally and on the server. Elsewhere set `PRODIGAL_COMMAND`. `check` says whether each finder this
    pass can use starts (`IGeneFinder.IsAvailable`), and where one doesn't `catch-up` skips this pass and leaves it owed, instead of
    downloading every genome for nothing.
  - `--again` writes the ORF rule's layers anew after a change of that rule, the one rewritten longest ago first; annotated layers and
    Prodigal's are never taken, and a record where the rule now keeps no ORF keeps its old layer. With `--dry-run` nothing is written and
    the stored and new gene counts are compared. The default `--limit` is 100.
  - New rows are appended, so `check` then owes `cluster-genes`. `catch-up` runs this pass as `genes-predicted`.
- `backfill-genes-relatives [--limit N] [--hours H] [--accession A] [--dry-run] [--retry] [--max-mbp N] [--threads N] [--contact EMAIL]`
  (migration 0036, 2026-12-31) gives a gene layer to the NCBI eukaryotes nobody annotated, placed from the proteins of the annotated genomes of
  their genus (`RelativesGeneFinder`, `results/README.md` §2). It passed within a genus (85–88% of the annotation's protein-search answers kept)
  and failed in one fungal family (65–67%), so it is for the genus: about 121 of the 469 unannotated genomes have a relative there.
  - *Which genomes:* those the gene pass found no annotation for (`no_cds`) with no gene layer and no outcome in `gene_relatives_pass`, smallest
    first, one at a time, each committed alone, so a stopped run resumes. `--hours H` stops starting genomes after H hours (the one running
    finishes), `--limit N` after N. `check` prints how many are owed; `catch-up --relatives [--relatives-hours H]` adds the pass, but it is
    not part of a plain `catch-up` (it takes hours), and on the server it is `cat-deploy job start gene-relatives`, which holds it to one core
    at the lowest CPU weight and 3 GB.
  - *What it does, per genome:* the genus's annotated reference genomes at NCBI are ranked (the genome's own species first, then assembly level
    and contig N50) and the CDS files of up to two species are read (the proteins of their genes, 50 aa and up); the genome is streamed to a
    temporary file as `genome.fna.gz` while its nuclear length and dinucleotide counts are checked against the record (a mismatch is an
    outcome, nothing else is stored); miniprot 0.18 places the proteins (`-G` 3.6 √length, `--outs=0.7`, `-M 2` from 300 Mbp, one thread);
    the placements are merged best score first; **if fewer than 0.7 placements per protein of one relative survive (the mean of two) the genome
    gets `poor_relative` and nothing else**; otherwise each gene's start and stop are set on the genome's own bases and the layer is written as
    an NCBI annotation's is, in one transaction: codon and residue rows, `gene_name` with source `predicted` and finder `miniprot-relatives`
    with its version (miniprot's and the date of our rules), `annotations.ncbi.gene_layer` (the sequences the genes lie on, the relatives'
    accessions, the numbers) and the outcome row. Amino-acid 4-mers are not stored: the record keeps its `no_cds`, so `backfill-genes-ncbi
    --recheck` still looks for an annotation, and the gene list says its genes were placed from relatives only while the layer is the one this
    pass wrote. No base and no protein is stored; the temporary files are deleted afterwards and swept at the next start if a run was stopped.
  - *Outcomes* (`gene_relatives_pass.status`): `done`, `poor_relative`, `no_relative` (no genus, no annotated genome of it, or none whose
    files read), `too_large` (over `--max-mbp`, default 450: miniprot's index is about 5 bytes a base and 0.5 GB over, so a 3 GB job reads up to
    about 490 Mbp), `mismatch`, `unsupported` (a genetic code the gene layer doesn't read) and `failed` (miniprot failed or ran out of time).
    A download error writes nothing and the genome stays owed. `--retry` offers `too_large` and `failed` again (a bigger machine, a
    fixed miniprot); nothing else is retried, since nothing about those genomes changed.
  - *miniprot* is in the `ingest` image (built from the v0.18 tag in the root `Dockerfile`). Elsewhere set `MINIPROT_COMMAND`; the command exits 2
    where it doesn't start. The log line of each genome carries miniprot's own `Real time`, `CPU` and `Peak RSS`; read them idle, since times
    on a machine that is in use are upper bounds. Run `verify-genes` and then `cluster-genes` after a run.
  - *Undo:* delete a record's `gene_name` row (finder `miniprot-relatives`), its gene rows and its `gene_relatives_pass` row.
- `backfill-gene-names [--provider bvbrc|ncbi] [--kind K] [--limit N]` (migration 0025, 2026-11-22) stores each stored gene's name as
  its provider gives it, for genes stored before the gene passes kept names (`backfill-genes` and `backfill-genes-ncbi` write them since).
  BV-BRC records take their coding sequences' products from BV-BRC's feature list, 20 genomes per listing, with no genome download; NCBI
  eukaryotes take `[protein=]` from the CDS file streamed again for its headers (all 131 in about 11 min). Each stored gene is matched by
  where it lies; one the provider no longer lists keeps no name and is counted as unmatched. Each genome commits alone, so a stopped run
  resumes. Sampled 2026-11-22: an informative name (not empty, hypothetical, uncharacterized or unknown) for 18% of bacterial, 15% of
  plasmid-genome, 9% of archaeal and 22% of virus genes without a protein family, and for 55% of eukaryote genes (RefSeq 81%, others 31%).
- `check` and `catch-up` (2026-12-10, `CatchUp.cs`) run the commands below in dependency order, so nobody has to remember them.
  `check` is read-only: one line per derived layer, `ok` or `OWED` with a count, exit 3 when something is owed. A backfill's count is
  its own pending list; a rebuild (origins, protein null, score null, neighbour graph) is owed when what it reads is newer than what it
  built; `cluster-genes` when gene rows are out of bucket order. `catch-up [--dry-run] [--contact EMAIL] [--parallel P]
  [--per-cell N --genome-draws N --fragment-draws N] [--new-species N] [--retry-ncbi] [--skip-chromosomes]` runs each owed step as its own
  command (a child process: same output, its memory freed after), counts again, stops when a command fails (a provider step that left
  items behind, exit 1 or 2, is reported and the run goes on), runs `verify-genes` after gene writes, and ends with `check`.
- `backfill-chromosomes [--limit N] [--accession A] [--parallel P]` (migration 0022, 2026-11-11) stores each eukaryote's chromosome levels:
  every nuclear sequence of at least 100 kbp at 500 bp and 32 kbp windows (`chromosome_level`, ZCWP version 2), for drawing one
  chromosome's path. Since 0022 `ingest-ncbi` builds them in the same pass that counts dinucleotides; this re-downloads genomes stored
  before, smallest first. It keeps them only when the file gives the record's nuclear length and dinucleotide counts again, and records
  the outcome under `annotations.ncbi.chromosome_levels` (`stored` with sequences kept and the shorter ones left out, or `mismatch`), so a
  finished genome isn't picked again and a stopped run resumes. A failed download leaves the genome pending. The 587 genomes are 256 Gbp
  (about 77 GB of gzip from NCBI) and 3.1 GB of levels: the first four (1.7 Gbp, 2026-11-11) took 21 MB, and a 0.8 Gbp plant 20 min
  over one connection. Nothing reads these rows but the chromosome endpoints: a eukaryote is still not
  searched as one genome.
- `search-similar --fasta X | --profile X.zcwp` (P3 S3.4) ranks the records of comparable length, [r × L, L / r] for a query
  of length L, by `ZCurveWindowedProfile` similarity at one ladder level, the better of the query's two strands. `--ratio` is
  0.25–1, default 0.5; `list`'s filters narrow the candidates further; `--top` defaults to 20. Records with the same
  `sequence_sha256` on either strand are listed first as identical sequences. Each FASTA record is its own query. Very different
  lengths aren't compared, because there the score measures whether the shorter sequence is contained in the longer
  (`results/S34_LengthGate.csv`). The query file is read and kept in memory only; nothing of it is stored.
- Each hit shows `log10 E`: how many unrelated records of the same shape would be expected to score as high among this
  search's candidates, from the `score_null` table. `<=` marks an upper bound (the null sample has fewer than 10 scores
  that high); without a built null the column is empty. The ranking is by score, not by E. A query whose shortest
  candidates keep fewer than 8 windows (under about 8 kbp at ratio 0.5) gets a warning: its ranking mostly reflects GC.
- `localize --fasta X | --profile X.zcwp [--record ID] [list's filters] [--top N]` (P3 S3.5) says where each fragment comes from:
  record, offset on its stored strand (to about 500 bp), strand, score and `log10 E` from the fragment null. Candidates are all
  records at least as long as the fragment, scanned at the coarsest level that leaves the fragment 4 windows, then the best 100
  refined at 500 bp. Over the catalogue the fragment must be at least 4 kbp; under 8 kbp it gets a weak-signal warning. A shorter
  fragment can be placed inside one record with `--record ID`. When the top hit isn't the source it was mostly a close relative
  (another strain; `results/S35_LocalizeCheckMin4_Summary.csv`). Not found: a fragment across the origin of a circular record.
- `build-null [--per-cell N] [--genome-draws N] [--fragment-draws N] [--pool N] [--seed S] [--csv PATH]` (P3 S3.6,
  migration 0007) samples best-alignment scores between unrelated records (different superkingdom or phylum; viruses of
  different families) from the stored profiles, as find-similar and localization would score them (a virus candidate wrapped around
  its end, as find-similar scores it), and replaces the `score_null` rows. Defaults since 2026-12-04: 50,000 scores per cell, 40 M
  genome draws, 20 M fragment draws. That's 10× the earlier 4 M / 2 M, so E values are no longer floored above 1 for strong hits. It
  takes about 32 minutes on 4 cores with 61,600 records. On the 8 GB server the defaults thrashed the machine (2026-12-09), so there it
  runs at `--per-cell 10000 --genome-draws 4000000 --fragment-draws 2000000` (223 s), which `cat-deploy` passes as `NULL_SIZES`. Rerun
  it after large ingests (`catch-up` does). `--csv` also writes every cell's scores to a file.
- `build-neighbours [--ratio R]` (P3 S3.4b, migration 0008) runs find-similar for every stored record against the other
  assemblies and keeps each record's top 20 in `neighbour_list` (about 4 minutes on the 2026-10 catalogue). Once that graph
  exists for a search's ratio, `search-similar` re-orders its top 100 by `shared`: how many of the query's top 20 are also
  in the hit's own top 20. That raised same-genus precision@10 from 0.131 to 0.195 for bacteria. A composition
  look-alike can rise too (a plasmid with coronavirus-like GC and skew comes fourth for SARS-CoV-2); its E-value shows it
  isn't significant. Rebuild the graph after large ingests; hits missing from it are searched live.
- `build-origins` (S3.2's rotation) lays every circular bacterial chromosome of at least 500 kbp with a clear GC skew out from
  its replication origin, found from its stored 500 bp profile (the cumulative skew's minimum; no download), and stores its
  2, 8 and 32 kbp levels under method version `1-origin` (4,951 of 5,944 chromosomes, 34 s on the 2026-10 catalogue).
  `search-similar` then scores those records, and a query with a clear skew, both as stored and rotated, and keeps the
  better score; `strand*` marks a hit whose best score came from a rotated form. Rerun `build-null` and `build-neighbours`
  afterwards. Localization ignores the rotated levels, so its offsets stay in the deposit's coordinates.
- `convert-levels-half` (2026-11-05) rewrites every record whose stored levels are still ZCWP version 1 (float32) as version 2
  (float16): each record's 2, 8 and 32 kbp levels are rebuilt from its stored 500 bp level and rounded as ingest now stores them,
  in batches that commit together, so a stopped run resumes. It then reruns `build-origins`. No download. Afterwards rebuild the
  null and the neighbour graph and `VACUUM FULL profile_level`. On the local catalogue: 60,847 records in 408 s, 11,304 origins
  in 35 s more. The logical size halves, but on disk it saves almost nothing, because PostgreSQL's TOAST compression had already
  halved the float32 rows (`results/P7_StorageReduction.csv`).
- `backfill-kmers [--limit N] [--sample SEED]` gives BV-BRC records stored before migration 0013 their 6-mer counts: it downloads
  each genome again, reads it once through `SequenceFeatureReader`, deletes the file, and stores the counts only for a record whose
  SHA-256 and dinucleotide counts match what was stored (`done`); otherwise it records `mismatch` or `missing`, so a rerun skips it.
  Nothing else is recomputed. `--sample` takes genomes in a fixed random order (a trial); a genome that fails to download is left
  for the next run.
- `backfill-genes [--limit N] [--sample SEED] [--check-search N] [--parallel P]` (P7, migrations 0014–0018) builds the gene layer
  for BV-BRC records: it downloads each genome and its coding sequences (BV-BRC's own calls and PGfam numbers), checks the SHA-256 as
  `backfill-kmers` does, and stores per record its amino-acid 4-mer counts (`protein_kmer`), its genes' names and its
  `ZCurveCodonProfile` as `gene_profile_codon` rows by length bucket (genes of 500 aa and up in bucket 0, 50–499 aa in buckets 1–25),
  plus 6-mer counts where they are missing; then it deletes the file. A record is pending while it has no 4-mer row, or no
  `gene_profile_codon` row. `--parallel` downloads that many genomes at once.
  `--check-search N` then searches N proteins per record and length band from the protein alone, as `ProteinSearch` compares them,
  and prints top-1 measured within the pass and extrapolated to the catalogue. On the local catalogue, the S7.S pass took 299.7 min
  at 4 in parallel (0.41 s per genome): 58,141 records, 64.3M genes, 6.14 GB of gene profiles (`results/S7S_FullPass.csv`); the codon
  layer's pass (W3b, 2026-12-02) took 5.4 h for 43,727 genomes and holds 9.3 GB.
- `build-protein-null [--layer codon|residue [--shifted]] [--per-bucket N] [--seed S]` (P7, migration 0019; `--layer residue` since 0030
  builds the residue layer's null, method version 7, beside the codon one; `--shifted` since 0033 its null of `ShiftedGeneScore` scores,
  version 8, which searches on that layer report, every pair scored with shifts) builds p and E for protein hits: per query length bucket (the
  26 gene buckets), N real BV-BRC proteins with a protein family (default 30, at most 2 per bucket from each stored genome, in a
  seeded order), each scored as a protein search scores it against the genes of other families; the cumulative counts go to
  `protein_score_null` under method version 6 (the codon layer's score). The proteins are fetched for the build and never stored.
  Rebuild after a large ingest. The checks behind it: `results/ProteinNull_Check.csv`, and `protein_null_range_check.cs` (2026-12-21),
  which found the versions before 6 and 7 (3, 4, 5) binning a score that is negative on a 0..1 grid, all pairs in bin 0. Most homologs
  score past every sampled pair, so their E is a bound near 1 / N (about 0.03 at the default 30).
- Since migration 0030 (L41 phase 3, 2026-12-16) every gene pass and every GenBank upload also writes the residue layer
  (`ZCurveResidueProfile`, in `gene_profile_residue`: the codon layer's 27 int8 bytes plus 14 residue numbers at 4 bits): the same genes in the same order and buckets, from the same bases, in the
  same transaction. Records stored before 0030 get it from the residue pass. `verify-genes` and `cluster-genes` act on both tables.
- `backfill-residue [--retry] [--limit N] [--sample SEED] [--parallel P] [--contact EMAIL]` and `backfill-residue-ncbi [--retry] [--limit N]
  [--accession A] [--dry-run] [--contact EMAIL]` (L41 phase 3b) build the residue layer for records stored before 0030: those with codon
  rows and no residue rows.
  - BV-BRC genomes are downloaded again and must match what was profiled (SHA-256 and dinucleotide counts). Eukaryotes stream their
    CDS file again, which must have the SHA-256 their gene layer recorded.
  - The rebuilt genes must be the stored codon genes, gene for gene and in their order (`ResidueBackfill.InStoredOrder`); otherwise
    nothing but the outcome is written.
  - Outcomes go to `gene_residue_pass` (done, mismatch, missing, genes_differ, cds_changed). A rerun skips judged records, and
    `--retry` takes those not done again.
  - One transaction per genome or assembly; downloads are deleted as soon as they're read. `check` / `catch-up` count and run both
    passes (steps `residue-bvbrc`, `residue-ncbi`).
  - Modelled on W3b's codon pass (5.4 h for 43,727 genomes, commit `df4e35f`).
- `convert-residue-mixed [--parallel P] [--limit N]` (2026-12-17) rewrites residue rows stored in the earlier all-4-bit layout as the mixed one, from the codon rows
  and the stored nibbles, with no download (`ResidueConversion`; `ResidueConversionTests` asserts it equals a build from DNA). Locally
  2026-12-18: 58,344 records in 721 s, 0 failed. `catch-up` runs it as the step `residue-mixed` when such rows exist.
- `verify-genes` checks every `gene_profile_codon` and `gene_profile_residue` row against its stored SHA-256 and lists the rows that don't match (exit 2 if any). Protein
  search stopped hashing the rows it reads on 2026-11-09, since that cost as much as decoding them (`results/SearchBreakdown_Before.csv`);
  rows are still hashed when written, and `GeneProfiles.ReadAsync` (a record's gene view) still checks what it reads. Run it after a
  restore or a disk problem, or before a measurement that must trust the layer.
- `cluster-genes` rewrites `gene_profile_codon` and then `gene_profile_residue` (and their TOAST tables) in bucket order (`CLUSTER ... USING <table>_bucket`, then `VACUUM (ANALYZE)`).
  Rows are written record by record, so a bucket's rows end up spread over the whole table, and a protein search reading 2-3 buckets
  touches most of it; locally the read took 17-18% less afterwards (2026-11-10, `results/GeneProfileOrder_Check.csv`). It holds an
  exclusive lock for the rewrite (locally 341 s for the codon table and 552 s for the residue table, 2026-12-18: no protein search or gene write meanwhile) and needs
  free disk about the table's size. New records are appended unsorted, so run it again after a large ingest or gene backfill. Order changes no result.
- `profile --fasta X --out X.zcwp` writes the query-side profile without touching the database: `X.zcwp` and the reverse strand
  `X.rc.zcwp`, both from the DNA. `search-similar --profile X.zcwp` picks up `X.rc.zcwp` when it's there and otherwise searches the
  forward strand only. A file with several records writes `X.<record id>.zcwp` per record.
- `load-taxonomy [--refresh] [--skip-gtdb]` (S2.4, migration 0006) fills `taxon` with NCBI's current lineage for every taxid the
  catalogue references (NCBI Datasets API, 200 per request; a merged taxid resolves to the taxon it was merged into) and
  `gtdb_taxon` with GTDB's lineage for every referenced bacterial or archaeal assembly (latest release, matched on the
  accession without its GCA_/GCF_ prefix). A plain run fetches only taxids not yet in `taxon`, so run it after each ingest;
  `--refresh` re-fetches all. `sequence_record` keeps BV-BRC's lineage as ingested; the view `lineage_difference` lists, per
  record and rank, where it and NCBI's differ (`differs`, `ncbi_only`, `provider_only`).
- `add-user NAME [--admin]` (P4, D3) creates an API user and prints their key once (`sp_...`); only its SHA-256 is stored. `disable-user NAME`
  revokes it; the user's uploads stay. `--admin`, or later `set-admin NAME true|false`, lets the user queue experiment reruns (migration
  0024). See `SequencePlatform.Api/README.md`.
- `seed-experiment-queries NAME` stores the query set of a database experiment whose queries come from outside the database, so it reruns
  from the database alone (`experiment_query`, migration 0024). Only `protein-homolog` has one: the proteins its script draws from BV-BRC
  (seed 20261105), downloaded, profiled with `ZCurveCodonProfile.FeaturesFromProtein` (27 numbers per window, marked `"Layer": "codon"`)
  and dropped; the record, the gene's place, the length and the axes are kept. A new seed replaces the stored set.
- `run-experiment NAME [--publish] [--out DIR]` reruns a database experiment (`SequencePlatform.Experiments`: `gc-stratum`,
  `protein-homolog`, `e5-habitat`, `e2-phage-host`, `wrap-around`, `neighbour-ranking`) and writes its result files to `DIR`;
  `--publish` also stores it as the experiment's server run, as a rerun queued on the experiments page does. It reads the catalogue and
  writes only experiment tables.

## Behaviour

- **Polite:** requests are sequential, except the genomes of `ingest-ncbi --parallel`, and HTTP 429/5xx are retried with exponential backoff
  that honours `Retry-After`. NCBI's requests start at least 1 s apart; BV-BRC's follow each other with no gap since 2026-11-04 (one
  in flight at a time; the gap had become half of each species' time). BV-BRC publishes no rate limit.
- **Resumable:** every listed genome gets a `crawl_item` row (`pending`, then `done`, `duplicate`, `too_large` or
  `failed`, with attempt count and last error). Items in a final state are skipped without any request, so re-running a
  batch downloads nothing it already handled. One genome is one transaction, and its `done` mark commits in it, so a
  failure leaves nothing partial behind. Failed items are skipped by normal runs and retried with
  `ingest-bvbrc --retry-failed [--group G] [--limit N]`; `stats` shows the counts per group and status.
- `too_large` means a record's 500 bp level is over 1 MB and wasn't stored (it needs object storage); the coarser levels
  that fit are kept. It doesn't occur for viruses or bacteria.
- **De-duplicating:** a genome is skipped as `duplicate` when every one of its sequences is already stored. The first copy
  crawled wins, and `crawl_item.duplicate_of` points at it. BV-BRC lists one assembly under two genome ids (same contig
  accessions) and a GenBank record next to its RefSeq copy (HM119410 / NC_055339, different accessions). Both are
  recognised before downloading: either by accession, or by BV-BRC's per-contig `sequence_md5`, stored as
  `sequence_record.provider_md5`. A contig without an MD5 is downloaded and profiled, then skipped if its `sequence_sha256`
  is stored. A genome that is only partly stored is kept whole, and the run says how many of its records were already
  stored. The assembly accession isn't used as a key, because the segments of one virus share it.
- FASTA comes from the BV-BRC API (`Accept: application/dna+fasta`); its FTP host isn't reachable from every network.

## Known limitations

- **No object storage** (decided, D4). A level over 1 MB (chromosomes above about 43 Mbp at 500 bp) is skipped with a message. That
  doesn't happen for viruses or bacteria.
- **Segmented viruses:** BV-BRC lists each segment as its own genome, so each becomes its own source and record. Grouping
  segments per virus is a search-time concern.
