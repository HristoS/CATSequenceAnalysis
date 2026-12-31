# SequencePlatform.Ingest

The console app that fills the platform database from [BV-BRC](https://www.bv-brc.org/) and NCBI, and runs every derived layer. For each genome it downloads the
FASTA, profiles it, stores the profile and deletes the download. **The DNA sequence is never stored.** Storage design: `docs/database-decision.md`.
Measurements behind the choices: `results/README.md`.

What goes into the database:

- `sequence_source`: provider, URL, genome id, retrieval time, SHA-256 and size of the file, licence note.
- `sequence_record`, one per FASTA record (chromosome, plasmid, viral segment): kind, length, GC, taxid, lineage, provider annotations, plus `sequence_sha256` (of the
  uppercased letters), `dinucleotide_counts` and BV-BRC's own `sequence_md5` as `provider_md5`.
- `record_kmer`: 6-mer counts on one strand; shorter k sum out of them. Not stored for eukaryotes.
- `profile_level`: the 500 bp / 2 / 8 / 32 kbp ladder as ZCWP bytes. Levels with zero windows aren't stored.
- The gene layer and the other derived layers, by the commands below.

## Running it

On this machine every command runs in the local Docker stack's `ingest` container (`hosting/local/README.md`); on the server, through `cat-deploy`
(`hosting/tencent/README.md`). `dotnet run --project SequencePlatform.Ingest -- <command>` works where dotnet is allowed.

```powershell
docker compose -f hosting/local/docker-compose.yaml run --rm ingest ingest-bvbrc --group viruses --limit 100
docker compose -f hosting/local/docker-compose.yaml run --rm ingest check
```

The connection string comes from `SEQUENCE_PLATFORM_DB`, else from the git-ignored `SequencePlatform.Ingest/appsettings.json`:

```json
{ "ConnectionStrings": { "SequencePlatform": "Host=localhost;Port=5433;Username=...;Password=...;Database=sequence_platform" } }
```

Only `migrate` creates the database and applies migrations. Every other command but `profile` stops with exit 1 while a migration is pending and says to run `migrate` first.

## After any ingest or deploy: `check`, then `catch-up`

- `check` is read-only: one line per derived layer, `ok` or `OWED` with a count; exit 3 when something is owed. A backfill's count is its pending list; a rebuild is owed when what it
  reads is newer than what it built; `cluster-genes` when gene rows are out of bucket order. It also says whether each gene finder starts here.
- `catch-up [--dry-run] [--contact EMAIL] [--parallel P] [--per-cell N --genome-draws N --fragment-draws N] [--new-species N] [--retry-ncbi] [--skip-chromosomes] [--relatives [--relatives-hours H]]`
  runs each owed step in dependency order as its own child process, counts again, stops when a command fails (a provider step that left items behind is reported and the run goes on),
  runs `verify-genes` after gene writes, and ends with `check`.

## Fetching genomes

- `migrate` creates the database if it's missing and applies `SequencePlatform.Core/Migrations/*.sql` in order, recorded in `schema_migration`; one run at a time.
- `ingest-bvbrc --group viruses|bacteria|archaea [--limit N] [--offset N] [--retry-failed]` takes the group's complete Reference (and, for cellular genomes, Representative) genomes.
  - `--per-species` widens the catalogue instead: one genome for each species not yet stored, Reference or Representative first, in a fixed random order. Viruses can't be listed whole, so each missing species is one request.
    Names with an apostrophe or brackets are asked for as a wildcard pattern and matched exactly (`BvBrcClient.SpeciesPattern`). Most names still "missing" belong to genomes already handled under a changed name.
    `--dry-run` (viruses) says which are new. Failed items are retried with `--retry-failed --group viruses-species`.
- `ingest-ncbi --taxon fungi|plants|animals --limit N [--max-bp B] [--parallel P] [--retry-failed] [--registered-only] [--dry-run]` is the eukaryote pilot: reference assemblies at chromosome level or better, one per family, up to
  2 Gbp by default. The FASTA streams through with no temp file.
  - A genome becomes one record (`kind = 'eukaryote'`) with summed nuclear dinucleotide counts and **no profile levels**: it has relatives and is on the map and in trees, but find-similar and localize can't score it. The same pass stores its chromosome levels and,
    if annotated, its gene layer. Organelles are left out; human assemblies are refused in code.
  - `--limit` and `--max-bp` decide what is picked, so resume with the same values. The pick draws again when NCBI's list grows, so retry failed genomes with `--registered-only`. A dropped stream marks the genome failed.
  - Size a run by bases: NCBI gave about 0.5 MB/s per connection.
- `load-taxonomy [--refresh] [--skip-gtdb]` fills `taxon` (NCBI's current lineage) and `gtdb_taxon`. A plain run fetches only new taxids, so run it after each ingest. The view `lineage_difference` shows where BV-BRC's stored lineage and NCBI's differ.
- `--contact you@example.org` adds an address to the User-Agent; recommended for large runs.

## Gene layers

Each pass writes the codon rows (`gene_profile_codon`), the residue rows (`gene_profile_residue`), the genes' names and the amino-acid 4-mers in one transaction per genome, and keeps no DNA or protein. New rows are appended, so
`cluster-genes` is owed afterwards. A stopped run resumes.

- `backfill-genes [--limit N] [--sample SEED] [--check-search N] [--parallel P]`: BV-BRC records without a layer, from BV-BRC's own coding sequences and PGfam numbers, after checking the genome's SHA-256. The codon pass took 5.4 h for 43,727 genomes.
- `backfill-genes-ncbi [--limit N] [--accession A] [--dry-run] [--check-search N] [--recheck]`: annotated NCBI eukaryotes, from the CDS file alone (no genome). Per gene the longest isoform; partial, pseudo and `exception` sequences are left out. Genetic codes 1 and 12 only; others stay pending.
  An assembly without annotation gets `no_cds` and is skipped until `--recheck`.
- `backfill-genes-predicted [--limit N] [--sample SEED] [--parallel P] [--again] [--dry-run]`: public BV-BRC records nobody annotated (`no_cds`; a cellular record only when its whole genome is unannotated, so run `backfill-genes` first). `GeneFinders.Default` picks the tool: our ORF rule for its RNA virus families up to
  100,000 bases, Prodigal 2.6.3 for other viruses, bacteria, archaea and plasmids, nothing for eukaryotes.
  - The genome is downloaded again and must match. The layer gets source `predicted`, its `finder`, 4-mers under status `predicted` and no family. With no gene found the status is `no_prediction`.
  - Prodigal is in the `ingest` image; elsewhere set `PRODIGAL_COMMAND`. Where it doesn't start, `catch-up` skips the pass.
  - `--again` rewrites the ORF rule's layers after a change of that rule; `--dry-run` compares counts. Default `--limit` 100.
  - *Undo:* delete the record's gene rows and `gene_name` row, and set its k-mer status back to `no_cds`.
- `backfill-genes-relatives [--limit N] [--hours H] [--accession A] [--dry-run] [--retry] [--max-mbp N] [--threads N] [--contact EMAIL]`: unannotated NCBI eukaryotes, placed by miniprot 0.18 from the proteins of up to two annotated genomes of their **genus** (`RelativesGeneFinder`; about 121 of 469 have one; why only
  the genus: `results/README.md` §2.15). Smallest first, one at a time.
  - The genome goes to a temporary file (miniprot can't read a pipe), is checked against the record and deleted; leftovers are swept at the next start. A layer is stored only if at least 0.7 placements per protein of a relative survive.
  - Outcomes in `gene_relatives_pass`: `done`, `poor_relative`, `no_relative`, `too_large` (over `--max-mbp`, default 450, which fits a 3 GB job), `mismatch`, `unsupported`, `failed`. `--retry` offers only `too_large` and `failed` again. A download error writes nothing, so the genome stays owed.
  - No 4-mers are stored and the record keeps `no_cds`, so `--recheck` still finds a later annotation, which then replaces the layer.
  - Not in a plain `catch-up` (it takes hours): `catch-up --relatives`, or `cat-deploy job start gene-relatives` on the server (one core, 3 GB). Elsewhere set `MINIPROT_COMMAND`. Run `verify-genes` and `cluster-genes` afterwards.
  - *Undo:* delete the record's `gene_name` row, gene rows and `gene_relatives_pass` row.
- `backfill-gene-names [--provider bvbrc|ncbi] [--kind K] [--limit N]`: names for genes stored before the passes kept them, matched by where the gene lies.
- `backfill-residue [--retry] [--limit N] [--sample SEED] [--parallel P]`, `backfill-residue-ncbi [--retry] [--limit N] [--accession A] [--dry-run]`: residue rows for records stored before migration 0030. The rebuilt genes must equal the stored codon genes in their order, else only the outcome is written (`gene_residue_pass`).
- `convert-residue-mixed [--parallel P] [--limit N]`: rewrites the earlier all-4-bit residue rows as the mixed layout, without a download.
- `verify-genes` checks every gene row against its SHA-256 (exit 2 on a mismatch). Protein search doesn't hash what it reads, so run this after a restore or disk problem, or before a measurement that must trust the layer.
- `cluster-genes` rewrites both gene tables in bucket order (a protein search's read takes 17–18% less). It holds an exclusive lock (341 s and 552 s locally) and needs free disk of about the table's size. Order changes no result.

## Other backfills

- `backfill-kmers [--limit N] [--sample SEED]`: 6-mer counts for records stored before migration 0013.
- `backfill-chromosomes [--limit N] [--accession A] [--parallel P]`: chromosome levels for eukaryotes stored before migration 0022: every nuclear sequence of at least 100 kbp at 500 bp and 32 kbp, only for drawing one chromosome at a time. About 77 GB of downloads for 587 genomes.
- `convert-levels-half`: stored levels from float32 to float16 (ZCWP version 2), then `build-origins`. Rebuild the null and the graph and `VACUUM FULL profile_level` afterwards. On disk it saves almost nothing.

## Rebuilds from what is stored

- `build-origins`: circular bacterial chromosomes ≥ 500 kbp with a clear GC skew, laid out from their replication origin (`1-origin` levels at 2, 8 and 32 kbp). Rerun the null and the graph afterwards.
- `build-null [--per-cell N] [--genome-draws N] [--fragment-draws N] [--pool N] [--seed S] [--csv PATH]`: best-alignment scores between unrelated records, scored as find-similar and localization score them. Defaults (50,000 per cell, 40 M and 20 M draws) take about 32 min locally. **They thrash the 8 GB server**, which uses
  `--per-cell 10000 --genome-draws 4000000 --fragment-draws 2000000` through `NULL_SIZES`.
- `build-neighbours [--ratio R]`: each record's top 20 in other assemblies, which `search-similar` uses to re-order its top 100. Hits missing from it are searched live.
- `build-protein-null [--layer codon|residue [--shifted]] [--per-bucket N] [--seed S]`: p and E for protein hits, from real proteins of 26 length buckets (default 30 each) scored against genes of other families; the proteins are fetched and not stored. Versions 6 (codon), 7 (residue) and 8 (residue with shifts, what residue-layer
  searches report; about 108 min on 6 threads). It replaces the whole version. Most homologs outscore every sampled pair, so their E is a bound near 1 / N.

## Queries and output

- `stats`; `list [--kind K] [--rank R --taxon T] [--min-length N] [--max-length N] [--provider P] [--name S] [--limit 1–1000] [--after ID]` pages the catalogue by id. `list`'s filters work in the two searches too.
- `search-similar --fasta X | --profile X.zcwp [--ratio 0.25–1] [--top N]`: records of length [r·L, L/r], the better of both strands. Identical sequences come first. `log10 E` with `<=` is an upper bound. Very different lengths aren't compared, because the score would then measure containment. A query whose candidates keep fewer than 8 windows
  (under about 8 kbp) gets a warning: its ranking mostly reflects GC. `strand*` marks a score from an origin-rotated form.
- `localize --fasta X | --profile X.zcwp [--record ID] [--top N]`: where a fragment comes from, to about 500 bp. At least 4 kbp over the catalogue (weak signal under 8 kbp), any length with `--record`. A fragment across a circular record's origin isn't found.
- `profile --fasta X --out X.zcwp` writes the query profile and its reverse strand `X.rc.zcwp` without the database.

## Users and experiments

- `add-user NAME [--admin]` prints the API key once; only its SHA-256 is stored. `rotate-key NAME` gives a new key and stops the old one; `disable-user NAME` revokes it (uploads stay); `set-admin NAME true|false` lets a user queue experiment reruns.
- `seed-experiment-queries NAME` stores an experiment's outside queries as profiles (only `protein-homolog` has any, seed 20261105).
- `run-experiment NAME [--publish] [--out DIR]` reruns a database experiment (`gc-stratum`, `protein-homolog`, `e5-habitat`, `e2-phage-host`, `wrap-around`, `neighbour-ranking`).
- `publish-experiments [--explain-only]` publishes the registry `results/experiments.json`; `--explain-only` merges only the texts of the runs that scripts publish themselves.

## Behaviour

- **Polite:** requests are sequential, except with `--parallel`; 429 and 5xx are retried with backoff that honours `Retry-After`. NCBI's requests start at least 1 s apart. BV-BRC publishes no rate limit.
- **Resumable:** every listed genome gets a `crawl_item` row (`pending`, then `done`, `duplicate`, `too_large` or `failed`). One genome is one transaction, its `done` mark included. Failed items are retried only with `--retry-failed`.
- **De-duplicating:** a genome is skipped when every one of its sequences is stored already, recognised by accession or `provider_md5` before the download, else by `sequence_sha256` after it. The first copy wins and `crawl_item.duplicate_of` points at it. The assembly accession isn't a key, because a virus's segments share it.
- `too_large`: a record's 500 bp level is over 1 MB (a chromosome above about 43 Mbp) and isn't stored; there is no object storage (D4). It doesn't occur for viruses or bacteria.
- **Segmented viruses:** BV-BRC lists each segment as its own genome, so each is its own record.
- FASTA comes from the BV-BRC API; its FTP host isn't reachable from every network.

Platform tests: `dotnet test SequencePlatform.Tests`.
