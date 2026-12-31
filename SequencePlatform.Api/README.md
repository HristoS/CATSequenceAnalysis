# SequencePlatform.Api

The platform's HTTP API and web UI: the catalogue, uploads, find-similar, localize and protein search as asynchronous jobs, and the map and trees of organisms.
A worker runs the jobs, in this process by default and in its own under Compose. Measurements are in `results/README.md` (§2 genes, §3 the system, §4 organisms); UI rules in [UI-LAYOUT.md](UI-LAYOUT.md).

**It stores no DNA.** Uploads and queries are profiled and discarded. `NoDnaTests` checks this on Kestrel: a genome with a planted 1 kbp marker goes through upload, both searches and rejected bodies, and afterwards no column, log entry or
temp file holds any 24 bp piece of it on either strand; a marked protein is gone once its search has run.

## Run it

On this machine the platform runs in Docker (`hosting/local/README.md`), with no dotnet process on the host. Where dotnet is allowed:

1. `dotnet run --project SequencePlatform.Ingest -- migrate`, then `-- add-user alice`, which prints the key once.
2. Give the API the connection string: user secrets (`ConnectionStrings:SequencePlatform`), the variable `ConnectionStrings__SequencePlatform`, or `SEQUENCE_PLATFORM_DB`; the first found wins.
3. `dotnet run --project SequencePlatform.Api` listens on http://localhost:5080. The OpenAPI document is at `/openapi/v1.json` (Development only).

Every request except `/health` and `/alive` needs `Authorization: Bearer <key>`. Hosted, Caddy holds the TLS in front of Kestrel, and the API connects as the least-privilege role `sequence_app` (migration 0021). The API tests connect as it too, so a missing grant fails a test.

**Publishing for the server** uses the AppHost, which writes Docker Compose with its own empty `postgres:17`:

```
dotnet run --project SequencePlatform.AppHost --no-launch-profile -- --operation publish --step deploy --output-path deploy/compose
```

`--step publish` only writes the files; leaving `--step` out runs the whole pipeline, **teardown included**. The output is git-ignored because its `.env` holds a password. Exactly one search worker: at startup it requeues every running job as its own. On Windows use `http://127.0.0.1:5080`, since
`localhost` tries IPv6 first and loses 2 s a request.

## The web UI

Served from `wwwroot/`: React 18.3.1 and htm, no build step and no Node. `vendor/` holds the pinned files and each page is an ES module in `app/`. Keep React at 18: version 19 has no UMD builds. The Content-Security-Policy is `default-src 'self'`. The key stays in the tab's `sessionStorage`; static files are served
before authentication because they hold no data.

## Visibility

Downloaded records are public. An upload is visible only to its owner: to anyone else it is a 404 everywhere and never a search candidate. The neighbour graph and the score null are built from public records only.

## Endpoints

| Method | Route | |
|---|---|---|
| GET | `/api/sequences` | Keyset pages (`after`, `limit` ≤ 1000); filters `kind` (or `prokaryote`), `rank` + `taxon`, `minLength`, `maxLength`, `provider`, `name`. Searches take the same filters |
| GET | `/api/sequences/facets` | Filter choices with record counts over what the caller can see |
| GET | `/api/sequences/{id}` | Metadata, provider / NCBI / GTDB lineage, annotations, stored levels, provenance, `originBp` when it has `1-origin` levels |
| GET | `/api/sequences/{id}/profile?windowSize=&origin=` | One level as ZCWP bytes, 500 / 2000 / 8000 / 32000; `origin=true` from the replication origin (2000 bp and up) |
| POST | `/api/sequences` | Upload; see Uploads |
| POST | `/api/sequences/{id}/genes` | Your FASTA upload's gene layer from a GenBank file: the record whose bases have the upload's SHA-256 gives the genes, none is a 400. Replaces the layer it had |
| POST | `/api/searches/similar` | One FASTA record or a ZCWP query; filters, `ratio` (0.25–1, default 0.5), `top` (1–1000, default 50), `lengthBp` for a profile. 202 + `Location` |
| POST | `/api/searches/localize` | The same for a fragment: ≥ 4 kbp over the catalogue, any length with `record`; `top` 1–100 (default 20) |
| POST | `/api/searches/protein` | One protein ≥ 50 aa, FASTA or bare letters; filters, `code` (11, default, or 4), `top` (1–1000, default 50) |
| GET | `/api/searches/{id}` | Status (Queued, Running, Done, Failed, Expired), parameters, summary, and one page of one list: `list` = Ranked / Identical / NotComparable, `after`, `limit` |
| GET | `/api/searches/{id}/query` | A protein search's query as the windows it was compared with, never the letters |
| DELETE | `/api/searches/{id}` | Drop the query profile and results now; the search stays as Expired with its summary |
| GET | `/api/sequences/{id}/relatives?k=` | The `k` (1–100, default 10) nearest genomes in its group. Always read `signature`: amino-acid CVTree, "suggested" when the query's genes were predicted, or log ρ\*. 400 for a plasmid or a profile-only upload |
| GET | `/api/sequences/{id}/signature?view=` | `zcurve` (default, 16 coefficients) or `karlin` (log ρ\* and ρ\*) |
| GET | `/api/sequences/{id}/host-guess` | An uploaded virus's likely host genera, from 6-mer frequencies |
| GET | `/api/sequences/{id}/genes` | Stored genes of 50 aa and up in order of sequence and start: strand, length, family, product, `sequence` (index into `sequences`), and `meanWindow`. `nameSource` is `bvbrc`, `ncbi`, `upload` or `predicted`; for predicted layers `finder`, `finderVersion` and, for `miniprot-relatives`, the `relatives` used |
| GET | `/api/gene-finders` | The tools that read genes of a record nobody annotated: `name` (what `finder=` takes), `label`, `version`, `kinds`, `maxBases`, `available`, `choice`, `description`, `fromBases` (false for `miniprot-relatives`, which `finder=` refuses) |
| GET | `/api/sequences/{id}/genes/path?origin=&sequence=` | The Z-curve path from the genes alone, reverse-strand genes flipped, intergenic DNA left out. `sequence=N` draws one of a eukaryote's sequences; they are never joined |
| GET | `/api/sequences/{id}/genes/{index}` | One gene's windows: mean, trend and curvature of x, y, z over codon positions 1 and 2 |
| GET | `/api/sequences/{id}/genes/{index}/matches?in=&top=` | Its best matches among record `in`'s genes by the gene score, the first flagged `reciprocal` when it is a reciprocal best hit. For genes without families |
| GET | `/api/sequences/{id}/genes/pairs?in=` | Every reciprocal best pair between two records' genes. Refused past 200 million gene × gene (large plants) |
| GET | `/api/sequences/{id}/genes/{index}/neighbours?relatives=&top=` | Its best match in each of the record's nearest genomes (`relatives` 3–25, default 10; `top` 1–20, default 5). Nothing is stored, and no name is copied onto the queried gene |
| GET | `/api/sequences/{id}/chromosomes`, `/{index}/profile?windowSize=` | A eukaryote's sequences of at least 100 kbp, and one of their 500 bp or 32 kbp levels as ZCWP |
| GET | `/api/sequences/{id}/findings` | What the published experiments say about the record |
| GET | `/api/null`, `/api/null/cell` | The score null: every cell with its size and percentiles, and one cell's curve |
| GET | `/api/trees?ids=` or `?rank=&taxon=` | A UPGMA (default) or `method=nj` tree of 3–500 genomes, by CVTree when every leaf has a vector, else by dinucleotide signature (`signature` says which). Leaves with predicted genes are listed in `suggested` |
| GET | `/api/landscape?group=` | The public catalogue on PC1–PC3 of the signature: `cellular` (default), `viral`, `eukaryotic` (one genome per species), or `all` |
| GET | `/api/experiments`, `/{name}` | The published experiments; one with a page of its findings (`kind`, `order`, `offset`, `limit` ≤ 1000) |
| GET | `/api/experiments/{name}/files/{file}?origin=` | One result table as CSV, from the `article` run (default) or the `server` run |
| GET, POST | `/api/experiments/{name}/runs` | Its latest 10 reruns and whether you may queue one; POST (admins) queues one: 404 if it doesn't rerun from the database, 409 while one is queued or running |
| GET | `/api/experiments/jobs/{id}` | One rerun's status and, when done, its `runHref` |
| GET | `/health`, `/alive` | Open without a key |

Example requests: [Sequences.http](Sequences.http), [Searches.http](Searches.http).

## Uploads

The body is the file itself and the metadata goes in the query string (`kind` required; `name`, `taxid`, `dataClass`, default `restricted`). Never multipart: `IFormFile` buffers anything over 64 KB to a temp file. A body is capped at 32 MiB (413), which holds the largest known prokaryote as FASTA. The answer is 201 with the new records.

- **`text/x-fasta`**, any number of records, profiled as they stream. A virus, bacterium, archaeon or plasmid gets genes read from its bases by the tool `GeneFinders` picks: Prodigal, or the ORF rule when `taxid` puts it in one of that rule's RNA virus families.
  - `predict=false` leaves genes out. `finder=prodigal|orf-rule` chooses the tool, held to the kinds and length it reads (else 400). `predict=true` refuses the upload when genes can't be read (503 where the tool isn't installed). Without either, an upload that can't be predicted is stored without genes and `predicted.problem` says why.
  - The layer's 4-mers are read only as the Suggested CVTree query vector, so curated relatives and trees don't change.
- **`application/x-genbank`**, plain or gzip, any number of records: each record's CDS features become its gene layer. A file without CDS features is stored without genes. About 2.5 bytes a base, so gzip a genome over about 13 Mbp.
- **`application/x-zcwp`**: a 500 bp profile, with `lengthBp` and `recordId`. The server can't know its sequence, so it has no hash and no relatives.

## Searches

POST checks what it can at once, profiles the query and answers 202 with the job's address. The DNA lives only for that request; the job keeps the fine profile and SHA-256 of both strands. A ZCWP query has no hash, so it finds no Identical records, and without a reverse strand it is searched forward only. Another user's search is a 404. After 30 days
(D7) a search is Expired and keeps its parameters, the query's length and hash, and the summary.

**Protein search** compares the Z-curve windows the protein's gene would have (synonymous codons weighted equally) with the stored genes of the matching records. From 500 aa a query has windows of 333 positions and meets the genes of 500 aa and up; a query of 50–499 aa has 5 equal windows and meets genes within 10% of its length.

- `ProteinSearch:Layer` picks the layer: `Codon` (default, and the server's; null version 6) or `Residue` (the local stack's). Any other value stops the API at startup. A job keeps the layer it was queued with. Switch only once the residue rows, their nulls (`build-protein-null --layer residue`, with and without `--shifted`) and `verify-genes` are done; until then hits carry
  no p or E.
- On the residue layer the best 200 genes are scored again with the query's windows free to slide (`ShiftedGeneScore`). That needs the letters, so the job holds them in `search_run.query_protein` **only until the search has run**; the statement that ends it deletes them, and the worker clears any older than `SearchWorker:KeepProteinFor` (6 h; such a search then runs without shifts).
  A `pg_dump` taken while a search waits holds its protein.
- A hit is one gene: record, `geneStartBp` (0-based), `geneEndBp` (exclusive, stop codon included), `strand`, `familyId` and its `product`, and the gene's own name.
- `log10E` is how many genes of other families would score this high in a search of this size. `pKind` Bound (shown "< E") means fewer than 10 null pairs did, so E is an upper bound: most homologs end there, near 0.03, while unrelated genes get E in the tens or hundreds.

## The worker

`SearchWorker` runs queued searches one at a time, since each uses every core. PostgreSQL is the queue: it wakes on `search_queued` and polls every 30 s. **It assumes it is the only worker**: at startup a `Running` job is requeued, and after three claims failed. Every 10 minutes it applies the expiry and reloads the nulls and neighbour graphs; cached profiles are refreshed before
every search.

Settings in `SearchWorker`: `Enabled`, `PollInterval`, `StuckAfter`, `MaintenanceInterval`, `KeepProteinFor`, `CacheLocalization` (false by default and on the server: levels stream from the database; true locally: 0.8 GB in memory and faster). Protein search always streams its gene rows, so it holds the worker for seconds and other searches queue behind it.

## Relatives, trees and the map

Answered at once from `SignatureIndex`, an in-memory table holding one record per genome (the largest chromosome; every virus record); plasmids are left out.

- **Relatives and trees** use amino-acid CVTree (4-mers hashed to 8,192 dimensions, 16-bit) for bacteria, archaea and viruses with a gene layer, and log ρ\* for everything else. The vectors (about 44,000, 0.72 GB) are built in the background after startup, about 2 min locally; until then everything uses log ρ\*. The other processes don't build them (`SignatureIndex__Warm=false`).
- **Signature views and the map** use log ρ\*, which is also the complete second-order Z-curve: the two views are a rotation of one vector, so there is one map. Two axes keep phyla apart but not genera; use relatives for that.
- The map is built on first request from public records and kept until the record count or highest id changes, so restart the API after `load-taxonomy` alone.

## Experiments

`scripts/platform-checks/p9_*.cs` compute offline and, with `--publish`, write their run and findings here; `publish-experiments` in the Ingest publishes the articles' runs. A publish replaces the previous run of the same name.

An experiment that needs only the database (`SequencePlatform.Experiments`) can be rerun by an admin. `ExperimentWorker` runs one at a time, only while no search is pending, and publishes it as the `server` run beside the article's. Row-level security keeps `sequence_app` off article runs.

## End-to-end scenario

[Scenario.http](Scenario.http) goes from an empty database to answers with the bundled genomes: upload, list, find similar, poll, localize a planted gene, delete.

1. `powershell -ExecutionPolicy Bypass -File scripts\platform-checks\e2e_scenario.ps1 prepare` writes the bodies into `SequencePlatform.Api/scenario/` (git-ignored): 29 viral genomes, SARS-CoV-2 alone, its S gene, and *E. coli* K-12 with that gene inserted at 2,000,000.
2. Migrate a database that doesn't exist yet, add a user, and start the API on it.
3. Send the requests in order, or run `e2e_scenario.ps1 run http://localhost:5080 KEY_FILE`, which checks every answer. Expected: SARS-CoV-2 finds itself (1.000), then MERS (0.879), HCoV-229E (0.877) and HCoV-OC43 (0.851); the S gene is placed at offset 2,000,000 with score 1.000. A fresh database has no null or graph, so hits carry no p or E.
