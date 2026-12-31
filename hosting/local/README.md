# The platform on this machine, in Docker

Since 2026-11-25 the local platform runs entirely in Docker containers: PostgreSQL 17, `migrate`, the API with the web UI, the search
worker, the experiment worker, and the Ingest for every command. The images are built inside Docker from the repository's
[`Dockerfile`](../../Dockerfile), so no dotnet process runs on the host to build or run the platform. The AppHost's run mode is no
longer used locally. Its publish mode still builds the server's stack ([`../tencent/README.md`](../tencent/README.md)).

| Service | Image | What it runs | Port |
|---|---|---|---|
| `postgres` | `postgres:17` | the catalogue, in the volume `sequence-platform-local_pgdata` | `127.0.0.1:5433` |
| `migrate` | `sequence-platform-ingest:local` | `migrate`, once per `up`; the others wait for it | none |
| `api` | `sequence-platform-api:local` | API and web UI | `127.0.0.1:5080` |
| `worker` | `sequence-platform-api:local` | the search worker (exactly one) | none |
| `experiments` | `sequence-platform-api:local` | the experiment worker (exactly one) | none |
| `ingest` | `sequence-platform-ingest:local` | any Ingest command, on demand (profile `tools`) | none |

The settings mirror `SequencePlatform.AppHost/AppHost.cs`. Change both together.

Both images hold Prodigal 2.6.3 (Ubuntu's `prodigal` package, GPL-3, a separate program the platform starts), which reads the genes of
uploads and records nobody annotated, and miniprot 0.18 (MIT, built from its v0.18 tag in the `Dockerfile`: the distribution has no package),
which `backfill-genes-relatives` uses to place the proteins of a genome's relatives on a genome nobody annotated. Since 2026-12-31 the AppHost
builds the server's images from the same `Dockerfile`, so a change to it reaches both.

## Why the database is in Docker too

The first plan kept the catalogue in the Windows PostgreSQL. From a container, Docker Desktop's forwarding to the host carries about
20 MB/s, against 68–366 MB/s natively. Protein search became 3.6–16× slower and streamed localization 1.7–5.8×, with the same hits.
Between containers, reads run at native speed: a 1.14 GB table read in 5.7 s against 6.0 s natively (`results/README.md` §2,
SearchBreakdown). From Windows into the container (port 5433) the same read takes 10.0 s (1.7×). That's the path for host tools such as
the platform tests and `scripts/platform-checks/`.

The Windows PostgreSQL keeps running for other projects' databases. Its `sequence_platform` is the stale pre-move copy (2026-11-25).

## Setup (once)

1. Copy [`.env.example`](.env.example) to `.env` (git-ignored) and set `POSTGRES_PASSWORD`, using letters and digits only.
2. Point host tools at the container: in the git-ignored `SequencePlatform.Ingest/appsettings.json`, use
   `Host=localhost;Port=5433;Username=postgres;Password=<the .env password>;Database=sequence_platform;Timeout=300;CommandTimeout=300`.
   The platform tests and the measurement scripts read that file, or `SEQUENCE_PLATFORM_DB`.

## Everyday use

From the repository root:

```powershell
$c = "hosting/local/docker-compose.yaml"
docker compose -f $c build                      # after a code change: both images, about 2 min from scratch
docker compose -f $c up -d                      # postgres, then migrate, then api, worker, experiments
Invoke-RestMethod http://127.0.0.1:5080/health  # Healthy
docker compose -f $c logs -f api worker         # logs
docker compose -f $c stop                       # stop everything; the database stays in its volume
docker compose -f $c run --rm ingest stats      # any Ingest command
docker compose -f $c run --rm ingest ingest-bvbrc --group viruses --per-species --limit 100
docker compose -f $c run --rm ingest add-user NAME            # prints the key once: keep it out of shared logs
```

- **Ingest in the container.** The repository is mounted read-only at the container's working directory, so repository-relative
  paths work as before (`results/experiments.json`, `--fasta data/genomes/...`). A command that writes files has to write under
  `/out`, which is `hosting/local/out/` here (git-ignored). For example `profile --fasta query.fna.gz --out /out/query.zcwp`.
  Downloads stay in the container's `/tmp` and go when it exits (`--rm`), on top of the Ingest's own deletes.
- **Overnight runbook.** [`scripts/platform-checks/overnight_catalogue.ps1`](../../scripts/platform-checks/overnight_catalogue.ps1)
  runs every step through the `ingest` container.
- **Experiment reruns** published from this stack record the container's OS (Linux) as their machine.

## Backups

The catalogue lives in a Docker volume inside Docker Desktop's disk image. Docker Desktop's "Clean / Purge data", "Reset to factory
defaults" or an uninstall deletes it. Take a dump to the Windows disk before such a step, and after a large ingest:

```powershell
$c = "hosting/local/docker-compose.yaml"
docker compose -f $c exec -T postgres pg_dump -U postgres -d sequence_platform --format custom -f /tmp/backup.dump
docker compose -f $c cp postgres:/tmp/backup.dump "$HOME\sequence-platform-backups\sequence_platform_$(Get-Date -Format yyyy-MM-dd).dump"
docker compose -f $c exec -T postgres rm /tmp/backup.dump
```

The dump is written inside the container and copied out, because Windows PowerShell 5.1 corrupts binary output redirected with `>`.

## What still runs on the host

The platform tests (`dotnet test SequencePlatform.Tests`, which start the API in process against a throwaway database on port 5433),
`SequenceAnaliseTests`, the `scripts/platform-checks/*.cs` measurements and Visual Studio. None of them is part of the running platform.
