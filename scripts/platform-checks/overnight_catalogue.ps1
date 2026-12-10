# Overnight catalogue run: adds what the local catalogue lacks and rebuilds what depends on it. Windows PowerShell 5.1.
# Run from the repository root:  powershell -ExecutionPolicy Bypass -File scripts\platform-checks\overnight_catalogue.ps1
# Since 2026-12-10 the order and the checks are the Ingest's own `catch-up` (SequencePlatform.Ingest/CatchUp.cs), the same one the
# server runs: opt-in ingest (new BV-BRC species, NCBI retries), then every owed layer in order, each counted again after it, ending
# with `check`. Every step resumes where it stopped, so a run cut short is picked up by running this again.
# It runs in the local Docker stack's ingest container (hosting/local/README.md), so no dotnet runs on the host; the image is rebuilt
# first. No --contact is passed, so no email address is sent to BV-BRC or NCBI. Logs go to .logs\overnight-<time>\ (git-ignored).
param(
    [int]$NewSpeciesPerGroup = 5000,
    [int]$Parallel = 4,
    [switch]$NoIngest,
    [switch]$SkipChromosomes,
    [switch]$DryRun
)

$ErrorActionPreference = "Continue"
$root = (Get-Location).Path
$logs = Join-Path $root (".logs\overnight-" + (Get-Date -Format "yyyy-MM-dd_HHmm"))
New-Item -ItemType Directory -Force $logs | Out-Null
$compose = Join-Path $root "hosting\local\docker-compose.yaml"

& docker compose -f $compose --profile tools build ingest *>&1 | Out-File (Join-Path $logs "00_build.log")
if ($LASTEXITCODE -ne 0) { "Build failed; see $logs\00_build.log."; exit 1 }

$arguments = @("catch-up", "--parallel", "$Parallel")
if (-not $NoIngest) { $arguments += @("--new-species", "$NewSpeciesPerGroup", "--retry-ncbi") }
if ($SkipChromosomes) { $arguments += "--skip-chromosomes" }
if ($DryRun) { $arguments += "--dry-run" }
& docker compose -f $compose run --rm -T ingest @arguments *>&1 | Tee-Object -FilePath (Join-Path $logs "catch-up.log")
"catch-up exit $LASTEXITCODE (0: nothing owed, 3: something still owed, 1: a step failed). Log: $logs\catch-up.log"
