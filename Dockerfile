# The platform's two images, built entirely inside Docker, for the local stack (hosting/local/docker-compose.yaml) and for the server, whose
# AppHost publish builds them from this file too (since 2026-12-31, hosting/tencent/README.md). `api` serves the API and also runs as the
# search worker and the experiment worker; `ingest` runs migrate and every Ingest command.

FROM mcr.microsoft.com/dotnet/sdk:10.0 AS build
WORKDIR /src
# Project files first, so the restore layer is reused while only sources change. nuget.config restricts restore to nuget.org.
COPY nuget.config ./
COPY SequenceAnalise/SequenceAnalise.csproj SequenceAnalise/
COPY SequencePlatform.Core/SequencePlatform.Core.csproj SequencePlatform.Core/
COPY SequencePlatform.Experiments/SequencePlatform.Experiments.csproj SequencePlatform.Experiments/
COPY SequencePlatform.ServiceDefaults/SequencePlatform.ServiceDefaults.csproj SequencePlatform.ServiceDefaults/
COPY SequencePlatform.Api/SequencePlatform.Api.csproj SequencePlatform.Api/
COPY SequencePlatform.Ingest/SequencePlatform.Ingest.csproj SequencePlatform.Ingest/
RUN dotnet restore SequencePlatform.Api/SequencePlatform.Api.csproj \
 && dotnet restore SequencePlatform.Ingest/SequencePlatform.Ingest.csproj
COPY SequenceAnalise/ SequenceAnalise/
COPY SequencePlatform.Core/ SequencePlatform.Core/
COPY SequencePlatform.Experiments/ SequencePlatform.Experiments/
COPY SequencePlatform.ServiceDefaults/ SequencePlatform.ServiceDefaults/
COPY SequencePlatform.Api/ SequencePlatform.Api/
COPY SequencePlatform.Ingest/ SequencePlatform.Ingest/
RUN dotnet publish SequencePlatform.Api/SequencePlatform.Api.csproj -c Release --no-restore -o /out/api \
 && dotnet publish SequencePlatform.Ingest/SequencePlatform.Ingest.csproj -c Release --no-restore -o /out/ingest

# Prodigal (GPL-3, a separate program the platform starts, SequencePlatform.Core/ProdigalRunner.cs) reads the genes of sequences nobody
# annotated: the API's FASTA uploads, and the Ingest's backfill-genes-predicted. Ubuntu's package is 2.6.3, the version measured.
FROM mcr.microsoft.com/dotnet/aspnet:10.0 AS runtime
RUN apt-get update && apt-get install -y --no-install-recommends prodigal && rm -rf /var/lib/apt/lists/*

FROM runtime AS api
WORKDIR /app
COPY --from=build /out/api .
USER $APP_UID
ENTRYPOINT ["dotnet", "/app/SequencePlatform.Api.dll"]

# Same base as the API, Prodigal included, so the two images share their layers. Commands run in /work, where the local compose file mounts
# the repository read-only, so paths such as results/experiments.json resolve as they do from the repository root. On the server only
# publish-experiments needs that, and mounts results/ at /work/results.
FROM runtime AS ingest
WORKDIR /app
COPY --from=build /out/ingest .
WORKDIR /work
USER $APP_UID
ENTRYPOINT ["dotnet", "/app/SequencePlatform.Ingest.dll"]
