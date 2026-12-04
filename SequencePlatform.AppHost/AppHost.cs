using Aspire.Hosting.Docker.Resources.ComposeNodes;
using Aspire.Hosting.Docker.Resources.ServiceNodes;
using Projects;

// The platform as a set of services (P6), for the server only: the publish operation writes them as Docker Compose with its own empty
// postgres:17 (hosting/tencent). Locally the platform runs from hosting/local/docker-compose.yaml; the run-mode branch that pointed these
// services at the local database was removed on 2026-12-04, unused since the local stack moved into Docker (2026-11-25).
var builder = DistributedApplication.CreateBuilder(args);

// No dashboard container: it would publish a port beyond this machine, and `docker compose logs` covers a local run.
builder.AddDockerComposeEnvironment("compose").WithDashboard(false);

var server = builder.AddPostgres("postgres").WithImageTag("17").WithDataVolume()
    .PublishAsDockerComposeService((_, service) => service.Healthcheck = new Healthcheck
    {
        // Over TCP: the image's temporary server during first-time setup listens on a socket only, and migrate must not reach that one.
        Test = ["CMD-SHELL", "pg_isready -h 127.0.0.1 -U postgres"],
        Interval = "2s",
        Timeout = "3s",
        Retries = 30,
        StartPeriod = "2s",
    });

var database = server.AddDatabase("SequencePlatform", "sequence_platform");

// The API and the worker connect as sequence_app (migration 0021: reads everything, writes only uploads and search jobs), never as the
// owner (S6.4). migrate, as the owner, gives that role a login with a generated password (persisted with the deployment's other secrets;
// letters and digits only, so it needs no quoting in a connection string).
var appPassword = builder.AddParameter("sequence-app-password", new GenerateParameterDefault { MinLength = 32, Special = false }, secret: true, persist: true);
// The role's name as Database.AppRole spells it (the AppHost doesn't reference the Core library).
const string appRole = "sequence_app";
var appDatabase = builder.AddConnectionString("SequencePlatformApp", ReferenceExpression.Create(
    $"Host={server.Resource.PrimaryEndpoint.Property(EndpointProperty.Host)};Port={server.Resource.PrimaryEndpoint.Property(EndpointProperty.Port)};" +
    $"Username={appRole};Password={appPassword.Resource};Database=sequence_platform"));

var migrate = builder.AddProject<SequencePlatform_Ingest>("migrate")
    .WithArgs("migrate")
    .WithEnvironment("SEQUENCE_PLATFORM_DB", database)
    .WaitFor(server)
    .WithEnvironment("SEQUENCE_APP_PASSWORD", appPassword)
    .PublishAsDockerComposeService((_, service) => service.DependsOn[server.Resource.Name] = new ServiceDependency { Condition = "service_healthy" });

// Localhost only: Caddy in front holds the TLS (hosting/tencent/Caddyfile).
builder.AddProject<SequencePlatform_Api>("api")
    .WithEnvironment("ConnectionStrings__SequencePlatform", appDatabase)
    .WaitForCompletion(migrate)
    .WithEnvironment("SearchWorker__Enabled", "false")
    // The http launch profile turns the experiment worker on for a lone local API; here the "experiments" process runs it.
    .WithEnvironment("ExperimentWorker__Enabled", "false")
    .WithExternalHttpEndpoints()
    .PublishAsDockerComposeService((_, service) => service.Ports = ["127.0.0.1:5080:${API_PORT}"]);

// The same project with the worker on and no port anyone calls. Exactly one: at startup it requeues every running job as its own.
// The server (8 GB) streams localization's levels; the local stack caches them (hosting/local/docker-compose.yaml).
builder.AddProject<SequencePlatform_Api>("worker", launchProfileName: null)
    .WithEnvironment("ConnectionStrings__SequencePlatform", appDatabase)
    .WaitForCompletion(migrate)
    .WithEnvironment("ASPNETCORE_URLS", "http://127.0.0.1:0")
    // Nobody asks this process for relatives, so it doesn't build the index's CVTree vectors (about 0.7 GB).
    .WithEnvironment("SignatureIndex__Warm", "false");

// A third process of the same project that only runs experiment reruns (migration 0024): an admin queues them on the experiments page, and
// each uses every core for minutes, so they run apart from searches and start only while no search is pending. Exactly one, like the worker.
builder.AddProject<SequencePlatform_Api>("experiments", launchProfileName: null)
    .WithEnvironment("ConnectionStrings__SequencePlatform", appDatabase)
    .WaitForCompletion(migrate)
    .WithEnvironment("ASPNETCORE_URLS", "http://127.0.0.1:0")
    .WithEnvironment("SignatureIndex__Warm", "false")
    .WithEnvironment("SearchWorker__Enabled", "false")
    .WithEnvironment("ExperimentWorker__Enabled", "true");

builder.Build().Run();
