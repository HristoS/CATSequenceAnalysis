using System.Text.Json.Serialization;
using Microsoft.AspNetCore.Authentication;
using Microsoft.AspNetCore.Authorization;
using Npgsql;
using SequencePlatform.Api;
using SequencePlatform.Core;
using SequencePlatform.Experiments;

// The platform's HTTP API (P4). Kestrel serves plain HTTP; hosted, it listens on localhost behind Caddy's TLS and connects to PostgreSQL
// as the least-privilege role sequence_app (S6.4, migration 0021). The connection string comes from ASP.NET configuration (user-secrets, or the
// ConnectionStrings__SequencePlatform variable), else SEQUENCE_PLATFORM_DB as the Ingest reads it. The API doesn't migrate;
// run the Ingest's migrate first.
var builder = WebApplication.CreateBuilder(args);
builder.AddServiceDefaults();

// Uploads stream, but a request still has an upper bound: 32 MiB holds the largest known prokaryote (~13.7 Mbp) as FASTA.
builder.WebHost.ConfigureKestrel(kestrel => kestrel.Limits.MaxRequestBodySize = 32 * 1024 * 1024);

builder.Services.AddSingleton(services =>
{
    var connectionString = services.GetRequiredService<IConfiguration>().GetConnectionString("SequencePlatform") ?? ConnectionString.Resolve();
    return NpgsqlDataSource.Create(Database.ConnectionSettings(connectionString).ConnectionString);
});

builder.Services.AddAuthentication(ApiKeyAuthentication.SchemeName)
    .AddScheme<AuthenticationSchemeOptions, ApiKeyAuthentication>(ApiKeyAuthentication.SchemeName, null);
builder.Services.AddAuthorization(options =>
{
    options.FallbackPolicy = new AuthorizationPolicyBuilder().RequireAuthenticatedUser().Build();
    options.AddPolicy(ExperimentEndpoints.AdminPolicy, policy => policy.RequireRole(ApiKeyAuthentication.AdminRole));
});

builder.Services.AddSingleton<SignatureIndex>();
builder.Services.AddSingleton<PhageHostIndex>();
builder.Services.AddSingleton(_ => ProdigalRunner.FromEnvironment());
builder.Services.AddSingleton<Landscape>();
builder.Services.Configure<SearchWorkerOptions>(builder.Configuration.GetSection("SearchWorker"));
builder.Services.AddOptions<ProteinSearchOptions>().Bind(builder.Configuration.GetSection("ProteinSearch"))
    .Validate(o => o.Layer is GeneLayer.Codon or GeneLayer.Residue, "ProteinSearch:Layer is Codon or Residue.").ValidateOnStart();
builder.Services.AddHostedService<SearchWorker>();
// The experiments that rerun from the database (migration 0024); the experiment worker runs them in its own process (the AppHost's "experiments").
foreach (var experiment in ExperimentRunner.All) builder.Services.AddSingleton(experiment);
builder.Services.Configure<ExperimentWorkerOptions>(builder.Configuration.GetSection("ExperimentWorker"));
builder.Services.AddHostedService<ExperimentWorker>();

// The map of everything is several MB of JSON. Plain HTTP only: behind a TLS proxy the request counts as HTTPS (forwarded headers), so the
// proxy compresses instead (hosting/tencent/Caddyfile, encode).
builder.Services.AddResponseCompression();
builder.Services.AddProblemDetails();
builder.Services.AddExceptionHandler<ApiExceptionHandler>();
builder.Services.AddOpenApi(options => options.AddDocumentTransformer<BearerSecurityTransformer>());
builder.Services.ConfigureHttpJsonOptions(options =>
{
    options.SerializerOptions.Converters.Add(new JsonStringEnumConverter());
    options.SerializerOptions.DefaultIgnoreCondition = JsonIgnoreCondition.WhenWritingNull;
    options.SerializerOptions.NumberHandling = JsonNumberHandling.Strict;
    options.SerializerOptions.AllowDuplicateProperties = false;
});

var app = builder.Build();
// Warm the relatives index without delaying startup; its CVTree vectors then build in the background (minutes, about 0.7 GB). The AppHost
// turns this off in the worker and experiment processes, which never answer relatives.
// The host guess's 6-mer table (about 120 MB) loads the same way.
if (app.Configuration.GetValue("SignatureIndex:Warm", true))
{
    _ = app.Services.GetRequiredService<SignatureIndex>().RefreshAsync();
    _ = app.Services.GetRequiredService<PhageHostIndex>().TableAsync();
}

app.UseExceptionHandler();
app.UseStatusCodePages();
app.UseResponseCompression();
app.UseDefaultFiles();
// The web UI, before authentication: it holds no data, and every call it makes carries the user's key. no-cache makes the browser
// revalidate each file by its ETag (a 304 when unchanged), so it never runs new modules against stale cached ones after an update.
app.UseStaticFiles(new StaticFileOptions { OnPrepareResponse = context => context.Context.Response.Headers.CacheControl = "no-cache" });
app.UseAuthentication();
app.UseAuthorization();

if (app.Environment.IsDevelopment()) app.MapOpenApi().AllowAnonymous();
app.MapDefaultEndpoints();
app.MapSequences();
app.MapSearches();
app.MapNull();
app.MapOrganisms();
app.MapGenes();
app.MapChromosomes();
app.MapExperiments();

app.Run();
