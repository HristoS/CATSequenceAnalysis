using System.Diagnostics;
using System.Globalization;
using Npgsql;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>How catch-up runs its steps: what it passes to them, and which opt-in ingest steps it adds first.</summary>
    /// <param name="Relatives">Adds the opt-in step that gives unannotated eukaryotes genes from their relatives (backfill-genes-relatives), for at most <paramref name="RelativesHours"/>.</param>
    internal sealed record CatchUpOptions(string? Contact, int Parallel, int? NewSpeciesPerGroup, bool RetryNcbi, bool SkipChromosomes,
        string[] NullOptions, bool DryRun, bool Relatives = false, double RelativesHours = 8);

    /// <summary>
    /// check and catch-up: every layer derived from the stored records, in the order one depends on another. check counts what each
    /// step still owes, read-only; catch-up runs each owed step as its own Ingest command (a child process, so its memory goes when it
    /// ends), counts again after it, and goes on. Where a command has its own pending rule (the backfills), the count is that rule's
    /// list, so the two can't disagree. The others are read from the data: a rebuild is owed when rows it reads are newer than what it
    /// built, and cluster-genes when gene rows are out of bucket order. Nothing here writes to the database itself.
    /// </summary>
    internal sealed class CatchUp
    {
        private const int noLimit = 1_000_000;
        private readonly NpgsqlDataSource dataSource;
        private readonly CatchUpOptions options;
        private readonly GeneFinders finders;
        private readonly List<Step> steps;

        public CatchUp(NpgsqlDataSource dataSource, CatchUpOptions options, GeneFinders finders)
        {
            this.dataSource = dataSource;
            this.options = options;
            this.finders = finders;
            steps = Steps();
        }

        /// <summary>A step: what it counts, how to count what it owes (null: opt-in, never owed), and the commands that do it.</summary>
        /// <param name="Partial">Its command exits 1 or 2 when some items failed at the provider; catch-up then goes on.</param>
        /// <param name="MissingFinders">The gene finders the step needs that don't start here; it is skipped, and still owed, while there are any: it would download every owed genome for nothing.</param>
        private sealed record Step(string Name, string Unit, Func<Task<long>>? Owed, string[][] Commands, bool Partial, Func<IReadOnlyList<IGeneFinder>>? MissingFinders = null);

        private List<Step> Steps()
        {
            var parallel = options.Parallel.ToString();
            string[] WithContact(params string[] command) => options.Contact is null ? command : [.. command, "--contact", options.Contact];
            var list = new List<Step>();

            if (options.NewSpeciesPerGroup is { } perGroup)
                list.Add(new Step("ingest-bvbrc", "new species per group (opt-in)", null,
                    new[] { "viruses", "archaea", "bacteria" }.Select(g => WithContact("ingest-bvbrc", "--group", g, "--per-species", "--limit", perGroup.ToString())).ToArray(), true));
            if (options.RetryNcbi)
                list.Add(new Step("ingest-ncbi", "registered eukaryotes not stored (opt-in)", null,
                    new[] { "fungi", "plants", "animals" }.Select(t => WithContact("ingest-ncbi", "--taxon", t, "--registered-only", "--retry-failed",
                        "--limit", "1000", "--parallel", "2")).ToArray(), true));

            list.Add(new Step("genes-bvbrc", "BV-BRC genomes without a gene layer", async () =>
            {
                using var client = new BvBrcClient(null);
                return (await new GeneBackfill(dataSource, client).PendingGenomesAsync(noLimit, null)).Count;
            }, [WithContact("backfill-genes", "--limit", noLimit.ToString(), "--parallel", parallel)], true));
            list.Add(new Step("genes-ncbi", "eukaryotes without a gene layer", async () =>
            {
                using var client = new NcbiGenomeClient(null);
                return (await new NcbiGeneLayer(dataSource, client).PendingAsync(noLimit)).Count;
            }, [WithContact("backfill-genes-ncbi", "--limit", noLimit.ToString())], true));
            // After genes-bvbrc: only a record BV-BRC was asked about and annotates nothing on is owed a prediction.
            list.Add(new Step("genes-predicted", "BV-BRC genomes nobody annotated, owed a predicted gene layer", async () =>
            {
                using var client = new BvBrcClient(null);
                return (await new PredictedGeneBackfill(dataSource, client, finders).PendingGenomesAsync(noLimit, null)).Count;
            }, [WithContact("backfill-genes-predicted", "--limit", noLimit.ToString(), "--parallel", parallel)], true,
                MissingFinders: () => finders.UnavailableFor(PredictedGeneBackfill.Kinds)));
            // Opt-in: it takes hours, and a deploy's catch-up mustn't wait for it. After genes-ncbi, which is what finds that NCBI annotated nothing (no_cds).
            if (options.Relatives)
                list.Add(new Step("genes-relatives", "unannotated eukaryotes, to be given genes from their relatives (opt-in)", null,
                    [WithContact("backfill-genes-relatives", "--hours", options.RelativesHours.ToString(CultureInfo.InvariantCulture))], true,
                    MissingFinders: () => finders.Find(GeneFinder.MiniprotRelatives) is { IsAvailable: false } relatives ? [relatives] : []));
            // Records stored before migration 0030 have codon rows only; the gene passes above write both layers for anything new.
            list.Add(new Step("residue-bvbrc", "BV-BRC genomes with codon rows but no residue rows", async () =>
            {
                using var client = new BvBrcClient(null);
                return (await new ResidueBackfill(dataSource, client, retry: false).PendingGenomesAsync(noLimit, null)).Count;
            }, [WithContact("backfill-residue", "--limit", noLimit.ToString(), "--parallel", parallel)], true));
            list.Add(new Step("residue-ncbi", "eukaryotes with codon rows but no residue rows", async () =>
            {
                using var client = new NcbiGenomeClient(null);
                return (await new NcbiGeneLayer(dataSource, client).PendingResidueAsync(noLimit, null, retry: false)).Count;
            }, [WithContact("backfill-residue-ncbi", "--limit", noLimit.ToString())], true));
            // Residue rows written in the 4-bit layout (2026-12-16) become the mixed one from the codon rows, before anything reads them.
            list.Add(new Step("residue-mixed", "records with residue rows in the 4-bit layout", async () =>
                (await ResidueConversion.PendingAsync(dataSource)).Count, [["convert-residue-mixed", "--parallel", parallel]], false));
            list.Add(new Step("gene-names", "records with genes but no names", async () =>
            {
                var names = new GeneNameBackfill(dataSource);
                return (await names.PendingAsync(GenomeIngestor.Provider, null, noLimit)).Count + (await names.PendingAsync(NcbiIngestor.Provider, null, noLimit)).Count;
            }, [WithContact("backfill-gene-names")], true));
            list.Add(new Step("kmers", "BV-BRC genomes without 6-mer counts", async () =>
            {
                using var client = new BvBrcClient(null);
                return (await new KmerBackfill(dataSource, client).PendingGenomesAsync(noLimit, null)).Count;
            }, [WithContact("backfill-kmers", "--limit", noLimit.ToString())], true));
            // TaxonomyLoader's own list. One NCBI never answers stays owed, and is asked again next time.
            list.Add(new Step("taxonomy", "taxids without a lineage", async () => (await TaxonomyLoader.TaxidsToFetchAsync(dataSource, refresh: false)).Count,
                [WithContact("load-taxonomy")], false));
            // build-origins replaces every rotated row, so their created_at is when it last ran; a chromosome stored since then may be
            // a new candidate (OriginRotation.BuildAsync's own selection).
            list.Add(new Step("origins", "circular chromosomes stored since build-origins", () => CountAsync(
                "select count(*) from sequence_record r where r.kind = 'bacterium' and r.length_bp >= $1 " +
                "and r.annotations->'contig'->>'topology' = 'circular' " +
                "and r.created_at > coalesce((select min(created_at) from profile_level where method = $2 and method_version = $3), '-infinity')",
                OriginRotation.MinLengthBp, RecordStore.Method, OriginRotation.RotatedVersion(RecordStore.MethodVersion)),
                [["build-origins"]], false));
            // cluster-genes writes the table in bucket order; rows appended since are out of it (2.4 s over 991,234 rows locally).
            list.Add(new Step("cluster-genes", "gene rows out of bucket order", () => CountAsync(
                string.Join(" + ", GeneProfiles.Tables.Select(t =>
                    $"(select count(*) from (select bucket < lag(bucket) over (order by ctid) as back from {t}) x where back)")).Insert(0, "select ")),
                [["cluster-genes"]], false));
            // The nulls read public records only, so an upload's rows owe nothing. Ends in a where clause on t's columns.
            static string PublicRows(string table) =>
                $"{table} t join sequence_record r on r.id = t.sequence_id join sequence_source s on s.id = r.source_id where s.owner_id is null";
            list.Add(new Step("protein-null", "gene layers newer than the protein null", () => CountAsync(
                "select case when (select count(*) from protein_score_null where method_version = $1) < $2 " +
                $"  then (select count(*) from {PublicRows("protein_kmer")} and t.status = $3) " +
                $"  else (select count(*) from {PublicRows("protein_kmer")} and t.status = $3 " +
                "    and t.checked_at > (select min(built_at) from protein_score_null where method_version = $1)) end",
                ProteinScoreNull.MethodVersion, (long)GeneProfiles.MaxBucket + 1, ProteinKmers.Done),
                [WithContact("build-protein-null")], false));
            // The residue layer's two nulls (method version 7, and 8 for the shifted scores its searches report), owed once residue rows exist:
            // all of them while one isn't built, then the records whose gene layer or residue pass is newer than it.
            Step ResidueNull(string name, string unit, bool shifted, params string[] command) => new(name, unit, () => CountAsync(
                $"select case when not exists (select 1 from {PublicRows(GeneProfiles.ResidueTable)}) then 0 " +
                "  when (select count(*) from protein_score_null where method_version = $1) < $2 " +
                $"  then (select count(*) from {PublicRows(GeneProfiles.ResidueTable)} and t.bucket = 0) " +
                $"  else (select count(*) from {PublicRows("protein_kmer")} and t.status = $3 " +
                "    and t.checked_at > (select min(built_at) from protein_score_null where method_version = $1)) " +
                $"  + (select count(*) from {PublicRows("gene_residue_pass")} and t.status = $4 " +
                "    and t.checked_at > (select min(built_at) from protein_score_null where method_version = $1)) end",
                ProteinScoreNull.MethodVersionOf(GeneLayer.Residue, shifted), (long)GeneProfiles.MaxBucket + 1, ProteinKmers.Done, GeneResiduePass.Done),
                [WithContact(command)], false);
            list.Add(ResidueNull("protein-null-residue", "residue gene layers newer than their protein null", false, "build-protein-null", "--layer", "residue"));
            list.Add(ResidueNull("protein-null-shifted", "residue gene layers newer than the null of shifted scores", true, "build-protein-null", "--layer", "residue", "--shifted"));
            list.Add(new Step("score-null", "records or origin levels newer than the score null", () => CountAsync(
                "with built as (select min(built_at) as at from score_null) " +
                "select (select count(*) from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null " +
                "  and exists (select 1 from profile_level p where p.sequence_id = r.id and p.method = $1 and p.method_version = $2) " +
                "  and (built.at is null or r.created_at > built.at)) " +
                "+ (select count(distinct sequence_id) from profile_level where method = $1 and method_version = $3 and created_at > built.at) " +
                "from built",
                RecordStore.Method, RecordStore.MethodVersion, OriginRotation.RotatedVersion(RecordStore.MethodVersion)),
                [["build-null", .. options.NullOptions]], false));
            list.Add(new Step("neighbours", "records without a neighbour list, or origin levels newer than it", () => CountAsync(
                "with built as (select min(built_at) as at from neighbour_list) " +
                "select (select count(*) from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null " +
                "  and exists (select 1 from profile_level p where p.sequence_id = r.id and p.method = $1 and p.method_version = $2) " +
                "  and not exists (select 1 from neighbour_list l where l.sequence_id = r.id)) " +
                "+ (select count(distinct sequence_id) from profile_level where method = $1 and method_version = $3 and created_at > built.at) " +
                "from built",
                RecordStore.Method, RecordStore.MethodVersion, OriginRotation.RotatedVersion(RecordStore.MethodVersion)),
                [["build-neighbours"]], false));
            if (!options.SkipChromosomes)
                list.Add(new Step("chromosomes", "eukaryotes without chromosome levels", async () =>
                {
                    using var client = new NcbiGenomeClient(null);
                    return (await new ChromosomeBackfill(dataSource, client).PendingAsync(noLimit)).Count;
                }, [WithContact("backfill-chromosomes", "--limit", noLimit.ToString(), "--parallel", parallel)], true));
            return list;
        }

        private async Task<long> CountAsync(string sql, params object[] parameters)
        {
            await using var command = dataSource.CreateCommand(sql);
            foreach (var parameter in parameters) command.Parameters.AddWithValue(parameter);
            return Convert.ToInt64(await command.ExecuteScalarAsync());
        }

        /// <summary>The steps in the order catch-up runs them.</summary>
        public IReadOnlyList<string> StepNames => steps.Select(s => s.Name).ToList();

        /// <summary>What each step owes now (opt-in steps left out), in order.</summary>
        public async Task<List<(string Name, string Unit, long Owed)>> CountAllAsync()
        {
            var counts = new List<(string, string, long)>();
            foreach (var step in steps.Where(s => s.Owed is not null)) counts.Add((step.Name, step.Unit, await step.Owed!()));
            return counts;
        }

        /// <summary>check: one line per step with what it owes. Exit 0 when nothing is owed, 3 otherwise.</summary>
        public async Task<int> CheckAsync()
        {
            long owedSteps = 0;
            Console.WriteLine($"{"step",-14} {"state",-5} {"count",10}  what");
            foreach (var (name, unit, owed) in await CountAllAsync())
            {
                if (owed > 0) owedSteps++;
                Console.WriteLine($"{name,-14} {(owed > 0 ? "OWED" : "ok"),-5} {owed,10:N0}  {unit}");
            }
            await PrintContextAsync();
            Console.WriteLine(owedSteps == 0 ? "Nothing owed." : $"{owedSteps} step(s) owed: run catch-up (catch-up --dry-run lists the commands).");
            return owedSteps == 0 ? 0 : 3;
        }

        // Not steps: what a reader of check wants beside them, and what only the author decides (retrying NCBI, a P9 article run).
        private async Task PrintContextAsync()
        {
            Console.WriteLine();
            Console.WriteLine($"public records {await CountAsync("select count(*) from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null"):N0}, " +
                $"crawl items pending or failed {await CountAsync("select count(*) from crawl_item where status in ('pending', 'failed')"):N0} " +
                "(catch-up --retry-ncbi retries NCBI's), " +
                $"verify-genes runs after any gene write.");
            var missing = finders.UnavailableFor(PredictedGeneBackfill.Kinds);
            Console.WriteLine(missing.Count == 0
                ? "Every gene finder genes-predicted needs starts here."
                : string.Join(Environment.NewLine, missing.Select(f => $"{f.Label.ToUpperInvariant()} DOESN'T START HERE: catch-up skips genes-predicted ({f.HowToStart}).")));
            // Not a step: owed only to a person who asks (backfill-genes-relatives, or catch-up --relatives), since it takes hours.
            var relatives = finders.Find(GeneFinder.MiniprotRelatives);
            Console.WriteLine($"genes from relatives: {await RelativesBackfill.OwedAsync(dataSource):N0} unannotated eukaryotes owed (backfill-genes-relatives; " +
                (relatives is { IsAvailable: false } ? $"{relatives.Label} doesn't start here: {relatives.HowToStart})." : "not part of catch-up unless --relatives)."));
        }

        /// <summary>
        /// catch-up: each step in order, run only if it owes something (opt-in steps always), then counted again. A command that fails
        /// stops the run, since later steps read what it writes; a provider step that left items behind (exit 1 or 2) is reported and
        /// the run goes on, and so is a step whose gene finder doesn't start here. verify-genes runs last if any step wrote gene rows. Exit 0 when nothing is owed at the end, 3 otherwise.
        /// </summary>
        public async Task<int> RunAsync()
        {
            var total = Stopwatch.StartNew();
            var summary = new List<string>();
            bool genesWritten = false;
            foreach (var step in steps)
            {
                long before = step.Owed is null ? -1 : await step.Owed();
                if (before == 0)
                {
                    summary.Add($"{step.Name,-14} ok");
                    continue;
                }
                Console.WriteLine();
                Console.WriteLine($"== {step.Name}: {(before < 0 ? step.Unit : $"{before:N0} {step.Unit}")}");
                if (step.MissingFinders?.Invoke() is { Count: > 0 } missing)
                {
                    var names = string.Join(" and ", missing.Select(f => f.Label));
                    Console.WriteLine($"   skipped: {names} doesn't start here.");
                    summary.Add($"{step.Name,-14} SKIPPED{(before < 0 ? "" : $", {before:N0} still owed")}: {names} doesn't start here");
                    continue;
                }
                var watch = Stopwatch.StartNew();
                genesWritten |= step.Name is "genes-bvbrc" or "genes-ncbi" or "genes-predicted" or "genes-relatives" or "residue-bvbrc" or "residue-ncbi" or "residue-mixed"
                    or "cluster-genes" or "ingest-bvbrc" or "ingest-ncbi";
                foreach (var command in step.Commands)
                {
                    Console.WriteLine($"   $ {Shown(command)}");
                    if (options.DryRun) continue;
                    int code = await RunSelfAsync(command);
                    if (code == 0 || (step.Partial && code is 1 or 2))
                    {
                        if (code != 0) Console.WriteLine($"   exit {code}: some items failed at the provider; they stay owed.");
                        continue;
                    }
                    Console.WriteLine($"   exit {code}: stopping, because later steps read what this one writes.");
                    summary.Add($"{step.Name,-14} FAILED (exit {code})");
                    PrintSummary(summary, total);
                    return 1;
                }
                if (options.DryRun)
                {
                    summary.Add($"{step.Name,-14} would run");
                    continue;
                }
                long after =step.Owed is null ? 0 : await step.Owed();
                summary.Add($"{step.Name,-14} {(after == 0 ? "done" : $"{after:N0} still owed")}, {watch.Elapsed.TotalMinutes:F1} min");
                Console.WriteLine($"== {step.Name}: {(after == 0 ? "done" : $"{after:N0} still owed")} in {watch.Elapsed.TotalMinutes:F1} min");
            }
            if (genesWritten)
            {
                Console.WriteLine();
                Console.WriteLine($"== verify-genes: gene rows {(options.DryRun ? "would be" : "were")} written");
                Console.WriteLine("   $ verify-genes");
                int code = options.DryRun ? 0 : await RunSelfAsync(["verify-genes"]);
                summary.Add($"{"verify-genes",-14} {(options.DryRun ? "would run" : code == 0 ? "no mismatch" : $"exit {code}: see above")}");
                if (code != 0)
                {
                    PrintSummary(summary, total);
                    return 1;
                }
            }
            PrintSummary(summary, total);
            if (options.DryRun) return 0;
            Console.WriteLine();
            return await CheckAsync();
        }

        private static void PrintSummary(List<string> summary, Stopwatch total)
        {
            Console.WriteLine();
            Console.WriteLine($"catch-up summary ({total.Elapsed.TotalMinutes:F0} min):");
            foreach (var line in summary) Console.WriteLine("  " + line);
        }

        // The contact address goes to the providers, not into a log someone may paste.
        private static string Shown(string[] command)
        {
            int contact = Array.IndexOf(command, "--contact");
            return string.Join(' ', contact < 0 ? command : command.Select((a, i) => i == contact + 1 ? "<contact>" : a));
        }

        // The same Ingest, so a step is exactly the command a person would type; it inherits the connection settings and the console.
        private static async Task<int> RunSelfAsync(string[] command)
        {
            var host = Environment.ProcessPath ?? throw new InvalidOperationException("No process path to start the Ingest again.");
            var start = new ProcessStartInfo(host) { UseShellExecute = false };
            if (Path.GetFileNameWithoutExtension(host) == "dotnet") start.ArgumentList.Add(typeof(CatchUp).Assembly.Location);
            foreach (var argument in command) start.ArgumentList.Add(argument);
            using var process = Process.Start(start) ?? throw new InvalidOperationException($"Could not start {host}.");
            await process.WaitForExitAsync();
            return process.ExitCode;
        }
    }
}
