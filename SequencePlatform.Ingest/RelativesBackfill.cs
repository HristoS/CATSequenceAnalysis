using System.IO.Compression;
using System.Text;
using System.Text.Json;
using Npgsql;
using NpgsqlTypes;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Ingest
{
    /// <summary>A stored NCBI eukaryote nobody annotated (NCBI has none, as the gene pass found) that the relatives pass hasn't judged.</summary>
    internal sealed record PendingRelatives(long SequenceId, string Accession, string FastaUrl, int? Taxid, string? Species, long LengthBp, long[] DinucleotideCounts);

    /// <param name="MaxBases">The largest genome the job's memory takes: miniprot's index is about 5 bytes a base and 0.5 GB over (4.34 GB for 815 Mbp), so a 3 GB job reads up to about 490 Mbp, and this leaves room for the rest of the process.</param>
    /// <param name="Threads">miniprot's threads; one, so a server's other work comes first.</param>
    /// <param name="MaxRelatives">Annotated genomes of other species whose proteins are placed together.</param>
    /// <param name="MaxTried">How many ranked candidates are tried before the pass gives up finding a second relative whose files read.</param>
    /// <param name="WorkDirectory">Where the genome and the proteins are kept while miniprot runs; the system's temporary folder by default.</param>
    internal sealed record RelativesOptions(long MaxBases = 450_000_000, int Threads = 1, int MaxRelatives = 2, int MaxTried = 6, string? WorkDirectory = null);

    /// <summary>What the pass did with one genome.</summary>
    /// <param name="Status">One of <see cref="GeneRelativesPass"/>'s, or <see cref="Retry"/>, or <see cref="Skipped"/>.</param>
    /// <param name="Written">Whether the genome's outcome (and, for done, its genes) is now stored.</param>
    internal sealed record RelativesResult(PendingRelatives Record, string Status, string Detail, bool Written, RelativesOutcome Outcome, int SequenceCount = 0)
    {
        /// <summary>A download failed; nothing was written, so the genome stays owed.</summary>
        public const string Retry = "retry";
        /// <summary>The genome got a gene layer while the pass worked on it; nothing was written.</summary>
        public const string Skipped = "skipped";
    }

    /// <summary>
    /// Genes for the NCBI eukaryotes nobody annotated, placed from the proteins of their closest annotated relatives: <see cref="RelativesGeneFinder"/>'s
    /// pass (the relatives card, 2026-12-31). Per genome: its genus's annotated reference genomes are ranked, up to two species' proteins are read
    /// from their CDS files, the genome is streamed to a temporary file and checked against the stored record (nuclear length and dinucleotide
    /// counts), miniprot places the proteins, the placements are merged and, if at least <see cref="RelativesGeneFinder.MinPlacedPerProtein"/> of them
    /// per protein survive, their ends are set on the genome's own bases and the layer is built as an NCBI annotation's is
    /// (<see cref="NcbiGeneLayer.Compute"/>) and stored in one transaction with the outcome. A genome that doesn't pass gets an outcome row and nothing
    /// else. No base and no protein is stored, and the temporary files are deleted whatever happens.
    /// </summary>
    internal sealed class RelativesBackfill
    {
        private const string workPrefix = "relatives-";
        // An hour past the longest a placement may run, so a sweep never takes a running job's folder.
        private static readonly TimeSpan staleAfter = MiniprotRunner.defaultTimeout + TimeSpan.FromHours(1);

        // After "from": the genomes the pass still owes, with the parameters AddPending gives. One definition for the pass and for check.
        private const string pending =
            "sequence_record r join sequence_source s on s.id = r.source_id " +
            "where s.provider = $1 and s.owner_id is null and r.kind = $2 and r.dinucleotide_counts is not null and ($3::text is null or s.accession = $3) " +
            "and exists (select 1 from protein_kmer k where k.sequence_id = r.id and k.k = $4 and k.status = $5) " +
            "and not exists (select 1 from gene_profile_codon g where g.sequence_id = r.id) " +
            "and not exists (select 1 from gene_relatives_pass p where p.sequence_id = r.id and (not $6 or p.status <> all($7)))";

        private readonly NpgsqlDataSource dataSource;
        private readonly IRelativeGenomes source;
        private readonly IProteinPlacer placer;
        private readonly string? finderVersion;
        private readonly RelativesOptions options;

        public RelativesBackfill(NpgsqlDataSource dataSource, IRelativeGenomes source, IProteinPlacer placer, string? finderVersion, RelativesOptions options)
        {
            this.dataSource = dataSource;
            this.source = source;
            this.placer = placer;
            this.finderVersion = finderVersion;
            this.options = options;
        }

        /// <summary>The genomes owed, smallest first, so the fungi come first and a fault shows early.</summary>
        /// <param name="retry">Also those whose outcome only lacked a bigger machine or a working miniprot (<see cref="GeneRelativesPass.Retryable"/>).</param>
        public async Task<List<PendingRelatives>> PendingAsync(int limit, string? accession = null, bool retry = false)
        {
            await using var command = dataSource.CreateCommand(
                "select r.id, s.accession, s.url, r.ncbi_taxid, r.tax_species, r.length_bp, r.dinucleotide_counts from " + pending + " order by r.length_bp, r.id limit $8");
            AddPending(command, accession, retry);
            command.Parameters.AddWithValue(limit);
            var owed = new List<PendingRelatives>();
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                owed.Add(new PendingRelatives(reader.GetInt64(0), reader.GetString(1), reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetInt32(3),
                    reader.IsDBNull(4) ? null : reader.GetString(4), reader.GetInt64(5), reader.GetFieldValue<long[]>(6)));
            return owed;
        }

        /// <summary>How many genomes the pass owes, for check.</summary>
        public static async Task<long> OwedAsync(NpgsqlDataSource dataSource, bool retry = false)
        {
            await using var command = dataSource.CreateCommand("select count(*) from " + pending);
            AddPending(command, null, retry);
            return (long)(await command.ExecuteScalarAsync())!;
        }

        private static void AddPending(NpgsqlCommand command, string? accession, bool retry)
        {
            command.Parameters.AddWithValue(NcbiIngestor.Provider);
            command.Parameters.AddWithValue(NcbiIngestor.Kind);
            command.Parameters.Add(new NpgsqlParameter { Value = (object?)accession ?? DBNull.Value, NpgsqlDbType = NpgsqlDbType.Text });
            command.Parameters.AddWithValue((short)ProteinKmers.Ks.Max());
            command.Parameters.AddWithValue(ProteinKmers.NoCds);
            command.Parameters.AddWithValue(retry);
            command.Parameters.AddWithValue(GeneRelativesPass.Retryable.ToArray());
        }

        /// <summary>
        /// The relatives of a species: the candidates other than the genome itself, those of the same species first, then by assembly level and
        /// contig N50 (NCBI's gene counts aren't used: one reports 1.58 million), one per species.
        /// </summary>
        internal static List<RelativeGenome> Rank(IEnumerable<RelativeGenome> candidates, string? species, string accession) =>
            [.. candidates.Where(c => c.Accession != accession)
                .OrderByDescending(c => species is not null && string.Equals(c.Species, species, StringComparison.OrdinalIgnoreCase))
                .ThenByDescending(c => c.LevelRank).ThenByDescending(c => c.ContigN50).ThenBy(c => c.Accession, StringComparer.Ordinal)
                .DistinctBy(c => c.Species, StringComparer.OrdinalIgnoreCase)];

        /// <summary>Deletes the work folders an earlier run left behind (it was stopped), older than miniprot may run: a run in progress isn't touched.</summary>
        public static void SweepStale(string? workDirectory = null)
        {
            var root = workDirectory ?? Path.GetTempPath();
            if (!Directory.Exists(root)) return;
            foreach (var folder in Directory.EnumerateDirectories(root, workPrefix + "*"))
                if (DateTime.UtcNow - Directory.GetLastWriteTimeUtc(folder) > staleAfter)
                    try { Directory.Delete(folder, recursive: true); }
                    catch (IOException) { }
        }

        /// <summary>
        /// Judges one genome. Never throws for a problem of the genome or of the downloads: a miniprot failure is stored as <c>failed</c>, a download
        /// error leaves the genome owed (<see cref="RelativesResult.Retry"/>). With <paramref name="write"/> false nothing is stored.
        /// </summary>
        public async Task<RelativesResult> RunAsync(PendingRelatives record, bool write, CancellationToken cancellationToken = default)
        {
            var work = Path.Combine(options.WorkDirectory ?? Path.GetTempPath(), workPrefix + Guid.NewGuid().ToString("N"));
            try
            {
                return await JudgeAsync(record, write, work, cancellationToken);
            }
            catch (GeneFinderException e)
            {
                return await StopAsync(record, write, GeneRelativesPass.Failed, [], e.Message);
            }
            catch (Exception e) when ((e is HttpRequestException or IOException or InvalidDataException or InvalidOperationException or TaskCanceledException)
                && !cancellationToken.IsCancellationRequested)
            {
                return new RelativesResult(record, RelativesResult.Retry, $"{e.GetType().Name}: {e.Message}", false, new RelativesOutcome(RelativesResult.Retry, []));
            }
            finally
            {
                if (Directory.Exists(work)) Directory.Delete(work, recursive: true);
            }
        }

        private async Task<RelativesResult> JudgeAsync(PendingRelatives record, bool write, string work, CancellationToken cancellationToken)
        {
            if (record.LengthBp > options.MaxBases)
                return await StopAsync(record, write, GeneRelativesPass.TooLarge, [],
                    $"{record.LengthBp / 1_000_000:N0} Mbp; this job's memory takes up to {options.MaxBases / 1_000_000:N0} Mbp");
            if (record.Taxid is not { } taxid)
                return await StopAsync(record, write, GeneRelativesPass.NoRelative, [], "the record has no taxid");
            var code = await source.GeneticCodeAsync(taxid);
            if (NcbiGeneLayer.CodeTable(code) is not { } table)
                return await StopAsync(record, write, GeneRelativesPass.Unsupported, [], $"genetic code {code?.ToString() ?? "unknown"} isn't supported");

            var (genus, candidates) = await source.CandidatesAsync(taxid);
            if (genus is null)
                return await StopAsync(record, write, GeneRelativesPass.NoRelative, [], "NCBI's lineage has no genus for the record");
            var ranked = Rank(candidates, record.Species, record.Accession);
            if (ranked.Count == 0)
                return await StopAsync(record, write, GeneRelativesPass.NoRelative, [], $"no annotated reference genome of {genus}");

            var relatives = new List<(RelativeGenome Genome, List<string> Proteins)>();
            var unreadable = new List<string>();
            foreach (var candidate in ranked.Take(options.MaxTried))
            {
                if (relatives.Count == options.MaxRelatives) break;
                try
                {
                    var proteins = await source.ProteinsAsync(candidate, table);
                    if (proteins.Count > 0) relatives.Add((candidate, proteins));
                    else unreadable.Add($"{candidate.Accession} has no usable protein");
                }
                catch (Exception e) when (e is InvalidOperationException or InvalidDataException)
                {
                    unreadable.Add($"{candidate.Accession}: {e.Message}");
                }
            }
            if (relatives.Count == 0)
                return await StopAsync(record, write, GeneRelativesPass.NoRelative, [], $"no annotated genome of {genus} could be read ({string.Join("; ", unreadable)})");

            Directory.CreateDirectory(work);
            var proteinsPath = Path.Combine(work, "relatives.faa");
            var genomePath = Path.Combine(work, "genome.fna.gz");
            await using (var proteinFile = new StreamWriter(proteinsPath, false, new UTF8Encoding(false)) { NewLine = "\n" })
                foreach (var (protein, number) in relatives.SelectMany(r => r.Proteins).Select((p, i) => (p, i)))
                {
                    await proteinFile.WriteLineAsync($">{number}");
                    await proteinFile.WriteLineAsync(protein);
                }

            // One pass over the download: the same counts the stored record was made from, and its nuclear sequences kept in a file for miniprot.
            NuclearCounts counts;
            using (var response = await source.OpenGenomeAsync(record.FastaUrl))
            await using (var body = await response.Content.ReadAsStreamAsync(cancellationToken))
            await using (var file = new FileStream(genomePath, FileMode.Create, FileAccess.Write, FileShare.None, 1 << 20))
            await using (var gzip = new GZipStream(file, CompressionLevel.Fastest))
            await using (var writer = new StreamWriter(gzip, new UTF8Encoding(false), 1 << 20) { NewLine = "\n" })
                (counts, _) = await Task.Run(() => NcbiIngestor.Read(body, levels: false, writer), cancellationToken);
            var accessions = relatives.Select(r => r.Genome.Accession).ToArray();
            if (counts.LengthBp != record.LengthBp || !counts.Counts.AsSpan().SequenceEqual(record.DinucleotideCounts))
                return await StopAsync(record, write, GeneRelativesPass.Mismatch, accessions,
                    $"the genome now gives {counts.LengthBp:N0} nuclear bp and other dinucleotide counts than the record ({record.LengthBp:N0} bp)");

            var placement = await placer.PlaceAsync(genomePath, proteinsPath, record.LengthBp, options.Threads, cancellationToken);
            var kept = PlacementMerge.Merge(placement.Usable);
            int proteinCount = relatives.Sum(r => r.Proteins.Count);
            double ratio = RelativesGeneFinder.PlacedPerProtein(kept.Count, [.. relatives.Select(r => r.Proteins.Count)]);
            var numbers = $"{placement.Tally.Total:N0} placements, {placement.Tally.Usable:N0} usable, {kept.Count:N0} kept for {proteinCount:N0} proteins of " +
                $"{string.Join(" and ", accessions)} = {ratio:F2} per protein" + (placement.Log is null ? "" : $"; miniprot: {placement.Log}");
            if (ratio < RelativesGeneFinder.MinPlacedPerProtein)
                return await StopAsync(record, write, GeneRelativesPass.PoorRelative, accessions,
                    $"{numbers}; under {RelativesGeneFinder.MinPlacedPerProtein:0.0}, so the relatives' proteins don't land on this genome well enough", proteinCount, kept.Count, ratio);

            var nuclear = NcbiGeneLayer.NuclearSequences(new StringReader(await source.AssemblyReportAsync(record.FastaUrl)));
            EukaryoteGenes? layer;
            try
            {
                layer = await Task.Run(() =>
                {
                    using var reader = new StreamReader(new GZipStream(File.OpenRead(genomePath), CompressionMode.Decompress), bufferSize: 1 << 20);
                    var genes = GeneEnds.MendAll(kept, FastaReader.ReadRecordStreams(reader).Select(r => (r.Id, r.Sequence)), table);
                    var cds = genes.Where(g => nuclear.ContainsKey(g.Sequence)).Select((g, i) => new NcbiCds(g.Sequence, $"relatives:{i}", g.Start, g.End, g.Reverse, g.Gene)).ToList();
                    return cds.Count == 0 ? null : NcbiGeneLayer.Compute(cds, nuclear, table, new CdsTally(), []);
                }, cancellationToken);
            }
            // The same genome gives the same layer, so trying again would end the same way: recorded, and retried only on request.
            catch (InvalidOperationException e)
            {
                return await StopAsync(record, write, GeneRelativesPass.Failed, accessions, $"{numbers}; the layer couldn't be built: {e.Message}", proteinCount, kept.Count, ratio);
            }
            if (layer is null || layer.Genes.Genes.Count == 0)
                return await StopAsync(record, write, GeneRelativesPass.PoorRelative, accessions, $"{numbers}; no placement kept both its ends", proteinCount, kept.Count, ratio);

            var outcome = new RelativesOutcome(GeneRelativesPass.Done, accessions, proteinCount, kept.Count, layer.Genes.Genes.Count, ratio, finderVersion,
                $"{layer.Genes.Genes.Count:N0} genes on {layer.SequenceNames.Count:N0} sequences from {numbers}");
            if (!write) return new RelativesResult(record, GeneRelativesPass.Done, outcome.Detail!, false, outcome, layer.SequenceNames.Count);
            return await StoreAsync(record, layer, outcome, code!.Value);
        }

        private async Task<RelativesResult> StopAsync(PendingRelatives record, bool write, string status, IReadOnlyList<string> relatives, string detail,
            int? proteins = null, int? placed = null, double? ratio = null)
        {
            var outcome = new RelativesOutcome(status, relatives, proteins, placed, null, ratio, finderVersion, detail);
            if (write)
            {
                await using var connection = await dataSource.OpenConnectionAsync();
                await using var transaction = await connection.BeginTransactionAsync();
                await GeneRelativesPass.WriteAsync(connection, transaction, record.SequenceId, outcome);
                await transaction.CommitAsync();
            }
            return new RelativesResult(record, status, detail, write, outcome);
        }

        private async Task<RelativesResult> StoreAsync(PendingRelatives record, EukaryoteGenes layer, RelativesOutcome outcome, int geneticCode)
        {
            await using var connection = await dataSource.OpenConnectionAsync();
            await using var transaction = await connection.BeginTransactionAsync();
            await using (var exists = new NpgsqlCommand("select exists (select 1 from gene_profile_codon where sequence_id = $1)", connection, transaction))
            {
                exists.Parameters.AddWithValue(record.SequenceId);
                if ((bool)(await exists.ExecuteScalarAsync())!)
                    return new RelativesResult(record, RelativesResult.Skipped, "a gene layer was stored while the genes were placed", false, outcome);
            }
            if (!await GeneProfiles.WriteAsync(connection, transaction, record.SequenceId, layer.Genes, layer.Residues))
                throw new MiniprotException($"A gene profile bucket of record {record.SequenceId} is over {GeneProfiles.MaxRowBytes:N0} bytes.");
            await GeneNames.WriteAsync(connection, transaction, record.SequenceId, GenePrediction.Source, layer.Names, finder: GeneFinder.MiniprotRelatives,
                finderVersion: finderVersion);
            await GeneProfiles.AnnotateLayerAsync(connection, transaction, record.SequenceId, LayerJson(layer, outcome, geneticCode));
            await GeneRelativesPass.WriteAsync(connection, transaction, record.SequenceId, outcome);
            await transaction.CommitAsync();
            return new RelativesResult(record, GeneRelativesPass.Done, outcome.Detail!, true, outcome, layer.SequenceNames.Count);
        }

        // ncbi.gene_layer as an NCBI annotation's layer has it, so that readers of "sequences" (which sequence each gene lies on) need no change.
        private static string LayerJson(EukaryoteGenes layer, RelativesOutcome outcome, int geneticCode) =>
            JsonSerializer.Serialize(new Dictionary<string, object?>
            {
                ["source"] = GeneFinder.MiniprotRelatives,
                ["finder_version"] = outcome.FinderVersion,
                ["relatives"] = outcome.Relatives,
                ["relative_proteins"] = outcome.Proteins,
                ["placements_kept"] = outcome.Placed,
                ["placed_per_protein"] = outcome.PlacedPerProtein is { } ratio ? Math.Round(ratio, 3) : null,
                ["genetic_code"] = geneticCode,
                ["genes_profiled"] = layer.Genes.Genes.Count,
                ["sequences"] = layer.SequenceNames,
            });
    }
}
