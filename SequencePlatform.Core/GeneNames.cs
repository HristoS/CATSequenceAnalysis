using Npgsql;
using NpgsqlTypes;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// Each stored gene's name as its provider gives it (migration 0025): BV-BRC's product, NCBI's [protein=...]. A record's names are one
    /// array in the order of its stored gene profile (<see cref="GeneProfiles.ReadAsync"/>), null where none was given. Annotation text only.
    /// </summary>
    public static class GeneNames
    {
        public const string BvBrc = "bvbrc";
        public const string Ncbi = "ncbi";
        /// <summary>A GenBank upload's /product (migration 0029).</summary>
        public const string Upload = "upload";
        public const int MaxLength = 1000;

        /// <summary>A provider's name as stored: trimmed, cut to <see cref="MaxLength"/>, null when empty.</summary>
        public static string? Clean(string? name)
        {
            var trimmed = name?.Trim();
            return string.IsNullOrEmpty(trimmed) ? null : trimmed.Length > MaxLength ? trimmed[..MaxLength] : trimmed;
        }

        /// <summary>
        /// Replaces the record's names inside the caller's transaction: one per gene of its stored profile, in that order. New names are
        /// added to gene_name_text in sorted order, so two writers adding the same names wait on each other rather than deadlock.
        /// </summary>
        /// <param name="unmatched">Stored genes the provider's list didn't have.</param>
        /// <param name="finder">A predicted layer only: the <see cref="IGeneFinder.Name"/> of the tool that read it (migrations 0034 and 0035).</param>
        /// <param name="finderVersion">What it read it with (<see cref="IGeneFinder.Version"/>, migration 0035); null where not known.</param>
        public static async Task WriteAsync(NpgsqlConnection connection, NpgsqlTransaction transaction, long sequenceId, string source,
            IReadOnlyList<string?> names, int unmatched = 0, string? finder = null, string? finderVersion = null)
        {
            var cleaned = names.Select(Clean).ToArray();
            var distinct = cleaned.OfType<string>().Distinct(StringComparer.Ordinal).Order(StringComparer.Ordinal).ToArray();
            var ids = new Dictionary<string, int>(StringComparer.Ordinal);
            if (distinct.Length > 0)
            {
                await using (var insert = new NpgsqlCommand(
                    "insert into gene_name_text (name) select unnest($1::text[]) on conflict (name) do nothing", connection, transaction))
                {
                    insert.Parameters.AddWithValue(distinct);
                    await insert.ExecuteNonQueryAsync();
                }
                await using var select = new NpgsqlCommand("select id, name from gene_name_text where name = any($1)", connection, transaction);
                select.Parameters.AddWithValue(distinct);
                await using var reader = await select.ExecuteReaderAsync();
                while (await reader.ReadAsync()) ids[reader.GetString(1)] = reader.GetInt32(0);
            }

            await using var write = new NpgsqlCommand(
                "insert into gene_name (sequence_id, source, names, named, unmatched, finder, finder_version) values ($1, $2, $3, $4, $5, $6, $7) " +
                "on conflict (sequence_id) do update set source = excluded.source, names = excluded.names, named = excluded.named, " +
                "unmatched = excluded.unmatched, finder = excluded.finder, finder_version = excluded.finder_version, checked_at = now()", connection, transaction);
            write.Parameters.AddWithValue(sequenceId);
            write.Parameters.AddWithValue(source);
            write.Parameters.AddWithValue(cleaned.Select(n => n is null ? 0 : ids[n]).ToArray());
            write.Parameters.AddWithValue(cleaned.Count(n => n is not null));
            write.Parameters.AddWithValue(unmatched);
            write.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Text, Value = (object?)finder ?? DBNull.Value });
            write.Parameters.Add(new NpgsqlParameter { NpgsqlDbType = NpgsqlDbType.Text, Value = (object?)finderVersion ?? DBNull.Value });
            await write.ExecuteNonQueryAsync();
        }

        /// <summary>
        /// Who named the record's genes: <see cref="BvBrc"/>, <see cref="Ncbi"/>, <see cref="Upload"/> or <see cref="GenePrediction.Source"/>
        /// (migration 0031), which is what tells a predicted layer from an annotated one. Null when the record has no stored names.
        /// </summary>
        public static async Task<string?> SourceAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand("select source from gene_name where sequence_id = $1");
            command.Parameters.AddWithValue(sequenceId);
            return await command.ExecuteScalarAsync(cancellationToken) as string;
        }

        /// <summary>
        /// The tool that read the record's predicted layer and the version it read it with; both null for an annotated layer or none, and the
        /// version null for a layer written before migration 0035.
        /// </summary>
        public static async Task<(string? Finder, string? Version)> FinderAsync(NpgsqlDataSource dataSource, long sequenceId,
            CancellationToken cancellationToken = default)
        {
            await using var command = dataSource.CreateCommand("select finder, finder_version from gene_name where sequence_id = $1");
            command.Parameters.AddWithValue(sequenceId);
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            return await reader.ReadAsync(cancellationToken)
                ? (reader.IsDBNull(0) ? null : reader.GetString(0), reader.IsDBNull(1) ? null : reader.GetString(1))
                : (null, null);
        }

        /// <summary>The same as <see cref="SourceAsync"/> for several records; records without stored names are left out.</summary>
        public static async Task<Dictionary<long, string>> SourcesAsync(NpgsqlDataSource dataSource, IReadOnlyCollection<long> ids,
            CancellationToken cancellationToken = default)
        {
            var sources = new Dictionary<long, string>();
            if (ids.Count == 0) return sources;
            await using var command = dataSource.CreateCommand("select sequence_id, source from gene_name where sequence_id = any($1)");
            command.Parameters.AddWithValue(ids.ToArray());
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken)) sources[reader.GetInt64(0)] = reader.GetString(1);
            return sources;
        }

        /// <summary>The record's names in its gene profile's order; null when none are stored.</summary>
        public static async Task<string?[]?> ReadAsync(NpgsqlDataSource dataSource, long sequenceId, CancellationToken cancellationToken = default) =>
            (await ReadManyAsync(dataSource, [sequenceId], cancellationToken)).GetValueOrDefault(sequenceId);

        /// <summary>Several records' names, by record; records without stored names are left out.</summary>
        public static async Task<Dictionary<long, string?[]>> ReadManyAsync(NpgsqlDataSource dataSource, IReadOnlyCollection<long> ids,
            CancellationToken cancellationToken = default)
        {
            var result = new Dictionary<long, string?[]>();
            if (ids.Count == 0) return result;
            await using var command = dataSource.CreateCommand(
                "select n.sequence_id, array(select t.name from unnest(n.names) with ordinality u(id, i) left join gene_name_text t on t.id = u.id " +
                "order by u.i) from gene_name n where n.sequence_id = any($1)");
            command.Parameters.AddWithValue(ids.ToArray());
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            while (await reader.ReadAsync(cancellationToken))
                result[reader.GetInt64(0)] = reader.GetFieldValue<string?[]>(1);
            return result;
        }

        /// <summary>
        /// The names of genes given by where they lie (protein search hits keep coordinates, not a gene index): per record, the stored
        /// gene on that sequence and strand with that start and end. A gene without a stored name, or not found, is left out.
        /// </summary>
        public static async Task<Dictionary<(long SequenceId, int Sequence, int Start, int End, bool Reverse), string>> AtAsync(NpgsqlDataSource dataSource,
            IReadOnlyCollection<(long SequenceId, int Sequence, int Start, int End, bool Reverse)> genes, CancellationToken cancellationToken = default)
        {
            var result = new Dictionary<(long, int, int, int, bool), string>();
            var names = await ReadManyAsync(dataSource, genes.Select(g => g.SequenceId).ToHashSet(), cancellationToken);
            foreach (var group in genes.Where(g => names.ContainsKey(g.SequenceId)).GroupBy(g => g.SequenceId))
            {
                if (await GeneProfiles.ReadAsync(dataSource, group.Key) is not { } profile) continue;
                var recordNames = names[group.Key];
                var index = new Dictionary<(int, int, int, bool), int>();
                for (int g = 0; g < profile.Genes.Count && g < recordNames.Length; g++)
                    index.TryAdd((profile.Genes[g].Chromosome, profile.Genes[g].Start, profile.Genes[g].End, profile.Genes[g].Reverse), g);
                foreach (var gene in group)
                    if (index.TryGetValue((gene.Sequence, gene.Start, gene.End, gene.Reverse), out int g) && recordNames[g] is { } name)
                        result[gene] = name;
            }
            return result;
        }

        /// <summary>Names for a profile's genes from a provider's list keyed by where each lies, and how many stored genes it lacked.</summary>
        public static (string?[] Names, int Unmatched) Match(IReadOnlyList<ZCurveGeneProfile.Gene> genes,
            IReadOnlyDictionary<(int Sequence, int Start, int End, bool Reverse), string?> byPlace)
        {
            var names = new string?[genes.Count];
            int unmatched = 0;
            for (int g = 0; g < names.Length; g++)
            {
                var gene = genes[g];
                if (byPlace.TryGetValue((gene.Chromosome, gene.Start, gene.End, gene.Reverse), out var name)) names[g] = name;
                else unmatched++;
            }
            return (names, unmatched);
        }
    }
}
