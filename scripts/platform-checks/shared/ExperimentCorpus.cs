using System.Text.Json;
using System.Text.RegularExpressions;
using Npgsql;
using SequencePlatform.Core;

// The genomes every P9 experiment reads: the live database as it is when the script runs, every public record, no frozen copy and no
// cut-off (the author's decision, 2026-11-25). A result is a measurement at a date; a rerun later gives similar numbers, not the same
// ones. So each run records what it read: the fingerprint of every table P9 reads (CorpusFingerprintAsync, about a minute; start it
// beside LoadAsync), written into its CSVs and its published corpus note (Describe). The published round-1 and round-2 numbers were
// measured on sequence_platform_2026-11-03_P9.dump and sequence_platform_2026-11-12_P9b.dump (round 2's fingerprint 9a0baea8...);
// those archive dumps are kept, so a published number can still be reproduced exactly by restoring one and pointing the connection at it.
// Results are published to the live database, where the web UI reads them. The selection is SignatureIndex's, over public records only:
// the largest chromosome of each bacterium or archaeon, every virus and every eukaryote; no plasmids, no uploads. A record described as
// partial is marked Excluded and left out of every experiment. Most viral records under 1 kbp are complete segments or viroids, and
// "gene, complete cds" usually covers a whole small genome, so neither is excluded.
internal sealed record CorpusGenome(long Id, string Group, string Kind, string Name, long LengthBp, double Gc, long[] Counts,
    double[] Signature, Lineage Provider, Lineage? Ncbi, Lineage? Gtdb, IReadOnlyDictionary<string, string> Fields, bool Excluded)
{
    /// <summary>A BV-BRC annotation (host_name, isolation_source, checkm_contamination, ...), or the contig's "description"; null if empty.</summary>
    public string? Field(string name) => Fields.TryGetValue(name, out var value) && value != "" ? value : null;
}

internal static class ExperimentCorpus
{
    // Every row P9 can read. Arrays and payloads are hashed in binary form (6-mer counts are about 1 GB; text rendering doubled the
    // time). Rows with nothing stored still count, through coalesce. The gene rows are gene_profile_codon's since migration 0027 dropped
    // gene_profile (W3b, 2026-12-03), so fingerprints recorded before then aren't comparable with later ones.
    private const string fingerprintSql =
        "select 'sequence_record', md5(string_agg(md5(row(r.id, r.source_id, r.record_id, r.name, r.kind, r.data_class, r.length_bp, " +
        "  r.gc_fraction, r.ncbi_taxid, r.tax_superkingdom, r.tax_realm, r.tax_kingdom, r.tax_phylum, r.tax_class, r.tax_order, r.tax_family, " +
        "  r.tax_genus, r.tax_species, r.annotations, r.sequence_sha256, r.dinucleotide_counts, s.owner_id)::text), '' order by r.id)) " +
        "  from sequence_record r join sequence_source s on s.id = r.source_id " +
        "union all select 'record_kmer', md5(string_agg(md5(row(sequence_id, k, status)::text || coalesce(md5(array_send(counts)), '-')), '' " +
        "  order by sequence_id, k)) from record_kmer " +
        "union all select 'protein_kmer', md5(string_agg(md5(row(sequence_id, k, format_version, gene_count, status, md5(payload))::text), '' " +
        "  order by sequence_id, k)) from protein_kmer " +
        "union all select 'gene_profile_codon', md5(string_agg(md5(row(sequence_id, bucket, format_version, gene_count, window_count, sha256)::text), '' " +
        "  order by sequence_id, bucket)) from gene_profile_codon " +
        "union all select 'profile_level', md5(string_agg(md5(row(sequence_id, method, method_version, fine_window_size, factor, window_count, " +
        "  format_version, sha256)::text), '' order by sequence_id, method, method_version, fine_window_size, factor)) " +
        "  from profile_level " +
        "union all select 'protein_family', md5(string_agg(md5(row(id, product)::text), '' order by id)) from protein_family " +
        "union all select 'taxon', md5(string_agg(md5(t::text), '' order by taxid)) from taxon t " +
        "union all select 'gtdb_taxon', md5(string_agg(md5(g::text), '' order by assembly_key)) from gtdb_taxon g";

    private static readonly Regex partial = new(@"\bpartial\b", RegexOptions.IgnoreCase | RegexOptions.Compiled);

    /// <summary>The live database (connection settings unchanged): what every experiment reads and where results are published.</summary>
    public static NpgsqlDataSource OpenLive() => NpgsqlDataSource.Create(ConnectionString.Resolve());

    /// <summary>One hash over every table P9 reads, as the database is now: what a run's CSVs carry. Takes about a minute.</summary>
    public static async Task<string> CorpusFingerprintAsync(NpgsqlDataSource dataSource) => Combine(await FingerprintAsync(dataSource));

    /// <summary>The corpus note a published run carries: where and when it was measured, and the fingerprint.</summary>
    public static string Describe(string fingerprint) => $"live database, {DateTime.UtcNow:yyyy-MM-dd}, fingerprint {fingerprint}";

    public static async Task<List<(string Table, string Hash)>> FingerprintAsync(NpgsqlDataSource dataSource)
    {
        var tables = new List<(string Table, string Hash)>();
        await using var connection = await dataSource.OpenConnectionAsync();
        // Rows are hashed as text, and timestamptz text follows the server's time zone (taxon.fetched_at): pinned, so the same data hashes
        // alike on every server. Round 2's 9a0baea8... was taken in the Windows server's zone, before this.
        await using (var zone = new NpgsqlCommand("set time zone 'UTC'", connection)) await zone.ExecuteNonQueryAsync();
        await using var command = new NpgsqlCommand(fingerprintSql, connection);
        command.CommandTimeout = 600;
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync()) tables.Add((reader.GetString(0), reader.IsDBNull(1) ? "empty" : reader.GetString(1)));
        return tables.OrderBy(t => t.Table, StringComparer.Ordinal).ToList();
    }

    public static string Combine(IEnumerable<(string Table, string Hash)> tables) =>
        Convert.ToHexStringLower(System.Security.Cryptography.MD5.HashData(System.Text.Encoding.UTF8.GetBytes(
            string.Join(",", tables.OrderBy(t => t.Table, StringComparer.Ordinal).Select(t => t.Table + t.Hash)))));

    public static async Task<List<CorpusGenome>> LoadAsync(NpgsqlDataSource dataSource)
    {
        var genomes = new List<CorpusGenome>();
        await using var command = dataSource.CreateCommand(
            "select r.id, r.kind, coalesce(r.name, r.record_id), r.length_bp, r.dinucleotide_counts, r.annotations::text, " +
            "r.tax_superkingdom, r.tax_realm, r.tax_kingdom, r.tax_phylum, r.tax_class, r.tax_order, r.tax_family, r.tax_genus, r.tax_species, " +
            "t.taxid is not null, t.tax_superkingdom, t.tax_realm, t.tax_kingdom, t.tax_phylum, t.tax_class, t.tax_order, t.tax_family, t.tax_genus, t.tax_species, " +
            "g.assembly_key is not null, g.tax_domain, g.tax_phylum, g.tax_class, g.tax_order, g.tax_family, g.tax_genus, g.tax_species " +
            "from (select r.*, row_number() over (partition by r.source_id, r.kind in ('bacterium', 'archaeon') order by r.length_bp desc, r.id) as n " +
            "      from sequence_record r join sequence_source s on s.id = r.source_id" +
            "      where s.owner_id is null and r.dinucleotide_counts is not null and r.kind in ('bacterium', 'archaeon', 'virus', 'eukaryote')) r " +
            "left join taxon t on t.taxid = r.ncbi_taxid " +
            "left join gtdb_taxon g on r.annotations->'bvbrc'->>'assembly_accession' ~ '^GC[AF]_' " +
            "  and g.assembly_key = substr(r.annotations->'bvbrc'->>'assembly_accession', 5) " +
            "where r.kind = 'virus' or r.n = 1 order by r.id");
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync())
        {
            string? Text(int i) => reader.IsDBNull(i) || reader.GetString(i) == "" ? null : reader.GetString(i);
            Lineage Full(int i) => new(Text(i), Text(i + 1), Text(i + 2), Text(i + 3), Text(i + 4), Text(i + 5), Text(i + 6), Text(i + 7), Text(i + 8));
            var kind = reader.GetString(1);
            var counts = reader.GetFieldValue<long[]>(4);
            var fields = Flatten(Text(5));
            var gtdb = reader.GetBoolean(25)
                ? new Lineage(Text(26), null, null, Text(27), Text(28), Text(29), Text(30), Text(31), Text(32)) : null;
            // GC from the counts (first base C or G: indexes 4..11), not gc_fraction, which some kinds don't store; one definition for all.
            double gc = Enumerable.Range(4, 8).Sum(i => (double)counts[i]) / counts.Sum();
            genomes.Add(new CorpusGenome(reader.GetInt64(0), SignatureIndex.GroupOf(kind)!, kind, reader.GetString(2), reader.GetInt64(3),
                gc, counts, SignatureIndex.Signature(counts), Full(6), reader.GetBoolean(15) ? Full(16) : null, gtdb, fields,
                fields.TryGetValue("description", out var description) && partial.IsMatch(description)));
        }
        return genomes;
    }

    // BV-BRC's fields as strings, plus the contig description; the experiments only ever read these as text.
    private static Dictionary<string, string> Flatten(string? annotations)
    {
        var fields = new Dictionary<string, string>(StringComparer.Ordinal);
        if (annotations is null) return fields;
        using var document = JsonDocument.Parse(annotations);
        if (document.RootElement.TryGetProperty("bvbrc", out var bvbrc))
            foreach (var property in bvbrc.EnumerateObject())
                fields[property.Name] = property.Value.ValueKind == JsonValueKind.String ? property.Value.GetString()! : property.Value.GetRawText();
        if (document.RootElement.TryGetProperty("contig", out var contig) && contig.TryGetProperty("description", out var description)
            && description.ValueKind == JsonValueKind.String)
            fields["description"] = description.GetString()!;
        return fields;
    }
}
