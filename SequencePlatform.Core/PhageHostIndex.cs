using System.Numerics;
using System.Text.RegularExpressions;
using Npgsql;

namespace SequencePlatform.Core
{
    /// <param name="Family">The genus's family: the commonest provider family among its stored genomes; null when none has one.</param>
    /// <param name="Distance">Euclidean, between the query's 6-mer frequencies and the genus's nearest genome's.</param>
    public sealed record HostGuess(string Genus, string? Family, double Distance);

    /// <summary>
    /// The stored bacterial and archaeal genomes as both-strand 6-mer frequencies, for guessing a phage's host genus (P9 E2b, arm A6, and C4a):
    /// genera ranked by their nearest genome, nearest first. On phages with a recorded host the right genus came first for 21.2 % and was among
    /// the first five for 33.2 % (7,461 phages, 2,542 genera, 2026-11-12; log rho* 5.7 %, always the commonest host 12.8 %). The genomes are
    /// those of P9's corpus: public, the largest record of each source, with a provider genus, not described as partial.
    /// scripts/platform-checks/p9_e2b_phage_host.cs uses the same folding and distance.
    /// </summary>
    public sealed class HostTable
    {
        private readonly float[][] vectors;
        private readonly int[] genusOf;
        private readonly string[] genusNames;
        private readonly string?[] families;

        public int Hosts => vectors.Length;
        public int Genera => genusNames.Length;

        private HostTable(float[][] vectors, int[] genusOf, string[] genusNames, string?[] families)
        {
            this.vectors = vectors;
            this.genusOf = genusOf;
            this.genusNames = genusNames;
            this.families = families;
        }

        /// <summary>Genera are indexed in ordinal order of their names, which breaks ties between equally near genera, as in E2b.</summary>
        public static HostTable Build(IReadOnlyList<(string Genus, string? Family, float[] Frequencies)> hosts)
        {
            var genusNames = hosts.Select(h => h.Genus).Distinct().Order(StringComparer.Ordinal).ToArray();
            var index = genusNames.Select((g, i) => (g, i)).ToDictionary(x => x.g, x => x.i, StringComparer.Ordinal);
            var families = genusNames.Select(g => hosts.Where(h => h.Genus == g && h.Family is not null).GroupBy(h => h.Family!)
                .OrderByDescending(f => f.Count()).ThenBy(f => f.Key, StringComparer.Ordinal).FirstOrDefault()?.Key).ToArray();
            return new HostTable(hosts.Select(h => h.Frequencies).ToArray(), hosts.Select(h => index[h.Genus]).ToArray(), genusNames, families);
        }

        /// <summary>The <paramref name="count"/> genera whose nearest genome is closest to <paramref name="frequencies"/>, nearest first.</summary>
        public IReadOnlyList<HostGuess> Guess(float[] frequencies, int count = PhageHostIndex.Guesses)
        {
            var nearest = new double[genusNames.Length];
            Array.Fill(nearest, double.PositiveInfinity);
            for (int g = 0; g < vectors.Length; g++)
            {
                double d = PhageHostIndex.SquaredDistance(frequencies, vectors[g]);
                if (d < nearest[genusOf[g]]) nearest[genusOf[g]] = d;
            }
            return Enumerable.Range(0, genusNames.Length).OrderBy(t => nearest[t]).ThenBy(t => t).Take(count)
                .Select(t => new HostGuess(genusNames[t], families[t], Math.Sqrt(nearest[t]))).ToList();
        }
    }

    /// <summary>
    /// The API's <see cref="HostTable"/>, loaded from the database on first use (about 120 MB for 14,500 genomes) and reloaded when the public
    /// bacterial and archaeal records change; requests during a load wait for it and share it.
    /// </summary>
    public sealed class PhageHostIndex
    {
        public const int CanonicalCount = 2080;
        public const int Guesses = 5;
        public const string Description = "both-strand 6-mer frequencies, Euclidean distance to each genus's nearest stored genome";

        private static readonly int[] canonical = CanonicalSlots();
        private static readonly Regex partial = new(@"\bpartial\b", RegexOptions.IgnoreCase | RegexOptions.Compiled);

        private readonly NpgsqlDataSource dataSource;
        private readonly object loadLock = new();
        private Task<(HostTable Table, (long, long) State)>? loading;

        public PhageHostIndex(NpgsqlDataSource dataSource) => this.dataSource = dataSource;

        public async Task<HostTable> TableAsync(CancellationToken cancellationToken = default)
        {
            var state = await StateAsync(dataSource, cancellationToken);
            Task<(HostTable Table, (long, long) State)> task;
            lock (loadLock)
            {
                if (loading is null || (loading.IsCompleted && (!loading.IsCompletedSuccessfully || loading.Result.State != state)))
                    loading = Task.Run(async () => (await LoadAsync(dataSource), state), CancellationToken.None);
                task = loading;
            }
            return (await task.WaitAsync(cancellationToken)).Table;
        }

        // Count and highest id of the public bacterial and archaeal records: an ingest or a deletion changes one of them.
        private static async Task<(long, long)> StateAsync(NpgsqlDataSource dataSource, CancellationToken cancellationToken)
        {
            await using var command = dataSource.CreateCommand(
                "select count(*), coalesce(max(r.id), 0) from sequence_record r join sequence_source s on s.id = r.source_id " +
                "where s.owner_id is null and r.kind in ('bacterium', 'archaeon')");
            await using var reader = await command.ExecuteReaderAsync(cancellationToken);
            await reader.ReadAsync(cancellationToken);
            return (reader.GetInt64(0), reader.GetInt64(1));
        }

        /// <summary>The host genomes as P9's corpus selects them (scripts/platform-checks/shared/ExperimentCorpus.cs), with their stored 6-mers.</summary>
        public static async Task<HostTable> LoadAsync(NpgsqlDataSource dataSource)
        {
            var hosts = new List<(string, string?, float[])>();
            await using var command = dataSource.CreateCommand(
                "select r.tax_genus, r.tax_family, r.annotations->'contig'->>'description', k.counts " +
                "from (select r.*, row_number() over (partition by r.source_id order by r.length_bp desc, r.id) as n " +
                "      from sequence_record r join sequence_source s on s.id = r.source_id " +
                "      where s.owner_id is null and r.dinucleotide_counts is not null and r.kind in ('bacterium', 'archaeon')) r " +
                "join record_kmer k on k.sequence_id = r.id and k.k = $1 and k.status = $2 " +
                "where r.n = 1 and r.tax_genus <> '' order by r.id");
            command.Parameters.AddWithValue((short)RecordKmers.K);
            command.Parameters.AddWithValue(RecordKmers.Done);
            command.CommandTimeout = 600;
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
            {
                if (!reader.IsDBNull(2) && partial.IsMatch(reader.GetString(2))) continue;
                string? family = reader.IsDBNull(1) || reader.GetString(1) == "" ? null : reader.GetString(1);
                hosts.Add((reader.GetString(0), family, Frequencies(reader.GetFieldValue<int[]>(3))));
            }
            return HostTable.Build(hosts);
        }

        /// <summary>
        /// One-strand 6-mer counts (<see cref="RecordKmers"/>) as both-strand frequencies: each count added to its canonical word (the smaller
        /// of a word and its reverse complement, <see cref="CanonicalCount"/> of them), then divided by the total.
        /// </summary>
        public static float[] Frequencies(int[] counts)
        {
            if (counts.Length != canonical.Length) throw new ArgumentException($"Expected {canonical.Length} counts, got {counts.Length}.", nameof(counts));
            var folded = new double[CanonicalCount];
            double total = 0;
            for (int w = 0; w < counts.Length; w++) { folded[canonical[w]] += counts[w]; total += counts[w]; }
            if (total == 0) throw new ArgumentException("Every 6-mer count is zero.", nameof(counts));
            return folded.Select(c => (float)(c / total)).ToArray();
        }

        // Words are 2 bits a base in SequenceFeatureReader's order, where a base's complement is 3 minus its code.
        private static int[] CanonicalSlots()
        {
            var slots = new int[4096];
            var slot = new Dictionary<int, int>();
            for (int word = 0; word < slots.Length; word++)
            {
                int reverse = 0;
                for (int p = 0, w = word; p < 6; p++, w >>= 2) reverse = (reverse << 2) | (3 - (w & 3));
                int key = Math.Min(word, reverse);
                if (!slot.TryGetValue(key, out var s)) slot[key] = s = slot.Count;
                slots[word] = s;
            }
            if (slot.Count != CanonicalCount) throw new InvalidOperationException($"{slot.Count} canonical 6-mers, expected {CanonicalCount}.");
            return slots;
        }

        /// <summary>Squared Euclidean distance, summed in float lanes as E2b summed it.</summary>
        public static double SquaredDistance(float[] a, float[] b)
        {
            var sum = Vector<float>.Zero;
            int i = 0;
            for (; i <= a.Length - Vector<float>.Count; i += Vector<float>.Count)
            {
                var d = new Vector<float>(a, i) - new Vector<float>(b, i);
                sum += d * d;
            }
            float total = Vector.Sum(sum);
            for (; i < a.Length; i++) { float d = a[i] - b[i]; total += d * d; }
            return total;
        }
    }
}
