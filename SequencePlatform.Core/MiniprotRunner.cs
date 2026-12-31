using System.ComponentModel;
using System.Diagnostics;
using System.Globalization;
using System.Text.RegularExpressions;

namespace SequencePlatform.Core
{
    /// <summary>Places proteins on a genome: what <see cref="MiniprotRunner"/> does, and what a test stands in for.</summary>
    public interface IProteinPlacer
    {
        /// <param name="genomeFasta">A FASTA file of the genome's nuclear sequences (gzip is fine); the file is read, never written.</param>
        /// <param name="proteinsFasta">A FASTA file of the proteins to place.</param>
        /// <param name="genomeBases">The genome's bases, which set how far an intron may reach and whether the index is sampled more thinly.</param>
        /// <exception cref="GeneFinderException">The program isn't installed, or a run of it failed.</exception>
        Task<PlacementSet> PlaceAsync(string genomeFasta, string proteinsFasta, long genomeBases, int threads, CancellationToken cancellationToken = default);
    }

    /// <summary>miniprot isn't installed, or a run of it failed. The message never carries sequence.</summary>
    public sealed class MiniprotException(string message, Exception? inner = null) : GeneFinderException(message, inner);

    /// <summary>
    /// Runs miniprot (Li 2023, MIT licence, version 0.18 in the platform's images) as a child process, which aligns proteins to a genome with
    /// introns, splice sites and frameshifts allowed. It reads the genome from a file, not from a pipe (its index fails on standard input), so
    /// the caller keeps the genome's nuclear sequences in a temporary file for as long as it runs. The settings are those
    /// <c>relative_genes_check.cs</c> measured, none tuned: an intron may be 3.6 sqrt(genome length) bases, a second copy of a protein counts
    /// from 70% of the best score, and from 300 Mbp the index samples half as many k-mers (-M 2), which keeps a 450 Mbp genome in 3 GB.
    /// </summary>
    public sealed class MiniprotRunner : IProteinPlacer
    {
        /// <summary>How to start miniprot, split at spaces; by default <c>miniprot</c> on the path.</summary>
        public const string CommandVariable = "MINIPROT_COMMAND";
        private const long thinnerIndexFromBases = 300_000_000;
        internal static readonly TimeSpan defaultTimeout = TimeSpan.FromHours(12);

        private readonly string[] command;
        private readonly TimeSpan timeout;
        private readonly Lazy<(bool Available, string? Version)> started;

        public MiniprotRunner(string[] command, TimeSpan? timeout = null)
        {
            this.command = command;
            this.timeout = timeout ?? defaultTimeout;
            started = new Lazy<(bool, string?)>(Starts);
        }

        public static MiniprotRunner FromEnvironment() =>
            new((Environment.GetEnvironmentVariable(CommandVariable) is { Length: > 0 } set ? set : "miniprot").Split(' ', StringSplitOptions.RemoveEmptyEntries));

        /// <summary>Whether miniprot starts here; asked once.</summary>
        public bool IsAvailable => started.Value.Available;

        /// <summary>The version it reports ("0.18-r281"); null where it doesn't start or says none.</summary>
        public string? Version => started.Value.Version;

        /// <summary>The longest intron miniprot looks for in a genome of this many bases.</summary>
        public static int IntronBases(long genomeBases) => (int)(3.6 * Math.Sqrt(genomeBases));

        public async Task<PlacementSet> PlaceAsync(string genomeFasta, string proteinsFasta, long genomeBases, int threads, CancellationToken cancellationToken = default)
        {
            if (!IsAvailable) throw new MiniprotException($"miniprot doesn't start here ({command[0]}).");
            using var limit = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            limit.CancelAfter(timeout);
            string[] arguments = [$"-t{threads}", .. genomeBases > thinnerIndexFromBases ? new[] { "-M", "2" } : [], "-G", IntronBases(genomeBases).ToString(CultureInfo.InvariantCulture),
                "--gff", "--outs=0.7", genomeFasta, proteinsFasta];
            using var process = Process.Start(StartInfo(arguments))!;
            process.StandardInput.Close();
            // A long run may be asked to yield: a lower priority keeps the machine's other work first.
            try { process.PriorityClass = ProcessPriorityClass.BelowNormal; }
            catch (Exception e) when (e is InvalidOperationException or Win32Exception or PlatformNotSupportedException) { }
            try
            {
                var errors = ReadLogAsync(process.StandardError, limit.Token);
                var reader = new PlacementReader();
                try
                {
                    // Line by line as it comes: a genome's placements are tens of megabytes of text.
                    while (await process.StandardOutput.ReadLineAsync(limit.Token) is { } line) reader.Add(line);
                }
                catch (Exception e) when (e is FormatException or IndexOutOfRangeException or OverflowException)
                {
                    throw new MiniprotException($"miniprot's output couldn't be read: {e.Message}", e);
                }
                await process.WaitForExitAsync(limit.Token);
                var log = await errors;
                if (process.ExitCode != 0)
                    throw new MiniprotException($"miniprot exited with {process.ExitCode}: {Tail(log, 300)}");
                return reader.Finish() with { Log = TimingLine(log) };
            }
            catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
            {
                throw new MiniprotException($"miniprot ran longer than {timeout.TotalHours:F0} hours.");
            }
            finally
            {
                if (!process.HasExited) process.Kill(entireProcessTree: true);
            }
        }

        /// <summary>What miniprot ends its log with, without its tag: "Real time: 12.3 sec; CPU: 33.2 sec; Peak RSS: 0.711 GB"; null if the log has none.</summary>
        public static string? TimingLine(string log) =>
            log.Split('\n').Select(l => l.Trim()).LastOrDefault(l => l.Contains("Real time", StringComparison.Ordinal)) is { } line
                ? Regex.Replace(line, @"^\[[^\]]*\]\s*", "") : null;

        private static string Tail(string text, int length) => text.Length <= length ? text.Trim() : text[^length..].Trim();

        // Standard error is read to its end whatever it holds, or the child would stop on a full pipe; only its last lines are kept.
        private static async Task<string> ReadLogAsync(StreamReader errors, CancellationToken cancellationToken)
        {
            var last = new Queue<string>();
            while (await errors.ReadLineAsync(cancellationToken) is { } line)
            {
                last.Enqueue(line);
                if (last.Count > 40) last.Dequeue();
            }
            return string.Join('\n', last);
        }

        private (bool Available, string? Version) Starts()
        {
            try
            {
                using var process = Process.Start(StartInfo(["--version"]))!;
                process.StandardInput.Close();
                var output = process.StandardOutput.ReadToEndAsync();
                var errors = process.StandardError.ReadToEndAsync();
                if (!process.WaitForExit(TimeSpan.FromSeconds(30)))
                {
                    process.Kill(entireProcessTree: true);
                    return (false, null);
                }
                var said = (output.Result + errors.Result).Trim();
                // "0.18-r281"
                var version = Regex.Match(said, @"^\d+(?:\.\d+)+[-\w.]*");
                return process.ExitCode == 0 && version.Success ? (true, version.Value) : (false, null);
            }
            catch (Win32Exception)
            {
                return (false, null);
            }
        }

        private ProcessStartInfo StartInfo(string[] arguments) => new(command[0], [.. command.Skip(1), .. arguments])
        {
            RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false,
        };
    }
}
