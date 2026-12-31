using System.ComponentModel;
using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.RegularExpressions;
using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>One sequence's genes as Prodigal called them, and the translation table it read them with.</summary>
    public sealed record ProdigalGenes(IReadOnlyList<PlacedCds> Genes, string GeneticCode);

    /// <summary>Prodigal isn't installed, or a run of it failed. The message never carries sequence.</summary>
    public sealed class ProdigalException(string message, Exception? inner = null) : GeneFinderException(message, inner);

    /// <summary>
    /// Runs Prodigal 2.6.3 (Hyatt et al. 2010; GPL-3, so a separate program, installed in the platform's images from their distribution's
    /// package) as a child process, the platform's gene finder for bacteria, archaea, phages and most other viruses (<see cref="GeneFinder"/>).
    /// <para>
    /// <b>No base reaches a file.</b> The sequences go in on standard input. Mode "single" normally copies a piped input to a file, because
    /// it reads it twice (once to train, once to predict); so it is run twice instead, first with -t to write the trained model (558 kB of
    /// parameters, no sequence), then with that model. With -c in both runs the genes and their scores are identical to a normal run's
    /// (E. coli K-12, B. subtilis 168, D. radiodurans; 2026-12-30), on a read-only file system.
    /// </para>
    /// <para>Records are named by number in what Prodigal sees, so a header can't confuse its output.</para>
    /// </summary>
    public sealed class ProdigalRunner
    {
        /// <summary>How to start Prodigal, split at spaces; by default <c>prodigal</c> on the path.</summary>
        public const string CommandVariable = "PRODIGAL_COMMAND";
        private const string sharedMemory = "/dev/shm";
        private const int lineLength = 80;
        private static readonly TimeSpan timeout = TimeSpan.FromMinutes(15);

        private readonly string[] command;
        private readonly string modelDirectory;
        private readonly SemaphoreSlim running = new(Math.Max(1, Environment.ProcessorCount / 2));
        private readonly Lazy<(bool Available, string? Version)> started;

        /// <param name="modelDirectory">Where the trained model of a "single" run is kept while it runs, as Prodigal sees it.</param>
        public ProdigalRunner(string[] command, string modelDirectory)
        {
            this.command = command;
            this.modelDirectory = modelDirectory;
            started = new Lazy<(bool, string?)>(Starts);
        }

        public static ProdigalRunner FromEnvironment() => new(
            (Environment.GetEnvironmentVariable(CommandVariable) is { Length: > 0 } set ? set : "prodigal").Split(' ', StringSplitOptions.RemoveEmptyEntries),
            Directory.Exists(sharedMemory) ? sharedMemory : Path.GetTempPath());

        /// <summary>Whether Prodigal starts here; asked once.</summary>
        public bool IsAvailable => started.Value.Available;

        /// <summary>The version it reports ("2.6.3"); null where it doesn't start or says none.</summary>
        public string? Version => started.Value.Version;

        /// <summary>
        /// The complete genes of each sequence, in the order given: none runs off a sequence's end (-c), because gene windows are anchored at
        /// the start codon. Coordinates are 0-based, end exclusive and include the stop codon, with no family and no name.
        /// </summary>
        /// <param name="single">Train on these sequences as one genome (at least 20,000 bases in all); else Prodigal's stored "meta" models.</param>
        /// <param name="geneticCode">Mode "single" only: the genome's table. "meta" picks its own, table 11 or 4.</param>
        public async Task<List<ProdigalGenes>> GenesAsync(IReadOnlyList<string> sequences, bool single,
            string geneticCode = ZCurveGeneProfile.standardCode, CancellationToken cancellationToken = default)
        {
            if (!IsAvailable) throw new ProdigalException($"Prodigal doesn't start here ({command[0]}).");
            await running.WaitAsync(cancellationToken);
            try
            {
                if (!single) return Parse(await RunAsync(sequences, ["-p", "meta", "-c", "-f", "gff", "-q"], cancellationToken), sequences.Count);

                var model = $"{modelDirectory.TrimEnd('/', '\\')}/prodigal-{Guid.NewGuid():N}.model";
                try
                {
                    // The table is part of the trained model, so only the training run is told it.
                    string[] table = geneticCode == ZCurveGeneProfile.mycoplasmaCode ? ["-g", "4"] : [];
                    await RunAsync(sequences, ["-i", "/dev/stdin", "-p", "single", "-c", "-t", model, "-q", .. table], cancellationToken);
                    return Parse(await RunAsync(sequences, ["-i", "/dev/stdin", "-p", "single", "-c", "-t", model, "-f", "gff", "-q"], cancellationToken),
                        sequences.Count);
                }
                finally
                {
                    if (File.Exists(model)) File.Delete(model);
                }
            }
            finally
            {
                running.Release();
            }
        }

        private async Task<string> RunAsync(IReadOnlyList<string> sequences, string[] arguments, CancellationToken cancellationToken)
        {
            using var limit = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
            limit.CancelAfter(timeout);
            using var process = Process.Start(StartInfo(arguments))!;
            try
            {
                var output = process.StandardOutput.ReadToEndAsync(limit.Token);
                var errors = process.StandardError.ReadToEndAsync(limit.Token);
                IOException? broken = null;
                try
                {
                    await WriteFastaAsync(process.StandardInput, sequences, limit.Token);
                    process.StandardInput.Close();
                }
                catch (IOException e)
                {
                    // Prodigal stopped reading: its exit code and message say why.
                    broken = e;
                }
                await process.WaitForExitAsync(limit.Token);
                var message = (await errors).Trim();
                if (process.ExitCode != 0 || broken is not null)
                    throw new ProdigalException($"Prodigal exited with {process.ExitCode}: {message[..Math.Min(message.Length, 300)]}", broken);
                return await output;
            }
            catch (OperationCanceledException) when (!cancellationToken.IsCancellationRequested)
            {
                throw new ProdigalException($"Prodigal ran longer than {timeout.TotalMinutes:F0} minutes.");
            }
            finally
            {
                if (!process.HasExited) process.Kill(entireProcessTree: true);
            }
        }

        private static async Task WriteFastaAsync(StreamWriter input, IReadOnlyList<string> sequences, CancellationToken cancellationToken)
        {
            // '\n' always: Prodigal keeps a '\r' as part of what it read.
            for (int s = 0; s < sequences.Count; s++)
            {
                await input.WriteAsync($">{s}\n".AsMemory(), cancellationToken);
                var bases = sequences[s];
                for (int i = 0; i < bases.Length; i += lineLength)
                {
                    await input.WriteAsync(bases.AsMemory(i, Math.Min(lineLength, bases.Length - i)), cancellationToken);
                    await input.WriteAsync("\n".AsMemory(), cancellationToken);
                }
            }
        }

        /// <summary>
        /// Reads Prodigal's GFF: a "# Sequence Data" and a "# Model Data" comment per sequence, then its CDS lines. Only the places are read
        /// from those: 2.6.3 garbles the attribute column (it prints onto its own buffer).
        /// </summary>
        public static List<ProdigalGenes> Parse(string gff, int sequenceCount)
        {
            var genes = Enumerable.Range(0, sequenceCount).Select(_ => new List<PlacedCds>()).ToArray();
            var codes = Enumerable.Repeat(ZCurveGeneProfile.standardCode, sequenceCount).ToArray();
            int current = -1;
            foreach (var line in gff.Split('\n'))
            {
                if (line.StartsWith("# Sequence Data:", StringComparison.Ordinal)) current = Number(line, "seqnum=") - 1;
                else if (line.StartsWith("# Model Data:", StringComparison.Ordinal) && current >= 0 && Number(line, "transl_table=") == 4)
                    codes[current] = ZCurveGeneProfile.mycoplasmaCode;
                if (line.Length == 0 || line[0] == '#') continue;
                var fields = line.Split('\t');
                if (fields.Length < 8 || fields[2] != "CDS") continue;
                genes[int.Parse(fields[0], CultureInfo.InvariantCulture)].Add(new PlacedCds(int.Parse(fields[3], CultureInfo.InvariantCulture) - 1,
                    int.Parse(fields[4], CultureInfo.InvariantCulture), fields[6] == "-", ZCurveGeneProfile.NoFamily, null));
            }
            return genes.Select((g, s) => new ProdigalGenes(g, codes[s])).ToList();
        }

        private static int Number(string line, string key)
        {
            int at = line.IndexOf(key, StringComparison.Ordinal);
            if (at < 0) return 0;
            var digits = line.AsSpan(at + key.Length);
            int length = 0;
            while (length < digits.Length && char.IsAsciiDigit(digits[length])) length++;
            return length == 0 ? 0 : int.Parse(digits[..length], CultureInfo.InvariantCulture);
        }

        private (bool Available, string? Version) Starts()
        {
            try
            {
                using var process = Process.Start(StartInfo(["-v"]))!;
                process.StandardInput.Close();
                var output = process.StandardOutput.ReadToEndAsync();
                // The version goes to standard error.
                var errors = process.StandardError.ReadToEndAsync();
                if (!process.WaitForExit(TimeSpan.FromSeconds(30)))
                {
                    process.Kill(entireProcessTree: true);
                    return (false, null);
                }
                var said = errors.Result + output.Result;
                if (process.ExitCode != 0 || !said.Contains("Prodigal", StringComparison.Ordinal)) return (false, null);
                // "Prodigal V2.6.3: February, 2016"
                var version = Regex.Match(said, @"V(\d+(?:\.\d+)+)");
                return (true, version.Success ? version.Groups[1].Value : null);
            }
            catch (Win32Exception)
            {
                return (false, null);
            }
        }

        private ProcessStartInfo StartInfo(string[] arguments) => new(command[0], [.. command.Skip(1), .. arguments])
        {
            RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false,
            StandardInputEncoding = Encoding.ASCII,
        };
    }
}
