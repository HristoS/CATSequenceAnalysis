using System.Diagnostics;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// The Prodigal the platform ships, for tests on a host without one: a container of the local stack's API image with no network and a
    /// read-only file system, which each run is executed in. Only its shared memory can be written, so a run that needed any other file fails.
    /// </summary>
    internal sealed class ProdigalContainer : IDisposable
    {
        private const string image = "sequence-platform-api:local";
        private readonly string name = $"sequence-platform-test-prodigal-{Guid.NewGuid():N}";

        /// <summary>Starts it, or skips the test where Docker or the image is missing.</summary>
        public ProdigalContainer()
        {
            var (code, output) = Docker("run", "-d", "--rm", "--network", "none", "--read-only", "--name", name, "--entrypoint", "sleep", image, "3600");
            if (code != 0) Assert.Ignore($"No {image} to run Prodigal in (docker compose -f hosting/local/docker-compose.yaml build): {output}");
            Runner = new ProdigalRunner(["docker", "exec", "-i", name, "prodigal"], "/dev/shm");
        }

        public ProdigalRunner Runner { get; }

        /// <summary>Every file the runs left, with its contents as text. The runner deletes its model on its own machine, so here they stay.</summary>
        public List<(string Path, string Text)> FilesWritten() =>
            Docker("exec", name, "find", "/dev/shm", "/tmp", "-type", "f").Output.Split('\n', StringSplitOptions.RemoveEmptyEntries)
                .Select(path => (path.Trim(), Docker("exec", name, "cat", path.Trim()).Output)).ToList();

        public void Dispose() => Docker("kill", name);

        private static (int Code, string Output) Docker(params string[] arguments)
        {
            try
            {
                using var process = Process.Start(new ProcessStartInfo("docker", arguments) { RedirectStandardOutput = true, RedirectStandardError = true })!;
                var errors = process.StandardError.ReadToEndAsync();
                var output = process.StandardOutput.ReadToEnd();
                process.WaitForExit();
                return (process.ExitCode, process.ExitCode == 0 ? output : errors.Result);
            }
            catch (System.ComponentModel.Win32Exception e)
            {
                return (-1, e.Message);
            }
        }
    }
}