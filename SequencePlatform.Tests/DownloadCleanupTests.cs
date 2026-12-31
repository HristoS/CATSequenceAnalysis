using System.Text;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    /// <summary>No downloaded FASTA outlives its ingestion (the no-sequence rule), even when the download itself fails. No network.</summary>
    public class DownloadCleanupTests
    {
        // Serves some bases, then fails as a dropped connection does.
        private sealed class DroppedStream : MemoryStream
        {
            private int reads;

            public override ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (reads++ > 0) throw new IOException("the connection dropped");
                var bytes = ">c1\nACGTACGTACGT\n"u8;
                bytes.CopyTo(buffer.Span);
                return ValueTask.FromResult(bytes.Length);
            }
        }

        private static string[] Downloads(string genomeId) => Directory.GetFiles(Path.GetTempPath(), $"bvbrc_{genomeId}_*");

        [Test]
        public void ADownloadThatFailsLeavesNoFile()
        {
            var genomeId = $"dropped-{Guid.NewGuid():N}";
            var error = Assert.ThrowsAsync<IOException>(() => BvBrcClient.SaveFastaAsync(new DroppedStream(), genomeId, "test://dropped"));
            Assert.That(error!.Message, Is.EqualTo("the connection dropped"));
            Assert.That(Downloads(genomeId), Is.Empty);
        }

        [Test]
        public void TheSweepTakesOnlyDownloadsOverAnHourOld()
        {
            var directory = Directory.CreateTempSubdirectory("sweep-test-").FullName;
            try
            {
                string Put(string name, int minutesOld)
                {
                    var path = Path.Combine(directory, name);
                    File.WriteAllText(path, "x");
                    File.SetLastWriteTimeUtc(path, DateTime.UtcNow.AddMinutes(-minutesOld));
                    return path;
                }
                var inFlight = Put("bvbrc_1.2_young.fna", 30);
                var leftover = Put("bvbrc_1.3_old.fna", 90);
                var unrelated = Put("other_old.fna", 90);

                BvBrcClient.SweepLeftoverDownloads(directory);

                Assert.That(Directory.GetFiles(directory), Is.EquivalentTo(new[] { inFlight, unrelated }), leftover);
            }
            finally { Directory.Delete(directory, recursive: true); }
        }

        [Test]
        public async Task ACompleteDownloadIsKeptForItsCaller()
        {
            var genomeId = $"whole-{Guid.NewGuid():N}";
            var bytes = Encoding.ASCII.GetBytes(">c1\nACGTACGTACGT\n");
            var file = await BvBrcClient.SaveFastaAsync(new MemoryStream(bytes), genomeId, "test://whole");
            try
            {
                Assert.That(Downloads(genomeId), Is.EqualTo(new[] { file.Path }));
                Assert.That(await File.ReadAllBytesAsync(file.Path), Is.EqualTo(bytes));
                Assert.That((file.ByteSize, file.Url), Is.EqualTo(((long)bytes.Length, "test://whole")));
                Assert.That(file.Sha256, Is.EqualTo(System.Security.Cryptography.SHA256.HashData(bytes)));
            }
            finally { File.Delete(file.Path); }
        }
    }
}
