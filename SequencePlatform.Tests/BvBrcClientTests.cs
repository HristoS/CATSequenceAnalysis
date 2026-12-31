using System.Net;
using System.Text;
using System.Text.Json;
using SequenceAnalyses;
using SequencePlatform.Core;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    public class BvBrcClientTests
    {
        // Its own database: the sample is taken from every BV-BRC record with genes.
        [Test]
        public async Task ANullSampleProteinCarriesNoStopMarks()
        {
            await using var database = await ThrowawayDatabase.Separate.CreateAsync();
            var gene = ProteinSearchTests.RandomGene(100, seed: 4201);
            var protein = ZCurveGeneProfile.Translate(gene).TrimEnd('*');
            await ProteinSearchTests.StoreGenesAsync("BV-BRC", "null-1", [(gene, false, 1)], database.DataSource);
            using var client = new BvBrcClient(new Answering(url => url.Contains("feature_sequence")
                ? JsonSerializer.Serialize(new[] { new { md5 = "m1", sequence = protein + "**" } })
                : JsonSerializer.Serialize(new[]
                {
                    new { accession = "null-1", start = 301, end = 300 + gene.Length, strand = "+", aa_length = protein.Length, aa_sequence_md5 = "m1", pgfam_id = "PGF_00000001" },
                })), TimeSpan.FromSeconds(30));

            var queries = await ProteinNullSample.CollectAsync(database.DataSource, client, perBucket: 1, seed: 1);

            Assert.That(queries.Select(q => q.Protein), Is.EqualTo(new[] { protein }));
        }

        [Test]
        public async Task AFastaAtTheRowLimitFailsTheGenomeAndLeavesNoFile()
        {
            var fasta = new StringBuilder();
            for (int i = 0; i < 10_000; i++) fasta.Append(">c").Append(i).Append(" contig > of many\nACGT\n");
            var genome = $"rows-{Guid.NewGuid():N}";

            Assert.That(async () => await BvBrcClient.SaveFastaAsync(new MemoryStream(Encoding.ASCII.GetBytes(fasta.ToString())), genome, "test://rows"),
                Throws.InstanceOf<InvalidOperationException>());
            Assert.That(Directory.GetFiles(Path.GetTempPath(), $"bvbrc_{genome}_*"), Is.Empty);

            var oneShort = fasta.ToString(0, fasta.ToString().IndexOf(">c9999 ", StringComparison.Ordinal));
            var fewer = await BvBrcClient.SaveFastaAsync(new MemoryStream(Encoding.ASCII.GetBytes(oneShort)), genome, "test://rows");
            File.Delete(fewer.Path);
        }

        private sealed class Answering(Func<string, string> body) : HttpMessageHandler
        {
            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken) =>
                Task.FromResult(new HttpResponseMessage(HttpStatusCode.OK) { Content = new StringContent(body(request.RequestUri!.ToString())) });
        }
    }
}