using System.Net;
using System.Net.Http.Headers;
using SequencePlatform.Ingest;

namespace SequencePlatform.Tests
{
    public class PoliteHttpClientTests
    {
        private static readonly TimeSpan idle = TimeSpan.FromMilliseconds(200);
        private static readonly TimeSpan patience = TimeSpan.FromSeconds(10);

        private static PoliteHttpClient Client(Func<HttpResponseMessage> answer, List<TimeSpan>? waits = null) =>
            new("Test", null, TimeSpan.Zero, new Answering(answer), wait =>
            {
                waits?.Add(wait);
                return Task.CompletedTask;
            }, idle);

        [Test]
        public async Task ABodyThatStopsArrivingThrows()
        {
            using var client = Client(() => new HttpResponseMessage
            {
                Content = new StreamContent(new Stalling("ACGT"u8.ToArray())) { Headers = { ContentLength = 400 } },
            });
            using var response = await client.SendAsync("https://example.test/a", "*/*", HttpCompletionOption.ResponseHeadersRead);
            Assert.That(response.Content.Headers.ContentLength, Is.EqualTo(400), "the service's headers are kept");
            await using var body = await response.Content.ReadAsStreamAsync();
            var buffer = new byte[16];

            Assert.That(await body.ReadAsync(buffer).AsTask().WaitAsync(patience), Is.EqualTo(4), "what did arrive is read");
            Assert.That(async () => await body.ReadAsync(buffer).AsTask().WaitAsync(patience), Throws.InstanceOf<IOException>());
        }

        // The ingest's parsers read synchronously.
        [Test]
        public async Task ASynchronousReadOfAStalledBodyThrowsToo()
        {
            using var client = Client(() => new HttpResponseMessage { Content = new StreamContent(new Stalling([])) });
            using var response = await client.SendAsync("https://example.test/a", "*/*", HttpCompletionOption.ResponseHeadersRead);
            await using var body = await response.Content.ReadAsStreamAsync();

            Assert.That(async () => await Task.Run(() => body.Read(new byte[16], 0, 16)).WaitAsync(patience), Throws.InstanceOf<IOException>());
        }

        [Test]
        public void ARefusedRequestIsNotRetriedAndItsResponseIsDisposed()
        {
            var content = new Disposal();
            int asked = 0;
            using var client = Client(() =>
            {
                asked++;
                return new HttpResponseMessage(HttpStatusCode.NotFound) { Content = content };
            });

            Assert.That(async () => await client.SendAsync("https://example.test/a", "*/*"), Throws.InstanceOf<InvalidOperationException>());
            Assert.That((asked, content.Disposed), Is.EqualTo((1, true)));
        }

        [Test]
        public async Task RetryAfterGivenAsADateIsWaitedFor()
        {
            var until = new[] { DateTimeOffset.UtcNow.AddSeconds(60), DateTimeOffset.UtcNow.AddHours(-1) };
            var waits = new List<TimeSpan>();
            int asked = 0;
            using var client = Client(() =>
            {
                if (asked == until.Length) return new HttpResponseMessage { Content = new StringContent("done") };
                var response = new HttpResponseMessage(HttpStatusCode.ServiceUnavailable);
                response.Headers.RetryAfter = new RetryConditionHeaderValue(until[asked++]);
                return response;
            }, waits);

            using var answer = await client.SendAsync("https://example.test/a", "*/*");

            Assert.That(await answer.Content.ReadAsStringAsync(), Is.EqualTo("done"));
            Assert.That(waits[0], Is.GreaterThan(TimeSpan.FromSeconds(30)).And.LessThanOrEqualTo(TimeSpan.FromSeconds(60)));
            Assert.That(waits[1], Is.EqualTo(TimeSpan.Zero), "a date already past");
        }

        private sealed class Answering(Func<HttpResponseMessage> answer) : HttpMessageHandler
        {
            protected override Task<HttpResponseMessage> SendAsync(HttpRequestMessage request, CancellationToken cancellationToken) => Task.FromResult(answer());
        }

        private sealed class Disposal : ByteArrayContent
        {
            public Disposal() : base([]) { }

            public bool Disposed { get; private set; }

            protected override void Dispose(bool disposing)
            {
                Disposed = true;
                base.Dispose(disposing);
            }
        }

        // Gives its bytes once and then nothing, as a connection that stays open without sending does.
        private sealed class Stalling(byte[] bytes) : Stream
        {
            private bool given = bytes.Length == 0;

            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }

            public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (!given)
                {
                    given = true;
                    bytes.CopyTo(buffer);
                    return bytes.Length;
                }
                await Task.Delay(Timeout.Infinite, cancellationToken);
                return 0;
            }

            public override Task<int> ReadAsync(byte[] buffer, int offset, int count, CancellationToken cancellationToken) =>
                ReadAsync(buffer.AsMemory(offset, count), cancellationToken).AsTask();

            public override int Read(byte[] buffer, int offset, int count) => ReadAsync(buffer.AsMemory(offset, count)).AsTask().GetAwaiter().GetResult();

            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();
        }
    }
}