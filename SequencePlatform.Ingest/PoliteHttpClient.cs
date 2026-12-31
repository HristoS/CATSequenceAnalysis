using System.Net;

namespace SequencePlatform.Ingest
{
    /// <summary>
    /// GETs started at least <c>minRequestInterval</c> apart, also when callers run in parallel, with 429/5xx and
    /// network errors retried on exponential backoff that honours Retry-After. Shared by the BV-BRC, NCBI and GTDB
    /// clients, none of which we want to load harder than a careful person would. A body asked for with
    /// <see cref="HttpCompletionOption.ResponseHeadersRead"/> fails with an <see cref="IOException"/> when nothing arrives for the idle
    /// timeout, since <see cref="HttpClient.Timeout"/> then covers the headers only.
    /// </summary>
    internal sealed class PoliteHttpClient : IDisposable
    {
        private const int maxAttempts = 5;
        private static readonly TimeSpan defaultIdleTimeout = TimeSpan.FromMinutes(2);

        private readonly HttpClient http;
        private readonly string serviceName;
        private readonly TimeSpan minRequestInterval;
        private readonly TimeSpan idleTimeout;
        private readonly Func<TimeSpan, Task> retryDelay;
        private readonly Lock slotLock = new();
        private DateTime nextSlotUtc = DateTime.MinValue;

        public PoliteHttpClient(string serviceName, string? contactEmail, TimeSpan minRequestInterval)
            : this(serviceName, contactEmail, minRequestInterval, new HttpClientHandler(), Task.Delay, defaultIdleTimeout)
        {
        }

        /// <summary>For tests: a handler that stands in for the service, and the wait between attempts to be seen rather than slept.</summary>
        internal PoliteHttpClient(string serviceName, string? contactEmail, TimeSpan minRequestInterval, HttpMessageHandler handler, Func<TimeSpan, Task> retryDelay, TimeSpan idleTimeout)
        {
            this.serviceName = serviceName;
            this.minRequestInterval = minRequestInterval;
            this.retryDelay = retryDelay;
            this.idleTimeout = idleTimeout;
            http = new HttpClient(handler) { Timeout = TimeSpan.FromMinutes(10) };
            var agent = "SequencePlatform.Ingest/0.1 (research test" + (contactEmail is null ? "" : $"; mailto:{contactEmail}") + ")";
            http.DefaultRequestHeaders.UserAgent.ParseAdd(agent);
        }

        public async Task<HttpResponseMessage> SendAsync(string url, string accept, HttpCompletionOption completion = HttpCompletionOption.ResponseContentRead)
        {
            for (int attempt = 1; ; attempt++)
            {
                var now = DateTime.UtcNow;
                var wait = ReserveSlot(now) - now;
                if (wait > TimeSpan.Zero) await Task.Delay(wait);

                using var request = new HttpRequestMessage(HttpMethod.Get, url);
                request.Headers.Accept.ParseAdd(accept);

                HttpResponseMessage? response = null;
                try
                {
                    response = await http.SendAsync(request, completion);
                    if (response.IsSuccessStatusCode)
                    {
                        if (completion == HttpCompletionOption.ResponseHeadersRead) await LimitIdleTimeAsync(response);
                        return response;
                    }
                    // Other 4xx won't succeed on retry; a distinct exception type keeps it out of the retry catch below.
                    if (response.StatusCode != HttpStatusCode.TooManyRequests && (int)response.StatusCode < 500)
                    {
                        using (response)
                            throw new InvalidOperationException($"{serviceName} returned {(int)response.StatusCode} for {url}");
                    }
                }
                catch (Exception e) when (e is HttpRequestException or TaskCanceledException && attempt < maxAttempts)
                {
                    Console.WriteLine($"  request failed ({e.Message}), retrying");
                }

                var retryAfter = response?.Headers.RetryAfter;
                response?.Dispose();
                if (attempt >= maxAttempts)
                    throw new HttpRequestException($"{serviceName} request failed after {maxAttempts} attempts: {url}");

                var backoff = retryAfter?.Delta ?? retryAfter?.Date - DateTimeOffset.UtcNow ?? TimeSpan.FromSeconds(Math.Pow(2, attempt));
                await retryDelay(backoff > TimeSpan.Zero ? backoff : TimeSpan.Zero);
            }
        }

        private async Task LimitIdleTimeAsync(HttpResponseMessage response)
        {
            var original = response.Content;
            var limited = new StreamContent(new IdleTimeoutStream(await original.ReadAsStreamAsync(), idleTimeout));
            foreach (var header in original.Headers) limited.Headers.TryAddWithoutValidation(header.Key, header.Value);
            response.Content = limited;
        }

        // Each caller takes its own slot before waiting, so parallel callers queue up rather than all waking at the same moment.
        internal DateTime ReserveSlot(DateTime nowUtc)
        {
            lock (slotLock)
            {
                var slot = nextSlotUtc > nowUtc ? nextSlotUtc : nowUtc;
                nextSlotUtc = slot + minRequestInterval;
                return slot;
            }
        }

        public void Dispose() => http.Dispose();

        // Each read gets the whole timeout, so a long download that keeps arriving is never cut off, nor is a slow consumer.
        private sealed class IdleTimeoutStream(Stream inner, TimeSpan idleTimeout) : Stream
        {
            private CancellationTokenSource idle = new();

            public override bool CanRead => true;
            public override bool CanSeek => false;
            public override bool CanWrite => false;
            public override long Length => throw new NotSupportedException();
            public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }

            public override async ValueTask<int> ReadAsync(Memory<byte> buffer, CancellationToken cancellationToken = default)
            {
                if (!idle.TryReset()) idle = new CancellationTokenSource();
                using var caller = cancellationToken.UnsafeRegister(source => ((CancellationTokenSource)source!).Cancel(), idle);
                idle.CancelAfter(idleTimeout);
                try
                {
                    return await inner.ReadAsync(buffer, idle.Token);
                }
                catch (OperationCanceledException e) when (!cancellationToken.IsCancellationRequested)
                {
                    throw new IOException($"The download stalled: nothing arrived for {idleTimeout.TotalSeconds:0.#} s.", e);
                }
            }

            public override Task<int> ReadAsync(byte[] buffer, int offset, int count, CancellationToken cancellationToken) =>
                ReadAsync(buffer.AsMemory(offset, count), cancellationToken).AsTask();

            public override int Read(byte[] buffer, int offset, int count) => ReadAsync(buffer.AsMemory(offset, count)).AsTask().GetAwaiter().GetResult();

            public override void Flush() { }
            public override long Seek(long offset, SeekOrigin origin) => throw new NotSupportedException();
            public override void SetLength(long value) => throw new NotSupportedException();
            public override void Write(byte[] buffer, int offset, int count) => throw new NotSupportedException();

            protected override void Dispose(bool disposing)
            {
                if (disposing)
                {
                    inner.Dispose();
                    idle.Dispose();
                }
                base.Dispose(disposing);
            }
        }
    }
}
