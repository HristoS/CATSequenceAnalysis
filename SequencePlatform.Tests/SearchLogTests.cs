using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    public class SearchLogTests
    {
        private static readonly SearchRequest similar = new(SearchKind.Similar, new CatalogueFilter(Kind: "virus", Provider: "log"), 20, LengthRatio: 0.5);

        // Random DNA with a replication-like GC skew and its origin at the middle, so the query is rotated (OriginRotationTests).
        private static string SkewedFromMiddle(int length, int seed)
        {
            var chars = Generator.GetRandomDNA(length, seed).ToCharArray();
            var rng = new Random(seed + 1);
            for (int i = 0; i < chars.Length; i++)
                if (rng.NextDouble() < 0.1)
                    chars[i] = i < length / 2 ? (chars[i] == 'C' ? 'G' : chars[i]) : (chars[i] == 'G' ? 'C' : chars[i]);
            var dna = new string(chars);
            return dna[(length / 2)..] + dna[..(length / 2)];
        }

        private static void AssertSameLadder(ZCurveProfileLadder? actual, ZCurveProfileLadder? expected)
        {
            Assert.That(actual is null, Is.EqualTo(expected is null));
            if (expected is null) return;
            foreach (var factor in expected.Factors)
                Assert.That(actual!.Level(factor).Windows, Is.EqualTo(expected.Level(factor).Windows), $"level x{factor}");
        }

        // Migration 0033, the author's decision of 2026-12-30: the query protein is the search's input, not its result, so it lives only until
        // the search has run. The claim is "not retained", so the test proves both halves — that it is there while the job is unfinished (the
        // worker is a different process and needs it for ShiftedGeneScore) and that nothing keeps it afterwards.
        [Test]
        public async Task AProteinJobHoldsItsQueryLettersOnlyUntilItHasRun()
        {
            var protein = ZCurveGeneProfile.Translate(Generator.GetRandomDNA(900, seed: 33)).Replace('*', 'A');
            var query = ProteinQuery.FromProtein(protein, ProteinQuery.StandardCode, GeneLayer.Residue);
            var request = new SearchRequest(SearchKind.Protein, new CatalogueFilter(Provider: "log"), 20, GeneticCode: ProteinQuery.StandardCode);

            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, query, protein);
            var queued = await SearchLog.ProteinQueryWithLettersAsync(ThrowawayDatabase.DataSource, id);
            Assert.That(queued.Protein, Is.EqualTo(protein), "the worker gets the letters while the job is unfinished");
            Assert.That(queued.Query!.Axes, Is.EqualTo(query.Axes), "and the same windows as before");

            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, id, new ProteinSearchResult([], 7, false)), Is.True);
            var after = await SearchLog.ProteinQueryWithLettersAsync(ThrowawayDatabase.DataSource, id);
            Assert.That(after.Protein, Is.Null, "the letters go with the statement that marks the run done");
            Assert.That(after.Query, Is.Not.Null, "the windows and the result stay for their 30 days");

            // A job whose worker stopped between claiming it and finishing it keeps its letters until the sweep, not until D7.
            var abandoned = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, query, protein);
            Assert.That(await SearchLog.SweepProteinsAsync(ThrowawayDatabase.DataSource, DateTimeOffset.UtcNow - TimeSpan.FromHours(1)), Is.Zero,
                "a job queued a moment ago is not swept");
            // An hour ahead, so the database's clock and this machine's needn't agree; other fixtures may have left queued jobs too.
            Assert.That(await SearchLog.SweepProteinsAsync(ThrowawayDatabase.DataSource, DateTimeOffset.UtcNow + TimeSpan.FromHours(1)), Is.GreaterThanOrEqualTo(1));
            Assert.That((await SearchLog.ProteinQueryWithLettersAsync(ThrowawayDatabase.DataSource, abandoned)).Protein, Is.Null);
            Assert.That((await SearchLog.GetAsync(ThrowawayDatabase.DataSource, abandoned))!.Status, Is.EqualTo(SearchStatus.Queued),
                "the sweep takes the letters, not the search");
        }

        [Test]
        public async Task EveryWayAProteinJobEndsDeletesItsLetters()
        {
            var protein = ZCurveGeneProfile.Translate(Generator.GetRandomDNA(900, seed: 34)).Replace('*', 'A');
            var request = new SearchRequest(SearchKind.Protein, new CatalogueFilter(Provider: "log"), 20, GeneticCode: ProteinQuery.StandardCode);
            var dataSource = ThrowawayDatabase.DataSource;
            // Read from the column itself: ProteinQueryWithLettersAsync answers null for an expired run whatever the column holds.
            async Task<string?> StoredAsync(Guid id)
            {
                await using var command = dataSource.CreateCommand("select query_protein from search_run where public_id = $1");
                command.Parameters.AddWithValue(id);
                return await command.ExecuteScalarAsync() as string;
            }
            async Task<Guid> QueueAsync(GeneLayer layer = GeneLayer.Residue, string? letters = null) =>
                await SearchLog.EnqueueAsync(dataSource, request, ProteinQuery.FromProtein(protein, layer: layer), letters ?? protein);

            var failed = await QueueAsync();
            Assert.That(await StoredAsync(failed), Is.EqualTo(protein), "held while it waits");
            Assert.That(await SearchLog.FailAsync(dataSource, failed, "no stored level"), Is.True);
            Assert.That(await StoredAsync(failed), Is.Null, "failed");

            var expired = await QueueAsync();
            Assert.That(await SearchLog.ExpireAsync(dataSource, expired), Is.True);
            Assert.That(await StoredAsync(expired), Is.Null, "expired or deleted by its owner");

            var stuck = await QueueAsync();
            await using (var command = dataSource.CreateCommand(
                "update search_run set status = 'running', started_at = now() - interval '2 hours', attempts = 1 where public_id = $1"))
            {
                command.Parameters.AddWithValue(stuck);
                await command.ExecuteNonQueryAsync();
            }
            await SearchLog.RequeueStuckAsync(dataSource, DateTimeOffset.UtcNow - TimeSpan.FromHours(1));
            Assert.That(await StoredAsync(stuck), Is.EqualTo(protein), "a requeued job still needs them");
            await using (var command = dataSource.CreateCommand(
                "update search_run set status = 'running', started_at = now() - interval '2 hours', attempts = 3 where public_id = $1"))
            {
                command.Parameters.AddWithValue(stuck);
                await command.ExecuteNonQueryAsync();
            }
            await SearchLog.RequeueStuckAsync(dataSource, DateTimeOffset.UtcNow - TimeSpan.FromHours(1));
            Assert.That((await SearchLog.GetAsync(dataSource, stuck))!.Status, Is.EqualTo(SearchStatus.Failed));
            Assert.That(await StoredAsync(stuck), Is.Null, "given up on");

            Assert.That(await StoredAsync(await QueueAsync(GeneLayer.Codon)), Is.Null, "the codon layer's score doesn't use them, so its jobs hold none");
            Assert.That(await StoredAsync(await QueueAsync(letters: protein.ToLowerInvariant().Insert(60, "\r\n") + "*\r\n")), Is.EqualTo(protein),
                "stored as the windows were built from them");
        }

        [Test]
        public async Task JobRebuildsTheQueryExactlyWithoutTheDna()
        {
            var query = QueryProfile.FromSequence(SkewedFromMiddle(600_123, seed: 1));
            Assert.That(query.Rotated, Is.Not.Null, "the test needs a rotated query");

            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);
            var restored = (await SearchLog.QueryAsync(ThrowawayDatabase.DataSource, id))!;
            var run = (await SearchLog.GetAsync(ThrowawayDatabase.DataSource, id))!;

            Assert.That((restored.LengthBp, restored.Sha256, restored.ReverseSha256), Is.EqualTo((600_123L, query.Sha256, query.ReverseSha256)));
            AssertSameLadder(restored.Forward, query.Forward);
            AssertSameLadder(restored.Reverse, query.Reverse);
            AssertSameLadder(restored.Rotated, query.Rotated);
            AssertSameLadder(restored.RotatedReverse, query.RotatedReverse);
            Assert.That((run.Status, run.Request, run.QueryLengthBp), Is.EqualTo((SearchStatus.Queued, similar, 600_123L)));
            Assert.That((run.ExpiresAt - run.CreatedAt).TotalDays, Is.EqualTo(30).Within(1 / 24.0), "D7; a DST change shifts a calendar day by an hour");
            Assert.That((run.StartedAt, run.CompletedAt, run.WindowSize), Is.EqualTo(((DateTimeOffset?)null, (DateTimeOffset?)null, (int?)null)));
        }

        [Test]
        public async Task ProfileUploadJobHasNoHashAndOneStrand()
        {
            var forward = new ZCurveWindowedProfile(Generator.GetRandomDNA(20_000, seed: 2));
            var request = new SearchRequest(SearchKind.Localize, new CatalogueFilter(), 5, WithinSequenceId: 42);

            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, QueryProfile.FromProfiles(forward, null));
            var restored = (await SearchLog.QueryAsync(ThrowawayDatabase.DataSource, id))!;

            Assert.That((restored.LengthBp, restored.Sha256, restored.ReverseSha256, restored.Reverse), Is.EqualTo((20_000L, (byte[]?)null, (byte[]?)null, (ZCurveProfileLadder?)null)));
            Assert.That(restored.Forward.Fine.Windows, Is.EqualTo(forward.ToHalfPrecision().Windows), "rounded as stored levels are");
            Assert.That((await SearchLog.GetAsync(ThrowawayDatabase.DataSource, id))!.Request, Is.EqualTo(request));
        }

        [Test]
        public async Task SimilarityResultReadsBackListByListInPages()
        {
            var ids = new List<long>();
            for (int i = 0; i < 5; i++) ids.Add(await ThrowawayDatabase.InsertRecordAsync("log-similar", $"s{i}", 30_000));
            var ranked = new[]
            {
                new SimilarityHit(ids[0], 1, Strand.Reverse, new PValue(-4.5, PValueKind.Bound), -0.2, SharedNeighbours: 17, Rotated: true),
                new SimilarityHit(ids[1], 0.91, Strand.Forward, new PValue(-2.25, PValueKind.Empirical), 1.5, SharedNeighbours: 3),
                new SimilarityHit(ids[2], 0.88, Strand.Forward),
            };
            var result = new SimilarityResult(2_000, new LengthRange(15_000, 60_001), ranked, 214,
                new[] { (ids[0], Strand.Reverse) }, new[] { ids[3], ids[4] }, FewWindows: true, NeighbourRanked: true);
            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, QueryProfile.FromSequence(Generator.GetRandomDNA(30_000, seed: 3)));

            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, id, result), Is.True);

            var run = (await SearchLog.GetAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That((run.Status, run.WindowSize, run.Lengths, run.RankedTotal, run.Candidates, run.WeakSignal, run.NeighbourRanked),
                Is.EqualTo((SearchStatus.Done, (int?)2_000, (LengthRange?)new LengthRange(15_000, 60_001), (int?)214, (int?)null, (bool?)true, (bool?)true)));
            Assert.That(run.CompletedAt, Is.Not.Null);

            var all = await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.Ranked);
            Assert.That(all.Select(h => new SimilarityHit(h.SequenceId, h.Score!.Value, h.Strand!.Value, h.P, h.Log10E, h.SharedNeighbours, h.Rotated)),
                Is.EqualTo(ranked));
            Assert.That(all.Select(h => h.Position), Is.EqualTo(new[] { 1, 2, 3 }));
            var page = await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.Ranked, afterPosition: 1, limit: 1);
            Assert.That(page.Select(h => h.SequenceId), Is.EqualTo(new[] { ids[1] }));
            Assert.That(await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.Identical),
                Is.EqualTo(new[] { new StoredHit(HitList.Identical, 1, ids[0], Strand.Reverse) }));
            Assert.That(await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.NotComparable),
                Is.EqualTo(new[] { new StoredHit(HitList.NotComparable, 1, ids[3]), new StoredHit(HitList.NotComparable, 2, ids[4]) }));
            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, id, result), Is.False, "a done run isn't written twice");
        }

        [Test]
        public async Task LocalizationResultKeepsOffsetsAndCoarseScores()
        {
            var source = await ThrowawayDatabase.InsertRecordAsync("log-localize", "l0", 400_000, "bacterium");
            var other = await ThrowawayDatabase.InsertRecordAsync("log-localize", "l1", 300_000, "bacterium");
            var hits = new[]
            {
                new LocalizationHit(source, 123_500, Strand.Reverse, 0.97, 0.93, new PValue(-3, PValueKind.Empirical), -1),
                new LocalizationHit(other, 0, Strand.Forward, 0.71, 0.75),
            };
            var request = new SearchRequest(SearchKind.Localize, new CatalogueFilter(Kind: "bacterium"), 20);
            var id = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, request, QueryProfile.FromSequence(Generator.GetRandomDNA(10_000, seed: 4)));

            await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, id, new LocalizationResult(2_000, 812, hits, Array.Empty<long>(), WeakSignal: false));

            var run = (await SearchLog.GetAsync(ThrowawayDatabase.DataSource, id))!;
            Assert.That((run.WindowSize, run.Candidates, run.Lengths, run.RankedTotal, run.WeakSignal, run.NeighbourRanked),
                Is.EqualTo(((int?)2_000, (int?)812, (LengthRange?)null, (int?)null, (bool?)false, (bool?)null)));
            var stored = await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.Ranked);
            Assert.That(stored.Select(h => new LocalizationHit(h.SequenceId, h.OffsetBp!.Value, h.Strand!.Value, h.Score!.Value, h.CoarseScore!.Value, h.P, h.Log10E)),
                Is.EqualTo(hits));
            Assert.That(await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.NotComparable), Is.Empty);
        }

        [Test]
        public async Task ExpiryKeepsOnlyHashLengthAndSummary()
        {
            var record = await ThrowawayDatabase.InsertRecordAsync("log-expiry", "e0", 30_000);
            var query = QueryProfile.FromSequence(Generator.GetRandomDNA(30_000, seed: 5));
            var result = new SimilarityResult(500, new LengthRange(15_000, 60_001), new[] { new SimilarityHit(record, 0.9, Strand.Forward) }, 1,
                Array.Empty<(long, Strand)>(), Array.Empty<long>(), FewWindows: false);
            var due = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);
            var deleted = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);
            var kept = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);
            foreach (var id in new[] { due, deleted, kept }) await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, id, result);
            await using (var backdate = ThrowawayDatabase.DataSource.CreateCommand("update search_run set expires_at = now() - interval '1 second' where public_id = $1"))
            {
                backdate.Parameters.AddWithValue(due);
                await backdate.ExecuteNonQueryAsync();
            }

            Assert.That(await SearchLog.ExpireAsync(ThrowawayDatabase.DataSource, deleted), Is.True);
            Assert.That(await SearchLog.ExpireAsync(ThrowawayDatabase.DataSource, deleted), Is.False, "already expired");
            Assert.That(await SearchLog.ExpireDueAsync(ThrowawayDatabase.DataSource), Is.EqualTo(1));

            foreach (var id in new[] { due, deleted })
            {
                var run = (await SearchLog.GetAsync(ThrowawayDatabase.DataSource, id))!;
                Assert.That((run.Status, run.QueryLengthBp, run.WindowSize, run.RankedTotal), Is.EqualTo((SearchStatus.Expired, 30_000L, (int?)500, (int?)1)));
                Assert.That(await SearchLog.QueryAsync(ThrowawayDatabase.DataSource, id), Is.Null);
                Assert.That(await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, id, HitList.Ranked), Is.Empty);
            }
            await using (var hash = ThrowawayDatabase.DataSource.CreateCommand(
                "select query_sha256 = $2 and query_reverse_sha256 = $3 from search_run where public_id = $1"))
            {
                hash.Parameters.AddWithValue(due);
                hash.Parameters.AddWithValue(query.Sha256!);
                hash.Parameters.AddWithValue(query.ReverseSha256!);
                Assert.That(await hash.ExecuteScalarAsync(), Is.True, "D7 keeps the hashes");
            }
            Assert.That((await SearchLog.GetAsync(ThrowawayDatabase.DataSource, kept))!.Status, Is.EqualTo(SearchStatus.Done));
            Assert.That(await SearchLog.HitsAsync(ThrowawayDatabase.DataSource, kept, HitList.Ranked), Has.Count.EqualTo(1));
        }

        [Test]
        public async Task ExpiredOrFailedJobTakesNoResult()
        {
            var query = QueryProfile.FromSequence(Generator.GetRandomDNA(30_000, seed: 6));
            var result = new SimilarityResult(500, new LengthRange(15_000, 60_001), Array.Empty<SimilarityHit>(), 0,
                Array.Empty<(long, Strand)>(), Array.Empty<long>(), FewWindows: false);
            var expired = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);
            var failed = await SearchLog.EnqueueAsync(ThrowawayDatabase.DataSource, similar, query);

            await SearchLog.ExpireAsync(ThrowawayDatabase.DataSource, expired);
            Assert.That(await SearchLog.FailAsync(ThrowawayDatabase.DataSource, failed, "no stored level"), Is.True);

            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, expired, result), Is.False, "a DELETE during the run wins");
            Assert.That(await SearchLog.SaveAsync(ThrowawayDatabase.DataSource, failed, result), Is.False);
            var run = (await SearchLog.GetAsync(ThrowawayDatabase.DataSource, failed))!;
            Assert.That((run.Status, run.Error), Is.EqualTo((SearchStatus.Failed, "no stored level")));
            Assert.That(await SearchLog.GetAsync(ThrowawayDatabase.DataSource, Guid.NewGuid()), Is.Null);
        }
    }
}
