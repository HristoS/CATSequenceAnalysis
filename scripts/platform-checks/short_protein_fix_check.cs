#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Short protein fix check (2026-12-31): step 1 of the card "the shifted score for proteins under 100 aa" (docs/platform/README.md). The shifted
// score (ShiftedGeneScore, each window free to slide up to 50 residues) loses the right family for proteins of 50-66 aa: it can slide every window
// off the protein, where it reads empty, and an empty window is the same point for every query, so the same few genes without a family win for
// all of them (results/README.md section 2, the learned-metric entry, step 3). Which fix is worth confirming on a fresh draw?
// Arms, all on the best 200 of the first pass, scored as ProteinSearch.Rescore scores them:
//   0 the first pass alone, which is what "no shifts under 100 aa" gives these proteins;
//   1 the shifted score as it is (the platform's, local only);
//   2 the shifted score with no window allowed to be entirely empty (every shift must leave a window some of its bases inside the protein);
//   3 the shifted score with at most half of a window allowed to be empty;
//   4 the shifted score limited to +-10 residues (a control, not a candidate).
// Reading nothing outside the protein at all is not an arm: it would forbid a moved start, the first window reading a few residues before the
// protein, which is what shifts are for (WithItsLettersAQueryForgivesAMovedStart).
// Queries: the whole proteins metric_catalogue_check.cs --draw wrote (never DNA), read from its TSV, so a fresh draw is judged by the same code.
// Genes of PGF_08225224, BV-BRC's "hypothetical protein" family, are left out (--keep-hypothetical keeps them): it is no homology class.
// --bands picks the length bands (0 = 50-99 aa, 1 = 100-166, 2 = 167-332, 3 = 333-499, 4 = 500+; default 0,1,2, since a window of 67 residues or
// more cannot be slid entirely off a protein by 50, so arm 2 is today's shifted score from 335 aa up and only arm 3 can differ there).
// Tiers, as metric_catalogue_check.cs: own gene kept (the exact gene is in the catalogue: right family first, right gene first), species removed
// and genus removed (family top-1 over the queries whose family is still among the genes left).
//
// Rule for choosing among the arms, fixed before the first run. Paired, 95% interval from resampling the query genomes (10,000).
//   Eligible: in the 50-99 aa band, against the first pass, right family first with the own gene kept loses at most 0.5 point and genus-removed
//   family top-1 loses at most 1.0 point, and against today's shifted score right family first with the own gene kept gains at least +4.0 points
//   with the interval above 0 (the card's stop criterion). Arms 2 and 3 must also leave the 100-166 and 167-332 aa bands alone: against today's
//   shifted score right family first changes by at most 0.5 point and genus-removed family top-1 loses at most 1.0 point. Arm 4 is never eligible.
//   Chosen: arm 0, the simplest (one condition, no null to rebuild), unless arm 2 or 3 is eligible and beats arm 0 at 67-99 aa by at least +1.0
//   point of genus-removed family top-1 with the interval above 0, which means keeping the shifts pays; then the one that beats it by more.
//   If no arm is eligible the fix stops. Nothing is built from this: the choice goes to a fresh draw (step 2).
// Checks that void the run: the library's unshifted score equals the first pass for every rescored gene; this file's recurrence with every shift
// allowed equals the library's shifted score for every rescored gene (1e-9); ProteinSearch.SearchAsync returns the same best gene and score as
// arms 0 and 1 on a sample of the queries; the own gene is among the first pass's best 200 for at least 99% of the queries.
//
// Run from the repo root with SEQUENCE_PLATFORM_DB set (never printed):
//   dotnet run -c Release scripts/platform-checks/short_protein_fix_check.cs -- <queries.tsv> [output.csv] [--bands 0,1,2] [--searches n] [--limit n] [--keep-hypothetical]
const int seed = 20261105, resamples = 10_000, shortlist = ShiftedGeneScore.RescoreTop, maxShift = ShiftedGeneScore.Range, hypotheticalFamily = 8225224;
const int stride = ZCurveResidueProfile.QueryStride, shifts = 2 * maxShift + 1;
const double lossAllowed = 0.5, genusLossAllowed = 1.0, gainNeeded = 4.0, keepGain = 1.0;
string[] armNames = ["first pass (no shifts)", "shifted, today", "shifted, no window entirely empty", "shifted, at most half of a window empty", "shifted, +-10 (control)"];
string[] tierNames = ["own gene kept", "species removed", "genus removed"];
string[] bandNames = ["50-99 aa", "100-166 aa", "167-332 aa", "333-499 aa", "500+ aa"];
static int BandOf(int residues) => residues < 100 ? 0 : residues < 167 ? 1 : residues < 333 ? 2 : residues < 500 ? 3 : 4;
string Option(string name, string fallback)
{
    int at = Array.IndexOf(args, name);
    return at >= 0 && at + 1 < args.Length ? args[at + 1] : fallback;
}

if (args.Length < 1 || args[0].StartsWith("--"))
{
    Console.WriteLine("usage: <queries.tsv> [output.csv] [--bands 0,1,2] [--searches n] [--limit n] [--keep-hypothetical]");
    return 1;
}
string queryFile = args[0];
var output = args.Length > 1 && !args[1].StartsWith("--") ? args[1] : "ShortProteinFix_Check.csv";
var bands = Option("--bands", "0,1,2").Split(',').Select(int.Parse).ToHashSet();
int searchesPerBand = int.Parse(Option("--searches", "2")), limit = int.Parse(Option("--limit", "0"));
bool keepHypothetical = args.Contains("--keep-hypothetical");
// The machine is shared and the pass takes every core for a while, so this process yields to the others.
Process.GetCurrentProcess().PriorityClass = ProcessPriorityClass.BelowNormal;
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
var watch = Stopwatch.StartNew();

var taxa = new Dictionary<long, Taxon>();
await using (var command = dataSource.CreateCommand(
    "select r.id, r.source_id, r.tax_species, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id where s.owner_id is null"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        taxa[reader.GetInt64(0)] = new Taxon(reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3),
            reader.GetString(4));

var queries = new List<Query>();
var storedGenes = new Dictionary<long, ZCurveResidueProfile?>();
int gone = 0, moved = 0, notQueries = 0, hypothetical = 0;
foreach (var fields in File.ReadLines(queryFile).Where(l => l.Length > 0).Select(l => l.Split('\t')))
{
    long id = long.Parse(fields[2], CultureInfo.InvariantCulture);
    int start = int.Parse(fields[3], CultureInfo.InvariantCulture), end = int.Parse(fields[4], CultureInfo.InvariantCulture);
    bool reverse = fields[5] == "1";
    int geneticCode = int.Parse(fields[6], CultureInfo.InvariantCulture), family = int.Parse(fields[8], CultureInfo.InvariantCulture);
    string protein = fields[9];
    if (!bands.Contains(BandOf(protein.Length))) continue;
    if (!keepHypothetical && family == hypotheticalFamily)
    {
        hypothetical++;
        continue;
    }
    if (!taxa.TryGetValue(id, out var taxon)) { gone++; continue; }
    if (!storedGenes.TryGetValue(id, out var profile)) storedGenes[id] = profile = await GeneProfiles.ReadResidueAsync(dataSource, id);
    int gene = profile is null ? -1 : IndexOf(profile.Genes, start, end, reverse);
    if (gene < 0) { gone++; continue; }
    if (profile!.Genes[gene].Family != family) { moved++; continue; }
    ProteinQuery asked;
    try
    {
        asked = ProteinQuery.FromProtein(protein, geneticCode, GeneLayer.Residue);
    }
    catch (ArgumentException)
    {
        notQueries++;
        continue;
    }
    queries.Add(new Query(BandOf(protein.Length), protein, geneticCode, id, taxon, profile.Genes[gene], ZCurveResidueProfile.QueryFromFeatures(asked.Axes),
        ProteinSearch.CandidateRule(asked), GeneProfiles.BucketsFor(protein.Length, ProteinSearch.LengthBand).ToHashSet(),
        [true, taxon.Species is not null, taxon.Genus is not null]));
}
if (limit > 0 && queries.Count > limit) queries = queries.Take(limit).ToList();
Console.WriteLine($"{queries.Count} queries from {queries.Select(q => q.Taxon.Accession).Distinct().Count()} genomes (bands {string.Join(",", bands.Order())}: " +
    $"{string.Join(" / ", Enumerable.Range(0, bandNames.Length).Select(b => queries.Count(q => q.Band == b)))} by band); {hypothetical} hypothetical proteins left out, " +
    $"{gone} left out because their gene is gone, {moved} because its PGfam changed, {notQueries} refused as queries");

static int IndexOf(IReadOnlyList<ZCurveGeneProfile.Gene> genes, int start, int end, bool reverse) =>
    Enumerable.Range(0, genes.Count).FirstOrDefault(g => genes[g].Start == start && genes[g].End == end && genes[g].Reverse == reverse, -1);

bool Allowed(Query query, Taxon candidate, int tier) => tier switch
{
    0 => true,
    1 => candidate.Source != query.Taxon.Source && (candidate.Species is null || candidate.Species != query.Taxon.Species),
    _ => candidate.Source != query.Taxon.Source && (candidate.Genus is null || candidate.Genus != query.Taxon.Genus),
};

// One pass over the residue rows in the buckets the queries need. Every worker sees every row and keeps its own queries' shortlists.
var lists = queries.Select(_ => Enumerable.Range(0, tierNames.Length).Select(_ => new Shortlist()).ToArray()).ToArray();
async Task PassAsync()
{
    var needed = queries.SelectMany(q => q.Buckets).Distinct().Select(b => (short)b).ToArray();
    int workerCount = Environment.ProcessorCount;
    var mine = Enumerable.Range(0, workerCount).Select(w => Enumerable.Range(0, queries.Count).Where(q => q % workerCount == w).ToArray()).ToArray();
    var queues = Enumerable.Range(0, workerCount).Select(_ => new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(64)).ToArray();
    var failures = new ConcurrentBag<Exception>();
    var workers = Enumerable.Range(0, workerCount).Select(w => Task.Run(() =>
    {
        var genes = Array.Empty<ZCurveGeneProfile.Gene>();
        long id = 0;
        Taxon candidate = null!;
        int q = 0, payloadAt = 0;
        byte[] row = [];
        var wanted = mine[w].SelectMany(i => queries[i].Buckets).ToHashSet();
        Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
        {
            var query = queries[q];
            var hit = new Hit(id, gene.Start, gene.End, gene.Reverse, gene.Chromosome, gene.Family, score);
            sbyte[]? levels = null;
            for (int t = 0; t < tierNames.Length; t++)
            {
                if (!query.Applies[t] || !Allowed(query, candidate, t)) continue;
                var list = lists[q][t];
                list.Scored++;
                if (gene.Family == query.Truth.Family) list.SameFamily++;
                if (list.Heap.Count >= shortlist && list.Heap.TryPeek(out _, out var worst) && Order.WorseFirst.Compare(hit, worst) <= 0) continue;
                levels ??= ZCurveResidueProfile.QueryFromStored(row.AsSpan(payloadAt + gene.FirstWindow * ZCurveResidueProfile.WindowBytes,
                    gene.WindowCount * ZCurveResidueProfile.WindowBytes));
                var kept = new Entry(hit, levels);
                if (list.Heap.Count < shortlist) list.Heap.Enqueue(kept, hit);
                else list.Heap.EnqueueDequeue(kept, hit);
            }
        };
        foreach (var (rowId, bucket, payload) in queues[w].GetConsumingEnumerable())
        {
            if (!failures.IsEmpty || !wanted.Contains(bucket) || !taxa.TryGetValue(rowId, out candidate!)) continue;
            try
            {
                int geneCount = ZCurveGeneProfile.GeneCountOf(payload);
                if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
                payloadAt = ZCurveResidueProfile.PayloadOffsetOf(payload, genes.AsSpan(0, geneCount));
                (id, row) = (rowId, payload);
                foreach (int i in mine[w])
                {
                    if (!queries[i].Buckets.Contains(bucket)) continue;
                    q = i;
                    ZCurveResidueProfile.ScoreRow(payload, queries[i].Packed, genes, queries[i].Candidate, keep);
                }
            }
            catch (Exception e)
            {
                failures.Add(e);
            }
        }
    })).ToArray();

    long rowsRead = 0;
    try
    {
        await using var command = dataSource.CreateCommand(
            $"select sequence_id, bucket, payload from {GeneProfiles.TableOf(GeneLayer.Residue)} where bucket = any($1) and window_count > 0");
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(needed);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync() && failures.IsEmpty)
        {
            var item = (reader.GetInt64(0), (int)reader.GetInt16(1), reader.GetFieldValue<byte[]>(2));
            foreach (var queue in queues) queue.Add(item);
            if (++rowsRead % 200_000 == 0) Console.WriteLine($"  {rowsRead:N0} rows read, {watch.Elapsed.TotalSeconds:F0} s");
        }
    }
    finally
    {
        foreach (var queue in queues) queue.CompleteAdding();
    }
    await Task.WhenAll(workers);
    if (!failures.IsEmpty) throw new AggregateException(failures);
    Console.WriteLine($"scoring pass: {rowsRead:N0} rows, {watch.Elapsed.TotalSeconds:F0} s since the start");
}
await PassAsync();

// ShiftedGeneScore's recurrence over a table of distances, a free first window and perResidue a residue between windows, with the shifts
// `allowed` (null: all) the only ones a window may take.
static double Programme(double[] table, int windows, int shifts, double perResidue, bool[]? allowed)
{
    var best = new double[shifts];
    var up = new double[shifts];
    var down = new double[shifts];
    for (int s = 0; s < shifts; s++) best[s] = allowed is null || allowed[s] ? table[s] : double.PositiveInfinity;
    for (int w = 1; w < windows; w++)
    {
        double rising = double.PositiveInfinity, falling = double.PositiveInfinity;
        for (int s = 0; s < shifts; s++)
        {
            rising = Math.Min(best[s], rising + perResidue);
            up[s] = rising;
        }
        for (int s = shifts - 1; s >= 0; s--)
        {
            falling = Math.Min(best[s], falling + perResidue);
            down[s] = falling;
        }
        for (int s = 0; s < shifts; s++)
            best[s] = allowed is null || allowed[w * shifts + s] ? table[w * shifts + s] + Math.Min(up[s], down[s]) : double.PositiveInfinity;
    }
    return 1 - best.Min() / windows;
}

// The gene an arm puts first, by the platform's own order on the arm's scores (ProteinSearch's worseFirst); -1 if no score counts.
static int WinnerOf(Entry[] ordered, double[] armScores)
{
    int best = -1;
    for (int i = 0; i < ordered.Length; i++)
    {
        if (double.IsNaN(armScores[i]) || double.IsNegativeInfinity(armScores[i])) continue;
        if (best < 0 || Order.WorseFirst.Compare(ordered[i].Hit with { Score = armScores[i] }, ordered[best].Hit with { Score = armScores[best] }) > 0) best = i;
    }
    return best;
}

Outcome Evaluate(int q)
{
    var query = queries[q];
    var outcome = new Outcome();
    var letters = ProteinQuery.Letters(query.Protein);
    int length = letters.Length;
    string code = query.GeneticCode == ProteinQuery.MycoplasmaCode ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode;
    var atShifts = ShiftedGeneScore.AtShifts(letters, maxShift, code);
    var unshifted = atShifts[maxShift];
    int windows = unshifted.Length / stride;
    var scorer = new ShiftedGeneScore(maxShift, windows);
    int windowBases = ZCurveGeneProfile.WindowOf(length);
    // Which shifts leave a window some of its bases inside the protein (arm 2), at least half of them (arm 3), and which are within 10 (arm 4).
    var notEmpty = new bool[windows * shifts];
    var notMostlyEmpty = new bool[windows * shifts];
    var near = new bool[windows * shifts];
    for (int w = 0; w < windows; w++)
        for (int s = 0; s < shifts; s++)
        {
            int inside = 0;
            for (int i = w * windowBases; i < (w + 1) * windowBases; i++)
            {
                int r = i / 2 + s - maxShift;
                if (r >= 0 && r < length) inside++;
            }
            notEmpty[w * shifts + s] = inside > 0;
            notMostlyEmpty[w * shifts + s] = 2 * inside >= windowBases;
            near[w * shifts + s] = Math.Abs(s - maxShift) <= 10;
        }
    var table = new double[windows * shifts];
    for (int t = 0; t < tierNames.Length; t++)
    {
        outcome.Applies[t] = query.Applies[t];
        if (!query.Applies[t]) continue;
        var list = lists[q][t];
        outcome.Reachable[t] = list.SameFamily > 0;
        var ordered = list.Heap.UnorderedItems.Select(x => x.Element).OrderByDescending(e => e.Hit, Order.WorseFirst).ToArray();
        var scores = Enumerable.Range(0, Outcome.Arms).Select(_ => new double[ordered.Length]).ToArray();
        for (int i = 0; i < ordered.Length; i++)
        {
            var stored = ordered[i].Windows;
            double first = ordered[i].Hit.Score;
            scores[0][i] = first;
            int common = ShiftedGeneScore.CommonWindows(unshifted, stored);
            if (common == 0)
            {
                // ProteinSearch.Rescore leaves such a gene as it was.
                for (int arm = 1; arm < Outcome.Arms; arm++) scores[arm][i] = first;
                continue;
            }
            scorer.Measure(atShifts, stored, common);
            if (scorer.Unshifted() != first) outcome.LibraryOff = true;
            double library = scorer.Score();
            for (int w = 0; w < common; w++)
                for (int s = 0; s < shifts; s++)
                {
                    var level = atShifts[s];
                    int codonSquared = 0, residueSquared = 0;
                    for (int f = 0; f < ZCurveResidueProfile.CodonCount; f++)
                    {
                        int d = level[w * stride + f] - stored[w * stride + f];
                        codonSquared += d * d;
                    }
                    for (int n = 0; n < ZCurveResidueProfile.ResidueCount; n++)
                    {
                        int d = level[w * stride + ZCurveResidueProfile.ResidueLane + n] - stored[w * stride + ZCurveResidueProfile.ResidueLane + n];
                        residueSquared += d * d;
                    }
                    table[w * shifts + s] = Math.Sqrt(ZCurveResidueProfile.CodonStep * ZCurveResidueProfile.CodonStep * codonSquared
                        + ZCurveResidueProfile.ResidueStep * ZCurveResidueProfile.ResidueStep * residueSquared);
                }
            scores[1][i] = library;
            if (Math.Abs(Programme(table, common, shifts, ShiftedGeneScore.PerResidue, null) - library) > 1e-9) outcome.ProgrammeOff++;
            scores[2][i] = Programme(table, common, shifts, ShiftedGeneScore.PerResidue, notEmpty);
            scores[3][i] = Programme(table, common, shifts, ShiftedGeneScore.PerResidue, notMostlyEmpty);
            scores[4][i] = Programme(table, common, shifts, ShiftedGeneScore.PerResidue, near);
            // Since 2026-12-31 the search itself slides a protein under 100 aa at most ShortRange residues, so arm 4 must equal what it scores.
            if (length < ShiftedGeneScore.ShortResidues
                && Math.Abs(scorer.Score(ShiftedGeneScore.PerResidue, ShiftedGeneScore.StartCost, ShiftedGeneScore.RangeFor(length)) - scores[4][i]) > 1e-9)
                outcome.ShortOff++;
        }

        var winners = Enumerable.Range(0, Outcome.Arms).Select(arm => WinnerOf(ordered, scores[arm])).ToArray();
        for (int arm = 0; arm < Outcome.Arms; arm++)
            outcome.FamilyFirst[t][arm] = winners[arm] >= 0 && ordered[winners[arm]].Hit.Family == query.Truth.Family;
        if (t != 0) continue;
        int own = Array.FindIndex(ordered, e => e.Hit.Id == query.SequenceId && e.Hit.Start == query.Truth.Start && e.Hit.End == query.Truth.End
            && e.Hit.Reverse == query.Truth.Reverse);
        outcome.OwnInShortlist = own >= 0;
        outcome.Scored0 = list.Scored;
        if (winners[0] >= 0) outcome.Top0 = ordered[winners[0]].Hit;
        if (winners[1] >= 0) outcome.Top1 = ordered[winners[1]].Hit with { Score = scores[1][winners[1]] };
        if (winners[4] >= 0) outcome.Top4 = ordered[winners[4]].Hit with { Score = scores[4][winners[4]] };
        for (int arm = 0; arm < Outcome.Arms; arm++)
        {
            // Right gene first: nothing outscores the own gene, ties to it.
            outcome.Exact[arm] = own >= 0 && Enumerable.Range(0, ordered.Length).All(i => i == own || !(scores[arm][i] > scores[arm][own]));
            outcome.FamilyFirst[0][arm] |= outcome.Exact[arm];
        }
    }
    return outcome;
}

var outcomes = new Outcome[queries.Count];
Parallel.For(0, queries.Count, q => outcomes[q] = Evaluate(q));
Console.WriteLine($"arms scored, {watch.Elapsed.TotalSeconds:F0} s since the start");

var voids = new List<string>();
if (outcomes.Any(o => o.LibraryOff)) voids.Add($"the library's unshifted score differs from the first pass for {outcomes.Count(o => o.LibraryOff)} queries");
if (outcomes.Any(o => o.ShortOff > 0)) voids.Add($"the library's short-range score differs from the +-10 arm for {outcomes.Sum(o => o.ShortOff)} genes");
if (outcomes.Any(o => o.ProgrammeOff > 0)) voids.Add($"this file's recurrence differs from the library's shifted score for {outcomes.Sum(o => o.ProgrammeOff)} genes");
double ownShare = outcomes.Count(o => o.OwnInShortlist) / (double)Math.Max(1, outcomes.Length);
if (ownShare < 0.99) voids.Add($"the own gene is among the first pass's best 200 for {ownShare:P1} of the queries");
var sample = new List<int>();
foreach (int band in bands.Order())
{
    var inBand = Enumerable.Range(0, queries.Count).Where(i => queries[i].Band == band).ToList();
    for (int k = 1; k <= searchesPerBand && inBand.Count > 0; k++) sample.Add(inBand[Math.Min(inBand.Count - 1, k * inBand.Count / (searchesPerBand + 1))]);
}
int searchOff = 0;
foreach (int i in sample.Distinct())
{
    var query = queries[i];
    var asked = ProteinQuery.FromProtein(query.Protein, query.GeneticCode, GeneLayer.Residue);
    var plain = await ProteinSearch.SearchAsync(dataSource, asked, top: 1);
    var shiftedSearch = await ProteinSearch.SearchAsync(dataSource, asked, top: 1, protein: query.Protein);
    var o = outcomes[i];
    bool same0 = plain.Hits.Count == 1 && plain.Hits[0].SequenceId == o.Top0.Id && plain.Hits[0].GeneStart == o.Top0.Start && plain.Hits[0].GeneEnd == o.Top0.End
        && plain.Hits[0].Reverse == o.Top0.Reverse && plain.Hits[0].Score == o.Top0.Score && plain.Candidates == o.Scored0;
    // The search slides a protein under 100 aa only ShortRange residues (arm 4), a longer one the whole range (arm 1).
    var shiftedTop = query.Protein.Length < ShiftedGeneScore.ShortResidues ? o.Top4 : o.Top1;
    bool same1 = shiftedSearch.Hits.Count == 1 && shiftedSearch.Hits[0].SequenceId == shiftedTop.Id && shiftedSearch.Hits[0].GeneStart == shiftedTop.Start
        && shiftedSearch.Hits[0].GeneEnd == shiftedTop.End && shiftedSearch.Hits[0].Reverse == shiftedTop.Reverse && Math.Abs(shiftedSearch.Hits[0].Score - shiftedTop.Score) < 1e-12;
    if (!same0 || !same1) searchOff++;
    Console.WriteLine($"  search check {bandNames[query.Band]} {query.Protein.Length} aa: first pass {(same0 ? "same" : "DIFFERENT")}, shifted {(same1 ? "same" : "DIFFERENT")}");
}
if (searchOff > 0) voids.Add($"ProteinSearch.SearchAsync differs from the arms for {searchOff} of {sample.Distinct().Count()} queries");

string Percent(int part, int whole) => whole == 0 ? "" : (100.0 * part / whole).ToString("F1", CultureInfo.InvariantCulture);
string Points(double value) => double.IsNaN(value) ? "" : value.ToString("+0.0;-0.0;+0.0", CultureInfo.InvariantCulture);

// Paired difference of two arms in points, with the query genomes resampled with replacement.
(double Delta, double Low, double High) Paired(List<int> cell, Func<int, int, bool> hit, int a, int b)
{
    var byGenome = cell.GroupBy(i => queries[i].Taxon.Accession).Select(g => (Count: g.Count(), Change: g.Sum(i => (hit(i, a) ? 1 : 0) - (hit(i, b) ? 1 : 0)))).ToArray();
    if (byGenome.Length == 0) return (double.NaN, double.NaN, double.NaN);
    double delta = 100.0 * byGenome.Sum(x => x.Change) / byGenome.Sum(x => x.Count);
    var random = new Random(seed);
    var draws = new double[resamples];
    for (int r = 0; r < resamples; r++)
    {
        int count = 0, change = 0;
        for (int i = 0; i < byGenome.Length; i++)
        {
            var (c, d) = byGenome[random.Next(byGenome.Length)];
            count += c;
            change += d;
        }
        draws[r] = count == 0 ? 0 : 100.0 * change / count;
    }
    Array.Sort(draws);
    return (delta, draws[(int)(0.025 * resamples)], draws[(int)(0.975 * resamples) - 1]);
}

var groups = new List<(string Name, Func<Query, bool> Has)>();
if (bands.Contains(0))
{
    groups.Add(("50-66 aa", q => q.Protein.Length <= 66));
    groups.Add(("67-99 aa", q => q.Band == 0 && q.Protein.Length >= 67));
    groups.Add(("50-99 aa", q => q.Band == 0));
}
foreach (int band in bands.Order().Where(b => b > 0))
{
    int b = band;
    groups.Add((bandNames[b], q => q.Band == b));
}
List<int> Cell(string group, int tier) => Enumerable.Range(0, queries.Count)
    .Where(i => groups.First(g => g.Name == group).Has(queries[i]) && outcomes[i].Applies[tier] && (tier == 0 || outcomes[i].Reachable[tier])).ToList();
bool Family(int i, int arm, int tier) => outcomes[i].FamilyFirst[tier][arm];

var lines = new List<string> { "Measure,Group,Tier,Queries,Arm,Percent,vs first pass,CI low,CI high,vs shifted today,CI low,CI high" };
foreach (var (name, _) in groups)
    foreach (var (measure, tier, hit) in new (string, int, Func<int, int, bool>)[]
        { ("right family first %", 0, (i, a) => Family(i, a, 0)), ("right gene first %", 0, (i, a) => outcomes[i].Exact[a]),
          ("family top-1 %", 2, (i, a) => Family(i, a, 2)), ("family top-1 %", 1, (i, a) => Family(i, a, 1)) })
    {
        var cell = Cell(name, tier);
        if (cell.Count == 0) continue;
        for (int arm = 0; arm < Outcome.Arms; arm++)
        {
            var first = arm == 0 || cell.Count < 30 ? (double.NaN, double.NaN, double.NaN) : Paired(cell, hit, arm, 0);
            var today = arm == 1 || cell.Count < 30 ? (double.NaN, double.NaN, double.NaN) : Paired(cell, hit, arm, 1);
            lines.Add(string.Join(",", measure, name, tierNames[tier], cell.Count, armNames[arm], Percent(cell.Count(i => hit(i, arm)), cell.Count),
                Points(first.Item1), Points(first.Item2), Points(first.Item3), Points(today.Item1), Points(today.Item2), Points(today.Item3)));
        }
    }

// The choice, by the rule in the header.
lines.Add("");
var eligible = new Dictionary<int, string>();
bool Present(string group) => groups.Any(g => g.Name == group);
if (Present("50-99 aa"))
    foreach (int arm in new[] { 0, 2, 3 })
    {
        var family = Cell("50-99 aa", 0);
        var genus = Cell("50-99 aa", 2);
        var againstFirst = arm == 0 ? (Delta: 0.0, Low: 0.0, High: 0.0) : Paired(family, (i, a) => Family(i, a, 0), arm, 0);
        var againstToday = Paired(family, (i, a) => Family(i, a, 0), arm, 1);
        var genusAgainstFirst = arm == 0 ? (Delta: 0.0, Low: 0.0, High: 0.0) : Paired(genus, (i, a) => Family(i, a, 2), arm, 0);
        var why = new List<string>();
        if (!(againstFirst.Delta >= -lossAllowed)) why.Add($"right family first {Points(againstFirst.Delta)} against the first pass");
        if (!(againstToday.Delta >= gainNeeded && againstToday.Low > 0)) why.Add($"gains only {Points(againstToday.Delta)} ({Points(againstToday.Low)} to {Points(againstToday.High)}) over today's shifted score");
        if (!(genusAgainstFirst.Delta >= -genusLossAllowed)) why.Add($"genus-removed family top-1 {Points(genusAgainstFirst.Delta)} against the first pass");
        if (arm != 0)
            foreach (var longer in new[] { "100-166 aa", "167-332 aa" }.Where(Present))
            {
                var changed = Paired(Cell(longer, 0), (i, a) => Family(i, a, 0), arm, 1);
                var genusChanged = Paired(Cell(longer, 2), (i, a) => Family(i, a, 2), arm, 1);
                if (Math.Abs(changed.Delta) > lossAllowed) why.Add($"changes right family first by {Points(changed.Delta)} at {longer}");
                if (!(genusChanged.Delta >= -genusLossAllowed)) why.Add($"genus-removed family top-1 {Points(genusChanged.Delta)} at {longer}");
            }
        if (why.Count == 0) eligible[arm] = "eligible";
        lines.Add($"{armNames[arm]}: {(why.Count == 0 ? "eligible" : "not eligible: " + string.Join("; ", why))}" +
            $" (right family first against the first pass {Points(againstFirst.Delta)}, over today's {Points(againstToday.Delta)}; genus removed against the first pass {Points(genusAgainstFirst.Delta)})");
    }
string chosen = "none: no arm is eligible, the fix stops";
if (eligible.Count > 0)
{
    chosen = armNames[eligible.Keys.Min()] + (eligible.ContainsKey(0) ? "" : " (the first pass is not eligible)");
    if (eligible.ContainsKey(0) && Present("67-99 aa"))
    {
        var keeps = new[] { 2, 3 }.Where(eligible.ContainsKey)
            .Select(arm => (Arm: arm, Gain: Paired(Cell("67-99 aa", 2), (i, a) => Family(i, a, 2), arm, 0)))
            .Where(x => x.Gain.Delta >= keepGain && x.Gain.Low > 0).OrderByDescending(x => x.Gain.Delta).ToList();
        foreach (var k in keeps) lines.Add($"{armNames[k.Arm]} beats the first pass at 67-99 aa by {Points(k.Gain.Delta)} ({Points(k.Gain.Low)} to {Points(k.Gain.High)}) of genus-removed family top-1");
        if (keeps.Count > 0) chosen = armNames[keeps[0].Arm];
    }
}
lines.Add("Rule: " + (voids.Count > 0 ? "RUN VOID: " + string.Join("; ", voids) : "chosen by the rule on these queries: " + chosen));
File.WriteAllLines(output, lines);
Console.WriteLine(string.Join(Environment.NewLine, lines));
Console.WriteLine($"done in {watch.Elapsed.TotalMinutes:F1} min");
return voids.Count > 0 ? 2 : 0;

record Taxon(long Source, string? Species, string? Genus, string Accession);

record Query(int Band, string Protein, int GeneticCode, long SequenceId, Taxon Taxon, ZCurveGeneProfile.Gene Truth, sbyte[] Packed,
    Func<ZCurveGeneProfile.Gene, bool> Candidate, HashSet<int> Buckets, bool[] Applies);

readonly record struct Hit(long Id, int Start, int End, bool Reverse, int Chromosome, int Family, double Score);

readonly record struct Entry(Hit Hit, sbyte[] Windows);

// ProteinSearch's order: a lower score is worse, then (on a tie) the later record and gene, so the kept shortlist is the same whichever
// worker scored what.
static class Order
{
    public static readonly Comparer<Hit> WorseFirst = Comparer<Hit>.Create((a, b) =>
    {
        int byScore = a.Score.CompareTo(b.Score);
        if (byScore != 0) return byScore;
        int byRecord = b.Id.CompareTo(a.Id);
        if (byRecord != 0) return byRecord;
        int bySequence = b.Chromosome.CompareTo(a.Chromosome);
        return bySequence != 0 ? bySequence : b.Start.CompareTo(a.Start);
    });
}

sealed class Shortlist
{
    public readonly PriorityQueue<Entry, Hit> Heap = new(Order.WorseFirst);
    public int SameFamily;
    public long Scored;
}

sealed class Outcome
{
    public const int Arms = 5;
    public bool[] Applies = new bool[3];
    public bool[] Reachable = new bool[3];
    public bool[][] FamilyFirst = [new bool[Arms], new bool[Arms], new bool[Arms]];
    public bool[] Exact = new bool[Arms];
    public bool OwnInShortlist, LibraryOff;
    public int ProgrammeOff, ShortOff;
    public Hit Top0, Top1, Top4;
    public long Scored0;
}
