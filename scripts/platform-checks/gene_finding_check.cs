#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.Text;
using System.Text.Json;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Gene prediction for records without a gene layer (card 2026-12-11; 2,869 BV-BRC viruses are `no_cds`). Two checks, rules fixed before
// the run (docs/platform/README.md, the card):
//   A. What a wrong start costs. Windows are anchored at the start codon, so a gene found with another start has another profile. Each
//      annotated gene is rebuilt from its nearest alternative in-frame start (ATG/GTG/TTG) downstream and upstream (upstream: before the
//      first in-frame stop), and its protein (PATRIC's CDS, translated) is searched against a pool of every annotated gene of the sample,
//      with only its own gene moved. Rule: an alternative start losing >= 5 points of right gene first means start accuracy decides.
//   B. Predicted layers end to end. Arms: T (PATRIC's genes, the sanity arm: must give A's true-start number), P (Prodigal 2.6.3: single
//      mode for bacteria and archaea, anonymous `-p meta` for viruses), and ORF classifiers on the longest ORF per stop (>= 50 aa):
//      Z1 (the 27 codon numbers' window means + ln length), Z2 (Z1 + codon position 3's x, y, z), 0 (GC + ln length). Classifiers are
//      class-balanced logistic fits on half A of the genomes (alternating within each stratum), with the cut giving 0.10 extra predictions per
//      PATRIC gene on half A; everything is reported on half B. Per arm: PATRIC genes found (same stop), same start too, extra per PATRIC
//      gene, and right gene first for PATRIC's proteins against the arm's predicted genes (pool: every half-B genome's predictions).
//      Rules: P < 90% right gene first on viruses stops route P; Z2 < 95% of stops at <= 0.10 extra, or > 3 points under P, stops route Z.
// Right gene first follows ProteinSearch: a protein of 500+ aa against genes of 500+ aa with at least min(its windows, 3) windows, a
// shorter one against genes within 10% of its length; "first" means no other candidate scores as high, "first or tied" none higher.
// Genomes and features are read into memory only and dropped; Prodigal gets the DNA on stdin in a throwaway container
// (`cat-prodigal:check`, built from the v2.6.3 release in the scratchpad) and writes GFF to stdout. Nothing is written to the database.
// --starts (2026-12-11, the author: "find what is common in the order of their windows"; the ribosome-binding site read from the DNA
// at prediction time, never stored): instead of checks A and B,
//   1. the pattern annotated genes share along their windows: each window's deviation from its gene's own mean, per window position;
//   2. the viral PATRIC genes Prodigal has no gene for, and what they are (start codon, overlaps, length);
//   3. start picking on half B among every in-frame ATG/GTG/TTG of the gene's ORF (up to 300 codons upstream, to the previous stop),
//      logistic on half A: C (start region from the DNA: start codon, best match to the Shine-Dalgarno core AGGAGG in -21..-4 and its
//      spacer, upstream and early-codon AT, place among the candidates, ln length), W (window order: window 1 minus the other windows'
//      mean, 27 numbers), W+C; against the longest ORF and Prodigal's own start;
//   4. right gene first on half B with Prodigal's genes re-started by W+C (one start), and kept at Prodigal's start plus W+C's two best
//      others (several versions, the best counting). Rules (card 2026-12-11): W picks fewer true starts than Prodigal -> no usable start
//      clue in the window order; multi-start under +5 points on viruses over Prodigal -> dropped; neither reaching 90% on viruses ->
//      predicted layers stay stopped.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run scripts/platform-checks/gene_finding_check.cs [--starts]
const int seed = 20261211, queriesPerGenome = 250, maxUpstreamCodons = 100;
const int startGenesPerGenome = 1000, maxCandidateUpstream = 300, contextCodons = 10;
const double extraPerGene = 0.10;
const string prodigalImage = "cat-prodigal:check";
(string Kind, int MinBp, int MaxBp, int Count)[] strata =
[
    ("virus", 20_000, 100_000, 20), ("virus", 5_000, 20_000, 5), ("virus", 0, 5_000, 5),
    ("bacterium", 0, int.MaxValue, 8), ("archaeon", 0, int.MaxValue, 2),
];
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
string[] bands = ["50-99", "100-166", "167-332", "333-499", "500+"];

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
using var http = new HttpClient { Timeout = TimeSpan.FromMinutes(15) };
http.DefaultRequestHeaders.UserAgent.ParseAdd("CATSequenceAnalysis-platform-check/1.0");

// The sample: BV-BRC sources whose records of their main kind all have a codon gene layer, drawn per stratum in seeded order.
var candidates = new List<(string Accession, string Kind, long Length, Dictionary<string, string> CodeOf, string Family)>();
await using (var command = dataSource.CreateCommand(
    "select s.accession, min(r.kind), sum(r.length_bp), array_agg(r.record_id), array_agg(coalesce(r.tax_order, '')), min(coalesce(r.tax_family, '')) " +
    "from sequence_source s join sequence_record r on r.source_id = s.id " +
    "where s.provider = 'BV-BRC' and s.owner_id is null and r.kind in ('virus', 'bacterium', 'archaeon') " +
    "group by s.id, s.accession having count(distinct r.kind) = 1 " +
    "and bool_and(exists (select 1 from gene_profile_codon g where g.sequence_id = r.id)) " +
    "order by md5(s.accession || $1)"))
{
    command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync())
    {
        var ids = reader.GetFieldValue<string[]>(3);
        var orders = reader.GetFieldValue<string[]>(4);
        candidates.Add((reader.GetString(0), reader.GetString(1), reader.GetInt64(2), ids.Zip(orders).ToDictionary(p => p.First,
            p => mycoplasmaOrders.Contains(p.Second) ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode, StringComparer.Ordinal), reader.GetString(5)));
    }
}
// Halves alternate within each stratum: the draw already took the smallest md5(accession || seed), so that hash can't split them.
var drawn = strata.SelectMany(s => candidates.Where(c => c.Kind == s.Kind && c.Length >= s.MinBp && c.Length < s.MaxBp).Take(s.Count)
    .Select((c, i) => (c.Accession, c.Kind, c.Length, c.CodeOf, c.Family, Train: i % 2 == 0))).ToList();
Console.WriteLine($"{drawn.Count} genomes drawn from {candidates.Count:N0} sources: " +
    string.Join(", ", strata.Select(s => $"{s.Kind} {Band(s.MinBp, s.MaxBp)} {drawn.Count(c => c.Kind == s.Kind && c.Length >= s.MinBp && c.Length < s.MaxBp)}")));

async Task<HttpResponseMessage> SendAsync(string url, string accept)
{
    var request = new HttpRequestMessage(HttpMethod.Get, url);
    request.Headers.Accept.ParseAdd(accept);
    var response = await http.SendAsync(request, HttpCompletionOption.ResponseHeadersRead);
    response.EnsureSuccessStatusCode();
    return response;
}

var genomes = new List<Genome>();
foreach (var (accession, kind, _, codeOf, family, train) in drawn)
{
    try
    {
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{accession})&limit(10000)", "application/dna+fasta"))
        using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
            foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
            {
                var record = id.StartsWith("accn|", StringComparison.Ordinal) ? id[5..] : id;
                if (codeOf.ContainsKey(record)) records[record] = sequence.ReadToEnd().ToUpperInvariant();
            }
        var truth = new List<Cds>();
        using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{accession}),eq(feature_type,CDS),eq(annotation,PATRIC))" +
            "&select(accession,start,end,strand)&sort(+feature_id)&limit(25000)", "application/json"))
        using (var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync()))
            foreach (var f in document.RootElement.EnumerateArray())
            {
                var record = f.TryGetProperty("accession", out var a) ? a.GetString() ?? "" : "";
                if (!records.TryGetValue(record, out var sequence)) continue;
                var cds = new Cds(record, f.GetProperty("start").GetInt32() - 1, f.GetProperty("end").GetInt32(),
                    f.TryGetProperty("strand", out var s) && s.GetString() == "-");
                if (cds.Start < 0 || cds.End > sequence.Length || cds.End <= cds.Start || (cds.End - cds.Start) % 3 != 0) continue;
                var protein = ZCurveGeneProfile.Translate(cds.GeneOf(sequence), codeOf[record]);
                if (protein.Length >= ZCurveGeneProfile.MinResidues && !protein.Contains('*')) truth.Add(cds);
            }
        truth = truth.DistinctBy(c => c.StopKey).ToList();
        long bases = records.Values.Sum(r => (long)r.Length);
        double gc = records.Values.Sum(r => r.Count(b => b is 'G' or 'C')) / (double)Math.Max(1, bases);
        genomes.Add(new Genome(accession, kind, records, codeOf, train, gc, bases, truth, family));
        Console.WriteLine($"{genomes.Count,2} {accession,-16} {kind,-9} {bases,10:N0} bp  GC {gc:P1}  {truth.Count,5:N0} PATRIC genes  half {(train ? "A" : "B")}");
    }
    catch (Exception e) when (e is HttpRequestException or IOException or TaskCanceledException or JsonException)
    {
        Console.WriteLine($"   {accession} failed: {e.Message}");
    }
}

// Queries: up to 250 PATRIC genes per genome (seeded), as the protein a researcher would search with.
var random = new Random(seed);
var queries = genomes.SelectMany((g, gi) => g.Truth.OrderBy(_ => random.Next()).Take(queriesPerGenome).Select(c =>
{
    var protein = ZCurveGeneProfile.Translate(c.GeneOf(g.Records[c.Record]), g.CodeOf[c.Record]);
    return new Query(gi, c, ZCurveCodonProfile.QueryFromProtein(protein, geneticCode: g.CodeOf[c.Record]), protein.Length);
})).ToList();
Console.WriteLine($"\n{queries.Count:N0} protein queries; {genomes.Sum(g => g.Truth.Count):N0} PATRIC genes in all");
if (args.Contains("--starts"))
{
    await StartSignalsAsync();
    return 0;
}

// ---- Check A: alternative starts ----
var truthPool = Pool.Of(genomes.Select((g, gi) => (gi, g.Truth.Select(c => (c, c.GeneOf(g.Records[c.Record]), g.CodeOf[c.Record])))));
var checkA = new List<(Query Query, string Arm, bool First, bool FirstOrTied, int Shift)>();
Parallel.ForEach(queries, () => new List<(Query, string, bool, bool, int)>(), (q, _, local) =>
{
    var genome = genomes[q.Genome];
    var record = genome.Records[q.Cds.Record];
    var code = genome.CodeOf[q.Cds.Record];
    var others = truthPool.OtherScores(q, out double own, out bool ownIsCandidate);
    local.Add((q, "true start", ownIsCandidate && Beats(own, others, tied: false), ownIsCandidate && Beats(own, others, tied: true), 0));
    foreach (var (arm, alternative) in new[] { ("next start downstream", Downstream(q.Cds.GeneOf(record))), ("next start upstream", Upstream(q.Cds, record)) })
    {
        if (alternative is not { } alt) continue;
        var (score, isCandidate) = Pool.ScoreOne(q, alt.Gene, code);
        local.Add((q, arm, isCandidate && Beats(score, others, tied: false), isCandidate && Beats(score, others, tied: true), alt.Codons));
    }
    return local;
}, local => { lock (checkA) checkA.AddRange(local); });

Console.WriteLine("\n== Check A: right gene first when the gene was built from another start (pool: all PATRIC genes of the sample) ==");
Console.WriteLine($"{"arm",-22} {"kind",-10} {"band",-8} {"n",6} {"first",8} {"or tied",8} {"median shift",13}");
foreach (var arm in checkA.GroupBy(r => r.Arm))
    foreach (var group in arm.GroupBy(r => genomes[r.Query.Genome].Kind).Append(arm.GroupBy(_ => "all").Single()))
    {
        Row(arm.Key, group.Key, "all", group.ToList());
        if (group.Key == "all")
            foreach (var band in group.GroupBy(r => BandOf(r.Query.Residues)).OrderBy(b => Array.IndexOf(bands, b.Key)))
                Row(arm.Key, "all", band.Key, band.ToList());
    }

void Row(string arm, string kind, string band, List<(Query Query, string Arm, bool First, bool FirstOrTied, int Shift)> rows) =>
    Console.WriteLine($"{arm,-22} {kind,-10} {band,-8} {rows.Count,6:N0} {rows.Count(r => r.First) / (double)rows.Count,8:P1} " +
        $"{rows.Count(r => r.FirstOrTied) / (double)rows.Count,8:P1} {Median(rows.Select(r => (double)r.Shift)),13:F0}");

// ---- Check B: predicted layers ----
Console.WriteLine("\nRunning Prodigal on every genome ...");
var prodigal = new List<Cds>[genomes.Count];
for (int gi = 0; gi < genomes.Count; gi++) prodigal[gi] = await ProdigalAsync(genomes[gi]);

Console.WriteLine("Enumerating ORFs and their features ...");
var orfs = new List<Orf>[genomes.Count];
Parallel.For(0, genomes.Count, gi => orfs[gi] = OrfsOf(genomes[gi]));
Console.WriteLine($"{orfs.Sum(o => o.Count):N0} ORFs >= {ZCurveGeneProfile.MinResidues} aa, {orfs.Sum(o => o.Count(x => x.Coding)):N0} with a PATRIC stop");

var classifierArms = new (string Name, Func<Orf, double[]> Features)[]
{
    ("Z1 27 + length", o => [.. o.Codon, Math.Log(o.Length)]),
    ("Z2 27 + pos 3 + length", o => [.. o.Codon, .. o.Third, Math.Log(o.Length)]),
    ("0 GC + length", o => [o.Gc, Math.Log(o.Length)]),
};
var predicted = new Dictionary<string, List<Cds>[]>
{
    ["T PATRIC (sanity)"] = genomes.Select(g => g.Truth).ToArray(),
    ["P Prodigal"] = prodigal,
};
foreach (var (name, features) in classifierArms)
{
    var train = Enumerable.Range(0, genomes.Count).Where(gi => genomes[gi].Train).SelectMany(gi => orfs[gi]).ToList();
    var model = Logistic.Fit(train.Select(features).ToArray(), train.Select(o => o.Coding).ToArray());
    // The cut on half A: the lowest score keeping non-coding ORFs at 0.10 per PATRIC gene of half A.
    int allowed = (int)(extraPerGene * genomes.Where(g => g.Train).Sum(g => g.Truth.Count));
    var ordered = train.Select(o => (Score: model.Score(features(o)), o.Coding)).OrderByDescending(p => p.Score).ToList();
    double cut = double.NegativeInfinity;
    int extra = 0;
    foreach (var (score, coding) in ordered)
    {
        if (!coding && ++extra > allowed) { cut = score; break; }
    }
    predicted[name] = Enumerable.Range(0, genomes.Count).Select(gi => orfs[gi].Where(o => model.Score(features(o)) > cut).Select(o => o.Cds).ToList()).ToArray();
}

Console.WriteLine("\n== Check B: predicted layers on half B ==");
var testGenomes = Enumerable.Range(0, genomes.Count).Where(gi => !genomes[gi].Train).ToList();
var testQueries = queries.Where(q => !genomes[q.Genome].Train).ToList();
Console.WriteLine($"half B: {testGenomes.Count} genomes ({string.Join(", ", testGenomes.GroupBy(gi => genomes[gi].Kind).Select(k => $"{k.Count()} {k.Key}"))}), " +
    $"{testGenomes.Sum(gi => genomes[gi].Truth.Count):N0} PATRIC genes, {testQueries.Count:N0} queries");
Console.WriteLine($"{"arm",-24} {"kind",-10} {"stops found",12} {"same start",11} {"extra/gene",11} {"queries",8} {"first",8} {"or tied",8}");
foreach (var (arm, layers) in predicted)
{
    var pool = Pool.Of(testGenomes.Select(gi => (gi, layers[gi].Select(c => (c, c.GeneOf(genomes[gi].Records[c.Record]), genomes[gi].CodeOf[c.Record])))));
    var outcomes = testQueries.AsParallel().Select(q =>
    {
        if (!pool.Has(q.Genome, q.Cds.StopKey)) return (q, false, false);
        var others = pool.OtherScores(q, out double own, out bool isCandidate);
        return (q, isCandidate && Beats(own, others, tied: false), isCandidate && Beats(own, others, tied: true));
    }).ToList();
    foreach (var kind in testGenomes.Select(gi => genomes[gi].Kind).Distinct().Append("all"))
    {
        var inKind = testGenomes.Where(gi => kind == "all" || genomes[gi].Kind == kind).ToList();
        int truthCount = inKind.Sum(gi => genomes[gi].Truth.Count);
        int stops = 0, starts = 0, extras = 0;
        foreach (var gi in inKind)
        {
            var byStop = layers[gi].GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First());
            var truthStops = genomes[gi].Truth.Select(c => c.StopKey).ToHashSet();
            foreach (var t in genomes[gi].Truth)
                if (byStop.TryGetValue(t.StopKey, out var p)) { stops++; if (p.Start == t.Start && p.End == t.End) starts++; }
            extras += byStop.Keys.Count(k => !truthStops.Contains(k));
        }
        var rows = outcomes.Where(o => kind == "all" || genomes[o.q.Genome].Kind == kind).ToList();
        Console.WriteLine($"{arm,-24} {kind,-10} {stops / (double)truthCount,12:P1} {starts / (double)truthCount,11:P1} {extras / (double)truthCount,11:F3} " +
            $"{rows.Count,8:N0} {rows.Count(r => r.Item2) / (double)Math.Max(1, rows.Count),8:P1} {rows.Count(r => r.Item3) / (double)Math.Max(1, rows.Count),8:P1}");
    }
}

Console.WriteLine("\nProdigal on every genome (both halves), stops and starts against PATRIC:");
foreach (var kind in genomes.Select(g => g.Kind).Distinct())
{
    var inKind = Enumerable.Range(0, genomes.Count).Where(gi => genomes[gi].Kind == kind).ToList();
    int truthCount = inKind.Sum(gi => genomes[gi].Truth.Count), stops = 0, starts = 0;
    foreach (var gi in inKind)
    {
        var byStop = prodigal[gi].GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First());
        foreach (var t in genomes[gi].Truth)
            if (byStop.TryGetValue(t.StopKey, out var p)) { stops++; if (p.Start == t.Start) starts++; }
    }
    Console.WriteLine($"  {kind,-10} {inKind.Count,2} genomes {truthCount,7:N0} genes: stop {stops / (double)truthCount:P1}, start too {starts / (double)truthCount:P1}");
}
return 0;

async Task StartSignalsAsync()
{
    WindowPattern();

    Console.WriteLine("\nRunning Prodigal on every genome ...");
    var prodigalGenes = new List<Cds>[genomes.Count];
    for (int gi = 0; gi < genomes.Count; gi++) prodigalGenes[gi] = await ProdigalAsync(genomes[gi]);
    MissingViralGenes(prodigalGenes);

    // Every candidate start of up to 1,000 PATRIC genes per genome (seeded), labelled true at PATRIC's start.
    var pick = new Random(seed + 1);
    var work = genomes.SelectMany((g, gi) => g.Truth.OrderBy(_ => pick.Next()).Take(startGenesPerGenome).Select(t => (Genome: gi, Truth: t))).ToList();
    var sets = new (int Genome, Cds Truth, List<StartCandidate> Candidates)[work.Count];
    Parallel.For(0, work.Count, n =>
    {
        var (gi, t) = work[n];
        sets[n] = (gi, t, CandidatesOf(t, genomes[gi].Records[t.Record], genomes[gi].CodeOf[t.Record], t));
    });
    Console.WriteLine($"\n{sets.Length:N0} genes, {sets.Sum(s => s.Candidates.Count):N0} candidate starts (median {Median(sets.Select(s => (double)s.Candidates.Count)):F0} per gene); " +
        $"PATRIC's start among them for {sets.Count(s => s.Candidates.Any(c => c.IsTrue)) / (double)sets.Length:P1}");

    var arms = new (string Name, Func<StartCandidate, double[]> Features)[]
    {
        ("C start region (DNA)", c => c.Region),
        ("W window order (27)", c => c.Order),
        ("W+C", c => [.. c.Region, .. c.Order]),
    };
    var training = sets.Where(s => genomes[s.Genome].Train).SelectMany(s => s.Candidates).ToArray();
    var models = arms.Select(a => Logistic.Fit(training.Select(a.Features).ToArray(), training.Select(c => c.IsTrue).ToArray())).ToArray();
    Cds Picked(List<StartCandidate> candidates, int arm) => candidates.MaxBy(c => models[arm].Score(arms[arm].Features(c)))!.Cds;

    Console.WriteLine("\n== Start picking on half B: PATRIC's start picked ==");
    Console.WriteLine($"{"kind",-10} {"genes",-22} {"n",6} {"longest ORF",12} {arms[0].Name,21} {arms[1].Name,20} {arms[2].Name,8} {"Prodigal",9}");
    var test = sets.Where(s => !genomes[s.Genome].Train).ToList();
    foreach (var kind in test.Select(s => genomes[s.Genome].Kind).Distinct().Append("all"))
        foreach (bool foundOnly in new[] { false, true })
        {
            var rows = test.Where(s => kind == "all" || genomes[s.Genome].Kind == kind).ToList();
            var prodigalByStop = rows.Select(s => s.Genome).Distinct().ToDictionary(gi => gi, gi => prodigalGenes[gi].GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First()));
            if (foundOnly) rows = rows.Where(s => prodigalByStop[s.Genome].ContainsKey(s.Truth.StopKey)).ToList();
            double Share(Func<(int Genome, Cds Truth, List<StartCandidate> Candidates), bool> right) => rows.Count(right) / (double)Math.Max(1, rows.Count);
            string prodigalCell = foundOnly ? $"{Share(s => prodigalByStop[s.Genome][s.Truth.StopKey] == s.Truth),9:P1}" : $"{"-",9}";
            Console.WriteLine($"{kind,-10} {(foundOnly ? "Prodigal found the stop" : "all"),-22} {rows.Count,6:N0} {Share(s => s.Candidates[0].IsTrue),12:P1} " +
                $"{Share(s => Picked(s.Candidates, 0) == s.Truth),21:P1} {Share(s => Picked(s.Candidates, 1) == s.Truth),20:P1} " +
                $"{Share(s => Picked(s.Candidates, 2) == s.Truth),8:P1} {prodigalCell}");
        }

    // Prodigal's genes on half B, re-started by W+C, and kept at several starts.
    var testGenomes = Enumerable.Range(0, genomes.Count).Where(gi => !genomes[gi].Train).ToList();
    var testQueries = queries.Where(q => !genomes[q.Genome].Train).ToList();
    var restarted = new Dictionary<int, List<Cds>>();
    var several = new Dictionary<int, List<Cds>>();
    foreach (var gi in testGenomes)
    {
        var (one, many) = (new List<Cds>(), new List<Cds>());
        foreach (var gene in prodigalGenes[gi])
        {
            var candidates = CandidatesOf(gene, genomes[gi].Records[gene.Record], genomes[gi].CodeOf[gene.Record], null);
            var ranked = candidates.OrderByDescending(c => models[2].Score(arms[2].Features(c))).Select(c => c.Cds).ToList();
            one.Add(ranked.Count > 0 ? ranked[0] : gene);
            many.Add(gene);
            many.AddRange(ranked.Where(c => c != gene).Take(2));
        }
        restarted[gi] = one;
        several[gi] = many;
    }
    var layers = new (string Name, Func<int, List<Cds>> Layer)[]
    {
        ("T PATRIC (sanity)", gi => genomes[gi].Truth),
        ("P Prodigal", gi => prodigalGenes[gi]),
        ("P re-started by W+C", gi => restarted[gi]),
        ("P + 2 more starts (W+C)", gi => several[gi]),
    };
    Console.WriteLine("\n== Right gene first on half B, Prodigal's genes with other starts ==");
    Console.WriteLine($"{"layer",-26} {"kind",-10} {"same start",11} {"versions/gene",14} {"queries",8} {"first",8} {"or tied",8}");
    foreach (var (name, layer) in layers)
    {
        var pool = Pool.Of(testGenomes.Select(gi => (gi, layer(gi).Select(c => (c, c.GeneOf(genomes[gi].Records[c.Record]), genomes[gi].CodeOf[c.Record])))));
        var outcomes = testQueries.AsParallel().Select(q =>
        {
            if (!pool.Has(q.Genome, q.Cds.StopKey)) return (q, false, false);
            var others = pool.OtherScores(q, out double own, out bool isCandidate);
            return (q, isCandidate && Beats(own, others, tied: false), isCandidate && Beats(own, others, tied: true));
        }).ToList();
        foreach (var kind in testGenomes.Select(gi => genomes[gi].Kind).Distinct().Append("all"))
        {
            var inKind = testGenomes.Where(gi => kind == "all" || genomes[gi].Kind == kind).ToList();
            int truthCount = inKind.Sum(gi => genomes[gi].Truth.Count);
            int sameStart = inKind.Sum(gi => { var set = layer(gi).ToHashSet(); return genomes[gi].Truth.Count(set.Contains); });
            double versions = inKind.Sum(gi => layer(gi).Count) / (double)Math.Max(1, inKind.Sum(gi => layer(gi).Select(c => c.StopKey).Distinct().Count()));
            var rows = outcomes.Where(o => kind == "all" || genomes[o.q.Genome].Kind == kind).ToList();
            Console.WriteLine($"{name,-26} {kind,-10} {sameStart / (double)truthCount,11:P1} {versions,14:F2} {rows.Count,8:N0} " +
                $"{rows.Count(r => r.Item2) / (double)Math.Max(1, rows.Count),8:P1} {rows.Count(r => r.Item3) / (double)Math.Max(1, rows.Count),8:P1}");
        }
    }
}

// Each window's deviation from its gene's own mean (in sd of the number over all windows of the set), averaged per window position.
void WindowPattern()
{
    string[] names =
    [
        .. from p in new[] { "1", "2" } from m in new[] { "mean", "trend", "curv" } from a in new[] { "x", "y", "z" } select $"{a}{p} {m}",
        .. from a in new[] { "x", "y", "z" } from b in new[] { "x", "y", "z" } select $"{a}1*{b}2",
    ];
    const int features = ZCurveCodonProfile.FeatureCount;
    Console.WriteLine("\n== What annotated genes share along their windows: each window minus its gene's mean, in sd; top 10 numbers by window 1 ==");
    foreach (var (group, member) in new (string, Func<Genome, bool>)[] { ("bacteria + archaea", g => g.Kind != "virus"), ("viruses", g => g.Kind == "virus") })
        foreach (bool longGenes in new[] { false, true })
        {
            var genes = genomes.Where(member).SelectMany(g => g.Truth.Select(t => (Gene: t.GeneOf(g.Records[t.Record]), Code: g.CodeOf[t.Record]))
                    .Where(x => x.Gene.Length / 3 - 1 >= ZCurveGeneProfile.LongResidues == longGenes)
                    .Select(x => ZCurveCodonProfile.FeaturesFromGene(x.Gene, x.Code)))
                .Where(w => w.Length / features >= 3)
                .ToList();
            if (genes.Count == 0) continue;
            string[] columns = longGenes ? ["w1", "w2", "w3", "middle", "last-1", "last"] : ["w1", "w2", "w3", "w4", "w5"];
            int Column(int c, int count) => !longGenes ? c : c switch { < 3 => c, 3 => count / 2, 4 => count - 2, _ => count - 1 };
            var sum = new double[features];
            var squares = new double[features];
            long windows = 0;
            foreach (var w in genes)
                for (int i = 0; i < w.Length; i++) { sum[i % features] += w[i]; squares[i % features] += w[i] * w[i]; if (i % features == 0) windows++; }
            var sd = Enumerable.Range(0, features).Select(f => Math.Sqrt(squares[f] / windows - Math.Pow(sum[f] / windows, 2))).ToArray();
            var deviation = new double[columns.Length, features];
            var firstSquares = new double[features];
            foreach (var w in genes)
            {
                int count = w.Length / features;
                for (int f = 0; f < features; f++)
                {
                    double mean = 0;
                    for (int i = 0; i < count; i++) mean += w[i * features + f] / count;
                    for (int c = 0; c < columns.Length; c++) deviation[c, f] += (w[Column(c, count) * features + f] - mean) / sd[f] / genes.Count;
                    firstSquares[f] += Math.Pow((w[f] - mean) / sd[f], 2) / genes.Count;
                }
            }
            Console.WriteLine($"\n{group}, {(longGenes ? "genes of 500+ aa (333-base windows)" : "genes of 50-499 aa (5 windows)")}: {genes.Count:N0} genes");
            Console.WriteLine($"{"number",-12} " + string.Join(" ", columns.Select(c => $"{c,7}")) + $" {"t (w1)",8}");
            foreach (int f in Enumerable.Range(0, features).OrderByDescending(f => Math.Abs(deviation[0, f])).Take(10))
            {
                double spread = Math.Sqrt(Math.Max(1e-12, firstSquares[f] - deviation[0, f] * deviation[0, f]));
                Console.WriteLine($"{names[f],-12} " + string.Join(" ", Enumerable.Range(0, columns.Length).Select(c => $"{deviation[c, f],7:F3}")) +
                    $" {deviation[0, f] / (spread / Math.Sqrt(genes.Count)),8:F1}");
            }
        }
}

void MissingViralGenes(List<Cds>[] predicted)
{
    Console.WriteLine("\n== Viral PATRIC genes with no Prodigal gene on their stop ==");
    var missed = new List<(Genome Genome, Cds Gene, string StartCodon, bool SameStrandCall, bool OverlapsPatric, int Residues)>();
    for (int gi = 0; gi < genomes.Count; gi++)
    {
        var g = genomes[gi];
        if (g.Kind != "virus") continue;
        var stops = predicted[gi].Select(c => c.StopKey).ToHashSet();
        int before = missed.Count;
        foreach (var t in g.Truth.Where(t => !stops.Contains(t.StopKey)))
        {
            var gene = t.GeneOf(g.Records[t.Record]);
            bool sameStrand = predicted[gi].Any(p => p.Record == t.Record && p.Reverse == t.Reverse && Overlap(p, t) >= (t.End - t.Start) / 2);
            bool overlaps = g.Truth.Any(o => o != t && o.Record == t.Record && Overlap(o, t) >= 60);
            missed.Add((g, t, gene[..3], sameStrand, overlaps, gene.Length / 3 - 1));
        }
        Console.WriteLine($"  {g.Accession,-14} {(g.Family.Length > 0 ? g.Family : "(no family)"),-24} {g.Bases,8:N0} bp {g.Truth.Count,4} genes, {missed.Count - before,3} missed");
    }
    int total = genomes.Where(g => g.Kind == "virus").Sum(g => g.Truth.Count);
    Console.WriteLine($"missed {missed.Count} of {total} ({missed.Count / (double)Math.Max(1, total):P1}); in genomes under 5 kbp: {missed.Count(m => m.Genome.Bases < 5_000)}, " +
        $"5-20 kbp: {missed.Count(m => m.Genome.Bases is >= 5_000 and < 20_000)}, 20+ kbp: {missed.Count(m => m.Genome.Bases >= 20_000)}");
    Console.WriteLine($"  PATRIC start codon: " + string.Join(", ", missed.GroupBy(m => m.StartCodon).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count()}")));
    Console.WriteLine($"  a Prodigal gene on the same strand covering half of it (another stop or frame): {missed.Count(m => m.SameStrandCall)}; " +
        $"overlapping another PATRIC gene by 60+ bp: {missed.Count(m => m.OverlapsPatric)}; neither: {missed.Count(m => !m.SameStrandCall && !m.OverlapsPatric)}");
    Console.WriteLine($"  length: " + string.Join(", ", missed.GroupBy(m => BandOf(m.Residues)).OrderBy(g => Array.IndexOf(bands, g.Key)).Select(g => $"{g.Key} aa {g.Count()}")));

    static int Overlap(Cds a, Cds b) => Math.Max(0, Math.Min(a.End, b.End) - Math.Max(a.Start, b.Start));
}

// Every in-frame ATG/GTG/TTG start of the ORF ending at anchor's stop (up to 300 codons upstream, to the previous in-frame stop, and
// leaving >= 50 aa), plus anchor's own start; each with its start-region (DNA) and window-order features.
List<StartCandidate> CandidatesOf(Cds anchor, string record, string code, Cds? truth)
{
    int available = anchor.Reverse ? (record.Length - anchor.End) / 3 : anchor.Start / 3;
    int up = Math.Min(maxCandidateUpstream + contextCodons, available);
    string extended = anchor.Reverse ? ZCurveGeneProfile.CodingSequence(record, anchor.Start, anchor.End + 3 * up, true) : record[(anchor.Start - 3 * up)..anchor.End];
    int at = 3 * up;
    int first = Math.Min(3 * contextCodons, at);
    for (int k = at - 3; k >= 0; k -= 3)
        if (CodonTable.IsStop(extended, k, code)) { first = k + 3; break; }
    var positions = new List<int>();
    for (int i = first; i + 3 * (ZCurveGeneProfile.MinResidues + 1) <= extended.Length; i += 3)
        if (i == at || CodonTable.IsStart(extended, i)) positions.Add(i);
    var list = new List<StartCandidate>();
    for (int n = 0; n < positions.Count; n++)
    {
        int i = positions[n];
        var cds = anchor.Reverse ? new Cds(anchor.Record, anchor.Start, anchor.End + 3 * up - i, true) : new Cds(anchor.Record, anchor.Start - 3 * up + i, anchor.End, false);
        list.Add(new StartCandidate(cds, truth is { } t && t == cds, RegionFeatures(extended, i, n, first), OrderFeatures(extended[i..], code)));
    }
    return list;
}

static double[] RegionFeatures(string extended, int i, int index, int first)
{
    const string shineDalgarno = "AGGAGG";
    int best = 0, spacer = 0;
    for (int s = Math.Max(0, i - 21); s + shineDalgarno.Length <= i - 3; s++)
    {
        int matches = 0;
        for (int k = 0; k < shineDalgarno.Length; k++) if (extended[s + k] == shineDalgarno[k]) matches++;
        int gap = i - (s + shineDalgarno.Length);
        if (matches > best || (matches == best && Math.Abs(gap - 7) < Math.Abs(spacer - 7))) (best, spacer) = (matches, gap);
    }
    string codon = extended.Substring(i, 3);
    return
    [
        codon == "ATG" ? 1 : 0, codon == "GTG" ? 1 : 0, best / 6.0, best >= 5 ? 1 : 0, best >= 4 && spacer is >= 5 and <= 10 ? 1 : 0,
        AtShare(extended, i - 20, i), AtShare(extended, i + 3, i + 33),
        Math.Log(1 + (i - first) / 3.0), Math.Log(1 + index), index == 0 ? 1 : 0, Math.Log(extended.Length - i),
    ];

    static double AtShare(string s, int from, int to)
    {
        (from, to) = (Math.Max(0, from), Math.Min(s.Length, to));
        int at = 0;
        for (int k = from; k < to; k++) if (s[k] is 'A' or 'T') at++;
        return to > from ? at / (double)(to - from) : 0.5;
    }
}

static double[] OrderFeatures(string gene, string code)
{
    const int features = ZCurveCodonProfile.FeatureCount;
    var windows = ZCurveCodonProfile.FeaturesFromGene(gene, code);
    int count = windows.Length / features;
    var order = new double[features];
    if (count < 2) return order;
    for (int f = 0; f < features; f++)
    {
        double rest = 0;
        for (int w = 1; w < count; w++) rest += windows[w * features + f] / (count - 1);
        order[f] = windows[f] - rest;
    }
    return order;
}

static bool Beats(double own, double[] othersDescending, bool tied) =>
    othersDescending.Length == 0 || (tied ? own >= othersDescending[0] : own > othersDescending[0]);

static double Median(IEnumerable<double> values)
{
    var sorted = values.Order().ToArray();
    return sorted.Length == 0 ? double.NaN : sorted[sorted.Length / 2];
}

static string Band(int min, int max) => max == int.MaxValue ? "any length" : $"{min / 1000}-{max / 1000} kbp";

string BandOf(int residues) => residues switch { < 100 => bands[0], < 167 => bands[1], < 333 => bands[2], < 500 => bands[3], _ => bands[4] };

static (string Gene, int Codons)? Downstream(string gene)
{
    int residues = gene.Length / 3 - 1;
    for (int c = 1; residues - c >= ZCurveGeneProfile.MinResidues; c++)
        if (CodonTable.IsStart(gene, 3 * c)) return (gene[(3 * c)..], c);
    return null;
}

// The nearest in-frame start upstream of the annotated one, before an in-frame stop; null at the record's edge or a stop first.
(string Gene, int Codons)? Upstream(Cds cds, string record)
{
    if (!cds.Reverse)
    {
        int codons = Math.Min(maxUpstreamCodons, cds.Start / 3), from = cds.Start - 3 * codons;
        var extended = record[from..cds.End];
        return Walk(extended, cds.Start - from);
    }
    else
    {
        int codons = Math.Min(maxUpstreamCodons, (record.Length - cds.End) / 3), to = cds.End + 3 * codons;
        var extended = ZCurveGeneProfile.CodingSequence(record, cds.Start, to, true);
        return Walk(extended, to - cds.End);
    }

    static (string Gene, int Codons)? Walk(string extended, int start)
    {
        for (int c = 1; start - 3 * c >= 0; c++)
        {
            int at = start - 3 * c;
            if (CodonTable.IsStop(extended, at)) return null;
            if (CodonTable.IsStart(extended, at)) return (extended[at..], c);
        }
        return null;
    }
}

async Task<List<Cds>> ProdigalAsync(Genome genome)
{
    bool anonymous = genome.Kind == "virus" || genome.Bases < 20_000;
    // -c: no gene running off a sequence's edge, so every prediction is complete. The GFF's attribute column can't be read for
    // partial=: this 2.6.3 build (musl) garbles it (its sprintf onto its own buffer), while coordinates and strand are intact.
    string[] arguments = ["run", "--rm", "-i", prodigalImage, "-p", anonymous ? "meta" : "single", "-c", "-f", "gff", "-q",
        .. genome.CodeOf.Values.Contains(ZCurveGeneProfile.mycoplasmaCode) && !anonymous ? new[] { "-g", "4" } : []];
    var start = new ProcessStartInfo("docker", arguments)
    {
        RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false,
        StandardInputEncoding = new UTF8Encoding(false),
    };
    using var process = Process.Start(start)!;
    // Prodigal keeps a '\r' in the header, so the GFF would name no record we know: write LF only.
    process.StandardInput.NewLine = "\n";
    var output = process.StandardOutput.ReadToEndAsync();
    var errors = process.StandardError.ReadToEndAsync();
    foreach (var (id, sequence) in genome.Records)
    {
        await process.StandardInput.WriteLineAsync(">" + id);
        for (int i = 0; i < sequence.Length; i += 80) await process.StandardInput.WriteLineAsync(sequence.AsMemory(i, Math.Min(80, sequence.Length - i)));
    }
    process.StandardInput.Close();
    await process.WaitForExitAsync();
    if (process.ExitCode != 0) throw new InvalidOperationException($"Prodigal failed on {genome.Accession}: {await errors}");
    var genes = new List<Cds>();
    foreach (var line in (await output).Split('\n'))
    {
        if (line.Length == 0 || line[0] == '#') continue;
        var fields = line.TrimEnd('\r').Split('\t');
        if (fields.Length < 9 || fields[2] != "CDS") continue;
        var cds = new Cds(fields[0], int.Parse(fields[3], CultureInfo.InvariantCulture) - 1, int.Parse(fields[4], CultureInfo.InvariantCulture), fields[6] == "-");
        var record = genome.Records[cds.Record];
        if ((cds.End - cds.Start) % 3 == 0 && ZCurveGeneProfile.Translate(cds.GeneOf(record), genome.CodeOf[cds.Record]).Length >= ZCurveGeneProfile.MinResidues)
            genes.Add(cds);
    }
    if (genes.Count == 0 && genome.Truth.Count >= 10) throw new InvalidOperationException($"Prodigal gave no usable gene on {genome.Accession}: read its GFF.");
    Console.WriteLine($"  {genome.Accession,-16} {(anonymous ? "meta" : "single"),-6} {genes.Count,6:N0} genes");
    return genes;
}

// Every longest ORF per stop (most upstream ATG/GTG/TTG after the previous in-frame stop) of >= 50 aa, both strands, all frames.
List<Orf> OrfsOf(Genome genome)
{
    var truthStops = genome.Truth.Select(c => c.StopKey).ToHashSet();
    var found = new List<Orf>();
    foreach (var (id, record) in genome.Records)
    {
        var code = genome.CodeOf[id];
        foreach (bool reverse in new[] { false, true })
        {
            var strand = reverse ? ZCurveGeneProfile.CodingSequence(record, 0, record.Length, true) : record;
            for (int frame = 0; frame < 3; frame++)
            {
                int open = -1;
                for (int i = frame; i + 3 <= strand.Length; i += 3)
                {
                    if (CodonTable.IsStop(strand, i, code))
                    {
                        if (open >= 0 && (i - open) / 3 >= ZCurveGeneProfile.MinResidues)
                        {
                            var cds = reverse ? new Cds(id, record.Length - (i + 3), record.Length - open, true) : new Cds(id, open, i + 3, false);
                            found.Add(Orf.Of(cds, strand.Substring(open, i + 3 - open), code, truthStops.Contains(cds.StopKey)));
                        }
                        open = -1;
                    }
                    else if (open < 0 && CodonTable.IsStart(strand, i)) open = i;
                }
            }
        }
    }
    return found;
}

internal sealed record Genome(string Accession, string Kind, Dictionary<string, string> Records, Dictionary<string, string> CodeOf, bool Train,
    double Gc, long Bases, List<Cds> Truth, string Family);

internal readonly record struct Cds(string Record, int Start, int End, bool Reverse)
{
    public (string Record, bool Reverse, int Stop) StopKey => (Record, Reverse, Reverse ? Start : End);

    public string GeneOf(string record) => ZCurveGeneProfile.CodingSequence(record, Start, End, Reverse);
}

internal sealed record StartCandidate(Cds Cds, bool IsTrue, double[] Region, double[] Order);

internal sealed record Query(int Genome, Cds Cds, sbyte[] Profile, int Residues)
{
    public int Windows => Profile.Length / ZCurveCodonProfile.QueryStride;
}

internal sealed record Orf(Cds Cds, bool Coding, double[] Codon, double[] Third, double Gc, int Length)
{
    public static Orf Of(Cds cds, string gene, string code, bool coding)
    {
        var windows = ZCurveCodonProfile.FeaturesFromGene(gene, code);
        int count = windows.Length / ZCurveCodonProfile.FeatureCount;
        var codon = new double[ZCurveCodonProfile.FeatureCount];
        for (int w = 0; w < count; w++)
            for (int f = 0; f < codon.Length; f++) codon[f] += windows[w * codon.Length + f] / count;
        var third = new double[3];
        int codons = gene.Length / 3 - 1;
        for (int c = 0; c < codons; c++)
        {
            var (x, y, z) = CodonTable.Axes(gene[3 * c + 2]);
            third[0] += x / (double)codons;
            third[1] += y / (double)codons;
            third[2] += z / (double)codons;
        }
        double gc = gene.Count(b => b is 'G' or 'C') / (double)gene.Length;
        return new Orf(cds, coding, codon, third, gc, gene.Length);
    }
}

internal static class CodonTable
{
    private const string bases = "TCAG";

    public static int IndexOf(string sequence, int i)
    {
        int a = bases.IndexOf(sequence[i]), b = bases.IndexOf(sequence[i + 1]), c = bases.IndexOf(sequence[i + 2]);
        return a < 0 || b < 0 || c < 0 ? -1 : 16 * a + 4 * b + c;
    }

    public static bool IsStart(string sequence, int i) =>
        sequence[i + 1] == 'T' && sequence[i + 2] == 'G' && sequence[i] is 'A' or 'G' or 'T';

    public static bool IsStop(string sequence, int i, string code = ZCurveGeneProfile.standardCode) =>
        IndexOf(sequence, i) is int index && index >= 0 && code[index] == '*';

    // The Z-curve axes of one base (as ZCurveProfile.Axes): purine/pyrimidine, amino/keto, weak/strong.
    public static (int X, int Y, int Z) Axes(char @base) => @base switch
    {
        'A' => (1, 1, -1),
        'C' => (-1, 1, 1),
        'G' => (1, -1, 1),
        'T' => (-1, -1, -1),
        _ => (0, 0, 0),
    };
}

// A set of genes as ProteinSearch sees them: one codon profile per gene, sorted by length so a short query reads only its 10% band.
// A gene may come in several versions (other starts, the same stop): its score is its best version's, and no version competes with it.
internal sealed class Pool
{
    private readonly (int Genome, (string, bool, int) StopKey, ZCurveCodonProfile Profile, int Residues, int Windows)[] genes;
    private readonly HashSet<(int, (string, bool, int))> stops;

    private Pool((int, (string, bool, int), ZCurveCodonProfile, int, int)[] genes)
    {
        this.genes = genes;
        stops = genes.Select(g => (g.Item1, g.Item2)).ToHashSet();
    }

    public static Pool Of(IEnumerable<(int Genome, IEnumerable<(Cds Cds, string Gene, string Code)> Genes)> layers)
    {
        var list = new List<(int, (string, bool, int), ZCurveCodonProfile, int, int)>();
        foreach (var (genome, layer) in layers)
            foreach (var (cds, gene, code) in layer)
                if (Build(gene, code) is { } profile)
                    list.Add((genome, cds.StopKey, profile, profile.Genes[0].Residues, profile.Genes[0].WindowCount));
        return new Pool([.. list.OrderBy(g => g.Item4)]);
    }

    public bool Has(int genome, (string, bool, int) stopKey) => stops.Contains((genome, stopKey));

    // Every candidate's score but the query's own gene's, highest first; its own (best version's) score and whether any version may
    // compete under the length rule.
    public double[] OtherScores(Query query, out double own, out bool ownIsCandidate)
    {
        var scores = new List<double>();
        own = double.NegativeInfinity;
        ownIsCandidate = false;
        int from = 0, to = genes.Length;
        if (query.Residues < ZCurveGeneProfile.LongResidues)
        {
            from = LowerBound(query.Residues - (int)Math.Floor(ProteinSearch.LengthBand * query.Residues));
            to = LowerBound(query.Residues + (int)Math.Floor(ProteinSearch.LengthBand * query.Residues) + 1);
        }
        else from = LowerBound(ZCurveGeneProfile.LongResidues);
        for (int i = from; i < to; i++)
        {
            if (!IsCandidate(query, genes[i].Residues, genes[i].Windows)) continue;
            double score = genes[i].Profile.Score(query.Profile, 0);
            if (genes[i].Genome == query.Genome && genes[i].StopKey == query.Cds.StopKey) { own = Math.Max(own, score); ownIsCandidate = true; }
            else scores.Add(score);
        }
        scores.Sort((a, b) => b.CompareTo(a));
        return [.. scores];
    }

    public static (double Score, bool IsCandidate) ScoreOne(Query query, string gene, string code) =>
        Build(gene, code) is { } profile && IsCandidate(query, profile.Genes[0].Residues, profile.Genes[0].WindowCount)
            ? (profile.Score(query.Profile, 0), true) : (double.NaN, false);

    private static bool IsCandidate(Query query, int residues, int windows) => query.Residues >= ZCurveGeneProfile.LongResidues
        ? residues >= ZCurveGeneProfile.LongResidues && windows >= Math.Min(query.Windows, 3)
        : Math.Abs(residues - query.Residues) <= ProteinSearch.LengthBand * query.Residues;

    private static ZCurveCodonProfile? Build(string gene, string code)
    {
        var profile = ZCurveCodonProfile.FromCodingSequences([(0, 0, gene.Length, false, ZCurveGeneProfile.NoFamily, gene)], code);
        return profile.Genes.Count == 1 ? profile : null;
    }

    private int LowerBound(int residues)
    {
        int low = 0, high = genes.Length;
        while (low < high)
        {
            int mid = (low + high) / 2;
            if (genes[mid].Residues < residues) low = mid + 1; else high = mid;
        }
        return low;
    }
}

// Class-balanced logistic regression on standardized features, Newton steps with a small ridge (as gene_class_check.cs, on plain arrays).
internal sealed class Logistic
{
    private const double ridge = 1e-3;
    private const int steps = 25;

    private readonly double[] mean, sd, beta;

    private Logistic(double[] mean, double[] sd, double[] beta) => (this.mean, this.sd, this.beta) = (mean, sd, beta);

    public static Logistic Fit(double[][] x, bool[] y)
    {
        int d = x[0].Length;
        var mean = Enumerable.Range(0, d).Select(j => x.Average(v => v[j])).ToArray();
        var sd = Enumerable.Range(0, d).Select(j => Math.Sqrt(x.Average(v => (v[j] - mean[j]) * (v[j] - mean[j]))) is var s && s > 0 ? s : 1).ToArray();
        int positives = y.Count(v => v);
        double positiveWeight = y.Length / (2.0 * positives), negativeWeight = y.Length / (2.0 * (y.Length - positives));
        var model = new Logistic(mean, sd, new double[d + 1]);
        for (int step = 0; step < steps; step++)
        {
            var gradient = new double[d + 1];
            var hessian = new double[d + 1, d + 1];
            for (int i = 0; i < x.Length; i++)
            {
                var z = model.Design(x[i]);
                double p = 1 / (1 + Math.Exp(-model.Linear(z))), w = y[i] ? positiveWeight : negativeWeight;
                double residual = w * ((y[i] ? 1 : 0) - p), curvature = w * p * (1 - p);
                for (int a = 0; a <= d; a++)
                {
                    gradient[a] += residual * z[a];
                    for (int b = 0; b <= d; b++) hessian[a, b] += curvature * z[a] * z[b];
                }
            }
            for (int a = 0; a <= d; a++) { gradient[a] -= ridge * model.beta[a]; hessian[a, a] += ridge; }
            var delta = Solve(hessian, gradient);
            for (int a = 0; a <= d; a++) model.beta[a] += delta[a];
            if (delta.Max(Math.Abs) < 1e-9) break;
        }
        return model;
    }

    public double Score(double[] values) => Linear(Design(values));

    private double[] Design(double[] values) => [1, .. values.Select((v, j) => (v - mean[j]) / sd[j])];

    private double Linear(double[] z)
    {
        double sum = 0;
        for (int a = 0; a < z.Length; a++) sum += beta[a] * z[a];
        return sum;
    }

    private static double[] Solve(double[,] matrix, double[] vector)
    {
        int n = vector.Length;
        var a = (double[,])matrix.Clone();
        var b = (double[])vector.Clone();
        for (int col = 0; col < n; col++)
        {
            int pivot = Enumerable.Range(col, n - col).MaxBy(r => Math.Abs(a[r, col]));
            for (int k = 0; k < n; k++) (a[col, k], a[pivot, k]) = (a[pivot, k], a[col, k]);
            (b[col], b[pivot]) = (b[pivot], b[col]);
            for (int r = col + 1; r < n; r++)
            {
                double factor = a[r, col] / a[col, col];
                for (int k = col; k < n; k++) a[r, k] -= factor * a[col, k];
                b[r] -= factor * b[col];
            }
        }
        var solution = new double[n];
        for (int r = n - 1; r >= 0; r--)
        {
            double sum = b[r];
            for (int k = r + 1; k < n; k++) sum -= a[r, k] * solution[k];
            solution[r] = sum / a[r, r];
        }
        return solution;
    }
}
