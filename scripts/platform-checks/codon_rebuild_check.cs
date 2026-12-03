#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
using System.Diagnostics;
using System.Globalization;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// Codon rebuild check (W3b phase 6, 2026-12-03): can what reads the classic 9 numbers per gene window (gene curves, the gene path,
// hydropathy, the membrane marks) read them rebuilt from the codon layer (ZCurveCodonProfile.ToGeneProfile) instead? The rebuild is exact
// in theory (MixedMoments, tested), so what's measured is the int8 rounding and clipping against the classic float16 rows, on every
// record that has both layers.
// Per feature: mean and largest absolute difference, against the feature's spread over all windows. Per kind with a membrane rule: genes
// whose mark changes (classic marked, rebuilt not, and the reverse) and the score's mean absolute difference.
// Rule fixed before the run (6b's assumption): marks may move the membrane-like call on at most 0.5% of a kind's genes; beyond that the
// membrane rules are refitted on the rebuilt numbers (gene_class_check.cs) before they read them, and 6f waits.
// Args: output path (default CodonRebuild_Check.csv).
var output = args.Length > 0 ? args[0] : "CodonRebuild_Check.csv";
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

var records = new List<(long Id, string Kind)>();
await using (var command = dataSource.CreateCommand(
    "select r.id, r.kind from sequence_record r where exists (select 1 from gene_profile_codon c where c.sequence_id = r.id and c.bucket = 0) order by r.id"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync()) records.Add((reader.GetInt64(0), reader.GetString(1)));
Console.WriteLine($"{records.Count:N0} records with both layers.");

const int features = ZCurveGeneProfile.FeatureCount;
var watch = Stopwatch.StartNew();
var totals = new ConcurrentBag<Tally>();
int done = 0, differentGenes = 0;
await Parallel.ForEachAsync(records, new ParallelOptions { MaxDegreeOfParallelism = 8 }, async (record, _) =>
{
    var classic = (await GeneProfiles.ReadAsync(dataSource, record.Id))!;
    var rebuilt = (await GeneProfiles.ReadCodonAsync(dataSource, record.Id))!.ToGeneProfile();
    if (!classic.Genes.SequenceEqual(rebuilt.Genes))
    {
        Interlocked.Increment(ref differentGenes);
        return;
    }
    var tally = new Tally(record.Kind);
    var rule = GeneProfiles.MembraneRule(record.Kind);
    for (int g = 0; g < classic.Genes.Count; g++)
    {
        double[] want = classic.WindowsOf(g), got = rebuilt.WindowsOf(g);
        for (int i = 0; i < want.Length; i++)
        {
            int f = i % features;
            double difference = Math.Abs(got[i] - want[i]);
            tally.Sum[f] += difference;
            tally.Max[f] = Math.Max(tally.Max[f], difference);
            tally.Value[f] += want[i];
            tally.Square[f] += want[i] * want[i];
        }
        tally.Windows += want.Length / features;
        tally.Genes++;
        tally.Hydropathy += Math.Abs(GeneProfiles.Hydropathy(rebuilt, g) - GeneProfiles.Hydropathy(classic, g));
        if (rule is not { } r) continue;
        double before = GeneProfiles.MembraneScore(classic, g, r.Score), after = GeneProfiles.MembraneScore(rebuilt, g, r.Score);
        tally.Score += Math.Abs(after - before);
        bool wasMarked = before >= r.Cut, isMarked = after >= r.Cut;
        if (wasMarked) tally.Marked++;
        if (wasMarked && !isMarked) tally.Lost++;
        if (!wasMarked && isMarked) tally.Gained++;
    }
    totals.Add(tally);
    if (Interlocked.Increment(ref done) % 5_000 == 0) Console.WriteLine($"  {done:N0} records, {watch.Elapsed.TotalMinutes:F1} min");
});
Console.WriteLine($"{done:N0} records compared in {watch.Elapsed.TotalMinutes:F1} min; {differentGenes} with a different gene list.");

string Number(double value) => value.ToString("G4", CultureInfo.InvariantCulture);
string[] featureNames = ["x mean", "y mean", "z mean", "x trend", "y trend", "z trend", "x curvature", "y curvature", "z curvature"];
var all = totals.ToList();
long windows = all.Sum(t => t.Windows);
var lines = new List<string> { "Part,Name,Count,Mean abs difference,Largest difference,Spread (sd),Mean abs difference / sd" };
for (int f = 0; f < features; f++)
{
    double sum = all.Sum(t => t.Sum[f]), mean = all.Sum(t => t.Value[f]) / windows, sd = Math.Sqrt(all.Sum(t => t.Square[f]) / windows - mean * mean);
    lines.Add(string.Join(",", "feature", featureNames[f], windows, Number(sum / windows), Number(all.Max(t => t.Max[f])), Number(sd), Number(sum / windows / sd)));
}
var stops = new List<string>();
lines.Add("");
lines.Add("Part,Kind,Genes,Hydropathy mean abs difference,Rule,Score mean abs difference,Marked (classic),Lost,Gained,Changed %");
foreach (var kind in all.GroupBy(t => t.Kind).OrderBy(k => k.Key))
{
    long genes = kind.Sum(t => t.Genes), changed = kind.Sum(t => t.Lost + t.Gained);
    var rule = GeneProfiles.MembraneRule(kind.Key);
    double share = 100.0 * changed / genes;
    if (rule is not null && share > 0.5) stops.Add($"{kind.Key} {share:F2}%");
    lines.Add(string.Join(",", "kind", kind.Key, genes, Number(kind.Sum(t => t.Hydropathy) / genes), rule?.Score ?? "",
        rule is null ? "" : Number(kind.Sum(t => t.Score) / genes), kind.Sum(t => t.Marked), kind.Sum(t => t.Lost), kind.Sum(t => t.Gained),
        rule is null ? "" : share.ToString("F3", CultureInfo.InvariantCulture)));
}
lines.Add("");
lines.Add("Rule: the membrane-like call may change on at most 0.5% of a kind's genes," +
    (stops.Count == 0 ? "holds: the marks can read the rebuilt numbers" : "fails: " + string.Join("; ", stops) + ": refit first"));
File.WriteAllLines(output, lines);
Console.WriteLine(string.Join(Environment.NewLine, lines));

sealed class Tally(string kind)
{
    public readonly string Kind = kind;
    public readonly double[] Sum = new double[ZCurveGeneProfile.FeatureCount], Max = new double[ZCurveGeneProfile.FeatureCount];
    public readonly double[] Value = new double[ZCurveGeneProfile.FeatureCount], Square = new double[ZCurveGeneProfile.FeatureCount];
    public long Windows, Genes, Marked, Lost, Gained;
    public double Hydropathy, Score;
}
