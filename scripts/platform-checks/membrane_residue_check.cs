#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.Text.RegularExpressions;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// L41 phase 5, the membrane-like mark's accuracy on the residue layer (fixed 2026-12-17 before its run). codon_from_residue_check.cs found
// 0.68-1.74% of marks flip when GeneProfiles.MembraneRule / MembraneScore read the 27 from ZCurveResidueProfile.ToCodonProfile() (the 4-bit
// 27 re-encoded as int8) instead of gene_profile_codon: agreement, which can't tell worse from different. This judges both against each
// gene's own stored name (gene_name, gene_class_check.cs --live's labels: membrane = a name stating a membrane function, set (b);
// soluble = machinery + enzyme; hypothetical, generic "transmembrane" and transporter parts dropped), with the shipped cuts unchanged.
// Sample: public records with both layers and a labelled gene, seeded by md5 of accession, record and seed, per kind.
// Per kind: balanced accuracy and marked genes that are membrane on each layer, residue minus int8 with a 95% CI (1,000 resamples of
// records), and AUC of the score on each. Rule: the mark may read the residue layer if, in every kind, its balanced accuracy and its
// marked-that-are-membrane share are each at most 1 point under the int8 layer's (point estimates; the CI is reported). Otherwise it keeps
// reading gene_profile_codon, or its cuts are refit (a card of its own).
// --virus-cut (fixed 2026-12-17 before its run, after viruses alone failed the rule above; arm (c) of the design the author approved):
// up to 20,000 viruses, halves by the sample's md5 order (even A, odd B). On A, the peak cut of best balanced accuracy on the residue
// values (the midpoint to the next lower score, as shipped cuts are). On B: (a) the shipped cut on int8, (b) the shipped cut on residue,
// (c) the refit cut on residue, (c) minus (a) with a 95% CI over records. Passes if (c) on B is at most 1 point under (a) on B.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run -c Release scripts/platform-checks/membrane_residue_check.cs [--virus-cut]
const int seed = 20261217, resamples = 1000;
const double allowedDrop = 0.01;
var sample = new (string Kind, int Count)[] { ("bacterium", 300), ("archaeon", 150), ("virus", 3000), ("eukaryote", 40) };
var stopwatch = Stopwatch.StartNew();
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
bool virusCut = args.Contains("--virus-cut");
var random = new Random(seed);

var membraneFunction = new Regex(@"permease|symporter|antiporter|transporter|(^|[^a-z])(anti)?holin", RegexOptions.IgnoreCase);
var transporterPart = new Regex(@"ATP-binding|ATPase|substrate-binding|solute-binding|periplasmic|binding protein|autotransporter", RegexOptions.IgnoreCase);
var genericMembrane = new Regex(@"permease|transmembrane|integral membrane|symporter|antiporter", RegexOptions.IgnoreCase);
var machinery = new Regex(@"ribosomal protein [LS]\d|tRNA synthetase|tRNA ligase|DNA-directed RNA polymerase subunit|elongation factor|chaperone",
    RegexOptions.IgnoreCase);
var enzyme = new Regex(@"kinase|dehydrogenase|synthase|synthetase|isomerase|aldolase|mutase|epimerase|transferase|hydrolase|reductase",
    RegexOptions.IgnoreCase);
var notEnzyme = new Regex(@"NADH|quinone|cytochrome|ATP synthase|succinate dehydrogenase|formate dehydrogenase|membrane|transport|permease|" +
    "signal peptidase|secretion|sensor histidine kinase|serine/threonine protein kinase|glycosyl ?transferase|" +
    "1-acyl-sn-glycerol-3-phosphate acyltransferase", RegexOptions.IgnoreCase);
var receptorKinase = new Regex(@"receptor|LRR|leucine-rich repeat.*kinase|resistance kinase|wall-associated", RegexOptions.IgnoreCase);

// gene_class_check.cs's NameClass, membrane (b) against soluble: true membrane, false soluble, null unlabelled.
bool? Label(string name)
{
    if (name.Contains("hypothetical", StringComparison.OrdinalIgnoreCase)) return null;
    bool function = membraneFunction.IsMatch(name) && !transporterPart.IsMatch(name);
    bool anyMembrane = function || genericMembrane.IsMatch(name) || membraneFunction.IsMatch(name);
    if (machinery.IsMatch(name)) return anyMembrane ? null : false;
    if (function) return true;
    if (anyMembrane) return null;
    return enzyme.IsMatch(name) && !notEnzyme.IsMatch(name) && !receptorKinase.IsMatch(name) ? false : null;
}

var labelOf = new Dictionary<int, bool>();
await using (var command = dataSource.CreateCommand("select id, name from gene_name_text"))
await using (var reader = await command.ExecuteReaderAsync())
    while (await reader.ReadAsync())
        if (Label(reader.GetString(1)) is bool label) labelOf[reader.GetInt32(0)] = label;
Console.WriteLine($"{labelOf.Count(l => l.Value):N0} membrane and {labelOf.Count(l => !l.Value):N0} soluble names.");

if (virusCut)
{
    var shipped = GeneProfiles.MembraneRule("virus")!.Value;
    // Per labelled gene: its record's index among the sampled records, int8 and residue peak scores, label.
    var genes = new List<(int Record, double Int8, double Residue, bool Membrane)>();
    var viruses = await SampleAsync("virus", 20000);
    for (int v = 0; v < viruses.Count; v++)
    {
        var (id, names) = viruses[v];
        var codon = (await GeneProfiles.ReadAsync(dataSource, id))!;
        var fromResidue = (await GeneProfiles.ReadResidueAsync(dataSource, id))!.ToCodonProfile();
        if (!fromResidue.Genes.SequenceEqual(codon.Genes)) throw new InvalidDataException($"Record {id}: the residue genes aren't the codon genes in order.");
        if (names.Length != codon.Genes.Count) continue;
        for (int g = 0; g < names.Length; g++)
            if (names[g] is int name && labelOf.TryGetValue(name, out bool membrane) && codon.Genes[g].WindowCount > 0)
                genes.Add((v, GeneProfiles.MembraneScore(codon, g, shipped.Score), GeneProfiles.MembraneScore(fromResidue, g, shipped.Score), membrane));
    }
    var train = genes.Where(x => x.Record % 2 == 0).ToList();
    var test = genes.Where(x => x.Record % 2 == 1).ToList();
    double refit = BestCut(train.Select(x => x.Residue).ToArray(), train.Select(x => x.Membrane).ToArray());
    double shippedOnTrain = BalancedOf(train, x => x.Residue >= shipped.Cut);
    double refitOnTrain = BalancedOf(train, x => x.Residue >= refit);
    Func<(int Record, double Int8, double Residue, bool Membrane), bool>[] arms =
        [x => x.Int8 >= shipped.Cut, x => x.Residue >= shipped.Cut, x => x.Residue >= refit];
    var byRecord = test.GroupBy(x => x.Record).Select(g => g.ToList()).ToList();
    var diffs = new double[resamples];
    for (int r = 0; r < resamples; r++)
    {
        var drawn = Enumerable.Range(0, byRecord.Count).SelectMany(_ => byRecord[random.Next(byRecord.Count)]).ToList();
        diffs[r] = BalancedOf(drawn, arms[2]) - BalancedOf(drawn, arms[0]);
    }
    Array.Sort(diffs);
    Console.WriteLine($"Viruses: {viruses.Count} records; half A {train.Count(x => x.Membrane)} membrane / {train.Count(x => !x.Membrane)} soluble genes, " +
        $"half B {test.Count(x => x.Membrane)} / {test.Count(x => !x.Membrane)}.");
    Console.WriteLine($"Shipped cut {F(shipped.Cut, "F4")}; refit on half A's residue values {F(refit, "F4")} (half A balanced {F(shippedOnTrain)} -> {F(refitOnTrain)}).");
    Console.WriteLine("Arm on half B,Balanced accuracy,Marked that are membrane,Membrane marked,Soluble marked");
    string[] armNames = ["(a) int8, shipped cut", "(b) residue, shipped cut", "(c) residue, refit cut"];
    for (int a = 0; a < arms.Length; a++)
        Console.WriteLine(string.Join(",", armNames[a], F(BalancedOf(test, arms[a])), F(test.Where(arms[a]).Average(x => x.Membrane ? 1.0 : 0)),
            F(test.Where(x => x.Membrane).Average(x => arms[a](x) ? 1.0 : 0)), F(test.Where(x => !x.Membrane).Average(x => arms[a](x) ? 1.0 : 0))));
    double difference = BalancedOf(test, arms[2]) - BalancedOf(test, arms[0]);
    Console.WriteLine($"(c) minus (a): {F(difference, "+0.0000;-0.0000")} (CI {F(diffs[25], "F4")} to {F(diffs[974], "F4")}). Rule: at least -{allowedDrop}: " +
        (difference >= -allowedDrop ? "PASSES, the virus mark may read the residue layer with the refit cut" : "FAILS, the virus mark keeps gene_profile_codon"));
    Console.WriteLine($"{stopwatch.Elapsed.TotalSeconds:F0} s");
    return;
}

static double BalancedOf(List<(int Record, double Int8, double Residue, bool Membrane)> genes,
    Func<(int Record, double Int8, double Residue, bool Membrane), bool> marked)
{
    double hit = 0, positives = 0, rejected = 0, negatives = 0;
    foreach (var gene in genes)
    {
        bool membrane = gene.Membrane, mark = marked(gene);
        if (membrane) { positives++; if (mark) hit++; }
        else { negatives++; if (!mark) rejected++; }
    }
    return (hit / positives + rejected / negatives) / 2;
}

// The cut of best balanced accuracy, set at the midpoint to the next lower score so no gene sits on it (as GeneProfiles' shipped cuts).
static double BestCut(double[] score, bool[] membrane)
{
    var order = Enumerable.Range(0, score.Length).OrderByDescending(i => score[i]).ToArray();
    double positives = membrane.Count(m => m), negatives = score.Length - positives, hit = 0, falseMarked = 0, best = -1, cut = 0;
    for (int i = 0; i < order.Length; i++)
    {
        if (membrane[order[i]]) hit++; else falseMarked++;
        if (i + 1 < order.Length && score[order[i + 1]] == score[order[i]]) continue;
        double balanced = (hit / positives + (negatives - falseMarked) / negatives) / 2;
        if (balanced <= best) continue;
        best = balanced;
        cut = i + 1 < order.Length ? (score[order[i]] + score[order[i + 1]]) / 2 : score[order[i]];
    }
    return cut;
}

var lines = new List<string> { "Kind,Records,Membrane genes,Soluble genes,Balanced int8,Balanced residue,Difference,CI low,CI high," +
    "Marked that are membrane int8,residue,Difference,CI low,CI high,AUC int8,AUC residue" };
var stops = new List<string>();
foreach (var (kind, count) in sample)
{
    var rule = GeneProfiles.MembraneRule(kind)!.Value;
    // Per record: true and false positives and negatives on each layer (0 int8, 1 residue), for the bootstrap.
    var perRecord = new List<int[,]>();
    var scores = new List<(double Int8, double Residue, bool Membrane)>();
    foreach (var (id, names) in await SampleAsync(kind, count))
    {
        var codon = (await GeneProfiles.ReadAsync(dataSource, id))!;
        var fromResidue = (await GeneProfiles.ReadResidueAsync(dataSource, id))!.ToCodonProfile();
        if (!fromResidue.Genes.SequenceEqual(codon.Genes)) throw new InvalidDataException($"Record {id}: the residue genes aren't the codon genes in order.");
        if (names.Length != codon.Genes.Count) continue;
        var counts = new int[2, 4];
        for (int g = 0; g < names.Length; g++)
        {
            if (names[g] is not int name || !labelOf.TryGetValue(name, out bool membrane) || codon.Genes[g].WindowCount == 0) continue;
            double int8 = GeneProfiles.MembraneScore(codon, g, rule.Score), residue = GeneProfiles.MembraneScore(fromResidue, g, rule.Score);
            scores.Add((int8, residue, membrane));
            counts[0, Cell(int8 >= rule.Cut, membrane)]++;
            counts[1, Cell(residue >= rule.Cut, membrane)]++;
        }
        if (counts[0, 0] + counts[0, 1] + counts[0, 2] + counts[0, 3] > 0) perRecord.Add(counts);
    }
    var total = Sum(perRecord);
    var (balanced, precision) = (new[] { Balanced(total, 0), Balanced(total, 1) }, new[] { Precision(total, 0), Precision(total, 1) });
    var balancedDiffs = new double[resamples];
    var precisionDiffs = new double[resamples];
    for (int r = 0; r < resamples; r++)
    {
        var drawn = Sum(Enumerable.Range(0, perRecord.Count).Select(_ => perRecord[random.Next(perRecord.Count)]).ToList());
        balancedDiffs[r] = Balanced(drawn, 1) - Balanced(drawn, 0);
        precisionDiffs[r] = Precision(drawn, 1) - Precision(drawn, 0);
    }
    Array.Sort(balancedDiffs);
    Array.Sort(precisionDiffs);
    var truth = scores.Select(s => s.Membrane).ToArray();
    lines.Add(string.Join(",", kind, perRecord.Count, total[0, 0] + total[0, 1], total[0, 2] + total[0, 3],
        F(balanced[0]), F(balanced[1]), F(balanced[1] - balanced[0], "+0.0000;-0.0000"), F(balancedDiffs[25], "F4"), F(balancedDiffs[974], "F4"),
        F(precision[0]), F(precision[1]), F(precision[1] - precision[0], "+0.0000;-0.0000"), F(precisionDiffs[25], "F4"), F(precisionDiffs[974], "F4"),
        F(Auc(scores.Select(s => s.Int8).ToArray(), truth)), F(Auc(scores.Select(s => s.Residue).ToArray(), truth))));
    if (balanced[1] < balanced[0] - allowedDrop || precision[1] < precision[0] - allowedDrop)
        stops.Add($"{kind}: balanced {F(balanced[0])} -> {F(balanced[1])}, marked that are membrane {F(precision[0])} -> {F(precision[1])}");
}
lines.Add("");
lines.Add($"Rule: balanced accuracy and marked-that-are-membrane each at most {allowedDrop:P0} under int8 in every kind: " +
    (stops.Count == 0 ? "PASSES, the mark may read the residue layer" : "FAILS (" + string.Join("; ", stops) + "), the mark keeps gene_profile_codon"));
lines.Add($"{stopwatch.Elapsed.TotalSeconds:F0} s");
Console.WriteLine(string.Join(Environment.NewLine, lines));

async Task<List<(long Id, int?[] Names)>> SampleAsync(string kind, int count)
{
    await using var command = dataSource.CreateCommand(
        "select r.id, n.names from sequence_record r join sequence_source s on s.id = r.source_id join gene_name n on n.sequence_id = r.id " +
        "where r.kind = $1 and s.owner_id is null and n.names && $2 " +
        $"and exists (select 1 from {GeneProfiles.Table} g where g.sequence_id = r.id and g.window_count > 0) " +
        $"and exists (select 1 from {GeneProfiles.ResidueTable} g where g.sequence_id = r.id) " +
        "order by md5(s.accession || r.record_id || $3) limit $4");
    command.Parameters.AddWithValue(kind);
    command.Parameters.AddWithValue(labelOf.Keys.Select(k => (int?)k).ToArray());
    command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
    command.Parameters.AddWithValue(count);
    var records = new List<(long, int?[])>();
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync()) records.Add((reader.GetInt64(0), reader.GetFieldValue<int?[]>(1)));
    return records;
}

// Cells: 0 true positive, 1 false negative, 2 false positive, 3 true negative.
static int Cell(bool marked, bool membrane) => membrane ? (marked ? 0 : 1) : (marked ? 2 : 3);

static int[,] Sum(List<int[,]> records)
{
    var total = new int[2, 4];
    foreach (var counts in records)
        for (int layer = 0; layer < 2; layer++)
            for (int c = 0; c < 4; c++) total[layer, c] += counts[layer, c];
    return total;
}

static double Balanced(int[,] t, int layer) =>
    (t[layer, 0] / (double)(t[layer, 0] + t[layer, 1]) + t[layer, 3] / (double)(t[layer, 2] + t[layer, 3])) / 2;

static double Precision(int[,] t, int layer) => t[layer, 0] / (double)(t[layer, 0] + t[layer, 2]);

// Mann-Whitney AUC: the chance a membrane gene outscores a soluble one, ties counting half.
static double Auc(double[] score, bool[] membrane)
{
    var order = Enumerable.Range(0, score.Length).OrderBy(i => score[i]).ToArray();
    double rankSum = 0;
    for (int i = 0; i < order.Length;)
    {
        int j = i;
        while (j < order.Length && score[order[j]] == score[order[i]]) j++;
        double rank = (i + j + 1) / 2.0;
        for (int k = i; k < j; k++) if (membrane[order[k]]) rankSum += rank;
        i = j;
    }
    long positives = membrane.Count(m => m), negatives = membrane.Length - positives;
    return (rankSum - positives * (positives + 1) / 2.0) / (positives * (double)negatives);
}

static string F(double value, string format = "F3") => value.ToString(format, CultureInfo.InvariantCulture);
