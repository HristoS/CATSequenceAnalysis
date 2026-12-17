#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Globalization;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

// L41 build, phase 5 (2026-12-17): can what reads the stored codon layer's 27 numbers read them from the residue layer instead
// (ZCurveResidueProfile.ToCodonProfile: the 27 at 4 bits, step 0.36 sd, re-encoded as int8), so that gene_profile_codon can go? Read-only,
// database only. Sample: seeded BV-BRC records with both layers (md5 of the accession with the seed), per kind, plus annotated NCBI
// eukaryotes. Per record, the stored codon profile against the one derived from the residue rows (same genes, same order, checked):
// - the 27 numbers per window, in sd units (each number is whitened by ZCurveCodonProfile.Scale): mean and 99th percentile of |change|;
// - the classic 9 numbers per window the gene drawing shows (ToGeneProfile), in units of each number's sd over the sample;
// - hydropathy (GeneProfiles.Hydropathy): Pearson r and mean |change| in units of its sd;
// - the membrane-like mark (GeneProfiles.MembraneRule / MembraneScore, cuts fitted on the int8 layer): genes whose mark flips, and the
//   membrane-like share on each;
// - gene matching (GeneMatching.ReciprocalPairs) between record pairs of the sample (same genus where the sample has one, else the next
//   record of the kind; gene product under GeneMatching.MaxGeneProduct): stored pairs kept, and pair counts.
// Rules fixed before the run: the membrane-like mark may move to the derived numbers if at most 1.0% of genes flip and the membrane-like
// share moves at most 0.5 point, in every kind; gene matching if at least 98% of stored pairs are kept and the pair count moves at most 2%.
// The drawing and hydropathy numbers are reported, not gated. A consumer that fails keeps reading gene_profile_codon, or its cut is refit.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run -c Release scripts/platform-checks/codon_from_residue_check.cs
const int seed = 20261217, eukaryotes = 6;
const double flipAllowed = 1.0, shareAllowed = 0.5, pairsKeptNeeded = 98, pairCountAllowed = 2;
var perKind = new Dictionary<string, int> { ["bacterium"] = 80, ["archaeon"] = 30, ["virus"] = 120, ["plasmid"] = 30 };
await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());

var records = new List<(long Id, string Kind, string? Genus, string Accession)>();
foreach (var (kind, count) in perKind)
    await AddAsync("s.provider = 'BV-BRC' and r.kind = $1", kind, count);
await AddAsync("s.provider = 'NCBI' and r.kind = $1", "eukaryote", eukaryotes);

async Task AddAsync(string where, string kind, int count)
{
    await using var command = dataSource.CreateCommand(
        "select r.id, r.kind, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id " +
        $"where {where} and s.owner_id is null and exists (select 1 from {GeneProfiles.Table} g where g.sequence_id = r.id and g.window_count > 0) " +
        $"and exists (select 1 from {GeneProfiles.ResidueTable} g where g.sequence_id = r.id) order by md5(s.accession || r.record_id || $2) limit $3");
    command.Parameters.AddWithValue(kind);
    command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
    command.Parameters.AddWithValue(count);
    await using var reader = await command.ExecuteReaderAsync();
    while (await reader.ReadAsync())
        records.Add((reader.GetInt64(0), reader.GetString(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.GetString(3)));
}

var profiles = new Dictionary<long, (ZCurveCodonProfile Stored, ZCurveCodonProfile Derived)>();
foreach (var record in records)
{
    var stored = (await GeneProfiles.ReadAsync(dataSource, record.Id))!;
    var derived = (await GeneProfiles.ReadResidueAsync(dataSource, record.Id))!.ToCodonProfile();
    if (!derived.Genes.SequenceEqual(stored.Genes)) throw new InvalidDataException($"Record {record.Id}: the residue genes aren't the codon genes in order.");
    profiles[record.Id] = (stored, derived);
}
Console.WriteLine($"{records.Count} records, {profiles.Values.Sum(p => p.Stored.Genes.Count):N0} genes, {profiles.Values.Sum(p => p.Stored.WindowCount):N0} windows.");

static double Quantile(List<double> values, double q)
{
    if (values.Count == 0) return double.NaN;
    values.Sort();
    return values[Math.Min(values.Count - 1, (int)(q * values.Count))];
}
static string F(double value, string format = "F3") => value.ToString(format, CultureInfo.InvariantCulture);

var lines = new List<string> { "Kind,Measure,Value" };
var stops = new List<string>();
const int codonFeatures = ZCurveCodonProfile.FeatureCount, classicFeatures = ZCurveGeneProfile.FeatureCount;
foreach (var kind in records.Select(r => r.Kind).Distinct().Append("all"))
{
    var ids = records.Where(r => kind == "all" || r.Kind == kind).Select(r => r.Id).ToList();
    var codonChange = new List<double>();
    var classicStored = new List<double>[classicFeatures];
    var classicChange = new List<double>[classicFeatures];
    for (int f = 0; f < classicFeatures; f++) (classicStored[f], classicChange[f]) = (new(), new());
    var hydroStored = new List<double>();
    var hydroDerived = new List<double>();
    int genes = 0, flips = 0, likeStored = 0, likeDerived = 0, marked = 0;
    foreach (var id in ids)
    {
        var (stored, derived) = profiles[id];
        var classic = (Stored: stored.ToGeneProfile(), Derived: derived.ToGeneProfile());
        var rule = GeneProfiles.MembraneRule(records.First(r => r.Id == id).Kind);
        for (int g = 0; g < stored.Genes.Count; g++)
        {
            genes++;
            var (a, b) = (stored.WindowsOf(g), derived.WindowsOf(g));
            for (int i = 0; i < a.Length; i++) codonChange.Add(Math.Abs(b[i] - a[i]) * ZCurveCodonProfile.Scale[i % codonFeatures]);
            var (ca, cb) = (classic.Stored.WindowsOf(g), classic.Derived.WindowsOf(g));
            for (int i = 0; i < ca.Length; i++)
            {
                classicStored[i % classicFeatures].Add(ca[i]);
                classicChange[i % classicFeatures].Add(cb[i] - ca[i]);
            }
            hydroStored.Add(GeneProfiles.Hydropathy(stored, g));
            hydroDerived.Add(GeneProfiles.Hydropathy(derived, g));
            if (rule is not { } r) continue;
            marked++;
            bool before = GeneProfiles.MembraneScore(stored, g, r.Score) >= r.Cut, after = GeneProfiles.MembraneScore(derived, g, r.Score) >= r.Cut;
            if (before) likeStored++;
            if (after) likeDerived++;
            if (before != after) flips++;
        }
    }
    lines.Add($"{kind},records,{ids.Count}");
    lines.Add($"{kind},genes,{genes}");
    lines.Add($"{kind},27 numbers: mean |change| (sd),{F(codonChange.Average())}");
    lines.Add($"{kind},27 numbers: 99th percentile |change| (sd),{F(Quantile(codonChange, 0.99))}");
    double worstClassic = 0;
    for (int f = 0; f < classicFeatures; f++)
    {
        double mean = classicStored[f].Average(), sd = Math.Sqrt(classicStored[f].Average(v => (v - mean) * (v - mean)));
        double change = classicChange[f].Average(Math.Abs) / sd;
        worstClassic = Math.Max(worstClassic, change);
        lines.Add($"{kind},classic number {f}: mean |change| (sd),{F(change)}");
    }
    lines.Add($"{kind},classic 9: worst mean |change| (sd),{F(worstClassic)}");
    double hm = hydroStored.Average(), dm = hydroDerived.Average();
    double hsd = Math.Sqrt(hydroStored.Average(v => (v - hm) * (v - hm))), dsd = Math.Sqrt(hydroDerived.Average(v => (v - dm) * (v - dm)));
    double r2 = hydroStored.Zip(hydroDerived).Average(p => (p.First - hm) * (p.Second - dm)) / (hsd * dsd);
    lines.Add($"{kind},hydropathy r,{F(r2, "F4")}");
    lines.Add($"{kind},hydropathy mean |change| (sd),{F(hydroStored.Zip(hydroDerived).Average(p => Math.Abs(p.Second - p.First)) / hsd)}");
    if (marked == 0) continue;
    double flipPercent = 100.0 * flips / marked, shareChange = 100.0 * (likeDerived - likeStored) / marked;
    lines.Add($"{kind},membrane-like flips %,{F(flipPercent, "F2")}");
    lines.Add($"{kind},membrane-like % stored / derived,{F(100.0 * likeStored / marked, "F2")} / {F(100.0 * likeDerived / marked, "F2")}");
    if (kind != "all" && (flipPercent > flipAllowed || Math.Abs(shareChange) > shareAllowed))
        stops.Add($"membrane-like mark in {kind}: {flipPercent:F2}% flip, share {shareChange:+0.00;-0.00} points");
}

// Gene matching: pairs within the sample, the same genus first.
var pairs = new List<(long A, long B, string Kind)>();
foreach (var group in records.GroupBy(r => r.Kind))
{
    var left = group.ToList();
    while (left.Count > 1)
    {
        var a = left[0];
        left.RemoveAt(0);
        int partner = left.FindIndex(r => a.Genus is not null && r.Genus == a.Genus);
        if (partner < 0) partner = 0;
        var b = left[partner];
        left.RemoveAt(partner);
        if ((long)profiles[a.Id].Stored.Genes.Count * profiles[b.Id].Stored.Genes.Count <= GeneMatching.MaxGeneProduct) pairs.Add((a.Id, b.Id, group.Key));
    }
}
int threads = Math.Max(1, Environment.ProcessorCount / 2);
foreach (var kind in pairs.Select(p => p.Kind).Distinct().Append("all"))
{
    long storedPairs = 0, derivedPairs = 0, kept = 0;
    int count = 0;
    foreach (var (a, b, _) in pairs.Where(p => kind == "all" || p.Kind == kind))
    {
        count++;
        var before = GeneMatching.ReciprocalPairs(profiles[a].Stored, profiles[b].Stored, threads).Select(p => (p.Gene, p.Other)).ToHashSet();
        var after = GeneMatching.ReciprocalPairs(profiles[a].Derived, profiles[b].Derived, threads).Select(p => (p.Gene, p.Other)).ToHashSet();
        storedPairs += before.Count;
        derivedPairs += after.Count;
        kept += before.Count(after.Contains);
    }
    if (storedPairs == 0) continue;
    double keptPercent = 100.0 * kept / storedPairs, countChange = 100.0 * (derivedPairs - storedPairs) / storedPairs;
    lines.Add($"{kind},gene matching: record pairs,{count}");
    lines.Add($"{kind},gene matching: reciprocal pairs stored / derived,{storedPairs} / {derivedPairs}");
    lines.Add($"{kind},gene matching: stored pairs kept %,{F(keptPercent, "F2")}");
    if (kind != "all" && (keptPercent < pairsKeptNeeded || Math.Abs(countChange) > pairCountAllowed))
        stops.Add($"gene matching in {kind}: {keptPercent:F2}% of pairs kept, count {countChange:+0.0;-0.0}%");
}
lines.Add("");
lines.Add($"Rule: membrane-like flips <= {flipAllowed}% and share within {shareAllowed} point per kind; gene matching >= {pairsKeptNeeded}% of pairs kept, count within {pairCountAllowed}%; " +
    (stops.Count == 0 ? "both may read the residue layer" : "FAILS: " + string.Join("; ", stops)));
Console.WriteLine(string.Join(Environment.NewLine, lines));
