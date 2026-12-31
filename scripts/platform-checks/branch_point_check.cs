#:include shared/GeneStructures.cs
#:include shared/ProteinRelatives.cs
#:property PublishAot=false
using System.Diagnostics;
using System.IO.Compression;
using System.Text.RegularExpressions;

// Locating the branch point inside annotated introns (docs/platform/README.md, Open work, Genes; the author's rules, fixed 2026-12-30
// before this run). Read-only: it builds nothing and reads nothing but the genomes already in data/genomes/eukaryotes/. It does not reopen
// the closed line, which is about *finding* introns; here the intron is given and the only question is where inside it the branch
// adenosine sits. Run from the repo root:
//   dotnet run -c Release scripts/platform-checks/branch_point_check.cs [folder] [output.csv]
//
// What is looked for: one main branch point per intron, with occasional alternatives. So the output is a ranked list of candidates per
// intron, the first two kept, and no single A is ever asserted to be the answer: the annotation marks none, so enrichment and conservation
// are all this can show.
// Which introns (the author, 2026-12-30): nuclear spliceosomal GT..AG only. Mitochondrial sequences are dropped by the assembly report's
// Assembly-Unit; tRNA introns never reach a CDS file; group I and II and the one HAC1/hacA-type intron a genome are not GT..AG, so the
// canonical filter drops them.
// Rules a candidate must meet. Distance is from the A to the 3' cut, counted as intron length - index, so the A of the terminal AG sits at
// 2. splice_join_check.cs measures cut - at against a cut at the downstream exon's first base, so its numbers and these differ by a base or
// two; nothing here is compared with them.
//   1. An A 10-80 nt from the cut. The author's rule is >= 15 nt, a soft limit (the spliceosome's proteins need room between the A and the
//      3' site, which must still reach the active centre). The search is deliberately wider so the data can show the limit: the old
//      21/27/34 nt came from a search of 18-40 nt only and is an artefact of that window.
//   2. TRAY around it: T two before, A or G just before, C or T just after. This replaces "a pyrimidine either side", which rejects the
//      branch A of both TACTAAC and TTCTGAC; TRAY is the shared core of the two spellings and is not evidence for either.
//   3. No AG between the A and the 3' site's own AG, except within 10 nt after the A, where an AG can be skipped. The strict form (no AG at
//      all after the A) is reported beside it.
// What ranks the candidates that remain:
//   4. Pairing energy with U2 snRNA's GUAGUA, the A bulged out: the five bases before the A and the one after it, a perfect site being
//      TACTA-A-C. Nearest-neighbour stacking free energies at 37 C, G.U pairs included, the stack across the bulge kept, the bulge's own
//      cost left out because every candidate pays it. Lower is better. It ranks only: the table knows neither the proteins that hold the
//      site nor U2's modified bases. The card leaves one thing open, so it is fixed here and reported: a stack whose two pairs are not both
//      Watson-Crick or G.U has no table entry and contributes nothing, which makes the energy the sum of the helix's stacking runs.
//      Helix-end penalties and the GGUC/CUGG three-stack special case are left out, as is any bulge cost.
//   5. The U-rich stretch, read upstream: the T share of the 20 nt that end before the heptamer (the heptamer being A-5..A+1), so the
//      motif's own T is not counted twice. Only -30..-5, mostly downstream of the A, was ever measured before. It is deliberately kept out
//      of the ranking, so that pass mark (b) is not a test of the selection rule on itself.
//   6. Room from the 5' site: reported per candidate, with no cut-off.
// Controls: the same introns shuffled with their dinucleotide counts and both ends kept (an Altschul-Erikson doublet shuffle of the
// interior, which leaves every dinucleotide count and the terminal GT and AG untouched), one shuffle per intron; and conservation between
// the two Podospora genomes, which the ranking never reads. The shuffle keeps all 16 doublets, so TA and AC survive it and much of TRAY's
// chance rate survives with them: mark (a) is expected to be tight, and coming in under 2x is a fail by the mark as written.
// An intron shorter than band + 5 nt cannot reach the far end of the band. Such introns are truncated, not excluded: they stay in the
// denominator of the per-intron rate, in both arms alike, so the ratio the mark reads is unaffected and only the absolute rate moves. The
// share too short to span the band is reported.
// Reported only, outside the pass marks (the author, 2026-12-30): the share of annotated introns with no candidate under rules 1-3, beside
// the same share for the shuffled ones. An empty intron doesn't show that the intron is false.
// Reported only, added 2026-12-30 after the first run, because the first run's (a) and (c) each have a visible confound and the marks
// themselves must not move: (i) rule 3 can reject nothing at a distance of 14 or less, since the stretch it scans runs from the A + 11 to
// the intron's last base but three, so the share of a band's candidates that sit there is printed; (ii) the same ratio over 15-25 nt only,
// the author's soft limit, which the verdict does NOT read; (iii) the base composition by distance of real and shuffled introns, which
// shows what the dinucleotide shuffle moves - it keeps all 16 counts but not where they sit, so the polypyrimidine tract is spread over
// the whole intron; (iv) for (c), a background matched to the band's distances as well as the pooled one the mark reads, since the 3' end
// of an intron is more constrained than its middle whatever the branch point does, and how often the A and the T two before it change
// together.
// Data: the band is chosen on Podospora bellae-mahoneyi ONLY and applied unchanged to Podospora pseudocomata, Trichoderma semiorbis,
// Venturia effusa, Pyricularia oryzae and Aspergillus fumigatus. Botrytis stays unspent (Decisions in force).
// Pass rule (fixed before the run; accepted by the author, 2026-12-30):
//   (a) in the best 15 nt band, candidates under rules 1-3 are >= 2x the shuffled rate in four of the five judged genomes. The rate is
//       candidates per intron. "Best" is the band of the highest real-to-shuffled ratio on the training genome; the band holding the most
//       candidates is reported as well and is not binding.
//   (b) their upstream U share separates from the shuffled ones at AUC >= 0.55 in four of the five. The top-ranked candidate per intron is
//       the primary; all candidates pooled is reported beside it.
//   (c) between the two Podospora genomes the A and the T two before it change <= 0.8x as often as the same letters elsewhere in those
//       introns, 95% CI under 1. "Elsewhere" excludes every position marked by any candidate in the band and both splice sites.
// Stop criterion: (a) failing closes the check, so (c) is not run. (a) without (b) drops the U-rich rule. (a) without (c) is reported as
// enrichment only.
//
// --by-distance (the follow-up the author approved on 2026-12-30, after the marks were read; exploratory, it changes none of them). (c)
// again, split by distance bin: 10-14, 15-19, 20-24 and 25-29 nt, with rank 1 taken per intron WITHIN each bin, so the bins are independent
// of the band (a) used. The background is matched to the distances the two positions actually occupy - other A's over the bin and other T's
// over the bin shifted by two, since the T sits two before the A - and excludes every position marked by a candidate in that bin. Fixed
// before this run: 10-14 nt counts as real only if the upper 95% limit of its pooled ratio is below 0.5. Counts are printed per bin, and a
// CI containing 0.5 is reported as unclear, not as support for either side; a bin with fewer than 10 changes is marked thin. Rule 3 is shown
// both as run (skipping 10 nt after the A) and skipping 4 nt. The marks themselves print exactly as they do without the flag.
var positional = args.Where(a => !a.StartsWith("--", StringComparison.Ordinal)).ToArray();
var folder = positional.Length > 0 ? positional[0] : "data/genomes/eukaryotes";
var output = positional.Length > 1 ? positional[1] : null;
bool byDistance = args.Contains("--by-distance");
const int bandWidth = 15, minExons = 2, maxIntron = 2_000, seed = 20261230;
const double enrichmentBar = 2.0, aucBar = 0.55, conservationBar = 0.8;
const double pairScore = 0.6, pairLength = 0.1, intronIdentity = 0.6;
var clock = Stopwatch.StartNew();
void Log(string message) => Console.WriteLine($"[{clock.Elapsed:hh\\:mm\\:ss}] {message}");

(string Label, string Prefix) training = ("Podospora bellae-mahoneyi", "GCF_035222275.1_CBS112042p_1.0");
(string Label, string Prefix)[] judged =
[
    ("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0"),
    ("Trichoderma semiorbis", "GCA_020045945.2_ASM2004594v2"),
    ("Venturia effusa", "GCA_007735645.1_ASM773564v1"),
    ("Pyricularia oryzae", "GCF_000002495.2_MG8"),
    ("Aspergillus fumigatus", "GCF_000002655.1_ASM265v1"),
];

Log("Branch point inside annotated introns: read-only, nothing built.");
var genes = new Dictionary<string, List<GeneIntrons>>();
foreach (var (label, prefix) in judged.Prepend(training))
{
    // The two Podospora genomes keep their proteins, which pair their genes for control (c); the rest never need them.
    genes[label] = Load(prefix, label.StartsWith("Podospora", StringComparison.Ordinal));
    var all = genes[label].SelectMany(g => g.Introns).ToList();
    var lengths = all.Where(i => i.Canonical).Select(i => (double)i.Sequence.Length).Order().ToList();
    Log($"{label}: {genes[label].Count:N0} genes of {minExons}+ exons, {all.Count:N0} introns, {lengths.Count:N0} canonical GT..AG and clear " +
        $"of ambiguity ({lengths.Count / (double)Math.Max(1, all.Count):P1}), length q1/median/q3 {Quantile(lengths, 0.25):F0} / " +
        $"{Quantile(lengths, 0.5):F0} / {Quantile(lengths, 0.75):F0} nt");
}

var analyses = new Dictionary<string, Analysis>();
foreach (var (label, _) in judged.Prepend(training))
{
    var introns = genes[label].SelectMany(g => g.Introns).Where(i => i.Canonical).Select(i => i.Sequence).ToList();
    var random = new Random(seed);
    var real = new List<List<Candidate>>(introns.Count);
    var shuffled = new List<List<Candidate>>(introns.Count);
    var realBases = new long[4, Rules.searchTo - Rules.searchFrom + 1];
    var shuffledBases = new long[4, Rules.searchTo - Rules.searchFrom + 1];
    foreach (var s in introns)
    {
        string control = Rules.DoubletShuffle(s, random);
        real.Add(Rules.Candidates(s));
        shuffled.Add(Rules.Candidates(control));
        Rules.CountByDistance(s, realBases);
        Rules.CountByDistance(control, shuffledBases);
    }
    analyses[label] = new Analysis(label, introns, real, shuffled, realBases, shuffledBases);
    Log($"{label}: {real.Sum(c => c.Count):N0} candidates under rules 1-3 over {Rules.searchFrom}-{Rules.searchTo} nt, " +
        $"{shuffled.Sum(c => c.Count):N0} in the shuffled control.");
}

// ---- the distance band, chosen on the training genome ---------------------------------------------------------------------------------
var tuning = analyses[training.Label];
Console.WriteLine();
Console.WriteLine($"Candidates by distance to the 3' cut, {training.Label} (per intron, real / shuffled / ratio), 5 nt bins:");
for (int from = Rules.searchFrom; from <= Rules.searchTo - 4; from += 5)
{
    double real = tuning.Rate(tuning.Real, from, from + 4, false), control = tuning.Rate(tuning.Shuffled, from, from + 4, false);
    Console.WriteLine($"  {from,2}-{from + 4,2} nt  {real,7:F4}  {control,7:F4}  {(control == 0 ? double.NaN : real / control),6:F2}x");
}

var bands = new List<(int From, int To, double Real, double Shuffled, double Ratio, int Count)>();
for (int from = Rules.searchFrom; from + bandWidth - 1 <= Rules.searchTo; from++)
{
    int to = from + bandWidth - 1;
    double real = tuning.Rate(tuning.Real, from, to, false), control = tuning.Rate(tuning.Shuffled, from, to, false);
    bands.Add((from, to, real, control, control == 0 ? 0 : real / control, tuning.Count(tuning.Real, from, to, false)));
}
var best = bands.OrderByDescending(b => b.Ratio).ThenBy(b => b.From).First();
var modal = bands.OrderByDescending(b => b.Count).ThenBy(b => b.From).First();
Console.WriteLine();
Log($"Best 15 nt band on {training.Label}: {best.From}-{best.To} nt, {best.Real:F4} candidates per intron against {best.Shuffled:F4} " +
    $"shuffled ({best.Ratio:F2}x, {best.Count:N0} candidates). Modal band (not binding): {modal.From}-{modal.To} nt, " +
    $"{modal.Count:N0} candidates at {modal.Ratio:F2}x.");
Console.WriteLine($"  Bands by ratio, best five: {string.Join(", ", bands.OrderByDescending(b => b.Ratio).Take(5)
    .Select(b => $"{b.From}-{b.To} {b.Ratio:F2}x ({b.Count:N0})"))}");
int bandFrom = best.From, bandTo = best.To;

// ---- (a) the candidate rate in the band -----------------------------------------------------------------------------------------------
Console.WriteLine();
Console.WriteLine($"(a) Candidates under rules 1-3 in {bandFrom}-{bandTo} nt, per intron, against the dinucleotide-shuffled control:");
Console.WriteLine("  genome                    introns   real  shuffled   ratio  strict ratio  verdict");
var rows = new List<Row>();
foreach (var (label, _) in judged)
{
    var analysis = analyses[label];
    double real = analysis.Rate(analysis.Real, bandFrom, bandTo, false), control = analysis.Rate(analysis.Shuffled, bandFrom, bandTo, false);
    double strictReal = analysis.Rate(analysis.Real, bandFrom, bandTo, true);
    double strictControl = analysis.Rate(analysis.Shuffled, bandFrom, bandTo, true);
    double ratio = control == 0 ? double.NaN : real / control, strictRatio = strictControl == 0 ? double.NaN : strictReal / strictControl;
    rows.Add(new Row(label, analysis.Introns.Count, real, control, ratio, strictRatio,
        analysis.Share(analysis.Real, bandFrom, bandTo, false), analysis.Share(analysis.Shuffled, bandFrom, bandTo, false),
        analysis.Introns.Count(s => s.Length < bandTo + Rules.adenosine) / (double)Math.Max(1, analysis.Introns.Count)));
    Console.WriteLine($"  {label,-24} {analysis.Introns.Count,7:N0} {real,6:F3} {control,9:F3} {ratio,6:F2}x {strictRatio,12:F2}x  " +
        $"{(ratio >= enrichmentBar ? "pass" : "FAIL")}");
}
int passedA = rows.Count(r => r.Ratio >= enrichmentBar);
Log($"(a) {passedA} of {rows.Count} judged genomes reach {enrichmentBar:F0}x: {(passedA >= 4 ? "PASSES" : "FAILS")} (rule: four of five).");
Console.WriteLine();
Console.WriteLine("  Reported only, outside the marks: introns with no candidate in the band, and introns too short to span it:");
Console.WriteLine("  genome                    no candidate   shuffled with none   shorter than the band");
foreach (var row in rows)
    Console.WriteLine($"  {row.Label,-24} {1 - row.Share,12:P1}   {1 - row.ControlShare,18:P1}   {row.TooShort,21:P1}");

const int softLimit = 15;
Console.WriteLine();
Console.WriteLine($"  Reported only, outside the marks: where in the band the candidates sit. Rule 3 can reject nothing at {softLimit - 1} nt " +
    "or less, so a candidate there met rules 1 and 2 alone.");
Console.WriteLine($"  genome                    in the band at <= {softLimit - 1} nt   ratio over {softLimit}-{bandTo} nt only   shuffled there");
foreach (var row in rows)
{
    var analysis = analyses[row.Label];
    double vacuous = analysis.Count(analysis.Real, bandFrom, softLimit - 1, false) /
        (double)Math.Max(1, analysis.Count(analysis.Real, bandFrom, bandTo, false));
    double real = analysis.Rate(analysis.Real, softLimit, bandTo, false), control = analysis.Rate(analysis.Shuffled, softLimit, bandTo, false);
    Console.WriteLine($"  {row.Label,-24} {vacuous,20:P1}   {(control == 0 ? double.NaN : real / control),23:F2}x   {control,14:F3}");
}

Console.WriteLine();
Console.WriteLine($"  Reported only: base shares by distance to the 3' cut, {training.Label}, real against the shuffled control. The shuffle " +
    "keeps all 16 dinucleotide counts but not where they sit, so a tract is spread over the whole intron:");
Console.WriteLine("  distance    real T   shuffled T     real A   shuffled A     real C   shuffled C");
for (int from = Rules.searchFrom; from <= Rules.searchTo - 4; from += 5)
    Console.WriteLine($"  {from,2}-{from + 4,2} nt  {tuning.BaseShare(tuning.RealBases, 'T', from, from + 4),8:P1} {tuning.BaseShare(tuning.ShuffledBases, 'T', from, from + 4),12:P1} " +
        $"{tuning.BaseShare(tuning.RealBases, 'A', from, from + 4),10:P1} {tuning.BaseShare(tuning.ShuffledBases, 'A', from, from + 4),12:P1} " +
        $"{tuning.BaseShare(tuning.RealBases, 'C', from, from + 4),10:P1} {tuning.BaseShare(tuning.ShuffledBases, 'C', from, from + 4),12:P1}");

// ---- (b) the upstream U share ---------------------------------------------------------------------------------------------------------
Console.WriteLine();
Console.WriteLine("(b) Upstream U share of the ranked candidates, real against shuffled (AUC):");
Console.WriteLine("  genome                    top-1 AUC   real / shuffled mean   pooled AUC  verdict");
foreach (var row in rows)
{
    var analysis = analyses[row.Label];
    var realTop = analysis.Top(analysis.Real, bandFrom, bandTo);
    var controlTop = analysis.Top(analysis.Shuffled, bandFrom, bandTo);
    row.Auc = Auc([.. realTop.Select(c => c.UpstreamU)], [.. controlTop.Select(c => c.UpstreamU)]);
    row.PooledAuc = Auc([.. analysis.All(analysis.Real, bandFrom, bandTo).Select(c => c.UpstreamU)],
        [.. analysis.All(analysis.Shuffled, bandFrom, bandTo).Select(c => c.UpstreamU)]);
    Console.WriteLine($"  {row.Label,-24} {row.Auc,9:F4}   {realTop.Average(c => c.UpstreamU),8:P1} / {controlTop.Average(c => c.UpstreamU),-8:P1} " +
        $"{row.PooledAuc,10:F4}  {(row.Auc >= aucBar ? "pass" : "FAIL")}");
}
int passedB = rows.Count(r => r.Auc >= aucBar);
Log($"(b) {passedB} of {rows.Count} reach AUC {aucBar:F2}: {(passedB >= 4 ? "PASSES" : "FAILS")} (rule: four of five).");

Console.WriteLine();
Console.WriteLine("The kept candidates (rank 1 and rank 2), real introns only. Energy is kcal/mol, lower is better:");
Console.WriteLine("  genome                    rank 1 energy  distance  from 5'   rank 2 energy  distance  two or more");
foreach (var row in rows)
{
    var ranked = analyses[row.Label].Ranked(analyses[row.Label].Real, bandFrom, bandTo);
    var first = ranked.Where(r => r.Count > 0).Select(r => r[0]).ToList();
    var second = ranked.Where(r => r.Count > 1).Select(r => r[1]).ToList();
    Console.WriteLine($"  {row.Label,-24} {first.Average(c => c.Energy),13:F2}  {Quantile([.. first.Select(c => (double)c.Distance).Order()], 0.5),8:F0}  " +
        $"{Quantile([.. first.Select(c => (double)c.FromDonor).Order()], 0.5),7:F0}   {(second.Count == 0 ? 0 : second.Average(c => c.Energy)),13:F2}  " +
        $"{Quantile([.. second.Select(c => (double)c.Distance).Order()], 0.5),8:F0}  {second.Count / (double)Math.Max(1, ranked.Count),11:P1}");
}

// ---- (c) conservation between the two Podospora genomes -------------------------------------------------------------------------------
Console.WriteLine();
var pooled = (Ratio: double.NaN, Low: double.NaN, High: double.NaN);
bool passedC = false;
if (passedA < 4) Log("(c) not run: (a) failed, and the stop criterion closes the check there.");
else
{
    var left = genes[training.Label];
    var right = genes[judged[0].Label];
    var pairs = Orthologs(left, right);
    Log($"(c) {pairs.Count:N0} one-to-one protein pairs between the two Podospora genomes " +
        $"({pairs.Count / (double)Math.Max(1, left.Count):P1} of the left genome's genes).");
    var counts = new Dictionary<string, (int Changed, int Total)>
    {
        ["branch A"] = (0, 0), ["branch T"] = (0, 0), ["other A"] = (0, 0), ["other T"] = (0, 0),
        ["other A in band"] = (0, 0), ["other T in band"] = (0, 0),
    };
    int alignedIntrons = 0, droppedGenes = 0, bothChanged = 0;
    var alignedPairs = new List<(string One, string Two, int[] Map)>();
    foreach (var (a, b) in pairs)
    {
        if (a.Introns.Length != b.Introns.Length) { droppedGenes++; continue; }
        for (int i = 0; i < a.Introns.Length; i++)
        {
            var (one, two) = (a.Introns[i], b.Introns[i]);
            if (!one.Canonical || !two.Canonical) continue;
            if (Math.Abs(one.CdsOffset - two.CdsOffset) > 30 || Math.Abs(one.Sequence.Length - two.Sequence.Length) > 20) continue;
            var map = AlignMap(one.Sequence, two.Sequence);
            int same = 0;
            for (int p = 0; p < map.Length; p++) if (map[p] >= 0 && one.Sequence[p] == two.Sequence[map[p]]) same++;
            if (same < intronIdentity * Math.Min(one.Sequence.Length, two.Sequence.Length)) continue;
            alignedIntrons++;
            if (byDistance) alignedPairs.Add((one.Sequence, two.Sequence, map));
            bool Changed(int p) => map[p] < 0 || two.Sequence[map[p]] != one.Sequence[p];
            var candidates = Rules.Candidates(one.Sequence).Where(c => c.Distance >= bandFrom && c.Distance <= bandTo).ToList();
            var marked = new HashSet<int>(candidates.SelectMany(c => new[] { c.At, c.At - 2 }));
            if (Rules.Rank(candidates).FirstOrDefault() is { } top)
            {
                counts["branch A"] = Add(counts["branch A"], Changed(top.At));
                counts["branch T"] = Add(counts["branch T"], Changed(top.At - 2));
                if (Changed(top.At) && Changed(top.At - 2)) bothChanged++;
            }
            for (int p = 2; p < one.Sequence.Length - 2; p++)
            {
                if (marked.Contains(p)) continue;
                bool inBand = one.Sequence.Length - p >= bandFrom && one.Sequence.Length - p <= bandTo;
                if (one.Sequence[p] == 'A')
                {
                    counts["other A"] = Add(counts["other A"], Changed(p));
                    if (inBand) counts["other A in band"] = Add(counts["other A in band"], Changed(p));
                }
                else if (one.Sequence[p] == 'T')
                {
                    counts["other T"] = Add(counts["other T"], Changed(p));
                    if (inBand) counts["other T in band"] = Add(counts["other T in band"], Changed(p));
                }
            }
        }
    }
    Log($"(c) {alignedIntrons:N0} intron pairs aligned at >= {intronIdentity:P0} identity ({droppedGenes:N0} gene pairs dropped for a " +
        "different intron count).");
    Console.WriteLine("  class       changed      sites     rate");
    foreach (var (name, (changed, total)) in counts)
        Console.WriteLine($"  {name,-10} {changed,8:N0} {total,10:N0} {(total == 0 ? double.NaN : changed / (double)total),8:P2}");
    var branch = (Changed: counts["branch A"].Changed + counts["branch T"].Changed, Total: counts["branch A"].Total + counts["branch T"].Total);
    var elsewhere = (Changed: counts["other A"].Changed + counts["other T"].Changed, Total: counts["other A"].Total + counts["other T"].Total);
    pooled = RiskRatio(branch.Changed, branch.Total, elsewhere.Changed, elsewhere.Total);
    var onlyA = RiskRatio(counts["branch A"].Changed, counts["branch A"].Total, counts["other A"].Changed, counts["other A"].Total);
    var onlyT = RiskRatio(counts["branch T"].Changed, counts["branch T"].Total, counts["other T"].Changed, counts["other T"].Total);
    Console.WriteLine($"  ratio A only {onlyA.Ratio:F3} (95% CI {onlyA.Low:F3} to {onlyA.High:F3}); T only {onlyT.Ratio:F3} " +
        $"({onlyT.Low:F3} to {onlyT.High:F3})");
    passedC = pooled.Ratio <= conservationBar && pooled.High < 1;
    Log($"(c) pooled ratio {pooled.Ratio:F3} (95% CI {pooled.Low:F3} to {pooled.High:F3}), bar {conservationBar:F1} and CI under 1: " +
        $"{(passedC ? "PASSES" : "FAILS")}. Positions inside one intron are not independent, so the CI is optimistic.");
    var matched = RiskRatio(branch.Changed, branch.Total,
        counts["other A in band"].Changed + counts["other T in band"].Changed,
        counts["other A in band"].Total + counts["other T in band"].Total);
    Console.WriteLine($"  Reported only, outside the mark: against the same letters at {bandFrom}-{bandTo} nt in the same introns, where " +
        $"the 3' end's own constraint applies to both, the ratio is {matched.Ratio:F3} (95% CI {matched.Low:F3} to {matched.High:F3}). " +
        $"The A and the T changed together in {bothChanged:N0} introns of the {counts["branch A"].Changed:N0} in which the A changed.");

    if (byDistance)
    {
        const double realBar = 0.5;
        (int From, int To)[] bins = [(10, 14), (15, 19), (20, 24), (25, 29)];
        Console.WriteLine();
        Console.WriteLine($"  Follow-up, exploratory (the author, 2026-12-30), changing none of the marks: conservation by distance bin, " +
            $"rank 1 taken per intron inside each bin, over the {alignedPairs.Count:N0} aligned pairs. The background is the same letters at " +
            "the distances the two positions occupy (other A over the bin, other T over the bin plus two). 10-14 nt counts as real only if " +
            $"the upper 95% limit is below {realBar:F1}.");
        foreach (int skip in new[] { Rules.skipAg, 4 })
        {
            Console.WriteLine($"  Rule 3 skipping {skip} nt after the A{(skip == Rules.skipAg ? ", as run" : "")}:");
            Console.WriteLine("  bin        introns   branch A    branch T   branch rate   other rate   ratio   95% CI           note");
            foreach (var (binFrom, binTo) in bins)
            {
                int changedA = 0, changedT = 0, sites = 0, otherChanged = 0, otherSites = 0;
                foreach (var (one, two, map) in alignedPairs)
                {
                    bool Changed(int p) => map[p] < 0 || two[map[p]] != one[p];
                    var inBin = Rules.Candidates(one, skip).Where(c => c.Distance >= binFrom && c.Distance <= binTo).ToList();
                    var marked = new HashSet<int>(inBin.SelectMany(c => new[] { c.At, c.At - 2 }));
                    if (Rules.Rank(inBin).FirstOrDefault() is { } top)
                    {
                        sites++;
                        if (Changed(top.At)) changedA++;
                        if (Changed(top.At - 2)) changedT++;
                    }
                    for (int p = 2; p < one.Length - 2; p++)
                    {
                        if (marked.Contains(p)) continue;
                        int distance = one.Length - p;
                        bool fits = one[p] == 'A' ? distance >= binFrom && distance <= binTo
                            : one[p] == 'T' && distance >= binFrom + 2 && distance <= binTo + 2;
                        if (!fits) continue;
                        otherSites++;
                        if (Changed(p)) otherChanged++;
                    }
                }
                var ratio = RiskRatio(changedA + changedT, 2 * sites, otherChanged, otherSites);
                string note = changedA + changedT < 10 ? "thin"
                    : double.IsNaN(ratio.Ratio) ? "no events"
                    : ratio.Low < realBar && ratio.High > realBar ? "unclear (CI spans the bar)"
                    : ratio.High < realBar ? "below the bar"
                    : "above the bar";
                if (binFrom == 10 && !double.IsNaN(ratio.High)) note = ratio.High < realBar ? "REAL by the fixed rule" : "not real by the fixed rule: " + note;
                Console.WriteLine($"  {binFrom,2}-{binTo,2} nt {sites,9:N0} {changedA,6:N0}/{sites,-7:N0} {changedT,5:N0}/{sites,-7:N0} " +
                    $"{(sites == 0 ? double.NaN : (changedA + changedT) / (2.0 * sites)),10:P2} {(otherSites == 0 ? double.NaN : otherChanged / (double)otherSites),12:P2} " +
                    $"{ratio.Ratio,7:F3}   {ratio.Low:F3} to {ratio.High:F3}   {note}");
            }
        }
    }
}

// ---- verdict --------------------------------------------------------------------------------------------------------------------------
Console.WriteLine();
Log($"Verdict: (a) {(passedA >= 4 ? "pass" : "FAIL")}, (b) {(passedB >= 4 ? "pass" : "FAIL")}, " +
    $"(c) {(passedA < 4 ? "not run" : passedC ? "pass" : "FAIL")}.");
Log(passedA < 4
    ? "Stop criterion: (a) failed, so the check closes. These rules do not locate a branch point inside an annotated intron."
    : passedB >= 4 && passedC ? "All three marks are met: the candidates are enriched, U-rich upstream and conserved between the pair."
    : passedB < 4 && !passedC ? "(a) alone: the U-rich rule drops and the result is reported as enrichment only."
    : passedB < 4 ? "(a) without (b): the U-rich rule drops."
    : "(a) without (c): reported as enrichment only.");

if (output is not null)
{
    using var csv = new StreamWriter(output);
    csv.WriteLine("Genome, Introns, BandFrom, BandTo, CandidatesPerIntron, ShuffledPerIntron, Ratio, StrictRatio, IntronsWithOne, " +
        "ShuffledWithOne, ShorterThanBand, UpstreamAuc, PooledAuc");
    foreach (var row in rows)
        csv.WriteLine($"\"{row.Label}\", {row.Introns}, {bandFrom}, {bandTo}, {row.Real:F4}, {row.Shuffled:F4}, {row.Ratio:F4}, " +
            $"{row.StrictRatio:F4}, {row.Share:F4}, {row.ControlShare:F4}, {row.TooShort:F4}, {row.Auc:F4}, {row.PooledAuc:F4}");
    Log($"Wrote {output}.");
}

// ---- introns --------------------------------------------------------------------------------------------------------------------------
List<GeneIntrons> Load(string prefix, bool withProteins)
{
    // Organelles are their own assembly unit, and their introns are not spliceosomal.
    var nuclear = new HashSet<string>();
    var organelle = new HashSet<string>();
    foreach (var line in File.ReadLines(Path.Combine(folder, prefix + "_assembly_report.txt")))
    {
        if (line.Length == 0 || line[0] == '#') continue;
        var fields = line.Split('\t');
        if (fields.Length < 8) continue;
        var into = fields[7].Contains("non-nuclear", StringComparison.OrdinalIgnoreCase) ||
            fields[3].Contains("Mitochondrion", StringComparison.OrdinalIgnoreCase) ||
            fields[3].Contains("Chloroplast", StringComparison.OrdinalIgnoreCase) ? organelle : nuclear;
        foreach (var accession in new[] { fields[4], fields[6] }) if (accession.Length > 0 && accession != "na") into.Add(accession);
    }
    var range = new Regex(@"(\d+)\.\.(\d+)");
    var geneId = new Regex(@"GeneID:(\d+)|\[locus_tag=([^\]]+)\]");
    var longest = new Dictionary<string, (string SeqId, bool Reverse, (int Start, int End)[] Exons, long Length)>();
    var byPosition = new HashSet<string>(StringComparer.Ordinal);   // names made from a position because the record has no tag
    using (var reader = Open(Path.Combine(folder, prefix + "_cds_from_genomic.fna.gz")))
    {
        string? line;
        while ((line = reader.ReadLine()) is not null)
        {
            if (line.Length == 0 || line[0] != '>') continue;
            int bar = line.IndexOf('|'), cds = line.IndexOf("_cds_", StringComparison.Ordinal);
            int at = line.IndexOf("[location=", StringComparison.Ordinal);
            if (bar < 0 || cds < 0 || at < 0) continue;
            string seqId = line[(bar + 1)..cds];
            if (organelle.Contains(seqId)) continue;
            string location = line[at..line.IndexOf(']', at)];
            if (location.IndexOfAny(['<', '>']) >= 0 || location.Contains("order(") || line.Contains("[partial=")) continue;
            var parts = range.Matches(location).Select(m => (Start: int.Parse(m.Groups[1].Value) - 1, End: int.Parse(m.Groups[2].Value)))
                .OrderBy(p => p.Start).ToArray();
            if (parts.Length < minExons) continue;
            var match = geneId.Match(line);
            string name = match.Success ? match.Groups[match.Groups[1].Success ? 1 : 2].Value : seqId + ":" + parts[0].Start;
            if (!match.Success) byPosition.Add(name);
            long length = parts.Sum(p => (long)(p.End - p.Start));
            if (!longest.TryGetValue(name, out var current) || length > current.Length)
                longest[name] = (seqId, location.Contains("complement("), parts, length);
        }
    }
    if (byPosition.Count > 0)
    {
        // No tag on the record: the name is the forward start, so isoforms that differ there were two genes (GeneStructures.KeepLongestPerLocus).
        longest = GeneStructures.KeepLongestPerLocus(longest, kv => byPosition.Contains(kv.Key), kv => kv.Value.SeqId, kv => kv.Value.Reverse,
            kv => kv.Value.Exons.Select(e => ((long)e.Start, (long)e.End)).ToArray(), kv => kv.Value.Length).ToDictionary(kv => kv.Key, kv => kv.Value);
    }
    var genome = GeneStructures.ReadGenome(Path.Combine(folder, prefix + "_genomic.fna.gz"));
    var found = new List<GeneIntrons>(longest.Count);
    foreach (var (name, (seqId, reverse, exons, _)) in longest)
    {
        if (!genome.TryGetValue(seqId, out var sequence) || exons[^1].End > sequence.Length) continue;
        var order = reverse ? exons.Reverse().ToArray() : exons;
        var introns = new IntronRecord[order.Length - 1];
        int offset = 0;
        for (int i = 0; i < introns.Length; i++)
        {
            offset += order[i].End - order[i].Start;
            var (from, to) = reverse ? (order[i + 1].End, order[i].Start) : (order[i].End, order[i + 1].Start);
            string s = sequence[from..to].ToUpperInvariant();
            if (reverse) s = GeneStructures.ReverseComplement(s);
            bool canonical = s.Length is >= 4 * Rules.adenosine and <= maxIntron && s.StartsWith("GT", StringComparison.Ordinal) &&
                s.EndsWith("AG", StringComparison.Ordinal) && s.All(c => c is 'A' or 'C' or 'G' or 'T');
            introns[i] = new IntronRecord(offset, s, canonical);
        }
        string protein = "";
        if (withProteins)
        {
            string coding = string.Concat(exons.Select(e => sequence[e.Start..e.End])).ToUpperInvariant();
            protein = GeneStructures.Translate(reverse ? GeneStructures.ReverseComplement(coding) : coding).TrimEnd('*');
        }
        found.Add(new GeneIntrons(name, protein, introns));
    }
    return found;
}

static TextReader Open(string path) => new StreamReader(new GZipStream(new FileStream(path, FileMode.Open, FileAccess.Read, FileShare.Read,
    1 << 20), CompressionMode.Decompress), bufferSize: 1 << 20);

// ---- control (c): orthologous genes and aligned introns -------------------------------------------------------------------------------
List<(GeneIntrons A, GeneIntrons B)> Orthologs(List<GeneIntrons> left, List<GeneIntrons> right)
{
    var library = new ProteinRelatives([.. right.Select(g => (0, LowComplexity.Mask(ProteinRelatives.Encode(g.Protein))))]);
    var best = new (int At, int Score)[left.Count];
    Parallel.For(0, left.Count, i =>
    {
        best[i] = (-1, 0);
        var query = LowComplexity.Mask(ProteinRelatives.Encode(left[i].Protein));
        if (query.Length < 50) return;
        var found = library.Find(query, 1);
        if (found.Count == 0) return;
        var scores = ProteinRelatives.Scores([.. found.Select(j => library.Proteins[j].Protein)], query);
        int top = 0;
        for (int j = 1; j < scores.Length; j++) if (scores[j] > scores[top]) top = j;
        int length = right[found[top]].Protein.Length;
        if (scores[top] < pairScore * ProteinRelatives.Self(query)) return;
        if (Math.Abs(length - left[i].Protein.Length) > pairLength * Math.Max(length, left[i].Protein.Length)) return;
        best[i] = (found[top], scores[top]);
    });
    // One to one: a right-hand gene claimed twice keeps the better pair.
    var claimed = new Dictionary<int, int>();
    for (int i = 0; i < best.Length; i++)
    {
        if (best[i].At < 0) continue;
        if (!claimed.TryGetValue(best[i].At, out int held) || best[i].Score > best[held].Score) claimed[best[i].At] = i;
    }
    return [.. claimed.Select(c => (left[c.Value], right[c.Key]))];
}

// Needleman-Wunsch, match +1 / mismatch -1 / gap -2: each index of a to its partner in b, or -1 where a has a gap.
static int[] AlignMap(string a, string b)
{
    int n = a.Length, m = b.Length;
    var score = new int[n + 1, m + 1];
    var step = new byte[n + 1, m + 1];
    for (int i = 1; i <= n; i++) { score[i, 0] = -2 * i; step[i, 0] = 1; }
    for (int j = 1; j <= m; j++) { score[0, j] = -2 * j; step[0, j] = 2; }
    for (int i = 1; i <= n; i++)
        for (int j = 1; j <= m; j++)
        {
            int diagonal = score[i - 1, j - 1] + (a[i - 1] == b[j - 1] ? 1 : -1), up = score[i - 1, j] - 2, side = score[i, j - 1] - 2;
            if (diagonal >= up && diagonal >= side) (score[i, j], step[i, j]) = (diagonal, 0);
            else if (up >= side) (score[i, j], step[i, j]) = (up, 1);
            else (score[i, j], step[i, j]) = (side, 2);
        }
    var map = new int[n];
    Array.Fill(map, -1);
    for (int i = n, j = m; i > 0 && j > 0;)
    {
        byte took = step[i, j];
        if (took == 0) map[--i] = --j;
        else if (took == 1) i--;
        else j--;
    }
    return map;
}

static (int Changed, int Total) Add((int Changed, int Total) counts, bool changed) => (counts.Changed + (changed ? 1 : 0), counts.Total + 1);

// ---- numbers --------------------------------------------------------------------------------------------------------------------------
static (double Ratio, double Low, double High) RiskRatio(int changed1, int total1, int changed2, int total2)
{
    if (changed1 == 0 || changed2 == 0 || total1 == 0 || total2 == 0) return (double.NaN, double.NaN, double.NaN);
    double ratio = changed1 / (double)total1 / (changed2 / (double)total2);
    double error = Math.Sqrt(1.0 / changed1 - 1.0 / total1 + 1.0 / changed2 - 1.0 / total2);
    return (ratio, ratio * Math.Exp(-1.96 * error), ratio * Math.Exp(1.96 * error));
}

static double Auc(List<double> positive, List<double> negative)
{
    if (positive.Count == 0 || negative.Count == 0) return double.NaN;
    var all = positive.Select(v => (Value: v, Positive: true)).Concat(negative.Select(v => (Value: v, Positive: false)))
        .OrderBy(x => x.Value).ToArray();
    double sum = 0;
    for (int i = 0; i < all.Length;)
    {
        int j = i;
        while (j < all.Length && all[j].Value == all[i].Value) j++;
        double rank = (i + j + 1) / 2.0;
        for (int k = i; k < j; k++) if (all[k].Positive) sum += rank;
        i = j;
    }
    double n = positive.Count;
    return (sum - n * (n + 1) / 2) / (n * negative.Count);
}

static double Quantile(IReadOnlyList<double> sorted, double q)
{
    if (sorted.Count == 0) return double.NaN;
    double position = q * (sorted.Count - 1);
    int low = (int)Math.Floor(position), high = (int)Math.Ceiling(position);
    return sorted[low] + (sorted[high] - sorted[low]) * (position - low);
}

internal static class Rules
{
    public const int searchFrom = 10, searchTo = 80, adenosine = 5, tract = 20, skipAg = 10;

    // U2 snRNA's branch-point helix, written against the intron 5'->3': the five bases before the branch A pair with U2's 3'-most bases and
    // the one after it with its 5'-most G, the A itself bulged out. Read as the partner of intron position A-5, A-4, A-3, A-2, A-1, A+1.
    private static readonly char[] u2 = ['A', 'U', 'G', 'A', 'U', 'G'];

    // Nearest-neighbour stacking free energies, dG 37 C in kcal/mol, from the NNDB's Turner 2004 tables (Nearest Neighbor Database,
    // rna.urmc.rochester.edu/NNDB/: rna_2004/rna_2004_watson_crick_helices.html and rna_2004/rna_2004_gu_pairs.html, tables
    // parameter_tables/turner_2004_rnastructure/turner_2004_watson_crick_stack.htm and ..._gu_pair.htm). Watson-Crick values are Xia et al.
    // (1998) Biochemistry 37:14719-14735; G.U values are Mathews et al. (1999) J Mol Biol 288:911-940, carried into the Turner 2004 set
    // (Mathews et al. (2004) PNAS 101:7287-7292). A motif is written 5'WX3'/3'ZY5', so W pairs with Z and X with Y, and each is registered
    // under its 180-degree rotation as well. GG/UU is the measured +0.47, not the -0.5 that table prints for structure prediction; the
    // GGUC/CUGG three-stack special case and the per-GU-end term are left out, as the card's rule 4 says.
    private static readonly Dictionary<string, double> stacks = Table(
    [
        ("AA/UU", -0.93), ("AU/UA", -1.10), ("UA/AU", -1.33), ("CU/GA", -2.08), ("CA/GU", -2.11),
        ("GU/CA", -2.24), ("GA/CU", -2.35), ("CG/GC", -2.36), ("GG/CC", -3.26), ("GC/CG", -3.42),
        ("AG/UU", -0.55), ("AU/UG", -1.36), ("CG/GU", -1.41), ("CU/GG", -2.11), ("GG/CU", -1.53),
        ("GU/CG", -2.51), ("GA/UU", -1.27), ("GG/UU", 0.47), ("GU/UG", 1.29), ("UG/AU", -1.00), ("UG/GU", 0.30),
    ]);

    public static List<Candidate> Candidates(string s, int skip = skipAg)
    {
        var found = new List<Candidate>();
        int length = s.Length;
        // The whole heptamer A-5..A+1 must lie inside the intron, since rule 4 reads all of it, and the Y after the A must stay clear of
        // the intron's own terminal AG.
        int from = Math.Max(adenosine, length - searchTo), to = Math.Min(length - searchFrom, length - 4);
        for (int p = from; p <= to; p++)
        {
            if (s[p] != 'A' || s[p - 2] != 'T' || (s[p - 1] != 'A' && s[p - 1] != 'G') || (s[p + 1] != 'C' && s[p + 1] != 'T')) continue;
            if (HasAg(s, p, skip)) continue;
            var (share, counted) = UpstreamU(s, p);
            found.Add(new Candidate(p, length - p, p, Energy(s, p), share, counted, !HasAg(s, p, 0)));
        }
        return found;
    }

    // Rule 3: an AG anywhere between the A and the 3' site's own AG disqualifies it, bar the first `skip` nt after the A.
    private static bool HasAg(string s, int at, int skip)
    {
        for (int i = at + 1 + skip; i <= s.Length - 4; i++) if (s[i] == 'A' && s[i + 1] == 'G') return true;
        return false;
    }

    // Rule 4: the stacking energy of the six base pairs the branch region makes with U2, the branch A bulged out. Five steps, the last of
    // them across the bulge; a step whose two pairs aren't both Watson-Crick or G.U isn't in the table and adds nothing.
    private static double Energy(string s, int at)
    {
        Span<char> bases = ['U', 'U', 'U', 'U', 'U', 'U'];
        for (int i = 0; i < adenosine; i++) bases[i] = Rna(s[at - adenosine + i]);
        bases[5] = Rna(s[at + 1]);
        double energy = 0;
        for (int i = 0; i + 1 < bases.Length; i++)
            if (stacks.TryGetValue($"{bases[i]}{bases[i + 1]}/{u2[i]}{u2[i + 1]}", out double step)) energy += step;
        return energy;
    }

    private static char Rna(char c) => c == 'T' ? 'U' : c;

    // Rule 5: the T share of the 20 nt ending just before the heptamer, clear of the leading GT.
    private static (double Share, int Counted) UpstreamU(string s, int at)
    {
        int from = Math.Max(2, at - adenosine - tract), to = at - adenosine;
        if (to <= from) return (0, 0);
        int found = 0;
        for (int i = from; i < to; i++) if (s[i] == 'T') found++;
        return (found / (double)(to - from), to - from);
    }

    public static List<Candidate> Rank(IEnumerable<Candidate> candidates) => [.. candidates.OrderBy(c => c.Energy).ThenBy(c => c.Distance)];

    public static void CountByDistance(string s, long[,] bases)
    {
        for (int p = Math.Max(0, s.Length - searchTo); p <= s.Length - searchFrom && p < s.Length; p++)
            bases[Digit(s[p]), s.Length - p - searchFrom]++;
    }

    private static Dictionary<string, double> Table((string Motif, double Energy)[] published)
    {
        var table = new Dictionary<string, double>();
        foreach (var (motif, energy) in published)
        {
            char w = motif[0], x = motif[1], z = motif[3], y = motif[4];
            table[$"{w}{x}/{z}{y}"] = energy;
            table[$"{y}{z}/{x}{w}"] = energy;
        }
        return table;
    }

    // Both ends are kept by shuffling only the interior: a doublet shuffle holds its first and last letter, so the two junction
    // dinucleotides stay as they were and the whole intron's 16 counts are untouched.
    public static string DoubletShuffle(string s, Random random) =>
        s.Length < 4 * adenosine ? s : string.Concat(s[..2], Euler(s[2..^2], random), s[^2..]);

    // Altschul and Erikson 1985 (Mol Biol Evol 2:526-538): one random arborescence into the last letter, then an Euler walk.
    private static string Euler(string s, Random random)
    {
        if (s.Length < 3) return s;
        int last = Digit(s[^1]);
        var edges = new List<int>[4];
        for (int v = 0; v < 4; v++) edges[v] = [];
        for (int i = 0; i + 1 < s.Length; i++) edges[Digit(s[i])].Add(Digit(s[i + 1]));
        var lastEdge = new int[4];
        for (int attempt = 0; ; attempt++)
        {
            Array.Fill(lastEdge, -1);
            for (int v = 0; v < 4; v++) if (v != last && edges[v].Count > 0) lastEdge[v] = edges[v][random.Next(edges[v].Count)];
            if (Reaches(lastEdge, last)) break;
            if (attempt == 200) return s;
        }
        var walk = new List<int>[4];
        for (int v = 0; v < 4; v++)
        {
            walk[v] = [.. edges[v]];
            if (lastEdge[v] < 0) continue;
            walk[v].Remove(lastEdge[v]);
            for (int i = walk[v].Count - 1; i > 0; i--)
            {
                int j = random.Next(i + 1);
                (walk[v][i], walk[v][j]) = (walk[v][j], walk[v][i]);
            }
            walk[v].Add(lastEdge[v]);
        }
        var next = new int[4];
        var shuffled = new char[s.Length];
        int at = Digit(s[0]);
        shuffled[0] = "ACGT"[at];
        for (int i = 1; i < s.Length; i++)
        {
            at = walk[at][next[at]++];
            shuffled[i] = "ACGT"[at];
        }
        return new string(shuffled);
    }

    private static bool Reaches(int[] lastEdge, int last)
    {
        for (int v = 0; v < 4; v++)
        {
            if (v == last || lastEdge[v] < 0) continue;
            for (int at = v, steps = 0; at != last; steps++)
            {
                if (lastEdge[at] < 0 || steps > 4) return false;
                at = lastEdge[at];
            }
        }
        return true;
    }

    private static int Digit(char c) => c switch { 'A' => 0, 'C' => 1, 'G' => 2, _ => 3 };
}

internal sealed record IntronRecord(int CdsOffset, string Sequence, bool Canonical);

internal sealed record GeneIntrons(string Name, string Protein, IntronRecord[] Introns);

internal sealed record Candidate(int At, int Distance, int FromDonor, double Energy, double UpstreamU, int UpstreamCounted, bool Strict);

internal sealed record Analysis(string Label, List<string> Introns, List<List<Candidate>> Real, List<List<Candidate>> Shuffled,
    long[,] RealBases, long[,] ShuffledBases)
{
    public double BaseShare(long[,] bases, char letter, int from, int to)
    {
        long found = 0, all = 0;
        for (int d = from; d <= to; d++)
            for (int b = 0; b < 4; b++)
            {
                all += bases[b, d - Rules.searchFrom];
                if ("ACGT"[b] == letter) found += bases[b, d - Rules.searchFrom];
            }
        return all == 0 ? double.NaN : found / (double)all;
    }

    public int Count(List<List<Candidate>> sets, int from, int to, bool strict) => sets.Sum(set => set.Count(c => Fits(c, from, to, strict)));

    public double Rate(List<List<Candidate>> sets, int from, int to, bool strict) => Count(sets, from, to, strict) / (double)Math.Max(1, sets.Count);

    public double Share(List<List<Candidate>> sets, int from, int to, bool strict) =>
        sets.Count(set => set.Any(c => Fits(c, from, to, strict))) / (double)Math.Max(1, sets.Count);

    public List<List<Candidate>> Ranked(List<List<Candidate>> sets, int from, int to) =>
        [.. sets.Select(set => Rules.Rank(set.Where(c => Fits(c, from, to, false))))];

    public List<Candidate> Top(List<List<Candidate>> sets, int from, int to) =>
        [.. Ranked(sets, from, to).Where(set => set.Count > 0).Select(set => set[0])];

    public List<Candidate> All(List<List<Candidate>> sets, int from, int to) =>
        [.. sets.SelectMany(set => set.Where(c => Fits(c, from, to, false)))];

    private static bool Fits(Candidate c, int from, int to, bool strict) => c.Distance >= from && c.Distance <= to && (!strict || c.Strict);
}

internal sealed class Row(string label, int introns, double real, double shuffled, double ratio, double strictRatio, double share,
    double controlShare, double tooShort)
{
    public string Label { get; } = label;
    public int Introns { get; } = introns;
    public double Real { get; } = real;
    public double Shuffled { get; } = shuffled;
    public double Ratio { get; } = ratio;
    public double StrictRatio { get; } = strictRatio;
    public double Share { get; } = share;
    public double ControlShare { get; } = controlShare;
    public double TooShort { get; } = tooShort;
    public double Auc { get; set; }
    public double PooledAuc { get; set; }
}
