#:include shared/GeneStructures.cs
#:property PublishAot=false
using System.Diagnostics;

// Missed gene signals check (2026-12-29, the author: "the missed genes, do they have Kozak, SD, ORF, if we take them and align them will we
// find a pattern on codons?"). An exploration, no rule.
//   dotnet run -c Release scripts/platform-checks/missed_gene_signals_check.cs <genes.tsv> [evidence.tsv] [podospora_codon.tsv]
// from the repo root, no database; genes.tsv is what splice_join_check.cs --genome writes, the other two what fungal_gene_evidence_check.cs
// and podospora_codon_check.cs write (they split the missed by homolog and by codon-position conservation, neither of which reads the start).
// Genes are lined up at their annotated start codon. The control is chance ORFs: ATG to stop, 50 aa and up, the first ATG after a stop, in
// DNA clear of annotated and called genes on both strands and mostly unmasked. They have an ORF by construction, as the annotated genes do.
//   Kozak   a base table over -12..-1 and +4..+6, half of the exact genes against half of the control; tested on the other halves
//   SD      a 4-mer of AGGAGG at -20..-5, against the same span moved to -60..-45
//   codons  a 64-codon table, exact genes against control ORFs; and the same trained on half of the missed, to find a pattern of their own
// "Share" places a group's mean score between the control's (0%) and the exact genes' (100%); a mean of log-odds is linear in a mixture.
// It is biased both ways: our exact genes were partly chosen by their start and codon scores and the missed for lacking them (too low), and
// the annotation's own gene predictor picks ORFs that look like genes, which chance ORFs weren't (too high). podospora_codon_check.cs has
// neither bias.
const int before = 12, after = 3, spaced = 49;
var watch = Stopwatch.StartNew();
var structures = GeneStructures.Read(args[0]);
Dictionary<string, bool> Flags(int arg, Func<string[], string?> key, Func<string[], bool> flag) => args.Length <= arg ? [] :
    File.ReadLines(args[arg]).Skip(1).Select(l => l.Split('\t')).Where(f => key(f) is not null).ToDictionary(f => key(f)!, flag);
var homolog = Flags(1, f => f[1] == "missed" ? $"{f[0]}|{f[6]}|{f[7]}|{f[8]}" : null, f => f[4] == "True");
var conserved = Flags(2, f => f[0] == "missed" && double.Parse(f[5], System.Globalization.CultureInfo.InvariantCulture) >= 0.8 ? $"Podospora pseudocomata|{f[1]}|{f[2]}|{f[3]}" : null,
    f => double.Parse(f[9], System.Globalization.CultureInfo.InvariantCulture) > 0);
var files = new (string Label, string Prefix)[]
{
    ("Podospora pseudocomata", "GCF_035222375.1_CBS415.72m_1.0"), ("Trichoderma semiorbis", "GCA_020045945.2_ASM2004594v2"), ("Venturia effusa", "GCA_007735645.1_ASM773564v1"),
};
var reports = new string[files.Length];
Parallel.For(0, files.Length, i => reports[i] = Report(files[i].Label, files[i].Prefix));
foreach (var r in reports) Console.WriteLine(r);
Console.WriteLine($"done in {watch.Elapsed.TotalSeconds:F0} s.");

string Report(string label, string prefix)
{
    var text = new System.Text.StringBuilder($"==== {label}\n");
    void Say(string line) => text.Append(line).Append('\n');
    var genome = GeneStructures.ReadGenome(Path.Combine("data", "genomes", "eukaryotes", prefix + "_genomic.fna.gz"));
    var random = new Random(20261229);
    var own = structures.Where(g => g.Genome == label).ToList();
    var items = new List<Item>();
    foreach (var g in own.Where(g => !g.Called && !g.Partial && g.Bases >= 150))
    {
        string key = $"{label}|{g.SeqId}|{g.Start}|{g.End}";
        items.Add(Make(genome[g.SeqId], g.Exons, g.Reverse, g.Group ?? (g.Class == "start wrong" ? "start wrong" : "other"), g,
            homolog.TryGetValue(key, out bool h) ? h : null, conserved.TryGetValue(key, out bool c) ? c : null));
    }
    long clear = 0;
    var chance = ControlOrfs(genome, own, ref clear);
    var sample = chance.OrderBy(_ => random.Next()).Take(6000).Select(o => Make(genome[o.SeqId], [(o.Start, o.End)], o.Reverse, "control", null, null, null)).ToList();
    items.AddRange(sample);
    foreach (var i in items) i.Learn = random.Next(2) == 0;

    var missed = items.Where(i => i.Group == "missed").ToList();
    Say($"ORF: missed genes with ATG, stop and no stop inside {missed.Average(i => i.Orf ? 1.0 : 0):P1} of {missed.Count:N0} (exact {items.Where(i => i.Group == "exact").Average(i => i.Orf ? 1.0 : 0):P1}); one exon {missed.Average(i => i.Gene!.Exons.Length == 1 ? 1.0 : 0):P0}.");
    var lengths = chance.Select(o => (o.End - o.Start) / 3).ToList();
    var single = missed.Where(i => i.Gene!.Exons.Length == 1).Select(i => i.Codons.Length).ToList();
    Say($"   Chance ORFs in {clear / 1e6:F1} Mb of clear DNA: " + string.Join(", ", new[] { 50, 100, 150, 200, 300 }.Select(n => $"{lengths.Count(l => l >= n):N0} of {n}+ aa")) +
        "; missed one-exon genes: " + string.Join(", ", new[] { 50, 100, 150, 200, 300 }.Select(n => $"{single.Count(l => l >= n):N0}")));

    var groups = new List<(string Name, Func<Item, bool> Of)>
    {
        ("exact (test half)", i => i.Group == "exact" && !i.Learn), ("start wrong", i => i.Group == "start wrong"), ("control ORFs (test half)", i => i.Group == "control" && !i.Learn),
        ("missed", i => i.Group == "missed"), ("missed, named", i => i.Group == "missed" && i.Gene!.IsNamed), ("missed, no function", i => i.Group == "missed" && !i.Gene!.IsNamed),
        ("missed, scores under zero", i => i.Group == "missed" && i.Gene!.Reason.StartsWith("scores under zero")), ("missed, outscored", i => i.Group == "missed" && i.Gene!.Reason.StartsWith("outscored")),
        ("missed, homolog", i => i.Group == "missed" && i.Homolog == true), ("missed, no homolog", i => i.Group == "missed" && i.Homolog == false),
        ("missed, codon pos. 3 conserved", i => i.Group == "missed" && i.Conserved == true), ("missed, not conserved", i => i.Group == "missed" && i.Conserved == false),
        ("missed under 100 aa", i => i.Group == "missed" && i.Codons.Length < 100),
    };

    // Starts.
    var exactLearn = items.Where(i => i.Group == "exact" && i.Learn && i.Context is not null).ToList();
    var controlLearn = items.Where(i => i.Group == "control" && i.Learn && i.Context is not null).ToList();
    double[,] real = Table(exactLearn, i => i.Context!, before + after, 4), null_ = Table(controlLearn, i => i.Context!, before + after, 4);
    foreach (var i in items) i.Kozak = i.Context is null ? double.NaN : Enumerable.Range(0, before + after).Sum(p => i.Context[p] < 0 ? 0 : Math.Log2(real[p, i.Context[p]] / null_[p, i.Context[p]]));
    // Codons.
    double[] CodonTable(IEnumerable<Item> of) { var t = Table(of.SelectMany(i => i.Codons.Skip(1).SkipLast(1)).Where(c => c >= 0).Select(c => new[] { c }).ToList(), c => c, 1, 64); return Enumerable.Range(0, 64).Select(c => t[0, c]).ToArray(); }
    var exactCodons = CodonTable(items.Where(i => i.Group == "exact" && i.Learn));
    var controlCodons = CodonTable(items.Where(i => i.Group == "control" && i.Learn));
    var missedCodons = CodonTable(missed.Where(i => i.Learn));
    foreach (var i in items)
    {
        i.Codon = Score(i.Codons, exactCodons, controlCodons, all: true);
        i.CodonEven = Score(i.Codons, exactCodons, controlCodons, all: false);
        i.OwnEven = Score(i.Codons, missedCodons, controlCodons, all: false);
    }

    var controls = items.Where(i => i.Group == "control" && !i.Learn).ToList();
    var exacts = items.Where(i => i.Group == "exact" && !i.Learn).ToList();
    var kozakControl = controls.Where(i => !double.IsNaN(i.Kozak)).Select(i => i.Kozak).Order().ToArray();
    var codonControl = controls.Select(i => i.CodonEven).Order().ToArray();
    double k0 = kozakControl.Average(), k1 = exacts.Where(i => !double.IsNaN(i.Kozak)).Average(i => i.Kozak);
    double c0 = PerCodon(controls), c1 = PerCodon(exacts);
    Say($"   {"group",-32} {"genes",6} | {"A/G at -3",9} {"start bits",10} {"AUC",6} {"share [95%]",22} | {"SD",6} {"moved",6} | {"periodicity",11} {"GC3",6} {"AUC 49 cod.",11} {"share [95%]",22}");
    foreach (var (name, of) in groups)
    {
        var g = items.Where(of).ToList();
        if (g.Count < 30) continue;
        var withStart = g.Where(i => !double.IsNaN(i.Kozak)).ToList();
        string Interval<T>(List<T> on, Func<List<T>, double> f) { var d = Enumerable.Range(0, 400).Select(_ => f(Enumerable.Range(0, on.Count).Select(_ => on[random.Next(on.Count)]).ToList())).Order().ToArray(); return $"{f(on),4:P0} [{d[10],4:P0} to {d[389],4:P0}]"; }
        var bases = PositionBases(g);
        Say($"   {name,-32} {g.Count,6:N0} | {withStart.Average(i => i.Context![before - 3] is 0 or 2 ? 1.0 : 0),9:P1} {Information(withStart, null_),10:F2} {Auc(withStart.Select(i => i.Kozak), kozakControl),6:F3} {Interval(withStart, w => (w.Average(i => i.Kozak) - k0) / (k1 - k0)),22} | " +
            $"{withStart.Average(i => i.Sd ? 1.0 : 0),6:P1} {withStart.Average(i => i.SdMoved ? 1.0 : 0),6:P1} | {Periodicity(bases),11:F4} {(bases[2, 1] + bases[2, 2]) / Enumerable.Range(0, 4).Sum(b => bases[2, b]),6:P1} {Auc(g.Select(i => i.CodonEven), codonControl),11:F3} {Interval(g, w => (PerCodon(w) - c0) / (c1 - c0)),22}");
    }
    var missedTest = missed.Where(i => !i.Learn).ToList();
    var noHomolog = missedTest.Where(i => i.Homolog == false).ToList();
    var ownControl = controls.Select(i => i.OwnEven).Order().ToArray();
    Say($"   A codon table trained on the other half of the missed: AUC against control ORFs {Auc(missedTest.Select(i => i.OwnEven), ownControl):F3} (exact genes' table {Auc(missedTest.Select(i => i.CodonEven), codonControl):F3}); " +
        (noHomolog.Count < 30 ? "" : $"missed without a homolog {Auc(noHomolog.Select(i => i.OwnEven), ownControl):F3} ({Auc(noHomolog.Select(i => i.CodonEven), codonControl):F3})"));
    double[] Tilt(double[] table) => Enumerable.Range(0, 64).Select(c => Math.Log2(table[c] / controlCodons[c])).ToArray();
    double[] e = Tilt(exactCodons), m = Tilt(missedCodons);
    var senses = Enumerable.Range(0, 64).Where(c => c is not (48 or 50 or 56)).ToArray();
    Say($"   Codon preferences against chance ORFs, missed vs exact: correlation {Correlation(senses.Select(c => e[c]).ToArray(), senses.Select(c => m[c]).ToArray()):F2}, slope {senses.Sum(c => e[c] * m[c]) / senses.Sum(c => e[c] * e[c]):F2}");
    string Name(int c) => $"{"ACGT"[c >> 4]}{"ACGT"[(c >> 2) & 3]}{"ACGT"[c & 3]}";
    Say("      most preferred in exact genes (exact / missed, log2): " + string.Join(", ", senses.OrderByDescending(c => e[c]).Take(8).Select(c => $"{Name(c)} {e[c]:+0.0;-0.0}/{m[c]:+0.0;-0.0}")));
    Say("      most preferred in the missed (missed / exact, log2):  " + string.Join(", ", senses.OrderByDescending(c => m[c]).Take(8).Select(c => $"{Name(c)} {m[c]:+0.0;-0.0}/{e[c]:+0.0;-0.0}")));
    Say("   Base shares A C G T at -6..-1 and +4 (commonest shown), lined up at the ATG");
    foreach (var (name, of) in groups.Where(g => g.Name is "exact (test half)" or "missed" or "missed, named" or "missed, homolog" or "missed, no homolog" or "control ORFs (test half)"))
    {
        var g = items.Where(i => of(i) && i.Context is not null).ToList();
        if (g.Count < 30) continue;
        var t = Table(g, i => i.Context!, before + after, 4);
        Say($"      {name,-28} " + string.Join("  ", Enumerable.Range(before - 6, 7).Select(p => { int b = Enumerable.Range(0, 4).MaxBy(x => t[p, x]); return $"{(p < before ? p - before : 4),2}:{"ACGT"[b]} {t[p, b]:P0}"; })));
    }
    Stops(Say, items);
    Pattern(Say, items, chance.Count);
    Letters(Say, genome, own, items, random);
    return text.ToString();
}

// The stop codon and what follows it (the 6 bases before it are coding, so the codon table has them already), and whether the start and the
// stop add to the codons. All three are log2 odds of exact genes against chance ORFs, learned on one half; the codons are the same 49 a gene.
static void Stops(Action<string> say, List<Item> items)
{
    const int after = 30;
    var whole = items.Where(i => i.After is not null && i.Context is not null).ToList();
    List<Item> real = whole.Where(i => i.Group == "exact" && i.Learn).ToList(), chance = whole.Where(i => i.Group == "control" && i.Learn).ToList();
    double[,] real1 = Table(real, i => i.After!, after, 4), null1 = Table(chance, i => i.After!, after, 4);
    double[,] stop1 = Table(real, i => new[] { i.Stop }, 1, 3), stop0 = Table(chance, i => new[] { i.Stop }, 1, 3);
    foreach (var i in whole)
    {
        i.StopScore = i.Stop < 0 ? 0 : Math.Log2(stop1[0, i.Stop] / stop0[0, i.Stop]);
        i.AfterScore = Enumerable.Range(0, after).Sum(p => i.After![p] < 0 ? 0 : Math.Log2(real1[p, i.After[p]] / null1[p, i.After[p]]));
    }
    double[] bits = [.. Enumerable.Range(0, after).Select(p => Enumerable.Range(0, 4).Sum(b => real1[p, b] * Math.Log2(real1[p, b] / null1[p, b])))];
    say($"   Stops: bits that tell exact genes from chance ORFs: stop codon {Enumerable.Range(0, 3).Sum(b => stop1[0, b] * Math.Log2(stop1[0, b] / stop0[0, b])):F3}, base after it {bits[0]:F3}, bases 2-6 {bits[1..6].Sum():F3}, 7-30 {bits[6..].Sum():F3} (start context {Information(real, Table(chance, i => i.Context!, before + 3, 4)):F2})");
    var groups = new (string Name, Func<Item, bool> Of)[]
    {
        ("exact (test half)", i => i.Group == "exact" && !i.Learn), ("control ORFs (test half)", i => i.Group == "control" && !i.Learn), ("missed", i => i.Group == "missed"),
        ("missed, homolog", i => i.Group == "missed" && i.Homolog == true), ("missed, no homolog", i => i.Group == "missed" && i.Homolog == false), ("missed, homolog, under 150 aa", i => i.Group == "missed" && i.Homolog == true && i.Codons.Length < 150),
    };
    var arms = new (string Name, Func<Item, double> Of)[]
    {
        ("stop", i => i.StopScore + i.AfterScore), ("start", i => i.Kozak), ("codons", i => 49 * i.CodonEven), ("codons+start", i => 49 * i.CodonEven + i.Kozak), ("codons+start+stop", i => 49 * i.CodonEven + i.Kozak + i.StopScore + i.AfterScore),
    };
    var test = whole.Where(groups[1].Of).ToList();
    say($"      {"",-32} {"genes",6}  {"TAA/TAG/TGA",-15} {"A C G T right after the stop",-30} {"A or G",6} | AUC against chance ORFs, and found at 1% of them: " + string.Join(", ", arms.Select(a => a.Name)));
    foreach (var (name, of) in groups)
    {
        var g = whole.Where(of).ToList();
        if (g.Count < 20) { say($"      {name,-32} {g.Count,6}  too few"); continue; }
        double Share(Func<Item, bool> f) => g.Count(f) / (double)g.Count;
        say($"      {name,-32} {g.Count,6:N0}  {string.Join("/", Enumerable.Range(0, 3).Select(s => $"{100 * Share(i => i.Stop == s):F0}")),-15} {string.Join(" ", Enumerable.Range(0, 4).Select(b => $"{"ACGT"[b]} {Share(i => i.After![0] == b):P0}")),-30} {Share(i => i.After![0] is 0 or 2),6:P0} | " +
            string.Join("  ", arms.Select(a => { var control = test.Select(a.Of).Order().ToArray(); double cut = control[(int)(0.99 * control.Length)]; return $"{Auc(g.Select(a.Of), control):F3} {Share(i => a.Of(i) > cut),5:P1}"; })));
    }
}

// The author's pattern taken literally: (A|G)..ATG, one of four codons, ..., stop, not C. Yes or no at each place, against the same signals as weights.
static void Pattern(Action<string> say, List<Item> items, int chanceOrfs)
{
    int[] favoured = [.. new[] { "GCC", "GAC", "GAG", "AAG" }.Select(c => 16 * GeneStructures.Digit(c[0]) + 4 * GeneStructures.Digit(c[1]) + GeneStructures.Digit(c[2]))];
    var whole = items.Where(i => i.After is not null && i.Context is not null).ToList();
    var tests = new (string Name, Func<Item, bool> Of)[]
    {
        ("A/G at -3", i => i.Context![before - 3] is 0 or 2), ("no C after the stop", i => i.After![0] != 1), ("both", i => i.Context![before - 3] is 0 or 2 && i.After![0] != 1),
        ("second codon one of the four", i => favoured.Contains(i.Codons[1])), ("all three", i => i.Context![before - 3] is 0 or 2 && i.After![0] != 1 && favoured.Contains(i.Codons[1])),
    };
    double Weighted(Item i) => 49 * i.CodonEven + i.Kozak + i.StopScore + i.AfterScore;
    var control = whole.Where(i => i.Group == "control" && !i.Learn).ToList();
    var exact = whole.Where(i => i.Group == "exact" && !i.Learn).ToList();
    var missed = whole.Where(i => i.Group == "missed").ToList();
    say($"   Pattern, share passing: exact genes / missed / chance ORFs (of {chanceOrfs:N0} in the genome)");
    foreach (var (name, of) in tests)
    {
        double c = control.Count(of) / (double)control.Count, e = exact.Count(of) / (double)exact.Count;
        double cut = exact.Select(Weighted).OrderDescending().ElementAt(Math.Min(exact.Count - 1, (int)(e * exact.Count)));
        say($"      {name,-30} {e,6:P1} / {missed.Count(of) / (double)missed.Count,6:P1} / {c,6:P1} = {c * chanceOrfs,7:N0}; weights passing as many exact genes let through {control.Count(i => Weighted(i) >= cut) / (double)control.Count,6:P1} = {control.Count(i => Weighted(i) >= cut) / (double)control.Count * chanceOrfs,6:N0}");
    }
    double Usage(List<Item> g) => g.Sum(i => (double)i.Codons.Skip(1).SkipLast(1).Count(c => favoured.Contains(c))) / g.Sum(i => (double)i.Codons.Length - 2);
    say($"      the four codons' share of all codons: exact {Usage(exact):P1}, missed {Usage(missed):P1}, chance ORFs {Usage(control):P1}");
}

// The letters themselves: how the genes start and stop, how their introns begin and end, and a few of them lined up at the start.
static void Letters(Action<string> say, Dictionary<string, string> genome, List<GeneStructure> own, List<Item> items, Random random)
{
    string Shares(IEnumerable<string> of, int top) { var a = of.GroupBy(x => x).Select(g => (g.Key, N: g.Count())).OrderByDescending(g => g.N).ToList(); double n = a.Sum(x => x.N); return string.Join(", ", a.Take(top).Select(x => $"{x.Key} {x.N / n:P1}")); }
    string Cds(GeneStructure g) => GeneStructures.CodingSequence(g, genome[g.SeqId]).ToUpperInvariant();
    IEnumerable<string> IntronEnds(GeneStructure g)
    {
        var pairs = g.Exons.Zip(g.Exons.Skip(1), (a, b) => genome[g.SeqId][a.End..b.Start].ToUpperInvariant()).Where(i => i.Length >= 4);
        return pairs.Select(i => g.Reverse ? GeneStructures.ReverseComplement(i) : i).Select(i => $"{i[..2]}..{i[^2..]}");
    }
    foreach (var (name, group) in new[] { ("exact", "exact"), ("missed", "missed") })
    {
        var genes = own.Where(g => !g.Called && !g.Partial && g.Group == group).ToList();
        var cds = genes.Select(Cds).ToList();
        say($"   Letters, {name} ({genes.Count:N0}): start {Shares(cds.Select(c => c[..3]), 4)}; stop {Shares(cds.Select(c => c[^3..]), 3)}; introns {Shares(genes.SelectMany(IntronEnds), 4)}; genes with an intron not GT..AG {genes.Count(g => IntronEnds(g).Any(i => i != "GT..AG")) / (double)genes.Count:P1}; " +
            $"G+C {cds.Sum(c => (double)c.Count(x => x is 'G' or 'C')) / cds.Sum(c => (double)c.Length):P1}; median {cds.Select(c => c.Length / 3 - 1).Order().ElementAt(cds.Count / 2)} aa, {genes.Select(g => g.Exons.Length).Order().ElementAt(genes.Count / 2)} exons");
    }
    var missed = items.Where(i => i.Group == "missed").ToList();
    say("   Why: " + string.Join("; ", missed.GroupBy(i => i.Gene!.Reason).OrderByDescending(g => g.Count()).Select(g => $"{g.Key} {g.Count():N0}")));
    foreach (var (name, of) in new (string, Func<Item, bool>)[] { ("with a relative in another fungus", i => i.Homolog == true), ("without one", i => i.Homolog == false) })
    {
        say($"   Missed genes {name}, picked at random: 12 bases before | start and next 10 codons ... last codon and stop (length, exons, why)");
        foreach (var i in missed.Where(of).OrderBy(_ => random.Next()).Take(5))
        {
            var g = i.Gene!; var s = genome[g.SeqId]; var c = Cds(g);
            var up = (g.Reverse ? GeneStructures.ReverseComplement(s[g.End..Math.Min(s.Length, g.End + 12)]) : s[Math.Max(0, g.Start - 12)..g.Start]).ToLowerInvariant();
            say($"      {up,12} | {string.Join(" ", Enumerable.Range(0, 11).Select(k => c.Substring(3 * k, 3)))} ... {c[^6..^3]} {c[^3..]}  ({c.Length / 3 - 1} aa, {g.Exons.Length} exons; {g.Reason}; {(g.Product.Length > 0 ? g.Product : "no name")})");
            say($"      {"",12} | {string.Join("   ", GeneStructures.Translate(c[..33]).ToCharArray())}");
        }
    }
}

static Item Make(string s, (int Start, int End)[] exons, bool reverse, string group, GeneStructure? gene, bool? homolog, bool? conserved)
{
    var cds = string.Concat(exons.Select(e => s[e.Start..e.End]));
    if (reverse) cds = GeneStructures.ReverseComplement(cds);
    var protein = GeneStructures.Translate(cds);
    bool orf = cds.Length % 3 == 0 && protein[0] == 'M' && protein.IndexOf('*') == protein.Length - 1;
    var codons = Enumerable.Range(0, cds.Length / 3).Select(i =>
    {
        int a = GeneStructures.Digit(cds[3 * i]), b = GeneStructures.Digit(cds[3 * i + 1]), c = GeneStructures.Digit(cds[3 * i + 2]);
        return (a | b | c) < 0 ? -1 : 16 * a + 4 * b + c;
    }).ToArray();
    string? upstream = reverse ? (exons[^1].End + 60 <= s.Length ? GeneStructures.ReverseComplement(s[exons[^1].End..(exons[^1].End + 60)]) : null)
        : exons[0].Start >= 60 ? s[(exons[0].Start - 60)..exons[0].Start] : null;
    if (protein[0] != 'M') upstream = null;
    var context = upstream is null ? null : (upstream[^before..] + cds.Substring(3, after)).Select(GeneStructures.Digit).ToArray();
    string? downstream = reverse ? (exons[0].Start >= 30 ? GeneStructures.ReverseComplement(s[(exons[0].Start - 30)..exons[0].Start]) : null)
        : exons[^1].End + 30 <= s.Length ? s[exons[^1].End..(exons[^1].End + 30)] : null;
    bool Sd(int from, int to) => upstream is not null && new[] { "AGGA", "GGAG", "GAGG" }.Any(w => upstream[(60 + from)..(61 + to)].Contains(w, StringComparison.OrdinalIgnoreCase));
    return new Item(group, gene, codons, context, orf, Sd(-20, -5), Sd(-60, -45), homolog, conserved)
    { After = downstream?.Select(GeneStructures.Digit).ToArray(), Stop = Array.IndexOf(new[] { "TAA", "TAG", "TGA" }, cds[^3..].ToUpperInvariant()) };
}

static List<(string SeqId, int Start, int End, bool Reverse)> ControlOrfs(Dictionary<string, string> genome, List<GeneStructure> genes, ref long clear)
{
    var found = new List<(string, int, int, bool)>();
    foreach (var (id, s) in genome)
    {
        int at = 0;
        foreach (var g in genes.Where(g => g.SeqId == id).OrderBy(g => g.Start).Append(null))
        {
            int end = g?.Start ?? s.Length;
            if (end - at >= 300)
            {
                clear += end - at;
                var piece = s[at..end];
                foreach (bool reverse in new[] { false, true })
                {
                    var p = reverse ? GeneStructures.ReverseComplement(piece) : piece;
                    for (int frame = 0; frame < 3; frame++)
                    {
                        int start = -1;
                        // An ORF counts only after a stop seen in its frame, so its ATG is the first one.
                        bool open = false;
                        for (int i = frame; i + 3 <= p.Length; i += 3)
                        {
                            var residue = GeneStructures.Translate(p.Substring(i, 3))[0];
                            if (residue == 'X') { open = false; start = -1; }
                            else if (residue == '*')
                            {
                                if (start >= 0 && i + 3 - start >= 153 && p.AsSpan(start, i + 3 - start).ToArray().Count(char.IsLower) <= (i + 3 - start) / 2)
                                    found.Add(reverse ? (id, end - i - 3, end - start, true) : (id, at + start, at + i + 3, false));
                                (open, start) = (true, -1);
                            }
                            else if (residue == 'M' && open && start < 0) start = i;
                        }
                    }
                }
            }
            if (g is not null) at = Math.Max(at, g.End);
        }
    }
    return found;
}

static double[,] Table<T>(IReadOnlyCollection<T> of, Func<T, int[]> values, int positions, int letters)
{
    var t = new double[positions, letters];
    foreach (var x in of) { var v = values(x); for (int p = 0; p < positions; p++) if (v[p] >= 0) t[p, v[p]]++; }
    for (int p = 0; p < positions; p++)
    {
        double sum = Enumerable.Range(0, letters).Sum(b => t[p, b] + 0.5);
        for (int b = 0; b < letters; b++) t[p, b] = (t[p, b] + 0.5) / sum;
    }
    return t;
}

// Bits by which a group's own start table differs from the control's, less what a sample of this size shows by chance.
static double Information(List<Item> group, double[,] control)
{
    var t = Table(group, i => i.Context!, before + after, 4);
    double bits = 0;
    for (int p = 0; p < before + after; p++) for (int b = 0; b < 4; b++) bits += t[p, b] * Math.Log2(t[p, b] / control[p, b]);
    return bits - (before + after) * 3 / (2 * Math.Log(2) * group.Count);
}

static double[,] PositionBases(IEnumerable<Item> group)
{
    var t = new double[3, 4];
    foreach (var i in group) foreach (int c in i.Codons.Skip(1).SkipLast(1)) if (c >= 0) { t[0, c >> 4]++; t[1, (c >> 2) & 3]++; t[2, c & 3]++; }
    return t;
}

// Bits a base tells about its codon position.
static double Periodicity(double[,] t)
{
    double total = t.Cast<double>().Sum(), bits = 0;
    for (int p = 0; p < 3; p++)
        for (int b = 0; b < 4; b++)
        {
            double joint = t[p, b] / total, column = (t[0, b] + t[1, b] + t[2, b]) / total;
            bits += joint * Math.Log2(joint / (column / 3));
        }
    return bits;
}

static double Score(int[] codons, double[] real, double[] control, bool all)
{
    // Without the start and the stop: every codon, or a fixed number evenly spaced so that length doesn't decide how noisy the score is.
    int n = codons.Length - 2;
    var picked = all ? Enumerable.Range(1, n) : Enumerable.Range(0, spaced).Select(i => 1 + (int)((long)i * n / spaced));
    return picked.Where(i => codons[i] >= 0).Average(i => Math.Log2(real[codons[i]] / control[codons[i]]));
}

static double PerCodon(List<Item> group) => group.Average(i => i.Codon);

static double Auc(IEnumerable<double> scores, double[] control)
{
    double sum = 0; int n = 0;
    foreach (double s in scores)
    {
        int low = Array.BinarySearch(control, s), high;
        if (low < 0) low = high = ~low;
        else { high = low + 1; while (low > 0 && control[low - 1] == s) low--; while (high < control.Length && control[high] == s) high++; }
        sum += (low + high) / 2.0 / control.Length; n++;
    }
    return sum / n;
}

static double Correlation(double[] a, double[] b)
{
    double ma = a.Average(), mb = b.Average();
    return a.Zip(b, (x, y) => (x - ma) * (y - mb)).Sum() / Math.Sqrt(a.Sum(x => (x - ma) * (x - ma)) * b.Sum(y => (y - mb) * (y - mb)));
}

sealed record Item(string Group, GeneStructure? Gene, int[] Codons, int[]? Context, bool Orf, bool Sd, bool SdMoved, bool? Homolog, bool? Conserved)
{
    public bool Learn { get; set; }
    public double Kozak { get; set; }
    public double Codon { get; set; }
    public double CodonEven { get; set; }
    public double OwnEven { get; set; }
    public int[]? After { get; init; }
    public int Stop { get; init; }
    public double StopScore { get; set; }
    public double AfterScore { get; set; }
}
