#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Collections.Concurrent;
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
// --l41 (card 2026-12-21, the author: "use ZCurveResidueProfile to predict genes in unannotated sequences"): the same checks with the
// residue layer's 41 numbers (the 27 + 14 of the translated protein). Check B adds L1 (41 window means + ln length) and L2 (L1 +
// position 3), and scores right gene first both with the codon profile (as 2026-12-11) and the residue profile (what protein search
// now reads). With --starts it adds W41 (window 1 minus the rest, 41 numbers) and W41+C. Rules fixed before the run: L1 or L2 must
// find >= 95% of stops and be within 3 points of Prodigal's right gene first on the same scorer, else route L stops; W41+C must pick
// >= 90% of PATRIC's starts on half B, else L41 gives no usable start clue (under +2 points over W+C: the 14 add nothing to starts).
// --residue-pattern (2026-12-21, the author: "find a pattern in the 14, then use it to choose the start and the window order"; no
// Prodigal): (1) the 14's window pattern on annotated genes, as --starts does for the 27; (2) at every candidate start of the --starts
// genes, the raw window-1 14 and the lead (the first 30 residues the start would give: group shares, KRH early, hydropathy, the most
// hydrophobic stretch, helix and strand moments), against PATRIC's start and its nearest neighbours, as a paired AUC on half B; (3)
// start pickers on half B: logistic fits and templates (the expected values from half A's PATRIC starts, closest wins). Rules fixed
// before the run: a number sets the start apart if its AUC against the nearest starts is >= 0.65; C+lead (or C+lead+w1 14) earns a
// picker card only at >= C + 3 points of starts picked (all, half B); under C + 2 the protein side gives no start clue and the line stops.
// --homology-starts (2026-12-21, the author: "find the proteins first, then build the genes"; card approved the same day): a start
// picked by catalogue homology. Up to 100 half-B genes per genome; each candidate start's residue profile, from its own DNA, against the
// local catalogue's residue layer with the genome's own species left out (tier 0) or its genus (tier 1); E from the stored residue null.
// Rules fixed before the run: on covered genes (some start has a hit at E <= 0.01) the homology picker must pick >= C + 3 points of
// PATRIC's starts, else stop; a card for a combined route (Prodigal's stops, homology's starts) needs >= 90% on covered genes and >= 50%
// of viral genes covered (tier 0). That run couldn't be judged: the protein null held every pair in bin 0 (fixed the same day, versions 6
// and 7). Rerun (2026-12-21, the author: "run our idea"), rules fixed before it: covered = some start has a hit at E <= 0.1 with the genus
// removed (tier 1; the fixed null's E floor is about 0.03); the homology picker takes the lowest E, ties by score. On covered viral genes
// homology must pick >= 90% of PATRIC's starts and >= Prodigal's start + 3 points; the combined route (Prodigal's start, homology's where
// covered) must reach >= 90% on viral genes and >= Prodigal + 5, with >= 50% of viral genes covered. Prodigal's start counts as wrong when
// Prodigal has no gene on PATRIC's stop. Every candidate's scores go to the CSV named after --homology-starts, so cuts can change without
// a rerun.
// --start-signals (2026-12-21, the author: "identify the Shine-Dalgarno sequence; do folding and geometry matter?"): per candidate start,
// besides C, the Shine-Dalgarno duplex energy with the 16S rRNA 3' end (3'-AUUCCUCCACUAG-5'; ungapped, Turner 2004 Watson-Crick stacks,
// stacks with a G-U pair taken as -1.3 kcal/mol) over the 22 nt upstream, its spacer, and the folding energy (RNAfold, ViennaRNA 2.6.4 in
// `cat-rnafold:check`) of the +-30 and +-15 nt around the start. Arms (PATRIC's start picked, half B): C, C+SD, C+SD+fold fitted on half
// A; per-genome C+SD+fold (each half-B genome's genes split in two, fitted on one, tested on the other: a supervised ceiling, not
// deployable); for phages, C+SD+fold fitted on up to 2 annotated genomes of the host genus (BV-BRC host_name, stored in the catalogue);
// Prodigal's start. Rule fixed before the run: if the best deployable arm (pooled or host-trained) picks < 85% of viral starts, the route
// is dropped.
// --start-model (2026-12-22, the author: "build both, then decide which branch to take"): two ways to pick the start, beside C+SD+fold.
//   Coding: the genome's own coding model, learned without annotation as Prodigal does (in-frame hexamers of its ORFs of >= 300 codons,
//   >= 100 in genomes under 200 kbp, from codon 30 on, against all its hexamers on both strands); per candidate the summed log-odds from
//   it to the most downstream candidate, and the mean over 20 codons after it and 12 before it. "coding alone" takes the largest sum.
//   Binding: the ribosome's grip on each start, in the form of the RBS Calculator (Salis, Mirsky & Voigt 2009; its constants as recalled,
//   not checked against the paper): dG_total = (RNAcofold of the 35 nt upstream with the 16S tail ACCUCCUUA + RNAfold of the rest
//   downstream of the ribosome's footprint, the start codon and 13 nt after it - RNAfold of the +-35 nt) + dG_start (AUG -1.194, GUG
//   -0.0748, UUG -0.0435) + dG_spacing (spacer s from the 3'-most mRNA base paired with the tail to the start; 0.048(s-5)^2 + 0.24(s-5) above 5, 12.2 / (1 + e^(2.5(s-3)))^3 below). "binding alone" takes the lowest dG_total, unfitted.
//   Fitted arms C+SD+fold+coding, C+SD+fold+binding and all, on half A. Reported on half B, and on the StartLink authors' starts confirmed
//   by N-terminal protein sequencing (E. coli K-12, M. tuberculosis H37Rv, R. denitrificans, H. salinarum, N. pharaonis; the GFF and the
//   genome sequence it refers to, read into memory from github.com/gatech-genemark/StartLink-exp), where NCBI's annotation is one more arm.
//   Rules fixed before the run, per branch, judged on its fitted arm (C+SD+fold+coding, C+SD+fold+binding): (1) on half B's viral genes
//   >= 85% and >= C+SD+fold + 3 points; (2) on E. coli's confirmed starts >= C+SD+fold + 3 points and >= Prodigal - 3 points. A branch
//   passing both is worth a card; one passing only (2) helps bacteria, not viruses.
// --unified-starts (2026-12-22, the author: "one mechanism for all kinds of DNA, not only bacteria and phages"; card the same day):
// arrive, then choose. score(start) = coding(the genome's own hexamer log-odds from the start to the most downstream candidate) +
// log sum over 2 components of pi_m * exp(start log-odds_m). The start log-odds is naive Bayes over: the bases at -40..-1 and +3..+14
// (Kozak's -3/+4, a leaderless promoter at a fixed distance, AT), the start codon, the SD duplex energy and its spacer, the fold of
// +-30 nt, the distance to the upstream likely gene's stop (coupling, overlaps such as ATGA), ATGs in the 100 nt upstream (scanning), and
// the distance from the strand's 5' end (an RNA virus genome's own 5' end). Each genome trains its own model without annotation: its
// ORFs of >= 300 codons (>= 100 under 200 kbp) with positive mean coding log-odds start at their most upstream start's coding change
// point, then EM re-learns both components (soft per gene) against the other candidates and re-picks, until no pick changes. Genomes with
// under 300 training ORFs borrow the pooled counts of their group as a prior worth the missing ORFs. Stage 1: half B (PATRIC's starts) and
// the five genomes of lab-confirmed starts. Stage 2: 20 eukaryotic-host viruses from the catalogue (host genus not a stored bacterial or
// archaeal genus; RNA families listed in the code). The card's other stage-2 set, Podospora's first exons, isn't part of this mode.
// Rules fixed before the run: stage 1, the confirmed starts overall >= 86% or the prokaryote side stops, and a card only at >= 91.8%
// (Prodigal - 3); stage 2, on eukaryotic RNA viruses >= 90% of PATRIC's starts and >= Prodigal (meta) + 5.
// Two corrections (2026-12-30), both made because the old form was wrong, whatever they do to the score. (1) The coding term summed
// in-frame hexamers, which counts every inner codon twice; it now adds each hexamer less the codon it shares with the one before. (2) The
// start's place in the list was scored picked against rejected candidates, which are the odds of that place; one candidate of each ORF is
// the start, so the right term is the share of candidates at that place that are picked. "as built" keeps both old forms, and "codons
// only" and "place only" have one correction each.
// --unified-starts --chase (2026-12-22, the author: "then lets chase the 7.6 points"): the two pieces Prodigal has and the model above
// lacks, each fitted on its own and together, so what each is worth can be read off. "+ length" bins the gene's length in codons against
// the quantiles of this genome's own long ORFs, so a start that makes an implausibly long gene is paid for. "+ neighbour" bins how the
// start sits against the nearest gene called upstream on its strand in pass 1 (a gap over 50 nt, a gap, a short overlap as in an ATGA
// where one gene starts inside the one before it, or a deep overlap), which is what calling a whole genome at once buys over calling one
// ORF at a time. The stage-1 rule is unchanged and is read on the best of the plain and extended models: >= 91.8% earns a card.
// --kozak-scan (2026-12-22, the author: "first give the Kozak scanning rule its own proper check"): the scanning arm that reached 82.4%
// on 68 genes in --unified-starts, on a proper sample. 200 BV-BRC genomes of eukaryote-infecting RNA virus families with a codon gene
// layer, where the genome (or segment) is itself the mRNA, so scanning from its 5' end is literal. Arms, each taking the first in-frame
// ATG from the 5' end that passes its test, else the first ATG: none (plain first ATG), Kozak -3 (A or G), +4 (G), -3 or +4, -3 and +4,
// and a learned position weight matrix over the offsets -6..-1 and +4..+6 (Kozak numbering; annotated starts against the other in-frame
// ATGs of the training half, with its score threshold also fitted there: leaky scanning, where a weak context is passed over). Against
// the longest ORF and Prodigal's anonymous mode. Every number is on the test half (genomes split by parity). Also reported: how far
// PATRIC's viral CDS agree with RefSeq's (for viruses PATRIC carries the curated annotation, unlike the bacterial case), how often the
// annotated start is an ATG at all and is the most upstream in-frame ATG (what pure scanning assumes), and the base frequencies around
// annotated starts against the other ATGs, which is the Kozak consensus itself. Rule, unchanged from --unified-starts' stage 2: the best
// scanning arm must pick >= 90% of the annotated starts and >= Prodigal + 5. Pre-registered secondary question, which decides nothing on
// its own: whether it beats Prodigal by >= 5 points on >= 500 genes, which would make it the best tool we have for this niche.
// --orf-finding (2026-12-22, the author: "probbaly we shold find a way to find ORF"; the card the same day): the other half of predicting
// a gene, since every start check above was handed the ORF by PATRIC's stop. The same 200 eukaryote-infecting RNA virus genomes; every ORF
// of >= 50 aa on both strands and in every frame, read from its first in-frame ATG (what --kozak-scan settled) to its stop, is a candidate.
// Arms deciding which candidates are genes: every one, the longest per record, a length cut fitted on the training genomes to stay inside
// the extra-prediction budget, greedy by length with overlaps dropped, a catalogue hit at E <= 0.1 on the residue layer (species removed,
// or the genus too, as --homology-starts does), and Prodigal's anonymous mode. Measured on the test genomes: annotated genes found (same
// stop), found with the same start too, extra predictions per annotated gene, and right gene first for each annotated protein against the
// arm's predicted genes. Rule fixed before the run: an arm must find >= 90% of the annotated genes at <= 0.5 extra per gene, and reach
// >= 85% right gene first; the homology arms are judged with the genus removed. Below either, eukaryotic RNA viruses keep no gene layer.
// --orf-finding --vgas (2026-12-30, the author: "add the Vgas arm and run it"): the greedy rule against Vgas (Zhang et al. 2019), an ab
// initio finder made for viruses, since Prodigal is a prokaryote's tool. The catalogue scan and the unrelated base sample are skipped.
// Vgas runs per record in `cat-vgas:each` (scripts/platform-checks/vgas/), without its BLAST step, whose database likely holds the
// answers, and its genes are cut to >= 50 aa as Prodigal's are. Fixed before the run: of its options (none, -s, -o, -s -o) the one with the
// most right genes first on the training genomes within 0.5 extra per gene is judged; the test genomes are the result and all 200 are
// context; differences are paired, with a 95% interval over 10,000 resamples of genomes, and an interval holding 0 is a tie. Records whose
// only gene layer is a predicted one (stored since 2026-12-22, after the first run) are left out of the sample: they have no truth.
// --orf-finding --nested (2026-12-30, the author: "can you make our RNA-virus methodology better, what Vgas could find that we couldn't"):
// what both finders miss in the 200 genomes is mostly nested genes, an ORF in another frame inside a longer one (a paramyxovirus's C protein,
// NSs, P0, movement proteins), which longest-first drops for lying more than half inside it. The rule (GenePrediction.Genes): an ORF across
// from a kept gene may not overlap it at all, and one a kept gene buries is kept as that gene's first nested gene when it has >= 75 aa and
// starts within 200 nt of the host's start. The idea came from reading the 200 genomes' misses, so those 200 are fitting data, not evidence.
// Fixed before the run: 1,000 genomes drawn as for the other arms; the 200 and a third of the 233 or so more taxon ids not among them (a taxon id
// is a species or a strain, so a species can sit on both sides) fit, the rest confirm; the settings come from a grid of 305 (share buried
// 0.5-0.95, window 30-400 nt or none, 50-150 aa, one nested per host or any) as the best found within the extra calls the longest-first
// rule makes on the fitting genomes; the result is the confirming genomes, with Vgas run on them, paired intervals as for --vgas. Stress
// checks follow it: genera absent from the fitting set, without the family that gains most, and every family judged by settings fitted on the
// others. The arm measured is GenePrediction.Genes itself, so the shipped code is what is counted. About 13 minutes: 1,000 downloads, the grid
// of 305 over 1,000 genomes, Vgas, and a 10,000-resample interval for every comparison.
// --cvtree-predicted (2026-12-22, the author: "Run Check B"): Check B of the predicted-CVTree card. Check A (cvtree_relatives_check.cs
// --by-genes) showed CVTree beats log rho* most where a virus has fewest genes (+18.2 points at 1-2 genes, +31.7 at 3-5), so the signal is
// not empty. This asks the half still unmeasured: does a CVTree vector built from PREDICTED proteins behave like the one built from the
// same record's annotated proteins? Fixed before the run:
// - Corpus: the same 200 annotated eukaryote-infecting RNA virus genomes as --kozak-scan, taken per RECORD, which is the unit protein_kmer
//   stores and a predicted layer is written on.
// - Pool: every public virus record with stored 4-mers, as a relatives request scans. The query's own record and every record of its own
//   species are excluded in every arm, so nothing finds itself.
// - Arms: annotated (amino-acid 4-mers of the PATRIC CDS translations), predicted (of GenePrediction's genes; the rule was longest-first
//   when Check B ran, and reads the nested-gene rule since 2026-12-30, so a rerun is not the published number), stored (the record's own
//   catalogue vector - the gap to annotated is the short-CDS caveat Check A recorded, since the backfill counts every usable CDS while
//   PATRIC's judged genes are >= 50 aa), and rho (log rho*, the signature these records fall back to today).
// - Measures: same-genus and same-family share among the 10 nearest; and, with the species kept, how often the predicted vector's nearest
//   neighbour is the record's own stored vector.
// - Rule: the predicted arm's mean same-genus share must beat log rho*'s by >= 10 points AND come within 10 points of the annotated arm's.
//   Below either, a predicted vector is not a usable relatives signal and the experimental CVTree view is dropped.
// Run from the repo root with SEQUENCE_PLATFORM_DB set: dotnet run scripts/platform-checks/gene_finding_check.cs [--starts] [--l41]
// [--residue-pattern] [--homology-starts [candidates.csv]] [--start-signals] [--start-model] [--unified-starts] [--kozak-scan]
// [--orf-finding [--vgas | --nested]] [--cvtree-predicted]
const int seed = 20261211, queriesPerGenome = 250, maxUpstreamCodons = 100;
const int startGenesPerGenome = 1000, maxCandidateUpstream = 300, contextCodons = 10, contextFlank = 40;
const string rnafoldImage = "cat-rnafold:check";
const double extraPerGene = 0.10;
const string prodigalImage = "cat-prodigal:check", vgasImage = "cat-vgas:each";
(string Kind, int MinBp, int MaxBp, int Count)[] strata =
[
    ("virus", 20_000, 100_000, 20), ("virus", 5_000, 20_000, 5), ("virus", 0, 5_000, 5),
    ("bacterium", 0, int.MaxValue, 8), ("archaeon", 0, int.MaxValue, 2),
];
string[] mycoplasmaOrders = ["Mycoplasmatales", "Entomoplasmatales", "Mycoplasmoidales"];
string[] bands = ["50-99", "100-166", "167-332", "333-499", "500+"];
bool l41 = args.Contains("--l41"), againstVgas = args.Contains("--vgas"), nested = args.Contains("--nested");
Layer[] scorers = l41 ? [Layer.Codon, Layer.Residue] : [Layer.Codon];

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
foreach (var (accession, kind, _, codeOf, family, train) in drawn.Where(_ => !againstVgas && !nested))
    if (await LoadGenomeAsync(accession, kind, codeOf, family, train) is { } loaded)
    {
        genomes.Add(loaded);
        Console.WriteLine($"{genomes.Count,2} {accession,-16} {kind,-9} {loaded.Bases,10:N0} bp  GC {loaded.Gc:P1}  {loaded.Truth.Count,5:N0} PATRIC genes  half {(train ? "A" : "B")}");
    }

// One BV-BRC genome's records (in memory) and PATRIC CDS of >= 50 aa with no internal stop; null when a download fails.
async Task<Genome?> LoadGenomeAsync(string accession, string kind, Dictionary<string, string> codeOf, string family, bool train)
{
    try
    {
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        using (var response = await SendAsync($"https://www.bv-brc.org/api/genome_sequence/?eq(genome_id,{accession})&limit(10000)", "application/dna+fasta"))
        using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
            foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
            {
                var record = id.StartsWith("accn|", StringComparison.Ordinal) ? id[5..].TrimEnd('|') : id;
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
        return new Genome(accession, kind, records, codeOf, train, gc, bases, truth, family);
    }
    catch (Exception e) when (e is HttpRequestException or IOException or TaskCanceledException or JsonException)
    {
        Console.WriteLine($"   {accession} failed: {e.Message}");
        return null;
    }
}

// Queries: up to 250 PATRIC genes per genome (seeded), as the protein a researcher would search with.
var random = new Random(seed);
var queries = genomes.SelectMany((g, gi) => g.Truth.OrderBy(_ => random.Next()).Take(queriesPerGenome).Select(c =>
{
    var protein = ZCurveGeneProfile.Translate(c.GeneOf(g.Records[c.Record]), g.CodeOf[c.Record]);
    return new Query(gi, c, ZCurveCodonProfile.QueryFromProtein(protein, geneticCode: g.CodeOf[c.Record]),
        ZCurveResidueProfile.QueryFromProtein(protein, geneticCode: g.CodeOf[c.Record]), protein.Length);
})).ToList();
Console.WriteLine($"\n{queries.Count:N0} protein queries; {genomes.Sum(g => g.Truth.Count):N0} PATRIC genes in all");
if (args.Contains("--starts"))
{
    await StartSignalsAsync();
    return 0;
}
if (args.Contains("--residue-pattern"))
{
    ResiduePattern();
    return 0;
}
if (args.Contains("--start-signals"))
{
    await StartSignalCheckAsync();
    return 0;
}
if (args.Contains("--start-model"))
{
    await StartModelCheckAsync();
    return 0;
}
if (args.Contains("--unified-starts"))
{
    await UnifiedStartsAsync();
    return 0;
}
if (args.Contains("--kozak-scan"))
{
    await KozakScanAsync();
    return 0;
}
if (args.Contains("--orf-finding"))
{
    await OrfFindingAsync();
    return 0;
}
if (args.Contains("--cvtree-predicted"))
{
    await CvTreePredictedAsync();
    return 0;
}
int homologyArg = Array.IndexOf(args, "--homology-starts");
string? homologyCsv = homologyArg >= 0 && homologyArg + 1 < args.Length && !args[homologyArg + 1].StartsWith("--") ? args[homologyArg + 1] : null;
if (homologyArg >= 0)
{
    await HomologyStartsAsync();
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

(string Name, Func<Orf, double[]> Features)[] classifierArms =
[
    ("Z1 27 + length", o => [.. o.Codon, Math.Log(o.Length)]),
    ("Z2 27 + pos 3 + length", o => [.. o.Codon, .. o.Third, Math.Log(o.Length)]),
    ("0 GC + length", o => [o.Gc, Math.Log(o.Length)]),
];
if (l41)
    classifierArms =
    [
        .. classifierArms,
        ("L1 41 + length", o => [.. o.Residue, Math.Log(o.Length)]),
        ("L2 41 + pos 3 + length", o => [.. o.Residue, .. o.Third, Math.Log(o.Length)]),
    ];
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
foreach (var scorer in scorers)
{
    Console.WriteLine($"\n-- scored with the {scorer.ToString().ToLowerInvariant()} profile --");
    Console.WriteLine($"{"arm",-24} {"kind",-10} {"stops found",12} {"same start",11} {"extra/gene",11} {"queries",8} {"first",8} {"or tied",8}");
    foreach (var (arm, layers) in predicted)
    {
        var pool = Pool.Of(testGenomes.Select(gi => (gi, layers[gi].Select(c => (c, c.GeneOf(genomes[gi].Records[c.Record]), genomes[gi].CodeOf[c.Record])))), scorer);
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
    var sets = StartSets();

    (string Name, Func<StartCandidate, double[]> Features)[] arms =
    [
        ("C start region (DNA)", c => c.Region),
        ("W window order (27)", c => c.Order),
        ("W+C", c => [.. c.Region, .. c.Order]),
    ];
    if (l41) arms = [.. arms, ("W41 window order (41)", c => c.Order41), ("W41+C", c => [.. c.Region, .. c.Order41])];
    var training = sets.Where(s => genomes[s.Genome].Train).SelectMany(s => s.Candidates).ToArray();
    var models = arms.Select(a => Logistic.Fit(training.Select(a.Features).ToArray(), training.Select(c => c.IsTrue).ToArray())).ToArray();
    Cds Picked(List<StartCandidate> candidates, int arm) => candidates.MaxBy(c => models[arm].Score(arms[arm].Features(c)))!.Cds;

    Console.WriteLine("\n== Start picking on half B: PATRIC's start picked ==");
    Console.WriteLine($"{"kind",-10} {"genes",-22} {"n",6} {"longest ORF",12} {string.Concat(arms.Select(a => $" {a.Name,21}"))} {"Prodigal",9}");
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
                $"{string.Concat(Enumerable.Range(0, arms.Length).Select(arm => $" {Share(s => Picked(s.Candidates, arm) == s.Truth),21:P1}"))} {prodigalCell}");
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

// Every candidate start of up to 1,000 PATRIC genes per genome (seeded), labelled true at PATRIC's start.
(int Genome, Cds Truth, List<StartCandidate> Candidates)[] StartSets()
{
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
    return sets;
}

// --residue-pattern: whether the 14, or the first residues of the protein a start would give, set PATRIC's start apart from the other
// in-frame starts of its ORF.
void ResiduePattern()
{
    WindowPattern(residue: true);
    var sets = StartSets();
    var train = sets.Where(s => genomes[s.Genome].Train).ToList();
    var test = sets.Where(s => !genomes[s.Genome].Train).ToList();
    var everyCandidate = sets.SelectMany(s => s.Candidates).ToArray();
    var names = FeatureNames();
    string[] leadNames = ["LVIMC share", "AGSTP share", "FYW share", "EDNQ share", "KRH share", "KRH first 10", "hydropathy", "max 11 stretch", "helix moment", "strand moment"];
    var numbers = Enumerable.Range(0, ZCurveResidueProfile.ResidueCount)
        .Select(f => (Name: "w1 " + names[ZCurveCodonProfile.FeatureCount + f], Value: (Func<StartCandidate, double>)(c => c.First14[f])))
        .Concat(Enumerable.Range(0, leadNames.Length).Select(f => (Name: "lead " + leadNames[f], Value: (Func<StartCandidate, double>)(c => c.Lead[f]))))
        .ToList();

    Console.WriteLine("\n== PATRIC's start against its neighbouring starts: mean in sd over every candidate, and paired AUC on half B ==");
    Console.WriteLine("AUC: share of (PATRIC's start, another start of its ORF) pairs the number orders right, direction from half A; near: only the next start up- and downstream.");
    Console.WriteLine($"{"number",-24} {"PATRIC",7} {"next up",8} {"next down",10} {"AUC all",8} {"AUC near",9}");
    var rows = new List<(string Name, double Own, double Up, double Down, double All, double Near)>();
    foreach (var (name, value) in numbers)
    {
        double mean = everyCandidate.Average(value);
        double sd = Math.Sqrt(Math.Max(1e-12, everyCandidate.Average(c => Math.Pow(value(c) - mean, 2))));
        double Z(StartCandidate c) => (value(c) - mean) / sd;
        var (own, up, down) = (new List<double>(), new List<double>(), new List<double>());
        foreach (var (_, _, candidates) in sets)
        {
            int k = candidates.FindIndex(c => c.IsTrue);
            if (k < 0) continue;
            own.Add(Z(candidates[k]));
            if (k > 0) up.Add(Z(candidates[k - 1]));
            if (k + 1 < candidates.Count) down.Add(Z(candidates[k + 1]));
        }
        int sign = PairedAuc(train, value, nearOnly: false) >= 0.5 ? 1 : -1;
        rows.Add((name, own.Average(), up.Average(), down.Average(), PairedAuc(test, c => sign * value(c), nearOnly: false), PairedAuc(test, c => sign * value(c), nearOnly: true)));
    }
    foreach (var r in rows.OrderByDescending(r => r.Near))
        Console.WriteLine($"{r.Name,-24} {r.Own,7:F3} {r.Up,8:F3} {r.Down,10:F3} {r.All,8:F3} {r.Near,9:F3}");

    var training = train.SelectMany(s => s.Candidates).ToArray();
    Func<StartCandidate, double> Fitted(Func<StartCandidate, double[]> features)
    {
        var model = Logistic.Fit(training.Select(features).ToArray(), training.Select(c => c.IsTrue).ToArray());
        return c => model.Score(features(c));
    }
    // "Predict the 14, then match": the mean of PATRIC's starts on half A is the expected profile; a candidate scores by closeness in sd.
    Func<StartCandidate, double> Template(Func<StartCandidate, double[]> features)
    {
        var expectedRows = training.Where(c => c.IsTrue).Select(features).ToArray();
        var allRows = training.Select(features).ToArray();
        int d = expectedRows[0].Length;
        var expected = Enumerable.Range(0, d).Select(f => expectedRows.Average(v => v[f])).ToArray();
        var spread = Enumerable.Range(0, d).Select(f =>
        {
            double m = allRows.Average(v => v[f]);
            return Math.Sqrt(Math.Max(1e-12, allRows.Average(v => (v[f] - m) * (v[f] - m))));
        }).ToArray();
        return c =>
        {
            var v = features(c);
            double distance = 0;
            for (int f = 0; f < d; f++) distance += Math.Pow((v[f] - expected[f]) / spread[f], 2);
            return -distance;
        };
    }
    (string Name, Func<StartCandidate, double> Score)[] pickers =
    [
        ("C", Fitted(c => c.Region)),
        ("W41+C", Fitted(c => [.. c.Region, .. c.Order41])),
        ("w1 14 template", Template(c => c.First14)),
        ("lead template", Template(c => c.Lead)),
        ("w1 14", Fitted(c => c.First14)),
        ("lead", Fitted(c => c.Lead)),
        ("C+lead", Fitted(c => [.. c.Region, .. c.Lead])),
        ("C+lead+w1 14", Fitted(c => [.. c.Region, .. c.Lead, .. c.First14])),
    ];
    Console.WriteLine("\n== Start picking on half B with the 14 and the lead: PATRIC's start picked ==");
    Console.WriteLine($"{"kind",-10} {"n",6} {"longest ORF",12}{string.Concat(pickers.Select(p => $" {p.Name,15}"))}");
    foreach (var kind in test.Select(s => genomes[s.Genome].Kind).Distinct().Append("all"))
    {
        var inKind = test.Where(s => kind == "all" || genomes[s.Genome].Kind == kind).ToList();
        double Share(Func<List<StartCandidate>, StartCandidate> pick) => inKind.Count(s => pick(s.Candidates).IsTrue) / (double)Math.Max(1, inKind.Count);
        Console.WriteLine($"{kind,-10} {inKind.Count,6:N0} {Share(c => c[0]),12:P1}{string.Concat(pickers.Select(p => $" {Share(c => c.MaxBy(p.Score)!),15:P1}"))}");
    }
}

// --homology-starts: each candidate start of a half-B gene, profiled from its own DNA as an upload's gene would be, searched against the
// local catalogue's residue layer with its own genome and species left out (tier 0), or its genus too (tier 1); the start whose best
// catalogue hit scores highest (or has the lowest E) is picked. One streamed pass over the table, each row scored in place by the
// queries whose length band touches its bucket.
async Task HomologyStartsAsync()
{
    const int genesPerGenome = 100, judgedTier = 1;
    const double coveredLog10E = -1;
    string[] tierNames = ["species removed", "genus removed"];
    var sets = StartSets();
    var training = sets.Where(s => genomes[s.Genome].Train).SelectMany(s => s.Candidates).ToArray();
    var region = Logistic.Fit(training.Select(c => c.Region).ToArray(), training.Select(c => c.IsTrue).ToArray());
    var test = sets.Where(s => !genomes[s.Genome].Train).GroupBy(s => s.Genome).SelectMany(g => g.Take(genesPerGenome)).ToList();
    var prodigalPick = await ProdigalPicksAsync(test);

    var taxa = new Dictionary<long, (long Source, string? Species, string? Genus)>();
    var sourceOf = new Dictionary<string, long>(StringComparer.Ordinal);
    await using (var command = dataSource.CreateCommand(
        "select r.id, r.source_id, r.tax_species, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id"))
    await using (var reader = await command.ExecuteReaderAsync())
        while (await reader.ReadAsync())
        {
            taxa[reader.GetInt64(0)] = (reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3));
            sourceOf[reader.GetString(4)] = reader.GetInt64(1);
        }
    var ownTaxon = test.Select(s => s.Genome).Distinct().ToDictionary(gi => gi, gi =>
    {
        long source = sourceOf[genomes[gi].Accession];
        var records = taxa.Values.Where(t => t.Source == source).ToList();
        return (Source: source, Species: records.Select(t => t.Species).FirstOrDefault(s => s is not null),
            Genus: records.Select(t => t.Genus).FirstOrDefault(g => g is not null));
    });

    var queries = new List<HomologyQuery>();
    for (int s = 0; s < test.Count; s++)
    {
        var (gi, _, candidates) = test[s];
        for (int k = 0; k < candidates.Count; k++)
        {
            var cds = candidates[k].Cds;
            string code = genomes[gi].CodeOf[cds.Record];
            string gene = cds.GeneOf(genomes[gi].Records[cds.Record]);
            var axes = ZCurveResidueProfile.FeaturesFromGene(gene, code);
            int residues = ZCurveGeneProfile.Translate(gene, code).Length;
            var query = new ProteinQuery(axes, residues, null,
                code == ZCurveGeneProfile.mycoplasmaCode ? ProteinQuery.MycoplasmaCode : ProteinQuery.StandardCode, GeneLayer.Residue);
            queries.Add(new HomologyQuery(s, k, residues, ZCurveResidueProfile.QueryFromFeatures(axes), ProteinSearch.CandidateRule(query),
                GeneProfiles.BucketsFor(residues, ProteinSearch.LengthBand), ownTaxon[gi]));
        }
    }
    var byBucket = queries.SelectMany((q, i) => q.Buckets.Select(b => (Bucket: b, Query: i))).GroupBy(p => p.Bucket)
        .ToDictionary(g => g.Key, g => g.Select(p => p.Query).ToArray());
    Console.WriteLine($"\n{test.Count:N0} half-B genes (up to {genesPerGenome} per genome), {queries.Count:N0} candidate starts as queries, {byBucket.Count} buckets");

    var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
    var watch = Stopwatch.StartNew();
    var workers = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(() =>
    {
        var best = new double[queries.Count, tierNames.Length];
        var scored = new long[queries.Count, tierNames.Length];
        for (int q = 0; q < queries.Count; q++) for (int t = 0; t < tierNames.Length; t++) best[q, t] = double.NegativeInfinity;
        var genes = Array.Empty<ZCurveGeneProfile.Gene>();
        int current = 0;
        bool genusKept = false;
        Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
        {
            scored[current, 0]++;
            if (score > best[current, 0]) best[current, 0] = score;
            if (!genusKept) return;
            scored[current, 1]++;
            if (score > best[current, 1]) best[current, 1] = score;
        };
        foreach (var (id, bucket, payload) in rows.GetConsumingEnumerable())
        {
            if (!byBucket.TryGetValue(bucket, out var inBucket)) continue;
            int geneCount = ZCurveGeneProfile.GeneCountOf(payload);
            if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
            var row = taxa[id];
            foreach (int q in inBucket)
            {
                var own = queries[q].Own;
                if (row.Source == own.Source || (own.Species is not null && row.Species == own.Species)) continue;
                current = q;
                genusKept = own.Genus is null || row.Genus != own.Genus;
                ZCurveResidueProfile.ScoreRow(payload, queries[q].Packed, genes, queries[q].Rule, keep);
            }
        }
        return (best, scored);
    })).ToArray();
    long read = 0;
    await using (var command = dataSource.CreateCommand(
        $"select sequence_id, bucket, payload from {GeneProfiles.TableOf(GeneLayer.Residue)} where bucket = any($1) and window_count > 0"))
    {
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(byBucket.Keys.Select(b => (short)b).ToArray());
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync())
        {
            rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)));
            if (++read % 200_000 == 0) Console.WriteLine($"  {read:N0} rows read, {watch.Elapsed.TotalMinutes:F1} min");
        }
    }
    rows.CompleteAdding();
    var perWorker = await Task.WhenAll(workers);
    Console.WriteLine($"Scoring pass: {read:N0} rows, {watch.Elapsed.TotalMinutes:F1} min");

    var nullModel = await ProteinScoreNull.LoadAsync(dataSource, GeneLayer.Residue)
        ?? throw new InvalidOperationException("No residue protein null is stored: run build-protein-null.");
    // Per tier and query: the best catalogue score and its log10 E (NaN when nothing was scored).
    var bestScore = new double[tierNames.Length][];
    var log10E = new double[tierNames.Length][];
    for (int t = 0; t < tierNames.Length; t++)
    {
        bestScore[t] = new double[queries.Count];
        log10E[t] = new double[queries.Count];
        for (int q = 0; q < queries.Count; q++)
        {
            double score = perWorker.Max(w => w.best[q, t]);
            long count = perWorker.Sum(w => w.scored[q, t]);
            bestScore[t][q] = score;
            log10E[t][q] = count == 0 || double.IsNegativeInfinity(score) ? double.NaN
                : nullModel.Assess(queries[q].Residues, score, count)?.Log10E ?? double.NaN;
        }
    }
    var firstQuery = new int[test.Count];
    for (int q = queries.Count - 1; q >= 0; q--) firstQuery[queries[q].Set] = q;

    if (homologyCsv is not null)
    {
        var lines = new List<string> { "Genome,Kind,Set,Candidate,IsTrue,IsProdigal,Residues,C," +
            string.Join(",", tierNames.Select((_, t) => $"Score{t},Log10E{t},Scored{t}")) };
        for (int s = 0; s < test.Count; s++)
            for (int k = 0; k < test[s].Candidates.Count; k++)
            {
                int q = firstQuery[s] + k;
                lines.Add(string.Join(",", genomes[test[s].Genome].Accession, genomes[test[s].Genome].Kind, s, k, test[s].Candidates[k].IsTrue ? 1 : 0,
                    prodigalPick[s] == k ? 1 : 0, queries[q].Residues, region.Score(test[s].Candidates[k].Region).ToString("F4", CultureInfo.InvariantCulture),
                    string.Join(",", Enumerable.Range(0, tierNames.Length).Select(t => string.Join(",", bestScore[t][q].ToString("F4", CultureInfo.InvariantCulture),
                        log10E[t][q].ToString("F3", CultureInfo.InvariantCulture), perWorker.Sum(w => w.scored[q, t]))))));
            }
        File.WriteAllLines(homologyCsv, lines);
        Console.WriteLine($"Every candidate's scores: {homologyCsv}");
    }

    var verdicts = new List<string>();
    for (int t = 0; t < tierNames.Length; t++)
    {
        var (scores, es) = (bestScore[t], log10E[t]);
        bool Right(int s, int k) => k >= 0 && test[s].Candidates[k].IsTrue;
        bool Covered(int s) => Enumerable.Range(0, test[s].Candidates.Count).Any(k => es[firstQuery[s] + k] <= coveredLog10E);
        int ByC(int s) => Enumerable.Range(0, test[s].Candidates.Count).MaxBy(k => region.Score(test[s].Candidates[k].Region));
        int ByScore(int s) => Enumerable.Range(0, test[s].Candidates.Count).MaxBy(k => scores[firstQuery[s] + k]);
        // The lowest E, ties (the floor) by the higher score; a start with nothing scored ranks last.
        int ByE(int s) => Enumerable.Range(0, test[s].Candidates.Count)
            .MaxBy(k => (double.IsNaN(es[firstQuery[s] + k]) ? double.NegativeInfinity : -es[firstQuery[s] + k], scores[firstQuery[s] + k]));
        int ByEElseC(int s) => Covered(s) ? ByE(s) : ByC(s);
        int ByProdigalElseE(int s) => Covered(s) ? ByE(s) : prodigalPick[s];
        (string Name, Func<int, int> Pick)[] pickers =
            [("longest ORF", _ => 0), ("C", ByC), ("H best score", ByScore), ("H lowest E", ByE), ("H E, else C", ByEElseC),
             ("Prodigal", s => prodigalPick[s]), ("H E, else Prod", ByProdigalElseE)];
        double ShareOf(IReadOnlyCollection<int> rows, Func<int, int> pick) => rows.Count(s => Right(s, pick(s))) / (double)Math.Max(1, rows.Count);

        Console.WriteLine($"\n== Start picking by catalogue homology, {tierNames[t]} (half B): PATRIC's start picked; covered: some start has a hit at E <= {Math.Pow(10, coveredLog10E):G2} ==");
        Console.WriteLine($"{"kind",-10} {"genes",-8} {"n",6} {"covered",8}{string.Concat(pickers.Select(p => $" {p.Name,15}"))}");
        foreach (var kind in test.Select(s => genomes[s.Genome].Kind).Distinct().Append("all"))
            foreach (bool coveredOnly in new[] { false, true })
            {
                var inKind = Enumerable.Range(0, test.Count).Where(s => kind == "all" || genomes[test[s].Genome].Kind == kind).ToList();
                double coverage = inKind.Count(Covered) / (double)Math.Max(1, inKind.Count);
                if (coveredOnly) inKind = inKind.Where(Covered).ToList();
                Console.WriteLine($"{kind,-10} {(coveredOnly ? "covered" : "all"),-8} {inKind.Count,6:N0} {coverage,8:P1}" +
                    string.Concat(pickers.Select(p => $" {ShareOf(inKind, p.Pick),15:P1}")));
            }
        var trueE = Enumerable.Range(0, test.Count).Select(s => es[firstQuery[s] + test[s].Candidates.FindIndex(c => c.IsTrue)]).Where(e => !double.IsNaN(e)).ToList();
        Console.WriteLine($"PATRIC's start, its best hit: median log10 E {Median(trueE):F1}; E <= {Math.Pow(10, coveredLog10E):G2} for {trueE.Count(e => e <= coveredLog10E) / (double)Math.Max(1, trueE.Count):P1}");

        if (t != judgedTier) continue;
        var viral = Enumerable.Range(0, test.Count).Where(s => genomes[test[s].Genome].Kind == "virus").ToList();
        var coveredViral = viral.Where(Covered).ToList();
        double coverageViral = coveredViral.Count / (double)Math.Max(1, viral.Count);
        double homologyCovered = ShareOf(coveredViral, ByE), prodigalCovered = ShareOf(coveredViral, s => prodigalPick[s]);
        double combined = ShareOf(viral, ByProdigalElseE), prodigalAll = ShareOf(viral, s => prodigalPick[s]);
        verdicts.Add($"covered viral genes ({coveredViral.Count}): homology {homologyCovered:P1} vs Prodigal {prodigalCovered:P1} " +
            $"(rule >= 90% and >= Prodigal + 3): {(homologyCovered >= 0.90 && homologyCovered - prodigalCovered >= 0.03 ? "pass" : "fail")}");
        verdicts.Add($"combined route on viral genes ({viral.Count}): {combined:P1} vs Prodigal {prodigalAll:P1}, coverage {coverageViral:P1} " +
            $"(rule >= 90%, >= Prodigal + 5, coverage >= 50%): {(combined >= 0.90 && combined - prodigalAll >= 0.05 && coverageViral >= 0.50 ? "pass" : "fail")}");
    }
    Console.WriteLine($"\nRules ({tierNames[judgedTier]}):");
    foreach (var verdict in verdicts) Console.WriteLine($"  {verdict}");
}

// Prodigal's candidate per gene: the one with Prodigal's start on PATRIC's stop, or -1 when Prodigal has no gene there.
async Task<int[]> ProdigalPicksAsync(IReadOnlyList<(int Genome, Cds Truth, List<StartCandidate> Candidates)> rows)
{
    Console.WriteLine("\nRunning Prodigal on the test genomes ...");
    var byStop = new Dictionary<int, Dictionary<(string Record, bool Reverse, int Stop), Cds>>();
    foreach (int gi in rows.Select(s => s.Genome).Distinct())
        byStop[gi] = (await ProdigalAsync(genomes[gi])).GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First());
    return rows.Select(s => byStop[s.Genome].TryGetValue(s.Truth.StopKey, out var p)
        ? s.Candidates.FindIndex(c => c.Cds.Start == p.Start && c.Cds.End == p.End) : -1).ToArray();
}

// --start-signals: the ribosome's own clues at each candidate start (Shine-Dalgarno pairing, spacer, folding) on top of C, pooled,
// per genome and, for phages, learned from the host genus.
async Task StartSignalCheckAsync()
{
    var sets = StartSets();
    var test = sets.Where(s => !genomes[s.Genome].Train).ToList();
    var train = sets.Where(s => genomes[s.Genome].Train).ToList();

    // Phage hosts: the first word of BV-BRC's host_name, when the catalogue stores BV-BRC bacteria or archaea of that genus.
    var hostOf = new Dictionary<int, string>();
    foreach (int gi in test.Select(s => s.Genome).Distinct().Where(gi => genomes[gi].Kind == "virus"))
    {
        await using var command = dataSource.CreateCommand("select r.annotations->'bvbrc'->>'host_name' from sequence_record r join sequence_source s on s.id = r.source_id " +
            "where s.accession = $1 and r.annotations->'bvbrc'->>'host_name' is not null limit 1");
        command.Parameters.AddWithValue(genomes[gi].Accession);
        if (await command.ExecuteScalarAsync() is string name && name.Split(' ', StringSplitOptions.RemoveEmptyEntries) is [var genus, ..]
            && genus.Length > 2 && char.IsUpper(genus[0]))
            hostOf[gi] = genus;
    }
    var hostSets = new Dictionary<string, List<(int Genome, Cds Truth, List<StartCandidate> Candidates)>>();
    var hostGenomes = new List<Genome>();
    foreach (var genus in hostOf.Values.Distinct())
    {
        var picked = new List<(string Accession, string Kind, Dictionary<string, string> CodeOf)>();
        await using (var command = dataSource.CreateCommand(
            "select s.accession, min(r.kind), array_agg(r.record_id), array_agg(coalesce(r.tax_order, '')) from sequence_source s " +
            "join sequence_record r on r.source_id = s.id where s.provider = 'BV-BRC' and s.owner_id is null and r.kind in ('bacterium', 'archaeon') " +
            "and r.tax_genus = $1 group by s.id, s.accession order by md5(s.accession || $2) limit 2"))
        {
            command.Parameters.AddWithValue(genus);
            command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync())
                picked.Add((reader.GetString(0), reader.GetString(1), reader.GetFieldValue<string[]>(2).Zip(reader.GetFieldValue<string[]>(3)).ToDictionary(p => p.First,
                    p => mycoplasmaOrders.Contains(p.Second) ? ZCurveGeneProfile.mycoplasmaCode : ZCurveGeneProfile.standardCode, StringComparer.Ordinal)));
        }
        var rows = new List<(int Genome, Cds Truth, List<StartCandidate> Candidates)>();
        foreach (var (accession, kind, codeOf) in picked)
        {
            if (await LoadGenomeAsync(accession, kind, codeOf, "", train: true) is not { } host || host.Truth.Count < 200) continue;
            hostGenomes.Add(host);
            var pick = new Random(seed + 2);
            foreach (var t in host.Truth.OrderBy(_ => pick.Next()).Take(startGenesPerGenome))
                rows.Add((-hostGenomes.Count, t, CandidatesOf(t, host.Records[t.Record], host.CodeOf[t.Record], t)));
        }
        if (rows.Count > 0) hostSets[genus] = rows;
        Console.WriteLine($"  host {genus}: {picked.Count} genomes in the catalogue, {rows.Count:N0} genes for the host model");
    }

    var everyCandidate = sets.Concat(hostSets.Values.SelectMany(r => r)).SelectMany(s => s.Candidates).ToList();
    var folds = await FoldAsync(everyCandidate.SelectMany(c => new[] { FoldWindow(c, 30), FoldWindow(c, 15) }));
    var signals = new Dictionary<StartCandidate, double[]>(ReferenceEqualityComparer.Instance);
    foreach (var c in everyCandidate) signals[c] = [.. ShineDalgarno(c.Context, c.At), folds[FoldWindow(c, 30)], folds[FoldWindow(c, 15)]];

    // What the signals look like at PATRIC's starts and at the other candidates.
    Console.WriteLine("\n== The ribosome's clues at PATRIC's start and at the other candidates (all genomes) ==");
    Console.WriteLine($"{"kind",-10} {"starts",7} {"ATG",6} {"GTG",6} {"TTG",6}   {"SD dG, spacer 5-10: true / others",-34} {"dG<=-5 true/others",-20} {"fold +-30 true/others",-22}");
    foreach (var kind in sets.Select(s => genomes[s.Genome].Kind).Distinct())
    {
        var inKind = sets.Where(s => genomes[s.Genome].Kind == kind).SelectMany(s => s.Candidates).ToList();
        var truths = inKind.Where(c => c.IsTrue).ToList();
        var others = inKind.Where(c => !c.IsTrue).ToList();
        double Codon(string codon) => truths.Count(c => c.Context.Substring(c.At, 3) == codon) / (double)Math.Max(1, truths.Count);
        double Strong(List<StartCandidate> list) => list.Count(c => signals[c][1] <= -5) / (double)Math.Max(1, list.Count);
        Console.WriteLine($"{kind,-10} {truths.Count,7:N0} {Codon("ATG"),6:P0} {Codon("GTG"),6:P0} {Codon("TTG"),6:P0}   " +
            $"{$"{Median(truths.Select(c => signals[c][1])):F1} / {Median(others.Select(c => signals[c][1])):F1}",-34} " +
            $"{$"{Strong(truths):P0} / {Strong(others):P0}",-20} {$"{Median(truths.Select(c => signals[c][5])):F1} / {Median(others.Select(c => signals[c][5])):F1}",-22}");
    }

    (string Name, Func<StartCandidate, double[]> Features)[] featureSets =
    [
        ("C", c => c.Region),
        ("C+SD", c => [.. c.Region, .. signals[c][..5]]),
        ("C+SD+fold", c => [.. c.Region, .. signals[c]]),
    ];
    Logistic FitOn(IEnumerable<(int Genome, Cds Truth, List<StartCandidate> Candidates)> rows, Func<StartCandidate, double[]> features)
    {
        var x = rows.SelectMany(s => s.Candidates).ToArray();
        return Logistic.Fit(x.Select(features).ToArray(), x.Select(c => c.IsTrue).ToArray());
    }
    static int PickWith(List<StartCandidate> candidates, Logistic model, Func<StartCandidate, double[]> features) =>
        Enumerable.Range(0, candidates.Count).MaxBy(k => model.Score(features(candidates[k])));

    var picks = new Dictionary<string, int[]>();
    foreach (var (name, features) in featureSets)
    {
        var model = FitOn(train, features);
        picks[name] = test.Select(s => PickWith(s.Candidates, model, features)).ToArray();
    }
    // Per genome: each half-B genome's genes split by parity, fitted on one part and tested on the other (a ceiling; it needs PATRIC's starts).
    var own = new int[test.Count];
    Array.Fill(own, -2);
    var full = featureSets[2].Features;
    foreach (var genome in Enumerable.Range(0, test.Count).GroupBy(s => test[s].Genome).Where(g => g.Count() >= 20))
    {
        var rows = genome.ToList();
        for (int part = 0; part < 2; part++)
        {
            var model = FitOn(rows.Where((_, n) => n % 2 != part).Select(s => test[s]), full);
            foreach (var s in rows.Where((_, n) => n % 2 == part)) own[s] = PickWith(test[s].Candidates, model, full);
        }
    }
    picks["per genome"] = own;
    var hostPick = new int[test.Count];
    Array.Fill(hostPick, -2);
    foreach (var (genus, rows) in hostSets)
    {
        var model = FitOn(rows, full);
        for (int s = 0; s < test.Count; s++)
            if (hostOf.GetValueOrDefault(test[s].Genome) == genus) hostPick[s] = PickWith(test[s].Candidates, model, full);
    }
    picks["host model"] = hostPick;
    picks["Prodigal"] = await ProdigalPicksAsync(test);

    // -2: the arm doesn't apply to the gene (genome too small to split, or no host model); -1: Prodigal has no gene on the stop.
    double ShareOf(IReadOnlyCollection<int> rows, int[] pick) => rows.Count(s => pick[s] >= 0 && test[s].Candidates[pick[s]].IsTrue) / (double)Math.Max(1, rows.Count);
    Console.WriteLine("\n== Start picking with the ribosome's clues (half B): PATRIC's start picked ==");
    Console.WriteLine($"{"kind",-10} {"genes",-26} {"n",6}{string.Concat(picks.Keys.Select(k => $" {k,11}"))}");
    void Row(string kind, string label, List<int> rows) =>
        Console.WriteLine($"{kind,-10} {label,-26} {rows.Count,6:N0}{string.Concat(picks.Values.Select(p => rows.All(s => p[s] != -2) ? $" {ShareOf(rows, p),11:P1}" : $" {"-",11}"))}");
    foreach (var kind in test.Select(s => genomes[s.Genome].Kind).Distinct().Append("all"))
        Row(kind, "all", Enumerable.Range(0, test.Count).Where(s => kind == "all" || genomes[test[s].Genome].Kind == kind).ToList());
    var splittable = Enumerable.Range(0, test.Count).Where(s => own[s] != -2).ToList();
    foreach (var kind in test.Select(s => genomes[s.Genome].Kind).Distinct())
        Row(kind, "genomes of >= 20 genes", splittable.Where(s => genomes[test[s].Genome].Kind == kind).ToList());
    var withHost = Enumerable.Range(0, test.Count).Where(s => hostPick[s] != -2).ToList();
    Row("virus", $"phages with a host model ({withHost.Select(s => test[s].Genome).Distinct().Count()})", withHost);
    Console.WriteLine("  (-: the arm doesn't apply to every gene of the row)");

    var viral = Enumerable.Range(0, test.Count).Where(s => genomes[test[s].Genome].Kind == "virus").ToList();
    double pooled = ShareOf(viral, picks["C+SD+fold"]), hosted = withHost.Count == 0 ? double.NaN : ShareOf(withHost, hostPick);
    Console.WriteLine($"\nRule: the best deployable arm on viral starts: pooled C+SD+fold {pooled:P1} (all {viral.Count} viral genes), " +
        $"host model {hosted:P1} ({withHost.Count} genes of phages with a host model); " +
        (Math.Max(pooled, double.IsNaN(hosted) ? 0 : hosted) >= 0.85 ? "at least 85%: worth a card." : "under 85%: the route is dropped."));
}

// --start-model: the coding branch (the genome's own coding model between candidate starts) and the binding branch (the ribosome's
// grip, RBS-Calculator style), on half B and on starts confirmed in the lab.
async Task StartModelCheckAsync()
{
    const string tail = "ACCUCCUUA";   // 16S rRNA 3' end, 5' -> 3'
    const int bindingFlank = 35, footprint = 16, downstreamCodons = 20, upstreamCodons = 12;
    var sets = StartSets();
    var train = sets.Where(s => genomes[s.Genome].Train).ToList();
    var test = sets.Where(s => !genomes[s.Genome].Train).ToList();
    var verified = await LoadVerifiedAsync();
    var confirmed = new List<(int Genome, Cds Truth, List<StartCandidate> Candidates)>();
    foreach (int gi in verified)
        foreach (var t in genomes[gi].Truth)
            confirmed.Add((gi, t, CandidatesOf(t, genomes[gi].Records[t.Record], genomes[gi].CodeOf[t.Record], t)));
    Console.WriteLine($"{confirmed.Count:N0} confirmed genes, {confirmed.Sum(s => s.Candidates.Count):N0} candidate starts");

    var watch = Stopwatch.StartNew();
    var models = new ConcurrentDictionary<int, (double[] Hexamer, double[] Codon)>();
    Parallel.ForEach(sets.Concat(confirmed).Select(s => s.Genome).Distinct(), gi => models[gi] = CodingModelOf(genomes[gi]));
    var coding = new Dictionary<StartCandidate, double[]>(ReferenceEqualityComparer.Instance);
    foreach (var (gi, _, candidates) in sets.Concat(confirmed))
    {
        var (hexamer, codon) = models[gi];
        var record = genomes[gi].Records[candidates[0].Cds.Record];
        int lastLength = candidates[^1].Cds.End - candidates[^1].Cds.Start;
        foreach (var c in candidates)
        {
            string gene = c.Cds.GeneOf(record);
            int extension = (gene.Length - lastLength) / 3;
            double sumHexamer = 0, sumCodon = 0;
            for (int j = 1; j <= extension; j++)
            {
                sumHexamer += HexamerScore(hexamer, gene, 3 * j);
                sumCodon += CodonScore(codon, gene, 3 * j);
            }
            double down = 0, up = 0;
            int downCount = 0, upCount = 0;
            for (int j = 1; j <= downstreamCodons && 3 * j + 6 <= gene.Length; j++, downCount++) down += HexamerScore(hexamer, gene, 3 * j);
            for (int m = 2; m <= upstreamCodons + 1 && c.At - 3 * m >= 0; m++, upCount++) up += HexamerScore(hexamer, c.Context, c.At - 3 * m);
            coding[c] = [sumHexamer / 10, sumCodon / 10, downCount == 0 ? 0 : down / downCount, upCount == 0 ? 0 : up / upCount];
        }
    }
    Console.WriteLine($"Coding models of {models.Count} genomes and features of {coding.Count:N0} candidates: {watch.Elapsed.TotalMinutes:F1} min");

    var everyCandidate = sets.Concat(confirmed).SelectMany(s => s.Candidates).ToList();
    // Initial state: the +-35 nt folded. Final state: the tail paired upstream of the start (the upstream part cofolded with it), the
    // ribosome's footprint (the start codon and 13 nt after it) held open, and the rest downstream folded on its own.
    string Upstream(StartCandidate c) => c.Context[Math.Max(0, c.At - bindingFlank)..c.At];
    string Downstream(StartCandidate c) => c.At + footprint >= c.Context.Length ? "" : c.Context[(c.At + footprint)..Math.Min(c.Context.Length, c.At + bindingFlank)];
    var folds = await FoldAsync(everyCandidate.SelectMany(c => new[] { FoldWindow(c, 30), FoldWindow(c, 15), FoldWindow(c, bindingFlank), Downstream(c) })
        .Where(w => w.Length > 0));
    var cofolds = await ViennaAsync("RNAcofold", everyCandidate.Select(c => Upstream(c) + "&" + tail).Distinct());
    var signals = new Dictionary<StartCandidate, double[]>(ReferenceEqualityComparer.Instance);
    var binding = new Dictionary<StartCandidate, double[]>(ReferenceEqualityComparer.Instance);
    foreach (var c in everyCandidate)
    {
        signals[c] = [.. ShineDalgarno(c.Context, c.At), folds[FoldWindow(c, 30)], folds[FoldWindow(c, 15)]];
        string upstream = Upstream(c), downstream = Downstream(c);
        var (structure, complex) = cofolds[upstream + "&" + tail];
        int spacer = SpacerOf(structure, upstream.Length, upstream.Length);
        double bind = complex + (downstream.Length > 0 ? folds[downstream] : 0) - folds[FoldWindow(c, bindingFlank)];
        double startEnergy = c.Context.Substring(c.At, 3) switch { "ATG" => -1.194, "GTG" => -0.0748, "TTG" => -0.0435, _ => 0 };
        double spacing = spacer < 0 ? 0 : spacer > 5 ? 0.048 * (spacer - 5) * (spacer - 5) + 0.24 * (spacer - 5)
            : 12.2 / Math.Pow(1 + Math.Exp(2.5 * (spacer - 3)), 3);
        binding[c] = [bind, spacing, bind + startEnergy + spacing];
    }

    (string Name, Func<StartCandidate, double[]> Features)[] fitted =
    [
        ("C", c => c.Region),
        ("C+SD+fold", c => [.. c.Region, .. signals[c]]),
        ("C+SD+fold+coding", c => [.. c.Region, .. signals[c], .. coding[c]]),
        ("C+SD+fold+binding", c => [.. c.Region, .. signals[c], .. binding[c]]),
        ("all", c => [.. c.Region, .. signals[c], .. coding[c], .. binding[c]]),
    ];
    var arms = new List<(string Name, Func<List<StartCandidate>, int> Pick)> { ("longest ORF", _ => 0) };
    foreach (var (name, features) in fitted)
    {
        var x = train.SelectMany(s => s.Candidates).ToArray();
        var model = Logistic.Fit(x.Select(features).ToArray(), x.Select(c => c.IsTrue).ToArray());
        arms.Add((name, candidates => Enumerable.Range(0, candidates.Count).MaxBy(k => model.Score(features(candidates[k])))));
    }
    arms.Add(("coding alone", candidates => Enumerable.Range(0, candidates.Count).MaxBy(k => coding[candidates[k]][0])));
    arms.Add(("binding alone", candidates => Enumerable.Range(0, candidates.Count).MinBy(k => binding[candidates[k]][2])));

    var judged = test.Concat(confirmed).ToList();
    var picks = arms.ToDictionary(a => a.Name, a => judged.Select(s => a.Pick(s.Candidates)).ToArray());
    picks["Prodigal"] = await ProdigalPicksAsync(judged);
    var ncbi = await NcbiPicksAsync(judged, verified);
    picks["NCBI"] = ncbi;

    // -2: the arm doesn't apply (NCBI's annotation exists only for the confirmed genomes); -1: Prodigal or NCBI has no gene on the stop.
    double ShareOf(IReadOnlyCollection<int> rows, string arm) =>
        rows.Count(s => picks[arm][s] >= 0 && judged[s].Candidates[picks[arm][s]].IsTrue) / (double)Math.Max(1, rows.Count);
    void Table(string title, IEnumerable<(string Label, List<int> Rows)> groups)
    {
        Console.WriteLine($"\n== {title} ==");
        Console.WriteLine($"{"genes",-30} {"n",6}{string.Concat(picks.Keys.Select(k => $" {k,10}"))}");
        foreach (var (label, rows) in groups)
            Console.WriteLine($"{label,-30} {rows.Count,6:N0}{string.Concat(picks.Keys.Select(k => rows.All(s => picks[k][s] != -2) ? $" {ShareOf(rows, k),10:P1}" : $" {"-",10}"))}");
    }
    var halfB = Enumerable.Range(0, test.Count).ToList();
    Table("Start picking, half B: PATRIC's start picked", halfB.GroupBy(s => genomes[judged[s].Genome].Kind)
        .Select(g => (g.Key, g.ToList())).Append(("all", halfB)));
    var lab = Enumerable.Range(test.Count, confirmed.Count).ToList();
    Table("Start picking on starts confirmed by N-terminal sequencing", lab.GroupBy(s => judged[s].Genome)
        .Select(g => ($"{genomes[g.Key].Accession} ({genomes[g.Key].Kind[..4]})", g.ToList())).Append(("all", lab)));
    Console.WriteLine("  (-: the arm doesn't apply to every gene of the row; candidates per confirmed gene: median " +
        $"{Median(confirmed.Select(s => (double)s.Candidates.Count)):F0})");

    var viral = halfB.Where(s => genomes[judged[s].Genome].Kind == "virus").ToList();
    var ecoli = lab.Where(s => genomes[judged[s].Genome].Accession.StartsWith("Escherichia", StringComparison.Ordinal)).ToList();
    Console.WriteLine("\nRules (judged on the fitted arm of each branch):");
    foreach (var arm in new[] { "C+SD+fold+coding", "C+SD+fold+binding" })
    {
        double v = ShareOf(viral, arm), vBase = ShareOf(viral, "C+SD+fold");
        double e = ShareOf(ecoli, arm), eBase = ShareOf(ecoli, "C+SD+fold"), eProdigal = ShareOf(ecoli, "Prodigal");
        bool first = v >= 0.85 && v - vBase >= 0.03, second = e - eBase >= 0.03 && e >= eProdigal - 0.03;
        Console.WriteLine($"  {arm}: (1) viral {v:P1} vs C+SD+fold {vBase:P1} (>= 85% and +3): {(first ? "pass" : "fail")}; " +
            $"(2) E. coli confirmed {e:P1} vs C+SD+fold {eBase:P1} (+3) and Prodigal {eProdigal:P1} (-3): {(second ? "pass" : "fail")}");
    }
}

// The StartLink authors' starts confirmed by N-terminal protein sequencing, with the genome sequence their coordinates refer to; only
// genes whose start is ATG, GTG or TTG, of >= 50 aa with no internal stop, count. Returns the genomes' places in `genomes`.
async Task<List<int>> LoadVerifiedAsync()
{
    const string repository = "https://raw.githubusercontent.com/gatech-genemark/StartLink-exp/HEAD/data/verified/";
    (string Folder, string Kind)[] folders =
    [
        ("Escherichia_coli_K_12_substr__MG1655_uid57779", "bacterium"), ("Mycobacterium_tuberculosis_H37Rv_uid57777", "bacterium"),
        ("Roseobacter_denitrificans_Och114", "bacterium"), ("Halobacterium_salinarum_R1_uid61571", "archaeon"),
        ("Natronomonas_pharaonis_DSM_2160_uid58435", "archaeon"),
    ];
    var added = new List<int>();
    foreach (var (folder, kind) in folders)
    {
        var sequences = new Dictionary<string, string>(StringComparer.Ordinal);
        using (var response = await SendAsync(repository + folder + "/sequence.fasta", "text/plain"))
        using (var reader = new StreamReader(await response.Content.ReadAsStreamAsync()))
            foreach (var (id, _, sequence) in FastaReader.ReadRecordStreams(reader))
                sequences[id] = sequence.ReadToEnd().ToUpperInvariant();
        string gff;
        using (var response = await SendAsync(repository + folder + "/verified.gff", "text/plain"))
            gff = await response.Content.ReadAsStringAsync();
        var records = new Dictionary<string, string>(StringComparer.Ordinal);
        var truth = new List<Cds>();
        int rows = 0;
        foreach (var line in gff.Split('\n'))
        {
            var fields = line.TrimEnd('\r').Split('\t');
            if (line.StartsWith('#') || fields.Length < 9 || fields[2] != "CDS") continue;
            rows++;
            if (!records.ContainsKey(fields[0]) && RecordFor(sequences, fields[0]) is { } found) records[fields[0]] = found;
            if (!records.TryGetValue(fields[0], out var record)) continue;
            var cds = new Cds(fields[0], int.Parse(fields[3], CultureInfo.InvariantCulture) - 1, int.Parse(fields[4], CultureInfo.InvariantCulture), fields[6] == "-");
            if (cds.Start < 0 || cds.End > record.Length || (cds.End - cds.Start) % 3 != 0) continue;
            string gene = cds.GeneOf(record);
            var protein = ZCurveGeneProfile.Translate(gene, ZCurveGeneProfile.standardCode);
            if (CodonTable.IsStart(gene, 0) && CodonTable.IsStop(gene, gene.Length - 3) && protein.Length >= ZCurveGeneProfile.MinResidues && !protein.Contains('*'))
                truth.Add(cds);
        }
        truth = truth.DistinctBy(c => c.StopKey).ToList();
        if (truth.Count == 0) throw new InvalidOperationException($"No confirmed gene of {folder} fits its sequence: read the GFF and the FASTA headers.");
        long bases = records.Values.Sum(r => (long)r.Length);
        double gc = records.Values.Sum(r => r.Count(b => b is 'G' or 'C')) / (double)Math.Max(1, bases);
        genomes.Add(new Genome(folder, kind, records, records.Keys.ToDictionary(k => k, _ => ZCurveGeneProfile.standardCode, StringComparer.Ordinal),
            false, gc, bases, truth, "confirmed"));
        added.Add(genomes.Count - 1);
        Console.WriteLine($"  confirmed {folder}: {truth.Count} of {rows} genes fit its sequence ({bases:N0} bp in {records.Count} records)");
    }
    return added;

    // A GFF names NC_000913 where the FASTA may say NC_000913.3: match the name, or the name with a version.
    static string? RecordFor(Dictionary<string, string> sequences, string name) =>
        sequences.TryGetValue(name, out var exact) ? exact
        : sequences.FirstOrDefault(p => p.Key.StartsWith(name + ".", StringComparison.Ordinal) || name.StartsWith(p.Key + ".", StringComparison.Ordinal)).Value;
}

// NCBI's start on the confirmed gene's stop (the ncbi.gff beside each verified.gff); -2 for genes outside the confirmed genomes.
async Task<int[]> NcbiPicksAsync(List<(int Genome, Cds Truth, List<StartCandidate> Candidates)> rows, List<int> verified)
{
    const string repository = "https://raw.githubusercontent.com/gatech-genemark/StartLink-exp/HEAD/data/verified/";
    var byStop = new Dictionary<(string Record, bool Reverse, int Stop), Cds>();
    foreach (int gi in verified)
    {
        using var response = await SendAsync(repository + genomes[gi].Accession + "/ncbi.gff", "text/plain");
        foreach (var line in (await response.Content.ReadAsStringAsync()).Split('\n'))
        {
            var fields = line.TrimEnd('\r').Split('\t');
            if (line.StartsWith('#') || fields.Length < 9 || fields[2] != "CDS" || !genomes[gi].Records.ContainsKey(fields[0])) continue;
            var cds = new Cds(fields[0], int.Parse(fields[3], CultureInfo.InvariantCulture) - 1, int.Parse(fields[4], CultureInfo.InvariantCulture), fields[6] == "-");
            byStop.TryAdd(cds.StopKey, cds);
        }
    }
    return rows.Select(s => !verified.Contains(s.Genome) ? -2 : byStop.TryGetValue(s.Truth.StopKey, out var n)
        ? s.Candidates.FindIndex(c => c.Cds.Start == n.Start && c.Cds.End == n.End) : -1).ToArray();
}

// The genome's own coding model, learned without annotation: ln of each in-frame hexamer's (and codon's) share in its long ORFs, from
// codon 30 to the stop, over its share among all hexamers (codons) of both strands; add-one counts.
static (double[] Hexamer, double[] Codon) CodingModelOf(Genome genome)
{
    const int skipCodons = 30;
    int minCodons = genome.Bases >= 200_000 ? 300 : 100;
    var codingHexamers = new double[4096];
    var allHexamers = new double[4096];
    var codingCodons = new double[64];
    var allCodons = new double[64];
    foreach (var (id, record) in genome.Records)
        foreach (bool reverse in new[] { false, true })
        {
            var strand = reverse ? ZCurveGeneProfile.CodingSequence(record, 0, record.Length, true) : record;
            for (int i = 0; i + 6 <= strand.Length; i++)
            {
                if (KmerIndex(strand, i, 6) is int h and >= 0) allHexamers[h]++;
                if (KmerIndex(strand, i, 3) is int c and >= 0) allCodons[c]++;
            }
            for (int frame = 0; frame < 3; frame++)
            {
                int open = -1;
                for (int i = frame; i + 3 <= strand.Length; i += 3)
                {
                    if (CodonTable.IsStop(strand, i, genome.CodeOf[id]))
                    {
                        if (open >= 0 && (i - open) / 3 >= minCodons)
                            for (int k = open + 3 * skipCodons; k + 3 <= i; k += 3)
                            {
                                if (KmerIndex(strand, k, 3) is int c and >= 0) codingCodons[c]++;
                                if (k + 6 <= i && KmerIndex(strand, k, 6) is int h and >= 0) codingHexamers[h]++;
                            }
                        open = -1;
                    }
                    else if (open < 0 && CodonTable.IsStart(strand, i)) open = i;
                }
            }
        }
    return (LogOdds(codingHexamers, allHexamers), LogOdds(codingCodons, allCodons));

    static double[] LogOdds(double[] coding, double[] all)
    {
        double codingTotal = coding.Sum() + coding.Length, allTotal = all.Sum() + all.Length;
        return coding.Select((c, k) => Math.Log((c + 1) / codingTotal) - Math.Log((all[k] + 1) / allTotal)).ToArray();
    }
}

static int KmerIndex(string sequence, int i, int k)
{
    int index = 0;
    for (int j = 0; j < k; j++)
    {
        int b = sequence[i + j] switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => -1 };
        if (b < 0) return -1;
        index = 4 * index + b;
    }
    return index;
}

static double HexamerScore(double[] model, string sequence, int i) =>
    i >= 0 && i + 6 <= sequence.Length && KmerIndex(sequence, i, 6) is int h and >= 0 ? model[h] : 0;

static double CodonScore(double[] model, string sequence, int i) =>
    i >= 0 && i + 3 <= sequence.Length && KmerIndex(sequence, i, 3) is int c and >= 0 ? model[c] : 0;

// Nucleotides between the 3'-most mRNA base (before the start) paired with the rRNA tail and the start codon; -1 when none pairs.
static int SpacerOf(string structure, int mrnaLength, int startAt)
{
    string flat = structure.Replace("&", "");
    var open = new Stack<int>();
    int last = -1;
    for (int i = 0; i < flat.Length; i++)
    {
        if (flat[i] == '(') open.Push(i);
        else if (flat[i] == ')' && open.Count > 0)
        {
            int j = open.Pop();
            if (j < mrnaLength && j < startAt && i >= mrnaLength) last = Math.Max(last, j);
        }
    }
    return last < 0 ? -1 : startAt - last - 1;
}

// --unified-starts: one start model for every kind. Each genome learns it from its own long ORFs, with no annotation; two components
// stand for the two ways a ribosome arrives (pairing with an SD, or landing at a 5' end and scanning), and the choosing part is shared.
async Task UnifiedStartsAsync()
{
    const int trainingOrfsPerGenome = 1000, trainingOrfTarget = 300, emSteps = 8, components = 2;
    string[] rnaFamilies =
    [
        "Picornaviridae", "Flaviviridae", "Paramyxoviridae", "Phenuiviridae", "Nairoviridae", "Peribunyaviridae", "Togaviridae",
        "Coronaviridae", "Rhabdoviridae", "Spinareoviridae", "Orthomyxoviridae", "Caliciviridae", "Dicistroviridae", "Tombusviridae",
        "Potyviridae", "Bromoviridae", "Virgaviridae", "Secoviridae", "Solemoviridae", "Astroviridae",
    ];
    var verified = await LoadVerifiedAsync();
    var eukaryotic = await LoadEukaryoticVirusesAsync(rnaFamilies, 20);
    var codingModels = new ConcurrentDictionary<int, (double[] Hexamer, double[] Codon)>();
    var studied = Enumerable.Range(0, genomes.Count).Where(gi => !genomes[gi].Train || verified.Contains(gi) || eukaryotic.Contains(gi)).ToList();
    var watch = Stopwatch.StartNew();
    Parallel.ForEach(studied, gi => codingModels[gi] = CodingModelOf(genomes[gi]));
    Console.WriteLine($"\nCoding models of {studied.Count} genomes: {watch.Elapsed.TotalMinutes:F1} min");

    // The genes each genome is judged on, and the long ORFs it trains itself on, with no annotation.
    var judged = new List<(int Genome, Cds Truth, List<Site> Sites)>();
    var training = new Dictionary<int, List<List<Site>>>();
    foreach (int gi in studied)
    {
        var genome = genomes[gi];
        var hexamer = codingModels[gi].Hexamer;
        var pick = new Random(seed + 1);
        foreach (var t in genome.Truth.OrderBy(_ => pick.Next()).Take(startGenesPerGenome))
            judged.Add((gi, t, SitesOf(genome, t, t, codingModels[gi])));
        var orfs = LongOrfsOf(genome, hexamer).OrderBy(_ => pick.Next()).Take(trainingOrfsPerGenome).ToList();
        training[gi] = orfs.Select(o => SitesOf(genome, o, null, codingModels[gi])).Where(s => s.Count > 0).ToList();
    }
    judged = judged.Where(s => s.Sites.Count > 0 && s.Sites.Any(c => c.IsTrue)).ToList();
    var everySite = judged.SelectMany(s => s.Sites).Concat(training.Values.SelectMany(g => g.SelectMany(s => s))).ToList();
    Console.WriteLine($"{judged.Count:N0} judged genes and {training.Values.Sum(g => g.Count):N0} training ORFs: {everySite.Count:N0} start sites");

    var folds = await FoldAsync(everySite.Select(s => SiteWindow(s, 30)));
    var baseFeatures = new Dictionary<Site, int[]>(ReferenceEqualityComparer.Instance);
    foreach (var site in everySite) baseFeatures[site] = StartFeatures.Of(site, ShineDalgarno(site.Context, site.At), folds[SiteWindow(site, 30)]);
    var sitesByGenome = studied.ToDictionary(gi => gi, _ => new List<Site>());
    foreach (var (gi, _, sites) in judged) sitesByGenome[gi].AddRange(sites);
    foreach (var (gi, sets) in training) sitesByGenome[gi].AddRange(sets.SelectMany(s => s));

    string GroupOf(int gi) => eukaryotic.Contains(gi) ? "eukaryotic virus" : genomes[gi].Kind;
    static double CodingOf(Site site, StartScoring scoring) => scoring.CodonsOnce ? site.Coding : site.CodingTwice;
    static int PickWith(UnifiedStartModel model, List<Site> sites, Dictionary<Site, int[]> features) =>
        Enumerable.Range(0, sites.Count).MaxBy(k => CodingOf(sites[k], model.Scoring) + model.Score(features[sites[k]]));

    UnifiedStartModel SelfTrain(List<List<Site>> sets, GroupPrior? prior, Dictionary<Site, int[]> features, int[] cardinalities, StartScoring scoring)
    {
        var model = new UnifiedStartModel(components, cardinalities, scoring);
        var responsibility = new double[sets.Count][];
        var picks = new int[sets.Count];
        for (int s = 0; s < sets.Count; s++)
        {
            picks[s] = Enumerable.Range(0, sets[s].Count).MaxBy(k => CodingOf(sets[s][k], scoring));
            // The SD component starts with the genes that have a strong duplex at the right spacing; the other component takes the rest.
            bool led = features[sets[s][picks[s]]][StartFeatures.ShineDalgarnoFeature] >= 3;
            responsibility[s] = [led ? 0.9 : 0.1, led ? 0.1 : 0.9];
        }
        for (int step = 0; step < emSteps; step++)
        {
            model.Learn(sets.Select((set, s) => (features[set[picks[s]]], responsibility[s], set.Where((_, k) => k != picks[s]).Select(c => features[c]))), prior, trainingOrfTarget);
            bool changed = false;
            for (int s = 0; s < sets.Count; s++)
            {
                int best = PickWith(model, sets[s], features);
                changed |= best != picks[s];
                picks[s] = best;
                responsibility[s] = model.Responsibility(features[sets[s][best]]);
            }
            if (!changed && step > 0) break;
        }
        if (sets.Count == 0) model.Learn([], prior, trainingOrfTarget);
        return model;
    }

    // Pass 1 fits every genome alone; pass 2 refits the ones with few ORFs, with their group's counts as a prior worth the ORFs they lack.
    Dictionary<int, UnifiedStartModel> FitAll(Dictionary<Site, int[]> features, int[] cardinalities, StartScoring scoring)
    {
        var models = new Dictionary<int, UnifiedStartModel>();
        foreach (int gi in studied) models[gi] = SelfTrain(training[gi], null, features, cardinalities, scoring);
        var priors = studied.GroupBy(GroupOf).ToDictionary(g => g.Key, g =>
        {
            var rich = g.Where(gi => training[gi].Count >= trainingOrfTarget).ToList();
            if (rich.Count == 0) rich = g.ToList();
            var counts = new GroupPrior([.. Enumerable.Range(0, components).Select(_ => new FeatureCounts(cardinalities))], new FeatureCounts(cardinalities), 0);
            foreach (int gi in rich) counts = models[gi].AddTo(counts);
            return counts;
        });
        foreach (int gi in studied.Where(gi => training[gi].Count < trainingOrfTarget))
            models[gi] = SelfTrain(training[gi], priors[GroupOf(gi)], features, cardinalities, scoring);
        return models;
    }

    var corrected = new StartScoring(CodonsOnce: true, PlaceAsPrior: true);
    var fitted = FitAll(baseFeatures, StartFeatures.Cardinalities, corrected);

    // The two pieces Prodigal has that the model above lacks (the author: "chase the 7.6 points"): the gene's length against the lengths
    // of this genome's own long ORFs, and how the start sits against the genes already called around it, which is what calling a whole
    // genome at once buys over calling one ORF at a time. Pass 1's calls over the long ORFs stand in for that second pass.
    bool chase = args.Contains("--chase");
    var lengthBin = new Dictionary<Site, int>(ReferenceEqualityComparer.Instance);
    var overlapBin = new Dictionary<Site, int>(ReferenceEqualityComparer.Instance);
    if (chase)
        foreach (int gi in studied)
        {
            var lengths = training[gi].Select(s => (s[0].Cds.End - s[0].Cds.Start) / 3.0).Order().ToList();
            double[] cuts = lengths.Count < 6 ? [100, 175, 275, 425, 700]
                : [.. Enumerable.Range(1, 5).Select(q => lengths[q * lengths.Count / 6])];
            // Where each long ORF's start was called, in coordinates running along its own strand, so upstream always means smaller.
            var called = new Dictionary<(string Record, bool Reverse), List<(int Start, int End)>>();
            foreach (var set in training[gi])
            {
                var site = set[PickWith(fitted[gi], set, baseFeatures)];
                var key = (site.Cds.Record, site.Cds.Reverse);
                if (!called.TryGetValue(key, out var list)) called[key] = list = [];
                list.Add((site.FromEnd, site.FromEnd + site.Cds.End - site.Cds.Start));
            }
            foreach (var site in sitesByGenome[gi])
            {
                double codons = (site.Cds.End - site.Cds.Start) / 3.0;
                int bin = 0;
                while (bin < cuts.Length && codons > cuts[bin]) bin++;
                lengthBin[site] = bin;
                int ownEnd = site.FromEnd + site.Cds.End - site.Cds.Start, nearest = int.MinValue;
                if (called.TryGetValue((site.Cds.Record, site.Cds.Reverse), out var list))
                    foreach (var (start, end) in list)
                        if (start < site.FromEnd && end != ownEnd) nearest = Math.Max(nearest, end);
                // A gap, abutting, a short overlap as in an ATGA where one gene's start sits in the gene before it, or a deep overlap.
                overlapBin[site] = (nearest == int.MinValue ? int.MaxValue : site.FromEnd - nearest) switch
                    { > 50 => 0, >= 0 => 1, >= -10 => 2, _ => 3 };
            }
        }
    // The scanning arm, for the eukaryotic sets: the first start from the strand's 5' end with a Kozak context (-3 A or G, or +4 G).
    // Taking the first start from the 5' end with no test on it is the longest ORF, since within one ORF they are the same start.
    static int FirstKozak(List<Site> sites)
    {
        var order = Enumerable.Range(0, sites.Count).OrderBy(k => sites[k].FromEnd).ToList();
        foreach (int k in order)
        {
            var site = sites[k];
            char minus3 = site.At >= 3 ? site.Context[site.At - 3] : 'N', plus4 = site.At + 3 < site.Context.Length ? site.Context[site.At + 3] : 'N';
            if (site.Context.Substring(site.At, 3) == "ATG" && (minus3 is 'A' or 'G' || plus4 == 'G')) return k;
        }
        return order[0];
    }
    var picks = new Dictionary<string, int[]>
    {
        ["longest ORF"] = judged.Select(s => 0).ToArray(),
        ["coding alone"] = judged.Select(s => Enumerable.Range(0, s.Sites.Count).MaxBy(k => s.Sites[k].Coding)).ToArray(),
        ["first Kozak"] = judged.Select(s => FirstKozak(s.Sites)).ToArray(),
    };
    foreach (var (name, scoring) in new[] { ("as built", new StartScoring(false, false)), ("codons only", new StartScoring(true, false)), ("place only", new StartScoring(false, true)) })
    {
        var models = FitAll(baseFeatures, StartFeatures.Cardinalities, scoring);
        picks[name] = judged.Select(s => PickWith(models[s.Genome], s.Sites, baseFeatures)).ToArray();
    }
    picks["unified"] = judged.Select(s => PickWith(fitted[s.Genome], s.Sites, baseFeatures)).ToArray();
    // Each extra piece is fitted the same way as the plain model, on its own, so what it is worth can be read off.
    foreach (var (name, extras, cardinalities) in chase
        ? new (string, Func<Site, int[]>, int[])[]
        {
            ("+ length", site => [lengthBin[site]], StartFeatures.CardinalitiesWith(6)),
            ("+ neighbour", site => [overlapBin[site]], StartFeatures.CardinalitiesWith(4)),
            ("+ both", site => [lengthBin[site], overlapBin[site]], StartFeatures.CardinalitiesWith(6, 4)),
        }
        : [])
    {
        var features = new Dictionary<Site, int[]>(ReferenceEqualityComparer.Instance);
        foreach (var site in everySite) features[site] = [.. baseFeatures[site], .. extras(site)];
        var models = FitAll(features, cardinalities, corrected);
        picks[name] = judged.Select(s => PickWith(models[s.Genome], s.Sites, features)).ToArray();
        Console.WriteLine($"  {name} fitted: {watch.Elapsed.TotalMinutes:F1} min");
    }
    picks["Prodigal"] = await ProdigalPicksOnSitesAsync(judged);
    double ShareOf(IReadOnlyCollection<int> rows, string arm) =>
        rows.Count(s => picks[arm][s] >= 0 && judged[s].Sites[picks[arm][s]].IsTrue) / (double)Math.Max(1, rows.Count);
    void Table(string title, IEnumerable<(string Label, List<int> Rows)> groups)
    {
        Console.WriteLine($"\n== {title} ==");
        Console.WriteLine($"{"genes",-34} {"n",6} {"ORFs",6} {"SD part",8}{string.Concat(picks.Keys.Select(k => $" {k,13}"))}");
        foreach (var (label, rows) in groups)
        {
            var inRows = rows.Select(s => judged[s].Genome).Distinct().ToList();
            Console.WriteLine($"{label,-34} {rows.Count,6:N0} {inRows.Sum(gi => training[gi].Count),6:N0} " +
                $"{inRows.Average(gi => fitted[gi].Pi[0]),8:P0}{string.Concat(picks.Keys.Select(k => $" {ShareOf(rows, k),13:P1}"))}");
        }
    }
    var stage1 = Enumerable.Range(0, judged.Count).Where(s => !eukaryotic.Contains(judged[s].Genome)).ToList();
    Table("Stage 1, half B and the confirmed genomes: the annotated start picked", stage1.GroupBy(s => genomes[judged[s].Genome].Kind)
        .Select(g => (g.Key, g.ToList())).Append(("all", stage1)));
    var confirmed = stage1.Where(s => verified.Contains(judged[s].Genome)).ToList();
    Table("Stage 1, starts confirmed by N-terminal sequencing", confirmed.GroupBy(s => judged[s].Genome)
        .Select(g => ($"{genomes[g.Key].Accession[..Math.Min(30, genomes[g.Key].Accession.Length)]}", g.ToList())).Append(("all confirmed", confirmed)));
    var stage2 = Enumerable.Range(0, judged.Count).Where(s => eukaryotic.Contains(judged[s].Genome)).ToList();
    Table("Stage 2, eukaryotic RNA viruses (PATRIC's starts)", stage2.GroupBy(s => genomes[judged[s].Genome].Family)
        .Select(g => (g.Key, g.ToList())).Append(("all eukaryotic", stage2)));

    string bestArm = picks.Keys.Where(k => k == "unified" || k.StartsWith("+ ", StringComparison.Ordinal)).MaxBy(k => ShareOf(confirmed, k))!;
    double confirmedShare = ShareOf(confirmed, bestArm);
    double eukShare = ShareOf(stage2, "unified"), eukProdigal = ShareOf(stage2, "Prodigal");
    Console.WriteLine("\nRules (fixed before the run):");
    Console.WriteLine($"  stage 1, confirmed starts: {bestArm} {confirmedShare:P1} (>= 86% to go on, >= 91.8% for a card): " +
        $"{(confirmedShare >= 0.918 ? "card" : confirmedShare >= 0.86 ? "go on, no card" : "stopped")}");
    Console.WriteLine($"  stage 2, eukaryotic RNA viruses: unified {eukShare:P1} vs Prodigal meta {eukProdigal:P1} " +
        $"(>= 90% and >= Prodigal + 5): {(eukShare >= 0.90 && eukShare - eukProdigal >= 0.05 ? "pass" : "fail")}");
}

// --kozak-scan: the scanning rule on its own, on eukaryote-infecting RNA viruses, whose genome or segment is itself the mRNA.
async Task KozakScanAsync()
{
    const int genomeCount = 200;
    int[] matrixOffsets = [-6, -5, -4, -3, -2, -1, 3, 4, 5];   // Kozak -6..-1 and +4..+6; the A of ATG is +1, so +4 sits at At + 3
    string[] families =
    [
        "Picornaviridae", "Flaviviridae", "Paramyxoviridae", "Phenuiviridae", "Nairoviridae", "Peribunyaviridae", "Togaviridae",
        "Coronaviridae", "Rhabdoviridae", "Spinareoviridae", "Sedoreoviridae", "Orthomyxoviridae", "Caliciviridae", "Dicistroviridae",
        "Tombusviridae", "Potyviridae", "Bromoviridae", "Virgaviridae", "Secoviridae", "Solemoviridae", "Astroviridae", "Arenaviridae",
        "Hantaviridae", "Partitiviridae", "Betaflexiviridae", "Alphaflexiviridae", "Closteroviridae", "Botourmiaviridae",
        "Orthototiviridae", "Narnaviridae", "Mitoviridae", "Nodaviridae",
    ];
    var loaded = await LoadEukaryoticVirusesAsync(families, genomeCount);
    var half = loaded.Select((gi, n) => (gi, Train: n % 2 == 0)).ToDictionary(p => p.gi, p => p.Train);

    // For viruses PATRIC's CDS should be RefSeq's curated ones, unlike the bacterial case, where they come from a predictor.
    int agreed = 0, compared = 0, genomesCompared = 0;
    foreach (int gi in loaded)
        if (await RefSeqCdsAsync(genomes[gi].Accession) is { Count: > 0 } refseq)
        {
            agreed += genomes[gi].Truth.Count(refseq.Contains);
            compared += genomes[gi].Truth.Count;
            genomesCompared++;
        }
    Console.WriteLine($"\nPATRIC CDS identical to a RefSeq CDS: {agreed:N0} of {compared:N0} ({agreed / (double)Math.Max(1, compared):P1}) in {genomesCompared} genomes");

    var zero = (Hexamer: new double[4096], Codon: new double[64]);
    var judged = new List<(int Genome, Cds Truth, List<Site> Sites)>();
    foreach (int gi in loaded)
        foreach (var t in genomes[gi].Truth)
            judged.Add((gi, t, SitesOf(genomes[gi], t, t, zero)));
    judged = judged.Where(s => s.Sites.Count > 0 && s.Sites.Any(c => c.IsTrue)).ToList();
    var train = Enumerable.Range(0, judged.Count).Where(s => half[judged[s].Genome]).ToList();
    var test = Enumerable.Range(0, judged.Count).Where(s => !half[judged[s].Genome]).ToList();
    Console.WriteLine($"{judged.Count:N0} genes ({train.Count:N0} train / {test.Count:N0} test) from {loaded.Count} genomes, " +
        $"{judged.Sum(s => s.Sites.Count):N0} in-frame starts (median {Median(judged.Select(s => (double)s.Sites.Count)):F0} per gene)");

    static bool IsAtg(Site site) => site.Context[site.At] == 'A' && site.Context[site.At + 1] == 'T' && site.Context[site.At + 2] == 'G';
    static char BaseAt(Site site, int offset) => site.At + offset >= 0 && site.At + offset < site.Context.Length ? site.Context[site.At + offset] : 'N';
    // The fifth slot takes anything that isn't a plain base: off the record's edge, or an IUPAC ambiguity code, which BV-BRC passes through.
    static int BaseIndex(char b) => b switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 };
    // Scanning: the ribosome takes the first ATG from the 5' end whose context passes, and otherwise the first ATG it saw.
    static int FirstAtg(List<Site> sites, Func<Site, bool> passes)
    {
        var order = Enumerable.Range(0, sites.Count).OrderBy(k => sites[k].FromEnd).ToList();
        foreach (int k in order) if (IsAtg(sites[k]) && passes(sites[k])) return k;
        foreach (int k in order) if (IsAtg(sites[k])) return k;
        return order[0];
    }

    // What the bases around an annotated start look like against the other in-frame ATGs: the Kozak consensus, read off our own data.
    Console.WriteLine("\n== Bases around annotated starts against the other in-frame ATGs (all genes) ==");
    Console.WriteLine($"{"offset",7}  {"A",-13} {"C",-13} {"G",-13} {"T",-13}");
    var trueAtg = judged.Select(s => s.Sites.First(c => c.IsTrue)).Where(IsAtg).ToList();
    var otherAtg = judged.SelectMany(s => s.Sites.Where(c => !c.IsTrue)).Where(IsAtg).ToList();
    foreach (int offset in matrixOffsets)
        Console.WriteLine($"{(offset < 0 ? offset : offset + 1),7}  " + string.Concat("ACGT".Select(b =>
            $"{$"{trueAtg.Count(c => BaseAt(c, offset) == b) / (double)Math.Max(1, trueAtg.Count),5:P0} /{otherAtg.Count(c => BaseAt(c, offset) == b) / (double)Math.Max(1, otherAtg.Count),5:P0}",-14}")));
    Console.WriteLine($"  annotated starts that are ATG: {trueAtg.Count / (double)judged.Count:P1}; " +
        $"that are the most upstream in-frame ATG: {judged.Count(s => FirstAtg(s.Sites, _ => true) is int k && s.Sites[k].IsTrue) / (double)judged.Count:P1}");

    // The learned matrix: log-odds of each base at each offset, annotated starts against the other ATGs of the training half.
    var matrix = new double[matrixOffsets.Length][];
    var positives = train.Select(s => judged[s].Sites.First(c => c.IsTrue)).Where(IsAtg).ToList();
    var negatives = train.SelectMany(s => judged[s].Sites.Where(c => !c.IsTrue)).Where(IsAtg).ToList();
    for (int p = 0; p < matrixOffsets.Length; p++)
    {
        var positive = new int[5];
        var negative = new int[5];
        foreach (var c in positives) positive[BaseIndex(BaseAt(c, matrixOffsets[p]))]++;
        foreach (var c in negatives) negative[BaseIndex(BaseAt(c, matrixOffsets[p]))]++;
        matrix[p] = [.. Enumerable.Range(0, 5).Select(b => Math.Log((positive[b] + 1.0) / (positives.Count + 5))
            - Math.Log((negative[b] + 1.0) / (negatives.Count + 5)))];
    }
    double MatrixScore(Site site)
    {
        double sum = 0;
        for (int p = 0; p < matrixOffsets.Length; p++) sum += matrix[p][BaseIndex(BaseAt(site, matrixOffsets[p]))];
        return sum;
    }
    // The threshold a context must clear, chosen on the training half alone.
    var thresholds = train.Select(s => judged[s].Sites.First(c => c.IsTrue)).Where(IsAtg).Select(MatrixScore).Order().ToList();
    double cut = thresholds.Count == 0 ? 0 : Enumerable.Range(0, 21)
        .Select(q => thresholds[Math.Min(thresholds.Count - 1, q * thresholds.Count / 20)])
        .MaxBy(t => train.Count(s => judged[s].Sites[FirstAtg(judged[s].Sites, c => MatrixScore(c) >= t)].IsTrue));
    Console.WriteLine($"  learned matrix: threshold {cut:F2}, kept by {otherAtg.Count(c => MatrixScore(c) >= cut) / (double)Math.Max(1, otherAtg.Count):P0} of other ATGs " +
        $"and {trueAtg.Count(c => MatrixScore(c) >= cut) / (double)Math.Max(1, trueAtg.Count):P0} of annotated ones");

    var picks = new Dictionary<string, int[]>
    {
        ["longest ORF"] = judged.Select(_ => 0).ToArray(),
        ["first ATG"] = judged.Select(s => FirstAtg(s.Sites, _ => true)).ToArray(),
        ["Kozak -3"] = judged.Select(s => FirstAtg(s.Sites, c => BaseAt(c, -3) is 'A' or 'G')).ToArray(),
        ["Kozak +4"] = judged.Select(s => FirstAtg(s.Sites, c => BaseAt(c, 3) == 'G')).ToArray(),
        ["-3 or +4"] = judged.Select(s => FirstAtg(s.Sites, c => BaseAt(c, -3) is 'A' or 'G' || BaseAt(c, 3) == 'G')).ToArray(),
        ["-3 and +4"] = judged.Select(s => FirstAtg(s.Sites, c => BaseAt(c, -3) is 'A' or 'G' && BaseAt(c, 3) == 'G')).ToArray(),
        ["matrix"] = judged.Select(s => FirstAtg(s.Sites, c => MatrixScore(c) >= cut)).ToArray(),
        ["Prodigal"] = await ProdigalPicksOnSitesAsync(judged),
    };
    double ShareOf(IReadOnlyCollection<int> rows, string arm) =>
        rows.Count(s => picks[arm][s] >= 0 && judged[s].Sites[picks[arm][s]].IsTrue) / (double)Math.Max(1, rows.Count);
    Console.WriteLine("\n== The annotated start picked (test half) ==");
    Console.WriteLine($"{"family",-22} {"genomes",7} {"n",6}{string.Concat(picks.Keys.Select(k => $" {k,12}"))}");
    foreach (var group in test.GroupBy(s => genomes[judged[s].Genome].Family).OrderByDescending(g => g.Count()).Append(test.GroupBy(_ => "all test").Single()))
    {
        var rows = group.ToList();
        Console.WriteLine($"{(group.Key.Length > 0 ? group.Key : "(no family)"),-22} {rows.Select(s => judged[s].Genome).Distinct().Count(),7} {rows.Count,6:N0}" +
            string.Concat(picks.Keys.Select(k => $" {ShareOf(rows, k),12:P1}")));
    }
    // The same arms over every gene, for the larger sample; only the matrix arm was fitted, so only it has to stay on the test half.
    var everyGene = Enumerable.Range(0, judged.Count).ToList();
    Console.WriteLine($"{"all genes",-22} {loaded.Count,7} {everyGene.Count,6:N0}" +
        string.Concat(picks.Keys.Select(k => k == "matrix" ? $" {"(fitted)",12}" : $" {ShareOf(everyGene, k),12:P1}")));

    var best = picks.Keys.Where(k => k is not ("longest ORF" or "Prodigal")).MaxBy(k => ShareOf(test, k))!;
    double bestShare = ShareOf(test, best), prodigal = ShareOf(test, "Prodigal");
    Console.WriteLine($"\nRule (unchanged from --unified-starts): the best scanning arm, {best} at {bestShare:P1}, must pick >= 90% and >= Prodigal " +
        $"({prodigal:P1}) + 5: {(bestShare >= 0.90 && bestShare - prodigal >= 0.05 ? "pass" : "fail")}");
    Console.WriteLine($"Secondary (decides nothing): >= Prodigal + 5 on >= 500 genes: {bestShare - prodigal:+0.0%;-0.0%} on {test.Count:N0} test genes: " +
        $"{(bestShare - prodigal >= 0.05 && test.Count >= 500 ? "yes, the best tool we have here" : "no")}");
}

// --cvtree-predicted: Check B. A CVTree vector from predicted proteins against one from the record's annotated proteins, both ranked over
// the catalogue's viral vectors, with log rho* (what these records use today) as the floor.
async Task CvTreePredictedAsync()
{
    const int genomeCount = 200, nearest = 10;
    string[] families = GenePrediction.Families;

    // The pool: every public virus record with stored 4-mers, as SignatureIndex holds them.
    var poolIds = new List<long>();
    var poolRho = new List<double[]>();
    var poolGenus = new List<string?>();
    var poolFamily = new List<string?>();
    var poolSpecies = new List<string?>();
    var poolAt = new Dictionary<(string Accession, string Record), int>();
    await using (var command = dataSource.CreateCommand(
        "select r.id, r.record_id, s.accession, r.dinucleotide_counts, t.tax_genus, t.tax_family, t.tax_species " +
        "from sequence_record r join sequence_source s on s.id = r.source_id " +
        "join protein_kmer p on p.sequence_id = r.id and p.k = 4 and p.status = 'done' " +
        "left join taxon t on t.taxid = r.ncbi_taxid " +
        "where s.owner_id is null and r.kind = 'virus' and r.dinucleotide_counts is not null order by r.id"))
    await using (var reader = await command.ExecuteReaderAsync())
        while (await reader.ReadAsync())
        {
            string? Text(int i) => reader.IsDBNull(i) || reader.GetString(i).Length == 0 ? null : reader.GetString(i);
            poolAt[(reader.GetString(2), reader.GetString(1))] = poolIds.Count;
            poolIds.Add(reader.GetInt64(0));
            poolRho.Add(SignatureIndex.Signature(reader.GetFieldValue<long[]>(3)));
            poolGenus.Add(Text(4));
            poolFamily.Add(Text(5));
            poolSpecies.Add(Text(6));
        }
    var watch = Stopwatch.StartNew();
    var storedVectors = await CvTreeSignature.ReadAsync(dataSource, poolIds, Environment.ProcessorCount / 2);
    var pool = poolIds.Select(id => storedVectors.GetValueOrDefault(id)).ToArray();
    Console.WriteLine($"Pool: {poolIds.Count:N0} public virus records with 4-mers, {pool.Count(v => v is not null):N0} with a vector, " +
        $"built in {watch.Elapsed.TotalSeconds:F0} s");
    storedVectors = null!;

    var loaded = await LoadEukaryoticVirusesAsync(families, genomeCount);
    // One row per record of those genomes that the pool holds: the unit a predicted layer is written on.
    var queries = new List<(int Genome, string Record, int Pool, short[]? Annotated, short[]? Predicted, int AnnotatedGenes, int PredictedGenes)>();
    foreach (int gi in loaded)
        foreach (var (recordId, bases) in genomes[gi].Records)
        {
            if (!poolAt.TryGetValue((genomes[gi].Accession, recordId), out int at) || pool[at] is null) continue;
            string code = genomes[gi].CodeOf[recordId];
            var annotated = genomes[gi].Truth.Where(c => c.Record == recordId)
                .Select(c => ZCurveGeneProfile.Translate(c.GeneOf(bases), code)).ToList();
            var predicted = GenePrediction.Genes(bases, code)
                .Select(c => ZCurveGeneProfile.Translate(ZCurveGeneProfile.CodingSequence(bases, c.Start, c.End, c.Reverse), code)).ToList();
            queries.Add((gi, recordId, at,
                annotated.Count == 0 ? null : CvTreeSignature.FromFourMers(AminoAcidKmers.Count(annotated, CvTreeSignature.K)),
                predicted.Count == 0 ? null : CvTreeSignature.FromFourMers(AminoAcidKmers.Count(predicted, CvTreeSignature.K)),
                annotated.Count, predicted.Count));
        }
    var judged = queries.Where(q => q.Annotated is not null && q.Predicted is not null && poolGenus[q.Pool] is not null).ToList();
    Console.WriteLine($"\n{queries.Count:N0} records of {loaded.Count} genomes are in the pool; {judged.Count:N0} have an annotated and a " +
        $"predicted vector and an NCBI genus. Genes per record: annotated {Median(judged.Select(q => (double)q.AnnotatedGenes)):F0}, " +
        $"predicted {Median(judged.Select(q => (double)q.PredictedGenes)):F0}");

    // The 10 nearest of one query vector over the pool, with a skip; ties by pool index, as SignatureIndex breaks them.
    int[] NearestOf(Func<int, double> distance, Func<int, bool> skip)
    {
        var best = new List<(int At, double D)>(nearest + 1);
        for (int j = 0; j < pool.Length; j++)
        {
            if (pool[j] is null || skip(j)) continue;
            double d = distance(j);
            if (best.Count == nearest && d >= best[^1].D) continue;
            int slot = best.Count;
            while (slot > 0 && best[slot - 1].D > d) slot--;
            best.Insert(slot, (j, d));
            if (best.Count > nearest) best.RemoveAt(nearest);
        }
        return best.Select(b => b.At).ToArray();
    }

    var arms = new (string Name, Func<(int Genome, string Record, int Pool, short[]? Annotated, short[]? Predicted, int AnnotatedGenes, int PredictedGenes), Func<int, double>> Distance)[]
    {
        ("annotated", q => j => CvTreeSignature.Distance(q.Annotated!, pool[j]!)),
        ("predicted", q => j => CvTreeSignature.Distance(q.Predicted!, pool[j]!)),
        ("stored", q => j => CvTreeSignature.Distance(pool[q.Pool]!, pool[j]!)),
        ("rho", q => j => Euclid(poolRho[q.Pool], poolRho[j])),
    };
    var shares = new Dictionary<string, (double Genus, double Family)>();
    var rows = new List<string> { "arm,queries,genusShare,familyShare,genusMinusRho" };
    var lists = new Dictionary<string, int[][]>();
    foreach (var arm in arms)
    {
        var found = new int[judged.Count][];
        Parallel.For(0, judged.Count, i =>
        {
            var q = judged[i];
            // Its own record and every record of its own species are out, in every arm: otherwise a vector finds itself or its twin.
            found[i] = NearestOf(arm.Distance(q), j => j == q.Pool
                || (poolSpecies[q.Pool] is { } s && poolSpecies[j] == s));
        });
        lists[arm.Name] = found;
        double genus = Enumerable.Range(0, judged.Count)
            .Average(i => found[i].Count(j => poolGenus[j] == poolGenus[judged[i].Pool]) / (double)nearest);
        var withFamily = Enumerable.Range(0, judged.Count).Where(i => poolFamily[judged[i].Pool] is not null).ToList();
        double family = withFamily.Count == 0 ? double.NaN
            : withFamily.Average(i => found[i].Count(j => poolFamily[j] == poolFamily[judged[i].Pool]) / (double)nearest);
        shares[arm.Name] = (genus, family);
        Console.WriteLine($"  {arm.Name,-10} same-genus {genus:P1}  same-family {family:P1}");
    }
    foreach (var arm in arms)
        rows.Add(string.Join(",", arm.Name, judged.Count, F(shares[arm.Name].Genus), F(shares[arm.Name].Family),
            F(shares[arm.Name].Genus - shares["rho"].Genus)));

    // With the species kept: does the predicted vector put the record's own stored vector first?
    int ownFirst = 0, ownTop10 = 0;
    Parallel.For(0, judged.Count, i =>
    {
        var q = judged[i];
        var found = NearestOf(arm2 => CvTreeSignature.Distance(q.Predicted!, pool[arm2]!), _ => false);
        if (found.Length > 0 && found[0] == q.Pool) Interlocked.Increment(ref ownFirst);
        if (found.Contains(q.Pool)) Interlocked.Increment(ref ownTop10);
    });
    rows.Add($"ownStoredFirst,{judged.Count},{F(ownFirst / (double)judged.Count)},{F(ownTop10 / (double)judged.Count)},");

    double predictedVsRho = shares["predicted"].Genus - shares["rho"].Genus;
    double predictedVsAnnotated = shares["predicted"].Genus - shares["annotated"].Genus;
    Console.WriteLine($"\nPredicted vector's own stored vector first for {ownFirst}/{judged.Count} ({ownFirst / (double)judged.Count:P1}), " +
        $"among its 10 nearest for {ownTop10 / (double)judged.Count:P1} (species kept)");
    Console.WriteLine($"Rule: predicted - rho = {predictedVsRho:P1} (needs >= 10 points), predicted - annotated = {predictedVsAnnotated:P1} " +
        $"(needs >= -10 points): {(predictedVsRho >= 0.10 && predictedVsAnnotated >= -0.10 ? "PASS" : "FAIL")}");
    await File.WriteAllLinesAsync("CvTreePredicted_Check.csv", rows);
    foreach (var row in rows) Console.WriteLine(row);

    static double Euclid(double[] a, double[] b)
    {
        double sum = 0;
        for (int i = 0; i < a.Length; i++) sum += (a[i] - b[i]) * (a[i] - b[i]);
        return Math.Sqrt(sum);
    }
    static string F(double x) => x.ToString("F4", CultureInfo.InvariantCulture);
}

// --orf-finding: the other half of predicting a gene. Which ORFs of an unannotated eukaryotic RNA virus are genes at all, the start
// inside each one being the first in-frame ATG, which --kozak-scan settled.
async Task OrfFindingAsync()
{
    int genomeCount = nested ? 1000 : 200;
    const int judgedTier = 1;
    const double extraAllowed = 0.5, coveredLog10E = -1;
    string[] tierNames = ["species removed", "genus removed"];
    string[] families =
    [
        "Picornaviridae", "Flaviviridae", "Paramyxoviridae", "Phenuiviridae", "Nairoviridae", "Peribunyaviridae", "Togaviridae",
        "Coronaviridae", "Rhabdoviridae", "Spinareoviridae", "Sedoreoviridae", "Orthomyxoviridae", "Caliciviridae", "Dicistroviridae",
        "Tombusviridae", "Potyviridae", "Bromoviridae", "Virgaviridae", "Secoviridae", "Solemoviridae", "Astroviridae", "Arenaviridae",
        "Hantaviridae", "Partitiviridae", "Betaflexiviridae", "Alphaflexiviridae", "Closteroviridae", "Botourmiaviridae",
        "Orthototiviridae", "Narnaviridae", "Mitoviridae", "Nodaviridae",
    ];
    var loaded = await LoadEukaryoticVirusesAsync(families, genomeCount);
    var trainGenomes = loaded.Where((_, n) => n % 2 == 0).ToHashSet();
    var test = loaded.Where(gi => !trainGenomes.Contains(gi)).ToList();
    var train = loaded.Where(trainGenomes.Contains).ToList();

    var candidates = loaded.ToDictionary(gi => gi, gi => CandidateOrfs(genomes[gi]));
    int annotated = loaded.Sum(gi => genomes[gi].Truth.Count);
    int byStop = loaded.Sum(gi => genomes[gi].Truth.Count(t => candidates[gi].Any(c => c.StopKey == t.StopKey)));
    int exactly = loaded.Sum(gi => genomes[gi].Truth.Count(t => candidates[gi].Contains(t)));
    Console.WriteLine($"\n{annotated:N0} annotated genes and {candidates.Values.Sum(c => c.Count):N0} candidate ORFs " +
        $"(>= {ZCurveGeneProfile.MinResidues} aa, the first in-frame ATG to its stop; median {Median(loaded.Select(gi => (double)candidates[gi].Count)):F0} per genome)");
    Console.WriteLine($"  annotated genes among the candidates: {byStop / (double)annotated:P1} by stop, {exactly / (double)annotated:P1} with the same start too " +
        $"(the ceiling for everything below)");

    if (nested)
    {
        await NestedAsync();
        return;
    }

    var prodigal = new ConcurrentDictionary<int, List<Cds>>();
    await Parallel.ForEachAsync(loaded, new ParallelOptions { MaxDegreeOfParallelism = 4 }, async (gi, _) => prodigal[gi] = await ProdigalAsync(genomes[gi]));

    (int Found, int SameStart, int Extra) CountOf(int gi, List<Cds> genes)
    {
        int found = 0, sameStart = 0;
        var first = genes.GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First());
        foreach (var t in genomes[gi].Truth)
            if (first.TryGetValue(t.StopKey, out var p))
            {
                found++;
                if (p.Equals(t)) sameStart++;
            }
        return (found, sameStart, genes.Count - found);
    }

    (double Found, double SameStart, double Extra) Measure(List<int> list, Func<int, List<Cds>> arm)
    {
        var counts = list.Select(gi => CountOf(gi, arm(gi))).ToList();
        double real = Math.Max(1, list.Sum(gi => genomes[gi].Truth.Count));
        return (counts.Sum(c => c.Found) / real, counts.Sum(c => c.SameStart) / real, counts.Sum(c => c.Extra) / real);
    }

    // The smallest length that keeps the extra predictions within the rule on the training genomes.
    int[] lengths = [50, 75, 100, 150, 200, 300, 500, 800];
    int lengthCut = lengths.FirstOrDefault(cut => Measure(train, gi => [.. candidates[gi].Where(c => (c.End - c.Start) / 3 >= cut)]).Extra <= extraAllowed, lengths[^1]);
    Console.WriteLine($"  length cut fitted on the training genomes: {lengthCut} codons");

    // Longest first, keeping one that doesn't bury a gene already kept on the same record.
    static List<Cds> Greedy(List<Cds> list)
    {
        var kept = new List<Cds>();
        foreach (var c in list.OrderByDescending(c => c.End - c.Start))
            if (!kept.Any(k => k.Record == c.Record
                && Math.Max(0, Math.Min(k.End, c.End) - Math.Max(k.Start, c.Start)) > Math.Min(k.End - k.Start, c.End - c.Start) / 2))
                kept.Add(c);
        return kept;
    }

    var results = new List<(string Name, double Found, double SameStart, double Extra, double First)>();
    Console.WriteLine($"\n== Which ORFs are genes (test genomes) ==");
    Console.WriteLine($"{"arm",-32} {"found",8} {"same start",11} {"extra/gene",11} {"right gene first",17}");
    void Row(string name, Func<int, List<Cds>> genes)
    {
        var (found, sameStart, extra) = Measure(test, genes);
        double first = RightGeneFirst(test, genes);
        results.Add((name, found, sameStart, extra, first));
        Console.WriteLine($"{name,-32} {found,8:P1} {sameStart,11:P1} {extra,11:F2} {first,17:P1}");
    }
    // The arms that need nothing from the catalogue go first, so a failure in the scan below can't cost them.
    Row("every ORF", gi => candidates[gi]);
    Row("longest per record", gi => [.. candidates[gi].GroupBy(c => c.Record).Select(g => g.MaxBy(c => c.End - c.Start))]);
    Row($">= {lengthCut} codons", gi => [.. candidates[gi].Where(c => (c.End - c.Start) / 3 >= lengthCut)]);
    Row("greedy, no overlap", gi => Greedy(candidates[gi]));
    Row("Prodigal", gi => prodigal[gi]);
    if (againstVgas)
    {
        await AgainstVgasAsync();
        return;
    }

    async Task NestedAsync()
    {
        static int Len(Cds c) => c.End - c.Start;
        static int Over(Cds a, Cds b) => a.Record != b.Record ? 0 : Math.Max(0, Math.Min(a.End, b.End) - Math.Max(a.Start, b.Start));
        static string TaxonOf(string accession) => accession[..accession.IndexOf('.')];
        static bool Has(List<Cds> list, Cds c) => list.Any(x => x.StopKey == c.StopKey);

        var used = loaded.Take(200).ToList();
        var seen = used.Select(gi => TaxonOf(genomes[gi].Accession)).ToHashSet();
        var fresh = loaded.Skip(200).Where(gi => genomes[gi].Truth.Count > 0 && seen.Add(TaxonOf(genomes[gi].Accession))).ToList();
        var fit = used.Concat(fresh.Where((_, n) => n % 3 == 0)).ToList();
        var confirm = fresh.Where((_, n) => n % 3 != 0).ToList();
        Console.WriteLine($"\nfit {fit.Count} genomes, {fit.Sum(gi => genomes[gi].Truth.Count):N0} genes; confirm {confirm.Count} genomes, " +
            $"{confirm.Sum(gi => genomes[gi].Truth.Count):N0} genes, {confirm.Select(gi => genomes[gi].Family).Distinct().Count()} families");

        // Longest first. An ORF across from a kept gene may not overlap it; one a kept gene buries by more than `same` of it is kept only as
        // that gene's first `each` nested genes, within `near` nt of its start and of `min` aa or more (near -1: never).
        List<Cds> Keep(int gi, double same, int near, int min, int each)
        {
            var kept = new List<Cds>();
            var under = new Dictionary<Cds, int>();
            foreach (var c in candidates[gi].OrderByDescending(Len))
            {
                if (kept.Any(k => k.Reverse != c.Reverse && Over(k, c) > 0)) continue;
                var hosts = kept.Where(k => Over(k, c) > same * Math.Min(Len(k), Len(c))).ToList();
                if (hosts.Count > 0)
                {
                    var host = hosts.MaxBy(k => Over(k, c));
                    int apart = Math.Abs(c.Reverse ? host.End - c.End : c.Start - host.Start);
                    if (apart > near || Len(c) / 3 - 1 < min || under.GetValueOrDefault(host) >= each) continue;
                    under[host] = under.GetValueOrDefault(host) + 1;
                }
                kept.Add(c);
            }
            return kept;
        }

        double budget = Measure(fit, gi => Greedy(candidates[gi])).Extra;
        var configs = (from same in new[] { 0.5, 0.75, 0.85, 0.9, 0.95 }
                       from near in new[] { -1, 30, 60, 100, 200, 400, int.MaxValue }
                       from min in new[] { 50, 75, 100, 125, 150 }
                       from each in new[] { 1, int.MaxValue }
                       where near >= 0 || (min == 50 && each == 1)
                       select (same, near, min, each)).ToList();
        var scored = configs.AsParallel().AsOrdered().Select(c => (Config: c, M: Measure(fit, gi => Keep(gi, c.same, c.near, c.min, c.each)))).ToList();
        Console.WriteLine($"{configs.Count} settings; the longest-first rule's extra per gene on the fitting genomes is {budget:F3}, which is the budget");
        foreach (double b in new[] { 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0 })
        {
            var within = scored.Where(s => s.M.Extra <= b * budget).OrderByDescending(s => s.M.Found).ThenBy(s => s.M.Extra).ToList();
            if (within.Count == 0)
            {
                Console.WriteLine($"  fit, extra <= {b * budget:F2}: no setting stays within it");
                continue;
            }
            var best = within[0];
            Console.WriteLine($"  fit, extra <= {b * budget:F2}: found {best.M.Found:P1}, extra {best.M.Extra:F2}  (share {best.Config.same}, within {best.Config.near} nt, >= {best.Config.min} aa, {best.Config.each} per host)");
        }
        var chosen = scored.Where(s => s.M.Extra <= budget).OrderByDescending(s => s.M.Found).ThenBy(s => s.M.Extra).First().Config;

        var now = loaded.ToDictionary(gi => gi, gi => Greedy(candidates[gi]));
        var strand = loaded.ToDictionary(gi => gi, gi => Keep(gi, 0.5, -1, 50, 1));
        var byGrid = loaded.ToDictionary(gi => gi, gi => Keep(gi, chosen.same, chosen.near, chosen.min, chosen.each));
        var shipped = loaded.ToDictionary(gi => gi, gi => genomes[gi].Records.SelectMany(r =>
            GenePrediction.Genes(r.Value, genomes[gi].CodeOf[r.Key]).Select(c => new Cds(r.Key, c.Start, c.End, c.Reverse))).ToList());
        int differ = loaded.Count(gi => !shipped[gi].Select(c => c.StopKey).Order().SequenceEqual(byGrid[gi].Select(c => c.StopKey).Order()));
        Console.WriteLine($"chosen on the fitting genomes: share {chosen.same}, within {chosen.near} nt, >= {chosen.min} aa, {chosen.each} per host; " +
            $"GenePrediction.Genes calls different genes from it in {differ} of {loaded.Count} genomes");

        var vgas = await VgasAsync(confirm, []);
        string Line(List<int> list, Dictionary<int, List<Cds>> arm)
        {
            var (f, st, e) = Measure(list, gi => arm[gi]);
            return $"{f,7:P1} {st,7:P1} {e,6:F3} {RightGeneFirst(list, gi => arm[gi]),7:P1}";
        }
        Console.WriteLine($"\n== found, same start, extra per gene, right gene first ==");
        foreach (var (set, list) in new[] { ("fit", fit), ("confirm", confirm) })
        {
            Console.WriteLine($"  {set,-8} longest first    {Line(list, now)}");
            Console.WriteLine($"  {set,-8} strand rule only {Line(list, strand)}");
            Console.WriteLine($"  {set,-8} GenePrediction   {Line(list, shipped)}");
            if (set == "confirm") Console.WriteLine($"  {set,-8} Vgas             {Line(list, vgas)}");
        }

        Console.WriteLine("\n== Confirming genomes, GenePrediction minus the other, 95% interval ==");
        Paired("longest first", confirm, shipped, now);
        Paired("Vgas", confirm, shipped, vgas);
        Console.WriteLine("\n== Confirming genomes, strand rule only minus longest first ==");
        Paired("longest first", confirm, strand, now);

        var genus = new Dictionary<string, string>();
        await using (var command = dataSource.CreateCommand("select s.accession, coalesce(min(r.tax_genus), '') from sequence_source s join sequence_record r on r.source_id = s.id where s.accession = any($1) group by s.accession"))
        {
            command.Parameters.AddWithValue(loaded.Select(gi => genomes[gi].Accession).ToArray());
            await using var reader = await command.ExecuteReaderAsync();
            while (await reader.ReadAsync()) genus[reader.GetString(0)] = reader.GetString(1);
        }
        var fitGenera = fit.Select(gi => genus.GetValueOrDefault(genomes[gi].Accession, "")).ToHashSet();
        var sets = new[]
        {
            ("genus not among the fitting genomes' genera", confirm.Where(gi => genus.GetValueOrDefault(genomes[gi].Accession, "") is { Length: > 0 } g && !fitGenera.Contains(g)).ToList()),
            ("without Solemoviridae, the family that gains most", confirm.Where(gi => genomes[gi].Family != "Solemoviridae").ToList()),
        };
        foreach (var (name, list) in sets)
        {
            Console.WriteLine($"\n== Confirming genomes, {name}: {list.Count} genomes, {list.Sum(gi => genomes[gi].Truth.Count):N0} genes; GenePrediction minus longest first ==");
            Paired("longest first", list, shipped, now);
        }

        // Each family judged by the settings that find most within the longest-first rule's extra on every other family.
        var all = fit.Concat(confirm).ToList();
        var counts = configs.AsParallel().AsOrdered().Select(c => all.Select(gi => CountOf(gi, Keep(gi, c.same, c.near, c.min, c.each))).ToArray()).ToArray();
        var before = all.Select(gi => CountOf(gi, now[gi])).ToArray();
        var leftOut = new Dictionary<int, List<Cds>>();
        var picks = new List<string>();
        foreach (var family in all.Select(gi => genomes[gi].Family).Distinct())
        {
            var others = Enumerable.Range(0, all.Count).Where(n => genomes[all[n]].Family != family).ToArray();
            int allowed = others.Sum(n => before[n].Extra);
            var pick = configs[Enumerable.Range(0, configs.Count).Where(k => others.Sum(n => counts[k][n].Extra) <= allowed)
                .OrderByDescending(k => others.Sum(n => counts[k][n].Found)).ThenBy(k => others.Sum(n => counts[k][n].Extra)).First()];
            picks.Add($"share {pick.same}, {pick.near} nt, {pick.min} aa, {pick.each} per host");
            foreach (int gi in all.Where(gi => genomes[gi].Family == family)) leftOut[gi] = Keep(gi, pick.same, pick.near, pick.min, pick.each);
        }
        Console.WriteLine($"\n== Leave one family out: {all.Count} genomes, {all.Sum(gi => genomes[gi].Truth.Count):N0} genes, settings picked on the others ==\n  " +
            string.Join("; ", picks.GroupBy(p => p).Select(g => $"{g.Key} x{g.Count()}")));
        Paired("longest first", all, leftOut, now);
        foreach (var g in all.GroupBy(gi => genomes[gi].Family).OrderBy(g => g.Key))
        {
            int p = g.Sum(gi => CountOf(gi, now[gi]).Found), q = g.Sum(gi => CountOf(gi, leftOut[gi]).Found);
            int pe = g.Sum(gi => CountOf(gi, now[gi]).Extra), qe = g.Sum(gi => CountOf(gi, leftOut[gi]).Extra);
            Console.WriteLine($"  {g.Key,-18} {g.Count(),3} genomes {g.Sum(gi => genomes[gi].Truth.Count),4} genes: found {p,4} -> {q,4}, extra {pe,3} -> {qe,3}");
        }

        // What the genes gained on the confirming genomes are called by BV-BRC.
        var gained = confirm.SelectMany(gi => genomes[gi].Truth.Where(t => !Has(now[gi], t) && Has(shipped[gi], t)).Select(t => (gi, t))).ToList();
        var names = new ConcurrentBag<string>();
        await Parallel.ForEachAsync(gained.GroupBy(x => x.gi), new ParallelOptions { MaxDegreeOfParallelism = 6 }, async (g, _) =>
        {
            using var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{genomes[g.Key].Accession}),eq(feature_type,CDS),eq(annotation,PATRIC))&select(accession,start,end,product)&limit(1000)", "application/json");
            using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync());
            foreach (var (_, t) in g)
                foreach (var f in document.RootElement.EnumerateArray().Where(f => f.GetProperty("start").GetInt32() - 1 == t.Start && f.GetProperty("end").GetInt32() == t.End))
                    names.Add($"{genomes[g.Key].Family}: {(f.TryGetProperty("product", out var product) ? product.GetString() : "?")}");
        });
        Console.WriteLine($"\n== The {gained.Count} annotated genes GenePrediction finds on the confirming genomes and longest-first does not ==");
        foreach (var g in names.GroupBy(n => n).OrderBy(g => g.Key)) Console.WriteLine($"  {g.Count(),3} {g.Key}");
    }

    async Task AgainstVgasAsync()
    {
        string[][] optionSets = [[], ["-s"], ["-o"], ["-s", "-o"]];
        var arms = new List<(string Name, Dictionary<int, List<Cds>> Genes, double Extra, double First)>();
        foreach (var options in optionSets)
        {
            string name = "Vgas" + string.Concat(options.Select(o => " " + o));
            var genes = await VgasAsync(loaded, options);
            Row(name, gi => genes[gi]);
            arms.Add((name, genes, Measure(train, gi => genes[gi]).Extra, RightGeneFirst(train, gi => genes[gi])));
        }
        Console.WriteLine("\nOn the training genomes: " + string.Join("; ", arms.Select(a => $"{a.Name} {a.First:P1} right gene first, {a.Extra:F2} extra")));
        var inBudget = arms.Where(a => a.Extra <= extraAllowed).ToList();
        var judgedArm = inBudget.Count > 0 ? inBudget.MaxBy(a => a.First) : arms.MinBy(a => a.Extra);
        Console.WriteLine($"Judged: {judgedArm.Name}");

        var ours = loaded.ToDictionary(gi => gi, gi => Greedy(candidates[gi]));
        int shared = 0, sharedStart = 0;
        foreach (int gi in loaded)
        {
            var byStop = ours[gi].ToDictionary(c => c.StopKey);
            foreach (var c in judgedArm.Genes[gi])
                if (byStop.TryGetValue(c.StopKey, out var own))
                {
                    shared++;
                    if (own == c) sharedStart++;
                }
        }
        Console.WriteLine($"Genes both call: {shared:N0} of our {ours.Values.Sum(g => g.Count):N0} and its {judgedArm.Genes.Values.Sum(g => g.Count):N0}; same start in {sharedStart:N0}");
        foreach (var (set, list) in new[] { ("test genomes", test), ("all genomes", loaded) })
        {
            Console.WriteLine($"\n== Greedy minus the other finder, {set} ({list.Count} genomes, {list.Sum(gi => genomes[gi].Truth.Count):N0} genes), 95% interval ==");
            Paired(judgedArm.Name, list, ours, judgedArm.Genes);
            Paired("Prodigal", list, ours, loaded.ToDictionary(gi => gi, gi => prodigal[gi]));
        }
    }

    void Paired(string name, List<int> list, Dictionary<int, List<Cds>> ours, Dictionary<int, List<Cds>> theirs)
    {
        const int resamples = 10_000;
        double[][] PerGenome(Dictionary<int, List<Cds>> genes)
        {
            var first = RightGenesFirst(list, gi => genes[gi]);
            return [.. list.Select(gi =>
            {
                var (found, sameStart, extra) = CountOf(gi, genes[gi]);
                return new double[] { found, sameStart, extra, first[gi] };
            })];
        }
        var a = PerGenome(ours);
        var b = PerGenome(theirs);
        var real = list.Select(gi => genomes[gi].Truth.Count).ToArray();
        string[] measures = ["found", "same start", "extra per gene", "right gene first"];
        var resampler = new Random(seed);
        var draws = Enumerable.Range(0, resamples).Select(_ => Enumerable.Range(0, list.Count).Select(_ => resampler.Next(list.Count)).ToArray()).ToArray();
        for (int m = 0; m < measures.Length; m++)
        {
            double Difference(IEnumerable<int> of) => of.Sum(n => a[n][m] - b[n][m]) / Math.Max(1, of.Sum(n => real[n]));
            var sorted = draws.Select(d => Difference(d)).Order().ToArray();
            double low = sorted[(int)(0.025 * resamples)], high = sorted[(int)(0.975 * resamples)];
            Console.WriteLine($"  against {name,-12} {measures[m],-17} {a.Sum(g => g[m]) / real.Sum(),7:F3} vs {b.Sum(g => g[m]) / real.Sum(),7:F3}  " +
                $"{Difference(Enumerable.Range(0, list.Count)),7:+0.000;-0.000} ({low:+0.000;-0.000} to {high:+0.000;-0.000}){(low <= 0 && high >= 0 ? "  tie" : "")}");
        }
    }

    var homology = await HomologyForOrfsAsync(candidates, loaded, tierNames.Length);
    Console.WriteLine($"\n== The same, by a catalogue hit at E <= {Math.Pow(10, coveredLog10E):G2} ==");
    for (int t = 0; t < tierNames.Length; t++)
    {
        int tier = t;
        Row($"homology, {tierNames[tier]}", gi => [.. candidates[gi].Where(c => homology[(gi, c)][tier] <= coveredLog10E)]);
        Row($"homology or >= {lengthCut} codons, {tierNames[tier]}",
            gi => [.. candidates[gi].Where(c => homology[(gi, c)][tier] <= coveredLog10E || (c.End - c.Start) / 3 >= lengthCut)]);
    }

    var judged = results.Where(r => !r.Name.StartsWith("homology", StringComparison.Ordinal) || r.Name.EndsWith(tierNames[judgedTier], StringComparison.Ordinal)).ToList();
    var best = judged.Where(r => r.Name != "Prodigal" && r.Extra <= extraAllowed).OrderByDescending(r => r.Found).FirstOrDefault();
    Console.WriteLine($"\nRule (fixed before the run): an arm must find >= 90% of the annotated genes at <= {extraAllowed:F1} extra per gene, " +
        "and the whole route >= 85% right gene first.");
    Console.WriteLine(best.Name is null
        ? $"  no arm stays within {extraAllowed:F1} extra per gene: fail"
        : $"  best within the budget: {best.Name}, found {best.Found:P1}, extra {best.Extra:F2}, right gene first {best.First:P1}: " +
          $"{(best.Found >= 0.90 && best.First >= 0.85 ? "pass" : "fail")}");
}

// Right gene first, as every other check here measures it: each annotated protein against the arm's predicted genes of every test genome,
// its own gene being whichever prediction carries its stop.
double RightGeneFirst(List<int> list, Func<int, List<Cds>> arm) =>
    RightGenesFirst(list, arm).Values.Sum() / (double)Math.Max(1, list.Sum(gi => genomes[gi].Truth.Count));

// The same, as the number of such proteins per genome.
Dictionary<int, int> RightGenesFirst(List<int> list, Func<int, List<Cds>> arm)
{
    var pool = Pool.Of(list.Select(gi => (gi, arm(gi).Select(c => (c, c.GeneOf(genomes[gi].Records[c.Record]), genomes[gi].CodeOf[c.Record])))), Layer.Residue);
    var firsts = new Dictionary<int, int>();
    foreach (int gi in list)
    {
        firsts[gi] = 0;
        foreach (var t in genomes[gi].Truth)
        {
            string code = genomes[gi].CodeOf[t.Record];
            var protein = ZCurveGeneProfile.Translate(t.GeneOf(genomes[gi].Records[t.Record]), code);
            var query = new Query(gi, t, ZCurveCodonProfile.QueryFromProtein(protein, geneticCode: code),
                ZCurveResidueProfile.QueryFromProtein(protein, geneticCode: code), protein.Length);
            var others = pool.OtherScores(query, out double own, out bool ownIsCandidate);
            if (ownIsCandidate && Beats(own, others, tied: false)) firsts[gi]++;
        }
    }
    return firsts;
}

// Every ORF of >= 50 aa on both strands and in every frame, as a gene would be read: from its first in-frame ATG after the previous
// in-frame stop to its own stop. An ORF with no ATG is not a gene a scanning ribosome could start, so it isn't a candidate.
static List<Cds> CandidateOrfs(Genome genome)
{
    var found = new List<Cds>();
    foreach (var (id, record) in genome.Records)
    {
        string code = genome.CodeOf[id];
        foreach (bool reverse in new[] { false, true })
        {
            var strand = reverse ? ZCurveGeneProfile.CodingSequence(record, 0, record.Length, true) : record;
            for (int frame = 0; frame < 3; frame++)
            {
                int after = frame;
                for (int i = frame; i + 3 <= strand.Length; i += 3)
                {
                    if (!CodonTable.IsStop(strand, i, code)) continue;
                    int atg = -1;
                    for (int k = after; k + 3 <= i; k += 3)
                        if (strand[k] == 'A' && strand[k + 1] == 'T' && strand[k + 2] == 'G') { atg = k; break; }
                    if (atg >= 0 && (i - atg) / 3 >= ZCurveGeneProfile.MinResidues)
                        found.Add(reverse ? new Cds(id, record.Length - (i + 3), record.Length - atg, true) : new Cds(id, atg, i + 3, false));
                    after = i + 3;
                }
            }
        }
    }
    return found;
}

// Each candidate ORF's best catalogue hit as a log10 E, from one streamed pass over the residue layer, with the genome's own species
// (tier 0) or its genus too (tier 1) left out, exactly as --homology-starts scores a start.
async Task<Dictionary<(int Genome, Cds Cds), double[]>> HomologyForOrfsAsync(Dictionary<int, List<Cds>> candidates, List<int> list, int tiers)
{
    var taxa = new Dictionary<long, (long Source, string? Species, string? Genus)>();
    var sourceOf = new Dictionary<string, long>(StringComparer.Ordinal);
    await using (var command = dataSource.CreateCommand(
        "select r.id, r.source_id, r.tax_species, r.tax_genus, s.accession from sequence_record r join sequence_source s on s.id = r.source_id"))
    await using (var reader = await command.ExecuteReaderAsync())
        while (await reader.ReadAsync())
        {
            taxa[reader.GetInt64(0)] = (reader.GetInt64(1), reader.IsDBNull(2) ? null : reader.GetString(2), reader.IsDBNull(3) ? null : reader.GetString(3));
            sourceOf[reader.GetString(4)] = reader.GetInt64(1);
        }
    var ownTaxon = list.ToDictionary(gi => gi, gi =>
    {
        long source = sourceOf[genomes[gi].Accession];
        var records = taxa.Values.Where(t => t.Source == source).ToList();
        return (Source: source, Species: records.Select(t => t.Species).FirstOrDefault(s => s is not null),
            Genus: records.Select(t => t.Genus).FirstOrDefault(g => g is not null));
    });

    var keys = new List<(int Genome, Cds Cds)>();
    var queries = new List<HomologyQuery>();
    foreach (int gi in list)
        foreach (var cds in candidates[gi])
        {
            string code = genomes[gi].CodeOf[cds.Record];
            string gene = cds.GeneOf(genomes[gi].Records[cds.Record]);
            var axes = ZCurveResidueProfile.FeaturesFromGene(gene, code);
            int residues = ZCurveGeneProfile.Translate(gene, code).Length;
            var query = new ProteinQuery(axes, residues, null, ProteinQuery.StandardCode, GeneLayer.Residue);
            keys.Add((gi, cds));
            queries.Add(new HomologyQuery(keys.Count - 1, 0, residues, ZCurveResidueProfile.QueryFromFeatures(axes), ProteinSearch.CandidateRule(query),
                GeneProfiles.BucketsFor(residues, ProteinSearch.LengthBand), ownTaxon[gi]));
        }
    var byBucket = queries.SelectMany((q, i) => q.Buckets.Select(b => (Bucket: b, Query: i))).GroupBy(p => p.Bucket)
        .ToDictionary(g => g.Key, g => g.Select(p => p.Query).ToArray());
    Console.WriteLine($"\n{queries.Count:N0} candidate ORFs as catalogue queries, {byBucket.Count} buckets");

    var rows = new BlockingCollection<(long Id, int Bucket, byte[] Payload)>(256);
    var watch = Stopwatch.StartNew();
    var workers = Enumerable.Range(0, Environment.ProcessorCount).Select(_ => Task.Run(() =>
    {
        var best = new double[queries.Count, tiers];
        var scored = new long[queries.Count, tiers];
        for (int q = 0; q < queries.Count; q++) for (int t = 0; t < tiers; t++) best[q, t] = double.NegativeInfinity;
        var genes = Array.Empty<ZCurveGeneProfile.Gene>();
        int current = 0;
        bool genusKept = false;
        Action<ZCurveGeneProfile.Gene, double> keep = (gene, score) =>
        {
            scored[current, 0]++;
            if (score > best[current, 0]) best[current, 0] = score;
            if (!genusKept) return;
            scored[current, 1]++;
            if (score > best[current, 1]) best[current, 1] = score;
        };
        foreach (var (id, bucket, payload) in rows.GetConsumingEnumerable())
        {
            if (!byBucket.TryGetValue(bucket, out var inBucket)) continue;
            int geneCount = ZCurveGeneProfile.GeneCountOf(payload);
            if (genes.Length < geneCount) genes = new ZCurveGeneProfile.Gene[geneCount];
            var row = taxa[id];
            foreach (int q in inBucket)
            {
                var own = queries[q].Own;
                if (row.Source == own.Source || (own.Species is not null && row.Species == own.Species)) continue;
                current = q;
                genusKept = own.Genus is null || row.Genus != own.Genus;
                ZCurveResidueProfile.ScoreRow(payload, queries[q].Packed, genes, queries[q].Rule, keep);
            }
        }
        return (best, scored);
    })).ToArray();
    long read = 0;
    await using (var command = dataSource.CreateCommand(
        $"select sequence_id, bucket, payload from {GeneProfiles.TableOf(GeneLayer.Residue)} where bucket = any($1) and window_count > 0"))
    {
        command.CommandTimeout = 0;
        command.Parameters.AddWithValue(byBucket.Keys.Select(b => (short)b).ToArray());
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync())
        {
            rows.Add((reader.GetInt64(0), reader.GetInt16(1), reader.GetFieldValue<byte[]>(2)));
            if (++read % 200_000 == 0) Console.WriteLine($"  {read:N0} rows read, {watch.Elapsed.TotalMinutes:F1} min");
        }
    }
    rows.CompleteAdding();
    var perWorker = await Task.WhenAll(workers);
    Console.WriteLine($"Scoring pass: {read:N0} rows, {watch.Elapsed.TotalMinutes:F1} min");

    var nullModel = await ProteinScoreNull.LoadAsync(dataSource, GeneLayer.Residue)
        ?? throw new InvalidOperationException("No residue protein null is stored: run build-protein-null.");
    var result = new Dictionary<(int Genome, Cds Cds), double[]>();
    for (int q = 0; q < queries.Count; q++)
    {
        var perTier = new double[tiers];
        for (int t = 0; t < tiers; t++)
        {
            double score = perWorker.Max(w => w.best[q, t]);
            long count = perWorker.Sum(w => w.scored[q, t]);
            perTier[t] = count == 0 || double.IsNegativeInfinity(score) ? double.NaN
                : nullModel.Assess(queries[q].Residues, score, count)?.Log10E ?? double.NaN;
        }
        result[keys[q]] = perTier;
    }
    return result;
}

// The genome's RefSeq-annotated CDS, as a set of coordinates to compare PATRIC's with; empty when BV-BRC has none.
async Task<HashSet<Cds>> RefSeqCdsAsync(string accession)
{
    var found = new HashSet<Cds>();
    try
    {
        using var response = await SendAsync($"https://www.bv-brc.org/api/genome_feature/?and(eq(genome_id,{accession}),eq(feature_type,CDS),eq(annotation,RefSeq))" +
            "&select(accession,start,end,strand)&sort(+feature_id)&limit(25000)", "application/json");
        using var document = JsonDocument.Parse(await response.Content.ReadAsStringAsync());
        foreach (var f in document.RootElement.EnumerateArray())
            found.Add(new Cds(f.TryGetProperty("accession", out var a) ? a.GetString() ?? "" : "", f.GetProperty("start").GetInt32() - 1,
                f.GetProperty("end").GetInt32(), f.TryGetProperty("strand", out var s) && s.GetString() == "-"));
    }
    catch (Exception e) when (e is HttpRequestException or IOException or TaskCanceledException or JsonException)
    {
        Console.WriteLine($"   RefSeq CDS of {accession} failed: {e.Message}");
    }
    return found;
}

// Up to `count` BV-BRC genomes of eukaryote-infecting RNA virus families that have a codon gene layer, in seeded order.
async Task<List<int>> LoadEukaryoticVirusesAsync(string[] families, int count)
{
    var picked = new List<(string Accession, Dictionary<string, string> CodeOf, string Family)>();
    await using (var command = dataSource.CreateCommand(
        "select s.accession, array_agg(r.record_id), min(coalesce(r.tax_family, '')) from sequence_source s join sequence_record r on r.source_id = s.id " +
        "where s.provider = 'BV-BRC' and s.owner_id is null and r.kind = 'virus' and r.tax_family = any($1) " +
        "group by s.id, s.accession having bool_and(exists (select 1 from gene_profile_codon g where g.sequence_id = r.id)) " +
        "and not bool_or(exists (select 1 from gene_name n where n.sequence_id = r.id and n.source = 'predicted')) " +
        "order by md5(s.accession || $2) limit $3"))
    {
        command.Parameters.AddWithValue(families);
        command.Parameters.AddWithValue(seed.ToString(CultureInfo.InvariantCulture));
        command.Parameters.AddWithValue(count);
        await using var reader = await command.ExecuteReaderAsync();
        while (await reader.ReadAsync())
            picked.Add((reader.GetString(0), reader.GetFieldValue<string[]>(1).ToDictionary(r => r, _ => ZCurveGeneProfile.standardCode, StringComparer.Ordinal), reader.GetString(2)));
    }
    var added = new List<int>();
    var downloads = new Genome?[picked.Count];
    await Parallel.ForAsync(0, picked.Count, new ParallelOptions { MaxDegreeOfParallelism = 6 }, async (n, _) =>
        downloads[n] = await LoadGenomeAsync(picked[n].Accession, "virus", picked[n].CodeOf, picked[n].Family, train: false));
    foreach (var genome in downloads.OfType<Genome>())
    {
        genomes.Add(genome);
        added.Add(genomes.Count - 1);
        Console.WriteLine($"  eukaryotic virus {genome.Accession,-14} {genome.Family,-18} {genome.Bases,8:N0} bp {genome.Truth.Count,4} genes");
    }
    return added;
}

// Prodigal's site per judged gene, or -1 when it has no gene on that stop.
async Task<int[]> ProdigalPicksOnSitesAsync(IReadOnlyList<(int Genome, Cds Truth, List<Site> Sites)> rows)
{
    Console.WriteLine("\nRunning Prodigal ...");
    var byStop = new Dictionary<int, Dictionary<(string Record, bool Reverse, int Stop), Cds>>();
    foreach (int gi in rows.Select(s => s.Genome).Distinct())
        byStop[gi] = (await ProdigalAsync(genomes[gi])).GroupBy(c => c.StopKey).ToDictionary(g => g.Key, g => g.First());
    return rows.Select(s => byStop[s.Genome].TryGetValue(s.Truth.StopKey, out var p)
        ? s.Sites.FindIndex(c => c.Cds.Start == p.Start && c.Cds.End == p.End) : -1).ToArray();
}

// The genome's long ORFs that read as coding under its own model: what it trains its start model on, with no annotation.
static List<Cds> LongOrfsOf(Genome genome, double[] hexamer)
{
    int minCodons = genome.Bases >= 200_000 ? 300 : 100;
    var found = new List<Cds>();
    foreach (var (id, record) in genome.Records)
    {
        string code = genome.CodeOf[id];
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
                        if (open >= 0 && (i - open) / 3 >= minCodons)
                        {
                            double sum = 0;
                            int steps = 0;
                            for (int k = open; k + 6 <= i; k += 3, steps++) sum += HexamerScore(hexamer, strand, k);
                            if (steps > 0 && sum / steps > 0)
                                found.Add(reverse ? new Cds(id, record.Length - (i + 3), record.Length - open, true) : new Cds(id, open, i + 3, false));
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

// Every in-frame start of the ORF ending at anchor's stop, as --starts builds them, with only what the unified model reads: the DNA
// around the start, the start's place in the list, its distance from the strand's 5' end, and the coding log-odds it adds.
List<Site> SitesOf(Genome genome, Cds anchor, Cds? truth, (double[] Hexamer, double[] Codon) coding)
{
    var record = genome.Records[anchor.Record];
    string code = genome.CodeOf[anchor.Record];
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
    var sites = new List<Site>();
    int last = positions.Count > 0 ? positions[^1] : at;
    for (int n = 0; n < positions.Count; n++)
    {
        int i = positions[n];
        var cds = anchor.Reverse ? new Cds(anchor.Record, anchor.Start, anchor.End + 3 * up - i, true) : new Cds(anchor.Record, anchor.Start - 3 * up + i, anchor.End, false);
        // ln P of a chain of codons: the first one, then each hexamer less the codon it shares with the one before, so no codon counts twice.
        double once = CodonScore(coding.Codon, extended, i), twice = 0;
        for (int k = i; k < last && k + 6 <= extended.Length; k += 3)
        {
            double pair = HexamerScore(coding.Hexamer, extended, k);
            twice += pair;
            once += pair - CodonScore(coding.Codon, extended, k);
        }
        int from = Math.Max(0, i - contextFlank);
        sites.Add(new Site(cds, truth is { } t && t == cds, extended[from..Math.Min(extended.Length, i + contextFlank)], i - from, n,
            cds.Reverse ? record.Length - cds.End : cds.Start, once, twice));
    }
    return sites;
}

static string SiteWindow(Site site, int flank) => site.Context[Math.Max(0, site.At - flank)..Math.Min(site.Context.Length, site.At + flank)];

static string FoldWindow(StartCandidate c, int flank) => c.Context[Math.Max(0, c.At - flank)..Math.Min(c.Context.Length, c.At + flank)];

// Minimum free energy (kcal/mol) of each distinct window, from RNAfold in a throwaway container; T is read as U.
async Task<Dictionary<string, double>> FoldAsync(IEnumerable<string> windows) =>
    (await ViennaAsync("RNAfold", windows.Distinct())).ToDictionary(p => p.Key, p => p.Value.Energy, StringComparer.Ordinal);

// One ViennaRNA program (RNAfold, or RNAcofold with "a&b" inputs) over distinct inputs: each one's MFE structure and energy.
async Task<Dictionary<string, (string Structure, double Energy)>> ViennaAsync(string program, IEnumerable<string> inputs)
{
    var distinct = inputs.Distinct().ToList();
    var watch = Stopwatch.StartNew();
    var start = new ProcessStartInfo("docker", ["run", "--rm", "-i", "--entrypoint", program, rnafoldImage, "--noPS", $"--jobs={Environment.ProcessorCount}"])
    {
        RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false,
        StandardInputEncoding = new UTF8Encoding(false),
    };
    using var process = Process.Start(start)!;
    process.StandardInput.NewLine = "\n";
    var results = new (string Structure, double Energy)[distinct.Count];
    Array.Fill(results, ("", double.NaN));
    var reading = Task.Run(async () =>
    {
        int current = -1;
        while (await process.StandardOutput.ReadLineAsync() is { } line)
        {
            if (line.StartsWith('>')) current = int.Parse(line.AsSpan(1), CultureInfo.InvariantCulture);
            else if (current >= 0 && line.EndsWith(')') && line.LastIndexOf(" (", StringComparison.Ordinal) is int open and > 0)
                results[current] = (line[..open], double.Parse(line[(open + 2)..^1].Trim(), CultureInfo.InvariantCulture));
        }
    });
    var errors = process.StandardError.ReadToEndAsync();
    for (int n = 0; n < distinct.Count; n++)
    {
        await process.StandardInput.WriteLineAsync(">" + n.ToString(CultureInfo.InvariantCulture));
        await process.StandardInput.WriteLineAsync(distinct[n].Replace('T', 'U'));
    }
    process.StandardInput.Close();
    await reading;
    await process.WaitForExitAsync();
    if (process.ExitCode != 0) throw new InvalidOperationException($"{program} failed: {await errors}");
    int missing = results.Count(r => double.IsNaN(r.Energy));
    if (missing > 0) throw new InvalidOperationException($"{program} gave no energy for {missing} of {distinct.Count} inputs.");
    Console.WriteLine($"\n{program}: {distinct.Count:N0} inputs in {watch.Elapsed.TotalMinutes:F1} min");
    return Enumerable.Range(0, distinct.Count).ToDictionary(n => distinct[n], n => results[n], StringComparer.Ordinal);
}

// The best ungapped duplex between the 22 nt before the start codon and the 16S rRNA 3' end: [best dG, best dG with a spacer of 5-10 nt,
// spacer of the best <= 4, 5-10, >= 11]. dG is the sum of nearest-neighbour stacks (Turner 2004, kcal/mol), 0 when nothing pairs.
static double[] ShineDalgarno(string context, int at)
{
    const string antiSd = "AUUCCUCCACUAG";   // 16S rRNA 3' end, read 3' -> 5' so it lies antiparallel under the mRNA
    double best = 0, bestAligned = 0;
    int bestSpacer = -1;
    for (int p = Math.Max(0, at - 22); p < at - 2; p++)
        for (int a = 0; a < antiSd.Length; a++)
        {
            double energy = 0;
            for (int j = 0; p + j < at - 2 && a + j < antiSd.Length; j++)
            {
                char x = Rna(context[p + j]), y = antiSd[a + j];
                if (!Pairs(x, y)) break;
                if (j == 0) continue;
                energy += Stack(Rna(context[p + j - 1]), x, antiSd[a + j - 1], y);
                int spacer = at - (p + j + 1);
                if (energy < best) (best, bestSpacer) = (energy, spacer);
                if (spacer is >= 5 and <= 10 && energy < bestAligned) bestAligned = energy;
            }
        }
    return [best, bestAligned, bestSpacer is >= 0 and <= 4 ? 1 : 0, bestSpacer is >= 5 and <= 10 ? 1 : 0, bestSpacer >= 11 ? 1 : 0];

    static char Rna(char b) => b == 'T' ? 'U' : b;
    static bool Pairs(char x, char y) => (x, y) is ('A', 'U') or ('U', 'A') or ('G', 'C') or ('C', 'G') or ('G', 'U') or ('U', 'G');
    // 5'-x1 x2-3' on the mRNA over 3'-y1 y2-5' on the rRNA; a stack and its 180-degree rotation (5'-y2 y1-3' / 3'-x2 x1-5') are equal.
    static double Stack(char x1, char x2, char y1, char y2)
    {
        if (IsWobble(x1, y1) || IsWobble(x2, y2)) return -1.3;
        return Turner(string.Concat(x1, x2, y1, y2)) ?? Turner(string.Concat(y2, y1, x2, x1)) ?? 0;
    }
    static bool IsWobble(char x, char y) => (x, y) is ('G', 'U') or ('U', 'G');
    static double? Turner(string key) => key switch
    {
        "AAUU" => -0.93, "AUUA" => -1.10, "UAAU" => -1.33, "CUGA" => -2.08, "CAGU" => -2.11,
        "GUCA" => -2.24, "GACU" => -2.35, "CGGC" => -2.36, "GGCC" => -3.26, "GCCG" => -3.42, _ => null,
    };
}

static double PairedAuc(IEnumerable<(int Genome, Cds Truth, List<StartCandidate> Candidates)> sets, Func<StartCandidate, double> value, bool nearOnly)
{
    double wins = 0;
    long pairs = 0;
    foreach (var (_, _, candidates) in sets)
    {
        int k = candidates.FindIndex(c => c.IsTrue);
        if (k < 0) continue;
        double own = value(candidates[k]);
        for (int j = 0; j < candidates.Count; j++)
        {
            if (j == k || (nearOnly && Math.Abs(j - k) != 1)) continue;
            double other = value(candidates[j]);
            wins += own > other ? 1 : own == other ? 0.5 : 0;
            pairs++;
        }
    }
    return pairs == 0 ? double.NaN : wins / pairs;
}

static string[] FeatureNames()
{
    string[] moments = ["mean", "trend", "curv"];
    string[] axes = ["x", "y", "z"];
    string[] groups = ["LVIMC", "AGSTP", "FYW", "EDNQ"];
    return
    [
        .. from p in new[] { "1", "2" } from m in moments from a in axes select $"{a}{p} {m}",
        .. from a in axes from b in axes select $"{a}1*{b}2",
        .. from m in moments from g in groups select $"{g} {m}",
        "helix moment", "strand moment",
    ];
}

// Each window's deviation from its gene's own mean (in sd of the number over all windows of the set), averaged per window position.
// With residue: the 41 numbers, showing all of the 14; else the 27, showing the top 10.
void WindowPattern(bool residue = false)
{
    var names = FeatureNames();
    int features = residue ? ZCurveResidueProfile.FeatureCount : ZCurveCodonProfile.FeatureCount;
    Func<string, string, double[]> featuresOf = residue ? ZCurveResidueProfile.FeaturesFromGene : ZCurveCodonProfile.FeaturesFromGene;
    var shown = residue ? Enumerable.Range(ZCurveCodonProfile.FeatureCount, ZCurveResidueProfile.ResidueCount).ToArray() : Enumerable.Range(0, features).ToArray();
    int top = residue ? shown.Length : 10;
    Console.WriteLine($"\n== What annotated genes share along their windows: each window minus its gene's mean, in sd; {(residue ? "the 14" : "top 10 numbers")} by window 1 ==");
    foreach (var (group, member) in new (string, Func<Genome, bool>)[] { ("bacteria + archaea", g => g.Kind != "virus"), ("viruses", g => g.Kind == "virus") })
        foreach (bool longGenes in new[] { false, true })
        {
            var genes = genomes.Where(member).SelectMany(g => g.Truth.Select(t => (Gene: t.GeneOf(g.Records[t.Record]), Code: g.CodeOf[t.Record]))
                    .Where(x => x.Gene.Length / 3 - 1 >= ZCurveGeneProfile.LongResidues == longGenes)
                    .Select(x => featuresOf(x.Gene, x.Code)))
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
            Console.WriteLine($"{"number",-14} " + string.Join(" ", columns.Select(c => $"{c,7}")) + $" {"t (w1)",8}");
            foreach (int f in shown.OrderByDescending(f => Math.Abs(deviation[0, f])).Take(top))
            {
                double spread = Math.Sqrt(Math.Max(1e-12, firstSquares[f] - deviation[0, f] * deviation[0, f]));
                Console.WriteLine($"{names[f],-14} " + string.Join(" ", Enumerable.Range(0, columns.Length).Select(c => $"{deviation[c, f],7:F3}")) +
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
        var windows = ZCurveResidueProfile.FeaturesFromGene(extended[i..], code);
        var order = OrderFeatures(windows);
        int from = Math.Max(0, i - contextFlank);
        list.Add(new StartCandidate(cds, truth is { } t && t == cds, RegionFeatures(extended, i, n, first), order[..ZCurveCodonProfile.FeatureCount], order,
            windows[ZCurveCodonProfile.FeatureCount..ZCurveResidueProfile.FeatureCount], LeadFeatures(extended, i, code),
            extended[from..Math.Min(extended.Length, i + contextFlank)], i - from));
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

// Window 1 minus the other windows' mean, for the 41 numbers; the first 27 are the codon profile's (ZCurveResidueProfile keeps them first).
static double[] OrderFeatures(double[] windows)
{
    const int features = ZCurveResidueProfile.FeatureCount;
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

// The first 30 residues of the protein a start would give, its own start residue left out: upstream of the real start they are
// translated non-coding DNA, downstream the protein's inside. The five groups' shares, KRH in the first 10 (a signal peptide's positive
// N-region), mean Kyte-Doolittle hydropathy, the most hydrophobic 11-residue stretch (its core), and the hydrophobic moment at 100 and
// 180 degrees per residue over 11 residues, centred, as ZCurveResidueProfile computes it.
static double[] LeadFeatures(string extended, int i, string code)
{
    const int residues = 30, half = 5, stretch = 11;
    const string hydropathyOrder = "ARNDCQEGHILKMFPSTWYV";
    double[] kyteDoolittle = [1.8, -4.5, -3.5, -3.5, 2.5, -3.5, -3.5, -0.4, -3.2, 4.5, 3.8, -3.9, 1.9, 2.8, -1.6, -0.8, -0.7, -0.9, -1.3, 4.2];
    string[] groups = ["LVIMC", "AGSTP", "FYW", "EDNQ", "KRH"];
    double[] periods = [100 * Math.PI / 180, Math.PI];
    var protein = ZCurveGeneProfile.Translate(extended.Substring(i, Math.Min(3 * (residues + 1), (extended.Length - i) / 3 * 3)), code)[1..];
    int n = protein.Length;
    var hydropathy = protein.Select(c => hydropathyOrder.IndexOf(c) is int k && k >= 0 ? kyteDoolittle[k] : 0).ToArray();
    var features = new List<double>();
    foreach (var group in groups) features.Add(protein.Count(group.Contains) / (double)n);
    features.Add(protein.Take(10).Count(groups[4].Contains) / 10.0);
    features.Add(hydropathy.Average());
    double best = double.NegativeInfinity;
    for (int s = 0; s + stretch <= n; s++) best = Math.Max(best, hydropathy.Skip(s).Take(stretch).Average());
    features.Add(best);
    foreach (double period in periods)
    {
        double moment = 0;
        for (int r = 0; r < n; r++)
        {
            int from = Math.Max(0, r - half), to = Math.Min(n, r + half + 1);
            double mean = 0;
            for (int j = from; j < to; j++) mean += hydropathy[j] / (to - from);
            double re = 0, im = 0;
            for (int j = from; j < to; j++)
            {
                re += (hydropathy[j] - mean) * Math.Cos(period * j);
                im += (hydropathy[j] - mean) * Math.Sin(period * j);
            }
            moment += Math.Sqrt(re * re + im * im) / (to - from) / n;
        }
        features.Add(moment);
    }
    return [.. features];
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

// Vgas's genes of >= 50 aa per genome, every record in one throwaway container that runs them one by one.
async Task<Dictionary<int, List<Cds>>> VgasAsync(List<int> list, string[] options)
{
    var records = list.SelectMany(gi => genomes[gi].Records.Select(r => (Genome: gi, Id: r.Key, Bases: r.Value))).ToList();
    var start = new ProcessStartInfo("docker", ["run", "--rm", "-i", "--network", "none", "--read-only", "--tmpfs", "/tmp", vgasImage, .. options])
    {
        RedirectStandardInput = true, RedirectStandardOutput = true, RedirectStandardError = true, UseShellExecute = false,
        StandardInputEncoding = new UTF8Encoding(false),
    };
    using var process = Process.Start(start)!;
    process.StandardInput.NewLine = "\n";
    var output = process.StandardOutput.ReadToEndAsync();
    var errors = process.StandardError.ReadToEndAsync();
    foreach (var (_, id, bases) in records)
    {
        await process.StandardInput.WriteLineAsync(">" + id);
        for (int i = 0; i < bases.Length; i += 80) await process.StandardInput.WriteLineAsync(bases.AsMemory(i, Math.Min(80, bases.Length - i)));
    }
    process.StandardInput.Close();
    await process.WaitForExitAsync();
    if (process.ExitCode != 0) throw new InvalidOperationException($"Vgas failed: {await errors}");

    var genes = list.ToDictionary(gi => gi, _ => new List<Cds>());
    int answered = 0, silent = 0, silentWithTruth = 0, noStop = 0, misframed = 0;
    var messages = new Dictionary<string, int>();
    var at = records[0];
    foreach (var line in (await output).Split('\n', StringSplitOptions.RemoveEmptyEntries))
    {
        var fields = line.Split((char[]?)null, StringSplitOptions.RemoveEmptyEntries);
        if (line[0] == '>')
        {
            at = records[int.Parse(fields[0][1..], CultureInfo.InvariantCulture) - 1];
            answered++;
            if (fields[1] == "0") continue;
            silent++;
            if (genomes[at.Genome].Truth.Any(t => t.Record == at.Id)) silentWithTruth++;
        }
        else if (line[0] == '#') messages[line.Trim()] = messages.GetValueOrDefault(line.Trim()) + 1;
        else
        {
            var cds = new Cds(at.Id, int.Parse(fields[1], CultureInfo.InvariantCulture) - 1, int.Parse(fields[2], CultureInfo.InvariantCulture), fields[3] == "-");
            if ((cds.End - cds.Start) % 3 != 0) { misframed++; continue; }
            string gene = cds.GeneOf(at.Bases), code = genomes[at.Genome].CodeOf[at.Id];
            if (!CodonTable.IsStop(gene, gene.Length - 3, code)) noStop++;
            if (ZCurveGeneProfile.Translate(gene, code).Length >= ZCurveGeneProfile.MinResidues) genes[at.Genome].Add(cds);
        }
    }
    if (answered != records.Count) throw new InvalidOperationException($"Vgas answered for {answered} of {records.Count} records: {await errors}");
    Console.WriteLine($"  Vgas [{string.Join(' ', options)}]: {records.Count} records, {genes.Values.Sum(g => g.Count):N0} genes; no answer for {silent} " +
        $"({silentWithTruth} with annotated genes); {noStop} without a stop codon, {misframed} not a multiple of 3");
    foreach (var (message, count) in messages.OrderByDescending(m => m.Value).Take(4)) Console.WriteLine($"    {count} x {message}");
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

// Context: the coding-strand DNA from 40 nt before the start to 40 nt after it (less at a record's edge); At: the start's place in it.
internal sealed record StartCandidate(Cds Cds, bool IsTrue, double[] Region, double[] Order, double[] Order41, double[] First14, double[] Lead,
    string Context, int At);

// One candidate start for the unified model: Context is the coding-strand DNA around it (At is its place in it), Index its place among
// the ORF's starts, FromEnd its distance from the strand's 5' end, Coding the in-frame hexamer log-odds it adds over the last candidate.
internal sealed record Site(Cds Cds, bool IsTrue, string Context, int At, int Index, int FromEnd, double Coding, double CodingTwice);

// How the unified model reads two of its terms; false is the form it was built with (see --unified-starts in the header).
internal sealed record StartScoring(bool CodonsOnce, bool PlaceAsPrior);

// What the unified model reads at a start, all discrete: the bases the ribosome contacts (Kozak's -3 and +4 among them, and whatever
// upstream box a leaderless genome uses), the start codon, the Shine-Dalgarno duplex and its spacer, the fold, the distance to the
// nearest upstream stop (coupling in an operon, where the start overlaps the stop before it), its place among the ORF's starts (how many
// starts a scanning ribosome would pass first) and its distance from the strand's 5' end (for an RNA virus, the mRNA's own end).
internal static class StartFeatures
{
    public static readonly int[] Positions = [.. Enumerable.Range(-30, 30), .. Enumerable.Range(3, 12)];

    public const int ShineDalgarnoFeature = 1, PlaceFeature = 5;

    public static readonly int[] Cardinalities = [3, 7, 4, 6, 5, 4, 4, .. Positions.Select(_ => 5)];

    // The same features with more discrete ones appended, for the pieces --chase adds (the gene's length, the gene called before it).
    public static int[] CardinalitiesWith(params int[] extras) => [.. Cardinalities, .. extras];

    public static int[] Of(Site site, double[] shineDalgarno, double fold)
    {
        var values = new int[Cardinalities.Length];
        values[0] = site.Context.Substring(site.At, 3) switch { "ATG" => 0, "GTG" => 1, _ => 2 };
        values[ShineDalgarnoFeature] = shineDalgarno[1] switch { 0 => 0, > -3 => 1, > -5 => 2, > -7 => 3, > -9 => 4, > -12 => 5, _ => 6 };
        values[2] = shineDalgarno[2] > 0 ? 1 : shineDalgarno[3] > 0 ? 2 : shineDalgarno[4] > 0 ? 3 : 0;
        values[3] = fold switch { > -4 => 0, > -8 => 1, > -12 => 2, > -16 => 3, > -22 => 4, _ => 5 };
        values[4] = UpstreamStop(site) switch { < 0 => 4, <= 3 => 0, <= 10 => 1, <= 25 => 2, <= 40 => 3, _ => 4 };
        values[PlaceFeature] = Math.Min(site.Index, 3);
        values[6] = site.FromEnd switch { < 50 => 0, < 200 => 1, < 1000 => 2, _ => 3 };
        for (int p = 0; p < Positions.Length; p++)
        {
            int at = site.At + Positions[p];
            values[7 + p] = at >= 0 && at < site.Context.Length
                ? site.Context[at] switch { 'A' => 0, 'C' => 1, 'G' => 2, 'T' => 3, _ => 4 } : 4;
        }
        return values;
    }

    // Nucleotides from the nearest stop codon upstream, in any frame, to the start; -1 when there is none in the context.
    private static int UpstreamStop(Site site)
    {
        for (int p = site.At - 3; p >= 0; p--)
            if (site.Context[p] == 'T' && (site.Context[p + 1] == 'A' && site.Context[p + 2] is 'A' or 'G' || site.Context[p + 1] == 'G' && site.Context[p + 2] == 'A'))
                return site.At - (p + 3);
        return -1;
    }
}

// Counts of each feature's values, so one set of them is a naive-Bayes model after smoothing.
internal sealed class FeatureCounts
{
    public FeatureCounts(int[] cardinalities) => Values = [.. cardinalities.Select(c => new double[c])];

    public double[][] Values { get; }

    public void Add(int[] features, double weight)
    {
        for (int f = 0; f < features.Length; f++) Values[f][features[f]] += weight;
    }

    public void AddScaled(FeatureCounts other, double factor)
    {
        for (int f = 0; f < Values.Length; f++)
            for (int v = 0; v < Values[f].Length; v++) Values[f][v] += factor * other.Values[f][v];
    }

    // ln P(value | feature), add-one smoothed, so an unseen value is small but never impossible.
    public double[][] LogProbabilities() =>
        [.. Values.Select(counts => { double total = counts.Sum() + counts.Length; return counts.Select(c => Math.Log((c + 1) / total)).ToArray(); })];
}

internal sealed record GroupPrior(FeatureCounts[] Positive, FeatureCounts Background, int Sets);

// The unified start model of one genome: for each way a ribosome arrives, how a real start's features differ from the other candidates'.
// A start's score is the log of the mixture over the components, so a genome that mixes modes keeps both.
internal sealed class UnifiedStartModel
{
    private readonly FeatureCounts[] positive;
    private readonly FeatureCounts background;
    private double[][][] positiveLog;
    private double[][] backgroundLog;

    public UnifiedStartModel(int components, int[] cardinalities, StartScoring scoring)
    {
        Scoring = scoring;
        positive = [.. Enumerable.Range(0, components).Select(_ => new FeatureCounts(cardinalities))];
        background = new FeatureCounts(cardinalities);
        positiveLog = [.. positive.Select(p => p.LogProbabilities())];
        backgroundLog = background.LogProbabilities();
        Pi = [.. Enumerable.Repeat(1.0 / components, components)];
    }

    public StartScoring Scoring { get; }

    public double[] Pi { get; private set; }

    // One M step: the picked start of each gene counts towards every component by its responsibility, the others towards the background.
    public void Learn(IEnumerable<(int[] Pick, double[] Responsibility, IEnumerable<int[]> Others)> genes, GroupPrior? prior, int priorTarget)
    {
        foreach (var counts in positive) Array.ForEach(counts.Values, v => Array.Clear(v));
        Array.ForEach(background.Values, v => Array.Clear(v));
        var weight = new double[positive.Length];
        int sets = 0;
        foreach (var (pick, responsibility, others) in genes)
        {
            for (int m = 0; m < positive.Length; m++)
            {
                positive[m].Add(pick, responsibility[m]);
                weight[m] += responsibility[m];
            }
            foreach (var other in others) background.Add(other, 1);
            sets++;
        }
        if (prior is { Sets: > 0 } && sets < priorTarget)
        {
            double factor = (priorTarget - sets) / (double)prior.Sets;
            for (int m = 0; m < positive.Length; m++)
            {
                positive[m].AddScaled(prior.Positive[m], factor);
                weight[m] += factor * prior.Positive[m].Values[0].Sum();
            }
            background.AddScaled(prior.Background, factor);
        }
        double total = weight.Sum();
        Pi = total > 0 ? [.. weight.Select(w => Math.Max(1e-6, w / total))] : [.. Enumerable.Repeat(1.0 / positive.Length, positive.Length)];
        positiveLog = [.. positive.Select(p => p.LogProbabilities())];
        backgroundLog = background.LogProbabilities();
        if (!Scoring.PlaceAsPrior) return;
        // The place is a prior, not evidence: picked over all candidates at that place, not picked over rejected.
        var every = background.Values[StartFeatures.PlaceFeature].Select((v, k) => v + positive.Sum(p => p.Values[StartFeatures.PlaceFeature][k])).ToArray();
        backgroundLog[StartFeatures.PlaceFeature] = [.. every.Select(v => Math.Log((v + 1) / (every.Sum() + every.Length)))];
    }

    public GroupPrior AddTo(GroupPrior counts)
    {
        for (int m = 0; m < positive.Length; m++) counts.Positive[m].AddScaled(positive[m], 1);
        counts.Background.AddScaled(background, 1);
        return counts with { Sets = counts.Sets + 1 };
    }

    public double Score(int[] features)
    {
        double best = double.NegativeInfinity, sum = 0;
        var logOdds = new double[positive.Length];
        for (int m = 0; m < positive.Length; m++)
        {
            logOdds[m] = Math.Log(Pi[m]) + LogOdds(m, features);
            best = Math.Max(best, logOdds[m]);
        }
        for (int m = 0; m < positive.Length; m++) sum += Math.Exp(logOdds[m] - best);
        return best + Math.Log(sum);
    }

    public double[] Responsibility(int[] features)
    {
        var shares = new double[positive.Length];
        double best = double.NegativeInfinity;
        for (int m = 0; m < positive.Length; m++)
        {
            shares[m] = Math.Log(Pi[m]) + LogOdds(m, features);
            best = Math.Max(best, shares[m]);
        }
        double total = 0;
        for (int m = 0; m < shares.Length; m++) { shares[m] = Math.Exp(shares[m] - best); total += shares[m]; }
        for (int m = 0; m < shares.Length; m++) shares[m] /= total;
        return shares;
    }

    private double LogOdds(int component, int[] features)
    {
        double sum = 0;
        for (int f = 0; f < features.Length; f++) sum += positiveLog[component][f][features[f]] - backgroundLog[f][features[f]];
        return sum;
    }
}

internal enum Layer { Codon, Residue }

internal sealed record HomologyQuery(int Set, int Start, int Residues, sbyte[] Packed, Func<ZCurveGeneProfile.Gene, bool> Rule,
    int[] Buckets, (long Source, string? Species, string? Genus) Own);

internal sealed record Query(int Genome, Cds Cds, sbyte[] Profile, sbyte[] ResidueProfile, int Residues)
{
    public int Windows => Profile.Length / ZCurveCodonProfile.QueryStride;
}

internal sealed record Orf(Cds Cds, bool Coding, double[] Codon, double[] Residue, double[] Third, double Gc, int Length)
{
    // The 41 window means; the codon profile's 27 are their first 27, the same numbers ZCurveCodonProfile.FeaturesFromGene gives.
    public static Orf Of(Cds cds, string gene, string code, bool coding)
    {
        var windows = ZCurveResidueProfile.FeaturesFromGene(gene, code);
        int count = windows.Length / ZCurveResidueProfile.FeatureCount;
        var residue = new double[ZCurveResidueProfile.FeatureCount];
        for (int w = 0; w < count; w++)
            for (int f = 0; f < residue.Length; f++) residue[f] += windows[w * residue.Length + f] / count;
        var codon = residue[..ZCurveCodonProfile.FeatureCount];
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
        return new Orf(cds, coding, codon, residue, third, gc, gene.Length);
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

// A set of genes as ProteinSearch sees them: one profile per gene (codon or residue layer), sorted by length so a short query reads only
// its 10% band. A gene may come in several versions (other starts, the same stop): its score is its best version's, and no version
// competes with it.
internal sealed class Pool
{
    private readonly (int Genome, (string, bool, int) StopKey, Func<Query, double> Score, int Residues, int Windows)[] genes;
    private readonly HashSet<(int, (string, bool, int))> stops;

    private Pool((int, (string, bool, int), Func<Query, double>, int, int)[] genes)
    {
        this.genes = genes;
        stops = genes.Select(g => (g.Item1, g.Item2)).ToHashSet();
    }

    public static Pool Of(IEnumerable<(int Genome, IEnumerable<(Cds Cds, string Gene, string Code)> Genes)> layers, Layer scorer = Layer.Codon)
    {
        var list = new List<(int, (string, bool, int), Func<Query, double>, int, int)>();
        foreach (var (genome, layer) in layers)
            foreach (var (cds, gene, code) in layer)
                if (Build(gene, code, scorer) is { } built)
                    list.Add((genome, cds.StopKey, built.Score, built.Residues, built.Windows));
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
            double score = genes[i].Score(query);
            if (genes[i].Genome == query.Genome && genes[i].StopKey == query.Cds.StopKey) { own = Math.Max(own, score); ownIsCandidate = true; }
            else scores.Add(score);
        }
        scores.Sort((a, b) => b.CompareTo(a));
        return [.. scores];
    }

    public static (double Score, bool IsCandidate) ScoreOne(Query query, string gene, string code) =>
        Build(gene, code, Layer.Codon) is { } built && IsCandidate(query, built.Residues, built.Windows)
            ? (built.Score(query), true) : (double.NaN, false);

    private static bool IsCandidate(Query query, int residues, int windows) => query.Residues >= ZCurveGeneProfile.LongResidues
        ? residues >= ZCurveGeneProfile.LongResidues && windows >= Math.Min(query.Windows, 3)
        : Math.Abs(residues - query.Residues) <= ProteinSearch.LengthBand * query.Residues;

    private static (Func<Query, double> Score, int Residues, int Windows)? Build(string gene, string code, Layer scorer)
    {
        (int, int, int, bool, int, string)[] coding = [(0, 0, gene.Length, false, ZCurveGeneProfile.NoFamily, gene)];
        if (scorer == Layer.Residue)
        {
            var residue = ZCurveResidueProfile.FromCodingSequences(coding, code);
            return residue.Genes.Count == 1 ? ((Query q) => residue.Score(q.ResidueProfile, 0), residue.Genes[0].Residues, residue.Genes[0].WindowCount) : null;
        }
        var profile = ZCurveCodonProfile.FromCodingSequences(coding, code);
        return profile.Genes.Count == 1 ? ((Query q) => profile.Score(q.Profile, 0), profile.Genes[0].Residues, profile.Genes[0].WindowCount) : null;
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
