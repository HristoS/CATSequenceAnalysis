#:project ../../SequencePlatform.Core/SequencePlatform.Core.csproj
#:property PublishAot=false
using System.Diagnostics;
using System.Globalization;
using System.Runtime.InteropServices;
using System.Text.Json;
using SequencePlatform.Core;
using Npgsql;

// Publishes the membrane-genes rerun on the 27-number gene profile (2026-12-04) as the experiment's server run, beside the article's run,
// which stays as published. Reads the two CSVs gene_class_check.cs wrote: <prefix>_CodonPosition.csv (--codon-position, arm 1, held-out
// bacteria) and <prefix>_CodonArms.csv (--transfer --live --codon-position, arms 2-4, the shipped constants and the platform check).
// Key numbers come in "X, before" / "after" pairs (the experiments page puts them in one row each): before = codon positions 1 and 2
// merged, the rule until 2026-12-04; after = codon position 2, the rule shipped the same day. Nothing is recomputed here.
// Args: the two CSV paths.
if (args.Length != 2) throw new ArgumentException("Give the CodonPosition and CodonArms CSV paths.");
var positionLines = File.ReadAllLines(args[0]);
var armLines = File.ReadAllLines(args[1]);

string[] Row(string[] lines, string prefix) => lines.First(l => l.StartsWith(prefix, StringComparison.Ordinal)).Split(',');
double Value(string text) => double.Parse(text, CultureInfo.InvariantCulture);
// CodonPosition columns: 6 AUC, 7 balanced accuracy, 13 marked genes that are membrane, 17 GC-rich third's. CodonArms rows are read from
// the end, since some arm names hold a comma: ^8 balanced accuracy, ^3 marked genes that are membrane.
var bacteriaBefore = Row(positionLines, "A,merged");
var bacteriaAfter = Row(positionLines, "A,position 2");
var archaeaBefore = Row(armLines, "2 archaea,today: merged mean,archaea,");
var archaeaAfter = Row(armLines, "2 archaea,position 2 mean,archaea,");
var virusBefore = Row(armLines, "3 viruses,today: merged peak,viruses,");
var virusAfter = Row(armLines, "3 viruses,position 2 peak,viruses,");
var eukaryoteBefore = Row(armLines, "4 eukaryotes,context: today's model, refit here,eukaryotes,A,");
var eukaryoteAfter = Row(armLines, "4 eukaryotes,4b model on the 27 + ln length + peak2,eukaryotes,A,");
var fingerprint = bacteriaAfter[^1];

object[] Pair(string label, double before, double after) => [new { label = $"{label}, before", value = before }, new { label = "after", value = after }];
var keyNumbers = new List<object>();
keyNumbers.AddRange(Pair("Bacteria, balanced accuracy on held-out families and phyla", Value(bacteriaBefore[7]), Value(bacteriaAfter[7])));
keyNumbers.AddRange(Pair("Bacteria, AUC on held-out families and phyla", Value(bacteriaBefore[6]), Value(bacteriaAfter[6])));
keyNumbers.AddRange(Pair("Bacteria, marked genes that are membrane", Value(bacteriaBefore[13]), Value(bacteriaAfter[13])));
keyNumbers.AddRange(Pair("Bacteria in the GC-rich third, marked genes that are membrane", Value(bacteriaBefore[17]), Value(bacteriaAfter[17])));
keyNumbers.AddRange(Pair("Archaea, balanced accuracy at the bacterial cut", Value(archaeaBefore[^8]), Value(archaeaAfter[^8])));
keyNumbers.AddRange(Pair("Viruses, balanced accuracy at the bacterial peak cut", Value(virusBefore[^8]), Value(virusAfter[^8])));
keyNumbers.AddRange(Pair("Viruses, marked genes that are membrane", Value(virusBefore[^3]), Value(virusAfter[^3])));
keyNumbers.AddRange(Pair("Eukaryotes, balanced accuracy on held-out genomes", Value(eukaryoteBefore[^8]), Value(eukaryoteAfter[^8])));
keyNumbers.AddRange(Pair("Eukaryotes, marked genes that are membrane", Value(eukaryoteBefore[^3]), Value(eukaryoteAfter[^3])));

const string rule = "Rerun on the 27-number gene profile: is codon position 2 alone, which fixes most of an amino acid's hydropathy, a " +
    "sharper membrane mark than positions 1 and 2 merged (\"before\")? Rules fixed before the run: bacteria pass if held-out balanced " +
    "accuracy rises by at least 0.01 with its 95% interval above 0 and every GC third stays at least 0.80; archaea and viruses must stay " +
    "within 0.05 of the bacteria at the bacterial cut, viruses with a margin at least 0.01 above before; eukaryotes, a model on the 27 " +
    "numbers must reach 0.879 on held-out genomes. All passed, and the platform's membrane marks read codon position 2 since 2026-12-04. " +
    "The article's numbers above are membrane against soluble from the whole profile, a different measure, so the rows don't line up.";
var json = new JsonSerializerOptions { Encoder = System.Text.Encodings.Web.JavaScriptEncoder.UnsafeRelaxedJsonEscaping };
var summary = JsonSerializer.Serialize(new
{
    rule,
    analysedNote = "1,000 bacterial and 188 archaeal genomes labelled by family name; 9,618 viral and 96 eukaryote genomes by their own gene names",
    keyNumbers,
}, json);

await using var dataSource = NpgsqlDataSource.Create(ConnectionString.Resolve());
var article = await ExperimentStore.GetAsync(dataSource, "membrane-genes") ?? throw new InvalidOperationException("membrane-genes has no article run.");
var details = new ExperimentDetails(article.Details.Article, ExperimentStore.ServerOrigin, Commit(),
    $"{Environment.ProcessorCount} cores, {RuntimeInformation.OSDescription}",
    "dotnet run scripts/platform-checks/gene_class_check.cs -- GeneClass --codon-position; then -- GeneClass --transfer --live --codon-position; " +
    "then dotnet run scripts/platform-checks/membrane_codon_publish.cs -- GeneClass_CodonPosition.csv GeneClass_CodonArms.csv");
var files = new[] { args[0], args[1] }.Select(p => new ExperimentFile(Path.GetFileName(p), File.ReadAllBytes(p))).ToList();
await ExperimentStore.PublishAsync(dataSource, "membrane-genes", article.Title, article.Question, ExperimentStore.Pass,
    $"live database, 2026-12-04, fingerprint {fingerprint}", "scripts/platform-checks/gene_class_check.cs", summary, [], details, files);
Console.WriteLine($"Published membrane-genes server run: {keyNumbers.Count} key numbers, {files.Count} files.");

static string? Commit()
{
    using var git = Process.Start(new ProcessStartInfo("git", "rev-parse --short HEAD") { RedirectStandardOutput = true });
    var commit = git?.StandardOutput.ReadToEnd().Trim();
    git?.WaitForExit();
    return string.IsNullOrEmpty(commit) ? null : commit;
}
