using System.Text.RegularExpressions;

namespace SequencePlatform.Core
{
    /// <summary>A gene finder couldn't read a record: its program isn't installed here, or it failed. The message never carries sequence.</summary>
    public class GeneFinderException(string message, Exception? inner = null) : Exception(message, inner);

    /// <summary>
    /// The records a finder reads: their kinds, and the longest. <paramref name="Why"/> says what the limits rest on, for whoever asks the
    /// finder for something outside them.
    /// </summary>
    public sealed record FinderScope(IReadOnlyList<string> Kinds, long? MaxBases = null, string? Why = null)
    {
        public bool Reads(string kind, long lengthBp) => Kinds.Contains(kind) && (MaxBases is null || lengthBp <= MaxBases);
    }

    /// <summary>
    /// A tool that finds the genes of a record nobody annotated. The platform asks of it only this: which records it reads and whether it can
    /// run here; how it finds them is its own class's. A tool that reads the bases it is handed is an <see cref="IRecordGeneFinder"/>, like
    /// <see cref="ProdigalGeneFinder"/>, with a line in <see cref="GeneFinders.Default"/> that says which records it takes; one that works from
    /// something else, as <see cref="RelativesGeneFinder"/> does from other genomes' genes, is only listed here. Its name is stored with every
    /// layer it finds (gene_name.finder, migration 0035), so nothing else changes.
    /// </summary>
    public interface IGeneFinder
    {
        /// <summary>Stored with each layer: lower case letters, digits, '.', '_' and '-', up to 40.</summary>
        string Name { get; }

        /// <summary>The upload page's and the gene list's words for it.</summary>
        string Label { get; }

        /// <summary>What a layer is read with, stored beside the name: a program's version, or the date a rule last changed. Null where unknown.</summary>
        string? Version { get; }

        FinderScope Scope { get; }

        /// <summary>Whether it can run on this machine: its program is installed, its models are there.</summary>
        bool IsAvailable { get; }

        /// <summary>What an operator does when it isn't available; null for a finder that always is.</summary>
        string? HowToStart { get; }

        /// <summary>The upload page's wording for choosing it by hand; null where the page leaves it to the automatic choice.</summary>
        string? Choice { get; }

        /// <summary>How the genes were found and how far to trust them, as the genes page shows it: paragraphs, each separated by a blank line.</summary>
        string Description { get; }
    }

    /// <summary>A finder that reads the bases of the records it is handed, which stay in the caller's memory: what an upload and a gene pass can ask for.</summary>
    public interface IRecordGeneFinder : IGeneFinder
    {
        /// <returns>One layer per record, in the order given.</returns>
        /// <exception cref="GeneFinderException">The finder is needed and can't run.</exception>
        Task<PredictedLayer[]> PredictAsync(IReadOnlyList<UnannotatedRecord> records, CancellationToken cancellationToken = default);
    }

    /// <summary>When a rule applies: the finder it names, and the taxonomic families it is for (null: any).</summary>
    public sealed record FinderRule(string Finder, IReadOnlyCollection<string>? Families = null);

    /// <summary>
    /// The finders the platform has, and the rules that choose among them for a record nobody annotated (the author's decision of 2026-12-30:
    /// proven free tools rather than a gene finder of our own; made swappable on 2026-12-31). The rules are tried in order and the first whose
    /// finder reads the record's kind and length, and whose families (if it names any) include the record's, wins; a record no rule fits has no finder.
    /// A finder no rule names is never chosen: a command asks for it by name (the relatives finder, run by backfill-genes-relatives).
    /// </summary>
    public sealed class GeneFinders
    {
        private static readonly Regex namePattern = new("^[a-z0-9][a-z0-9._-]{0,39}$", RegexOptions.Compiled);
        private readonly Dictionary<string, IGeneFinder> byName = new(StringComparer.Ordinal);
        private readonly FinderRule[] rules;

        public GeneFinders(IEnumerable<IGeneFinder> finders, IEnumerable<FinderRule> rules)
        {
            All = [.. finders];
            foreach (var finder in All)
            {
                if (!namePattern.IsMatch(finder.Name))
                    throw new ArgumentException($"A finder's name is lower case letters, digits, '.', '_' and '-', up to 40, and not '{finder.Name}'.");
                if (!byName.TryAdd(finder.Name, finder)) throw new ArgumentException($"Two finders are named {finder.Name}.");
            }
            this.rules = [.. rules];
            foreach (var rule in this.rules)
            {
                if (!byName.TryGetValue(rule.Finder, out var named)) throw new ArgumentException($"A rule names {rule.Finder}, and no finder has that name.");
                if (named is not IRecordGeneFinder) throw new ArgumentException($"A rule names {rule.Finder}, which doesn't read the bases of a record.");
            }
            Kinds = [.. this.rules.SelectMany(r => byName[r.Finder].Scope.Kinds).Distinct()];
        }

        public IReadOnlyList<IGeneFinder> All { get; }

        /// <summary>The kinds of record some rule can give a finder, in the order the rules and their finders' scopes list them.</summary>
        public IReadOnlyList<string> Kinds { get; }

        /// <summary>
        /// The platform's finders and the rules that pick one. This table is the place to change a tool or add one: first match wins, so a
        /// narrower rule goes above a wider one.
        /// </summary>
        /// <param name="miniprot">Where the relatives finder's program is; by default <see cref="MiniprotRunner.FromEnvironment"/>.</param>
        public static GeneFinders Default(ProdigalRunner prodigal, MiniprotRunner? miniprot = null) => new(
            [new OrfRuleGeneFinder(), new ProdigalGeneFinder(prodigal), new RelativesGeneFinder(miniprot ?? MiniprotRunner.FromEnvironment())],
            [
                // The eukaryote-infecting RNA virus families our rule was measured on, ahead of Prodigal: right gene first 90.9% against 85.8%.
                new FinderRule(GeneFinder.OrfRule, GenePrediction.Families),
                // Everything else Prodigal reads: bacteria and archaea 96.0% and 90.0% right gene first, 100 phages 87.3% of starts. A virus of
                // unknown family comes here too, since its nearest genomes name its family right for only 80-90% (virus_recognition_check.cs).
                new FinderRule(GeneFinder.Prodigal),
                // No rule for the relatives finder (GeneFinder.MiniprotRelatives): it needs other genomes' genes, which a record handed to a
                // finder doesn't bring, so eukaryote uploads stay without genes and only backfill-genes-relatives runs it, on public NCBI genomes.
            ]);

        public static GeneFinders FromEnvironment() => Default(ProdigalRunner.FromEnvironment());

        public IGeneFinder? Find(string name) => byName.GetValueOrDefault(name);

        /// <summary>The finder for a record, or null where no rule fits it (a eukaryote, an organelle).</summary>
        public IGeneFinder? Choose(string kind, string? family, long lengthBp)
        {
            foreach (var rule in rules)
            {
                var finder = byName[rule.Finder];
                if (finder.Scope.Reads(kind, lengthBp) && (rule.Families is null || (family is not null && rule.Families.Contains(family)))) return finder;
            }
            return null;
        }

        /// <summary>
        /// The finder a record of this kind falls back on when no narrower rule fits: the last rule's that reads the kind, whatever its family
        /// or length. An upload that insists on genes needs it to run.
        /// </summary>
        public IGeneFinder? DefaultFor(string kind)
        {
            for (int r = rules.Length - 1; r >= 0; r--)
                if (byName[rules[r].Finder] is var finder && finder.Scope.Kinds.Contains(kind)) return finder;
            return null;
        }

        /// <summary>The finders some rule can choose for these kinds that can't run here.</summary>
        public IReadOnlyList<IGeneFinder> UnavailableFor(IReadOnlyCollection<string> kinds) =>
            [.. rules.Select(r => byName[r.Finder]).Distinct().Where(f => !f.IsAvailable && f.Scope.Kinds.Any(kinds.Contains))];

        /// <summary>
        /// Why a finder won't be asked to read a record of this kind and length, in words for the caller; null when it will. Used where a person
        /// names the finder, since the rules never choose one outside its scope.
        /// </summary>
        public static string? Refusal(IGeneFinder finder, string kind, long lengthBp = 0)
        {
            if (finder is not IRecordGeneFinder) return $"{finder.Name} works from other genomes' genes and reads the bases of no record it is given.";
            var scope = finder.Scope;
            var reason = !scope.Kinds.Contains(kind) ? $"{finder.Name} reads {string.Join(" and ", scope.Kinds)} records, not {kind} records."
                : scope.MaxBases is { } most && lengthBp > most ? $"{finder.Name} doesn't read a record of {lengthBp:N0} bases: it stops at {most:N0}."
                : null;
            return reason is null || scope.Why is null ? reason : $"{reason} {scope.Why}";
        }

        /// <summary>Each record's layer, in the order given, from the finder its <see cref="UnannotatedRecord.Finder"/> names.</summary>
        public async Task<PredictedLayer[]> PredictAsync(IReadOnlyList<UnannotatedRecord> records, CancellationToken cancellationToken = default)
        {
            var layers = new PredictedLayer[records.Count];
            foreach (var group in Enumerable.Range(0, records.Count).GroupBy(r => records[r].Finder))
            {
                var finder = Find(group.Key) as IRecordGeneFinder
                    ?? throw new ArgumentException($"No gene finder that reads the bases of a record is named {group.Key}.");
                var indices = group.ToList();
                var found = await finder.PredictAsync(indices.Select(r => records[r]).ToList(), cancellationToken);
                for (int i = 0; i < indices.Count; i++) layers[indices[i]] = found[i];
            }
            return layers;
        }
    }
}
