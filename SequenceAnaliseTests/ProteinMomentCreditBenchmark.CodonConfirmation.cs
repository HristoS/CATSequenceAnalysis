using System.IO.Compression;
using SequenceAnalyses;

namespace SequenceAnaliseTests
{
    using G9 = ProteinHomologRankingBenchmark;
    using P = ProteinBackTranslationFeasibility;

    // W3b confirmation, step 2 of 2 (2026-11-24): the 27-number codon gene windows (C: positions 1 and 2 apart with P0-P2, plus the 9
    // pair means; the author's choice after W3c) against today's 9, on genomes W3 never saw. scripts/platform-checks/codon_confirm_download.cs
    // writes their CDS (50 bacteria, 10 archaea, 2 fungi, 2 plants, one per genus, bundled genera left out) to data/genomes/confirm64,
    // git-ignored and kept on this machine for repeated checks since 2026-12-16 (the author's decision; the platform never stores it).
    // CODON_CONFIRM_DIR overrides the directory.
    // Same scoring, homolog key, length rule and genus exclusion as CodonPairTerms. Genomes are split into halves within each group
    // (seeded): C's 1/variance weights come from the training half's DNA windows; queries (up to 4 per length band per test genome, from
    // the protein) from the test half. Rule fixed before the run (2026-11-24): C gains >= 5 points of homolog top-1 with the 95%
    // genome-bootstrap CI above 0, and loses <= 1 point of exact top-1 both overall and at 500+ aa -> build W3b; otherwise no-go.
    // Writes ProteinCodonConfirmation.csv.
    public partial class ProteinMomentCreditBenchmark
    {
        private const int queriesPerBand = 4;
        private const double confirmGain = 0.05, confirmExactLoss = 0.01;

        [Test]
        public void CodonConfirmation()
        {
            var (genomes, pool, codeOf, codonWeights, queries, corpus, _, _) = LoadConfirmation();

            var outcomes = new CodonOutcome[queries.Count];
            Parallel.For(0, queries.Count, n =>
            {
                int index = queries[n];
                var query = pool[index];
                var todayQuery = ZCurveGeneProfile.QueryFromProtein(query.Protein, null, codeOf[query.Genome]);
                var codonQuery = CodonFromProtein(query.Protein, codeOf[query.Genome]);
                double? Today(int c) => CodonScore(todayQuery, pool[c].Windows, F, weights);
                double? Codon(int c) => CodonScore(codonQuery, pool[c].Codon, codonFeatures, codonWeights);

                var homologCandidates = corpus.Candidates(query);
                int[] homologBest = [BestOf(homologCandidates, Today), BestOf(homologCandidates, Codon)];
                var exactCandidates = SameLengthRule(pool, query).ToList();
                int[] exactBest = [BestOf(exactCandidates, Today), BestOf(exactCandidates, Codon)];
                var key = corpus.Key(query, corpus.Prefiltered(query, homologCandidates).Concat(homologBest).Where(g => g >= 0));
                outcomes[n] = new CodonOutcome(query.Genome, BandOf(query.Protein.Length), key.Values.Any(h => h.Is),
                    homologBest.Select(g => g >= 0 && key[g].Is).ToArray(), exactBest.Select(g => g == index).ToArray());
            });

            var lines = new List<string> { "Set,Homolog queries,Homolog top-1 today,Homolog top-1 C,C vs today,Exact queries,Exact top-1 today,Exact top-1 C,C vs today" };
            (double Delta, double Low, double High) Row(string name, List<CodonOutcome> set)
            {
                var reachable = set.Where(o => o.Reachable).ToList();
                var homolog = reachable.Count > 0 ? PairedAgainst(reachable, o => o.Homolog, 1, 0) : (double.NaN, double.NaN, double.NaN);
                var exact = PairedAgainst(set, o => o.Exact, 1, 0);
                double Share(List<CodonOutcome> s, Func<CodonOutcome, bool[]> hits, int a) => s.Count == 0 ? double.NaN : s.Count(o => hits(o)[a]) / (double)s.Count;
                lines.Add(string.Join(",", name, reachable.Count, Format(Share(reachable, o => o.Homolog, 0)), Format(Share(reachable, o => o.Homolog, 1)),
                    reachable.Count > 0 ? Points(homolog) : "", set.Count, Format(Share(set, o => o.Exact, 0)), Format(Share(set, o => o.Exact, 1)), Points(exact)));
                return exact;
            }

            var all = outcomes.ToList();
            var overallHomolog = PairedAgainst(all.Where(o => o.Reachable).ToList(), o => o.Homolog, 1, 0);
            var overallExact = Row("all", all);
            var longExact = Row("500+ aa", all.Where(o => o.Band == 4).ToList());
            for (int band = 0; band < 4; band++) Row(bandNames[band], all.Where(o => o.Band == band).ToList());
            foreach (var kind in genomes.Select(g => g.Kind).Distinct()) Row(kind, all.Where(o => genomes[o.Genome].Kind == kind).ToList());

            bool go = overallHomolog.Delta >= confirmGain && overallHomolog.Low > 0 && overallExact.Delta >= -confirmExactLoss && longExact.Delta >= -confirmExactLoss;
            lines.Add($"Rule (C >= +5 points homolog top-1 with CI above 0; exact top-1 loss <= 1 point overall and at 500+ aa)," +
                $"homolog {Points(overallHomolog)}; exact {Points(overallExact)}; 500+ aa exact {Points(longExact)}: {(go ? "go: build W3b" : "no-go")}");
            File.WriteAllLines("ProteinCodonConfirmation.csv", lines);
            foreach (var line in lines) TestContext.Out.WriteLine(line);
            Assert.That(all.Count(o => o.Reachable), Is.GreaterThan(100), "too few test queries with a homolog to judge");
        }

        // The confirmation corpus: genes of data/genomes/confirm64's genomes (or CODON_CONFIRM_DIR's), C's weights from the training half,
        // the test half's queries.
        // `extra`, if given, is computed for every gene from its DNA and protein while the DNA is read, in pool order.
        // `queriesFromAllGenomes` takes the queries from every genome, for a set whose training half fits nothing.
        private static (List<(string File, string Kind, string Genus, string Code)> Genomes, List<Gene> Pool, string[] CodeOf, double[] CodonWeights,
            List<int> Queries, Corpus Corpus, HashSet<int> Training, List<double[]> Extra) LoadConfirmation(Func<string, string, double[]>? extra = null,
            string? corpusDirectory = null, bool queriesFromAllGenomes = false)
        {
            var directory = corpusDirectory ?? Environment.GetEnvironmentVariable("CODON_CONFIRM_DIR") ?? Path.Combine(GenomeCatalog.DirectoryPath, "confirm64");
            Assume.That(File.Exists(Path.Combine(directory, "genomes.tsv")),
                "run scripts/platform-checks/codon_confirm_download.cs (it writes data/genomes/confirm64), or set CODON_CONFIRM_DIR to its output");
            var genomes = File.ReadAllLines(Path.Combine(directory!, "genomes.tsv")).Skip(1).Select(l => l.Split('\t'))
                .Select(f => (File: f[0], Kind: f[3], Genus: f[4], Code: f[7] == "mycoplasma" ? P.mycoplasmaCode : P.standardCode)).ToList();

            var perGenome = new List<Gene>[genomes.Count];
            var extraPerGenome = new List<double[]>[genomes.Count];
            Parallel.For(0, genomes.Count, g =>
            {
                var genes = new List<Gene>();
                var extras = new List<double[]>();
                using var reader = new StreamReader(new GZipStream(File.OpenRead(Path.Combine(directory!, genomes[g].File)), CompressionMode.Decompress));
                foreach (var (_, _, stream) in FastaReader.ReadRecordStreams(reader))
                {
                    var dna = stream.ReadToEnd();
                    var protein = ZCurveGeneProfile.Translate(dna, genomes[g].Code);
                    if (protein.Length < minResidues || protein.IndexOfAny(['*', 'X']) >= 0) continue;
                    var windows = ZCurveGeneProfile.QueryFromGene(dna, genomes[g].Code).Select(v => (double)(Half)v).ToArray();
                    genes.Add(new Gene(g, protein, windows, [], G9.Trimers(protein), CodonFromGene(dna, protein.Length), []));
                    if (extra is not null) extras.Add(extra(dna, protein));
                }
                perGenome[g] = genes;
                extraPerGenome[g] = extras;
            });
            var pool = perGenome.SelectMany(genes => genes).ToList();
            var extraOf = extraPerGenome.SelectMany(e => e).ToList();
            var codeOf = genomes.Select(g => g.Code).ToArray();
            TestContext.Out.WriteLine($"{pool.Count:N0} genes in {genomes.Count} genomes (" +
                string.Join(", ", genomes.GroupBy(g => g.Kind).Select(k => $"{k.Count()} {k.Key}")) + ")");

            // Halves within each group, so every group is on both sides.
            var random = new Random(seed);
            var training = genomes.Select((g, i) => (g.Kind, i)).GroupBy(x => x.Kind)
                .SelectMany(k => k.Select(x => x.i).OrderBy(_ => random.Next()).Where((_, n) => n % 2 == 0)).ToHashSet();
            var codonWeights = InverseVariance(pool.Where(g => training.Contains(g.Genome)).Select(g => g.Codon), codonFeatures);
            var queries = Enumerable.Range(0, pool.Count).Where(i => queriesFromAllGenomes || !training.Contains(pool[i].Genome))
                .GroupBy(i => (pool[i].Genome, BandOf(pool[i].Protein.Length)))
                .SelectMany(cell => cell.OrderBy(_ => random.Next()).Take(queriesPerBand)).ToList();
            var corpus = new Corpus(pool, genomes.Select(g => g.Genus).ToArray(), [], queries);
            return (genomes, pool, codeOf, codonWeights, queries, corpus, training, extraOf);
        }
    }
}
