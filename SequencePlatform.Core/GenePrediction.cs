using SequenceAnalyses;

namespace SequencePlatform.Core
{
    /// <summary>
    /// Genes predicted from a record's bases alone, for a provider that gives none. The rule was measured on 2026-12-22
    /// (<c>scripts/platform-checks/gene_finding_check.cs --orf-finding</c> and <c>--kozak-scan</c>, 200 annotated eukaryote-infecting RNA
    /// virus genomes, 505 genes; <c>results/README.md</c> §2): every ORF of at least <see cref="ZCurveGeneProfile.MinResidues"/> aa read
    /// from its first in-frame ATG to its stop, then longest first, dropping any that buries one already kept. That found 93.5% of the
    /// annotated genes at 0.38 extra per gene, 86.6% of them with the annotated start and 90.9% right gene first, against Prodigal's
    /// 90.5% / 0.17 / 72.4% / 85.8% on the same genomes.
    /// <para>
    /// <b>Nested genes (2026-12-30, <c>--orf-finding --nested</c>).</b> That rule dropped real genes lying inside a longer one in another
    /// frame (a paramyxovirus's C protein, NSs, P0, movement proteins), as Vgas, a finder made for viruses, does too. So an ORF on the
    /// opposite strand of a kept gene may not overlap it at all, and one on the same strand that a kept gene buries is kept when it has at
    /// least <see cref="nestedMinResidues"/> aa, starts within <see cref="nestedStartWithin"/> nt of that gene's start and is the first kept under it.
    /// On 466 genomes whose taxon ids were not among the 433 the settings were fitted on, that found 98.1% of the annotated genes against 93.0% for
    /// the rule above, at the same 0.33 extra per gene, and was right gene first 95.5% against 90.6%.
    /// </para>
    /// <para>
    /// <b>Scope.</b> Only for eukaryote-infecting RNA viruses, whose genome or segment is itself the mRNA, so translation starts by
    /// scanning from its 5' end. Bacteria, archaea and phages start at a Shine-Dalgarno sequence instead, where this rule was not measured
    /// and Prodigal is far better (it picks 88–98% of starts confirmed by N-terminal sequencing, against 87.3% for our best model).
    /// </para>
    /// <para>The bases stay in the caller's memory; nothing here reads or writes the database.</para>
    /// </summary>
    public static class GenePrediction
    {
        // The best of 305 settings on 433 genomes within the extra calls the earlier rule made there (results/README.md §2); the check
        // script's --nested arm refits them and fails to match this code if they ever differ.
        private const int nestedStartWithin = 200, nestedMinResidues = 75;

        /// <summary>What a predicted layer records as its source, in gene_name.source (migration 0031).</summary>
        public const string Source = "predicted";

        /// <summary>
        /// The virus families the rule was measured on and may be used for: eukaryote-infecting RNA viruses, whose genome or segment is
        /// itself the mRNA. A family outside this list is out of scope, and <see cref="GeneFinder"/> gives it to Prodigal.
        /// </summary>
        public static readonly string[] Families =
        [
            "Alphaflexiviridae", "Arenaviridae", "Astroviridae", "Betaflexiviridae", "Botourmiaviridae", "Bromoviridae", "Caliciviridae",
            "Closteroviridae", "Coronaviridae", "Dicistroviridae", "Flaviviridae", "Hantaviridae", "Mitoviridae", "Nairoviridae",
            "Narnaviridae", "Nodaviridae", "Orthomyxoviridae", "Orthototiviridae", "Paramyxoviridae", "Partitiviridae", "Peribunyaviridae",
            "Phenuiviridae", "Picornaviridae", "Potyviridae", "Rhabdoviridae", "Secoviridae", "Sedoreoviridae", "Solemoviridae",
            "Spinareoviridae", "Togaviridae", "Tombusviridae", "Virgaviridae",
        ];

        /// <summary>
        /// The gene layer of a record's bases from its predicted genes, ready for <see cref="RecordGeneLayer.WriteAsync"/>; null when the rule
        /// kept no ORF. The one definition of a predicted layer, shared by the Ingest's backfill and an upload that asks for prediction.
        /// </summary>
        public static RecordGenes? Layer(string sequence, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var usable = RecordGeneLayer.Usable(Genes(sequence, geneticCode), sequence.Length);
            return usable.Count == 0 ? null : RecordGeneLayer.FromRecord(sequence, usable, geneticCode);
        }

        /// <summary>
        /// The predicted coding sequences, in order of start, each with no family and no name. Coordinates are 0-based, end exclusive and
        /// include the stop codon, as <see cref="PlacedCds"/> wants.
        /// </summary>
        /// <param name="geneticCode">A 64-letter table whose only M is ATG, as <see cref="ZCurveGeneProfile.standardCode"/>.</param>
        public static List<PlacedCds> Genes(string sequence, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var kept = new List<PlacedCds>();
            var hostsWithANestedGene = new HashSet<PlacedCds>();
            // Longest first. LINQ's sort is stable, so candidates of equal length keep the order Candidates gave them, which is what
            // the measurement used.
            foreach (var candidate in Candidates(sequence, geneticCode).OrderByDescending(c => c.End - c.Start))
            {
                if (kept.Any(k => k.Reverse != candidate.Reverse && Overlap(k, candidate) > 0)) continue;
                // What is left overlapping is on the same strand. One that buries the candidate (more than half of it) is its host, and
                // the candidate is kept only as the host's first nested gene, near its start and long enough to be one.
                var hosts = kept.Where(k => Overlap(k, candidate) > Math.Min(k.End - k.Start, candidate.End - candidate.Start) / 2).ToList();
                if (hosts.Count > 0)
                {
                    var host = hosts.MaxBy(k => Overlap(k, candidate))!;
                    int apart = Math.Abs(candidate.Reverse ? host.End - candidate.End : candidate.Start - host.Start);
                    if (apart > nestedStartWithin || (candidate.End - candidate.Start) / 3 - 1 < nestedMinResidues || !hostsWithANestedGene.Add(host))
                        continue;
                }
                kept.Add(candidate);
            }
            return kept.OrderBy(c => c.Start).ThenBy(c => c.End).ToList();
        }

        /// <summary>
        /// Every ORF of at least <see cref="ZCurveGeneProfile.MinResidues"/> aa on either strand and in any frame, read from its first
        /// in-frame ATG after the previous in-frame stop to its own stop. An ORF with no ATG is left out: a scanning ribosome has nowhere
        /// to start in it. An ORF running off the record's end has no stop, so it is left out too.
        /// </summary>
        public static List<PlacedCds> Candidates(string sequence, string geneticCode = ZCurveGeneProfile.standardCode)
        {
            var found = new List<PlacedCds>();
            foreach (bool reverse in new[] { false, true })
            {
                string strand = reverse ? ZCurveGeneProfile.CodingSequence(sequence, 0, sequence.Length, true) : sequence;
                for (int frame = 0; frame < 3; frame++)
                {
                    int codons = (strand.Length - frame) / 3;
                    if (codons <= 0) continue;
                    // Translate once per frame, so the genetic code lives only in the library: '*' is a stop and, in these tables, M is ATG.
                    // Translate drops a final stop codon, so put it back; an ORF ending at the last codon is a complete gene.
                    string protein = ZCurveGeneProfile.Translate(strand.Substring(frame, 3 * codons), geneticCode);
                    if (protein.Length == codons - 1) protein += '*';
                    int after = 0;
                    for (int c = 0; c < protein.Length; c++)
                    {
                        if (protein[c] != '*') continue;
                        int atg = protein.IndexOf('M', after, c - after);
                        if (atg >= 0 && c - atg >= ZCurveGeneProfile.MinResidues)
                        {
                            int start = frame + 3 * atg, end = frame + 3 * (c + 1);
                            found.Add(reverse
                                ? new PlacedCds(sequence.Length - end, sequence.Length - start, true, ZCurveGeneProfile.NoFamily, null)
                                : new PlacedCds(start, end, false, ZCurveGeneProfile.NoFamily, null));
                        }
                        after = c + 1;
                    }
                }
            }
            return found;
        }

        private static int Overlap(PlacedCds a, PlacedCds b) => Math.Max(0, Math.Min(a.End, b.End) - Math.Max(a.Start, b.Start));
    }
}
