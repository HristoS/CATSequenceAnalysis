using System.Text;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// Genes placed from the proteins of relatives (the relatives card, 2026-12-31): miniprot's GFF read into placements, the best placement of each
    /// stretch kept, and each gene's start and stop set on a genome's own bases. The same steps <c>relative_genes_check.cs</c> measured, on a
    /// synthetic genome whose genes are planted, so the answers are known.
    /// </summary>
    public class RelativePlacementsTests
    {
        private const string code = ZCurveGeneProfile.standardCode;

        // 120 aa: ATG, 119 random sense codons, TAA = 363 bases. The sense codons include ATG, so the start is chosen among candidates, as in a real gene.
        private static readonly string gene = ProteinSearchTests.RandomGene(120, seed: 6);

        private static string ReverseComplement(string dna) =>
            new(dna.Reverse().Select(b => b switch { 'A' => 'T', 'C' => 'G', 'G' => 'C', _ => 'A' }).ToArray());

        private static string Genome(string before, string middle, string after) => before + middle + after;

        private static ProteinPlacement Placement(bool reverse, (int Start, int End)[] exons, int from, int to, int length = 120, int score = 100) =>
            new("s", reverse, exons, score, from, to, length);

        [Test]
        public void MiniprotsGffGivesTheUsablePlacementsAndCountsWhatItLeftOut()
        {
            const string gff =
                "##PAF\tp1\t100\t0\t100\t+\tchr1\t5000\t99\t399\t90\t300\t60\tAS:i:300\n" +
                "chr1\tminiprot\tmRNA\t100\t399\t300\t+\t.\tID=MP000001;Rank=1;Identity=0.9;Positive=0.95;Target=p1 1 100\n" +
                "chr1\tminiprot\tCDS\t300\t399\t150\t+\t1\tParent=MP000001;Rank=1;Target=p1 51 100\n" +
                "chr1\tminiprot\tCDS\t100\t249\t150\t+\t0\tParent=MP000001;Rank=1;Target=p1 1 50\n" +
                "chr1\tminiprot\tstop_codon\t400\t402\t.\t+\t0\tParent=MP000001\n" +
                "##PAF\tp2\t100\t0\t60\t-\tchr1\t5000\t999\t1200\t50\t200\t60\tAS:i:100\n" +
                "chr1\tminiprot\tmRNA\t1000\t1200\t100\t-\t.\tID=MP000002;Rank=1;Target=p2 1 60\n" +
                "chr1\tminiprot\tCDS\t1000\t1200\t100\t-\t0\tParent=MP000002;Target=p2 1 60\n" +
                "##PAF\tp3\t100\t0\t100\t+\tchr1\t5000\t1999\t2300\t90\t300\t60\tAS:i:90\n" +
                "chr1\tminiprot\tmRNA\t2000\t2300\t90\t+\t.\tID=MP000003;Rank=1;Frameshift=1;Target=p3 1 100\n" +
                "chr1\tminiprot\tCDS\t2000\t2300\t90\t+\t0\tParent=MP000003;Target=p3 1 100\n" +
                "##PAF\tp4\t200\t0\t196\t-\tchr2\t9000\t9\t610\t180\t600\t60\tAS:i:400\n" +
                "chr2\tminiprot\tmRNA\t10\t610\t400\t-\t.\tID=MP000004;Rank=1;Identity=0.8;Target=p4 5 200\n" +
                "chr2\tminiprot\tCDS\t300\t610\t200\t-\t0\tParent=MP000004;Target=p4 5 110\n" +
                "chr2\tminiprot\tCDS\t10\t200\t200\t-\t2\tParent=MP000004;Target=p4 111 200\n";

            var set = PlacementReader.Read(gff.Split('\n'));

            Assert.That(set.Tally, Is.EqualTo(new PlacementTally(Total: 4, Short: 1, Flawed: 1)), "p2 holds 60 of 100 residues, p3 has a frameshift");
            Assert.That(set.Tally.Usable, Is.EqualTo(2));
            var first = set.Usable[0];
            Assert.That((first.Sequence, first.Reverse, first.Score, first.From, first.To, first.Length), Is.EqualTo(("chr1", false, 300, 1, 100, 100)),
                "the protein's length comes from the PAF line before the placement");
            Assert.That(first.Exons, Is.EqualTo(new[] { (99, 249), (299, 399) }), "0-based, end exclusive, in genome order whatever order they are written in");
            Assert.That((first.Start, first.End, first.Bases), Is.EqualTo((99, 399, 250)));
            var second = set.Usable[1];
            Assert.That((second.Sequence, second.Reverse, second.From, second.To, second.Length), Is.EqualTo(("chr2", true, 5, 200, 200)));
            Assert.That(second.Exons, Is.EqualTo(new[] { (9, 200), (299, 610) }));
            Assert.That(PlacementReader.Read([]).Tally, Is.EqualTo(new PlacementTally(0, 0, 0)));
        }

        [Test]
        public void ThePlacementsOfOneStretchAreKeptBestScoreFirstOnEitherStrandAndAcrossBins()
        {
            ProteinPlacement P(string seq, bool reverse, int start, int end, int score) => new(seq, reverse, [(start, end)], score, 1, 100, 100);
            var best = P("chr1", false, 1_000, 1_300, 300);
            var otherStrand = P("chr1", true, 1_000, 1_300, 250);
            var barelyTouching = P("chr1", false, 1_290, 1_600, 200);
            var insideIt = P("chr1", false, 1_500, 1_800, 150);
            var anotherSequence = P("chr2", false, 1_000, 1_300, 100);
            var acrossABin = P("chr1", false, 99_900, 100_300, 90);
            var inTheNextBin = P("chr1", false, 100_100, 100_400, 80);

            var kept = PlacementMerge.Merge([inTheNextBin, insideIt, anotherSequence, best, acrossABin, otherStrand, barelyTouching]);

            Assert.That(kept, Is.EqualTo(new[] { best, barelyTouching, anotherSequence, acrossABin }),
                "10 of 300 shared bases is kept, a hundred is not, nor is the same bases on the other strand, nor one that shares a bin's worth with a placement spanning two bins");
            Assert.That(PlacementMerge.Merge([]), Is.Empty);
        }

        [Test]
        public void AForwardGeneGetsItsStartAndStopFromTheGenomeWhateverTheRelativesProteinMissed()
        {
            const int at = 600;
            var bases = Encoding.ASCII.GetBytes(Genome(Generator.GetRandomDNA(600, seed: 5), gene, Generator.GetRandomDNA(600, seed: 7)));
            // The relative's protein held residues 4 to 110 of this one's 120: the placement begins 9 bases late and ends 30 bases before the stop.
            var placement = Placement(reverse: false, [(at + 9, at + 330)], from: 4, to: 110);

            var found = GeneEnds.Mend(placement, bases, code);

            Assert.That(found, Is.Not.Null);
            Assert.That(found!.Exons, Is.EqualTo(new[] { (at, at + gene.Length) }), "the ATG nearest to where residue 1 would lie, and the first stop after");
            Assert.That(found.Gene, Is.EqualTo(gene));
            Assert.That((found.Start, found.End, found.Reverse, found.Sequence), Is.EqualTo((at, at + gene.Length, false, "s")));
        }

        [Test]
        public void AReverseGeneIsFoundOnItsOwnStrandAndComesBackInCodingOrientation()
        {
            const int at = 600;
            var bases = Encoding.ASCII.GetBytes(Genome(Generator.GetRandomDNA(600, seed: 8), ReverseComplement(gene), Generator.GetRandomDNA(600, seed: 9)));
            // Residue k of the protein lies at [at + 363 - 3k, at + 363 - 3(k - 1)) on the forward strand, so residues 4 to 110 are [at + 33, at + 354).
            var placement = Placement(reverse: true, [(at + 33, at + 354)], from: 4, to: 110);

            var found = GeneEnds.Mend(placement, bases, code);

            Assert.That(found, Is.Not.Null);
            Assert.That(found!.Exons, Is.EqualTo(new[] { (at, at + gene.Length) }));
            Assert.That(found.Gene, Is.EqualTo(gene), "reverse-complemented back to the protein's own direction");
            Assert.That(found.Reverse, Is.True);
        }

        [Test]
        public void ASplicedGeneKeepsItsIntronAndOnlyItsLastExonRunsOnToTheStop()
        {
            const int at = 600;
            var intron = Generator.GetRandomDNA(50, seed: 10);
            var bases = Encoding.ASCII.GetBytes(Genome(Generator.GetRandomDNA(600, seed: 11), gene[..150] + intron + gene[150..], Generator.GetRandomDNA(600, seed: 12)));
            // Residues 4 to 110: bases 9 to 330 of the gene, so 141 in the first exon and 180 in the second.
            var placement = Placement(reverse: false, [(at + 9, at + 150), (at + 200, at + 380)], from: 4, to: 110);

            var found = GeneEnds.Mend(placement, bases, code);

            Assert.That(found, Is.Not.Null);
            Assert.That(found!.Exons, Is.EqualTo(new[] { (at, at + 150), (at + 200, at + 413) }));
            Assert.That(found.Gene, Is.EqualTo(gene), "the spliced coding sequence, intron left out");
        }

        [Test]
        public void TheStartIsTheATGNearestToWhereTheRelativesFirstResidueWouldLieAndNeverOneBeyondAStop()
        {
            var body = string.Concat(Enumerable.Repeat("GCT", 80));
            var left = Generator.GetRandomDNA(300, seed: 13);
            var right = Generator.GetRandomDNA(300, seed: 14);
            // Two ATGs three codons apart (at 300 and 306) before the placement's first codon (309), which is a GCT.
            var twoStarts = Encoding.ASCII.GetBytes(left + "ATG" + "GCT" + "ATG" + body + "TAA" + right);

            Assert.That(GeneEnds.Mend(Placement(false, [(309, 549)], from: 2, to: 82, length: 82), twoStarts, code)?.Start, Is.EqualTo(306),
                "the relative's residue 1 would lie at 306");
            Assert.That(GeneEnds.Mend(Placement(false, [(309, 549)], from: 4, to: 84, length: 84), twoStarts, code)?.Start, Is.EqualTo(300),
                "and, for a protein that lacks three more residues, at 300");

            // The same ATG with a stop between it and the placement's first codon: it is on the other side of the gene's own reading frame.
            var behindAStop = Encoding.ASCII.GetBytes(left + "ATG" + "GCT" + "TAA" + string.Concat(Enumerable.Repeat("GCT", 81)) + "TAA" + right);
            Assert.That(GeneEnds.Mend(Placement(false, [(309, 552)], from: 1, to: 81, length: 81), behindAStop, code), Is.Null);
        }

        [Test]
        public void AnythingWithoutBothEndsInReachOrWithAShortOrBrokenProteinIsNoGene()
        {
            string Plain(string middle) => string.Concat(Enumerable.Repeat("C", 300)) + middle + string.Concat(Enumerable.Repeat("C", 300));
            var noAtg = Encoding.ASCII.GetBytes(Plain(string.Concat(Enumerable.Repeat("GCT", 120)) + "TAA"));
            var noStop = Encoding.ASCII.GetBytes(Plain("ATG" + string.Concat(Enumerable.Repeat("GCT", 200))));
            var tooShort = Encoding.ASCII.GetBytes(Plain("ATG" + string.Concat(Enumerable.Repeat("GCT", 38)) + "TAA"));
            var stopInside = Encoding.ASCII.GetBytes(Plain("ATG" + string.Concat(Enumerable.Repeat("GCT", 60)) + "TAA" + string.Concat(Enumerable.Repeat("GCT", 60)) + "TAA"));
            var whole = Encoding.ASCII.GetBytes(Plain("ATG" + string.Concat(Enumerable.Repeat("GCT", 119)) + "TAA"));

            Assert.That(GeneEnds.Mend(Placement(false, [(300, 660)], from: 1, to: 120), noAtg, code), Is.Null, "no ATG within 30 codons of where residue 1 would lie");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 900)], from: 1, to: 100, length: 100), noStop, code), Is.Null, "no stop within 100 codons past the placement");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 417)], from: 1, to: 39, length: 39), tooShort, code), Is.Null, "under 50 aa");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 666)], from: 1, to: 122, length: 122), stopInside, code), Is.Null, "a stop inside the protein");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 659)], from: 1, to: 120), whole, code), Is.Null, "exons that aren't whole codons");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 5_000)], from: 1, to: 120), whole, code), Is.Null, "a placement beyond the sequence");
            Assert.That(GeneEnds.Mend(Placement(false, [(300, 660)], from: 1, to: 120), whole, code), Is.Not.Null, "and the same genome gives its gene when nothing is wrong");
        }

        [Test]
        public void OnlyTheSequencesWithPlacementsAreReadAndTheirGenesComeBackInTheOrderTheyAreFound()
        {
            var first = Genome(Generator.GetRandomDNA(100, seed: 15), gene, Generator.GetRandomDNA(100, seed: 16));
            var third = Genome(Generator.GetRandomDNA(100, seed: 17), ReverseComplement(gene), Generator.GetRandomDNA(100, seed: 18));
            var placements = new[]
            {
                new ProteinPlacement("one", false, [(100, 100 + gene.Length)], 10, 1, 120, 120),
                new ProteinPlacement("three", true, [(100, 100 + gene.Length)], 10, 1, 120, 120),
            };
            IEnumerable<(string, TextReader)> Records()
            {
                yield return ("one", new StringReader(first));
                yield return ("two", new ThrowingReader());
                yield return ("three", new StringReader(third));
            }

            var genes = GeneEnds.MendAll(placements, Records(), code);

            Assert.That(genes.Select(g => (g.Sequence, g.Reverse, g.Gene)), Is.EqualTo(new[] { ("one", false, gene), ("three", true, gene) }));
            Assert.That(GeneEnds.MendAll([], Records(), code), Is.Empty, "with nothing placed no sequence is read at all");
        }

        [Test]
        public void TheGateIsKeptPlacementsPerProteinOfOneRelativeAndTheMeanOfTwo()
        {
            Assert.That(RelativesGeneFinder.PlacedPerProtein(9_000, [10_000]), Is.EqualTo(0.9).Within(1e-9));
            Assert.That(RelativesGeneFinder.PlacedPerProtein(9_000, [10_000, 8_000]), Is.EqualTo(1.0).Within(1e-9), "the mean of the two proteomes is the divisor");
            Assert.That(RelativesGeneFinder.PlacedPerProtein(5, []), Is.Zero);
            Assert.That(RelativesGeneFinder.PlacedPerProtein(5, [0]), Is.Zero);
            // The five points the gate was set from: kept below 0.7 means nothing is stored.
            foreach (var passed in new[] { 0.86, 0.97, 1.07 }) Assert.That(passed, Is.GreaterThanOrEqualTo(RelativesGeneFinder.MinPlacedPerProtein));
            foreach (var failed in new[] { 0.54, 0.63 }) Assert.That(failed, Is.LessThan(RelativesGeneFinder.MinPlacedPerProtein));
        }

        [Test]
        public void MiniprotsLogEndsWithItsTimingLineAndAGenomeSetsHowFarAnIntronMayReach()
        {
            const string log = "[M::mp_idx_load] ...\n[M::mp_map] mapped 22 proteins\n[M::main] Real time: 12.345 sec; CPU: 33.201 sec; Peak RSS: 0.711 GB\n";

            Assert.That(MiniprotRunner.TimingLine(log), Is.EqualTo("Real time: 12.345 sec; CPU: 33.201 sec; Peak RSS: 0.711 GB"));
            Assert.That(MiniprotRunner.TimingLine("nothing"), Is.Null);
            Assert.That(MiniprotRunner.IntronBases(35_000_000), Is.EqualTo((int)(3.6 * Math.Sqrt(35_000_000))), "3.6 sqrt(genome length), as the check ran it");
            Assert.That(MiniprotRunner.IntronBases(35_000_000), Is.InRange(21_290, 21_300));
            Assert.That(MiniprotRunner.IntronBases(815_000_000), Is.InRange(102_770, 102_780));
        }

        private sealed class ThrowingReader : TextReader
        {
            public override int Read(char[] buffer, int index, int count) => throw new InvalidOperationException("a sequence with no placement was read");
        }
    }
}
