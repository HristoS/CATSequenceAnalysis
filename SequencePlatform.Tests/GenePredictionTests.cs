using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Tests
{
    /// <summary>
    /// Genes predicted from the bases alone (migration 0031): the rule measured on 2026-12-22 for eukaryote-infecting RNA viruses — every
    /// ORF of 50 aa or more read from its first in-frame ATG to its stop, longest first with buried ones dropped.
    /// </summary>
    public class GenePredictionTests
    {
        // A gene of `codons` sense codons between ATG and TAA, using codons that are never a stop and never ATG, so the only start and the
        // only stop in frame are the planted ones.
        private static string Gene(int codons, int seed)
        {
            var random = new Random(seed);
            const string sense = "GCTGAAAAACTGTTTCCGTGGCATATTAGCACCGTT";
            var gene = new System.Text.StringBuilder("ATG");
            for (int i = 0; i < codons; i++) gene.Append(sense, 3 * random.Next(sense.Length / 3), 3);
            return gene.Append("TAA").ToString();
        }

        [Test]
        public void APlantedGeneIsPredictedWhereItLies()
        {
            // An in-frame TAA right before the gene bounds the ORF. Without it the flank's own in-frame ATG, if it has one with no stop
            // between, would be the first ATG of the ORF and so the predicted start, which is the rule working rather than a fault.
            // Enumeration is what this checks; whether a candidate survives the overlap rule is KeptGenesDoNotBuryEachOther's business.
            var gene = Gene(200, 1);
            var dna = Generator.GetRandomDNA(400, 2) + "TAA" + gene + Generator.GetRandomDNA(400, 3);
            var predicted = GenePrediction.Candidates(dna);
            var mine = predicted.Where(c => c.Start == 403 && !c.Reverse).ToList();
            Assert.That(mine, Has.Count.EqualTo(1), "the planted gene is predicted once");
            Assert.That(mine[0].End, Is.EqualTo(403 + gene.Length), "to its stop codon, the stop included");
            Assert.That(mine[0].Family, Is.EqualTo(ZCurveGeneProfile.NoFamily), "predicted genes carry no family");
            Assert.That(mine[0].Product, Is.Null, "and no name");
        }

        [Test]
        public void AGeneOnTheReverseStrandIsPredictedAtItsOwnCoordinates()
        {
            // TTA just past the gene is TAA read on the reverse strand, so it bounds the ORF the way TAA does on the forward strand.
            var gene = Gene(150, 4);
            var reverse = ZCurveGeneProfile.CodingSequence(gene, 0, gene.Length, true);
            var dna = Generator.GetRandomDNA(300, 5) + reverse + "TTA" + Generator.GetRandomDNA(300, 6);
            var predicted = GenePrediction.Candidates(dna);
            Assert.That(predicted.Any(c => c.Reverse && c.Start == 300 && c.End == 300 + gene.Length),
                $"the reverse gene at 300..{300 + gene.Length}; got {string.Join(", ", predicted.Select(c => $"{c.Start}..{c.End}{(c.Reverse ? "-" : "+")}"))}");
        }

        [Test]
        public void AnOrfWithNoAtgIsNotACandidate()
        {
            // The same sense codons with no ATG in front: a long open frame the ribosome could not start in.
            var open = Gene(200, 7)[3..];
            var dna = Generator.GetRandomDNA(300, 8) + open + Generator.GetRandomDNA(300, 9);
            Assert.That(GenePrediction.Candidates(dna).Any(c => !c.Reverse && c.Start == 300), Is.False, "no candidate starts where the ATG was removed");
        }

        [Test]
        public void AGeneBuriedInsideALongerOneIsDropped()
        {
            var longer = Gene(300, 10);
            var dna = Generator.GetRandomDNA(300, 11) + longer + Generator.GetRandomDNA(300, 12);
            var candidates = GenePrediction.Candidates(dna);
            var kept = GenePrediction.Genes(dna);
            var inside = candidates.Where(c => c.Start > 300 && c.End < 300 + longer.Length).ToList();
            Assert.That(kept.Count, Is.LessThanOrEqualTo(candidates.Count), "keeping drops candidates, never adds");
            foreach (var buried in inside)
                Assert.That(kept.Contains(buried), Is.False, $"the candidate at {buried.Start}..{buried.End} lies inside the long gene");
        }

        [Test]
        public void EveryPredictedGeneIsAWholeNumberOfCodonsEndingInAStop()
        {
            var dna = Generator.GetRandomDNA(30_000, 13);
            var predicted = GenePrediction.Genes(dna);
            Assert.That(predicted, Is.Not.Empty, "random DNA of 30 kbp has some ORF of 50 aa");
            foreach (var c in predicted)
            {
                Assert.That((c.End - c.Start) % 3, Is.EqualTo(0), $"{c.Start}..{c.End} is a whole number of codons");
                var coding = ZCurveGeneProfile.CodingSequence(dna, c.Start, c.End, c.Reverse);
                Assert.That(coding[..3], Is.EqualTo("ATG"), $"{c.Start}..{c.End} starts at an ATG");
                var protein = ZCurveGeneProfile.Translate(coding);
                Assert.That(protein, Does.Not.Contain("*"), $"{c.Start}..{c.End} has no internal stop");
                Assert.That(protein.Length, Is.GreaterThanOrEqualTo(ZCurveGeneProfile.MinResidues), $"{c.Start}..{c.End} is long enough to store");
            }
            Assert.That(predicted.Select(c => (c.Start, c.End, c.Reverse)).Distinct().Count(), Is.EqualTo(predicted.Count), "no gene twice");
        }

        [Test]
        public void OfTwoOverlappingCandidatesTheLongerIsKept()
        {
            // Whichever strand it lies on: a gene really can lose to a longer ORF across from it, which is why the rule finds 93.5% of
            // annotated genes rather than all of them.
            var dna = Generator.GetRandomDNA(20_000, 20);
            var candidates = GenePrediction.Candidates(dna);
            var kept = GenePrediction.Genes(dna).ToHashSet();
            foreach (var dropped in candidates.Where(c => !kept.Contains(c)))
                Assert.That(kept.Any(k => Math.Max(0, Math.Min(k.End, dropped.End) - Math.Max(k.Start, dropped.Start))
                        > Math.Min(k.End - k.Start, dropped.End - dropped.Start) / 2 && k.End - k.Start >= dropped.End - dropped.Start),
                    $"{dropped.Start}..{dropped.End} was dropped, so a kept candidate at least as long buries it");
        }

        [Test]
        public void KeptGenesDoNotBuryEachOther()
        {
            var predicted = GenePrediction.Genes(Generator.GetRandomDNA(50_000, 14));
            for (int i = 0; i < predicted.Count; i++)
                for (int j = i + 1; j < predicted.Count; j++)
                {
                    int overlap = Math.Max(0, Math.Min(predicted[i].End, predicted[j].End) - Math.Max(predicted[i].Start, predicted[j].Start));
                    int shorter = Math.Min(predicted[i].End - predicted[i].Start, predicted[j].End - predicted[j].Start);
                    Assert.That(overlap, Is.LessThanOrEqualTo(shorter / 2), $"{predicted[i].Start}..{predicted[i].End} and {predicted[j].Start}..{predicted[j].End}");
                }
        }

        [Test]
        public async Task APredictedLayerIsStoredAndMarkedPredicted()
        {
            var genes = new[] { Gene(600, 15), Gene(120, 16) };
            var flank = Generator.GetRandomDNA(400, 17);
            var dna = flank + genes[0] + flank + genes[1] + flank;
            var predicted = GenePrediction.Genes(dna);
            var layer = RecordGeneLayer.FromRecord(dna, RecordGeneLayer.Usable(predicted, dna.Length), ZCurveGeneProfile.standardCode);
            Assert.That(layer.Names, Is.All.Null, "a predicted gene has no name");

            long id = await ThrowawayDatabase.InsertRecordAsync("predicted-genes", "PG000001", dna.Length, "virus");
            await using (var connection = await ThrowawayDatabase.DataSource.OpenConnectionAsync())
            await using (var transaction = await connection.BeginTransactionAsync())
            {
                await GeneProfiles.WriteAsync(connection, transaction, id, layer.Genes, layer.Residues);
                await GeneNames.WriteAsync(connection, transaction, id, GenePrediction.Source, layer.Names);
                await transaction.CommitAsync();
            }

            var codon = await GeneProfiles.ReadAsync(ThrowawayDatabase.DataSource, id);
            var residue = await GeneProfiles.ReadResidueAsync(ThrowawayDatabase.DataSource, id);
            Assert.That(codon!.Genes, Is.Not.Empty, "the planted genes are stored");
            Assert.That(residue!.Genes, Is.EqualTo(codon.Genes), "both layers, same genes");
            Assert.That(codon.Genes.All(g => g.Family == ZCurveGeneProfile.NoFamily), "no family, so the protein null skips them");

            await using (var source = ThrowawayDatabase.DataSource.CreateCommand("select source, named from gene_name where sequence_id = $1"))
            {
                source.Parameters.AddWithValue(id);
                await using var reader = await source.ExecuteReaderAsync();
                Assert.That(await reader.ReadAsync(), "a gene_name row marks the layer");
                Assert.That(reader.GetString(0), Is.EqualTo(GenePrediction.Source), "migration 0031 allows 'predicted'");
                Assert.That(reader.GetInt32(1), Is.EqualTo(0), "no gene is named");
            }
        }
    }
}
