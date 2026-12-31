# SequenceAnalise: the profile classes

No NuGet packages here. Evidence for every choice below is in `results/README.md` (§1 genomes, §2 genes).

## Genomes

**`ZCurveProfile.cs`**
- `ZCurveProfile` maps each base onto three dichotomies (purine/pyrimidine, amino/keto, strong/weak) and samples the running average at `CheckpointCount` points. With one checkpoint it is pure composition; it is kept as the "endpoint" baseline.
- **`ZCurveWindowedProfile`, the main method:** fixed-size windows (default 500 bp), each its local (x, y, z) average, compared by sliding the shorter profile along the longer (`BestAlignment` → score and offset; `Compare` → symmetric score). A fixed window *size*, not count, keeps each window's noise constant, which avoids the
  collapse of single-point methods.
  - Storage is structure-of-arrays `float[]` per axis, and `BestAlignment` is explicitly SIMD-vectorized in two shapes (a wide query across windows, a narrow one across offsets). **Read its comments before touching the layout:** scalar and interleaved versions were slower, and int16 sums too (0.94×).
  - `FromStream` builds from a `TextReader`; `FromPrecomputedWindows` rehydrates; `Downsample(factor, phase)` derives a coarser profile, equal to building it from DNA up to float rounding.
  - What matters is the **shorter** sequence's window count: AUC holds while it keeps about 4–8 or more. At 0 windows `Compare` returns 0, which looks "unrelated".
  - Windows hold means only: Legendre moments hurt here, because these windows aren't anchored.
- `ZCurveProfileLadder`: 500 bp / 2 / 8 / 32 kbp. Compares at the coarsest level keeping ≥ 8 windows, and returns null when not comparable. **Scores from different levels aren't on a common scale**, so a search uses `CompareForQuery` (one level, chosen by the query).

**`WindowedProfile.cs`**: the same structure with sparse k-mer vectors (k = 4) and cosine; richer and heavier, a comparison point.

## Genes

All three profiles share the rules in `ZCurveGeneProfile`: a CDS in coding orientation, windows anchored at the start codon, Legendre moments P0–P2 per window. From 500 aa, windows of 333 positions; at 50–499 aa, 5 equal windows, compared only with genes within ±10% of the length; under 50 aa not kept. A query comes from a gene
or a protein (expected axes over synonymous codons). The score is a weighted Euclidean distance.

| Class | Numbers a window | Stored as | Note |
|---|---|---|---|
| `ZCurveGeneProfile` | 9: codon positions 1 and 2 merged | Not stored since migration 0027 (ZCGP v2, v3) | Still the shape gene windows and the gene path read, rebuilt exactly by `ToGeneProfile` |
| `ZCurveCodonProfile` | 27: positions 1 and 2 apart, plus the 9 position-1 × position-2 products | int8, ZCGP v4, v5; `gene_profile_codon` | Homolog top-1 38.2 → 65.7% over the 9. Score = 1 − a whitened distance, negative for unrelated genes. AVX2 `ScoreRow`, bit-identical to its scalar path |
| `ZCurveResidueProfile` (L41) | The 27's own bytes, plus 14: shares of four amino-acid groups, helix and strand hydrophobic moments | 27 int8 and 14 at 4 bits, 34 B, ZCGP 8, 9; `gene_profile_residue` | Homolog top-1 +8.3 points over the 27 on an unseen corpus, +3.8 of family top-1 over the catalogue. `ToCodonProfile()` is a byte copy |

- `Scale`, `Mean` and `Step` are fitted by `scripts/platform-checks/codon_constants_fit.cs` and `residue_constants_fit.cs`. **Changing them means re-encoding the layer.**
- `ShiftedGeneScore`: each query window may slide along the protein at 0.2 a residue, the first window free. The range is ±50 residues, but ±10 under 100 aa (`RangeFor`), because a longer slide takes a short protein's windows off the protein, where they read empty. +4.4 points of homolog top-1 on confirm64c, +1.1 of family top-1 over the catalogue.

## The rest

- `FastaReader.cs`: gzip-transparent; IUPAC ambiguity codes pass through and count as zero in the profiles.
- `Phylogeny.cs`: neighbour joining (midpoint-rooted for display) and UPGMA, Newick, clade recovery judged on the unrooted tree.
- `GenomeSignatures.cs`: whole-genome signatures. `SecondOrderLog` is the interaction part of log ρ\* in Z-curve axes; `ToZCurveBasis` rotates any dinucleotide vector exactly. With all 16 coefficients the Z-curve form equals Karlin's; the interaction-only forms trail it because they drop neighbour information.
- `Ordination.cs`: PCA and a cyclic Jacobi eigen-decomposition.
- `NeedlemanWunsch.cs`: global alignment (+2 / −1 / −2) in two rolling rows. It returns matches / min(length), **not a standard identity**. Accuracy ground truth where O(n·m) is affordable.
- `Generator.cs`: random DNA, seeded with `GetRandomDNA(length, seed)`. The base order is fixed.
