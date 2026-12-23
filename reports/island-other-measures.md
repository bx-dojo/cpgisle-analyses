# Other measures tested for CpG islands

Sequence measures tested next to the copy number, with their definitions
and results, and other ways to tell reliable from doubtful islands.

The copy number of an island's sequence has its own page
(`reports/island-quality.md`). This page holds the rest: measures of the
island's surroundings, its sequence diversity and its CpG spacing, the
repeat annotation, groups found without experiments, and shuffled genomes.

In short:
- The repeat annotation of a genome does as well as the copy number, where
  a genome has one.
- The other measures help for some detectors in human and mouse, and little
  or not at all in zebrafish. They add little to the copy number.
- The flank contrast describes an island, but is no filter: its direction
  differs between organisms. cpgisle reports it from version 0.4.0 as the
  column `flank_contrast`.

## Measures

| short name | question | measure |
|---|---|---|
| flank contrast | is the island richer in CpG than its surroundings? | log2 of its CpG density over that of its flanks ¹ |
| entropy | is its sequence diverse? | Shannon entropy of its 4-letter words, in bits |
| DUST | does it contain simple repeats? | highest DUST score of its 64-bp windows ² |
| CpG spacing | are its CpGs evenly spaced? | coefficient of variation of the distances between neighbouring CpGs |
| CpG_MI | the same, as published | cumulative mutual information of these distances (Su et al. 2010) |
| soft-masked | is it in an annotated repeat? | fraction of its bases in lowercase in the UCSC genome |
| copy number | is its sequence repeated in the genome? | median number of times its 16-letter words occur in the genome |

1. 2 kb on each side, pooled. A value of 1 means twice the CpG density of
   the flanks.
2. High for windows in which few 3-letter words make up most of the
   sequence (Morgulis et al. 2006).

Variants of these measures (the richer flank only, 2- and 3-letter words,
the mean DUST score, the largest gap between CpGs) gave no better result;
they are in the full report, `reports/island-measures.md`.

## Method

The islands of cpgisle's five detectors on whole genomes were compared with
regions that experiments found non-methylated: the Human Methylation Atlas
in human (hg38), and Bio-CAP in human (hg19), mouse (mm9) and zebrafish
(danRer7). An island that overlaps such a region is called confirmed. The
references and their limits are on the Reference sets page
(`reports/refsets.md`).

- **AUC**: how often a confirmed island has a higher value than another
  island. At 0.5 the measure says nothing; near 0 or 1 it separates the two
  well.
- **Gain**: a regression predicts the confirmed islands from the columns
  that cpgisle always reports (length, GC, CpG density, obs/exp, score or
  p-value), once without and once with the measure. The gain is the
  increase of its AUC on chromosomes it was not fitted on.

## Results

### Each measure alone

Lowest and highest AUC over the five detectors:

| measure | human, mouse | zebrafish |
|---|---:|---:|
| flank contrast | 0.30–0.60 | 0.60–0.67 |
| entropy | 0.53–0.81 | 0.39–0.56 |
| DUST | 0.54–0.82 | 0.45–0.54 |
| CpG spacing | 0.57–0.72 | 0.49–0.60 |
| CpG_MI | 0.53–0.81 | 0.51–0.64 |
| soft-masked | 0.05–0.39 | 0.12–0.26 |
| copy number | 0.02–0.24 | 0.11–0.26 |

Findings:
- **flank contrast**: above 0.5 in zebrafish, on both sides of it in human
  and mouse.
- **entropy, DUST**: up to 0.81 and 0.82 in human and mouse, around 0.5 in
  zebrafish. Confirmed islands have the higher DUST scores, so a high score
  does not mark a doubtful island.
- **CpG spacing, CpG_MI**: the same pattern; CpG_MI reaches higher values.
- **soft-masked, copy number**: below 0.5 for every detector and genome:
  confirmed islands are rarely repeats.

In short: only the two measures of repeats work in all three organisms.

### Gain over the standard columns

Lowest and highest gain over the five detectors:

| measures added | human, mouse | zebrafish |
|---|---:|---:|
| flank contrast | 0.00–0.09 | 0.01–0.13 |
| entropy | 0.00–0.11 | 0.00–0.04 |
| DUST | 0.00–0.04 | 0.00–0.02 |
| CpG spacing | 0.00–0.03 | 0.00–0.05 |
| CpG_MI | 0.00–0.08 | 0.00–0.07 |
| soft-masked | 0.03–0.17 | 0.17–0.34 |
| copy number | 0.06–0.18 | 0.16–0.33 |
| copy number and flank contrast | 0.06–0.19 | 0.16–0.33 |
| all 14 tested ¹ | 0.07–0.21 | 0.19–0.37 |

1. Every measure above and its variants, without CpG_MI and soft-masked.

Findings:
- **single measures**: the two measures of repeats add the most; the others
  add much less, above all in zebrafish.
- **copy number and flank contrast**: at most 0.03 more than the copy number
  alone.
- **all 14 tested**: at most 0.06 more than the copy number alone.

In short: once the copy number is known, the other measures add little.

### Flank contrast

The AUC of the flank contrast for each detector:

| detector | hg38 | hg19 | mm9 | danRer7 |
|---|---:|---:|---:|---:|
| `ucsc` | 0.39 | 0.35 | 0.54 | 0.64 |
| `ggf` | 0.45 | 0.40 | 0.48 | 0.60 |
| `takai-jones` | 0.60 | 0.59 | 0.57 | 0.67 |
| `cpgcluster` | 0.32 | 0.30 | 0.35 | 0.63 |
| `hmm` | 0.49 | 0.53 | 0.39 | 0.63 |

Findings:
- **danRer7**: confirmed islands stand out more from their flanks, for
  every detector.
- **hg38, hg19, mm9**: for most detectors they stand out less: there,
  islands in CpG-rich surroundings are more often confirmed than isolated
  ones.

In short: the same cut-off would keep the right islands in one organism and
the wrong ones in another.

### Repeat annotation

The soft-masked fraction and the copy number answer the same question. The
first needs a library of known repeats, the second only the genome. On
hg38, mm39 and danRer11, 16-letter words that occur at least 10 times cover
0.81–0.96 of the soft-masked bases of the islands, depending on detector
and genome. In human and mouse they also cover bases that are not
soft-masked.

In short: for a genome without a repeat annotation, the copy number is a
substitute.

### Groups without the experiments

Two bell curves (a Gaussian mixture) were fitted to each measure without
using the experiments, to see if the islands fall into groups on their own.
The figure shows the islands of `ucsc`, with the number of groups found (up
to three).

![Distributions of six measures for the ucsc islands of four genomes, with the two curves fitted to each](../results/measures/mixtures.svg)

Number of cases with more than one group, over five detectors and four
genomes:

| measure | cases |
|---|---:|
| copy number | 19 of 20 |
| soft-masked | 20 of 20 |
| entropy | 6 of 20 |
| DUST | 4 of 20 |
| length | 4 of 20 |
| obs/exp | 4 of 20 |
| GC | 3 of 20 |
| CpG density | 3 of 20 |
| CpG_MI | 2 of 20 |
| score | 1 of 12 |
| flank contrast | 0 of 20 |
| CpG spacing | 0 of 20 |

Findings:
- **copy number**: a narrow group of unique sequence and a broad one of
  repeats. The confirmed islands are more frequent in the first in every
  case: for `ucsc` on hg38, 0.68 of it against 0.04 of the other.
- **length, GC**: for `ucsc` in human, the group of short islands and the
  group of low GC consist mostly of repeats (0.70–0.71, against 0.10–0.13 of
  the other islands). They show the same split again.
- **flank contrast, CpG spacing**: one broad distribution.

Two further uses of the curves gave no benefit:
- **A cut-off learned from each genome**, the copy number at which one curve
  gives way to the other, is not better than a fixed one. Measured by the
  Matthews correlation coefficient, it beats a cut-off of 3 copies in 6 of
  20 cases.
- **All measures in one mixture** separate the confirmed islands no better
  than the copy number alone in most cases; in zebrafish worse (AUC
  0.53–0.80 against 0.73–0.88).

In short: the split between unique and repeated islands is in the genome
itself, and no other sequence measure shows one across genomes.

### Shuffled genomes

Islands found in a shuffled genome could estimate the number of islands
that arise by chance. Each genome was shuffled in windows of 10 kb and
100 kb, keeping the dinucleotide counts of each window. The
table gives the number of islands in the shuffled genome over that in the
real one, and the fraction of real islands that are not confirmed; lowest
and highest over the five detectors.

| genome | shuffled, 10 kb | shuffled, 100 kb | not confirmed |
|---|---:|---:|---:|
| hg38 | 0.10–0.54 | 0.03–0.45 | 0.28–0.86 |
| hg19 | 0.10–0.54 | 0.02–0.45 | 0.18–0.80 |
| mm9 | 0.01–0.46 | 0.00–0.25 | 0.10–0.71 |
| danRer7 | 0.02–0.16 | 0.01–0.06 | 0.84–0.91 |

Findings:
- **window**: the smaller window gives more islands for every detector, so
  the estimate depends on a free choice.
- **not confirmed**: always higher than both estimates. Shuffling destroys
  the repeats, which are the main source of islands that are not confirmed.

In short: a shuffled genome does not give an error rate for CpG islands.

## Setup and reproduction

- Every variant, detector and genome: `reports/island-measures.md` (the full
  report) and `results/measures/summary.md`.
- Date: 2026-12-21 to 2026-12-23. Islands: cpgisle 0.3.2, five detectors
  with default settings, whole genomes; islands on the primary chromosomes
  are evaluated. The measures were computed with our own prototype,
  `scripts/measures/measures.py`.
- Code: `scripts/measures/evaluate.py` (AUC, gain, shuffled genomes) and
  `scripts/measures/mixtures.py` (groups).
- Command (environment in `envs/measures.yaml`):

  ```bash
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures
  ```

References: Morgulis A et al. *J Comput Biol* 13(5):1028–1040, 2006. Su J et
al. *Nucleic Acids Res* 38(1):e6, 2010.

## Open points

- Not to be merged before cpgisle 0.4.0 is released (see
  `reports/island-quality.md`).
