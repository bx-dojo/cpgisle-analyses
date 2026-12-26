# Quality measures for CpG islands

The measures that describe a CpG island from its sequence: those every
detector reports, further ones from the literature, and a test of all of
them against experiments.

A CpG island detector reports every stretch of sequence that meets its
criteria. Many of these islands are not found non-methylated by
experiments, above all repeats. This page compares measures that could tell
the two kinds apart. The copy number, the best one that needs no annotation,
is explained on its own page, [Copy number](island-copy-number.md).

In short:
- The standard columns (length, GC, CpG density, obs/exp, score) help in
  human and mouse, but only a little in zebrafish.
- Two further measures work in all three organisms: the copy number of an
  island's sequence, and the repeat annotation where a genome has one. Tested
  on four more species, the copy number works in lizard and frog, but not in
  chicken and platypus
  ([Copy number](island-copy-number.md#results-in-four-more-species)).
- The others (surroundings, sequence diversity, CpG spacing) add little to
  the copy number.

## Definitions

### Standard columns

cpgisle reports these for every island. Several detectors also use length,
GC and obs/exp as criteria, so an island below their thresholds is never
reported.

| short name | column | measure |
|---|---|---|
| length | `length` | length in bp |
| GC | `gc_fraction` | fraction of its bases that are G or C |
| CpG density | `cpg_fraction` | fraction of its bases that belong to a CpG |
| obs/exp | `obs_exp` | number of CpGs over the number expected from its C and G: CpG × length / (C × G) |
| score | `score` | the detector's own score: `ucsc`, `cpgcluster` and `hmm` only ¹ |

1. For `cpgcluster` it is −log10 of the p-value, which is also reported on
   its own (`p_value`).

### Further measures

| short name | question | measure |
|---|---|---|
| copy number | is the island's sequence repeated in the genome? | median number of times its 16-letter words occur in the genome |
| soft-masked | is it in an annotated repeat? | fraction of its bases in lowercase in the UCSC genome |
| flank contrast | is it richer in CpG than its surroundings? | log2 of its CpG density over that of its flanks ¹ |
| entropy | is its sequence diverse? | Shannon entropy of its 4-letter words, in bits |
| DUST | does it contain simple repeats? | highest DUST score of its 64-bp windows ² |
| CpG spacing | are its CpGs evenly spaced? | coefficient of variation of the distances between neighbouring CpGs |
| CpG_MI | the same, as published | cumulative mutual information of these distances (Su et al. 2010) |

1. 2 kb on each side, pooled. A value of 1 means twice the CpG density of
   the flanks.
2. High for windows in which few 3-letter words make up most of the
   sequence (Morgulis et al. 2006).

cpgisle reports two of them from version 0.4.0, on request
(`--measures kmer,flank`): the copy number as `kmer_copies` and the flank
contrast as `flank_contrast`.

Variants of these measures (the richer flank only, 2- and 3-letter words,
the mean DUST score, the largest gap between CpGs) gave no better result;
they are in the [full report](island-measures.md).

## Method

The islands of cpgisle's five detectors on whole genomes were compared with
regions that experiments found non-methylated: the Human Methylation Atlas
in human (hg38), and Bio-CAP in human (hg19), mouse (mm9) and zebrafish
(danRer7). An island that overlaps such a region is called confirmed. The
references and their limits are on the [Reference sets](refsets.md) page.

- **AUC**: how often a confirmed island has a higher value than another
  island. At 0.5 the measure says nothing; near 0 or 1 it separates the two
  well.
- **Gain**: a regression predicts the confirmed islands from the standard
  columns, once without and once with the measure. The gain is the
  increase of its AUC on chromosomes it was not fitted on.

## Results

### Each measure alone

Six of the measures for the islands of `ucsc`, in human and zebrafish. A
measure is useful where the confirmed islands lie apart from the others:

![Histograms of six measures for the ucsc islands of hg38 and danRer7, confirmed and other islands: only the copy number separates the two kinds in both genomes](../results/measures/hist_measures.svg)

The bars are numbers of islands. For the copy number, the number below a bar
is the highest in it. For the other measures, the lowest and highest 0.1 % of
the values are not drawn.

Findings:
- **length, GC, CpG density**: in human, many of the other islands form a
  peak at low values, where a smaller share is confirmed. In zebrafish, both
  kinds have nearly the same distribution.
- **obs/exp**: nearly the same distribution in both genomes.
- **copy number**: in both genomes, most confirmed islands have one or two
  copies and most of the others many more.
- **flank contrast**: both kinds overlap widely, and the confirmed islands
  have the lower values in human but the higher ones in zebrafish.

Lowest and highest AUC over the five detectors:

| measure | human, mouse | zebrafish |
|---|---:|---:|
| **standard columns** |  |  |
| length | 0.60–0.84 | 0.32–0.57 |
| GC | 0.59–0.79 | 0.46–0.54 |
| CpG density | 0.54–0.86 | 0.51–0.62 |
| obs/exp | 0.45–0.75 | 0.50–0.65 |
| score ¹ | 0.68–0.88 | 0.48–0.51 |
| **further measures** |  |  |
| copy number | 0.02–0.24 | 0.11–0.26 |
| soft-masked | 0.05–0.39 | 0.12–0.26 |
| flank contrast | 0.30–0.60 | 0.60–0.67 |
| entropy | 0.53–0.81 | 0.39–0.56 |
| DUST | 0.54–0.82 | 0.45–0.54 |
| CpG spacing | 0.57–0.72 | 0.49–0.60 |
| CpG_MI | 0.53–0.81 | 0.51–0.64 |

1. Over the three detectors that have one.

Findings:
- **length, GC, CpG density, score**: above 0.5 for every detector in human
  and mouse: confirmed islands are longer and richer in GC and CpG. In
  zebrafish most values are close to 0.5.
- **obs/exp**: weaker than the other standard columns in human and mouse.
- **copy number, soft-masked**: below 0.5 for every detector and genome:
  confirmed islands are rarely repeats.
- **flank contrast**: above 0.5 in zebrafish, on both sides of it in human
  and mouse.
- **entropy, DUST**: up to 0.81 and 0.82 in human and mouse, around 0.5 in
  zebrafish. Confirmed islands have the higher DUST scores, so a high score
  does not mark a doubtful island.
- **CpG spacing, CpG_MI**: the same pattern; CpG_MI reaches higher values.

In short: only the two measures of repeats work in all three organisms.
They do not work in every genome (see
[four more species](island-copy-number.md#results-in-four-more-species)),
and in mouse part of the result may come from repeats that the experiment
[could not measure](island-copy-number.md#islands-the-experiment-could-measure).

### Gain over the standard columns

The standard columns together reach an AUC of 0.72–0.90 in human and mouse,
and of 0.53–0.72 in zebrafish. With the copy number added it is 0.84–0.99
and 0.78–0.93. Lowest and highest gain over the five detectors:

| measures added | human, mouse | zebrafish |
|---|---:|---:|
| copy number | 0.06–0.18 | 0.16–0.33 |
| soft-masked | 0.03–0.17 | 0.17–0.34 |
| flank contrast | 0.00–0.09 | 0.01–0.13 |
| entropy | 0.00–0.11 | 0.00–0.04 |
| DUST | 0.00–0.04 | 0.00–0.02 |
| CpG spacing | 0.00–0.03 | 0.00–0.05 |
| CpG_MI | 0.00–0.08 | 0.00–0.07 |
| copy number and flank contrast | 0.06–0.19 | 0.16–0.33 |
| all 14 tested ¹ | 0.07–0.21 | 0.19–0.37 |

1. Every further measure and its variants, without CpG_MI and soft-masked.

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

In short: the flank contrast describes an island, but is no filter. The same
cut-off would keep the right islands in one organism and the wrong ones in
another.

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

- Every variant, detector and genome: the [full report](island-measures.md)
  and `results/measures/summary.md`.
- Date: 2026-12-21 to 2026-12-23. Islands: cpgisle 0.3.2, five detectors
  with default settings, whole genomes; islands on the primary chromosomes
  are evaluated. The measures were computed with our own prototype,
  `scripts/measures/measures.py`.
- Code: `scripts/measures/evaluate.py` (AUC, gain, shuffled genomes),
  `scripts/measures/histograms.py` (histograms; their bars are in
  `results/measures/hist.tsv`) and `scripts/measures/mixtures.py` (groups).
- Command (environment in `envs/measures.yaml`):

  ```bash
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures
  ```

References: Morgulis A et al. *J Comput Biol* 13(5):1028–1040, 2006. Su J et
al. *Nucleic Acids Res* 38(1):e6, 2010.
