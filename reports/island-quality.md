# Which islands to trust: quality measures for CpG islands

Which properties of the sequence tell the CpG islands that experiments find
non-methylated from the other islands a detector reports, and how to use
the best one.

A CpG island detector reports every stretch of sequence that meets its
criteria. Repeats can meet them too, although most copies are methylated.
From the sequence alone, without a repeat annotation, one measure tells the
two apart in human, mouse and zebrafish: how often the island's sequence
occurs in the genome. cpgisle reports it from version 0.4.0 as the column
`kmer_copies`.

In short:
- An island whose sequence is repeated elsewhere in the genome is rarely
  one that experiments find non-methylated.
- Keeping the islands with at most 3 to 5 copies raises the share of
  confirmed islands for every detector and genome tested here, and keeps
  most of the confirmed ones.
- A low copy number means "not repeated". It does not prove that an island
  is non-methylated.

## Using the copy number

### The measure

`kmer_copies` is the median, over all overlapping 16-letter words of the
island, of the number of times the word occurs in the whole genome, on
either strand. Unique sequence has a value of 1 or 2, a repeat up to many
thousands. (The word length follows from the genome's size; it is 16 for
the genomes here.)

```bash
cpgisle detect ucsc --measures kmer -f tsv -o islands.tsv \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

Give it the whole genome: on one chromosome, repeats look rarer than they
are. The last option leaves out alternative versions of the same sequence,
which would count as extra copies. How to filter the table is in cpgisle's
[user guide](https://bx-dojo.github.io/cpgisle/), "Quality measures".

### What a cut-off does

For each genome and detector, two values, for all islands and for those
with a copy number of at most 3 or 5:
- **share**: the fraction of the islands that overlap a region experiments
  found non-methylated ("confirmed islands" below);
- **kept**: the fraction of the confirmed islands that pass the cut-off.

| assembly | detector | share, all | share, ≤ 3 | share, ≤ 5 | kept, ≤ 3 | kept, ≤ 5 |
|---|---|---:|---:|---:|---:|---:|
| human, hg38 | `ucsc` | 0.41 | 0.74 | 0.73 | 0.93 | 0.94 |
|  | `ggf` | 0.14 | 0.38 | 0.37 | 0.80 | 0.84 |
|  | `takai-jones` | 0.72 | 0.86 | 0.84 | 0.94 | 0.96 |
|  | `cpgcluster` | 0.29 | 0.54 | 0.52 | 0.91 | 0.92 |
|  | `hmm` | 0.40 | 0.57 | 0.54 | 0.92 | 0.97 |
| human, hg19 | `ucsc` | 0.54 | 0.84 | 0.83 | 0.81 | 0.83 |
|  | `ggf` | 0.20 | 0.44 | 0.42 | 0.67 | 0.71 |
|  | `takai-jones` | 0.82 | 0.94 | 0.93 | 0.91 | 0.94 |
|  | `cpgcluster` | 0.39 | 0.64 | 0.62 | 0.79 | 0.81 |
|  | `hmm` | 0.48 | 0.62 | 0.59 | 0.86 | 0.91 |
| mouse, mm9 | `ucsc` | 0.67 | 0.97 | 0.97 | 0.97 | 0.98 |
|  | `ggf` | 0.29 | 0.43 | 0.41 | 0.89 | 0.94 |
|  | `takai-jones` | 0.90 | 0.99 | 0.99 | 0.98 | 0.99 |
|  | `cpgcluster` | 0.38 | 0.60 | 0.59 | 0.92 | 0.94 |
|  | `hmm` | 0.61 | 0.90 | 0.89 | 0.94 | 0.96 |
| zebrafish, danRer7 | `ucsc` | 0.16 | 0.49 | 0.46 | 0.81 | 0.83 |
|  | `ggf` | 0.09 | 0.19 | 0.17 | 0.77 | 0.79 |
|  | `takai-jones` | 0.14 | 0.46 | 0.43 | 0.88 | 0.89 |
|  | `cpgcluster` | 0.13 | 0.41 | 0.37 | 0.80 | 0.82 |
|  | `hmm` | 0.15 | 0.47 | 0.44 | 0.79 | 0.80 |

What the table shows:
- **share**: rises for every detector and genome. For `takai-jones` in
  human and mouse it was high already, because its strict criteria let few
  repeats through. In zebrafish, where most islands of every detector are
  repeats, it grows about two- to threefold but stays below 0.5.
- **kept**: 0.67–0.98 at ≤ 3 and 0.71–0.99 at ≤ 5.

In short: the cut-off helps every detector, but many of the islands kept
are still not confirmed, most of all for `ggf` and in zebrafish.

### Which cut-off to choose

The same two values for `ucsc` with other cut-offs:

Share of confirmed islands among those that pass:

| copies | hg38 | hg19 | mm9 | danRer7 |
|---|---:|---:|---:|---:|
| all islands | 0.41 | 0.54 | 0.67 | 0.16 |
| ≤ 1 | 0.79 | 0.88 | 0.98 | 0.56 |
| ≤ 2 | 0.76 | 0.86 | 0.98 | 0.52 |
| ≤ 3 | 0.74 | 0.84 | 0.97 | 0.49 |
| ≤ 5 | 0.73 | 0.83 | 0.97 | 0.46 |
| ≤ 10 | 0.70 | 0.82 | 0.96 | 0.40 |
| ≤ 20 | 0.69 | 0.81 | 0.96 | 0.35 |

Confirmed islands kept:

| copies | hg38 | hg19 | mm9 | danRer7 |
|---|---:|---:|---:|---:|
| ≤ 1 | 0.48 | 0.41 | 0.87 | 0.77 |
| ≤ 2 | 0.90 | 0.78 | 0.96 | 0.81 |
| ≤ 3 | 0.93 | 0.81 | 0.97 | 0.81 |
| ≤ 5 | 0.94 | 0.83 | 0.98 | 0.83 |
| ≤ 10 | 0.95 | 0.85 | 0.99 | 0.85 |
| ≤ 20 | 0.96 | 0.86 | 0.99 | 0.87 |

What the tables show:
- **≤ 1**: too strict for human, where it loses more than half of the
  confirmed islands. In a genome of that size, a GC-rich 16-letter word
  often occurs a second time by chance.
- **≤ 2 to ≤ 5**: most confirmed islands are kept, and the share changes
  little between these cut-offs.
- **≤ 10 and more**: few more confirmed islands, more of the others; the
  share falls fastest in zebrafish.

In short: 3 to 5 is a good start in these genomes. Report the cut-off, the
cpgisle version and the sequences left out of the counts with the results.

### Limits

- **Repeats are hard to measure.** Both experiments place short reads on
  the genome, and a read from a repeat often fits several places. Bio-CAP
  used only reads that fit one place (Long et al. 2013), so a
  non-methylated island inside a repeat can be missing from it. In human
  this does not explain the result: read counts of the Human Methylation
  Atlas show that nearly all of the most repeated islands were measured,
  and were methylated ([below](#were-the-repeated-islands-measured)). For
  mouse and zebrafish it was not checked.
- **Not every tissue was sampled.** An island outside the experimental
  regions may be non-methylated in another tissue, so the shares are
  probably too low.
- **Three organisms.** In a polyploid genome, or an assembly in which
  duplicated sequence was not merged, real islands can have several copies
  and a cut-off of 3 to 5 may be too strict. This was not tested; look at
  the distribution of the values first.

## The evidence

### How the measures were tested

The islands of cpgisle's five detectors on whole genomes were compared with
the regions that experiments found non-methylated: Bio-CAP in human (hg19),
mouse (mm9) and zebrafish (danRer7), and the Human Methylation Atlas in
human (hg38), all samples united. Both are described on the Reference sets
page (`reports/refsets.md`). An island counts as confirmed when it overlaps
such a region by at least one base.

| short name | question | measure |
|---|---|---|
| copy number | is the island's sequence repeated in the genome? | median copy number of its 16-letter words |
| soft-masked | the same, from a repeat annotation | fraction of its bases in lowercase in the UCSC genome |
| flank contrast | is it richer in CpG than its surroundings? | log2 of its CpG density over that of 2 kb on each side |
| entropy | is its sequence diverse? | Shannon entropy of its 4-letter words |
| DUST | does it contain simple repeats? | highest DUST score of its 64-bp windows |
| CpG spacing | are its CpGs evenly spaced? | coefficient of variation of the distances between them |
| CpG_MI | the same, as published | cumulative mutual information of the distances (Su et al. 2010) |

### Each measure alone

The AUC: how often a confirmed island has a higher value than another
island. At 0.5 the measure says nothing; near 0 or 1 it separates the two
well. Lowest and highest over the five detectors.

| measure | human, mouse | zebrafish |
|---|---:|---:|
| copy number | 0.02–0.24 | 0.11–0.26 |
| soft-masked | 0.05–0.39 | 0.12–0.26 |
| flank contrast | 0.30–0.60 | 0.60–0.67 |
| entropy | 0.53–0.81 | 0.39–0.56 |
| DUST | 0.54–0.82 | 0.45–0.54 |
| CpG spacing | 0.57–0.72 | 0.49–0.60 |
| CpG_MI | 0.53–0.81 | 0.51–0.64 |

What the table shows:
- **copy number**: far below 0.5 everywhere: confirmed islands have few
  copies.
- **soft-masked**: similar, but it needs a repeat annotation of the genome.
- **flank contrast**: changes direction. In zebrafish confirmed islands
  stand out more from their surroundings, in human and mouse mostly less.
- **entropy, DUST, CpG spacing, CpG_MI**: useful in human or mouse for some
  detectors, close to 0.5 in zebrafish.

In short: only the copy number and the repeat annotation work in all three
organisms.

### Without any experiment

Do the islands fall into groups on their own? Two bell curves (a Gaussian
mixture) were fitted to each measure without using the experiments. The
figure shows the islands of `ucsc`.

![Distributions of six measures for the ucsc islands of four genomes, with the two curves fitted to each](../results/measures/mixtures.svg)

Each panel gives the number of groups found, up to three. The first row is
the copy number (here the mean of its logarithm). It
splits the islands into a narrow group of unique sequence and a broad one
of repeats. Over the five detectors and four genomes, the median copy
number forms more than one group in 19 of 20 cases; length, GC, CpG
density and obs/exp each do so in 3 or 4, and the flank contrast in none.
In every case the confirmed islands are more frequent in the low-copy
group: for `ucsc` on hg38, 0.68 of it against 0.04 of the other.

In short: the split between unique and repeated islands is in the genome
itself; the experiments then show which side the confirmed islands are on.

### Were the repeated islands measured?

An island can be missing from the reference because it is methylated, or
because no read could be placed on it. The atlas's read counts tell the two
apart. For the `ucsc` islands on hg38, in samples of eight cell types:

| copies | islands | not measured | methylated | non-methylated |
|---|---:|---:|---:|---:|
| ≤ 5 | 27 403 | 0.02 | 0.23 | 0.75 |
| > 5 to 100 | 2 743 | 0.15 | 0.66 | 0.19 |
| > 100 to 10 000 | 6 067 | 0.04 | 0.87 | 0.09 |
| > 10 000 | 15 187 | 0.02 | 0.94 | 0.04 |

"Methylated" means in every sample that measured the island,
"non-methylated" in at least one.

What the table shows:
- **> 100 copies**: almost all of these islands were measured, and most are
  methylated.
- **> 5 to 100 copies**: a small group, but the least certain one: more
  islands were not measured, and about one in five is non-methylated. A
  cut-off of 5 loses those.

In short: in human, repeated islands are rarely confirmed because they are
methylated, not because the experiment could not see them.

## What did not help

- **A cut-off learned from each genome**, from the two fitted curves, is
  not better than a fixed one: it beats ≤ 3 in 6 of 20 cases, measured by
  the MCC.
- **Several measures in one mixture** add little to the copy number, or
  make the result worse.
- **The flank contrast as a filter**: its direction differs between
  organisms. cpgisle reports it (`flank_contrast`) as a description of the
  island.
- **Entropy, DUST and CpG spacing** add little: all 14 variants of the
  measures together tell the islands apart only slightly better than the
  copy number and the flank contrast do.
- **A shuffled genome as background** does not give an error rate: the
  result depends mostly on how the genome is shuffled, and shuffling
  destroys the repeats.

## Setup and reproduction

- Every measure, table and definition: `reports/island-measures.md` (the
  full report) and `results/measures/summary.md`.
- Date: 2026-12-21 to 2026-12-23. Islands: cpgisle 0.3.2, five detectors
  with default settings, whole genomes; islands on the primary chromosomes
  are evaluated. The measures were computed with our own prototype,
  `scripts/measures/measures.py`, whose definitions cpgisle 0.4.0
  implements. An island without a value (shorter than 16 bp) counts as
  kept.
- Code: `scripts/measures/evaluate.py` (cut-offs, AUC),
  `scripts/measures/mixtures.py` (groups) and
  `scripts/measures/coverage.py` (read counts, GEO GSE186458).
- Command (environment in `envs/measures.yaml`):

  ```bash
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures
  ```

References: Long HK et al. *eLife* 2:e00348, 2013. Loyfer N et al. *Nature*
613:355, 2023. Su J et al. *Nucleic Acids Res* 38(1):e6, 2010.

## Open points

- Not to be merged before cpgisle 0.4.0 is released. Then compare the
  released binary with `work/measures/hg38/` and correct this page if the
  option names or values differ.
