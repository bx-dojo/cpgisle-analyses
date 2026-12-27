# Copy number of a CpG island

The copy number says how often the sequence of a CpG island occurs in the
genome. This page explains it as an annotation: a value next to each island
that shows whether the island is likely a repeat.

In short:
- 1 or 2 copies mean unique sequence, many thousands a repeat.
- The copy number describes the sequence, not the methylation. Methylation
  depends on species, tissue and developmental stage, and has to be measured.
- Repeated islands are less often found non-methylated by experiments, but
  how much less depends on the species ([below](#reading-the-values)).
- Annotating keeps every island and leaves the decision to you. Filtering by
  the copy number is possible, but does not help in every species
  ([below](#filtering)).

## Explanation

### Unique and repeated islands

Much of a genome consists of repeats: sequences that exist in many copies,
some of them rich in CpG. A detector looks at one stretch of sequence at a
time, so it reports such a copy like any other island. The rest of the
genome shows the difference:

![A unique island occurs at one place in the genome, a repeated island at six, on either strand](../results/measures/copies_places.svg)

The number of copies tells the two apart. It needs only the genome sequence,
no annotation of repeats and no experiment.

### Calculation

Copies of a repeat are rarely identical, and an island can contain a piece
of a repeat. So cpgisle does not search for the whole island. It cuts the
island into short overlapping words, counts each word in the whole genome,
and takes the median of the counts. An example small enough to check by
hand:

![A made-up genome of 72 letters with island A at one place and island B at three. The seven words of island A occur 1, 2, 1, 1, 1, 1 and 1 times, the median is 1. The seven words of island B occur 3, 3, 3, 3, 3, 4 and 3 times, the median is 3](../results/measures/copies_median.svg)

- **Both strands**: a word also counts where its reverse complement occurs.
  One copy of island B is on the other strand.
- **Median**: a few words can occur elsewhere by chance, like `CGGA` of
  island A. They do not change the middle value, and neither does a short
  piece of a repeat in a long island.
- **Word length**: long enough that there are at least as many different
  words as letters in the genome. That is 4 for the 72 letters above, and
  16 for human, mouse and zebrafish.

### Examples

Three islands of `ucsc` on hg38 (0-based, half-open positions):

| island | copy number | ≥ 5 copies | ≥ 50 copies | repeat | confirmed |
|---|---:|---:|---:|---:|---|
| chr19:290594–292249 | 2 | 0.22 | 0.06 | 0.16 | yes |
| chr1:10468–11240 | 11 | 0.76 | 0.29 | 1.00 | no |
| chr21:5046712–5046986 | 30 482 | 1.00 | 0.98 | 1.00 | no |

- **≥ 5 copies, ≥ 50 copies**: the fraction of the island's words that occur
  at least that often in the genome.
- **repeat**: the fraction of its bases in an annotated repeat (soft-masked).
- **confirmed**: experiments found it non-methylated.

Findings:

- **chr19**: mostly unique, with a piece of a repeat (0.16 of its bases).
  The median ignores that piece.
- **chr1**: a repeat with fewer copies.
- **chr21**: a repeat with thousands of copies: half of its words occur more
  than 30 000 times.

## Use

### Command

cpgisle reports the copy number from version 0.4.0 as the column
`kmer_copies`:

```bash
cpgisle detect ucsc --measures kmer -f tsv -o islands.tsv \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

Give it the whole genome: on one chromosome, repeats look rarer than they
are. The last option leaves out alternative versions of the same sequence,
which would count as extra copies. An island shorter than 16 bp has no copy
number (`.`); only `cpgcluster` reported such islands. More is in cpgisle's
[user guide](https://bx-dojo.github.io/cpgisle/), "Quality measures".

### Reading the values

Three classes are enough for most purposes. The limits, 5 and 100 copies, are
our choice; the values form a continuous scale.

| copies | class | meaning |
|---|---|---|
| ≤ 5 | unique | the sequence occurs once, or a few times at most |
| > 5 to 100 | low-copy repeat | the sequence occurs several times, for example in duplicated genes |
| > 100 | high-copy repeat | the sequence occurs very often, as in common repeats |

To add the class as a last column to the table from the command above:

```bash
awk -F'\t' -v OFS='\t' '
  /^##/ { print; next }
  /^#/  { for (i = 1; i <= NF; i++) if ($i == "kmer_copies") c = i
          print $0, "copy_class"; next }
  { k = "high_copy_repeat"
    if ($c <= 100) k = "low_copy_repeat"
    if ($c <= 5) k = "unique"
    if ($c == ".") k = "."
    print $0, k }
' islands.tsv > islands_class.tsv
```

The islands of `ucsc` in seven species. "Islands": the share of them in each
class. "Confirmed": the share of the class that experiments found
non-methylated.

| species | islands, ≤ 5 | > 5 to 100 | > 100 | confirmed, ≤ 5 | > 5 to 100 | > 100 |
|---|---:|---:|---:|---:|---:|---:|
| human, hg38 | 0.53 | 0.05 | 0.41 | 0.73 | 0.14 | 0.04 |
| human, hg19 | 0.54 | 0.05 | 0.42 | 0.83 | 0.50 | 0.16 |
| mouse | 0.68 | 0.03 | 0.28 | 0.97 | 0.28 | 0.01 |
| chicken | 0.97 | 0.02 | 0.01 | 0.78 | 0.24 | 0.16 |
| platypus | 0.73 | 0.14 | 0.13 | 0.32 | 0.22 | 0.14 |
| lizard | 0.45 | 0.15 | 0.40 | 0.51 | 0.02 | 0.01 |
| frog | 0.27 | 0.31 | 0.42 | 0.32 | 0.04 | 0.03 |
| zebrafish | 0.30 | 0.29 | 0.41 | 0.46 | 0.05 | 0.03 |

Findings:
- **share of repeats**: from 0.03 of the islands in chicken to 0.73 in frog.
  This alone is worth knowing before islands are counted or compared
  between species.
- **unique does not mean non-methylated**: 0.03–0.68 of the unique islands
  are not confirmed.
- **repeated does not mean methylated**: in platypus, repeated islands are
  confirmed more than half as often as unique ones. In human the two experiments
  differ: 0.14 or 0.50 of the low-copy repeats are confirmed.
- **not confirmed does not mean methylated**: the experiments covered a few
  tissues, and Bio-CAP cannot see most repeated islands
  ([below](#islands-the-experiment-could-measure)).

In short: the copy number tells you what an island's sequence is. What it
means for methylation has to be checked in the species and tissue you study.

### Limits

- **Repeats are hard to measure.** Both experiments place short reads on
  the genome, and a read from a repeat often fits several places. Bio-CAP
  used only reads that fit one place (Long et al. 2013), so a
  non-methylated island inside a repeat can be missing from it. In human
  this does not explain the low share of confirmed repeats: read counts of
  the Human Methylation Atlas show that nearly all of the most repeated
  islands were measured, and were methylated
  ([below](#read-coverage-of-the-repeated-islands)). Nor does it in zebrafish
  and frog, but in mouse and lizard it can
  ([below](#islands-the-experiment-could-measure)).
- **Not every tissue was sampled.** An island outside the experimental
  regions may be non-methylated in another tissue or stage, so the shares
  of confirmed islands are probably too low.
- **The assembly matters.** In a polyploid genome, or an assembly in which
  duplicated sequence was not merged, a real island can have several copies.
  This was not tested.

## Filtering

From version 0.5.0 cpgisle can leave out repeated islands. It is off by
default. The filter always removes repeated sequence, which is useful in
itself, for example when short reads cannot be placed there. Whether the
islands left are more often non-methylated depends on the species:

| species | does a cut-off of 3 to 5 copies raise the share of confirmed islands? |
|---|---|
| human, zebrafish, frog | yes, clearly |
| mouse, lizard | it seems so, but the experiment could not measure most of the islands removed |
| chicken | hardly: there is almost nothing to remove |
| platypus | a little, but a cut-off of 3 loses 0.20–0.40 of the confirmed islands |

For another species we know no rule that tells in advance. Compare with
methylation data where there are any, or annotate instead.

### Filter command

To keep the islands with at most 5 copies, as a BED file:

```bash
cpgisle detect ucsc --max-kmer-copies 5 -o low_copy.bed \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

With `--shores`, `--shelves` or `--open-sea`, these regions are made from the
islands that are left. An island without a copy number is dropped; the tables
of human, mouse and zebrafish below count it as kept.

### Effect of a cut-off

The islands of `ucsc` by copy number. Confirmed islands are those that
overlap a region experiments found non-methylated; the number below a bar is
the highest copy number in it, and the dashed lines are cut-offs of 3 and 5.

![Histograms of the copy number of the ucsc islands of four genomes: most confirmed islands have one or two copies, most of the other islands either few copies or more than 50](../results/measures/hist_copies.svg)

Findings:
- **two groups**: 0.30–0.68 of the islands have at most 5 copies, and
  0.29–0.50 have more than 50.
- **≤ 3 or ≤ 5**: only 0.01–0.03 of the islands lie between the two
  cut-offs, so the choice between them matters little.
- **few copies, not confirmed**: these islands pass every cut-off. They are
  rare in mouse and most frequent in zebrafish.
- **hg19**: a cut-off of 5 loses 4 680 confirmed islands, against 1 208 on
  hg38, where the other experiment was used. Of these, 1 758 and 380 have
  more than 10 000 copies.

The next table covers every detector. It gives two values, for all islands
and for those with a copy number of at most 3 or 5:
- **share**: the fraction of the islands that are confirmed;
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

Findings:
- **share**: rises for every detector and genome. For `takai-jones` in
  human and mouse it was high already, because its strict criteria let few
  repeats through. In zebrafish, where most islands of every detector are
  repeats, it grows about two- to threefold but stays below 0.5.
- **kept**: 0.67–0.98 at ≤ 3 and 0.71–0.99 at ≤ 5.

In short: the cut-off helps every detector, but many of the islands kept
are still not confirmed, most of all for `ggf` and in zebrafish.

### Choice of the cut-off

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

Findings:
- **≤ 1**: too strict for human, where it loses more than half of the
  confirmed islands. In a genome of that size, a GC-rich 16-letter word
  often occurs a second time by chance.
- **≤ 2 to ≤ 5**: most confirmed islands are kept, and the share changes
  little between these cut-offs.
- **≤ 10 and more**: few more confirmed islands, more of the others; the
  share falls fastest in zebrafish.

A cut-off learned from each genome is
[not better](island-quality.md#groups-without-the-experiments) than a fixed
one.

In short: 3 to 5 is a good start in these three species. Report the cut-off, the
cpgisle version and the sequences left out of the counts with the results.

### Results in four more species

The cut-offs were chosen on the genomes above. They were then tested on four
species that had no part in the choice, with criteria fixed before the run:
an AUC of at most 0.30, a higher share of confirmed islands, and at least
0.67 of the confirmed islands kept, for at least four of the five detectors.

Ranges over the five detectors:

| species | assembly | share, all | share, ≤ 3 | kept, ≤ 3 | criteria met |
|---|---|---:|---:|---:|---|
| chicken | galGal3 | 0.32–0.87 | 0.34–0.88 | 0.98–0.99 | no (1 of 5) |
| platypus | ornAna1 | 0.15–0.31 | 0.18–0.36 | 0.60–0.80 | no (0 of 5) |
| lizard | anoCar2 | 0.09–0.26 | 0.26–0.66 | 0.79–0.98 | yes (5 of 5) |
| frog | xenTro3 | 0.05–0.20 | 0.16–0.36 | 0.75–0.84 | yes (5 of 5) |

Findings:
- **chicken**: 0.93–0.98 of the islands have at most 5 copies, so there is
  almost nothing to filter. The cut-off does no harm.
- **platypus**: many islands are repeated, and many of those are confirmed.
  The cut-off loses 0.20–0.40 of the confirmed islands for a small gain in
  the share.
- **lizard**: the largest gain, but part of it may come from the experiment:
  among the [islands it could measure](#islands-the-experiment-could-measure),
  only two of five detectors meet the criteria.
- **frog**: a clear gain, also among those islands (four of five).

In short: the cut-off helps in some genomes, but not in all.

## Evidence

### Method

The islands of cpgisle's five detectors on whole genomes were compared with
the regions that experiments found non-methylated: Bio-CAP in human (hg19),
mouse (mm9) and zebrafish (danRer7), and the Human Methylation Atlas in
human (hg38), all samples united. Both are described on the
[Reference sets](refsets.md) page. An island counts as confirmed when it overlaps
such a region by at least one base.

### Separation of the confirmed islands

The AUC: how often a confirmed island has a higher copy number than another
island. At 0.5 the measure would say nothing; at 0 it would separate the two
completely.

| detector | hg38 | hg19 | mm9 | danRer7 |
|---|---:|---:|---:|---:|
| `ucsc` | 0.12 | 0.13 | 0.02 | 0.15 |
| `ggf` | 0.16 | 0.20 | 0.24 | 0.26 |
| `takai-jones` | 0.17 | 0.13 | 0.02 | 0.11 |
| `cpgcluster` | 0.16 | 0.20 | 0.17 | 0.14 |
| `hmm` | 0.18 | 0.20 | 0.05 | 0.16 |

In these genomes and for every detector, confirmed islands have the lower
copy number. In the four species tested later the AUC is 0.08–0.23 in lizard
and frog, 0.30–0.41 in chicken and 0.39–0.44 in platypus. The repeat annotation of the UCSC genomes does about as well;
the [other measures](island-quality.md) tested do not work in all three
organisms.

The split is also visible without any experiment. In 19 of 20 cases (five
detectors, four genomes) the copy numbers form separate groups, a narrow one
of unique sequence and a broad one of repeats, and the confirmed islands are
mostly in the first.

In short: unique and repeated islands are two groups in the genome itself,
and the confirmed ones are among the unique.

### Read coverage of the repeated islands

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

Findings:
- **> 100 copies**: almost all of these islands were measured, and most are
  methylated.
- **> 5 to 100 copies**: a small group, but the least certain one: more
  islands were not measured, and about one in five is non-methylated. A
  cut-off of 5 loses those.

In short: in human, repeated islands are rarely confirmed because they are
methylated, not because the experiment could not see them.

### Islands the experiment could measure

For the other species there are no such read counts. Instead, 10 reads of
51 bp (the length used by Bio-CAP) were taken from each island and aligned to
the genome by the rules of that study. An island is measurable when at least
half of its reads fit one place only. The criteria are those of the
[four more species](#results-in-four-more-species).

| species | measurable islands | `ucsc`: share, all | `ucsc`: share, ≤ 3 | criteria met |
|---|---:|---:|---:|---|
| mouse | 0.58–0.88 | 0.97 | 0.98 | no (2 of 5) |
| zebrafish | 0.30–0.57 | 0.35 | 0.51 | yes (4 of 5) |
| chicken | 0.85–0.94 | 0.80 | 0.80 | no (0 of 5) |
| platypus | 0.67–0.75 | 0.32 | 0.34 | no (0 of 5) |
| lizard | 0.31–0.58 | 0.51 | 0.56 | no (2 of 5) |
| frog | 0.35–0.60 | 0.24 | 0.40 | yes (4 of 5) |

"Measurable islands" is the range over the five detectors; the two shares
count measurable islands only.

Findings:
- **mouse**: nearly all measurable `ucsc` islands are confirmed, with or
  without the cut-off. Most of the gain in the tables above comes from
  islands the experiment could hardly see, so they may or may not be
  methylated.
- **zebrafish and frog**: the cut-off helps among the measurable islands too.

In short: the evidence for the cut-off is strongest in human, zebrafish and
frog.

## Setup and reproduction

- Every table and definition: the [full report](island-measures.md) and
  `results/measures/summary.md`; for the four species tested later, the
  [report on them](new-species.md) and `results/new_species/summary.md`
  (cpgisle 0.5.1, 2026-12-26), and for the measurable islands
  `results/new_species/read_check.md` (2026-12-27). The table of the three
  classes: `results/new_species/copy_classes.md`.
- Date: 2026-12-21 to 2026-12-23. Islands: cpgisle 0.3.2, five detectors
  with default settings, whole genomes; islands on the primary chromosomes
  are evaluated. The measures were computed with our own prototype,
  `scripts/measures/measures.py`; cpgisle 0.4.0 gives the same values. An
  island without a value (shorter than 16 bp) counts as kept, but as removed
  in the four species tested later and among the measurable islands, as by
  cpgisle's filter (only `cpgcluster` has such islands in number).
- Code: `scripts/measures/explain.py` (diagrams and examples),
  `scripts/measures/histograms.py` (histograms; their bars are in
  `results/measures/hist.tsv`),
  `scripts/measures/evaluate.py` (cut-offs, AUC),
  `scripts/measures/mixtures.py` (groups) and
  `scripts/measures/coverage.py` (read counts, GEO GSE186458).
- Command (environment in `envs/measures.yaml`):

  ```bash
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures
  ```

References: Long HK et al. *eLife* 2:e00348, 2013. Loyfer N et al. *Nature*
613:355, 2023.

## Version checks

- **0.4.0** (2026-12-24, released binary, SHA-256 `ed821c43…`): compared with
  the tables of this page's prototype for five detectors on hg38, hg19, mm9
  and danRer7, on every island of the primary chromosomes (2 405 463).
  `kmer_copies` and `flank_contrast` are the same for every island, to the
  digits given. The other columns, with and without `--measures`, are
  identical to those of 0.3.2 on all sequences. Table:
  `results/measures/release_0.4.0.tsv`; script:
  `scripts/measures/check_release.py`. The first command under
  "Command" was run as written.
- **0.5.0** (2026-12-25, release binary, SHA-256 `5a2f8fb4…`): on hg38, for
  five detectors, `--max-kmer-copies` 3 and 5 keep exactly the islands with
  that copy number in the tables above, with and without `-q`. Shores,
  shelves, open sea and clusters equal those of `annotate` (0.4.0) on the
  filtered islands, and the output without the option is identical to that of
  0.4.0. Table: `results/measures/filter_0.5.0.tsv`; script:
  `scripts/measures/check_filter.py`. The command under "Filter command" was
  run as written.
