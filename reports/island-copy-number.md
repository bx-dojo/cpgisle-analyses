# Copy number of a CpG island

An explanation of the copy number and its use as a filter. In our tests
(`reports/island-quality.md`) it is the best measure for telling reliable
from doubtful CpG islands without a repeat annotation.

In short:
- The copy number says how often an island's sequence occurs in the genome:
  1 or 2 for unique sequence, up to many thousands for a repeat.
- An island whose sequence is repeated is rarely one that experiments find
  non-methylated.
- Keeping the islands with at most 3 to 5 copies raises the share of
  confirmed islands for every detector and genome tested here, and keeps
  most of the confirmed ones.
- A low copy number means "not repeated". It does not prove that an island
  is non-methylated.

## Explanation

### Unique and repeated islands

Much of a genome consists of repeats: sequences that exist in many copies,
some of them rich in CpG. A detector looks at one stretch of sequence at a
time, so it reports such a copy like any other island. The rest of the
genome shows the difference:

![A unique island occurs at one place in the genome, a repeated island at six, on either strand](../results/measures/copies_places.svg)

Most repeated islands are methylated
([below](#read-coverage-of-the-repeated-islands)), so the number of copies
helps to judge an island. It needs only the genome sequence, no annotation
and no experiment.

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
which would count as extra copies.

From version 0.5.0 it can also filter by it. To keep the islands with at most
5 copies, as a BED file:

```bash
cpgisle detect ucsc --max-kmer-copies 5 -o low_copy.bed \
    --kmer-exclude-regex '_(alt|fix|hap\d*)$' hg38.fa
```

With `--shores`, `--shelves` or `--open-sea`, these regions are made from the
islands that are left. An island shorter than 16 bp has no copy number (`.`)
and is dropped; only `cpgcluster` reported such islands. The tables below
count them as kept. More is in cpgisle's
[user guide](https://bx-dojo.github.io/cpgisle/), "Quality measures".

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

The next table covers every detector. For each genome and detector, two values, for all islands and for those
with a copy number of at most 3 or 5:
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

A cut-off learned from each genome is not better than a fixed one
(`reports/island-quality.md`).

In short: 3 to 5 is a good start in these genomes. Report the cut-off, the
cpgisle version and the sequences left out of the counts with the results.

### Limits

- **Repeats are hard to measure.** Both experiments place short reads on
  the genome, and a read from a repeat often fits several places. Bio-CAP
  used only reads that fit one place (Long et al. 2013), so a
  non-methylated island inside a repeat can be missing from it. In human
  this does not explain the result: read counts of the Human Methylation
  Atlas show that nearly all of the most repeated islands were measured,
  and were methylated ([below](#read-coverage-of-the-repeated-islands)). For
  mouse and zebrafish it was not checked.
- **Not every tissue was sampled.** An island outside the experimental
  regions may be non-methylated in another tissue, so the shares are
  probably too low.
- **Three organisms.** In a polyploid genome, or an assembly in which
  duplicated sequence was not merged, real islands can have several copies
  and a cut-off of 3 to 5 may be too strict. This was not tested; look at
  the distribution of the values first.

## Evidence

### Method

The islands of cpgisle's five detectors on whole genomes were compared with
the regions that experiments found non-methylated: Bio-CAP in human (hg19),
mouse (mm9) and zebrafish (danRer7), and the Human Methylation Atlas in
human (hg38), all samples united. Both are described on the Reference sets
page (`reports/refsets.md`). An island counts as confirmed when it overlaps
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

In every genome and for every detector, confirmed islands have the lower
copy number. The repeat annotation of the UCSC genomes does about as well;
the other measures tested do not work in all three organisms
(`reports/island-quality.md`).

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

## Setup and reproduction

- Every table and definition: `reports/island-measures.md` (the
  full report) and `results/measures/summary.md`.
- Date: 2026-12-21 to 2026-12-23. Islands: cpgisle 0.3.2, five detectors
  with default settings, whole genomes; islands on the primary chromosomes
  are evaluated. The measures were computed with our own prototype,
  `scripts/measures/measures.py`; cpgisle 0.4.0 gives the same values. An
  island without a value (shorter than 16 bp) counts as kept.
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
  `scripts/measures/check_filter.py`. The filter command under "Command" was
  run as written.
