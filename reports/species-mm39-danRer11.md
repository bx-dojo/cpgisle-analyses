# The hg38 comparisons repeated on mouse (mm39) and zebrafish (danRer11)

The checks of the hg38 pages, repeated on two more genomes to see whether
their results depend on the genome.

In short:
- cpgisle `ucsc` reproduces UCSC's tables of both genomes, apart from one
  mouse island with an obs/exp of exactly 0.6, where the method requires more.
- cpgisle `cpgcluster` and CpGcluster.pl agree on more than 99.9% of the
  clusters of the human, mouse and zebrafish genomes.
- The other tools differ from cpgisle by about as much as on hg38.

## cpgisle `ucsc` vs the UCSC tables, whole assemblies

UCSC publishes two CpG island tables per assembly, both made with its own
tool `cpg_lh`: `cpgIslandExt` on the repeat-masked sequence and
`cpgIslandExtUnmasked` on the whole sequence. cpgisle `ucsc` is run on the
same assemblies in the same two ways (`--mask soft`, lowercase read as N;
`--mask none`), and every island is compared by its coordinates and its
printed columns.

| assembly | table | cpgisle | UCSC | identical | only in UCSC | `gcNum` differs | `obsExp` differs |
|---|---|---:|---:|---:|---:|---:|---:|
| hg38 | masked | 30 476 | 32 038 | 30 476 | 1 562 ¹ | 2 205 | 4 |
| hg38 | unmasked | 55 147 | 55 149 | 55 147 | 2 ² | 2 668 | 23 |
| mm39 | masked | 15 965 | 15 965 | 15 965 | 0 | 652 | 7 |
| mm39 | unmasked | 23 793 | 23 794 | 23 793 | 1 ³ | 833 | 7 |
| danRer11 | masked | 13 673 | 13 673 | 13 673 | 0 | 95 | 3 |
| danRer11 | unmasked | 53 471 | 53 471 | 53 471 | 0 | 2 665 | 22 |

"identical": islands with the same coordinates in both. The last two
columns count those identical islands on which a printed column differs;
every other column agrees on all of them.

1. 1 561 on sequences not in `hg38.fa.gz`, 1 with obs/exp exactly 3/5.
2. Both with obs/exp exactly 3/5.
3. With obs/exp exactly 3/5 (chr5:118375287–118375503).

No island is reported by cpgisle only. Apart from the 1 561 hg38 islands on
sequences that are not in the genome file, every difference comes from UCSC's
own arithmetic, as [on hg38](validation-hg38.md#ucsc-running-score):

- **The other islands only in UCSC** have obs/exp exactly 0.6, which `cpg_lh`
  accepts although the documented criterion is "> 0.6"
  (`ucsc-oe-single-precision`).
- **`gcNum`** in the UCSC tables is not the C+G count of the island
  (`ucsc-gcnum`).
- **`obsExp`** differs in the last printed digit, from UCSC's
  single-precision ratio.

Every island on one side only is recounted from the sequence and
explained in `results/validation/{hg38,mm39,danRer11}_ucsc_classified.tsv`.

Code: `scripts/validation/ucsc.sh` (comparison),
`scripts/validation/classify_ucsc.py` (recount). Results:
`results/validation/{mm39,danRer11}_ucsc_genome.md`.

In short: cpgisle reproduces UCSC's tables on mouse and zebrafish as on
human; the few differences are UCSC's own rounding.

## Every tool on one chromosome per assembly

The comparison of the [Tool differences](diff-chr21.md) page on mm39 chr19,
the smallest mouse autosome, and danRer11 chr21, close in size to hg38 chr21
(46.7 Mb), with hg38 chr21 for comparison. The tools are grouped by
[method](tools.md#the-methods).

### Islands

| method | tool | setting | hg38 chr21 | mm39 chr19 | danRer11 chr21 |
|---|---|---|---:|---:|---:|
| GGF | cpgisle | `ggf` | 5 886 | 5 177 | 12 380 |
|  | CpGIScan | 200/50/0.6 | 6 847 | 5 839 | 14 389 |
|  | marceelrf/cpg | `gardiner` | 6 907 | 6 133 | 14 870 |
|  | EMBOSS | newcpgreport, window 200 | 2 022 | 1 500 | 5 427 |
| Takai–Jones | cpgisle | `takai-jones` | 365 | 491 | 403 |
|  | CpGIScan | 500/55/0.65 (defaults) | 687 | 848 | 885 |
|  | marceelrf/cpg | `--criteria takai` | 729 | 905 | 923 |
| UCSC running score | cpgisle | `ucsc` | 754 | 667 | 1 519 |
|  | UCSC `cpg_lh` |  | 754 | 667 | 1 519 |
| CpGcluster | cpgisle | `cpgcluster` | 3 056 | 2 993 | 5 340 |
|  | CpGcluster.pl |  | 3 056 | 2 993 | 5 340 |
| HMM | cpgisle | `hmm` | 1 687 | 1 035 | 1 197 |
|  | CPGIFinder | defaults | failed ¹ | failed ¹ | failed ¹ |
|  | CPGIFinder | input split at N runs | 1 444 | 974 | 1 576 |
| own method | marceelrf/cpg | running sum ² | 1 177 | 1 008 | 1 512 |
|  | CpGProD |  | 1 256 | 1 096 | 2 507 |

1. `KeyError: 'N'` (`cpgifinder-n-lowercase` in `docs/DEFECTS.md`).
2. `gardiner --algorithm runningsum`.

### Agreement

The measures of the [audit](diff-chr21.md#method-of-the-audit):
- **Jaccard**: the bases two runs both call divided by the bases either calls
  (1.000: the same bases);
- **covered**: the share of the GGF region that a run calls;
- **inside**: the share of its bases that are in that region;
- **ends CG**: the share of its islands that end with CG;
- **GC wrong**: its islands with a wrong printed GC, of all its islands.

| method | tool | measure | hg38 chr21 | mm39 chr19 | danRer11 chr21 |
|---|---|---|---:|---:|---:|
| GGF | cpgisle `ggf` | covered | 1.000 | 1.000 | 1.000 |
|  |  | inside | 1.000 | 1.000 | 1.000 |
|  | CpGIScan 200/50/0.6 | Jaccard with cpgisle `ggf` | 0.761 | 0.785 | 0.779 |
|  |  | covered | 0.765 | 0.788 | 0.782 |
|  |  | inside | 0.993 | 0.995 | 0.996 |
|  |  | ends CG | 0.041 | 0.044 | 0.039 |
|  | marceelrf/cpg `gardiner` | Jaccard with cpgisle `ggf` | 0.698 | 0.673 | 0.772 |
|  |  | covered | 0.851 | 0.868 | 0.842 |
|  |  | inside | 0.795 | 0.750 | 0.902 |
|  | EMBOSS window 200 | Jaccard with cpgisle `ggf` | 0.347 | 0.334 | 0.411 |
|  |  | covered | 0.348 | 0.335 | 0.416 |
|  |  | inside | 0.996 | 0.994 | 0.975 |
|  |  | GC wrong | 1 083 of 2 022 | 795 of 1 500 | 2 627 of 5 427 |
| Takai–Jones | CpGIScan 500/55/0.65 | Jaccard with cpgisle `takai-jones` | 0.568 | 0.654 | 0.615 |
|  | marceelrf/cpg `takai` | Jaccard with cpgisle `takai-jones` | 0.464 | 0.506 | 0.584 |
| UCSC running score | UCSC `cpg_lh` | Jaccard with cpgisle `ucsc` | 1.000 | 1.000 | 1.000 |
| CpGcluster | CpGcluster.pl | Jaccard with cpgisle `cpgcluster` | 1.000 | 1.000 | 1.000 |
| HMM | CPGIFinder split | Jaccard with cpgisle `hmm` | 0.674 | 0.837 | 0.828 |
| own method | marceelrf/cpg running sum | Jaccard with `cpg_lh` | 0.249 | 0.310 | 0.181 |
|  |  | ends CG | 0.000 | 0.000 | 0.000 |

Full tables, with every tool, setting and measure and the Jaccard index of
every pair: `results/diff/{hg38_chr21,mm39_chr19,danRer11_chr21}/summary.md`.

### Findings

One subsection per method, in the order of the tables.

#### GGF

- **cpgisle `ggf`** calls all of the GGF region and nothing outside it on
  every chromosome (covered and inside 1.000).
- **The other tools with the same thresholds** differ from it by about as
  much on every genome (Jaccard: CpGIScan 0.76–0.79, marceelrf/cpg
  0.67–0.77, EMBOSS 0.33–0.41). CpGIScan calls 76–79% of the GGF region,
  marceelrf/cpg 84–87%, EMBOSS 33–42%. CpGIScan and EMBOSS call almost
  nothing outside it (inside 0.975–0.996); marceelrf/cpg calls 10–25% of
  its bases outside every qualifying window.
- **CpGIScan** ends about 4% of its islands with a CpG, as on hg38.
- **EMBOSS** prints wrong GC values on about half of its islands on every
  chromosome: it leaves the island's first base out
  (`emboss-first-base`). With its defaults, cpgplot and newcpgreport
  agree on mm39 chr19 but not on danRer11 chr21 (3 000 vs 3 002
  islands); every difference lies within 150 bp of an N run
  (`emboss-cpgplot-nrun`).
- **Island counts** depend on the genome: on danRer11 chr21 the GGF runs
  report about twice as many islands as on hg38 chr21 of the same size
  (cpgisle `ggf` 12 380 vs 5 886).

#### Takai–Jones

- **The other tools with the same thresholds** report about twice as many
  islands as cpgisle `takai-jones` on every chromosome (CpGIScan 687–885,
  marceelrf/cpg 729–923, cpgisle 365–491), and their islands overlap
  cpgisle's by about as much on every genome (Jaccard: CpGIScan
  0.57–0.65, marceelrf/cpg 0.46–0.58). As for GGF, the same thresholds
  give different islands.
- **Island counts** vary by at most 35% across the three chromosomes for
  all three tools (largest over smallest count 1.27–1.35), while the GGF
  and UCSC counts more than double (cpgisle `ggf` 2.39, `ucsc` 2.28).
  Counts alone do not say which islands are real; that is the question of
  the [Reference sets](refsets.md) page.

#### UCSC running score

- **`cpg_lh` and cpgisle `ucsc`** report the same islands on all three
  chromosomes (Jaccard 1.000; identical coordinates, checked with `cmp`
  on the normalised outputs). On danRer11 chr21 they report twice as many
  as on hg38 chr21 (1 519 vs 754).

#### CpGcluster

- **CpGcluster.pl and cpgisle `cpgcluster`** report the same islands on
  all three chromosomes (Jaccard 1.000, identical coordinates). The
  comparison on every sequence of the whole assemblies follows in the next
  section.

#### HMM

- **CPGIFinder with its defaults** fails on every chromosome at the first
  N (`cpgifinder-n-lowercase`).
- **CPGIFinder on the pieces between N runs** overlaps cpgisle `hmm` by
  0.67–0.84: two HMM detectors with different parameters.

#### Own method

- **The marceelrf/cpg running sum** overlaps `cpg_lh` by 0.18–0.31 only,
  and none of its islands ends with a CpG on any chromosome: it is not the
  UCSC procedure (`marceelrf-runningsum`).
- **CpGProD** follows its documented method with inclusive thresholds, as
  on hg38: GC ≥ 0.5, obs/exp ≥ 0.6 and length ≥ 500 reproduce 1 096 of 1 096
  islands on mm39 chr19 and 2 506 of 2 507 on danRer11 chr21; the
  documented strict reading reproduces 548 and 147
  (`results/cpgprod/*_definition.tsv`, `cpgprod-thresholds`).

Code: `scripts/normalize_output.py` (conversion) and
`scripts/audit_islands.py` (audit), as on the Tool differences page.

In short: the results of hg38 chr21 hold on mouse and zebrafish.

## CpGcluster.pl vs cpgisle on every sequence

CpGcluster joins neighbouring CpGs into clusters when their distance is
below a threshold, which it sets for each sequence from the distances
between consecutive CpGs (by default their median). CpGcluster.pl and
cpgisle `cpgcluster` are compared on every sequence of the three whole
assemblies (p = 50, p-value cut-off 1E-5, uppercased).

| assembly | sequences | CpGcluster.pl | cpgisle | identical | threshold differs ¹ | cluster differs ² |
|---|---:|---:|---:|---:|---:|---:|
| hg38 | 455 | 208 087 | 208 087 | 208 079 | 102 | 8 |
| mm39 | 61 | 123 643 | 123 643 | 123 642 | 16 | 1 |
| danRer11 | 1 923 | 189 927 | 189 927 | 189 775 | 350 | 77 |

The middle columns count clusters; the last two count sequences.

1. Sequences on which the script's threshold and cpgisle's differ. Of
   these, one is a primary chromosome: mm39 chrM, with no effect on its
   clusters.
2. Sequences with at least one cluster that differs.

The thresholds compared are the script's, inferred from its output, and
cpgisle's interpolated median, which leaves out the distances across N
runs. Every sequence with a differing cluster is one on which the two
thresholds differ, and the inferred rule of the script accounts for all
521 657 of its clusters on the three assemblies.

**Found on danRer11: N runs change the script's threshold**
(`cpgcluster-n-runs` in `docs/DEFECTS.md`). chr9 has 699 N runs (mostly
100 N). CpGcluster.pl leaves the distances that span an N run out of its
percentile (and the start term when the sequence starts with N); a pair of
187-bp sequences that differ only in 10 A vs 10 N shows this
(`tests/defects/cpgcluster-n-runs/`). On chr9 its threshold is then 24,
while the median of every distance between consecutive CpGs is 25; chr9
is the only primary chromosome of the three assemblies where the N runs
change the threshold.

cpgisle leaves the distances across N runs out too, since the length of an
assembly gap is a convention: its median on chr9 is 24, and both tools report
the same 6 453 clusters. On every sequence that differs, the script takes
another value than the median as its threshold (`cpgcluster-median`); cpgisle
uses the median.

Code: `scripts/cpgcluster_genome.py` (comparison),
`scripts/cpgcluster_rule.py` (threshold rule). Results:
`results/cpgcluster/{asm}_per_sequence.tsv`, thresholds in
`{asm}_thresholds.tsv`, rule check in `{asm}_rule_check.tsv`.

In short: the two agree on more than 99.9% of the clusters; every
difference comes from how the threshold is computed.

## Not run here

Checks of the hg38 pages that were not repeated on these assemblies.

- **CPGIFinder on whole assemblies**: a run on hg38 takes about 10 h
  (`results/cpgifinder/hg38_genome_pieces.tsv`).
- **Timings**: the [benchmark](bench-hg38.md) is on hg38 only.
- **Window and HMM checks** of the [validation](validation-hg38.md): they test
  cpgisle against its own specification and do not depend on the assembly.

## Setup and reproduction

Date: 2026-12-17. Branch `analysis/setup`. cpgisle 0.5.0 release
binary (rerun 2026-12-25); the other tools as pinned in
`config/tools.yaml`: UCSC `cpg_lh` SHA-256 `fb68bfca…`, CpGIScan 1.0, marceelrf/cpg 0.3.1, EMBOSS
6.6.0.0, CpGcluster.pl 2.0, CpGProD 2001 binary, CPGIFinder `8ea67de`; the
same 22 runs as on hg38 (`config/runs.yaml`). Machine: Intel Core Ultra 7
255H, 16 logical cores, 30 GB RAM, Linux 7.0.0.

| input | source | check |
|---|---|---|
| mm39 assembly (61 sequences, soft-masked) | UCSC `mm39.fa.gz` ¹ | MD5 from `bigZips/md5sum.txt` |
| mm39 chr19 (61.4 Mb, 3.2 Mb N) | UCSC `chr19.fa.gz` ² | SHA-256 in `data/mm39/chr19.fa.gz.meta` |
| danRer11 assembly (1 923 sequences, soft-masked) | UCSC `danRer11.fa.gz` ³ | MD5 from `bigZips/md5sum.txt` |
| danRer11 chr21 (45.9 Mb, 65 kb N) | cut from the assembly ⁴ | as the assembly |
| UCSC `cpgIslandExt`, `cpgIslandExtUnmasked` | UCSC `database/` ⁵ | SHA-256 pinned in `config/config.yaml` |

All downloaded 2026-12-16 (UTC).

1. `goldenPath/mm39/bigZips/mm39.fa.gz` (Last-Modified 2020-09-10).
2. `goldenPath/mm39/chromosomes/chr19.fa.gz`.
3. `goldenPath/danRer11/bigZips/danRer11.fa.gz` (Last-Modified
   2017-06-09).
4. With `samtools faidx`; UCSC has no `chromosomes/` directory for
   danRer11.
5. `goldenPath/{mm39,danRer11}/database/`; Last-Modified 2020-07-30 and
   2020-07-27 (mm39), 2017-11-01 (danRer11).

The chromosomes are uppercased for the tool comparison, as on hg38, so
soft-masking plays no role there.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 diff species
scripts/check_defects.sh                          # minimal inputs, docs/DEFECTS.md
```

The first run took 45 minutes including the downloads; most of it was
CPGIFinder on the two chromosomes and CpGcluster.pl on every sequence.
UCSC comparison: `scripts/validation/ucsc.sh`.

## Version checks

Kept in this report for the record; the website leaves this section out.

First run with cpgisle 0.3.1 (2026-12-17), whose `cpgcluster` median took
every distance between consecutive CpGs, including those across N runs.
CpGcluster.pl vs cpgisle 0.3.1: hg38 the same counts with 100 differing
thresholds; mm39 the same counts with 14; danRer11 190 060 clusters from
cpgisle, 189 055 identical, 292 differing thresholds (one primary, chr9)
and 62 sequences with a differing cluster. On chr9 the 0.3.1 median was
25: 6 453 vs 6 585 clusters, 5 719 identical, and cpgisle 0.3.1 at
`--distance-percentile 49` reproduced all 6 453.

With cpgisle 0.3.2 (rerun 2026-12-18), which leaves those distances out,
29 unplaced danRer11 contigs that matched with 0.3.1 now differ (by the
script's index rule, `cpgcluster-median`), while 14 sequences (chr9 among
them) now match. The rerun with cpgisle 0.5.0 on 2026-12-25
(branch `analysis/cpgisle-0.5.0`) changed nothing. cpgisle 0.5.1, pinned
since the same day, gives the same islands in every run
(`results/validation/outputs_0.5.0_0.5.1.tsv`), so nothing was rerun.
