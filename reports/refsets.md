# All tools against reference sets of non-methylated regions

Every tool scored against regions that experiments found unmethylated,
in human, mouse and zebrafish.

In short:
- **Human and mouse**: the strict criteria of Takai and Jones agree best with
  the experiments.
- **Best run**: against the Human Methylation Atlas it is cpgisle
  `takai-jones`; against Bio-CAP it is marceelrf/cpg `takai`, whose longer
  islands suit the broad regions of that experiment.
- **Zebrafish**: no tool finds the regions, with or without a GC criterion.
- cpgisle `ucsc` and `cpgcluster` score the same as the original tools.

![Agreement of every tool with the experiments in human, mouse and zebrafish. In human and mouse the Takai–Jones runs score highest or close to it, in zebrafish every tool is close to 0](../results/refsets/agreement.svg)

Each dot is one set of regions: for the Methylation Atlas the regions
unmethylated in any cell type, in all of them and in hepatocytes, for Bio-CAP
one sample each. The measure (MCC) is explained under [Scoring](#scoring), the
values are in the tables below. CPGIFinder with its defaults is not shown,
because it gives no output on a genome.

## The references

The UCSC CpG island track is the output of one method (`cpg_lh`), so it
cannot be the ground truth for comparing methods. The regions used here come
from experiments; no sequence rule defines them. There are two references:
one assay applied to all three species, and a second human reference from a
different assay.

| reference | assay | assembly | samples |
|---|---|---|---|
| [Bio-CAP non-methylated islands](#bio-cap-human-mouse-and-zebrafish) | CxxC affinity capture | hg19, mm9, danRer7 | 8 samples |
| [Human Methylation Atlas unmethylated regions](#human-methylation-atlas-hg38) | whole-genome bisulfite sequencing | hg38 | 39 cell types |

Each reference is scored on the assembly it was made on; there is no
liftover. All tools are therefore also run on hg19, mm9 and danRer7. The
methods below are common to both; each reference then has its own section,
and the last section puts the two together.

## Common methods

### Inputs and runs

The same inputs for every tool, and how three tool defects were handled.

- **Input.** Each assembly downloaded from UCSC `bigZips` (MD5 from
  `md5sum.txt`; mm9 publishes none, so its SHA-256 at download is pinned),
  uppercased (`work/inputs/{asm}_genome.fa`), every sequence including
  random, unplaced and alternative ones. Tools run with masking off, as on
  the [Tool differences](diff-chr21.md) page.
- **Runs.** Every run of `config/runs.yaml` (documented defaults and
  thresholds matched to cpgisle). On whole assemblies CpGcluster.pl and
  CPGIFinder go through their per-sequence runners (CpGcluster.pl takes one
  sequence per file; CPGIFinder reads one N-free record, defect
  `cpgifinder-n-lowercase`). Plain CPGIFinder on a genome fails as on the
  Tool differences page (same defect) and is scored as a run with no
  output.
- **CpGProD.** Its binary is 32-bit and cannot open a file of 2 GiB or
  more: it prints an error on stdout, exits 0 and writes no output (defect
  `cpgprod-2gib`). hg38, hg19 and mm9 are larger, so on whole assemblies
  CpGProD runs on parts below 1 GiB cut at record boundaries
  (`scripts/split_fasta_bytes.py`, rule `genome_cpgprod_split`) and the
  outputs are concatenated. CpGProD reads each record on its own, so the
  parts do not change its islands; danRer7, below the limit, gives the same
  output both ways.
- **EMBOSS `cpgreport`.** Read from its text report, not from its GFF:
  with more than one record the GFF lists every feature under the first
  record's name (defect `emboss-cpgreport-gff-names`).

### Scoring

Every run is scored per base and per island on the primary chromosomes,
for each assembly and reference set. The universe is the non-N bases of the
primary chromosomes (`chr([0-9]+|X|Y)`): predictions and reference regions
are united and cut to it. Other sequences (unplaced contigs, haplotypes,
chrM) are not scored, because the human and mouse Bio-CAP sets have no
regions there. The measures, named as the columns of the tables below:

| column | question | measure |
|---|---|---|
| MCC | How well do the run and the reference agree, base by base? | Matthews correlation coefficient over the universe ¹ |
| island recall | How many reference regions does the run find? | fraction of reference regions with at least one predicted base |
| island precision | How many predicted islands are in a reference region? | fraction of predicted islands with at least one reference base |
| bp sensitivity | How much of the reference does the run cover? | fraction of reference bases predicted |
| bp precision | How much of the run is reference? | fraction of predicted bases in the reference |

1. From TP, FP, FN and TN, the bases counted over the universe; 1 means
   identical, 0 no better than chance. The full tables also have
   specificity, F1 and the bp Jaccard index.

Code: `scripts/refsets/score.py` (universe: `scripts/refsets/acgt_bed.py`);
one row per (set, run) in `results/refsets/{asm}/{biocap,hma}.tsv`. It was
checked against the older scoring script `scripts/score_islands.py` on
hg38 chr21 against the UCSC unmasked islands: identical values.

One limit holds for both references:

- **Many small islands win recall.** A run that reports a very large number
  of short islands (EMBOSS `cpgreport`, `newcpgseek`) hits almost every
  reference region and has near-perfect island recall with very low
  precision. Recall is always shown next to precision, and MCC (per base)
  is the single summary.

### Composition

How CpG-rich each reference set is, compared with its genome. Regions are
united per set and cut to the scored sequences. The columns:

| column | measure |
|---|---|
| GC | (C+G)/L, pooled over all bases of the set (L = A+C+G+T) |
| CpG per kb | CpG count per 1 000 bases, pooled |
| CpG obs/exp | observed over expected CpG, CpG·L/(C·G), pooled |
| meet GGF | fraction of regions that as a whole have L ≥ 200, GC ≥ 50% and obs/exp > 0.6 |
| meet Takai–Jones | fraction of regions that as a whole have L ≥ 500, GC ≥ 55% and obs/exp ≥ 0.65 |

Code: `scripts/refsets/composition.py` (rule `refset_composition`);
tables `results/refsets/{asm}/{refset}_composition.tsv`, rendered with
medians over regions in `results/refsets/summary.md` and, for every atlas
cell type, `results/refsets/hg38_hma_sets.md`.

## Bio-CAP: human, mouse and zebrafish

### The reference

Long et al. 2013, *eLife* 2:e00348. A protein domain that binds
unmethylated CpG (CxxC) captures the unmethylated CpG-rich DNA, which is
then sequenced. Peaks are called with MACS 1.4 against the input, kept
when found in both biological replicates and merged when closer than
200 bp (GEO sample descriptions). It is the one method applied to all
three species, on the assemblies the peaks were called on. One set per
sample:

| species | assembly | sample | set | regions ¹ |
|---|---|---|---|---:|
| human | hg19 | liver | `hs_liver` | 35 325 |
|  |  | testes | `hs_testes` | 40 697 |
| mouse | mm9 | liver | `mm_liver` | 18 142 |
|  |  | testes | `mm_testes` | 33 806 |
|  |  | ES cells | `mm_es` | 26 115 |
| zebrafish | danRer7 | liver | `dr_liver` | 34 300 |
|  |  | testes | `dr_testes` | 26 322 |
|  |  | 24 hpf embryos | `dr_24hpf` | 27 550 |

1. After the cut to the scored universe ([Scoring](#scoring)), as in the
   table headings of `results/refsets/summary.md`.

Source: GEO GSE43512 (files Last-Modified 2013-01-15), downloaded
2026-12-17 (UTC); SHA-256 per file in `config/config.yaml`.
Code: `scripts/refsets/prepare.py`.

### Limits

- **Bio-CAP peaks are broad.** The peaks are merged within 200 bp, so they
  are often longer than the islands of any method; per-base sensitivity is
  bounded below 1 for that reason alone. Per-island recall (a reference
  region with any predicted base) is less affected. As whole regions, few
  peaks meet a CpG island definition even in mammals (composition below),
  although their pooled CpG density is 3.7 to 4.5 times the genome's.
- **Repeats.** Bio-CAP used "only uniquely mapping reads" (Long et al.
  2013, Materials and methods; Bowtie 0.12.7, MACS 1.4.0), so unmethylated
  regions in repeats are under-represented in the reference, while every
  tool here reads the uppercased, unmasked genome and reports islands in
  repeats. This lowers precision for all tools; tools that report more
  islands in repeats lose more.

### Composition

| set | GC | CpG per kb | CpG obs/exp | meet GGF | meet Takai–Jones |
|---|---:|---:|---:|---:|---:|
| `hs_liver` | 0.559 | 45.0 | 0.576 | 0.327 | 0.172 |
| `hs_testes` | 0.540 | 43.1 | 0.591 | 0.266 | 0.115 |
| hg19 genome | 0.409 | 9.9 | 0.236 | | |
| `mm_liver` | 0.518 | 33.9 | 0.505 | 0.155 | 0.036 |
| `mm_testes` | 0.509 | 31.1 | 0.479 | 0.122 | 0.033 |
| `mm_es` | 0.521 | 33.8 | 0.498 | 0.167 | 0.053 |
| mm9 genome | 0.418 | 8.3 | 0.191 | | |
| `dr_liver` | 0.378 | 25.5 | 0.714 | 0.004 | 0.000 |
| `dr_testes` | 0.379 | 26.9 | 0.750 | 0.004 | 0.001 |
| `dr_24hpf` | 0.379 | 26.8 | 0.748 | 0.004 | 0.001 |
| danRer7 genome | 0.366 | 17.9 | 0.534 | | |

In short: the human and mouse peaks are CpG-rich, yet only 12–33% of
them meet the GGF criteria as a whole; the zebrafish peaks are hardly
different from their genome.

### Human and mouse

Per-base MCC against the hg19 and mm9 samples, grouped by
[method](tools.md#the-methods); the rows are the runs of the Tool differences
page.
Full tables, with every run and measure: `results/refsets/summary.md`,
made by `scripts/refsets/summarize.py`.

| method | tool | setting | `hs_liver` | `hs_testes` | `mm_liver` | `mm_testes` | `mm_es` |
|---|---|---|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 0.319 | 0.363 | 0.309 | 0.336 | 0.329 |
|  | CpGIScan | 200/50/0.6 | 0.284 | 0.325 | 0.291 | 0.312 | 0.307 |
|  | marceelrf/cpg | `gardiner` | 0.376 | 0.426 | 0.425 | 0.403 | 0.411 |
|  | EMBOSS | newcpgreport, window 200 ¹ | 0.368 | 0.399 | 0.342 | 0.321 | 0.341 |
| Takai–Jones | cpgisle | `takai-jones` | 0.490 | 0.482 | 0.436 | 0.380 | 0.422 |
|  | CpGIScan | 500/55/0.65 (defaults) | 0.508 | 0.515 | 0.476 | 0.423 | 0.467 |
|  | marceelrf/cpg | `--criteria takai` | 0.534 | 0.552 | 0.540 | 0.466 | 0.512 |
| UCSC running score | cpgisle | `ucsc` | 0.408 | 0.415 | 0.356 | 0.314 | 0.348 |
|  | UCSC `cpg_lh` |  | 0.408 | 0.415 | 0.356 | 0.314 | 0.348 |
| CpGcluster | cpgisle | `cpgcluster` | 0.331 | 0.360 | 0.327 | 0.329 | 0.339 |
|  | CpGcluster.pl |  | 0.331 | 0.360 | 0.327 | 0.329 | 0.339 |
| HMM | cpgisle | `hmm` | 0.381 | 0.362 | 0.350 | 0.319 | 0.353 |
|  | CPGIFinder | defaults | no output ² |  |  |  |  |
|  | CPGIFinder | input split at N runs ³ | 0.391 | 0.384 | 0.353 | 0.318 | 0.353 |
| own method | marceelrf/cpg | running sum ⁴ | 0.374 | 0.415 | 0.456 | 0.397 | 0.425 |
|  | EMBOSS | cpgreport | 0.246 | 0.260 | 0.189 | 0.189 | 0.195 |
|  | EMBOSS | newcpgseek | 0.291 | 0.306 | 0.239 | 0.236 | 0.246 |
|  | CpGProD |  | 0.463 | 0.517 | 0.448 | 0.432 | 0.451 |

1. `cpgplot` with a 200-bp window scores the same in human and mouse
   (two more islands on hg38, defect `emboss-cpgplot-nrun`); full tables.
2. CPGIFinder stops at the first N or lowercase base (defect
   `cpgifinder-n-lowercase`) and writes no output on a genome; scored as a
   run with no output (0 in the full tables).
3. Not a default run: the input cut into N-free records, given to
   CPGIFinder one by one.
4. `gardiner --algorithm runningsum`.

#### GGF

- Among the 200-bp definitions marceelrf/cpg `gardiner` scores highest on
  every sample (MCC 0.376–0.426), as `takai` does among the Takai–Jones
  runs: the same extension of its islands into the flanks (see
  [The two references together](#the-two-references-together)).

#### Takai–Jones

- **The Takai–Jones runs score highest.** On every sample the order is
  marceelrf/cpg `takai` (hg19 liver 0.534, mm9 liver 0.540), then
  CpGIScan defaults (0.508, 0.476) and cpgisle `takai-jones` (0.490,
  0.436). marceelrf/cpg `takai` covers more of the broad peaks (bp
  sensitivity, hg19 liver: 0.474 against 0.317 for cpgisle).

#### HMM

- CPGIFinder (input split at N runs) gives 0.391 against hg19 liver and
  0.353 against mm9 liver; cpgisle `hmm` 0.381 and 0.350.

#### Own method

- **CpGProD** is close to the Takai–Jones runs (hg19 liver 0.463, mm9
  liver 0.448; hg19 testes 0.517, above cpgisle `takai-jones`).
- **EMBOSS `cpgreport` and `newcpgseek`** score MCC 0.189–0.306.

The UCSC running score and CpGcluster rows are discussed with both
references together.

In short: against Bio-CAP in human and mouse the Takai–Jones runs and
CpGProD score highest, led by marceelrf/cpg `takai`, whose long islands
suit the broad peaks.

### Zebrafish

The same runs against the three zebrafish samples. Notes 1–4 as under the
human and mouse table.

| method | tool | setting | MCC liver | MCC testes | MCC 24 hpf | island recall, liver | island precision, liver |
|---|---|---|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 0.050 | 0.058 | 0.057 | 0.543 | 0.069 |
|  | CpGIScan | 200/50/0.6 | 0.051 | 0.059 | 0.058 | 0.537 | 0.071 |
|  | marceelrf/cpg | `gardiner` | 0.048 | 0.057 | 0.056 | 0.541 | 0.072 |
|  | EMBOSS | newcpgreport, window 200 ¹ | 0.044 | 0.054 | 0.052 | 0.320 | 0.085 |
| Takai–Jones | cpgisle | `takai-jones` | 0.009 | 0.014 | 0.013 | 0.038 | 0.113 |
|  | CpGIScan | 500/55/0.65 (defaults) | 0.021 | 0.029 | 0.027 | 0.065 | 0.098 |
|  | marceelrf/cpg | `--criteria takai` | 0.014 | 0.021 | 0.019 | 0.066 | 0.100 |
| UCSC running score | cpgisle | `ucsc` | 0.038 | 0.049 | 0.046 | 0.158 | 0.130 |
|  | UCSC `cpg_lh` |  | 0.038 | 0.049 | 0.046 | 0.158 | 0.130 |
| CpGcluster | cpgisle | `cpgcluster` | 0.038 | 0.051 | 0.047 | 0.298 | 0.102 |
|  | CpGcluster.pl |  | 0.038 | 0.051 | 0.047 | 0.298 | 0.102 |
| HMM | cpgisle | `hmm` | 0.015 | 0.023 | 0.021 | 0.107 | 0.116 |
|  | CPGIFinder | defaults | no output ² |  |  |  |  |
|  | CPGIFinder | input split at N runs ³ | 0.018 | 0.027 | 0.024 | 0.133 | 0.114 |
| own method | marceelrf/cpg | running sum ⁴ | −0.000 ⁵ | 0.004 | 0.004 | 0.071 | 0.058 |
|  | EMBOSS | cpgreport | 0.043 | 0.054 | 0.052 | 1.000 | 0.044 |
|  | EMBOSS | newcpgseek | 0.046 | 0.058 | 0.055 | 0.968 | 0.052 |
|  | CpGProD |  | 0.050 | 0.061 | 0.062 | 0.204 | 0.101 |

5. A value just below 0, rounded.

Every run is close to chance: per-base MCC at most 0.062 (CpGProD,
24 hpf) and at most 0.029 for the Takai–Jones runs; CPGIFinder gives
0.018–0.027. The permissive 200-bp runs recall about half to two thirds
of the regions (liver 0.537–0.543, testes 0.660–0.664) at island
precision near 0.07. This is what Long et al. (2013,
Results, "Nucleotide properties within NMIs are variable in different
vertebrate genomes") report for the same data: "In zebrafish, NMI CpG O/E
is high yet the GC content is almost indistinguishable from surrounding DNA
sequence … this leads to a general failure of CGI prediction to accurately
identify NMIs." The composition tables agree: the zebrafish regions have
GC 0.378 against 0.366 for the genome (liver; obs/exp 0.714 against 0.534),
and 0.4% of them meet the GGF criteria as a whole (hg19 liver 32.7%).
No method compared here, cpgisle's included, finds zebrafish
non-methylated islands from sequence. This says nothing about methods trained
on the regions: the spectrum-kernel SVM of Huska and Vingron (2016,
[doi:10.1371/journal.pcbi.1005249](https://doi.org/10.1371/journal.pcbi.1005249))
reaches AUROC 0.91 to 0.98 in cold-blooded species. What fails here are the
published definitions, not sequence as such. The methods without a GC threshold do
no better (CpGcluster MCC 0.038–0.051, cpgisle `hmm` 0.015–0.023), so the
GC criterion alone does not explain it; the exploratory runs below remove it
from two definitions directly.

In short: no island definition finds the zebrafish regions.

### Zebrafish without a GC criterion (exploratory)

Does the GC criterion cause the failure in zebrafish? Two cpgisle runs use
their published thresholds with the GC criterion off (`--min-gc 0`):
`ggf_nogc` keeps L ≥ 200 and obs/exp > 0.6 per 200-bp window;
`takai_jones_nogc` keeps L ≥ 500, obs/exp ≥ 0.65 and the window condition of
at least 7 CpGs per 200 bp. They are scored against Bio-CAP on danRer7,
and on hg19 and mm9 as controls, next to the same runs with GC. They are
not in the main tables; the rows of the runs with GC are identical to
those in the main tables.

Runs: `config/runs_exploratory.yaml`; tables
`results/refsets/{hg19,mm9,danRer7}/biocap_gcfree.tsv`, rendered in
`results/refsets/gcfree.md` with the fraction of the scored genome each
run covers.

- **Takai–Jones without GC is the best zebrafish run, and still weak.**
  MCC 0.102 (liver), 0.131 (testes) and 0.124 (24 hpf), against at most
  0.062 for every run of the main tables; island recall 0.576–0.784 at
  island precision 0.097–0.106. Its islands cover 0.169 of the scored
  genome.
- **GGF without GC covers most of the genome.** Its islands cover 0.615
  of the scored genome, so it recalls almost every region (island recall
  0.993–0.999, bp sensitivity 0.794–0.811) at bp precision 0.048–0.049,
  MCC 0.073–0.078. With the genome's pooled obs/exp at 0.534, obs/exp > 0.6 in a
  200-bp window is common in zebrafish, and obs/exp without GC or a CpG floor
  does not separate the regions from the rest.
- **The GC criterion explains part of the failure, not all of it.**
  Removing it lifts the Takai–Jones run from MCC 0.009–0.014 to
  0.102–0.131. But even with the CpG density floor kept, about nine
  predicted bases in ten lie outside the reference (bp precision
  0.081–0.093).
- **In human and mouse, the GC criterion helps or is neutral.** Without
  it, GGF drops from MCC 0.319–0.363 to 0.210–0.254 on hg19 and from
  0.309–0.336 to 0.192–0.221 on mm9, and covers 0.133 (hg19) and 0.095
  (mm9) of the scored genome instead of 0.049 and 0.027. Takai–Jones
  changes little (hg19 0.482–0.490 to 0.452–0.484, mm9 0.380–0.436 to
  0.377–0.413): island recall rises (hg19 0.483–0.498 to 0.543–0.592,
  mm9 0.372–0.659 to 0.439–0.716) and bp precision falls (hg19
  0.779–0.846 to 0.552–0.651, mm9 0.888–0.915 to 0.649–0.699). The GC
  threshold suits mammalian genomes (both definitions were set on human
  sequence). Even without it, the best zebrafish run (MCC 0.131) stays far
  below the mammalian runs with it (Takai–Jones 0.380–0.490).

In short: dropping the GC criterion helps in zebrafish only a little and
hurts in human and mouse.

## Human Methylation Atlas: hg38

### The reference

Loyfer et al. 2023, *Nature* 613:355. Whole-genome bisulfite sequencing of
39 sorted cell types: a second human reference from a different assay
(bisulfite sequencing, not affinity capture). Per cell type, the regions
where at least 85% of the fragments covering at least 4 CpGs are
unmethylated (UCSC track description), on hg38. The sets scored:

| set | regions ¹ | the region is unmethylated in |
|---|---:|---|
| `any` | 156 836 | at least one cell type |
| `all` | 8 021 | all 39 cell types (the constitutive core) |
| `Liver-Hep` | 40 648 | hepatocytes, the cell type closest to the Bio-CAP liver samples |
| one per other cell type |  | that cell type (38 sets) ² |

1. After the cut to the scored universe ([Scoring](#scoring)), as in the
   table headings of `results/refsets/summary.md`.
2. MCC and island recall in `results/refsets/hg38_hma_sets.md`; the
   tables below use `all`, `any` and `Liver-Hep`.

Source: UCSC track `humanMethylationAtlasSummary`, subtrack "All
Unmethylated Regions", `hmaSummaryUnmethylated.bb` (Last-Modified
2026-02-05), downloaded 2026-12-17 (UTC); SHA-256 in `config/config.yaml`.
Code: `scripts/refsets/prepare.py`.

### Limits

- **Not every non-methylated region is a CpG island.** Tissue-specific
  unmethylated regions include enhancers and other CpG-poor elements that
  no sequence-based definition is meant to find. The `any` set holds them
  all, from every cell type; `all` is the constitutively unmethylated core
  and is the set closest to what CpG island methods aim at. Recall against
  `any` is bounded well below 1 for every method.

### Composition

| set | GC | CpG per kb | CpG obs/exp | meet GGF | meet Takai–Jones |
|---|---:|---:|---:|---:|---:|
| `all` | 0.625 | 78.3 | 0.802 | 0.945 | 0.808 |
| `any` | 0.592 | 58.8 | 0.672 | 0.153 | 0.086 |
| `Liver-Hep` | 0.622 | 72.9 | 0.755 | 0.423 | 0.291 |
| hg38 genome | 0.409 | 10.0 | 0.240 | | |

In short: 94.5% of the `all` regions meet the GGF criteria as a whole,
against 15.3% of the `any` regions.

### Results

Per-base MCC against the three main sets, grouped by
[method](tools.md#the-methods); the rows are the runs of the Tool differences
page.
Full tables: `results/refsets/summary.md` (main sets) and
`results/refsets/hg38_hma_sets.md` (MCC and island recall for every cell
type), made by `scripts/refsets/summarize.py`.

| method | tool | setting | `all` | `any` | `Liver-Hep` |
|---|---|---|---:|---:|---:|
| GGF | cpgisle | `ggf` | 0.247 | 0.322 | 0.313 |
|  | CpGIScan | 200/50/0.6 | 0.225 | 0.293 | 0.287 |
|  | marceelrf/cpg | `gardiner` | 0.254 | 0.330 | 0.319 |
|  | EMBOSS | newcpgreport, window 200 ¹ | 0.357 | 0.402 | 0.434 |
| Takai–Jones | cpgisle | `takai-jones` | 0.493 | 0.528 | 0.586 |
|  | CpGIScan | 500/55/0.65 (defaults) | 0.462 | 0.506 | 0.550 |
|  | marceelrf/cpg | `--criteria takai` | 0.421 | 0.478 | 0.505 |
| UCSC running score | cpgisle | `ucsc` | 0.406 | 0.455 | 0.497 |
|  | UCSC `cpg_lh` |  | 0.406 | 0.454 | 0.497 |
| CpGcluster | cpgisle | `cpgcluster` | 0.303 | 0.368 | 0.380 |
|  | CpGcluster.pl |  | 0.303 | 0.368 | 0.380 |
| HMM | cpgisle | `hmm` | 0.295 | 0.390 | 0.385 |
|  | CPGIFinder | defaults | no output ² |  |  |
|  | CPGIFinder | input split at N runs ³ | 0.333 | 0.418 | 0.428 |
| own method | marceelrf/cpg | running sum ⁴ | 0.316 | 0.332 | 0.354 |
|  | EMBOSS | cpgreport | 0.206 | 0.274 | 0.263 |
|  | EMBOSS | newcpgseek | 0.251 | 0.327 | 0.319 |
|  | CpGProD |  | 0.355 | 0.421 | 0.434 |

1. `cpgplot` with a 200-bp window scores the same in human and mouse
   (two more islands on hg38, defect `emboss-cpgplot-nrun`); full tables.
2. CPGIFinder stops at the first N or lowercase base (defect
   `cpgifinder-n-lowercase`) and writes no output on a genome; scored as a
   run with no output (0 in the full tables).
3. Not a default run: the input cut into N-free records, given to
   CPGIFinder one by one.
4. `gardiner --algorithm runningsum`.

Against the constitutive core (`all`, 8 021 regions), island by island and
base by base. Notes 1–4 as above.

| method | tool | setting | islands | island recall | island precision | bp sensitivity | bp precision |
|---|---|---|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 361 921 | 0.999 | 0.028 | 0.875 | 0.074 |
|  | CpGIScan | 200/50/0.6 | 424 232 | 0.990 | 0.038 | 0.710 | 0.076 |
|  | marceelrf/cpg | `gardiner` | 432 045 | 0.999 | 0.036 | 0.927 | 0.073 |
|  | EMBOSS | newcpgreport, window 200 ¹ | 122 352 | 0.994 | 0.096 | 0.726 | 0.180 |
| Takai–Jones | cpgisle | `takai-jones` | 26 441 | 0.954 | 0.301 | 0.759 | 0.324 |
|  | CpGIScan | 500/55/0.65 (defaults) | 49 481 | 0.983 | 0.244 | 0.826 | 0.263 |
|  | marceelrf/cpg | `--criteria takai` | 52 006 | 0.986 | 0.253 | 0.888 | 0.204 |
| UCSC running score | cpgisle | `ucsc` | 51 400 | 0.973 | 0.156 | 0.658 | 0.255 |
|  | UCSC `cpg_lh` |  | 51 402 | 0.973 | 0.156 | 0.658 | 0.255 |
| CpGcluster | cpgisle | `cpgcluster` | 198 445 | 0.992 | 0.092 | 0.655 | 0.145 |
|  | CpGcluster.pl |  | 198 445 | 0.992 | 0.092 | 0.655 | 0.145 |
| HMM | cpgisle | `hmm` | 80 428 | 0.977 | 0.114 | 0.663 | 0.136 |
|  | CPGIFinder | defaults | no output ² |  |  |  |  |
|  | CPGIFinder | input split at N runs ³ | 72 201 | 0.979 | 0.130 | 0.649 | 0.175 |
| own method | marceelrf/cpg | running sum ⁴ | 75 030 | 0.845 | 0.096 | 0.699 | 0.147 |
|  | EMBOSS | cpgreport | 20 040 157 | 1.000 | 0.004 | 0.719 | 0.064 |
|  | EMBOSS | newcpgseek | 2 893 025 | 1.000 | 0.010 | 0.705 | 0.094 |
|  | CpGProD |  | 77 987 | 0.996 | 0.102 | 0.938 | 0.139 |

#### GGF

- **Permissive 200-bp definitions win island recall and lose precision.**
  cpgisle `ggf`, CpGIScan 200/50/0.6 and marceelrf/cpg `gardiner` report
  361 921 to 432 045 islands on hg38 and hit almost every constitutive
  region (`all`: island recall 0.990–0.999) with island precision
  0.028–0.038; their MCC against `all` is 0.225–0.254.
- **EMBOSS with a 200-bp window** reports about a third as many islands as
  cpgisle `ggf` (122 352) and scores higher (MCC 0.357 against `all`).

#### Takai–Jones

- **cpgisle `takai-jones` scores highest of all runs** on every set
  (`all` 0.493, `any` 0.528, `Liver-Hep` 0.586), then CpGIScan defaults
  (`all` 0.462) and marceelrf/cpg `takai` (0.421).

#### HMM

- **CPGIFinder** (input split at N runs) is in the middle of the field:
  MCC 0.333 against `all` (island recall 0.979, island precision 0.130)
  and 0.365–0.469 across the 39 cell types. cpgisle `hmm` gives 0.295
  against `all`.

#### Own method

- **CpGProD** gives 0.355 against `all`, below its Bio-CAP scores.
- **EMBOSS `cpgreport` and `newcpgseek`** report millions of short islands
  (20 040 157 and 2 893 025 on hg38). They hit every constitutive region
  (island recall 1.000) at island precision 0.004 and 0.010, the extreme
  case of "Many small islands win recall" ([Scoring](#scoring)).

In short: against the atlas cpgisle `takai-jones` scores highest on every
set.

## The two references together

- **Stricter definitions agree best with both.** The Takai–Jones runs lead
  against the atlas `all` set and, with CpGProD, against Bio-CAP in human
  and mouse.
- **Their order depends on the reference: marceelrf/cpg `takai` gains
  from its defect on broad references.** Its islands extend into CpG-poor
  flanks while the whole region still passes (defect
  `marceelrf-extension`), so they are longer than islands that meet the
  Takai–Jones criteria as a whole (twice as many islands as cpgisle
  `takai-jones` on hg38, 52 006 vs 26 441). Against the broad Bio-CAP
  peaks that raises per-base sensitivity (hg19 liver 0.474 vs 0.317) and
  MCC; against the narrower atlas regions cpgisle's exact implementation
  scores higher (`all` 0.493 vs 0.421). This is a property of the
  references, not evidence for the extension.
- **Faithful reimplementations score as their originals.** cpgisle `ucsc`
  and `cpg_lh` differ by the islands with obs/exp exactly 0.6 (defect
  `ucsc-oe-single-precision`; hg38 51 400 vs 51 402) and their MCC differ
  by at most 0.001; cpgisle `cpgcluster` and CpGcluster.pl are identical on
  hg38, hg19, mm9 and danRer7 (danRer7: 155 942 islands each; both leave
  the distances across N runs out of the threshold, `cpgcluster-n-runs`).
  EMBOSS `cpgplot` and `newcpgreport` give the same scores in human and
  mouse (two more islands for `cpgplot` with window 200 on hg38, defect
  `emboss-cpgplot-nrun`).
- **No sequence method finds the zebrafish regions**, with or without a GC
  criterion ([Zebrafish](#zebrafish)).

In short: in human and mouse the stricter definitions (Takai–Jones and
similar) agree best with both experiments, and cpgisle's exact
Takai–Jones scores highest against the atlas; in zebrafish no method
works.

## Setup and reproduction

Date: 2026-12-18, tables made again on 2026-12-25. Every run is scored on
every reference set. Branch `analysis/reference-sets`. cpgisle 0.5.0 release
binary; the other tools as pinned in `config/tools.yaml` (UCSC `cpg_lh`
SHA-256 `fb68bfca…`, CpGIScan 1.0, marceelrf/cpg 0.3.1, EMBOSS 6.6.0.0,
CpGcluster.pl 2.0, CpGProD 2001 binary, CPGIFinder `8ea67de`), the runs of
`config/runs.yaml`. Machine: Intel Core Ultra 7 255H, 16 logical cores,
30 GB RAM, Linux 7.0.0.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 refsets
```

The exploratory runs without a GC criterion have their own target,
`refsets_gcfree` (same options).

`--resources mem_mb=27000` keeps the memory-hungry jobs on whole assemblies
(EMBOSS `cpgplot`, CpGcluster.pl, CPGIFinder) within the machine's 30 GB.

## Open points

- None for this analysis. Whether the GC-free runs belong in the paper
  (as a supplement row, or only as a sentence) is a writing decision.

## Version checks

Kept in this report for the record; the website leaves this section out.

First run with cpgisle 0.3.1, finished 2026-12-18 03:58 CET. The rerun
with cpgisle 0.3.2 the same day (branch `analysis/cpgisle-0.3.2`) changed
only the danRer7 rows of cpgisle `cpgcluster`: with 0.3.1 it reported
156 214 islands there (CpGcluster.pl 155 942), because its median included
the distances across N runs (`cpgcluster-n-runs`). The rerun with cpgisle
0.5.0 on 2026-12-25 (branch `analysis/cpgisle-0.5.0`) changed nothing.
cpgisle 0.5.1, pinned since the same day, gives the same islands in every
run (`results/validation/outputs_0.5.0_0.5.1.tsv`), so nothing was rerun.
