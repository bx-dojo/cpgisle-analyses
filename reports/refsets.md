# Analysis 2: all tools vs reference sets of non-methylated regions

Every tool scored against regions that experiments found unmethylated,
in human, mouse and zebrafish.

The UCSC CpG island track is the output of one method (`cpg_lh`), so it
cannot be the ground truth for comparing methods. This analysis scores every
run against regions that experiments found unmethylated, which no sequence
rule defines (decision 2026-12-17).

## Reference sets

Two experimental references: one assay applied to all three species, and
a second human reference from a different assay.

| set | assay | assembly | samples |
|---|---|---|---|
| Bio-CAP non-methylated islands ¹ | CxxC affinity capture ² | hg19, mm9, danRer7 ³ | 8 samples ⁶ |
| Human Methylation Atlas unmethylated regions ⁴ | whole-genome bisulfite sequencing ⁵ | hg38 | 39 cell types |

1. Long et al. 2013, eLife 2:e00348. GEO GSE43512 (files Last-Modified
   2013-01-15), downloaded 2026-12-17 (UTC); SHA-256 per file in
   `config/config.yaml`.
2. Capture of unmethylated CpG-rich DNA, sequenced; MACS 1.4 peaks against
   input, kept when found in both biological replicates, merged when closer
   than 200 bp (GEO sample descriptions).
3. The assemblies the peaks were called on.
4. Loyfer et al. 2023, Nature 613:355. UCSC track
   `humanMethylationAtlasSummary`, subtrack "All Unmethylated Regions",
   `hmaSummaryUnmethylated.bb` (Last-Modified 2026-02-05), downloaded
   2026-12-17 (UTC); SHA-256 in `config/config.yaml`.
5. Of 39 sorted cell types; per cell type, regions where at least 85% of
   the fragments covering at least 4 CpGs are unmethylated (UCSC track
   description).
6. Human liver, testes; mouse liver, testes, ES cells; zebrafish liver,
   testes, 24 hpf embryos.

Bio-CAP is the one method applied to all three species; the atlas is a
second human reference from a different assay (bisulfite sequencing, not
affinity capture). Each set is scored on the assembly it was made on; there
is no liftover. All tools are therefore also run on hg19, mm9 and danRer7
(approved for this analysis only).

Sets scored:

- Bio-CAP: one set per sample.
- Atlas: `any` (the region is unmethylated in at least one cell type),
  `all` (in all 39), and one set per cell type. The main tables use `any`,
  `all` and `Liver-Hep` (hepatocytes, the cell type closest to the Bio-CAP
  liver samples); every cell type is in the supplement.

Code: `scripts/refsets/prepare.py`. Reference sizes after the cut to the
universe are in the table headings of `results/refsets/summary.md`.

## What the references are and are not

Four limits of the references that bound every score below.

- **Not every non-methylated region is a CpG island.** Tissue-specific
  unmethylated regions include enhancers and other CpG-poor elements that no
  sequence-based definition is meant to find. The atlas `any` set holds
  them all, from every cell type; `all` is the constitutively unmethylated
  core and is the set closest to what CpG island methods aim at. The
  composition tables (below) show it: 94.5% of the `all` regions meet the
  Gardiner-Garden & Frommer criteria as a whole, 15.3% of the `any`
  regions. Recall against `any` is bounded well below 1 for every method.
- **Bio-CAP peaks are broad.** The peaks are merged within 200 bp, so they
  are often longer than the islands of any method; per-base sensitivity is
  bounded below 1 for that reason alone. Per-island recall (a reference
  region with any predicted base) is less affected. As whole regions, few
  peaks meet a CpG island definition even in mammals (Gardiner-Garden &
  Frommer: hg19 liver 32.7%, mm9 liver 15.5%), although their pooled CpG
  density is 4 to 5 times the genome's.
- **Repeats.** Bio-CAP used "only uniquely mapping reads" (Long et al.
  2013, Materials and methods; Bowtie 0.12.7, MACS 1.4.0), so unmethylated regions
  in repeats are under-represented in the reference, while every tool here
  reads the uppercased, unmasked genome and reports islands in repeats.
  This lowers precision for all tools; tools that report more islands in
  repeats lose more.
- **Many small islands win recall.** A run that reports a very large number
  of short islands (EMBOSS `cpgreport`, `newcpgseek`) hits almost every
  reference region and has near-perfect island recall with very low
  precision. Recall is always shown next to precision, and MCC (per base)
  is the single summary.

## Inputs and runs

The same inputs for every tool, and how three tool defects were handled.

- Input: each assembly downloaded from UCSC `bigZips` (MD5 from
  `md5sum.txt`; mm9 publishes none, so its SHA-256 at download is pinned),
  uppercased (`work/inputs/{asm}_genome.fa`), every sequence including
  random, unplaced and alternative ones. Tools run with masking off, as in
  analysis 1.
- Runs: every run of `config/runs.yaml` (documented defaults and
  thresholds matched to cpgisle). On whole assemblies CpGcluster.pl and
  CPGIFinder go through their per-sequence runners (CpGcluster.pl takes one
  sequence per file; CPGIFinder reads one N-free record, defect
  `cpgifinder-n-lowercase`), shown as `cpgcluster_pl` and
  `cpgifinder_split`. Plain `cpgifinder` on a genome fails as in
  analysis 1 (defect `cpgifinder-n-lowercase`) and is scored as a run
  with no output.
- CpGProD's binary is 32-bit and cannot open a file of 2 GiB or more: it
  prints an error on stdout, exits 0 and writes no output (defect
  `cpgprod-2gib`). hg38, hg19 and mm9 are larger, so on whole assemblies
  CpGProD runs on parts below 1 GiB cut at record boundaries
  (`scripts/split_fasta_bytes.py`, rule `genome_cpgprod_split`) and the
  outputs are concatenated. CpGProD reads each record on its own, so the
  parts do not change its islands; danRer7, below the limit, gives the same
  output both ways.
- EMBOSS `cpgreport` is read from its text report, not from its GFF:
  with more than one record the GFF lists every feature under the first
  record's name (defect `emboss-cpgreport-gff-names`).

## Scoring

Every run is scored per base and per island on the primary chromosomes,
for each assembly and reference set.

- **Universe**: the non-N bases of the primary chromosomes
  (`chr([0-9]+|X|Y)`). Predictions and
  reference regions are united and cut to the universe; other sequences
  (unplaced contigs, haplotypes, chrM) are not scored, because the human
  and mouse Bio-CAP sets have no regions there.
- **Per base**: TP, FP, FN, TN over the universe; sensitivity, precision,
  specificity, F1, MCC, Jaccard.
- **Per island**: island recall, the fraction of reference regions with
  at least one predicted base; island precision, the fraction of predicted
  islands with at least one reference base.

Code: `scripts/refsets/score.py` (universe: `scripts/refsets/acgt_bed.py`);
one row per (set, run) in `results/refsets/{asm}/{biocap,hma}.tsv`. It was
checked against the scoring of analysis 1 (`scripts/score_islands.py`) on
hg38 chr21 against the UCSC unmasked islands: identical values.

## Composition of the reference sets

How CpG-rich each reference set is, compared with its genome. Regions are
united per set and cut to the scored sequences; L = A+C+G+T.

| set | regions | GC | CpG per kb | CpG o/e | meet GGF | meet Takai–Jones |
|---|---:|---:|---:|---:|---:|---:|
| hg38 atlas `all` | 8,021 | 0.625 | 78.3 | 0.802 | 0.945 | 0.808 |
| hg38 atlas `Liver-Hep` | 40,646 | 0.622 | 72.9 | 0.755 | 0.423 | 0.291 |
| hg38 genome | | 0.409 | 10.0 | 0.240 | | |
| hg19 Bio-CAP liver | 35,325 | 0.559 | 45.0 | 0.576 | 0.327 | 0.172 |
| hg19 genome | | 0.409 | 9.9 | 0.236 | | |
| mm9 Bio-CAP liver | 18,142 | 0.518 | 33.9 | 0.505 | 0.155 | 0.036 |
| mm9 genome | | 0.418 | 8.3 | 0.191 | | |
| danRer7 Bio-CAP liver | 34,300 | 0.378 | 25.5 | 0.714 | 0.004 | 0.000 |
| danRer7 genome | | 0.366 | 17.9 | 0.534 | | |

GC, CpG per kb and o/e are pooled over all bases of a set; "meet" is the
fraction of regions that as a whole pass the definition (GGF: L ≥ 200,
GC ≥ 50%, o/e > 0.6; Takai–Jones: L ≥ 500, GC ≥ 55%, o/e ≥ 0.65).
Code: `scripts/refsets/composition.py` (rule `refset_composition`);
tables `results/refsets/{asm}/{refset}_composition.tsv`, rendered in
`results/refsets/summary.md` and, for every atlas cell type,
`results/refsets/hg38_hma_sets.md`.

In short: the human and mouse references are CpG-rich; the zebrafish
regions are hardly different from their genome.

## Results

How well each run finds the reference regions. Final tables:
`results/refsets/summary.md` (main sets) and
`results/refsets/hg38_hma_sets.md` (MCC and island recall for every atlas
cell type), made by `scripts/refsets/summarize.py`.

### Human and mouse

- **Stricter definitions agree best per base.** Against the constitutive
  atlas set (`all`, hg38) the highest MCC is cpgisle `takai-jones` (0.493),
  then CpGIScan defaults (0.462), marceelrf/cpg `takai` (0.421) and the UCSC
  method (`cpg_lh` and cpgisle `ucsc`, 0.406). Against Bio-CAP the order is
  marceelrf/cpg `takai` first (hg19 liver 0.534, mm9 liver 0.540), then
  CpGIScan defaults (0.508, 0.476) and cpgisle `takai-jones` (0.490,
  0.436); CpGProD is close (0.463, 0.448).
- **marceelrf/cpg `takai` gains from its defect on broad references.** Its
  islands extend into CpG-poor flanks while the whole region still passes
  (defect `marceelrf-extension`), so they are longer than islands that meet
  the Takai–Jones criteria as a whole (twice as many islands as cpgisle
  `takai-jones` on hg38, 52,006 vs 26,441). Against the broad Bio-CAP peaks
  that raises per-base sensitivity (hg19 liver 0.474 vs 0.317) and MCC;
  against the narrower atlas regions cpgisle's exact implementation scores
  higher (`all` 0.493 vs 0.421). This is a property of the references, not
  evidence for the extension.
- **Permissive 200-bp definitions win island recall and lose precision.**
  cpgisle `ggf`, CpGIScan 200/50/0.6 and marceelrf/cpg `gardiner` hit almost
  every constitutive region (atlas `all`: island recall 0.990–0.999) with
  island precision 0.028–0.038; EMBOSS `cpgreport` and `newcpgseek` take
  this to the extreme (recall 1.000, precision 0.004 and 0.010).
- **CPGIFinder** (`cpgifinder_split`) is in the middle of the field:
  MCC 0.333 against atlas `all` (island recall 0.979, island precision
  0.130), 0.365–0.469 across the 39 atlas cell types, 0.391 against hg19
  liver and 0.353 against mm9 liver.
- **Faithful reimplementations score as their originals.** cpgisle `ucsc`
  and `cpg_lh` differ by the islands with o/e exactly 0.6 (defect
  `ucsc-oe-single-precision`; hg38 51,400 vs 51,402) and their MCC differ by
  at most 0.001; cpgisle `cpgcluster` and CpGcluster.pl are identical on
  hg38, hg19, mm9 and danRer7 (danRer7: 155 942 islands each; both leave
  the distances across N runs out of the threshold, `cpgcluster-n-runs`). EMBOSS `cpgplot` and `newcpgreport` give the same
  scores (two more islands for `cpgplot_w200` on hg38, defect
  `emboss-cpgplot-nrun`).

In short: in human and mouse the stricter definitions (Takai–Jones and
similar) agree best with the experiments.

### Zebrafish

Every run of the main tables is close to chance against the zebrafish
Bio-CAP sets: per-base
MCC at most 0.062 (CpGProD, 24 hpf) and at most 0.021 for the strict
definitions (cpgisle `takai-jones`, marceelrf/cpg `takai`); CPGIFinder
gives 0.018–0.027. The permissive
200-bp runs recall about half to two thirds of the regions (`dr_liver`
0.51–0.54) at island precision near 0.07. This is what Long et al. (2013,
Results, "Nucleotide properties within NMIs are variable in different
vertebrate genomes") report for the same data: "In zebrafish, NMI CpG O/E
is high yet the GC content is almost indistinguishable from surrounding DNA
sequence … this leads to a general failure of CGI prediction to accurately
identify NMIs." The composition tables agree: the zebrafish regions have
GC 0.378 against 0.366 for the genome (liver; o/e 0.714 against 0.534),
and 0.4% of them meet the GGF criteria as a whole (hg19 liver 32.7%).
No method compared here, cpgisle's included, finds zebrafish
non-methylated islands from sequence. The methods without a GC threshold do
no better (CpGcluster MCC 0.038–0.051, cpgisle `hmm` 0.015–0.023), so the
GC criterion alone does not explain it; the exploratory runs below remove it
from two definitions directly.

In short: no sequence method finds the zebrafish regions.

### Zebrafish without a GC criterion (exploratory)

Does the GC criterion cause the failure in zebrafish? Two cpgisle runs use
their published thresholds with the GC criterion off (`--min-gc 0`):
`ggf_nogc` keeps L ≥ 200 and o/e > 0.6 per 200-bp window;
`takai_jones_nogc` keeps L ≥ 500, o/e ≥ 0.65 and the window condition of
at least 7 CpGs per 200 bp. They are scored against Bio-CAP on danRer7,
and on hg19 and mm9 as controls, next to the same runs with GC. They are
not in the main tables; the rows of the runs with GC are identical to
those in the main tables.

Approved 2026-12-18, with hg19 and mm9 added the same day. Runs:
`config/runs_exploratory.yaml`; tables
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
  MCC 0.073–0.078. With the genome's pooled o/e at 0.534, o/e > 0.6 in a
  200-bp window is common in zebrafish, and o/e without GC or a CpG floor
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
  sequence). Even without it,
  the best zebrafish run (MCC 0.131) stays far below the mammalian runs
  with it (Takai–Jones 0.380–0.490).

In short: dropping the GC criterion helps in zebrafish only a little and
hurts in human and mouse.

## Setup and reproduction

Date: 2026-12-18 (reviewed and merged the same day). Every run is scored on every
reference set; the tables were generated by the workflow target `refsets`
(rerun with cpgisle 0.3.2 on 2026-12-18). Branch `analysis/reference-sets`. Tools as pinned in
`config/tools.yaml` (cpgisle 0.3.2 release binary, UCSC `cpg_lh`
SHA-256 `fb68bfca…`, CpGIScan 1.0, marceelrf/cpg 0.3.1, EMBOSS 6.6.0.0,
CpGcluster.pl 2.0, CpGProD 2001 binary, CPGIFinder `8ea67de`), the runs of
`config/runs.yaml`. Machine: Intel Core Ultra 7 255H, 16 logical cores,
30 GB RAM, Linux 7.0.0. No timings in this report.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 refsets
```

The exploratory runs without a GC criterion (below) have their
own target, `refsets_gcfree` (same options).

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
the distances across N runs (`cpgcluster-n-runs`).
