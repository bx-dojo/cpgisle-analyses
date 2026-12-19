# Validation of the pinned cpgisle on hg38

Date: 2026-12-16, rerun 2026-12-18. cpgisle 0.3.2 release binary as pinned
in `config/tools.yaml` (not built from source). Compared with, as pinned
there: CpGcluster.pl 2.0, EMBOSS 6.6.0.0, marceelrf/cpg 0.3.1, the UCSC
CpG island tables; UCSC `bedGraphToBigWig` 502 (bioconda, `envs/ucsc.yaml`)
as a format check. Machine: Intel Core Ultra 7 255H, 16 logical cores,
30 GB RAM, Linux 7.0.0.

This page checks cpgisle against the original tools and the UCSC tables
on hg38, and measures its HMM on simulated genomes. The checks are
those of cpgisle's own validation (`docs/cpgisle-0.3.1/validation/`), run
here in the workflow (`scripts/validation/`, see `scripts/README.md`) with
the pinned release binary.

## Reproduce

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 validation
```

Results: `results/validation/hg38_*.md`. The run took about 8 minutes
(after the downloads), most of it the simulations, the HMM grid and
Baum–Welch on hg38.

## Inputs

Why each dataset is used for its check (cpgisle's validation reports do
not state why chromosomes 21 and 22 were picked; the reasons given for
them are what they offer):

| input | why this dataset | source | check |
|---|---|---|---|
| hg38 assembly (455 sequences, soft-masked) | the UCSC CpG island tables below were computed by UCSC on this assembly, so they can only be reproduced on it; its lowercase repeats give the masked (`--mask soft`) and unmasked (`--mask none`) runs from one file | UCSC `bigZips/hg38.fa.gz`, downloaded 2026-12-11 | MD5 published by UCSC |
| chr21, chr22 (soft-masked) | the two smallest human autosomes (46.7 and 50.8 Mb), so the slow tools (CpGcluster.pl, EMBOSS, marceelrf/cpg: 20–70 s for chr21, `docs/cpgisle-0.3.1/BENCHMARKS.md`) run quickly, while together they hold 1,183 masked and 1,832 unmasked UCSC islands; the acceptance set of the cpgisle validation | UCSC `chromosomes/chr{21,22}.fa.gz` | SHA-256 in `data/hg38/*.meta` |
| `cpgIslandExt` (32,038 rows) | UCSC's published CpG islands (the CpG Islands track), made by `cpg_lh` on the repeat-masked assembly: the reference for `ucsc --mask soft`; the track the UCSC browser shows | UCSC `database/cpgIslandExt.txt.gz`, Last-Modified 2022-10-19, downloaded 2026-12-16 | SHA-256 pinned in `config/config.yaml` |
| `cpgIslandExtUnmasked` (55,149 rows) | the same procedure on the unmasked assembly: the reference for `ucsc --mask none`, which checks the algorithm without the masking step | UCSC `database/cpgIslandExtUnmasked.txt.gz`, Last-Modified 2014-03-07, downloaded 2026-12-16 | SHA-256 pinned in `config/config.yaml` |
| two simulated genomes (`markov`, `genome`), 20 × 5 Mb each | planted islands with known positions, so sensitivity and precision can be measured, which real genomes do not allow; island and background lengths follow `cpgIslandExtUnmasked`. `markov`: bases from chains fitted to hg38 (fits the HMM's assumptions); `genome`: real hg38 islands and background (keeps repeats and isochores) | `scripts/simulate_islands.py`, seed 1 (`scripts/validation/hmm.sh`) | 1,763 and 1,767 planted islands |

## Results

| check | cpgisle | compared with | data | result |
|---|---|---|---|---|
| islands, masked | `detect ucsc --mask soft` | UCSC `cpgIslandExt` | chr21 + chr22 | 1,183 / 1,183 exact |
| islands, unmasked | `detect ucsc --mask none` | UCSC `cpgIslandExtUnmasked` | chr21 + chr22 | 1,832 / 1,832 exact |
| islands, masked | `detect ucsc --mask soft` | UCSC `cpgIslandExt` | whole hg38 | 30,476 exact; 0 only cpgisle; 1,562 only UCSC |
| islands, unmasked | `detect ucsc --mask none` | UCSC `cpgIslandExtUnmasked` | whole hg38 | 55,147 exact; 0 only cpgisle; 2 only UCSC |
| table columns `obsExp`, `gcNum` on the exact matches | `detect ucsc` | both UCSC tables | whole hg38 | 30,472 and 28,271 / 30,476 (masked); 55,124 and 52,479 / 55,147 (unmasked) |
| islands, CpG counts, p-values | `detect cpgcluster` | CpGcluster.pl 2.0 | chr21 + chr22, uppercased | 5,657 / 5,657 exact, CpG counts identical, p-value relative difference median 6.3e-4, max 5.0e-3 |
| overlap with the window tools | `detect ggf`, `detect takai-jones` | EMBOSS `newcpgreport` 6.6.0.0, marceelrf/cpg 0.3.1, UCSC `cpgIslandExtUnmasked` | chr21, uppercased | overlap, not identity (EMBOSS and marceelrf/cpg do not implement these procedures): 99.8% of EMBOSS islands overlap `ggf` islands; `ggf` vs marceelrf/cpg `gardiner` bp Jaccard 0.698; 99.7% of `takai-jones` islands overlap marceelrf/cpg `takai` islands; `takai-jones` vs UCSC unmasked bp Jaccard 0.549 (join gap 0–500 bp: 0.493–0.563) |
| accuracy on planted islands | `detect ucsc`, `ggf`, `takai-jones`, `cpgcluster`, `hmm` | the planted islands | the two simulated genomes | per-base MCC, `markov` / `genome`: `hmm` (Viterbi) 0.976 / 0.810, `ucsc` 0.933 / 0.990 (the planted islands in `genome` are UCSC islands), `cpgcluster` 0.955 / 0.749, `ggf` 0.845 / 0.569, `takai-jones` 0.811 / 0.760 |
| HMM mean lengths (16 cells) | `detect hmm` | the planted islands | the two simulated genomes | flat: every cell within 0.006 of the best mean MCC (0.893, island 300 bp, background 30,000 bp, the defaults) |
| island counts | `detect hmm` (Viterbi, posterior, unmasked), `detect ucsc` | none (counts only) | whole hg38 | 61,777; 122,616; 87,392; 30,476 |
| agreement with the UCSC tables | `detect hmm`, `detect ucsc` | UCSC `cpgIslandExt`, `cpgIslandExtUnmasked` | whole hg38 | `hmm` (Viterbi, masked) covers 93.6% of the `cpgIslandExt` bases and overlaps 96.9% of its islands (MCC 0.594; a different definition); `ucsc --mask soft` MCC 1.000 |
| posterior track | `detect hmm --track` | UCSC `bedGraphToBigWig` 502 (accepts the file) | whole hg38 | 19,005,993 bedGraph lines (537 MB), 105 MB bigWig |
| Baum–Welch | `hmm-fit --baum-welch` | UCSC `cpgIslandExt` (precision) | whole hg38 | 22 iterations, mean lengths 215 / 529 bp, 730,247 islands, precision 0.0430 |

The UCSC-only rows:

- 1,561 of the 1,562 masked rows are on 169 patch contigs (`*_fix`, `*_alt`)
  that are in the 2022 table but not in `hg38.fa.gz` (counted again here
  against the `.fai`);
- the other masked row (chr12:9569741-9570065) and the 2 unmasked rows have an
  obs/exp of exactly 0.6, which UCSC keeps because it evaluates the ratio in
  single precision (ALGORITHMS §7; `docs/cpgisle-0.3.1/validation/ucsc_m1.md`,
  finding 4).

## Timings (single runs, not benchmarks)

The HMM results include single-run wall times and peak RSS (16 threads,
uncompressed `hg38.fa` with `.fai`, page cache warm from the preceding steps;
`results/validation/hg38_hmm.md`): for example viterbi `--mask soft` 3.09 s
and 2,451 MB, `ucsc --mask soft` 1.41 s and 2,155 MB, Baum–Welch 185 s and
2,565 MB. They were not controlled for other load on the machine; the
repeated timings are in `reports/bench-hg38.md`.

## Port notes

- The scripts take the pinned binaries and paths as arguments instead of
  building cpgisle with `cargo`; otherwise the commands are the same as in
  `scripts/from-cpgisle/`.
- The window check now always reruns EMBOSS and marceelrf/cpg instead of
  reusing earlier outputs in the work directory.
- The soft-masked assembly is decompressed once to
  `work/inputs/hg38_genome_soft.fa` and indexed with samtools 1.22 `faidx`
  (rule `soft_genome`).

## Version checks

Kept in this report for the record; the website leaves this section out.

The checks on this page are those of cpgisle's own validation, whose
reports at tag `v0.3.1` (development builds 0.1 to 0.3) are copied in
`docs/cpgisle-0.3.1/validation/`. They were first run here on 2026-12-16
with the cpgisle 0.3.1 release binary; every number matched those reports
(last column; empty where the run gives the same table, rows of the
report identical to 4 decimals):

| check (0.3.1 report) | cpgisle 0.3.1 here | 0.3.1 report |
|---|---|---|
| `ucsc --mask soft` vs `cpgIslandExt`, chr21 + chr22 (`ucsc_m1.md`) | 1,183 / 1,183 exact | 1,183 / 1,183 exact |
| `ucsc --mask none` vs `cpgIslandExtUnmasked`, chr21 + chr22 | 1,832 / 1,832 exact | 1,832 / 1,832 exact |
| `ucsc --mask soft` vs `cpgIslandExt`, whole assembly | 30,476 exact; 0 only cpgisle; 1,562 only UCSC | same |
| `ucsc --mask none` vs `cpgIslandExtUnmasked`, whole assembly | 55,147 exact; 0 only cpgisle; 2 only UCSC | same |
| columns on exact matches, whole assembly: `obsExp`, `gcNum` | 30,472 and 28,271 / 30,476 (masked); 55,124 and 52,479 / 55,147 (unmasked) | 30,472 / 30,476 and 92.8%; 55,124 / 55,147 and 95.2% |
| `cpgcluster` vs CpGcluster.pl, chr21 + chr22 (`cpgcluster_m3.md`) | 5,657 / 5,657 exact, CpG counts identical, p-value relative difference median 6.3e-4, max 5.0e-3 | same |
| `ggf`, `takai-jones` vs EMBOSS, marceelrf/cpg, UCSC, chr21 (`window_m3.md`) | all 9 comparison rows and the 5 join-gap rows identical | |
| simulations, markov and genome (`hmm_m7.md`) | all 20 rows identical to 4 decimals (1,763 and 1,767 planted islands) | |
| mean-length grid (16 cells) | identical; best mean still island 300 bp, background 30,000 bp | |
| hg38 island counts (viterbi, posterior, unmasked, ucsc) | 61,777; 122,616; 87,392; 30,476 | same |
| hg38 agreement with the UCSC tables (4 rows) | identical | |
| posterior track | 19,005,993 bedGraph lines (537 MB); `bedGraphToBigWig` accepts it (105 MB) | 19.0 M lines, 537 MB, 105 MB |
| Baum–Welch on hg38 | 22 iterations, mean lengths 215 / 529 bp, 730,247 islands, precision 0.0430 | 22 iterations, 215 / 529 bp, 730,247, 0.04 |

The inputs were the same files: both UCSC tables have the same SHA-256 as
the copies of the 0.3.1 validation, and the decompressed soft-masked
`hg38.fa` and its `.fai` (rule `soft_genome`) are byte-identical (`cmp`)
to the ones it used. Single-run timings of 2026-12-16 with 0.3.1 against
the 0.3.1 report (same laptop, older kernel): viterbi `--mask soft` 3.16 s
and 2,459 MB (2.96 s, 2,461 MB), `ucsc --mask soft` 1.49 s and 2,141 MB
(1.43 s, 2,284 MB), Baum–Welch 197 s and 2,564 MB (177 s, 2.5 GB).

Rerun on 2026-12-18 with cpgisle 0.3.2 (branch `analysis/cpgisle-0.3.2`):
every comparison gives the same result as with 0.3.1; only the version
lines and the single-run timings in `results/validation/` changed.
