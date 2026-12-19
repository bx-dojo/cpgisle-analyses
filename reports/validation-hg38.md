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

| input | source | check |
|---|---|---|
| hg38 assembly (455 sequences, soft-masked) | UCSC `bigZips/hg38.fa.gz`, downloaded 2026-12-11 | MD5 published by UCSC |
| chr21, chr22 (soft-masked) | UCSC `chromosomes/chr{21,22}.fa.gz` | SHA-256 in `data/hg38/*.meta` |
| `cpgIslandExt` (32,038 rows) | UCSC `database/cpgIslandExt.txt.gz`, Last-Modified 2022-10-19, downloaded 2026-12-16 | SHA-256 pinned in `config/config.yaml` |
| `cpgIslandExtUnmasked` (55,149 rows) | UCSC `database/cpgIslandExtUnmasked.txt.gz`, Last-Modified 2014-03-07, downloaded 2026-12-16 | SHA-256 pinned in `config/config.yaml` |
| two simulated genomes (`markov`, `genome`), 20 × 5 Mb each, 1,763 and 1,767 planted islands | `scripts/simulate_islands.py`, seed 1 (`scripts/validation/hmm.sh`) | made by the workflow |

### Why these datasets

- **hg38.** The UCSC CpG island tables were computed by UCSC on this
  assembly, so they can only be reproduced on it. Its repeats are in
  lowercase, so one file gives both the masked (`--mask soft`) and the
  unmasked (`--mask none`) runs.
- **chr21 and chr22.** The two smallest human autosomes (46.7 and
  50.8 Mb): the slow tools (CpGcluster.pl, EMBOSS, marceelrf/cpg take
  20–70 s for chr21, `docs/cpgisle-0.3.1/BENCHMARKS.md`) run quickly on
  them, while together they hold 1,183 masked and 1,832 unmasked UCSC
  islands. They are the acceptance set of cpgisle's own validation, which
  does not state why they were picked; these are what they offer.
- **`cpgIslandExt`.** UCSC's published CpG islands, the CpG Islands track
  of the UCSC browser, made by `cpg_lh` on the repeat-masked assembly: the
  reference for `ucsc --mask soft`.
- **`cpgIslandExtUnmasked`.** The same procedure on the unmasked assembly:
  the reference for `ucsc --mask none`, which checks the algorithm without
  the masking step.
- **The simulated genomes.** Their islands are planted at known positions,
  so sensitivity and precision can be measured, which a real genome does not
  allow. Island and background lengths follow `cpgIslandExtUnmasked`. In
  `markov` the bases come from two chains fitted to hg38 inside and outside
  the UCSC islands, which fits the HMM's assumptions; in `genome` each island
  is a real UCSC island and the background is real hg38 sequence, which
  keeps repeats and isochores.

## Results

| check | cpgisle | compared with | data | result |
|---|---|---|---|---|
| islands, masked | `ucsc --mask soft` | UCSC `cpgIslandExt` | chr21 + chr22 | 1,183 / 1,183 exact |
| islands, unmasked | `ucsc --mask none` | UCSC `cpgIslandExtUnmasked` | chr21 + chr22 | 1,832 / 1,832 exact |
| islands, masked | `ucsc --mask soft` | UCSC `cpgIslandExt` | whole hg38 | 30,476 exact, 1,562 only in UCSC ¹ |
| islands, unmasked | `ucsc --mask none` | UCSC `cpgIslandExtUnmasked` | whole hg38 | 55,147 exact, 2 only in UCSC ¹ |
| table columns | `ucsc` | both UCSC tables | whole hg38 | `obsExp` and `gcNum` differ on some rows ² |
| clusters | `cpgcluster` | CpGcluster.pl 2.0 | chr21 + chr22 | 5,657 / 5,657 exact ³ |
| window islands | `ggf`, `takai-jones` | EMBOSS `newcpgreport`, marceelrf/cpg, UCSC | chr21 | overlap, not identity ⁴ |
| planted islands | `ucsc`, `ggf`, `takai-jones`, `cpgcluster`, `hmm` | the planted islands | simulated genomes | `hmm` MCC 0.976 / 0.810 ⁵ |
| HMM mean lengths | `hmm` | the planted islands | simulated genomes | defaults best, grid flat ⁶ |
| HMM on hg38 | `hmm` | UCSC `cpgIslandExt` | whole hg38 | MCC 0.594 ⁷ |
| posterior track | `hmm --track` | UCSC `bedGraphToBigWig` | whole hg38 | accepted ⁸ |
| Baum–Welch | `hmm-fit --baum-welch` | UCSC `cpgIslandExt` | whole hg38 | precision 0.043 ⁹ |

`ucsc`, `ggf` and so on are `cpgisle detect` algorithms. Tools as pinned:
CpGcluster.pl 2.0, EMBOSS 6.6.0.0, marceelrf/cpg 0.3.1, UCSC
`bedGraphToBigWig` 502. chr21 and chr22 are uppercased for the comparison
with CpGcluster.pl and the window tools.

1. 0 islands only in cpgisle in either table. The reasons for the UCSC-only
   rows are under [Why they differ](#why-they-differ).
2. On the islands with exact coordinates, `obsExp` is equal on 30,472 of
   30,476 (masked) and 55,124 of 55,147 (unmasked) rows, `gcNum` on 28,271
   and 52,479; every other column is equal.
3. Coordinates and CpG counts identical; p-values differ by a relative
   0.063% in the median, 0.5% at most.
4. 99.8% of EMBOSS islands lie inside `ggf` islands; `ggf` vs
   marceelrf/cpg `gardiner` bp Jaccard 0.698; 99.7% of `takai-jones`
   islands overlap marceelrf/cpg `takai` islands; `takai-jones` vs UCSC
   unmasked bp Jaccard 0.549 (with a join gap of 0 to 500 bp,
   0.493–0.563). Results: `results/validation/hg38_window.md`.
5. Per-base MCC on `markov` / `genome`: `hmm` (Viterbi) 0.976 / 0.810,
   `ucsc` 0.933 / 0.990, `cpgcluster` 0.955 / 0.749, `ggf` 0.845 / 0.569,
   `takai-jones` 0.811 / 0.760; all scores in
   `results/validation/hg38_hmm.md`.
6. 16 combinations of mean island length (300–2,000 bp) and mean
   background length (5,000–100,000 bp): every one within 0.006 of the best
   mean MCC, 0.893, which the defaults give (island 300 bp, background
   30,000 bp).
7. Viterbi, `--mask soft`: 61,777 islands, which cover 93.6% of the
   `cpgIslandExt` bases and overlap 96.9% of its islands; posterior
   decoding 122,616 islands; unmasked 87,392 islands, MCC 0.590 against
   `cpgIslandExtUnmasked`. `ucsc --mask soft` on the same scale: MCC 1.000.
8. 19,005,993 bedGraph lines (537 MB); `bedGraphToBigWig` writes a 105 MB
   bigWig from it, the format the UCSC browser and IGV load.
9. Converged after 22 iterations to mean lengths of 215 bp (island) and
   529 bp (background); its 730,247 islands have a per-base precision of
   0.043 against `cpgIslandExt`.

## Why they differ

- **Islands only in UCSC, whole hg38.** 1,561 of the 1,562 masked rows are
  on 169 patch contigs (`*_fix`, `*_alt`) that are in the 2022 table but not
  in `hg38.fa.gz` (counted here against its `.fai`), so no tool run on that
  file can report them. The other masked row (chr12:9569741-9570065) and
  the 2 unmasked rows have an obs/exp of exactly 0.6: the method requires
  more than 0.6, and UCSC keeps them only because it evaluates the ratio in
  single precision (`ucsc-oe-single-precision` in `docs/DEFECTS.md`).
- **`obsExp` column.** The same single-precision ratio gives a different
  second decimal on 27 rows (for example 0.88 where the exact ratio rounds
  to 0.89); cpgisle prints the exact ratio.
- **`gcNum` column.** UCSC's `gcNum` is not the C+G count but is computed
  back from the GC percentage rounded to one decimal (`ucsc-gcnum`); cpgisle
  writes the true count. The differences are usually ±1.
- **CpGcluster.pl p-values.** CpGcluster.pl prints p-values with 3
  significant digits, so its rounding alone accounts for relative
  differences of up to 0.5%.
- **Window tools.** EMBOSS and marceelrf/cpg apply the same thresholds by
  other procedures, so identical islands are not expected. EMBOSS averages
  its values over 10 windows (its documentation), which is stricter: fewer,
  shorter islands, almost all inside `ggf`'s. marceelrf/cpg extends seeds of
  the minimum length (its README): it finds the same regions as `ggf` but
  splits them into more, adjacent pieces (6,907 vs 5,886), and every
  `takai` island is at least 500 bp by construction, while the Takai–Jones
  procedure trims island ends. UCSC uses a running score, a different
  method, so it serves only as a reference point; 95.9% of `takai-jones`
  islands overlap a UCSC island against 14.8% of `ggf`'s.
- **Planted islands.** Each simulation favours one method by construction:
  `markov` follows the HMM's assumptions, and the islands planted in
  `genome` are UCSC islands with UCSC's boundaries, so `ucsc` finds them
  almost exactly. `ggf` and `cpgcluster` find nearly every planted island
  but also call much of the CpG-moderate background.
- **HMM against the UCSC tables.** A different definition: the HMM also
  calls CpG-moderate stretches that the GGF thresholds of the UCSC method
  reject, so it calls more bases than UCSC while covering most of UCSC's.
  This is reported, not a target.
- **Baum–Welch.** Unsupervised fitting on hg38 converges to a split of the
  background into GC-rich and AT-rich stretches a few hundred bases long,
  not to CpG islands, so its "islands" have a precision of 0.043. Detection
  uses the built-in parameters or parameters fitted to known islands
  (`hmm-fit --islands`).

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
