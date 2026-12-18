# Validation of the pinned cpgisle on hg38

Date: 2026-12-16. Branch `analysis/setup`. cpgisle 0.3.1 release binary as
pinned in `config/tools.yaml` (not built from source). Oracles as pinned there:
CpGcluster.pl 2.0, EMBOSS 6.6.0.0, marceelrf/cpg 0.3.1; UCSC
`bedGraphToBigWig` 502 (bioconda, `envs/ucsc.yaml`) as a format check.
Machine: Intel Core Ultra 7 255H, 16 logical cores, 30 GB RAM, Linux 7.0.0.

This is the first check of the analyses: the
validation pipelines that produced `docs/cpgisle-0.3.1/validation/` were
ported into the workflow (`scripts/validation/`, see `scripts/README.md`)
and rerun here with the pinned binary.

Rerun on 2026-12-18 with cpgisle 0.3.2, pinned since that day (branch
`analysis/cpgisle-0.3.2`): every comparison gives the same result as with
0.3.1, and only the version lines and the single-run timings in
`results/validation/` changed (see Timings). The rest of this report
describes the 0.3.1 run of 2026-12-16.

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

The two tables are byte-identical to the copies used by the cpgisle 0.3.1
validation (same SHA-256).

## Result: every number reproduces

| check (snapshot report) | this run | snapshot |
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

The UCSC-only rows are the same as in the snapshot, and so is their
explanation:

- 1,561 of the 1,562 masked rows are on 169 patch contigs (`*_fix`, `*_alt`)
  that are in the 2022 table but not in `hg38.fa.gz` (counted again here
  against the `.fai`);
- the other masked row (chr12:9569741-9570065) and the 2 unmasked rows have an
  obs/exp of exactly 0.6, which UCSC keeps because it evaluates the ratio in
  single precision (ALGORITHMS §7; `docs/cpgisle-0.3.1/validation/ucsc_m1.md`,
  finding 4).

## Timings (single runs, not benchmarks)

The HMM report includes single-run wall times and peak RSS (16 threads,
uncompressed `hg38.fa` with `.fai`, page cache warm from the preceding steps).
They are close to the snapshot: for example viterbi `--mask soft` 3.16 s
and 2,459 MB (snapshot 2.96 s, 2,461 MB), `ucsc --mask soft` 1.49 s and
2,141 MB (1.43 s, 2,284 MB), Baum–Welch 197 s and 2,564 MB (177 s, 2.5 GB).
With 0.3.2 (rerun 2026-12-18) the same runs took 3.09 s and 2,451 MB,
1.41 s and 2,155 MB, and 185 s and 2,565 MB.
The snapshot ran on the same laptop under an older kernel. Neither run
controlled for other load on the machine. Repeated timings with hyperfine are
the next step and will replace these numbers in the manuscript.

## Port notes

- The scripts take the pinned binaries and paths as arguments instead of
  building cpgisle with `cargo`; otherwise the commands are the same as in
  `scripts/from-cpgisle/`.
- The window check now always reruns EMBOSS and marceelrf/cpg instead of
  reusing earlier outputs in the work directory.
- The soft-masked assembly is decompressed once to
  `work/inputs/hg38_genome_soft.fa` and indexed with samtools 1.22 `faidx`
  (rule `soft_genome`). The file and its `.fai` are byte-identical (`cmp`) to
  the `hg38.fa` and `hg38.fa.fai` the cpgisle 0.3.1 validation used.
