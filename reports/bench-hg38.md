# Benchmarks: hg38 chr21, whole hg38 and cpgisle thread scaling

Run time and memory of every tool on human chromosome 21 and, for the
faster tools, on the whole human genome, and how cpgisle scales with threads.

## Method

Each run is a tool's command timed with hyperfine, the same way for every
tool: first one warm-up run, then several timed runs, each without a shell
around the command (`-N`). The tables report:

| column | measure |
|---|---|
| runs | number of timed runs ¹ |
| wall (s) | median wall-clock time of the timed runs |
| range (s) | shortest and longest wall time |
| CPU (s) | median CPU time (user + system) |
| RSS (MiB) | peak memory (resident set size), the largest of all runs ² |

1. The repetitions of each tool are under [Parameters](#parameters).
2. GNU time `%M` on every run, warm-up included. hyperfine's own median
   agrees (full tables).

The conditions are the same for every run:

- **One job at a time.** Every benchmark job claims all 16 cores, so
  Snakemake runs them one after another. The machine was otherwise idle
  (the user was asked not to use it), with sleep blocked.
- **Warm caches.** The warm-up run (for CPGIFinder, the earlier jobs)
  leaves the input in the page cache.
- **A fresh output file.** The tool's output file is deleted before every
  run: CpGProD keeps an existing file and exits without computing
  (`docs/TOOLS.md`).
- **The same output as the analyses.** Every chr21 benchmark output equals
  the output of the same run on the Tool differences page
  (`reports/diff-chr21.md`; `cmp`), apart from the date line in the EMBOSS
  `cpgplot` headers. For EMBOSS `cpgreport` the Tool differences run kept
  its GFF output and the benchmark writes the text report; both give the
  same islands.

Code: `scripts/bench/run.sh` (one run), `scripts/bench/scaling.sh`
(thread scaling) and `scripts/bench/table.py` (tables).

## Input

The same files for every tool:

| input | file | size | used for |
|---|---|---|---|
| chr21 | `work/inputs/hg38_chr21.fa`, uppercased | 46.7 Mb | every tool |
| whole hg38 | `work/inputs/hg38_genome.fa`, uppercased | 3.1 Gb, 455 sequences | the tools that finish in minutes |
| `hg38.fa` | `work/inputs/hg38_genome_soft.fa`, the UCSC `hg38.fa.gz` decompressed (soft-masked) | 3.1 Gb | cpgisle thread scaling |
| `hg38.fa.gz` | `data/hg38/genome.fa.gz`, the UCSC file itself | the same, gzip-compressed | cpgisle thread scaling |

The three plain FASTA files each have a samtools index (`.fai`), which lets
cpgisle read the sequences in parallel. A gzip file has no index and can
only be read from start to end.

## Parameters

**Commands.** The runs of the Tool differences page, with the commands in
`config/runs.yaml`: each tool with its defaults and, where they differ,
with thresholds matched to the published method. The setting column of the
tables names them as on that page.

**Threads.** `-t` is the thread count given to the tool. Only cpgisle and
marceelrf/cpg take one: cpgisle runs at 1 and at 16 threads, marceelrf/cpg
at 16. The other tools have no thread option (blank `-t`); CpGIScan uses
several threads by itself (CPU time above wall time).

**Repetitions** (`bench` in `config/config.yaml`):

| runs | warm-up | timed |
|---|---:|---:|
| every other run | 1 | 5 |
| CPGIFinder on chr21 (21 min a run) | 0 | 3 |
| cpgisle at 1 thread on whole hg38 | 1 | 3 |

## chr21 (46.7 Mb)

Every run on one chromosome, grouped by method as in `reports/tools.md`.
Full table: `results/bench/hg38_chr21.md`.

| method | tool | setting | -t | runs | wall (s) | range (s) | CPU (s) | RSS (MiB) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 1 | 5 | 0.67 | 0.66–0.68 | 0.67 | 51 |
|  | cpgisle | `ggf` | 16 | 5 | 0.27 | 0.25–0.30 | 1.00 | 53 |
|  | CpGIScan | 200/50/0.6 |  | 5 | 1.77 | 1.76–1.79 | 1.77 | 67 |
|  | marceelrf/cpg | `gardiner` | 16 | 5 | 60.76 | 60.70–60.90 | 60.74 | 92 |
|  | EMBOSS | newcpgreport, defaults |  | 5 | 26.82 | 26.55–27.18 | 26.81 | 735 |
|  | EMBOSS | newcpgreport, window 200 |  | 5 | 44.31 | 44.10–44.61 | 44.31 | 735 |
|  | EMBOSS | cpgplot, defaults |  | 5 | 31.80 | 31.61–32.48 | 31.79 | 1 983 |
|  | EMBOSS | cpgplot, window 200 |  | 5 | 52.09 | 51.88–52.59 | 52.05 | 1 984 |
| Takai–Jones | cpgisle | `takai-jones` | 1 | 5 | 0.46 | 0.45–0.48 | 0.46 | 51 |
|  | cpgisle | `takai-jones` | 16 | 5 | 0.17 | 0.16–0.21 | 0.65 | 53 |
|  | CpGIScan | 500/55/0.65 (defaults) |  | 5 | 1.76 | 1.75–1.77 | 1.75 | 68 |
|  | marceelrf/cpg | `--criteria takai` | 16 | 5 | 67.42 | 67.35–67.54 | 67.35 | 92 |
| UCSC running score | cpgisle | `ucsc` | 1 | 5 | 0.27 | 0.27–0.28 | 0.27 | 50 |
|  | cpgisle | `ucsc` | 16 | 5 | 0.11 | 0.10–0.13 | 0.41 | 53 |
|  | UCSC `cpg_lh` |  |  | 5 | 0.69 | 0.65–0.70 | 0.69 | 65 |
| CpGcluster | cpgisle | `cpgcluster` | 1 | 5 | 0.27 | 0.27–0.27 | 0.27 | 56 |
|  | cpgisle | `cpgcluster` | 16 | 5 | 0.11 | 0.10–0.14 | 0.39 | 58 |
|  | CpGcluster.pl |  |  | 5 | 21.20 | 21.12–21.28 | 21.20 | 550 |
| HMM | cpgisle | `hmm` | 1 | 5 | 0.66 | 0.65–0.67 | 0.65 | 58 |
|  | cpgisle | `hmm` | 16 | 5 | 0.48 | 0.46–0.55 | 0.81 | 58 |
|  | CPGIFinder | input split at N runs ¹ |  | 3 | 1 253.99 | 1 220.41–1 287.13 | 1 254.05 | 2 837 |
| own method | marceelrf/cpg | running sum ² | 16 | 5 | 0.44 | 0.43–0.45 | 0.45 | 92 |
|  | EMBOSS | cpgreport |  | 5 | 2.13 | 2.12–2.16 | 2.13 | 363 |
|  | EMBOSS | newcpgseek |  | 5 | 0.75 | 0.74–0.77 | 0.75 | 201 |
|  | CpGProD |  |  | 5 | 8.67 | 8.64–8.70 | 8.67 | 47 |

1. With its defaults CPGIFinder fails on chr21 (`cpgifinder-n-lowercase`
   in `docs/DEFECTS.md`), so it gets the input split at N runs.
2. `gardiner --algorithm runningsum`.

The cpgisle `ggf --reevaluate` run is in the full table; it times the same
as `ggf`. marceelrf/cpg uses one core on this single-sequence input although
it is given 16 threads (CPU time equals wall time).

In short: cpgisle finishes every method in under a second; the other tools
take from under a second to 21 minutes.

## Whole hg38 (3.1 Gb)

The tools that finish in minutes. The others were not run on the whole
assembly in this benchmark: at their chr21 rates they would take about 25 min
(CpGcluster.pl) to over an hour (marceelrf/cpg) per run. CPGIFinder has a
single whole-genome run (about 27 h of CPU time, `docs/TOOLS.md`). Full
table, with the cpgisle `ggf --reevaluate` run: `results/bench/hg38_genome.md`.

| method | tool | setting | -t | runs | wall (s) | range (s) | CPU (s) | RSS (MiB) |
|---|---|---|---:|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 1 | 3 | 42.96 | 42.92–43.05 | 43.12 | 249 |
|  | cpgisle | `ggf` | 16 | 5 | 4.32 | 4.18–4.50 | 59.59 | 2 462 |
|  | CpGIScan | 200/50/0.6 |  | 5 | 17.77 | 16.60–18.08 | 140.83 | 2 465 |
| Takai–Jones | cpgisle | `takai-jones` | 1 | 3 | 28.72 | 28.69–28.76 | 28.72 | 244 |
|  | cpgisle | `takai-jones` | 16 | 5 | 2.50 | 2.47–2.56 | 37.19 | 2 459 |
|  | CpGIScan | 500/55/0.65 (defaults) |  | 5 | 16.01 | 15.96–16.08 | 139.13 | 2 225 |
| UCSC running score | cpgisle | `ucsc` | 1 | 3 | 15.24 | 15.23–15.50 | 15.27 | 244 |
|  | cpgisle | `ucsc` | 16 | 5 | 1.45 | 1.41–1.50 | 19.98 | 2 342 |
|  | UCSC `cpg_lh` |  |  | 5 | 42.06 | 42.01–42.12 | 42.02 | 3 176 |
| CpGcluster | cpgisle | `cpgcluster` | 1 | 3 | 14.46 | 14.42–14.46 | 14.56 | 276 |
|  | cpgisle | `cpgcluster` | 16 | 5 | 1.78 | 1.75–1.81 | 18.52 | 2 432 |
| HMM | cpgisle | `hmm` | 1 | 3 | 44.08 | 44.04–44.14 | 44.12 | 292 |
|  | cpgisle | `hmm` | 16 | 5 | 4.16 | 3.95–4.54 | 52.58 | 2 636 |

In short: on the whole assembly cpgisle takes 1.45–4.32 s per method at 16
threads, against 42.06 s for `cpg_lh` and 16–18 s for CpGIScan.

## cpgisle `detect ucsc` thread scaling (hg38)

cpgisle `ucsc` on the whole genome with 1 to 16 threads, from the two
inputs `hg38.fa` (with its `.fai`) and `hg38.fa.gz` ([Input](#input)). The
speed-up is the wall time at 1 thread divided by the wall time at `-t`
threads. Full table: `results/bench/hg38_scaling.md`.

| input | -t | runs | wall (s) | range (s) | speed-up | RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| `hg38.fa` + `.fai` | 1 | 5 | 15.28 | 15.11–15.30 | 1.0× | 244 |
|  | 2 | 5 | 7.61 | 7.59–7.69 | 2.0× | 475 |
|  | 4 | 5 | 3.83 | 3.82–3.87 | 4.0× | 848 |
|  | 8 | 5 | 2.10 | 2.08–2.11 | 7.3× | 1 488 |
|  | 16 | 5 | 1.34 | 1.30–1.35 | 11.4× | 2 266 |
| `hg38.fa.gz` | 1 | 5 | 14.74 | 14.67–14.76 | 1.0× | 657 |
|  | 2 | 5 | 12.90 | 12.87–12.91 | 1.1× | 657 |
|  | 4 | 5 | 12.04 | 11.98–12.05 | 1.2× | 657 |
|  | 8 | 5 | 11.92 | 11.90–11.96 | 1.2× | 663 |
|  | 16 | 5 | 11.89 | 11.85–11.96 | 1.2× | 685 |

The output (55 147 islands, `-f tsv`) is byte-identical at every thread
count. The gzip input is bound by the reader beyond 2 threads, because it
can only be decompressed in sequence.

In short: with an index (`.fai`) cpgisle runs 11× faster on 16 threads;
a gzip file gives little speed-up.

## cpgisle against the original tools

The speed-up is the original tool's median wall time divided by cpgisle's,
for the two methods that have an original tool, UCSC `cpg_lh` and
CpGcluster.pl (from the tables above).

| method | input | original tool | original (s) | cpgisle -t 1 (s) | speed-up | cpgisle -t 16 (s) | speed-up |
|---|---|---|---:|---:|---:|---:|---:|
| UCSC running score | chr21 | `cpg_lh` | 0.69 | 0.27 | 2.6× | 0.11 | 6.3× |
|  | whole hg38 | `cpg_lh` | 42.06 | 15.24 | 2.8× | 1.45 | 29× |
| CpGcluster | chr21 | CpGcluster.pl | 21.20 | 0.27 | 79× | 0.11 | 193× |

Memory at 1 thread: on whole hg38, cpgisle `ucsc` peaks at 244 MiB and
`cpg_lh` at 3 176 MiB; on chr21, cpgisle `cpgcluster` at 56 MiB and
CpGcluster.pl at 550 MiB.

The other tools compute something different from cpgisle
(`reports/diff-chr21.md`), so these ratios compare run times, not the same
work (chr21, cpgisle at 1 thread):

| method | tool | setting | tool (s) | cpgisle (s) | ratio |
|---|---|---|---:|---:|---:|
| GGF | marceelrf/cpg | `gardiner` | 60.76 | 0.67 | 91× |
|  | EMBOSS | newcpgreport, window 200 | 44.31 | 0.67 | 66× |
| Takai–Jones | CpGIScan | 500/55/0.65 (defaults) | 1.76 | 0.46 | 3.8× |
|  | marceelrf/cpg | `--criteria takai` | 67.42 | 0.46 | 147× |
| HMM | CPGIFinder ¹ | input split at N runs | 1 253.99 | 0.66 | about 1 900× |

1. An 8-state HMM with other parameters than cpgisle `hmm`.

In short: cpgisle is 2.6–79× faster than the original tool of the same
method at one thread, and up to 193× with 16 threads.

## Setup and reproduction

Date: 2026-12-16; the marceelrf/cpg, EMBOSS and CpGcluster.pl runs on
chr21 again on 2026-12-20 with 5 timed runs instead of 3, on the same
machine. Branch `analysis/setup`. Branch `analysis/bench-reps`. Tools as
pinned in `config/tools.yaml` on those dates (the benchmarked tools
unchanged in between), cpgisle 0.3.1 (not rerun with 0.3.2,
pinned since 2026-12-18); commands as in `config/runs.yaml` (the runs of
`reports/diff-chr21.md`). Machine (`results/bench/machine.txt`): Intel Core
Ultra 7 255H, 16 logical cores, 30 GB RAM, Linux 7.0.0, CPU governor
`powersave` (the default), on mains power. hyperfine 2.0.0.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
systemd-inhibit --what=sleep:idle:handle-lid-switch --mode=block \
    snakemake -s workflow/Snakefile --use-conda --cores 16 bench
```

The 2026-12-20 runs: the same command with the ten
`results/bench/hg38_chr21/<run>.json` files as targets and `--forcerun`
on them, then the `bench_table` command for `results/bench/hg38_chr21.md`
(a plain `bench` target would also rerun cpgisle, which was installed
anew with 0.3.2).

Tables: `results/bench/hg38_chr21.md`, `results/bench/hg38_genome.md`,
`results/bench/hg38_scaling.md`; raw hyperfine exports (`*.json`) and the
peak RSS of every run (`*.rss`) next to them. Repetitions are set in
`config/config.yaml` (`bench`).

## Version checks

Kept in this report for the record; the website leaves this section out.

Against cpgisle's own benchmarks: the cpgisle 0.3.1 benchmarks
(`docs/cpgisle-0.3.1/BENCHMARKS.md`, M8, single runs, same laptop) give
cpg_lh 41.77 s, cpgisle `ucsc` 15.41 s and 1.45 s, CpGIScan 16.31 s on hg38,
and marceelrf/cpg 67.12 / 60.59 s, EMBOSS 44.05 s and CpGcluster.pl
21.57 s on chr21, all within 2% of the medians here. The gzip input is
faster than in M2 (20.13 s at 1 thread then, cpgisle 0.1.0); the release
and the machine's software both changed since, so the cause is not
established.
