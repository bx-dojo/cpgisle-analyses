# Speed and memory on hg38

Run time and memory of every tool on human chromosome 21 and, for the
faster tools, on the whole human genome, and how cpgisle scales with threads.

In short:
- On the whole genome, cpgisle takes 1.5–4.8 s per method with 16 threads,
  UCSC `cpg_lh` 42 s and CpGIScan 16–18 s.
- With one thread, cpgisle is 2.4–2.7 times faster than `cpg_lh` and, on
  chr21, 73 times faster than CpGcluster.pl.
- With one thread it needs 244–292 MiB for the whole genome, with 16 threads
  2.2–2.6 GiB; `cpg_lh` needs 3.1 GiB.
- Threads help with an indexed FASTA file (10.5× faster with 16), hardly with
  a gzip file (1.2×).

![Run time of every tool on human chr21 and of the faster tools on the whole human genome, on a logarithmic scale. In every published method, cpgisle with 16 threads is the fastest](../results/bench/speed.svg)

Each dot is the median of five runs; each step of the scale is ten times
longer than the one before. The lines join the two thread counts of cpgisle.
marceelrf/cpg ran with 16 threads too, and CpGIScan uses several by itself.
The values are in the tables below.

## Method

Each run is a tool's command timed with hyperfine, the same way for every
tool: first one warm-up run, then five timed runs, each without a shell
around the command (`-N`). The tables report:

| column | measure |
|---|---|
| wall (s) | median wall-clock time of the timed runs |
| range (s) | shortest and longest wall time |
| CPU (s) | median CPU time (user + system) |
| RSS (MiB) | peak memory (resident set size), the largest of all runs ¹ |

1. GNU time `%M` on every run, warm-up included. hyperfine's own median
   agrees (full tables).

The conditions are the same for every run:

- **One job at a time.** Every benchmark job claims all 16 cores, so
  Snakemake runs them one after another. The machine was otherwise idle, with
  sleep blocked.
- **Warm caches.** The warm-up run leaves the input in the page cache.
- **A fresh output file.** The tool's output file is deleted before every
  run: CpGProD keeps an existing file and exits without computing
  (`docs/TOOLS.md`).
- **The same output as the analyses.** Every chr21 benchmark output equals
  the output of the same run on the [Tool differences](diff-chr21.md) page
  (compared with `cmp`), apart from the date line in the EMBOSS `cpgplot`
  headers. For EMBOSS `cpgreport` the Tool differences run kept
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

**Repetitions.** One warm-up run and five timed runs for every run, also
for CPGIFinder on chr21 (21 min a run); set in `bench` in
`config/config.yaml`.

## chr21 (46.7 Mb)

Every run on one chromosome, grouped by [method](tools.md#the-methods).
Full table: `results/bench/hg38_chr21.md`.

| method | tool | setting | -t | wall (s) | range (s) | CPU (s) | RSS (MiB) |
|---|---|---|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 1 | 0.67 | 0.66–0.67 | 0.66 | 51 |
|  | cpgisle | `ggf` | 16 | 0.27 | 0.27–0.30 | 1.04 | 53 |
|  | CpGIScan | 200/50/0.6 |  | 1.77 | 1.76–1.79 | 1.77 | 67 |
|  | marceelrf/cpg | `gardiner` | 16 | 60.76 | 60.70–60.90 | 60.74 | 92 |
|  | EMBOSS | newcpgreport, defaults |  | 26.82 | 26.55–27.18 | 26.81 | 735 |
|  | EMBOSS | newcpgreport, window 200 |  | 44.31 | 44.10–44.61 | 44.31 | 735 |
|  | EMBOSS | cpgplot, defaults |  | 31.80 | 31.61–32.48 | 31.79 | 1 983 |
|  | EMBOSS | cpgplot, window 200 |  | 52.09 | 51.88–52.59 | 52.05 | 1 984 |
| Takai–Jones | cpgisle | `takai-jones` | 1 | 0.46 | 0.42–0.46 | 0.46 | 50 |
|  | cpgisle | `takai-jones` | 16 | 0.17 | 0.16–0.20 | 0.65 | 53 |
|  | CpGIScan | 500/55/0.65 (defaults) |  | 1.76 | 1.75–1.77 | 1.75 | 68 |
|  | marceelrf/cpg | `--criteria takai` | 16 | 67.42 | 67.35–67.54 | 67.35 | 92 |
| UCSC running score | cpgisle | `ucsc` | 1 | 0.29 | 0.27–0.30 | 0.29 | 50 |
|  | cpgisle | `ucsc` | 16 | 0.11 | 0.09–0.12 | 0.36 | 53 |
|  | UCSC `cpg_lh` |  |  | 0.69 | 0.65–0.70 | 0.69 | 65 |
| CpGcluster | cpgisle | `cpgcluster` | 1 | 0.29 | 0.28–0.31 | 0.29 | 56 |
|  | cpgisle | `cpgcluster` | 16 | 0.13 | 0.11–0.17 | 0.37 | 58 |
|  | CpGcluster.pl |  |  | 21.20 | 21.12–21.28 | 21.20 | 550 |
| HMM | cpgisle | `hmm` | 1 | 0.67 | 0.66–0.67 | 0.67 | 58 |
|  | cpgisle | `hmm` | 16 | 0.50 | 0.48–0.51 | 0.86 | 59 |
|  | CPGIFinder | input split at N runs ¹ |  | 1 268.86 | 1 209.23–1 290.14 | 1 269.30 | 2 837 |
| own method | marceelrf/cpg | running sum ² | 16 | 0.44 | 0.43–0.45 | 0.45 | 92 |
|  | EMBOSS | cpgreport |  | 2.13 | 2.12–2.16 | 2.13 | 363 |
|  | EMBOSS | newcpgseek |  | 0.75 | 0.74–0.77 | 0.75 | 201 |
|  | CpGProD |  |  | 8.67 | 8.64–8.70 | 8.67 | 47 |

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

| method | tool | setting | -t | wall (s) | range (s) | CPU (s) | RSS (MiB) |
|---|---|---|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 1 | 42.93 | 42.82–43.06 | 43.15 | 249 |
|  | cpgisle | `ggf` | 16 | 4.77 | 4.65–5.28 | 59.71 | 2 461 |
|  | CpGIScan | 200/50/0.6 |  | 17.77 | 16.60–18.08 | 140.83 | 2 465 |
| Takai–Jones | cpgisle | `takai-jones` | 1 | 28.22 | 28.12–28.26 | 28.26 | 244 |
|  | cpgisle | `takai-jones` | 16 | 2.55 | 2.54–2.62 | 37.23 | 2 459 |
|  | CpGIScan | 500/55/0.65 (defaults) |  | 16.01 | 15.96–16.08 | 139.13 | 2 225 |
| UCSC running score | cpgisle | `ucsc` | 1 | 15.47 | 15.09–15.71 | 15.52 | 244 |
|  | cpgisle | `ucsc` | 16 | 1.53 | 1.49–1.56 | 20.22 | 2 296 |
|  | UCSC `cpg_lh` |  |  | 42.06 | 42.01–42.12 | 42.02 | 3 176 |
| CpGcluster | cpgisle | `cpgcluster` | 1 | 14.63 | 14.60–14.67 | 14.77 | 275 |
|  | cpgisle | `cpgcluster` | 16 | 1.93 | 1.89–1.96 | 18.95 | 2 380 |
| HMM | cpgisle | `hmm` | 1 | 43.97 | 43.80–44.02 | 44.03 | 292 |
|  | cpgisle | `hmm` | 16 | 4.36 | 3.72–4.96 | 51.64 | 2 664 |

In short: on the whole assembly cpgisle takes 1.53–4.77 s per method at 16
threads, against 42.06 s for `cpg_lh` and 16–18 s for CpGIScan.

## cpgisle `detect ucsc` thread scaling (hg38)

cpgisle `ucsc` on the whole genome with 1 to 16 threads, from the two
inputs `hg38.fa` (with its `.fai`) and `hg38.fa.gz` ([Input](#input)). The
speed-up is the wall time at 1 thread divided by the wall time at `-t`
threads. Full table: `results/bench/hg38_scaling.md`.

| input | -t | wall (s) | range (s) | speed-up | RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| `hg38.fa` + `.fai` | 1 | 15.19 | 15.07–16.00 | 1.0× | 244 |
|  | 2 | 7.64 | 7.56–7.84 | 2.0× | 476 |
|  | 4 | 3.89 | 3.85–3.93 | 3.9× | 848 |
|  | 8 | 2.13 | 2.11–2.15 | 7.1× | 1 488 |
|  | 16 | 1.45 | 1.40–1.46 | 10.5× | 2 236 |
| `hg38.fa.gz` | 1 | 14.88 | 14.77–14.95 | 1.0× | 657 |
|  | 2 | 12.92 | 12.82–13.03 | 1.2× | 657 |
|  | 4 | 12.03 | 11.96–12.27 | 1.2× | 681 |
|  | 8 | 11.95 | 11.80–12.01 | 1.2× | 665 |
|  | 16 | 12.03 | 11.85–12.14 | 1.2× | 686 |

The output (55 147 islands, `-f tsv`) is byte-identical at every thread
count. The gzip input is bound by the reader beyond 2 threads, because it
can only be decompressed in sequence.

In short: with an index (`.fai`) cpgisle runs 10.5× faster on 16 threads;
a gzip file gives little speed-up.

## cpgisle against the original tools

The speed-up is the original tool's median wall time divided by cpgisle's,
for the two methods that have an original tool, UCSC `cpg_lh` and
CpGcluster.pl (from the tables above).

| method | input | original tool | original (s) | cpgisle -t 1 (s) | speed-up | cpgisle -t 16 (s) | speed-up |
|---|---|---|---:|---:|---:|---:|---:|
| UCSC running score | chr21 | `cpg_lh` | 0.69 | 0.29 | 2.4× | 0.11 | 6.3× |
|  | whole hg38 | `cpg_lh` | 42.06 | 15.47 | 2.7× | 1.53 | 27× |
| CpGcluster | chr21 | CpGcluster.pl | 21.20 | 0.29 | 73× | 0.13 | 163× |

Memory at 1 thread: on whole hg38, cpgisle `ucsc` peaks at 244 MiB and
`cpg_lh` at 3 176 MiB; on chr21, cpgisle `cpgcluster` at 56 MiB and
CpGcluster.pl at 550 MiB.

The other tools [compute something different](diff-chr21.md) from cpgisle,
so these ratios compare run times, not the same work (chr21, cpgisle at 1
thread):

| method | tool | setting | tool (s) | cpgisle (s) | ratio |
|---|---|---|---:|---:|---:|
| GGF | marceelrf/cpg | `gardiner` | 60.76 | 0.67 | 91× |
|  | EMBOSS | newcpgreport, window 200 | 44.31 | 0.67 | 66× |
| Takai–Jones | CpGIScan | 500/55/0.65 (defaults) | 1.76 | 0.46 | 3.8× |
|  | marceelrf/cpg | `--criteria takai` | 67.42 | 0.46 | 147× |
| HMM | CPGIFinder ¹ | input split at N runs | 1 268.86 | 0.67 | about 1 900× |

1. An 8-state HMM with other parameters than cpgisle `hmm`.

In short: cpgisle is 2.4–73× faster than the original tool of the same
method at one thread, and up to 163× with 16 threads.

## Setup and reproduction

Date: 2026-12-16 to 2026-12-21, all on the same machine. cpgisle 0.3.2; the
other tools as pinned in `config/tools.yaml`; commands as in
`config/runs.yaml`. Machine (`results/bench/machine.txt`): Intel Core Ultra 7
255H, 16 logical cores, 30 GB RAM, Linux 7.0.0, CPU governor `powersave` (the
default), on mains power. hyperfine 2.0.0.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
systemd-inhibit --what=sleep:idle:handle-lid-switch --mode=block \
    snakemake -s workflow/Snakefile --use-conda --cores 16 bench
```

Tables: `results/bench/hg38_chr21.md`, `results/bench/hg38_genome.md`,
`results/bench/hg38_scaling.md`; raw hyperfine exports (`*.json`) and the
peak RSS of every run (`*.rss`) next to them. Repetitions are set in
`config/config.yaml` (`bench`).

## Notes on the runs

Kept in this report for the record; the website leaves this section out.

Dates: 2026-12-16 for `cpg_lh`, CpGIScan and CpGProD; 2026-12-20 for
marceelrf/cpg, EMBOSS and CpGcluster.pl on chr21 and for every cpgisle run
(cpgisle 0.3.2); 2026-12-21 for CPGIFinder on chr21. The versions of the
other tools did not change in between. Before these reruns, marceelrf/cpg,
EMBOSS, CpGcluster.pl and CPGIFinder had 3 timed runs on chr21 (CPGIFinder
without a warm-up). Branches `analysis/setup`, `analysis/bench-reps`,
`analysis/bench-cpgisle-032` and `analysis/bench-cpgifinder-5`.

The 2026-12-20 runs: first the same command with the ten
`results/bench/hg38_chr21/<run>.json` files of marceelrf/cpg, EMBOSS and
CpGcluster.pl as targets and `--forcerun` on them, then the command above as
it stands, which reran every cpgisle job (outdated after the 0.3.2 install).
The 2026-12-21 run: the same command with
`results/bench/hg38_chr21/cpgifinder_split.t1.json` and `bench` as targets
and `--forcerun` on the first. The thread-scaling exports recorded the
cpgisle binary with its absolute path; it was made relative to the
repository afterwards, and the rule now passes a relative path.

## Version checks

Kept in this report for the record; the website leaves this section out.

Against cpgisle's own benchmarks: the cpgisle 0.3.1 benchmarks
(`docs/cpgisle-0.3.1/BENCHMARKS.md`, M8, single runs, same laptop) give
cpg_lh 41.77 s, cpgisle `ucsc` 15.41 s and 1.45 s, CpGIScan 16.31 s on hg38,
and marceelrf/cpg 67.12 / 60.59 s, EMBOSS 44.05 s and CpGcluster.pl
21.57 s on chr21, all within 2% of the medians here except cpgisle `ucsc`
at 16 threads (1.53 s here, 6% slower).

Against the first run of this benchmark with cpgisle 0.3.1 (2026-12-16,
`results/bench/` at commit `fa3c36c`): at 1 thread the cpgisle medians on
whole hg38 are within 2% of those here; at 16 threads they were 2–10%
lower (`ggf` 4.32 s vs 4.77 s, `ucsc` 1.45 s vs 1.53 s, thread scaling
1.34 s vs 1.45 s). 0.3.2 changes only `cpgcluster` (distances across N
runs), so the difference more likely comes from the machine's state than
from the release; the cause is not established.

cpgisle 0.5.0 (2026-12-25): not rerun, because its output and speed are those
of 0.3.2. Both versions were timed in alternating runs
(`scripts/bench_versions.py`). On whole hg38 at 16 threads the medians of the
five detectors differ by at most 2%
(`results/bench/versions_0.3.2_0.5.0.tsv`, 7 runs each). At 1 thread the
times in that table are not usable: neither the core nor the other load on
the machine was controlled, and the times of one version differ by up to 1.7
times (`cpgcluster` with 0.3.2, 7.84–13.43 s; the medians of `hmm` are
27.39 s with 0.3.2 and 40.34 s with 0.5.0, against 43.97 s with 0.3.2 in the
benchmark above). On chr1 at 1 thread, with all
runs on the same core, the medians differ by about 1% or less for four detectors
(`results/bench/versions_0.3.2_0.5.0_chr1.tsv`, 11 runs each); those of
`ucsc` differ by 4%, within the range of its runs (0.70–1.39 s).

cpgisle 0.5.1 (2026-12-26): not rerun either. Its output is that of 0.5.0
(`results/validation/outputs_0.5.0_0.5.1.tsv`), and the two were timed in the
same way on a quiet machine. On chr1 at 1 thread, all runs on one core
(`results/bench/versions_0.5.0_0.5.1_chr1.tsv`, 11 runs each), the medians
differ by less than 1% for four detectors. For `ggf` 0.5.1 was 16% slower, but
the runs of both versions vary between 1.9 and 3.5 s; repeated with 31 runs
each (last row), the medians differ by less than 1% (3.49 s and 3.46 s). On
whole hg38 at 16 threads (`results/bench/versions_0.5.0_0.5.1.tsv`, 7 runs
each) they differ by at most 2% for four detectors; `hmm` is 7% faster with
0.5.1, and 6% faster when repeated with 15 runs each (last row), within the
range of its runs (2.46–3.61 s).

The gzip input is
faster than in M2 (20.13 s at 1 thread then, cpgisle 0.1.0); the release
and the machine's software both changed since, so the cause is not
established.
