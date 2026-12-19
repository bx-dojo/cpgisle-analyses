# Benchmarks: hg38 chr21, whole hg38 and cpgisle thread scaling

Run time and memory of every tool on human chromosome 21 and, for the
faster tools, on the whole human genome, and how cpgisle scales with threads.

## Method

How the timings were taken, the same way for every tool.

- One job at a time: every benchmark job claims all 16 cores, so Snakemake
  runs them one after another. The machine was otherwise idle (the user was
  asked not to use it), with sleep blocked.
- hyperfine without a shell (`-N`): 1 warm-up run and 5 timed runs; runs that
  take about a minute or more (marceelrf/cpg, EMBOSS, CpGcluster.pl) 1 + 3;
  CPGIFinder 0 + 3 (21 min a run); cpgisle at 1 thread on the whole assembly
  1 + 3. Caches are warm: the warm-up run, and for CPGIFinder the earlier
  jobs, leave the input in the page cache.
- Wall time: median and range of the timed runs. CPU time: user + system,
  median. Peak RSS: GNU time `%M` on every run (largest value reported),
  next to hyperfine's own median; they agree.
- The tool's output file is deleted before every run (CpGProD keeps an
  existing file and exits without computing; `docs/TOOLS.md`). Every chr21
  benchmark output equals the output of the same run in `work/diff/`
  (`cmp`), apart from the date line in the EMBOSS `cpgplot` and `cpgreport`
  headers.
- Inputs: `work/inputs/hg38_chr21.fa` (uppercased, 46.7 Mb) and
  `work/inputs/hg38_genome.fa` (the whole assembly uppercased, 455
  sequences, 3.1 Gb), each with a samtools `.fai`, which lets cpgisle read
  the sequences in parallel. The same files for every tool. Thread scaling:
  the soft-masked `hg38.fa` (+ `.fai`) and the UCSC `hg38.fa.gz`.
- `-t` is the thread count given to the tool. Only cpgisle and marceelrf/cpg
  take one; the others are listed with `-t 1`. CpGIScan uses several
  threads by itself (CPU time above wall time).

## chr21 (46.7 Mb)

Every run on one chromosome.

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| cpgisle `ucsc` -t 1 / -t 16 | 5 | 0.27 / 0.11 | 0.27–0.28 / 0.10–0.13 | 0.27 / 0.41 | 50 / 53 |
| cpgisle `ggf` -t 1 / -t 16 | 5 | 0.67 / 0.27 | 0.66–0.68 / 0.25–0.30 | 0.67 / 1.00 | 51 / 53 |
| cpgisle `takai-jones` -t 1 / -t 16 | 5 | 0.46 / 0.17 | 0.45–0.48 / 0.16–0.21 | 0.46 / 0.65 | 51 / 53 |
| cpgisle `cpgcluster` -t 1 / -t 16 | 5 | 0.27 / 0.11 | 0.27–0.27 / 0.10–0.14 | 0.27 / 0.39 | 56 / 58 |
| cpgisle `hmm` -t 1 / -t 16 | 5 | 0.66 / 0.48 | 0.65–0.67 / 0.46–0.55 | 0.65 / 0.81 | 58 / 58 |
| UCSC cpg_lh | 5 | 0.69 | 0.65–0.70 | 0.69 | 65 |
| CpGIScan, defaults / GGF thresholds | 5 | 1.76 / 1.77 | 1.75–1.77 / 1.76–1.79 | 1.75 / 1.77 | 68 / 67 |
| marceelrf/cpg `gardiner` -t 16 | 3 | 61.04 | 60.97–61.08 | 61.00 | 93 |
| marceelrf/cpg `takai` -t 16 | 3 | 67.05 | 66.89–67.41 | 67.02 | 92 |
| marceelrf/cpg `gardiner --algorithm runningsum` -t 16 | 3 | 0.42 | 0.41–0.44 | 0.43 | 92 |
| EMBOSS newcpgreport, defaults / GGF thresholds | 3 | 26.55 / 44.19 | 26.35–26.96 / 43.90–44.50 | 26.53 / 44.15 | 735 / 735 |
| EMBOSS cpgplot, defaults / GGF thresholds | 3 | 32.14 / 52.13 | 31.54–32.23 / 52.10–52.23 | 32.11 / 52.06 | 1,983 / 1,983 |
| EMBOSS cpgreport | 3 | 2.16 | 2.15–2.18 | 2.15 | 363 |
| EMBOSS newcpgseek | 3 | 0.73 | 0.73–0.75 | 0.73 | 201 |
| CpGcluster.pl | 3 | 21.29 | 21.27–21.33 | 21.27 | 550 |
| CpGProD | 5 | 8.67 | 8.64–8.70 | 8.67 | 47 |
| CPGIFinder (split at N runs) | 3 | 1,253.99 | 1,220.41–1,287.13 | 1,254.05 | 2,837 |

The cpgisle `ggf --reevaluate` run is in the full table; it times the same
as `ggf`. marceelrf/cpg uses one core on this single-sequence input although
it is given 16 threads (CPU time equals wall time).

In short: cpgisle finishes every method in under a second; the other tools
take from under a second to 21 minutes.

## Whole hg38 (3.1 Gb, uppercased)

The tools that finish in minutes. The others were not run on the whole
assembly in this benchmark: at their chr21 rates they would take about 25 min
(CpGcluster.pl) to over an hour (marceelrf/cpg) per run. CPGIFinder has a
single whole-genome run (about 27 h of CPU time, `docs/TOOLS.md`).

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|
| cpgisle `ucsc` -t 1 / -t 16 | 3 / 5 | 15.24 / 1.45 | 15.23–15.50 / 1.41–1.50 | 15.27 / 19.98 | 244 / 2,342 |
| cpgisle `ggf` -t 1 / -t 16 | 3 / 5 | 42.96 / 4.32 | 42.92–43.05 / 4.18–4.50 | 43.12 / 59.59 | 249 / 2,462 |
| cpgisle `takai-jones` -t 1 / -t 16 | 3 / 5 | 28.72 / 2.50 | 28.69–28.76 / 2.47–2.56 | 28.72 / 37.19 | 244 / 2,459 |
| cpgisle `cpgcluster` -t 1 / -t 16 | 3 / 5 | 14.46 / 1.78 | 14.42–14.46 / 1.75–1.81 | 14.56 / 18.52 | 276 / 2,432 |
| cpgisle `hmm` -t 1 / -t 16 | 3 / 5 | 44.08 / 4.16 | 44.04–44.14 / 3.95–4.54 | 44.12 / 52.58 | 292 / 2,636 |
| UCSC cpg_lh | 5 | 42.06 | 42.01–42.12 | 42.02 | 3,176 |
| CpGIScan, defaults / GGF thresholds | 5 | 16.01 / 17.77 | 15.96–16.08 / 16.60–18.08 | 139.13 / 140.83 | 2,225 / 2,465 |

## cpgisle `detect ucsc` thread scaling (hg38)

cpgisle `ucsc` on the whole genome with 1 to 16 threads.

| threads | `hg38.fa` + `.fai` (s) | speed-up | peak RSS (MiB) | `hg38.fa.gz` (s) | speed-up | peak RSS (MiB) |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 15.28 (15.11–15.30) | 1.0× | 244 | 14.74 (14.67–14.76) | 1.0× | 657 |
| 2 | 7.61 (7.59–7.69) | 2.0× | 475 | 12.90 (12.87–12.91) | 1.1× | 657 |
| 4 | 3.83 (3.82–3.87) | 4.0× | 848 | 12.04 (11.98–12.05) | 1.2× | 657 |
| 8 | 2.10 (2.08–2.11) | 7.3× | 1,488 | 11.92 (11.90–11.96) | 1.2× | 663 |
| 16 | 1.34 (1.30–1.35) | 11.4× | 2,266 | 11.89 (11.85–11.96) | 1.2× | 685 |

5 timed runs each. The output (55,147 islands, `-f tsv`) is byte-identical
at every thread count. A gzip file can only be decompressed in sequence, so
that input is bound by the reader beyond 2 threads.

In short: with an index (`.fai`) cpgisle runs 11× faster on 16 threads;
a gzip file gives little speed-up.

## Reading

The speed-ups of cpgisle over the original tools. Same method, original tool vs cpgisle (median wall times above):

| method | original tool | cpgisle -t 1 | ratio | cpgisle -t 16 | ratio |
|---|---|---:|---:|---:|---:|
| UCSC running score, chr21 | cpg_lh 0.69 s | 0.27 s | 2.6× | 0.11 s | 6.3× |
| UCSC running score, hg38 | cpg_lh 42.06 s, 3,176 MiB | 15.24 s, 244 MiB | 2.8× | 1.45 s | 29× |
| CpGcluster, chr21 | CpGcluster.pl 21.29 s, 550 MiB | 0.27 s, 56 MiB | 79× | 0.11 s | 194× |

Related tools that compute something different (see `reports/diff-chr21.md`),
so the ratios compare run times, not the same work: on chr21 cpgisle
`takai-jones` at 1 thread (0.46 s) against marceelrf/cpg `takai` (67.05 s,
146×) and CpGIScan (1.76 s, 3.8×); cpgisle `ggf` (0.67 s) against EMBOSS
newcpgreport with GGF thresholds (44.19 s, 66×) and marceelrf/cpg
`gardiner` (61.04 s, 91×); cpgisle `hmm` (0.66 s) against CPGIFinder, an
8-state HMM with other parameters (1,254 s, about 1,900×).

In short: cpgisle is 2.6–79× faster than the original tool of the same
method at one thread, and up to 194× with 16 threads.

## Setup and reproduction

Date: 2026-12-16. Branch `analysis/setup`. Tools as pinned in
`config/tools.yaml` on that date, cpgisle 0.3.1 (not rerun with 0.3.2,
pinned since 2026-12-18); commands as in `config/runs.yaml` (the runs of
`reports/diff-chr21.md`). Machine (`results/bench/machine.txt`): Intel Core
Ultra 7 255H, 16 logical cores, 30 GB RAM, Linux 7.0.0, CPU governor
`powersave` (the default), on mains power. hyperfine 2.0.0.

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
systemd-inhibit --what=sleep:idle:handle-lid-switch --mode=block \
    snakemake -s workflow/Snakefile --use-conda --cores 16 bench
```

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
