# Differences among the installable tools: hg38 chr21 and synthetic probes

Every installable tool on human chromosome 21 and on 25 small synthetic
sequences, with each island checked against the criteria its tool states.

## Method of the audit

Every island of every tool is recomputed from the sequence, independently
of all tools, so each tool is judged by its own stated criteria.

The tools write their islands in different layouts and coordinate
conventions; all are first converted to one table with 0-based half-open
coordinates. For each island the audit then counts its length L and its
C, G and CpG, and computes GC = (C+G)/L and O/E = CpG·L/(C·G)
(Gardiner-Garden & Frommer). The measures, named as the columns of the
table below and in the same order:

| column | question | measure |
|---|---|---|
| islands | How many islands does a tool call? | number of islands |
| bp | How much sequence does a tool call? | number of bases in its islands |
| ends CG | Do the islands end on a CpG? | fraction of islands that end with CG |
| fail whole | Does each island meet its tool's criteria as a whole? | islands that fail ¹ |
| covered | How much of the qualifying sequence does a tool find? | fraction of the GGF region called ² |
| inside | How much of a tool's call is qualifying sequence? | fraction of its bases in the GGF region ² |
| GC wrong | Are the printed values right? | islands with a wrong printed GC ³ |

1. Exact comparisons (fractions, not rounded decimals).
2. The GGF region is the union of every 200-bp window (step 1) that
   passes the GGF criteria (GC ≥ 50%, O/E > 0.6). The full table also
   has the region of the Takai–Jones thresholds (GC ≥ 55%, O/E ≥ 0.65).
3. Compared with GC recomputed for the interval the tool reports,
   allowing for rounding or truncation to the printed digits. O/E, CpG
   count and length are checked in the same way (full table).

Two runs are compared by their bp Jaccard index: the bases both call,
divided by the bases either calls (1 means identical islands).

Code: `scripts/normalize_output.py` (conversion) and
`scripts/audit_islands.py` (audit).

## Every tool on human chr21

hg38 chromosome 21 (46.7 Mb). The main rows, with the measures of the
audit above, grouped by method as in `reports/tools.md`; a tool is
listed once per setting it was run with (its defaults, or thresholds
matched to the published method). Full table,
with every tool and setting and the Jaccard index of every
pair: `results/diff/hg38_chr21/summary.md`.

| method | tool | setting | islands | bp | ends CG | fail whole | covered | inside | GC wrong |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| GGF | cpgisle | `ggf` | 5 886 | 2 358 467 | 0.027 | 3 457 | 1.000 | 1.000 | 0/5886 |
|  | CpGIScan | 200/50/0.6 | 6 847 | 1 816 706 | 0.041 | 0 | 0.765 | 0.993 | 0/6847 |
|  | marceelrf/cpg | `gardiner` | 6 907 | 2 524 693 | 0.073 | 0 | 0.851 | 0.795 | 0/6907 |
|  | EMBOSS | newcpgreport, window 200 | 2 022 | 823 073 | 0.044 | 151 | 0.348 | 0.996 | 1083/2022 |
| Takai–Jones | cpgisle | `takai-jones` | 365 | 447 869 | 0.011 | 0 | 0.190 | 1.000 | 0/365 |
|  | CpGIScan | 500/55/0.65 (defaults) | 687 | 566 767 | 0.060 | 0 | 0.220 | 0.914 | 0/687 |
|  | marceelrf/cpg | `--criteria takai` | 729 | 891 684 | 0.089 | 0 | 0.267 | 0.707 | 0/729 |
| UCSC running score | cpgisle | `ucsc` | 754 | 582 323 | 1.000 | 0 | 0.233 | 0.944 | 0/754 |
|  | UCSC `cpg_lh` |  | 754 | 582 323 | 1.000 | 0 | 0.233 | 0.944 | 0/754 |
| CpGcluster | cpgisle | `cpgcluster` | 3 056 | 737 409 | 1.000 | 0 | 0.292 | 0.933 | 0/3056 |
|  | CpGcluster.pl |  | 3 056 | 737 409 | 1.000 | 0 | 0.292 | 0.933 | 0/3056 |
| HMM | cpgisle | `hmm` | 1 687 | 1 345 814 | 0.212 | 0 | 0.295 | 0.517 | 0/1687 |
|  | CPGIFinder | defaults | failed ³ | | | | | | |
|  | CPGIFinder | input split at N runs | 1 444 | 935 386 | 0.519 | 0 | 0.264 | 0.665 | n/a |
| own method | marceelrf/cpg | running sum ¹ | 1 177 | 881 372 | 0.000 | 0 | 0.260 | 0.695 | 0/1177 |
|  | CpGProD |  | 1 256 | 1 362 303 | 0.029 | 793 | 0.458 | 0.793 | 0/1256 ² |

1. `gardiner --algorithm runningsum`.
2. Over A, C, G and T, as CpGProD documents (`basis: acgt` in
   `config/runs.yaml`).
3. `KeyError: 'N'` (`cpgifinder-n-lowercase` in `docs/DEFECTS.md`).

### Findings

One item per column, in the order of the table.

- **islands.** Each original tool and its reimplementation report the same
  number: `cpg_lh` and cpgisle `ucsc` 754, CpGcluster.pl and cpgisle
  `cpgcluster` 3 056. The four runs with the same GGF thresholds report
  from 2 022 (EMBOSS) to 6 907 (marceelrf/cpg) islands, the three with
  the Takai–Jones thresholds from 365 (cpgisle) to 729 (marceelrf/cpg). CPGIFinder with
  its defaults reports none: it stops at the first N
  (`cpgifinder-n-lowercase`), so it is also run on the pieces between N
  runs.
- **bp.** The same pairs also call the same bases: their bp Jaccard, in
  the full table, is 1.000. The GGF-threshold runs call from 0.8 Mb
  (EMBOSS) to 2.5 Mb (marceelrf/cpg), the Takai–Jones runs from 0.45 Mb
  (cpgisle) to 0.89 Mb (marceelrf/cpg); their bp Jaccard with cpgisle
  `takai-jones` is 0.568 (CpGIScan) and 0.464 (marceelrf/cpg), so these
  thresholds too give different islands in different tools.
- **ends CG.** The UCSC and CpGcluster procedures end every island on a
  CpG (1.000); window methods rarely do (0.027–0.073). The marceelrf/cpg
  running sum, which its issue #2 calls the "Tablebrowser strategy", ends
  none on a CpG (0.000), so it is not the UCSC procedure (bp Jaccard with
  `cpg_lh` 0.249; `marceelrf-runningsum`).
- **fail whole.** Most runs have 0. cpgisle `ggf` has 3 457 of 5 886 by
  design: the GGF criteria hold for each 200-bp window, not for the joined
  region (`ggf --reevaluate` trims the ends until the whole island passes:
  5 296 islands, none failing; full table). EMBOSS (151 of 2 022) and
  CpGProD (793 of 1 256) apply their criteria to averages over 10 windows
  and over 500-bp windows.
- **covered.** cpgisle `ggf` calls all of the GGF region (1.000). The other
  runs with the same thresholds miss part of it: marceelrf/cpg 0.851,
  CpGIScan 0.765, EMBOSS 0.348.
- **inside.** cpgisle `ggf` calls nothing outside the GGF region (1.000).
  CpGIScan (0.993) and EMBOSS (0.996) call almost nothing outside it;
  marceelrf/cpg calls 20.5% of its bases outside every qualifying window
  (0.795). With covered, this shows that the same thresholds give
  different islands (bp Jaccard with cpgisle `ggf`: CpGIScan 0.761,
  marceelrf/cpg 0.698, EMBOSS 0.347).
- **GC wrong.** Only EMBOSS prints wrong values (1 083 of 2 022): it leaves
  the island's first base out of Sum C+G, Percent CG and ObsExp
  (`emboss-first-base`).

### Other checks on chr21

Results that are not in the table above.

- **EMBOSS defaults are not GGF.** `newcpgreport` and `cpgplot` default to
  100-bp windows (GGF: 200); with defaults they report 1 180 islands, with
  200-bp windows 2 022. `cpgreport` and `newcpgseek` report running-score
  segments without length or composition filters: 296 357 and 47 293
  segments (median length 2 and 16 bp). Full table:
  `results/diff/hg38_chr21/summary.md`.
- **CpGProD follows its documented method with inclusive thresholds.**
  Its page says GC "above 0.5", o/e "greater than 0.6", islands "longer
  than 500"; GC ≥ 0.5, o/e ≥ 0.6 and length ≥ 500 reproduce 1 253 of its
  1 256 chr21 islands exactly (the documented reading: 565;
  `results/cpgprod/hg38_chr21_definition.tsv`, defect `cpgprod-thresholds`).
  Its 500-bp windows give long islands (median 770 bp).
- **CPGIFinder on the pieces between N runs** is the run closest to
  cpgisle `hmm` (bp Jaccard 0.674; with `cpg_lh` 0.413), with its own
  transition parameters, not Durbin's table (`docs/TOOLS.md`). It reads
  one record per file and exits 0 on more (`cpgifinder-multi-record`).
  Every island starts with C and ends with G, but only half end with the
  pair CG (ends CG 0.519).
- **CPGIFinder time and memory** grow linearly with the input (31.5 s and
  155 MB per Mb on 1 and 4 Mb of chr21); the timings of all tools are in
  `reports/bench-hg38.md`.

In short: the reimplementations match their originals exactly, while the
tools that apply the same thresholds (GGF or Takai–Jones) report quite
different islands.

## Synthetic probes

Small sequences built to test one behaviour each. Each has a background
with 40% GC and O/E ≈ 0.25, where no definition finds an island, and one
or two planted blocks, most after 2 000 bp: a strong block (GC 80%), an
island in every definition, or a block that sits exactly at a threshold.
The tests:

| test | probes | question | value in the results table |
|---|---|---|---|
| ends | p01 | Where does an island end? | bp past the block end ¹ |
| equality | p02–p05 | `>` or `≥` at a threshold? | bp called of the O/E 0.60 block ² |
| length | p06 | What is the shortest block reported? | its length (bp) |
| gaps | p07 | When are two blocks one island? | largest gap still joined (bp) |
| N runs | p08 | Is an island joined across N? | longest N run still joined |
| edges | p09, p10 | Is an island at a sequence edge cut? | bp missed at both edges ³ |
| lowercase | p11 | Is a lowercase island found? | yes: as in uppercase |
| short block | p12 | What is found around a 120-bp block? | bp called around it |
| pieces | all | Is one block split into several? | probes with a split block |

1. Negative: the island ends before the block's last base (−4: on its
   last CpG). In every column only calls that overlap a planted block count.
2. A 600-bp block whose windows have O/E at most exactly 0.60: `> 0.6`
   calls only its edge (197 bp), `≥ 0.6` all of it (600 bp).
3. Of two 300-bp blocks, 600 bp in all.

### Expected result by definition

Not a tool: the answer the definitions themselves give, computed by the
audit from each probe's sequence as the union of the 200-bp windows that
meet the criteria. A tool that applies these criteria to 200-bp windows
should report the same.

| definition | ends | equality | length | gaps | N runs | edges | lowercase | short block | pieces |
|---|---|---|---|---|---|---|---|---|---|
| GGF (GC ≥ 50%, O/E > 0.6) | +155 | 197 | 150 | 300 | 100 | 0 | yes | 428 | 0 |
| Takai–Jones (GC ≥ 55%, O/E ≥ 0.65) | +132 | 0 | 150 | 150 | 100 | 0 | yes | 366 | 0 |

### Results

The tools grouped by the method they apply, in the order of
`reports/tools.md` (cpgisle first in each group); a tool appears once per
setting it was run with, its defaults unless a setting is named.

| method | tool | setting | ends | equality | length | gaps | N runs | edges | lowercase | short block | pieces |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GGF | cpgisle | `ggf` | +155 | 197 | 150 | 300 | 100 | 0 | yes | 428 | 0 |
|  | CpGIScan | 200/50/0.6 | +156 | 404 | 150 | 100 | 10 | 0 | yes | 429 | 4 |
|  | marceelrf/cpg | `gardiner` | +636 | 599 | 150 | 300 | 100 | 0 | yes | 458 | 6 |
|  | EMBOSS | newcpgreport | +29 | 0 | 150 | 50 | 10 | 101 | yes | 0 | 0 |
|  | EMBOSS | newcpgreport, window 200 | +64 | 424 | 150 | 150 | 10 | 201 | yes | 260 | 0 |
| Takai–Jones | cpgisle | `takai-jones` | +132 | 0 | 499 | 300 | 100 | 600 | yes | 0 | 0 |
|  | CpGIScan | 500/55/0.65 (defaults) | −101 | 0 | 199 ¹ | 300 | 100 | 0 | yes | 0 | 1 |
|  | marceelrf/cpg | `--criteria takai` | −102 | 0 | 199 ¹ | 150 | 10 | 0 | yes | 0 | 3 |
| UCSC running score | cpgisle | `ucsc` | −4 | 0 | 201 | 300 | 100 | 6 | yes | 0 | 0 |
|  | UCSC `cpg_lh` |  | −4 | 0 | 201 | 300 | 100 | 6 | yes | 0 | 0 |
| CpGcluster | cpgisle | `cpgcluster` | −4 | 0 | 150 | none | none | 6 | yes | 115 | 2 |
|  | CpGcluster.pl |  | −4 | 0 | 150 | none | none | 6 | yes | 115 | 2 |
| HMM | cpgisle | `hmm` | −2 | 0 | 150 | 50 | 1000 | 0 | yes | 118 | 0 |
|  | CPGIFinder | input split at N runs | −4 | 0 | 150 | 50 | none | 0 | yes | 115 | 0 |
| own method | marceelrf/cpg | running sum | none | 0 | none | none | none | 301 | no island | 0 | 0 |
|  | EMBOSS | newcpgseek | −4 | 118 | 150 | 300 | 10, 100 | 301 | yes | 115 | 2 |
|  | CpGProD |  | +371 | 600 | 150 | 300 | 100 | 0 | yes | 0 | 0 |

"none": never (no island, or never joined); "10, 100": joined across 10
and 100 N but not 1. CPGIFinder with its defaults fails on p08 and p11
(N and lowercase bases).

1. Not every longer block: also 201, 499, 500 and 501 bp, but not 200.

### Each test

In the order of the table: the probe, what the definitions lead one to
expect, and what the tools did.

- **ends.** One 300-bp strong block. A running score or a CpG cluster
  starts and ends on a CpG; a window union reaches into the background,
  since every 200-bp window that includes enough of the block passes
  (GGF definition: about 150 bp at each end). That is what happens: the
  UCSC running score (`cpg_lh`, cpgisle `ucsc`), CpGcluster and EMBOSS
  newcpgseek end within 5 bp of the block, cpgisle `ggf` exactly where
  the GGF definition ends. Three tools go further: CpGIScan 1 bp
  (`cpgiscan-end-plus-one`), marceelrf/cpg 636 bp after the block while
  the whole region stays at GC ≥ 50% (`marceelrf-extension`), CpGProD
  350–370 bp on both sides (its 500-bp windows). CpGIScan with its
  defaults and marceelrf/cpg with `--criteria takai` report one 500-bp
  island that starts about 300 bp before the block and stops about 100 bp
  before its end, so they leave out a third of the block (cpgisle
  `takai-jones` reaches past both ends, as the Takai–Jones windows do).
- **equality.** Four 600-bp blocks whose windows sit exactly on a
  threshold: GC exactly 50%, O/E at most exactly 0.60, O/E at most exactly
  0.65, GC exactly 55%. The GGF definition (GC ≥ 50%, O/E > 0.6) admits
  the first block and rejects the second except at its edge (197 bp);
  cpgisle `ggf` calls exactly that. marceelrf/cpg, which documents `≥`,
  calls nearly all of the O/E 0.60 block (599 bp); CpGIScan calls 404 bp
  of it, matching neither `>` (197) nor `≥` (600). cpgisle `takai-jones`
  is not a window union: it calls 582 of the 600 bp of the GC 55% block
  (the Takai–Jones window union: 600). Of the O/E 0.65 and GC 55% blocks,
  which the Takai–Jones thresholds (`≥`) admit whole, CpGIScan with its
  defaults calls 438 and 505 bp, marceelrf/cpg with `--criteria takai`
  441 and 501 bp.
- **length.** Strong blocks of 150 to 501 bp. The UCSC method requires
  more than 200 bp: `cpg_lh` and cpgisle `ucsc` report 201 bp and longer.
  The window methods report even the 150-bp block, since the 200-bp
  windows around it pass. cpgisle `takai-jones` reports the 499-bp block,
  which with its flanks reaches 500 bp. CpGIScan with its defaults and
  marceelrf/cpg with `--criteria takai` report a 500–560-bp island around
  the 199- and 201-bp blocks, reaching into the background, but none
  around the 150- and 200-bp blocks.
- **gaps.** Two 300-bp blocks 50 to 300 bp apart. The qualifying windows
  of the two blocks overlap even at 300 bp, so the GGF definition, cpgisle
  `ggf` and marceelrf/cpg join them at every gap. CpGIScan joins them up
  to 100 bp, EMBOSS up to 50 bp (default 100-bp window) or 150 bp (200-bp
  window), cpgisle `hmm` and CPGIFinder up to 50 bp. CpGcluster keeps the
  two blocks apart at every gap. With the Takai–Jones thresholds the
  window union joins them up to 150 bp, as does marceelrf/cpg with
  `--criteria takai`; cpgisle `takai-jones` and CpGIScan with its
  defaults join them at every gap.
- **N runs.** Two 300-bp blocks joined by 1 to 1 000 N. Most tools join
  them across up to 100 N; marceelrf/cpg with `--criteria takai` only up
  to 10 N, and cpgisle `hmm` even 1 000 N (one island 1994–3598). With a
  200-bp window EMBOSS cpgplot joins up to 100 N and newcpgreport up to
  10, although the two programs should agree
  (`emboss-cpgplot-nrun`).
- **edges.** A 300-bp block at the start and at the end of the sequence.
  The GGF-type window tools miss nothing there, nor do CpGIScan and
  marceelrf/cpg with the Takai–Jones thresholds. EMBOSS misses about 50 bp
  at each edge with its defaults and about 100 bp with a 200-bp window
  (`emboss-sequence-edges`); EMBOSS newcpgseek misses the island at the
  end entirely, and the marceelrf/cpg running sum the one at the start.
  cpgisle `takai-jones` reports no island at either edge: with a flank on
  one side only, the region stays under 500 bp.
- **lowercase.** The block of the first probe in lowercase, as in a
  soft-masked genome. Every tool calls it as it calls the uppercase block
  (cpgisle with `--mask none`), except CPGIFinder with its defaults, which
  fails on lowercase bases (`cpgifinder-n-lowercase`).
- **short block.** A strong block of only 120 bp, so every qualifying
  window passes only because of it. The GGF-type window tools report
  about 430 bp around it; the methods with a length limit (`ucsc`,
  Takai–Jones, EMBOSS defaults, CpGProD) report nothing; CpGcluster
  reports the 115-bp cluster.
- **pieces.** Across all 25 probes, whether one block is called as more
  than one island. The definitions never split a block. CpGIScan splits
  one on 4 probes and marceelrf/cpg on 6, into adjacent islands
  (`cpgiscan-split`); with the Takai–Jones thresholds on 1 and 3. CpGcluster splits the two threshold blocks whose
  CpGs are unevenly spaced into clusters, as its method defines.

The values for every tool and setting: `results/probes/summary_short.md`
(this table) and `results/probes/summary.md` (more detail, such as both
ends of each island and every threshold block), made by
`scripts/probe_summary.py` from the calls of every tool on every probe
(`results/probes/calls.tsv`).

In short: most differences come from where each tool puts island ends and
how it treats thresholds, gaps, N runs and sequence edges.

## Not run

Tools left out of this comparison, with the reason.

- **makeCGI**: excluded on 2026-12-12 (only version 1.0, 2008, can still
  be downloaded, from the Internet Archive) and again on 2026-12-19 after a
  trial: it runs on current R only with changes of ours (`reports/tools.md`,
  "Checked, not compared").
- **Web tools** (CpG Island Searcher, MethPrimer, gCluster, the CpGProD web
  form; not tested): installable tools only (decision 2026-12-10; reasons
  and the status of each on 2026-12-19 in `reports/tools.md`, "Checked, not
  compared").

## Setup and reproduction

Date: 2026-12-10. Branch `analysis/setup`. cpgisle 0.5.0 (rerun
2026-12-25); the other tools as pinned in `config/tools.yaml`: UCSC `cpg_lh`
SHA-256 `fb68bfca…`, CpGIScan 1.0, marceelrf/cpg 0.3.1, EMBOSS 6.6.0.0,
CpGcluster.pl 2.0; added 2026-12-12 and kept 2026-12-13: CpGProD (2001
Linux binary) and CPGIFinder (commit `8ea67de`). Machine: Intel Core Ultra 7
255H, 16 logical cores, 30 GB RAM, Linux 6.17. No timings in this report.

Inputs: UCSC `goldenPath/hg38/chromosomes/chr21.fa.gz` (downloaded
2026-12-10; URL, date and SHA-256 in `data/hg38/chr21.fa.gz.meta`),
uppercased, so soft-masking plays no role; 25 synthetic probes from
`scripts/make_probes.py` (seed 1). Runs and the criteria each tool states for
its islands: `config/runs.yaml` (every tool with its documented
defaults, and with thresholds matched to the published method; 22 runs
since 2026-12-12).

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 diff probes
scripts/check_defects.sh                          # minimal inputs, docs/DEFECTS.md
```

## Open for cpgisle

`cpgcluster-median` (docs/DEFECTS.md): CpGcluster.pl and cpgisle use
different conventions for the median of an even number of distances. Not a
cpgisle bug by its own specification; a decision for the cpgisle session.

## Version checks

Kept in this report for the record; the website leaves this section out.

First run with cpgisle 0.3.1 (2026-12-10 to 2026-12-17). The rerun with
cpgisle 0.3.2 on 2026-12-18 (branch `analysis/cpgisle-0.3.2`) left every
table of this report unchanged, and so did the rerun with cpgisle 0.5.0 on
2026-12-25 (branch `analysis/cpgisle-0.5.0`). cpgisle 0.5.1, pinned since the
same day, gives the same islands in every run
(`results/validation/outputs_0.5.0_0.5.1.tsv`), so nothing was rerun.
