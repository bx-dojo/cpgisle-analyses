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
| islands | How many islands does a run call? | number of islands |
| bp | How much sequence does a run call? | number of bases in its islands |
| ends CG | Do the islands end on a CpG? | fraction of islands that end with CG |
| fail whole | Does each island meet its tool's criteria as a whole? | islands that fail ¹ |
| covered | How much of the qualifying sequence does a run find? | fraction of the GGF region called ² |
| inside | How much of a run is qualifying sequence? | fraction of its bases in the GGF region ² |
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
audit above. Full table, with every run and the Jaccard index of every
pair: `results/diff/hg38_chr21/summary.md`.

| run | islands | bp | ends CG | fail whole | covered | inside | GC wrong |
|---|---:|---:|---:|---:|---:|---:|---:|
| cpg_lh | 754 | 582 323 | 1.000 | 0 | 0.233 | 0.944 | 0/754 |
| cpgisle `ucsc` | 754 | 582 323 | 1.000 | 0 | 0.233 | 0.944 | 0/754 |
| cpgisle `ggf` | 5 886 | 2 358 467 | 0.027 | 3 457 | 1.000 | 1.000 | 0/5886 |
| CpGIScan 200/50/0.6 | 6 847 | 1 816 706 | 0.041 | 0 | 0.765 | 0.993 | 0/6847 |
| marceelrf/cpg `gardiner` | 6 907 | 2 524 693 | 0.073 | 0 | 0.851 | 0.795 | 0/6907 |
| EMBOSS newcpgreport, window 200 | 2 022 | 823 073 | 0.044 | 151 | 0.348 | 0.997 | 1083/2022 |
| marceelrf/cpg running sum ¹ | 1 177 | 881 372 | 0.000 | 0 | 0.260 | 0.695 | 0/1177 |
| CpGcluster.pl | 3 056 | 737 409 | 1.000 | 0 | 0.292 | 0.933 | 0/3056 |
| cpgisle `cpgcluster` | 3 056 | 737 409 | 1.000 | 0 | 0.292 | 0.933 | 0/3056 |
| CpGProD (defaults) | 1 256 | 1 362 303 | 0.029 | 793 | 0.458 | 0.793 | 0/1256 ² |
| CPGIFinder (defaults) | failed ³ | | | | | | |
| CPGIFinder, input split at N runs | 1 444 | 935 386 | 0.519 | 0 | 0.264 | 0.665 | n/a |

1. `gardiner --algorithm runningsum`.
2. Over A, C, G and T, as CpGProD documents (`basis: acgt` in
   `config/runs.yaml`).
3. `KeyError: 'N'` (`cpgifinder-n-lowercase` in `docs/DEFECTS.md`).

### What the table shows

Each finding names the rows and columns to look at, what their values
mean, and what follows from them. Two of the columns say most:
**covered** and **inside** together tell how close a run is to the GGF
definition (both 1.000: the run is exactly the GGF region; covered low:
the run misses qualifying sequence; inside low: the run calls sequence
that does not qualify). Equal numbers can still come from different
islands, so pairs of runs are also compared base by base with the bp
Jaccard index (1.000: the same bases; 0: no base in common), which is in
the full table, not in this one.

1. **Same method, same result.**
   - Rows: `cpg_lh` and cpgisle `ucsc`; CpGcluster.pl and cpgisle
     `cpgcluster`. Columns: all.
   - The two rows of each pair are identical, and their bp Jaccard is
     1.000: the same islands, base for base.
   - Row cpgisle `ggf`: covered 1.000 and inside 1.000, so its islands are
     exactly the GGF region, as the method defines it.
   - So cpgisle reproduces the original tools and the published
     definition.
2. **Tools with the same GGF thresholds find different islands.**
   - Rows: CpGIScan 200/50/0.6, marceelrf/cpg `gardiner`, EMBOSS window
     200; all apply GC ≥ 50% and O/E > 0.6 to 200 bp. Columns: covered,
     inside.
   - CpGIScan: inside 0.993, so nearly all it calls qualifies, but covered
     0.765, so it misses about a quarter of the GGF region.
   - marceelrf/cpg: covered 0.851, but inside 0.795, so 20.5% of its bases
     lie outside every qualifying window.
   - EMBOSS: inside 0.997 but covered 0.348: it finds about a third.
   - Against cpgisle `ggf` the bp Jaccard is 0.761 (CpGIScan), 0.698
     (marceelrf/cpg) and 0.347 (EMBOSS). So the same thresholds give
     different islands, depending on each tool's search procedure.
3. **Islands that fail the criteria as a whole.**
   - Column: fail whole. Rows: cpgisle `ggf` (3 457 of 5 886), EMBOSS
     (151 of 2 022), CpGProD (793 of 1 256); every other row 0.
   - Under the GGF definition the criteria hold for each 200-bp window,
     not for the joined region, so a union of qualifying windows can fail
     as a whole. This is by design; `ggf --reevaluate` trims the ends
     until the whole island passes (5 296 islands, none failing; full
     table).
   - EMBOSS applies its criteria to averages over 10 windows, and CpGProD
     to averages over its 500-bp windows, with the same effect.
   - CpGIScan and marceelrf/cpg extend or cut regions to keep the whole
     island within the thresholds: 0.
4. **Wrong printed values.**
   - Column: GC wrong. Row: EMBOSS, 1 083 of 2 022; every other tool 0.
   - EMBOSS newcpgreport prints Sum C+G, Percent CG and ObsExp without
     the island's first base (defect `emboss-first-base`).
5. **A running sum that is not the UCSC procedure.**
   - Rows: `cpg_lh` and marceelrf/cpg running sum. Column: ends CG.
   - `cpg_lh` ends every island on a CpG (1.000). The marceelrf/cpg
     running sum, which its issue #2 calls the "Tablebrowser strategy",
     ends none on a CpG (0.000), and its bp Jaccard with `cpg_lh` is
     0.249.
   - So it is a different procedure (defect `marceelrf-runningsum`).
6. **CPGIFinder needs its input prepared.**
   - Rows: CPGIFinder (defaults), which failed, and CPGIFinder split at N
     runs.
   - It stops at the first N or lowercase base, and reads one record per
     file, exiting 0 on more (`cpgifinder-n-lowercase`,
     `cpgifinder-multi-record`); on the pieces between N runs it works.
   - Split, it is the run closest to cpgisle `hmm` (bp Jaccard 0.674;
     with `cpg_lh` 0.413), with its own transition parameters, not
     Durbin's table (`docs/TOOLS.md`). Every island starts with C and ends
     with G, but only half end with the pair CG (ends CG 0.519).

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
- **CPGIFinder time and memory** grow linearly with the input (31.5 s and
  155 MB per Mb on 1 and 4 Mb of chr21); the timings of all tools are in
  `reports/bench-hg38.md`.

In short: the reimplementations match their originals exactly, while the
tools that apply the same GGF thresholds report quite different islands.

## Synthetic probes

Small sequences built to test one behaviour each: islands planted at 2 000
(most probes) in background with 40% GC and O/E ≈ 0.25. All calls:
`results/probes/calls.tsv` (each probe, the four reference window unions
`ref.*`, and the calls of all 19 runs, 0-based half-open).

| behaviour | probes | observation |
|---|---|---|
| Island ends | all | window tools extend into background ¹ |
| One base too many | 19 of 25 | CpGIScan ends 1 bp late (`cpgiscan-end-plus-one`) |
| Touching pieces | 12 ² | CpGIScan and marceelrf/cpg split one region (`cpgiscan-split`) |
| Extension by dilution | p01, p06, p07, p09, p11 | marceelrf/cpg extends up to 1.5 kb (`marceelrf-extension`) ³ |
| Thresholds at equality | p02–p05 ⁴ | the tools disagree at the exact threshold ⁵ |
| Length threshold | p06_len150 … len501 | `ucsc` needs > 200 bp; window tools report 150 bp ⁶ |
| Merging across gaps | p07_gap50 … gap300 | window tools merge islands 300 bp apart ⁷ |
| N runs | p08_nrun1 … nrun1000 | EMBOSS programs disagree (`emboss-cpgplot-nrun`) ⁸ |
| Sequence edges | p09, p10 | EMBOSS loses about 100 bp (`emboss-sequence-edges`) ⁹ |
| Lowercase | p11 | same islands as in uppercase ¹⁰ |
| Isolated strong 120-bp block | p12 | from no island to 430 bp ¹¹ |

1. `cpg_lh`, cpgisle `ucsc`, `cpgcluster`, CpGcluster.pl and EMBOSS
   `newcpgseek` end islands on the planted CpGs; GGF-type window tools
   extend up to about 150 bp into background (by definition: any 200-bp
   window that includes enough of the island passes).
2. CpGIScan: p04, p05, p06_len199, p07_gap150, p07_gap300, p08_nrun100;
   marceelrf/cpg `gardiner`: p02–p05, p06_len500, p07_gap150. Both split
   one qualifying region into touching islands, and CpGIScan drops part of
   it.
3. marceelrf/cpg `gardiner` extends islands into background while the
   whole region stays at GC ≥ 50%.
4. p02 GC exactly 50%, p03 O/E exactly 0.60, p04 O/E exactly 0.65, p05 GC
   exactly 55%.
5. p03: cpgisle `ggf` reports only the windows above 0.6 at the block edge,
   as `>` requires; marceelrf/cpg (documented `≥`) reports the block;
   CpGIScan reports two pieces matching neither `>` nor `≥`.
6. `cpg_lh` and cpgisle `ucsc` report no island for 199 and 200 bp and one
   for 201 bp; window tools report the 150-bp block too, since 200-bp
   windows around it pass.
7. The qualifying windows overlap. EMBOSS with its default 100-bp window
   keeps islands 99 bp apart separate; with a 200-bp window it merges them
   up to a 150-bp gap.
8. EMBOSS `cpgplot` and `newcpgreport` disagree at N runs; cpgisle `hmm`
   bridges a 1 000-N run (one island 1994–3598).
9. At a sequence start or end; `cpg_lh` and CpGIScan do not.
10. Every tool that reports the island in uppercase also reports it in
    lowercase (cpgisle run with `--mask none`).
11. GGF-type window tools report about 430 bp; length-filtered methods
    (`ucsc`, Takai–Jones, EMBOSS defaults) report nothing; CpGcluster
    reports the 115-bp cluster.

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

Date: 2026-12-10. Branch `analysis/setup`. Tools as pinned in
`config/tools.yaml`: cpgisle 0.3.2 (rerun 2026-12-18), UCSC `cpg_lh`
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
table of this report unchanged.
