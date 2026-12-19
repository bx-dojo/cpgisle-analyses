# Differences among the installable tools: hg38 chr21 and synthetic probes

Date: 2026-12-10. Branch `analysis/setup`. Tools as pinned in
`config/tools.yaml` (cpgisle 0.3.2, rerun 2026-12-18; UCSC `cpg_lh` SHA-256 `fb68bfca…`,
CpGIScan 1.0, marceelrf/cpg 0.3.1, EMBOSS 6.6.0.0, CpGcluster.pl 2.0;
added 2026-12-12 and kept 2026-12-13: CpGProD (2001 Linux binary) and CPGIFinder
(commit `8ea67de`)). makeCGI is excluded (see "Not run"). Machine: Intel Core Ultra 7
255H, 16 logical cores, 30 GB RAM, Linux 6.17. No timings in this report.

## Reproduce

```bash
export PATH=$PWD/work/envs/workflow/bin:$PATH     # envs/workflow.yaml
snakemake -s workflow/Snakefile --use-conda --cores 16 diff probes
scripts/check_defects.sh                          # minimal inputs, docs/DEFECTS.md
```

Inputs: UCSC `goldenPath/hg38/chromosomes/chr21.fa.gz` (downloaded
2026-12-10; URL, date and SHA-256 in `data/hg38/chr21.fa.gz.meta`),
uppercased, so soft-masking plays no role; 25 synthetic probes from
`scripts/make_probes.py` (seed 1). Runs and the criteria each tool states for
its islands: `config/runs.yaml` (every tool with its documented
defaults, and with thresholds matched to the published method; 22 runs
since 2026-12-12).

## Method of the audit

`scripts/audit_islands.py` reads each tool's islands (normalised to 0-based
half-open by `scripts/normalize_output.py`) and recomputes every island from
the sequence, independently of all tools: length, C, G, CpG, GC = (C+G)/L,
O/E = CpG·L/(C·G) (Gardiner-Garden & Frommer). It reports:

- whether each island, **as a whole**, meets the criteria the tool states
  (exact rational comparisons);
- whether the values the tool **prints** (GC, O/E, CpG count, length) match
  the recomputed values for the interval it reports (allowing rounding or
  truncation to the printed digits);
- the union of all 200-bp windows (step 1) that pass the GGF criteria
  (GC ≥ 50%, O/E > 0.6) and the Takai–Jones thresholds (GC ≥ 55%,
  O/E ≥ 0.65), how much of each union a run covers, and how much of a run
  lies inside it;
- pairwise bp Jaccard between all runs.

## chr21 (46.7 Mb)

Table: `results/diff/hg38_chr21/summary.md` (generated; columns explained
there and above). Main rows:

| run | islands | bp | ends with CG | GGF windows covered | bp inside GGF windows | printed GC wrong |
|---|---:|---:|---:|---:|---:|---:|
| cpg_lh | 754 | 582 323 | 1.000 | 0.233 | 0.944 | 0/754 |
| cpgisle `ucsc` | 754 | 582 323 | 1.000 | 0.233 | 0.944 | 0/754 |
| cpgisle `ggf` | 5 886 | 2 358 467 | 0.027 | 1.000 | 1.000 | 0/5886 |
| CpGIScan 200/50/0.6 | 6 847 | 1 816 706 | 0.041 | 0.765 | 0.993 | 0/6847 |
| marceelrf/cpg `gardiner` | 6 907 | 2 524 693 | 0.073 | 0.851 | 0.795 | 0/6907 |
| EMBOSS newcpgreport, window 200 | 2 022 | 823 073 | 0.044 | 0.348 | 0.997 | 1083/2022 |
| marceelrf/cpg `gardiner --algorithm runningsum` | 1 177 | 881 372 | 0.000 | 0.260 | 0.695 | 0/1177 |
| CpGcluster.pl | 3 056 | 737 409 | 1.000 | 0.292 | 0.933 | 0/3056 |
| cpgisle `cpgcluster` | 3 056 | 737 409 | 1.000 | 0.292 | 0.933 | 0/3056 |
| CpGProD (defaults) | 1 256 | 1 362 303 | 0.029 | 0.458 | 0.793 | 0/1256 ¹ |
| CPGIFinder (defaults) | failed (`KeyError: 'N'`) | | | | | |
| CPGIFinder, input split at N runs | 1 444 | 935 386 | 0.519 | 0.264 | 0.665 | n/a |

¹ Over A, C, G and T, as CpGProD documents (`basis: acgt` in `config/runs.yaml`).

Reading:

1. **Same method, same result.** cpgisle `ucsc` = `cpg_lh` and cpgisle
   `cpgcluster` = CpGcluster.pl on chr21 (bp Jaccard 1.000; identical
   coordinates, as in the cpgisle validation). cpgisle `ggf` is exactly the
   union of the qualifying GGF windows computed by the independent audit
   (covers 1.000, inside 1.000).
2. **The GGF-threshold tools disagree on what a GGF island is.** With the
   same thresholds, CpGIScan covers 76.5% of the qualifying window bases,
   marceelrf/cpg 85.1% (while 20.5% of its bases lie outside every
   qualifying window), EMBOSS (window 200) 34.8%. Pairwise bp Jaccard with
   cpgisle `ggf`: CpGIScan 0.761, marceelrf/cpg 0.698.
3. **Whole-island criteria.** Under the GGF definition a criterion holds for
   each 200-bp window, not for the united region: 3 457 of 5 886 cpgisle
   `ggf` islands fail GC ≥ 50% or O/E > 0.6 as a whole (by design;
   `--reevaluate` trims them, 5 296 islands, none failing). EMBOSS islands
   fail its own documented criteria as a whole in 151 / 2 022 cases (window
   200): the criteria apply to averages over 10 windows. CpGIScan and
   marceelrf/cpg islands all pass as a whole: they extend or cut regions to
   keep the whole island within the thresholds.
4. **Printed values.** EMBOSS newcpgreport prints Sum C+G, Percent CG and
   ObsExp without the island's first base (defect `emboss-first-base`);
   all other tools print values consistent with their coordinates.
5. **EMBOSS defaults are not GGF.** `newcpgreport` and `cpgplot` default to
   100-bp windows (GGF: 200); with defaults they report 1 180 islands, with
   200-bp windows 2 022. `cpgreport` and `newcpgseek` report running-score
   segments without length or composition filters: 296 357 and 47 293
   segments (median length 2 and 16 bp).
6. **marceelrf/cpg running sum is not the UCSC procedure** (bp Jaccard with
   `cpg_lh` 0.249, no island ends with a CpG; defect `marceelrf-runningsum`).
7. **CpGProD follows its documented method with inclusive thresholds.**
   Its page says GC "above 0.5", o/e "greater than 0.6", islands "longer
   than 500"; GC ≥ 0.5, o/e ≥ 0.6 and length ≥ 500 reproduce 1 253 of its
   1 256 chr21 islands exactly (the documented reading: 565;
   `results/cpgprod/hg38_chr21_definition.tsv`, defect `cpgprod-thresholds`).
   Its 500-bp windows give long islands (median 770 bp); 793 islands fail
   the criteria as a whole (they apply to window averages).
8. **CPGIFinder cannot read a genome assembly**: it stops at the first N or
   lowercase base and reads one record per file, exiting 0 on more
   (`cpgifinder-n-lowercase`, `cpgifinder-multi-record`). Split at N runs,
   it is the run closest to cpgisle `hmm` (bp Jaccard 0.674; with `cpg_lh`
   0.413), with its own transition parameters, not Durbin's table
   (`docs/TOOLS.md`); every island starts with C and ends with G. Its time
   and memory grow linearly (31.5 s and 155 MB per Mb on 1 and 4 Mb of
   chr21); timings of all tools follow in a separate benchmark.

## Synthetic probes

Table: `results/probes/calls.tsv` (each probe, the four reference window
unions `ref.*`, and the calls of all 19 runs, 0-based half-open). Islands
are planted at 2 000 (most probes) in background with 40% GC and O/E ≈ 0.25.

| behaviour | probes | observation |
|---|---|---|
| Island ends | all | `cpg_lh`, cpgisle `ucsc`, `cpgcluster`, CpGcluster.pl, EMBOSS `newcpgseek` end islands on the planted CpGs; GGF-type window tools extend up to about 150 bp into background (by definition: any 200-bp window that includes enough of the island passes). |
| One base too many | 19 of 25 | CpGIScan ends one base after the qualifying windows (`cpgiscan-end-plus-one`). |
| Touching pieces | CpGIScan: p04, p05, p06_len199, p07_gap150, p07_gap300, p08_nrun100; marceelrf/cpg `gardiner`: p02–p05, p06_len500, p07_gap150 | Both split one qualifying region into touching islands, and CpGIScan drops part of it (`cpgiscan-split`). |
| Extension by dilution | p01, p06, p07, p09, p11 | marceelrf/cpg `gardiner` extends islands up to 1.5 kb into background while the whole region stays at GC ≥ 50% (`marceelrf-extension`). |
| Thresholds at equality | p02 (GC exactly 50%), p03 (O/E exactly 0.60), p04 (O/E exactly 0.65), p05 (GC exactly 55%) | p03: cpgisle `ggf` reports only the windows above 0.6 at the block edge, as `>` requires; marceelrf/cpg (documented `≥`) reports the block, CpGIScan reports two pieces matching neither `>` nor `≥`. |
| Length threshold | p06_len150 … len501 | `cpg_lh` and cpgisle `ucsc` require > 200 bp (no island for 199 and 200, island for 201); window tools report the 150-bp block too, since 200-bp windows around it pass. |
| Merging across gaps | p07_gap50 … gap300 | GGF-type window tools merge two islands 300 bp apart (the qualifying windows overlap); EMBOSS with its default 100-bp window keeps islands 99 bp apart separate, with a 200-bp window it merges them up to a 150-bp gap. |
| N runs | p08_nrun1 … nrun1000 | EMBOSS cpgplot and newcpgreport disagree at N runs (`emboss-cpgplot-nrun`); cpgisle `hmm` bridges a 1 000-N run (one island 1994–3598). |
| Sequence edges | p09, p10 | EMBOSS loses about 100 bp of an island at a sequence edge (`emboss-sequence-edges`); `cpg_lh` and CpGIScan do not. |
| Lowercase | p11 | Every tool that reports the island in uppercase also reports it in lowercase (cpgisle run with `--mask none`). |
| Isolated strong 120-bp block | p12 | GGF-type window tools report about 430 bp; length-filtered methods (`ucsc`, Takai–Jones, EMBOSS defaults) report nothing; CpGcluster reports the 115-bp cluster. |

## Not run

- **makeCGI**: excluded on 2026-12-12 (only version 1.0, 2008, can still
  be downloaded, from the Internet Archive) and again on 2026-12-19 after a
  trial: it runs on current R only with changes of ours (`reports/tools.md`,
  "Checked, not compared").
- **Web tools** (CpG Island Searcher, MethPrimer, gCluster, the CpGProD web
  form; not tested): installable tools only (decision 2026-12-10; reasons
  and the status of each on 2026-12-19 in `reports/tools.md`, "Checked, not
  compared").

## Open for cpgisle

`cpgcluster-median` (docs/DEFECTS.md): CpGcluster.pl and cpgisle use
different conventions for the median of an even number of distances. Not a
cpgisle bug by its own specification; a decision for the cpgisle session.

## Version checks

Kept in this report for the record; the website leaves this section out.

First run with cpgisle 0.3.1 (2026-12-10 to 2026-12-17). The rerun with
cpgisle 0.3.2 on 2026-12-18 (branch `analysis/cpgisle-0.3.2`) left every
table of this report unchanged.
