# Handoff: the analyses, moved from cpgisle-manuscript

Written 2026-12-18, updated 2026-12-29. Until 2026-12-18 the analyses lived in the private
repository bx-dojo/cpgisle-manuscript and were exported here by a script. On
2026-12-18 the user moved them: this repository is now where analyses are
run and summarized, and `../cpgisle-manuscript` is kept for writing the
paper. The history before the move is in that repository (private); this
repository started from an export of its state.

## State of the analyses

All analyses agreed so far are done, reviewed by the user and merged.
On 2026-12-18 all of them except `bench` were rerun with cpgisle 0.3.2
(branch `analysis/cpgisle-0.3.2`, reviewed by the user and merged into
`main` on 2026-12-18), and `bench` on 2026-12-20; only the `cpgcluster`
results on assemblies with N runs changed (see open point 1). From
2026-12-19 to 2026-12-21 no result changed except the benchmark (reruns on
2026-12-20 and, for CPGIFinder on chr21, on 2026-12-21; see Decisions); the
pages and documents did (all merged into `main` and pushed, last merge
`64a67be` on 2026-12-21, site rebuilt):
- tools page (`reports/tools.md`): tables of the methods per tool and of
  the tools not compared, the four rules for inclusion with a reason per
  tool, and the input and output formats of each tool (tested by
  `scripts/format_probe.py`, `results/formats/inputs.tsv`);
- makeCGI tried on hg38 chr21 and the probes and not included (merge
  `8bae9c6`, reverted by `d562a68`);
- a new defect, `ucsc-iupac-shift` (20 entries, `scripts/check_defects.sh`
  gives `same` for all 20);
- every report: comparisons between cpgisle versions moved into a final
  "Version checks" section, which the website leaves out;
- validation page: the reasons for the datasets, and results in one
  section per method, each with a compact table, notes and the reasons for
  the differences per tool; what the planted islands of the simulated
  genomes are;
- website menu: short names (see Decisions);
- every report reorganised for readers (layout of the reports, see
  Decisions);
- Tool differences page: the measures of the audit in a table with short
  names, one row per column of the chr21 table and in its order (section
  "Every tool on human chr21", formerly "chr21 (46.7 Mb)"), which gained
  the "fail whole" column (from `results/diff/hg38_chr21/summary.md`);
- Tool differences page: the findings under the table go one item per
  measure, in the table's order, with "Other checks" for results outside
  the table (2026-12-20);
- Tool differences page, synthetic probes: a table of the tests (with the
  value each column of the results table shows), a results table with one
  row per tool and one short value per cell (no wrapping), and one
  paragraph per test. The values come from the new
  `scripts/probe_summary.py` (rule `probe_summary`, part of the `probes`
  target): `results/probes/summary_short.md` (the page table) and
  `results/probes/summary.md` (more detail), from the existing calls, no
  tool rerun. Tried first and dropped the same day: a matrix of raw
  values with several numbers per cell, then a summary without a results
  table (2026-12-20);
- Tool differences page: both tables grouped by method (columns method,
  tool, setting; the methods in the order of `reports/tools.md`, cpgisle
  first in each group; user decision 2026-12-20), cpgisle `hmm` added to
  the chr21 table, and the probe definitions in their own table ("What
  the definitions give"), not among the tools;
- website: numbers with space-separated digit groups (`582 323`) are kept
  on one line (narrow no-break space, `keep_numbers_whole` in
  `scripts/site_pages.py`; the reports keep plain spaces), and so are
  ranges of numbers (`1 220.41–1 287.13`: word joiners around the en
  dash, 2026-12-20);
- Mouse and zebrafish page (2026-12-20): new title, "The hg38 comparisons
  repeated on mouse (mm39) and zebrafish (danRer11)"; both tables grouped
  by method, the measures in the Agreement table, the findings in one
  subsection per method; the Takai–Jones runs (CpGIScan defaults,
  marceelrf/cpg `--criteria takai`) added to both tables;
- Tool differences page (2026-12-20): a Takai–Jones group (cpgisle
  `takai-jones`, CpGIScan defaults, marceelrf/cpg `--criteria takai`) in
  the chr21 table and in the probe results table, with the findings and
  test paragraphs updated;
- Speed and memory page (2026-12-20): sections Method, Input and
  Parameters; tables grouped by method, one value per cell (see
  Decisions for the rerun); from 2026-12-21 no `runs` columns, since every
  row has 1 warm-up and 5 timed runs;
- Reference sets page (2026-12-20): title without "Analysis 2"; results
  tables grouped by method (MCC per set, islands against the atlas `all`
  set, zebrafish), which until then existed only in the text; one section
  per reference (see Decisions). Corrected on the way: zebrafish island
  recall of the 200-bp runs on liver 0.537–0.543 (was 0.51–0.54), the
  Takai–Jones runs in zebrafish at most MCC 0.029 (was 0.021, without
  CpGIScan), Bio-CAP CpG density 3.7 to 4.5 times the genome's for all
  samples (was 4 to 5, liver only).

| report | analysis | status |
|---|---|---|
| `reports/validation-hg38.md` | the pinned cpgisle against the UCSC tables and the original tools on hg38 | done 2026-12-16 with 0.3.1, rerun with 0.3.2 on 2026-12-18 (same results); page restructured 2026-12-19 |
| `reports/diff-chr21.md` | all installable tools on hg38 chr21 and 25 synthetic probes, islands audited against each tool's criteria | done 2026-12-10, extended to 2026-12-17; page restructured 2026-12-19 and 2026-12-20 |
| `reports/species-mm39-danRer11.md` | the hg38 comparisons repeated on mm39 and danRer11 | done 2026-12-17; page restructured 2026-12-20 |
| `reports/bench-hg38.md` | speed and memory: hg38 chr21, whole hg38, cpgisle thread scaling | done 2026-12-16; cpgisle (0.3.2) and the 3-run tools rerun 2026-12-20, CPGIFinder 2026-12-21, all with 1 + 5 runs |
| `reports/refsets.md` | every run vs Bio-CAP (hg19, mm9, danRer7) and the Human Methylation Atlas (hg38); runs without a GC criterion on all three Bio-CAP assemblies | done 2026-12-18; page restructured 2026-12-20 |
| `reports/island-measures.md` | per-island quality measures from the sequence alone (brief from the cpgisle session), against Bio-CAP and the atlas; null model from shuffled assemblies; not on the website | done 2026-12-22 (cost on hg38 included), merged 2026-12-22 (`e3231df`); measures implemented in cpgisle 0.4.0, released and checked 2026-12-24 (open point 9); section "Groups without labels" added and merged 2026-12-23 |
| `reports/island-quality.md` | first page for users made from it: all measures, the standard columns included, groups without experiments, shuffled genomes | written 2026-12-23, order of the two pages changed 2026-12-24 (user's idea); merged 2026-12-24 (`5b889e9`), 0.4.0 checked the same day; histograms of six measures added the same day (`analysis/site-histograms`, merged) |
| `reports/island-copy-number.md` | second page for users: the copy number explained with diagrams, its cut-off, limits, evidence | merged as above; histogram of the copy number added with the other histograms |
| `reports/new-species.md` | the copy number cut-offs and the detectors on four more Bio-CAP species (chicken, platypus, lizard, frog), criteria fixed before the run; not on the website | done 2026-12-26, read control 2026-12-27, merged the same day (open point 14) |
| `reports/island-support.md` | consensus of the five detectors (`support`) on merged regions, against each detector and the experiments, eight assemblies, criteria fixed before the run; not on the website | done 2026-12-29, merged the same day (open point 16) |
| `reports/hmm-fit.md` | HMMs fitted to the Bio-CAP regions with cpgisle 0.5.1 `hmm-fit`, out-of-fold per species, a common model and tissue transfer, against the untrained runs, criteria fixed before the run; not on the website | done 2026-12-29 (open point 18) |
| `docs/DEFECTS.md` | 20 entries (defects, differences, open points) with minimal inputs in `tests/defects/` | `scripts/check_defects.sh` gives `same` for all 20 (2026-12-19, with `ucsc-iupac-shift` added) |

Goal 3 of `CLAUDE.md` was decided on 2026-12-18: no further analyses for
now; writing starts once the `cpgcluster` change is released in cpgisle
and the analyses are rerun with it. Both happened on 2026-12-18, and the
rerun is merged, so the evidence for writing is complete. The per-island
quality measures (2026-12-21 and 2026-12-22) were added later, for
cpgisle's own development.

## Decisions by the user (do not re-ask)

- **2026-12-10, setup.** Snakemake with one conda environment per tool.
  cpgisle 0.3.1 as the GitHub release binary checked against `SHA256SUMS`.
  Analysis 1 on hg38, mm39, danRer11; analysis 2 on each reference set's
  native assembly (no liftover). License: MIT for code, CC BY 4.0 for text
  and figures. Timings: hyperfine (1 warm-up and 5 runs, warm cache) on
  chr21 and whole genomes for the fast tools; the slow tools (EMBOSS,
  marceelrf/cpg, CpGcluster.pl) hyperfine on chr21 and one labelled single
  `/usr/bin/time` run per genome; cpgisle at 1 and 16 threads.
- **Repositories.** cpgisle-manuscript stays private; publishable code goes
  into a separate repository, which is this one (created 2026-12-18 as
  private, to be made public later).
- **2026-12-10, scope.** Installable tools first; web-only tools only if
  issues warrant. The user suspected EMBOSS's sliding windows and CpGProD.
- **2026-12-12.** No tools that are only available from the Internet
  Archive: makeCGI excluded (`docs/TOOLS.md` records the install test).
  Revised on 2026-12-19, see below.
- **2026-12-13.** CpGProD and CPGIFinder kept in the comparison; CPGIFinder
  runs on input split at N runs and uppercased (`cpgifinder_split`), and on
  whole genomes piece by piece (`scripts/cpgifinder_genome.py`).
- **2026-12-17, reference sets.** Bio-CAP non-methylated islands (Long et
  al. 2013, eLife; GEO GSE43512) on hg19, mm9 and danRer7, and the Human
  Methylation Atlas unmethylated regions (Loyfer et al. 2023; UCSC hg38
  track `hmaSummaryUnmethylated.bb`) on hg38. Rejected: liftover to the
  newer assemblies; human only. CAP-seq (GSE21442) has no peak calls.
  hg19, mm9 and danRer7 are approved for analysis 2 only. The long
  CPGIFinder runs on whole assemblies were approved.
- **2026-12-18.** Exploratory runs without a GC criterion (cpgisle `ggf`
  and `takai-jones` with `--min-gc 0`, `config/runs_exploratory.yaml`,
  target `refsets_gcfree`) on danRer7, then on hg19 and mm9 as controls;
  kept out of the main tables. Whether they go into the paper is a writing
  decision.
- **2026-12-18, defect reports.** Drafts to the maintainers of the other
  tools were written and are kept unsent (`../cpgisle-manuscript`,
  `docs/defect-reports/`, private). The defects are summarized in the
  manuscript instead, so that users of the affected versions know the
  possible errors; projects without a working bug channel are not
  contacted. Do not propose filing them again unless asked, and never
  write that issues or pull requests were filed unless that happened.
- **2026-12-18, website.** Served from this repository with GitHub Pages
  (bx-dojo.github.io/cpgisle-analyses/), not copied into cpgisle's book.

- **2026-12-18, goal 3.** The evidence is enough to write once the
  `cpgcluster` decision below is in a cpgisle release and the analyses are
  rerun with it (option A). Not chosen for now: CPGIFinder on whole mm39 and
  danRer11, rescoring analysis 2 without repeats, timings outside hg38.
- **2026-12-18, `cpgcluster` threshold.** Keep the interpolated median of
  the CpG distances (not CpGcluster.pl's index rule with its start term);
  leave the distances across N runs out of the percentile, as CpGcluster.pl
  does. A cpgisle change, made in the cpgisle session.
- **2026-12-19, archived tools and the tools page.** A tool available only
  from the Internet Archive, or no longer maintained, can be compared if
  its setup can be documented (narrowed the same day: it must also run as
  distributed, see the next two bullets). `reports/tools.md` gets a table of the
  methods each tool supports (linked to the method descriptions) and a
  table of the tools checked but not compared (rechecked 2026-12-19).
  makeCGI: a feasibility trial on hg38 chr21 and the 25 synthetic probes
  (setup, settings, run time); whether to run it on the reference-set
  assemblies is decided afterwards. Its settings may be taken from the
  example scripts in the archived test tarballs (`test-celegans.tgz`,
  `test-ecoli.tgz`), as usage documentation; the package's R and C source
  stays unread.
- **2026-12-19, makeCGI not included.** After the trial (run on hg38
  chr21 and the probes, briefly merged and pushed as `8bae9c6`, then
  reverted) the user decided against it: a tool that runs on current
  software only with changes of ours (here a substitute for an R routine
  removed in R 3.0.0) is one most users could not run. The analyses do
  not aim to rebuild tools that are no longer maintained. Facts of the
  trial: `docs/TOOLS.md`. Do not propose shims or patches to make another
  tool run.
- **2026-12-19, rules for inclusion on the website.** The tools page
  (`reports/tools.md`, "Checked, not compared", reviewed and merged by the
  user) states why tools are not compared, by four rules: a tool (1) can
  be obtained, from a working site, a package repository or the Internet
  Archive; (2) runs as distributed on current software (documented
  installation steps and input preparation allowed, such as CpGProD's
  32-bit C library and CPGIFinder's input split at N runs; changes to the
  tool's code or its runtime not); (3) is a program, not a web form; (4)
  detects islands itself and is not covered by a compared tool. Each tool
  not compared is listed with its rule and its status on 2026-12-19,
  including the web tools CpG Island Searcher (TLS handshake fails) and
  MethPrimer (answers, now at `methprimer.com`), which were not listed
  before. A new tool considered later is checked against these rules.
- **2026-12-19, the website is for users; version checks stay in the
  repository.** Comparisons between cpgisle versions matter to us, not to
  users: each report keeps them in a final `## Version checks` section,
  which `scripts/site_pages.py` leaves out of the website (with "Open
  points"). The visible text gives the results of the pinned version and
  names it.
  The validation page shows cpgisle against the other tools and the
  reference datasets, with the reason for each dataset. Any check or
  script about these analyses or cpgisle may be committed to this public
  repository (user, 2026-12-19).
- **2026-12-19, CPGIFinder kept.** Asked again after makeCGI was dropped:
  it runs unchanged on prepared input (split at N runs, uppercased, one
  record per file), which rule 2 allows. Its accepted input is on the
  tools page ("Input and output formats"). Do not re-ask.
- **2026-12-19, input and output formats on the tools page.** Tested with
  `scripts/format_probe.py` (`results/formats/inputs.tsv`): file formats
  and the letters each tool accepts. It found `ucsc-iupac-shift`; none of
  the six assemblies used contains an IUPAC code other than N.
- **2026-12-19, layout of the validation page.** Inputs table without
  reasons; the reason for each dataset in the text below it ("Why these
  datasets"). Results in one subsection per method (UCSC running score,
  CpGcluster, sliding windows, HMM, simulated genomes; layout A, chosen by
  the user over one separate "Why they differ" section). Each has a table
  (check, cpgisle algorithm, compared with, data, a short result), the
  numbers in numbered notes under it, and "Why they differ" with one
  paragraph per compared tool. The simulated genomes section says what
  the planted islands are: UCSC islands in both genomes (copied in
  `genome`, generated by a chain fitted inside them in `markov`), so the
  scores measure agreement with UCSC's definition. Use the same pattern
  (short cells, details in the text, grouped by method) for other pages
  when their tables get long.
- **2026-12-19, short menu names on the website.** Each page has a menu
  name in `PAGES` of `scripts/site_pages.py` (Tools, Validation on hg38,
  Tool differences, Mouse and zebrafish, Speed and memory, Reference
  sets; "Tool differences" rather than "Synthetic probes", since the
  page's main part is every tool on hg38 chr21, the probes explain it);
  page titles and the index keep the reports' full titles. A new
  report added to the site gets a short menu name the same way.
- **2026-12-19, layout of the reports (all pages).** For readers of the
  website, not for us:
  - no long text in table cells: a short result or name with a note mark
    (¹, ²…), the details in numbered notes under the table;
  - the date, tool versions, machine, inputs and commands to reproduce go
    in a final `## Setup and reproduction` section (before `## Open …` and
    `## Version checks`), not at the top;
  - the generated note naming the report, commit and cpgisle version
    stands at the end of each page, and the commit and build text at the
    end of the index (`scripts/site_pages.py`); the index opens with one
    sentence and has one short description per page;
  - each page opens with one sentence on what it shows, each section with
    one line, and results sections end with one "In short:" sentence; all
    very short;
  - explain the concept first (what is computed and why); scripts and
    result files come after it, as links for interested readers ("Code:
    …"), never as the subject of the explanation;
  - a page that uses several measures defines them once in a table with
    short names (question and measure), one row per column of the later
    table and in its order, and that table uses those names as column
    headings (example: "Method of the audit" on the Tool differences
    page);
  - findings under a table ("Findings", since 2026-12-23) go
    one item per column, in the table's order, each saying what that
    column shows across the rows (decision 2026-12-20, after a version
    per finding was still hard to follow); values from outside the table (such as the bp Jaccard of a
    pair) say where they come from, and findings that do not use the
    table go in a separate list ("Other checks");
  - a results table keeps one short value per cell, explained in the
    table before it; matrices with several values per cell go in
    `results/` and are linked. Table columns of tools are headed
    "tool", not "run" (a tool appears once per setting).
  Keep this layout for new reports and new sections.
- **2026-12-19, other tools' own methods in cpgisle.** Asked whether
  cpgisle should reproduce marceelrf/cpg, EMBOSS and CpGProD: none is
  reproduced exactly today; implementing them was not recommended
  (marceelrf/cpg has no published method of its own, EMBOSS's window
  procedure is described in one sentence and its output carries defects,
  CpGProD's documented thresholds give 565 of its 1 256 chr21 islands). No
  change was asked for; it would be a decision for the cpgisle session.
- **2026-12-20, benchmark repetitions.** One repetition count on chr21:
  1 warm-up + 5 timed runs for every run except CPGIFinder (0 + 3, 21 min a
  run; changed on 2026-12-21, below). The marceelrf/cpg, EMBOSS and
  CpGcluster.pl jobs were rerun with 5 on 2026-12-20 (`bench.slow` in
  `config/config.yaml` then kept only CPGIFinder). Then, asked the same day, every cpgisle benchmark job was
  rerun with 0.3.2 and 1 + 5 runs (the 1-thread whole-hg38 exception
  `genome_cpgisle_1thread` is gone); the page names one cpgisle version.
- **2026-12-20, Speed and memory page.** Sections Method (how runs are
  timed), Input and Parameters; tables grouped by method with one value per
  cell. On the website, number ranges stay on one line (word joiners in
  `scripts/site_pages.py`).
- **2026-12-20, Mouse and zebrafish page title.** "Analysis 1" did not
  say that the page repeats the hg38 comparisons on mouse and zebrafish;
  the page is titled "The hg38 comparisons repeated on mouse (mm39) and
  zebrafish (danRer11)". The page follows the layout of the other pages.
- **2026-12-20, findings by method.** On the Mouse and zebrafish page the
  findings under the tables are split into one subsection per method (as
  in the tables). A method discussed in the findings has its rows in the
  tables: leaving the Takai–Jones runs out of a table while discussing
  them afterwards was confusing, so they are in the tables of both the
  Mouse and zebrafish and the Tool differences pages.
- **2026-12-20, Reference sets page layout** (proposed by the user). The
  page starts with the motivation and both references in one table, then
  the methods common to both (inputs and runs, scoring, composition), then
  one independent section per reference, Bio-CAP first (all three
  species, the zebrafish result, the runs without GC), then the Human
  Methylation Atlas; each with the reference, its limits, its composition
  and its results by method. Findings that need both references go in a
  final section, "The two references together".
- **2026-12-21, CPGIFinder repetitions** (proposed by the user). CPGIFinder
  on chr21 also gets 1 warm-up and 5 timed runs (about 2 h), so that every
  benchmark row has the same repetitions and the Speed and memory page
  needs no `runs` columns (the full tables in `results/bench/` keep them).
  `bench.slow` and `bench_reps` are gone; every run gets `bench.warmup` +
  `bench.runs`. Median 1 268.86 s (1 209.23–1 290.14 s), against
  1 253.99 s for the earlier 3 runs without a warm-up; RSS unchanged
  (2 837 MiB); the 21 min and the about 1 900× against cpgisle `hmm` stay.
  Merged as `64a67be`.
- **2026-12-21, long benchmark runs at night.** The user chose to start
  the 2-hour run when going to bed. For a long run that needs an idle
  machine: prepare the branch, the config change and a dry run first,
  then launch it detached (`setsid nohup systemd-inhibit ...`, see
  [Running things](#running-things-on-this-machine)) only when the user
  says to start, and check the log and `grep -l /home/` on the exports
  when it ends.
- **2026-12-21, per-island quality measures** (brief from the cpgisle
  session, `docs/brief-island-measures.md`; branch
  `analysis/island-measures`). Reopens goal 3 for this analysis only. The
  literature check is in cpgisle's `docs/PRIOR_ART.md`, section "Island
  quality measures" (commit `fa419fb` on
  `feature/prior-art-quality-measures`); do not redo it. Decided by the
  user on 2026-12-21:
  - detectors: cpgisle's five algorithms only (`ucsc`, `ggf`,
    `takai-jones`, `cpgcluster`, `hmm`), from the existing 0.3.2 outputs;
  - null model: hg19, mm9, danRer7 and hg38, windows of 10 kb and 100 kb,
    one fixed seed, cpgisle's algorithms only (8 shuffled genomes);
  - a new conda environment, `envs/measures.yaml` with its lock file; the
    k-mer counts and the shuffle are our own code (numpy, numba), no new
    tool;
  - the report (`reports/island-measures.md`) stays off the website until
    measures are in a cpgisle release.
  The soft-masking check of the k-mer measure on hg38, mm39 and danRer11
  (named in the brief) needs cpgisle's five runs on whole mm39 and
  danRer11, with the existing run definitions.
- **2026-12-23, section titles** (user): titles on the website are noun
  phrases ("Findings", "Reasons for the differences", "Limits"),
  not questions or phrases with what, which, how or why; too
  many of those are hard to read. The same holds for the short lines that
  introduce a list of findings ("Findings:", not "What the table shows:").
- **2026-12-23, groups without labels** (the user's idea; branch
  `analysis/island-mixtures`): Gaussian mixtures of every measure, existing
  columns included, fitted without the reference sets, as a complement to
  the AUC and not a replacement. A section of
  `reports/island-measures.md`.

## Open points

1. **Rerun with cpgisle 0.3.2: done.** Reviewed by the user and merged
   into `main` on 2026-12-18 (merge `3e1da54`, branch
   `analysis/cpgisle-0.3.2`). Still open: whether to add a 0.3.2
   documentation snapshot (below). The `cpgcluster` change (see Decisions) is
   in cpgisle 0.3.2 (released 2026-12-18), pinned here on 2026-12-18
   (approved by the user). Rerun on 2026-12-18 with the user's approval:
   `validation diff probes species refsets refsets_gcfree` (445 jobs,
   56 min; CpGcluster.pl is not rerun, `scripts/cpgcluster_genome.py`
   reuses its per-sequence outputs in `work/cpgcluster_genome/`), then
   `scripts/cpgcluster_rule.py` changed so its interpolated median follows
   0.3.2 and its tables recomputed (`-R cpgcluster_thresholds`, 34 jobs,
   44 min). Logs: `work/logs/rerun-cpgisle-0.3.2.log`,
   `work/logs/rerun-cpgcluster-thresholds-0.3.2.log`. Only the
   `cpgcluster` results on assemblies with N runs changed, plus version
   lines and the single-run HMM timings; `scripts/check_defects.sh` gives
   `same` for all 19 (the `internal_N` threshold line of
   `cpgcluster-n-runs` was rerecorded, 10.5 to 10). Updated:
   `cpgcluster-median`, `cpgcluster-n-runs`, the reports, README.
   `bench` was rerun with 0.3.2 on 2026-12-20 (asked by the user).
   `docs/cpgisle-0.3.1/` stays as the snapshot the validation
   was checked against; whether to add a 0.3.2 snapshot is not decided.
2. **Repository public, website live (done 2026-12-18).** The user made
   the repository public and set Settings > Pages > Source to GitHub
   Actions; `main` was pushed and the Pages workflow built and deployed
   <https://bx-dojo.github.io/cpgisle-analyses/>. Each push to `main` now
   rebuilds the site; the first page, `reports/tools.md`, describes the
   tools. The "Comparisons" page linking the site is in cpgisle's book on
   its `develop` branch (commit `94a9b37`, 2026-12-18), not yet in a
   release (seen 2026-12-23). Keep committed files free of personal
   details and absolute local paths (open point 4).
3. **Not run** (`reports/species-mm39-danRer11.md`, "Not run here"):
   CPGIFinder on the whole of mm39 and danRer11; timings outside hg38.
   Ask before adding either.
4. **Absolute paths in new benchmark results: done 2026-12-20.** The
   per-run rules record `bash work/bench/...sh` (relative); only
   `bench_scaling` passed the absolute cpgisle path. It now passes a
   relative one, and the two scaling exports of 2026-12-20 were rewritten
   the same way. Still check `grep -l /home/ results/bench/*/*.json`
   before committing new results.

5. **Local leftovers of the makeCGI trial** (gitignored, can be deleted
   when the user agrees): `data/tools/makecgi/`, `data/tools/makecgi-1.0/`
   (tarball, library and the archived README and example tarballs),
   `data/makecgi-check/`, `work/makecgi/scripts/`, and the Snakemake
   environment built from `envs/makecgi.yaml` in `.snakemake/conda/`. The
   rest of them in `work/` was deleted on 2026-12-25.
   `envs/makecgi.yaml`, its lock file and `scripts/install_makecgi.sh`
   stay committed as the record of the install test.
6. **Rounding twice in the audit values.** `scripts/audit_islands.py`
   writes covered and inside with 4 decimals, and the pages show 3, so a
   value ending in 5 at the fourth decimal can round the wrong way. Found
   on 2026-12-20; the three such values on the pages were checked from
   the exact base counts in `work/diff/*/norm/` and corrected: EMBOSS
   window 200 inside on hg38 chr21 0.996 (shown as 0.997 since
   2026-12-10), marceelrf/cpg covered on danRer11 chr21 0.842 (was
   0.843), CpGProD inside on hg38 chr21 0.793 (correct). Checked the same
   way later that day: EMBOSS window 200 inside on danRer11 chr21 0.975,
   cpgisle `takai-jones` inside on hg38 chr21 1.000. Proposed fix, not yet
   asked: write 6 decimals in the audit and rerun only the audit jobs (no
   tool reruns). Figure 1 of the paper does not depend on it: it uses the
   base counts (open point 15).
7. **An older EMBOSS `cpgreport` output in `work/diff/`: done
   2026-12-25.** The outputs of three chromosomes (hg38 chr21, mm39 chr19,
   danRer11 chr21) and of the 25 probes were GFF from before
   `config/runs.yaml` switched to the text report, which today's parser
   reads as no islands. All 28 were rerun (approved by the user): same
   islands, no table changed. No other run had an outdated command.
8. **Possible defect, not catalogued: Takai–Jones settings of CpGIScan and
   marceelrf/cpg** (seen 2026-12-20 in the probes). CpGIScan defaults and
   marceelrf/cpg `--criteria takai` report a 500-bp island 1699–2199 on
   probe p01 (block 2000–2300), leaving out the last third of the block,
   and islands around the 199- and 201-bp blocks but not the 200-bp one
   (`reports/diff-chr21.md`, "Each test"). Before an entry in
   `docs/DEFECTS.md`: check against their documented methods and make a
   minimal input. Ask the user first.

9. **Per-island quality measures** (`reports/island-measures.md`): the
   analysis is done and merged into `main` with the user's go (merge
   `e3231df`, pushed 2026-12-22). The instructions for cpgisle (exact
   definitions, evidence, five reference islands on hg38, decisions to
   take) went to the cpgisle session on 2026-12-22, which implemented
   them. State there on 2026-12-23 (its `docs/ALGORITHMS.md` section 8 and
   `docs/MILESTONES.md` M10):
   - both measures only on request, `--measures kmer,flank`, as the
     columns `kmer_copies` and `flank_contrast`; no filter option;
   - the k-mer counts cover everything in the input;
     `--kmer-exclude-regex '_(alt|fix|hap\d*)$'` leaves out what our
     prototype left out;
   - by its own validation (`docs/validation/measures_m10.md`), both
     columns equal our prototype's for all 718 635 hg38 islands of the
     five detectors on the primary chromosomes. Not checked from here;
   - no Gaussian mixture in cpgisle (decision 2026-12-23: the learned
     cut-off is not better than a fixed one, report section "Groups
     without labels"). Instead, an optional filter on `kmer_copies`, off by
     default, and additions to the user guide, for the version after
     0.4.0. This reopens "no filter option" (decision 2026-12-22). The
     instructions, with the numbers of hg38 islands the filter must keep,
     were written for the cpgisle session on 2026-12-23;
   - 0.4.0 was released on 2026-12-24 and checked the same day: the
     released binary gives the prototype's values for every island of five
     detectors on hg38, hg19, mm9 and danRer7, and its other columns are
     identical to those of 0.3.2 (`results/measures/release_0.4.0.tsv`,
     `reports/island-copy-number.md`, "Version checks"). The filter
     `--max-kmer-copies` is not in it, but in its changelog for the version
     after.
   - the filter was checked on 2026-12-25 before its release, with a build of
     cpgisle's `develop` (`ec84abe`; `scripts/measures/check_filter.py`).
     On hg38, for five detectors, `--max-kmer-copies` 3 and 5 keep the
     islands expected from the 0.4.0 tables and from the prototype, shores,
     shelves, open sea and clusters are those of `annotate` on the filtered
     islands, and the output without the option is that of 0.4.0. One bug,
     reported to the user for the cpgisle session: with `-q` the filter is
     not applied and all islands are written, without a message
     (`crates/cpgisle/src/run.rs`: the filter is called inside the `warn!`
     message, which `-q` turns off). Fixed in 0.5.0 (`0538aa3`).
   - 0.5.0 was checked on 2026-12-25 with the binary of the draft release:
     35 runs on hg38, with and without `-q`, no differences
     (`results/measures/filter_0.5.0.tsv`). The copy number page shows the
     option since then (`analysis/check-kmer-filter`, merged after the
     release was published the same day, with the files that were checked).

   Next; each step needs the user's go:
   - pinned version moved from 0.3.2 to 0.5.0 on 2026-12-25 (approved by
     the user; branch `analysis/cpgisle-0.5.0`, merged the same day). Rerun:
     `validation diff probes species refsets refsets_gcfree` (446 jobs,
     52 min) and cpgisle on whole mm39 and danRer11. All 214 cpgisle outputs
     have the same rows as with 0.3.2, `check_defects.sh` gives `same` for
     all 20. Not rerun (the user's suggestion: no full rerun when nothing
     changed): `measures`, which uses these outputs, and `bench`, because
     both versions are equally fast (`scripts/bench_versions.py`). Their
     pages name 0.3.2 (`PAGES` in `scripts/site_pages.py`). For the next
     version, compare the outputs first and rerun only what differs. The
     files of `measures` were marked as up to date (`snakemake --touch`);
     the target `bench` would rerun its cpgisle jobs with 0.5.0;
   - website (decision 2026-12-23): two shorter pages for users,
     `reports/island-quality.md` (all measures) and
     `reports/island-copy-number.md`, under its own menu heading "Island
     quality" next to "Comparisons" (`SECTIONS` in
     `scripts/site_pages.py`); the full report stays off the site. The pages
     were merged on 2026-12-24 (`5b889e9`). Histograms with the confirmed
     islands marked (`scripts/measures/histograms.py`, rule
     `measures_histograms`) were added and merged the same day
     (`analysis/site-histograms`).
   - known limit, found on 2026-12-23 while writing that page: Bio-CAP kept
     only uniquely mapping reads, so non-methylated islands in repeats can
     be missing from the labels, which favours the k-mer measures. Checked
     for human the same day (the user approved the download) with the
     atlas's read counts per CpG in eight samples: the most repeated
     islands were measured and are methylated, and the AUC hardly changes
     without the islands that were not measured (report section "Read
     coverage of the repeated islands"). Not checked for Bio-CAP (mouse,
     zebrafish).

10. **Review of the analysis code** (2026-12-25, asked by the user; branch
   `analysis/workflow-checks`, merged the same day). No error that changes a number; the tables
   recomputed from today's scripts are identical to the committed ones.
   Fixed: a run that never started or was killed no longer counts as a
   failure of the tool; a changed pin stops the workflow until it is
   installed; scripts are inputs of the rules; `check_defects.sh` stops when
   a tool is missing; an unfinished CpGcluster.pl table is made again. Not
   fixed: Snakemake builds the tool environments from `envs/*.yaml`, not
   from the lock files (the installed ones differ from the locks in a few
   supporting libraries, not in the tools); `cpgifinder_genome.py` leaves
   the other pieces running when one fails.
11. **cpgisle 0.5.1** (released 2026-12-25) is pinned since the same day
   (approved by the user; branch `analysis/cpgisle-0.5.1`, merged 2026-12-26). It changes
   reading and writing of files only; for example, it reads bzip2 and xz
   files of several parts whole, 0.5.0 only their first part. All 220 kept
   outputs are the same as with 0.5.0 (`scripts/compare_outputs.py`,
   `results/validation/outputs_0.5.0_0.5.1.tsv`), and so are the results of
   the target `validation` on hg38, the 20 defect checks and the input
   format table. Both versions are equally fast (`reports/bench-hg38.md`,
   "Version checks"). So nothing else was rerun, and the pages name the
   version their numbers were measured with (`PAGES` in
   `scripts/site_pages.py`). `data/tools/cpgisle/INSTALLED.txt` was given an
   older file date, so that the unchanged outputs, those of `bench`
   included, do not count as outdated.
12. **Website pages refined** (2026-12-26, branch `analysis/site-refine`,
   made from `analysis/cpgisle-0.5.1`, merged the same day). No measured number changed. For new
   pages and edits:
   - every page, the index included, starts with one sentence and an
     "In short:" list of its main results (the text of the index is `INTRO` in
     `scripts/site_pages.py`: keep it in line with the reports);
   - decisions, approvals, dates of reruns and single-run timings do not
     belong on the pages: they go in this file or in the section "Notes on the
     runs" of the report, which the website leaves out like "Version checks";
   - a report links to another one with a Markdown link and the name of the
     page (`[Tool differences](diff-chr21.md#synthetic-probes)`), which works
     on GitHub and on the website; names of entries in `docs/DEFECTS.md` in
     backticks become links on the website;
   - obs/exp, not o/e or O/E; digit groups with a space, not a comma;
     positions without digit groups;
   - `site/theme/tables.css` gives the pages 960 px and the tables tighter
     cells, so that every table fits a window of 1300 px without scrolling.
   On the Tools page the input and output formats now follow the sections of
   the tools.
13. **Charts on two comparison pages** (2026-12-26, branch
   `analysis/site-charts`, merged the same day): median run time of every tool
   (`results/bench/speed.svg`, rule `bench_chart`) and agreement with the
   experiments (`results/refsets/agreement.svg`, rule `refsets_chart`), both
   by `scripts/charts.py` from the existing exports and scores; no tool was
   rerun. cpgisle is blue, every other tool gray; the rows are those of the
   page tables (`ROWS` in the script: a new run has to be added there, or the
   script stops).
14. **Four more species** (2026-12-26, branch `analysis/four-species`, merged
   2026-12-27, asked by the user; `reports/new-species.md`, target `new_species`). By the
   criteria committed before the run (`deb8057`), the copy number cut-offs
   hold in lizard and frog and fail in chicken and platypus; in lizard they
   fail among the islands on which Bio-CAP could place reads. Best MCC:
   chicken 0.597, platypus 0.267, lizard 0.207, frog 0.111. The paper must
   not call the cut-offs general. With the user's go (2026-12-26):
   - the same read control for mouse and zebrafish (target `read_check`,
     criteria committed before the run, `95fdff9`): zebrafish passes (4 of 5
     detectors among the measurable islands), mouse fails (2 of 5), so the
     mouse result can be an effect of unplaced reads;
   - `reports/island-copy-number.md` and `reports/island-quality.md` (website)
     carry both results.
   Decided on 2026-12-27 (user's idea): the copy number is presented as an
   annotation (is the island likely a repeat?), not as a filter for
   non-methylated islands; methylation depends on species, tissue and stage.
   `reports/island-copy-number.md` is rewritten that way, with three classes
   (≤ 5, > 5 to 100, > 100 copies; table by
   `scripts/measures/copy_classes.py`). No clustering in cpgisle: the
   mixtures of the existing columns were stable in only 13 of
   20 cases (`reports/island-measures.md`, "Groups without labels").
   A suggestion for the cpgisle session (class column, limits in its user
   guide) was written the same day.
   A change to `scripts/measures/new_species.py` makes Snakemake rebuild the
   Bowtie indexes (about an hour, they are temporary); when the read-making
   part did not change, `touch` `islands.tsv` and `unique.txt` in
   `work/new_species/*/` first.
15. **Figure 1 of the paper** (2026-12-28, branch `analysis/paper-figure`,
   merged the same day, asked by the user):
   `results/paper/figure1.svg` and `.pdf`, 170 mm wide, target
   `paper_figure`, from existing results; no tool was rerun. A:
   reproduction of the UCSC tables and of CpGcluster.pl, B: covered and
   inside of the GGF runs on hg38 chr21, C and D: wall time and peak memory
   (`scripts/paper_figure.py`, runs and colors of `scripts/charts.py`).
   Decided in the manuscript session the same day (branch
   `analysis/paper-figure-rows`, merged the same day): C and D have one row for cpgisle and one
   for the other tools per method. The wall time of every tool by name (the
   first version of C) is kept for the supplement as
   `results/paper/wall_time_by_tool.svg` and `.pdf`, same target. The
   base counts of B are in `results/paper/figure1_ggf_windows.tsv`
   (`scripts/ggf_windows.py`, from the island lists in `work/`, checked
   against the audit table). All values were compared with the reports and
   are the same. The caption is in `../cpgisle-manuscript`; it has to say
   that A leaves out the 1 561 hg38 islands on sequences not in the genome
   file, that D is the largest of all runs, not a median, and that runs with
   nearly the same value share a dot in C and D. Make the
   figure again when `bench` is rerun.
16. **Consensus of the five detectors** (2026-12-29, branch
   `analysis/island-support`, merged the same day, asked by the user after a decision in the
   manuscript session; `reports/island-support.md`, target `island_support`).
   Criteria committed before the run (`8e940df`). `support`, the mean of the
   five detectors' shares of a merged region, **fails** them: at least the
   best detector's AUC in 5 of 7 Bio-CAP assemblies (needed: 5), but 0.036
   below it in frog (allowed: 0.02). The length of the region has a higher AUC
   in 6 of 8 assemblies, and so have fewer copies. Among the regions Bio-CAP
   could measure (descriptive) `support` is at most 0.010 below the best
   detector, and at least equal in 6 of 7. The paper must not say that
   support ranks regions as well as the best detector. What holds: with at
   most 5 copies, the share of confirmed regions rises with support in all
   eight. Nothing was built into cpgisle; whether and how it is used is the
   user's decision in the manuscript session.
   An edit of `scripts/measures/support.py` or `new_species.py` makes the
   seven Bowtie indexes outdated (they are temporary and slow to build): if it
   does not change the regions or the reads, use `--touch` on the files in
   `work/support/*/` first.
17. **Tools missing from the survey** (2026-12-29, branch
   `analysis/tools-survey-1228`, asked by the manuscript session after its
   literature search of 2026-12-28). GC-Profile 2.0, CpGPAP and CpX Hunter
   added to "Checked, not compared" (`reports/tools.md`, facts in
   `docs/TOOLS.md`), CgiHunter rechecked (still not obtainable; our note
   that only its front page is archived was wrong). None is in the
   comparison. **Open:** GC-Profile 2.0 also has a Linux program for CpG
   islands on its server, whose link the authors disabled. It meets rules 1,
   3 and 4; rule 2 (it runs) is not tested. Whether a program its authors do
   not list should be compared is the user's decision.
18. **HMMs fitted to the experiments** (2026-12-29, branch
   `analysis/hmm-fit`, asked by the user after a decision in the manuscript
   session; `reports/hmm-fit.md`, target `hmm_fit`). Criteria committed
   before any model was fitted (`65759db`); results in `2316e8d`.
   Out-of-fold models per species on the seven Bio-CAP assemblies, a
   leave-one-species-out common model, and tissue transfer. **Q1 fails**
   (the species fit reaches the best untrained run in 3 of 7, 5 needed),
   **Q2 fails** (4 of 7), **Q3 passes** (7 of 7, within 0.012 MCC). The fitted
   models call 9 to 20% of the genome an island, because the Bio-CAP peaks are
   broad; they lose by 0.11 to 0.21 MCC where the definitions work (human,
   mouse, chicken) and win by 0.03 to 0.04 where none does (platypus, lizard,
   frog). The expectation written before the run (gains in human, mouse and
   chicken) was wrong, and is reported as wrong. Two points for the
   manuscript: the zebrafish and frog failure shows up in the fitted
   parameters themselves, and the shuffled-label control is not near zero
   (platypus 0.289 against the fit's 0.302) because it keeps which sequences
   carry labels; a stricter control would move regions between sequences.
   Nothing was built into cpgisle; whether any of it is used is the user's
   decision in the manuscript session.
   The fold split (`scripts/hmmfit/folds.py`) balances the folds by labelled
   bases; the round-robin dealing of the first criteria left one fold up to
   1.77 times the smallest, and was changed before any model was fitted.

## Running things on this machine

- Machine: Intel Core Ultra 7 255H, 16 logical cores, 30 GB RAM, Linux
  7.0.0 (`results/bench/machine.txt`).
- Workflow environment: `work/envs/workflow`, rebuilt on 2026-12-18 from
  `envs/workflow.lock.txt` (124 builds identical to the lock). Snakemake
  9.27.2:

  ```bash
  export PATH=$PWD/work/envs/workflow/bin:$PATH
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime <target>
  ```

- **Always pass `--rerun-triggers=mtime`** in this checkout. With the
  default triggers Snakemake would rerun 768 jobs (the code of many rules
  changed after they ran, and the conda environments were rebuilt under a
  new path when the data moved), including CPGIFinder on whole genomes,
  which takes more than a day. With `mtime` every target is up to date
  (dry run on 2026-12-18: "Nothing to be done").
- **Changing a pinned tool**: edit `config/tools.yaml`, then install it with
  `python3 -I scripts/install_tool.py config/tools.yaml TOOL data/tools/TOOL`.
  Until then the workflow stops with that command (since 2026-12-25; before,
  it ran the old binary, or recorded a missing one as a failed tool). Every
  output of the tool then counts as outdated: compare the versions first,
  for cpgisle with `scripts/compare_outputs.py`. If all are the same, give
  `INSTALLED.txt` an older file date (`touch -d`); if only some are, mark
  those with `--touch`.
- **Changing a script**: the scripts are inputs of the rules (function `S` in
  the Snakefile), so a changed script makes its results outdated; look with
  `-n` first. Snakemake compares them by content, so a new date alone does
  nothing. An edit of `scripts/measures/measures.py` also makes the shuffled
  genomes and the runs on them outdated. If an edit cannot change a result
  (a comment), use `--touch`. Runners of the tools and the timing scripts
  are not inputs (rerun with `-R`).
- The eight shuffled genomes (`work/measures/null/*.fa`, 20 GB) were deleted
  on 2026-12-25; the workflow makes them again from the seed if a run needs
  them (about 20 minutes).
- Targets: `validation`, `diff`, `probes`, `species`, `bench`, `refsets`,
  `refsets_gcfree`, `measures`, `measures_cost`, `new_species`, `read_check`,
  `island_support`, `hmm_fit`, `paper_figure`. Run `bench` and
  `measures_cost` alone, with nothing else on the machine.
- `data/` (4.5 GB: assemblies, reference sets, tools) and `work/` (56 GB)
  were moved here from `../cpgisle-manuscript` on 2026-12-18 with their
  timestamps; the four tool environments under `.snakemake/conda/` were
  rebuilt (each matches its `envs/*.yaml`).
- Long runs: start them detached and keep the laptop awake, for example
  `setsid nohup systemd-inhibit --what=sleep:idle:handle-lid-switch
  --mode=block <command> &`. A suspend chosen by hand still overrides the
  inhibitor; the CPGIFinder genome runner resumes from finished pieces.
- CpGProD needs input files below 2 GiB (the workflow splits at 1 GiB,
  `genome_cpgprod_split`), and does not overwrite an existing output file.
- Website: `python3 -I scripts/site_pages.py site/src && mdbook build site`
  in a clean clone whose HEAD is pushed (mdBook v0.5.4 as pinned in
  `.github/workflows/pages.yml`; a checked copy is in `work/tools/mdbook/`).
