# CLAUDE.md: cpgisle-analyses

Analyses for a paper on **cpgisle** (https://github.com/bx-dojo/cpgisle), a
multithreaded Rust CLI and library for CpG island detection with several
published algorithms (`ucsc`, `ggf`, `takai-jones`, `cpgcluster`, `hmm`),
shore/shelf annotation and a browser version. This repository holds the
analysis workflow, its results and reports, and the website made from them.
It holds **no tool code** (cpgisle lives in `../cpgisle`) and **no
manuscript** (that is `../cpgisle-manuscript`, private).

## Read first
| File | What it holds |
|---|---|
| `docs/HANDOFF.md` | state of every analysis, the user's decisions so far, open points, how to run things on this machine |
| `reports/` | one report per analysis, each with the commands that reproduce it |
| `docs/DEFECTS.md`, `docs/TOOLS.md` | defect catalogue of the other tools; tool versions and dated maintenance facts |
| `docs/cpgisle-0.3.1/` | snapshot of cpgisle's algorithm specs, validation reports and benchmarks at tag `v0.3.1` (read only; see its README) |
| `scripts/README.md` | what each helper script does |

## Goals, in order
1. **cpgisle vs the original tools**: fidelity to each published method,
   defects of the original tools (with minimal reproducing inputs), speed and
   memory, installation and maintenance status as dated facts.
2. **All tools vs reference CpG island sets** in model organisms (human,
   mouse, zebrafish). The UCSC track is the output of one method (`cpg_lh`),
   so it cannot be the ground truth; experimentally defined non-methylated
   regions are the independent reference.
3. **Decide with the user** whether more analyses are needed or the evidence
   is enough to write. The writing happens in `../cpgisle-manuscript`, which
   cites this repository's results at a named commit.

## Rules
- **Accuracy over compatibility.** cpgisle implements each published method
  exactly; it does not emulate other tools' numerical artefacts. Report such
  differences as differences in the other tool, with the evidence.
- **Clean-room rule (carries over from cpgisle).** Do not read, copy, or port
  source code from UCSC kent (`cpg_lh.c`), EMBOSS (GPL), CpGcluster,
  CpGIScan, `marceelrf/cpg`, or makeCGI; the same holds here for CpGProD
  and CPGIFinder (their READMEs, pages and parameter files may be read).
  Running those tools as black-box oracles is fine. Their papers, manuals,
  READMEs, release notes and issue discussions may be read; their source
  files, diffs and patches may not. Defects are described from observed
  behaviour only (input, command, output, expected output per the published
  method). Do not read `../cpgisle/validation/tools/`.
- **Fairness.** Run every tool with its documented defaults and, where they
  differ, also with thresholds matched to cpgisle; state both. Same assembly,
  same masking, same machine, same input files for all tools. Report a tool
  that fails or times out as such (with the error), never silently drop it.
- **Reproducibility.** Every number in a report or figure comes from a script
  in this repository. Pin tool versions (and record checksums of binaries
  without a version), record download dates, accessions, seeds, machine and
  thread counts. Timings: repeated runs (hyperfine or several `/usr/bin/time`
  runs), report median and range, and say whether caches were warm.
- **cpgisle defects** found here are fixed in `../cpgisle` (following its
  CLAUDE.md, in the user's cpgisle session); then the pinned version here is
  bumped and the affected analyses are rerun. Never patch cpgisle output in
  this repository, and do not change anything in `../cpgisle` from this
  session: describe a cpgisle bug with a minimal input instead.
- **Data.** Never commit large data. Downloads go to `data/`, intermediate
  files to `work/` (both gitignored). `results/` holds small tables and
  figures that reports cite; minimal reproducing inputs for defects (a few
  kb at most) are committed.
- **Ask before** changing a pinned tool version, an assembly or a reference
  dataset, adding or dropping a tool from the comparison, adding a run, or
  changing the license. Ask questions with options and a recommendation.
- **Writing** (docs, reports, comments, commit messages): never use em
  dashes (U+2014). Do not join clauses or sentences with a dash of any kind;
  use a colon, a comma, parentheses, a semicolon or two sentences. En dashes
  (–) only for ranges (`60–125×`) and joint names (Takai–Jones,
  Baum–Welch).
- **Facts about other tools** (last release, last commit, open issues,
  license) are dated and linked: "as of 2026-12-10, the last commit is …
  (link)". No unsupported judgments such as "unmaintained" without the dated
  facts behind them.
- **This repository will be public.** Nothing personal goes into a committed
  file or a commit: no email address, no absolute local paths (hyperfine and
  `/usr/bin/time` record the commands they ran with absolute paths; make
  them relative before committing, see `docs/HANDOFF.md`). Commits use the
  GitHub noreply address set in this clone's git config. Keep the user's
  email address out of anything sent to external services.
- **Network** may be unavailable or downloads may fail. Say so and continue
  with what works; do not work around the sandbox.

## Git
- `main` is the integration branch. Work happens on `analysis/<topic>` and is
  merged into `main` with `git merge --no-ff` after the user's review.
- Small, focused commits (`analysis: …`, `data: …`, `docs: …`, `fig: …`).
- **Push only when the user asks**, and only for that push. A push to
  `main` runs the Pages workflow (it skips itself while the repository is
  private).
- Commit attribution line: `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Layout
```
config/        pinned tools (tools.yaml), runs (runs.yaml, runs_exploratory.yaml), assemblies and accessions (config.yaml)
envs/          conda environments with lock files
workflow/      Snakemake workflow (targets listed in docs/HANDOFF.md)
scripts/       helpers called by the workflow (scripts/README.md)
results/       small tables the reports cite (committed)
reports/       one Markdown report per analysis, with the commands to reproduce
tests/defects/ minimal reproducing inputs for the defect catalogue (committed)
docs/          handoff, tool inventory, defect catalogue, cpgisle 0.3.1 snapshot
site/          mdBook of the reports (chapters generated by scripts/site_pages.py)
.github/       Pages workflow
data/ work/    downloads and intermediates (gitignored)
```

## Local resources
- `../cpgisle`: the tool repository (code, scripts, docs). Its own
  CLAUDE.md applies when working there; read only from this session.
- `../cpgisle-manuscript`: the manuscript (private). It also keeps the
  unsent drafts of the defect reports (`docs/defect-reports/`).
- `../cpgisle/validation/` (gitignored there): hg38 downloads and the
  oracle binaries used by the cpgisle validation. The workflow here fetches
  everything itself; do not read `../cpgisle/validation/tools/`.
