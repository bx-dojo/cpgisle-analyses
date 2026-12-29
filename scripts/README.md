# Scripts

Copied from cpgisle at tag `v0.3.1` (MIT, same author), 2026-12-10.

## Ready to use (standard library Python, no cpgisle build needed)

| script | what it does |
|---|---|
| `compare_regions.py LABEL A.bed B.bed [--header]` | one Markdown row: n A, n B, exact matches, A hit by B, B hit by A, bp Jaccard |
| `score_islands.py SIZES TRUTH.bed PRED.bed [LABEL]` | per-base sensitivity, specificity, precision, F1, MCC; per-island recall and precision |
| `compare_islands.py OURS THEIRS CHROM,...\|all` | cpgisle `-f ucsc` vs a UCSC `cpgIslandExt`-style table, column by column |
| `compare_cpgcluster.py OURS.tsv CHROM=ORACLE.txt ...` | cpgisle `cpgcluster -f tsv` vs `CpGcluster.pl` tables (coordinates, CpG counts, p-values) |
| `simulate_islands.py markov\|genome ...` | synthetic genomes with planted islands and a truth BED |

Run them with `python3 -I` when they read downloaded files.

## Written here (workflow helpers)

| script | what it does |
|---|---|
| `install_tool.py TOOLS_YAML ID DEST` | download one pinned tool and verify its SHA-256 (`config/tools.yaml`) |
| `normalize_output.py FORMAT RAW OUT` | convert a tool's native island output to one 0-based table with the values it printed |
| `audit_islands.py FASTA RUNS OUTDIR RUN=TSV ...` | recompute every island from the sequence; check stated criteria, printed values, GGF and Takai–Jones window unions; pairwise bp Jaccard |
| `ggf_windows.py FASTA SUMMARY.tsv OUT.tsv RUN=TSV ...` | the exact base counts behind covered and inside (GGF windows) of the audit, checked against its table |
| `paper_figure.py WINDOWS.tsv CHR21_DIR GENOME_DIR OUT.svg OUT.pdf TOOLS.svg TOOLS.pdf` | Figure 1 of the paper (target `paper_figure`): reproduction, GGF windows, wall time and memory with one row for the other tools per method; and the wall time of every tool by name, for the supplement. Runs and colors of `charts.py` |
| `summary_table.py SUMMARY JACCARD OUT.md` | Markdown rendering of the audit summary |
| `make_probes.py OUTDIR [SEED]` | synthetic probes (exact-threshold blocks, lengths, gaps, N runs, edges, lowercase) |
| `probe_table.py ...` | calls of every run on every probe next to the reference window unions |
| `probe_summary.py INPUT_DIR CALLS_TSV OUT_MD OUT_SHORT_MD` | one row per run, one column per probe test (ends, equality, length, gaps, N runs, edges, lowercase, short block, pieces), from the calls; OUT_SHORT_MD has one value per cell, for the Tool differences page |
| `check_defects.sh [--record]` | rerun the minimal reproductions in `tests/defects/` with the pinned tools; stops if one is not installed |
| `extract_region.py GENOME CHROM START END upper\|hardmask` | cut a region (0-based half-open) out of a FASTA for a minimal defect input |
| `cpgcluster_rule.py thresholds\|predict\|check\|verify ...` | CpGcluster.pl's distance threshold rule (with its treatment of N runs), inferred from black-box runs; per-sequence threshold vs cpgisle 0.3.2's interpolated median (distances across N runs left out); check of the rule against the script on random sequences (`check`) and on its output for a whole genome (`verify`) |
| `cpgcluster_genome.py ...` | CpGcluster.pl (per sequence) and cpgisle `cpgcluster` on a whole genome, compared per sequence |
| `cpgprod_definition.py FASTA CPGPROD_OUT` | CpGProD's documented definition computed independently (strict and inclusive thresholds), compared with its output |
| `split_at_n.py IN.fa OUTDIR` | N-free uppercase pieces, one file each, for CPGIFinder |
| `split_fasta_bytes.py IN.fa OUTDIR LIMIT` | parts smaller than LIMIT bytes, cut at record boundaries, for CpGProD (cannot open 2 GiB) |
| `site_pages.py OUTDIR` | pages for the cpgisle website made from the reports, linked to the public repository's commit (run in a clean, pushed clone of it) |
| `bench_versions.py OUT.tsv GENOME.fa OLD_BIN NEW_BIN THREADS:RUNS[:CPU[:DETECTOR,...]] ...` | two cpgisle versions timed in alternating runs, to see if the benchmark needs a rerun |
| `compare_outputs.py NEW_BIN OUT.tsv [JOBS [THREADS]]` | another cpgisle version run on every input whose output is kept in `work/`, compared line by line, to see if a rerun is needed (`results/validation/outputs_0.5.0_0.5.1.tsv`) |
| `format_probe.py OUT.tsv` | which input formats each tool reads (multi-record FASTA, gzip, 2bit, standard input), tested on two synthetic probes against their one-record runs; for the tools page |
| `install_makecgi.sh R_BIN TARBALL LIB` | makeCGI 1.0 on current R (excluded tool; kept as a record of the install test) |

## `refsets/`: analysis 2

Called by the workflow targets `refsets` and `refsets_gcfree` (exploratory) (`results/refsets/`).

| script | does |
|---|---|
| `refsets/acgt_bed.py GENOME.fa REGEX` | the scoring universe: non-N bases of the sequences matching REGEX (primary chromosomes) |
| `refsets/prepare.py biocap NAME IN.bed.gz` / `hma IN.bed CELLTYPE...` | reference regions as `chrom start end set` (Bio-CAP sample; atlas sets `any`, `all` and per cell type) |
| `refsets/score.py UNIVERSE REF OUT RUN=NORM...` | per-base and per-island scores of each run against each set (numpy interval arithmetic; agrees with `score_islands.py` on hg38 chr21) |
| `refsets/composition.py GENOME.fa REF.bed REGEX` | GC, CpG per kb and CpG o/e of each reference set (pooled and median per region) against its genome, and the fraction of regions that as a whole meet the GGF and Takai–Jones criteria |
| `refsets/summarize.py [--title T] [--coverage] [--celltypes CELLS.md LABEL=SCORES=COMP] [--composition LABEL=COMP=SET,...] OUT.md LABEL=SCORES=SET,...` | Markdown tables of the scores and compositions: main sets (`analysis2.main_sets`) and, for the supplement, MCC, island recall and composition of every atlas set; `--coverage` adds the fraction of the universe each run covers |
| `charts.py speed\|refsets OUT.svg TITLE=...` | charts of the Speed and memory page (median run time of every tool) and of the Reference sets page (MCC of every tool), made from the benchmark exports and the scores |

## `measures/`: per-island quality measures

Called by the workflow targets `measures` and `measures_cost`
(`results/measures/`, `reports/island-measures.md`); they run in the
`envs/measures.yaml` environment, except `summarize.py` and `cost.py`
(standard library).

| script | does |
|---|---|
| `measures/measures.py seq [--only=FAMILY] GENOME.fa REGEX OUT RUN=TSV...` | per island: soft-masked fraction, flank contrast, entropy, DUST, CpG spacing, CpG_MI (`--only`: one family, for timing) |
| `measures/measures.py kmer GENOME.fa REGEX K OUT RUN=TSV...` | per island: genome-wide copy number of its canonical k-mers, and the bases covered by k-mers of count ≥ T with their soft-masked share |
| `measures/measures.py shuffle GENOME.fa REGEX WINDOW SEED OUT.fa` | the assembly with each N-free stretch of each window shuffled, dinucleotide counts kept (random Eulerian walk) |
| `measures/measures.py where GENOME.fa CHROM START END K` | for one island: how many genome-wide copies its distinct canonical k-mers have, and where the second copies of some 2-copy k-mers lie (rule `measures_where`) |
| `measures/measures.py selftest` | checks of the shuffle, the k-mer codes and the DUST score |
| `measures/evaluate.py OUTDIR --label ... --mask ... --null ...` | labels from the reference sets; AUC, cross-validated gain, transfer between organisms, fixed cut-offs, other k, null model, k-mers against soft-masking |
| `measures/mixtures.py fit OUTDIR --label ...` | Gaussian mixtures of every measure, fitted without the labels: number of groups, groups against the labels, learned k-mer cut-off, figure (`selftest`: simulated distributions) |
| `measures/coverage.py OUT SEQ KMER REF.bed SET GENOME.fa NAME=BETA...` | hg38: islands measured as methylated, non-methylated or not measured in atlas samples, per range of the k-mer median |
| `measures/histograms.py OUTDIR --run RUN --label ... --pair ASM ASM` | histograms of the copy number (all assemblies) and of six measures (two assemblies), confirmed and other islands, and their bars as a table |
| `measures/explain.py OUTDIR SEQ KMER REF.bed SET RUN CHROM:START-END...` | the two diagrams that explain the copy number (counts computed on a made-up genome) and a table of example islands |
| `measures/new_species.py reads\|islands\|summary\|selftest` | four more vertebrates (`reports/new-species.md`): reads from every island to see where Bio-CAP could place them, the copy number against the labels, tables |
| `measures/read_check.py ISLANDS.tsv BINS.tsv OUT.md` | tables of the read control for mouse and zebrafish (`reports/new-species.md`) |
| `measures/copy_classes.py HIST.tsv RUN OUT.md BINS.tsv...` | islands in three classes of the copy number, seven species (`reports/island-copy-number.md`) |
| `measures/support.py regions\|table\|evaluate\|summary\|selftest` | the five detectors' islands merged into regions, the share of each detector in them and their mean (`support`) against the experiments (`reports/island-support.md`) |
| `measures/check_release.py NEW PLAIN OLD SEQ KMER RUN` | a cpgisle release's `kmer_copies`, `flank_contrast` and other columns against the prototype's tables and the pinned version (`results/measures/release_0.4.0.tsv`) |
| `measures/check_filter.py kept\|flanks\|same ...` | cpgisle's `--max-kmer-copies` against the unfiltered table and the prototype, against `annotate` on the filtered islands, and two outputs against each other |
| `measures/summarize.py RESULTS_DIR OUT.md` | Markdown tables of the evaluation (`results/measures/summary.md`) |
| `measures/cost.py OUT.tsv STEP=TIME,...` | median and range of wall time and peak RSS from `/usr/bin/time -v` records |

## `hmmfit/`: HMMs fitted to the experiments

Called by the workflow target `hmm_fit` (`results/hmm_fit/`,
`reports/hmm-fit.md`), with cpgisle 0.5.1 `hmm-fit` and `detect hmm
--params`. Standard library only.

| script | what it does |
|---|---|
| `hmmfit/folds.py UNIVERSE.bed LABELS.bed FOLDS OUT.tsv OUTDIR` | the scored sequences dealt into folds balanced by labelled bases, with the contig lists `cpgisle --contigs-file` reads |
| `hmmfit/labels.py real\|shuffle BIOCAP.bed UNIVERSE.bed [SEED] SET...` | the label regions of a fit: the named Bio-CAP samples united, or the control with the same sizes and counts at random places |
| `hmmfit/params.py average\|pool OUT.toml IN.toml...` | parameter files combined with equal weight per species (the common model) or weighted by their counts (pooling, reported only) |
| `hmmfit/summarize.py OUTDIR TRANSFER.tsv HMA.tsv ASM=SPECIES...` | the three questions with their verdicts, what each fit learnt, and the Markdown tables the report cites |

## `validation/`: ported from `from-cpgisle/`

Called by the workflow targets `validation` (hg38) and `species` (mm39,
danRer11; `results/validation/`); each takes the pinned binaries and input
paths as arguments and prints a Markdown report. `ucsc.sh` takes the
assembly name for its heading from `ASM` (default hg38).

| script | port of |
|---|---|
| `validation/ucsc.sh BIN CHROMS\|all WORKDIR MASKED UNMASKED INPUT...` | `validate_ucsc.sh` |
| `validation/cpgcluster.sh BIN PERL CPGCLUSTER_PL WORKDIR CHROM=SEQ...` | `validate_cpgcluster.sh` |
| `validation/window.sh BIN MARCEELRF_CPG CHROM UPPER.fa UNMASKED WORKDIR [GAPS]` | `validate_window.sh` |
| `validation/hmm.sh BIN GENOME.fa MASKED UNMASKED WORKDIR THREADS BEDGRAPHTOBIGWIG [BW_HG38]` | `validate_hmm.sh` |
| `validation/classify_ucsc.py GENOME_SOFT.fa OURS_SOFT MASKED OURS_NONE UNMASKED` | new: explains each island on one side only (sequence absent from the FASTA, exact obs/exp 3/5, other); TSV on stdout |

## `from-cpgisle/`: to port

The shell pipelines that produced the numbers in `docs/cpgisle-0.3.1/`. They
assume the cpgisle repository layout (`$ROOT/Cargo.toml`, `validation/`,
`target/release/cpgisle`) and will not run here as they are. Port them into
the workflow: use the pinned cpgisle binary instead of `cargo build`, take
paths from `config/`, and write to `data/`, `work/` and `results/`.

| script | produced |
|---|---|
| `fetch_validation_data.sh` | hg38 FASTA and the UCSC CpG island tables (ported: rules `fetch_genome`, `fetch_chrom`, `fetch_ucsc_table`) |
| `validate_ucsc.sh` | `validation/ucsc_m1.md` (ported: `validation/ucsc.sh`) |
| `validate_cpgcluster.sh` | `validation/cpgcluster_m3.md` (ported: `validation/cpgcluster.sh`) |
| `validate_window.sh` | `validation/window_m3.md` (ported: `validation/window.sh`) |
| `validate_hmm.sh` | `validation/hmm_m7.md` (ported: `validation/hmm.sh`) |
| `bench_tools.sh` | `BENCHMARKS.md` M8 (speed and agreement vs the other tools) |
| `bench_genome.sh` | `BENCHMARKS.md` M2 (hg38 wall time, peak RSS, determinism) |

Upstream copies keep evolving in `../cpgisle/scripts/`; these are frozen at
0.3.1. If a helper is fixed in one place, fix it in the other.
