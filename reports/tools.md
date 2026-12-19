# The tools compared

Date: 2026-12-18, tables added 2026-12-19. What each tool in these comparisons is, the method it
implements, how it is run here and where to find it. Versions, checksums
and download sources are pinned in `config/tools.yaml`; licenses and
maintenance facts (last release, last commit, open issues, each with the
date it was checked) are in `docs/TOOLS.md`. The command of every run is in
`config/runs.yaml`.

Every tool is run on the same input files with its documented defaults and,
where those differ from the published method, also with thresholds matched
to cpgisle's; both are reported. The behaviour of the other tools was
observed by running them as black boxes: their source code was not read.
Where a tool's output departs from its own documentation or from the
published method, the entry in `docs/DEFECTS.md` gives a minimal input
that reproduces it.

| tool | pinned | license | runs here |
|---|---|---|---|
| [cpgisle](#cpgisle) | 0.3.2 release binary | MIT | `cpgisle.ucsc`, `cpgisle.ggf`, `cpgisle.ggf_reevaluate`, `cpgisle.takai_jones`, `cpgisle.cpgcluster`, `cpgisle.hmm` |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | unversioned binary (SHA-256 pinned) | UCSC (kent) terms | `cpg_lh` |
| [CpGcluster.pl](#cpgclusterpl) | 2.0, commit `248b42d` | none stated | `cpgcluster_pl` |
| [CpGIScan](#cpgiscan) | 1.0 Linux binary | GPL-2.0 | `cpgiscan.defaults`, `cpgiscan.ggf` |
| [marceelrf/cpg](#marceelrfcpg) | 0.3.1 release binary | MIT | `marceelrf.gardiner`, `marceelrf.takai`, `marceelrf.gardiner_runningsum` |
| [EMBOSS](#emboss) | 6.6.0 (bioconda) | GPL | `emboss.newcpgreport`, `emboss.newcpgreport_w200`, `emboss.cpgplot`, `emboss.cpgplot_w200`, `emboss.cpgreport`, `emboss.newcpgseek` |
| [CpGProD](#cpgprod) | Linux binary of 2001 (SHA-256 pinned) | not stated | `cpgprod` |
| [CPGIFinder](#cpgifinder) | commit `8ea67de` | GPL-3.0 | `cpgifinder`, `cpgifinder_split` |
| [makeCGI](#makecgi) | 1.0 (2008), archived tarball | none declared | `makecgi.p095`, `makecgi.p099` (hg38 chr21 and the synthetic probes only) |

## Methods supported by each tool

Each column is a method described under [The methods](#the-methods). A cell
says how the tool selects the method: a command or option, and "default"
when the tool uses it without options. "Criteria" means the tool applies
the method's thresholds within its own search procedure, which may differ
from the one the paper describes. The last column holds methods of the
tool's own that none of the papers describes.

| tool | [GGF](#gardiner-garden-and-frommer-1987) | [Takai–Jones](#takai-and-jones-2002) | [UCSC](#ucsc-running-score) | [CpGcluster](#cpgcluster-hackenberg-et-al-2006) | [HMM](#hidden-markov-model-durbin-et-al-1998) | [Wu et al.](#wu-et-al-2010) | own method |
|---|---|---|---|---|---|---|---|
| [cpgisle](#cpgisle) | `detect ggf` | `detect takai-jones` | `detect ucsc` | `detect cpgcluster` | `detect hmm` (two-state form, Durbin's tables) | | |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | | | default (the program behind the UCSC tables) | | | | |
| [CpGcluster.pl](#cpgclusterpl) | | | | default (the authors' script) | | | |
| [CpGIScan](#cpgiscan) | criteria, by options (`--length 200 --gcc 50 --oe 0.6`) | criteria, default | | | | | |
| [marceelrf/cpg](#marceelrfcpg) | criteria, `--criteria gardiner` (default) | criteria, `--criteria takai` | | | | | `--algorithm runningsum` |
| [EMBOSS](#emboss) `newcpgreport`, `cpgplot` | criteria over a moving window, default | | | | | | |
| [EMBOSS](#emboss) `cpgreport`, `newcpgseek` | | | | | | | running-sum score, no composition criteria |
| [CpGProD](#cpgprod) | | | | | | | 500-nt windows, GC above 0.5, o/e above 0.6, islands longer than 500 nt |
| [CPGIFinder](#cpgifinder) | | | | | 8-state model with its own parameters, default | | |
| [makeCGI](#makecgi) | | | | | | `count.CG()`, `calc.postprob()`, `makeCGI(cutoff)` | |

## The methods

### Gardiner-Garden and Frommer (1987)

A CpG island defined by its base composition: at least 200 bp with GC
content of at least 50% and an observed to expected CpG ratio above 0.6,
where o/e = CpG·L/(C·G). *J Mol Biol* 196:261–282,
<https://doi.org/10.1016/0022-2836(87)90689-9>.

### Takai and Jones (2002)

Stricter thresholds: regions "of greater than 500 bp with a G+C equal to or
greater than 55% and observed CpG/expected CpG of 0.65" were more likely to
lie at the 5' ends of genes, and this definition "excluded most
Alu-repetitive elements" (abstract). *PNAS* 99:3740–3745,
<https://doi.org/10.1073/pnas.052410099> (open access:
<https://pmc.ncbi.nlm.nih.gov/articles/PMC122594/>).

### UCSC running score

Each CpG scores +17 and every other base −1; the maximal scoring segments
are kept if they pass the composition criteria (after Larsen et al.,
*Genomics* 13:1095–1107, 1992,
<https://doi.org/10.1016/0888-7543(92)90024-M>). This method produces the
CpG Islands track of the UCSC Genome Browser.

### CpGcluster (Hackenberg et al. 2006)

Only the distances between neighbouring CpGs are used: CpGs whose distance
is at most a percentile of all distances (the median by default) form a
cluster, and each cluster gets a p-value. Islands start and end with a CpG.
*BMC Bioinformatics* 7:446, <https://doi.org/10.1186/1471-2105-7-446>.

### Hidden Markov model (Durbin et al. 1998)

Durbin, Eddy, Krogh and Mitchison, *Biological Sequence Analysis*
(Cambridge University Press, 1998), chapter 3: island and background
states, each with its own table of base-to-base transition probabilities
(eight states in the book, one per base in each); the islands are the
stretches decoded as island.

### Wu et al. (2010)

A hidden Markov model on counts: the sequence is cut into 16-bp segments,
and the number of CpGs in a segment is modelled as Poisson, conditional on
a smoothed GC content, in an island and a baseline state; each region gets
a posterior probability of being an island. It is meant to define islands
in the same way across species. Wu, Caffo, Jaffee, Irizarry and Feinberg,
*Biostatistics* 11:499–514, <https://doi.org/10.1093/biostatistics/kxq005>;
Irizarry, Wu and Feinberg, *Mammalian Genome* 20:674–680 (2009),
<https://doi.org/10.1007/s00335-009-9222-5>. Implemented by
[makeCGI](#makecgi), the authors' R package; cpgisle does not implement
it.

## cpgisle

A multithreaded command-line program and Rust library for CpG island
detection, with the methods above behind one interface: `ucsc`, `ggf`
(Gardiner-Garden and Frommer), `takai-jones`, `cpgcluster` and `hmm`. It
also annotates shores and shelves and has a browser version. It is the
subject of these comparisons: each of its methods is compared with the
original tool for that method, where one exists, and with the published
description. `ggf` joins the qualifying windows; with `--reevaluate`
(run `cpgisle.ggf_reevaluate`) the ends of each joined region are then
trimmed until the whole region passes the criteria. The exploratory runs of `reports/refsets.md` also use
`ggf` and `takai-jones` without their GC criterion
(`config/runs_exploratory.yaml`).

- Source: <https://github.com/bx-dojo/cpgisle>
- Documentation: <https://bx-dojo.github.io/cpgisle/>; the specification
  of each method, as of the release the validation was checked against, is
  in `docs/cpgisle-0.3.1/ALGORITHMS.md`.

## UCSC `cpg_lh`

The program that makes the UCSC CpG Islands tables (`cpgIslandExt`), run
here as the reference for cpgisle `ucsc`. UCSC publishes it as a
precompiled binary without a version number, so its SHA-256 is pinned.
Related entries in `docs/DEFECTS.md`: `ucsc-oe-single-precision`,
`ucsc-gc50-text`, `ucsc-gcnum`.

- Binary: <https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/>
- Track description (method):
  <https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cpgIslandExt>

## CpGcluster.pl

The authors' Perl script for CpGcluster. It reads a directory of
single-sequence FASTA files; here it runs with the median distance and a
p-value cut-off of 1E-5 (`perl CpGcluster.pl DIR 50 1E-5`), on whole
assemblies one sequence at a time (`scripts/cpgcluster_genome.py`).
Related entries: `cpgcluster-dot-path`, `cpgcluster-log-labels`, and two
points the paper leaves open where the script and cpgisle differ,
`cpgcluster-median` and `cpgcluster-n-runs`.

- Source: <https://github.com/bioinfoUGR/cpgcluster>
- Paper: <https://doi.org/10.1186/1471-2105-7-446>
  (open access: <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC1617122/>)

## CpGIScan

A multithreaded sliding-window tool with lower limits on length, GC
content and o/e. Its defaults are the Takai–Jones values (500 bp, 55%,
0.65); it is also run with the Gardiner-Garden and Frommer values (200 bp,
50%, 0.6). Its README cites Jian et al., *Current Bioinformatics* (2016).
The precompiled 1.0 binary from the repository is used. Related entries:
`cpgiscan-end-plus-one`, `cpgiscan-split`.

- Source: <https://github.com/jianzuoyi/CpGIScan>

## marceelrf/cpg

A Rust command-line tool whose `finder` command reports CpG islands by
the Gardiner-Garden and Frommer criteria (`--criteria gardiner`, the
default) or the Takai–Jones criteria (`--criteria takai`). It also has a
second search, `--algorithm runningsum` (described in its issue #2 as the
"Tablebrowser strategy"), which is run as well.
Related entries: `marceelrf-runningsum`, `marceelrf-extension`.

- Source and releases: <https://github.com/marceelrf/cpg>

## EMBOSS

The European Molecular Biology Open Software Suite has four programs for
CpG islands, installed from bioconda (`envs/emboss.yaml`).
`newcpgreport` and `cpgplot` compute GC content and o/e over a moving
window (100 bp by default) and report regions of at least 200 bp where
both stay above 50% and 0.6; they are run with their defaults and with a
200-bp window. `cpgreport` and `newcpgseek` score every position with a
running sum and report CpG-rich regions without composition criteria;
their documentation says this method "overpredicts islands but finds the
smaller ones around primary exons". Related entries: `emboss-first-base`,
`emboss-cpgplot-nrun`, `emboss-cpgreport-gff-names`,
`emboss-sequence-edges`.

- Home page: <https://emboss.sourceforge.net/>
- Program documentation:
  [newcpgreport](https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/newcpgreport.html),
  [cpgplot](https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/cpgplot.html),
  [cpgreport](https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/cpgreport.html),
  [newcpgseek](https://emboss.sourceforge.net/apps/release/6.6/emboss/apps/newcpgseek.html)

## CpGProD

A predictor of CpG islands associated with promoters (Ponger and
Mouchiroud, *Bioinformatics* 18:631–633, 2002,
<https://doi.org/10.1093/bioinformatics/18.4.631>). Its page documents
500-nt windows with moving-average GC above 0.5 and o/e above 0.6, islands
longer than 500 nt, and islands less than 200 nt apart joined. The 32-bit
Linux binary of 2001 from the authors' FTP site is used; it runs on this
machine with the 32-bit C library. Its documented input is
RepeatMasker-masked sequence; here it gets the same input as every other
tool. Related entries: `cpgprod-thresholds`, `cpgprod-2gib`.

- Page: <https://doua.prabi.fr/software/cpgprod>

## CPGIFinder

A Python program that decodes an 8-state hidden Markov model with the
Viterbi algorithm, "as described by Durbin et al" (its README), with its
own parameter files. It has no releases and no publication. It stops at
the first N or lowercase base, so besides the plain run (`cpgifinder`) it
is run on the input split at N runs (`cpgifinder_split`,
`scripts/split_at_n.py`), and on whole assemblies piece by piece
(`scripts/cpgifinder_genome.py`). Its model differs from cpgisle `hmm`,
so this compares two HMM detectors rather than testing fidelity to one
method. Related entries: `cpgifinder-n-lowercase`,
`cpgifinder-multi-record`.

- Source: <https://github.com/Jearce/CPGIFinder>

## makeCGI

The authors' R package for the method of Wu et al. (2010). Its page is
gone (the original address `rafalab.jhsph.edu/CGI/` presents a TLS
certificate for another host, 2026-12-19) and only version 1.0 (tarball
dated 2008-12-24) can be retrieved, from the Internet Archive; versions
1.1 and 1.2 are linked from the archived page but were not archived. It is
compared on hg38 chr21 and the synthetic probes since 2026-12-19; whether
to run it on whole genomes (analysis 2) is decided separately. The
archived page also lists the authors' islands for hg18, mm8 and other
assemblies; they are not used here.

**Setup** (everything below is in this repository, and every step was
taken from what the package documents or from what R reports):

- The settings come from the archived README and the two example scripts
  (`test-ecoli.tgz`, `test-celegans.tgz`; URLs and SHA-256 in
  `config/tools.yaml`): sequence as text files (`rawdat.type "txt"`), no
  repeat file, bins of `L = 16` bp, then `count.CG()`, `calc.postprob()`
  and `makeCGI(cutoff)` (`scripts/makecgi_run.R`). The cutoff is a
  posterior probability; the example scripts use 0.95 (run
  `makecgi.p095`, marked as the default) and the authors' published lists
  0.99 (`makecgi.p099`).
- Installation on R 4.4.3 (`envs/makecgi.yaml`, rule `install_makecgi`,
  `scripts/install_makecgi.sh`) needs two build-time additions, with no
  change to the package's files: a generic `NAMESPACE` (R has required one
  since 3.0.0) and an empty `R_ext/RConverters.h` (a header current R no
  longer ships).
- At run time `count.CG()` calls an internal R routine, `R_tabulate`, that
  R 3.0.0 replaced. `scripts/makecgi_shim.R` answers that one call with
  R's `tabulate()`, which counts the same; every other call is unchanged.
  The check: makeCGI's counts of C, G, N and CpG in each of the
  2 919 374 bins of hg38 chr21 equal counts made independently from the
  sequence (`results/makecgi/hg38_chr21_count_check.tsv`, all bins equal).
- The text reader takes a FASTA header line as sequence, so each record is
  written without it. makeCGI fits its model to all sequences of a run
  together (on the probes, a probe's island ends change when it is run
  with others), so each input is one run.

**Limitations accepted**: the results come from a 2008 package on a
current R with the additions above, not from the environment it was
written for; they were not compared with the authors' published islands
(those are for hg18 and fitted to the whole genome, while the runs here are
on single chromosomes). makeCGI stops with an error instead of reporting
no islands when nothing reaches the cutoff (`makecgi-no-island-error` in
`docs/DEFECTS.md`). Its DESCRIPTION declares no license.

- Archived page (2010):
  <http://web.archive.org/web/20100621072227/http://rafalab.jhsph.edu/CGI/>
- Paper: <https://doi.org/10.1093/biostatistics/kxq005>

## Checked, not compared

Tools that were looked for but are not in the comparison. Status checked
on 2026-12-19 (HTTP requests and the GitHub API); the first check, on
2026-12-10, is in `docs/TOOLS.md`. Until 2026-12-19, tools available
only from the Internet Archive were left out; since then such a tool can be
compared if its setup can be documented, as for [makeCGI](#makecgi).

| tool | method | where it can be obtained | status on 2026-12-19 | why not compared |
|---|---|---|---|---|
| CgiHunter (Bock et al.) | | no download found | the host `cgihunter.bioinf.mpi-inf.mpg.de` does not resolve; the Internet Archive holds the front page only ([2019](https://web.archive.org/web/2019/https://cgihunter.bioinf.mpi-inf.mpg.de/)) | not obtainable |
| CpGIE | sliding window | no download found | `bioinfo.hku.hk/cpgieintro.html` returns HTTP 404 | not obtainable |
| gCluster | [CpGcluster](#cpgcluster-hackenberg-et-al-2006), generalized to any DNA word | its page, `bioinfo2.ugr.es/gCluster/` | over HTTPS the page presents an expired TLS certificate; over HTTP it returns 500 (HTTP 200 on 2026-12-10) | not reachable |
| GenomeCluster | [CpGcluster](#cpgcluster-hackenberg-et-al-2006), generalized to any DNA word | [bioinfoUGR/genomecluster](https://github.com/bioinfoUGR/genomecluster) (Java) | last commit 2014-08-29; no license file | not run; the CpGcluster method is compared through CpGcluster.pl, the authors' own script |
| CpG-Islander | uses makeCGI | [bioinf/CpG-Islander](https://github.com/bioinf/CpG-Islander) (R scripts, GPL-2.0) | last commit 2014-02-27 | depends on makeCGI |
| CpGislandDB | precomputed CpGcluster islands (a database, not a tool) | `http://bioinfo2.ugr.es/CpGislandDB/` | HTTP 500 | not a tool, and not reachable |

## Software used to run the comparisons

- Snakemake 9.27.2, the workflow (`workflow/Snakefile`):
  <https://snakemake.github.io/>
- hyperfine 2.0.0, the timings of `reports/bench-hg38.md`:
  <https://github.com/sharkdp/hyperfine>
- bedtools 2.31.1, interval operations: <https://bedtools.readthedocs.io/>
- samtools 1.22.1, FASTA indexes: <https://www.htslib.org/>
- conda environments with lock files for each tool: `envs/`
