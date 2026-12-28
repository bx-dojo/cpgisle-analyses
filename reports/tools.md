# The tools compared

What each tool in these comparisons is, the method it implements, how it
is run here and where to find it.

In short:
- Eight tools are compared, in 22 runs. cpgisle is the only one with all five
  published methods; each other tool has one or two.
- All of them read plain FASTA. Only cpgisle also reads compressed FASTA and
  UCSC 2bit, the forms in which UCSC distributes genomes.
- Twelve more tools were considered and left out, each with
  [the reason](#checked-not-compared).

## The tools

Every tool is run on the same input files with its documented defaults and,
where those differ from the published method, also with thresholds matched
to cpgisle's; both are reported. The behaviour of the other tools was
observed by running them as black boxes: their source code was not read.
Where a tool's output departs from its own documentation or from the
published method, the entry in `docs/DEFECTS.md` gives a minimal input
that reproduces it.

| tool | version | license | runs here ¹ |
|---|---|---|---:|
| [cpgisle](#cpgisle) | 0.5.1 release binary | MIT | 6 |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | unversioned binary ² | UCSC (kent) terms | 1 |
| [CpGcluster.pl](#cpgclusterpl) | 2.0, commit `248b42d` | none stated | 1 |
| [CpGIScan](#cpgiscan) | 1.0 Linux binary | GPL-2.0 | 2 |
| [marceelrf/cpg](#marceelrfcpg) | 0.3.1 release binary | MIT | 3 |
| [EMBOSS](#emboss) | 6.6.0 (bioconda) | GPL | 6 |
| [CpGProD](#cpgprod) | Linux binary of 2001 ² | not stated | 1 |
| [CPGIFinder](#cpgifinder) | commit `8ea67de` | GPL-3.0 | 2 |

1. The runs, as named in `config/runs.yaml`: cpgisle `cpgisle.ucsc`,
   `cpgisle.ggf`, `cpgisle.ggf_reevaluate`, `cpgisle.takai_jones`,
   `cpgisle.cpgcluster`, `cpgisle.hmm`; `cpg_lh`; `cpgcluster_pl`;
   CpGIScan `cpgiscan.defaults`, `cpgiscan.ggf`; marceelrf/cpg
   `marceelrf.gardiner`, `marceelrf.takai`, `marceelrf.gardiner_runningsum`;
   EMBOSS `emboss.newcpgreport`, `emboss.newcpgreport_w200`,
   `emboss.cpgplot`, `emboss.cpgplot_w200`, `emboss.cpgreport`,
   `emboss.newcpgseek`; `cpgprod`; CPGIFinder `cpgifinder`,
   `cpgifinder_split`.
2. Without a version number, so identified by its SHA-256 checksum.

## Methods supported by each tool

Each column is a method described under [The methods](#the-methods). A cell
says how the tool selects the method: a command or option, and "default"
when the tool uses it without options. "Criteria" means the tool applies
the method's thresholds within its own search procedure, which may differ
from the one the paper describes. The last column holds methods of the
tool's own that none of the papers describes.

| tool | [GGF](#gardiner-garden-and-frommer-1987) | [Takai–Jones](#takai-and-jones-2002) | [UCSC](#ucsc-running-score) | [CpGcluster](#cpgcluster-hackenberg-et-al-2006) | [HMM](#hidden-markov-model-durbin-et-al-1998) | own method |
|---|---|---|---|---|---|---|
| [cpgisle](#cpgisle) | `detect ggf` | `detect takai-jones` | `detect ucsc` | `detect cpgcluster` | `detect hmm` ¹ | |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | | | default ² | | | |
| [CpGcluster.pl](#cpgclusterpl) | | | | default ³ | | |
| [CpGIScan](#cpgiscan) | criteria, by options ⁴ | criteria, default | | | | |
| [marceelrf/cpg](#marceelrfcpg) | criteria, default ⁵ | criteria, `--criteria takai` | | | | `--algorithm runningsum` |
| [EMBOSS](#emboss) `newcpgreport`, `cpgplot` | criteria, default ⁶ | | | | | |
| [EMBOSS](#emboss) `cpgreport`, `newcpgseek` | | | | | | running sum ⁷ |
| [CpGProD](#cpgprod) | | | | | | 500-nt windows ⁸ |
| [CPGIFinder](#cpgifinder) | | | | | 8 states, default ⁹ | |

1. The two-state form, with Durbin's tables.
2. The program behind the UCSC tables.
3. The authors' script.
4. `--length 200 --gcc 50 --oe 0.6`.
5. `--criteria gardiner`.
6. Over a moving window.
7. A running-sum score, without composition criteria.
8. GC above 0.5 and obs/exp above 0.6 in 500-nt windows; islands longer than
   500 nt.
9. With its own parameters.

## The methods

The published methods the tools implement.

### Gardiner-Garden and Frommer (1987)

A CpG island defined by its base composition: at least 200 bp with GC
content of at least 50% and an observed to expected CpG ratio above 0.6,
where obs/exp = CpG·L/(C·G). *J Mol Biol* 196:261–282,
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
<https://doi.org/10.1007/s00335-009-9222-5>. Implemented by makeCGI
([Checked, not compared](#checked-not-compared)); cpgisle does not
implement it.

## cpgisle

A multithreaded command-line program and Rust library for CpG island
detection, with the methods above behind one interface: `ucsc`, `ggf`
(Gardiner-Garden and Frommer), `takai-jones`, `cpgcluster` and `hmm`. It
also annotates shores and shelves and has a browser version. It is the
subject of these comparisons: each of its methods is compared with the
original tool for that method, where one exists, and with the published
description. `ggf` joins the qualifying windows; with `--reevaluate`
(run `cpgisle.ggf_reevaluate`) the ends of each joined region are then
trimmed until the whole region passes the criteria. The exploratory runs of
the [Reference sets](refsets.md) page also use `ggf` and `takai-jones`
without their GC criterion (`config/runs_exploratory.yaml`).

- Source: <https://github.com/bx-dojo/cpgisle>
- Documentation: <https://bx-dojo.github.io/cpgisle/>; the specification
  of each method, as of the release the validation was checked against, is
  in `docs/cpgisle-0.3.1/ALGORITHMS.md`.

## UCSC `cpg_lh`

The program that makes the UCSC CpG Islands tables (`cpgIslandExt`), run
here as the reference for cpgisle `ucsc`. UCSC publishes it as a
precompiled binary without a version number, so its SHA-256 is pinned.
Related entries in `docs/DEFECTS.md`: `ucsc-oe-single-precision`,
`ucsc-gc50-text`, `ucsc-gcnum`, `ucsc-iupac-shift`.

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
content and obs/exp. Its defaults are the Takai–Jones values (500 bp, 55%,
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
`newcpgreport` and `cpgplot` compute GC content and obs/exp over a moving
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
500-nt windows with moving-average GC above 0.5 and obs/exp above 0.6, islands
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
(`scripts/cpgifinder_genome.py`). It reads only uncompressed FASTA with
one record of uppercase A, C, G and T per file ([Input and output
formats](#input-and-output-formats)), so it runs on a genome only with
the input prepared this way. Its script is not changed, as rule 2 of
[Checked, not compared](#checked-not-compared) requires. Its model differs
from cpgisle `hmm`, so this compares two HMM detectors rather than testing
fidelity to one method. Related entries: `cpgifinder-n-lowercase`,
`cpgifinder-multi-record`.

- Source: <https://github.com/Jearce/CPGIFinder>

## Input and output formats

What each tool reads and writes. Each tool first ran on two small test
sequences (the synthetic probes `p01_single` and `p06_len500`), one plain
uppercase FASTA file each; its islands there are the expected result. The
same sequences were then given to it in other forms, and "yes" below
means it still reported the expected islands. For EMBOSS, `newcpgreport`
was tested; its four programs read sequences in the same way.

Tested on 2026-12-19; code
`scripts/format_probe.py`, result `results/formats/inputs.tsv`.

### Input files

The same two records in one FASTA file, that file compressed with gzip,
the records as a UCSC 2bit file (written by the script; cpgisle reads it
with the expected islands), and the FASTA file on standard input (`-`, or
`stdin` for EMBOSS, its documented name).

| tool | multi-record FASTA | gzip FASTA | UCSC 2bit | standard input | inputs it documents |
|---|---|---|---|---|---|
| [cpgisle](#cpgisle) | yes | yes | yes | yes | FASTA, compressed, indexed; 2bit ¹ |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | yes | no: segmentation fault | no: segmentation fault | no: prints its usage | "fasta sequence" |
| [CpGIScan](#cpgiscan) | yes | no: exit 0, no islands | no: exit 0, no islands | no: exit 0, no output | "FASTA or multi-FASTA format" |
| [marceelrf/cpg](#marceelrfcpg) | yes | no: error | no: error | no: error | "Input FASTA file" |
| [EMBOSS](#emboss) | yes | no: error | no: error | yes | the formats EMBOSS reads ² |
| [CpGcluster.pl](#cpgclusterpl) | no: one sequence ³ | no: no output | no: no output | not applicable ⁴ | a directory of FASTA files ⁵ |
| [CPGIFinder](#cpgifinder) | no: exit 0, no islands ⁶ | no: exit 0, no islands | no: exit 0, no islands | no: error | "one or more FASTA files" |
| [CpGProD](#cpgprod) | yes | no: exit 0, no islands | no: exit 0, no islands | no: exit 0, no output | FASTA, masked ⁷ |

1. FASTA with several records and any line length; compressed with gzip,
   bgzip, bzip2, xz or zstd; indexed FASTA (`.fai`, `.gzi`); UCSC 2bit;
   several files per run (user guide of 0.5.1).
2. `seqall`.
3. It reads the file as one sequence: the second island at 6305–6801
   instead of 2000–2496 of its own record.
4. It takes a directory.
5. "Directory containing sequence files in FASTA format".
6. `cpgifinder-multi-record`.
7. Masked by RepeatMasker. It cannot open files of 2 GiB or more
   (`cpgprod-2gib`).

### Letters in the sequence

The first probe (one record, island at 1996–2296) in lowercase, with
bases 501–510 replaced by N, and with the same bases replaced by the IUPAC
codes `RYKMSWBDHV`, each compared with the unchanged probe. This tests
whether a tool reads the letters, not how it treats N inside an island
(the N run test on the [Tool differences](diff-chr21.md#synthetic-probes)
page does that).

| tool | lowercase | N | other IUPAC codes |
|---|---|---|---|
| [cpgisle](#cpgisle) | yes | yes | yes ¹ |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | yes | yes | no: island moved ² |
| [CpGIScan](#cpgiscan) | yes | yes | yes |
| [marceelrf/cpg](#marceelrfcpg) | yes | yes | yes |
| [EMBOSS](#emboss) | yes | yes | yes |
| [CpGcluster.pl](#cpgclusterpl) | yes | yes | yes |
| [CPGIFinder](#cpgifinder) | no: `KeyError: 't'` | no: `KeyError: 'N'` ³ | no: `KeyError: 'R'` |
| [CpGProD](#cpgprod) | yes | yes | yes |

1. Documented: every letter other than A, C, G and T is N.
2. Each code is dropped with a warning, so the island moved 10 bp
   (`ucsc-iupac-shift`).
3. `cpgifinder-n-lowercase`.

Findings:
- **Plain FASTA**: every tool reads an uncompressed file with one record of
  uppercase A, C, G and T. CPGIFinder reads nothing else (several such files
  per run work).
- **Compressed files**: only cpgisle reads them. UCSC distributes genomes as
  `hg38.fa.gz` and `hg38.2bit`, Ensembl as gzip FASTA; for the other tools
  they have to be decompressed first.
- **Silent failures**: CpGIScan, CPGIFinder and CpGProD exit with status 0 on
  input they cannot read, so a pipeline sees no error.

For the comparisons every tool gets the same uncompressed, uppercased FASTA
(the assemblies used contain no other IUPAC codes). CpGcluster.pl gets one
file per record and CPGIFinder one file per N-free piece (see
[CpGcluster.pl](#cpgclusterpl) and [CPGIFinder](#cpgifinder)).

In short: only cpgisle reads compressed FASTA and 2bit, and only cpgisle
and EMBOSS read standard input.

### Output files

| tool | output formats | coordinates | values per island |
|---|---|---|---|
| [cpgisle](#cpgisle) | BED, UCSC table, TSV, GFF3, JSON, NDJSON ¹ | 0-based half-open ² | length, counts, GC, obs/exp, score ³ |
| [UCSC `cpg_lh`](#ucsc-cpg_lh) | one tab-separated layout ⁴ | 1-based inclusive | CpG count, GC %, obs/exp |
| [CpGIScan](#cpgiscan) | GFF (`-G`), "fields output" (`-F`) | 1-based inclusive | length, GC %, obs/exp, CpG count |
| [marceelrf/cpg](#marceelrfcpg) | table (default), TSV, JSON, BED | 0-based half-open | length, CpG count, GC %, obs/exp |
| [EMBOSS](#emboss) | feature tables, reports ⁵ | 1-based inclusive | length, C+G, GC %, obs/exp ⁶ |
| [CpGcluster.pl](#cpgclusterpl) | one table per input file ⁷ | 1-based inclusive | length, CpGs, obs/exp, GC, p-value ⁸ |
| [CPGIFinder](#cpgifinder) | tab-separated, standard output ⁹ | 1-based inclusive | none |
| [CpGProD](#cpgprod) | tab-separated `.CpG` file ¹⁰ | 1-based inclusive | length, GC, obs/exp, skews, promoter ¹¹ |

1. BED6 by default (`--bed-extra` adds the values), the UCSC
   `cpgIslandExt` table layout, TSV with a provenance line, GFF3, JSON and
   NDJSON; the same formats for every algorithm and for shores, shelves and
   open sea; bgzip-compressed when the name ends in `.gz`.
2. GFF3: 1-based inclusive.
3. Length, CpG, C, G, N, GC, CpG fraction, obs/exp, and the score or p-value.
4. Without header; its usage message gives an `awk` command to convert it
   to the UCSC table.
5. `newcpgreport`: EMBL feature table; `cpgplot`: report, feature file
   (`-outfeat`) and plot; `cpgreport`, `newcpgseek`: text reports.
6. `newcpgreport`, without the island's first base (`emboss-first-base`).
7. `<file>_p50_CpGcluster.txt`, without the record name.
8. Length, CpG count, obs/exp, GC %, CpG density and p-value.
9. `#SequenceID Start End`.
10. Its prompts also offer HTML.
11. Length (A, C, G and T only), GC fraction, obs/exp, AT and GC skew,
    promoter probability and strand.

To compare them, `scripts/normalize_output.py` reads 11 layouts of the
other tools (EMBOSS alone has four) into one table with 0-based half-open
coordinates; the audit checks each convention by recomputing every island
from the sequence ([Tool differences](diff-chr21.md#method-of-the-audit)).

In short: cpgisle writes the same formats for every method; each other
tool has its own layout.

## Checked, not compared

Tools that were looked for but are not in the comparison, and why. Status
checked on 2026-12-19 (HTTP requests and the GitHub API), and on 2026-12-29
for CgiHunter, CpGPAP, CpX Hunter and GC-Profile 2.0; the first check, on
2026-12-10, is in `docs/TOOLS.md`.

### Requirements for inclusion

1. **It can be obtained**: a download from a working site, a package
   repository, or the Internet Archive.
2. **It runs as distributed** on current software. Documented installation
   steps and preparation of the input are allowed; changes to the tool's
   code, or to the language runtime it needs, are not, since most users
   could not repeat them. Within this rule: CpGProD's 2001 binary runs with
   the system's 32-bit C library, and CPGIFinder gets its input split at N
   runs, since it stops at the first N (both described above). Outside it:
   makeCGI.
3. **It is a program, not a web form.** A web form cannot be pinned to a
   version, run on the same machine as the other tools, given whole
   genomes, or timed.
4. **It detects islands itself**, and is not covered by a tool already
   compared: precomputed island sets, wrappers of another tool, and
   generalizations of a method that is compared through its authors' own
   program are left out.

makeCGI, which only the Internet Archive still has, was tried on hg38 chr21
and the synthetic probes, and does not meet rule 2.

| tool | method | why not compared |
|---|---|---|
| makeCGI | [Wu et al. (2010)](#wu-et-al-2010) | rule 2: needs changes to run ¹ |
| CgiHunter (Bock et al.) | | rule 1: not obtainable ² |
| CpGIE | sliding window | rule 1: not obtainable ³ |
| CpG Island Searcher (Takai and Jones) | [Takai–Jones](#takai-and-jones-2002) | rule 3: a web form ⁴ |
| MethPrimer | not checked ⁵ | rule 3: a web form ⁶ |
| gCluster | [CpGcluster](#cpgcluster-hackenberg-et-al-2006), any DNA word | rule 3: a web form ⁷ |
| GenomeCluster | [CpGcluster](#cpgcluster-hackenberg-et-al-2006), any DNA word | rule 4: method compared ⁸ |
| CpG-Islander | uses makeCGI | rule 4: a wrapper ⁹ |
| CpGislandDB | precomputed CpGcluster islands | rule 4: a database ¹⁰ |
| CpGPAP | complementary particle swarm and genetic algorithms | rule 1: not obtainable ¹¹ |
| CpX Hunter | [Takai–Jones](#takai-and-jones-2002), also for CpA, CpT and CpC | rule 3: a web form ¹² |
| GC-Profile 2.0 | windowless segmentation by CpG content | rule 3: a web form; an unlisted program not tested ¹³ |

Where each can be obtained and its status on 2026-12-19 (2, 11, 12 and 13:
2026-12-29):

1. Version 1.0 (2008) from the Internet Archive
   ([page of 2015-08-12](http://web.archive.org/web/20150812225631/http://rafalab.jhsph.edu:80/CGI/)).
   The original page `rafalab.jhsph.edu/CGI/` presents a TLS certificate
   for `biostat.jhsph.edu`; `bioconductor.org/packages/makeCGI/` leads to
   Bioconductor's list of removed packages, which does not name it. On
   R 4.4 it installs only with two additions to the package
   (`scripts/install_makecgi.sh`), and it runs only with a substitute for
   an R routine removed in R 3.0.0 (trial of 2026-12-19, `docs/TOOLS.md`).
2. The host `cgihunter.bioinf.mpi-inf.mpg.de` does not resolve. The program
   was given out through a request form. The Internet Archive holds that form
   ([2020-11-25](https://web.archive.org/web/20201125024237/https://cgihunter.bioinf.mpi-inf.mpg.de/download.php)),
   the manuals and precomputed islands for hg18 and mm9, but no program
   file; its last copy of the front page is of
   [2025-01-18](https://web.archive.org/web/20250118225748/https://cgihunter.bioinf.mpi-inf.mpg.de/).
3. No download found. `bioinfo.hku.hk/cpgieintro.html` returns HTTP 404.
4. Its web form, `cpgislands.usc.edu`: over HTTP it redirects to HTTPS,
   where the TLS handshake fails (`unrecognized name`), so it is not
   reachable either. The Takai–Jones criteria are compared through
   cpgisle, CpGIScan and marceelrf/cpg.
5. CpG island prediction beside primer design; the method was not checked.
6. Its web form, `www.urogene.org/methprimer/`, which redirects to
   <https://methprimer.com/>. The page answers (HTTP 200) and offers "CpG
   island Prediction"; no download found on it.
7. Its web form, `bioinfo2.ugr.es/gCluster/`: over HTTPS the page presents
   an expired TLS certificate; over HTTP it returns 500 (HTTP 200 on
   2026-12-10), so it is not reachable either.
8. [bioinfoUGR/genomecluster](https://github.com/bioinfoUGR/genomecluster)
   (Java); last commit 2014-08-29; no license file. The CpGcluster method
   is compared through CpGcluster.pl, the authors' own script.
9. [bioinf/CpG-Islander](https://github.com/bioinf/CpG-Islander) (R
   scripts, GPL-2.0); last commit 2014-02-27. A wrapper of makeCGI, which
   is not compared (rule 2).
10. `http://bioinfo2.ugr.es/CpGislandDB/`, HTTP 500: a database, not a
    tool, and not reachable either.
11. [Chuang et al. (2012)](https://doi.org/10.1186/1471-2156-13-13): a web
    platform with two algorithms of its own (CPSO and CGA) beside CpGPlot,
    CpGProD and CpGIS. The paper says "A stand-alone version is also
    available for download", but gives no other address for it than the
    platform's, `bio.kuas.edu.tw/CpGPAP/` and `140.127.113.93/CpGPAP/`,
    where connections time out. The Internet Archive holds only "not found"
    answers (HTTP 404, 2016) for these addresses, and the article's one
    additional file is a text document. No copy found elsewhere.
12. [Bartas et al. (2025)](https://doi.org/10.1016/j.jbc.2025.108537). Its
    web form, <https://bioinformatics.ibp.cz/#/analyse/cpg>, answers, with a
    programming interface to the same server; sequences are uploaded to it.
    The paper names `git.pef.mendelu.cz/bioinformatics/` for the source code
    of the server, where connections time out. The Takai–Jones criteria are
    compared through cpgisle, CpGIScan and marceelrf/cpg.
13. [Lai and Gao (2022)](https://doi.org/10.1093/bioinformatics/btab864). Its
    web form, <https://tubic.org/CpG-Profile/public/index.php>, answers; its
    defaults are the Gardiner-Garden and Frommer values (200 bp, 50%, 0.6),
    it can exclude Alu repeats with RepeatMasker, and it takes files of up
    to 100 Mb, less than the larger human chromosomes. Its
    [download page](https://tubic.org/CpG-Profile/public/index.php/download)
    offers GC-Profile 1.0 only, which segments by GC content and does not
    report CpG islands. The site also serves a Linux and a Windows program
    for CpG islands, of 2021-04-29, before the paper; the page's links to
    them are disabled, so visitors do not see them. The Linux program was
    not run, so rule 2 is not tested.

CpGProD also has a web server, which its page describes as "useful for a
small dataset"; CpGProD is compared through its standalone binary.

## Software used to run the comparisons

- Snakemake 9.27.2, the workflow (`workflow/Snakefile`):
  <https://snakemake.github.io/>
- hyperfine 2.0.0, the timings of the [Speed and memory](bench-hg38.md) page:
  <https://github.com/sharkdp/hyperfine>
- bedtools 2.31.1, interval operations: <https://bedtools.readthedocs.io/>
- samtools 1.22.1, FASTA indexes: <https://www.htslib.org/>
- conda environments with lock files for each tool: `envs/`

## Setup and reproduction

Date: 2026-12-18, tables added 2026-12-19. Versions, checksums and
download sources are pinned in `config/tools.yaml`; licenses and
maintenance facts (last release, last commit, open issues, each with the
date it was checked) are in `docs/TOOLS.md`. The command of every run is
in `config/runs.yaml`. The input tests are rerun with
`python3 -I scripts/format_probe.py results/formats/inputs.tsv` once the
workflow has installed the tools.
