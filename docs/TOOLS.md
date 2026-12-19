# Tools: versions, sources and maintenance facts

Pins and checksums live in `config/tools.yaml`; environments in `envs/`.
Every fact below was checked on **2026-12-10** (GitHub API, HTTP and FTP
listings) unless another date is given. "Last commit" is the newest commit on
the default branch.

## In the comparison

| tool | pinned | license | last release | last commit | open issues | source |
|---|---|---|---|---|---|---|
| cpgisle | 0.3.2 (release binary, `SHA256SUMS` verified; 0.3.1 until 2026-12-18) | MIT | v0.3.2, 2026-12-18 (as of 2026-12-18) | 2026-12-18 (as of 2026-12-18) | 0 (as of 2026-12-18) | [bx-dojo/cpgisle](https://github.com/bx-dojo/cpgisle) |
| UCSC `cpg_lh` | unversioned binary, SHA-256 `fb68bfca…` | UCSC (kent) terms | none (binary `Last-Modified` 2026-11-23) | n/a | n/a | [hgdownload](https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/) |
| CpGcluster.pl | 2.0 (11/30/11), commit `248b42d` | none stated in the repository | none | 2014-08-30 (the only content commit; the repository was last pushed 2017-07-26) | 1 ([#2](https://github.com/bioinfoUGR/cpgcluster/issues/2), "cannot open file", 2018-03-08, no reply) | [bioinfoUGR/cpgcluster](https://github.com/bioinfoUGR/cpgcluster) |
| CpGIScan | 1.0 Linux binary, commit `931ce17` | GPL-2.0 | none (binaries committed in `bin/`) | 2017-03-03 | 0 | [jianzuoyi/CpGIScan](https://github.com/jianzuoyi/CpGIScan) |
| marceelrf/cpg | 0.3.1 release binary | MIT | v0.3.1, 2026-10-21 | 2026-10-21 | 1 ([#2](https://github.com/marceelrf/cpg/issues/2), roadmap) | [marceelrf/cpg](https://github.com/marceelrf/cpg) |
| EMBOSS (`newcpgreport`, `cpgreport`, `cpgplot`, `newcpgseek`) | 6.6.0.0 (bioconda `emboss=6.6.0`) | GPL | 6.6.0 (the FTP's `emboss-latest.tar.gz` is dated 2016-07-13; the SourceForge front page still announces 6.5.0, 2012-07-15) | n/a | n/a | [emboss.sourceforge.net](https://emboss.sourceforge.net/), [FTP](ftp://emboss.open-bio.org/pub/EMBOSS/) |
| CpGProD | Linux binary dated 2001-09-07, SHA-256 `5fec382c…` (32-bit i386) | not stated | none named; FTP files dated 2001 | n/a | n/a | [page](https://doua.prabi.fr/software/cpgprod) ("Last modification on Sept 2022"), [FTP](ftp://pbil.univ-lyon1.fr/pub/mol_phylogeny/cpgprod/) |
| CPGIFinder | commit `8ea67de` (2020-01-21), script SHA-256 `e8af4c53…` | GPL-3.0 | none | 2020-01-21 (17 commits, all on 2020-01-20/21) | 0 | [Jearce/CPGIFinder](https://github.com/Jearce/CPGIFinder) |
| makeCGI (since 2026-12-19; hg38 chr21 and the probes) | 1.0, archived tarball (file dated 2008-12-24), SHA-256 `715c3248…` | none declared (DESCRIPTION `License:` empty) | 1.0 is the only version archived; 1.1 and 1.2 are linked from the archived page but not archived | n/a | n/a | [archived page, 2010](http://web.archive.org/web/20100621072227/http://rafalab.jhsph.edu/CGI/) (the original page presents a TLS certificate for another host, as of 2026-12-19) |

Notes:

- The binaries for `cpg_lh`, CpGIScan, marceelrf/cpg and CpGcluster.pl
  are byte-identical to the ones used in the cpgisle validation
  (`docs/cpgisle-0.3.1/`), so those results carry over to these pins.
- marceelrf/cpg 0.3.1 has `finder --algorithm slidingwindow|runningsum`
  (default `slidingwindow`); the `runningsum` mode is described in issue #2
  as the "Tablebrowser strategy". The earlier comparison only ran
  `slidingwindow`.
- **makeCGI** (excluded 2026-12-12; in the comparison since 2026-12-19,
  user decision, on hg38 chr21 and the probes; setup and limitations in
  `reports/tools.md`, makeCGI). 2026-12-19: the README and the two example
  scripts were retrieved from the Internet Archive (`config/tools.yaml`)
  and give the settings; makeCGI runs on R 4.4.3 with the two build-time
  additions below and a run-time shim for the `R_tabulate` entry point
  that R 3.0.0 replaced (`scripts/makecgi_shim.R`), checked bin by bin
  against independent counts (`results/makecgi/hg38_chr21_count_check.tsv`).
  hg38 chr21: 2 min 28 s and 2.0 GB peak memory per run (a single
  `/usr/bin/time` run on 2026-12-19, not a benchmark). The workflow's
  environment (`.snakemake/conda/`, built from `envs/makecgi.yaml` on
  2026-12-19) differs from `envs/makecgi.lock.txt` in 29 builds
  (compilers, system libraries, Python, `r-curl`); R 4.4.3 and every
  Bioconductor package are the locked builds.
  Earlier notes (2026-12-10 to 2026-12-12): the original page `rafalab.jhsph.edu/CGI/` answers with a TLS
  certificate for another host (2026-12-10); the Internet Archive records it
  returning 404 from 2021-01-18. makeCGI was in Bioconductor at some point
  (Bioconductor's download statistics page says it "doesn't belong to the
  current release or devel version of Bioconductor anymore"). The only
  retrievable tarball, 1.0 (archived 2010-06-21, file dated 2008-12-24),
  stops on R 4.4 with `ERROR: a 'NAMESPACE' file is required`. The archived
  page also lists the authors' precomputed islands (hg19, mm9, danRer6 and
  others), which are retrievable from the Internet Archive.
  Its DESCRIPTION declares no license (`License:` empty).
  2026-12-11: `scripts/install_makecgi.sh` installs it on R 4.4.3 with two
  build-time additions and no change to the package files: a generic
  NAMESPACE (load the compiled code, export everything, import BSgenome),
  and an empty `R_ext/RConverters.h` on the include path (its C code
  includes this header, which current R no longer ships; observed from the
  compiler error). gcc 16 compiles it without warnings, so nothing from that
  header is used, and the package loads (49 objects). Not run yet: the
  archived README (2010 snapshot) describes three steps (`count.CG`,
  `calc.postprob`, `makeCGI`) configured through `.CGIoptions`, but the
  settings are documented only in the example scripts of `test-celegans.tgz`
  and `test-ecoli.tgz`. The 2010 snapshot of the page lists precomputed
  islands for hg18 and mm8 (and 9 other species); the 2015 snapshot lists
  hg19, mm9 and danRer6.

- **CpGProD** (added for evaluation 2026-12-12, user request; kept 2026-12-13, user decision): Ponger &
  Mouchiroud, Bioinformatics 18:631–633 (2002). The page documents 500-nt
  windows at step 1, moving-average GC above 0.5 and CpG o/e greater than
  0.6, islands "longer than 500 nucleotides", islands less than 200 nt
  apart joined, o/e = CpG·(A+C+G+T)/(C·G), and RepeatMasker-masked input.
  The FTP site also holds the C source (`src/`, `src_CGI/`), not read
  (clean-room rule). The Linux binary is a 32-bit i386 ELF from 2001; it
  runs on this machine with the 32-bit libc (`/lib32`) and reproduces the
  authors' example output byte for byte. Its `length` column counts A, C,
  G and T only (N excluded), consistent with its o/e formula. chr21: 8.6 s,
  48 MB. It does not overwrite an existing output file: it asks "erase the
  file … (y/n)[n]" on stdout and, with no answer on stdin, keeps the file,
  computes nothing and exits with status 0 (observed 2026-12-16; the
  workflow deletes the output before each run).
- **CPGIFinder** (added for evaluation 2026-12-12, user request; kept 2026-12-13, user decision): a Python
  8-state HMM with Viterbi decoding "as described by Durbin et al"
  (README), no releases, no publication. Its parameter files
  (`probability_matricies/`, data, read) are not Durbin's Table 3.1: their
  own transition table, in which the island chain is entered only through
  `C+` and left only through `G+`, so islands start with C and end with G.
  cpgisle `hmm` (two-state form of Durbin's model) cannot express these
  parameters, so this is a comparison of two HMM detectors, not a fidelity
  test. Output: 1-based inclusive `#SequenceID Start End`. Time and memory
  are linear in sequence length: 31.5 s and 155 MB per Mb on 1 and 4 Mb of
  chr21, 598–613 s and 2.9 GB on its largest N-free piece (18.8 Mb), that is
  about 32 s and 157 MB per Mb. Whole chromosomes as one record would need
  about 38 GB for chr1, beyond this machine's 30 GB. Split at N runs
  (`scripts/cpgifinder_genome.py`, rule `cpgifinder_genome`), the largest
  hg38 piece is 131 Mb (chr4, about 21 GB), so whole genomes run piece by
  piece within a memory budget; on chr21 this gives the same 1,444 islands
  as the `cpgifinder_split` run. hg38 (all 455 sequences, 1,649 pieces,
  3,049 Mb; 2026-12-13 to 2026-12-16, 22 GB budget, 8 jobs): every piece
  finished with exit 0; 78,374 islands (72,201 on the primary chromosomes,
  48.9 Mb); the 1,444 chr21 islands equal the chr21 run. Peak memory
  18.7 GiB (chr4, 131.2 Mb); on the 68 pieces over 10 Mb, 153–160 MB and
  29.8–34.9 s per Mb; 27.2 h summed over pieces. These are single runs with
  up to 8 pieces in parallel, not benchmarks
  (`results/cpgifinder/hg38_genome_pieces.tsv`). The run was interrupted
  once (laptop suspended and reset, 2026-12-14 02:02) and resumed from the
  finished pieces; the 99 piece outputs written after the suspend were
  rerun, and the 66 of them that were not empty were identical.

## Checked, not in the comparison

Rechecked on 2026-12-19: `reports/tools.md`, "Checked, not compared"
(CgiHunter's host no longer resolves; gCluster's page presents an expired
TLS certificate and returns HTTP 500 over HTTP).

| tool | status on 2026-12-10 | link |
|---|---|---|
| CgiHunter (Bock et al.) | `cgihunter.bioinf.mpi-inf.mpg.de` does not answer (no HTTP response); the Internet Archive holds only the front page (last 2019-12-06) and no download | [archived front page](https://web.archive.org/web/2019/https://cgihunter.bioinf.mpi-inf.mpg.de/) |
| CpGislandDB | HTTP 500 | http://bioinfo2.ugr.es/CpGislandDB/ |
| gCluster | page answers (HTTP 200, redirects to `alu.ugr.es`) | https://bioinfo2.ugr.es/gCluster/ |
| GenomeCluster | last commit 2014-08-29, no license file | [bioinfoUGR/genomecluster](https://github.com/bioinfoUGR/genomecluster) |
| CpGIE | `bioinfo.hku.hk/cpgieintro.html` returns 404 | |
| CpG-Islander | last push 2014-02-27, GPL-2.0, R scripts that use makeCGI | [bioinf/CpG-Islander](https://github.com/bioinf/CpG-Islander) |

## Helpers (not compared)

From `envs/workflow.yaml`: Snakemake 9.27.2, hyperfine 2.0.0, bedtools
2.31.1, samtools 1.22.1, Python 3.12. `envs/cpgcluster.yaml`: Perl 5.32.1.
`envs/makecgi.yaml`: R 4.4.3 with Biostrings and BSgenome.
