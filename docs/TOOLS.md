# Tools: versions, sources and maintenance facts

Pins and checksums live in `config/tools.yaml`; environments in `envs/`.
Every fact below was checked on **2026-12-10** (GitHub API, HTTP and FTP
listings) unless another date is given. "Last commit" is the newest commit on
the default branch.

## In the comparison

| tool | pinned | license | last release | last commit | open issues | source |
|---|---|---|---|---|---|---|
| cpgisle | 0.5.1 (release binary, `SHA256SUMS` verified; 0.5.0 until 2026-12-25) | MIT | v0.5.1, 2026-12-25 (as of 2026-12-25) | 2026-12-25 (as of 2026-12-25) | 0 (as of 2026-12-25) | [bx-dojo/cpgisle](https://github.com/bx-dojo/cpgisle) |
| UCSC `cpg_lh` | unversioned binary, SHA-256 `fb68bfca…` | UCSC (kent) terms | none (binary `Last-Modified` 2026-11-23) | n/a | n/a | [hgdownload](https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/) |
| CpGcluster.pl | 2.0 (11/30/11), commit `248b42d` | none stated in the repository | none | 2014-08-30 (the only content commit; the repository was last pushed 2017-07-26) | 1 ([#2](https://github.com/bioinfoUGR/cpgcluster/issues/2), "cannot open file", 2018-03-08, no reply) | [bioinfoUGR/cpgcluster](https://github.com/bioinfoUGR/cpgcluster) |
| CpGIScan | 1.0 Linux binary, commit `931ce17` | GPL-2.0 | none (binaries committed in `bin/`) | 2017-03-03 | 0 | [jianzuoyi/CpGIScan](https://github.com/jianzuoyi/CpGIScan) |
| marceelrf/cpg | 0.3.1 release binary | MIT | v0.3.1, 2026-10-21 | 2026-10-21 | 1 ([#2](https://github.com/marceelrf/cpg/issues/2), roadmap) | [marceelrf/cpg](https://github.com/marceelrf/cpg) |
| EMBOSS (`newcpgreport`, `cpgreport`, `cpgplot`, `newcpgseek`) | 6.6.0.0 (bioconda `emboss=6.6.0`) | GPL | 6.6.0 (the FTP's `emboss-latest.tar.gz` is dated 2016-07-13; the SourceForge front page still announces 6.5.0, 2012-07-15) | n/a | n/a | [emboss.sourceforge.net](https://emboss.sourceforge.net/), [FTP](ftp://emboss.open-bio.org/pub/EMBOSS/) |
| CpGProD | Linux binary dated 2001-09-07, SHA-256 `5fec382c…` (32-bit i386) | not stated | none named; FTP files dated 2001 | n/a | n/a | [page](https://doua.prabi.fr/software/cpgprod) ("Last modification on Sept 2022"), [FTP](ftp://pbil.univ-lyon1.fr/pub/mol_phylogeny/cpgprod/) |
| CPGIFinder | commit `8ea67de` (2020-01-21), script SHA-256 `e8af4c53…` | GPL-3.0 | none | 2020-01-21 (17 commits, all on 2020-01-20/21) | 0 | [Jearce/CPGIFinder](https://github.com/Jearce/CPGIFinder) |

Notes:

- The binaries for `cpg_lh`, CpGIScan, marceelrf/cpg and CpGcluster.pl
  are byte-identical to the ones used in the cpgisle validation
  (`docs/cpgisle-0.3.1/`), so those results carry over to these pins.
- marceelrf/cpg 0.3.1 has `finder --algorithm slidingwindow|runningsum`
  (default `slidingwindow`); the `runningsum` mode is described in issue #2
  as the "Tablebrowser strategy". The earlier comparison only ran
  `slidingwindow`.
- **makeCGI** (excluded 2026-12-12, see above): the original page `rafalab.jhsph.edu/CGI/` answers with a TLS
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
  header is used, and the package loads (49 objects). The archived README
  (2010 snapshot) describes three steps (`count.CG`, `calc.postprob`,
  `makeCGI`) configured through `.CGIoptions`; the settings are documented
  only in the example scripts of `test-celegans.tgz` and `test-ecoli.tgz`.
  Trial of 2026-12-19 (hg38 chr21 and the probes, outside the workflow):
  the README and both example tarballs were retrieved from the Internet
  Archive. `count.CG` stops on R 4.4.3 with `"R_tabulate" not available
  for .C()`: it calls an internal R routine that R 3.0.0 replaced (R NEWS
  3.0.0). With a substitute for that call it ran (chr21: 2 min 28 s,
  2.0 GB, one run), its text reader takes a FASTA header as sequence, and
  at a cutoff no bin reaches it stops with an R error instead of reporting
  no islands. **Not included (user decision, 2026-12-19)**: a tool that
  runs on current software only with changes of ours is one most users
  could not run, so it is not compared; the trial's code is in the history
  of `main` (commits `fcce6a4`, `c5da890`, reverted). The 2010 snapshot of the page lists precomputed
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

Rechecked on 2026-12-19: `reports/tools.md`, "Checked, not compared",
which also states the rules for inclusion and the reason for each tool
(CgiHunter's host no longer resolves; gCluster's page presents an expired
TLS certificate and returns HTTP 500 over HTTP). Web tools first checked
on 2026-12-19: CpG Island Searcher (`cpgislands.usc.edu`, TLS handshake
fails) and MethPrimer (`www.urogene.org/methprimer/` redirects to
`methprimer.com`, which answers).

Checked on 2026-12-29 (three tools found by the literature search for the
manuscript of 2026-12-28, and CgiHunter again):

- **GC-Profile 2.0** (Lai and Gao, Bioinformatics 38(6):1738–1740, 2022,
  [doi:10.1093/bioinformatics/btab864](https://doi.org/10.1093/bioinformatics/btab864),
  DOI confirmed at Crossref; full text behind a subscription, not read; the
  facts here are from the abstract and the site).
  `http://tubic.org/GC-Profile2` redirects to
  [the site](https://tubic.org/CpG-Profile/public/index.php) (HTTP 200),
  which calls the CpG island part "CpG-Profile". Its
  [tutorial](https://tubic.org/CpG-Profile/public/index.php/tutorial):
  "a windowless algorithm", defaults 200 bp, 50% and 0.6, RepeatMasker "for
  human", uploads of at most 100 Mb, results kept seven days. It also lists
  precomputed islands ("relaxed GGF criterion"). The
  [download page](https://tubic.org/CpG-Profile/public/index.php/download)
  shows GC-Profile 1.0 only (Windows, Linux, IRIX, CentOS), the segmentation
  by GC content of 2006. Two more links are commented out in its HTML and
  are still served (HTTP 200, `Last-Modified` 2021-04-29):
  `CpGProfile_WIN.rar` (47 543 465 bytes) and `CpGProfile_LINUX.tar.gz`
  (45 796 775 bytes, SHA-256 `2b95fc13…`). The Linux archive holds a 64-bit
  executable `CpG-Profile` (SHA-256 `19df8401…`) and `test.fa`, without a
  readme or a license. It was not run (rule 2 open), and its version relative
  to the published server is not stated. The Internet Archive has no copy of
  the archive.
- **CpGPAP** (Chuang et al., BMC Genetics 13:13, 2012,
  [doi:10.1186/1471-2156-13-13](https://doi.org/10.1186/1471-2156-13-13)).
  License "none for academic users". `bio.kuas.edu.tw` resolves to
  `140.127.113.93`, the paper's other address; connections to it time out
  (ports 80, 443 and 8080), and `bio.nkust.edu.tw` does not resolve. The
  Internet Archive holds three captures under `/CpGPAP`, all HTTP 404 (2016).
  The article's one additional file is a Word document (supplementary
  methods and tables). No GitHub repository found.
- **CpX Hunter** (Bartas et al., J Biol Chem 301(6):108537, 2025,
  [doi:10.1016/j.jbc.2025.108537](https://doi.org/10.1016/j.jbc.2025.108537)).
  "Our tool builds upon the algorithm formulated by Takai and Jones";
  defaults 500 bp, 0.55 (which the paper calls the minimal CX percentage),
  0.65, merge gap 100 bp; sequences up to 2 048 MB. A part of the
  [DNA Analyser server](https://bioinformatics.ibp.cz/) (HTTP 200), with a
  [REST interface](https://bioinformatics.ibp.cz/swagger-ui/index.html). The
  paper gives `https://git.pef.mendelu.cz/bioinformatics/` for the source of
  "the algorithm and web server"; connections time out (ports 80 and 443).
  The client [dna-analyser-ibp](https://github.com/patrikkaura/dna-analyser-ibp)
  (GPL-3.0, last push 2026-04-19) calls the server and does not detect
  islands itself.
- **CgiHunter.** `cgihunter.bioinf.mpi-inf.mpg.de` does not exist in the DNS
  (NXDOMAIN from two public resolvers), so the search result of 2026-12-28
  was a stale index. The Internet Archive holds more than the front page, as
  the table below said until 2026-12-29: the
  [download form](https://web.archive.org/web/20201125024237/https://cgihunter.bioinf.mpi-inf.mpg.de/download.php)
  (name, e-mail address and license agreement), two manuals, and precomputed
  islands for hg18 and mm9 (2009 and 2010), the last front page of
  2025-01-18. No program file is among the archived addresses.

| tool | status on 2026-12-10 | link |
|---|---|---|
| CgiHunter (Bock et al.) | `cgihunter.bioinf.mpi-inf.mpg.de` does not answer (no HTTP response); the Internet Archive holds no program (corrected 2026-12-29, see above) | [archived front page](https://web.archive.org/web/2019/https://cgihunter.bioinf.mpi-inf.mpg.de/) |
| CpGislandDB | HTTP 500 | http://bioinfo2.ugr.es/CpGislandDB/ |
| gCluster | page answers (HTTP 200, redirects to `alu.ugr.es`) | https://bioinfo2.ugr.es/gCluster/ |
| GenomeCluster | last commit 2014-08-29, no license file | [bioinfoUGR/genomecluster](https://github.com/bioinfoUGR/genomecluster) |
| CpGIE | `bioinfo.hku.hk/cpgieintro.html` returns 404 | |
| CpG-Islander | last push 2014-02-27, GPL-2.0, R scripts that use makeCGI | [bioinf/CpG-Islander](https://github.com/bioinf/CpG-Islander) |
| makeCGI (Wu et al. 2010) | excluded 2026-12-12 (user decision: no tools that are only available from the Internet Archive); tried and excluded again 2026-12-19 (user decision: runs on current R only with changes of ours). The original page fails (TLS certificate for another host); only version 1.0 (2008) is archived; see the note below for the install test | [archived page, 2015-08-12](http://web.archive.org/web/20150812225631/http://rafalab.jhsph.edu:80/CGI/) |

## Helpers (not compared)

From `envs/workflow.yaml`: Snakemake 9.27.2, hyperfine 2.0.0, bedtools
2.31.1, samtools 1.22.1, Python 3.12. `envs/cpgcluster.yaml`: Perl 5.32.1.
`envs/makecgi.yaml`: R 4.4.3 with Biostrings and BSgenome.
