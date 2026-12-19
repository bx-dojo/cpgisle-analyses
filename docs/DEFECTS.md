# Defect and difference catalogue

Behaviour of the other tools, observed by running them as black boxes
(clean-room rule: no source was read). Each entry has a minimal input under
`tests/defects/<id>/` (`input.fa`, `cmd.sh`, `observed.txt`);
`scripts/check_defects.sh` reruns all of them with the pinned tools and
reports any change. Tool versions: `config/tools.yaml`.

Kinds:
- **defect**: the output contradicts the tool's own documentation or its own
  other output (a bug, as far as behaviour shows);
- **difference**: the tool works as documented (or undocumented), but not as
  the published method it is compared with; reported as a difference in
  method, not as a bug;
- **open**: a point the published method leaves open, where tools differ.

Coordinates: 1-based inclusive when quoting a tool's own output; otherwise
0-based half-open `[start, end)`, as in BED.

## Summary

| id | tool | kind | one line | found |
|---|---|---|---|---|
| [cpgcluster-dot-path](#cpgcluster-dot-path) | CpGcluster.pl 2.0 | defect | no output, exit status 2 and no message when the input directory path contains a dot | 2026-12-10 |
| [emboss-first-base](#emboss-first-base) | EMBOSS newcpgreport 6.6.0 | defect | printed Sum C+G, Percent CG and ObsExp leave out the island's first base | 2026-12-10 |
| [emboss-cpgplot-nrun](#emboss-cpgplot-nrun) | EMBOSS cpgplot vs newcpgreport 6.6.0 | defect | same definition and parameters, different islands near N runs; cpgplot reports one island across 100 N | 2026-12-10 |
| [emboss-cpgreport-gff-names](#emboss-cpgreport-gff-names) | EMBOSS cpgreport 6.6.0 | defect | with more than one record, the `-outfeat` GFF lists every feature under the first record's name; the text report is correct | 2026-12-17 |
| [emboss-sequence-edges](#emboss-sequence-edges) | EMBOSS newcpgreport, cpgplot 6.6.0 | difference | islands at a sequence start or end are cut short by about 100 bp | 2026-12-10 |
| [cpgiscan-end-plus-one](#cpgiscan-end-plus-one) | CpGIScan 1.0 | defect (probable) | islands end one base after the last qualifying window | 2026-12-10 |
| [cpgiscan-split](#cpgiscan-split) | CpGIScan 1.0 | difference | one qualifying region reported as touching pieces, and partly missed | 2026-12-10 |
| [marceelrf-runningsum](#marceelrf-runningsum) | marceelrf/cpg 0.3.1 | defect | `--algorithm runningsum` misses a clear 300-bp island; on chr21 no island ends with a CpG | 2026-12-10 |
| [marceelrf-extension](#marceelrf-extension) | marceelrf/cpg 0.3.1 | difference | islands extend into CpG-poor flanks while the whole region still passes | 2026-12-10 |
| [cpgcluster-median](#cpgcluster-median) | CpGcluster.pl 2.0 vs cpgisle 0.3.1, 0.3.2 | open | "median" distance: the script takes a value one or two ranks above the median; whole hg38: 208 079 of 208 087 clusters identical, all differences on 8 non-primary contigs; cpgisle keeps the median (decided 2026-12-18) | 2026-12-10 |
| [cpgcluster-n-runs](#cpgcluster-n-runs) | CpGcluster.pl 2.0 vs cpgisle 0.3.1, 0.3.2 | open | the script leaves distances that span an N run (and the start term after a leading N) out of its percentile; danRer11 chr9 with cpgisle 0.3.1: threshold 24 vs 25, 734 vs 866 clusters differ; cpgisle 0.3.2 also leaves those distances out (chr9: all 6 453 identical) | 2026-12-17 |
| [ucsc-oe-single-precision](#ucsc-oe-single-precision) | UCSC `cpg_lh` | defect | islands with obs/exp exactly 0.6 are reported, although the criterion is "> 0.6" | 2026-11-30 (cpgisle), reproduced 2026-12-11 |
| [ucsc-gc50-text](#ucsc-gc50-text) | UCSC CpG Islands track | difference | the track description says GC "50% or greater"; `cpg_lh` and the tables use "> 50%" | 2026-11-30 (cpgisle), reproduced 2026-12-11 |
| [ucsc-gcnum](#ucsc-gcnum) | UCSC CpG Islands tables | defect | `gcNum` is not the C+G count but is computed back from the GC percentage rounded to one decimal | 2026-11-30 (cpgisle), reproduced 2026-12-11 |
| [ucsc-iupac-shift](#ucsc-iupac-shift) | UCSC `cpg_lh` | defect | an IUPAC code other than N is dropped with a warning, so every later coordinate of its sequence moves 1 bp toward the start; exit status 0 | 2026-12-19 |
| [cpgcluster-log-labels](#cpgcluster-log-labels) | CpGcluster.pl 2.0 | defect | the log swaps "Length" and "Length without Ns" | 2026-11-30 (cpgisle), reproduced 2026-12-11 |
| [cpgprod-thresholds](#cpgprod-thresholds) | CpGProD (2001 binary) | difference | documented "above 0.5", "greater than 0.6", "longer than 500"; behaviour is ≥ 0.5, ≥ 0.6, ≥ 500 | 2026-12-12 |
| [cpgprod-2gib](#cpgprod-2gib) | CpGProD (2001 binary) | defect | cannot open an input file of 2 GiB or more: error message on stdout, exit status 0, no output file | 2026-12-17 |
| [cpgifinder-n-lowercase](#cpgifinder-n-lowercase) | CPGIFinder `8ea67de` | defect | stops at the first N or lowercase base, so it cannot read a genome assembly | 2026-12-12 |
| [cpgifinder-multi-record](#cpgifinder-multi-record) | CPGIFinder `8ea67de` | defect | a FASTA file with more than one record: error message on stdout, exit status 0, no islands | 2026-12-12 |

## Entries

### cpgcluster-dot-path

- **Tool**: CpGcluster.pl 2.0 (11/30/11), commit `248b42d`, Perl 5.32.1.
- **Input**: any FASTA; here a 4.3-kb synthetic sequence
  (`tests/defects/cpgcluster-dot-path/input.fa`).
- **Command**: `perl CpGcluster.pl <dir> 50 1E-5`, once with `<dir>` =
  `…/with.dot`, once with `…/nodot` (absolute paths; same file in both).
- **Observed**: with `with.dot`, the script prints its usual progress lines,
  writes no result file and exits with status 2, without an error message.
  With `nodot` it writes `p01_p50_CpGcluster.txt` and its log and exits 0.
- **Expected**: the same result in both directories, or an error message.
- **Impact**: a silent failure; it hit our own workflow (temporary directory
  `…/cpgcluster_pl.out.d.XXXX`). Possibly related to the unanswered issue
  [#2](https://github.com/bioinfoUGR/cpgcluster/issues/2) ("cannot open
  file", 2018-03-08), not verified.

### emboss-first-base

- **Tool**: EMBOSS 6.6.0.0 `newcpgreport` (bioconda `emboss=6.6.0`).
- **Input**: hg38 chr21:5,016,501–5,018,000 (1.5 kb, uppercased;
  `tests/defects/emboss-first-base/input.fa`).
- **Command**: `newcpgreport -sequence input.fa -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 -outfile stdout -auto`
- **Observed**: `CpG island 665..996`, `/size=332`, `/Sum C+G=181`,
  `/Percent CG=54.52`, `/ObsExp=0.78`.
- **Expected** (counted over 665..996, whose first base is C): Sum C+G 182,
  Percent CG 54.82, ObsExp 0.77 (0.7663). The printed values are exactly the
  counts over 666..996 divided by the full length 332 (181, 54.52, 0.7755).
- **Extent**: on chr21 the printed Sum C+G equals the count without the first
  base for every island (2 022 / 2 022 at `-window 200`, 1 180 / 1 180 at the
  default window). The printed values are wrong whenever the first base is C
  or G (1 083 / 2 022 and 643 / 1 180 islands).

### emboss-cpgplot-nrun

- **Tool**: EMBOSS 6.6.0.0 `cpgplot` and `newcpgreport`. Their documentation
  gives the same island definition (averages over 10 windows, GC over 50%,
  obs/exp over 0.6, at least 200 bases).
- **Input**: two 300-bp islands joined by 100 N (`p08_nrun100`, N at
  2301..2400; `tests/defects/emboss-cpgplot-nrun/input.fa`).
- **Command**: both programs with `-window 200 -minlen 200 -minoe 0.6 -minpc 50`.
- **Observed**: `newcpgreport` reports 1928..2281 and 2409..2762;
  `cpgplot` reports one island 1928..2762, across the 100 N.
- **Expected**: the same islands from both programs.
- **Extent**: on chr21 the two programs differ in 4 islands at `-window 200`
  (one extra island in cpgplot, 3 with different ends) and in 2 at the
  default window. Five of these six differences lie within 60 bp of an N
  run; one (the island starting at chr21:41,584,458 or 41,584,470) has no N
  nearby, so N runs are not the only trigger.

### emboss-cpgreport-gff-names

- **Tool**: EMBOSS 6.6.0.0 `cpgreport` (bioconda, `envs/emboss.yaml`).
- **Input**: two records, `first` (22 bp, one CpG) and `second` (24 bp,
  two CpGs) (`tests/defects/emboss-cpgreport-gff-names/input.fa`).
- **Command**: `cpgreport -sequence input.fa -outfile report.txt -outfeat features.gff -auto`.
- **Observed**: the GFF has two features, both in sequence `first`:
  6..19 and 11..12. The text report of the same run lists `first` 11..12
  and `second` 6..19.
- **Expected**: the GFF names each feature after its own record
  (`second` 6..19), as `cpgplot -outfeat` does on the same kind of input.
- **Effect here**: found on a three-record test before the runs on whole
  assemblies (2026-12-17). The workflow now reads the text report
  (`config/runs.yaml`, format `emboss_cpgreport`); on hg38 chr21, mm39
  chr19, danRer11 chr21 and the 25 probes (single records) it gives the
  same islands as the GFF did. Without `-outfeat`, `cpgreport` still writes
  the GFF, as `<first record>.gff` in the working directory (1.4 GB for
  hg19), so the run passes `-outfeat /dev/null`.

### emboss-sequence-edges

- **Tool**: EMBOSS 6.6.0.0 `newcpgreport` (and `cpgplot`, same result).
- **Input**: a 300-bp island at the start (`p09_at_start`, island 1..300)
  and one at the end (`p10_at_end`, island 3001..3300) of a 3.3-kb sequence.
- **Observed**: islands 97..374 and 2930..3195: about 100 bp of each island
  at the sequence edge is not reported. `cpg_lh` reports 2..310 and
  3002..3296.
- **Expected** (GGF windows): every 200-bp window from the edge passes, so
  an island starting at 1 (ending at 3300).
- **Kind**: a consequence of averaging over 10 windows, which the
  documentation describes, but not stated; a difference in method.

### cpgiscan-end-plus-one

- **Tool**: CpGIScan 1.0 (Linux binary, commit `931ce17`).
- **Input**: one 300-bp island in CpG-poor background (`p01_single`).
- **Command**: `cpgiscan --length 200 --gcc 50 --oe 0.6 input.fa`
- **Observed**: `1855 2456 … LENGTH=602` (GFF, 1-based inclusive).
- **Expected**: the union of all 200-bp windows passing GC ≥ 50% and
  O/E > 0.6 (or ≥ 0.6, the same here) is 1855..2455 (cpgisle `ggf`:
  `[1854, 2455)`; independently, `scripts/audit_islands.py`). Base 2456 lies
  in no passing window; CpGIScan's own LENGTH counts it.
- **Extent**: on 19 of the 25 synthetic probes a CpGIScan island ends one
  base after a qualifying region; on the other 6 it ends exactly at the
  region end (p02; p10, at the sequence end) or before it (p04, p06_len499,
  p07_gap100, p07_gap150: split or cut short, see `cpgiscan-split`). On
  chr21, 687 of 6 847 islands end exactly one base after a qualifying region.
- **Kind**: probable off-by-one at the island end. CpGIScan documents no
  procedure, so "probable".

### cpgiscan-split

- **Tool**: CpGIScan 1.0.
- **Input**: a 600-bp block whose 200-bp windows have GC 65% and O/E up to
  exactly 0.65 (`p04_oe065`).
- **Command**: `cpgiscan --length 200 --gcc 50 --oe 0.6 input.fa`
- **Observed**: two touching islands 1931..2138 and 2139..2621.
- **Expected** (GGF windows): one region 1931..2723.
- **Extent**: on chr21, 644 of 6 847 islands touch the next one (none
  overlap); cpgisle `ggf` has none. CpGIScan covers 76.5% of the bases of
  the GGF qualifying windows on chr21.

### marceelrf-runningsum

- **Tool**: marceelrf/cpg 0.3.1 (release binary). `finder --algorithm
  runningsum` is described in the repository's issue
  [#2](https://github.com/marceelrf/cpg/issues/2) as the "Tablebrowser
  strategy" (the UCSC method).
- **Input**: one 300-bp island, GC 80%, in CpG-poor background (`p01_single`).
- **Command**: `cpg finder -i input.fa --output tsv --criteria gardiner --algorithm runningsum`
- **Observed**: no island. `cpg_lh` reports 1996..2296; the sliding-window
  mode of the same tool reports one.
- **Expected**: the island reported by `cpg_lh`.
- **Extent**: on chr21, 1 177 islands; none has the coordinates of a `cpg_lh`
  island (754), every one starts with CG and none ends with CG (a maximal
  scoring segment of the UCSC score must end with a CpG); bp Jaccard with
  `cpg_lh` 0.249. It misses, for example, the 2 970-bp `cpg_lh` island at
  chr21:5,020,208–5,023,177. On 23 of the 25 synthetic probes it reports nothing.

### marceelrf-extension

- **Tool**: marceelrf/cpg 0.3.1, `finder --criteria gardiner` (default
  `--algorithm slidingwindow`).
- **Input**: `p01_single` (island at `[2000, 2300)`, background GC 40%).
- **Observed**: one island `[1854, 2936)`, 1 082 bp, GC 50.0000%: it extends
  481 bp past the last qualifying window into the background, until the
  whole region's GC reaches the 50% limit.
- **Expected** (GGF windows): `[1854, 2455)`.
- **Kind**: difference in method (the README describes seed-and-extend);
  island ends are set by dilution of the whole region, not by the CpG-rich
  sequence. On chr21, 20.5% of its island bases lie outside every GGF
  qualifying window, and 950 of 6 907 islands touch the next one.

### cpgcluster-median

- **Tools**: CpGcluster.pl 2.0 and cpgisle 0.3.1 `detect cpgcluster`;
  cpgisle 0.3.2 (pinned since 2026-12-18) gives the same result.
- **Input**: `p06_len150` (a 150-bp CpG-rich block in 4.15 kb).
- **Observed**: 66 CpG distances (`d = x[i+1] − x[i] − 1`), sorted values
  16, 18, 19 at ranks 33–35. CpGcluster.pl at percentile 50 joins the CpGs
  at 0-based 1981 and 2001 (distance 19): island 1982..2146. cpgisle uses
  the interpolated median 17: island `[2001, 2146)`. cpgisle gives the
  CpGcluster.pl result from `--distance-percentile 53`; CpGcluster.pl gives
  the cpgisle result at percentile 49.
- **The paper**: "median" distance; the convention for an even number of
  distances is not stated. cpgisle's choice is recorded in its
  ALGORITHMS §3 and §7.
- **CpGcluster.pl's rule, inferred from black-box runs** (2026-12-11;
  `scripts/cpgcluster_rule.py`). For CpGs at 0-based positions
  `x_0 < … < x_n` of one sequence, the script sorts m = n + 1 values: the n
  distances `d_i` and `x_0 + 1`, the distance from the sequence start to the
  first CpG. It takes the value at 0-based index `ceil(p·m/100)` (at most
  m − 1) as the threshold, and joins neighbouring CpGs with `d_i ≤`
  threshold. Evidence:
  - sequences with distinct distances 10, 13, 16, … (n = 4 to 66,
    p = 1 to 99): the largest joined distance is always at this index;
  - with a start flank of 5 bp (below every distance) nothing changes; with
    3 000 bp every index moves up by one; with 60 bp only the indices above
    the value 61 move. The end flank has no effect;
  - a distance `D + e` among distances `D` is joined exactly when it is at
    most the threshold value (no offset in the comparison);
  - the rule gives CpGcluster.pl's clusters on `p06_len150` at
    p = 49, 50, 51 and on 98 of 98 random sequences (300–3 000 bp, random
    base composition, p from 1 to 99). Since 2026-12-17 the rule includes
    the treatment of N runs (`cpgcluster-n-runs`), and `cmd.sh` checks it
    on random sequences of which half contain N runs (99 of 99).

  At p = 50 the threshold is therefore not a median: it is the distance one
  or two ranks above it (rank `ceil((n+1)/2) + 1` when the start term is the
  largest value). The start term `x_0 + 1` is a distance to a sequence end,
  not between CpGs; it is left out when an N comes before the first CpG, as
  on a chromosome that starts with a telomere gap (`cpgcluster-n-runs`).
- **Extent on hg38** (`bigZips/hg38.fa.gz`, 455 sequences, uppercased,
  p = 50; workflow targets `results/cpgcluster/hg38_thresholds.tsv` and
  `results/cpgcluster/hg38_per_sequence.tsv`; cpgisle 0.3.2, rerun
  2026-12-18, with the same clusters as 0.3.1): on all 25 primary
  chromosomes (including chrM) the script's threshold equals the
  interpolated median, and both tools report the same 198 445 clusters with
  identical coordinates. The thresholds differ on 102 of the 430 alt,
  random and unplaced contigs (100 against the 0.3.1 median of all
  distances); there both tools report 9 642 clusters, 9 634 identical, and
  the 8 that differ are on 8 of those 102 contigs (none on the 328 contigs
  where the thresholds agree). Whole assembly: 208 079 of 208 087 clusters identical.
  The rule accounts for all 208 087 of the script's clusters
  (`results/cpgcluster/hg38_rule_check.tsv`).
- **Extent on mm39 and danRer11** (2026-12-17, same targets with `mm39`,
  `danRer11`; rerun with cpgisle 0.3.2 on 2026-12-18;
  `reports/species-mm39-danRer11.md`): mm39, 61 sequences: 123 642 of
  123 643 clusters identical; the thresholds differ on 16 sequences (one
  primary, chrM, without effect on its clusters), the one differing
  cluster is on `chrUn_GL456378v1`. danRer11, 1 923 sequences: 189 775 of
  189 927 clusters identical (both tools report 189 927); the thresholds
  differ on 350 sequences, none of them primary, and the 77 sequences with
  a differing cluster are all among these 350. With cpgisle 0.3.1: mm39
  the same counts (thresholds differing on 14, the differing cluster on
  `chrUn_GL456387v1`); danRer11 189 055 identical of 189 927
  (CpGcluster.pl) and 190 060 (cpgisle), thresholds differing on 292,
  among them chr9 by the N runs alone (`cpgcluster-n-runs`). The rule
  accounts for every cluster of the script on both assemblies
  (`results/cpgcluster/{mm39,danRer11}_rule_check.tsv`).
- **Extent on hg19, mm9 and danRer7** (the Bio-CAP assemblies of
  `reports/refsets.md`, `results/cpgcluster/{hg19,mm9,danRer7}_per_sequence.tsv`,
  cpgisle 0.3.2): 203 655 of 203 663 clusters identical (cpgisle
  203 664), 122 350 of 122 351, and 161 581 of 161 647 (cpgisle
  161 640). The thresholds differ on 16, 3 and 370 sequences, the only
  primary one chrM of mm9, and every sequence with a differing cluster is
  among them. With 0.3.1 they also differed on danRer7 chr11 and chr15, by
  the N runs alone.
- **Decided 2026-12-18 by the user**: cpgisle keeps the interpolated median
  (the paper's word, an accepted convention). The script's index rule, with
  its start term, is not a median of the CpG distances and is not adopted;
  the remaining differences are reported as a difference in CpGcluster.pl.
  The treatment of N runs was decided separately (`cpgcluster-n-runs`).
  cpgisle 0.3.2 keeps the interpolated median. Since the N runs no longer
  raise it, 29 unplaced contigs of danRer11 and 30 of danRer7 that matched
  with 0.3.1 now differ (14 and 22 sequences went the other way): on each,
  the script's threshold is above the 0.3.2 median (compare `results/cpgcluster/danRer11_per_sequence.tsv`
  with its version at commit `269f466`, which holds the 0.3.1 results).

### cpgcluster-n-runs

- **Tools**: CpGcluster.pl 2.0 and cpgisle 0.3.1 `detect cpgcluster`;
  cpgisle 0.3.2 (pinned since 2026-12-18) gives the same clusters on these
  inputs.
- **Input**: two pairs of sequences that differ only in a run of 10 A
  versus 10 N, so the CpG positions and all distances `d_i` are identical
  (`tests/defects/cpgcluster-n-runs/`): `internal_A` / `internal_N`
  (187 bp, the run between two CpGs), `leading_A` / `leading_N` (160 bp,
  the run at the sequence start). Found by a random search
  (seed 2) for the smallest such pairs on which the script differs.
- **Command**: `perl CpGcluster.pl <dir> 50 1` (no p-value filter) on each
  file; `cpgisle detect cpgcluster --max-p-value 1`.
- **Observed** (1-based): CpGcluster.pl `internal_A` 66-76 95-111 123-146
  165-184, `internal_N` 66-76 **107-111** 123-146 165-184; `leading_A`
  45-69 97-139, `leading_N` 45-69 **97-110 135-139**. cpgisle gives the
  same clusters with A and with N (66-76 107-111 123-146 165-184; 60-69
  97-110 135-139).
- **Rule, inferred from black-box runs** (`scripts/cpgcluster_rule.py`):
  the script leaves out of its sorted list every distance `d_i` with an N
  between the two CpGs, and the start term `x_0 + 1` when an N comes before
  the first CpG; the rest is as in `cpgcluster-median`. Thresholds:
  `internal_A` 11, `internal_N` 10 (the distance 19 across the run is gone),
  `leading_A` 25, `leading_N` 14 (the start term 45 is gone). Variants that
  keep the start term, measure it from the end of the leading run, add a
  start term after every N run, or subtract the N from the spanning
  distance reproduce 222–280 of 298 random sequences with N runs; this rule
  reproduces 298 of 298 (seed 1) and 289 of 289 (seed 7), and every cluster
  of the script on all sequences of hg38, mm39 and danRer11 (521 657
  clusters, `results/cpgcluster/*_rule_check.tsv`).
- **Extent**: on danRer11 chr9 (699 N runs, mostly 100 N; 986 247
  distances) the median (0-based rank 493 123) lies 266 ranks above the last distance of 24.
  Without the 679 distances that span an N run the script's threshold is
  24; cpgisle 0.3.1's interpolated median of all distances is 25.
  CpGcluster.pl reports 6 453 clusters, cpgisle 0.3.1 6 585, 5 719
  identical; cpgisle 0.3.1 at `--distance-percentile 49` reproduces all
  6 453. This is the only primary chromosome of the three assemblies where
  the N runs change the threshold; they change it on 4 hg38, 9 mm39 and
  156 danRer11 sequences in all. With cpgisle 0.3.2 (rerun 2026-12-18)
  the median on chr9 is 24 and both tools report the same 6 453 clusters;
  the thresholds now differ on no primary chromosome of hg38, mm39,
  danRer11, hg19, mm9 or danRer7 except chrM of mm39 and mm9
  (`cpgcluster-median`).
- **The paper**: distances between consecutive CpGs "in the chromosome
  sequence"; assembly gaps are not mentioned. cpgisle's specification
  (ALGORITHMS §3) takes every distance between consecutive CpGs of a
  contig, across N runs too, and excludes N only from the p-value
  background. Not a cpgisle bug by its specification.
- **Decided 2026-12-18 by the user**: cpgisle will leave the distances
  across N runs out of the percentile. An N run of an assembly gap has a
  conventional length (100 N in danRer11), so a distance across it is not a
  measured CpG distance. On danRer11 chr9 (679 of 986 247 distances cross
  an N run) the interpolated median without them is 24, the script's
  threshold, against 25 with them (computed 2026-12-18 from
  `work/inputs/danRer11_genome.fa`). Released in cpgisle 0.3.2
  (2026-12-18), pinned here the same day; CpGs with an N between them are
  still joined when their distance is within the threshold (cpgisle's
  choice, its ALGORITHMS §3 and §7). Two records that differ only in
  10 A vs 10 N, with distances 5, 8, 5, 8, 30 (the 30 across the run):
  cpgisle 0.3.1 gives 21-52 for both, 0.3.2 gives 21-52 and 21-28 36-43
  (1-based; threshold 8 and 6.5). The analyses were rerun with 0.3.2 on
  2026-12-18 (Extent above, and `cpgcluster-median`).
### ucsc-oe-single-precision

- **Tool**: UCSC `cpg_lh` (binary SHA-256 `fb68bfca…`, `config/tools.yaml`).
  Its usage text and the track description both require a "ratio greater
  than 0.6".
- **Input**: hg38 chr5:56,397,517–56,398,365 (849 bp, uppercased;
  `tests/defects/ucsc-oe-single-precision/input.fa`), cut with
  `scripts/extract_region.py` from `bigZips/hg38.fa.gz`.
- **Command**: `cpg_lh input.fa`
- **Observed**: island 301..549 (249 bp), obs/exp printed `0.60`. The same
  island is in the published `cpgIslandExtUnmasked` table
  (chr5:56397816–56398065, `obsExp` 0.6).
- **Expected**: no island. The island has CpG 20, C 83, G 100, length 249,
  so CpG·L/(C·G) = 3/5 exactly, which is not greater than 0.6. The ratio
  computed as `cpg / ((c·g)/length)` and rounded to single precision is
  0.6000000238, which passes; the behaviour matches that computation.
  cpgisle `detect ucsc` reports none.
- **Extent**: 3 islands in the hg38 tables (chr12:9569741–9570065 in
  `cpgIslandExt`; chr4:36374934–36375393 and chr5:56397816–56398065 in
  `cpgIslandExtUnmasked`), found in the cpgisle validation
  (`docs/cpgisle-0.3.1/validation/ucsc_m1.md`, finding 4). The chr12 island
  is reported the same way from a hard-masked crop.

### ucsc-gc50-text

- **Tool**: UCSC CpG Islands track (hg38), computed with `cpg_lh`.
- **Documentation**: the track description
  ([hgTrackUi, hg38 cpgIslandExt](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=cpgIslandExt),
  read 2026-12-11, "Data last updated at UCSC: 2022-10-18") lists "GC
  content of 50% or greater". `cpg_lh`'s usage text says ">50% GC".
- **Input**: hg38 chr19:323,717–324,518 (802 bp, uppercased;
  `tests/defects/ucsc-gc50-text/input.fa`).
- **Command**: `cpg_lh input.fa`
- **Observed**: no island. The segment `[300, 502)` of the input
  (chr19:324,017–324,218) has length 202, C+G 101 (GC exactly 50%), obs/exp
  1.18, and starts and ends with CG; cpgisle `detect ucsc --min-gc 0.499`
  reports exactly this segment, so it is the candidate segment and fails
  only the GC criterion.
- **Expected** per the track description: an island; per the usage text:
  none (observed).
- **Kind**: the description contradicts the behaviour; the tables follow
  "> 50%" (all 9 genome-wide segments with GC exactly 50% are absent; cpgisle
  validation, finding 3). cpgisle follows the tables (`--min-gc`, strict).

### ucsc-gcnum

- **Tool**: UCSC CpG Islands tables (`cpgIslandExt`, `cpgIslandExtUnmasked`).
  Column `gcNum`, described on the
  [table schema page](https://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_group=regulation&hgta_track=cpgIslandExt&hgta_table=cpgIslandExt&hgta_doSchema=describe%20table%20schema)
  (read 2026-12-11, "Data last updated: 2022-10-18") as "Number of C and G
  in island".
- **Input**: hg38 chr21:44,349,605–44,351,365 (1 761 bp, uppercased;
  `tests/defects/ucsc-gcnum/input.fa`).
- **Command**: `cpg_lh input.fa`, then the `awk` step that `cpg_lh`'s
  usage text gives "to process the output into the UCSC bed file format"
  (`cmd.sh` quotes it).
- **Observed**: `cpg_lh` prints GC `75.5` (one decimal) and no C+G count;
  the awk step writes `gcNum` = `width*$7*0.01` = 1161 × 75.5 / 100 = 876.555,
  printed as `877`. The published `cpgIslandExtUnmasked` row for this island
  (chr21:44349904–44351065) has `gcNum` 877.
- **Expected**: 876, the C+G count of the 1 161-bp island.
- **Extent**: 46 of the chr21 rows of `cpgIslandExtUnmasked`; genome-wide
  about 5–7% of rows, usually by ±1, up to ±16 on long islands (cpgisle
  validation, finding 6). cpgisle writes the true count.

### ucsc-iupac-shift

- **Tool**: UCSC `cpg_lh` (SHA-256 `fb68bfca…`, `config/tools.yaml`).
- **Input**: probe `p01_single`, bases 1501–2800 (one planted island), as
  four records of 1 300 bases each: as given, with base 101 replaced by
  the IUPAC code `R`, with base 101 replaced by `N`, and with base 601
  (inside the island) replaced by `Y`
  (`tests/defects/ucsc-iupac-shift/input.fa`).
- **Command**: `cpg_lh input.fa`
- **Observed**: for `R` and `Y`, `Bad char 0x52 = 'R' at line 26, base 100`
  (and the same for `Y`) on standard error, exit status 0. The island is
  496–796 as given and with `N`, 495–795 with `R` before it, and 496–795
  (299 bp) with `Y` inside it: the letter is left out of the sequence, so
  each later position moves 1 bp toward the start.
- **Expected**: the coordinates of the sequence as given (496–796), as with
  `N`; any treatment of the letter itself (as N, or an error) would keep the
  positions.
- **Impact**: wrong coordinates after any IUPAC code in a sequence, with
  only a warning; the shift grows with each such letter. Found with
  `scripts/format_probe.py` (10 codes before the island moved it by 10 bp).
  No result here is affected: the six assemblies used (hg38, mm39,
  danRer11, hg19, mm9, danRer7, UCSC FASTA, uppercased) contain no letter
  other than A, C, G, T and N (counted 2026-12-19). Sequences from other
  sources can contain such codes. cpgisle treats every letter other than A,
  C, G and T as N.

### cpgcluster-log-labels

- **Tool**: CpGcluster.pl 2.0, commit `248b42d`.
- **Input**: 4 700 bp with a run of 100 N (`p08_nrun100`;
  `tests/defects/cpgcluster-log-labels/input.fa`).
- **Command**: `perl CpGcluster.pl <dir> 50 1E-5`; then the `Length` lines
  of `<name>_p50_CpGcluster.txt-log.txt`.
- **Observed**: `Length: 4600`, `Length without Ns: 4700`.
- **Expected**: `Length: 4700`, `Length without Ns: 4600`.
- **Impact**: the log only; the clusters are not affected (cpgisle
  validation, `docs/cpgisle-0.3.1/validation/cpgcluster_m3.md`).

### cpgprod-thresholds

- **Tool**: CpGProD, Linux binary dated 2001-09-07 (SHA-256 `5fec382c…`).
- **Documentation**
  ([doua.prabi.fr/software/cpgprod](https://doua.prabi.fr/software/cpgprod),
  read 2026-12-12, "Last modification on Sept 2022"): 500-nt windows moved
  by 1 nt; "Overlapping windows with a G+C frequency above 0.5 and a CpGo/e
  value greater than 0.6 are grouped together"; CGIs are "longer than 500
  nucleotides"; CGIs "separated by less than 200 nucleotides are grouped
  together"; o/e = CpG · (A+C+G+T) / (C · G).
- **Input**: three synthetic sequences, a block at 2000 between 2 000-bp
  flanks of `AT` (`tests/defects/cpgprod-thresholds/input.fa`):
  `gc_exactly_half` (every 500-bp window inside the block has GC exactly
  0.5), `oe_exactly_0.6` (o/e exactly 0.6), `one_window_500` (exactly one
  qualifying window: 500 bp with GC 250/500).
- **Command**: `CpGProD_Linux input.fa out.CpG`
- **Observed**: `gc_exactly_half` 1999..3000, `oe_exactly_0.6`
  1751..3250, `one_window_500` 2001..2500 (length 500).
- **Expected** as documented: no island, 1752..3249, and no island.
  Each observed island is what the inclusive reading (GC ≥ 0.5,
  o/e ≥ 0.6, length ≥ 500) gives (`cmd.sh` computes both readings).
- **Extent** (`scripts/cpgprod_definition.py`, hg38 chr21 uppercased): the
  inclusive reading reproduces 1 253 of CpGProD's 1 256 islands with
  identical coordinates (and the same number of islands); the documented
  reading reproduces 565. 14 of its chr21 islands are exactly 500 bp. The 3
  remaining differences lie at chr21:8.2–9.0 Mb, between N runs.
- **Kind**: the documentation contradicts the behaviour at the threshold
  values; the length column is the number of A, C, G and T (N excluded),
  consistent with the documented o/e formula (not a defect).

### cpgprod-2gib

- **Tool**: CpGProD, Linux binary dated 2001-09-07 (SHA-256 `5fec382c…`),
  an ELF 32-bit i386 executable.
- **Input**: one synthetic record (`tests/defects/cpgprod-2gib/input.fa`,
  an 800-bp CpG-rich block between 1 000-bp `AT` flanks), as given and
  extended with zero bytes to 2 GiB (2^31 bytes; `cmd.sh` makes a sparse
  copy).
- **Command**: `CpGProD_Linux input.fa out.CpG`
- **Observed**: the small file gives one island. The 2^31-byte file:
  `ERROR: can't open the file big.fa.` on stdout, exit status 0, no output
  file. A file of 2^31 − 1 bytes is opened (it then crashes on the zero
  bytes, which is the test file's doing, not part of this defect).
- **Expected**: the file is read, or the program exits with a non-zero
  status.
- **Extent**: every human and mouse assembly is larger (uppercased FASTA:
  hg19 3.20 GB, hg38 3.27 GB, mm9 2.78 GB); danRer7 (1.44 GB) is read.
  The workflow runs CpGProD on parts of at most 1 GiB cut at record
  boundaries (`scripts/split_fasta_bytes.py`, rule `genome_cpgprod_split`);
  on danRer7 that gives the same islands as the whole file.
- **Kind**: a 32-bit build without large-file support, by its behaviour;
  the exit status hides the failure.

### cpgifinder-n-lowercase

- **Tool**: CPGIFinder, commit `8ea67de` (script SHA-256 `e8af4c53…`),
  Python 3.8, numpy 1.18, pandas 1.0, Biopython 1.76 (`envs/cpgifinder.yaml`).
- **Input**: probe `p01_single` (4.3 kb) as given, with base 1001 replaced
  by N, and with its last 100 bases in lowercase
  (`tests/defects/cpgifinder-n-lowercase/input.fa`).
- **Command**: `python CPGIFinder.py <file>` from its repository directory.
- **Observed**: the unchanged probe gives one island (1994..2296); with one
  N the script stops with `KeyError: 'N'`, with lowercase with
  `KeyError: 'a'` (exit status 1, no islands).
- **Expected**: islands for any FASTA sequence (the README: "accepts one or
  more FASTA files"); N and soft-masked bases are in every genome assembly.
- **Impact**: it cannot run on hg38 chr21 (recorded as failed in
  `results/diff/hg38_chr21/summary.md`); run `cpgifinder_split`
  (`config/runs.yaml`) splits the input at N runs and uppercases it.

### cpgifinder-multi-record

- **Tool**: CPGIFinder, commit `8ea67de`.
- **Input**: the same probe twice in one file
  (`tests/defects/cpgifinder-multi-record/input.fa`).
- **Observed**: `Incorrect file format: More than one record found in
  handle` on stdout, exit status 0, no islands. With one record per file
  (both files on one command line) it reports both islands.
- **Expected**: islands for each record, or a non-zero exit status.
- **Impact**: a silent failure for a multi-record FASTA (any genome); the
  workflow checks for its output header to catch it.

