# Consensus of the five detectors as a score of a region

Whether the agreement of cpgisle's five detectors on a region tells how
likely experiments find it non-methylated, better than any one detector does.
A prototype on existing islands: nothing of it is in cpgisle.

## Question

Each detector draws its own islands, and none is the reference. A user who
does not want to choose one could take all of them and ask how much they
agree. Does that agreement (`support`, below) order the regions as well as
the best single detector, without knowing beforehand which one that is?

## Method

**Islands**: cpgisle's five detectors (`ucsc`, `ggf`, `takai-jones`,
`cpgcluster`, `hmm`) with their default settings on whole unmasked
assemblies, from the outputs that exist already. No detector is run again.

**Experiments**: the Human Methylation Atlas on hg38 (regions unmethylated in
any cell type), and Bio-CAP, all samples of the species united, on hg19
(human), mm9 (mouse), danRer7 (zebrafish), galGal3 (chicken), ornAna1
(platypus), anoCar2 (lizard) and xenTro3 (frog).

**Regions**: the union of the islands of the five detectors, with islands
that overlap or touch (no base between them) joined. Sequences: the primary
chromosomes in human, mouse, zebrafish and chicken, every sequence except the
mitochondrion in the other three, as in the earlier analyses.

**Columns of a region**, without training and without weights:

| column | meaning |
|---|---|
| share of a detector | the fraction of the region's bases in islands of that detector (0 to 1), one column for each of the five |
| `n_methods` | the number of detectors that call at least one base (1 to 5) |
| `support` | the mean of the five shares (0 to 1) |
| standard columns, `kmer_copies` | length, GC, CpG fraction, obs/exp and copy number of the region, as `cpgisle annotate` gives them |

The k-mers are counted in the whole assembly without alternative versions of
the same sequence (`--kmer-exclude-regex '_(alt|fix|hap\d*)$'`).

**Confirmed**: the region overlaps a non-methylated region of the
experiments by at least one base.

**AUC**: how often a confirmed region has a higher value than another
region, ties counted as half. 0.5 says nothing, 1 separates the two
completely.

## Criteria, fixed before the run

Written and committed on 2026-12-28, before any region was made or any value
computed.

**Primary.** On the same regions, the AUC of `support` is compared with the
AUC of each detector's share. The best single detector is the one with the
highest AUC in that assembly, chosen after the fact, which favours the
single detector. `support` passes when both are true:
- its AUC is at least that of the best single detector in at least 5 of the
  7 Bio-CAP assemblies;
- it is never more than 0.02 below the best single detector, in any of the
  eight assemblies, hg38 included.

The values are compared before rounding. hg38 does not count for the first
condition: it is the same species as hg19, with another experiment.

**Secondary**, descriptive only, no verdict depends on them:
- `n_methods`: its AUC, and the share of confirmed regions for each number of
  detectors;
- `support` and `kmer_copies` together, as two columns and not as one score:
  the share of confirmed regions by `support` (five classes of equal width)
  for regions with at most 5 copies and with more, and the AUC of `support`
  within each of the two;
- the standard columns and `kmer_copies` alone: their AUC on the same
  regions. `support` is of little use if the obs/exp ratio or the length
  of the region does as well;
- the regions Bio-CAP could measure: 10 evenly spaced reads of 51 bp from
  each region, aligned with Bowtie with at most two mismatches; measurable
  when at least half of them align to one place only (as in
  `reports/new-species.md`). For all seven Bio-CAP assemblies;
- nesting: the combinations of detectors that call a region, how many regions
  each has and how many of them are confirmed, and the rank correlation of
  `support` with each share.

**Expected**, and reported either way:
- the detectors are partly nested (Takai–Jones is a stricter
  Gardiner-Garden), so `support` may mostly order the regions by strictness;
- in zebrafish no sequence method finds the non-methylated regions
  (`reports/refsets.md`), so a high AUC there would still not mean good
  detection.

Whatever comes out is reported, on this page and to the manuscript.
