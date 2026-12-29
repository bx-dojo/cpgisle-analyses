# Consensus of the five detectors as a score of a region

Whether the agreement of cpgisle's five detectors on a region tells how
likely experiments find it non-methylated, better than any one detector does.
A prototype on existing islands: nothing of it is in cpgisle.

In short:
- **`support` fails the criteria fixed before the run.** Its AUC is at least
  that of the best single detector in 5 of the 7 Bio-CAP assemblies, as
  required, but in frog it is 0.036 below it, and 0.02 was allowed.
- **It is a safe choice in most genomes, not a better one than simpler
  columns.** The length of the region alone has a higher AUC in 6 of 8
  assemblies, and so has the copy number, taken as fewer copies; part of
  the second is an effect of the experiment.
- **Agreement of all five does mark reliable regions**: 0.79–0.90 of them are
  confirmed in human, mouse and chicken, but only 0.16–0.48 in the other
  four species. In human, mouse and chicken these are nearly the same regions
  as those `takai-jones` calls.
- **Support and copy number say different things.** At the same support,
  regions with few copies are confirmed far more often.
- **Among the regions Bio-CAP could measure, `support` does better**: at least
  the best detector in 6 of 7 assemblies, frog included, and 0.010 below it in
  zebrafish. This check was descriptive and does not change the verdict.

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
- in zebrafish no island definition finds the non-methylated regions
  (`reports/refsets.md`), so a high AUC there would still not mean good
  detection. (Corrected on 2026-12-29: this read "no sequence method", which
  is too strong. The spectrum-kernel SVM of Huska and Vingron, 2016,
  [doi:10.1371/journal.pcbi.1005249](https://doi.org/10.1371/journal.pcbi.1005249),
  reaches AUROC 0.91 to 0.98 in cold-blooded species. It is a sequence method,
  trained on the regions themselves, and is not an island definition.)

Whatever comes out is reported, on this page and to the manuscript.

## Results

Run on 2026-12-28 and 2026-12-29 with cpgisle 0.5.1 (`annotate`) and Bowtie 1.3.1 on the
islands of cpgisle 0.5.0 (human, mouse, zebrafish) and 0.5.1 (the other four),
whose islands are identical
(`reports/validation-hg38.md`, "Version checks").

### Support against each detector

AUC on the same regions. "Difference": `support` minus the best detector.

| assembly | regions | confirmed | `support` | best detector | its AUC | difference |
|---|---:|---:|---:|---|---:|---:|
| human, hg38 (atlas) | 365 987 | 0.143 | 0.698 | `hmm` | 0.707 | −0.009 |
| human, hg19 | 363 720 | 0.188 | 0.716 | `hmm` | 0.677 | +0.038 |
| mouse, mm9 | 191 373 | 0.271 | 0.687 | `hmm` | 0.638 | +0.049 |
| zebrafish, danRer7 | 375 496 | 0.096 | 0.581 | `cpgcluster` | 0.586 | −0.006 |
| chicken, galGal3 | 81 772 | 0.285 | 0.822 | `ucsc` | 0.777 | +0.045 |
| platypus, ornAna1 | 648 283 | 0.137 | 0.652 | `hmm` | 0.639 | +0.013 |
| lizard, anoCar2 | 329 912 | 0.086 | 0.652 | `hmm` | 0.651 | +0.001 |
| frog, xenTro3 | 343 905 | 0.064 | 0.579 | `ggf` | 0.615 | −0.036 |

| condition | needed | found | met |
|---|---:|---:|---|
| at least the best detector, Bio-CAP assemblies | 5 of 7 | 5 of 7 | yes |
| largest shortfall in any assembly | 0.02 | 0.036 | **no** |

- **Verdict**: fails, because of frog alone. The first condition is met with
  nothing to spare: in lizard by 0.001.
- **Best detector**: four different ones in eight assemblies, so the
  comparison is with a choice nobody could make beforehand.
- **Frog**: 85 201 regions, a quarter of all, are called by `cpgcluster` only,
  and 0.011 of them are confirmed. They get the same support (0.2) as the
  regions called by `ggf` only, of which 0.076 are confirmed. Equal weights
  cannot tell the two apart.

### Support against the other columns

AUC of columns that need no second detector. For the copy number the AUC of
fewer copies is given (1 minus the AUC in the tables).

| assembly | `support` | `n_methods` | length | GC | CpG fraction | obs/exp | fewer copies |
|---|---:|---:|---:|---:|---:|---:|---:|
| human, hg38 (atlas) | 0.698 | 0.710 | 0.720 | 0.732 | 0.692 | 0.559 | 0.834 |
| human, hg19 | 0.716 | 0.724 | 0.732 | 0.686 | 0.716 | 0.603 | 0.786 |
| mouse, mm9 | 0.687 | 0.689 | 0.702 | 0.649 | 0.658 | 0.554 | 0.755 |
| zebrafish, danRer7 | 0.581 | 0.581 | 0.547 | 0.517 | 0.610 | 0.603 | 0.741 |
| chicken, galGal3 | 0.822 | 0.819 | 0.805 | 0.672 | 0.812 | 0.771 | 0.642 |
| platypus, ornAna1 | 0.652 | 0.656 | 0.690 | 0.635 | 0.656 | 0.559 | 0.578 |
| lizard, anoCar2 | 0.652 | 0.653 | 0.657 | 0.676 | 0.655 | 0.561 | 0.802 |
| frog, xenTro3 | 0.579 | 0.582 | 0.670 | 0.672 | 0.405 | 0.362 | 0.802 |

- **Length**: higher than `support` everywhere except in zebrafish and
  chicken. Part of this comes from the label: a long region overlaps
  something more easily than a short one. The same favours `support`, since
  regions called by all five are long (median 1 314 bp on hg19, against 254 bp
  for those called by `ggf` only).
- **Copy number**: higher than `support` everywhere except in chicken and
  platypus, the two species where its cut-offs fail (`reports/new-species.md`).
- **`n_methods`**: within 0.012 of `support` everywhere. The simple count
  says as much as the mean of the shares.

### Number of detectors

The share of confirmed regions by the number of detectors that call them:

| assembly | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| human, hg38 (atlas) | 0.083 | 0.104 | 0.190 | 0.177 | 0.786 |
| human, hg19 | 0.102 | 0.165 | 0.291 | 0.299 | 0.879 |
| mouse, mm9 | 0.171 | 0.258 | 0.361 | 0.409 | 0.902 |
| zebrafish, danRer7 | 0.078 | 0.131 | 0.181 | 0.175 | 0.160 |
| chicken, galGal3 | 0.110 | 0.158 | 0.306 | 0.516 | 0.888 |
| platypus, ornAna1 | 0.090 | 0.171 | 0.197 | 0.275 | 0.483 |
| lizard, anoCar2 | 0.059 | 0.066 | 0.136 | 0.187 | 0.358 |
| frog, xenTro3 | 0.051 | 0.071 | 0.083 | 0.128 | 0.266 |

- **Five detectors**: the large step in human, mouse and chicken is between
  four and five, not a gradual rise.
- **Zebrafish**: no gain from three detectors on. As expected, agreement of
  sequence methods does not find its non-methylated regions.

### Nesting

- **`ggf`** calls 0.74–0.99 of all regions; 0.39–0.69 of all regions are
  called by `ggf` only. Its share
  mostly says nothing about the experiments (AUC 0.40–0.48, frog 0.615), but it is a
  fifth of `support`.
- **`takai-jones`**: of the regions it calls, 0.90–0.96 are called by all five in
  human, mouse and chicken, 0.81 in zebrafish, 0.69 in lizard, 0.51 in frog and
  0.30 in platypus.
- So "all five agree" is in human, mouse and chicken mostly another way to say "`takai-jones` calls
  it". The regions it calls are confirmed about as often: 0.73, 0.83, 0.90 and
  0.87 on hg38, hg19, mm9 and galGal3, against 0.79, 0.88, 0.90 and 0.89 for all
  five.

### Support and copy number together

The share of confirmed regions, by support, for regions with at most 5 copies
and with more:

| assembly | copies | ≤ 0.2 | > 0.2 to 0.4 | > 0.4 to 0.6 | > 0.6 to 0.8 | > 0.8 | AUC of `support` |
|---|---|---:|---:|---:|---:|---:|---:|
| human, hg38 (atlas) | ≤ 5 | 0.219 | 0.309 | 0.454 | 0.828 | 0.919 | 0.720 |
|  | > 5 | 0.030 | 0.039 | 0.040 | 0.095 | 0.168 | 0.545 |
| human, hg19 | ≤ 5 | 0.218 | 0.345 | 0.589 | 0.927 | 0.976 | 0.756 |
|  | > 5 | 0.057 | 0.115 | 0.158 | 0.251 | 0.378 | 0.622 |
| mouse, mm9 | ≤ 5 | 0.231 | 0.414 | 0.821 | 0.984 | 0.994 | 0.744 |
|  | > 5 | 0.055 | 0.059 | 0.023 | 0.045 | 0.101 | 0.466 |
| zebrafish, danRer7 | ≤ 5 | 0.133 | 0.335 | 0.553 | 0.591 | 0.696 | 0.635 |
|  | > 5 | 0.033 | 0.044 | 0.050 | 0.028 | 0.028 | 0.534 |
| chicken, galGal3 | ≤ 5 | 0.117 | 0.219 | 0.541 | 0.871 | 0.970 | 0.826 |
|  | > 5 | 0.025 | 0.036 | 0.106 | 0.338 | 0.549 | 0.708 |
| platypus, ornAna1 | ≤ 5 | 0.102 | 0.225 | 0.328 | 0.374 | 0.671 | 0.668 |
|  | > 5 | 0.077 | 0.132 | 0.180 | 0.261 | 0.430 | 0.605 |
| lizard, anoCar2 | ≤ 5 | 0.143 | 0.240 | 0.388 | 0.655 | 0.819 | 0.698 |
|  | > 5 | 0.028 | 0.018 | 0.010 | 0.009 | 0.020 | 0.440 |
| frog, xenTro3 | ≤ 5 | 0.103 | 0.178 | 0.324 | 0.375 | 0.624 | 0.608 |
|  | > 5 | 0.013 | 0.027 | 0.039 | 0.041 | 0.034 | 0.623 |

- **At most 5 copies**: the share of confirmed regions rises from each class of
  support to the next in all eight assemblies, zebrafish included.
- **More than 5 copies**: high support means little in mouse, zebrafish, lizard
  and frog. All five detectors agree on many repeats.
- The highest class is small in some species: 115 regions with few copies in
  zebrafish and 93 in frog, against 7 200 on hg38.
- In mouse and lizard, Bio-CAP can hardly measure repeats, so the low shares
  above 5 copies can be an effect of the experiment (next section).

### Regions Bio-CAP could measure

The AUC on the regions where at least half of the simulated reads align to one
place only. Regions shorter than a read (51 bp) count as not measurable.

| assembly | regions | confirmed | `support` | best detector | its AUC | difference | length | fewer copies |
|---|---:|---:|---:|---|---:|---:|---:|---:|
| human, hg19 | 182 846 | 0.313 | 0.743 | `cpgcluster` | 0.699 | +0.044 | 0.741 | 0.674 |
| mouse, mm9 | 136 135 | 0.363 | 0.740 | `cpgcluster` | 0.698 | +0.042 | 0.755 | 0.653 |
| zebrafish, danRer7 | 208 319 | 0.141 | 0.613 | `cpgcluster` | 0.622 | −0.010 | 0.583 | 0.694 |
| chicken, galGal3 | 71 051 | 0.313 | 0.825 | `ucsc` | 0.777 | +0.048 | 0.806 | 0.603 |
| platypus, ornAna1 | 476 152 | 0.157 | 0.663 | `hmm` | 0.645 | +0.018 | 0.695 | 0.546 |
| lizard, anoCar2 | 121 339 | 0.201 | 0.694 | `cpgcluster` | 0.673 | +0.020 | 0.715 | 0.678 |
| frog, xenTro3 | 182 256 | 0.102 | 0.577 | `ggf` | 0.574 | +0.003 | 0.663 | 0.765 |

- **Support**: here it would meet both conditions. In frog the shortfall
  disappears because the best detector loses (0.615 to 0.574), not because
  `support` gains.
- **This does not replace the verdict.** The subset was fixed beforehand as
  descriptive, and a user cannot tell from support which regions an experiment
  could measure.
- **Copy number**: its lead over `support` remains only in zebrafish and frog.
  In human (hg19), mouse and lizard it was at least partly due to repeats on
  which Bio-CAP could not place reads. For human the atlas says otherwise
  (0.834 on hg38), and there reads on repeats were counted
  (`reports/island-copy-number.md`).
- **Length**: still higher than `support` in 4 of 7 (mouse, platypus, lizard,
  frog).
- **Five detectors**: 0.90–1.00 of the measurable regions called by all five
  are confirmed in human, mouse and chicken, 0.39–0.69 in the other four.

## Consequences

- `support` cannot be presented as a score that ranks regions at least as well
  as the best detector: that claim was tested and failed. That it holds among the measurable regions
  can be mentioned, as a secondary result.
- What the data support is narrower: among regions with at most 5 copies, the
  confirmed share rises with support in all eight assemblies, without choosing
  a detector. How high it gets depends on the species, and among regions with
  more copies it does not hold.
- The comparison with the length and with `takai-jones` belongs next to any such
  claim.

## Reproduction

```bash
snakemake -s workflow/Snakefile --use-conda --cores 16 \
  --resources mem_mb=22000 --rerun-triggers=mtime island_support
```

- Tables: `results/support/summary.md` (criteria applied by the script),
  `auc.tsv`, `classes.tsv`, `patterns.tsv` (combinations of detectors) and
  `correlation.tsv` (detectors one by one).
- Code: `scripts/measures/support.py`; reads from
  `scripts/measures/new_species.py`; settings in `config/config.yaml`, section
  `support`.
- Checks: the regions were made a second time with `sort` and `awk` (the same
  in all eight assemblies), and shares, support and labels recomputed base by
  base (whole genome in chicken, one chromosome or 300 scaffolds in the others).
- After the primary values were seen, the script was made faster, an error in
  its summary step fixed, and two columns added to the table of the detectors
  (confirmed share, share called by all five). The criteria did not change.
- About 3 hours, nearly all of it for the seven Bowtie indexes, which only the
  measurable regions need.
