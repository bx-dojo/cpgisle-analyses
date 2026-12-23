# Per-island quality measures from the sequence alone

Which measures, computed from the FASTA alone, separate the islands that
experiments find non-methylated from the other calls of cpgisle's five
detectors, in human, mouse and zebrafish.

A CpG island detector reports every stretch that meets its composition
criteria. Some of these are not islands in the biological sense: repeats
such as Alu, satellites and other compositional stretches meet the same
criteria but are methylated. cpgisle already reports length, GC fraction,
CpG density, obs/exp and, for some detectors, a score or p-value. This
page asks whether further measures, computable for any assembly from its
sequence alone, add to those columns, before any of them is built into
cpgisle (brief from the cpgisle session, `docs/brief-island-measures.md`).
Shorter pages for users are `reports/island-quality.md` (copy number) and
`reports/island-other-measures.md`.

## Measures

Each measure is computed per island from the uppercased sequence; a base
other than A, C, G or T counts as N. The distributions of GC, CpG density
and obs/exp are not candidates: each detector's own thresholds cut them,
so they are the baseline, not new information.

| short name | question | measure |
|---|---|---|
| flank CpG | is the island richer in CpG than its surroundings? | log2 of the island's CpG density over that of its flanks, 2 kb on each side pooled¹ |
| flank CpG, richer side | the same, against the richer side only | log2 of the island's CpG density over that of its richer flank¹ |
| flank o/e | is its obs/exp above that of its surroundings? | island obs/exp minus the pooled flanks' obs/exp¹ |
| entropy 2, 3, 4 | is the sequence diverse? | Shannon entropy (bits) of the island's overlapping 2-, 3- and 4-mers |
| DUST max, DUST mean | does it contain low-complexity stretches? | DUST triplet score² of every 64-bp window of the island, maximum and mean |
| k-mer median | is the island's sequence repeated elsewhere in the genome? | median genome-wide copy number of the island's 16-mers³ (log10) |
| k-mer mean | the same | mean log10 copy number of the island's 16-mers³ |
| k-mers ≥ 10 | the same | fraction of the island's 16-mers with copy number at least 10³ |
| bases in k-mers ≥ 10 | the same, per base | fraction of the island's bases covered by a 16-mer of copy number at least 10³ |
| CpG spacing | are the CpGs evenly spaced? | coefficient of variation of the distances between neighbouring CpGs⁴ |
| largest CpG gap | does a long CpG-free stretch split the island? | largest distance between neighbouring CpGs over their median (log10)⁴ |
| CpG_MI | comparison: Su et al. 2010 | cumulative mutual information of CpG distances⁵ |
| soft-masked | reference only: needs a repeat annotation | fraction of the island's bases in lowercase in the UCSC FASTA |

1. CpG density: CpG dinucleotides per A, C, G or T base; obs/exp: CpG × bases /
   (C × G), N bases left out. Flanks are clipped at the sequence ends; a
   flank needs at least 500 A, C, G or T bases (pooled, or one side for the
   richer-side measure), otherwise the measure has no value. The flank's
   CpG count gets 0.5 added, so that a flank without CpG gives a finite
   value.
2. For a window with l triplets without N and c_t occurrences of triplet t:
   Σ_t c_t (c_t − 1) / 2 / (l − 1), the score of the DUST masker (Morgulis
   et al. 2006a) as restated with window 64 by Schmieder and Edwards 2011;
   31 for a homopolymer window. Windows step by 1 base; an island shorter
   than 64 bp is one window.
3. Canonical 16-mers (a k-mer and its reverse complement count as one),
   counted over every sequence of the assembly except alternative
   haplotypes and fix patches (`_alt`, `_hap`, `_fix`); k-mers with N are
   left out. k is the smallest k with 4^k at least the assembly's length
   (16 for all six assemblies). This is the idea of WindowMasker (Morgulis
   et al. 2006b) and Red (Girgis 2015): repeats found from the genome's own
   word counts, without a repeat library.
4. Distances between the C of neighbouring CpGs; a pair with an N between
   them is skipped. Islands with fewer than three CpGs have no value.
5. CMI = Σ_{k=0}^{50} p(k) ln(p(k) / p_cg²), p(k) = f_k / N, f_k the number of
   neighbouring CpG pairs with k bases between them, N the island's length,
   p_cg the CpG frequency of the assembly (CpG dinucleotides over
   dinucleotides without N, same sequences as in note 3). Equations 1 and 2
   of Su et al. 2010 with M = 50, the value the authors recommend; the
   paper does not give the logarithm's base, which changes the scale, not
   the ranking.

Code: [`scripts/measures/measures.py`](../scripts/measures/measures.py)
(`seq` and `kmer`).

## Labels and evaluation

An island is labelled non-methylated when it overlaps a region of the
reference set by at least 1 bp, as island precision on the Reference sets
page (`reports/refsets.md`). Bio-CAP: the regions of every sample of the
assembly united (hg19: liver and testes; mm9: liver, testes and embryonic
stem cells; danRer7: liver, testes and 24 hpf embryos). Human Methylation
Atlas (hg38): the set `any` (unmethylated in at least one of 39 cell
types). Only islands on the primary chromosomes are used, as on the
Reference sets page. An island outside every reference region may still be
non-methylated in a tissue that was not sampled, so the labels undercount
real islands; this affects every measure in the same way.

A second limit does not affect them equally. Both assays place short reads
on the genome, and reads from a repeat often fit several places. Bio-CAP
used "only uniquely mapping reads" (Long et al. 2013; Reference sets page,
"Limits"), so non-methylated islands in repeats can be
missing from the labels, which favours the k-mer measures and the
soft-masked fraction. The atlas also leaves out reads with a mapping
quality below 10 (GEO GSE186458), but its reads are 150-bp pairs (Loyfer et
al. 2023), which fit one place more often. For the atlas the effect was
measured and is small ([Read coverage of the
repeated islands](#read-coverage-of-the-repeated-islands)); for Bio-CAP it is not
known.

Per measure, assembly and detector:
- **AUC alone**: the probability that a labelled island has a higher value
  than an unlabelled one.
- **Gain**: a logistic regression on the existing columns (log length, GC,
  CpG density, obs/exp, and the detector's score or p-value where it has
  one) with and without the measure, cross-validated in 5 folds by
  chromosome (whole chromosomes held out); the gain is the change of the
  AUC of the out-of-fold predictions. Missing values are imputed with the
  training fold's median and flagged. Gradient-boosted trees on the same
  columns check whether a non-linear model changes the picture.
- **Transfer**: the cut-off of a measure (or of the regression) that
  maximizes the MCC on one Bio-CAP assembly, applied to the other two.
  Bio-CAP is used because it is one assay in all three species.
- **Null model**: each detector run on a shuffled copy of the assembly in
  which every N-free stretch of each window (10 kb or 100 kb) keeps its
  dinucleotide counts (Altschul and Erickson 1985; random Eulerian walk,
  Kandel et al. 1996), so the regional GC and CpG content stays and N runs
  stay where they are. Calls on it estimate how many calls composition
  alone produces, per detector and organism.

Code: [`scripts/measures/evaluate.py`](../scripts/measures/evaluate.py).

## Results

Tables of every measure, assembly and detector:
[`results/measures/summary.md`](../results/measures/summary.md); the
values below come from its condensed tables.

### Each measure alone

Per measure, the lowest and highest AUC over the five detectors. Below 0.5,
lower values mark the islands that experiments find non-methylated.

| measure | AUC human, mouse | AUC zebrafish |
|---|---:|---:|
| flank CpG | 0.30–0.60 | 0.60–0.67 |
| entropy 4 | 0.53–0.81 | 0.39–0.56 |
| DUST max | 0.54–0.82 | 0.45–0.54 |
| k-mer median | 0.02–0.24 | 0.11–0.26 |
| CpG spacing | 0.57–0.72 | 0.49–0.60 |
| CpG_MI | 0.53–0.81 | 0.51–0.64 |
| soft-masked | 0.05–0.39 | 0.12–0.26 |
| existing columns¹ | 0.72–0.90 | 0.53–0.72 |

1. Cross-validated AUC of the logistic regression on the existing columns.

What the table shows:
- **flank CpG**: changes direction between organisms. In human and mouse
  the labelled islands of most detectors have *lower* contrast with their
  flanks (AUC down to 0.30): there, islands in CpG-rich surroundings are
  more often non-methylated than isolated ones. In zebrafish higher
  contrast marks them (0.60–0.67).
- **entropy 4** and **DUST max**: up to 0.81 and 0.82 in human and mouse,
  near 0.5 in zebrafish. The labelled islands have the *higher* DUST
  scores, so DUST does not mark them as low-complexity repeats.
- **k-mer median**: the strongest measure in every organism and for every
  detector; islands whose 16-mers recur in the genome are rarely
  non-methylated.
- **CpG spacing** and **CpG_MI**: up to 0.72 and 0.81 in human and mouse,
  close to 0.5 in zebrafish.
- **soft-masked**: as strong as the k-mer median, which needs no repeat
  annotation.
- **existing columns**: separate well in human and mouse, barely in
  zebrafish (0.53–0.72), where most calls of every detector are outside
  the Bio-CAP regions (labelled 0.09–0.16 of the islands).

In short: among the candidates, only the genome-wide copy number of the
island's sequence separates the islands in all three organisms; the
soft-masking does as well, but needs a repeat annotation.

### Gain over the existing columns

The change of the cross-validated AUC when measures are added to the
regression on the existing columns, lowest and highest over the five
detectors.

| measures added | gain human, mouse | gain zebrafish |
|---|---:|---:|
| flank CpG | 0.00–0.09 | 0.01–0.13 |
| entropy 4 | 0.00–0.11 | 0.00–0.04 |
| DUST max | 0.00–0.04 | 0.00–0.02 |
| k-mer median | 0.06–0.18 | 0.16–0.33 |
| CpG spacing | 0.00–0.03 | 0.00–0.05 |
| CpG_MI | 0.00–0.08 | 0.00–0.07 |
| soft-masked | 0.03–0.17 | 0.17–0.34 |
| k-mer median + flank CpG | 0.06–0.19 | 0.16–0.33 |
| all 14 | 0.07–0.21 | 0.19–0.37 |
| all 14 + soft-masked | 0.07–0.21 | 0.19–0.37 |
| all 14, trees¹ | 0.04–0.14 | 0.12–0.26 |

1. Gradient-boosted trees instead of the regression; their AUC on the
   existing columns alone is higher (0.76–0.95 in human and mouse,
   0.64–0.83 in zebrafish), so less is left to gain.

What the table shows:
- **flank CpG**: adds up to 0.09 in human and mouse and 0.13 in zebrafish;
  nothing for `takai-jones` in human and mouse.
- **entropy 4**: adds up to 0.11, mostly in mouse (`takai-jones`, `hmm`).
- **DUST max** and **CpG spacing**: add almost nothing.
- **k-mer median**: adds the most, 0.06–0.18 in human and mouse and
  0.16–0.33 in zebrafish.
- **CpG_MI**: adds more than our spacing measures (up to 0.08), and at
  most 0.002 once the 14 measures are in (`all 14 + CpG_MI` against
  `all 14`, per detector in `results/measures/summary.md`).
- **soft-masked**: adds as much as the k-mer median, and at most 0.008
  beyond the 14 measures (per detector in `results/measures/summary.md`).
- **k-mer median + flank CpG**: two measures give most of what all 14
  give.
- **all 14, trees**: the order is the same with a non-linear model.

In short: the k-mer median carries nearly all of the gain, the flank
contrast adds a little more, and the soft-masking adds almost nothing
beyond them.

### Transfer between organisms

A cut-off chosen on human (hg19) and applied to zebrafish (danRer7), per
detector: the precision of the islands kept, against the precision without
a cut-off.

| cut-off from hg19 | `ucsc` | `ggf` | `takai-jones` | `cpgcluster` | `hmm` |
|---|---:|---:|---:|---:|---:|
| none (unfiltered) | 0.163 | 0.094 | 0.135 | 0.129 | 0.150 |
| regression, existing columns | 0.158 | 0.153 | 0.145 | 0.131 | 0.152 |
| regression, existing + k-mer median + flank CpG | 0.178 | 0.132 | 0.227 | 0.189 | 0.162 |
| k-mer median | 0.473 | 0.168 | 0.444 | 0.409 | 0.497 |
| soft-masked | 0.435 | 0.187 | 0.399 | 0.461 | 0.427 |
| k-mer median, danRer7's own cut-off | 0.558 | 0.225 | 0.519 | 0.505 | 0.534 |

What the table shows:
- **regressions**: fitted on human, they barely raise the precision in
  zebrafish, with or without the new measures; the weights of the
  composition columns do not carry over between organisms.
- **k-mer median**: the human cut-off triples the precision in zebrafish
  for four detectors (0.41–0.50) and comes close to zebrafish's own best
  cut-off, keeping 0.79–0.89 of the labelled islands
  (`results/measures/summary.md`, "Condensed: from human to zebrafish").
  `ggf` gains least (0.168 against 0.094).
- **soft-masked**: transfers as well as the k-mer median.

The cut-off that is best on each organism differs (a median copy number
of at most 2–6 on hg19, 4–14 on mm9, 1–1.5 on danRer7, "Cut-offs"),
because the share of real islands differs; the fixed cut-offs below show
what one value does everywhere.

In short: a copy-number cut-off carries between organisms; a model of the
composition columns does not.

### The null model

Calls on the assembly shuffled in windows of 10 kb and 100 kb, over the
calls on the real assembly, against the fraction of real calls outside the
reference regions.

| reference | detector | null 10 kb | null 100 kb | outside reference |
|---|---|---:|---:|---:|
| hg19 Bio-CAP | `ucsc` | 0.113 | 0.037 | 0.463 |
| hg19 Bio-CAP | `ggf` | 0.542 | 0.450 | 0.803 |
| hg19 Bio-CAP | `takai-jones` | 0.112 | 0.023 | 0.176 |
| hg19 Bio-CAP | `cpgcluster` | 0.398 | 0.216 | 0.613 |
| hg19 Bio-CAP | `hmm` | 0.100 | 0.051 | 0.524 |
| mm9 Bio-CAP | `ucsc` | 0.029 | 0.001 | 0.325 |
| mm9 Bio-CAP | `ggf` | 0.456 | 0.248 | 0.708 |
| mm9 Bio-CAP | `takai-jones` | 0.028 | 0.001 | 0.102 |
| mm9 Bio-CAP | `cpgcluster` | 0.305 | 0.082 | 0.616 |
| mm9 Bio-CAP | `hmm` | 0.012 | 0.000 | 0.391 |
| danRer7 Bio-CAP | `ucsc` | 0.121 | 0.014 | 0.838 |
| danRer7 Bio-CAP | `ggf` | 0.164 | 0.057 | 0.906 |
| danRer7 Bio-CAP | `takai-jones` | 0.080 | 0.021 | 0.865 |
| danRer7 Bio-CAP | `cpgcluster` | 0.127 | 0.030 | 0.871 |
| danRer7 Bio-CAP | `hmm` | 0.019 | 0.005 | 0.850 |
| hg38 atlas | `ucsc` | 0.116 | 0.040 | 0.590 |
| hg38 atlas | `ggf` | 0.543 | 0.452 | 0.856 |
| hg38 atlas | `takai-jones` | 0.118 | 0.027 | 0.283 |
| hg38 atlas | `cpgcluster` | 0.401 | 0.219 | 0.715 |
| hg38 atlas | `hmm` | 0.101 | 0.051 | 0.596 |

What the table shows:
- **null 10 kb**: higher than the 100-kb value for every detector and
  organism, often several times (hg38 `ucsc`: 0.116 against 0.040); the
  smaller the window, the more of an island's own composition stays in
  place.
- **null 100 kb**: at most 0.057 in zebrafish, and at most 0.051 for
  `ucsc`, `takai-jones` and `hmm` in every organism; `ggf` and
  `cpgcluster` keep 0.08–0.45 in human and mouse.
- **outside reference**: above both null estimates for every detector and
  organism. The shuffle keeps composition but destroys repeats, so it
  counts only the calls that composition alone produces; the calls on
  repeats, the main source of unlabelled islands above, are not in it.

In short: the shuffled genome gives a lower bound on composition-driven
calls, set mostly by the window, not a false-discovery rate.

### k-mer copy number as a stand-in for repeat masking

On hg38, mm39 and danRer11, the island bases covered by a 16-mer of
copy number at least T against the bases soft-masked in the UCSC FASTA,
lowest and highest over the five detectors.

| assembly | T | precision | recall | AUC half masked |
|---|---|---:|---:|---:|
| hg38 | 2 | 0.17–0.57 | 0.99–1.00 | 0.82–0.94 |
| hg38 | 5 | 0.22–0.64 | 0.92–0.97 | 0.95–0.98 |
| hg38 | 10 | 0.32–0.75 | 0.83–0.94 | 0.96–0.99 |
| hg38 | 50 | 0.70–0.94 | 0.64–0.87 | 0.97–0.99 |
| mm39 | 2 | 0.13–0.39 | 0.99–1.00 | 0.82–0.98 |
| mm39 | 5 | 0.19–0.51 | 0.89–0.97 | 0.93–0.99 |
| mm39 | 10 | 0.32–0.68 | 0.81–0.94 | 0.93–0.99 |
| mm39 | 50 | 0.69–0.91 | 0.69–0.88 | 0.94–0.99 |
| danRer11 | 2 | 0.66–0.87 | 0.99–1.00 | 0.86–0.91 |
| danRer11 | 5 | 0.79–0.93 | 0.95–0.98 | 0.89–0.93 |
| danRer11 | 10 | 0.85–0.95 | 0.92–0.96 | 0.90–0.93 |
| danRer11 | 50 | 0.92–0.97 | 0.79–0.89 | 0.89–0.94 |

What the table shows:
- **precision**: rises with T. At T = 50 most of the bases the k-mers
  cover are soft-masked (0.69–0.97); at lower T the k-mers also cover
  sequence that is not soft-masked (in human and mouse at T = 10,
  0.32–0.75 of the covered bases are soft-masked).
- **recall**: falls with T; at T = 10, 0.81–0.96 of the soft-masked island
  bases are covered.
- **AUC half masked**: per island, the covered fraction finds the islands
  that are at least half soft-masked with an AUC of 0.89–0.99 at T = 10
  and 50 in all three organisms.

In short: genome-wide k-mer counts find the repeats in islands about as
the soft-masking does, without a repeat library, and also mark repeated
sequence that the masking leaves out. Above, the k-mer median adds as much
to the existing columns as the soft-masked fraction, and transfers as
well.

### Fixed cut-offs of the k-mer median

One cut-off for every organism: islands kept when the median copy number
of their 16-mers is at most the cut-off. Precision and recall of the
islands kept for `ucsc` (every detector: `results/measures/summary.md`,
"Fixed cut-offs of the k-mer median").

| cut-off | hg19 precision | hg19 recall | mm9 precision | mm9 recall | danRer7 precision | danRer7 recall | hg38 precision | hg38 recall |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| none | 0.537 | – | 0.675 | – | 0.163 | – | 0.410 | – |
| ≤ 1 | 0.880 | 0.410 | 0.980 | 0.869 | 0.558 | 0.767 | 0.791 | 0.476 |
| ≤ 2 | 0.856 | 0.779 | 0.976 | 0.964 | 0.517 | 0.806 | 0.761 | 0.900 |
| ≤ 5 | 0.832 | 0.829 | 0.969 | 0.981 | 0.456 | 0.827 | 0.725 | 0.943 |
| ≤ 10 | 0.817 | 0.847 | 0.965 | 0.986 | 0.400 | 0.848 | 0.703 | 0.955 |

What the table shows:
- **≤ 1**: keeps only the islands whose 16-mers are unique; it raises
  the precision most, but in human it drops more than half of the
  labelled islands (recall 0.41 and 0.48). In human about a quarter of
  the `ucsc` islands have a median of exactly 2 ("Fraction of islands
  kept"). For one of them (hg38 chr19:290,594–292,249) 286 of its 1 617
  distinct 16-mers occur twice, the second copies scattered over other
  chromosomes and far along chr19, not in a copy of the island
  (`results/measures/where_hg38_chr19_290594.txt`): GC-rich 16-mers recur
  by chance in a genome of this size. A cut-off must lie above that
  level.
- **≤ 2 to ≤ 10**: recall 0.78–0.99 for `ucsc`, precision well above the
  unfiltered value in every organism; the higher the cut-off, the more
  islands are kept and the lower the precision.

In short: a cut-off of a few copies (for example ≤ 5: precision 0.46–0.97
for `ucsc`, recall 0.83–0.98) works in all three organisms; ≤ 1 is too
strict for human.

### Choice of k

The k-mer median with k = 15, 16 and 17 on the largest and the smallest
labelled assembly: its AUC alone and its gain over the existing columns.

| reference | detector | AUC k = 15 | AUC k = 16 | AUC k = 17 | gain k = 15 | gain k = 16 | gain k = 17 |
|---|---|---:|---:|---:|---:|---:|---:|
| hg19 Bio-CAP | `ucsc` | 0.133 | 0.132 | 0.133 | +0.065 | +0.068 | +0.070 |
| hg19 Bio-CAP | `ggf` | 0.196 | 0.205 | 0.211 | +0.092 | +0.093 | +0.094 |
| hg19 Bio-CAP | `takai-jones` | 0.131 | 0.125 | 0.124 | +0.053 | +0.064 | +0.073 |
| hg19 Bio-CAP | `cpgcluster` | 0.198 | 0.199 | 0.209 | +0.096 | +0.098 | +0.101 |
| hg19 Bio-CAP | `hmm` | 0.173 | 0.199 | 0.280 | +0.084 | +0.087 | +0.089 |
| danRer7 Bio-CAP | `ucsc` | 0.144 | 0.147 | 0.154 | +0.301 | +0.301 | +0.296 |
| danRer7 Bio-CAP | `ggf` | 0.253 | 0.261 | 0.271 | +0.158 | +0.162 | +0.157 |
| danRer7 Bio-CAP | `takai-jones` | 0.104 | 0.112 | 0.117 | +0.206 | +0.206 | +0.205 |
| danRer7 Bio-CAP | `cpgcluster` | 0.138 | 0.142 | 0.151 | +0.333 | +0.332 | +0.324 |
| danRer7 Bio-CAP | `hmm` | 0.147 | 0.162 | 0.167 | +0.279 | +0.277 | +0.273 |

What the table shows:
- **AUC**: nearly the same for the three k, except `hmm` on hg19 (0.173,
  0.199, 0.280).
- **gain**: within 0.02 for every detector and both assemblies.

In short: the result does not depend on k between 15 and 17; the rule
that gives 16 for these assemblies can stay.

### Groups without labels

The sections above judge each measure by the experimental labels. This one
asks whether the measures split the islands into groups on their own, and
whether a cut-off learned that way beats a fixed one. Every measure,
including the existing columns, was fitted with Gaussian mixtures of 1, 2
and 3 components, per assembly and detector (20 cases)¹. The labels were
read only afterwards.

| measure | cases with more than one group² | AUC human, mouse³ | AUC zebrafish³ |
|---|---:|---:|---:|
| k-mer median | 19 of 20 | 0.69–0.98 | 0.74–0.88 |
| k-mer mean | 19 of 20 | 0.71–0.97 | 0.73–0.88 |
| soft-masked | 20 of 20 | 0.61–0.95 | 0.74–0.88 |
| entropy 2 | 9 of 20 | 0.51–0.75 | 0.50–0.54 |
| entropy 4 | 6 of 20 | 0.52–0.80 | 0.50–0.58 |
| DUST max | 4 of 20 | 0.52–0.79 | 0.52–0.55 |
| length | 4 of 20 | 0.61–0.84 | 0.50–0.68 |
| obs/exp | 4 of 20 | 0.51–0.73 | 0.50–0.65 |
| GC | 3 of 20 | 0.58–0.79 | 0.50–0.55 |
| CpG density | 3 of 20 | 0.52–0.86 | 0.51–0.62 |
| score | 1 of 12 | 0.68–0.88 | 0.51–0.52 |
| p-value | 0 of 4 | 0.65–0.68 | 0.51 |
| flank CpG | 0 of 20 | 0.51–0.70 | 0.60–0.67 |
| CpG spacing | 0 of 20 | 0.50–0.65 | 0.50–0.60 |

1. EM on the standardized measure, on five random subsamples of at most
   20 000 islands. Every component's variance is raised by (0.1 SD of the
   measure)², so that a component cannot collapse onto a value that many
   islands share, such as a median copy number of 1.
2. K groups: in all five subsamples the K-component fit has K peaks, the
   distribution of the islands itself falls by at least 10 % between them,
   and the subsamples agree on the grouping (adjusted Rand index at least
   0.8). The criteria were fixed before this run, after a first look at the
   same tables. A likelihood criterion cannot choose K here: with so many
   islands, every departure from a Gaussian shape earns another component.
3. AUC of the two components of the 2-component fit against the labels, in
   the better direction per case, also where the measure counts as one
   group.

![Distributions of six measures for the ucsc islands of four assemblies, with the two components fitted to each](../results/measures/mixtures.svg)

The islands of `ucsc` and the two components fitted to each measure, with
the number of groups found.

What the table and the figure show:
- **k-mer measures**: the only candidates that split the islands in nearly
  every case. Of the median's two components, the lower has its centre at
  1–3 copies and the higher at 80 to 12 000. The lower one holds the
  labelled islands in all 20 cases: 0.33–0.99 of its islands are labelled
  in human and mouse, against 0.03–0.28 in the higher one; in zebrafish
  0.19–0.52 against 0.02–0.04.
- **soft-masked**: splits every case too, but needs a repeat annotation.
- **existing columns**: 15 of 96 cases have more than one group. For
  `ucsc` in human, length and GC split off a group of short islands
  (centre 260 bp) and one of low GC (centre 0.61), of which 0.70–0.71
  belong to the higher component of the k-mer mean, against 0.10–0.13 of
  the other islands: largely the repeats again. That length is close to
  that of an Alu element (about 300 bp); this was not checked against a
  repeat annotation.
- **entropy, DUST**: where they split, it is usually a small group of
  low-complexity islands (at most 0.18 of the islands). In zebrafish both
  sides of these splits are rarely labelled (0.06–0.17).
- **flank CpG, CpG spacing**: one broad distribution everywhere.
- **a narrower minimum width** (0.05 instead of 0.1) changes the number of
  cases with more than one group by at most one for every measure.

**Several measures together.** Two components fitted to several measures at
once add little to the k-mer mean, or make it worse:

| measures | stable cases⁴ | AUC median | AUC human, mouse | AUC zebrafish |
|---|---:|---:|---:|---:|
| k-mer mean alone | 19 of 20 | 0.83 | 0.71–0.97 | 0.73–0.88 |
| k-mer mean + flank CpG | 19 of 20 | 0.85 | 0.62–0.99 | 0.74–0.90 |
| existing columns | 13 of 20 | 0.68 | 0.54–0.87 | 0.51–0.68 |
| existing + k-mer mean + flank CpG | 11 of 20 | 0.81 | 0.52–0.98 | 0.50–0.64 |
| existing + all 14 | 16 of 20 | 0.79 | 0.50–0.97 | 0.53–0.80 |

4. Every pair of subsamples agrees with an adjusted Rand index of at least
   0.8.

Adding the flank contrast raises the AUC in 13 of 20 cases, by at most
0.05, and lowers it for `hmm` in human (0.77 to 0.62 on hg19). With the
existing columns the result in zebrafish falls close to chance: the
components follow whatever varies most, which is not what separates
labelled from unlabelled islands.

**A learned cut-off.** The copy number at which the lower component gives
way to the higher one is a cut-off learned from the genome alone. Cases in
which it has a higher MCC against the labels than a fixed cut-off:

| fixed cut-off of the k-mer median | human, mouse | zebrafish |
|---|---:|---:|
| ≤ 2 | 8 of 15 | 0 of 5 |
| ≤ 3 | 3 of 15 | 3 of 5 |
| ≤ 5 | 0 of 15 | 4 of 5 |
| ≤ 10 | 6 of 15 | 4 of 5 |

It varies little between subsamples, but a lot between detectors (hg19:
7.6 for `takai-jones`, 29 for `ucsc`). On hg38 it is too high for every
detector (7.4–29.7 copies, where ≤ 2 and ≤ 3 both have a higher MCC): the
fit places it between two centres that are orders of magnitude apart.

In short: without any label, the copy number splits the islands into
unique and repeated sequence, and the labels confirm that the
non-methylated islands are in the unique group. No sequence measure
outside the k-mer family does this across organisms. The groups are not "real" and "false" islands:
in zebrafish at least half of the unique islands are unlabelled in every
detector but `ucsc`. A learned cut-off is not better than a fixed one of a
few copies.

Code: [`scripts/measures/mixtures.py`](../scripts/measures/mixtures.py);
every case: `results/measures/summary.md`, "Groups without labels".

### Read coverage of the repeated islands

An island outside the atlas's unmethylated regions was either measured as
methylated or not measured at all, because no read could be placed on it.
The labels do not tell the two apart. The atlas's read counts per CpG do:
one sample of each of eight cell types (`hma.beta` in `config/config.yaml`),
hg38, islands of `ucsc`; every detector is in
`results/measures/summary.md`, "Read coverage of the repeated islands".

| k-mer median | islands | not measured¹ | methylated² | non-methylated³ | non-methylated, of the measured |
|---|---:|---:|---:|---:|---:|
| ≤ 5 | 27 403 | 0.02 | 0.23 | 0.75 | 0.76 |
| > 5 to 100 | 2 743 | 0.15 | 0.66 | 0.19 | 0.23 |
| > 100 to 10 000 | 6 067 | 0.04 | 0.87 | 0.09 | 0.09 |
| > 10 000 | 15 187 | 0.02 | 0.94 | 0.04 | 0.04 |

1. In none of the samples do at least half of the island's CpGs, and at
   least four of them, have five or more reads.
2. Measured, and not non-methylated in any sample.
3. In at least one sample, four neighbouring measured CpGs have at most
   15 % methylated reads, pooled. This follows the atlas's own rule (at
   least 85 % of the fragments unmethylated, at least four CpGs). The rules
   were fixed before the data were read.

What the table shows:
- **> 10 000 copies**: nearly all of these islands are measured, and 0.94
  are methylated in every sample that measures them. The most repeated
  islands are unlabelled because they are methylated, not because reads are
  missing.
- **> 5 to 100 copies**: the gap in the data is here. 0.15 of the islands
  are not measured (0.15–0.23 over the detectors), and 0.23 of the measured
  ones are non-methylated (0.13–0.35). A cut-off of 5 loses some real
  islands in this range, which holds 5 % of the `ucsc` islands.
- **≤ 5 copies**: 0.76 of the measured islands are non-methylated, close to
  the 0.73 that the atlas regions label.

Leaving out the islands that were not measured hardly changes the AUC of
the k-mer median: 0.118 instead of 0.116 for `ucsc`, and at most 0.015 more
for any detector.

In short: in human the k-mer measure does not owe its result to missing
reads. For mouse and zebrafish, where Bio-CAP is the only reference, the
same check was not made.

Code: [`scripts/measures/coverage.py`](../scripts/measures/coverage.py).

### Cost on hg38

Time and peak memory of each family of measures on the whole hg38
assembly, for the calls of all five runs on the primary chromosomes at
once (1 043 714 calls)¹. Each step is one process of the Python
prototype on one thread².

| step | measures | wall time, median (range) | over `none` | peak memory (MiB) |
|---|---|---:|---:|---:|
| `none` | none: reads the assembly and the calls | 58.1 s (57.7–60.1) | – | 4 866 |
| `soft` | soft-masked | 59.4 s (58.3–60.3) | +1.4 s | 4 866 |
| `flank` | the three flank measures | 78.4 s (77.8–79.2) | +20.3 s | 4 866 |
| `complexity` | entropy 2–4, DUST max and mean | 66.0 s (65.5–67.6) | +7.9 s | 4 866 |
| `spacing` | CpG spacing, largest CpG gap, CpG_MI | 62.1 s (61.9–64.4) | +4.1 s | 4 866 |
| `kmer` | the four k-mer measures³ | 1 006 s (1 004–1 011) | – | 11 203 |
| `shuffle` | one shuffled assembly, 10 kb windows⁴ | 157.6 s (157.1–158.2) | – | 4 943 |

1. `ucsc` 51 400, `ggf` 361 921, `takai-jones` 26 441, `cpgcluster`
   198 445, `hmm` 80 428.
2. CPU time equals the wall time within 1.5 s in every step (one
   thread). One warm-up run and five timed runs per step with
   `/usr/bin/time -v`, the warm-up left out, so the assembly was in the
   file cache. The steps `soft` to `spacing` each compute one family;
   `none` reads the inputs and computes no measure, so its time is part
   of each of them.
3. A separate pass: the distinct canonical 16-mers of the islands
   (81 236 043), their counts over the 2 948 609 696 k-mers of the
   assembly, then the measures per island; this includes its own reading
   of the assembly. The prototype holds per-base arrays of a whole
   chromosome (8 bytes per base for the k-mer codes); the table a
   k-mer count needs (the distinct island k-mers and their counts, 8
   bytes each) is 1.3 GB here.
4. The primary chromosomes, written as FASTA. The detector runs on the
   shuffled copy are not included; they cost what a cpgisle run costs on
   hg38 (`reports/bench-hg38.md`).

What the table shows:
- **Sequence measures**: 1–20 s on top of reading the inputs for about a
  million calls, with no more memory; the flank measures cost the most
  (they read 2 kb on each side of every call).
- **k-mer measures**: 17 min and 11 GB, 13 times the slowest sequence
  step and more than twice its memory. A cpgisle detector takes 14.6–44.0 s on one
  thread on hg38 (`results/bench/hg38_genome.md`), so the k-mer count in
  this prototype costs 23–69 times a detector run.
- **Shuffle**: 2.6 min per shuffled assembly; the null model of the
  brief needs one per window and assembly.

In short: every sequence measure is cheap; the k-mer median, the measure
that matters most, needs a second pass over all k-mers of the assembly
and memory for the islands' distinct k-mers.

## Recommendations for cpgisle

For the cpgisle session; the definitions are those of the
[Measures](#measures) table and its notes.

- **Implement the k-mer copy number** as an island column: the median
  genome-wide copy number of the island's canonical k-mers, k the smallest
  with 4^k at least the length of the input (16 for these vertebrate
  assemblies; 15 and 17 give the same result), k-mers with N left out, no
  value for an island without one.
  It is the only measure that separates the islands in all three
  organisms, it adds the most to the existing columns, it needs no repeat
  annotation, and its cut-offs carry between organisms. Counts here were
  taken over the whole assembly without alternative haplotypes and fix
  patches (`_alt`, `_hap`, `_fix`), which duplicate primary sequence;
  whether cpgisle leaves such sequences out by name, or counts what the
  user gives it, is for the cpgisle session to decide.
- **Implement the flank contrast** as a column (flank CpG: log2 of the
  island's CpG density over that of its 2 kb flanks pooled, 0.5 added to
  the flanks' CpG count, N bases left out, flanks clipped at sequence
  ends, no value when the flanks have fewer than 500 A, C, G or T bases).
  It adds to the k-mer median in every organism, but its direction differs
  between organisms, so it is not a filter.
- **Cost:** the sequence measures cost seconds for a million calls on
  hg38. The k-mer median needs a second pass over every k-mer of the
  input and a table of the islands' distinct k-mers with their counts
  (1.3 GB for the five runs on hg38); in the one-thread Python prototype
  it took 17 min and 11 GB ([Cost on hg38](#cost-on-hg38)). Whether it is
  computed by default or on request is for the cpgisle session to decide.
- **No default filter.** cpgisle's detectors implement the published
  methods exactly; a filter would change what they report. An optional
  filter on the k-mer median is supported by the fixed cut-offs above: a
  cut-off of a few copies (≤ 5 there) works in all three organisms, while
  ≤ 1 drops more than half of the labelled human islands, whose GC-rich
  16-mers recur by chance.
- **No mixture model.** A cut-off learned from the islands of each run is
  not better than a fixed one ([Groups without
  labels](#groups-without-labels)), and it would make an island's class
  depend on the other islands of the run. The columns are enough for a
  user who wants to fit one.
- **Not recommended:** entropy, DUST, the CpG spacing measures and CpG_MI
  (small or no gain, none in zebrafish); the soft-masked fraction is not
  needed, since the k-mer median does as well without an annotation.
- **Null model:** not as a false-discovery estimate. It depends mostly on
  the window and leaves out the calls on repeats, the main source of
  unlabelled calls.

Reports and plots stay outside cpgisle core (brief); how to produce them
is decided later.

## Prior work

The literature check is in cpgisle's `docs/PRIOR_ART.md`, section "Island
quality measures" (2026-12-21); what follows says how these results
relate to it.

- **Bock et al. 2007** ("CpG island strength") is the main precedent for a per-island score. It combines
  repeat, DNA-structure and island attributes and is trained on human
  epigenome data of chromosomes 21 and 22; its repeat attributes need a
  repeat annotation. The measures here need neither an annotation nor
  training data, have one definition for every organism, and were
  evaluated in human, mouse and zebrafish against two independent
  references; the k-mer median stands in for the repeat annotation.
- **WindowMasker** (Morgulis et al. 2006b) and **Red** (Girgis 2015)
  find repeats from the
  genome's own k-mer counts. The k-mer measure here is that idea, used as
  a per-island column and checked against soft-masking; it is not new.
- **CpG_MI** (Su et al. 2010) scores the
  distances between neighbouring CpGs. Here its statistic adds more than
  our spacing measures, and at most 0.002 once the 14 measures are in.
- **Shuffled sequence as a background:** Hackenberg et al. 2006 placed
  experimental islands in dinucleotide-shuffled sequence of chromosome 22
  for a benchmark. The per-organism, per-detector estimate here shows how
  strongly such an estimate depends on the shuffle's window.
- **Flank contrast:** no published per-island measure of CpG content
  relative to the flanks was found in the literature check.

## References

- Altschul SF, Erickson BW. Significance of nucleotide sequence
  alignments: a method for random sequence permutation that preserves
  dinucleotide and codon usage. *Mol Biol Evol* 2(6):526–538, 1985.
- Bock C, Walter J, Paulsen M, Lengauer T. CpG island mapping by epigenome
  prediction. *PLoS Comput Biol* 3(6):e110, 2007.
- Girgis HZ. Red: an intelligent, rapid, accurate tool for detecting
  repeats de-novo on the genomic scale. *BMC Bioinformatics* 16:227, 2015.
- Hackenberg M et al. CpGcluster: a distance-based algorithm for
  CpG-island detection. *BMC Bioinformatics* 7:446, 2006.
- Kandel D, Matias Y, Unger R, Winkler P. Shuffling biological sequences.
  *Discrete Appl Math* 71:171–185, 1996.
- Long HK et al. *eLife* 2:e00348, 2013 (Bio-CAP; as on the Reference
  sets page).
- Loyfer N et al. *Nature* 613:355, 2023 (Human Methylation Atlas; as on
  the Reference sets page).
- Morgulis A, Gertz EM, Schäffer AA, Agarwala R. A fast and symmetric DUST
  implementation to mask low-complexity DNA sequences. *J Comput Biol*
  13(5):1028–1040, 2006 (2006a).
- Morgulis A, Gertz EM, Schäffer AA, Agarwala R. WindowMasker:
  window-based masker for sequenced genomes. *Bioinformatics*
  22(2):134–141, 2006 (2006b).
- Schmieder R, Edwards R. Quality control and preprocessing of
  metagenomic datasets. *Bioinformatics* 27(6):863–864, 2011.
- Su J, Zhang Y, Lv J, Liu H, Tang X, Wang F, Qi Y, Feng Y, Li X. CpG_MI:
  a novel approach for identifying functional CpG islands in mammalian
  genomes. *Nucleic Acids Res* 38(1):e6, 2010.

## Setup and reproduction

- Date: 2026-12-21; the cost on hg38 on 2026-12-22; the groups without
  labels on 2026-12-23. cpgisle 0.3.2 (pinned in `config/tools.yaml`), the
  existing whole-assembly outputs of its five runs
  (`work/diff/{asm}_genome/raw/cpgisle.*.out`, from the Reference sets
  analysis), and new runs with the same definitions on whole mm39 and
  danRer11 for the soft-masking check.
- Inputs: the soft-masked UCSC FASTA of each assembly
  (`work/inputs/{asm}_genome_soft.fa`, from `data/{asm}/genome.fa.gz`;
  sources and checksums in `config/config.yaml`), the reference sets of
  the Reference sets page (`work/refsets/{asm}/`).
- Environment: `envs/measures.yaml` (Python 3.12, numpy 2.5, numba 0.68,
  scikit-learn 1.10, pandas 3.1, scipy 1.18), exact builds in
  `envs/measures.lock.txt`. Shuffle seed 1 (`measures.null_seed`); the
  shuffle draws from numba's generator, seeded per sequence.
- Machine: `results/bench/machine.txt`; 16 threads for cpgisle, one per
  measure job. The cost steps ran one at a time with no other analysis
  running; desktop applications kept the load average at about 1.
- Commands:

  ```bash
  export PATH=$PWD/work/envs/workflow/bin:$PATH
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures
  ```

  The target computes the measures (`work/measures/{asm}/`), the shuffled
  assemblies and their calls (`work/measures/null/`) and the evaluation
  (`results/measures/*.tsv`, `results/measures/summary.md`).
  `python -I scripts/measures/measures.py selftest` checks the shuffle
  (dinucleotide counts, end letters, N positions, uniformity on a small
  case), the canonical k-mer codes and the DUST score. The k check
  (k = 15 and 17 on hg19 and danRer7, `measures.k_check`) and the copies
  of one island's 16-mers (rule `measures_where`) are part of the
  target, and so are the Gaussian mixtures (rule `measures_mixtures`,
  settings in `measures.mixtures`; 3.4 min) and the check of the read counts
  (rule `measures_coverage`; 50 s, after a download of 470 MB from GEO on
  2026-12-23, checksums in `config/config.yaml`).
  `python -I scripts/measures/mixtures.py selftest` checks the number of
  groups on nine simulated distributions, six of which (one Gaussian,
  skewed, cut, flat, or two that overlap) must give one group. The cost on hg38 is a separate target, to run alone (about
  2.5 h), followed by the summary:

  ```bash
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime measures_cost
  snakemake -s workflow/Snakefile --use-conda --cores 16 --resources mem_mb=27000 --rerun-triggers=mtime -R measures_summary measures_summary
  ```

  It writes `results/measures/cost.tsv` from the `/usr/bin/time -v`
  records in `work/measures/cost/`.

## Open points

- The section [Recommendations for cpgisle](#recommendations-for-cpgisle) goes
  to the cpgisle session after the user's review.
