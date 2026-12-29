# HMMs fitted to the experiments, against the untrained methods

Whether a hidden Markov model fitted to experimentally defined
non-methylated regions finds them better than the published, untrained
definitions do, and how far such a model carries to another tissue, another
species and another assay. A prototype: nothing of it goes into cpgisle, and
cpgisle is not changed.

**What a fitted model predicts.** Its labels are the Bio-CAP regions as
published, so it predicts non-methylated regions, not CpG islands by any
published definition. Wherever its scores appear next to the untrained runs,
the two answer different questions: the untrained runs implement a
definition, the fitted model is trained on the answer.

In short:
- **Q1 fails.** The out-of-fold species fit reaches the best untrained run in
  3 of the 7 assemblies, and 5 were needed. It loses by 0.11 to 0.21 MCC
  exactly where the untrained definitions work well (human, mouse, chicken).
- **Q2 fails.** The leave-one-species-out model beats the built-in parameters
  of `cpgisle.hmm` in 4 of 7, and 5 were needed.
- **Q3 passes, 7 of 7.** A model fitted on testes scores against liver within
  0.012 MCC of one fitted on liver, everywhere. Tissue is not what limits
  these models.
- **The three gains are in the species where no definition works** (platypus,
  lizard, frog, +0.031 to +0.039 MCC), and in platypus the control with
  shuffled labels reaches 0.289 against the fit's 0.302, so almost all of that
  gain is which scaffolds carry labels, not island composition.
- **The expectation written before the run was wrong.** Gains were expected in
  human, mouse and chicken and little elsewhere; the opposite happened.
- **The reason is the labels, not the fitting.** Bio-CAP peaks are broad, so a
  model fitted on them calls 9 to 20% of the genome an island, against 1 to 5%
  for `cpgisle.hmm`. It is closer to a detector of CpG-rich regions than of
  islands.
- **The human model does not carry to another assay**: on hg38 against the
  Methylation Atlas it reaches MCC 0.13 to 0.24, against 0.49 to 0.59 for
  `cpgisle.takai_jones`.

## Questions

1. **Species-specific fit.** Does a model fitted on a species' own
   non-methylated regions beat every untrained run on that species?
2. **Common model.** Do parameters averaged over the other six species beat
   the parameters built into cpgisle `hmm` (Durbin et al. 1998, Table 3.1)?
3. **Tissue transfer.** Does a model fitted on testes score against liver as
   well as a model fitted on liver itself?

## Method

**Tool.** cpgisle 0.5.1: `hmm-fit --islands` counts the dinucleotides inside
and outside the labelled regions and writes a parameter file; `detect hmm
--params` runs the two-state model with those parameters. Nothing is added to
cpgisle and no cpgisle source is changed.

**Labels.** The Bio-CAP non-methylated islands (Long et al. 2013, GEO
GSE43512) as published, on the assemblies the peaks were called on, with no
filter on length or composition. Per species, three label sets are fitted:
all samples of the species united (the species fit), the testes sample alone,
and the liver sample alone. Every species has a testes and a liver sample.

**Assemblies and sequences.** The seven Bio-CAP assemblies: hg19 (human),
mm9 (mouse), danRer7 (zebrafish), galGal3 (chicken), ornAna1 (platypus),
anoCar2 (lizard), xenTro3 (frog). The sequences fitted, predicted and scored
are the scored universe of the earlier analyses: the primary chromosomes in
human, mouse, zebrafish and chicken, every sequence except the mitochondrion
in the other three (`reports/refsets.md`, `reports/new-species.md`). The
genomes are the same uppercased, unmasked files every other run reads.

**Sequence split.** Five folds per assembly. The universe sequences are
sorted by the number of labelled bases, largest first, and each is dealt to
the fold with the fewest labelled bases so far, so that the folds hold
similar amounts of label. (The criteria first said round-robin dealing. It
was changed to this before any model was fitted, on the fold sizes alone:
round-robin leaves one fold up to 1.77 times the smallest in anoCar2 and 1.63
in galGal3, this rule at most 1.07 in mm9. Nothing else changed.) A model
is fitted on four folds and predicts on the fifth, and this is rotated: the
out-of-fold prediction covers the whole universe exactly once. No sequence
contributes to the parameters that predict it.

**Decoding, fixed before the run.** `detect hmm --decode viterbi` with
`--min-length 0`, `--min-gc 0` and `--min-obs-exp 0`, the settings of the
existing `cpgisle.hmm` run, and `--break-n 1000` and `--mask none` as
everywhere else. The fit uses the default pseudocount of 1.

**Scoring.** `scripts/refsets/score.py`, as for every run of
`reports/refsets.md`: per-base MCC over the same universe, after uniting
predictions and reference regions and cutting them to it. A fitted model is
one more row next to the untrained runs.

**References scored against.** For questions 1 and 2, the species' samples
united, which is what the species fit is fitted on; for question 3, the liver
sample, and the third sample as well where one exists (`mm_es`, `dr_24hpf`,
`xt_stage11`). Every untrained run is rescored against the united set over
the same universe, so all rows are comparable.

**The untrained runs compared with.** Every run that exists for the assembly:
the 22 runs of `config/runs.yaml` on hg19, mm9 and danRer7, and cpgisle's
five detectors on the other four assemblies (`reports/new-species.md` ran no
other tool there). The comparison is therefore stricter in human, mouse and
zebrafish, where the best of 22 runs is the one to beat; this is stated with
every result.

**Common model.** Each species is fitted once on all its universe sequence
with its united labels. The parameters are averaged with equal weight per
species: each entry of the two dinucleotide matrices and the two mean
lengths. For the test on species X the other six are averaged, so X
contributes nothing (leave-one-species-out). Equal weight matters: ornAna1
has 648 283 regions against 81 772 in galGal3, so pooling the genomes would
let platypus decide the model. Pooling weighted by each species'
dinucleotide and region counts, which is what concatenating the genomes
gives, is reported as a second row; the averaged model is the one the
criteria judge.

**Human transfer.** The whole-genome hg19 models (the species fit and the
testes fit) are run on hg38 and scored against the Methylation Atlas sets
`all`, `any` and `Liver-Hep`: another assay, other cell types and another
assembly, with only the parameters carried over, so no liftover is needed.
Reported next to the hg38 rows of the untrained runs.

**Controls.**
- *Wrong species*: the whole-genome hg19 species model run on xenTro3 and on
  danRer7, scored against their united sets, next to each species' own
  out-of-fold model. A model that scores as well as the species' own learns
  nothing specific.
- *Shuffled labels*: per species, regions of the same sizes as the real ones,
  placed at random in the same sequences (one seed, fixed in
  `config/config.yaml`), fitted and scored exactly like the species fit, and
  scored against the real united set. Expected near zero; it catches
  bookkeeping errors.

## Criteria, fixed before the run

Written and committed before any model was fitted on Bio-CAP labels. MCC is
per base over the universe, as above; values are compared before rounding.

**Q1, species-specific fit.** The out-of-fold MCC of the species fit is at
least the best MCC of any untrained run on the same reference and universe,
in at least 5 of the 7 Bio-CAP assemblies. The best untrained run is chosen
after the fact, per assembly, which favours the untrained side. An equal
value counts as reaching it.

**Q2, common model.** The leave-one-species-out model has a higher MCC than
the built-in parameters of `cpgisle.hmm`, on the same reference and universe,
in at least 5 of the 7 assemblies. An equal value does not count.

**Q3, tissue transfer.** The out-of-fold model fitted on testes, scored
against liver, is at most 0.02 MCC below the out-of-fold model fitted on
liver and scored against liver, in at least 5 of the 7 assemblies. A testes
model that scores higher passes.

**Descriptive, no verdict depends on them:** the human transfer to hg38, the
third sample of the three species that have one, the pooled (concatenation
weighted) common model, and both controls.

## Expected, and reported either way

- Gains in human, mouse and chicken, where the regions are CpG-rich and the
  untrained definitions already work; little or nothing in zebrafish and
  frog, whose regions differ hardly at all in composition from their genomes
  (`reports/refsets.md`, "Composition"). Huska and Vingron (2016,
  [doi:10.1371/journal.pcbi.1005249](https://doi.org/10.1371/journal.pcbi.1005249))
  needed longer sequence patterns than a dinucleotide model and still
  transferred poorly to cold-blooded species.
- A two-state dinucleotide model has few parameters (two 4 × 4 matrices and
  two lengths), so large gains are not expected anywhere.

**Caveat to state with the results.** Regions that are unmethylated only in
tissues the study did not sample are trained as background. Under 2% of each
genome is labelled, so the background frequencies should hardly move, but the
labels are incomplete and the fitted model is scored against the same
incomplete labels.

Whatever comes out is reported, on this page and to the manuscript.

## Results

Run on 2026-12-29 with cpgisle 0.5.1 (`hmm-fit` and `detect hmm --params`),
target `hmm_fit`. Every table of this section is generated by
`scripts/hmmfit/summarize.py` into `results/hmm_fit/summary.md`; the rows
behind them are in `results/hmm_fit/{asm}/scores.tsv`, one per reference set
and run, with the same columns as the reference-set tables.

### Q1: the species fit against the best untrained run

Per-base MCC over the universe, against the species' samples united. The best
untrained run is chosen per assembly after the fact.

| species | assembly | species fit | best untrained run | its MCC | difference | reaches it |
|---|---|---:|---|---:|---:|---|
| human | `hg19` | 0.298 | `marceelrf.takai` | 0.512 | −0.214 | **no** |
| mouse | `mm9` | 0.315 | `marceelrf.takai` | 0.422 | −0.106 | **no** |
| zebrafish | `danRer7` | 0.026 | `cpgiscan.ggf` | 0.055 | −0.029 | **no** |
| chicken | `galGal3` | 0.423 | `cpgisle.takai_jones` | 0.574 | −0.151 | **no** |
| platypus | `ornAna1` | 0.302 | `cpgisle.ggf` | 0.263 | +0.039 | yes |
| lizard | `anoCar2` | 0.211 | `cpgisle.hmm` | 0.180 | +0.031 | yes |
| frog | `xenTro3` | 0.133 | `cpgisle.ggf` | 0.094 | +0.039 | yes |

Reached in 3 of 7; 5 were needed: **Q1 fails**.

- **Where the definitions work, the fit loses by a wide margin**: 0.106 to
  0.214 MCC in human, mouse and chicken. In human 19 of the 22 untrained
  runs score above the fit (all but plain CPGIFinder, which writes no output
  on a genome, and the two EMBOSS running-sum programs); in chicken all five
  cpgisle detectors do.
- **Where no definition works, the fit wins by a little**: platypus, lizard
  and frog, +0.031 to +0.039. Against weak competition: the best untrained run
  there reaches 0.094 to 0.263.
- **Zebrafish stays near chance** with and without fitting (0.026 against
  0.055 for the best untrained run). Fitting a dinucleotide model does not
  find the zebrafish regions either.

### Q2: the common model against the built-in parameters

Leave-one-species-out: the species itself contributes nothing to the model.
The last column pools by counts instead of averaging with equal weight per
species, which is what concatenating the genomes gives; it is reported, not
judged.

| species | assembly | common model | `cpgisle.hmm` | difference | beats it | pooled |
|---|---|---:|---:|---:|---|---:|
| human | `hg19` | 0.297 | 0.367 | −0.070 | **no** | 0.302 |
| mouse | `mm9` | 0.315 | 0.284 | +0.032 | yes | 0.322 |
| zebrafish | `danRer7` | 0.044 | 0.014 | +0.030 | yes | 0.045 |
| chicken | `galGal3` | 0.356 | 0.490 | −0.134 | **no** | 0.369 |
| platypus | `ornAna1` | 0.225 | 0.256 | −0.031 | **no** | 0.229 |
| lizard | `anoCar2` | 0.203 | 0.180 | +0.022 | yes | 0.200 |
| frog | `xenTro3` | 0.113 | 0.041 | +0.072 | yes | 0.113 |

Beaten in 4 of 7; 5 were needed: **Q2 fails**.

- **It loses where Durbin's parameters already do well** (human, chicken) and
  wins where they do badly (frog +0.072, mouse +0.032, zebrafish +0.030,
  lizard +0.022). The built-in parameters are not a weak baseline: they are
  the best of the five cpgisle detectors in lizard, and in human only
  `takai_jones` beats it among the five.
- **Pooling instead of averaging changes little**: at most +0.013 (chicken),
  never a verdict.
- **The common model costs most where the species is unusual**: against each
  species' own fit it loses 0.077 in platypus (0.225 against 0.302), 0.067 in
  chicken and 0.020 in frog, stays within 0.009 in human, mouse and lizard,
  and gains 0.018 in zebrafish, where both are near chance anyway.

### Q3: tissue transfer

Both models out-of-fold, scored against the liver sample. The third sample,
where the species has one, is descriptive.

| species | sample scored | testes fit | liver fit | difference | within 0.02 | third sample | testes fit | liver fit |
|---|---|---:|---:|---:|---|---|---:|---:|
| human | `hs_liver` | 0.283 | 0.282 | +0.001 | yes |  |  |  |
| mouse | `mm_liver` | 0.261 | 0.273 | −0.012 | yes | `mm_es` | 0.292 | 0.305 |
| zebrafish | `dr_liver` | 0.035 | 0.024 | +0.011 | yes | `dr_24hpf` | 0.051 | 0.038 |
| chicken | `gg_liver` | 0.384 | 0.395 | −0.011 | yes |  |  |  |
| platypus | `oa_liver` | 0.303 | 0.301 | +0.002 | yes |  |  |  |
| lizard | `ac_liver` | 0.213 | 0.211 | +0.002 | yes |  |  |  |
| frog | `xt_liver` | 0.121 | 0.120 | +0.001 | yes | `xt_stage11` | 0.123 | 0.121 |

Within 0.02 in 7 of 7; 5 were needed: **Q3 passes**.

- **The tissue the model is fitted on hardly matters.** The largest loss is
  0.012 (mouse), and in four species the testes fit scores higher than the
  liver fit on liver itself. The third samples agree (mouse ES cells,
  zebrafish embryos, frog stage 11).
- This is a weak form of transfer: the samples of one species overlap heavily,
  and a two-state dinucleotide model cannot express much that is
  tissue-specific. It says the limit of these models is not the tissue.

### What the models predict

| species | scored Mb | species fit: islands | Mb | share | `cpgisle.hmm` share | shuffled labels: islands | share |
|---|---:|---:|---:|---:|---:|---:|---:|
| human | 2861 | 314 841 | 459 | 0.161 | 0.020 | 13 661 | 0.304 |
| mouse | 2559 | 134 871 | 412 | 0.161 | 0.008 | 1 839 | 0.301 |
| zebrafish | 1355 | 20 919 | 215 | 0.159 | 0.012 | 0 | 0.000 |
| chicken | 985 | 59 676 | 92 | 0.093 | 0.021 | 11 311 | 0.289 |
| platypus | 1842 | 203 103 | 306 | 0.166 | 0.054 | 143 053 | 0.229 |
| lizard | 1701 | 118 676 | 237 | 0.139 | 0.012 | 10 768 | 0.135 |
| frog | 1358 | 58 140 | 270 | 0.199 | 0.011 | 11 517 | 0.146 |

- **The fitted models are broad.** They call 9 to 20% of the scored sequence
  an island, against 1 to 5% for `cpgisle.hmm` and 1.0% for
  `cpgisle.takai_jones` on hg19. That follows from the labels: Bio-CAP peaks
  are merged within 200 bp and cover 3.5% of hg19, and as whole regions only
  12 to 33% of the human and mouse peaks, and 0.4% of the zebrafish peaks,
  meet the Gardiner-Garden and Frommer criteria (`reports/refsets.md`,
  "Composition").
- **So the fit trades precision for recall**: in human, per base, sensitivity
  0.73 at precision 0.16, against 0.29 and 0.51 for `cpgisle.hmm`. MCC
  punishes that, and so would any user looking for islands.

### What each fit learnt

The mean length of each state, the probability of a G after a C (the CpG
step) and the mean GC of the emissions. Full table:
`results/hmm_fit/parameters.tsv`.

| fit | island length | background length | island CpG step | background CpG step | island GC | background GC |
|---|---:|---:|---:|---:|---:|---:|
| human | 1 967 | 53 723 | 0.147 | 0.043 | 0.539 | 0.400 |
| mouse | 2 682 | 62 476 | 0.109 | 0.036 | 0.502 | 0.407 |
| zebrafish | 1 698 | 30 474 | 0.129 | 0.096 | 0.374 | 0.361 |
| chicken | 2 058 | 52 504 | 0.192 | 0.043 | 0.563 | 0.399 |
| platypus | 1 162 | 25 603 | 0.171 | 0.080 | 0.552 | 0.448 |
| lizard | 1 971 | 74 191 | 0.117 | 0.057 | 0.475 | 0.398 |
| frog | 1 621 | 57 925 | 0.095 | 0.069 | 0.442 | 0.400 |

- **The fits are sane**: the island state is three to four times CpG-richer
  than the background in human, mouse and chicken, and its GC is 0.50 to 0.56
  against 0.40.
- **Zebrafish shows the known reason for its failure in the parameters
  themselves**: island CpG step 0.129 against 0.096, and GC 0.374 against
  0.361. There is almost nothing for a dinucleotide model to separate, which
  is what Long et al. (2013) report for these regions.
- **Frog is the same case** (0.095 against 0.069, GC 0.442 against 0.400).

### Controls

| species | species fit | shuffled labels | `cpgisle.hmm` | model of another species |
|---|---:|---:|---:|---:|
| human | 0.298 | 0.209 | 0.367 |  |
| mouse | 0.315 | 0.192 | 0.284 |  |
| zebrafish | 0.026 | 0.000 | 0.014 | 0.047 (`hg19`) |
| chicken | 0.423 | 0.259 | 0.490 |  |
| platypus | 0.302 | 0.289 | 0.256 |  |
| lizard | 0.211 | 0.116 | 0.180 |  |
| frog | 0.133 | 0.051 | 0.041 | 0.104 (`hg19`) |

**Wrong species.** The human model run on frog reaches 0.104, against 0.133
for frog's own fit and 0.094 for the best untrained run in frog; on zebrafish
it reaches 0.047, above zebrafish's own fit (0.026) and close to the best
untrained run (0.055). A model fitted on human labels is therefore almost as
good on these genomes as a model fitted on their own: what the fit learns is
generic CpG-richness, not something about the species.

**Shuffled labels.** Expected near zero. It is near zero only in zebrafish
(0.000, where the model becomes degenerate and reports no island) and low in
frog (0.051) and lizard (0.116); in human, mouse, chicken and platypus it
reaches 0.192 to 0.289. The reason is in the control itself, not in the
bookkeeping:

| species | sequences with labels | correlation of regions per Mb with CpG per C | assembly | weighted by regions | weighted by labelled bases | shuffled labels, MCC |
|---|---:|---:|---:|---:|---:|---:|
| human | 24 | 0.958 | 0.048 | 0.051 | 0.051 | 0.209 |
| mouse | 21 | 0.953 | 0.040 | 0.041 | 0.041 | 0.192 |
| zebrafish | 25 | 0.380 | 0.098 | 0.098 | 0.098 | 0.000 |
| chicken | 29 | 0.953 | 0.051 | 0.055 | 0.056 | 0.259 |
| platypus | 22 274 | 0.381 | 0.085 | 0.121 | 0.119 | 0.289 |
| lizard | 1 876 | 0.465 | 0.059 | 0.068 | 0.064 | 0.116 |
| frog | 2 145 | 0.276 | 0.069 | 0.070 | 0.068 | 0.051 |

The control keeps the number and the sizes of the regions on every sequence
and moves them only within it, as the method says, so it keeps which
sequences carry labels. Those sequences are the CpG-rich ones: over the
chromosomes of human, mouse and chicken the number of regions per Mb
correlates 0.95 with CpG per C, and in platypus the labelled scaffolds have
CpG per C 0.121 against 0.085 for the assembly, 42% higher. A model fitted on
regions placed at random inside them still separates CpG-rich sequence from
the rest, in blocks of tens of kb (human: 13 661 islands over 871 Mb, on
average 63.7 kb each). Code:
`scripts/hmmfit/shuffle_check.py`, table
`results/hmm_fit/shuffle_check.tsv`.

**What this costs the three gains of Q1.** In platypus the shuffled control
(0.289) is 0.013 below the species fit (0.302) and above every untrained run
(0.263), so that gain says little about island composition. In lizard (0.116
against 0.211) and frog (0.051 against 0.133) the fit is clearly above its
control. A stricter control would move the regions between sequences as well;
this one does not, and the three gains of Q1 should be read with that in
mind.

### Human transfer to hg38

The whole-genome hg19 models run on hg38, against the Methylation Atlas:
another assay, other cell types, another assembly, parameters only.
Descriptive, no criterion depends on it. The untrained rows are from
`results/refsets/hg38/hma.tsv`.

| set | hg19 species fit | hg19 testes fit | best untrained run | its MCC |
|---|---:|---:|---|---:|
| `all` | 0.134 | 0.142 | `cpgisle.takai_jones` | 0.493 |
| `any` | 0.226 | 0.236 | `cpgisle.takai_jones` | 0.528 |
| `Liver-Hep` | 0.183 | 0.193 | `cpgisle.takai_jones` | 0.586 |

- **The model does not carry over.** Against the constitutive core (`all`),
  the set closest to what island methods aim at, it reaches 0.134 against
  0.493 for `cpgisle.takai_jones`; the gap is wider still for `Liver-Hep`.
- The reason is the same breadth: on hg38 the fit reports 316 016 islands
  over 462 Mb, 15.7% of the 2 938 Mb scored. Trained on broad affinity-capture
  peaks, it cannot match a definition on regions defined by bisulfite
  sequencing.

## In the end

A two-state dinucleotide HMM fitted to the Bio-CAP regions does **not** find
them better than the published definitions. It fails Q1 and Q2 and passes
only Q3, which asks the least. The models are not broken: their parameters
separate island from background sensibly, and they transfer between tissues
and even between species. They are simply fitted to the wrong shape of
target, broad affinity-capture peaks, and a two-state model has too few
parameters to express more than "CpG-rich around here".

Three findings carry beyond this prototype:
1. **Training on a reference does not beat a definition** where the definition
   already works. Where it does win (platypus, lizard, frog), the margin is
   small and partly an effect of which sequences carry labels.
2. **The zebrafish and frog failure is in the parameters themselves**: the
   labelled regions differ from their genomes by 0.03 in GC and a third in
   CpG step, so no dinucleotide model, fitted or not, can separate them. This
   is independent evidence for what `reports/refsets.md` reports, and it does
   not contradict Huska and Vingron (2016), whose trained model uses longer
   sequence patterns.
3. **A shuffled-label control has to move regions between sequences too**, or
   it keeps the composition of the sequences that carry labels. In platypus
   that alone reaches MCC 0.289 of 0.302.

**Caveat, as stated before the run.** Regions unmethylated only in tissues the
study did not sample are trained as background. Between 2.6% (lizard) and 5.3%
(zebrafish) of the scored sequence is labelled, so the background frequencies hardly move, but the labels
are incomplete and the fitted models are scored against the same incomplete
labels.

**Nothing of this goes into cpgisle.** `hmm-fit` is a cpgisle 0.5.1 command
that was used as it is; no cpgisle code was changed, and no parameter file
from this page is proposed as a default. Whether anything here is used in the
manuscript is the user's decision.
