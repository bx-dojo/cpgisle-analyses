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
