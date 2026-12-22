<!-- Copied unchanged on 2026-12-21 from the brief the cpgisle session wrote for this repository. -->

Brief for the cpgisle-analyses session: per-island quality measures
(from the cpgisle session, 2026-12-21)

## Goal
Find per-island measures that separate real CpG islands (signal) from
compositional or repeat-derived calls (noise) across organisms, before any of
them is built into cpgisle. A measure is kept only if it adds to what
cpgisle already reports (length, gc_fraction, cpg_fraction, obs_exp, score,
p_value).

## Constraints
- Sequence only: every measure must be computable from the FASTA alone.
  Many assemblies have no soft-masking, so a repeat annotation may validate
  a measure but never be its input.
- Not circular: the GC, CpG density and obs/exp distributions are cut off
  by each detector's own thresholds. They are the baseline, not candidates.
- Prototype in Python on cpgisle 0.3.2 output (TSV) plus the FASTA. Do not
  change cpgisle from this session; the measures that survive are specified
  in cpgisle's docs/ALGORITHMS.md and implemented there.
- Clean-room rule as before.

## Candidate measures
1. Contrast with the flanks: the island's CpG obs/exp and CpG density
   relative to those of its 2 kb flanks on each side (ratio or difference;
   N excluded; flanks clipped at contig ends).
2. Local complexity: dinucleotide or k-mer entropy (k = 2 to 4) and a
   DUST-style score. Flags (CG)n and satellite repeats.
3. Genome-wide k-mer copy number: for example the median genome-wide count
   of the island's k-mers (k about 15 to 17, by genome size). Flags
   interspersed repeats such as Alu without a repeat library. Validate it
   against the soft-masked fraction on hg38, mm39 and danRer11 (the UCSC
   FASTA are soft-masked): does it reproduce the masking well enough to
   stand in for it on genomes without masking?
4. CpG spacing: coefficient of variation of the CpG distances inside the
   island (and possibly the largest gap relative to the median).
5. Per-organism null: run each detector on a shuffled genome that keeps
   dinucleotide frequencies within local windows (for example 10 kb and
   100 kb), so regional GC is kept. Calls on it estimate the false-discovery
   rate per detector and organism. Report how the estimate depends on the
   window size.
Not a candidate, only a reference where it exists: the soft-masked fraction.

## Evaluation
- Labels: a predicted island overlaps a non-methylated region of the
  existing reference sets (Bio-CAP on hg19, mm9, danRer7; Human Methylation
  Atlas on hg38), on the assemblies the existing scoring uses.
- Per measure, organism and detector: AUC alone, and the gain over a
  baseline model of the existing columns (for example logistic regression
  with and without the measure, cross-validated by chromosome).
- Transfer: whether a cut-off chosen on one organism keeps its precision on
  the others.
- Null model: whether its false-discovery estimate agrees with the fraction
  of calls outside the reference regions.
- Cost: time and memory per measure on hg38 (k-mer counting in particular).

## Literature check (done in the cpgisle session)
See cpgisle docs/PRIOR_ART.md, section "Island quality measures"
(commit fa419fb on feature/prior-art-quality-measures, then develop).
What it means here:
- Bock et al. 2007 ("CpG island strength") is the main precedent; it needs
  a repeat annotation and human epigenome training data. Say how the
  measures differ from it.
- Candidate 3 is the WindowMasker / Red idea (k-mer counts without a repeat
  library); cite them and use the measure, do not claim it.
- Candidate 4 must be compared with CpG_MI (Su et al. 2010, cumulative
  mutual information of CpG distances).
- Candidate 5: Hackenberg et al. 2006 already used a dinucleotide-
  preserving shuffle (Altschul and Erickson 1985) as a benchmark
  background; a per-organism, per-detector estimate was not found.
- No per-island flank-contrast measure was found.

## Back to the cpgisle session
A short report: which measures to implement, their exact definitions
(formulas, k, window sizes, N handling, contig ends) and defaults, with the
evidence. Reports and plots stay outside cpgisle core; how to produce them
is decided later.
