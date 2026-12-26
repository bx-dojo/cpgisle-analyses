# Two findings tested on four more vertebrates

Whether the copy number cut-offs hold, and whether sequence methods find
non-methylated regions, in chicken, platypus, lizard and frog: four species
that played no part in either finding.

## Questions

1. **Copy number.** In human, mouse and zebrafish, islands with a median
   16-mer copy number of at most 3 to 5 are confirmed by the experiments far
   more often than the others (`reports/island-measures.md`). The cut-offs
   were chosen on the genomes that show this. Do they hold on others?
2. **Detection.** The detectors agree with the Bio-CAP regions in human and
   mouse, and hardly at all in zebrafish (`reports/refsets.md`). Is zebrafish
   the exception, or are mammals?

## Data and runs

- **Reference**: the other four species of the Bio-CAP study (Long et al.
  2013, GEO GSE43512), nine samples, on their native assemblies (galGal3,
  ornAna1, anoCar2, xenTro3).
- **Detectors**: cpgisle's five algorithms with their defaults, on the
  unmasked assemblies, with the copy number that cpgisle reports
  (`--measures kmer`).
- **Sequences scored**: the assembled chromosomes in chicken; every sequence
  except the mitochondrion in the other three, which are mostly scaffolds.
- **Confirmed**: an island that overlaps a region of any sample of its
  species by at least 1 bp, as in the earlier analysis.
- **Measurable**: Bio-CAP kept only reads that map to one place, so an
  island in a repeat can be unconfirmed because no read could be placed on
  it. From each island 10 evenly spaced reads of 51 bp (the study's length)
  are aligned with Bowtie, at most two mismatches as in the study. An island
  is measurable when at least half of them align to one place only.

## Criteria, fixed before the run

Written and committed on 2026-12-26, before any detector was run on these
assemblies. The earlier values they refer to are those of the three Bio-CAP
species.

**Copy number.** For one detector in one species the cut-offs hold when all
of these are true:
- the AUC of the copy number is at most 0.30 (0.5: no relation; confirmed
  islands have fewer copies when it is lower; before: 0.02–0.26);
- at both cut-offs, 3 and 5, the share of confirmed islands is higher than
  without a filter;
- at both cut-offs, at least 0.67 of the confirmed islands are kept (the
  lowest value before, rounded).

They hold in a species when they hold for at least four of the five
detectors. The finding carries over when they hold in all four species;
otherwise the paper names the species in which they do not.

**The same among measurable islands.** The same criteria, on the measurable
islands only. If they hold for every island but not here, the result can be
an effect of the reads that could not be placed, and the paper has to say so.

**Detection.** The best MCC per base of the five detectors, over the samples
of a species: at least 0.35 is "as in mammals" (before: 0.44 in mouse, 0.49
in human), at most 0.15 is "as in zebrafish" (before: 0.06), anything
between is "in between".

Whatever comes out is reported, on this page and in the paper.
