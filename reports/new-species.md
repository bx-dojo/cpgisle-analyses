# Two findings tested on four more vertebrates

Whether the copy number cut-offs hold, and whether sequence methods find
non-methylated regions, in chicken, platypus, lizard and frog: four species
that played no part in either finding.

In short:
- **The copy number cut-offs do not carry over to all four species.** By the
  criteria fixed before the run they hold in lizard and frog, and fail in
  chicken and platypus.
- **In lizard the result can be an effect of the experiment.** It does not
  hold among the islands on which Bio-CAP could place its reads. In frog it
  does.
- **Platypus is a real cost, not only a missing gain**: a cut-off of 3 loses
  0.20–0.40 of the confirmed islands and raises the share of confirmed
  ones by only 0.03–0.07.
- **The same control on two earlier species**: zebrafish passes, mouse does
  not. The earlier result in mouse can be an effect of the experiment too.
- **Detection is not a matter of mammals against the rest.** It works best in
  chicken, worse in platypus (a mammal) and lizard, and hardly in frog.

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

## Results

Run on 2026-12-26 with cpgisle 0.5.1 and Bowtie 1.3.1.

| species | copy number, every island | copy number, measurable islands | best MCC | detection |
|---|---|---|---:|---|
| chicken | **fails** (1 of 5 detectors) | **fails** (0 of 5) | 0.597 | as in mammals |
| platypus | **fails** (0 of 5) | **fails** (0 of 5) | 0.267 | in between |
| lizard | holds (5 of 5) | **fails** (2 of 5) | 0.207 | in between |
| frog | holds (5 of 5) | holds (4 of 5) | 0.111 | as in zebrafish |

### Copy number

Ranges over the five detectors, every island. "Share": the fraction of the
islands that are confirmed. "Kept": the fraction of the confirmed islands
that pass the cut-off.

| species | AUC | share, all | share, ≤ 3 | kept, ≤ 3 | share, ≤ 5 | kept, ≤ 5 |
|---|---:|---:|---:|---:|---:|---:|
| chicken | 0.295–0.410 | 0.321–0.868 | 0.342–0.879 | 0.982–0.989 | 0.339–0.877 | 0.988–0.993 |
| platypus | 0.389–0.445 | 0.147–0.307 | 0.180–0.359 | 0.595–0.797 | 0.177–0.357 | 0.693–0.843 |
| lizard | 0.075–0.196 | 0.089–0.262 | 0.265–0.661 | 0.786–0.977 | 0.241–0.625 | 0.808–0.986 |
| frog | 0.153–0.230 | 0.053–0.199 | 0.161–0.362 | 0.749–0.841 | 0.139–0.319 | 0.765–0.864 |

- **Share**: rises in all four species for every detector and both cut-offs.
  This part of the earlier finding holds everywhere; its size does not.
- **Chicken**: 0.93–0.98 of the islands have at most 5 copies, so there is
  little to filter. The cut-offs do no harm (at least 0.98 of the confirmed
  islands are kept) and little good.
- **Platypus**: 0.27–0.43 of the islands have more than 5 copies, but many of
  them are confirmed. For `ucsc`, 0.22 of those with more than 5 to 100
  copies are, against 0.32 of those with at most 5. With a cut-off of 3 the
  MCC per base falls in 8 of 10 cases (five detectors, two samples).
- **Lizard**: the largest gain. For `ucsc` the share rises from 0.23 to 0.54
  at ≤ 3, with 0.97 of the confirmed islands kept.
- **Frog**: for `ucsc` the share rises from 0.11 to 0.36, with 0.76 kept.
- Leaving out sequences shorter than 100 kb changes no verdict.

### Islands the experiment could measure

| species | measurable islands | AUC among them | `ucsc`: share, all | `ucsc`: share, ≤ 3 |
|---|---:|---:|---:|---:|
| chicken | 0.849–0.939 | 0.325–0.478 | 0.795 | 0.796 |
| platypus | 0.665–0.753 | 0.451–0.519 | 0.321 | 0.336 |
| lizard | 0.314–0.575 | 0.266–0.343 | 0.506 | 0.559 |
| frog | 0.349–0.596 | 0.136–0.336 | 0.235 | 0.399 |

- **Lizard**: in more than half of the islands of four detectors, and in 0.42
  of those of `hmm`, most reads fit several places. Nearly all islands with
  more than 100 copies are of this kind, so that they are not confirmed says
  little about their methylation. Three detectors miss the AUC of 0.30 by
  0.02 to 0.04.
- **Frog**: holds among the measurable islands too, so there the unplaced
  reads do not explain it.

### Detection

- Chicken has the best agreement of all seven Bio-CAP species (0.597, against
  0.49 in human and 0.44 in mouse), frog nearly the lowest.
- The order follows how many of the non-methylated regions look like CpG
  islands. The share of regions that meet the Gardiner-Garden criteria is
  0.62–0.67 in chicken, 0.44–0.46 in platypus, 0.11–0.12 in lizard and
  0.02–0.04 in frog.
- With at most 3 copies the best MCC rises to 0.321 in lizard and 0.184 in
  frog. In chicken it stays about the same (0.599), in platypus it falls
  (0.255).

## Seen after the run

These points were not fixed beforehand and are no test of anything.

- In lizard, repeated islands that could be measured are rarely confirmed as
  well: for `ucsc`, 0.02 of the measurable islands with more than 5 to 100
  copies, against 0.54 of those with at most 5. This points to a real
  effect, but the fixed criterion was missed and is reported as missed.
- "The filter helps wherever a genome has many repeated islands" is not a
  safe rule either: platypus has many, and it does not help there. Why its
  repeated islands are confirmed so much more often was not studied.

## Consequences for the paper

- Present the copy number as an annotation: it says whether an island is
  likely a repeat, which is true in every species. Filtering is one possible
  use (user's idea, 2026-12-27).
- Do not call the cut-offs general. The evidence, species by species:
  - human, zebrafish and frog: they help, and unplaced reads do not explain
    it (in human by the atlas's read counts, see
    `reports/island-copy-number.md`);
  - mouse and lizard: they help by Bio-CAP, but unplaced reads can explain
    it;
  - chicken: little difference;
  - platypus: they should not be used.
- Zebrafish is not an exception, and the split is not between mammals and
  the other vertebrates.

## Read control for mouse and zebrafish

The earlier result in these two species rests on Bio-CAP as well, and was
never checked for unplaced reads. The same simulated reads, the same
definition of a measurable island and the same criteria are applied to mm9
and danRer7.

Fixed on 2026-12-26, before the reads were aligned: when the criteria hold
among the measurable islands for at least four of the five detectors, the
earlier result stands for that species; otherwise it can be an effect of the
unplaced reads, and the page on the copy number and the paper say so.

Result (2026-12-27, `results/new_species/read_check.md`):

| species | copy number, every island | copy number, measurable islands |
|---|---|---|
| mouse (mm9) | holds (5 of 5 detectors) | **fails** (2 of 5: `takai-jones`, `hmm`) |
| zebrafish (danRer7) | holds (5 of 5) | holds (4 of 5, not `ggf`) |

| species | measurable islands | AUC among them | `ucsc`: share, all | `ucsc`: share, ≤ 3 |
|---|---:|---:|---:|---:|
| mouse | 0.578–0.880 | 0.165–0.389 | 0.974 | 0.977 |
| zebrafish | 0.297–0.572 | 0.197–0.309 | 0.352 | 0.507 |

- **Mouse**: for `ucsc` the share of confirmed islands rises from 0.67 to
  0.97 with at most 3 copies, but among the measurable islands it is 0.97
  without any filter. Most of the gain therefore comes from islands on which
  Bio-CAP could hardly place reads, and it cannot say whether they are
  methylated. Of the few islands with more than 5 to 100 copies that could be
  measured, 0.59 are confirmed. The filter does little harm: 0.92–1.00 of the
  confirmed measurable islands are kept.
- **Zebrafish**: the earlier result stands. Of the measurable `ucsc` islands
  with more than 5 to 100 copies, 0.03 are confirmed, against 0.48 of those
  with at most 5.
- The values for every island equal those of the earlier analysis
  (`results/measures/fixed.tsv`, `auc.tsv`), except the shares for
  `cpgcluster`, which differ by up to 0.025: 0.01–0.03 of its islands are
  shorter than 16 bp and have no copy number. The earlier analysis kept
  them; here they are removed, as by cpgisle's filter.

## Reproduction

```bash
snakemake -s workflow/Snakefile --use-conda --cores 16 \
  --resources mem_mb=22000 --rerun-triggers=mtime new_species
```

- Tables: `results/new_species/summary.md` (every detector, criteria
  applied by the script), `islands.tsv`, `bins.tsv` (islands by copy
  number), `scores.tsv`, `composition.tsv`.
- Code: `scripts/measures/new_species.py`; settings in `config/config.yaml`,
  section `new_species`.
- The verdict table and the table by copy number were added to the script
  after the run; the criteria are the ones above, and the other tables did
  not change.
- About 90 minutes, nearly all of it for the four Bowtie indexes, plus the
  downloads of the genomes. The read control for mouse and zebrafish is the
  target `read_check` (`scripts/measures/read_check.py`), about 30 minutes.
