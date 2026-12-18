# cpgisle 0.3.1 documentation snapshot

Copied unchanged from https://github.com/bx-dojo/cpgisle at tag `v0.3.1`
(2026-12-10) as background for the analyses. Do not edit these files here;
the living versions are in `../cpgisle/docs/`.

| file | contents |
|---|---|
| `ALGORITHMS.md` | clean-room specifications of every detector and the VERIFY log (§7) of how each ambiguity in the papers was resolved |
| `BENCHMARKS.md` | speed and memory (M2–M9), including the comparison with other tools (M8) |
| `PRIOR_ART.md` | survey of existing tools and the method literature (2026-11-23) |
| `WU_IRIZARRY_SCOPING.md` | scoping of the Wu & Irizarry HMM (makeCGI's model); not implemented |
| `validation/ucsc_m1.md` | `ucsc` vs the UCSC hg38 tracks, and the UCSC quirks found |
| `validation/window_m3.md` | `ggf` and `takai-jones` vs EMBOSS and marceelrf/cpg |
| `validation/cpgcluster_m3.md` | `cpgcluster` vs CpGcluster.pl |
| `validation/hmm_m7.md` | `hmm`: tests, simulations, hg38 |
| `validation/flanks_m4.md`, `formats_m5.md`, `chunking_m6.md` | shores/shelves, input formats, determinism under chunking |

The numbers come from development builds (0.1 to 0.3) and mostly single
runs; rerun them with the pinned release before citing them.
