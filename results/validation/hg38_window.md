# Window detectors vs oracles (chr21)

cpgisle 0.3.2; EMBOSS 6.6.0.0; marceelrf/cpg 0.3.1

| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
|---|---|---|---|---|---|---|
| ggf (A) vs EMBOSS newcpgreport (B) | 5886 | 2022 | 0 | 31.1% | 99.8% | 0.347 |
| ggf with >50% GC, >200 bp (A) vs EMBOSS (B) | 5672 | 2022 | 0 | 32.3% | 99.5% | 0.357 |
| ggf (A) vs marceelrf/cpg gardiner (B) | 5886 | 6907 | 142 | 100.0% | 99.9% | 0.698 |
| takai-jones (A) vs marceelrf/cpg takai (B) | 365 | 729 | 0 | 99.7% | 68.3% | 0.464 |
| takai-jones --min-cpg 0 (A) vs marceelrf/cpg takai (B) | 368 | 729 | 0 | 99.7% | 68.9% | 0.467 |
| ggf (A) vs UCSC unmasked (B) | 5886 | 754 | 0 | 14.8% | 99.7% | 0.230 |
| takai-jones (A) vs UCSC unmasked (B) | 365 | 754 | 0 | 95.9% | 39.5% | 0.549 |
| EMBOSS (A) vs UCSC unmasked (B) | 2022 | 754 | 1 | 45.5% | 92.7% | 0.511 |
| marceelrf/cpg takai (A) vs UCSC unmasked (B) | 729 | 754 | 0 | 83.8% | 56.9% | 0.447 |

## takai-jones --join-gap sweep (chr21)

| comparison | n A | n B | exact | A hit by B | B hit by A | bp Jaccard |
|---|---|---|---|---|---|---|
| takai-jones --join-gap 0 (A) vs UCSC unmasked (B) | 344 | 754 | 0 | 97.7% | 35.7% | 0.493 |
| takai-jones --join-gap 50 (A) vs UCSC unmasked (B) | 360 | 754 | 0 | 95.6% | 38.5% | 0.541 |
| takai-jones --join-gap 100 (A) vs UCSC unmasked (B) | 365 | 754 | 0 | 95.9% | 39.5% | 0.549 |
| takai-jones --join-gap 200 (A) vs UCSC unmasked (B) | 347 | 754 | 0 | 95.7% | 39.9% | 0.559 |
| takai-jones --join-gap 500 (A) vs UCSC unmasked (B) | 336 | 754 | 0 | 95.8% | 40.5% | 0.563 |
