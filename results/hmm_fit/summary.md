<!-- made by scripts/hmmfit/summarize.py; do not edit -->
# Fitted HMMs against the untrained runs

## Q1: the species fit against the best untrained run

Per-base MCC over the universe, against the species' samples united.

| species | assembly | species fit | best untrained run | its MCC | difference | reaches it |
|---|---|---:|---|---:|---:|---|
| human | `hg19` | 0.298 | `marceelrf.takai` | 0.512 | −0.214 | **no** |
| mouse | `mm9` | 0.315 | `marceelrf.takai` | 0.422 | −0.106 | **no** |
| zebrafish | `danRer7` | 0.026 | `cpgiscan.ggf` | 0.055 | −0.029 | **no** |
| chicken | `galGal3` | 0.423 | `cpgisle.takai_jones` | 0.574 | −0.151 | **no** |
| platypus | `ornAna1` | 0.302 | `cpgisle.ggf` | 0.263 | +0.039 | yes |
| lizard | `anoCar2` | 0.211 | `cpgisle.hmm` | 0.180 | +0.031 | yes |
| frog | `xenTro3` | 0.133 | `cpgisle.ggf` | 0.094 | +0.039 | yes |


Reached in **3 of 7** assemblies; 5 of 7 were needed: **failed**.


## Q2: the common model against the built-in parameters

Leave-one-species-out: the species itself contributes nothing to the model.

| species | assembly | common model | `cpgisle.hmm` | difference | beats it | pooled instead of averaged |
|---|---|---:|---:|---:|---|---:|
| human | `hg19` | 0.297 | 0.367 | −0.070 | **no** | 0.302 |
| mouse | `mm9` | 0.315 | 0.284 | +0.032 | yes | 0.322 |
| zebrafish | `danRer7` | 0.044 | 0.014 | +0.030 | yes | 0.045 |
| chicken | `galGal3` | 0.356 | 0.490 | −0.134 | **no** | 0.369 |
| platypus | `ornAna1` | 0.225 | 0.256 | −0.031 | **no** | 0.229 |
| lizard | `anoCar2` | 0.203 | 0.180 | +0.022 | yes | 0.200 |
| frog | `xenTro3` | 0.113 | 0.041 | +0.072 | yes | 0.113 |


Beaten in **4 of 7** assemblies; 5 of 7 were needed: **failed**.


## Q3: tissue transfer

Both models out-of-fold, scored against the liver sample; the third sample, where the species has one, is descriptive.

| species | sample scored | testes fit | liver fit | difference | within 0.02 | third sample | testes fit | liver fit |
|---|---|---:|---:|---:|---|---|---:|---:|
| human | `hs_liver` | 0.283 | 0.282 | +0.001 | yes |  |  |  |
| mouse | `mm_liver` | 0.261 | 0.273 | −0.012 | yes | `mm_es` | 0.292 | 0.305 |
| zebrafish | `dr_liver` | 0.035 | 0.024 | +0.011 | yes | `dr_24hpf` | 0.051 | 0.038 |
| chicken | `gg_liver` | 0.384 | 0.395 | −0.011 | yes |  |  |  |
| platypus | `oa_liver` | 0.303 | 0.301 | +0.002 | yes |  |  |  |
| lizard | `ac_liver` | 0.213 | 0.211 | +0.002 | yes |  |  |  |
| frog | `xt_liver` | 0.121 | 0.120 | +0.001 | yes | `xt_stage11` | 0.123 | 0.121 |


Within 0.02 in **7 of 7** assemblies; 5 of 7 were needed: **passed**.


## Controls

| species | species fit | shuffled labels | `cpgisle.hmm` | model of another species |
|---|---:|---:|---:|---:|
| human | 0.298 | 0.209 | 0.367 |  |
| mouse | 0.315 | 0.192 | 0.284 |  |
| zebrafish | 0.026 | 0.000 | 0.014 | 0.047 (`hg19`) |
| chicken | 0.423 | 0.259 | 0.490 |  |
| platypus | 0.302 | 0.289 | 0.256 |  |
| lizard | 0.211 | 0.116 | 0.180 |  |
| frog | 0.133 | 0.051 | 0.041 | 0.104 (`hg19`) |


## Human transfer to hg38

The whole-genome hg19 models run on hg38, against the Methylation Atlas; untrained rows from `results/refsets/hg38/hma.tsv`.

| set | `fit.hg19_all` | `fit.hg19_testes` | best untrained run | its MCC |
|---|---:|---:|---|---:|
| `all` | 0.134 | 0.142 | `cpgisle.takai_jones` | 0.493 |
| `any` | 0.226 | 0.236 | `cpgisle.takai_jones` | 0.528 |
| `Liver-Hep` | 0.183 | 0.193 | `cpgisle.takai_jones` | 0.586 |


## What the models predict

How much of the scored sequence each run calls an island. The labels are broad peaks, so a model fitted on them marks broad regions.

| species | scored Mb | species fit: islands | Mb | share | `cpgisle.hmm` share | shuffled labels: islands | share |
|---|---:|---:|---:|---:|---:|---:|---:|
| human | 2861 | 314 841 | 459 | 0.161 | 0.020 | 13 661 | 0.304 |
| mouse | 2559 | 134 871 | 412 | 0.161 | 0.008 | 1 839 | 0.301 |
| zebrafish | 1355 | 20 919 | 215 | 0.159 | 0.012 | 0 | 0.000 |
| chicken | 985 | 59 676 | 92 | 0.093 | 0.021 | 11 311 | 0.289 |
| platypus | 1842 | 203 103 | 306 | 0.166 | 0.054 | 143 053 | 0.229 |
| lizard | 1701 | 118 676 | 237 | 0.139 | 0.012 | 10 768 | 0.135 |
| frog | 1358 | 58 140 | 270 | 0.199 | 0.011 | 11 517 | 0.146 |


## Why the shuffled control is not near zero

The control moves the regions only within their own sequence, so it keeps which sequences carry labels. CpG per C of the assembly, and of the same sequences weighted by the regions each carries.

| species | sequences with labels | correlation of regions per Mb with CpG per C | assembly | weighted by regions | weighted by labelled bases | shuffled labels, MCC |
|---|---:|---:|---:|---:|---:|---:|
| human | 24 | 0.958 | 0.048 | 0.051 | 0.051 | 0.209 |
| mouse | 21 | 0.953 | 0.040 | 0.041 | 0.041 | 0.192 |
| zebrafish | 25 | 0.380 | 0.098 | 0.098 | 0.098 | 0.000 |
| chicken | 29 | 0.953 | 0.051 | 0.055 | 0.056 | 0.259 |
| platypus | 22 274 | 0.381 | 0.085 | 0.121 | 0.119 | 0.289 |
| lizard | 1 876 | 0.465 | 0.059 | 0.068 | 0.064 | 0.116 |
| frog | 2 145 | 0.276 | 0.069 | 0.070 | 0.068 | 0.051 |


## The folds

Sequences and labelled bases per fold, from `work/hmmfit/{asm}/folds.tsv`.

| species | sequences | folds | sequences per fold | labelled Mb per fold |
|---|---:|---:|---:|---:|
| human | 24 | 5 | 4 to 5 | 29.4–31.0 |
| mouse | 21 | 5 | 4 to 5 | 39.1–41.8 |
| zebrafish | 25 | 5 | 5 | 30.2–30.6 |
| chicken | 31 | 5 | 5 to 8 | 12.6–13.0 |
| platypus | 201 522 | 5 | 4 454 to 183 703 | 23.3–23.3 |
| lizard | 6 456 | 5 | 369 to 4 962 | 13.8–13.8 |
| frog | 19 549 | 5 | 429 to 17 833 | 15.1–15.1 |


## What each fit learnt

From the parameter files: the mean length of each state, the probability of a G after a C (the CpG step) and the mean GC of the emissions. Full table: `results/hmm_fit/parameters.tsv`.

| fit | island length | background length | island CpG step | background CpG step | island GC | background GC |
|---|---:|---:|---:|---:|---:|---:|
| human | 1967 | 53723 | 0.147 | 0.043 | 0.539 | 0.400 |
| mouse | 2682 | 62476 | 0.109 | 0.036 | 0.502 | 0.407 |
| zebrafish | 1698 | 30474 | 0.129 | 0.096 | 0.374 | 0.361 |
| chicken | 2058 | 52504 | 0.192 | 0.043 | 0.563 | 0.399 |
| platypus | 1162 | 25603 | 0.171 | 0.080 | 0.552 | 0.448 |
| lizard | 1971 | 74191 | 0.117 | 0.057 | 0.475 | 0.398 |
| frog | 1621 | 57925 | 0.095 | 0.069 | 0.442 | 0.400 |
| common, without human | 1865 | 50529 | 0.135 | 0.064 | 0.485 | 0.402 |
| common, without mouse | 1746 | 49070 | 0.142 | 0.065 | 0.491 | 0.401 |
| common, without zebrafish | 1910 | 54404 | 0.138 | 0.055 | 0.512 | 0.408 |
| common, without chicken | 1850 | 50732 | 0.128 | 0.064 | 0.481 | 0.402 |
| common, without platypus | 2000 | 55216 | 0.131 | 0.057 | 0.483 | 0.394 |
| common, without lizard | 1865 | 47118 | 0.141 | 0.061 | 0.495 | 0.402 |
| common, without frog | 1923 | 49828 | 0.144 | 0.059 | 0.501 | 0.402 |


## Every row

Per-base MCC of every fitted model and every untrained run, against the united set of each assembly.

| run | human | mouse | zebrafish | chicken | platypus | lizard | frog |
|---|---:|---:|---:|---:|---:|---:|---:|
| `fit.all` | 0.298 | 0.315 | 0.026 | 0.423 | 0.302 | 0.211 | 0.133 |
| `fit.testes` | 0.311 | 0.329 | 0.044 | 0.428 | 0.305 | 0.209 | 0.135 |
| `fit.liver` | 0.308 | 0.338 | 0.032 | 0.440 | 0.301 | 0.206 | 0.134 |
| `fit.common_loso` | 0.297 | 0.315 | 0.044 | 0.356 | 0.225 | 0.203 | 0.113 |
| `fit.common_loso_pooled` | 0.302 | 0.322 | 0.045 | 0.369 | 0.229 | 0.200 | 0.113 |
| `fit.shuffled` | 0.209 | 0.192 | 0.000 | 0.259 | 0.289 | 0.116 | 0.051 |
| `cpg_lh` | 0.382 | 0.275 | 0.034 |  |  |  |  |
| `cpgcluster_pl` | 0.338 | 0.298 | 0.038 |  |  |  |  |
| `cpgifinder` | 0.000 | 0.000 | 0.000 |  |  |  |  |
| `cpgifinder_split` | 0.374 | 0.281 | 0.017 |  |  |  |  |
| `cpgiscan.defaults` | 0.473 | 0.372 | 0.019 |  |  |  |  |
| `cpgiscan.ggf` | 0.310 | 0.288 | 0.055 |  |  |  |  |
| `cpgisle.cpgcluster` | 0.338 | 0.298 | 0.038 | 0.499 | 0.128 | 0.127 | 0.021 |
| `cpgisle.ggf` | 0.347 | 0.311 | 0.054 | 0.509 | 0.263 | 0.150 | 0.094 |
| `cpgisle.ggf_reevaluate` | 0.354 | 0.309 | 0.051 |  |  |  |  |
| `cpgisle.hmm` | 0.367 | 0.284 | 0.014 | 0.490 | 0.256 | 0.180 | 0.041 |
| `cpgisle.takai_jones` | 0.441 | 0.333 | 0.005 | 0.574 | 0.233 | 0.156 | 0.049 |
| `cpgisle.ucsc` | 0.382 | 0.275 | 0.034 | 0.527 | 0.231 | 0.141 | 0.042 |
| `cpgprod` | 0.479 | 0.383 | 0.051 |  |  |  |  |
| `emboss.cpgplot` | 0.333 | 0.266 | 0.035 |  |  |  |  |
| `emboss.cpgplot_w200` | 0.367 | 0.284 | 0.044 |  |  |  |  |
| `emboss.cpgreport` | 0.251 | 0.175 | 0.044 |  |  |  |  |
| `emboss.newcpgreport` | 0.333 | 0.266 | 0.035 |  |  |  |  |
| `emboss.newcpgreport_w200` | 0.367 | 0.284 | 0.044 |  |  |  |  |
| `emboss.newcpgseek` | 0.293 | 0.216 | 0.046 |  |  |  |  |
| `marceelrf.gardiner` | 0.407 | 0.387 | 0.051 |  |  |  |  |
| `marceelrf.gardiner_runningsum` | 0.386 | 0.371 | 0.002 |  |  |  |  |
| `marceelrf.takai` | 0.512 | 0.422 | 0.011 |  |  |  |  |
