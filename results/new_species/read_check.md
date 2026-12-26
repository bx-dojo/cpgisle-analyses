# Read control for species analysed earlier: tables

Written by `scripts/measures/read_check.py`.

## Criteria

| assembly | copy number holds, every island | copy number holds, measurable islands |
|---|---:|---:|
| mm9 | yes (5 of 5) | no (2 of 5) |
| danRer7 | yes (5 of 5) | yes (4 of 5) |

## Copy number: every island

| assembly and detector | islands | measurable | AUC | confirmed, no filter | confirmed, ≤ 3 | confirmed islands kept, ≤ 3 | confirmed, ≤ 5 | confirmed islands kept, ≤ 5 | holds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mm9 cpgisle.ucsc | 23 514 | 0.667 | 0.025 | 0.675 | 0.973 | 0.973 | 0.969 | 0.981 | yes |
| mm9 cpgisle.ggf | 177 485 | 0.744 | 0.235 | 0.292 | 0.427 | 0.893 | 0.412 | 0.936 | yes |
| mm9 cpgisle.takai_jones | 15 089 | 0.880 | 0.020 | 0.897 | 0.991 | 0.979 | 0.988 | 0.986 | yes |
| mm9 cpgisle.cpgcluster | 120 156 | 0.578 | 0.171 | 0.384 | 0.629 | 0.915 | 0.617 | 0.935 | yes |
| mm9 cpgisle.hmm | 34 615 | 0.662 | 0.052 | 0.609 | 0.902 | 0.945 | 0.892 | 0.958 | yes |
| danRer7 cpgisle.ucsc | 44 055 | 0.371 | 0.147 | 0.163 | 0.492 | 0.813 | 0.456 | 0.827 | yes |
| danRer7 cpgisle.ggf | 353 769 | 0.572 | 0.261 | 0.094 | 0.187 | 0.770 | 0.173 | 0.789 | yes |
| danRer7 cpgisle.takai_jones | 11 897 | 0.351 | 0.112 | 0.135 | 0.463 | 0.882 | 0.429 | 0.892 | yes |
| danRer7 cpgisle.cpgcluster | 155 942 | 0.297 | 0.142 | 0.129 | 0.427 | 0.788 | 0.387 | 0.803 | yes |
| danRer7 cpgisle.hmm | 34 391 | 0.322 | 0.162 | 0.150 | 0.474 | 0.794 | 0.444 | 0.803 | yes |

## Copy number: measurable islands

| assembly and detector | islands | measurable | AUC | confirmed, no filter | confirmed, ≤ 3 | confirmed islands kept, ≤ 3 | confirmed, ≤ 5 | confirmed islands kept, ≤ 5 | holds |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| mm9 cpgisle.ucsc | 15 690 | 1.000 | 0.389 | 0.974 | 0.977 | 0.996 | 0.977 | 0.997 | no |
| mm9 cpgisle.ggf | 132 071 | 1.000 | 0.331 | 0.376 | 0.427 | 0.920 | 0.414 | 0.959 | no |
| mm9 cpgisle.takai_jones | 13 286 | 1.000 | 0.248 | 0.993 | 0.995 | 0.995 | 0.994 | 0.997 | yes |
| mm9 cpgisle.cpgcluster | 69 458 | 1.000 | 0.354 | 0.610 | 0.645 | 0.966 | 0.639 | 0.979 | no |
| mm9 cpgisle.hmm | 22 901 | 1.000 | 0.165 | 0.872 | 0.908 | 0.980 | 0.901 | 0.987 | yes |
| danRer7 cpgisle.ucsc | 16 329 | 1.000 | 0.225 | 0.352 | 0.507 | 0.973 | 0.477 | 0.978 | yes |
| danRer7 cpgisle.ggf | 202 204 | 1.000 | 0.309 | 0.138 | 0.195 | 0.895 | 0.182 | 0.910 | no |
| danRer7 cpgisle.takai_jones | 4 173 | 1.000 | 0.242 | 0.334 | 0.474 | 0.973 | 0.451 | 0.976 | yes |
| danRer7 cpgisle.cpgcluster | 46 290 | 1.000 | 0.197 | 0.310 | 0.459 | 0.964 | 0.423 | 0.971 | yes |
| danRer7 cpgisle.hmm | 11 065 | 1.000 | 0.256 | 0.362 | 0.488 | 0.979 | 0.464 | 0.983 | yes |

## Islands by copy number

| assembly and detector | copies | share of the islands | measurable | confirmed | confirmed, measurable islands |
|---|---:|---:|---:|---:|---:|
| mm9 cpgisle.ucsc | > 0 to 5 | 0.683 | 0.971 | 0.969 | 0.977 |
| mm9 cpgisle.ucsc | > 5 to 100 | 0.032 | 0.043 | 0.277 | 0.594 |
| mm9 cpgisle.ucsc | > 100 to 10000 | 0.285 | 0.008 | 0.014 | 0.396 |
| mm9 cpgisle.ucsc | > 10000 to inf | 0.000 | 0.000 | 0.000 | nan |
| mm9 cpgisle.ggf | > 0 to 5 | 0.662 | 0.979 | 0.412 | 0.414 |
| mm9 cpgisle.ggf | > 5 to 100 | 0.124 | 0.543 | 0.112 | 0.142 |
| mm9 cpgisle.ggf | > 100 to 10000 | 0.203 | 0.135 | 0.021 | 0.071 |
| mm9 cpgisle.ggf | > 10000 to inf | 0.011 | 0.051 | 0.057 | 0.093 |
| mm9 cpgisle.takai_jones | > 0 to 5 | 0.896 | 0.979 | 0.988 | 0.994 |
| mm9 cpgisle.takai_jones | > 5 to 100 | 0.028 | 0.080 | 0.373 | 0.697 |
| mm9 cpgisle.takai_jones | > 100 to 10000 | 0.077 | 0.022 | 0.028 | 0.538 |
| mm9 cpgisle.takai_jones | > 10000 to inf | 0.000 | nan | nan | nan |
| mm9 cpgisle.cpgcluster | > 0 to 5 | 0.581 | 0.930 | 0.617 | 0.639 |
| mm9 cpgisle.cpgcluster | > 5 to 100 | 0.099 | 0.249 | 0.137 | 0.208 |
| mm9 cpgisle.cpgcluster | > 100 to 10000 | 0.284 | 0.044 | 0.029 | 0.186 |
| mm9 cpgisle.cpgcluster | > 10000 to inf | 0.009 | 0.043 | 0.105 | 0.064 |
| mm9 cpgisle.hmm | > 0 to 5 | 0.654 | 0.966 | 0.892 | 0.901 |
| mm9 cpgisle.hmm | > 5 to 100 | 0.059 | 0.270 | 0.234 | 0.284 |
| mm9 cpgisle.hmm | > 100 to 10000 | 0.280 | 0.050 | 0.040 | 0.202 |
| mm9 cpgisle.hmm | > 10000 to inf | 0.007 | 0.008 | 0.056 | 0.500 |
| danRer7 cpgisle.ucsc | > 0 to 5 | 0.295 | 0.906 | 0.456 | 0.477 |
| danRer7 cpgisle.ucsc | > 5 to 100 | 0.293 | 0.325 | 0.047 | 0.027 |
| danRer7 cpgisle.ucsc | > 100 to 10000 | 0.410 | 0.019 | 0.035 | 0.041 |
| danRer7 cpgisle.ucsc | > 10000 to inf | 0.001 | 0.043 | 0.043 | 0.000 |
| danRer7 cpgisle.ggf | > 0 to 5 | 0.428 | 0.918 | 0.173 | 0.182 |
| danRer7 cpgisle.ggf | > 5 to 100 | 0.274 | 0.498 | 0.036 | 0.036 |
| danRer7 cpgisle.ggf | > 100 to 10000 | 0.292 | 0.144 | 0.033 | 0.052 |
| danRer7 cpgisle.ggf | > 10000 to inf | 0.006 | 0.038 | 0.056 | 0.099 |
| danRer7 cpgisle.takai_jones | > 0 to 5 | 0.281 | 0.904 | 0.429 | 0.451 |
| danRer7 cpgisle.takai_jones | > 5 to 100 | 0.380 | 0.234 | 0.026 | 0.029 |
| danRer7 cpgisle.takai_jones | > 100 to 10000 | 0.339 | 0.024 | 0.014 | 0.020 |
| danRer7 cpgisle.takai_jones | > 10000 to inf | 0.000 | 0.000 | 0.000 | nan |
| danRer7 cpgisle.cpgcluster | > 0 to 5 | 0.268 | 0.787 | 0.387 | 0.423 |
| danRer7 cpgisle.cpgcluster | > 5 to 100 | 0.247 | 0.287 | 0.045 | 0.028 |
| danRer7 cpgisle.cpgcluster | > 100 to 10000 | 0.458 | 0.032 | 0.025 | 0.044 |
| danRer7 cpgisle.cpgcluster | > 10000 to inf | 0.013 | 0.014 | 0.084 | 0.138 |
| danRer7 cpgisle.hmm | > 0 to 5 | 0.272 | 0.908 | 0.444 | 0.464 |
| danRer7 cpgisle.hmm | > 5 to 100 | 0.245 | 0.258 | 0.045 | 0.021 |
| danRer7 cpgisle.hmm | > 100 to 10000 | 0.462 | 0.024 | 0.036 | 0.052 |
| danRer7 cpgisle.hmm | > 10000 to inf | 0.021 | 0.018 | 0.084 | 0.154 |
