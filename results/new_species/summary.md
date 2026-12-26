# Four more vertebrates: tables

Written by `scripts/measures/new_species.py summary`.

## Criteria

| assembly | copy number holds, every island | same, measurable islands | best MCC | detector and sample | detection |
|---|---:|---:|---:|---:|---:|
| galGal3 | no (1 of 5) | no (0 of 5) | 0.597 | cpgisle.takai_jones, gg_testes | as in mammals |
| ornAna1 | no (0 of 5) | no (0 of 5) | 0.267 | cpgisle.hmm, oa_liver | in between |
| anoCar2 | yes (5 of 5) | no (2 of 5) | 0.207 | cpgisle.hmm, ac_testes | in between |
| xenTro3 | yes (5 of 5) | yes (4 of 5) | 0.111 | cpgisle.ggf, xt_stage11 | as in zebrafish |

## Copy number: every island

| assembly and detector | islands | measurable | AUC | confirmed, no filter | confirmed, ≤ 3 | confirmed islands kept, ≤ 3 | confirmed, ≤ 5 | confirmed islands kept, ≤ 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| galGal3 cpgisle.ucsc | 20 040 | 0.923 | 0.408 | 0.767 | 0.785 | 0.988 | 0.782 | 0.992 |
| galGal3 cpgisle.ggf | 86 081 | 0.881 | 0.358 | 0.321 | 0.342 | 0.984 | 0.339 | 0.990 |
| galGal3 cpgisle.takai_jones | 16 860 | 0.939 | 0.410 | 0.868 | 0.879 | 0.989 | 0.877 | 0.993 |
| galGal3 cpgisle.cpgcluster | 57 718 | 0.849 | 0.375 | 0.574 | 0.616 | 0.982 | 0.611 | 0.988 |
| galGal3 cpgisle.hmm | 33 270 | 0.907 | 0.295 | 0.626 | 0.650 | 0.983 | 0.646 | 0.989 |
| ornAna1 cpgisle.ucsc | 120 814 | 0.753 | 0.445 | 0.280 | 0.316 | 0.751 | 0.316 | 0.822 |
| ornAna1 cpgisle.ggf | 678 980 | 0.742 | 0.419 | 0.147 | 0.180 | 0.595 | 0.177 | 0.693 |
| ornAna1 cpgisle.takai_jones | 99 743 | 0.729 | 0.413 | 0.307 | 0.359 | 0.678 | 0.357 | 0.777 |
| ornAna1 cpgisle.cpgcluster | 134 861 | 0.665 | 0.389 | 0.265 | 0.335 | 0.797 | 0.336 | 0.843 |
| ornAna1 cpgisle.hmm | 188 939 | 0.721 | 0.411 | 0.261 | 0.310 | 0.763 | 0.309 | 0.829 |
| anoCar2 cpgisle.ucsc | 42 150 | 0.447 | 0.105 | 0.234 | 0.542 | 0.973 | 0.509 | 0.980 |
| anoCar2 cpgisle.ggf | 324 235 | 0.374 | 0.196 | 0.089 | 0.265 | 0.786 | 0.241 | 0.808 |
| anoCar2 cpgisle.takai_jones | 26 884 | 0.405 | 0.075 | 0.262 | 0.661 | 0.977 | 0.625 | 0.985 |
| anoCar2 cpgisle.cpgcluster | 151 218 | 0.314 | 0.095 | 0.147 | 0.485 | 0.933 | 0.446 | 0.942 |
| anoCar2 cpgisle.hmm | 47 675 | 0.575 | 0.137 | 0.247 | 0.474 | 0.977 | 0.437 | 0.986 |
| xenTro3 cpgisle.ucsc | 42 658 | 0.368 | 0.167 | 0.111 | 0.362 | 0.763 | 0.319 | 0.777 |
| xenTro3 cpgisle.ggf | 258 406 | 0.596 | 0.220 | 0.081 | 0.161 | 0.811 | 0.139 | 0.842 |
| xenTro3 cpgisle.takai_jones | 9 302 | 0.524 | 0.230 | 0.199 | 0.351 | 0.841 | 0.308 | 0.864 |
| xenTro3 cpgisle.cpgcluster | 213 119 | 0.349 | 0.153 | 0.053 | 0.249 | 0.749 | 0.207 | 0.765 |
| xenTro3 cpgisle.hmm | 38 965 | 0.453 | 0.181 | 0.102 | 0.280 | 0.753 | 0.232 | 0.788 |

## Copy number: islands where at least half of the simulated reads align to one place

| assembly and detector | islands | measurable | AUC | confirmed, no filter | confirmed, ≤ 3 | confirmed islands kept, ≤ 3 | confirmed, ≤ 5 | confirmed islands kept, ≤ 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| galGal3 cpgisle.ucsc | 18 503 | 1.000 | 0.476 | 0.795 | 0.796 | 0.998 | 0.796 | 0.999 |
| galGal3 cpgisle.ggf | 75 847 | 1.000 | 0.396 | 0.349 | 0.352 | 0.995 | 0.351 | 0.998 |
| galGal3 cpgisle.takai_jones | 15 837 | 1.000 | 0.478 | 0.886 | 0.886 | 0.998 | 0.886 | 1.000 |
| galGal3 cpgisle.cpgcluster | 48 986 | 1.000 | 0.457 | 0.636 | 0.639 | 0.996 | 0.638 | 0.999 |
| galGal3 cpgisle.hmm | 30 182 | 1.000 | 0.325 | 0.658 | 0.660 | 0.996 | 0.659 | 0.999 |
| ornAna1 cpgisle.ucsc | 90 943 | 1.000 | 0.507 | 0.321 | 0.336 | 0.837 | 0.336 | 0.904 |
| ornAna1 cpgisle.ggf | 504 068 | 1.000 | 0.451 | 0.168 | 0.191 | 0.682 | 0.190 | 0.782 |
| ornAna1 cpgisle.takai_jones | 72 714 | 1.000 | 0.480 | 0.353 | 0.373 | 0.776 | 0.372 | 0.876 |
| ornAna1 cpgisle.cpgcluster | 89 695 | 1.000 | 0.519 | 0.333 | 0.349 | 0.874 | 0.350 | 0.913 |
| ornAna1 cpgisle.hmm | 136 141 | 1.000 | 0.494 | 0.312 | 0.328 | 0.852 | 0.328 | 0.914 |
| anoCar2 cpgisle.ucsc | 18 840 | 1.000 | 0.322 | 0.506 | 0.559 | 0.995 | 0.537 | 0.998 |
| anoCar2 cpgisle.ggf | 121 162 | 1.000 | 0.321 | 0.206 | 0.273 | 0.903 | 0.252 | 0.925 |
| anoCar2 cpgisle.takai_jones | 10 884 | 1.000 | 0.343 | 0.631 | 0.676 | 0.992 | 0.654 | 0.997 |
| anoCar2 cpgisle.cpgcluster | 47 447 | 1.000 | 0.266 | 0.428 | 0.513 | 0.982 | 0.483 | 0.987 |
| anoCar2 cpgisle.hmm | 27 421 | 1.000 | 0.288 | 0.418 | 0.489 | 0.992 | 0.457 | 0.997 |
| xenTro3 cpgisle.ucsc | 15 711 | 1.000 | 0.207 | 0.235 | 0.399 | 0.924 | 0.376 | 0.932 |
| xenTro3 cpgisle.ggf | 153 984 | 1.000 | 0.260 | 0.118 | 0.173 | 0.890 | 0.154 | 0.915 |
| xenTro3 cpgisle.takai_jones | 4 879 | 1.000 | 0.336 | 0.319 | 0.374 | 0.950 | 0.355 | 0.962 |
| xenTro3 cpgisle.cpgcluster | 74 306 | 1.000 | 0.136 | 0.115 | 0.293 | 0.900 | 0.252 | 0.912 |
| xenTro3 cpgisle.hmm | 17 657 | 1.000 | 0.200 | 0.177 | 0.298 | 0.901 | 0.259 | 0.929 |

## Copy number: islands on long sequences

| assembly and detector | islands | measurable | AUC | confirmed, no filter | confirmed, ≤ 3 | confirmed islands kept, ≤ 3 | confirmed, ≤ 5 | confirmed islands kept, ≤ 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| galGal3 cpgisle.ucsc | 20 040 | 0.923 | 0.408 | 0.767 | 0.785 | 0.988 | 0.782 | 0.992 |
| galGal3 cpgisle.ggf | 86 079 | 0.881 | 0.358 | 0.321 | 0.342 | 0.984 | 0.339 | 0.990 |
| galGal3 cpgisle.takai_jones | 16 860 | 0.939 | 0.410 | 0.868 | 0.879 | 0.989 | 0.877 | 0.993 |
| galGal3 cpgisle.cpgcluster | 57 718 | 0.849 | 0.375 | 0.574 | 0.616 | 0.982 | 0.611 | 0.988 |
| galGal3 cpgisle.hmm | 33 269 | 0.907 | 0.295 | 0.626 | 0.650 | 0.983 | 0.646 | 0.989 |
| ornAna1 cpgisle.ucsc | 42 193 | 0.848 | 0.485 | 0.324 | 0.355 | 0.836 | 0.356 | 0.894 |
| ornAna1 cpgisle.ggf | 339 851 | 0.806 | 0.410 | 0.138 | 0.172 | 0.666 | 0.169 | 0.754 |
| ornAna1 cpgisle.takai_jones | 34 963 | 0.791 | 0.411 | 0.348 | 0.408 | 0.772 | 0.406 | 0.857 |
| ornAna1 cpgisle.cpgcluster | 103 340 | 0.712 | 0.409 | 0.261 | 0.320 | 0.809 | 0.321 | 0.853 |
| ornAna1 cpgisle.hmm | 64 148 | 0.765 | 0.420 | 0.299 | 0.355 | 0.832 | 0.359 | 0.891 |
| anoCar2 cpgisle.ucsc | 36 740 | 0.440 | 0.084 | 0.250 | 0.604 | 0.978 | 0.564 | 0.984 |
| anoCar2 cpgisle.ggf | 292 246 | 0.369 | 0.190 | 0.091 | 0.285 | 0.786 | 0.258 | 0.807 |
| anoCar2 cpgisle.takai_jones | 23 575 | 0.404 | 0.057 | 0.281 | 0.723 | 0.983 | 0.682 | 0.989 |
| anoCar2 cpgisle.cpgcluster | 144 924 | 0.307 | 0.089 | 0.147 | 0.506 | 0.933 | 0.463 | 0.941 |
| anoCar2 cpgisle.hmm | 41 336 | 0.570 | 0.108 | 0.265 | 0.532 | 0.982 | 0.484 | 0.989 |
| xenTro3 cpgisle.ucsc | 37 639 | 0.375 | 0.157 | 0.117 | 0.411 | 0.765 | 0.359 | 0.778 |
| xenTro3 cpgisle.ggf | 229 411 | 0.625 | 0.217 | 0.086 | 0.171 | 0.813 | 0.147 | 0.843 |
| xenTro3 cpgisle.takai_jones | 6 708 | 0.496 | 0.154 | 0.251 | 0.511 | 0.856 | 0.430 | 0.874 |
| xenTro3 cpgisle.cpgcluster | 200 336 | 0.360 | 0.153 | 0.055 | 0.259 | 0.748 | 0.215 | 0.765 |
| xenTro3 cpgisle.hmm | 32 880 | 0.464 | 0.159 | 0.110 | 0.330 | 0.763 | 0.267 | 0.797 |

## Islands by copy number

| assembly and detector | copies | share of the islands | measurable | confirmed | confirmed, measurable islands |
|---|---:|---:|---:|---:|---:|
| galGal3 cpgisle.ucsc | > 0 to 5 | 0.973 | 0.948 | 0.782 | 0.796 |
| galGal3 cpgisle.ucsc | > 5 to 100 | 0.021 | 0.047 | 0.242 | 0.400 |
| galGal3 cpgisle.ucsc | > 100 to 10000 | 0.006 | 0.025 | 0.158 | 0.667 |
| galGal3 cpgisle.ucsc | > 10000 to inf | 0.000 | nan | nan | nan |
| galGal3 cpgisle.ggf | > 0 to 5 | 0.937 | 0.933 | 0.339 | 0.351 |
| galGal3 cpgisle.ggf | > 5 to 100 | 0.042 | 0.159 | 0.059 | 0.083 |
| galGal3 cpgisle.ggf | > 100 to 10000 | 0.020 | 0.025 | 0.034 | 0.000 |
| galGal3 cpgisle.ggf | > 10000 to inf | 0.002 | 0.078 | 0.039 | 0.083 |
| galGal3 cpgisle.takai_jones | > 0 to 5 | 0.984 | 0.954 | 0.877 | 0.886 |
| galGal3 cpgisle.takai_jones | > 5 to 100 | 0.016 | 0.045 | 0.356 | 0.500 |
| galGal3 cpgisle.takai_jones | > 100 to 10000 | 0.001 | 0.000 | 0.143 | nan |
| galGal3 cpgisle.takai_jones | > 10000 to inf | 0.000 | nan | nan | nan |
| galGal3 cpgisle.cpgcluster | > 0 to 5 | 0.928 | 0.910 | 0.611 | 0.638 |
| galGal3 cpgisle.cpgcluster | > 5 to 100 | 0.042 | 0.077 | 0.130 | 0.166 |
| galGal3 cpgisle.cpgcluster | > 100 to 10000 | 0.028 | 0.014 | 0.053 | 0.217 |
| galGal3 cpgisle.cpgcluster | > 10000 to inf | 0.000 | nan | nan | nan |
| galGal3 cpgisle.hmm | > 0 to 5 | 0.959 | 0.943 | 0.646 | 0.659 |
| galGal3 cpgisle.hmm | > 5 to 100 | 0.028 | 0.086 | 0.203 | 0.367 |
| galGal3 cpgisle.hmm | > 100 to 10000 | 0.013 | 0.014 | 0.117 | 0.167 |
| galGal3 cpgisle.hmm | > 10000 to inf | 0.000 | 0.000 | 0.000 | nan |
| ornAna1 cpgisle.ucsc | > 0 to 5 | 0.729 | 0.892 | 0.316 | 0.336 |
| ornAna1 cpgisle.ucsc | > 5 to 100 | 0.142 | 0.600 | 0.224 | 0.238 |
| ornAna1 cpgisle.ucsc | > 100 to 10000 | 0.125 | 0.138 | 0.138 | 0.164 |
| ornAna1 cpgisle.ucsc | > 10000 to inf | 0.004 | 0.004 | 0.193 | 0.000 |
| ornAna1 cpgisle.ggf | > 0 to 5 | 0.574 | 0.891 | 0.177 | 0.190 |
| ornAna1 cpgisle.ggf | > 5 to 100 | 0.237 | 0.723 | 0.123 | 0.123 |
| ornAna1 cpgisle.ggf | > 100 to 10000 | 0.170 | 0.348 | 0.090 | 0.104 |
| ornAna1 cpgisle.ggf | > 10000 to inf | 0.019 | 0.022 | 0.031 | 0.038 |
| ornAna1 cpgisle.takai_jones | > 0 to 5 | 0.667 | 0.910 | 0.357 | 0.372 |
| ornAna1 cpgisle.takai_jones | > 5 to 100 | 0.160 | 0.676 | 0.264 | 0.269 |
| ornAna1 cpgisle.takai_jones | > 100 to 10000 | 0.173 | 0.085 | 0.151 | 0.200 |
| ornAna1 cpgisle.takai_jones | > 10000 to inf | 0.001 | 0.000 | 0.141 | nan |
| ornAna1 cpgisle.cpgcluster | > 0 to 5 | 0.664 | 0.871 | 0.336 | 0.350 |
| ornAna1 cpgisle.cpgcluster | > 5 to 100 | 0.102 | 0.643 | 0.239 | 0.231 |
| ornAna1 cpgisle.cpgcluster | > 100 to 10000 | 0.212 | 0.101 | 0.077 | 0.193 |
| ornAna1 cpgisle.cpgcluster | > 10000 to inf | 0.017 | 0.003 | 0.020 | 0.125 |
| ornAna1 cpgisle.hmm | > 0 to 5 | 0.700 | 0.896 | 0.309 | 0.328 |
| ornAna1 cpgisle.hmm | > 5 to 100 | 0.128 | 0.580 | 0.206 | 0.221 |
| ornAna1 cpgisle.hmm | > 100 to 10000 | 0.171 | 0.111 | 0.106 | 0.153 |
| ornAna1 cpgisle.hmm | > 10000 to inf | 0.001 | 0.004 | 0.096 | 0.000 |
| anoCar2 cpgisle.ucsc | > 0 to 5 | 0.450 | 0.934 | 0.509 | 0.537 |
| anoCar2 cpgisle.ucsc | > 5 to 100 | 0.149 | 0.173 | 0.016 | 0.016 |
| anoCar2 cpgisle.ucsc | > 100 to 10000 | 0.398 | 0.003 | 0.004 | 0.091 |
| anoCar2 cpgisle.ucsc | > 10000 to inf | 0.003 | 0.000 | 0.164 | nan |
| anoCar2 cpgisle.ggf | > 0 to 5 | 0.298 | 0.945 | 0.241 | 0.252 |
| anoCar2 cpgisle.ggf | > 5 to 100 | 0.172 | 0.393 | 0.029 | 0.056 |
| anoCar2 cpgisle.ggf | > 100 to 10000 | 0.509 | 0.048 | 0.022 | 0.081 |
| anoCar2 cpgisle.ggf | > 10000 to inf | 0.021 | 0.003 | 0.030 | 0.118 |
| anoCar2 cpgisle.takai_jones | > 0 to 5 | 0.412 | 0.944 | 0.625 | 0.654 |
| anoCar2 cpgisle.takai_jones | > 5 to 100 | 0.152 | 0.101 | 0.020 | 0.048 |
| anoCar2 cpgisle.takai_jones | > 100 to 10000 | 0.435 | 0.001 | 0.002 | 0.125 |
| anoCar2 cpgisle.takai_jones | > 10000 to inf | 0.000 | 0.000 | 0.125 | nan |
| anoCar2 cpgisle.cpgcluster | > 0 to 5 | 0.310 | 0.885 | 0.446 | 0.483 |
| anoCar2 cpgisle.cpgcluster | > 5 to 100 | 0.187 | 0.181 | 0.013 | 0.036 |
| anoCar2 cpgisle.cpgcluster | > 100 to 10000 | 0.474 | 0.012 | 0.009 | 0.095 |
| anoCar2 cpgisle.cpgcluster | > 10000 to inf | 0.026 | 0.003 | 0.072 | 0.250 |
| anoCar2 cpgisle.hmm | > 0 to 5 | 0.558 | 0.941 | 0.437 | 0.457 |
| anoCar2 cpgisle.hmm | > 5 to 100 | 0.197 | 0.245 | 0.015 | 0.017 |
| anoCar2 cpgisle.hmm | > 100 to 10000 | 0.246 | 0.009 | 0.003 | 0.020 |
| anoCar2 cpgisle.hmm | > 10000 to inf | 0.000 | nan | nan | nan |
| xenTro3 cpgisle.ucsc | > 0 to 5 | 0.270 | 0.798 | 0.319 | 0.376 |
| xenTro3 cpgisle.ucsc | > 5 to 100 | 0.306 | 0.379 | 0.044 | 0.039 |
| xenTro3 cpgisle.ucsc | > 100 to 10000 | 0.424 | 0.087 | 0.027 | 0.036 |
| xenTro3 cpgisle.ucsc | > 10000 to inf | 0.000 | nan | nan | nan |
| xenTro3 cpgisle.ggf | > 0 to 5 | 0.492 | 0.849 | 0.139 | 0.154 |
| xenTro3 cpgisle.ggf | > 5 to 100 | 0.314 | 0.499 | 0.029 | 0.034 |
| xenTro3 cpgisle.ggf | > 100 to 10000 | 0.192 | 0.113 | 0.019 | 0.033 |
| xenTro3 cpgisle.ggf | > 10000 to inf | 0.003 | 0.028 | 0.029 | 0.000 |
| xenTro3 cpgisle.takai_jones | > 0 to 5 | 0.557 | 0.812 | 0.308 | 0.355 |
| xenTro3 cpgisle.takai_jones | > 5 to 100 | 0.352 | 0.182 | 0.068 | 0.091 |
| xenTro3 cpgisle.takai_jones | > 100 to 10000 | 0.091 | 0.087 | 0.033 | 0.069 |
| xenTro3 cpgisle.takai_jones | > 10000 to inf | 0.000 | nan | nan | nan |
| xenTro3 cpgisle.cpgcluster | > 0 to 5 | 0.194 | 0.749 | 0.207 | 0.252 |
| xenTro3 cpgisle.cpgcluster | > 5 to 100 | 0.304 | 0.520 | 0.019 | 0.018 |
| xenTro3 cpgisle.cpgcluster | > 100 to 10000 | 0.499 | 0.090 | 0.013 | 0.015 |
| xenTro3 cpgisle.cpgcluster | > 10000 to inf | 0.000 | nan | nan | nan |
| xenTro3 cpgisle.hmm | > 0 to 5 | 0.346 | 0.830 | 0.232 | 0.259 |
| xenTro3 cpgisle.hmm | > 5 to 100 | 0.419 | 0.367 | 0.040 | 0.035 |
| xenTro3 cpgisle.hmm | > 100 to 10000 | 0.235 | 0.052 | 0.020 | 0.029 |
| xenTro3 cpgisle.hmm | > 10000 to inf | 0.000 | nan | nan | nan |

## Agreement with Bio-CAP (MCC per base)

| sample and detector | no filter | ≤ 3 | ≤ 5 |
|---|---:|---:|---:|
| galGal3 gg_liver cpgisle.ucsc | 0.539 | 0.544 | 0.543 |
| galGal3 gg_liver cpgisle.ggf | 0.493 | 0.505 | 0.504 |
| galGal3 gg_liver cpgisle.takai_jones | 0.595 | 0.599 | 0.598 |
| galGal3 gg_liver cpgisle.cpgcluster | 0.507 | 0.524 | 0.522 |
| galGal3 gg_liver cpgisle.hmm | 0.476 | 0.483 | 0.481 |
| galGal3 gg_testes cpgisle.ucsc | 0.547 | 0.550 | 0.550 |
| galGal3 gg_testes cpgisle.ggf | 0.519 | 0.530 | 0.529 |
| galGal3 gg_testes cpgisle.takai_jones | 0.597 | 0.598 | 0.599 |
| galGal3 gg_testes cpgisle.cpgcluster | 0.515 | 0.531 | 0.529 |
| galGal3 gg_testes cpgisle.hmm | 0.506 | 0.512 | 0.511 |
| ornAna1 oa_liver cpgisle.ucsc | 0.242 | 0.225 | 0.236 |
| ornAna1 oa_liver cpgisle.ggf | 0.259 | 0.243 | 0.262 |
| ornAna1 oa_liver cpgisle.takai_jones | 0.242 | 0.227 | 0.241 |
| ornAna1 oa_liver cpgisle.cpgcluster | 0.131 | 0.142 | 0.146 |
| ornAna1 oa_liver cpgisle.hmm | 0.267 | 0.255 | 0.265 |
| ornAna1 oa_testes cpgisle.ucsc | 0.160 | 0.147 | 0.155 |
| ornAna1 oa_testes cpgisle.ggf | 0.193 | 0.156 | 0.174 |
| ornAna1 oa_testes cpgisle.takai_jones | 0.165 | 0.153 | 0.163 |
| ornAna1 oa_testes cpgisle.cpgcluster | 0.130 | 0.133 | 0.138 |
| ornAna1 oa_testes cpgisle.hmm | 0.180 | 0.168 | 0.179 |
| anoCar2 ac_liver cpgisle.ucsc | 0.153 | 0.258 | 0.250 |
| anoCar2 ac_liver cpgisle.ggf | 0.161 | 0.320 | 0.307 |
| anoCar2 ac_liver cpgisle.takai_jones | 0.169 | 0.298 | 0.291 |
| anoCar2 ac_liver cpgisle.cpgcluster | 0.137 | 0.272 | 0.261 |
| anoCar2 ac_liver cpgisle.hmm | 0.192 | 0.268 | 0.258 |
| anoCar2 ac_testes cpgisle.ucsc | 0.163 | 0.273 | 0.265 |
| anoCar2 ac_testes cpgisle.ggf | 0.147 | 0.287 | 0.276 |
| anoCar2 ac_testes cpgisle.takai_jones | 0.184 | 0.321 | 0.313 |
| anoCar2 ac_testes cpgisle.cpgcluster | 0.153 | 0.296 | 0.284 |
| anoCar2 ac_testes cpgisle.hmm | 0.207 | 0.286 | 0.275 |
| xenTro3 xt_liver cpgisle.ucsc | 0.043 | 0.075 | 0.073 |
| xenTro3 xt_liver cpgisle.ggf | 0.096 | 0.167 | 0.152 |
| xenTro3 xt_liver cpgisle.takai_jones | 0.052 | 0.065 | 0.062 |
| xenTro3 xt_liver cpgisle.cpgcluster | 0.022 | 0.103 | 0.092 |
| xenTro3 xt_liver cpgisle.hmm | 0.040 | 0.063 | 0.060 |
| xenTro3 xt_stage11 cpgisle.ucsc | 0.057 | 0.095 | 0.091 |
| xenTro3 xt_stage11 cpgisle.ggf | 0.111 | 0.184 | 0.168 |
| xenTro3 xt_stage11 cpgisle.takai_jones | 0.067 | 0.082 | 0.079 |
| xenTro3 xt_stage11 cpgisle.cpgcluster | 0.033 | 0.126 | 0.113 |
| xenTro3 xt_stage11 cpgisle.hmm | 0.055 | 0.080 | 0.077 |
| xenTro3 xt_testes cpgisle.ucsc | 0.053 | 0.084 | 0.082 |
| xenTro3 xt_testes cpgisle.ggf | 0.103 | 0.167 | 0.153 |
| xenTro3 xt_testes cpgisle.takai_jones | 0.060 | 0.073 | 0.070 |
| xenTro3 xt_testes cpgisle.cpgcluster | 0.032 | 0.115 | 0.103 |
| xenTro3 xt_testes cpgisle.hmm | 0.050 | 0.071 | 0.069 |

## Composition of the Bio-CAP regions

| asm | set | regions | bp | gc | cpg_per_kb | oe | median_gc | median_oe | frac_ggf | frac_takai_jones |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| galGal3 | gg_liver | 16242 | 29428340 | 0.5694 | 59.2 | 0.7303 | 0.5703 | 0.7115 | 0.6686 | 0.4709 |
| galGal3 | gg_testes | 17970 | 34675703 | 0.5713 | 56.95 | 0.6979 | 0.5698 | 0.6847 | 0.6212 | 0.4202 |
| galGal3 | genome | 31 | 984856238 | 0.4129 | 10.44 | 0.245 | nan | nan | nan | nan |
| ornAna1 | oa_liver | 63945 | 68044689 | 0.562 | 50.39 | 0.6381 | 0.5564 | 0.6152 | 0.4574 | 0.2606 |
| ornAna1 | oa_testes | 40871 | 48663608 | 0.5469 | 47.13 | 0.6302 | 0.5464 | 0.6158 | 0.4441 | 0.2324 |
| ornAna1 | genome | 201522 | 1842218503 | 0.4548 | 19.4 | 0.375 | nan | nan | nan | nan |
| anoCar2 | ac_liver | 22680 | 37973222 | 0.4835 | 29.85 | 0.5108 | 0.4763 | 0.4804 | 0.1127 | 0.0256 |
| anoCar2 | ac_testes | 12618 | 31098253 | 0.4838 | 30.42 | 0.5199 | 0.4863 | 0.5128 | 0.1175 | 0.0227 |
| anoCar2 | genome | 6456 | 1701336547 | 0.4032 | 11.88 | 0.2923 | nan | nan | nan | nan |
| xenTro3 | xt_liver | 21392 | 29718385 | 0.4434 | 22.1 | 0.4496 | 0.4358 | 0.4165 | 0.0217 | 0.0025 |
| xenTro3 | xt_stage11 | 12910 | 20987566 | 0.4558 | 25.03 | 0.4819 | 0.4581 | 0.4751 | 0.039 | 0.0059 |
| xenTro3 | xt_testes | 11099 | 24641364 | 0.453 | 23.06 | 0.4496 | 0.4521 | 0.4449 | 0.0205 | 0.0037 |
| xenTro3 | genome | 19549 | 1358317272 | 0.4006 | 13.89 | 0.346 | nan | nan | nan | nan |
