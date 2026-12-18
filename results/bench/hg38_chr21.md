# Benchmarks: hg38_chr21

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS, max (MiB) | peak RSS, hyperfine median (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| cpgisle.ucsc -t 1 | 5 | 0.27 | 0.27–0.28 | 0.27 | 50 | 50 |
| cpgisle.ucsc -t 16 | 5 | 0.11 | 0.10–0.13 | 0.41 | 53 | 51 |
| cpgisle.ggf -t 1 | 5 | 0.67 | 0.66–0.68 | 0.67 | 51 | 51 |
| cpgisle.ggf -t 16 | 5 | 0.27 | 0.25–0.30 | 1.00 | 53 | 52 |
| cpgisle.ggf_reevaluate -t 1 | 5 | 0.67 | 0.66–0.68 | 0.67 | 51 | 51 |
| cpgisle.ggf_reevaluate -t 16 | 5 | 0.28 | 0.23–0.30 | 1.06 | 53 | 51 |
| cpgisle.takai_jones -t 1 | 5 | 0.46 | 0.45–0.48 | 0.46 | 51 | 50 |
| cpgisle.takai_jones -t 16 | 5 | 0.17 | 0.16–0.21 | 0.65 | 53 | 51 |
| cpgisle.cpgcluster -t 1 | 5 | 0.27 | 0.27–0.27 | 0.27 | 56 | 56 |
| cpgisle.cpgcluster -t 16 | 5 | 0.11 | 0.10–0.14 | 0.39 | 58 | 58 |
| cpgisle.hmm -t 1 | 5 | 0.66 | 0.65–0.67 | 0.65 | 58 | 58 |
| cpgisle.hmm -t 16 | 5 | 0.48 | 0.46–0.55 | 0.81 | 58 | 58 |
| cpg_lh -t 1 | 5 | 0.69 | 0.65–0.70 | 0.69 | 65 | 65 |
| cpgiscan.defaults -t 1 | 5 | 1.76 | 1.75–1.77 | 1.75 | 68 | 67 |
| cpgiscan.ggf -t 1 | 5 | 1.77 | 1.76–1.79 | 1.77 | 67 | 67 |
| marceelrf.gardiner -t 16 | 3 | 61.04 | 60.97–61.08 | 61.00 | 93 | 92 |
| marceelrf.takai -t 16 | 3 | 67.05 | 66.89–67.41 | 67.02 | 92 | 92 |
| marceelrf.gardiner_runningsum -t 16 | 3 | 0.42 | 0.41–0.44 | 0.43 | 92 | 92 |
| emboss.newcpgreport -t 1 | 3 | 26.55 | 26.35–26.96 | 26.53 | 735 | 735 |
| emboss.newcpgreport_w200 -t 1 | 3 | 44.19 | 43.90–44.50 | 44.15 | 735 | 735 |
| emboss.cpgplot -t 1 | 3 | 32.14 | 31.54–32.23 | 32.11 | 1983 | 1983 |
| emboss.cpgplot_w200 -t 1 | 3 | 52.13 | 52.10–52.23 | 52.06 | 1983 | 1983 |
| emboss.cpgreport -t 1 | 3 | 2.16 | 2.15–2.18 | 2.15 | 363 | 363 |
| emboss.newcpgseek -t 1 | 3 | 0.73 | 0.73–0.75 | 0.73 | 201 | 200 |
| cpgcluster_pl -t 1 | 3 | 21.29 | 21.27–21.33 | 21.27 | 550 | 550 |
| cpgprod -t 1 | 5 | 8.67 | 8.64–8.70 | 8.67 | 47 | 46 |
| cpgifinder_split -t 1 | 3 | 1253.99 | 1220.41–1287.13 | 1254.05 | 2837 | 2837 |
