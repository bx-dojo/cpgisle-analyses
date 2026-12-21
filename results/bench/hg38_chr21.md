# Benchmarks: hg38_chr21

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS, max (MiB) | peak RSS, hyperfine median (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| cpgisle.ucsc -t 1 | 5 | 0.29 | 0.27–0.30 | 0.29 | 50 | 50 |
| cpgisle.ucsc -t 16 | 5 | 0.11 | 0.09–0.12 | 0.36 | 53 | 53 |
| cpgisle.ggf -t 1 | 5 | 0.67 | 0.66–0.67 | 0.66 | 51 | 51 |
| cpgisle.ggf -t 16 | 5 | 0.27 | 0.27–0.30 | 1.04 | 53 | 52 |
| cpgisle.ggf_reevaluate -t 1 | 5 | 0.68 | 0.67–0.69 | 0.68 | 51 | 51 |
| cpgisle.ggf_reevaluate -t 16 | 5 | 0.27 | 0.27–0.32 | 1.04 | 53 | 53 |
| cpgisle.takai_jones -t 1 | 5 | 0.46 | 0.42–0.46 | 0.46 | 50 | 50 |
| cpgisle.takai_jones -t 16 | 5 | 0.17 | 0.16–0.20 | 0.65 | 53 | 52 |
| cpgisle.cpgcluster -t 1 | 5 | 0.29 | 0.28–0.31 | 0.29 | 56 | 55 |
| cpgisle.cpgcluster -t 16 | 5 | 0.13 | 0.11–0.17 | 0.37 | 58 | 58 |
| cpgisle.hmm -t 1 | 5 | 0.67 | 0.66–0.67 | 0.67 | 58 | 58 |
| cpgisle.hmm -t 16 | 5 | 0.50 | 0.48–0.51 | 0.86 | 59 | 58 |
| cpg_lh -t 1 | 5 | 0.69 | 0.65–0.70 | 0.69 | 65 | 65 |
| cpgiscan.defaults -t 1 | 5 | 1.76 | 1.75–1.77 | 1.75 | 68 | 67 |
| cpgiscan.ggf -t 1 | 5 | 1.77 | 1.76–1.79 | 1.77 | 67 | 67 |
| marceelrf.gardiner -t 16 | 5 | 60.76 | 60.70–60.90 | 60.74 | 92 | 92 |
| marceelrf.takai -t 16 | 5 | 67.42 | 67.35–67.54 | 67.35 | 92 | 92 |
| marceelrf.gardiner_runningsum -t 16 | 5 | 0.44 | 0.43–0.45 | 0.45 | 92 | 92 |
| emboss.newcpgreport -t 1 | 5 | 26.82 | 26.55–27.18 | 26.81 | 735 | 735 |
| emboss.newcpgreport_w200 -t 1 | 5 | 44.31 | 44.10–44.61 | 44.31 | 735 | 735 |
| emboss.cpgplot -t 1 | 5 | 31.80 | 31.61–32.48 | 31.79 | 1983 | 1983 |
| emboss.cpgplot_w200 -t 1 | 5 | 52.09 | 51.88–52.59 | 52.05 | 1984 | 1984 |
| emboss.cpgreport -t 1 | 5 | 2.13 | 2.12–2.16 | 2.13 | 363 | 363 |
| emboss.newcpgseek -t 1 | 5 | 0.75 | 0.74–0.77 | 0.75 | 201 | 201 |
| cpgcluster_pl -t 1 | 5 | 21.20 | 21.12–21.28 | 21.20 | 550 | 550 |
| cpgprod -t 1 | 5 | 8.67 | 8.64–8.70 | 8.67 | 47 | 46 |
| cpgifinder_split -t 1 | 5 | 1268.86 | 1209.23–1290.14 | 1269.30 | 2837 | 2837 |
