# Benchmarks: hg38_genome

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS, max (MiB) | peak RSS, hyperfine median (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| cpg_lh -t 1 | 5 | 42.06 | 42.01–42.12 | 42.02 | 3176 | 3176 |
| cpgiscan.defaults -t 1 | 5 | 16.01 | 15.96–16.08 | 139.13 | 2225 | 2149 |
| cpgiscan.ggf -t 1 | 5 | 17.77 | 16.60–18.08 | 140.83 | 2465 | 2184 |
| cpgisle.ucsc -t 1 | 3 | 15.24 | 15.23–15.50 | 15.27 | 244 | 244 |
| cpgisle.ucsc -t 16 | 5 | 1.45 | 1.41–1.50 | 19.98 | 2342 | 2170 |
| cpgisle.ggf -t 1 | 3 | 42.96 | 42.92–43.05 | 43.12 | 249 | 249 |
| cpgisle.ggf -t 16 | 5 | 4.32 | 4.18–4.50 | 59.59 | 2462 | 2460 |
| cpgisle.ggf_reevaluate -t 1 | 3 | 43.27 | 43.27–43.32 | 43.42 | 248 | 248 |
| cpgisle.ggf_reevaluate -t 16 | 5 | 4.47 | 4.38–4.57 | 60.66 | 2461 | 2460 |
| cpgisle.takai_jones -t 1 | 3 | 28.72 | 28.69–28.76 | 28.72 | 244 | 244 |
| cpgisle.takai_jones -t 16 | 5 | 2.50 | 2.47–2.56 | 37.19 | 2459 | 2440 |
| cpgisle.cpgcluster -t 1 | 3 | 14.46 | 14.42–14.46 | 14.56 | 276 | 275 |
| cpgisle.cpgcluster -t 16 | 5 | 1.78 | 1.75–1.81 | 18.52 | 2432 | 2257 |
| cpgisle.hmm -t 1 | 3 | 44.08 | 44.04–44.14 | 44.12 | 292 | 292 |
| cpgisle.hmm -t 16 | 5 | 4.16 | 3.95–4.54 | 52.58 | 2636 | 2624 |
