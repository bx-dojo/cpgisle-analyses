# Benchmarks: hg38_genome

| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | peak RSS, max (MiB) | peak RSS, hyperfine median (MiB) |
|---|---:|---:|---:|---:|---:|---:|
| cpg_lh -t 1 | 5 | 42.06 | 42.01–42.12 | 42.02 | 3176 | 3176 |
| cpgiscan.defaults -t 1 | 5 | 16.01 | 15.96–16.08 | 139.13 | 2225 | 2149 |
| cpgiscan.ggf -t 1 | 5 | 17.77 | 16.60–18.08 | 140.83 | 2465 | 2184 |
| cpgisle.ucsc -t 1 | 5 | 15.47 | 15.09–15.71 | 15.52 | 244 | 244 |
| cpgisle.ucsc -t 16 | 5 | 1.53 | 1.49–1.56 | 20.22 | 2296 | 2253 |
| cpgisle.ggf -t 1 | 5 | 42.93 | 42.82–43.06 | 43.15 | 249 | 249 |
| cpgisle.ggf -t 16 | 5 | 4.77 | 4.65–5.28 | 59.71 | 2461 | 2461 |
| cpgisle.ggf_reevaluate -t 1 | 5 | 43.08 | 43.06–43.12 | 43.26 | 248 | 248 |
| cpgisle.ggf_reevaluate -t 16 | 5 | 4.73 | 4.50–4.85 | 59.63 | 2460 | 2460 |
| cpgisle.takai_jones -t 1 | 5 | 28.22 | 28.12–28.26 | 28.26 | 244 | 244 |
| cpgisle.takai_jones -t 16 | 5 | 2.55 | 2.54–2.62 | 37.23 | 2459 | 2397 |
| cpgisle.cpgcluster -t 1 | 5 | 14.63 | 14.60–14.67 | 14.77 | 275 | 275 |
| cpgisle.cpgcluster -t 16 | 5 | 1.93 | 1.89–1.96 | 18.95 | 2380 | 2270 |
| cpgisle.hmm -t 1 | 5 | 43.97 | 43.80–44.02 | 44.03 | 292 | 292 |
| cpgisle.hmm -t 16 | 5 | 4.36 | 3.72–4.96 | 51.64 | 2664 | 2625 |
