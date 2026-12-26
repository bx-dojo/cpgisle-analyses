#!/usr/bin/env python3
"""Time two cpgisle versions side by side, to see if the benchmark needs a rerun.

Usage: bench_versions.py OUT.tsv GENOME.fa OLD_BIN NEW_BIN THREADS:RUNS[:CPU[:DETECTOR,...]] ...

For every THREADS:RUNS, cpgisle's five detectors (or those named) with default
settings on the whole of GENOME.fa: one warm-up run of each version, then RUNS timed runs of
each in turn (old, new, new, old, ...), so that both see the same state of the
machine. With CPU, all runs are on that logical CPU: the cores of the machine
differ in speed, so a 1-thread time depends on the core. OUT: median, lowest
and highest wall time (s) and the median peak RSS (MB) of each version, and
the ratio of the medians, new over old. Standard library only.
"""
import os
import statistics as st
import sys
import time

out, genome, old, new, *plans = sys.argv[1:]
rows = ["threads\truns\tcpu\tdetector\told_s\told_min\told_max\tnew_s\tnew_min\tnew_max\tratio\told_mb\tnew_mb"]


def run(binary, detector, threads):
    cmd = [binary, "detect", detector, "--mask", "none", "-q", "-t", threads, "-f", "tsv", genome, "-o", "/dev/null"]
    t = time.perf_counter()
    _, status, use = os.wait4(os.posix_spawn(binary, cmd, os.environ), 0)
    if status:
        sys.exit(f"failed: {' '.join(cmd)}")
    return time.perf_counter() - t, use.ru_maxrss / 1000


for plan in plans:
    threads, n, cpu, only = (plan.split(":") + ["", ""])[:4]
    os.sched_setaffinity(0, {int(cpu)} if cpu else range(os.cpu_count()))   # inherited by the runs
    for d in only.split(",") if only else ("ucsc", "ggf", "takai-jones", "cpgcluster", "hmm"):
        got = {old: [], new: []}
        for i in range(int(n) + 1):
            for b in (old, new) if i % 2 else (new, old):
                r = run(b, d, threads)
                if i:
                    got[b].append(r)
        s = {b: [x[0] for x in v] for b, v in got.items()}
        m = {b: st.median(x[1] for x in v) for b, v in got.items()}
        rows.append("\t".join([threads, n, cpu or "any", d] + [f"{f(s[b]):.2f}" for b in (old, new) for f in (st.median, min, max)]
                              + [f"{st.median(s[new]) / st.median(s[old]):.3f}", f"{m[old]:.0f}", f"{m[new]:.0f}"]))
        print(rows[-1], flush=True)
with open(out, "w") as f:
    f.write("\n".join(rows) + "\n")
