#!/usr/bin/env python3
"""Cost of each measure step from repeated `/usr/bin/time -v` records.

Usage: cost.py OUT.tsv STEP=TIME_FILE[,TIME_FILE...]...

Per step: timed runs, wall time median and range (s), CPU time (user +
system) median (s), peak RSS median and maximum (MiB). Standard library only.
"""

import statistics
import sys


def parse(path):
    v = {}
    for line in open(path):
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            t = line.rsplit(" ", 1)[1].split(":")
            v["wall"] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(t)))
        elif line.startswith("User time (seconds)"):
            v["user"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("System time (seconds)"):
            v["sys"] = float(line.rsplit(" ", 1)[1])
        elif line.startswith("Maximum resident set size (kbytes)"):
            v["rss"] = int(line.rsplit(" ", 1)[1]) / 1024
        elif line.startswith("Exit status"):
            v["exit"] = int(line.rsplit(" ", 1)[1])
    if v.get("exit", 0) != 0:
        sys.exit(f"{path}: exit status {v['exit']}")
    return v


def main(out, specs):
    rows = ["step\truns\twall_median_s\twall_min_s\twall_max_s\tcpu_median_s\trss_median_mib\trss_max_mib"]
    for spec in specs:
        step, files = spec.split("=", 1)
        r = [parse(p) for p in files.split(",")]
        wall = [x["wall"] for x in r]
        cpu = [x["user"] + x["sys"] for x in r]
        rss = [x["rss"] for x in r]
        rows.append(f"{step}\t{len(r)}\t{statistics.median(wall):.2f}\t{min(wall):.2f}\t{max(wall):.2f}\t"
                    f"{statistics.median(cpu):.2f}\t{statistics.median(rss):.0f}\t{max(rss):.0f}")
    with open(out, "w") as f:
        f.write("\n".join(rows) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
