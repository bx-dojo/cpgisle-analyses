#!/usr/bin/env python3
"""Markdown table of benchmark results (hyperfine JSON plus peak RSS files).

Usage: table.py OUT.md TITLE NAME=PREFIX ...
PREFIX.json is a hyperfine export of one command; PREFIX.rss holds the peak
RSS (KB) of each run, one per line, warm-up runs first. A scaling export
(scaling_*.json with several commands) is given as NAME=PREFIX:scaling, and
its RSS file has one `threads<TAB>kb,kb,...` line per thread count.
Reads the hyperfine 2 JSON schema (`measurements`). Wall time: median and
range of the timed runs; CPU time (user + system): median. Peak RSS: the
largest of all runs (GNU time), next to hyperfine's own median of the timed
runs. Standard library only.
"""

import json
import statistics
import sys


def row(name, result, rss_kb):
    ms = result["measurements"]
    assert all(m["exit_code"] == 0 for m in ms), name
    wall = [m["time_wall_clock"]["value"] for m in ms]
    cpu = [m["time_cpu"]["value"] for m in ms]
    mem = statistics.median(m["memory_peak_resident"]["value"] for m in ms) / 2**20
    med = statistics.median(wall)
    return (f"| {name} | {len(wall)} | {med:.2f} | {min(wall):.2f}–{max(wall):.2f} | "
            f"{statistics.median(cpu):.2f} | {max(rss_kb) / 1024:.0f} | {mem:.0f} |")


def main():
    out, title, specs = sys.argv[1], sys.argv[2], sys.argv[3:]
    lines = [f"# {title}", "",
             "| run | timed runs | wall time median (s) | range (s) | CPU time median (s) | "
             "peak RSS, max (MiB) | peak RSS, hyperfine median (MiB) |",
             "|---|---:|---:|---:|---:|---:|---:|"]
    for spec in specs:
        name, prefix = spec.split("=", 1)
        if prefix.endswith(":scaling"):
            prefix = prefix[: -len(":scaling")]
            res = json.load(open(prefix + ".json"))["results"]
            rss = {}
            for line in open(prefix + ".rss"):
                t, kb = line.rstrip("\n").split("\t")
                rss[t] = [int(x) for x in kb.split(",")]
            for r in res:
                t = r["parameters"]["t"]["value"]
                lines.append(row(f"{name} -t {t}", r, rss[t]))
        else:
            res = json.load(open(prefix + ".json"))["results"]
            assert len(res) == 1, prefix
            rss = [int(x) for x in open(prefix + ".rss").read().split()]
            lines.append(row(name, res[0], rss))
    open(out, "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
