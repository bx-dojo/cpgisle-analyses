#!/usr/bin/env python3
"""Does another cpgisle version give the outputs the analyses were made with?

Usage: compare_outputs.py NEW_BIN OUT.tsv [JOBS [THREADS]]

Runs NEW_BIN on every input and run of cpgisle whose output is kept in
work/diff/ (the commands of config/runs.yaml and config/runs_exploratory.yaml),
and the two `-f ucsc` outputs per assembly of the validation
(work/validation/*/ucsc_genome/), and compares every line but the `##` line,
which names the version. JOBS runs at a time (default 2) with THREADS threads
(default 4). OUT: per group of inputs, the version the kept outputs name (or
`-`: the ucsc format has none), the outputs compared, their rows and how many
outputs differ. Exit 1 if any differs. Run it in the repository; needs yaml.
"""
import collections
import glob
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import yaml

new, out = os.path.abspath(sys.argv[1]), sys.argv[2]
jobs, threads = (int(x) for x in (sys.argv[3:] + ["2", "4"][len(sys.argv) - 3:])[:2])
runs = {k: v for f in ("config/runs.yaml", "config/runs_exploratory.yaml")
        for k, v in yaml.safe_load(open(f)).items() if v["tool"] == "cpgisle"}

todo = []       # group, kept output, command
for kept in sorted(glob.glob("work/diff/*/raw/cpgisle.*.out")):
    name, run = kept.split("/")[2], os.path.basename(kept)[:-len(".out")]
    todo.append(("probes" if name.startswith("probe_") else name, kept,
                 runs[run]["cmd"].format(bin=new, fa=f"work/inputs/{name}.fa", threads=threads, out="{out}")))
for kept in sorted(glob.glob("work/validation/*/ucsc_genome/ucsc_mask-*.txt")):
    asm, mask = kept.split("/")[2], re.search(r"mask-(\w+)", kept).group(1)
    todo.append((f"{asm} validation", kept,
                 f"{new} detect ucsc --mask {mask} -q -t {threads} -f ucsc data/{asm}/genome.fa.gz -o {{out}}"))


def lines(path):
    with open(path, "rb") as f:
        return [x for x in f if not x.startswith(b"##")]


def check(job):
    group, kept, cmd = job
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(cmd.format(out=f"{d}/o"), shell=True, check=True)
        a, b = lines(kept), lines(f"{d}/o")
    with open(kept) as f:
        v = re.match(r"## cpgisle (\S+)", f.readline())
    rows = sum(not x.startswith(b"#") for x in a)
    return group, v.group(1) if v else "-", rows, a != b, kept


tab = collections.OrderedDict()
with ThreadPoolExecutor(jobs) as ex:
    for group, v, rows, bad, kept in ex.map(check, todo):
        t = tab.setdefault((group, v), [0, 0, 0])
        t[0] += 1
        t[1] += rows
        t[2] += bad
        if bad:
            print(f"differs: {kept}", file=sys.stderr)
version = subprocess.run([new, "--version"], capture_output=True, text=True, check=True).stdout.split()[1]
with open(out, "w") as f:
    f.write("inputs\tkept_version\tnew_version\toutputs\trows\tdiffering\n")
    for (group, v), t in tab.items():
        f.write("\t".join(map(str, (group, v, version, *t))) + "\n")
n, rows, bad = (sum(t[i] for t in tab.values()) for i in range(3))
print(f"{n} outputs, {rows} rows, {bad} differ")
sys.exit(bool(bad))
