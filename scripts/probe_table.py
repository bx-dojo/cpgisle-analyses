#!/usr/bin/env python3
"""Tabulate tool calls on the synthetic probes next to reference definitions.

Usage: probe_table.py RUNS_YAML PROBES_TSV INPUT_DIR NORM_DIR OUT_TSV

NORM_DIR/<input>/norm/<run>.tsv are normalized calls (normalize_output.py),
INPUT_DIR/probe_<probe>.fa the probe sequences. For each probe, the reference
columns give the union of all 200-bp windows (step 1) that pass each published
criteria set, computed here from the sequence:
  ref.ggf    GC >= 50%, O/E > 0.6   (Gardiner-Garden & Frommer, as in cpgisle)
  ref.ggf_ge GC >= 50%, O/E >= 0.6
  ref.ggf_gt GC > 50%,  O/E > 0.6   (EMBOSS documentation wording)
  ref.tj     GC >= 55%, O/E >= 0.65 (Takai & Jones thresholds, windows only)
Intervals are 0-based, half-open, "start-end" joined by ";", "-" for none.
A run whose log has a "TOOL FAILED" line is written as "FAILED".
"""
import os
import sys

import yaml

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_islands import Seq, read_fasta  # noqa: E402

REFS = {
    "ref.ggf": {"gc": [">=", 0.5], "oe": [">", 0.6]},
    "ref.ggf_ge": {"gc": [">=", 0.5], "oe": [">=", 0.6]},
    "ref.ggf_gt": {"gc": [">", 0.5], "oe": [">", 0.6]},
    "ref.tj": {"gc": [">=", 0.55], "oe": [">=", 0.65]},
}


def intervals(mask):
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append(f"{start}-{i}")
            start = None
    if start is not None:
        out.append(f"{start}-{len(mask)}")
    return ";".join(out) or "-"


def main():
    runs_yaml, probes_tsv, input_dir, norm_dir, out = sys.argv[1:6]
    spec = yaml.safe_load(open(runs_yaml))
    # A run with `inputs:` (config/runs.yaml) is in the table only if it names the probes.
    runs = [r for r in spec if "probes" in spec[r].get("inputs", ["probes"])]
    probes = [line.split("\t")[0] for line in list(open(probes_tsv))[1:]]
    with open(out, "w") as o:
        o.write("probe\t" + "\t".join(REFS) + "\t" + "\t".join(runs) + "\n")
        for p in probes:
            name, seq = next(iter(read_fasta(os.path.join(input_dir, f"probe_{p}.fa")).items()))
            s = Seq(seq)
            cols = [intervals(s.window_union(200, crit)) for crit in REFS.values()]
            for r in runs:
                path = os.path.join(norm_dir, f"probe_{p}", "norm", f"{r}.tsv")
                log = os.path.join(norm_dir, f"probe_{p}", "logs", f"{r}.log")
                if os.path.exists(log) and "TOOL FAILED" in open(log, errors="replace").read():
                    cols.append("FAILED")
                    continue
                calls = [line.split("\t")[1] + "-" + line.split("\t")[2] for line in list(open(path))[1:]]
                cols.append(";".join(calls) or "-")
            o.write(p + "\t" + "\t".join(cols) + "\n")


if __name__ == "__main__":
    main()
