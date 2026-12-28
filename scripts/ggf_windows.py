#!/usr/bin/env python3
"""Exact base counts behind "covered" and "inside" of the audit, for the GGF windows.

Usage: ggf_windows.py FASTA AUDIT_SUMMARY.tsv OUT.tsv RUN=NORMALIZED.tsv ...

The same definitions as scripts/audit_islands.py, whose functions it uses: the
reference is the union of all 200-bp windows (step 1) that meet the GGF
criteria (GC >= 50%, obs/exp > 0.6), covered = both / window bases and inside =
both / called bases. The audit table has these with 4 decimals; here the counts
themselves are written, so that a figure or a rounded value can be made from
them. A count that does not give the value in AUDIT_SUMMARY.tsv stops the
script. No tool is run.
"""

import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audit_islands import REFERENCES, Seq, read_fasta  # noqa: E402


def main():
    fasta, summary, out = sys.argv[1:4]
    with open(summary) as f:
        audit = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")}
    seqs = {k: Seq(s) for k, s in read_fasta(fasta).items()}
    windows = {k: s.window_union(200, REFERENCES["ggf"]) for k, s in seqs.items()}
    window_bp = sum(int(w.sum()) for w in windows.values())
    lines = ["run\twindow_bp\tcalled_bp\tboth_bp"]
    for run, path in (a.split("=", 1) for a in sys.argv[4:]):
        called = {k: np.zeros(s.n, dtype=bool) for k, s in seqs.items()}
        with open(path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                called[r["chrom"]][int(r["start"]):int(r["end"])] = True
        called_bp = sum(int(m.sum()) for m in called.values())
        both = sum(int((windows[k] & called[k]).sum()) for k in seqs)
        got = (f"{both / window_bp:.4f}", f"{both / called_bp:.4f}")
        want = (audit[run]["ggf_covered"], audit[run]["bp_in_ggf"])
        if got != want:
            sys.exit(f"{run}: covered, inside {got} from the counts, {want} in {summary}")
        lines.append(f"{run}\t{window_bp}\t{called_bp}\t{both}")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
