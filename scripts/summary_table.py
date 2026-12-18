#!/usr/bin/env python3
"""Render the audit summary (audit_islands.py) as a Markdown table.

Usage: summary_table.py SUMMARY.tsv JACCARD.tsv OUT.md
"""
import csv
import sys

COLS = [
    ("run", "run"), ("defaults", "defaults"), ("islands", "islands"), ("bp", "bp"),
    ("len_median", "median length"), ("ends_CG", "ends with CG"),
    ("fail_own_any", "fail own criteria (whole island)"),
    ("ggf_covered", "GGF windows covered"), ("bp_in_ggf", "bp inside GGF windows"),
    ("tj_covered", "TJ windows covered"), ("bp_in_tj", "bp inside TJ windows"),
    ("printed_gc_wrong", "printed GC wrong"), ("printed_oe_wrong", "printed O/E wrong"),
]


def main():
    summary, jaccard, out = sys.argv[1:4]
    rows = list(csv.DictReader(open(summary), delimiter="\t"))
    with open(out, "w") as o:
        o.write("| " + " | ".join(h for _, h in COLS) + " |\n")
        o.write("|" + "|".join("---" if k == "run" else "---:" for k, _ in COLS) + "|\n")
        for r in rows:
            vals = []
            for k, _ in COLS:
                v = r[k]
                if k == "run" and r["status"] != "ok":
                    v += f" ({r['status']})"
                if k in ("islands", "bp"):
                    v = f"{int(v):,}".replace(",", " ")
                vals.append(v)
            o.write("| " + " | ".join(vals) + " |\n")
        jr = list(csv.reader(open(jaccard), delimiter="\t"))
        names = jr[0][1:]
        o.write("\nbp Jaccard (rows and columns in the same order):\n\n")
        o.write("| | " + " | ".join(str(i + 1) for i in range(len(names))) + " |\n")
        o.write("|---|" + "---:|" * len(names) + "\n")
        for i, row in enumerate(jr[1:]):
            o.write(f"| {i + 1} {row[0]} | " + " | ".join(row[1:]) + " |\n")


if __name__ == "__main__":
    main()
