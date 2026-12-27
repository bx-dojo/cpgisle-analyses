#!/usr/bin/env python3
"""Islands in three classes of the copy number, all species (table of
reports/island-copy-number.md).

Usage: copy_classes.py HIST.tsv RUN OUT.md BINS.tsv...

HIST: from histograms.py (human). BINS: from `new_species.py islands`. Both
are tables of island counts by copy number, whose limits include 5 and 100.
Per assembly: the share of the islands of RUN in each class, and the share of
each class that an experiment found non-methylated.
"""
import sys

import pandas as pd

LIMITS = [0, 5, 100, float("inf")]
NAMES = ["≤ 5", "> 5 to 100", "> 100"]


def main(hist, run, out, *bins):
    h = pd.read_csv(hist, sep="\t")
    h = h[(h["figure"] == "hist_copies") & (h["run"] == run) & h["asm"].isin(["hg38", "hg19"])]
    parts = [pd.DataFrame({"asm": h["asm"], "over": h["low"].astype(float), "n": h["confirmed"] + h["others"], "real": h["confirmed"]})]
    for path in bins:
        b = pd.read_csv(path, sep="\t")
        b = b[b["run"] == run]
        parts.append(pd.DataFrame({"asm": b["asm"], "over": b["over"].astype(float), "n": b["islands"],
                                   "real": (b["islands"] * b["confirmed"].fillna(0)).round()}))
    d = pd.concat(parts)
    d["class"] = pd.cut(d["over"], LIMITS, right=False, labels=NAMES)
    g = d.groupby(["asm", "class"], observed=False, sort=False)[["n", "real"]].sum()
    lines = [f"# Islands of `{run}` by class of the copy number\n", "Written by `scripts/measures/copy_classes.py`.\n",
             "| assembly | islands | " + " | ".join([f"share, {c}" for c in NAMES] + [f"confirmed, {c}" for c in NAMES]) + " |",
             "|---|" + "---:|" * 7]
    for asm in d["asm"].unique():
        x = g.loc[asm].reindex(NAMES)
        total = x["n"].sum()
        cells = [f"{v:.2f}" for v in x["n"] / total] + [f"{v:.2f}" for v in x["real"] / x["n"]]
        lines.append(f"| {asm} | {int(total)} | " + " | ".join(cells) + " |")
    with open(out, "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
