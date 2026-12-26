#!/usr/bin/env python3
"""The read control of reports/new-species.md for species analysed earlier.

Usage: read_check.py ISLANDS.tsv BINS.tsv OUT.md

ISLANDS and BINS: from `new_species.py islands`. Writes Markdown tables: the
copy number criteria of the report for every island and for the islands on
which Bio-CAP could place reads, their values, and the islands by copy number.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd

from new_species import MIN_DETECTORS, holds, md


def main(islands, bins, out):
    d, b = pd.read_csv(islands, sep="\t"), pd.read_csv(bins, sep="\t")
    cuts = [x.split("_")[1] for x in d.columns if x.startswith("kept_")]
    d["holds"] = d.apply(holds, axis=1, cuts=cuts)
    subsets = {"all": "every island", "measurable": "measurable islands"}
    text = ["# Read control for species analysed earlier: tables\n", "Written by `scripts/measures/read_check.py`.\n", "## Criteria\n"]
    rows = []
    for asm, g in d.groupby("asm", sort=False):
        n = [g[g["subset"] == s]["holds"] for s in subsets]
        rows.append([asm] + [f"{'yes' if v.sum() >= MIN_DETECTORS else 'no'} ({v.sum()} of {len(v)})" for v in n])
    text.append(md(["assembly"] + [f"copy number holds, {t}" for t in subsets.values()], rows))
    for s, title in subsets.items():
        text.append(f"## Copy number: {title}\n")
        head = ["assembly and detector", "islands", "measurable", "AUC", "confirmed, no filter"]
        for k in cuts:
            head += [f"confirmed, ≤ {k}", f"confirmed islands kept, ≤ {k}"]
        text.append(md(head + ["holds"], [
            [f"{r.asm} {r.run}", f"{r.islands:,}".replace(",", " "), f"{r.measurable:.3f}", f"{r.auc:.3f}", f"{r.precision_unfiltered:.3f}"]
            + [f"{r[f'{m}_{k}']:.3f}" for k in cuts for m in ("precision", "recall")] + ["yes" if r.holds else "no"]
            for _, r in d[d["subset"] == s].iterrows()]))
    text.append("## Islands by copy number\n")
    text.append(md(["assembly and detector", "copies", "share of the islands", "measurable", "confirmed", "confirmed, measurable islands"],
                   [[f"{r.asm} {r.run}", f"> {r.over:g} to {r.to:g}", f"{r.share:.3f}", f"{r.measurable:.3f}", f"{r.confirmed:.3f}",
                     f"{r.confirmed_measurable:.3f}"] for r in b.itertuples()]))
    with open(out, "w") as f:
        f.write("\n".join(text))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
