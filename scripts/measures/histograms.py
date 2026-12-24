#!/usr/bin/env python3
"""Histograms of the measures, with the confirmed islands marked.

Usage: histograms.py OUTDIR --run RUN --label ASM:REF:SEQ:KMER:REF.bed:SET ...
                     --pair ASM ASM [--cuts 3 5]

--label: as in evaluate.py. An island that overlaps set SET of REF.bed is
  confirmed.
--pair: the two assemblies of hist_measures.svg.

Writes to OUTDIR, for the islands of RUN:
  hist_copies.svg    copy number (median count of the island's k-mers), one
                     panel per assembly, --cuts as vertical lines
  hist_measures.svg  six measures for the two assemblies of --pair, with the
                     AUC of each (all islands, as in evaluate.py)
  hist.tsv           the bars of both figures: the islands with
                     low < value <= high, confirmed and others

The bars are numbers of islands, the others stacked on the confirmed ones.
hist_measures.svg leaves out the values beyond the 0.1 % and 99.9 % quantiles
of both assemblies together, except for the copy number (column left_out of
hist.tsv; the AUC uses them).
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter, MaxNLocator
from sklearn.metrics import roc_auc_score

from evaluate import label, load, read_ref

INK, MUTED, LINE = "#191919", "#666666", "#c3c2b7"   # as in explain.py
YES, NO = "#0f7a5f", "#b9b7ac"        # not the blue and orange that mark copy numbers in the other figures
EDGES = [0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, np.inf]
NAMES = {"hg38": "human, hg38", "hg19": "human, hg19", "mm9": "mouse, mm9", "danRer7": "zebrafish, danRer7"}
ROWS = [("length", "length (bp)"), ("gc_fraction", "GC"), ("cpg_fraction", "CpG density"), ("obs_exp", "obs/exp"),
        ("kmer_med", "copy number"), ("flank_cpg_lr", "flank contrast")]
BINS = 40


def spaced(n):
    return f"{n:,}".replace(",", " ")


def count(v, y, edges):
    """Confirmed and other islands with edges[i] < v <= edges[i + 1]."""
    i = np.searchsorted(edges, v, side="left") - 1
    ok = (i >= 0) & (i < len(edges) - 1)
    return [np.bincount(i[ok & s], minlength=len(edges) - 1) for s in (y, ~y)], int((~ok).sum())


def style(ax):
    ax.set_facecolor("#ffffff")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(LINE)
    ax.tick_params(length=0)
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#e9e8e2", lw=0.8)
    ax.yaxis.set_major_locator(MaxNLocator(3, integer=True))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: spaced(int(x))))


def bars(ax, x, w, yes, no):
    ax.bar(x, yes, w, color=YES, lw=0)
    ax.bar(x, no, w, bottom=yes, color=NO, lw=0)
    ax.set_ylim(0, (yes + no).max() * 1.22)


def copy_axis(ax, ticks):
    """Bins of EDGES, one unit wide each, labelled with their highest copy number."""
    last = len(EDGES) - 2
    ax.set_xticks([EDGES.index(t) - 0.5 for t in ticks] + [last + 0.5],
                  [spaced(t) for t in ticks] + [f"> {spaced(EDGES[last])}"])
    ax.set_xlim(-0.2, len(EDGES) - 0.8)


def legend(fig):
    fig.legend(handles=[Patch(color=YES, label="confirmed by experiments"), Patch(color=NO, label="other islands")],
               loc="lower center", ncol=2, frameon=False)


def save(fig, path):
    fig.savefig(path, facecolor="#ffffff", metadata={"Date": None})
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--run", required=True)
    ap.add_argument("--label", action="append", required=True)
    ap.add_argument("--pair", nargs=2, required=True)
    ap.add_argument("--cuts", nargs="+", type=int, default=[3, 5])
    a = ap.parse_args()
    plt.rcParams.update({"svg.hashsalt": "histograms", "svg.fonttype": "none", "font.family": "sans-serif",
                         "font.sans-serif": ["DejaVu Sans"], "font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED})

    data, out = {}, []
    for spec in a.label:
        asm, _, seq, kmer, refbed, want = spec.split(":")
        d = load(seq, kmer)
        d = d[d["run"] == a.run].reset_index(drop=True)
        if d["kmer_med"].isna().any():
            sys.exit(f"{asm}: islands of {a.run} without a copy number")
        data[asm] = (d, label(d, read_ref(refbed, want)))

    def rows(fig, asm, m, edges, yes, no, left):
        out.extend({"figure": fig, "asm": asm, "run": a.run, "measure": m, "low": lo, "high": hi, "confirmed": p,
                    "others": q, "left_out": left} for lo, hi, p, q in zip(edges, edges[1:], yes, no))

    fig, axes = plt.subplots(2, 2, figsize=(7.4, 4.9))
    for ax, (asm, (d, y)) in zip(axes.flat, sorted(data.items(), key=lambda x: list(NAMES).index(x[0]))):
        (yes, no), left = count(d["kmer_med"].to_numpy(), y, EDGES)
        rows("hist_copies", asm, "kmer_med", EDGES, yes, no, left)
        style(ax)
        bars(ax, np.arange(len(yes)) + 0.5, 0.88, yes, no)
        copy_axis(ax, [1, 2, 3, 5, 10, 100, 1000])
        for i, c in enumerate(sorted(a.cuts)):
            x = EDGES.index(c)
            ax.axvline(x, color=INK, lw=1, ls=(0, (3, 2)))
            left = i == 0 and len(a.cuts) > 1
            ax.text(x + (-0.12 if left else 0.12), 0.99, f"≤ {c}", transform=ax.get_xaxis_transform(),
                    ha="right" if left else "left", va="top")
        ax.set_title(f"{NAMES[asm]}: {spaced(len(d))} islands", fontsize=9, loc="left")
    for ax in axes[1]:
        ax.set_xlabel("copy number (highest of each bar)")
    for ax in axes[:, 0]:
        ax.set_ylabel("islands")
    legend(fig)
    fig.tight_layout(rect=(0, 0.05, 1, 1), h_pad=1.5, w_pad=2)
    save(fig, f"{a.outdir}/hist_copies.svg")

    fig, axes = plt.subplots(len(ROWS), 2, figsize=(7.4, 1.45 * len(ROWS)))
    for i, (m, name) in enumerate(ROWS):
        if m != "kmer_med":
            v = np.concatenate([data[s][0][m].dropna() for s in a.pair])
            lo, hi = np.quantile(v, [0.001, 0.999])
            edges = np.geomspace(lo, hi, BINS + 1) if m == "length" else np.linspace(lo, hi, BINS + 1)
        for j, asm in enumerate(a.pair):
            ax, (d, y) = axes[i, j], data[asm]
            v = d[m].to_numpy(dtype=float)
            ok = np.isfinite(v)
            e = EDGES if m == "kmer_med" else edges
            (yes, no), left = count(v[ok], y[ok], e)
            rows("hist_measures", asm, m, e, yes, no, left + int((~ok).sum()))
            style(ax)
            if m == "kmer_med":
                bars(ax, np.arange(len(yes)) + 0.5, 0.9, yes, no)
                copy_axis(ax, [1, 2, 5, 10, 100, 1000])
            else:
                x = np.log10(e) if m == "length" else e
                bars(ax, (x[:-1] + x[1:]) / 2, np.diff(x) * 0.9, yes, no)
                if m == "length":
                    t = [t for t in (200, 500, 1000, 2000, 5000) if lo <= t <= hi]
                    ax.set_xticks(np.log10(t), [spaced(s) for s in t])
            ax.text(0.99, 0.97, f"AUC {roc_auc_score(y[ok], v[ok]):.2f}", transform=ax.transAxes, ha="right", va="top")
            if i == 0:
                ax.set_title(NAMES[asm], fontsize=9)
            if j == 0:
                ax.set_ylabel(name, rotation=0, ha="right", va="center", labelpad=6)
    legend(fig)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, f"{a.outdir}/hist_measures.svg")
    pd.DataFrame(out).to_csv(f"{a.outdir}/hist.tsv", sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    main()
