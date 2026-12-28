#!/usr/bin/env python3
"""Figure 1 of the paper and a figure of the run time of every tool, 170 mm wide.

Usage: paper_figure.py WINDOWS.tsv CHR21_DIR GENOME_DIR OUT.svg OUT.pdf TOOLS.svg TOOLS.pdf

OUT is Figure 1, with four panels made from existing results:

A  share of the original program's islands that cpgisle reports with the same
   coordinates, per assembly: UCSC's tables, islands on sequences in the genome
   file (results/validation/ASM_ucsc_genome.md, ASM_ucsc_classified.tsv), and
   CpGcluster.pl (results/cpgcluster/ASM_per_sequence.tsv).
B  covered against inside for the runs with the GGF thresholds on hg38 chr21,
   from the base counts in WINDOWS.tsv (scripts/ggf_windows.py).
C  median wall time and
D  peak memory (largest of all runs, as in the tables of scripts/bench/table.py)
   of the runs of results/bench/speed.svg, from the exports in the two DIRs.
   Each method has one row for cpgisle and one for the other tools, with one
   dot per run; the number in its label counts the runs on chr21.

TOOLS shows the wall times of C with one named row per run (for the
supplement).

Runs, methods, labels and colors are those of scripts/charts.py. The script
stops when a difference in A has a cause other than the one its label gives,
when a run in either DIR is in no row, or when a run in a row has no data on
chr21.
"""

import csv
import json
import os
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from charts import CPGISLE, GRID, INK, LINE, MUTED, OTHER, ROWS, check, layout  # noqa: E402  (sets the Agg backend)

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

MM = 1 / 25.4
WIDTH = 170  # mm
ROW = 2.87  # mm, height of a row in the benchmark panels
SMALL = 6.5  # pt, the smallest text
ASSEMBLIES = ("hg38", "mm39", "danRer11")
GGF = {  # run: label, offset of the label from its dot in points, alignment
    "cpgisle.ggf": ("cpgisle ggf", (0, -7), "right", "top"),
    "cpgiscan.ggf": ("CpGIScan 200/50/0.6", (0, 5), "center", "bottom"),
    "marceelrf.gardiner": ("marceelrf/cpg gardiner", (0, -7), "right", "top"),
    "emboss.newcpgreport_w200": ("EMBOSS newcpgreport,\nwindow 200", (0, -7), "center", "top"),
}


def rows_of(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def num(n):
    return f"{n:,}".replace(",", "\u202f")


def ucsc(asm, mask):
    """Islands of the UCSC table on sequences in the genome file, and those cpgisle reports."""
    text = Path(f"results/validation/{asm}_ucsc_genome.md").read_text()
    section = text.split(f"## --mask {mask} ")[1].split("\n## ")[0]
    ours, theirs, exact = map(int, re.search(r"\*\*total\*\* \| (\d+) \| (\d+) \| (\d+) ", section).groups())
    reasons = [(r["side"], r["reason"]) for r in rows_of(f"results/validation/{asm}_ucsc_classified.tsv")
               if r["mask"] == mask]
    absent, at_limit = (reasons.count(("ucsc_only", r)) for r in ("seq_absent", "oe_equals_0.6"))
    if absent + at_limit != len(reasons) or theirs - exact != len(reasons) or ours != exact:
        sys.exit(f"{asm} --mask {mask}: differences without a known cause")
    return theirs - absent, exact


def cpgcluster(asm):
    """Clusters of CpGcluster.pl and those cpgisle reports, over all sequences."""
    rows = rows_of(f"results/cpgcluster/{asm}_per_sequence.tsv")
    for r in rows:
        if r["clusters_cpgcluster_pl"] != r["identical"] and r["threshold_differs"] != "1":
            sys.exit(f"{asm} {r['seq']}: clusters differ where the thresholds do not")
    return sum(int(r["clusters_cpgcluster_pl"]) for r in rows), sum(int(r["identical"]) for r in rows)


def bench(folder):
    """{run: {threads: (median wall time in s, peak RSS in MiB)}}"""
    out = {}
    for f in sorted(Path(folder).glob("*.json")):
        run, t = f.name.removesuffix(".json").rsplit(".t", 1)
        [res] = json.loads(f.read_text())["results"]
        wall = statistics.median(m["time_wall_clock"]["value"] for m in res["measurements"])
        rss = max(int(kb) for kb in f.with_suffix(".rss").read_text().split()) / 1024
        out.setdefault(run, {})[int(t)] = (wall, rss)
    return out


def bare(ax, axis="x"):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(LINE)
    ax.tick_params(length=0, pad=2.5)
    ax.set_axisbelow(True)
    ax.grid(axis=axis, color=GRID, lw=0.6)


def axes_mm(fig, left, top, width, height, **kw):
    """Axes placed in mm from the top left corner of the figure."""
    total = fig.get_figheight() / MM
    return fig.add_axes((left / WIDTH, 1 - (top + height) / total, width / WIDTH, height / total), **kw)


def title(fig, letter, text, left, top):
    y = 1 - top * MM / fig.get_figheight()
    fig.text(left / WIDTH, y, letter, fontsize=9, fontweight="bold", va="baseline")
    fig.text((left + 4.5) / WIDTH, y, text, fontsize=7.5, va="baseline")


def dot(ax, x, y, color):
    ax.plot(x, y, "o", ms=4.6, mfc=color, mec="#ffffff", mew=0.6, ls="none", clip_on=False, zorder=3)


def threads_16(ax, x, y):
    ax.plot(x, y, "o", ms=3.4, mfc=CPGISLE, mec="none", ls="none", clip_on=False, zorder=4)


def thread_1(ax, x, y):  # a ring around the smaller dot, so that both show where they coincide
    ax.plot(x, y, "o", ms=5.4, mfc="#ffffff", mec=CPGISLE, mew=1.0, ls="none", clip_on=False, zorder=3)


def reproduction(fig):
    ax = axes_mm(fig, 18, 9, 44, 50)
    bare(ax)
    groups = [("ucsc, UCSC masked table", lambda a: ucsc(a, "soft"), "obs/exp exactly 0.6"),
              ("ucsc, UCSC unmasked table", lambda a: ucsc(a, "none"), "obs/exp exactly 0.6"),
              ("cpgcluster, CpGcluster.pl", cpgcluster, "the script's threshold")]
    y, ticks = 0.0, []
    for head, count, cause in groups:
        ax.annotate(head, (0, y), xycoords=("axes fraction", "data"), xytext=(-17 * 72 * MM, 0),
                    textcoords="offset points", va="center", fontweight="bold")
        for asm in ASSEMBLIES:
            y += 1
            total, same = count(asm)
            share = 100 * same / total
            ax.axhline(y, color=GRID, lw=0.6, zorder=0.5)
            dot(ax, share, y, CPGISLE)
            ticks.append((y, asm))
            ax.annotate(f"{num(same)} / {num(total)}", (1, y), xycoords=("axes fraction", "data"), xytext=(6, 0),
                        textcoords="offset points", va="center", color=MUTED)
            if same < total:
                left = share > 99.95
                ax.annotate(f"{num(total - same)}: {cause}", (share, y), xytext=(-5 if left else 5, 0),
                            textcoords="offset points", ha="right" if left else "left", va="center", zorder=2,
                            bbox={"fc": "#ffffff", "ec": "none", "pad": 0.8})
        y += 1.4
    ax.set_ylim(y - 0.7, -0.6)
    ax.set_yticks(*zip(*ticks))
    ax.set_xlim(99.9, 100)
    ax.set_xticks([99.9, 99.95, 100], ["99.9%", "99.95%", "100%"])
    ax.set_xlabel("islands reported identically (axis from 99.9%)")
    title(fig, "A", "Reproduction of the original programs", 1, 4)


def windows(fig, table):
    ax = axes_mm(fig, 104, 14, 62, 45)
    bare(ax, "both")
    found = {r["run"]: r for r in rows_of(table)}
    if set(found) != set(GGF):
        sys.exit(f"{table}: runs {sorted(found)}, expected {sorted(GGF)}")
    for run, (label, offset, ha, va) in GGF.items():
        window, called, both = (int(found[run][k]) for k in ("window_bp", "called_bp", "both_bp"))
        x, y = both / window, both / called
        dot(ax, x, y, CPGISLE if run.startswith("cpgisle.") else OTHER)
        ax.annotate(f"{label}\n{x:.3f}, {y:.3f}", (x, y), xytext=offset, textcoords="offset points", ha=ha, va=va,
                    color=INK if run.startswith("cpgisle.") else MUTED)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"])
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.5", "0.75", "1"])
    ax.set_xlabel("covered: share of the qualifying windows called")
    ax.set_ylabel("inside: share of the calls in such windows")
    title(fig, "B", "Same thresholds (GGF), different islands", 94, 4)


def rows_by_method():
    """Rows [(y, label, runs)], method headings [(method, y)] and the lower end of the axis."""
    y, rows, heads = 0.0, [], []
    for method, listed in ROWS:
        runs = [run for run, _, charts in listed if "speed" in charts]
        own = [r for r in runs if r.startswith("cpgisle.")]
        others = [r for r in runs if r not in own]
        heads.append((method, y))
        for label, members in (("cpgisle", own), (f"other tools ({len(others)})", others)):
            if members:
                y += 1
                rows.append((y, label, members))
        y += 1.5
    return rows, heads, y - 0.9


def rows_by_run():
    runs, heads, bottom = layout("speed")
    return [(y, label, [run]) for run, (y, label) in runs.items()], heads, bottom


def bench_height(bottom):
    return (bottom + 0.7) * ROW  # the y axis runs from -0.7 to bottom


def bench_data(chr21, genome):
    runs = [run for _, _, members in rows_by_run()[0] for run in members]
    data = [bench(chr21), bench(genome)]
    check("speed", runs, set(data[0]), chr21, True)
    check("speed", runs, set(data[1]), genome, False)
    return data


def bench_axes(fig, layout_, data, value, lefts, top, width, limits, ticks, unit):
    """One measure (0: wall time, 1: memory) on chr21 and on the whole genome; the axes of chr21."""
    rows, _, bottom = layout_
    out = []
    for left, name, found in zip(lefts, ("hg38 chr21", "whole hg38"), data):
        ax = axes_mm(fig, left, top, width, bench_height(bottom))
        bare(ax)
        ax.set_xscale("log")
        ax.set_xlim(*limits)
        ax.set_xticks(*ticks)
        ax.minorticks_off()
        ax.set_ylim(bottom, -0.7)
        ax.set_yticks([])
        ax.set_xlabel(unit)
        ax.set_title(name, fontsize=SMALL, loc="left", pad=3, color=MUTED)
        for y, _, members in rows:
            ax.axhline(y, color=GRID, lw=0.6, zorder=0.5)
            others = []
            for run in members:
                by = {t: v[value] for t, v in found.get(run, {}).items()}
                if run.startswith("cpgisle.") and by:
                    ax.plot([by[1], by[16]], [y, y], color=CPGISLE, lw=1.2, zorder=2, solid_capstyle="butt")
                    thread_1(ax, by[1], y)
                    threads_16(ax, by[16], y)
                else:
                    others += by.values()
            for v in sorted(others):  # in this order an edge of each of two close dots stays visible
                dot(ax, v, y, OTHER)
        out.append(ax)
    return out[0]


def row_labels(ax, layout_):
    rows, heads, _ = layout_
    ax.set_yticks([y for y, _, _ in rows], [label for _, label, _ in rows])
    for (_, _, members), t in zip(rows, ax.get_yticklabels()):
        t.set_color(INK if members[0].startswith("cpgisle.") else MUTED)
    for method, y in heads:
        ax.annotate(method, (0, y), xycoords=("axes fraction", "data"), xytext=(-2.5, 0),
                    textcoords="offset points", ha="right", va="center", fontweight="bold")


SECONDS = (0.06, 2500)


def benchmarks(fig, layout_, data, top):
    ax = bench_axes(fig, layout_, data, 0, (28, 63), top, 30, SECONDS,
                    ([0.1, 1, 10, 100, 1000], ["0.1", "", "10", "", "1\u202f000"]), "s, log scale")
    row_labels(ax, layout_)
    bench_axes(fig, layout_, data, 1, (101, 136), top, 30, (30, 5000), ([100, 1000], ["100", "1\u202f000"]),
               "MiB, log scale")
    title(fig, "C", "Median wall time", 1, top - 6)
    title(fig, "D", "Peak memory (RSS)", 96.5, top - 6)


def legend(fig, first):
    fig.legend(handles=[
        Line2D([], [], marker="o", ls="none", ms=3.4, mfc=CPGISLE, mec="none", label=first),
        Line2D([], [], marker="o", ls="none", ms=5.4, mfc="#ffffff", mec=CPGISLE, mew=1.0, label="cpgisle, 1 thread"),
        Line2D([], [], marker="o", ls="none", ms=4.6, mfc=OTHER, mec="#ffffff", mew=0.6, label="other tools")],
        loc="lower center", ncol=3, frameon=False, borderaxespad=0.1, fontsize=SMALL)


def figure(height):
    return plt.figure(figsize=(WIDTH * MM, height * MM))


def figure1(table, data):
    top, layout_ = 80, rows_by_method()
    fig = figure(top + bench_height(layout_[2]) + 14)
    reproduction(fig)
    windows(fig, table)
    benchmarks(fig, layout_, data, top)
    legend(fig, "cpgisle (C, D: 16 threads)")
    return fig


def tools(data):
    top, layout_ = 6, rows_by_run()
    fig = figure(top + bench_height(layout_[2]) + 14)
    ax = bench_axes(fig, layout_, data, 0, (44, 108), top, 58, SECONDS,
                    ([0.1, 1, 10, 100, 1000], ["0.1", "1", "10", "100", "1\u202f000"]),
                    "median wall time (s, log scale)")
    row_labels(ax, layout_)
    legend(fig, "cpgisle, 16 threads")
    return fig


def save(fig, outs):
    for out in outs:
        date = "Date" if out.endswith(".svg") else "CreationDate"
        fig.savefig(out, facecolor="#ffffff", metadata={date: None})


def main():
    if len(sys.argv) != 8:
        sys.exit(__doc__)
    table, chr21, genome, *outs = sys.argv[1:]
    plt.rcParams.update({"svg.hashsalt": "paper_figure", "svg.fonttype": "path", "pdf.fonttype": 42,
                         "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "font.size": SMALL,
                         "axes.labelsize": SMALL, "axes.labelpad": 2.5, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    data = bench_data(chr21, genome)
    save(figure1(table, data), outs[:2])
    save(tools(data), outs[2:])


if __name__ == "__main__":
    main()
