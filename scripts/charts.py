#!/usr/bin/env python3
"""Charts of the Speed and memory and the Reference sets page.

Usage: charts.py speed OUT.svg TITLE=DIR ...
       charts.py refsets OUT.svg TITLE=SCORES.tsv=SET,... ...

speed: median wall time of each run, one panel per DIR of hyperfine exports
  (RUN.tTHREADS.json, as written by the rule bench_run). The first panel must
  have every run of ROWS, the others show the runs they have.
refsets: per-base MCC of each run (column MCC of scripts/refsets/score.py),
  one panel per table, one dot per set.
A \\n in a TITLE starts a new line.

The rows are those of the tables on the two pages, in their order. A run in
the data that is neither in ROWS nor in LEFT_OUT stops the script, so that no
tool is dropped unseen.
"""

import csv
import json
import statistics
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INK, MUTED, LINE, GRID = "#191919", "#666666", "#c3c2b7", "#e9e8e2"  # as in measures/histograms.py
CPGISLE, OTHER = "#257de0", "#8f8d84"
BOTH, SPEED, SCORES = ("speed", "refsets"), ("speed",), ("refsets",)
ROWS = [  # method, [(run, label, charts it is in)]
    ("GGF", [("cpgisle.ggf", "cpgisle ggf", BOTH),
             ("cpgiscan.ggf", "CpGIScan 200/50/0.6", BOTH),
             ("marceelrf.gardiner", "marceelrf/cpg gardiner", BOTH),
             ("emboss.newcpgreport", "EMBOSS newcpgreport", SPEED),
             ("emboss.newcpgreport_w200", "EMBOSS newcpgreport, window 200", BOTH),
             ("emboss.cpgplot", "EMBOSS cpgplot", SPEED),
             ("emboss.cpgplot_w200", "EMBOSS cpgplot, window 200", SPEED)]),
    ("Takai–Jones", [("cpgisle.takai_jones", "cpgisle takai-jones", BOTH),
                     ("cpgiscan.defaults", "CpGIScan 500/55/0.65", BOTH),
                     ("marceelrf.takai", "marceelrf/cpg takai", BOTH)]),
    ("UCSC running score", [("cpgisle.ucsc", "cpgisle ucsc", BOTH),
                            ("cpg_lh", "UCSC cpg_lh", BOTH)]),
    ("CpGcluster", [("cpgisle.cpgcluster", "cpgisle cpgcluster", BOTH),
                    ("cpgcluster_pl", "CpGcluster.pl", BOTH)]),
    ("HMM", [("cpgisle.hmm", "cpgisle hmm", BOTH),
             ("cpgifinder_split", "CPGIFinder, split at N runs", BOTH)]),
    ("own method", [("marceelrf.gardiner_runningsum", "marceelrf/cpg running sum", BOTH),
                    ("emboss.cpgreport", "EMBOSS cpgreport", BOTH),
                    ("emboss.newcpgseek", "EMBOSS newcpgseek", BOTH),
                    ("cpgprod", "CpGProD", BOTH)]),
]
LEFT_OUT = {  # as in the tables of the pages, which say so
    "speed": {"cpgisle.ggf_reevaluate"},  # times the same as cpgisle.ggf
    "refsets": {"cpgisle.ggf_reevaluate", "emboss.newcpgreport", "emboss.cpgplot", "emboss.cpgplot_w200",
                "cpgifinder"},  # full tables; cpgifinder with its defaults has no output
}


def layout(chart):
    """y position of each run and of each method's heading, from the top down."""
    y, runs, heads = 0.0, {}, []
    for method, rows in ROWS:
        heads.append((method, y))
        for run, label, charts in rows:
            if chart in charts:
                y += 1
                runs[run] = (y, label)
        y += 1.5
    return runs, heads, y - 0.9


def check(chart, runs, found, where, all_of_them):
    extra = found - set(runs) - LEFT_OUT[chart]
    missing = set(runs) - found if all_of_them else set()
    if extra or missing:
        sys.exit(f"{where}: runs not in the chart {sorted(extra)}, runs without data {sorted(missing)}")


def panels(chart, n):
    runs, heads, bottom = layout(chart)
    fig, axes = plt.subplots(1, n, figsize=(8.8, 0.205 * bottom + 1.1), sharey=True, sharex=True)
    for ax in axes:
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.spines["bottom"].set_color(LINE)
        ax.tick_params(length=0)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.hlines([y for y, _ in runs.values()], 0, 1, transform=ax.get_yaxis_transform(), color=GRID, lw=0.8,
                  zorder=0.5)
    ax = axes[0]
    ax.set_ylim(bottom, -0.7)
    ax.set_yticks([y for y, _ in runs.values()], [label for _, label in runs.values()])
    for run, t in zip(runs, ax.get_yticklabels()):
        t.set_color(INK if run.startswith("cpgisle.") else MUTED)
    for method, y in heads:
        ax.annotate(method, (0, y), xycoords=("axes fraction", "data"), xytext=(-3.5, 0), textcoords="offset points",
                    ha="right", va="center", fontweight="bold")
    return fig, axes, runs


def dot(ax, x, y, color, hollow=False, size=6.5):
    ax.plot(x, y, "o", ms=size, mfc="#ffffff" if hollow else color, mec=color if hollow else "#ffffff",
            mew=1.6 if hollow else 0.8, ls="none", clip_on=False, zorder=3)


def key(color, label, hollow=False):
    return Line2D([], [], marker="o", ls="none", ms=6.5, mfc="#ffffff" if hollow else color, mec=color,
                  mew=1.6 if hollow else 0.8, label=label)


def finish(fig, out, handles, xlabel):
    h = fig.get_figheight()
    fig.supxlabel(xlabel, y=0.3 / h, fontsize=8, va="bottom")
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False, borderaxespad=0.2)
    fig.tight_layout(rect=(0, 0.24 / h, 1, 1), w_pad=1.6)
    fig.savefig(out, facecolor="#ffffff", metadata={"Date": None})


def speed(out, specs):
    fig, axes, runs = panels("speed", len(specs))
    for i, (ax, spec) in enumerate(zip(axes, specs)):
        title, folder = spec.split("=")
        times = {}
        for f in sorted(Path(folder).glob("*.json")):
            run, t = f.name.removesuffix(".json").rsplit(".t", 1)
            [res] = json.loads(f.read_text())["results"]
            times.setdefault(run, {})[int(t)] = statistics.median(
                m["time_wall_clock"]["value"] for m in res["measurements"])
        check("speed", runs, set(times), folder, i == 0)
        for run, (y, _) in runs.items():
            by = times.get(run, {})
            if run.startswith("cpgisle.") and by:
                ax.plot([by[1], by[16]], [y, y], color=CPGISLE, lw=1.6, zorder=2, solid_capstyle="butt")
                dot(ax, by[1], y, CPGISLE, hollow=True)
                dot(ax, by[16], y, CPGISLE)
            else:
                for v in by.values():
                    dot(ax, v, y, OTHER)
        ax.set_title(title, fontsize=9, loc="left", pad=8)
    axes[0].set_xscale("log")
    axes[0].set_xlim(0.07, 2000)
    axes[0].set_xticks([0.1, 1, 10, 100, 1000], ["0.1 s", "1 s", "10 s", "100 s", "1 000 s"])
    axes[0].minorticks_off()
    finish(fig, out, [key(CPGISLE, "cpgisle, 16 threads"), key(CPGISLE, "cpgisle, 1 thread", True),
                      key(OTHER, "other tools")], "median run time (logarithmic scale)")


def refsets(out, specs):
    fig, axes, runs = panels("refsets", len(specs))
    for ax, spec in zip(axes, specs):
        title, table, sets = spec.split("=")
        want = sets.split(",")
        mcc = {}
        with open(table) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["set"] in want:
                    mcc.setdefault(r["run"], []).append(float(r["MCC"]))
        check("refsets", runs, set(mcc), table, True)
        for run, (y, _) in runs.items():
            v = mcc[run]
            if len(v) != len(want):
                sys.exit(f"{table}: {run} has {len(v)} of {len(want)} sets")
            color = CPGISLE if run.startswith("cpgisle.") else OTHER
            ax.plot([min(v), max(v)], [y, y], color=color, lw=1.6, zorder=2, solid_capstyle="butt")
            for x in v:
                dot(ax, x, y, color, size=6)
        ax.set_title(title, fontsize=9, loc="left", pad=8)
    axes[0].set_xlim(0, 0.63)
    axes[0].set_xticks([0, 0.2, 0.4, 0.6])
    finish(fig, out, [key(CPGISLE, "cpgisle"), key(OTHER, "other tools")],
           "agreement per base (MCC): 0 is chance, 1 is identical")


def main():
    if len(sys.argv) < 5 or sys.argv[1] not in ("speed", "refsets"):
        sys.exit(__doc__)
    plt.rcParams.update({"svg.hashsalt": "charts", "svg.fonttype": "none", "font.family": "sans-serif",
                         "font.sans-serif": ["DejaVu Sans"], "font.size": 8, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTED, "ytick.color": MUTED})
    {"speed": speed, "refsets": refsets}[sys.argv[1]](sys.argv[2], [s.replace("\\n", "\n") for s in sys.argv[3:]])


if __name__ == "__main__":
    main()
