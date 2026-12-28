#!/usr/bin/env python3
"""Support of the five detectors for a region (reports/island-support.md).

Usage:
  support.py regions REGEX OUT.bed RUN=ISLANDS.tsv...
  support.py table REGIONS.bed ANNOTATED.tsv REF.bed SET READS,UNIQUE|- OUT.tsv RUN=ISLANDS.tsv...
  support.py evaluate OUTDIR ASM=TABLE.tsv...
  support.py summary OUTDIR OUT.md
  support.py selftest

regions   the union of the islands of every run on the sequences matching
          REGEX, islands that overlap or touch joined.
table     one row per region: the share of its bases each run calls,
          `n_methods`, `support` (the mean of the shares), the columns of
          `cpgisle annotate` (ANNOTATED), whether it overlaps a region of REF
          by at least 1 bp (`confirmed`; SET as in evaluate.py), and whether at
          least half of its reads align to one place (`measurable`; READS from
          `new_species.py reads`, UNIQUE from `uniq -c`; empty with `-`).
evaluate  OUTDIR/auc.tsv, classes.tsv, patterns.tsv, correlation.tsv.
summary   Markdown tables, with the criteria of the report applied first.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

# The criteria of reports/island-support.md, fixed before the run.
BIOCAP = ["hg19", "mm9", "danRer7", "galGal3", "ornAna1", "anoCar2", "xenTro3"]
MIN_BEST, MAX_BELOW = 5, 0.02
MIN_UNIQUE, COPIES = 0.5, 5
CLASSES = 5   # of support, equal width
STANDARD = ["length", "gc_fraction", "cpg_fraction", "obs_exp", "kmer_copies"]


def merge(iv):
    """Union of (start, end) rows, those that overlap or touch joined."""
    iv = iv[np.argsort(iv[:, 0], kind="stable")]
    top = np.maximum.accumulate(iv[:, 1])
    new = np.r_[True, iv[1:, 0] > top[:-1]]
    return np.column_stack([iv[new, 0], top[np.r_[np.flatnonzero(new)[1:] - 1, len(iv) - 1]]])


def read_islands(path, rx):
    """{sequence: (start, end) rows} of a cpgisle TSV."""
    out = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, s, e, _ = line.split("\t", 3)
            if rx is None or rx.fullmatch(c):
                out.setdefault(c, []).append((int(s), int(e)))
    return {c: np.array(v, dtype=np.int64) for c, v in out.items()}


def shares(regions, islands):
    """Fraction of each region covered by islands, all of which lie in one region."""
    iv = merge(islands)
    i = np.searchsorted(regions[:, 0], iv[:, 0], side="right") - 1
    if (i < 0).any() or (iv[:, 1] > regions[i, 1]).any():
        sys.exit("an island lies outside the regions")
    return np.bincount(i, weights=iv[:, 1] - iv[:, 0], minlength=len(regions)) / (regions[:, 1] - regions[:, 0])


def cmd_regions(regex, out, *pairs):
    rx = re.compile(regex)
    runs = [read_islands(p.split("=", 1)[1], rx) for p in pairs]
    with open(out, "w") as f:
        for c in sorted(set().union(*runs)):
            for s, e in merge(np.concatenate([r[c] for r in runs if c in r])):
                f.write(f"{c}\t{s}\t{e}\n")


def cmd_table(bed, annotated, ref, want, reads, out, *pairs):
    import pandas as pd
    from evaluate import label, read_ref
    d = pd.read_csv(bed, sep="\t", header=None, names=["chrom", "start", "end"])
    at, se = d.groupby("chrom").indices, d[["start", "end"]].to_numpy()
    names = []
    for p in pairs:
        run, path = p.split("=", 1)
        names.append(run)
        isl, x = read_islands(path, None), np.zeros(len(d))
        for c, i in at.items():
            if c in isl:
                x[i] = shares(se[i], isl[c])
        d[run] = x
    x = d[names].to_numpy()
    if x.max() > 1 or (x.max(axis=1) == 0).any():
        sys.exit("a share above 1, or a region no detector calls")
    d["n_methods"], d["support"] = (x > 0).sum(axis=1), x.mean(axis=1)
    with open(annotated) as f:
        skip = sum(1 for line in iter(f.readline, "") if line.startswith("##"))
    a = pd.read_csv(annotated, sep="\t", skiprows=skip, na_values=["."]).rename(columns={"#chrom": "chrom"})
    n = len(d)
    d = d.merge(a[["chrom", "start", "end"] + STANDARD], on=["chrom", "start", "end"], how="inner", validate="one_to_one")
    if len(d) != n or len(a) != n or (d["length"] != d["end"] - d["start"]).any():
        sys.exit(f"{annotated} does not have the regions of {bed}")
    d["confirmed"] = label(d, read_ref(ref, want)).astype(int)
    if reads != "-":
        table, unique = reads.split(",")
        t = pd.read_csv(table, sep="\t", na_values=["."])
        u = pd.read_csv(unique, sep=r"\s+", header=None, names=["n", "id"])
        t["unique"] = 0
        t.loc[u["id"], "unique"] = u["n"].to_numpy()  # ids are the row numbers
        if (t["id"] != t.index).any() or (t["unique"] > t["reads"]).any() or len(t) != n:
            sys.exit("read counts do not fit the regions")
        t["measurable"] = ((t["reads"] > 0) & (t["unique"] >= MIN_UNIQUE * t["reads"])).astype(int)
        d = d.merge(t[["chrom", "start", "end", "measurable"]], on=["chrom", "start", "end"], how="left", validate="one_to_one")
    d.to_csv(out, sep="\t", index=False, float_format="%.10g")


def auc(d, col):
    from sklearn.metrics import roc_auc_score
    g = d[d[col].notna()]
    return roc_auc_score(g["confirmed"], g[col]) if 0 < g["confirmed"].sum() < len(g) else np.nan


def support_class(s):
    """1 to CLASSES; class i holds ((i-1)/CLASSES, i/CLASSES]."""
    return np.clip(np.ceil(np.asarray(s) * CLASSES - 1e-9), 1, CLASSES).astype(int)


def cmd_evaluate(outdir, *specs):
    import pandas as pd
    aucs, classes, patterns, corr = [], [], [], []
    for spec in specs:
        asm, path = spec.split("=", 1)
        d = pd.read_csv(path, sep="\t")
        runs = [c for c in d.columns if c.startswith("cpgisle.")]
        subsets = {"all": d, "copies_low": d[d["kmer_copies"] <= COPIES], "copies_high": d[d["kmer_copies"] > COPIES]}
        if "measurable" in d:
            subsets["measurable"] = d[d["measurable"] == 1]
        for name, g in subsets.items():
            for m in ["support", "n_methods"] + runs + STANDARD:
                aucs.append({"asm": asm, "subset": name, "regions": len(g), "confirmed": g["confirmed"].mean(),
                             "measure": m, "auc": auc(g, m)})
            for kind, v in (("support", support_class(g["support"])), ("n_methods", g["n_methods"].to_numpy())):
                for i in range(1, max(CLASSES, len(runs)) + 1):
                    b = g[v == i]
                    classes.append({"asm": asm, "subset": name, "by": kind, "class": i, "regions": len(b),
                                    "confirmed": b["confirmed"].mean() if len(b) else np.nan})
        key = (d[runs] > 0).apply(lambda c: np.where(c, c.name.split(".")[1] + "+", "")).agg("".join, axis=1).str[:-1]
        p = d.groupby(key).agg(regions=("confirmed", "size"), confirmed=("confirmed", "mean"), support=("support", "median"),
                               length=("length", "median")).sort_values("regions", ascending=False)
        patterns += [{"asm": asm, "detectors": k, "share": r["regions"] / len(d), **r} for k, r in p.iterrows()]
        rho = d[["support"] + runs].corr(method="spearman")["support"]
        for r in runs:
            g = d[d[r] > 0]
            corr.append({"asm": asm, "run": r, "called": len(g) / len(d), "spearman": rho[r],
                         "confirmed": g["confirmed"].mean(), "by_all": (g["n_methods"] == len(runs)).mean()})
    for name, rows in (("auc", aucs), ("classes", classes), ("patterns", patterns), ("correlation", corr)):
        t = pd.DataFrame(rows)
        if "regions" in t:
            t["regions"] = t["regions"].astype(int)
        t.to_csv(f"{outdir}/{name}.tsv", sep="\t", index=False, float_format="%.6f")


def verdict(best, support):
    """BEST, SUPPORT: AUC per assembly. (assemblies of BIOCAP where support is
    at least the best detector, the largest shortfall of all, passes)"""
    n = sum(support[a] >= best[a] for a in BIOCAP)
    below = max(best[a] - support[a] for a in best)
    return n, below, bool(n >= MIN_BEST and below <= MAX_BELOW)


def md(head, rows):
    out = ["| " + " | ".join(head) + " |", "|---|" + "---:|" * (len(head) - 1)]
    return "\n".join(out + ["| " + " | ".join(map(str, r)) + " |" for r in rows]) + "\n"


def num(x, digits=3):
    return "n/a" if x != x else f"{x:.{digits}f}"


def cmd_summary(outdir, out):
    import pandas as pd
    a, c, p, r = (pd.read_csv(f"{outdir}/{n}.tsv", sep="\t") for n in ("auc", "classes", "patterns", "correlation"))
    text = ["# Support of the five detectors: tables\n", "Written by `scripts/measures/support.py summary`.\n"]
    runs = [m for m in a["measure"].unique() if m.startswith("cpgisle.")]
    short = [m.split(".")[1] for m in runs]
    titles = {k: v for k, v in {"all": "every region", "measurable": "regions Bio-CAP could measure",
              "copies_low": f"regions with at most {COPIES} copies", "copies_high": f"regions with more than {COPIES} copies"}.items()
              if k in set(a["subset"])}
    for sub, title in titles.items():
        s = a[a["subset"] == sub]
        w = s.pivot(index="asm", columns="measure", values="auc").loc[s["asm"].unique()]
        n = s.drop_duplicates("asm").set_index("asm")
        best = w[runs].max(axis=1)
        if sub == "all":
            k, below, ok = verdict(best.to_dict(), w["support"].to_dict())
            text.append("## Criteria\n")
            text.append(f"- AUC of `support` at least that of the best detector: {k} of {len(BIOCAP)} Bio-CAP assemblies (needed: {MIN_BEST})\n"
                        f"- largest shortfall in any assembly: {below:.4f} (allowed: {MAX_BELOW})\n- `support` {'passes' if ok else 'fails'}\n")
        text.append(f"## AUC: {title}\n")
        text.append(md(["assembly", "regions", "confirmed", "support", "best detector", "difference"] + short + ["n_methods"] + STANDARD,
                       [[asm, f"{n.loc[asm, 'regions']:,}".replace(",", " "), num(n.loc[asm, "confirmed"]), num(x["support"]),
                         x[runs].astype(float).idxmax().split(".")[1], f"{x['support'] - best[asm]:+.4f}"]
                        + [num(x[m]) for m in runs + ["n_methods"] + STANDARD] for asm, x in w.iterrows()]))
    for by, title in (("n_methods", "number of detectors"), ("support", f"support, {CLASSES} classes of equal width")):
        for sub in titles:
            s = c[(c["subset"] == sub) & (c["by"] == by)]
            text.append(f"## Confirmed regions by {title}: {titles[sub]}\n")
            names = [str(i) if by == "n_methods" else f"> {(i - 1) / CLASSES:g} to {i / CLASSES:g}" for i in sorted(s["class"].unique())]
            text.append(md(["assembly"] + names, [[asm] + [f"{num(x.confirmed)} ({x.regions:,})".replace(",", " ") for x in g.itertuples()]
                                                  for asm, g in s.groupby("asm", sort=False)]))
    for col, title in (("called", "share of the regions a detector calls"), ("confirmed", "confirmed share of the regions it calls"),
                       ("by_all", "share of the regions it calls that all five call"), ("spearman", "rank correlation of its share with support")):
        text.append(f"## Detectors: {title}\n")
        text.append(md(["assembly"] + short, [[asm] + [num(x) for x in g[col]] for asm, g in r.groupby("asm", sort=False)]))
    text.append("## The eight most frequent combinations of detectors\n")
    text.append(md(["assembly and detectors", "regions", "share", "confirmed", "median support", "median length"],
                   [[f"{x.asm} {x.detectors}", f"{x.regions:,}".replace(",", " "), num(x.share), num(x.confirmed), num(x.support), f"{x.length:g}"]
                    for _, g in p.groupby("asm", sort=False) for x in g.head(8).itertuples()]))
    with open(out, "w") as f:
        f.write("\n".join(text))


def selftest():
    import tempfile
    import pandas as pd
    iv = lambda *x: np.array(x, dtype=np.int64)
    # overlapping, touching, contained; one base apart stays apart
    assert merge(iv((0, 10), (10, 20), (30, 60), (35, 40), (50, 70), (71, 80))).tolist() == [[0, 20], [30, 70], [71, 80]]
    r = iv((0, 20), (30, 70))
    assert shares(r, iv((0, 10), (10, 15), (30, 70))).tolist() == [0.75, 1.0]
    assert support_class([0.01, 0.2, 0.2000001, 0.6, 3 * 0.2, 0.61, 1.0]).tolist() == [1, 1, 2, 3, 3, 4, 5]
    b = dict.fromkeys(BIOCAP + ["hg38"], 0.8)
    up = {**dict.fromkeys(b, 0.8), "mm9": 0.79, "hg19": 0.79}
    assert verdict(b, up)[2] and verdict(b, up)[0] == 5
    assert not verdict(b, {**up, "xenTro3": 0.799})[2]                     # 4 of 7
    assert not verdict(b, {**up, "hg38": 0.779})[2] and not verdict(b, {**up, "mm9": 0.779})[2]
    with tempfile.TemporaryDirectory() as t:
        def w(name, rows):
            with open(f"{t}/{name}", "w") as f:
                f.writelines("\t".join(map(str, x)) + "\n" for x in rows)
            return f"{t}/{name}"
        rest = ["id"]
        x = w("x.tsv", [["## v"], ["#chrom", "start", "end", "id"], ["chr1", 0, 100] + rest, ["chr1", 300, 400] + rest, ["chrM", 5, 9] + rest])
        y = w("y.tsv", [["## v"], ["#chrom", "start", "end", "id"], ["chr1", 100, 200] + rest, ["chr2", 5, 25] + rest])
        cmd_regions("chr[0-9]", f"{t}/r.bed", f"cpgisle.x={x}", f"cpgisle.y={y}")
        assert open(f"{t}/r.bed").read() == "chr1\t0\t200\nchr1\t300\t400\nchr2\t5\t25\n"
        an = w("a.tsv", [["## v"], ["#chrom", "start", "end"] + STANDARD]
               + [[c, s, e, e - s, 0.6, 0.1, 0.8, k] for c, s, e, k in (("chr1", 0, 200, 1), ("chr1", 300, 400, 9), ("chr2", 5, 25, "."))])
        ref = w("ref.bed", [["chr1", 199, 250, "s1"], ["chr1", 400, 450, "s1"], ["chr2", 0, 6, "s2"]])
        cmd_table(f"{t}/r.bed", an, ref, "*", "-", f"{t}/t.tsv", f"cpgisle.x={x}", f"cpgisle.y={y}")
        d = pd.read_csv(f"{t}/t.tsv", sep="\t")
        assert d["cpgisle.x"].tolist() == [0.5, 1, 0] and d["cpgisle.y"].tolist() == [0.5, 0, 1]
        assert d["n_methods"].tolist() == [2, 1, 1] and d["support"].tolist() == [0.5, 0.5, 0.5]
        assert d["confirmed"].tolist() == [1, 0, 1] and auc(d, "support") == 0.5 and auc(d, "n_methods") == 0.75
        assert auc(d, "kmer_copies") == 0.0
    print("ok")


if __name__ == "__main__":
    cmds = {"regions": cmd_regions, "table": cmd_table, "evaluate": cmd_evaluate, "summary": cmd_summary, "selftest": selftest}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
