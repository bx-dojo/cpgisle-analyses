#!/usr/bin/env python3
"""Are repeated islands methylated, or were they not measured? (hg38)

Usage: coverage.py OUT.tsv SEQ.tsv KMER.tsv REF.bed SET GENOME.fa NAME=FILE.hg38.beta...
                   [--reads 5] [--cpgs 4] [--max-meth 0.15]

The labels of evaluate.py call an island outside every unmethylated region
of the Human Methylation Atlas unlabelled, whether its reads showed it
methylated or no read could be placed on it. This script tells the two apart
with the atlas's counts per CpG (GEO GSE186458, `.hg38.beta`: for every CpG
of chr1-chr22, chrX, chrY, chrM in this order, two bytes: methylated reads,
all reads; both at most 255).

Per island and sample:
  measured        at least half of the island's CpGs, and at least --cpgs of
                  them, have --reads reads or more
  non-methylated  measured, and --cpgs neighbouring measured CpGs have at
                  most --max-meth methylated reads, pooled (the atlas: at
                  least 85 % of the fragments unmethylated, 4 CpGs)
  methylated      measured, not non-methylated
Over the samples: non-methylated if it is in one of them, else methylated if
measured in one of them, else not measured.

OUT.tsv: per detector and range of the k-mer median, the islands in each
class, and those labelled by the atlas regions; per detector the AUC of the
k-mer median for the labels and for the classes, over all islands and over the
measured ones; and per sample two checks of the CpG order (methylation inside
the atlas regions of SET and in the rest of the genome).
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from evaluate import apply_cut, label, load, read_ref

CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y", "M"]]
BINS = [(0, 5), (5, 100), (100, 10000), (10000, np.inf)]


def cpg_positions(path):
    """0-based positions of the C of every CpG of CHROMS."""
    out, want = {}, set(CHROMS)
    with open(path, "rb") as f:
        name, parts = None, []

        def close():
            if name in want:
                s = np.frombuffer(b"".join(parts).upper(), dtype=np.uint8)
                out[name] = np.flatnonzero((s[:-1] == ord("C")) & (s[1:] == ord("G")))

        for line in f:
            if line[:1] == b">":
                close()
                name, parts = line[1:].split()[0].decode(), []
            elif name in want:
                parts.append(line.rstrip())
        close()
    return out


def window_min(meth, cov, ok, first, last, w):
    """Per island (CpG indices first..last-1): lowest pooled methylation of w measured CpGs in a row (measured
    CpGs only; those between them that are not measured are skipped), inf without w of them."""
    idx = np.flatnonzero(ok)
    cm = np.r_[0, np.cumsum(meth[idx], dtype=np.int64)]
    cc = np.r_[0, np.cumsum(cov[idx], dtype=np.int64)]
    r = (cm[w:] - cm[:-w]) / (cc[w:] - cc[:-w])          # window starting at measured CpG i
    a, b = np.searchsorted(idx, first), np.searchsorted(idx, last)
    n = b - a
    out = np.full(first.size, np.inf)
    has = n >= w
    # minimum of r[a .. b - w] per island
    s, e = a[has], b[has] - w + 1
    pad = np.r_[r, np.inf]
    out[has] = np.minimum.reduceat(pad, np.c_[s, e].ravel())[::2]
    return n, out


def main():
    ap = argparse.ArgumentParser()
    for x in ("out", "seq", "kmer", "ref", "set", "genome"):
        ap.add_argument(x)
    ap.add_argument("betas", nargs="+")
    ap.add_argument("--reads", type=int, default=5)
    ap.add_argument("--cpgs", type=int, default=4)
    ap.add_argument("--max-meth", type=float, default=0.15)
    a = ap.parse_args()

    pos = cpg_positions(a.genome)
    sizes = [pos[c].size for c in CHROMS]
    off = dict(zip(CHROMS, np.r_[0, np.cumsum(sizes)[:-1]]))
    total = sum(sizes)
    d = load(a.seq, a.kmer)
    ref = read_ref(a.ref, a.set)
    y = label(d, ref)
    first, last = np.zeros(len(d), dtype=np.int64), np.zeros(len(d), dtype=np.int64)
    for c, ix in d.groupby("chrom").indices.items():
        first[ix] = off[c] + np.searchsorted(pos[c], d["start"].to_numpy()[ix])
        last[ix] = off[c] + np.searchsorted(pos[c], d["end"].to_numpy()[ix] - 1)     # both bases inside
    n_cpg = last - first
    inside = np.zeros(total, dtype=bool)
    for c, (st, en) in ref.items():
        if c not in pos:             # alternative and unplaced sequences
            continue
        j = np.searchsorted(en, pos[c], side="right")
        ok = j < st.size
        inside[off[c] + np.flatnonzero(ok)] = st[j[ok]] <= pos[c][ok]

    rows = []
    unmeth, measured = np.zeros(len(d), dtype=bool), np.zeros(len(d), dtype=int)
    for spec in a.betas:
        name, path = spec.split("=", 1)
        b = np.fromfile(path, dtype=np.uint8).reshape(-1, 2)
        if len(b) != total:
            sys.exit(f"{path}: {len(b)} CpGs, the FASTA has {total}")
        meth, cov = b[:, 0].astype(np.int64), b[:, 1].astype(np.int64)
        ok = cov >= a.reads
        n, low = window_min(meth, cov, ok, first, last, a.cpgs)
        m = (n >= a.cpgs) & (2 * n >= n_cpg)
        u = m & (low <= a.max_meth)
        measured += m
        unmeth |= u
        rows += [("sample", name, "median reads per CpG", float(np.median(cov))),
                 ("sample", name, "CpGs measured", ok.mean()),
                 ("sample", name, "methylation inside the atlas regions", meth[inside].sum() / cov[inside].sum()),
                 ("sample", name, "methylation outside them", meth[~inside].sum() / cov[~inside].sum()),
                 ("sample", name, "islands measured", m.mean())]
    d["y"], d["unmeth"], d["meas"], d["samples"] = y, unmeth, measured > 0, measured
    for run, g in d.groupby("run"):
        k = g["kmer_med"].to_numpy(dtype=float)
        for lo, hi in BINS:
            s = g[(k > lo) & (k <= hi)]
            key = f"{lo}-{hi}"
            rows += [(run, key, "islands", len(s)), (run, key, "labelled", s["y"].mean()),
                     (run, key, "non-methylated", s["unmeth"].mean()),
                     (run, key, "methylated", (s["meas"] & ~s["unmeth"]).mean()),
                     (run, key, "not measured", (~s["meas"]).mean()),
                     (run, key, "measured in every sample", (s["samples"] == len(a.betas)).mean()),
                     (run, key, "non-methylated of measured", s["unmeth"].sum() / max(s["meas"].sum(), 1)),
                     (run, key, "labelled of measured", s["y"][s["meas"]].mean())]
        v = ~np.isnan(k)
        mm = v & g["meas"].to_numpy()
        for what, t in (("labels", g["y"].to_numpy()), ("classes", g["unmeth"].to_numpy())):
            rows += [(run, "all", f"AUC, {what}, all islands", roc_auc_score(t[v], k[v])),
                     (run, "all", f"AUC, {what}, measured islands", roc_auc_score(t[mm], k[mm]))]
        for c in (3, 5):
            for what, q in (("all islands", np.ones(len(g), dtype=bool)), ("measured islands", g["meas"].to_numpy())):
                t = g["unmeth"].to_numpy()[q]
                r = apply_cut(-k[q], t, -c)
                rows += [(run, f"<= {c}", f"share, classes, {what}, before", t.mean()),
                         (run, f"<= {c}", f"share, classes, {what}", r["precision"]),
                         (run, f"<= {c}", f"kept, classes, {what}", r["recall"])]
    pd.DataFrame(rows, columns=["run", "range", "what", "value"]).to_csv(a.out, sep="\t", index=False,
                                                                       float_format="%.4f")


if __name__ == "__main__":
    main()
