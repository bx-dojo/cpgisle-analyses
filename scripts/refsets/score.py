#!/usr/bin/env python3
"""Score each run's islands against each reference set (analysis 2).

Usage: score.py UNIVERSE.bed REF.bed OUT.tsv RUN=NORM.tsv...
UNIVERSE.bed: the bases scored (acgt_bed.py: non-N bases of the primary
chromosomes). REF.bed: chrom start end set (prepare.py). NORM.tsv: a run's
islands as written by normalize_output.py (header line, then chrom start end
...). All coordinates 0-based half-open.

Per base, over the universe (reference and predictions are first united and
cut to the universe): TP, FP, FN, TN; sensitivity TP/(TP+FN), precision
TP/(TP+FP), specificity TN/(TN+FP), F1, MCC, bp Jaccard TP/(TP+FP+FN).
Per island: recall = reference regions (on universe sequences) with at least
one predicted base in the universe; precision = predicted islands (on universe
sequences) with at least one reference base in the universe. A run with no
output scores 0 (and is marked in its row by islands = 0).

Output: one row per (set, run). Interval arithmetic with numpy, so a run
with tens of millions of islands needs no per-base arrays.
"""

import math
import sys
from collections import defaultdict

import numpy as np


def read_bed(path, sets=False, header=False):
    by = defaultdict(lambda: ([], []))
    with open(path) as f:
        if header:
            next(f, None)
        for line in f:
            if not line.strip():
                continue
            p = line.split("\t", 4)
            key = (p[3].rstrip("\n"), p[0]) if sets else p[0]
            by[key][0].append(int(p[1]))
            by[key][1].append(int(p[2]))
    return {k: (np.asarray(s, dtype=np.int64), np.asarray(e, dtype=np.int64)) for k, (s, e) in by.items()}


def union(s, e):
    if len(s) == 0:
        return s, e
    o = np.argsort(s, kind="stable")
    s, e = s[o], e[o]
    run_max = np.maximum.accumulate(e)
    new = np.empty(len(s), dtype=bool)
    new[0] = True
    new[1:] = s[1:] > run_max[:-1]
    idx = np.flatnonzero(new)
    ends = np.maximum.reduceat(e, idx)
    return s[idx], ends


def inside(points, s, e):
    """For disjoint sorted intervals (s, e): is each point in one of them?"""
    i = np.searchsorted(s, points, side="right") - 1
    ok = i >= 0
    out = np.zeros(len(points), dtype=bool)
    out[ok] = points[ok] < e[i[ok]]
    return out


def intersect(a, b):
    """Intersection of two disjoint sorted interval sets, as intervals."""
    (as_, ae), (bs, be) = a, b
    if len(as_) == 0 or len(bs) == 0:
        z = np.zeros(0, dtype=np.int64)
        return z, z
    pts = np.unique(np.concatenate([as_, ae, bs, be]))
    lo, hi = pts[:-1], pts[1:]
    keep = inside(lo, as_, ae) & inside(lo, bs, be)
    return union(lo[keep], hi[keep])  # merges touching pieces


def length(iv):
    return int((iv[1] - iv[0]).sum())


def hit(s, e, target):
    """Which intervals [s, e) overlap the disjoint sorted intervals target."""
    ts, te = target
    if len(ts) == 0:
        return np.zeros(len(s), dtype=bool)
    j = np.searchsorted(te, s, side="right")  # first target ending after s
    ok = j < len(ts)
    out = np.zeros(len(s), dtype=bool)
    out[ok] = ts[j[ok]] < e[ok]
    return out


def main():
    uni_path, ref_path, out_path = sys.argv[1:4]
    runs = [a.split("=", 1) for a in sys.argv[4:]]
    uni = {c: union(*v) for c, v in read_bed(uni_path).items()}
    total = sum(length(v) for v in uni.values())
    ref = read_bed(ref_path, sets=True)
    sets = sorted({k[0] for k in ref})
    with open(out_path, "w") as o:
        o.write("set\trun\tislands\tbp\tref_regions\tref_bp\tTP\tFP\tFN\tTN\tsensitivity\tprecision\t"
                "specificity\tF1\tMCC\tjaccard\tisland_recall\tisland_precision\n")
        for run, path in runs:
            pred = read_bed(path, header=True)
            pred_u = {c: intersect(union(*pred[c]), uni[c]) for c in uni if c in pred}
            n_pred = sum(len(pred[c][0]) for c in uni if c in pred)
            for st in sets:
                tp = fp = fn = 0
                r_n = r_hit = p_hit = 0
                ref_bp = 0
                for c in uni:
                    z = np.zeros(0, dtype=np.int64)
                    rs, re_ = ref.get((st, c), (z, z))
                    r_u = intersect(union(rs, re_), uni[c])
                    p_u = pred_u.get(c, (z, z))
                    both = length(intersect(r_u, p_u))
                    rb, pb = length(r_u), length(p_u)
                    tp += both
                    fn += rb - both
                    fp += pb - both
                    ref_bp += rb
                    r_n += len(rs)
                    r_hit += int(hit(rs, re_, p_u).sum())
                    if c in pred:
                        p_hit += int(hit(pred[c][0], pred[c][1], r_u).sum())
                tn = total - tp - fp - fn
                sens = tp / (tp + fn) if tp + fn else float("nan")
                prec = tp / (tp + fp) if tp + fp else 0.0
                spec = tn / (tn + fp) if tn + fp else float("nan")
                f1 = 2 * tp / (2 * tp + fp + fn) if tp else 0.0
                den = math.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
                mcc = (tp * tn - fp * fn) / den if den else 0.0
                jac = tp / (tp + fp + fn) if tp + fp + fn else float("nan")
                rec_i = r_hit / r_n if r_n else float("nan")
                prec_i = p_hit / n_pred if n_pred else 0.0
                o.write(f"{st}\t{run}\t{n_pred}\t{tp + fp}\t{r_n}\t{ref_bp}\t{tp}\t{fp}\t{fn}\t{tn}\t{sens:.4f}\t"
                        f"{prec:.4f}\t{spec:.6f}\t{f1:.4f}\t{mcc:.4f}\t{jac:.4f}\t{rec_i:.4f}\t{prec_i:.4f}\n")


if __name__ == "__main__":
    main()
