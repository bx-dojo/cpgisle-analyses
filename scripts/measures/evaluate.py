#!/usr/bin/env python3
"""Evaluate the per-island measures (reports/island-measures.md).

Usage:
  evaluate.py OUTDIR [--label ASM:REF:SEQ:KMER:REF.bed:SET]...
                     [--mask ASM:SEQ:KMER]...
                     [--null ASM:WINDOW:RUN:REAL.tsv:NULL.tsv]...
                     [--transfer ASM,ASM,...] [--cutoffs C,C,...]
                     [--kalt ASM:K:SEQ:KMER]... [--jobs N]

--label: the measures of one assembly (SEQ and KMER from measures.py) and
  a reference set (REF.bed: chrom start end set; SET: the set to use, `*`
  for all of them united). An island is labelled non-methylated when it
  overlaps a reference region by at least 1 bp (as island precision in
  scripts/refsets/score.py).
--mask: the k-mer measure against soft-masking on one assembly.
--null: one detector's calls on the real and on the shuffled assembly.
--transfer: the --label assemblies between which cut-offs are carried.
--cutoffs: fixed cut-offs of the median k-mer copy number (islands kept at
  or below), applied on every --label assembly.
--kalt: the k-mer measures with another k on a --label assembly.

Writes to OUTDIR: auc.tsv, gain.tsv, transfer.tsv, null.tsv, mask.tsv,
fixed.tsv, kmer_k.tsv.
"""

import argparse
import math
import os
import sys
import warnings

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

FAMILIES = {
    "flank": ["flank_cpg_lr", "flank_cpg_lr_max", "flank_oe_diff"],
    "complexity": ["ent2", "ent3", "ent4", "dust_max", "dust_mean"],
    "kmer": ["kmer_med_log", "kmer_logmean", "kfrac_10", "kcov_10_frac"],
    "spacing": ["cpg_cv", "cpg_gap_log"],
}
COMPARE = {"cpg_mi": ["cmi"]}          # Su et al. 2010, for the spacing measures
REFERENCE = ["soft_frac"]             # not a candidate: needs a repeat annotation
CANDIDATES = [m for v in FAMILIES.values() for m in v]
# Small sets for the recommendation: the best k-mer and flank measures, then entropy.
SELECTED = {"sel2": ["kmer_med_log", "flank_cpg_lr"], "sel3": ["kmer_med_log", "flank_cpg_lr", "ent4"]}
FOLDS = 5
KMER_T = (2, 5, 10, 50)


def load(seq, kmer):
    s = pd.read_csv(seq, sep="\t", comment=None, skiprows=1, na_values=["nan", "."])
    k = pd.read_csv(kmer, sep="\t", skiprows=2, na_values=["nan", "."])
    d = s.merge(k, on=["run", "chrom", "start", "end"], how="left", validate="one_to_one")
    if d["kmer_logmean"].isna().all():
        sys.exit(f"no k-mer values joined from {kmer}")
    d["log_length"] = np.log10(d["length"])
    d["neglog_p"] = -np.log10(d["p_value"].clip(lower=1e-300))
    d["kmer_med_log"] = np.log10(d["kmer_med"])
    d["cpg_gap_log"] = np.log10(d["cpg_gap"])
    for t in KMER_T:
        d[f"kcov_{t}_frac"] = d[f"kcov_{t}"] / d["length"]
    return d


def baseline_cols(d):
    cols = ["log_length", "gc_fraction", "cpg_fraction", "obs_exp"]
    if d["score"].notna().all():
        cols.append("score")
    if d["p_value"].notna().all():
        cols.append("neglog_p")
    return cols


def read_ref(path, want):
    r = pd.read_csv(path, sep="\t", header=None, names=["chrom", "start", "end", "set"])
    if want != "*":
        r = r[r["set"] == want]
    out = {}
    for c, g in r.groupby("chrom"):
        a = g.sort_values("start")[["start", "end"]].to_numpy()
        # merge overlapping or touching regions
        st, en = [a[0, 0]], [a[0, 1]]
        for s, e in a[1:]:
            if s <= en[-1]:
                en[-1] = max(en[-1], e)
            else:
                st.append(s)
                en.append(e)
        out[c] = (np.array(st), np.array(en))
    return out


def label(d, ref):
    y = np.zeros(len(d), dtype=bool)
    for c, idx in d.groupby("chrom").indices.items():
        if c not in ref:
            continue
        st, en = ref[c]
        s = d["start"].to_numpy()[idx]
        e = d["end"].to_numpy()[idx]
        j = np.searchsorted(en, s, side="right")
        ok = j < st.size
        hit = np.zeros(idx.size, dtype=bool)
        hit[ok] = st[j[ok]] < e[ok]
        y[idx] = hit
    return y


def logit():
    return make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(),
                         LogisticRegression(max_iter=2000))


def hgb():
    return HistGradientBoostingClassifier(random_state=0)


def cv_auc(X, y, groups, make):
    """AUC of the out-of-fold predictions (pooled) and per fold."""
    pred = np.zeros(len(y))
    per = []
    for tr, te in GroupKFold(n_splits=FOLDS).split(X, y, groups):
        m = make()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            m.fit(X[tr], y[tr])
        pred[te] = m.predict_proba(X[te])[:, 1]
        per.append(roc_auc_score(y[te], pred[te]) if 0 < y[te].sum() < len(te) else np.nan)
    return roc_auc_score(y, pred), np.array(per)


def models(base):
    out = [("baseline", "logit", base)]
    for m in CANDIDATES + COMPARE["cpg_mi"] + REFERENCE:
        out.append((f"+{m}", "logit", base + [m]))
    for f, v in FAMILIES.items():
        out.append((f"+{f}", "logit", base + v))
    for f, v in SELECTED.items():
        out.append((f"+{f}", "logit", base + v))
    out.append(("+all", "logit", base + CANDIDATES))
    out.append(("+all+cmi", "logit", base + CANDIDATES + COMPARE["cpg_mi"]))
    out.append(("+all+soft_frac", "logit", base + CANDIDATES + REFERENCE))
    out.append(("baseline", "hgb", base))
    out.append(("+all", "hgb", base + CANDIDATES))
    out.append(("+all+soft_frac", "hgb", base + CANDIDATES + REFERENCE))
    return out


def gain_job(key, name, kind, cols, X, y, groups):
    auc, per = cv_auc(X, y, groups, logit if kind == "logit" else hgb)
    return key, name, kind, auc, per


def best_cut(s, y):
    """Cut-off c maximizing the MCC of 'kept' (s >= c) against y; NaN kept."""
    s = np.where(np.isnan(s), np.inf, s)
    order = np.argsort(-s, kind="stable")
    ss, yy = s[order], y[order]
    tp = np.cumsum(yy)
    k = np.arange(1, len(s) + 1)
    last = np.r_[ss[1:] != ss[:-1], True]          # end of a run of ties
    tp, k, ss = tp[last], k[last], ss[last]
    P, N = y.sum(), len(y) - y.sum()
    fp = k - tp
    fn, tn = P - tp, N - fp
    tp, fp, fn, tn = (x.astype(float) for x in (tp, fp, fn, tn))
    den = np.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    mcc = np.where(den > 0, (tp * tn - fp * fn) / np.where(den > 0, den, 1), 0)
    i = int(np.argmax(mcc))
    return ss[i], mcc[i]


def apply_cut(s, y, c):
    s = np.where(np.isnan(s), np.inf, s)
    kept = s >= c
    tp = (kept & y).sum()
    fp = (kept & ~y).sum()
    fn = (~kept & y).sum()
    tn = (~kept & ~y).sum()
    den = math.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"kept": kept.mean(), "precision": tp / max(tp + fp, 1), "recall": tp / max(tp + fn, 1),
            "mcc": (tp * tn - fp * fn) / den if den > 0 else 0.0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--label", action="append", default=[])
    ap.add_argument("--mask", action="append", default=[])
    ap.add_argument("--null", action="append", default=[])
    ap.add_argument("--transfer", default="")
    ap.add_argument("--cutoffs", default="")
    ap.add_argument("--kalt", action="append", default=[])
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    # ------------------------------------------------ labels, AUC, gain
    data, refs = {}, {}
    auc_rows, jobs = [], []
    for spec in a.label:
        asm, refname, seq, kmer, refbed, want = spec.split(":")
        d = load(seq, kmer)
        refs[asm] = read_ref(refbed, want)
        d["real"] = label(d, refs[asm])
        data[asm] = (refname, d)
        for run, g in d.groupby("run"):
            y = g["real"].to_numpy()
            for m in CANDIDATES + COMPARE["cpg_mi"] + REFERENCE + baseline_cols(g):
                v = g[m].to_numpy(dtype=float)
                ok = ~np.isnan(v)
                auc = roc_auc_score(y[ok], v[ok]) if 0 < y[ok].sum() < ok.sum() else np.nan
                auc_rows.append({"asm": asm, "ref": refname, "run": run, "islands": len(g),
                                 "real": y.mean(), "measure": m, "missing": 1 - ok.mean(), "auc": auc})
            groups = g["chrom"].to_numpy()
            for name, kind, cols in models(baseline_cols(g)):
                X = g[cols].to_numpy(dtype=float)
                jobs.append(delayed(gain_job)((asm, refname, run), name, kind, cols, X, y, groups))
    pd.DataFrame(auc_rows).to_csv(f"{a.outdir}/auc.tsv", sep="\t", index=False, float_format="%.4f")
    res = Parallel(n_jobs=a.jobs)(jobs)
    base = {(k, kind): per for k, name, kind, auc, per in res if name == "baseline"}
    base_auc = {(k, kind): auc for k, name, kind, auc, per in res if name == "baseline"}
    rows = []
    for k, name, kind, auc, per in res:
        diff = per - base[(k, kind)]
        rows.append({"asm": k[0], "ref": k[1], "run": k[2], "model": kind, "features": name,
                     "cv_auc": auc, "gain": auc - base_auc[(k, kind)],
                     "fold_gain_min": np.nanmin(diff), "fold_gain_max": np.nanmax(diff)})
    pd.DataFrame(rows).to_csv(f"{a.outdir}/gain.tsv", sep="\t", index=False, float_format="%.4f")
    print("gain done", file=sys.stderr)

    # ------------------------------------------------ transfer between organisms
    # For a measure: its cut-off maximizing the MCC on the source assembly
    # (orientation from the source's AUC). For a model (`model:` + feature
    # set): a logistic regression fitted on the source, its probability
    # cut-off chosen the same way. `own`: the target's own measure or model
    # with its own best cut-off (in-sample).
    tr_rows = []
    asms = [x for x in a.transfer.split(",") if x]
    tmeasures = CANDIDATES + COMPARE["cpg_mi"] + REFERENCE + ["model:baseline", "model:+sel2", "model:+all"]

    def scorer(g, y, m):
        """Fitted score function of measure or model m on (g, y), and the cut-off."""
        if m.startswith("model:"):
            feat = m.split(":", 1)[1]
            cols = baseline_cols(g) + {"baseline": [], "+all": CANDIDATES}.get(feat, SELECTED.get(feat[1:], []))
            mdl = logit()
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                mdl.fit(g[cols].to_numpy(dtype=float), y)
            f = lambda h: mdl.predict_proba(h[cols].to_numpy(dtype=float))[:, 1]
            sign = 1.0
        else:
            v = g[m].to_numpy(dtype=float)
            ok = ~np.isnan(v)
            sign = -1.0 if roc_auc_score(y[ok], v[ok]) < 0.5 else 1.0
            f = lambda h: sign * h[m].to_numpy(dtype=float)
        c, _ = best_cut(f(g), y)
        return f, c, sign

    fitted = {}
    for asm in asms:
        d = data[asm][1]
        for run in sorted(d["run"].unique()):
            g = d[d["run"] == run]
            y = g["real"].to_numpy()
            for m in tmeasures:
                fitted[(asm, run, m)] = scorer(g, y, m)
    for src in asms:
        for dst in asms:
            dd = data[dst][1]
            for run in sorted(dd["run"].unique()):
                gd = dd[dd["run"] == run]
                yd = gd["real"].to_numpy()
                for m in tmeasures:
                    f, c, sign = fitted[(src, run, m)]
                    at = apply_cut(f(gd), yd, c)
                    fo, co, _ = fitted[(dst, run, m)]
                    own = apply_cut(fo(gd), yd, co)
                    tr_rows.append({"run": run, "measure": m, "from": src, "to": dst,
                                    "keep": "high" if sign > 0 else "low", "cutoff": sign * c,
                                    "precision_unfiltered": yd.mean(),
                                    "kept": at["kept"], "precision": at["precision"],
                                    "recall": at["recall"], "mcc": at["mcc"],
                                    "own_precision": own["precision"], "own_recall": own["recall"],
                                    "own_mcc": own["mcc"]})
    pd.DataFrame(tr_rows).to_csv(f"{a.outdir}/transfer.tsv", sep="\t", index=False, float_format="%.4f")

    # ------------------------------------------------ fixed cut-offs of the k-mer median
    fx_rows = []
    for c in [float(x) for x in a.cutoffs.split(",") if x]:
        for asm, (refname, d) in data.items():
            for run, g in d.groupby("run"):
                y = g["real"].to_numpy()
                r = apply_cut(-g["kmer_med"].to_numpy(dtype=float), y, -c)
                fx_rows.append({"asm": asm, "ref": refname, "run": run, "cutoff": c,
                                "precision_unfiltered": y.mean(), **r})
    pd.DataFrame(fx_rows).to_csv(f"{a.outdir}/fixed.tsv", sep="\t", index=False, float_format="%.4f")

    # ------------------------------------------------ other k
    kj, kmeta = [], []
    for asm in sorted({s.split(":")[0] for s in a.kalt}):
        kmeta.append((asm, 16, data[asm][1]))
    for spec in a.kalt:
        asm, k, seq, kmer = spec.split(":")
        d = load(seq, kmer)
        d["real"] = label(d, refs[asm])
        kmeta.append((asm, int(k), d))
    k_rows = []
    for asm, k, d in kmeta:
        for run, g in d.groupby("run"):
            y = g["real"].to_numpy()
            groups = g["chrom"].to_numpy()
            base = baseline_cols(g)
            for m in ("kmer_med_log", "kfrac_10"):
                v = g[m].to_numpy(dtype=float)
                ok = ~np.isnan(v)
                k_rows.append({"asm": asm, "run": run, "k": k, "measure": m, "auc": roc_auc_score(y[ok], v[ok])})
            for name, cols in (("baseline", base), ("+kmer_med_log", base + ["kmer_med_log"])):
                kj.append(delayed(gain_job)((asm, run, k), name, "logit", cols,
                                            g[cols].to_numpy(dtype=float), y, groups))
    kres = Parallel(n_jobs=a.jobs)(kj)
    kb = {key: auc for key, name, kind, auc, per in kres if name == "baseline"}
    for key, name, kind, auc, per in kres:
        if name != "baseline":
            k_rows.append({"asm": key[0], "run": key[1], "k": key[2], "measure": "gain:+kmer_med_log",
                           "auc": auc - kb[key]})
    pd.DataFrame(k_rows).to_csv(f"{a.outdir}/kmer_k.tsv", sep="\t", index=False, float_format="%.4f")

    # ------------------------------------------------ null model
    nl_rows = []
    for spec in a.null:
        asm, w, run, real, null = spec.split(":")
        rd = data.get(asm, (None, None))[1]
        counts = {}
        for name, path in (("real", real), ("null", null)):
            t = pd.read_csv(path, sep="\t", comment=None, skiprows=1, usecols=[0, 1, 2], names=["chrom", "start", "end"],
                            header=0)
            t = t[t["chrom"].str.fullmatch(r"chr([0-9]+|X|Y)")]
            counts[name] = (len(t), int((t["end"] - t["start"]).sum()))
        row = {"asm": asm, "window": int(w), "run": run, "real_islands": counts["real"][0],
               "null_islands": counts["null"][0], "null_over_real": counts["null"][0] / counts["real"][0],
               "real_bp": counts["real"][1], "null_bp": counts["null"][1],
               "null_over_real_bp": counts["null"][1] / counts["real"][1]}
        if rd is not None:
            g = rd[rd["run"] == run]
            row["outside_ref"] = 1 - g["real"].mean()
            row["outside_ref_bp"] = ((~g["real"]) * g["length"]).sum() / g["length"].sum()
            if len(g) != counts["real"][0]:
                sys.exit(f"{asm} {run}: {len(g)} measured islands, {counts['real'][0]} in {real}")
        nl_rows.append(row)
    pd.DataFrame(nl_rows).to_csv(f"{a.outdir}/null.tsv", sep="\t", index=False, float_format="%.4f")

    # ------------------------------------------------ k-mers against soft-masking
    mk_rows = []
    for spec in a.mask:
        asm, seq, kmer = spec.split(":")
        d = load(seq, kmer)
        d["soft_bp"] = d["soft_frac"] * d["length"]
        for run, g in d.groupby("run"):
            masked = (g["soft_frac"] >= 0.5).to_numpy()
            for t in KMER_T:
                cov, both = g[f"kcov_{t}"].sum(), g[f"kcov_soft_{t}"].sum()
                f = g[f"kcov_{t}_frac"].to_numpy()
                rho = spearmanr(g["soft_frac"], f).statistic
                mk_rows.append({"asm": asm, "run": run, "T": t, "islands": len(g),
                                "soft_bp_frac": g["soft_bp"].sum() / g["length"].sum(),
                                "kmer_bp_frac": cov / g["length"].sum(),
                                "base_precision": both / cov if cov else np.nan,
                                "base_recall": both / g["soft_bp"].sum() if g["soft_bp"].sum() else np.nan,
                                "spearman": rho, "islands_half_masked": masked.mean(),
                                "auc_half_masked": roc_auc_score(masked, f) if 0 < masked.sum() < len(g) else np.nan})
    pd.DataFrame(mk_rows).to_csv(f"{a.outdir}/mask.tsv", sep="\t", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
