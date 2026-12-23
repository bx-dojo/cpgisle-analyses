#!/usr/bin/env python3
"""Do the per-island measures split the calls into groups, without labels?

Usage:
  mixtures.py fit OUTDIR --label ASM:REF:SEQ:KMER:REF.bed:SET... [--max-groups 3]
                  [--subsamples 5] [--sample 20000] [--min-sd 0.1]
                  [--min-sd-check 0.05] [--dip 0.1] [--ari 0.8] [--figure RUN] [--jobs N]
  mixtures.py selftest

--label: as in evaluate.py. The labels are read after every fit, only to
  describe the groups; no fit and no choice of the number of groups sees them.

Every measure (the existing columns, the candidates of evaluate.py, CpG_MI
and the soft-masked fraction) is standardized and fitted on its own with
Gaussian mixtures of 1 to --max-groups components (EM, best of 3 starts), on
--subsamples random subsamples of at most --sample islands (at most half of
the detector's islands; the log-likelihood is taken on as many other
islands). --min-sd squared, in units of the measure's own variance, is added
to every component's variance, so that a component cannot collapse onto a
value that many islands share.

A measure has K groups when, in every subsample, (1) the density of the
K-component fit has K peaks (peaks below 1 % of the highest are ignored),
(2) between every two neighbouring peaks the density of the data itself
(histogram smoothed with a Gaussian of SD 0.1) falls by at least --dip below
the lower of its maxima on both sides, and (3) the subsamples agree on which
islands belong together (adjusted Rand index of every pair at least --ari).
The largest such K is reported, 1 if there is none (groups; groups_check:
the same with --min-sd-check in place of --min-sd). repeated_low and
repeated_high: the share of the islands of a measure's lower and higher
component that the 2-component fit of the mean log10 k-mer copy number puts
in its higher component; ari_kmer: the adjusted Rand index of the two splits.

Writes to OUTDIR:
  mixtures.tsv        per assembly, detector and measure: the number of
                      groups, what each K showed, and the two components
  mixtures_joint.tsv  the same measures fitted together (full covariance)
  mixtures_cut.tsv    the copy number at which the 2-component fit of a k-mer
                      measure changes from the lower to the higher component,
                      as a cut-off (islands kept at or below it)
  mixtures.svg        --figure: the distributions and fits of one detector
"""

import argparse
import itertools
import os
import sys
import warnings

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS"):     # one thread per job (Snakemake sets them to its own)
    os.environ[_v] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.ndimage import gaussian_filter1d
from sklearn.metrics import adjusted_rand_score, roc_auc_score
from sklearn.mixture import GaussianMixture

from evaluate import CANDIDATES, COMPARE, REFERENCE, apply_cut, baseline_cols, label, load, read_ref

KMER = ["kmer_med_log", "kmer_logmean"]
PAIR = ["kmer_logmean", "flank_cpg_lr"]
GRID = np.linspace(-8, 8, 3201)       # standardized units, step 0.005
SMOOTH = 0.1                          # SD of the smoothing of the data's density
FIG_ROWS = [("kmer_logmean", "k-mer copies\n(mean log10)"), ("flank_cpg_lr", "flank CpG\n(log2)"),
            ("gc_fraction", "GC fraction"), ("cpg_fraction", "CpG density"), ("obs_exp", "obs/exp"),
            ("log_length", "length\n(log10 bp)")]


def fit(X, k, min_sd, seed):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return GaussianMixture(k, n_init=3, random_state=seed, reg_covar=min_sd ** 2).fit(X)


def order(g):
    return np.argsort(g.means_[:, 0])


def peaks(g):
    d = np.exp(g.score_samples(GRID[:, None]))
    i = np.flatnonzero((d[1:-1] > d[:-2]) & (d[1:-1] >= d[2:])) + 1
    return GRID[i[d[i] > 0.01 * d.max()]]


def data_density(z):
    step = GRID[1] - GRID[0]
    h = np.histogram(np.clip(z, GRID[0], GRID[-1]), bins=np.r_[GRID - step / 2, GRID[-1] + step / 2])[0]
    return gaussian_filter1d(h.astype(float), SMOOTH / step)


def dip(dens, a, b):
    """Largest relative fall of the data's density between a and b."""
    left, right = np.maximum.accumulate(dens), np.maximum.accumulate(dens[::-1])[::-1]
    m = (GRID >= a) & (GRID <= b)
    return float((1 - dens[m] / np.minimum(left, right)[m]).max()) if m.any() else 0.0


def subsamples(n, a):
    out = []
    for s in range(a.subsamples):
        p = np.random.default_rng(s).permutation(n)
        m = min(a.sample, n // 2)
        out.append((p[:m], p[m:2 * m]))
    return out


def agreement(z, fits, seed=99):
    i = np.random.default_rng(seed).permutation(len(z))[:20000]
    lab = [g.predict(z[i]) for g in fits]
    return min(adjusted_rand_score(p, q) for p, q in itertools.combinations(lab, 2))


def groups_1d(v, a):
    """Fits of one measure (no missing values) and the number of groups."""
    mu, sd = v.mean(), v.std()
    z = ((v - mu) / sd)[:, None]
    dens = data_density(z[:, 0])
    subs = subsamples(len(z), a)
    res, n_groups = {}, 1
    for k in range(1, a.max_groups + 1):
        fits = [fit(z[tr], k, a.min_sd, s) for s, (tr, _) in enumerate(subs)]
        pk = [peaks(g) for g in fits]
        dips = [min((dip(dens, p, q) for p, q in zip(x, x[1:])), default=0.0) for x in pk]
        r = {"fits": fits, "loglik": float(np.mean([g.score(z[te]) for g, (_, te) in zip(fits, subs)])),
             "peaks": min(len(x) for x in pk), "dip": min(dips),
             "ari": agreement(z, fits) if k > 1 else 1.0}
        if k > 1 and r["peaks"] == k and r["dip"] >= a.dip and r["ari"] >= a.ari:
            n_groups = k
        res[k] = r
    return n_groups, res, mu, sd


def crossing(g):
    """Where the lower component of a 2-component fit gives way to the higher."""
    o = order(g)
    m = g.means_[o, 0]
    x = np.linspace(m[0], m[1], 4001)
    p = g.predict_proba(x[:, None])[:, o[0]]
    below = np.flatnonzero(p < 0.5)
    return float(x[below[0]]) if below.size and below[0] > 0 else float("nan")


def rate(y, m):
    return float(y[m].mean()) if m.any() else float("nan")


def split(v, a):
    """Which islands the 2-component fit (first subsample) puts in the higher component."""
    ok = np.isfinite(v)
    z = ((v[ok] - v[ok].mean()) / v[ok].std())[:, None]
    g = fit(z[subsamples(len(z), a)[0][0]], 2, a.min_sd, 0)
    out = np.zeros(len(v), dtype=bool)
    out[ok] = g.predict(z) == order(g)[1]
    return out


def job_1d(key, m, v, y, copies, a):
    ok = np.isfinite(v)
    n_groups, res, mu, sd = groups_1d(v[ok], a)
    check = argparse.Namespace(**{**vars(a), "min_sd": a.min_sd_check})
    row = dict(zip(("asm", "ref", "run"), key), measure=m, islands=int(ok.sum()), missing=1 - ok.mean(),
               groups=n_groups, groups_check=groups_1d(v[ok], check)[0])
    for k in range(2, a.max_groups + 1):
        r = res[k]
        row.update({f"peaks{k}": r["peaks"], f"dip{k}": r["dip"], f"ari{k}": r["ari"],
                    f"gain{k}": r["loglik"] - res[k - 1]["loglik"]})
    if a.max_groups >= 3:
        g = res[3]["fits"][0]
        o = order(g)
        part = np.argsort(o)[g.predict(((v[ok] - mu) / sd)[:, None])]
        row.update({"means3": ",".join(f"{mu + sd * x:.3f}" for x in g.means_[o, 0]),
                    "share3": ",".join(f"{(part == c).mean():.3f}" for c in range(3)),
                    "real3": ",".join(f"{rate(y[ok], part == c):.3f}" for c in range(3))})
    # two components (first subsample): centres, SDs, islands per component; then the labels
    g = res[2]["fits"][0]
    o = order(g)
    z = ((v[ok] - mu) / sd)[:, None]
    p = g.predict_proba(z)[:, o[1]]
    hi, yy = p > 0.5, y[ok]
    row.update({"mean_low": mu + sd * g.means_[o[0], 0], "mean_high": mu + sd * g.means_[o[1], 0],
                "sd_low": sd * g.covariances_[o[0], 0, 0] ** 0.5, "sd_high": sd * g.covariances_[o[1], 0, 0] ** 0.5,
                "share_high": hi.mean(), "repeated_low": rate(copies[ok], ~hi), "repeated_high": rate(copies[ok], hi),
                "ari_kmer": adjusted_rand_score(copies[ok], hi), "real": yy.mean(), "real_low": rate(yy, ~hi), "real_high": rate(yy, hi),
                "auc_group": roc_auc_score(yy, p)})
    cuts = []
    if m in KMER:
        c = [mu + sd * crossing(f) for f in res[2]["fits"]]
        at = apply_cut(-v, y, -c[0])          # no value: kept, as in evaluate.py
        cuts.append(dict(zip(("asm", "ref", "run"), key), measure=m, groups=n_groups, cutoff=10 ** c[0],
                         cutoff_min=10 ** min(c), cutoff_max=10 ** max(c), precision_unfiltered=y.mean(), **at))
    return row, cuts


def job_joint(key, name, X, y, a):
    ok = np.isfinite(X).all(axis=1)
    X, y = X[ok], y[ok]
    z = (X - X.mean(axis=0)) / X.std(axis=0)
    subs = subsamples(len(z), a)
    rows, last = [], np.mean([fit(z[tr], 1, a.min_sd, 0).score(z[te]) for tr, te in subs])
    for k in range(2, a.max_groups + 1):
        fits = [fit(z[tr], k, a.min_sd, s) for s, (tr, _) in enumerate(subs)]
        ll = np.mean([g.score(z[te]) for g, (_, te) in zip(fits, subs)])
        lab = fits[0].predict(z)
        by = sorted(((rate(y, lab == c), float((lab == c).mean())) for c in np.unique(lab)))
        best = np.argmax([rate(y, lab == c) if (lab == c).any() else -1 for c in range(k)])
        auc = [roc_auc_score(y, f.predict_proba(z)[:, 1]) for f in fits] if k == 2 else []
        auc = [max(u, 1 - u) for u in auc]
        rows.append(dict(zip(("asm", "ref", "run"), key), features=name, k=k, islands=len(z), missing=1 - ok.mean(),
                         gain=ll - last, ari=agreement(z, fits), real=y.mean(),
                         real_groups=",".join(f"{r:.3f}" for r, _ in by),
                         share_groups=",".join(f"{s:.3f}" for _, s in by),
                         recall_best=float(y[lab == best].sum() / y.sum()),
                         auc_group=auc[0] if auc else np.nan, auc_min=min(auc, default=np.nan),
                         auc_max=max(auc, default=np.nan)))
        last = ll
    return rows


def figure(path, run, data, groups, a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    plt.rcParams.update({"svg.hashsalt": "mixtures", "svg.fonttype": "none", "font.family": "sans-serif",
                         "font.sans-serif": ["DejaVu Sans"], "font.size": 8, "text.color": "#191919",
                         "axes.labelcolor": "#191919", "xtick.color": "#666666", "ytick.color": "#666666",
                         "axes.edgecolor": "#c3c2b7"})
    low, high, fill = "#257de0", "#f47230", "#d9d8d2"
    fig, axes = plt.subplots(len(FIG_ROWS), len(data), figsize=(2.3 * len(data), 1.45 * len(FIG_ROWS)))
    fig.patch.set_facecolor("#ffffff")
    for j, (asm, d) in enumerate(data.items()):
        g = d[d["run"] == run]
        for i, (m, name) in enumerate(FIG_ROWS):
            ax = axes[i, j]
            v = g[m].to_numpy(dtype=float)
            v = v[np.isfinite(v)]
            mu, sd = v.mean(), v.std()
            f = fit(((v - mu) / sd)[subsamples(len(v), a)[0][0]][:, None], 2, a.min_sd, 0)
            lo, hi = np.quantile(v, [0.001, 0.999])
            ax.hist(v, bins=np.linspace(lo, hi, 61), density=True, color=fill, histtype="stepfilled")
            x = np.linspace(lo, hi, 600)
            o = order(f)
            for c, col in zip(o, (low, high)):
                s = f.covariances_[c, 0, 0] ** 0.5
                y = f.weights_[c] * np.exp(-0.5 * (((x - mu) / sd - f.means_[c, 0]) / s) ** 2) / (s * sd * (2 * np.pi) ** 0.5)
                ax.plot(x, y, color=col, lw=1.6)
            n = groups[(asm, run, m)]
            ax.text(0.97, 0.93, f"{n} group{'s' if n > 1 else ''}", transform=ax.transAxes, ha="right", va="top")
            ax.set_yticks([])
            ax.set_facecolor("#ffffff")
            for s in ("top", "right", "left"):
                ax.spines[s].set_visible(False)
            if i == 0:
                ax.set_title(asm, fontsize=9)
            if j == 0:
                ax.set_ylabel(name, rotation=0, ha="right", va="center", labelpad=8)
    fig.legend(handles=[Patch(color=fill, label="islands"), Line2D([], [], color=low, lw=1.6, label="lower component"),
                        Line2D([], [], color=high, lw=1.6, label="higher component")],
               loc="lower center", ncol=3, frameon=False)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, facecolor=fig.get_facecolor(), metadata={"Date": None})


def selftest(a):
    r = np.random.default_rng(1)
    n = 40000
    normal = r.normal(size=n)
    spike = np.where(r.random(n) < 0.4, 0.0, r.normal(3, 0.8, n))
    cases = [("one Gaussian", normal, 1),
             ("one Gaussian cut at -0.5", normal[normal > -0.5], 1),
             ("exponential", r.exponential(size=n), 1),
             ("gamma, shape 3", r.gamma(3, size=n), 1),
             ("uniform", r.random(n), 1),
             ("two Gaussians, 1 SD apart", np.r_[normal[:n // 2], r.normal(1, 1, n // 2)], 1),
             ("two Gaussians, 5 SD apart", np.r_[normal[:n // 2], r.normal(5, 1, n // 2)], 2),
             ("a spike and a Gaussian", spike, 2),
             ("three Gaussians, 6 SD apart", np.r_[normal[:n // 3], r.normal(6, 1, n // 3), r.normal(12, 1, n // 3)], 3)]
    bad = 0
    for (name, v, want), (got, _, _, _) in zip(cases, Parallel(n_jobs=a.jobs)(
            delayed(groups_1d)(v, a) for _, v, _ in cases)):
        bad += got != want
        print(f"{'ok  ' if got == want else 'FAIL'} {name}: {got} group(s), expected {want}")
    sys.exit(1 if bad else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["fit", "selftest"])
    ap.add_argument("outdir", nargs="?")
    ap.add_argument("--label", action="append", default=[])
    ap.add_argument("--max-groups", type=int, default=3)
    ap.add_argument("--subsamples", type=int, default=5)
    ap.add_argument("--sample", type=int, default=20000)
    ap.add_argument("--min-sd", type=float, default=0.1)
    ap.add_argument("--min-sd-check", type=float, default=0.05)
    ap.add_argument("--dip", type=float, default=0.1)
    ap.add_argument("--ari", type=float, default=0.8)
    ap.add_argument("--figure", default="")
    ap.add_argument("--jobs", type=int, default=1)
    a = ap.parse_args()
    if a.mode == "selftest":
        selftest(a)
    os.makedirs(a.outdir, exist_ok=True)

    data, one, joint = {}, [], []
    for spec in a.label:
        asm, refname, seq, kmer, refbed, want = spec.split(":")
        d = load(seq, kmer)
        d["score"] = np.log10(d["score"].clip(lower=1))
        y = label(d, read_ref(refbed, want))
        data[asm] = d
        for run, ix in d.groupby("run").indices.items():
            g, key = d.iloc[ix], (asm, refname, run)
            base = baseline_cols(g)
            copies = split(g["kmer_logmean"].to_numpy(dtype=float), a)
            for m in base + CANDIDATES + COMPARE["cpg_mi"] + REFERENCE:
                one.append(delayed(job_1d)(key, m, g[m].to_numpy(dtype=float), y[ix], copies, a))
            for name, cols in (("existing", base), ("kmer+flank", PAIR), ("existing+kmer+flank", base + PAIR),
                               ("existing+all", base + CANDIDATES)):
                joint.append(delayed(job_joint)(key, name, g[cols].to_numpy(dtype=float), y[ix], a))
    res = Parallel(n_jobs=a.jobs)(one)
    pd.DataFrame([r for r, _ in res]).to_csv(f"{a.outdir}/mixtures.tsv", sep="\t", index=False, float_format="%.4f")
    pd.DataFrame([c for _, cs in res for c in cs]).to_csv(f"{a.outdir}/mixtures_cut.tsv", sep="\t", index=False,
                                                          float_format="%.4f")
    print("single measures done", file=sys.stderr)
    pd.DataFrame([r for rows in Parallel(n_jobs=a.jobs)(joint) for r in rows]).to_csv(
        f"{a.outdir}/mixtures_joint.tsv", sep="\t", index=False, float_format="%.4f")
    if a.figure:
        figure(f"{a.outdir}/mixtures.svg", a.figure, data,
               {(r["asm"], r["run"], r["measure"]): r["groups"] for r, _ in res}, a)


if __name__ == "__main__":
    main()
