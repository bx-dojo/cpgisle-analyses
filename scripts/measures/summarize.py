#!/usr/bin/env python3
"""Markdown tables of the per-island measures (reports/island-measures.md).

Usage: summarize.py RESULTS_DIR OUT.md

Reads auc.tsv, gain.tsv, transfer.tsv, null.tsv, mask.tsv, fixed.tsv and
kmer_k.tsv (evaluate.py), mixtures.tsv, mixtures_joint.tsv and
mixtures_cut.tsv (mixtures.py), coverage.tsv (coverage.py)
and, if present, cost.tsv (cost.py). Standard library only.
"""

import csv
import os
import sys

NAMES = {
    "flank_cpg_lr": "flank CpG", "flank_cpg_lr_max": "flank CpG, richer side", "flank_oe_diff": "flank o/e",
    "ent2": "entropy 2", "ent3": "entropy 3", "ent4": "entropy 4", "dust_max": "DUST max", "dust_mean": "DUST mean",
    "kmer_med_log": "k-mer median", "kmer_logmean": "k-mer mean", "kfrac_10": "k-mers ≥ 10",
    "kcov_10_frac": "bases in k-mers ≥ 10", "cpg_cv": "CpG spacing", "cpg_gap_log": "largest CpG gap",
    "cmi": "CpG_MI", "soft_frac": "soft-masked",
    "log_length": "length", "gc_fraction": "GC", "cpg_fraction": "CpG density", "obs_exp": "o/e",
    "score": "score", "neglog_p": "p-value",
}
FAMILY = {"flank": "flank (3)", "complexity": "complexity (5)", "kmer": "k-mer (4)", "spacing": "spacing (2)",
          "sel2": "k-mer median + flank CpG", "sel3": "k-mer median + flank CpG + entropy 4",
          "all": "all 14", "all+cmi": "all 14 + CpG_MI", "all+soft_frac": "all 14 + soft-masked"}
MODEL = {"model:baseline": "existing columns", "model:+sel2": "existing + k-mer median + flank CpG",
         "model:+all": "existing + all 14"}
TRANSFER_ROWS = ["model:baseline", "model:+sel2", "model:+all", "kmer_med_log", "kfrac_10", "flank_cpg_lr",
                 "ent4", "cmi", "soft_frac"]
RUNS = ["cpgisle.ucsc", "cpgisle.ggf", "cpgisle.takai_jones", "cpgisle.cpgcluster", "cpgisle.hmm"]
RUN_NAME = {r: "`" + r.split(".", 1)[1].replace("_", "-") + "`" for r in RUNS}
ASMS = ["hg19", "mm9", "danRer7", "hg38"]
ASM_NAME = {"hg19": "hg19 Bio-CAP", "mm9": "mm9 Bio-CAP", "danRer7": "danRer7 Bio-CAP", "hg38": "hg38 atlas"}


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def f3(x):
    return "–" if x in ("", "nan", None) else f"{float(x):.3f}"


def sgn(x):
    if x in ("", "nan", None):
        return "–"
    v = float(x)
    s = f"{v:+.3f}"
    return s.replace("+0.000", "0.000").replace("-0.000", "0.000").replace("-", "−")


def table(head, rows, left=1):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(["---"] * left + ["---:"] * (len(head) - left)) + "|"]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out) + "\n"


JOINT = {"kmer_logmean": "k-mer mean alone", "kmer+flank": "k-mer mean + flank CpG", "existing": "existing columns",
         "existing+kmer+flank": "existing + k-mer mean + flank CpG", "existing+all": "existing + all 14"}


def mixtures(rd):
    mix, joint = read(f"{rd}/mixtures.tsv"), read(f"{rd}/mixtures_joint.tsv")
    cut, fixed = read(f"{rd}/mixtures_cut.tsv"), read(f"{rd}/fixed.tsv")
    f2 = lambda x: "–" if x in ("", "nan", None) else f"{float(x):.2f}"
    rng = lambda v: f"{min(v):.2f}–{max(v):.2f}" if v else "–"
    zf = lambda r: r["asm"] == "danRer7"
    best = lambda r: max(float(r["auc_group"]), 1 - float(r["auc_group"]))
    meas = [m for m in NAMES if any(r["measure"] == m for r in mix)]
    get = {(r["asm"], r["run"], r["measure"]): r for r in mix}
    md = ["## Groups without labels (Gaussian mixtures)\n",
          "### Condensed: number of groups per measure\n",
          "Over the assemblies and detectors (`cases`): how many show 1, 2 or 3 groups, how many show more than "
          "one with a minimum component SD of 0.05 instead of 0.1, and how well the two components of the "
          "2-component fit match the labels (AUC, in the better direction per case).\n"]
    rows = []
    for m in meas:
        g = [r for r in mix if r["measure"] == m]
        rows.append([NAMES[m], str(len(g))] + [str(sum(r["groups"] == k for r in g)) for k in "123"]
                    + [str(sum(r["groups_check"] != "1" for r in g)),
                       rng([best(r) for r in g if not zf(r)]), rng([best(r) for r in g if zf(r)])])
    md.append(table(["measure", "cases", "1 group", "2 groups", "3 groups", "> 1 group, SD 0.05",
                     "AUC human, mouse", "AUC zebrafish"], rows))
    md.append("### Number of groups per assembly and detector\n")
    for asm in ASMS:
        md.append(f"#### {ASM_NAME[asm]}\n")
        md.append(table(["measure"] + [RUN_NAME[x] for x in RUNS],
                        [[NAMES[m]] + [get[(asm, x, m)]["groups"] if (asm, x, m) in get else "–" for x in RUNS]
                         for m in meas]))
    md.append("### The two components of the k-mer median\n")
    md.append("Centres of the lower and the higher component (copies), the share of the islands in the higher "
              "one, and the fraction labelled non-methylated in each.\n")
    rows = []
    for asm in ASMS:
        for x in RUNS:
            r = get[(asm, x, "kmer_med_log")]
            rows.append([ASM_NAME[asm], RUN_NAME[x], r["groups"], f"{10 ** float(r['mean_low']):.1f}",
                         f"{10 ** float(r['mean_high']):.0f}", f2(r["share_high"]), f2(r["real_low"]), f2(r["real_high"])])
    md.append(table(["reference", "detector", "groups", "lower centre", "higher centre", "share higher",
                     "labelled, lower", "labelled, higher"], rows, left=2))
    md.append("### Cases in which a measure other than the k-mer measures splits\n")
    md.append("Centres in the measure's own units (length: bp), the share of the islands in the higher component, "
              "the share of repeated islands (the higher component of the k-mer mean) and the fraction labelled "
              "non-methylated in the lower and the higher component.\n")
    rows = []
    for r in mix:
        if r["groups"] == "1" or r["measure"] in ("kmer_med_log", "kmer_logmean", "kfrac_10", "kcov_10_frac", "soft_frac"):
            continue
        c = [float(r["mean_low"]), float(r["mean_high"])]
        c = [f"{10 ** v:.0f}" for v in c] if r["measure"] == "log_length" else [f"{v:.2f}" for v in c]
        rows.append([NAMES[r["measure"]], r["asm"], RUN_NAME[r["run"]], r["groups"]] + c
                    + [f2(r[k]) for k in ("share_high", "repeated_low", "repeated_high", "real_low", "real_high")])
    rows.sort(key=lambda r: list(NAMES.values()).index(r[0]))
    md.append(table(["measure", "assembly", "detector", "groups", "lower centre", "higher centre", "share higher",
                     "repeated, lower", "repeated, higher", "labelled, lower", "labelled, higher"], rows, left=3))
    md.append("### Measures fitted together\n")
    md.append("Two components with full covariances on several measures at once. `stable`: cases in which every "
              "pair of subsamples agrees with an adjusted Rand index of at least 0.8. AUC of the two components "
              "against the labels, in the better direction per case. `above k-mer`: cases with a higher AUC than "
              "the k-mer mean alone.\n")
    two = {(r["asm"], r["run"], r["features"]): r for r in joint if r["k"] == "2"}
    for (asm, x, m), r in get.items():
        if m == "kmer_logmean":
            two[(asm, x, m)] = {**r, "ari": r["ari2"]}
    rows = []
    for f, name in JOINT.items():
        g = [r for (a, x, n), r in two.items() if n == f]
        med = lambda v: f"{(sorted(v)[(len(v) - 1) // 2] + sorted(v)[len(v) // 2]) / 2:.2f}"
        up = "" if f == "kmer_logmean" else str(sum(best(r) > best(two[(r["asm"], r["run"], "kmer_logmean")]) for r in g))
        rows.append([name, f"{sum(float(r['ari']) >= 0.8 for r in g)} of {len(g)}", med([best(r) for r in g]),
                     rng([best(r) for r in g if not zf(r)]), rng([best(r) for r in g if zf(r)]), up])
    md.append(table(["measures", "stable", "AUC median", "AUC human, mouse", "AUC zebrafish", "above k-mer"], rows))
    rows = [[ASM_NAME[a], RUN_NAME[x]] + [f2(best(two[(a, x, f)])) for f in JOINT] for a in ASMS for x in RUNS]
    md.append(table(["reference", "detector"] + list(JOINT.values()), rows, left=2))
    md.append("### The k-mer median cut-off learned from each genome\n")
    md.append("Where the 2-component fit of the k-mer median changes from the lower to the higher component "
              "(copies; range over the subsamples), used as a cut-off, against fixed cut-offs: MCC of the islands "
              "kept against the labels.\n")
    fx = {(r["asm"], r["run"], float(r["cutoff"])): r for r in fixed}
    cuts, rows, wins = (2, 3, 5, 10), [], {}
    for asm in ASMS:
        for x in RUNS:
            r = next(r for r in cut if (r["asm"], r["run"], r["measure"]) == (asm, x, "kmer_med_log"))
            rows.append([ASM_NAME[asm], RUN_NAME[x], f"{float(r['cutoff']):.1f}",
                         f"{float(r['cutoff_min']):.1f}–{float(r['cutoff_max']):.1f}", f3(r["precision"]), f3(r["recall"]),
                         f3(r["mcc"])] + [f3(fx[(asm, x, c)]["mcc"]) for c in cuts])
            for c in cuts:
                w = wins.setdefault((c, zf(r)), [0, 0])
                w[0] += float(r["mcc"]) > float(fx[(asm, x, c)]["mcc"])
                w[1] += 1
    md.append(table(["reference", "detector", "learned", "range", "precision", "recall", "MCC"]
                    + [f"MCC ≤ {c}" for c in cuts], rows, left=2))
    md.append("Cases in which the learned cut-off has the higher MCC:\n")
    md.append(table(["against", "human, mouse", "zebrafish"],
                    [[f"≤ {c}"] + [f"{wins[(c, z)][0]} of {wins[(c, z)][1]}" for z in (False, True)] for c in cuts]))
    return md


def coverage(rd):
    v = {(r["run"], r["range"], r["what"]): float(r["value"]) for r in read(f"{rd}/coverage.tsv")}
    f2 = lambda x: f"{x:.2f}"
    names = {"0-5": "≤ 5", "5-100": "> 5 to 100", "100-10000": "> 100 to 10 000", "10000-inf": "> 10 000"}
    md = ["## Read coverage of the repeated islands (hg38)\n",
          "Read counts per CpG in samples of eight cell types of the Human Methylation Atlas "
          "(`scripts/measures/coverage.py`). Per range of the k-mer median, the fraction of the islands that are "
          "not measured in any sample, measured and methylated in all that measure them, or non-methylated in at "
          "least one; the last over the measured islands only; and the fraction labelled by the atlas regions.\n"]
    cols = ("not measured", "methylated", "non-methylated", "non-methylated of measured", "labelled")
    md.append(table(["detector", "copies", "islands"] + list(cols),
                    [[RUN_NAME[x], names[b], f"{int(v[(x, b, 'islands')]):,}".replace(",", " ")]
                     + [f2(v[(x, b, c)]) for c in cols] for x in RUNS for b in names], left=2))
    md.append("AUC of the k-mer median against the atlas labels and against the classes above:\n")
    cols = ("labels, all islands", "labels, measured islands", "classes, all islands", "classes, measured islands")
    md.append(table(["detector"] + list(cols),
                    [[RUN_NAME[x]] + [f3(v[(x, "all", f"AUC, {c}")]) for c in cols] for x in RUNS]))
    md.append("The samples:\n")
    cols = ("median reads per CpG", "CpGs measured", "islands measured", "methylation inside the atlas regions",
            "methylation outside them")
    md.append(table(["sample"] + list(cols),
                    [[s] + [f"{v[('sample', s, c)]:.0f}" if c.startswith("median") else f2(v[("sample", s, c)])
                            for c in cols] for s in sorted({k[1] for k in v if k[0] == "sample"})]))
    return md


def main(rd, out):
    auc, gain, trans = read(f"{rd}/auc.tsv"), read(f"{rd}/gain.tsv"), read(f"{rd}/transfer.tsv")
    null, mask = read(f"{rd}/null.tsv"), read(f"{rd}/mask.tsv")
    md = ["# Per-island quality measures: tables\n",
          "Generated by `scripts/measures/summarize.py` from the tables in this directory.\n"]

    md.append("## Islands, labels and the null model\n")
    md.append("Per assembly and detector: islands on the primary chromosomes, the fraction that overlaps a "
              "reference region (labelled non-methylated), and the calls on the shuffled assembly over those "
              "on the real one (windows of 10 kb and 100 kb), and the fraction of real islands outside every reference region.\n")
    rows = []
    for asm in ASMS:
        for run in RUNS:
            n = {int(r["window"]): r for r in null if r["asm"] == asm and r["run"] == run}
            a = next((r for r in auc if r["asm"] == asm and r["run"] == run), None)
            if not a or not n:
                continue
            g = lambda w, k: n[w][k] if w in n else None
            rows.append([ASM_NAME[asm], RUN_NAME[run], f"{int(a['islands']):,}".replace(",", " "), f3(a["real"]),
                         f3(g(10000, "null_over_real")), f3(g(100000, "null_over_real")),
                         f3(g(10000, "null_over_real_bp")), f3(g(100000, "null_over_real_bp")),
                         f3(g(10000, "outside_ref"))])
    md.append(table(["reference", "detector", "islands", "labelled", "null 10 kb", "null 100 kb",
                     "null bp 10 kb", "null bp 100 kb", "outside"], rows, left=2))

    meas = [m for m in NAMES if any(r["measure"] == m for r in auc)]
    md.append("## Condensed: ranges over detectors\n")
    md.append("Per measure, the lowest and highest value over the five detectors: AUC alone and the gain of "
              "the logistic regression, in human and mouse (hg19, mm9, hg38) and in zebrafish (danRer7). An "
              "AUC range that crosses 0.5 means the direction changes between detectors or organisms.\n")

    def rng(vals):
        v = [float(x) for x in vals if x not in ("", "nan")]
        f2 = lambda x: ("0.00" if f"{x:.2f}" == "-0.00" else f"{x:.2f}").replace("-", "−")
        return "–" if not v else f"{f2(min(v))}–{f2(max(v))}"

    rows = []
    hm, zf = ("hg19", "mm9", "hg38"), ("danRer7",)
    for m in meas:
        if m in ("log_length", "gc_fraction", "cpg_fraction", "obs_exp", "score", "neglog_p"):
            continue
        aa = lambda asms: [r["auc"] for r in auc if r["measure"] == m and r["asm"] in asms]
        gg = lambda asms: [r["gain"] for r in gain if r["features"] == f"+{m}" and r["model"] == "logit"
                           and r["asm"] in asms]
        rows.append([NAMES[m], rng(aa(hm)), rng(aa(zf)), rng(gg(hm)), rng(gg(zf))])
    for f in FAMILY:
        gg = lambda asms: [r["gain"] for r in gain if r["features"] == f"+{f}" and r["model"] == "logit"
                           and r["asm"] in asms]
        rows.append([FAMILY[f], "", "", rng(gg(hm)), rng(gg(zf))])
    for f in ("all", "all+soft_frac"):
        gg = lambda asms: [r["gain"] for r in gain if r["features"] == f"+{f}" and r["model"] == "hgb"
                           and r["asm"] in asms]
        rows.append([FAMILY[f] + ", trees", "", "", rng(gg(hm)), rng(gg(zf))])
    base = lambda asms, kind: [r["cv_auc"] for r in gain if r["features"] == "baseline" and r["model"] == kind
                               and r["asm"] in asms]
    rows.append(["existing columns (cross-validated AUC)", rng(base(hm, "logit")), rng(base(zf, "logit")), "", ""])
    rows.append(["existing columns, trees (cross-validated AUC)", rng(base(hm, "hgb")), rng(base(zf, "hgb")), "", ""])
    md.append(table(["measure", "AUC human, mouse", "AUC zebrafish", "gain human, mouse", "gain zebrafish"], rows))

    md.append("Change of the cross-validated AUC (logistic regression) when measures are added to the existing columns "
              "and the k-mer median, lowest and highest over the five detectors:\n")
    cv = {(r["asm"], r["run"], r["features"]): float(r["cv_auc"]) for r in gain if r["model"] == "logit"}
    more = lambda f, asms: rng([cv[(a, x, f"+{f}")] - cv[(a, x, "+kmer_med_log")] for a in asms for x in RUNS])
    md.append(table(["measures", "human, mouse", "zebrafish"],
                    [[FAMILY[f], more(f, hm), more(f, zf)] for f in ("sel2", "sel3", "all")]))

    md.append("## AUC of each measure alone\n")
    md.append("Probability that a labelled island has a higher value than an unlabelled one (below 0.5: "
              "lower values mark the labelled islands). Islands without a value are left out.\n")
    for run in RUNS:
        md.append(f"### {RUN_NAME[run]}\n")
        rows = []
        for m in meas:
            v = {r["asm"]: r["auc"] for r in auc if r["run"] == run and r["measure"] == m}
            if not any(v.get(a, "") not in ("", "nan") for a in ASMS):
                continue
            rows.append([NAMES[m]] + [f3(v.get(a)) for a in ASMS])
        md.append(table(["measure"] + [ASM_NAME[a] for a in ASMS], rows))

    md.append("## Gain over the existing columns\n")
    md.append("Cross-validated AUC (5 folds by chromosome, out-of-fold predictions pooled) of a logistic "
              "regression on the existing columns (first row) and its change when measures are added; "
              "the last rows use gradient-boosted trees instead.\n")
    order = (["baseline"] + [f"+{m}" for m in NAMES if m in meas and m not in
                              ("log_length", "gc_fraction", "cpg_fraction", "obs_exp", "score", "neglog_p")]
             + [f"+{f}" for f in FAMILY])
    for run in RUNS:
        md.append(f"### {RUN_NAME[run]}\n")
        rows = []
        for kind in ("logit", "hgb"):
            for feat in order:
                v = {r["asm"]: r for r in gain if r["run"] == run and r["model"] == kind and r["features"] == feat}
                if not v:
                    continue
                lab = ("existing columns" if feat == "baseline" else
                       "+ " + (FAMILY.get(feat[1:]) or NAMES.get(feat[1:], feat[1:])))
                if kind == "hgb":
                    lab += " (trees)"
                cells = [("–" if a not in v else f3(v[a]["cv_auc"]) if feat == "baseline" else sgn(v[a]["gain"]))
                         for a in ASMS]
                rows.append([lab] + cells)
        md.append(table(["features"] + [ASM_NAME[a] for a in ASMS], rows))

    md.append("## Transfer of a cut-off between organisms\n")
    md.append("The cut-off that maximizes the MCC on one Bio-CAP assembly (`chosen on`), applied to each "
              "(columns; the diagonal is the assembly itself). Models: a logistic regression fitted on the "
              "assembly it is chosen on. `unfiltered`: no cut-off.\n")
    tas = [a for a in ASMS if any(r["to"] == a for r in trans)]
    for what in ("precision", "recall"):
        md.append(f"### {what.capitalize()} of the islands kept\n")
        for run in RUNS:
            md.append(f"#### {RUN_NAME[run]}\n")
            rows = []
            if what == "precision":
                unf = {r["to"]: r["precision_unfiltered"] for r in trans if r["run"] == run}
                rows.append(["unfiltered", ""] + [f3(unf.get(a)) for a in tas])
            for m in TRANSFER_ROWS:
                for src in tas:
                    v = {r["to"]: r for r in trans if r["run"] == run and r["measure"] == m and r["from"] == src}
                    if v:
                        rows.append([MODEL.get(m) or NAMES.get(m, m), src] + [f3(v[a][what]) for a in tas])
            md.append(table(["cut-off from", "chosen on"] + tas, rows, left=2))
    md.append("### Condensed: from human to zebrafish\n")
    md.append("Cut-offs chosen on hg19, applied to danRer7: precision and recall of the islands kept per "
              "detector. `own`: the k-mer median with danRer7's own best cut-off.\n")
    for what in ("precision", "recall"):
        rows = []
        if what == "precision":
            unf = {r["run"]: r["precision_unfiltered"] for r in trans if r["to"] == "danRer7"}
            rows.append(["unfiltered"] + [f3(unf.get(run)) for run in RUNS])
        for m in ("model:baseline", "model:+sel2", "model:+all", "kmer_med_log", "soft_frac"):
            v = {r["run"]: r[what] for r in trans if r["measure"] == m and r["from"] == "hg19" and r["to"] == "danRer7"}
            rows.append([MODEL.get(m) or NAMES[m]] + [f3(v.get(run)) for run in RUNS])
        v = {r["run"]: r[what] for r in trans if r["measure"] == "kmer_med_log" and r["from"] == "danRer7"
             and r["to"] == "danRer7"}
        rows.append(["k-mer median, own"] + [f3(v.get(run)) for run in RUNS])
        md.append(f"{what.capitalize()}:\n")
        md.append(table(["cut-off from hg19"] + [RUN_NAME[r] for r in RUNS], rows))

    md.append("### Cut-offs\n")
    md.append("The cut-off of each measure chosen on each Bio-CAP assembly, in the measure's own units: the "
              "median copy number of the island's 16-mers (islands kept at or below it) and log2 of the "
              "island's CpG density over its flanks' (kept at or above it unless marked ≤).\n")
    rows = []
    for m in ("kmer_med_log", "flank_cpg_lr"):
        for src in tas:
            cells = []
            for run in RUNS:
                r = next((r for r in trans if r["run"] == run and r["measure"] == m and r["from"] == src
                          and r["to"] == src), None)
                if r is None:
                    cells.append("–")
                    continue
                c = float(r["cutoff"])
                v = f"{10 ** c:.3g}" if m == "kmer_med_log" else f"{c:.2f}"
                if (m == "kmer_med_log") != (r["keep"] == "low"):
                    v = ("≥ " if r["keep"] == "high" else "≤ ") + v
                cells.append(v)
            rows.append([NAMES[m], src] + cells)
    md.append(table(["measure", "chosen on"] + [RUN_NAME[r] for r in RUNS], rows, left=2))

    if os.path.exists(f"{rd}/fixed.tsv"):
        fx = read(f"{rd}/fixed.tsv")
        cuts = sorted({float(r["cutoff"]) for r in fx})
        md.append("## Fixed cut-offs of the k-mer median\n")
        md.append("Islands kept when the median genome-wide copy number of their 16-mers is at most the "
                  "cut-off, the same cut-off in every organism. `none`: no cut-off.\n")
        for what in ("kept", "precision", "recall"):
            md.append(f"### {'Fraction of islands kept' if what == 'kept' else what.capitalize() + ' of the islands kept'}\n")
            rows = []
            for run in RUNS:
                if what == "precision":
                    unf = {r["asm"]: r["precision_unfiltered"] for r in fx if r["run"] == run}
                    rows.append([RUN_NAME[run], "none"] + [f3(unf.get(a)) for a in ASMS])
                for c in cuts:
                    v = {r["asm"]: r[what] for r in fx if r["run"] == run and float(r["cutoff"]) == c}
                    rows.append([RUN_NAME[run], f"≤ {c:g}"] + [f3(v.get(a)) for a in ASMS])
            md.append(table(["detector", "cut-off"] + [ASM_NAME[a] for a in ASMS], rows, left=2))
    if os.path.exists(f"{rd}/kmer_k.tsv"):
        kk = read(f"{rd}/kmer_k.tsv")
        ks = sorted({int(r["k"]) for r in kk})
        md.append("## Choice of k\n")
        md.append("AUC of the k-mer median alone and its gain over the existing columns, for each k.\n")
        rows = []
        for asm in [a for a in ASMS if any(r["asm"] == a for r in kk)]:
            for run in RUNS:
                v = {(int(r["k"]), r["measure"]): r["auc"] for r in kk if r["asm"] == asm and r["run"] == run}
                rows.append([ASM_NAME[asm], RUN_NAME[run]] + [f3(v.get((k, "kmer_med_log"))) for k in ks]
                            + [sgn(v.get((k, "gain:+kmer_med_log"))) for k in ks])
        md.append(table(["reference", "detector"] + [f"AUC k = {k}" for k in ks] + [f"gain k = {k}" for k in ks],
                        rows, left=2))

    if os.path.exists(f"{rd}/mixtures.tsv"):
        md += mixtures(rd)
    if os.path.exists(f"{rd}/coverage.tsv"):
        md += coverage(rd)

    md.append("## k-mer copy number against soft-masking\n")
    md.append("Island bases covered by a k-mer (k = 16) of genome-wide count ≥ T, against the bases "
              "soft-masked in the UCSC FASTA: fraction covered, fraction soft-masked, precision and recall "
              "per base, and the Spearman correlation of the two fractions per island.\n")
    rows = []
    for r in mask:
        rows.append([r["asm"], RUN_NAME.get(r["run"], r["run"]), r["T"], f3(r["kmer_bp_frac"]), f3(r["soft_bp_frac"]),
                     f3(r["base_precision"]), f3(r["base_recall"]), f3(r["spearman"])])
    md.append(table(["assembly", "detector", "T", "k-mer bp", "soft bp", "precision", "recall", "Spearman"], rows,
                    left=2))
    md.append("### Condensed: ranges over detectors\n")
    md.append("Per assembly and T, the lowest and highest value over the five detectors: per-base precision "
              "and recall of the k-mer cover against soft-masking, and the AUC of the covered fraction for "
              "islands at least half soft-masked.\n")
    rows = []
    for asm in [a for a in ("hg38", "mm39", "danRer11") if any(r["asm"] == a for r in mask)]:
        for t in sorted({int(r["T"]) for r in mask}):
            g = [r for r in mask if r["asm"] == asm and int(r["T"]) == t]
            rows.append([asm, str(t), rng([r["base_precision"] for r in g]), rng([r["base_recall"] for r in g]),
                         rng([r["auc_half_masked"] for r in g])])
    md.append(table(["assembly", "T", "precision", "recall", "AUC half masked"], rows, left=2))

    if os.path.exists(f"{rd}/cost.tsv"):
        md.append("## Cost on hg38\n")
        cost = read(f"{rd}/cost.tsv")
        md.append(table(list(cost[0].keys()), [list(r.values()) for r in cost]))

    with open(out, "w") as f:
        f.write("\n".join(md))


if __name__ == "__main__":
    main(*sys.argv[1:])
