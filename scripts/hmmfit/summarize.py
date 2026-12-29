#!/usr/bin/env python3
"""Tables and verdicts of the fitted HMMs (reports/hmm-fit.md).

Usage: summarize.py OUTDIR TRANSFER.tsv HMA.tsv CHECK.tsv ASM=SPECIES...

Reads OUTDIR/{asm}/scores.tsv (scripts/refsets/score.py: one row per set and
run), the parameter files and fold tables under work/hmmfit, TRANSFER.tsv (the
hg19 models on hg38), HMA.tsv (the untrained runs on hg38) and CHECK.tsv
(scripts/hmmfit/shuffle_check.py). Writes OUTDIR/questions.tsv
(one row per question and assembly, with the verdict), OUTDIR/parameters.tsv
(what each fit learnt) and OUTDIR/summary.md (the tables the report cites).

The criteria, fixed before the run:
  Q1  the out-of-fold species fit reaches the best untrained run on the same
      reference, in at least 5 of 7 assemblies (an equal value counts);
  Q2  the leave-one-species-out model beats the built-in parameters of
      `cpgisle.hmm`, in at least 5 of 7 (an equal value does not count);
  Q3  the testes fit, scored against liver, is at most 0.02 MCC below the
      liver fit scored against liver, in at least 5 of 7.

Standard library only (tomllib, Python 3.11+).
"""

import sys
import tomllib
from pathlib import Path

NEEDED = 5
Q3_TOLERANCE = 0.02
FITS = {"fit.all": "species fit", "fit.testes": "testes fit", "fit.liver": "liver fit",
        "fit.shuffled": "shuffled labels", "fit.common_loso": "common model",
        "fit.common_loso_pooled": "common model, pooled"}


def read_scores(path):
    rows = {}
    with open(path) as f:
        head = next(f).rstrip("\n").split("\t")
        for line in f:
            v = dict(zip(head, line.rstrip("\n").split("\t")))
            rows[(v["set"], v["run"])] = v
    return rows


def mcc(rows, st, run):
    r = rows.get((st, run))
    return None if r is None else float(r["MCC"])


def fmt(x, nd=3):
    return "" if x is None else f"{x:+.{nd}f}" if isinstance(x, str) else f"{x:.{nd}f}"


def signed(x, nd=3):
    return "" if x is None else f"{x:+.{nd}f}".replace("-", "\u2212")


def best_untrained(rows, st, fitted):
    cand = [(mcc(rows, st, run), run) for (s, run) in rows if s == st and run not in fitted]
    cand = [(m, r) for m, r in cand if m is not None]
    return max(cand) if cand else (None, "")


def table(rows, align=None):
    head, body = rows[0], rows[1:]
    align = align or ["---"] * len(head)
    out = ["| " + " | ".join(head) + " |", "|" + "|".join(align) + "|"]
    out += ["| " + " | ".join("" if c is None else str(c) for c in r) + " |" for r in body]
    return "\n".join(out) + "\n"


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    outdir = Path(sys.argv[1])
    transfer = read_scores(sys.argv[2])
    hma = read_scores(sys.argv[3])
    check = {r["asm"]: r for r in (dict(zip(h, l.rstrip("\n").split("\t")))
                                   for h, l in [(None, None)] if False)}
    with open(sys.argv[4]) as f:
        head = next(f).rstrip("\n").split("\t")
        check = {v["asm"]: v for v in (dict(zip(head, l.rstrip("\n").split("\t"))) for l in f)}
    pairs = [a.split("=", 1) for a in sys.argv[5:]]
    asms = [a for a, _ in pairs]
    species = dict(pairs)

    scores = {a: read_scores(outdir / a / "scores.tsv") for a in asms}
    sets = {a: sorted({s for s, _ in scores[a]}) for a in asms}
    liver = {a: next(s for s in sets[a] if s.endswith("_liver")) for a in asms}
    testes = {a: next(s for s in sets[a] if s.endswith("_testes")) for a in asms}
    third = {a: [s for s in sets[a] if s not in (liver[a], testes[a], "united")] for a in asms}
    fitted = set(FITS) | {r for a in asms for _, r in scores[a] if r.startswith("fit.")}

    q = []  # question rows
    # Q1: the species fit against the best untrained run, on the united set.
    for a in asms:
        own = mcc(scores[a], "united", "fit.all")
        best, run = best_untrained(scores[a], "united", fitted)
        q.append(dict(question="Q1", asm=a, species=species[a], set="united",
                      fitted=own, reference=best, reference_run=run,
                      difference=None if own is None or best is None else own - best,
                      met=own is not None and best is not None and own >= best))
    # Q2: the leave-one-species-out model against the built-in parameters.
    for a in asms:
        own = mcc(scores[a], "united", "fit.common_loso")
        base = mcc(scores[a], "united", "cpgisle.hmm")
        q.append(dict(question="Q2", asm=a, species=species[a], set="united",
                      fitted=own, reference=base, reference_run="cpgisle.hmm",
                      difference=None if own is None or base is None else own - base,
                      met=own is not None and base is not None and own > base))
    # Q3: the testes fit against the liver fit, both scored against liver.
    for a in asms:
        own = mcc(scores[a], liver[a], "fit.testes")
        base = mcc(scores[a], liver[a], "fit.liver")
        q.append(dict(question="Q3", asm=a, species=species[a], set=liver[a],
                      fitted=own, reference=base, reference_run="fit.liver",
                      difference=None if own is None or base is None else own - base,
                      met=own is not None and base is not None and own >= base - Q3_TOLERANCE))
    with open(outdir / "questions.tsv", "w") as o:
        cols = ["question", "asm", "species", "set", "fitted", "reference", "reference_run",
                "difference", "met"]
        o.write("\t".join(cols) + "\n")
        for r in q:
            o.write("\t".join("" if r[c] is None else
                              f"{r[c]:.4f}" if isinstance(r[c], float) else
                              ("yes" if r[c] else "no") if c == "met" else str(r[c])
                              for c in cols) + "\n")
    met = {k: sum(1 for r in q if r["question"] == k and r["met"]) for k in ("Q1", "Q2", "Q3")}

    # What each fit learnt: the two mean lengths and the CpG emissions.
    par = []
    for name, path in ([(species[a], f"work/hmmfit/{a}/all/genome.toml") for a in asms]
                       + [(f"common, without {species[a]}", f"work/hmmfit/common/loso_{a}.toml")
                          for a in asms]):
        if not Path(path).exists():
            continue
        p = tomllib.loads(Path(path).read_text())
        par.append(dict(fit=name, file=path,
                        island_length=p["transitions"]["island_length"],
                        background_length=p["transitions"]["background_length"],
                        island_CpG=p["island"]["C"][2], background_CpG=p["background"]["C"][2],
                        island_GC=sum(p["island"][b][1] + p["island"][b][2] for b in "ACGT") / 4,
                        background_GC=sum(p["background"][b][1] + p["background"][b][2]
                                          for b in "ACGT") / 4))
    with open(outdir / "parameters.tsv", "w") as o:
        cols = ["fit", "island_length", "background_length", "island_CpG", "background_CpG",
                "island_GC", "background_GC", "file"]
        o.write("\t".join(cols) + "\n")
        for r in par:
            o.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c])
                              for c in cols) + "\n")

    # The report's tables.
    md = ["<!-- made by scripts/hmmfit/summarize.py; do not edit -->",
          "# Fitted HMMs against the untrained runs\n"]

    md.append("## Q1: the species fit against the best untrained run\n")
    md.append("Per-base MCC over the universe, against the species' samples united.\n")
    rows = [["species", "assembly", "species fit", "best untrained run", "its MCC", "difference", "reaches it"]]
    for r in (x for x in q if x["question"] == "Q1"):
        rows.append([r["species"], f"`{r['asm']}`", fmt(r["fitted"]), f"`{r['reference_run']}`",
                     fmt(r["reference"]), signed(r["difference"]), "yes" if r["met"] else "**no**"])
    md.append(table(rows, ["---", "---", "---:", "---", "---:", "---:", "---"]))
    md.append(f"\nReached in **{met['Q1']} of {len(asms)}** assemblies; "
              f"{NEEDED} of {len(asms)} were needed: "
              f"**{'passed' if met['Q1'] >= NEEDED else 'failed'}**.\n")

    md.append("\n## Q2: the common model against the built-in parameters\n")
    md.append("Leave-one-species-out: the species itself contributes nothing to the model.\n")
    rows = [["species", "assembly", "common model", "`cpgisle.hmm`", "difference", "beats it",
             "pooled instead of averaged"]]
    for r in (x for x in q if x["question"] == "Q2"):
        a = r["asm"]
        rows.append([r["species"], f"`{a}`", fmt(r["fitted"]), fmt(r["reference"]),
                     signed(r["difference"]), "yes" if r["met"] else "**no**",
                     fmt(mcc(scores[a], "united", "fit.common_loso_pooled"))])
    md.append(table(rows, ["---", "---", "---:", "---:", "---:", "---", "---:"]))
    md.append(f"\nBeaten in **{met['Q2']} of {len(asms)}** assemblies; "
              f"{NEEDED} of {len(asms)} were needed: "
              f"**{'passed' if met['Q2'] >= NEEDED else 'failed'}**.\n")

    md.append("\n## Q3: tissue transfer\n")
    md.append("Both models out-of-fold, scored against the liver sample; the third sample, "
              "where the species has one, is descriptive.\n")
    rows = [["species", "sample scored", "testes fit", "liver fit", "difference", "within 0.02",
             "third sample", "testes fit", "liver fit"]]
    for r in (x for x in q if x["question"] == "Q3"):
        a = r["asm"]
        t = third[a][0] if third[a] else None
        rows.append([r["species"], f"`{r['set']}`", fmt(r["fitted"]), fmt(r["reference"]),
                     signed(r["difference"]), "yes" if r["met"] else "**no**",
                     f"`{t}`" if t else "",
                     fmt(mcc(scores[a], t, "fit.testes")) if t else "",
                     fmt(mcc(scores[a], t, "fit.liver")) if t else ""])
    md.append(table(rows, ["---", "---", "---:", "---:", "---:", "---", "---", "---:", "---:"]))
    md.append(f"\nWithin 0.02 in **{met['Q3']} of {len(asms)}** assemblies; "
              f"{NEEDED} of {len(asms)} were needed: "
              f"**{'passed' if met['Q3'] >= NEEDED else 'failed'}**.\n")

    md.append("\n## Controls\n")
    rows = [["species", "species fit", "shuffled labels", "`cpgisle.hmm`", "model of another species"]]
    for a in asms:
        wrong = [r for _, r in scores[a] if r.startswith("fit.wrong_")]
        rows.append([species[a], fmt(mcc(scores[a], "united", "fit.all")),
                     fmt(mcc(scores[a], "united", "fit.shuffled")),
                     fmt(mcc(scores[a], "united", "cpgisle.hmm")),
                     f"{fmt(mcc(scores[a], 'united', wrong[0]))} (`{wrong[0].split('_', 1)[1]}`)"
                     if wrong else ""])
    md.append(table(rows, ["---", "---:", "---:", "---:", "---:"]))

    md.append("\n## Human transfer to hg38\n")
    md.append("The whole-genome hg19 models run on hg38, against the Methylation Atlas; "
              "untrained rows from `results/refsets/hg38/hma.tsv`.\n")
    tsets = [s for s in ("all", "any", "Liver-Hep") if any(s == x for x, _ in transfer)]
    truns = sorted({r for _, r in transfer})
    rows = [["set"] + [f"`{r}`" for r in truns] + ["best untrained run", "its MCC"]]
    for st in tsets:
        best, run = best_untrained(hma, st, set())
        rows.append([f"`{st}`"] + [fmt(mcc(transfer, st, r)) for r in truns]
                    + [f"`{run}`", fmt(best)])
    md.append(table(rows, ["---"] + ["---:"] * len(truns) + ["---", "---:"]))

    md.append("\n## What the models predict\n")
    md.append("How much of the scored sequence each run calls an island. The labels are "
              "broad peaks, so a model fitted on them marks broad regions.\n")
    rows = [["species", "scored Mb", "species fit: islands", "Mb", "share",
             "`cpgisle.hmm` share", "shuffled labels: islands", "share"]]
    for a in asms:
        r = scores[a][("united", "fit.all")]
        uni = sum(int(r[k]) for k in ("TP", "FP", "FN", "TN"))
        sh = scores[a][("united", "fit.shuffled")]
        hm = scores[a][("united", "cpgisle.hmm")]
        rows.append([species[a], f"{uni / 1e6:.0f}", f"{int(r['islands']):,}".replace(",", " "),
                     f"{int(r['bp']) / 1e6:.0f}", f"{int(r['bp']) / uni:.3f}",
                     f"{int(hm['bp']) / uni:.3f}",
                     f"{int(sh['islands']):,}".replace(",", " "),
                     f"{int(sh['bp']) / uni:.3f}"])
    md.append(table(rows, ["---"] + ["---:"] * 7))

    md.append("\n## Why the shuffled control is not near zero\n")
    md.append("The control moves the regions only within their own sequence, so it keeps "
              "which sequences carry labels. CpG per C of the assembly, and of the same "
              "sequences weighted by the regions each carries.\n")
    rows = [["species", "sequences with labels", "correlation of regions per Mb with CpG per C",
             "assembly", "weighted by regions", "weighted by labelled bases",
             "shuffled labels, MCC"]]
    for a in asms:
        c = check.get(a, {})
        d3 = lambda k: f"{float(c[k]):.3f}" if c.get(k) else ""
        rows.append([species[a], f"{int(c['sequences']):,}".replace(",", " ")
                     if c.get("sequences") else "", d3("correlation"),
                     d3("assembly_cpg_per_c"), d3("by_region_count"),
                     d3("by_labelled_bp"),
                     fmt(mcc(scores[a], "united", "fit.shuffled"))])
    md.append(table(rows, ["---"] + ["---:"] * 6))

    md.append("\n## The folds\n")
    md.append("Sequences and labelled bases per fold, from `work/hmmfit/{asm}/folds.tsv`.\n")
    rows = [["species", "sequences", "folds", "sequences per fold", "labelled Mb per fold"]]
    for a in asms:
        lines = [l for l in Path(f"work/hmmfit/{a}/folds.tsv").read_text().splitlines()
                 if l.startswith("# ") and l[2].isdigit() and l.count("\t") == 3]
        n = [int(l.split("\t")[1]) for l in lines]
        bp = [int(l.split("\t")[3]) for l in lines]
        g = lambda x: f"{x:,}".replace(",", " ")
        rows.append([species[a], g(sum(n)), len(lines),
                     f"{g(min(n))} to {g(max(n))}" if min(n) != max(n) else g(min(n)),
                     f"{min(bp) / 1e6:.1f}\u2013{max(bp) / 1e6:.1f}"])
    md.append(table(rows, ["---"] + ["---:"] * 4))

    md.append("\n## What each fit learnt\n")
    md.append("From the parameter files: the mean length of each state, the probability of "
              "a G after a C (the CpG step) and the mean GC of the emissions. Full table: "
              "`results/hmm_fit/parameters.tsv`.\n")
    rows = [["fit", "island length", "background length", "island CpG step",
             "background CpG step", "island GC", "background GC"]]
    for r in par:
        rows.append([r["fit"], f"{r['island_length']:.0f}", f"{r['background_length']:.0f}",
                     f"{r['island_CpG']:.3f}", f"{r['background_CpG']:.3f}",
                     f"{r['island_GC']:.3f}", f"{r['background_GC']:.3f}"])
    md.append(table(rows, ["---"] + ["---:"] * 6))

    md.append("\n## Every row\n")
    md.append("Per-base MCC of every fitted model and every untrained run, against the "
              "united set of each assembly.\n")
    runs = ["fit.all", "fit.testes", "fit.liver", "fit.common_loso", "fit.common_loso_pooled",
            "fit.shuffled"]
    rows = [["run"] + [species[a] for a in asms]]
    for r in runs + sorted({x for a in asms for _, x in scores[a] if not x.startswith("fit.")}):
        rows.append([f"`{r}`"] + [fmt(mcc(scores[a], "united", r)) for a in asms])
    md.append(table(rows, ["---"] + ["---:"] * len(asms)))

    (outdir / "summary.md").write_text("\n".join(md))


if __name__ == "__main__":
    main()
