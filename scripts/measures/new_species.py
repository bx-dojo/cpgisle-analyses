#!/usr/bin/env python3
"""The copy number cut-offs and the detectors on four more vertebrates
(reports/new-species.md).

Usage:
  new_species.py reads GENOME.fa REGEX N LENGTH READS.fa TABLE.tsv RUN=ISLANDS.tsv...
  new_species.py islands OUT.tsv CUT,CUT MIN_UNIQUE LONG ASM=TABLE,UNIQUE,REF.bed,FAI...
  new_species.py summary ISLANDS.tsv SCORES.tsv COMPOSITION.tsv OUT.md
  new_species.py selftest

reads    ISLANDS: cpgisle TSV with `kmer_copies`. For every island on a
         sequence matching REGEX, N reads of LENGTH bases at evenly spaced
         positions (fewer when the island has fewer positions; a read with an
         N is left out), named by the island's row number in TABLE.
islands  UNIQUE: `uniq -c` of the reads that align to one place. An island is
         confirmed when it overlaps a region of REF (all samples united) by at
         least 1 bp, and measurable when at least MIN_UNIQUE of its reads align
         to one place. One row per assembly, run and subset (`all`,
         `measurable`, `long`: sequences of at least LONG bases): AUC of the
         copy number (below 0.5: confirmed islands have fewer copies), and per
         cut-off the share of confirmed islands among those kept (precision),
         the share of the confirmed islands kept (recall) and the MCC.
summary  Markdown tables.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np


def positions(start, end, n, length):
    """Up to n distinct evenly spaced read starts inside [start, end)."""
    last = end - length
    if last < start:
        return []
    return np.unique(np.linspace(start, last, n).round().astype(np.int64)).tolist()


def cmd_reads(fa, regex, n, length, reads, table, *pairs):
    rx, n, length = re.compile(regex), int(n), int(length)
    isl, count = {}, 0
    with open(table, "w") as t:
        t.write("id\trun\tchrom\tstart\tend\tkmer_copies\treads\n")
        for pair in pairs:
            run, path = pair.split("=", 1)
            with open(path) as f:
                for line in f:
                    if line.startswith("##"):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if line.startswith("#"):
                        c = p.index("kmer_copies")
                        continue
                    if rx.fullmatch(p[0]):
                        isl.setdefault(p[0], []).append((run, int(p[1]), int(p[2]), p[c]))
        with open(reads, "w") as out:
            for name, seq in fasta(fa):
                for run, s, e, k in isl.pop(name, []):
                    got = [r for r in (seq[i:i + length] for i in positions(s, e, n, length)) if "N" not in r]
                    out.write("".join(f">{count}\n{r}\n" for r in got))
                    t.write(f"{count}\t{run}\t{name}\t{s}\t{e}\t{k}\t{len(got)}\n")
                    count += 1
    if isl:
        sys.exit(f"islands on sequences not in {fa}: {sorted(isl)[:5]}")


def fasta(path):
    name, chunks = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.rstrip("\n").upper())
    if name is not None:
        yield name, "".join(chunks)


def cmd_islands(out, cuts, min_unique, long, *specs):
    import pandas as pd
    from sklearn.metrics import roc_auc_score
    from evaluate import apply_cut, label, read_ref
    cuts = [float(c) for c in cuts.split(",")]
    rows = []
    for spec in specs:
        asm, paths = spec.split("=", 1)
        table, unique, ref, fai = paths.split(",")
        d = pd.read_csv(table, sep="\t", na_values=["."])
        u = pd.read_csv(unique, sep=r"\s+", header=None, names=["n", "id"])
        d["unique"] = 0
        d.loc[u["id"], "unique"] = u["n"].to_numpy()  # ids are the row numbers
        if (d["id"] != d.index).any() or (d["unique"] > d["reads"]).any():
            sys.exit(f"{asm}: read counts do not fit the islands")
        size = pd.read_csv(fai, sep="\t", header=None, usecols=[0, 1], index_col=0)[1]
        d["real"] = label(d, read_ref(ref, "*"))
        d["measurable"] = (d["reads"] > 0) & (d["unique"] >= float(min_unique) * d["reads"])
        d["long"] = d["chrom"].map(size) >= int(long)
        for run, g in d.groupby("run", sort=False):
            for subset, s in (("all", g), ("measurable", g[g["measurable"]]), ("long", g[g["long"]])):
                y, k = s["real"].to_numpy(), s["kmer_copies"].to_numpy(dtype=float)
                ok = ~np.isnan(k)
                row = {"asm": asm, "run": run, "subset": subset, "islands": len(s), "confirmed": int(y.sum()),
                       "measurable": s["measurable"].mean(), "precision_unfiltered": y.mean(),
                       "auc": roc_auc_score(y[ok], k[ok])}
                for c in cuts:
                    # as the filter of cpgisle: an island without a copy number is not kept
                    r = apply_cut(-np.where(ok, k, np.inf), y, -c)
                    row.update({f"{m}_{c:g}": v for m, v in r.items()})
                rows.append(row)
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False, float_format="%.4f")


def md(head, rows):
    out = ["| " + " | ".join(head) + " |", "|---|" + "---:|" * (len(head) - 1)]
    return "\n".join(out + ["| " + " | ".join(map(str, r)) + " |" for r in rows]) + "\n"


def cmd_summary(islands, scores, comp, out):
    import pandas as pd
    d, s, c = (pd.read_csv(p, sep="\t") for p in (islands, scores, comp))
    cuts = [x.split("_")[1] for x in d.columns if x.startswith("kept_")]
    text = ["# Four more vertebrates: tables\n", "Written by `scripts/measures/new_species.py summary`.\n"]
    for sub, title in (("all", "every island"), ("measurable", "islands where at least half of the simulated reads align to one place"),
                       ("long", "islands on long sequences")):
        text.append(f"## Copy number: {title}\n")
        head = ["assembly and detector", "islands", "measurable", "AUC", "confirmed, no filter"]
        for k in cuts:
            head += [f"confirmed, ≤ {k}", f"confirmed islands kept, ≤ {k}"]
        text.append(md(head, [[f"{r.asm} {r.run}", f"{r.islands:,}".replace(",", " "), f"{r.measurable:.3f}", f"{r.auc:.3f}",
                               f"{r.precision_unfiltered:.3f}"]
                              + [f"{r[f'{m}_{k}']:.3f}" for k in cuts for m in ("precision", "recall")]
                              for _, r in d[d["subset"] == sub].iterrows()]))
    text.append("## Agreement with Bio-CAP (MCC per base)\n")
    s[["detector", "cut"]] = s["run"].str.split(":", expand=True)
    p = s.pivot_table(index=["asm", "set", "detector"], columns="cut", values="MCC", sort=False)
    text.append(md(["sample and detector", "no filter"] + [f"≤ {k}" for k in cuts],
                   [[" ".join(i)] + [f"{r[x]:.3f}" for x in ["all"] + cuts] for i, r in p.iterrows()]))
    text.append("## Composition of the Bio-CAP regions\n")
    text.append(md(list(c.columns), c.astype(str).values.tolist()))
    with open(out, "w") as f:
        f.write("\n".join(text))


def selftest():
    assert positions(0, 50, 10, 51) == []
    assert positions(5, 56, 10, 51) == [5]
    assert positions(0, 54, 10, 51) == [0, 1, 2, 3]
    p = positions(100, 1000, 10, 51)
    assert len(p) == 10 and p[0] == 100 and p[-1] == 949
    print("ok")


if __name__ == "__main__":
    cmds = {"reads": cmd_reads, "islands": cmd_islands, "summary": cmd_summary, "selftest": selftest}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        sys.exit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
