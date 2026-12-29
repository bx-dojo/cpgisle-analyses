#!/usr/bin/env python3
"""Why the shuffled control is not near zero (reports/hmm-fit.md).

Usage: shuffle_check.py OUT.tsv ASM=SPECIES=STATS.tsv=LABELS.bed...

The control keeps the number and the sizes of the regions on every sequence
and only moves them within it, so it also keeps how the labels are spread
over the sequences. Where the labelled regions sit on CpG-rich sequences,
a random sample with the same per-sequence counts is CpG-richer than the
assembly, and a model fitted on it still separates CpG-rich sequence from
the rest.

STATS.tsv: `cpgisle stats` of the scored sequences (columns `#chrom`, `acgt`,
`c`, `cpg`). LABELS.bed: the label regions (scripts/hmmfit/labels.py).

Per assembly: the correlation between regions per Mb and CpG per C over the
sequences, CpG per C in the assembly, the same weighted by the regions of
each sequence (what the shuffled labels sample), and the same weighted by
their labelled bases. Sequences are weighted by regions, not by length, so
only sequences that carry labels count.

Standard library only.
"""

import csv
import sys


def pearson(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx, my = sum(xs) / n, sum(ys) / n
    sx = sum((a - mx) ** 2 for a in xs) ** 0.5
    sy = sum((b - my) ** 2 for b in ys) ** 0.5
    if sx == 0 or sy == 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(xs, ys)) / (sx * sy)


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out_path, specs = sys.argv[1], sys.argv[2:]
    rows = []
    for spec in specs:
        asm, species, stats_path, labels_path = spec.split("=", 3)
        stats = {}
        with open(stats_path) as f:
            reader = csv.DictReader((l for l in f if not l.startswith("##")), delimiter="\t")
            for r in reader:
                stats[r["#chrom"]] = (int(r["acgt"]), int(r["c"]), int(r["cpg"]))
        n_reg, bp_reg = {}, {}
        with open(labels_path) as f:
            for line in f:
                c, s, e = line.split("\t")[:3]
                n_reg[c] = n_reg.get(c, 0) + 1
                bp_reg[c] = bp_reg.get(c, 0) + int(e) - int(s)
        have = [c for c in n_reg if c in stats and stats[c][1] > 0]
        xs = [n_reg[c] / stats[c][0] * 1e6 for c in have]
        ys = [stats[c][2] / stats[c][1] for c in have]
        tot_c = sum(stats[c][1] for c in stats)
        tot_cpg = sum(stats[c][2] for c in stats)
        rows.append(dict(
            asm=asm, species=species, sequences=len(have),
            correlation=pearson(xs, ys),
            assembly_cpg_per_c=tot_cpg / tot_c if tot_c else None,
            by_region_count=sum(n_reg[c] * ys[i] for i, c in enumerate(have)) / sum(n_reg[c] for c in have),
            by_labelled_bp=sum(bp_reg[c] * ys[i] for i, c in enumerate(have)) / sum(bp_reg[c] for c in have),
        ))
    cols = ["asm", "species", "sequences", "correlation", "assembly_cpg_per_c",
            "by_region_count", "by_labelled_bp"]
    with open(out_path, "w") as o:
        o.write("\t".join(cols) + "\n")
        for r in rows:
            o.write("\t".join("" if r[c] is None else
                              f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c])
                              for c in cols) + "\n")


if __name__ == "__main__":
    main()
