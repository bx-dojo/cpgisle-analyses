#!/usr/bin/env python3
"""Deal the universe sequences of an assembly into folds (reports/hmm-fit.md).

Usage: folds.py UNIVERSE.bed LABELS.bed FOLDS OUT.tsv OUTDIR

UNIVERSE.bed: the bases scored (scripts/refsets/acgt_bed.py). LABELS.bed:
`chrom start end set` (scripts/refsets/prepare.py); every set counts, since
the folds have to be balanced for all label sets of the assembly at once.

The sequences are sorted by labelled bases, largest first (ties: by universe
bases, then by name), and each is dealt to the fold with the fewest labelled
bases so far, so that the folds hold similar amounts of label. Dealing them
round-robin instead leaves one fold up to 1.77 times the smallest (anoCar2);
this way the largest ratio over the seven assemblies is 1.07 (mm9).

Writes OUT.tsv (contig, fold, universe_bp, label_bp; the comment lines before
it hold the totals per fold) and, in OUTDIR, fold{k}.txt with the names of
fold k and train{k}.txt with the names of every other fold, one per line, for
`cpgisle --contigs-file`.

Standard library only.
"""

import sys
from collections import defaultdict
from pathlib import Path


def bp_per_contig(path, with_set=False):
    out = defaultdict(int)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split("\t")
            out[p[0]] += int(p[2]) - int(p[1])
    return out


def main():
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    uni_path, lab_path, folds, out_path, outdir = sys.argv[1:]
    folds = int(folds)
    if folds < 2:
        sys.exit("FOLDS must be at least 2")
    uni = bp_per_contig(uni_path)
    lab = bp_per_contig(lab_path)
    # Labels on sequences outside the universe are not scored and not fitted.
    contigs = sorted(uni, key=lambda c: (-lab.get(c, 0), -uni[c], c))
    load = [0] * folds
    assign = {}
    for c in contigs:
        k = min(range(folds), key=lambda x: (load[x], x))
        assign[c] = k
        load[k] += lab.get(c, 0)

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    for k in range(folds):
        (out / f"fold{k}.txt").write_text("".join(f"{c}\n" for c in contigs if assign[c] == k))
        (out / f"train{k}.txt").write_text("".join(f"{c}\n" for c in contigs if assign[c] != k))

    with open(out_path, "w") as o:
        o.write(f"# {len(contigs)} sequences of {uni_path} in {folds} folds; "
                f"labels {lab_path}\n")
        o.write("# fold\tsequences\tuniverse_bp\tlabel_bp\n")
        for k in range(folds):
            cs = [c for c in contigs if assign[c] == k]
            o.write(f"# {k}\t{len(cs)}\t{sum(uni[c] for c in cs)}\t"
                    f"{sum(lab.get(c, 0) for c in cs)}\n")
        o.write("contig\tfold\tuniverse_bp\tlabel_bp\n")
        for c in contigs:
            o.write(f"{c}\t{assign[c]}\t{uni[c]}\t{lab.get(c, 0)}\n")


if __name__ == "__main__":
    main()
