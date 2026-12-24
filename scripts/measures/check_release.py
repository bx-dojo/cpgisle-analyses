#!/usr/bin/env python3
"""Compare the measures of a cpgisle release with the prototype's tables.

Usage: check_release.py NEW.tsv PLAIN.tsv OLD.tsv SEQ.tsv KMER.tsv RUN

NEW    the release's TSV with --measures kmer,flank
PLAIN  the release's TSV without --measures
OLD    the TSV of the pinned version the prototype's tables were made from
SEQ, KMER  tables of `measures.py seq` and `measures.py kmer`; RUN: their run

Prints one line: rows; rows in which the columns of OLD differ from PLAIN
and from NEW; islands compared (primary chromosomes); islands whose
kmer_copies differs from kmer_med; whose flank_contrast (4 decimals) differs
from flank_cpg_lr by more than rounding; islands without a value in both.
Exit 1 if anything differs. Standard library only.
"""
import sys


def rows(path):
    with open(path) as f:
        return [l.rstrip("\n").split("\t") for l in f if not l.startswith("#")]


def proto(path, run, col):
    with open(path) as f:
        head = next(l for l in f if not l.startswith("##")).rstrip("\n").split("\t")
        i = head.index(col)
        return {tuple(v[1:4]): v[i] for v in (l.rstrip("\n").split("\t") for l in f) if v[0] == run}


def differ(a, b, tol):
    a, b = (None if v in (".", "", "nan", "NA") else float(v) for v in (a, b))
    if a is None or b is None:
        return (a is None) != (b is None)
    return abs(a - b) > tol * max(1, abs(b) if tol < 1e-5 else 1)


new, plain, old = (rows(p) for p in sys.argv[1:4])
seq, kmer, run = sys.argv[4:]
n = len(old[0])
changed = [sum(a != b[:n] for a, b in zip(old, x)) + abs(len(old) - len(x)) for x in (plain, new)]
got = {tuple(r[:3]): r[n:] for r in new}
med, flank = proto(kmer, run, "kmer_med"), proto(seq, run, "flank_cpg_lr")
absent = sum(k not in got for k in med) + (set(med) != set(flank))
bad_k = sum(differ(got[k][0], v, 5e-6) for k, v in med.items() if k in got)       # table: 6 significant digits
bad_f = sum(differ(got[k][1], v, 5.6e-5) for k, v in flank.items() if k in got)   # 4 decimals
none = [sum(got[k][i] == "." for k in med if k in got) for i in (0, 1)]
print(run, len(old), *changed, len(med), absent, bad_k, bad_f, *none, sep="\t")
sys.exit(bool(sum(changed) + absent + bad_k + bad_f))
