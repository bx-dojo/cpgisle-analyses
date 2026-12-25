#!/usr/bin/env python3
"""Check cpgisle's --max-kmer-copies against the unfiltered table and the prototype.

Usage:
  check_filter.py kept N FULL.tsv FILTERED.tsv KMER.tsv RUN
  check_filter.py flanks FEATURES.tsv ANNOTATE.tsv
  check_filter.py same A.tsv B.tsv

kept    FULL: a release's TSV with --measures kmer,flank and no filter;
        FILTERED: the same command with --max-kmer-copies N, with --measures
        kmer,flank or without. Expected: the rows of FULL with a copy number of
        at most N, their IDs numbered anew. KMER: table of `measures.py kmer`
        (primary chromosomes), RUN its run: the islands with a median <= N must
        be the ones kept there. Prints RUN, N, islands before, islands after,
        rows that differ, primary islands kept, expected, not in both.
flanks  detect with the filter, shores, shelves, open sea and clusters against
        `annotate` on the filtered islands; the columns annotate cannot know
        (score, p_value, algorithm) are left out. Prints rows and differences.
same    all rows but the ## lines. Prints rows and differences.
Exit 1 if anything differs. Standard library only.
"""
import re
import sys
from itertools import zip_longest


def table(path):
    with open(path) as f:
        rows = [l.rstrip("\n").split("\t") for l in f if not l.startswith("##")]
    return rows[0], rows[1:]


def differ(a, b):
    return sum(x != y for x, y in zip_longest(a, b))


mode, args = sys.argv[1], sys.argv[2:]
if mode == "kept":
    n, full, filtered, kmer, run = float(args[0]), *args[1:]
    head, rows = table(full)
    got_head, got = table(filtered)
    c, i = head.index("kmer_copies"), head.index("id")
    want = [list(r) for r in rows if r[c] != "." and float(r[c]) <= n]
    for j, r in enumerate(want, 1):
        r[i] = f"cgi_{j:06d}"
    w = len(got_head)
    bad = differ([r[:w] for r in want], got) + (got_head != head[:w])
    with open(kmer) as f:
        h = next(l for l in f if not l.startswith("##")).rstrip("\n").split("\t")
        m = h.index("kmer_med")
        proto = [r for r in (l.rstrip("\n").split("\t") for l in f) if r[0] == run]
    keep = {tuple(r[1:4]) for r in proto if r[m] not in ("nan", ".", "") and float(r[m]) <= n}
    mine = {tuple(r[:3]) for r in got if re.fullmatch(r"chr([0-9]+|X|Y)", r[0])}
    print(run, args[0], len(rows), len(got), bad, len(mine), len(keep), len(mine ^ keep), sep="\t")
    sys.exit(bool(bad or mine ^ keep or not got))
(ha, a), (hb, b) = table(args[0]), table(args[1])
if mode == "flanks":
    hide = [ha.index(x) for x in ("score", "p_value", "algorithm")]
    a, b = ([[v for j, v in enumerate(r) if j not in hide] for r in t] for t in (a, b))
bad = differ(a, b) + (ha != hb)
print(mode, len(a), bad, sep="\t")
sys.exit(bool(bad or not a))
