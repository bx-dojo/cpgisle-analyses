#!/usr/bin/env python3
"""Label regions for `cpgisle hmm-fit --islands` (reports/hmm-fit.md).

  labels.py real BIOCAP.bed UNIVERSE.bed SET... > OUT.bed
      The named sets of BIOCAP.bed (`chrom start end set`), united, on the
      sequences of UNIVERSE.bed. `*` takes every set of the assembly.
  labels.py shuffle BIOCAP.bed UNIVERSE.bed SEED SET... > OUT.bed
      The control: on each sequence the same number of regions with the same
      sizes as the real ones, placed at random and not overlapping. A region
      starts on a scored base (the universe is the non-N bases, so that a
      shuffled region cannot fall into a run of N, where it would train
      nothing) and keeps its length. The gaps between the regions come from a
      uniform composition, so every arrangement is equally likely. On a
      sequence whose regions are together longer than its scored bases (a real
      region may overlap a run of N) they cannot be placed: there the real
      positions are kept, and how many sequences and bases that affects is
      written to standard error.

Output: chrom start end, 0-based half-open, sorted. Standard library only.
"""

import random
import sys
from bisect import bisect_right
from collections import defaultdict
from itertools import accumulate


def read_bed(path, with_set=False):
    by = defaultdict(list)
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            p = line.split("\t")
            by[p[0]].append((int(p[1]), int(p[2]), p[3].rstrip("\n") if with_set else None))
    return by


def union(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    mode = sys.argv[1]
    if mode == "real":
        bed, uni, sets = sys.argv[2], sys.argv[3], sys.argv[4:]
    elif mode == "shuffle":
        bed, uni, seed, sets = sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5:]
    else:
        sys.exit(__doc__)
    if not sets:
        sys.exit(__doc__)

    universe = {c: union([(s, e) for s, e, _ in v]) for c, v in read_bed(uni).items()}
    raw = read_bed(bed, with_set=True)
    seen = {st for v in raw.values() for _, _, st in v}
    if "*" not in sets:
        missing = [w for w in sets if w not in seen]
        if missing:
            sys.exit(f"sets not in {bed}: {missing}")
    keep = (lambda st: True) if "*" in sets else (lambda st: st in sets)
    by = {c: union([(s, e) for s, e, st in v if keep(st)])
          for c, v in raw.items() if c in universe}
    by = {c: v for c, v in by.items() if v}

    if mode == "shuffle":
        rng = random.Random(seed)
        out = {}
        kept = [0, 0, 0, 0]  # sequences and bases kept, sequences and bases in all
        for c in sorted(by):
            sizes = [e - s for s, e in by[c]]
            k = len(sizes)
            blocks = universe[c]
            starts = [b[0] for b in blocks]
            ends = list(accumulate(b[1] - b[0] for b in blocks))  # cumulative scored bases
            room = ends[-1] - sum(sizes)
            kept[2] += 1
            kept[3] += sum(sizes)
            if room < 0:  # cannot be placed: keep the real positions
                out[c] = [(s, e) for s, e in by[c]]
                kept[0] += 1
                kept[1] += sum(sizes)
                continue
            # k cut points of a (room + k)-long line: gaps g_0..g_k summing to room.
            cuts = sorted(rng.sample(range(room + k), k))
            before = list(accumulate([0] + sizes))  # bases of regions before region i
            regs = []
            for i, (cut, size) in enumerate(zip(cuts, sizes)):
                off = cut - i + before[i]  # offset in the scored bases of the contig
                j = bisect_right(ends, off)
                pos = starts[j] + off - (ends[j - 1] if j else 0)
                regs.append((pos, pos + size))
            out[c] = regs
        by = out
        print(f"shuffled: real positions kept on {kept[0]} of {kept[2]} sequences "
              f"({kept[1]} of {kept[3]} labelled bp), where the regions are together "
              "longer than the scored bases", file=sys.stderr)

    w = sys.stdout.write
    for c in sorted(by):
        for s, e in sorted(by[c]):
            w(f"{c}\t{s}\t{e}\n")


if __name__ == "__main__":
    main()
