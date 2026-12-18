#!/usr/bin/env python3
"""Sequence composition of each reference set against its genome (analysis 2).

Usage: composition.py GENOME.fa REF.bed REGEX > OUT.tsv

GENOME.fa: the uppercased assembly the tools read. REF.bed: chrom start end
set (prepare.py). REGEX: the sequences scored (analysis2.universe); regions
on other sequences are left out, as in score.py. The regions of each set are
united first (overlapping or touching regions count once).

One row per set, then a row `genome` for all bases of the REGEX sequences:
  regions, bp           united regions and their length (genome: sequences, A+C+G+T bases)
  gc, cpg_per_kb, oe    pooled over all bases of the set: (C+G)/L,
                        1000·CpG/L, CpG·L/(C·G), with L = A+C+G+T (N left out)
  median_gc, median_oe  the median over regions of each region's own values
  frac_ggf              regions that as a whole meet Gardiner-Garden &
                        Frommer: L >= 200, GC >= 0.5, o/e > 0.6
  frac_takai_jones      regions that as a whole meet Takai & Jones:
                        L >= 500, GC >= 0.55, o/e >= 0.65
(criteria and o/e as in cpgisle 0.3.1, docs/cpgisle-0.3.1/ALGORITHMS.md;
exact rational comparisons). A region with no C or no G has o/e 0.
Standard library only.
"""

import re
import statistics
import sys
from collections import defaultdict
from fractions import Fraction


def counts(seq):
    c, g = seq.count("C"), seq.count("G")
    return c + g + seq.count("A") + seq.count("T"), c, g, seq.count("CG")


def oe(n, c, g, cg):
    return Fraction(cg * n, c * g) if c and g else Fraction(0)


def merged(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def main():
    fa, bed, regex = sys.argv[1], sys.argv[2], re.compile(sys.argv[3])
    raw = defaultdict(lambda: defaultdict(list))  # set -> chrom -> intervals
    for line in open(bed):
        c, s, e, st = line.rstrip("\n").split("\t")[:4]
        if regex.fullmatch(c):
            raw[st][c].append((int(s), int(e)))
    regs = {st: {c: merged(v) for c, v in by.items()} for st, by in raw.items()}
    pooled = defaultdict(lambda: [0, 0, 0, 0])
    per = defaultdict(list)  # set -> [(n, c, g, cg)] per region
    genome = [0, 0, 0, 0]
    n_seq = 0

    def finish(name, parts):
        nonlocal n_seq
        if name is None or not regex.fullmatch(name):
            return
        seq = "".join(parts)
        n_seq += 1
        for i, v in enumerate(counts(seq)):
            genome[i] += v
        for st, by in regs.items():
            for s, e in by.get(name, []):
                k = counts(seq[s:e])
                per[st].append(k)
                for i, v in enumerate(k):
                    pooled[st][i] += v

    name, parts = None, []
    with open(fa) as f:
        for line in f:
            if line.startswith(">"):
                finish(name, parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    finish(name, parts)

    print("set\tregions\tbp\tgc\tcpg_per_kb\toe\tmedian_gc\tmedian_oe\tfrac_ggf\tfrac_takai_jones")

    def row(st, regions, bp, tot, rows):
        n, c, g, cg = tot
        line = [st, str(regions), str(bp), f"{(c + g) / n:.4f}", f"{1000 * cg / n:.2f}", f"{float(oe(*tot)):.4f}"]
        if rows:
            gcs = [Fraction(k[1] + k[2], k[0]) if k[0] else Fraction(0) for k in rows]
            oes = [oe(*k) for k in rows]
            ggf = sum(k[0] >= 200 and x >= Fraction(1, 2) and o > Fraction(3, 5) for k, x, o in zip(rows, gcs, oes))
            tj = sum(k[0] >= 500 and x >= Fraction(11, 20) and o >= Fraction(13, 20) for k, x, o in zip(rows, gcs, oes))
            line += [f"{float(statistics.median(gcs)):.4f}", f"{float(statistics.median(oes)):.4f}",
                     f"{ggf / len(rows):.4f}", f"{tj / len(rows):.4f}"]
        else:
            line += ["NA"] * 4
        print("\t".join(line))

    for st in sorted(regs):
        bp = sum(e - s for by in regs[st].values() for s, e in by)
        row(st, len(per[st]), bp, pooled[st], per[st])
    row("genome", n_seq, genome[0], genome, None)


if __name__ == "__main__":
    main()
