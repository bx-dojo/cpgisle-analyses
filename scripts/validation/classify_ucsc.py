#!/usr/bin/env python3
"""Explain each island that cpgisle `ucsc` and a UCSC table do not share.

For every row present on one side only (exact coordinates), the island is
recounted from the sequence and given one reason:

  seq_absent    the sequence is not in the FASTA (the table covers a
                different set of sequences);
  oe_equals_0.6 the exact obs/exp CpG*L/(C*G) is 3/5, which fails the
                documented "greater than 0.6" (docs/DEFECTS.md,
                ucsc-oe-single-precision);
  other         none of the above (listed with its recounted values).

Masked mode counts lowercase bases as N (cpgisle `--mask soft`, i.e. the
hard-masked sequence the table was computed on); unmasked mode counts every
base.

Usage: classify_ucsc.py GENOME_SOFT.fa OURS_SOFT TABLE_MASKED OURS_NONE TABLE_UNMASKED > OUT.tsv
GENOME_SOFT.fa needs its .fai. Tables may be gzip-compressed. Standard library only.
"""

import gzip
import sys
from fractions import Fraction


def read_fai(fa):
    idx = {}
    with open(fa + ".fai") as fh:
        for line in fh:
            name, length, offset, linebases, linewidth = line.split("\t")[:5]
            idx[name] = (int(length), int(offset), int(linebases), int(linewidth))
    return idx


def fetch(fh, idx, chrom, start, end):
    length, offset, lb, lw = idx[chrom]
    first = offset + (start // lb) * lw + start % lb
    last = offset + ((end - 1) // lb) * lw + (end - 1) % lb
    fh.seek(first)
    return fh.read(last - first + 1).replace(b"\n", b"").replace(b"\r", b"")


def rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 11:
                yield f[1], int(f[2]), int(f[3])


def counts(seq, masked):
    if masked:
        seq = bytes(b if 65 <= b <= 90 else 78 for b in seq)  # lowercase -> N
    else:
        seq = seq.upper()
    return seq.count(b"C"), seq.count(b"G"), seq.count(b"CG")


def main():
    fa, ours_soft, tab_masked, ours_none, tab_unmasked = sys.argv[1:6]
    idx = read_fai(fa)
    out = sys.stdout
    out.write("mask\tside\tchrom\tstart\tend\tlength\tC\tG\tCpG\tgc\toe\treason\n")
    with open(fa, "rb") as fh:
        for mask, ours, table in (("soft", ours_soft, tab_masked), ("none", ours_none, tab_unmasked)):
            a, b = set(rows(ours)), set(rows(table))
            for side, only in (("cpgisle_only", a - b), ("ucsc_only", b - a)):
                for chrom, start, end in sorted(only):
                    if chrom not in idx:
                        out.write(f"{mask}\t{side}\t{chrom}\t{start}\t{end}\t{end - start}\t\t\t\t\t\tseq_absent\n")
                        continue
                    L = end - start
                    c, g, cg = counts(fetch(fh, idx, chrom, start, end), mask == "soft")
                    oe = Fraction(cg * L, c * g) if c and g else None
                    reason = "oe_equals_0.6" if oe == Fraction(3, 5) else "other"
                    oe_s = f"{float(oe):.6f}" if oe is not None else "NA"
                    out.write(f"{mask}\t{side}\t{chrom}\t{start}\t{end}\t{L}\t{c}\t{g}\t{cg}\t"
                              f"{(c + g) / L:.6f}\t{oe_s}\t{reason}\n")


if __name__ == "__main__":
    main()
