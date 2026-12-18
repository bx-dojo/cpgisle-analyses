#!/usr/bin/env python3
"""CpGProD's documented island definition, computed independently, vs its output.

Usage: cpgprod_definition.py FASTA CPGPROD_OUT > report.tsv

Definition (doua.prabi.fr/software/cpgprod, read 2026-12-12): 500-nt windows
at step 1; GC frequency and CpG o/e per window, o/e = CpG * ACGT / (C * G)
with ACGT the number of A, C, G and T; windows passing both thresholds are
united; CGIs less than 200 nt apart are joined; CGIs "longer than 500".
Each threshold is evaluated strictly (as written: "above 0.5", "greater than
0.6", "longer than 500") and inclusively, in every combination; all
comparisons are exact integer arithmetic. A CpG counts in a window when both
bases are inside it. Length is the number of A, C, G and T (CpGProD prints
that number as the length).
"""
import itertools
import sys

import numpy as np

W, GAP = 500, 200


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    return {k: "".join(v).upper().encode() for k, v in seqs.items()}


def islands(seq, gc_ge, oe_ge, len_ge):
    a = np.frombuffer(seq, np.uint8)
    n = len(a)
    if n < W:
        return []

    def cs(m):
        return np.concatenate(([0], np.cumsum(m, dtype=np.int64)))

    C, G = cs(a == ord("C")), cs(a == ord("G"))
    T = cs(np.isin(a, np.frombuffer(b"ACGT", np.uint8)))
    K = cs(np.concatenate(((a[:-1] == ord("C")) & (a[1:] == ord("G")), [False])))
    i = np.arange(n - W + 1)
    c, g, t, k = C[i + W] - C[i], G[i + W] - G[i], T[i + W] - T[i], K[i + W - 1] - K[i]
    okg = 2 * (c + g) >= t if gc_ge else 2 * (c + g) > t
    oko = 5 * k * t >= 3 * c * g if oe_ge else 5 * k * t > 3 * c * g
    ok = okg & oko & (c * g > 0)
    cov = np.zeros(n + 1, np.int64)
    np.add.at(cov, i[ok], 1)
    np.add.at(cov, i[ok] + W, -1)
    d = np.diff(np.concatenate(([0], (np.cumsum(cov)[:n] > 0).astype(np.int8), [0])))
    reg = []
    for s, e in zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)):
        if reg and s - reg[-1][1] < GAP:
            reg[-1][1] = int(e)
        else:
            reg.append([int(s), int(e)])
    return [(s, e) for s, e in reg if (T[e] - T[s] >= W if len_ge else T[e] - T[s] > W)]


def main():
    seqs = read_fasta(sys.argv[1])
    tool = set()
    for line in open(sys.argv[2]):
        f = line.rstrip("\n").split("\t")
        if len(f) > 4 and f[2].isdigit():
            tool.add((f[0], int(f[2]) - 1, int(f[3])))
    print("gc\toe\tlength\tislands_definition\tislands_cpgprod\tidentical")
    for gc_ge, oe_ge, len_ge in itertools.product([False, True], repeat=3):
        d = {(name, s, e) for name, seq in seqs.items() for s, e in islands(seq, gc_ge, oe_ge, len_ge)}
        print(f"{'>=' if gc_ge else '>'} 0.5\t{'>=' if oe_ge else '>'} 0.6\t{'>=' if len_ge else '>'} 500\t"
              f"{len(d)}\t{len(tool)}\t{len(d & tool)}")


if __name__ == "__main__":
    main()
