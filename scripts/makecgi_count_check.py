#!/usr/bin/env python3
"""Check of the makeCGI shim: makeCGI's per-bin counts against counts made here.

Usage: makecgi_count_check.py FASTA COUNTS_DIR OUT.tsv

COUNTS_DIR holds <record>.int32 as written by scripts/makecgi_run.R: the
counts of count.CG() (the step that goes through scripts/makecgi_shim.R),
int32 in column-major order CG, C, G, N, one row per bin. Here each record
(uppercased) is cut into bins of L = 16 bp from its start, C, G and N are
counted in each bin, and a CpG is counted in the bin of its C. OUT.tsv, one
row per record: bins here and in makeCGI, the number of bins whose count
differs for each of CG, C, G and N, and the totals of both.
"""
import os
import sys

import numpy as np

L = 16


def read_fasta(path):
    name, chunks = None, []
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks).upper()
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks).upper()


def main():
    fasta, counts_dir, out = sys.argv[1:4]
    cols = ["CG", "C", "G", "N"]
    with open(out, "w") as o:
        o.write("record\tbins\tbins_makecgi\t" + "\t".join(f"differ_{c}" for c in cols) + "\t"
                + "\t".join(f"total_{c}" for c in cols) + "\t" + "\t".join(f"total_makecgi_{c}" for c in cols) + "\n")
        for name, seq in read_fasta(fasta):
            a = np.frombuffer(seq, dtype=np.uint8)
            nb = -(-len(a) // L)
            mk = np.fromfile(os.path.join(counts_dir, f"{name}.int32"), dtype=np.int32).reshape(4, -1).T
            binof = np.arange(len(a)) // L
            cpg = np.flatnonzero((a[:-1] == ord("C")) & (a[1:] == ord("G")))
            here = np.stack([np.bincount(cpg // L, minlength=nb)]
                            + [np.bincount(binof[a == ord(ch)], minlength=nb) for ch in "CGN"], axis=1)
            n = min(nb, mk.shape[0])
            differ = [int((here[:n, j] != mk[:n, j]).sum()) + abs(nb - mk.shape[0]) for j in range(4)]
            o.write(f"{name}\t{nb}\t{mk.shape[0]}\t" + "\t".join(map(str, differ)) + "\t"
                    + "\t".join(str(int(v)) for v in here.sum(axis=0)) + "\t"
                    + "\t".join(str(int(v)) for v in mk.sum(axis=0)) + "\n")


if __name__ == "__main__":
    main()
