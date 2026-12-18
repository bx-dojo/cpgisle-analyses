#!/usr/bin/env python3
"""Split a FASTA file at record boundaries into parts smaller than a limit.

Usage: split_fasta_bytes.py IN.fa OUTDIR LIMIT_BYTES

Writes OUTDIR/part001.fa, part002.fa, ... in input order, each smaller than
LIMIT_BYTES, with every record whole and unchanged; prints the part names.
For CpGProD, whose 32-bit binary cannot open a file of 2 GiB or more
(docs/DEFECTS.md, cpgprod-2gib). Fails if one record alone reaches the limit.
"""

import os
import sys


def main():
    src, outdir, limit = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(outdir, exist_ok=True)
    parts = []
    out = None
    size = 0
    rec = []
    rec_size = 0

    def flush():
        nonlocal out, size, rec, rec_size
        if not rec:
            return
        if rec_size >= limit:
            sys.exit(f"split_fasta_bytes: record {rec[0][1:].split()[0]} is {rec_size} bytes, not below {limit}")
        if out is None or size + rec_size >= limit:
            if out:
                out.close()
            parts.append(os.path.join(outdir, f"part{len(parts) + 1:03d}.fa"))
            out = open(parts[-1], "w")
            size = 0
        out.writelines(rec)
        size += rec_size
        rec, rec_size = [], 0

    with open(src) as f:
        for line in f:
            if line.startswith(">"):
                flush()
            rec.append(line)
            rec_size += len(line.encode())
    flush()
    if out:
        out.close()
    print("\n".join(parts))


if __name__ == "__main__":
    main()
