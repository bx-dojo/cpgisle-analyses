#!/usr/bin/env python3
"""Split each sequence at runs of N (and uppercase it), for tools that reject N.

Usage: split_at_n.py IN.fa OUTDIR

Each N-free piece is written to its own file OUTDIR/NAME__OFFSET.fa with the
header >NAME__OFFSET (OFFSET: 0-based start of the piece in the original
sequence; one record per file, since CPGIFinder reads only one);
normalize_output.py (format *_split) maps coordinates back.
"""
import os
import re
import sys


def main():
    seqs, name = {}, None
    for line in open(sys.argv[1]):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line)
    os.makedirs(sys.argv[2], exist_ok=True)
    for name, parts in seqs.items():
        s = "".join(parts).upper()
        for m in re.finditer(r"[^N]+", s):
            piece = m.group()
            with open(os.path.join(sys.argv[2], f"{name}__{m.start()}.fa"), "w") as out:
                out.write(f">{name}__{m.start()}\n")
                for i in range(0, len(piece), 60):
                    out.write(piece[i:i + 60] + "\n")


if __name__ == "__main__":
    main()
