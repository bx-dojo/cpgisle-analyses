#!/usr/bin/env python3
"""The scoring universe of analysis 2: every base other than N on the
sequences whose name matches REGEX (the primary chromosomes).

Usage: acgt_bed.py GENOME.fa REGEX > UNIVERSE.bed
GENOME.fa: the uppercased assembly (any case works: only N/n is excluded).
Output: BED (0-based half-open), sorted by sequence order in the FASTA.
Standard library only.
"""

import re
import sys


def records(path):
    name, chunks = None, []
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.rstrip(b"\r\n"))
    if name is not None:
        yield name, b"".join(chunks)


def main():
    fa, regex = sys.argv[1], re.compile(sys.argv[2])
    out = sys.stdout
    for name, seq in records(fa):
        if not regex.fullmatch(name):
            continue
        for m in re.finditer(rb"[^Nn]+", seq):
            out.write(f"{name}\t{m.start()}\t{m.end()}\n")


if __name__ == "__main__":
    main()
