#!/usr/bin/env python3
"""Cut one region out of a (gzipped) FASTA, for minimal defect inputs.

Usage: extract_region.py GENOME.fa[.gz] CHROM START END MODE > out.fa

START, END: 0-based half-open. MODE: `upper` (soft-masking removed) or
`hardmask` (lowercase bases become N, as UCSC `maskOutFa hard`). The header
records the source region: >CHROM_START_END.
"""
import gzip
import sys


def main():
    path, chrom, start, end, mode = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    op = gzip.open if path.endswith(".gz") else open
    seq, take = [], False
    with op(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if take:
                    break
                take = line[1:].split()[0] == chrom
            elif take:
                seq.append(line.strip())
    s = "".join(seq)[start:end]
    if len(s) != end - start:
        sys.exit(f"{chrom}:{start}-{end} not found or out of range")
    if mode == "upper":
        s = s.upper()
    elif mode == "hardmask":
        s = "".join("N" if b.islower() else b for b in s)
    else:
        sys.exit(f"unknown mode {mode}")
    print(f">{chrom}_{start}_{end}")
    for i in range(0, len(s), 60):
        print(s[i:i + 60])


if __name__ == "__main__":
    main()
