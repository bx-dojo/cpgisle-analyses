#!/usr/bin/env python3
"""Combine `cpgisle hmm-fit` parameter files (reports/hmm-fit.md).

  params.py average OUT.toml IN.toml...
      Equal weight per input file: the mean of each emission probability and
      of the two mean lengths. This is the common model the criteria judge,
      so that a species with many regions cannot decide it.
  params.py pool OUT.toml IN.toml...
      Weighted by the counts each input reports: the emissions of a state by
      that state's dinucleotide count, and each mean length by the state
      changes behind it. hmm-fit writes length = dinucleotides / (changes + 1)
      with its pseudocount of 1, so the changes are recovered from the two
      numbers; the island count in the comment line is the rows of the input
      BED, which is not the same thing. This is what concatenating the genomes
      gives, up to the per-row pseudocounts, which hmm-fit does not publish;
      it is reported, never judged.

Reads the `[transitions]`, `[island]` and `[background]` tables written by
cpgisle 0.5.1 hmm-fit. Standard library only (tomllib, Python 3.11+).
"""

import re
import sys
import tomllib

BASES = ("A", "C", "G", "T")
COUNTS = re.compile(r"#\s*(\d+) islands?; (\d+) island and (\d+) background dinucleotides")


def read(path):
    with open(path, "rb") as f:
        raw = f.read()
    p = tomllib.loads(raw.decode())
    m = COUNTS.search(raw.decode())
    if not m:
        sys.exit(f"{path}: no count comment from hmm-fit")
    n, d_isl, d_bg = (int(x) for x in m.groups())
    # State changes behind each mean length (hmm-fit: length = dinucleotides /
    # (changes + 1)), needed to pool the lengths.
    changes = {s: round(d / p["transitions"][f"{s}_length"]) - 1
               for s, d in (("island", d_isl), ("background", d_bg))}
    for state in ("island", "background"):
        for b in BASES:
            row = p[state][b]
            if len(row) != 4 or abs(sum(row) - 1) > 1e-6:
                sys.exit(f"{path}: {state}.{b} is not a probability row: {row}")
    return p, n, d_isl, d_bg, changes


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    mode, out_path, paths = sys.argv[1], sys.argv[2], sys.argv[3:]
    if mode not in ("average", "pool"):
        sys.exit(__doc__)
    read_in = [read(p) for p in paths]
    params = [r[0] for r in read_in]
    n = [r[1] for r in read_in]
    d = {"island": [r[2] for r in read_in], "background": [r[3] for r in read_in]}
    ch = {s: [r[4][s] for r in read_in] for s in ("island", "background")}

    if mode == "average":
        w = {"island": [1.0] * len(params), "background": [1.0] * len(params)}
        lengths = {k: sum(p["transitions"][k] for p in params) / len(params)
                   for k in ("island_length", "background_length")}
    else:
        w = {s: [float(x) for x in d[s]] for s in d}
        lengths = {f"{s}_length": sum(d[s]) / (sum(ch[s]) + 1)
                   for s in ("island", "background")}

    emis = {}
    for state in ("island", "background"):
        tot = sum(w[state])
        emis[state] = {b: [sum(p[state][b][j] * wi for p, wi in zip(params, w[state])) / tot
                           for j in range(4)] for b in BASES}

    with open(out_path, "w") as o:
        o.write(f"# cpgisle hmm-fit parameters combined by scripts/hmmfit/params.py {mode}\n")
        o.write(f"# {len(paths)} files: {' '.join(paths)}\n")
        o.write(f"# {sum(n)} islands; {sum(d['island'])} island and {sum(d['background'])} "
                "background dinucleotides\n\n")
        o.write("[transitions]\n")
        for k in ("island_length", "background_length"):
            o.write(f"{k} = {lengths[k]!r}\n")
        for state in ("island", "background"):
            o.write(f"\n[{state}]\n")
            for b in BASES:
                o.write(f"{b} = [{', '.join(repr(x) for x in emis[state][b])}]\n")


if __name__ == "__main__":
    main()
