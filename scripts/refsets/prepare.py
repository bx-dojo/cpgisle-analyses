#!/usr/bin/env python3
"""Reference regions of analysis 2 as one BED with a set name per row.

  prepare.py biocap NAME IN.bed.gz > OUT.bed
      Bio-CAP non-methylated islands (GEO GSE43512): the first three columns,
      every row in set NAME.
  prepare.py hma IN.bed CELLTYPE... > OUT.bed
      Human Methylation Atlas unmethylated regions (bigBedToBed output of
      hmaSummaryUnmethylated.bb: chrom start end cell_type ...). Sets:
      `any` (a region of at least one cell type), `all` (the regions listed
      for every cell type of the file), and one set per CELLTYPE named
      (e.g. Liver-Hep); `cell:*` writes every cell type.

Output columns: chrom start end set (0-based half-open, as in BED), sorted.
Standard library only.
"""

import gzip
import sys
from collections import defaultdict


def main():
    mode = sys.argv[1]
    rows = []
    if mode == "biocap":
        name, path = sys.argv[2], sys.argv[3]
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith(("#", "track", "browser")) or not line.strip():
                    continue
                c, s, e = line.split("\t")[:3]
                rows.append((c, int(s), int(e), name))
    elif mode == "hma":
        path, wanted = sys.argv[2], sys.argv[3:]
        cells = defaultdict(set)
        types = set()
        with open(path) as f:
            for line in f:
                c, s, e, t = line.split("\t")[:4]
                cells[(c, int(s), int(e))].add(t)
                types.add(t)
        if "cell:*" in wanted:
            wanted = sorted(types)
        missing = [t for t in wanted if t not in types]
        if missing:
            sys.exit(f"cell types not in {path}: {missing}")
        for (c, s, e), ts in cells.items():
            rows.append((c, s, e, "any"))
            if len(ts) == len(types):
                rows.append((c, s, e, "all"))
            for t in wanted:
                if t in ts:
                    rows.append((c, s, e, t))
    else:
        sys.exit(__doc__)
    rows.sort(key=lambda r: (r[3], r[0], r[1], r[2]))
    out = sys.stdout
    for r in rows:
        out.write("\t".join(map(str, r)) + "\n")


if __name__ == "__main__":
    main()
