#!/usr/bin/env python3
"""Summarise the calls on the synthetic probes: one row per run, one column per test.

Usage: probe_summary.py INPUT_DIR CALLS_TSV OUT_MD OUT_SHORT_MD

INPUT_DIR/probe_<probe>.fa are the probe sequences (scripts/make_probes.py),
CALLS_TSV the calls of every run (scripts/probe_table.py; 0-based half-open
"start-end" joined by ";", "-" for none, "FAILED" for a failed run).

The planted blocks follow the layout of make_probes.py (2000 bp of background,
then the block; p09 at the start, p10 after 3000 bp); each is checked against
the sequence: a strong block is the repeated unit GCGCCGGCTA, a threshold block
(p02-p05) three copies of one 200-bp unit. Only calls that overlap a planted
block count, so background calls (EMBOSS cpgreport, newcpgseek) are left out.

Columns (cells, from the calls):
  ends         p01: start and end of the called region minus those of the
               300-bp block (bp; negative: before the block)
  equality     p02 p03 p04 p05: bp of each 600-bp block called
  length       p06: the shortest block reported (of 150 199 200 201 499 500 501)
  gaps         p07: the gaps across which the two islands are reported as one
  N runs       p08: the N runs across which the two islands are reported as one
  edges        p09 p10: bp of the block missed at the sequence start and end
  lowercase    p11: bp of the lowercase 300-bp block called
  short block  p12: bp called around the 120-bp block
  pieces       probes on which one block is called as more than one island

OUT_SHORT_MD has one value per cell, for the website:
  ends         bp past the end of the p01 block (negative: before it)
  equality     bp called of the p03 block (O/E at most exactly 0.60)
  length       the shortest block reported
  gaps         the largest gap across which the two islands are one
  N runs       the longest N run across which the two islands are one
  edges        bp of the block missed at the start and end together
  lowercase    yes: the p11 block is found as the p01 block is;
               no island: neither is found; no: only one is
  short block, pieces   as above
"""
import sys

STRONG = "GCGCCGGCTA"


def read_seq(path):
    return "".join(l.strip() for l in open(path) if not l.startswith(">"))


def blocks(probe, n):
    """Planted blocks (0-based half-open) of a probe, from the layout of make_probes.py."""
    if probe.startswith("p01") or probe.startswith("p11"):
        return [(2000, 2300)]
    if probe[:3] in ("p02", "p03", "p04", "p05"):
        return [(2000, 2600)]
    if probe.startswith("p06"):
        return [(2000, 2000 + int(probe[7:]))]
    if probe.startswith("p07"):
        gap = int(probe[7:])
        return [(2000, 2300), (2300 + gap, 2600 + gap)]
    if probe.startswith("p08"):
        run = int(probe[8:])
        return [(2000, 2300), (2300 + run, 2600 + run)]
    if probe.startswith("p09"):
        return [(0, 300)]
    if probe.startswith("p10"):
        return [(3000, 3300)]
    if probe.startswith("p12"):
        return [(2000, 2120)]
    raise ValueError(probe)


def check(probe, seq, bl):
    s = seq.upper()
    for a, b in bl:
        block = s[a:b]
        if probe[:3] in ("p02", "p03", "p04", "p05"):
            ok = block[:200] == block[200:400] == block[400:600] and set(block) <= set("ACGT")
        else:
            ok = block == (STRONG * (len(block) // 10 + 1))[:len(block)]
        if not ok:
            sys.exit(f"{probe}: block {a}-{b} does not match the layout of make_probes.py")
    if probe.startswith("p08"):
        (_, e1), (s2, _) = bl
        if s[e1:s2] != "N" * (s2 - e1):
            sys.exit(f"{probe}: no N run at {e1}-{s2}")
    if probe.startswith("p11") and seq[2000:2300] != seq[2000:2300].lower():
        sys.exit("p11: block not lowercase")


def parse(cell):
    if cell in ("-", "FAILED"):
        return [] if cell == "-" else None
    return [tuple(map(int, x.split("-"))) for x in cell.split(";")]


def overlapping(calls, a, b):
    return [(s, e) for s, e in calls if s < b and e > a]


def covered(calls, a, b):
    return sum(min(e, b) - max(s, a) for s, e in overlapping(calls, a, b))


def merged(calls, bl):
    """True if one call overlaps both blocks."""
    (a1, b1), (a2, b2) = bl
    return any(s < b1 and e > a2 for s, e in calls)


def largest(values, joined):
    """'none', the largest value with joined True, or a list if they are not contiguous."""
    yes = [v for v, j in zip(values, joined) if j]
    if not yes:
        return "none"
    if all(j for v, j in zip(values, joined) if v <= max(yes)):
        return str(max(yes))
    return ", ".join(map(str, yes))


def up_to(values, joined):
    """'none', 'all', '≤ X' or a list of the values with joined True."""
    yes = [v for v, j in zip(values, joined) if j]
    if not yes:
        return "none"
    if len(yes) == len(values):
        return "all"
    if all(j for v, j in zip(values, joined) if v <= max(yes)):
        return f"≤ {max(yes)}"
    return ", ".join(map(str, yes))


def main():
    indir, calls_tsv, out, out_short = sys.argv[1:5]
    rows = [l.rstrip("\n").split("\t") for l in open(calls_tsv)]
    runs, data = rows[0][1:], {r[0]: dict(zip(rows[0][1:], r[1:])) for r in rows[1:]}
    bl, seqs = {}, {}
    for probe in data:
        seqs[probe] = read_seq(f"{indir}/probe_{probe}.fa")
        bl[probe] = blocks(probe, len(seqs[probe]))
        check(probe, seqs[probe], bl[probe])

    def calls(run, probe):
        return parse(data[probe][run])

    lengths = [150, 199, 200, 201, 499, 500, 501]
    gaps = [50, 99, 100, 150, 300]
    nruns = [1, 10, 100, 1000]
    out_rows = []
    for run in runs:
        cell, short = {}, {}
        c = calls(run, "p01_single")
        if c is None:
            cell["ends"] = short["ends"] = "failed"
        else:
            ov = overlapping(c, 2000, 2300)
            short["ends"] = (f"{max(e for _, e in ov) - 2300:+d} bp".replace("-", "\u2212") if ov else "none")
            cell["ends"] = (f"{min(s for s, _ in ov) - 2000:+d} / {max(e for _, e in ov) - 2300:+d}"
                            .replace("-", "\u2212") if ov else "none")
        eq = []
        for p in ("p02_gc50", "p03_oe060", "p04_oe065", "p05_gc55"):
            c = calls(run, p)
            eq.append("failed" if c is None else str(covered(c, 2000, 2600)))
        cell["equality"] = " · ".join(eq)
        short["equality"] = eq[1]
        rep = []
        for L in lengths:
            c = calls(run, f"p06_len{L}")
            rep.append(None if c is None else bool(overlapping(c, 2000, 2000 + L)))
        if None in rep:
            cell["length"] = "failed"
        elif not any(rep):
            cell["length"] = "none"
        else:
            first = lengths[rep.index(True)]
            cell["length"] = str(first) if all(rep[rep.index(True):]) else \
                ", ".join(str(L) for L, r in zip(lengths, rep) if r)
        short["length"] = cell["length"]
        for key, prefix, vals in (("gaps", "p07_gap", gaps), ("N runs", "p08_nrun", nruns)):
            cs = [calls(run, f"{prefix}{v}") for v in vals]
            if any(x is None for x in cs):
                cell[key] = short[key] = "failed"
                continue
            joined = [merged(x, bl[f"{prefix}{v}"]) for x, v in zip(cs, vals)]
            cell[key], short[key] = up_to(vals, joined), largest(vals, joined)
        e1, e2 = calls(run, "p09_at_start"), calls(run, "p10_at_end")
        cell["edges"] = " · ".join("failed" if x is None else str(300 - covered(x, a, b))
                                   for x, (a, b) in ((e1, (0, 300)), (e2, (3000, 3300))))
        short["edges"] = "failed" if None in (e1, e2) else \
            str(600 - covered(e1, 0, 300) - covered(e2, 3000, 3300))
        c = calls(run, "p11_lowercase")
        cell["lowercase"] = "failed" if c is None else str(covered(c, 2000, 2300))
        c01 = calls(run, "p01_single")
        if c is None or c01 is None:
            short["lowercase"] = "failed"
        else:
            f11, f01 = covered(c, 2000, 2300) > 0, covered(c01, 2000, 2300) > 0
            short["lowercase"] = "yes" if f11 and f01 else "no island" if not (f11 or f01) else "no"
        c = calls(run, "p12_dilute")
        cell["short block"] = "failed" if c is None else str(sum(e - s for s, e in overlapping(c, 2000, 2120)))
        pieces = 0
        for probe in data:
            c = calls(run, probe)
            if c is not None and any(len(overlapping(c, a, b)) > 1 for a, b in bl[probe]):
                pieces += 1
        cell["pieces"] = str(pieces)
        short["short block"], short["pieces"] = cell["short block"], cell["pieces"]
        out_rows.append((run, cell, short))

    cols = ["ends", "equality", "length", "gaps", "N runs", "edges", "lowercase", "short block", "pieces"]
    with open(out, "w") as f:
        f.write("| run | " + " | ".join(cols) + " |\n|---|" + "---|" * len(cols) + "\n")
        for run, cell, _ in out_rows:
            f.write(f"| {run} | " + " | ".join(cell[k] for k in cols) + " |\n")
        f.write("\nColumns: see the docstring of scripts/probe_summary.py. "
                f"{len(data)} probes; ref.* are the 200-bp window unions of the published "
                "criteria (scripts/probe_table.py).\n")

    with open(out_short, "w") as f:
        f.write("| run | " + " | ".join(cols) + " |\n|---|" + "---|" * len(cols) + "\n")
        for run, _, short in out_rows:
            f.write(f"| {run} | " + " | ".join(short[k] for k in cols) + " |\n")
        f.write("\nOne value per cell: see the docstring of scripts/probe_summary.py.\n")


if __name__ == "__main__":
    main()
