#!/usr/bin/env python3
"""Write small synthetic FASTA probes for the black-box comparison of tools.

Usage: make_probes.py OUTDIR [SEED]

Each probe is one FASTA file OUTDIR/<probe>.fa with one sequence named like
the probe (CpGcluster.pl needs one file per sequence). OUTDIR/probes.tsv
describes them. Background: random sequence with 40% GC and about one CpG per
100 bp (O/E about 0.25), so no background window passes any published
criteria, while CpGcluster still has background CpGs to estimate distances.

Island blocks are periodic repeats of a 10-bp unit. With a period that
divides 200, every 200-bp window inside a block has the same C, G and CpG
counts, so the block sits exactly on a chosen threshold (checked here for
every phase). The expected islands are not written here: the audit computes
them from the published definitions.
"""
import os
import random
import sys

W = 200


def background(rng, n, gc=0.40, cpg_per_100=1.0):
    """Random sequence with given GC and a CpG rate below what GC predicts."""
    out = []
    p_cg = cpg_per_100 / 100.0
    while len(out) < n:
        if out and out[-1] == "C":
            # Next base after C: G only at the target CpG rate.
            if rng.random() < p_cg / (gc / 2):
                out.append("G")
                continue
            out.append(rng.choice("AT") if rng.random() < (1 - gc) / (1 - gc / 2) else "C")
            continue
        r = rng.random()
        out.append("C" if r < gc / 2 else "G" if r < gc else rng.choice("AT"))
    return "".join(out[:n])


def window_stats(s):
    c, g = s.count("C"), s.count("G")
    cpg = sum(1 for i in range(len(s) - 1) if s[i:i + 2] == "CG")
    return c, g, cpg


def check_unit(unit, gc_num, oe_num=None, oe_den=None):
    """True if every 200-bp window of the repeated unit has (C+G)/200 == gc_num/200 exactly
    and CpG*200/(C*G) == oe_num/oe_den exactly (oe_num None: skip)."""
    block = unit * (W // len(unit) + 2)
    for phase in range(len(unit)):
        c, g, cpg = window_stats(block[phase:phase + W])
        if c + g != gc_num:
            return False
        if oe_num is not None and cpg * W * oe_den != oe_num * c * g:
            return False
    return True


def make_unit(rng, n_c, n_g, n_cpg, length=W):
    """A cyclic unit of `length` bp with exactly n_c C, n_g G and n_cpg CG dinucleotides
    (counted cyclically). Repeated, every window of `length` bp is a rotation of the unit:
    it has the same C and G counts and n_cpg or n_cpg - 1 CpGs, so the highest window
    O/E is exactly n_cpg * length / (n_c * n_g)."""
    for _ in range(10000):
        tokens = ["CG"] * n_cpg + ["C"] * (n_c - n_cpg) + ["G"] * (n_g - n_cpg)
        tokens += [rng.choice("AT") for _ in range(length - n_c - n_g)]
        out = []
        while tokens:
            allowed = [i for i, t in enumerate(tokens) if not (out and out[-1].endswith("C") and t.startswith("G"))]
            if not allowed:
                break
            out.append(tokens.pop(rng.choice(allowed)))
        if tokens:
            continue
        u = "".join(out)
        if (u + u[0]).count("CG") == n_cpg and u.count("C") == n_c and u.count("G") == n_g:
            return u
    raise RuntimeError("no unit found")


def wrap(name, seq, width=60):
    return f">{name}\n" + "\n".join(seq[i:i + width] for i in range(0, len(seq), width)) + "\n"


def main():
    outdir = sys.argv[1]
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = random.Random(seed)
    os.makedirs(outdir, exist_ok=True)
    probes = []

    def add(name, seq, what):
        with open(os.path.join(outdir, f"{name}.fa"), "w") as f:
            f.write(wrap(name, seq))
        probes.append((name, len(seq), what))

    bg = lambda n: background(rng, n)
    strong = "GCGCCGGCTA"  # GC 80%, many CpGs: clearly an island in every definition
    assert check_unit(strong, 160, None, None)

    # Exact-threshold units (window compositions per 200 bp).
    gc50 = make_unit(rng, 50, 50, 30)     # GC exactly 50%, O/E up to 2.4
    oe060 = make_unit(rng, 50, 60, 9)     # GC 55%, O/E up to exactly 0.60
    oe065 = make_unit(rng, 50, 80, 13)    # GC 65%, O/E up to exactly 0.65
    gc55 = make_unit(rng, 55, 55, 30)     # GC exactly 55%, O/E up to 1.98

    add("p01_single", bg(2000) + strong * 30 + bg(2000), "one 300-bp island (GC 80%)")
    add("p02_gc50", bg(2000) + gc50 * 3 + bg(2000), "600-bp block, every window GC exactly 50%, O/E up to 2.4")
    add("p03_oe060", bg(2000) + oe060 * 3 + bg(2000), "600-bp block, windows GC 55%, O/E at most exactly 0.60")
    add("p04_oe065", bg(2000) + oe065 * 3 + bg(2000), "600-bp block, windows GC 65%, O/E at most exactly 0.65")
    add("p05_gc55", bg(2000) + gc55 * 3 + bg(2000), "600-bp block, every window GC exactly 55%, O/E up to 1.98")
    for L in (150, 199, 200, 201, 499, 500, 501):
        add(f"p06_len{L}", bg(2000) + (strong * 51)[:L] + bg(2000), f"strong block of exactly {L} bp")
    for gap in (50, 99, 100, 150, 300):
        add(f"p07_gap{gap}", bg(2000) + strong * 30 + bg(gap) + strong * 30 + bg(2000),
            f"two 300-bp islands {gap} bp apart")
    for nrun in (1, 10, 100, 1000):
        add(f"p08_nrun{nrun}", bg(2000) + strong * 30 + "N" * nrun + strong * 30 + bg(2000),
            f"two 300-bp islands joined by {nrun} N")
    add("p09_at_start", strong * 30 + bg(3000), "island at the contig start")
    add("p10_at_end", bg(3000) + strong * 30, "island at the contig end")
    add("p11_lowercase", bg(2000) + (strong * 30).lower() + bg(2000), "lowercase (soft-masked) island")
    add("p12_dilute", bg(2000) + strong * 12 + bg(2000), "120-bp strong block: windows passing only through it")

    with open(os.path.join(outdir, "probes.tsv"), "w") as f:
        f.write("probe\tlength\tdescription\n")
        for p in probes:
            f.write("\t".join(map(str, p)) + "\n")


if __name__ == "__main__":
    main()
