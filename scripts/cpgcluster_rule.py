#!/usr/bin/env python3
"""CpGcluster.pl's distance threshold, as inferred from black-box runs.

Inferred rule (docs/DEFECTS.md, cpgcluster-median and cpgcluster-n-runs):
for one sequence with CpG positions x_0 < ... < x_n (0-based, position of
the C), CpGcluster.pl sorts the values

    d_i = x_{i+1} - x_i - 1   for each i = 0 .. n-1 with no N between x_i and x_{i+1},
    x_0 + 1                   if no N comes before x_0,

(m values) and takes the value at 0-based index ceil(p * m / 100) (at most
m - 1) as the threshold for percentile p; neighbouring CpGs with
d_i <= threshold are joined. cpgisle (0.3.2, the pinned version) instead
uses the percentile of the d_i with no N between the two CpGs, with linear
interpolation (for p = 50: the median, the mean of the two middle values
when their number is even); it has no start term. cpgisle 0.3.1 took all
d_i, across N runs too.

Usage:
  cpgcluster_rule.py thresholds FASTA [P]       per sequence: n, script threshold, interpolated value
  cpgcluster_rule.py predict FASTA P            clusters (1-based From, To) the rule gives
  cpgcluster_rule.py check PERL SCRIPT N SEED   CpGcluster.pl vs the rule on N random sequences
                                                (half of them with N runs)
  cpgcluster_rule.py verify FASTA WORKDIR P     per sequence of FASTA: are CpGcluster.pl's clusters in
                                                WORKDIR/<seq>/<seq>_pP_CpGcluster.txt (p-value filtered)
                                                among the clusters the rule gives?
"""
import gzip
import math
import os
import random
import subprocess
import sys
import tempfile

import numpy as np


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, chunks = None, []
    with op(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(chunks)
                name, chunks = line[1:].split()[0].decode(), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, b"".join(chunks)


def cpg_positions(seq):
    a = np.frombuffer(seq, dtype=np.uint8) & 0xDF  # uppercase letters
    return np.flatnonzero((a[:-1] == ord("C")) & (a[1:] == ord("G")))


def n_before(seq):
    """Number of N in seq[:i], for i = 0 .. len(seq)."""
    return np.concatenate([[0], np.cumsum(np.frombuffer(seq, dtype=np.uint8) & 0xDF == ord("N"))])


def script_threshold(x, p, seq=None):
    d = np.diff(x) - 1
    start = [x[0] + 1]
    if seq is not None:
        nbefore = n_before(seq)
        d = d[nbefore[x[1:]] == nbefore[x[:-1] + 2]]  # drop distances that span an N
        if nbefore[x[0]]:
            start = []  # an N before the first CpG: no start term
    vals = np.sort(np.concatenate([start, d]))
    return int(vals[min(len(vals) - 1, math.ceil(p * len(vals) / 100))])


def interpolated(x, p, seq=None):
    """cpgisle 0.3.2's threshold: percentile of the distances with no N between
    the two CpGs, linear interpolation (numpy default). With seq None: all
    distances, as cpgisle 0.3.1 did; if every distance spans an N, this
    script also falls back to all of them."""
    d = np.diff(x) - 1
    if seq is not None:
        nbefore = n_before(seq)
        keep = nbefore[x[1:]] == nbefore[x[:-1] + 2]
        if keep.any():
            d = d[keep]
    return float(np.percentile(d, p))


def clusters(x, t):
    out, a = [], x[0]
    for u, v in zip(x[:-1], x[1:]):
        if v - u - 1 > t:
            if u != a:
                out.append((int(a) + 1, int(u) + 2))
            a = v
    if x[-1] != a:
        out.append((int(a) + 1, int(x[-1]) + 2))
    return out


def run_script(perl, script, seq, p, workdir):
    d = tempfile.mkdtemp(dir=workdir)  # no dot in the path (cpgcluster-dot-path)
    with open(f"{d}/x.fa", "w") as f:
        f.write(">x\n" + seq + "\n")
    subprocess.run([perl, script, d, str(p), "1"], cwd=d, capture_output=True, check=True)
    rows = open(f"{d}/x_p{p}_CpGcluster.txt").read().split("\n")[1:]
    return [tuple(int(v) for v in r.split("\t")[1:3]) for r in rows if r.strip()]


def main():
    mode = sys.argv[1]
    if mode == "thresholds":
        p = float(sys.argv[3]) if len(sys.argv) > 3 else 50
        print("seq\tn_distances\tscript_threshold\tinterpolated\tdiffer")
        for name, seq in read_fasta(sys.argv[2]):
            x = cpg_positions(seq)
            if len(x) < 2:
                continue
            t, m = script_threshold(x, p, seq), interpolated(x, p, seq)
            print(f"{name}\t{len(x) - 1}\t{t}\t{m:g}\t{int(t != math.floor(m))}")
    elif mode == "predict":
        p = float(sys.argv[3])
        for name, seq in read_fasta(sys.argv[2]):
            x = cpg_positions(seq)
            for a, b in clusters(x, script_threshold(x, p, seq)):
                print(f"{name}\t{a}\t{b}")
    elif mode == "check":
        perl, script, n, seed = sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
        rng = random.Random(seed)
        ok = tot = 0
        with tempfile.TemporaryDirectory() as work:
            for _ in range(n):
                w = [rng.random() for _ in "ACGT"]
                seq = "".join(rng.choices("ACGT", weights=w, k=rng.randint(300, 3000)))
                if rng.random() < 0.5:  # N runs inside and at the ends
                    for _k in range(rng.randint(1, 4)):
                        i = rng.randint(0, len(seq))
                        seq = seq[:i] + "N" * rng.choice([1, 10, 100]) + seq[i:]
                x = cpg_positions(seq.encode())
                if len(x) < 3:
                    continue
                p = rng.choice([1, 5, 10, 25, 33, 49, 50, 51, 67, 75, 90, 95, 99])
                tot += 1
                ok += clusters(x, script_threshold(x, p, seq.encode())) == run_script(perl, script, seq, p, work)
        print(f"rule reproduces CpGcluster.pl on {ok} of {tot} random sequences (seed {seed})")
    elif mode == "verify":
        fasta, workdir, p = sys.argv[2], sys.argv[3], sys.argv[4]
        print("seq\tclusters_cpgcluster_pl\tpredicted_by_rule\tthreshold_rule\tthreshold_without_n_handling")
        for name, seq in read_fasta(fasta):
            path = f"{workdir}/{name}/{name}_p{p}_CpGcluster.txt"
            if not os.path.exists(path):
                continue
            rows = open(path).read().split("\n")[1:]
            pl = {tuple(int(v) for v in r.split("\t")[1:3]) for r in rows if r.strip()}
            x = cpg_positions(seq)
            if len(x) < 2:
                print(f"{name}\t{len(pl)}\t{len(pl) if not pl else 0}\tNA\tNA")
                continue
            t = script_threshold(x, float(p), seq)
            ok = len(pl & set(clusters(x, t)))
            print(f"{name}\t{len(pl)}\t{ok}\t{t}\t{script_threshold(x, float(p))}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
