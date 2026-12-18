#!/usr/bin/env python3
"""Audit island calls of many tools on one sequence file, independently of them.

Usage:
  audit_islands.py FASTA RUNS_YAML OUTDIR RUN=NORMALIZED.tsv ...

For every island, recompute from the sequence (uppercase; N and other
letters count as neither C nor G):
  L = end - start, C, G, CpG (CG dinucleotides inside the island),
  GC = (C + G) / L, O/E = CpG * L / (C * G)   (Gardiner-Garden & Frommer)
and compare with (a) what the tool printed and (b) the criteria the tool states
for its islands (config/runs.yaml), evaluated exactly (rational arithmetic).

For two references, the union of all 200-bp windows (step 1) passing the
Gardiner-Garden & Frommer criteria (GC >= 50%, O/E > 0.6) and the Takai &
Jones thresholds (GC >= 55%, O/E >= 0.65), report how much of each union a
run covers and how much of the run lies inside it.

Writes OUTDIR/summary.tsv (one row per run), OUTDIR/islands/<run>.tsv.gz
(per island) and OUTDIR/jaccard.tsv (pairwise bp Jaccard).
"""
import gzip
import os
import sys
from fractions import Fraction

import numpy as np
import yaml

# Reference unions: all 200-bp windows (step 1) passing a published criteria set.
REFERENCES = {
    "ggf": {"gc": [">=", 0.5], "oe": [">", 0.6]},     # Gardiner-Garden & Frommer
    "tj": {"gc": [">=", 0.55], "oe": [">=", 0.65]},   # Takai & Jones thresholds (windows only)
}

PERCENT_GC = {"cpglh", "cpgiscan_gff", "marceelrf_tsv", "emboss_embl", "emboss_seek", "cpgcluster"}


def read_fasta(path):
    seqs, name, parts = {}, None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        seqs[name] = "".join(parts).upper()
    return seqs


def passes(op, value_num, value_den, thr):
    """Exact test of value_num / value_den  op  thr, with value_den > 0."""
    lhs = Fraction(value_num, value_den)
    t = Fraction(str(thr))
    return lhs >= t if op == ">=" else lhs > t


def decimals(s):
    return len(s.split(".")[1]) if "." in s else 0


def printed_differs(printed, exact, scale=1.0):
    """True if the printed value is not the exact value rounded or truncated to its digits."""
    if printed in (".", "", "NA", "nan"):
        return None
    try:
        p = float(printed)
    except ValueError:
        return None
    unit = 10.0 ** -decimals(printed)
    return abs(p - exact * scale) > unit * 1.0001  # allows rounding and truncation


class Seq:
    def __init__(self, s):
        a = np.frombuffer(s.encode(), dtype=np.uint8)
        self.n = len(a)
        self.c = np.concatenate(([0], np.cumsum(a == ord("C"), dtype=np.int64)))
        self.g = np.concatenate(([0], np.cumsum(a == ord("G"), dtype=np.int64)))
        self.acgt = np.concatenate(([0], np.cumsum(np.isin(a, np.frombuffer(b"ACGT", np.uint8)), dtype=np.int64)))
        cg = np.zeros(len(a), dtype=bool)
        cg[:-1] = (a[:-1] == ord("C")) & (a[1:] == ord("G"))
        self.cg = np.concatenate(([0], np.cumsum(cg, dtype=np.int64)))
        self.s = s

    def counts(self, start, end):
        c = int(self.c[end] - self.c[start])
        g = int(self.g[end] - self.g[start])
        cpg = int(self.cg[end - 1] - self.cg[start]) if end - start >= 2 else 0
        acgt = int(self.acgt[end] - self.acgt[start])
        return c, g, cpg, acgt

    def window_union(self, w, crit):
        """Boolean mask of bases covered by windows of size w passing crit (gc, oe)."""
        if self.n < w:
            return np.zeros(self.n, dtype=bool)
        c = self.c[w:] - self.c[:-w]
        g = self.g[w:] - self.g[:-w]
        cpg = self.cg[w - 1:self.n] - self.cg[:self.n - w + 1]
        ok = np.ones(len(c), dtype=bool)
        if "gc" in crit:
            op, thr = crit["gc"]
            t = Fraction(str(thr))
            lhs = (c + g) * t.denominator
            rhs = t.numerator * w
            ok &= (lhs >= rhs) if op == ">=" else (lhs > rhs)
        if "oe" in crit:
            op, thr = crit["oe"]
            t = Fraction(str(thr))
            lhs = cpg * w * t.denominator
            rhs = t.numerator * c * g
            nz = (c * g) > 0
            ok &= nz & ((lhs >= rhs) if op == ">=" else (lhs > rhs))
        delta = np.zeros(self.n + 1, dtype=np.int32)
        starts = np.nonzero(ok)[0]
        delta[starts] += 1          # starts are distinct, so plain indexing is exact
        delta[starts + w] -= 1
        return np.cumsum(delta[:-1]) > 0


def main():
    fasta, runs_yaml, outdir = sys.argv[1:4]
    pairs = [a.split("=", 1) for a in sys.argv[4:]]
    runs = yaml.safe_load(open(runs_yaml))
    seqs = {k: Seq(v) for k, v in read_fasta(fasta).items()}
    os.makedirs(os.path.join(outdir, "islands"), exist_ok=True)

    masks = {}
    unions = {}
    summary = []
    for run, path in pairs:
        spec = runs[run]
        crit = spec.get("criteria") or {}
        scale_gc = 100.0 if spec["format"] in PERCENT_GC else 1.0
        mask = {k: np.zeros(s.n, dtype=bool) for k, s in seqs.items()}
        lengths = []
        stats = dict(n=0, bp=0, with_n=0, starts_cg=0, ends_cg=0, fail_length=0, fail_gc=0, fail_oe=0,
                     fail_any=0, diff_length=0, diff_gc=0, diff_oe=0, diff_cpg=0, checked_gc=0,
                     checked_oe=0, checked_cpg=0, checked_length=0, unknown_chrom=0, out_of_range=0)
        rows_out = gzip.open(os.path.join(outdir, "islands", f"{run}.tsv.gz"), "wt")
        rows_out.write("chrom\tstart\tend\tL\tC\tG\tCpG\tACGT\tgc\toe\tfail\tprinted_length\tprinted_gc\tprinted_oe\tprinted_cpg\n")
        with open(path) as f:
            next(f)
            for line in f:
                chrom, start, end, p_len, p_gc, p_oe, p_cpg = line.rstrip("\n").split("\t")
                start, end = int(start), int(end)
                if chrom not in seqs:
                    stats["unknown_chrom"] += 1
                    continue
                s = seqs[chrom]
                if not (0 <= start < end <= s.n):
                    stats["out_of_range"] += 1
                    continue
                L = end - start
                c, g, cpg, acgt = s.counts(start, end)
                # Basis of length, GC and O/E: the interval length, or (basis: acgt in
                # runs.yaml, for tools that document it) the number of A, C, G and T.
                Lb = acgt if spec.get("basis") == "acgt" else L
                gc = (c + g) / Lb if Lb else 0.0
                oe = cpg * Lb / (c * g) if c * g else 0.0
                fails = []
                if "length" in crit and not passes(crit["length"][0], Lb, 1, crit["length"][1]):
                    fails.append("length")
                if "gc" in crit and not (Lb and passes(crit["gc"][0], c + g, Lb, crit["gc"][1])):
                    fails.append("gc")
                if "oe" in crit and not (c * g and passes(crit["oe"][0], cpg * Lb, c * g, crit["oe"][1])):
                    fails.append("oe")
                stats["n"] += 1
                stats["bp"] += L
                lengths.append(L)
                stats["with_n"] += acgt < L
                stats["starts_cg"] += s.s[start:start + 2] == "CG"
                stats["ends_cg"] += s.s[end - 2:end] == "CG"
                for k in fails:
                    stats["fail_" + k] += 1
                stats["fail_any"] += bool(fails)
                for key, printed, exact, scale in (("length", p_len, Lb, 1.0), ("gc", p_gc, gc, scale_gc),
                                                   ("oe", p_oe, oe, 1.0), ("cpg", p_cpg, cpg, 1.0)):
                    d = printed_differs(printed, exact, scale)
                    if d is not None:
                        stats["checked_" + key] += 1
                        stats["diff_" + key] += d
                mask[chrom][start:end] = True
                rows_out.write(f"{chrom}\t{start}\t{end}\t{L}\t{c}\t{g}\t{cpg}\t{acgt}\t{gc:.6f}\t{oe:.6f}\t"
                               f"{','.join(fails) or '.'}\t{p_len}\t{p_gc}\t{p_oe}\t{p_cpg}\n")
        rows_out.close()
        masks[run] = mask

        cover = {}
        for ref, crit_ref in REFERENCES.items():
            if ref not in unions:
                unions[ref] = {k: sq.window_union(200, crit_ref) for k, sq in seqs.items()}
            u = unions[ref]
            ub = sum(int(u[k].sum()) for k in seqs)
            both = sum(int((u[k] & mask[k]).sum()) for k in seqs)
            mb = sum(int(mask[k].sum()) for k in seqs)
            cover[ref] = (both / ub if ub else None, both / mb if mb else None)

        lengths = np.array(lengths) if lengths else np.array([0])
        n = max(stats["n"], 1)
        log = os.path.join(os.path.dirname(os.path.dirname(path)), "logs", f"{run}.log")
        failed = os.path.exists(log) and "TOOL FAILED" in open(log, errors="replace").read()
        row = {
            "run": run, "tool": spec["tool"], "defaults": "yes" if spec.get("defaults") else "no",
            "status": "FAILED" if failed else "ok",
            "islands": stats["n"], "bp": stats["bp"],
            "len_min": int(lengths.min()), "len_median": float(np.median(lengths)), "len_max": int(lengths.max()),
            "with_N": stats["with_n"], "starts_CG": f"{stats['starts_cg'] / n:.3f}", "ends_CG": f"{stats['ends_cg'] / n:.3f}",
            "fail_own_length": stats["fail_length"], "fail_own_gc": stats["fail_gc"], "fail_own_oe": stats["fail_oe"],
            "fail_own_any": stats["fail_any"],
            "printed_length_wrong": f"{stats['diff_length']}/{stats['checked_length']}",
            "printed_gc_wrong": f"{stats['diff_gc']}/{stats['checked_gc']}",
            "printed_oe_wrong": f"{stats['diff_oe']}/{stats['checked_oe']}",
            "printed_cpg_wrong": f"{stats['diff_cpg']}/{stats['checked_cpg']}",
            **{f"{ref}_covered": (f"{v[0]:.4f}" if v[0] is not None else ".") for ref, v in cover.items()},
            **{f"bp_in_{ref}": (f"{v[1]:.4f}" if v[1] is not None else ".") for ref, v in cover.items()},
            "unknown_chrom": stats["unknown_chrom"], "out_of_range": stats["out_of_range"],
        }
        summary.append(row)

    with open(os.path.join(outdir, "summary.tsv"), "w") as o:
        o.write("\t".join(summary[0]) + "\n")
        for r in summary:
            o.write("\t".join(str(v) for v in r.values()) + "\n")

    names = [r for r, _ in pairs]
    packed = {r: np.concatenate([np.packbits(masks[r][k]) for k in sorted(seqs)]) for r in names}
    with open(os.path.join(outdir, "jaccard.tsv"), "w") as o:
        o.write("run\t" + "\t".join(names) + "\n")
        for a in names:
            vals = []
            for b in names:
                inter = int(np.bitwise_count(packed[a] & packed[b]).sum())
                union = int(np.bitwise_count(packed[a] | packed[b]).sum())
                vals.append(f"{inter / union:.3f}" if union else ".")
            o.write(a + "\t" + "\t".join(vals) + "\n")


if __name__ == "__main__":
    main()
