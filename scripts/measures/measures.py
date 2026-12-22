#!/usr/bin/env python3
"""Per-island quality measures, computed from the FASTA alone.

Usage:
  measures.py seq     [--only=FAMILY] GENOME.fa REGEX OUT.tsv RUN=ISLANDS.tsv...
  measures.py kmer    GENOME.fa REGEX K OUT.tsv RUN=ISLANDS.tsv...
  measures.py shuffle GENOME.fa REGEX WINDOW SEED OUT.fa
  measures.py where   GENOME.fa CHROM START END K
  measures.py selftest

GENOME.fa: the assembly (soft-masked or not; the measures read it without
case, the soft-masked fraction reads the case). REGEX: the sequences whose
islands are measured (full match; the primary chromosomes). ISLANDS.tsv: a
cpgisle `-f tsv` table (0-based half-open). Rows on other sequences are
skipped. Bases other than A, C, G, T (any case) count as N.

`seq` writes one row per island and run (--only: one family, `soft`,
`flank`, `complexity` or `spacing`, or `none`, to time them; definitions in
reports/island-measures.md, section "Measures"):
  soft_frac          lowercase bases / length (reference, not a candidate)
  flank_*            CpG density and obs/exp of the island against its 2 kb
                     flanks (clipped at sequence ends; N bases left out)
  ent2, ent3, ent4   Shannon entropy (bits) of the island's overlapping
                     2-, 3- and 4-mers without N
  dust_max, dust_mean the DUST triplet score of each 64-bp window of the
                     island (step 1), maximum and mean
  cpg_cv, cpg_gap    coefficient of variation of the distances between
                     neighbouring CpGs, and their maximum over the median
  cmi                cumulative mutual information of Su et al. 2010 (M = 50)
`kmer` writes the genome-wide copy number of the island's canonical k-mers
(sequences named *_alt, *_fix or *_hap left out of the counts) and, per
copy-number threshold T, how many island bases a k-mer of count >= T covers
and how many of those are soft-masked.
`where` prints, for the k-mers of one region, how many occur 1, 2, ... times
in the assembly (same sequences as `kmer`) and where the copies of up to 12
of the k-mers that occur twice lie.
`shuffle` writes the REGEX sequences with each N-free stretch of each
window of WINDOW bp shuffled so that its dinucleotide counts are kept
(Altschul and Erickson 1985, by a random Eulerian walk); N bases stay.
"""

import math
import mmap
import re
import sys

import numpy as np
from numba import njit

FLANK = 2000          # bp on each side
FLANK_MIN = 500       # ACGT bases a flank needs (pooled, or one side for *_max)
DUST_W = 64           # window of the DUST score
CMI_M = 50            # maximum distance of the cumulative mutual information
KMER_T = (2, 5, 10, 50)
COUNT_EXCLUDE = re.compile(r".*_(alt|fix|hap\d*)$")

LUT = np.full(256, 4, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i
    LUT[b + 32] = i
LOWER = np.zeros(256, dtype=np.uint8)
for b in b"acgtnrykmswbdhv":
    LOWER[b] = 1


# ---------------------------------------------------------------- input

def records(path, keep=None):
    """(name, bytes without newlines) of each FASTA record, in file order."""
    with open(path, "rb") as f:
        mm = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        heads = [m.start() for m in re.finditer(rb"^>", mm, re.M)] + [len(mm)]
        for a, b in zip(heads, heads[1:]):
            nl = mm.find(b"\n", a, b)
            name = mm[a + 1:nl].split()[0].decode()
            if keep is not None and not keep(name):
                continue
            yield name, mm[nl + 1:b].translate(None, b"\r\n")
        mm.close()


def read_islands(pairs, regex):
    """{chrom: [(run, row dict)]} of the islands on sequences matching regex."""
    out = {}
    for run, path in pairs:
        cols = None
        with open(path) as f:
            for line in f:
                if line.startswith("##"):
                    continue
                if line.startswith("#"):
                    cols = line[1:].rstrip("\n").split("\t")
                    continue
                p = line.rstrip("\n").split("\t")
                if not regex.fullmatch(p[0]):
                    continue
                out.setdefault(p[0], []).append((run, dict(zip(cols, p))))
    return out


def chrom_arrays(rows):
    starts = np.array([int(r["start"]) for _, r in rows], dtype=np.int64)
    ends = np.array([int(r["end"]) for _, r in rows], dtype=np.int64)
    return starts, ends


# ---------------------------------------------------------------- seq

@njit(cache=True)
def _count(codes, a, b):
    """ACGT, C, G and CpG counts in [a, b)."""
    n = c = g = cg = 0
    for i in range(a, b):
        x = codes[i]
        if x < 4:
            n += 1
            if x == 1:
                c += 1
                if i + 1 < b and codes[i + 1] == 2:
                    cg += 1
            elif x == 2:
                g += 1
    return n, c, g, cg


@njit(cache=True)
def _entropy(codes, a, b, k, counts):
    counts[:] = 0
    tot = 0
    for i in range(a, b - k + 1):
        v = 0
        ok = True
        for j in range(k):
            x = codes[i + j]
            if x > 3:
                ok = False
                break
            v = v * 4 + x
        if ok:
            counts[v] += 1
            tot += 1
    if tot == 0:
        return np.nan
    h = 0.0
    for v in range(counts.size):
        if counts[v] > 0:
            p = counts[v] / tot
            h -= p * math.log2(p)
    return h


@njit(cache=True)
def _dust(codes, a, b, w):
    """Max and mean over the w-bp windows of [a, b) (step 1; one window if
    shorter) of sum_t c_t (c_t - 1) / 2 / (l - 1), l = triplets without N."""
    tri = np.full(b - a, -1, dtype=np.int64)
    for i in range(a, b - 2):
        x, y, z = codes[i], codes[i + 1], codes[i + 2]
        if x < 4 and y < 4 and z < 4:
            tri[i - a] = x * 16 + y * 4 + z
    L = b - a
    nt = max(L - w, 0) + 1          # windows
    span = min(w, L) - 2            # triplet starts per window
    if span < 2:
        return np.nan, np.nan
    c = np.zeros(64, dtype=np.int64)
    pairs = 0
    l = 0
    for j in range(span):
        t = tri[j]
        if t >= 0:
            pairs += c[t]
            c[t] += 1
            l += 1
    best = -1.0
    tot = 0.0
    nwin = 0
    for s in range(nt):
        if s > 0:
            t = tri[s - 1]
            if t >= 0:
                c[t] -= 1
                pairs -= c[t]
                l -= 1
            t = tri[s + span - 1]
            if t >= 0:
                pairs += c[t]
                c[t] += 1
                l += 1
        if l >= 2:
            sc = pairs / (l - 1)
            tot += sc
            nwin += 1
            if sc > best:
                best = sc
    if nwin == 0:
        return np.nan, np.nan
    return best, tot / nwin


@njit(cache=True)
def _spacing(codes, a, b, m):
    """CV of the distances between neighbouring CpGs (no N between them), the
    maximum over the median, and the two sums of the CMI: A = sum p ln p and
    B = sum p, p = f_k / length, k = bases between the two CpGs, k <= m."""
    pos = np.empty(b - a, dtype=np.int64)
    npos = 0
    lastn = -1
    d = np.empty(b - a, dtype=np.int64)
    nd = 0
    f = np.zeros(m + 1, dtype=np.int64)
    prev = -1
    for i in range(a, b):
        if codes[i] > 3:
            lastn = i
            continue
        if codes[i] == 1 and i + 1 < b and codes[i + 1] == 2:
            if prev >= 0 and lastn < prev:
                dist = i - prev
                d[nd] = dist
                nd += 1
                k = dist - 2
                if k <= m:
                    f[k] += 1
            prev = i
            pos[npos] = i
            npos += 1
    cv = gap = np.nan
    if nd >= 2:
        x = d[:nd].astype(np.float64)
        mu = x.mean()
        cv = x.std() / mu
        gap = x.max() / np.median(x)
    L = b - a
    A = 0.0
    B = 0.0
    for k in range(m + 1):
        if f[k] > 0:
            p = f[k] / L
            A += p * math.log(p)
            B += p
    return npos, cv, gap, A, B


@njit(cache=True)
def _seq_measures(codes, lower, starts, ends, flank, flank_min, w, m, flags):
    n = starts.size
    out = np.full((n, 17), np.nan)
    c16 = np.zeros(16, dtype=np.int64)
    c64 = np.zeros(64, dtype=np.int64)
    c256 = np.zeros(256, dtype=np.int64)
    L = codes.size
    for j in range(n):
        a, b = starts[j], ends[j]
        na, ca, ga, cga = _count(codes, a, b)
        out[j, 1] = cga
        dens = cga / na if na > 0 else np.nan
        oe = cga * na / (ca * ga) if ca * ga > 0 else np.nan
        out[j, 16] = oe
        if flags & 1:
            soft = 0
            for i in range(a, b):
                soft += lower[i]
            out[j, 0] = soft / (b - a)
        if flags & 2:
            _flank(codes, a, b, L, flank, flank_min, dens, oe, out[j])
        if flags & 4:
            out[j, 7] = _entropy(codes, a, b, 2, c16)
            out[j, 8] = _entropy(codes, a, b, 3, c64)
            out[j, 9] = _entropy(codes, a, b, 4, c256)
            dmax, dmean = _dust(codes, a, b, w)
            out[j, 10] = dmax
            out[j, 11] = dmean
        if flags & 8:
            npos, cv, gap, A, B = _spacing(codes, a, b, m)
            out[j, 12] = cv
            out[j, 13] = gap
            out[j, 14] = A
            out[j, 15] = B
    return out


@njit(cache=True)
def _flank(codes, a, b, L, flank, flank_min, dens, oe, o):
    la, lb = max(0, a - flank), a
    ra, rb = b, min(L, b + flank)
    nl, cl, gl, cgl = _count(codes, la, lb)
    nr, cr, gr, cgr = _count(codes, ra, rb)
    nf, cf, gf, cgf = nl + nr, cl + cr, gl + gr, cgl + cgr
    o[2] = nf
    if nf >= flank_min:
        fd = (cgf + 0.5) / nf
        o[3] = cgf / nf
        o[4] = math.log2(dens / fd) if dens > 0 else np.nan
        if cf * gf > 0:
            o[5] = oe - cgf * nf / (cf * gf)
    side = -1.0
    if nl >= flank_min:
        side = (cgl + 0.5) / nl
    if nr >= flank_min:
        side = max(side, (cgr + 0.5) / nr)
    if side > 0 and dens > 0:
        o[6] = math.log2(dens / side)


@njit(cache=True)
def _cpg_pairs(codes):
    """CpG dinucleotides and ACGT-ACGT dinucleotide positions."""
    cg = tot = 0
    for i in range(codes.size - 1):
        x, y = codes[i], codes[i + 1]
        if x < 4 and y < 4:
            tot += 1
            if x == 1 and y == 2:
                cg += 1
    return cg, tot


SEQ_COLS = ["soft_frac", "cpg_here", "flank_acgt", "flank_dens", "flank_cpg_lr", "flank_oe_diff",
            "flank_cpg_lr_max", "ent2", "ent3", "ent4", "dust_max", "dust_mean", "cpg_cv", "cpg_gap",
            "cmi_A", "cmi_B", "oe_here"]
BASE_COLS = ["length", "n", "cpg", "gc_fraction", "cpg_fraction", "obs_exp", "score", "p_value"]


FAMILY_FLAGS = {"all": 15, "none": 0, "soft": 1, "flank": 2, "complexity": 4, "spacing": 8}


def cmd_seq(fa, regex, out, pairs, flags=15):
    rx = re.compile(regex)
    isl = read_islands(pairs, rx)
    cg_all = tot_all = 0
    results = []
    for name, seq in records(fa, keep=lambda n: not COUNT_EXCLUDE.fullmatch(n)):
        b = np.frombuffer(seq, dtype=np.uint8)
        codes = LUT[b]
        cg, tot = _cpg_pairs(codes)
        cg_all += cg
        tot_all += tot
        rows = isl.pop(name, None)
        if not rows:
            continue
        starts, ends = chrom_arrays(rows)
        res = _seq_measures(codes, LOWER[b], starts, ends, FLANK, FLANK_MIN, DUST_W, CMI_M, flags)
        results.append((name, rows, res))
    if isl:
        sys.exit(f"sequences with islands not in {fa}: {sorted(isl)[:5]}")
    p_cg = cg_all / tot_all
    bad = 0
    with open(out, "w") as f:
        f.write(f"## p_cg\t{p_cg:.6f}\n")
        f.write("\t".join(["run", "chrom", "start", "end"] + BASE_COLS + [c for c in SEQ_COLS if not c.startswith("cmi_")] + ["cmi"]) + "\n")
        for name, rows, res in results:
            for (run, r), v in zip(rows, res):
                if int(r["cpg"]) != int(v[1]):
                    bad += 1
                cmi = v[14] - 2 * math.log(p_cg) * v[15]
                vals = [fmt(x) for c, x in zip(SEQ_COLS, v) if not c.startswith("cmi_")]
                f.write("\t".join([run, name, r["start"], r["end"]] + [r.get(c, ".") for c in BASE_COLS] + vals + [fmt(cmi)]) + "\n")
    if bad:
        sys.exit(f"{bad} islands whose CpG count differs from the table: coordinates do not fit {fa}")
    print(f"p_cg {p_cg:.6f}", file=sys.stderr)


def fmt(x):
    return "nan" if x != x else f"{x:.6g}"


# ---------------------------------------------------------------- kmer

@njit(cache=True)
def _canon(codes, k):
    """Canonical k-mer code at each start (both strands, the smaller), and
    whether the k-mer has no N."""
    n = codes.size - k + 1
    out = np.zeros(max(n, 0), dtype=np.uint64)
    ok = np.zeros(max(n, 0), dtype=np.bool_)
    if n <= 0:
        return out, ok
    mask = (np.uint64(1) << np.uint64(2 * k)) - np.uint64(1)
    shift = np.uint64(2 * (k - 1))
    fw = np.uint64(0)
    rc = np.uint64(0)
    run = 0
    for i in range(codes.size):
        x = codes[i]
        if x > 3:
            run = 0
            fw = np.uint64(0)
            rc = np.uint64(0)
            continue
        fw = ((fw << np.uint64(2)) | np.uint64(x)) & mask
        rc = (rc >> np.uint64(2)) | (np.uint64(3 - x) << shift)
        run += 1
        if run >= k:
            s = i - k + 1
            out[s] = fw if fw < rc else rc
            ok[s] = True
    return out, ok


@njit(cache=True)
def _mark(starts, ends, k, n):
    m = np.zeros(n, dtype=np.bool_)
    for j in range(starts.size):
        for i in range(starts[j], ends[j] - k + 1):
            if i < n:
                m[i] = True
    return m


@njit(cache=True)
def _island_kmer(cnt, ok, lower, starts, ends, k, ts):
    """Per island: median count, mean log10 count, and per threshold T the
    fraction of k-mers with count >= T, island bases covered by such a k-mer,
    and those of them that are lowercase."""
    nt = ts.size
    out = np.full((starts.size, 2 + 3 * nt), np.nan)
    for j in range(starts.size):
        a, b = starts[j], ends[j]
        nk = 0
        vals = np.empty(max(b - a - k + 1, 0), dtype=np.float64)
        for i in range(a, b - k + 1):
            if ok[i]:
                vals[nk] = cnt[i]
                nk += 1
        if nk > 0:
            v = vals[:nk]
            out[j, 0] = np.median(v)
            out[j, 1] = np.log10(v).mean()
        for t in range(nt):
            cov = np.zeros(b - a, dtype=np.bool_)
            hi = 0
            for i in range(a, b - k + 1):
                if ok[i] and cnt[i] >= ts[t]:
                    hi += 1
                    for q in range(i, i + k):
                        cov[q - a] = True
            both = 0
            ncov = 0
            for q in range(b - a):
                if cov[q]:
                    ncov += 1
                    both += lower[a + q]
            out[j, 2 + 3 * t] = hi / nk if nk > 0 else np.nan
            out[j, 3 + 3 * t] = ncov
            out[j, 4 + 3 * t] = both
    return out


CHUNK = 1 << 25


def cmd_kmer(fa, regex, k, out, pairs):
    rx = re.compile(regex)
    isl = read_islands(pairs, rx)
    # Pass 1: the canonical k-mers that occur in an island.
    parts = []
    for name, seq in records(fa, keep=lambda n: n in isl):
        codes = LUT[np.frombuffer(seq, dtype=np.uint8)]
        starts, ends = chrom_arrays(isl[name])
        c, ok = _canon(codes, k)
        m = _mark(starts, ends, k, c.size) & ok
        parts.append(np.unique(c[m]))
    U = np.unique(np.concatenate(parts))
    del parts
    print(f"{U.size} distinct island k-mers (k = {k})", file=sys.stderr)
    # Pass 2: their counts over the whole assembly (both strands).
    counts = np.zeros(U.size, dtype=np.int64)
    counted = 0
    for name, seq in records(fa, keep=lambda n: not COUNT_EXCLUDE.fullmatch(n)):
        codes = LUT[np.frombuffer(seq, dtype=np.uint8)]
        for a in range(0, max(codes.size - k + 1, 0), CHUNK):
            c, ok = _canon(codes[a:a + CHUNK + k - 1], k)
            c = np.sort(c[ok])
            counted += c.size
            idx = np.searchsorted(U, c)
            idx[idx == U.size] = 0
            u, n = np.unique(idx[U[idx] == c], return_counts=True)
            counts[u] += n
    print(f"{counted} k-mers counted", file=sys.stderr)
    # Pass 3: per island.
    ts = np.array(KMER_T, dtype=np.int64)
    cols = ["kmer_med", "kmer_logmean"]
    for t in KMER_T:
        cols += [f"kfrac_{t}", f"kcov_{t}", f"kcov_soft_{t}"]
    with open(out, "w") as f:
        f.write(f"## k\t{k}\n## kmers_counted\t{counted}\n")
        f.write("\t".join(["run", "chrom", "start", "end"] + cols) + "\n")
        for name, seq in records(fa, keep=lambda n: n in isl):
            b = np.frombuffer(seq, dtype=np.uint8)
            c, ok = _canon(LUT[b], k)
            rows = isl[name]
            starts, ends = chrom_arrays(rows)
            ok &= _mark(starts, ends, k, c.size)
            cnt = np.zeros(c.size, dtype=np.int64)
            cnt[ok] = counts[np.searchsorted(U, c[ok])]
            del c
            res = _island_kmer(cnt, ok, LOWER[b], starts, ends, k, ts)
            for (run, r), v in zip(rows, res):
                f.write("\t".join([run, name, r["start"], r["end"]] + [fmt(x) for x in v]) + "\n")


# ---------------------------------------------------------------- shuffle

@njit(cache=True)
def _euler_shuffle(s):
    """A uniformly random sequence with the dinucleotide counts, first and
    last letter of s (codes 0..3, len >= 3), by a random Eulerian walk:
    random last exits forming a tree towards the last letter, the other
    exits in random order (Kandel et al. 1996)."""
    n = s.size
    deg = np.zeros(4, dtype=np.int64)
    for i in range(n - 1):
        deg[s[i]] += 1
    off = np.zeros(5, dtype=np.int64)
    for v in range(4):
        off[v + 1] = off[v] + deg[v]
    tgt = np.empty(n - 1, dtype=np.uint8)
    fill = off[:4].copy()
    for i in range(n - 1):
        v = s[i]
        tgt[fill[v]] = s[i + 1]
        fill[v] += 1
    last = s[n - 1]
    choice = np.zeros(4, dtype=np.int64)
    while True:
        for v in range(4):
            if v != last and deg[v] > 0:
                choice[v] = off[v] + np.random.randint(0, deg[v])
        good = True
        for v in range(4):
            if v == last or deg[v] == 0:
                continue
            u = v
            steps = 0
            while u != last:
                u = tgt[choice[u]]
                steps += 1
                if steps > 4:
                    good = False
                    break
            if not good:
                break
        if good:
            break
    for v in range(4):
        if deg[v] == 0:
            continue
        hi = off[v + 1] - 1
        if v != last:
            c = choice[v]
            tgt[c], tgt[hi] = tgt[hi], tgt[c]
            hi -= 1
        for i in range(hi, off[v], -1):
            j = np.random.randint(off[v], i + 1)
            tgt[i], tgt[j] = tgt[j], tgt[i]
    out = np.empty(n, dtype=np.uint8)
    ptr = off[:4].copy()
    cur = s[0]
    out[0] = cur
    for i in range(1, n):
        nxt = tgt[ptr[cur]]
        ptr[cur] += 1
        out[i] = nxt
        cur = nxt
    return out


@njit(cache=True)
def _seed(x):
    np.random.seed(x)


@njit(cache=True)
def _shuffle_windows(codes, w):
    L = codes.size
    for w0 in range(0, L, w):
        w1 = min(L, w0 + w)
        i = w0
        while i < w1:
            if codes[i] > 3:
                i += 1
                continue
            j = i
            while j < w1 and codes[j] < 4:
                j += 1
            if j - i >= 3:
                codes[i:j] = _euler_shuffle(codes[i:j].copy())
            i = j


LETTERS = np.frombuffer(b"ACGTN", dtype=np.uint8)


def cmd_shuffle(fa, regex, window, seed, out):
    rx = re.compile(regex)
    with open(out, "wb") as f:
        for idx, (name, seq) in enumerate(records(fa, keep=lambda n: rx.fullmatch(n) is not None)):
            b = np.frombuffer(seq, dtype=np.uint8)
            codes = LUT[b]
            _seed(seed * 1000 + idx)
            _shuffle_windows(codes, window)
            s = np.where(codes < 4, LETTERS[np.minimum(codes, 4)], b).tobytes()
            f.write(b">" + name.encode() + b"\n")
            f.write(b"\n".join(s[i:i + 60] for i in range(0, len(s), 60)) + b"\n")


def cmd_where(fa, chrom, start, end, k):
    seq = next(s for n, s in records(fa, keep=lambda n: n == chrom))
    c, ok = _canon(LUT[np.frombuffer(seq, dtype=np.uint8)], k)
    U = np.unique(c[start:end - k + 1][ok[start:end - k + 1]])
    counts = np.zeros(U.size, dtype=np.int64)
    where = {}
    for name, seq in records(fa, keep=lambda n: not COUNT_EXCLUDE.fullmatch(n)):
        c, ok = _canon(LUT[np.frombuffer(seq, dtype=np.uint8)], k)
        idx = np.searchsorted(U, c)
        idx[idx == U.size] = 0
        for p in np.where(ok & (U[idx] == c))[0]:
            counts[idx[p]] += 1
            where.setdefault(int(idx[p]), []).append(f"{name}:{p}")
    print(f"{U.size} distinct {k}-mers in {chrom}:{start}-{end}")
    v, n = np.unique(np.minimum(counts, 6), return_counts=True)
    print("copies\tk-mers\n" + "\n".join(f"{'6+' if a == 6 else a}\t{b}" for a, b in zip(v, n)))
    print("k-mers with 2 copies, where:")
    for i in [i for i in range(U.size) if counts[i] == 2][:12]:
        print("  " + " ".join(where[i]))


# ---------------------------------------------------------------- selftest

def selftest():
    rng = np.random.default_rng(7)
    _seed(11)
    for n in (3, 4, 10, 100, 5000):
        for _ in range(200 if n < 1000 else 5):
            p = rng.dirichlet(np.ones(4))
            s = rng.choice(4, size=n, p=p).astype(np.uint8)
            t = _euler_shuffle(s.copy())
            assert t[0] == s[0] and t[-1] == s[-1]
            d1 = np.bincount(s[:-1] * 4 + s[1:], minlength=16)
            d2 = np.bincount(t[:-1] * 4 + t[1:], minlength=16)
            assert (d1 == d2).all(), (s, t)
    # Uniformity on a small case: every sequence with the doublets, first and
    # last letter of ACAGACGA comes up about equally often.
    s = LUT[np.frombuffer(b"ACAGACGA", dtype=np.uint8)]
    seen = {}
    for _ in range(20000):
        t = _euler_shuffle(s.copy()).tobytes()
        seen[t] = seen.get(t, 0) + 1
    v = np.array(list(seen.values()))
    assert v.min() > 0.8 * v.mean() and v.max() < 1.2 * v.mean(), seen
    # Windows: N kept, dinucleotides per window kept.
    raw = rng.choice(np.frombuffer(b"ACGTN", dtype=np.uint8), size=20000, p=[.24, .24, .24, .24, .04])
    codes = LUT[raw]
    ref = codes.copy()
    _shuffle_windows(codes, 1000)
    assert ((ref == 4) == (codes == 4)).all()
    for w0 in range(0, codes.size, 1000):
        a, b = ref[w0:w0 + 1000], codes[w0:w0 + 1000]
        ok = (a[:-1] < 4) & (a[1:] < 4)
        d1 = np.bincount((a[:-1] * 4 + a[1:])[ok], minlength=16)
        ok2 = (b[:-1] < 4) & (b[1:] < 4)
        d2 = np.bincount((b[:-1] * 4 + b[1:])[ok2], minlength=16)
        assert (d1 == d2).all()
    # k-mer codes: canonical of a sequence and its reverse complement agree.
    s = rng.choice(4, size=500).astype(np.uint8)
    rc = (3 - s)[::-1].copy()
    c1, _ = _canon(s, 15)
    c2, _ = _canon(rc, 15)
    assert (c1 == c2[::-1]).all()
    # DUST: a homopolymer window scores (l - 1) l / 2 / (l - 1) = 31 for l = 62.
    hp = np.zeros(64, dtype=np.uint8)
    assert abs(_dust(hp, 0, 64, 64)[0] - 31.0) < 1e-9
    print("selftest ok", file=sys.stderr)


def main(argv):
    if not argv:
        sys.exit(__doc__)
    cmd = argv[0]
    if cmd == "seq":
        flags = 15
        if argv[1].startswith("--only="):
            flags = FAMILY_FLAGS[argv[1].split("=", 1)[1]]
            argv = argv[1:]
        cmd_seq(argv[1], argv[2], argv[3], [a.split("=", 1) for a in argv[4:]], flags)
    elif cmd == "kmer":
        cmd_kmer(argv[1], argv[2], int(argv[3]), argv[4], [a.split("=", 1) for a in argv[5:]])
    elif cmd == "shuffle":
        cmd_shuffle(argv[1], argv[2], int(argv[3]), int(argv[4]), argv[5])
    elif cmd == "where":
        cmd_where(argv[1], argv[2], int(argv[3]), int(argv[4]), int(argv[5]))
    elif cmd == "selftest":
        selftest()
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
