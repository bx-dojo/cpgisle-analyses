#!/usr/bin/env python3
"""Diagrams and examples that explain the copy number of an island.

Usage: explain.py OUTDIR SEQ.tsv KMER.tsv REF.bed SET RUN CHROM:START-END ...

OUTDIR gets
  copies_places.svg   a unique and a repeated island: the places of their sequence
  copies_median.svg   from the words of an island to the median, on GENOME below;
                      every count in it is computed here, by the definition of
                      measures.py (both strands, one count per position)
  examples.tsv        real islands of RUN (0-based, half-open): copy number, share
                      of their words with at least 5 and 50 copies, soft-masked
                      share, overlap with set SET of REF.bed

SEQ and KMER are the tables of `measures.py seq` and `measures.py kmer`.
Standard library only.
"""
import sys
from collections import Counter
from statistics import median

# A made-up genome: island A once, island B three times, the second time on
# the other strand. Found by a random search for a genome in which one word
# of each island also occurs elsewhere by chance.
GENOME = "GATAGGCGGACGCATAAATTGAACGTGCCCGTATTGACACTATACGGGCACGGATTAAAACGTGCCCGTAAC"
ISLAND_A, ISLAND_B = "GCGGACGCAT", "CGTGCCCGTA"

INK, MUTED, LINE = "#191919", "#666666", "#c3c2b7"
BLUE, ORANGE = "#257de0", "#f47230"  # as in mixtures.svg: low and high copy numbers
BLUE_BG, ORANGE_BG = "#d6e6fa", "#fde0d1"
SANS, MONO = "DejaVu Sans, Verdana, sans-serif", "DejaVu Sans Mono, Menlo, Consolas, monospace"


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def canonical(w):
    return min(w, revcomp(w))


def word_length(n):
    k = 1
    while 4 ** k < n:
        k += 1
    return k


class Svg:
    def __init__(self, w, h, label):
        self.w, self.h, self.label, self.out = w, h, label, []

    def rect(self, x, y, w, h, fill, stroke="none", sw=1.5, rx=3):
        self.out.append(f'<rect x="{x:g}" y="{y:g}" width="{w:g}" height="{h:g}" rx="{rx}" fill="{fill}" '
                        f'stroke="{stroke}" stroke-width="{sw}"/>')

    def line(self, x1, y1, x2, y2, col=LINE, sw=2):
        self.out.append(f'<line x1="{x1:g}" y1="{y1:g}" x2="{x2:g}" y2="{y2:g}" stroke="{col}" stroke-width="{sw}"/>')

    def arrow(self, x, y, w, col, back=False):
        """A thin arrow from x over w, pointing left if back."""
        a, b = (x + w, x) if back else (x, x + w)
        d = 5 if back else -5
        self.line(a, y, b, y, col, 1.5)
        self.out.append(f'<path d="M{b + d:g} {y - 4:g} L{b:g} {y:g} L{b + d:g} {y + 4:g}" fill="none" stroke="{col}" '
                        'stroke-width="1.5"/>')

    def text(self, x, y, s, size=13, col=INK, anchor="start", bold=False):
        weight = "bold" if bold else "normal"
        self.out.append(f'<text x="{x:g}" y="{y:g}" font-size="{size}" font-weight="{weight}" fill="{col}" '
                        f'text-anchor="{anchor}">{s}</text>')

    def letters(self, x, y, s, step, size=14):
        """Monospaced text with every letter centred in its own cell of width step."""
        xs = " ".join(f"{x + (i + 0.5) * step:g}" for i in range(len(s)))
        self.out.append(f'<text x="{xs}" y="{y:g}" font-family="{MONO}" font-size="{size}" fill="{INK}" '
                        f'text-anchor="middle">{s}</text>')

    def save(self, path):
        with open(path, "w") as f:
            f.write(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {self.w} {self.h}" width="{self.w}" '
                    f'height="{self.h}" role="img" aria-label="{self.label}" font-family="{SANS}">\n'
                    f'<rect width="{self.w}" height="{self.h}" fill="#ffffff"/>\n' + "\n".join(self.out) + "\n</svg>\n")


def places(path):
    s = Svg(750, 210, "A unique island has one place in the genome, a repeated island has several")
    rows = [("Unique island", "1 place: copy number 1", BLUE, BLUE_BG, [(330, False)], 0),
            ("Repeated island", "6 places: copy number 6", ORANGE, ORANGE_BG,
             [(40, False), (150, True), (290, False), (415, False), (540, True), (655, False)], 2)]
    for r, (name, note, col, bg, xs, own) in enumerate(rows):
        y = 58 + 92 * r
        s.text(10, y - 32, name, 14, bold=True)
        s.text(740, y - 32, note, 13, anchor="end")
        s.line(10, y, 740, y, LINE, 4)
        for i, (x, back) in enumerate(xs):
            s.rect(x, y - 11, 56, 22, col if i == own else bg, col)
            s.arrow(x + 12, y, 32, "#ffffff" if i == own else col, back)
    y = 195
    s.rect(10, y - 11, 28, 14, MUTED, MUTED)
    s.text(45, y, "the island", 12, MUTED)
    s.rect(135, y - 11, 28, 14, "#ffffff", MUTED)
    s.text(170, y, "the same sequence elsewhere", 12, MUTED)
    s.arrow(385, y - 4, 24, MUTED)
    s.text(416, y, "strand", 12, MUTED)
    s.line(480, y - 4, 508, y - 4, LINE, 4)
    s.text(515, y, "genome", 12, MUTED)
    s.save(path)


def median_figure(path):
    k = word_length(len(GENOME))
    words = [canonical(GENOME[i:i + k]) for i in range(len(GENOME) - k + 1)]
    count = Counter(words)
    find = lambda q: [i for i in range(len(GENOME) - len(q) + 1) if GENOME[i:i + len(q)] == q]
    a, b, brc = find(ISLAND_A), find(ISLAND_B), find(revcomp(ISLAND_B))
    assert (len(a), len(b), len(brc), k) == (1, 2, 1, 4)

    s = Svg(750, 432, "The words of two islands, how often each occurs in a small genome, and the median of the counts")
    step, x0, y = 10, 15, 62
    s.text(x0, 20, f"1. A made-up genome of {len(GENOME)} letters", 14, bold=True)
    for i, name, col, bg, back in ([(a[0], "island A", BLUE, BLUE_BG, False)]
                                   + [(i, "island B" if n == 0 else "copy", ORANGE, ORANGE_BG, False) for n, i in enumerate(b)]
                                   + [(i, "copy, other strand", ORANGE, ORANGE_BG, True) for i in brc]):
        w = len(ISLAND_A) * step
        s.rect(x0 + i * step, y - 15, w, 21, bg, col)
        s.text(x0 + i * step + w / 2, y - 21, name, 11, MUTED, "middle")
        s.arrow(x0 + i * step + 30, y + 14, w - 60, col, back)
    s.letters(x0, y, GENOME, step)

    s.text(x0, 112, f"2. All words of {k} letters, and how often each occurs in the genome (both strands)", 14, bold=True)
    result = {}
    cell, dy, top = 16, 23, 158
    for px, name, isl, start, col, bg in ((15, "Island A", ISLAND_A, a[0], BLUE, BLUE_BG),
                                          (395, "Island B", ISLAND_B, b[0], ORANGE, ORANGE_BG)):
        s.text(px, top, name, 13, bold=True)
        s.rect(px + 75, top - 16, len(isl) * cell, 22, bg, col)
        s.letters(px + 75, top, isl, cell, 15)
        s.text(px + 295, top, "times", 12, MUTED, "end")
        n = [count[words[start + i]] for i in range(len(isl) - k + 1)]
        for i, c in enumerate(n):
            yy = top + 28 + i * dy
            s.letters(px + 75 + i * cell, yy, isl[i:i + k], cell, 15)
            s.line(px + 75 + (i + k) * cell + 6, yy - 5, px + 272, yy - 5, "#e6e5de", 1)
            s.text(px + 295, yy, c, 14, anchor="end", bold=c != median(n))
        result[name] = n
    y3 = top + 28 + 7 * dy + 22
    s.text(x0, y3, "3. The counts in order; the middle one (the median) is the copy number", 14, bold=True)
    for px, name, col, bg in ((15, "Island A", BLUE, BLUE_BG), (395, "Island B", ORANGE, ORANGE_BG)):
        n = sorted(result[name])
        yy = y3 + 38
        s.text(px, yy, name, 13, bold=True)
        for i, c in enumerate(n):
            if i == len(n) // 2:
                s.rect(px + 75 + i * 24, yy - 17, 24, 24, bg, col)
            s.text(px + 87 + i * 24, yy, c, 14, anchor="middle", bold=i == len(n) // 2)
        s.text(px + 247, yy, f"copy number {median(n)}", 13)
    s.save(path)
    print(k, result, file=sys.stderr)


def rows(path, run, want):
    with open(path) as f:
        head = next(l for l in f if not l.startswith("##")).rstrip("\n").split("\t")
        for l in f:
            v = l.rstrip("\n").split("\t")
            if v[0] == run and (v[1], v[2], v[3]) in want:
                yield (v[1], v[2], v[3]), dict(zip(head, v))


def examples(path, seq, kmer, ref, setname, run, spans):
    want = [(c, *r.split("-")) for c, r in (s.split(":") for s in spans)]
    q, m = dict(rows(seq, run, want)), dict(rows(kmer, run, want))
    regions = [(v[0], int(v[1]), int(v[2])) for v in (l.rstrip("\n").split("\t") for l in open(ref)) if v[3] == setname]
    assert regions, f"no set {setname} in {ref}"
    with open(path, "w") as f:
        f.write("chrom\tstart\tend\tkmer_med\tkfrac_5\tkfrac_50\tsoft_frac\tconfirmed\n")
        for w in want:
            hit = any(c == w[0] and s < int(w[2]) and e > int(w[1]) for c, s, e in regions)
            f.write("\t".join([*w, m[w]["kmer_med"], f"{float(m[w]['kfrac_5']):.2f}", f"{float(m[w]['kfrac_50']):.2f}",
                               f"{float(q[w]['soft_frac']):.2f}", "yes" if hit else "no"]) + "\n")


if __name__ == "__main__":
    out, seq, kmer, ref, setname, run, *spans = sys.argv[1:]
    places(f"{out}/copies_places.svg")
    median_figure(f"{out}/copies_median.svg")
    examples(f"{out}/examples.tsv", seq, kmer, ref, setname, run, spans)
