# hg38 chr19:323,717-324,518 (uppercased). The segment [300,502) of this input has GC exactly 50%.
# cpg_lh does not report it (its usage text says ">50% GC"); the track description says "50% or greater".
echo "cpg_lh:"; "$CPG_LH" input.fa; echo "(end of cpg_lh output)"
echo "cpgisle detect ucsc, default GC > 0.5:"; "$CPGISLE" detect ucsc -q --mask none -f tsv input.fa | grep -v '^#' | cut -f1-3 || echo "(none)"
echo "cpgisle detect ucsc --min-gc 0.499:"; "$CPGISLE" detect ucsc -q --mask none -f tsv --min-gc 0.499 input.fa | grep -v '^#' | cut -f1-3
python3 -I - input.fa <<'PY'
import sys
from fractions import Fraction
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
r = s[300:502]; L, c, g, k = len(r), r.count("C"), r.count("G"), r.count("CG")
print(f"segment [300,502): length {L}, C+G {c + g}, GC {Fraction(c + g, L)}, obs/exp {k * L / (c * g):.4f}")
PY
