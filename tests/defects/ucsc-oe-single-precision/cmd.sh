# hg38 chr5:56,397,517-56,398,365 (uppercased). cpg_lh reports an island whose obs/exp is exactly 0.6,
# although its usage text requires ">0.6 ratio"; cpgisle (exact ratio, > 0.6) reports none.
echo "cpg_lh (1-based start):"; "$CPG_LH" input.fa
echo "cpgisle detect ucsc (0-based):"; "$CPGISLE" detect ucsc -q --mask none -f tsv input.fa | grep -v '^#' || echo "(none)"
python3 -I - input.fa <<'PY'
import struct, sys
from fractions import Fraction
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
r = s[300:549]; L, c, g, k = len(r), r.count("C"), r.count("G"), r.count("CG")
print(f"island [300,549): length {L}, C {c}, G {g}, CpG {k}; exact obs/exp CpG*L/(C*G) = {Fraction(k * L, c * g)}")
f32 = struct.unpack("f", struct.pack("f", k / ((c * g) / L)))[0]
print(f"the same ratio rounded to single precision: {f32!r} (> 0.6: {f32 > 0.6})")
PY
