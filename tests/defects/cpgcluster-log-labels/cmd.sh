# CpGcluster.pl's log on a sequence with 100 N: "Length" and "Length without Ns" are swapped.
t=$(mktemp -d); mkdir "$t/in"; cp input.fa "$t/in/x.fa"
(cd "$t" && "$PERL" "$CPGCLUSTER_PL" "$t/in" 50 1E-5 > /dev/null 2>&1)
grep '^Length' "$t/in/x_p50_CpGcluster.txt-log.txt"
rm -rf "$t"
python3 -I - input.fa <<'PY'
import sys
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
print(f"recomputed: length {len(s)}, N {s.count('N')}, length without N {len(s) - s.count('N')}")
PY
