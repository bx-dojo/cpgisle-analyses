# Distance threshold at the median: CpGcluster.pl and cpgisle on the same input.
t=$(mktemp -d); mkdir "$t/in"; cp input.fa "$t/in/p06.fa"
for p in 49 50; do
  rm -f "$t"/in/p06_p*; (cd "$t" && "$PERL" "$CPGCLUSTER_PL" "$t/in" $p 1E-5 > /dev/null 2>&1)
  echo "CpGcluster.pl percentile $p (1-based From..To): $(sed -n 2p "$t/in/p06_p${p}_CpGcluster.txt" | cut -f2,3 | tr '\t' ' ')"
done
rm -rf "$t"
for p in 50 53; do
  echo "cpgisle --distance-percentile $p (0-based [start,end)): $("$CPGISLE" detect cpgcluster -q --distance-percentile $p input.fa | cut -f2,3 | tr '\t' ' ')"
done
python3 -I - input.fa <<'PY'
import sys
s = "".join(l.strip() for l in open(sys.argv[1]) if not l.startswith(">"))
x = [i for i in range(len(s) - 1) if s[i:i + 2] == "CG"]
d = sorted(b - a - 1 for a, b in zip(x, x[1:]))
n = len(d)
print(f"{n} distances (d = x[i+1] - x[i] - 1); sorted values at ranks {n//2}, {n//2+1}, {n//2+2}: {d[n//2-1]}, {d[n//2]}, {d[n//2+1]}")
print(f"interpolated median: {(d[n//2-1] + d[n//2]) / 2}; distance between the CpGs at 0-based 1981 and 2001: {2001 - 1981 - 1}")
PY
# The threshold rule inferred from black-box runs (scripts/cpgcluster_rule.py):
# its threshold on this input, and a check against CpGcluster.pl on random sequences.
"$PYTHON" -I "$SCRIPTS/cpgcluster_rule.py" thresholds input.fa
"$PYTHON" -I "$SCRIPTS/cpgcluster_rule.py" check "$PERL" "$CPGCLUSTER_PL" 100 1
