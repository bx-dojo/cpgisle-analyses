# The same sequence with a run of 10 A and with a run of 10 N: identical CpG
# positions and distances. CpGcluster.pl (p50, no p-value filter) and cpgisle.
t=$(mktemp -d)
for f in internal_A internal_N leading_A leading_N; do
  mkdir "$t/$f"; cp "$f.fa" "$t/$f/"
  (cd "$t" && "$PERL" "$CPGCLUSTER_PL" "$t/$f" 50 1 > /dev/null 2>&1)
  echo "CpGcluster.pl $f (1-based From..To): $(tail -n +2 "$t/$f/${f}_p50_CpGcluster.txt" | cut -f2,3 | tr '\t' '-' | paste -sd' ')"
done
rm -rf "$t"
for f in internal_A internal_N leading_A leading_N; do
  echo "cpgisle $f (1-based From..To): $("$CPGISLE" detect cpgcluster -q --max-p-value 1 "$f.fa" | awk -F'\t' '{print $2+1 "-" $3}' | paste -sd' ')"
done
# The inferred rule (scripts/cpgcluster_rule.py): threshold per input.
for f in internal_A internal_N leading_A leading_N; do "$PYTHON" -I "$SCRIPTS/cpgcluster_rule.py" thresholds "$f.fa" | tail -1; done
