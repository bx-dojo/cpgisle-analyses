# CpGcluster.pl with the input FASTA in a directory whose path contains a dot,
# and, as a control, in one without.
t=$(mktemp -d); mkdir "$t/with.dot" "$t/nodot"
cp input.fa "$t/with.dot/p01.fa"; cp input.fa "$t/nodot/p01.fa"
for d in with.dot nodot; do
  (cd "$t" && "$PERL" "$CPGCLUSTER_PL" "$t/$d" 50 1E-5 > "$t/$d.log" 2>&1); echo "$d: exit status $?"
  echo "$d: files: $(ls "$t/$d" | tr '\n' ' ')"
  grep -iE 'error|cannot|die' "$t/$d.log" | sed "s/^/$d: message: /"
done
rm -rf "$t"
