# makeCGI 1.0 (scripts/makecgi_run.R, with scripts/makecgi_shim.R) on a 600-bp
# block whose windows have GC 65% and o/e at most 0.65 (probe p04_oe065), at
# the cutoffs 0.95 (example scripts) and 0.99 (the authors' published lists).
t=$(mktemp -d)
for c in 0.95 0.99; do
  if "$MAKECGI_R" "$SCRIPTS/makecgi_run.R" "$MAKECGI_LIB" "$SCRIPTS/makecgi_shim.R" input.fa "$t/w$c" "$t/out$c.tsv" "$c" > "$t/log$c" 2>&1; then
    echo "cutoff $c: exit 0, islands (1-based): $(tail -n +2 "$t/out$c.tsv" | cut -f2,3 | tr '\t' '-' | paste -sd' ')"
  else
    echo "cutoff $c: exit $?, $(grep -m1 -A1 '^Error' "$t/log$c" | tr -s ' \n' ' ')"
  fi
done
# Highest posterior probability of the CpG chain over the 16-bp bins.
"$MAKECGI_R" -e "e <- new.env(); load(list.files('$t/w0.95/results', full.names = TRUE)[1], e); x <- get(ls(e)[1], e); cat('highest pp.CpG:', format(max(x\$pp.CpG), digits = 4), '\n')"
rm -rf "$t"
