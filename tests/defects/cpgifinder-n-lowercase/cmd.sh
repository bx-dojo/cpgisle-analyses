# CPGIFinder on one probe (p01_single: a 300-bp island at 2000) as given, with one base replaced by N,
# and with the last 100 bases in lowercase (soft-masked). Run as its README does, from its directory.
# Only the last line of its error output is kept (the traceback quotes its source).
TMPDIR_DEF=$(mktemp -d); trap 'rm -rf "$TMPDIR_DEF"' EXIT
for name in clean one_N lowercase_tail; do
  awk -v n="$name" '/^>/ { p = ($0 == ">" n) } p' input.fa > "$TMPDIR_DEF/$name.fa"
  out=$(cd "$(dirname "$CPGIFINDER")" && "$CPGIFINDER_PYTHON" "$CPGIFINDER" "$TMPDIR_DEF/$name.fa" 2> "$TMPDIR_DEF/err"); st=$?
  echo "$name: exit status $st; output: $(echo "$out" | grep -v '^#' | tr '\t\n' ' ')$(tail -1 "$TMPDIR_DEF/err")"
done
