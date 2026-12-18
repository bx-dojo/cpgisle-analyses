# CPGIFinder on a FASTA file with two records (the same probe twice), then on each record in its own
# file. Run as its README does, from its directory.
TMPDIR_DEF=$(mktemp -d); trap 'rm -rf "$TMPDIR_DEF"' EXIT
cp input.fa "$TMPDIR_DEF/both.fa"
for name in first second; do awk -v n="$name" '/^>/ { p = ($0 == ">" n) } p' input.fa > "$TMPDIR_DEF/$name.fa"; done
cd "$(dirname "$CPGIFINDER")"
out=$("$CPGIFINDER_PYTHON" "$CPGIFINDER" "$TMPDIR_DEF/both.fa" 2>&1); echo "two records in one file: exit status $?; stdout+stderr: $out"
out=$("$CPGIFINDER_PYTHON" "$CPGIFINDER" "$TMPDIR_DEF/first.fa" "$TMPDIR_DEF/second.fa" 2>&1); echo "one record per file: exit status $?; output: $(echo "$out" | tr '\t\n' '  ')"
