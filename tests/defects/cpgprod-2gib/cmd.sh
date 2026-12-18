# CpGProD on a small FASTA file, then on the same file extended with zero bytes
# to 2 GiB (2^31 bytes; sparse, so it takes no disk space).
TMPDIR_DEF=$(mktemp -d); trap 'rm -rf "$TMPDIR_DEF"' EXIT
cp input.fa "$TMPDIR_DEF/small.fa"
cp input.fa "$TMPDIR_DEF/big.fa"; truncate -s 2147483648 "$TMPDIR_DEF/big.fa"
cd "$TMPDIR_DEF"
out=$("$CPGPROD" small.fa small.out); s=$?
echo "small file: exit status $s; islands: $(grep -c '^probe' small.out)"
out=$("$CPGPROD" big.fa big.out); s=$?
echo "2^31-byte file: exit status $s; output file: $([ -e big.out ] && echo written || echo none); stdout: $(echo "$out" | grep ERROR | sed "s|$TMPDIR_DEF/||")"
