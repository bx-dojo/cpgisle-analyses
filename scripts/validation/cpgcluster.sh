#!/usr/bin/env bash
# cpgisle `detect cpgcluster` vs the authors' CpGcluster.pl, run as a black
# box on uppercased chromosomes, median distance, p-value 1e-5 (port of
# scripts/from-cpgisle/validate_cpgcluster.sh; produced
# docs/cpgisle-0.3.1/validation/cpgcluster_m3.md).
#
# Clean-room rule: CpGcluster.pl is only run, never read.
# Usage: cpgcluster.sh BIN PERL CPGCLUSTER_PL WORKDIR CHROM=SEQ.fa[.gz]...
# SEQ may be soft-masked: the oracle gets it uppercased, cpgisle reads it
# with its default --mask none. Report on stdout. The oracle's tables are kept
# in WORKDIR; one without its mark `complete` (the SHA-256 of the script,
# written after a finished run) is made again.
set -euo pipefail
bin=$1 perl=$2 pl=$3 work=$4
shift 4
here="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$work"
work=$(realpath "$work")
sha=$(sha256sum "$pl" | cut -d' ' -f1)
pairs=() inputs=() names=()
for arg in "$@"; do
    c=${arg%%=*} fa=${arg#*=}
    dir="$work/oracle_$c"
    if [ ! -s "$dir/${c}_p50_CpGcluster.txt" ] || [ "$(cat "$dir/complete" 2> /dev/null)" != "$sha" ]; then
        rm -rf "$dir" && mkdir -p "$dir"
        gzip -dcf "$fa" | awk '/^>/ { print; next } { print toupper($0) }' > "$dir/$c.fa"
        (cd "$work" && "$perl" "$pl" "$dir" 50 1E-5 > "$dir/run.log" 2>&1)
        [ -s "$dir/${c}_p50_CpGcluster.txt" ] || { echo "$c: CpGcluster.pl wrote no table; see $dir/run.log" >&2; exit 1; }
        echo "$sha" > "$dir/complete"
    fi
    pairs+=("$c=$dir/${c}_p50_CpGcluster.txt")
    inputs+=("$fa")
    names+=("$c")
done

echo "# cpgisle cpgcluster vs CpGcluster.pl ($(IFS=,; echo "${names[*]}"))"
echo
echo "cpgisle $("$bin" --version | cut -d' ' -f2); CpGcluster.pl run as \`perl CpGcluster.pl DIR 50 1E-5\`, one uppercased FASTA per chromosome"
echo
"$bin" detect cpgcluster -q -f tsv "${inputs[@]}" -o "$work/ours.tsv"
python3 -I "$here/compare_cpgcluster.py" "$work/ours.tsv" "${pairs[@]}"
