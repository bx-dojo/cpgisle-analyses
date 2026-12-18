#!/usr/bin/env bash
# cpgisle `detect ucsc` vs the UCSC CpG island tables (hg38 unless ASM names
# another assembly for the heading; port of
# scripts/from-cpgisle/validate_ucsc.sh; produced docs/cpgisle-0.3.1/validation/ucsc_m1.md).
#
#   --mask soft (lowercase as N, i.e. hard-masked) vs cpgIslandExt
#   --mask none (unmasked)                         vs cpgIslandExtUnmasked
#
# Usage: ucsc.sh BIN CHROMS|all WORKDIR MASKED.txt.gz UNMASKED.txt.gz INPUT.fa[.gz]...
# CHROMS: comma-separated list compared per chromosome; `all` compares every
# table row and prints the summary only. Report on stdout.
set -euo pipefail
bin=$1 compare=$2 work=$3 masked=$4 unmasked=$5
shift 5
here="$(cd "$(dirname "$0")/.." && pwd)"
mkdir -p "$work"
summary=()
[ "$compare" = all ] && summary=(--summary)

echo "# cpgisle ucsc vs UCSC ${ASM:-hg38} ($compare)"
echo
echo "cpgisle $("$bin" --version | cut -d' ' -f2), options: detect ucsc, inputs: $(for f in "$@"; do basename "$f"; done | paste -sd' ')"
echo
for mode in soft none; do
    if [ "$mode" = soft ]; then table=$masked; name=cpgIslandExt; else table=$unmasked; name=cpgIslandExtUnmasked; fi
    ours="$work/ucsc_mask-$mode.txt"
    "$bin" detect ucsc --mask "$mode" -q -f ucsc "$@" > "$ours"
    echo "## --mask $mode vs $name"
    echo
    python3 -I "$here/compare_islands.py" "${summary[@]}" "$ours" "$table" "$compare"
    echo
done
