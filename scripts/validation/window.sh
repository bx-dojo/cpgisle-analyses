#!/usr/bin/env bash
# Window detectors (`ggf`, `takai-jones`) vs black-box oracles on one
# uppercased chromosome (port of scripts/from-cpgisle/validate_window.sh;
# produced docs/cpgisle-0.3.1/validation/window_m3.md):
#   EMBOSS newcpgreport (window 200, minlen 200, minoe 0.6, minpc 50),
#   marceelrf/cpg `finder --criteria gardiner|takai`,
#   and the UCSC cpgIslandExtUnmasked table as a reference point.
#
# Clean-room rule: oracles are only run, never read.
# Run with the EMBOSS environment active (newcpgreport on PATH).
# Usage: window.sh BIN MARCEELRF_CPG CHROM UPPER.fa UNMASKED.txt.gz WORKDIR [JOIN_GAPS]
# JOIN_GAPS: takai-jones --join-gap values (default "0 50 100 200 500").
# Report on stdout.
set -euo pipefail
bin=$1 cpg=$2 c=$3 fa=$(realpath "$4") unmasked=$(realpath "$5") work=$6 gaps=${7:-0 50 100 200 500}
here="$(cd "$(dirname "$0")/.." && pwd)"
CMP=(python3 -I "$here/compare_regions.py")
command -v newcpgreport > /dev/null || { echo "newcpgreport (EMBOSS) not on PATH" >&2; exit 1; }
mkdir -p "$work"
cd "$work"

newcpgreport -sequence "$fa" -window 200 -shift 1 -minlen 200 -minoe 0.6 -minpc 50 \
    -outfile "$c.newcpgreport" -auto 2> /dev/null
awk -v c="$c" '/^FT   CpG island/ { split($4, p, /\.\./); print c "\t" p[1] - 1 "\t" p[2] }' \
    "$c.newcpgreport" > "$c.emboss.bed"
for preset in gardiner takai; do
    "$cpg" finder -i "$fa" --criteria "$preset" --output bed --threads 0 | cut -f1-3 > "$c.cpg_$preset.bed"
done
gzip -dc "$unmasked" | awk -v c="$c" '$2 == c { print $2 "\t" $3 "\t" $4 }' > "$c.ucsc.bed"

"$bin" detect ggf -q "$fa" -o "$c.ggf.bed"
"$bin" detect ggf -q "$fa" --min-gc 0.501 --min-length 201 -o "$c.ggf_strict.bed"
"$bin" detect takai-jones -q "$fa" -o "$c.tj.bed"
"$bin" detect takai-jones -q "$fa" --min-cpg 0 -o "$c.tj_nocpg.bed"

echo "# Window detectors vs oracles ($c)"
echo
echo "cpgisle $("$bin" --version | cut -d' ' -f2); EMBOSS $(embossversion -auto 2> /dev/null); marceelrf/cpg $("$cpg" --version | awk '{print $NF}')"
echo
"${CMP[@]}" "ggf (A) vs EMBOSS newcpgreport (B)" "$c.ggf.bed" "$c.emboss.bed" --header
"${CMP[@]}" "ggf with >50% GC, >200 bp (A) vs EMBOSS (B)" "$c.ggf_strict.bed" "$c.emboss.bed"
"${CMP[@]}" "ggf (A) vs marceelrf/cpg gardiner (B)" "$c.ggf.bed" "$c.cpg_gardiner.bed"
"${CMP[@]}" "takai-jones (A) vs marceelrf/cpg takai (B)" "$c.tj.bed" "$c.cpg_takai.bed"
"${CMP[@]}" "takai-jones --min-cpg 0 (A) vs marceelrf/cpg takai (B)" "$c.tj_nocpg.bed" "$c.cpg_takai.bed"
"${CMP[@]}" "ggf (A) vs UCSC unmasked (B)" "$c.ggf.bed" "$c.ucsc.bed"
"${CMP[@]}" "takai-jones (A) vs UCSC unmasked (B)" "$c.tj.bed" "$c.ucsc.bed"
"${CMP[@]}" "EMBOSS (A) vs UCSC unmasked (B)" "$c.emboss.bed" "$c.ucsc.bed"
"${CMP[@]}" "marceelrf/cpg takai (A) vs UCSC unmasked (B)" "$c.cpg_takai.bed" "$c.ucsc.bed"

echo
echo "## takai-jones --join-gap sweep ($c)"
echo
first=1
for gap in $gaps; do
    "$bin" detect takai-jones -q "$fa" --join-gap "$gap" -o "$c.tj_gap$gap.bed"
    flag=()
    [ "$first" = 1 ] && flag=(--header) && first=0
    "${CMP[@]}" "takai-jones --join-gap $gap (A) vs UCSC unmasked (B)" "$c.tj_gap$gap.bed" "$c.ucsc.bed" "${flag[@]}"
done
