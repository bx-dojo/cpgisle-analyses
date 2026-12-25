#!/usr/bin/env bash
# Rerun every defect reproduction under tests/defects/ with the pinned tools.
#
#   scripts/check_defects.sh            # compare with the recorded observed.txt
#   scripts/check_defects.sh --record   # (re)write observed.txt
#
# Needs the tools installed by the workflow (data/tools/) and its conda
# environments (.snakemake/conda/, created by `snakemake --use-conda`).
set -uo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
envbin() {  # bin directory of the Snakemake conda env built from envs/$1.yaml
    local f
    for f in "$ROOT"/.snakemake/conda/*.yaml; do
        cmp -s "$f" "$ROOT/envs/$1.yaml" && { echo "${f%.yaml}/bin"; return; }
    done
    echo "conda env for envs/$1.yaml not found; run the workflow first" >&2; exit 1
}
T="$ROOT/data/tools"
export CPGISLE; CPGISLE="$T/cpgisle/$(sed -n '/^cpgisle:/,/^$/s/^  binary: *//p' "$ROOT/config/tools.yaml")"   # the pinned version
export CPG_LH="$T/cpg_lh/cpg_lh"
export CPGISCAN="$T/cpgiscan/cpgiscan"
export MARCEELRF="$T/marceelrf_cpg/cpg"
export CPGCLUSTER_PL="$T/cpgcluster/repo/CpGcluster.pl"
export CPGPROD="$T/cpgprod/CpGProD_Linux"
export CPGIFINDER="$T/cpgifinder/repo/CPGIFinder.py"
export EMBOSS_BIN; EMBOSS_BIN="$(envbin emboss)"
export PERL; PERL="$(envbin cpgcluster)/perl"
export CPGIFINDER_PYTHON; CPGIFINDER_PYTHON="$(envbin cpgifinder)/python"
export PATH="$EMBOSS_BIN:$PATH"
export PYTHON="$ROOT/work/envs/workflow/bin/python3"   # envs/workflow.yaml (numpy)
export SCRIPTS="$ROOT/scripts"
# Without a tool, an error message would be compared, or recorded, as its result.
missing=0
for f in "$CPGISLE" "$CPG_LH" "$CPGISCAN" "$MARCEELRF" "$CPGCLUSTER_PL" "$CPGPROD" "$CPGIFINDER" "$PERL" \
         "$CPGIFINDER_PYTHON" "$PYTHON" "$EMBOSS_BIN"/{newcpgreport,cpgreport,cpgplot}; do
    [ -f "$f" ] || { echo "not installed: ${f#"$ROOT"/}; run the workflow first" >&2; missing=1; }
done
[ "$missing" = 0 ] || exit 2

status=0
for d in "$ROOT"/tests/defects/*/; do
    name=$(basename "$d")
    out=$(cd "$d" && bash cmd.sh 2>&1)
    if [ "${1:-}" = "--record" ]; then
        printf '%s\n' "$out" > "$d/observed.txt"
        echo "recorded $name"
    elif diff -q <(printf '%s\n' "$out") "$d/observed.txt" > /dev/null; then
        echo "same     $name"
    else
        echo "CHANGED  $name"; diff <(printf '%s\n' "$out") "$d/observed.txt"; status=1
    fi
done
exit $status
