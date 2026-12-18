#!/usr/bin/env bash
# cpgisle `detect ucsc` on a whole assembly at several thread counts, plain
# FASTA with .fai (random access) and gzip-compressed FASTA (sequential):
# wall time (hyperfine), peak RSS of every run (GNU time) and a byte-identity
# check of the output across thread counts (port of
# scripts/from-cpgisle/bench_genome.sh).
#
# Usage: scaling.sh BIN PLAIN.fa GZ.fa.gz WARMUP RUNS OUTDIR WORKDIR THREADS...
set -euo pipefail
bin=$1 plain=$2 gz=$3 warmup=$4 runs=$5 out=$6 work=$7
shift 7
mkdir -p "$out" "$work"
list=$(IFS=,; echo "$*")
for input in plain gz; do
    fa=$plain; [ "$input" = gz ] && fa=$gz
    rss="$work/rss_$input.txt"
    : > "$rss"
    hyperfine -N --style basic --warmup "$warmup" --runs "$runs" --parameter-list t "$list" \
        --command-name "$input -t {t}" --export-json "$out/scaling_$input.json" \
        "/usr/bin/time -a -o $rss.{t} -f %M $bin detect ucsc -q -t {t} $fa -o /dev/null"
    for t in "$@"; do printf '%s\t%s\n' "$t" "$(paste -sd, "$rss.$t")" >> "$rss"; rm "$rss.$t"; done
    cp "$rss" "$out/scaling_$input.rss"
done

# Determinism: every thread count gives the same bytes (plain input).
ref="$work/out_t$1.tsv"
"$bin" detect ucsc -q -f tsv -t "$1" "$plain" -o "$ref"
for t in "${@:2}"; do
    "$bin" detect ucsc -q -f tsv -t "$t" "$plain" -o "$work/out_t$t.tsv"
    cmp "$ref" "$work/out_t$t.tsv"
done
echo "identical output for -t $list ($(grep -vc '^#' "$ref") islands)" > "$out/scaling_determinism.txt"
