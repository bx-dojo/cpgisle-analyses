#!/usr/bin/env bash
# Time one command with hyperfine and record the peak RSS of every run
# (GNU time, appended per run, warm-up included).
#
# Usage: run.sh CMD_FILE WARMUP RUNS OUT.json OUT.rss TOOL_OUTPUT
# CMD_FILE: a bash script holding the command (run as `bash CMD_FILE`).
# TOOL_OUTPUT is deleted before every run: CpGProD does not overwrite an
# existing output file (it asks, takes the default "n" and exits 0).
set -euo pipefail
cmd=$1 warmup=$2 runs=$3 json=$4 rss=$5 toolout=$6
: > "$rss.part"
hyperfine -N --style basic --warmup "$warmup" --runs "$runs" --export-json "$json.part" \
    --command-name "$(basename "$cmd" .sh)" --prepare "rm -f $toolout" \
    "/usr/bin/time -a -o $rss.part -f %M bash $cmd"
mv "$rss.part" "$rss"
mv "$json.part" "$json"
