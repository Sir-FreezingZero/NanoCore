#!/usr/bin/env bash
# Regression of the shipped build (dist/) against recorded results: every random part of
# tests/baselines/*.defs.json and every battery part, by validity, face count, volume and
# area. Nothing else writes the records (tests/baselines/values.json): they change only by
# --accept, which stores the results of this run after its differences have been looked at.
# usage: tools/regress.sh [--accept] [outdir]; ends with the number of parts that differ
cd "$(dirname "$0")/.."
ACCEPT=; [ "$1" = --accept ] && { ACCEPT=--accept; shift; }
OUT=${1:-target/regress}; mkdir -p "$OUT"; export OUT
one() { mkdir -p "$OUT/$1"; timeout 3000 node tools/fuzz_run.mjs "$2" "$OUT/$1" >/dev/null 2>&1; }
export -f one
{ for f in tests/baselines/*.defs.json; do n=$(basename "$f" .defs.json); echo "$n $f"; done
  for d in everyday freeform features corners blends workflows realistic; do echo "bat_$d tools/${d}_defs.json"; done; } > "$OUT/sets"
rm -f "$OUT"/*/values.json
xargs -a "$OUT/sets" -P 2 -L 1 bash -c 'one "$0" "$1"'
python3 tools/regress.py "$OUT" tests/baselines/values.json $ACCEPT | tee "$OUT/log"
