#!/usr/bin/env bash
# Regression of the shipped build (dist/) against recorded results: every random part of the
# fuzz sets and every battery part, validity, face count, volume and area. The build tested is
# always the current one. Baselines: target/fuzz/*/values.json (written by tools/fuzz_run.mjs).
# usage: tools/regress.sh [outdir]; ends with the number of parts that differ
cd "$(dirname "$0")/.."
OUT=${1:-target/regress}; mkdir -p "$OUT"; export OUT
one() { mkdir -p "$OUT/$1"; timeout 3000 node tools/fuzz_run.mjs "$2" "$OUT/$1" >/dev/null 2>&1; }
export -f one
{ for s in 1 2 3 4 5 6 7 11 12 21 22 23 24; do echo "s$s target/fuzz/s$s/defs.json"; done
  for d in everyday freeform features corners blends workflows realistic; do echo "bat_$d tools/${d}_defs.json"; done; } > "$OUT/sets"
rm -f "$OUT"/*/values.json
xargs -a "$OUT/sets" -P 2 -L 1 bash -c 'one "$0" "$1"'
while read -r n _; do echo "== $n"; python3 tools/regress.py "$OUT/$n/values.json" "target/fuzz/$n/values.json"; done < "$OUT/sets" | tee "$OUT/log"
echo "differ: $(grep -c ' NEW ' "$OUT/log")"
