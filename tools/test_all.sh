#!/usr/bin/env bash
# Runs every test so far and the size report; raw output goes to reports/test-<label>.txt
set -uo pipefail
cd "$(dirname "$0")/.."
LABEL=${1:-latest}
OUT=reports/test-$LABEL.txt
mkdir -p reports
{
  echo "== native unit + integration tests (cargo test -- --nocapture --test-threads=1)"
  RUSTC_BOOTSTRAP=1 cargo test -q --release -- --nocapture --test-threads=1 2>&1
  echo "exit: $?"
  echo
  echo "== release build + JS end-to-end tests on the shipped package"
  ./tools/build.sh && for t in tests/js/*.test.mjs; do echo "-- $t"; node "$t"; echo "exit: $?"; done
  echo
  echo "== benchmarks (tests/js/bench.mjs)"
  node tests/js/bench.mjs
} 2>&1 | tee "$OUT"
python3 tools/size.py "$LABEL" --no-build
