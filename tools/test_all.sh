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
  echo "== independent validation of exported STEP files by OCCT (M3 round trips, M4 Boolean results, M5 fillets/chamfers/transforms, M6 lofts/sweeps/offsets/shells/drafts, M8 assemblies)"
  python3 tools/occt_check_export.py target/step_out 2>/dev/null | tail -3
  python3 tools/occt_check_export.py target/step_out_m4 2>/dev/null
  python3 tools/occt_check_export.py target/step_out_m5 2>/dev/null
  python3 tools/occt_check_export.py target/step_out_m6 2>/dev/null
  python3 tools/occt_check_export.py target/step_out_m8 2>/dev/null
  echo
  echo "== M6 operations rebuilt in OCCT from the same inputs (tools/occt_m6.py)"
  python3 tools/occt_m6.py 2>/dev/null
  echo
  echo "== M7: distances, rays and STL files checked by OCCT (tools/occt_m7.py)"
  python3 tools/occt_m7.py 2>/dev/null
  echo
  echo "== large models (KR600 robot, RC buggy suspension) against OCCT (tests/m3_step.rs import_large_models)"
  RUSTC_BOOTSTRAP=1 cargo test -q --release --test m3_step import_large_models -- --ignored --nocapture 2>&1 | grep -E "PASS|FAIL|TOL|test result"
  echo
  echo "== M8: glTF / OBJ files, STEP names, colours and assemblies, variable fillets checked by OCCT (tools/occt_m8.py)"
  python3 tools/occt_m8.py 2>/dev/null
  echo
  echo "== release build + JS end-to-end tests on the shipped package"
  ./tools/build.sh && for t in tests/js/*.test.mjs; do echo "-- $t"; node "$t"; echo "exit: $?"; done
  echo
  echo "== multi-feature and stacked-feature parts (tests/parts/parts.json) built again in OCCT; kernel STEP files read by OCCT (tools/occt_parts.py)"
  python3 tools/occt_parts.py 2>/dev/null
  echo
  echo "== batteries against OCCT: everyday, free-form, features, corners, realistic parts, blends (tools/*_defs.json)"
  for d in everyday freeform features corners realistic blends workflows; do
    mkdir -p target/fuzz/bat_$d
    node tools/fuzz_run.mjs tools/${d}_defs.json target/fuzz/bat_$d >/dev/null 2>&1
    echo "$d: $(python3 tools/occt_fuzz.py tools/${d}_defs.json target/fuzz/bat_$d 2>/dev/null | tail -n 1)"
  done
  echo
  echo "== single blends on random CAD-like parts against OCCT (tools/blend_check.mjs)"
  node tools/blend_check.mjs
  echo
  echo "== STEP round trip of the battery parts (tools/step_roundtrip.mjs)"
  node tools/step_roundtrip.mjs tools/{everyday,freeform,features,corners,realistic,blends,workflows}_defs.json | tail -n 1
  echo
  echo "== display meshes of the parts against their B-rep faces (tools/mesh_check.mjs)"
  node tools/mesh_check.mjs
  echo
  echo "== demo: every scene at its start view and from the six standard views (reports/demo-<scene>-views.png)"
  node tools/demo_check.mjs 2>&1; node -e "
    const fs = require('fs'); const n = fs.readdirSync('reports').filter((f) => f.endsWith('-views.png')).length;
    console.log('six-view sheets in reports/: ' + n);"
  echo
  echo "== benchmarks (tests/js/bench.mjs)"
  node tests/js/bench.mjs
} 2>&1 | tee "$OUT"
python3 tools/size.py "$LABEL" --no-build
