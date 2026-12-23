#!/usr/bin/env bash
# Release build of the shipped package into dist/.
#   dist/nano.wasm        shipped kernel (names stripped)
#   dist/nano.js          shipped JS glue (minified copy of js/nano.js)
#   dist/nano.d.ts        TypeScript declarations (copy of js/nano.d.ts)
#   dist/package.json     npm package manifest (copy of js/package.json)
#   dist/nano.names.wasm  the code with names, before repeated code is shared: for size
#                         attribution and profiling only
#   dist/nanodraw.js      optional drawing add-on (minified copy of js/nanodraw.js)
set -euo pipefail
cd "$(dirname "$0")/.."
export RUSTC_BOOTSTRAP=1
cargo build --profile wasm --target wasm32-unknown-unknown -Zbuild-std=core,alloc -Zbuild-std-features=optimize_for_size --lib -q
RAW=target/wasm32-unknown-unknown/wasm/nano_kernel.wasm
mkdir -p dist
FEATURES="--enable-bulk-memory --enable-nontrapping-float-to-int --enable-sign-ext --enable-mutable-globals --low-memory-unused"
OPT="-Oz $FEATURES --converge --flatten --rereloop -Oz --converge"
wasm-opt $OPT --debuginfo "$RAW" -o dist/nano.names.wasm
wasm-opt $OPT --strip-debug --strip-producers --strip-target-features "$RAW" -o dist/nano.wasm
# repeated code as functions (exact; about 12% smaller), then wasm-opt again without inlining
node tools/share.mjs dist/nano.wasm dist/nano.wasm
wasm-opt -Oz $FEATURES --always-inline-max-function-size=0 --flexible-inline-max-function-size=0 --one-caller-inline-max-function-size=0 dist/nano.wasm -o dist/nano.wasm
# constants used often as globals (exact; about 4% smaller)
node tools/pool.mjs dist/nano.wasm dist/nano.wasm
if command -v npx >/dev/null && [ -d tools/node_modules/terser ]; then
  node tools/node_modules/terser/bin/terser js/nano.js --module --compress passes=2 --mangle --comments false -o dist/nano.js
  # optional add-on (drawings), a plain script beside the core; not part of the core's size
  node tools/node_modules/terser/bin/terser js/nanodraw.js --compress passes=2 --mangle --comments false -o dist/nanodraw.js
else
  cp js/nano.js dist/nano.js
  cp js/nanodraw.js dist/nanodraw.js
fi
cp js/nano.d.ts dist/nano.d.ts
cp js/package.json dist/package.json
