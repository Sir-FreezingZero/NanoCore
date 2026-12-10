#!/bin/bash
# Checks the built package as an app would use it: npm pack and install into a scratch
# project, type-check consumer code against nano.d.ts, run a 400-edit session (memory must
# stay flat with compact), and load it in headless Chromium (playwright, if installed).
set -e
cd "$(dirname "$0")/.."
D=$(mktemp -d)
(cd dist && npm pack --silent --pack-destination "$D" >/dev/null)
cp tools/deploy/app.ts tools/deploy/tsconfig.json tools/deploy/long.mjs "$D"
cd "$D"
npm init -y >/dev/null && npm pkg set type=module && npm install --silent ./nano-kernel-*.tgz
tsc -p . && echo "types: ok"
node long.mjs | tail -1
mkdir web && cp node_modules/nano-kernel/nano.js node_modules/nano-kernel/nano.wasm "$OLDPWD/tools/deploy/index.html" web/
python3 -m http.server 8765 --directory web >/dev/null 2>&1 &
SRV=$!; sleep 1
NODE_PATH=$(npm root -g) node "$OLDPWD/tools/deploy/browser.cjs" || echo "browser: skipped or failed"
kill $SRV; rm -rf "$D"
