// Builds random parts (tools/fuzz_gen.py output) with the kernel and writes what came
// out to DIR/values.json for `tools/occt_parts.py --defs DEFS --dir DIR`. A part that
// fails records the error and the failing step; every result records validity, solid
// count, volume and area. Prints each name before building it, so a hang names its case.
// Usage: node tools/fuzz_run.mjs DEFS.json DIR [name ...]
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { step } from '../tests/parts/parts.mjs';

const [defsPath, dir, ...only] = process.argv.slice(2);
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const defs = JSON.parse(readFileSync(defsPath, 'utf8'));
mkdirSync(dir, { recursive: true });
const values = {};
for (const d of defs) {
  if (only.length && !only.includes(d.name)) continue;
  process.stderr.write(`${d.name} `);
  k.reset(); // every case on its own (memory, and no state carried between cases)
  let p = null, at = 0;
  const t0 = performance.now();
  try {
    for (const [i, s] of d.steps.entries()) { at = i + 1; p = step(k, p, s); }
    const c = k.counts(p), chk = k.check(p), m = k.massProperties(p);
    if (process.env.MEM) process.stderr.write(`[${(k.memory().used / 1e6).toFixed(0)}MB/${(k.memory().footprint / 1e6).toFixed(0)}] `);
    values[d.name] = { valid: chk.valid, solids: c.solids, shells: c.shells, faces: c.faces, edges: c.edges, vertices: c.vertices, volume: m.volume, area: m.area, ms: performance.now() - t0, first: chk.valid ? null : chk.first };
  } catch (e) {
    values[d.name] = { error: e.message, step: at, ms: performance.now() - t0 };
  }
}
process.stderr.write('\n');
writeFileSync(`${dir}/values.json`, JSON.stringify(values, null, 1));
const n = Object.keys(values).length, err = Object.values(values).filter((v) => v.error).length, inv = Object.values(values).filter((v) => v.valid === false).length;
console.log(`${n} parts: ${n - err - inv} valid, ${inv} invalid, ${err} errors`);
