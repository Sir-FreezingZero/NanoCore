// Bit-exact comparison of what builds of the kernel give: files (STEP, STL, glTF, OBJ),
// distances, rays, mass properties, sections, sketches, lofts, sweeps... for the samples of
// tools/workload.mjs. (tools/fingerprint.mjs compares thousands of parts and blends.)
// Usage: node tools/outputs.mjs old.wasm new.wasm [kind ...]; exit status 1 if any differs.
import { readFileSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { init } from '../js/nano.js';
import { works } from './workload.mjs';

/** Adds a value of any shape to a hash; numbers by their bits. */
const add = (h, v) => {
  if (ArrayBuffer.isView(v)) h.update(Buffer.from(v.buffer, v.byteOffset, v.byteLength));
  else if (typeof v === 'number') h.update(Buffer.from(Float64Array.of(v).buffer));
  else if (v && typeof v === 'object') for (const [n, x] of Object.entries(v)) { h.update(n + ':'); add(h, x); }
  else h.update(String(v));
};
const [old, now, ...only] = process.argv.slice(2);
const run = async (wasm, work) => {
  const k = await init(readFileSync(wasm)), got = new Map(); let failed = 0;
  const cpu = process.cpuUsage();
  work(k, (name, v) => { const h = createHash('sha1'); add(h, v); got.set(name, h.digest('hex')); if (typeof v === 'string' && /\(entity /.test(v)) failed++; });
  return { got, failed, s: process.cpuUsage(cpu).user / 1e6 };
};
let differ = 0;
for (const [kind, work] of Object.entries(works)) {
  if (only.length && !only.includes(kind)) continue;
  const a = await run(old, work), b = await run(now, work);
  const names = [...new Set([...a.got.keys(), ...b.got.keys()])].filter((n) => a.got.get(n) !== b.got.get(n));
  differ += names.length;
  console.log(`${kind.padEnd(12)} ${a.got.size} results (${a.failed} errors), ${names.length} differ   ${a.s.toFixed(1)} s, ${b.s.toFixed(1)} s ${names.slice(0, 5).join(', ')}`);
}
console.log(`${differ} differ`);
process.exit(differ ? 1 : 0);
