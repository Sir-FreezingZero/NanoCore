// Multi-feature and stacked-feature test parts (tests/parts/parts.json) built on the
// shipped package: every part must come out a valid closed solid. Writes the measured
// values and a STEP file per part to target/parts/ for tools/occt_parts.py, which builds
// the same parts in OCCT and reads the STEP files back.
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { init } from '../../dist/nano.js';
import { buildPart } from '../parts/parts.mjs';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const defs = JSON.parse(readFileSync(new URL('../parts/parts.json', import.meta.url), 'utf8'));
const out = new URL('../../target/parts/', import.meta.url);
mkdirSync(out, { recursive: true });
const only = process.argv.slice(2);
const values = {};
for (const def of defs) {
  if (only.length && !only.includes(def.name)) continue;
  const t0 = performance.now();
  let p;
  try { p = buildPart(k, def); } catch (e) { ok(false, `${def.name}: ${e.message}`); values[def.name] = { error: e.message }; continue; }
  const ms = performance.now() - t0;
  const c = k.counts(p), chk = k.check(p), m = k.massProperties(p), b = k.boundingBox(p);
  const shells = c.shells, solids = c.solids;
  values[def.name] = { valid: chk.valid, solids, shells, ...c, volume: m.volume, area: m.area, centre: [...m.center], min: [...b.min], max: [...b.max], ms };
  writeFileSync(new URL(`${def.name}.step`, out), k.exportStep(p));
  ok(chk.valid && solids === 1 && shells === 1 && m.volume > 0,
    `${def.kind.padEnd(7)} ${def.name.padEnd(16)} ${String(def.steps.length).padStart(2)} steps: ${chk.valid ? 'valid' : 'INVALID'}, ${solids} solid, ${c.faces} faces / ${c.edges} edges / ${c.vertices} vertices, volume ${m.volume.toFixed(6)}, area ${m.area.toFixed(6)}, ${ms.toFixed(0)} ms`);
}
// independent check of one stacked part: pin_stack's volume as the integral of its exact
// cross-section areas along Z (disc of the profile radius, minus the groove, the cross
// hole and everything beyond the flat at x = 8), composite Simpson with sine substitutions
// at the square-root ends
if (values.pin_stack?.volume) {
  const F = (x, r) => { x = Math.max(-r, Math.min(r, x)); return x * Math.sqrt(Math.max(r * r - x * x, 0)) + r * r * Math.asin(x / r); };
  const seg = (r, a, b) => (b > a ? F(b, r) - F(a, r) : 0);
  const rho = (z) => {
    let r = z < 20 ? 10 : z < 30 ? 10 - 0.4 * (z - 20) : z <= 50 ? 6 : Math.sqrt(Math.max(36 - (z - 50) ** 2, 0));
    if (z > 8.5 && z < 11.5) r = Math.min(r, 10 - Math.sqrt(2.25 - (z - 10) ** 2));
    return r;
  };
  const area = (z) => { const r = rho(z), hi = Math.min(r, 8); if (z > 38 && z < 42) { const h = Math.sqrt(4 - (z - 40) ** 2); return seg(r, -r, -h) + seg(r, h, hi); } return seg(r, -r, hi); };
  const simpson = (f, a, b, n = 20000) => { const h = (b - a) / n; let t = f(a) + f(b); for (let i = 1; i < n; i++) t += (i % 2 ? 4 : 2) * f(a + i * h); return t * h / 3; };
  const sub = (c, h, t0, t1) => simpson((t) => area(c + h * Math.sin(t)) * h * Math.cos(t), t0, t1);
  let exact = 0;
  for (const [a, b] of [[0, 8.5], [11.5, 20], [20, 25], [25, 30], [30, 38], [42, 50]]) exact += simpson(area, a, b);
  exact += sub(10, 1.5, -Math.PI / 2, Math.PI / 2) + sub(40, 2, -Math.PI / 2, Math.PI / 2) + sub(50, 6, 0, Math.PI / 2);
  const r = Math.abs(values.pin_stack.volume - exact) / exact;
  ok(r < 1e-10, `pin_stack volume against its cross-section integral ${exact.toFixed(9)}: kernel ${values.pin_stack.volume.toFixed(9)}, relative difference ${r.toExponential(1)}`);
}
if (!only.length) writeFileSync(new URL('values.json', out), JSON.stringify(values, null, 1));
console.log(fails ? `${fails} FAILED` : 'all parts valid');
process.exit(fails ? 1 : 0);
