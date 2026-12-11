// Nano side of tools/bench (wasm, as an app runs it): the same parts, steps and
// measurements as bench_occt.py. Usage: node bench_nano.mjs out.json defs.json...
import { readFileSync, writeFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
import { step } from '../../tests/parts/parts.mjs';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const out = {};
const now = () => performance.now();
for (const f of process.argv.slice(3)) for (const d of JSON.parse(readFileSync(f))) {
  k.reset(); k.resetPeak();
  const r = { steps: [] };
  let p = null;
  try {
    for (const s of d.steps) { const t0 = now(); p = step(k, p, s); r.steps.push([s[0], now() - t0]); }
    const tc = now(); const ok = k.check(p).valid; r.check_ms = now() - tc;
    if (!ok) { r.error = 'invalid'; out[d.name] = r; continue; }
  } catch (e) { r.error = String(e.message).slice(0, 80); out[d.name] = r; continue; }
  let t0 = now(); r.volume = k.massProperties(p).volume; r.mass_ms = now() - t0;
  t0 = now(); const m = k.tessellate(p, { deflection: 0.1, angle: 0.5 }); r.mesh_ms = now() - t0; r.tris = m.indices.length / 3;
  t0 = now(); const txt = k.exportStep(p); r.step_write_ms = now() - t0; r.step_bytes = Buffer.byteLength(txt);
  t0 = now(); k.importStep(txt); r.step_read_ms = now() - t0;
  t0 = now(); r.native_bytes = k.save(p).length; r.save_ms = now() - t0;
  const mi = k.memory(); r.peak = mi.peak; r.footprint = mi.footprint;
  out[d.name] = r;
}
writeFileSync(process.argv[2], JSON.stringify(out));
