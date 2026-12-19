// Extra Nano measures for COMPARISON.md: cold start, reading the other kernel's STEP files,
// and one large STEP file. Usage:
//   node extra_nano.mjs cold                      library load + first box, in a fresh process
//   node extra_nano.mjs cross DIR occt.json       read each DIR/<part>.step, volume vs OCCT's
//   node extra_nano.mjs big FILE                  import time, solids, valid solids, volume
import { readFileSync, readdirSync } from 'node:fs';
const t0 = performance.now();
const { init } = await import('../../dist/nano.js');
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const [mode, a, b] = process.argv.slice(2);
if (mode === 'cold') {
  const tl = performance.now(); const box = k.box(10, 20, 30); const v = k.massProperties(box).volume;
  console.log(JSON.stringify({ load_ms: tl - t0, first_box_ms: performance.now() - tl, volume: v }));
} else if (mode === 'cross') {
  const ref = JSON.parse(readFileSync(b)); const out = {};
  for (const f of readdirSync(a).filter(f => f.endsWith('.step'))) {
    const name = f.slice(0, -5); const r = {};
    try {
      k.reset(); const t = performance.now(); const s = k.importStep(readFileSync(`${a}/${f}`)); r.ms = performance.now() - t;
      r.valid = k.check(s).valid; const v = k.massProperties(s).volume;
      if (ref[name] && ref[name].volume) r.vol_err = Math.abs(v - ref[name].volume) / Math.abs(ref[name].volume);
    } catch (e) { r.error = String(e.message).slice(0, 80); }
    out[name] = r;
  }
  console.log(JSON.stringify(out));
} else if (mode === 'big') {
  k.reset(); k.resetPeak(); const t = performance.now(); const s = k.importStep(readFileSync(a)); const ms = performance.now() - t;
  const sol = k.explore(s, 'solid'); let valid = 0, vol = 0, check_ms = 0, mass_ms = 0;
  for (const x of sol) {
    let t1 = performance.now(); if (k.check(x).valid) valid++; check_ms += performance.now() - t1;
    t1 = performance.now(); vol += k.massProperties(x).volume; mass_ms += performance.now() - t1;
  }
  const mi = k.memory();
  console.log(JSON.stringify({ ms, check_ms, mass_ms, solids: sol.length, valid, volume: vol, faces: k.counts(s).faces, peak: mi.peak, footprint: mi.footprint }));
}
