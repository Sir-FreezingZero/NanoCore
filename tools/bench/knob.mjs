// The knob of tests/m9_fuzz.rs time_knob, in wasm: grooves cut, bore, mesh, mass
// (best of 5), for the native-to-wasm speed ratio.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const best = { grooves: 1e9, bore: 1e9, mesh: 1e9, mass: 1e9 };
for (let rep = 0; rep < 5; rep++) {
  k.reset();
  const prof = [[0, 0, 0], [20, 0, 0], [20, 0, 6], [16, 0, 14], [6, 0, 16], [6, 0, 26], [0, 0, 26]];
  const kn = k.revolve(k.planarFace([k.polygon(prof, true)]), [0, 0, 0], [0, 0, 1], 2 * Math.PI);
  let t = performance.now();
  const tools = [];
  for (let i = 0; i < 8; i++) { const a = i * Math.PI / 4; tools.push(k.cylinder(2.5, 10, { origin: [21 * Math.cos(a), 21 * Math.sin(a), -1] })); }
  let r = k.cut(kn, tools); best.grooves = Math.min(best.grooves, performance.now() - t);
  const c = k.cylinder(3, 12, { origin: [0, 0, 16] });
  t = performance.now(); r = k.cut(r, c); best.bore = Math.min(best.bore, performance.now() - t);
  t = performance.now(); const m = k.tessellate(r, { deflection: 0.1, angle: 0.5 }); best.mesh = Math.min(best.mesh, performance.now() - t);
  t = performance.now(); const v = k.massProperties(r).volume; best.mass = Math.min(best.mass, performance.now() - t);
  if (rep == 0) console.log('volume', v.toFixed(4), 'triangles', m.indices.length / 3);
}
console.log(best);
