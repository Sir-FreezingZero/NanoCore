// Display meshes of the test parts (tests/parts/parts.json) against their B-rep faces:
// for sampled triangles (up to 400 per part, evenly spread), the distance from the
// triangle's centroid to the face it was made for (k.closestPoint on that face). A
// triangle covering a hole in its face, or cutting a chord across a curved face, is far
// from the face. PASS needs every sampled centroid within 2x the deflection (0.032).
// Usage: node tools/mesh_check.mjs [part ...]
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { buildPart } from '../tests/parts/parts.mjs';

const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const defs = JSON.parse(readFileSync(new URL('../tests/parts/parts.json', import.meta.url), 'utf8'));
const defl = 0.032, only = process.argv.slice(2);
let fails = 0;
for (const d of defs) {
  if (only.length && !only.includes(d.name)) continue;
  const p = buildPart(k, d);
  const m = k.tessellate(p, { deflection: defl, angle: 0.35 });
  const P = m.positions, I = m.indices, n = I.length / 3;
  const stride = Math.max(1, Math.floor(n / 400));
  // triangle -> face
  const owner = new Uint32Array(n);
  for (const f of m.faces) owner.fill(f.face, f.start, f.start + f.count);
  let worst = 0, checked = 0, bad = 0;
  for (let t = 0; t < n; t += stride) {
    const c = [0, 1, 2].map((a) => (P[3 * I[3 * t] + a] + P[3 * I[3 * t + 1] + a] + P[3 * I[3 * t + 2] + a]) / 3);
    const dd = k.closestPoint(owner[t], c).distance;
    checked++;
    if (dd > 2 * defl) bad++;
    worst = Math.max(worst, dd);
  }
  const ok = bad === 0;
  fails += !ok;
  console.log(`${ok ? 'PASS' : 'FAIL'} ${d.name.padEnd(17)} ${n} triangles, ${checked} sampled: worst centroid-to-face distance ${worst.toFixed(4)} (deflection ${defl}), ${bad} beyond 2x`);
}
console.log(fails ? `${fails} FAILED` : 'all meshes within 2x deflection of their faces');
process.exit(fails ? 1 : 0);
