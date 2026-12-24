// One file for tools/real_models.py: read, cut, written, meshed; one line of JSON.
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const out = {};
const round = (x) => +x.toPrecision(7);
const attempt = (f) => { try { return f(); } catch (e) { return String(e.codeName ?? e.message); } };
let root;
try { root = k.importStep(readFileSync(process.argv[2])); } catch (e) { console.log(JSON.stringify({ error: e.codeName })); process.exit(); }
if (k.facesLeftOut) out.leftOut = k.facesLeftOut;
const solids = k.explore(root, 'solid').map((s) => ({ s, valid: k.check(s).valid, volume: k.massProperties(s).volume, faces: k.explore(s, 'face').length }));
out.solids = solids.length;
const invalid = solids.filter((x) => !x.valid).length;
if (invalid) out.invalid = invalid;
out.volume = round(solids.reduce((a, x) => a + x.volume, 0));
out.boxes = round(solids.reduce((a, x) => { const b = k.boundingBox(x.s); return a + b.min.concat(b.max).reduce((c, v, i) => c + (i + 1) * v, 0); }, 0));
// written and read back
const changed = solids.filter((x) => attempt(() => { const y = k.importStep(k.exportStep(x.s)); return k.facesLeftOut === 0 && k.check(y).valid === x.valid && Math.abs(k.massProperties(y).volume - x.volume) <= 1e-5 * Math.abs(x.volume); }) !== true).length;
if (changed) out.changedByWriting = changed;
// meshed
let open = 0;
for (const { s } of solids) {
  const b = k.boundingBox(s), size = Math.hypot(...[0, 1, 2].map((i) => b.max[i] - b.min[i]));
  const m = attempt(() => k.tessellate(s, { deflection: size * 1e-3, angle: 0.3 }));
  if (typeof m === 'string') { open = m; break; }
  const sides = new Map();
  for (let t = 0; t < m.indices.length; t += 3) for (let q = 0; q < 3; q++) {
    const a = m.ids[m.indices[t + q]], c = m.ids[m.indices[t + (q + 1) % 3]];
    if (a !== c) sides.set(`${a} ${c}`, (sides.get(`${a} ${c}`) ?? 0) + 1);
  }
  for (const [key, n] of sides) if ((sides.get(key.split(' ').reverse().join(' ')) ?? 0) !== n) open++;
}
if (open) out.openSides = open;
// cut
const big = solids.filter((x) => x.valid && x.faces <= 400).sort((a, b) => b.faces - a.faces)[0];
if (big) {
  const b = k.boundingBox(big.s), d = [0, 1, 2].map((i) => b.max[i] - b.min[i]), m = 0.1 * Math.hypot(...d);
  out.cuts = [0, 1, 2].map((axis) => {
    let before = 0;
    return [0.1537, 0.4871, 0.8213].map((part) => attempt(() => {
      const size = d.map((x, i) => (i === axis ? part * x + m : x + 2 * m));
      const box = k.box(...size, { origin: b.min.map((x) => x - m), axis: [0, 0, 1], xDir: [1, 0, 0] });
      const [below, above] = [k.common(big.s, box), k.cut(big.s, box)].map((x) => k.massProperties(x).volume / big.volume);
      const right = below > before && below < 1 && Math.abs(below + above - 1) < 2e-4;
      before = below;
      return right ? 'ok' : `WRONG ${round(below)} + ${round(above)}`;
    })).join(' ');
  });
  if (out.cuts.every((c) => c === 'ok ok ok')) out.cuts = 'ok';
}
console.log(JSON.stringify(out));
