// The tries of tools/bench/edge_occt.py on the same STEP files with Nano: DIR/occt.json gives
// each edge or face by its middle and size. Results to DIR/nano.json.
// Usage: node tools/bench/edge_nano.mjs DIR [part ...]
import { readFileSync, writeFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(process.env.WASM ?? new URL('../../dist/nano.wasm', import.meta.url)));
const [dir, ...only] = process.argv.slice(2), O = JSON.parse(readFileSync(`${dir}/occt.json`)), out = {};
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const middle = (e) => { // point at half the length, and the length
  const i = k.edgeInfo(e); if (i.curve === null) return null;
  const n = 512, P = []; for (let j = 0; j <= n; j++) P.push([...k.curveEval(i.curve, i.range[0] + (i.range[1] - i.range[0]) * j / n).point]);
  const L = [0]; for (let j = 0; j < n; j++) L.push(L[j] + dist(P[j], P[j + 1]));
  const h = L[n] / 2, j = L.findIndex((x) => x >= h), t = (h - L[j - 1]) / (L[j] - L[j - 1]);
  return { p: P[j - 1].map((x, d) => x + (P[j][d] - x) * t), l: L[n] };
};
let slow = [];
for (const [name, x] of Object.entries(O)) {
  if (only.length && !only.includes(name)) continue;
  const rec = out[name] = { tries: [] };
  let s, E, F, v0;
  const load = () => { // the part and its edges and faces
    k.reset();
    s = k.explore(k.importStep(readFileSync(`${dir}/${name}.step`)), 'solid')[0];
    v0 = k.massProperties(s).volume;
    E = k.explore(s, 'edge').map((e) => ({ e, ...middle(e) })).filter((q) => q.p); F = k.explore(s, 'face').map((e) => ({ e, p: [...k.massProperties(e).areaCenter], l: k.massProperties(e).area }));
  };
  try { load(); } catch (e) { rec.error = e.message; k.reset(); continue; }
  for (const t of x.tries) {
    if (process.env.BLENDS && t.kind === 'hollow') { rec.tries.push({ error: 'skipped' }); continue; }
    let b = null, bd = Infinity;
    for (const q of t.kind === 'hollow' ? F : E) { const d = dist(q.p, t.at) + Math.abs(q.l - t.size) / 10; if (d < bd) { bd = d; b = q; } }
    if (bd > 0.05) { rec.tries.push({ error: 'no such edge ' + bd }); continue; }
    const m = k.mark(), t0 = performance.now(), r = {};
    try {
      const y = t.kind === 'hollow' ? k.hollow(s, [b.e], t.r) : k[t.kind](s, [b.e], t.r), v = k.massProperties(y).volume;
      r.valid = k.check(y).valid && v > 0 && Math.abs(v - v0) > 1e-9 * v; r.volume = v;
    } catch (e) { r.error = e.message; }
    r.ms = performance.now() - t0;
    if (k.stopped) { r.trap = true; console.error('TRAP', name, rec.tries.length); load(); } else k.rollback(m);
    rec.tries.push(r); slow.push([r.ms, name, rec.tries.length - 1]);
  }
}
writeFileSync(`${dir}/${process.env.OUT ?? 'nano.json'}`, JSON.stringify(out));
slow.sort((a, b) => b[0] - a[0]);
console.error('slowest', slow.slice(0, 5).map((x) => `${x[1]}#${x[2]} ${x[0].toFixed(0)}ms`).join(', '));
