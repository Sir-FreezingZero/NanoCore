// Single fillets and chamfers on random CAD-like parts (tools/cad_gen.py), each against the
// volume OCCT's change makes: tests/parts/blends.json, the cases one of the two builds got
// wrong or refused before. The parts are built here; the edge is found by its middle and
// length. A case with a sixth entry is one Nano is known to refuse (null) or to make otherwise
// (its volume): reported if that changes, either way. Usage: node tools/blend_check.mjs
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { step } from '../tests/parts/parts.mjs';
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const dist = (a, b) => Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
const middle = (e) => {
  const i = k.edgeInfo(e); if (i.curve === null) return null;
  const n = 256, P = Array.from({ length: n + 1 }, (_, j) => [...k.curveEval(i.curve, i.range[0] + (i.range[1] - i.range[0]) * j / n).point]);
  const L = [0]; for (let j = 0; j < n; j++) L.push(L[j] + dist(P[j], P[j + 1]));
  const h = L[n] / 2, j = L.findIndex((x) => x >= h), t = (h - L[j - 1]) / (L[j] - L[j - 1]);
  return { e, p: P[j - 1].map((x, d) => x + (P[j][d] - x) * t), l: L[n] };
};
let good = 0, bad = 0, known = 0;
for (const d of JSON.parse(readFileSync(new URL('../tests/parts/blends.json', import.meta.url)))) {
  k.reset();
  let p = null; for (const s of d.steps) p = step(k, p, s);
  const v0 = k.massProperties(p).volume, E = k.explore(p, 'edge').map(middle).filter(Boolean);
  if (Math.abs(v0 - d.volume) > 1e-6 * v0) { bad++; console.log(`FAIL ${d.name}: the part itself ${v0} (OCCT ${d.volume})`); continue; }
  for (const [kind, at, size, r, want, ours] of d.tries) {
    const q = E.map((x) => [dist(x.p, at) + Math.abs(x.l - size) / 10, x.e]).sort((a, b) => a[0] - b[0])[0], m = k.mark();
    let v = NaN, why = '';
    if (q[0] > 0.05) why = 'no such edge';
    else try { const y = k[kind](p, [q[1]], r); v = k.massProperties(y).volume - v0; if (!k.check(y).valid) why = 'invalid'; } catch (e) { why = e.message; }
    k.rollback(m);
    const is = (x) => !why && Math.abs(v - x) <= 1e-4 * Math.abs(x);
    if (ours !== undefined) {
      if (ours === null ? why : is(ours)) known++;
      else { bad++; console.log(`CHANGED ${d.name} ${kind} ${r} at ${at}: ${why || v}, was ${ours ?? 'refused'} (OCCT ${want})`); }
    } else if (is(want)) good++;
    else { bad++; console.log(`FAIL ${d.name} ${kind} ${r} at ${at}: ${why || v} (OCCT ${want})`); }
  }
}
console.log(`${bad ? 'FAIL' : 'PASS'} blends on random parts against OCCT: ${good} right, ${bad} wrong, ${known} known differences as before`);
process.exit(bad ? 1 : 0);
