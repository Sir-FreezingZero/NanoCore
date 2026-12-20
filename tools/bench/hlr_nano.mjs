import { readFileSync, writeFileSync, readdirSync } from 'node:fs';
import { init } from '../../dist/nano.js';
await import('../../dist/nanodraw.js');
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const VIEWS = { front: { dir: [0, 1, 0], up: [0, 0, 1] }, top: { dir: [0, 0, -1], up: [0, 1, 0] }, iso: { dir: [-1, 1, -0.8], up: [0, 0, 1] } };
const dirn = process.argv[3], out = {};
for (const f of readdirSync(dirn).filter(f => f.endsWith('.step'))) {
  k.reset();
  const s = k.importStep(readFileSync(`${dirn}/${f}`)); const res = {};
  for (const [vn, v] of Object.entries(VIEWS)) {
    const t = performance.now(); let ls;
    try { ls = globalThis.NanoDraw.hiddenLines(k, s, v); } catch (e) { res[vn] = { error: String(e.message) }; continue; }
    if (process.env.POLY) { res[vn] = { vis: [], hid: [] }; for (const l of ls) { const p = []; for (let i = 0; i < l.points.length; i += 2) p.push([l.points[i], l.points[i + 1]]); res[vn][l.visible ? 'vis' : 'hid'].push(p); } continue; }
    const r = { ms: performance.now() - t, sharp: [0, 0], smooth: [0, 0], silhouette: [0, 0] };
    for (const l of ls) { let L = 0; for (let i = 2; i < l.points.length; i += 2) L += Math.hypot(l.points[i] - l.points[i - 2], l.points[i + 1] - l.points[i - 1]); r[l.kind][l.visible ? 0 : 1] += L; }
    res[vn] = r;
  }
  out[f.slice(0, -5)] = res;
}
writeFileSync(process.argv[2], JSON.stringify(out)); console.log(Object.keys(out).length);
