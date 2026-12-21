// Defeaturing over STEP files: every curved face of every solid removed on its own.
//   node dfx_nano.mjs out.json DIR
// Per file and face (by centroid and area): ok, valid, volume after, ms, or the error.
import { readFileSync, writeFileSync, readdirSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const dir = process.argv[3], out = {};
// optional: only the cases listed in $LIST ("part index" per line)
const only = process.env.LIST ? new Set(readFileSync(process.env.LIST, 'utf8').split('\n').filter(Boolean).map((l) => l.split(' ').slice(0, 2).join(' '))) : null;
const flat = (f) => { const d = k.faceDomain(f); return d.periods[0] === 0 && d.periods[1] === 0 && d.spans[0] === 0 && d.range[0] === -Infinity && d.range[2] === -Infinity && k.surfaceEval(k.faceSurface(f), 0, 0).du !== undefined && isPlane(f); };
const isPlane = (f) => { const s = k.faceSurface(f), a = k.surfaceEval(s, 0, 0).normal, b = k.surfaceEval(s, 1.7, -2.3).normal; return Math.abs(a[0] * b[0] + a[1] * b[1] + a[2] * b[2] - 1) < 1e-12; };
for (const file of readdirSync(dir).filter((f) => f.endsWith('.step') && (!only || [...only].some((x) => x.startsWith(f.replace(/\.step$/, '') + ' ')))).sort()) {
  k.reset();
  let s;
  try { s = k.importStep(readFileSync(`${dir}/${file}`)); } catch { continue; }
  const sol = k.explore(s, 'solid')[0];
  if (!sol) continue;
  const v0 = k.massProperties(sol).volume, res = [];
  let ci = -1;
  for (const f of k.explore(sol, 'face')) {
    if (isPlane(f)) continue;
    ci++;
    if (only && !only.has(`${file.replace(/\.step$/, '')} ${ci}`)) { res.push({ skipped: true }); continue; }
    const m = k.massProperties(f), rec = { c: Array.from(m.areaCenter), a: m.area };
    const mk = k.mark(), t = performance.now();
    try {
      const r = k.removeFaces(sol, [f]);
      rec.ms = performance.now() - t;
      rec.valid = k.check(r).valid;
      rec.volume = k.massProperties(r).volume;
    } catch (e) { rec.ms = performance.now() - t; rec.error = e.codeName || String(e); }
    k.rollback(mk);
    res.push(rec);
  }
  out[file.replace(/\.step$/, '')] = { volume: v0, faces: res };
  writeFileSync(process.argv[2], JSON.stringify(out));
  console.error(`${file} ${res.length} faces, ok ${res.filter((r) => r.volume !== undefined).length}, slowest ${Math.max(0, ...res.map((r) => r.ms)).toFixed(0)} ms`);
}
writeFileSync(process.argv[2], JSON.stringify(out));
const all = Object.values(out).flatMap((x) => x.faces);
console.log(`files ${Object.keys(out).length}, faces ${all.length}, ok ${all.filter((r) => r.volume !== undefined).length}, valid ${all.filter((r) => r.valid).length}`);
