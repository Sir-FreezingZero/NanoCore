// Saves a STEP part before and after removing one of its curved faces (as numbered by
// dfx_nano.mjs), for tools/brep_view.mjs.   node dfx_view.mjs FILE.step INDEX OUTPREFIX
import { readFileSync, writeFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const [file, idx, out] = process.argv.slice(2);
const isPlane = (f) => { const s = k.faceSurface(f), a = k.surfaceEval(s, 0, 0).normal, b = k.surfaceEval(s, 1.7, -2.3).normal; return Math.abs(a[0] * b[0] + a[1] * b[1] + a[2] * b[2] - 1) < 1e-12; };
const sol = k.explore(k.importStep(readFileSync(file)), 'solid')[0];
const f = k.explore(sol, 'face').filter((x) => !isPlane(x))[+idx];
writeFileSync(`${out}_before.nk`, k.save(sol));
const r = k.removeFaces(sol, [f]);
writeFileSync(`${out}_after.nk`, k.save(r));
const v = (s) => k.massProperties(s).volume.toFixed(3);
console.log(`volume ${v(sol)} -> ${v(r)}, faces ${k.counts(sol).faces} -> ${k.counts(r).faces}, valid ${k.check(r).valid}`);
