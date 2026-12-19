// IGES import on the shipped package: every OCCT-written IGES model (trimmed surfaces and
// B-rep solids) against the STEP import of the same model; a bad file is a Parse error.
import { readFileSync, readdirSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const dir = new URL('../models/iges/', import.meta.url);
const ext = readdirSync(new URL('../models/external/', import.meta.url));
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-30);
let n = 0;
for (const f of readdirSync(dir)) {
  const m = f.match(/^(.*)_m[01]\.igs$/);
  if (!m) continue;
  const stepName = ext.find(e => e.replace(/\.[^.]+$/, '') === m[1]);
  k.reset();
  const a = k.importStep(readFileSync(new URL(`../models/external/${stepName}`, import.meta.url)));
  const ma = k.massProperties(a);
  const t0 = performance.now();
  const b = k.importIges(readFileSync(new URL(f, dir)));
  const ms = performance.now() - t0;
  const mb = k.massProperties(b);
  const sa = k.explore(a, 'solid').length, sb = k.explore(b, 'solid').length;
  ok(sa === sb && rel(mb.area, ma.area) < 1e-8 && (sa === 0 || rel(mb.volume, ma.volume) < 1e-8),
    `${f}: ${sb} solids, area ${mb.area.toPrecision(10)} (STEP ${ma.area.toPrecision(10)}), ${ms.toFixed(1)} ms`);
  n++;
}
ok(n >= 14, `${n} IGES files`);
let threw = false;
try { k.importIges('not an IGES file'); } catch (e) { threw = e.codeName === 'Parse'; }
ok(threw, 'a file without IGES sections is a Parse error');
if (fails) { console.log(`${fails} failed`); process.exit(1); }
