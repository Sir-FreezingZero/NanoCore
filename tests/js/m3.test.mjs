// Milestone 3 end-to-end test on the shipped package: STEP import of every regular model
// in the test set against OCCT references (tolerance-aware), export and re-import.
import { existsSync, readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const ref = JSON.parse(readFileSync(new URL('../models/reference.json', import.meta.url)));
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const LARGE = ['KR600', 'RC_Buggy'];  // tracked separately (NOTES.md)

let n = 0, tImp = 0;
for (const [name, r] of Object.entries(ref)) {
  if (LARGE.some(p => name.includes(p))) continue;
  if (!existsSync(new URL(`../models/${name}`, import.meta.url))) continue;  // (not in the public repository)
  const bytes = readFileSync(new URL(`../models/${name}`, import.meta.url));
  k.reset();
  const t0 = performance.now();
  let s;
  try { s = k.importStep(bytes); } catch (e) { ok(false, `${name}: import threw ${e.message}`); continue; }
  const t1 = performance.now();
  tImp += t1 - t0; n++;
  const c = k.counts(s);
  const m = k.massProperties(s);
  const tol = r.tol_avg || 1e-7;
  const dv = Math.abs(m.volume - r.volume), da = Math.abs(m.area - r.area);
  // strict: 1e-6 relative; otherwise the volume must lie within the model's own
  // tolerance band |dV| <= A * tol_avg (the Rust test also checks area against L * tol_avg)
  const vol = r.solids > 0;  // an open shell's signed volume is not a property of the model
  const strict = (!vol || dv <= 1e-6 * Math.max(Math.abs(r.volume), 1e-9)) && da <= 1e-6 * r.area;
  const band = (!vol || dv <= r.area * tol) && da <= 1e-4 * r.area;
  ok(c.faces === r.faces && c.solids === r.solids && (strict || band),
    `${name}: ${strict ? 'strict' : 'tol-band'} ${c.solids} solids ${c.faces} faces, volume ${m.volume.toPrecision(10)} (OCCT ${r.volume.toPrecision(10)}), area rel ${(da / r.area).toExponential(1)}, import ${(t1 - t0).toFixed(1)} ms`);
}
console.log(`imported ${n} files, ${tImp.toFixed(0)} ms total`);

// export / re-import through the JS API
k.reset();
for (const [name, make] of [['box', () => k.box(10, 20, 30)], ['sphere', () => k.sphere(7)], ['cone', () => k.cone(6, 2, 10)], ['torus', () => k.torus(10, 2)]]) {
  for (const schema of ['AP214', 'AP203']) {
    const s = make();
    const m0 = k.massProperties(s);
    const text = k.exportStep(s, { schema });
    const s2 = k.importStep(text);
    const m1 = k.massProperties(s2);
    const e = Math.abs(m1.volume - m0.volume) / m0.volume;
    ok(text.startsWith('ISO-10303-21;') && text.includes(schema === 'AP203' ? 'CONFIG_CONTROL_DESIGN' : 'AUTOMOTIVE_DESIGN') && k.check(s2).valid && e < 1e-9,
      `${name} ${schema}: ${text.length} bytes, re-import valid, volume rel ${e.toExponential(1)}`);
  }
}
let threw = false;
try { k.importStep('ISO-10303-21; garbage'); } catch (e) { threw = e.codeName === 'Parse'; }
ok(threw, 'malformed STEP raises NanoError Parse');
console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
