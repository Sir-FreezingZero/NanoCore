// STEP import joins faces where they meet, and makes none up. Exact volumes.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
let bad = 0;
const ok = (c, m) => { console.log(`${c ? 'PASS' : 'FAIL'} ${m}`); if (!c) bad++; };
const near = (a, b, r) => Math.abs(a - b) <= r * Math.abs(b);
const at = (x, y, z) => ({ origin: [x, y, z] });
// a shape's faces written one by one, each moved by up to d (no shared edges)
const loose = (s, d = 0) => k.exportStep(k.compound(k.explore(s, 'face').map((f, i) => k.translate(f, [d * ((i % 3) - 1), d * ((i % 2) - 0.5), d * (((i * 7) % 5) / 2 - 1)]))));
const plate = k.cut(k.box(40, 30, 20), k.cylinder(5, 40, at(20, 15, -5))), full = 24000 - Math.PI * 25 * 20;
const parts = (t) => { const s = k.importStep(t), so = k.explore(s, 'solid'); return { s, so, n: k.explore(s, 'face').length, v: so.map((x) => k.massProperties(x).volume), valid: so.every((x) => k.check(x).valid) }; };
let r = parts(loose(plate));
ok(r.so.length === 1 && r.valid && near(r.v[0], full, 1e-9), `loose faces make the solid: ${r.v}`);
r = parts(loose(plate, 0.002));
ok(r.so.length === 1 && near(r.v[0], full, 1e-3), `faces 0.002 apart too: ${r.v}`);
r = parts(k.exportStep(k.compound(k.explore(plate, 'face').slice(1))));
ok(r.so.length === 0 && r.n === k.explore(plate, 'face').length - 1, `one face missing: no solid, none made up (${r.n} faces)`);
r = parts(k.exportStep(k.compound([k.box(5, 5, 5, at(100, 0, 0)), ...k.explore(plate, 'face')])));
ok(r.so.length === 2 && r.valid, `beside a solid: two solids (${r.v})`);
r = parts(k.exportStep(k.compound([plate, k.planarFace([k.polygon([[60, 0, 0], [70, 0, 0], [70, 10, 0]])])])));
ok(r.so.length === 1 && r.n === k.explore(plate, 'face').length + 1, 'a surface beside a solid stays');
const hollow = k.cut(k.box(30, 30, 30), k.sphere(5, at(15, 15, 15)));
r = parts(loose(hollow));
ok(near(r.v.reduce((a, b) => a + b, 0), 27000 - 4 / 3 * Math.PI * 125, 1e-9) && r.so.length === 1, `a hollow part stays hollow: ${r.v}`);
console.log(bad ? `${bad} FAILED` : 'all passed'); process.exit(bad ? 1 : 0);
