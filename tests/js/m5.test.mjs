// Milestone 5 end-to-end test on the shipped package: fillets and chamfers vs OCCT and
// analytic values, transforms, sewing, wire gap fixing, history.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-12);
const ref = JSON.parse(readFileSync(new URL('../models/reference.json', import.meta.url)));
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const at = (o) => ({ origin: o, axis: [0, 0, 1], xDir: [1, 0, 0] });
const mid = (e) => { const bb = k.boundingBox(e); return bb.min.map((v, i) => (v + bb.max[i]) / 2); };

// OCCT references: all edges of a 20 cube
for (const [name, f] of [['fillet_box', (b, es) => k.fillet(b, es, 3)], ['small_fillet', (b, es) => k.fillet(b, es, 0.05)], ['chamfer_box', (b, es) => k.chamfer(b, es, 2)]]) {
  k.reset();
  const b = k.box(20, 20, 20);
  const t0 = performance.now();
  const s = f(b, k.explore(b, 'edge'));
  const ms = performance.now() - t0;
  const r = ref[`synthetic/${name}.step`], m = k.massProperties(s), c = k.counts(s);
  ok(k.check(s).valid && c.faces === r.faces && c.edges === r.edges && c.vertices === r.vertices && rel(m.volume, r.volume) < 1e-9 && rel(m.area, r.area) < 1e-9,
    `${name}: F/E/V ${c.faces}/${c.edges}/${c.vertices} (OCCT ${r.faces}/${r.edges}/${r.vertices}), volume rel ${rel(m.volume, r.volume).toExponential(1)}, area rel ${rel(m.area, r.area).toExponential(1)}, ${ms.toFixed(1)} ms`);
}

// one edge: fillet removes (1 - pi/4) r^2 L; chamfer 2 x 3 removes 3 L; history
k.reset();
const b = k.box(10, 20, 30);
const edge = k.explore(b, 'edge').find((e) => { const m = mid(e); return Math.abs(m[0] - 10) < 1e-9 && Math.abs(m[1] - 20) < 1e-9; });
const fl = k.fillet(b, edge, 2);
const opF = k.lastOperation;
const gen = k.generated(opF, k.tag(edge));
const flTags = k.explore(fl, 'face').map((f) => k.tag(f));
ok(k.check(fl).valid && rel(k.massProperties(fl).volume, 6000 - (1 - Math.PI / 4) * 4 * 30) < 1e-12 && gen.length >= 1 && gen.every((t) => flTags.includes(t)) && k.isDeleted(opF, k.tag(edge)),
  `single edge fillet: volume exact, ${gen.length} generated face(s) in the result, edge deleted`);
const ch = k.chamfer(b, edge, 2, 3);
ok(k.check(ch).valid && rel(k.massProperties(ch).volume, 6000 - 3 * 30) < 1e-12, 'chamfer 2 x 3: volume exact');
const ca = k.chamferAngle(b, edge, 2, Math.PI / 6);
ok(k.check(ca).valid && rel(k.massProperties(ca).volume, 6000 - 0.5 * 4 * Math.tan(Math.PI / 6) * 30) < 1e-12, 'chamfer 2 @ 30 deg: volume exact');
let err = null;
try { k.fillet(b, edge, -1); } catch (e) { err = e.codeName; }
ok(err === 'InvalidArg', `negative radius raises ${err}`);

// transforms
const lens = k.common(k.sphere(10), k.sphere(10, at([12, 0, 0])));
const m0 = k.massProperties(lens);
for (const [name, f, s3] of [['translate', (s) => k.translate(s, [5, -3, 7]), 1], ['rotate', (s) => k.rotate(s, [1, 2, 3], [0.3, -0.5, 0.8], 0.9), 1],
  ['scale 2.5', (s) => k.scale(s, [1, -1, 2], 2.5), 15.625], ['mirror', (s) => k.mirror(s, [3, 0, 0], [1, 1, 0]), 1]]) {
  const t = f(lens);
  const m = k.massProperties(t);
  ok(k.check(t).valid && rel(m.volume, m0.volume * s3) < 1e-9 && m.volume > 0, `${name} of a Boolean lens: valid, volume rel ${rel(m.volume, m0.volume * s3).toExponential(1)}`);
}
const tr = k.translate(b, [1, 2, 3]);
const opT = k.lastOperation;
const top = k.explore(b, 'face')[0];
const img = k.modified(opT, k.tag(top));
ok(img.length === 1 && k.explore(tr, 'face').map((f) => k.tag(f)).includes(img[0]), 'transform history: face -> its image');

// sewing: a filleted cube exploded into 26 loose faces (each nudged by 1e-6)
k.reset();
const cube = k.box(20, 20, 20);
const fb = k.fillet(cube, k.explore(cube, 'edge'), 3);
const loose = k.explore(fb, 'face').map((f, i) => k.translate(f, [1e-6 * Math.sin(i), 1e-6 * Math.cos(i), 0]));
const t1 = performance.now();
const sewn = k.sew(loose, { tolerance: 1e-5 });
const msSew = performance.now() - t1;
ok(k.kind(sewn) === 'solid' && k.check(sewn).valid && rel(k.massProperties(sewn).volume, k.massProperties(fb).volume) < 1e-6,
  `sew 26 loose faces of a filleted cube: ${k.kind(sewn)}, valid, volume rel ${rel(k.massProperties(sewn).volume, k.massProperties(fb).volume).toExponential(1)}, ${msSew.toFixed(1)} ms`);

// wire gap fixing
const seg = (a, b2) => k.lineEdge(k.vertex(a), k.vertex(b2));
const w = k.fixWire([seg([0, 0, 0], [10, 0, 0]), seg([0, 10, 0], [10, 10 + 1e-5, 0]), seg([10 + 1e-5, 0, 0], [10, 10, 0]), seg([0, 1e-5, 0], [0, 10, 0])], { tolerance: 1e-4 });
const sq = k.planarFace([w]);
ok(k.check(sq).valid && Math.abs(k.massProperties(sq).area - 100) < 1e-3, `fixWire: shuffled, reversed, gaps 1e-5 -> closed square, area ${k.massProperties(sq).area.toFixed(6)}`);

// validity: a self-intersecting (bow-tie) wire is reported
const vs = [[0, 0, 0], [10, 10, 0], [10, 0, 0], [0, 10, 0]].map((p) => k.vertex(p));
const bw = k.wire(vs.map((v, i) => k.lineEdge(v, vs[(i + 1) % 4])));
const bow = k.face(k.planeSurface(at([0, 0, 0])), [bw]);
const rep = k.check(bow);
ok(!rep.valid && rep.selfIntersections > 0, `bow-tie wire detected (selfIntersections ${rep.selfIntersections})`);

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
