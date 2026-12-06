// Milestone 4 end-to-end test on the shipped package: Booleans vs OCCT references,
// point-in-solid, the public intersection API, history, a 100-feature model (memory)
// and a 10-feature rebuild benchmark.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-12);
const ref = JSON.parse(readFileSync(new URL('../models/reference.json', import.meta.url)));
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const at = (o) => ({ origin: o, axis: [0, 0, 1], xDir: [1, 0, 0] });

// the OCCT-built synthetic Boolean models, same inputs
const cases = {
  box_hole: () => k.cut(k.box(40, 40, 10), k.cylinder(5, 12, at([20, 20, -1]))),
  coincident_boxes: () => k.fuse(k.box(10, 10, 10), k.box(10, 10, 10, at([10, 0, 0]))),
  partial_coincident: () => k.fuse(k.box(10, 10, 10), k.box(10, 10, 10, at([5, 5, 0]))),
  sphere_minus_box: () => k.cut(k.sphere(10), k.box(20, 20, 20)),
  sphere_lens: () => k.common(k.sphere(10), k.sphere(10, at([12, 0, 0]))),
  tangent_cylinders: () => k.fuse(k.cylinder(5, 10), k.cylinder(5, 10, at([10, 0, 0]))),
  torus_cylinder_tangent: () => k.fuse(k.torus(10, 2), k.cylinder(8, 10, at([0, 0, -5]))),
};
for (const [name, make] of Object.entries(cases)) {
  k.reset();
  const t0 = performance.now();
  const s = make();
  const ms = performance.now() - t0;
  const r = ref[`synthetic/${name}.step`];
  const m = k.massProperties(s);
  const c = k.counts(s);
  const v = k.check(s).valid;
  ok(v && rel(m.volume, r.volume) < 1e-6 && rel(m.area, r.area) < 1e-6 && c.solids === r.solids && c.faces === r.faces,
    `${name}: S/F/E/V ${c.solids}/${c.faces}/${c.edges}/${c.vertices} (OCCT ${r.solids}/${r.faces}/${r.edges}/${r.vertices}), valid ${v}, volume rel ${rel(m.volume, r.volume).toExponential(1)}, area rel ${rel(m.area, r.area).toExponential(1)}, ${ms.toFixed(1)} ms`);
}

// point in solid
k.reset();
const b = k.box(10, 10, 10);
const cls = [[[5, 5, 5], 'in'], [[15, 5, 5], 'out'], [[10, 5, 5], 'on'], [[5, 5, 10], 'on']].map(([p, w]) => [k.classify(b, p), w]);
ok(cls.every(([g, w]) => g === w), `classify box: ${cls.map((x) => x[0]).join(', ')}`);

// intersection API
const sp = k.sphereSurface(at([0, 0, 0]), 5);
const ln = k.line([-10, 0, 0], [1, 0, 0]);
const hits = k.intersectCurveSurface(ln, [0, 20], sp);
ok(hits.length === 2 && Math.abs(hits[0].t - 5) < 1e-12 && Math.abs(hits[1].t - 15) < 1e-12, `line/sphere hits at t = ${hits.map((h) => h.t).join(', ')}`);
const pl = k.planeSurface(at([0, 0, 3]));
const br = k.intersectSurfaces(pl, sp, { min: [-10, -10, -10], max: [10, 10, 10] });
ok(br.length === 1 && br[0].closed, `plane/sphere: ${br.length} closed branch`);
const pl2 = k.planeSurface(at([1, 1, 3]));
ok(k.intersectSurfaces(pl, pl2, { min: [-10, -10, -10], max: [10, 10, 10] }) === 'coincident', 'coplanar planes: coincident');
const l2 = k.line([2, -5, 0], [0, 1, 0]);
const cc = k.intersectCurves(ln, [0, 20], l2, [0, 10]);
ok(cc.length === 1 && Math.abs(cc[0].t1 - 12) < 1e-9 && Math.abs(cc[0].t2 - 5) < 1e-9, `crossing lines at t1 = ${cc[0]?.t1}, t2 = ${cc[0]?.t2}`);

// history: the box's top face is Modified by drilling, the tool's caps Deleted
k.reset();
const plate = k.box(40, 40, 10);
const tool = k.cylinder(5, 12, at([20, 20, -1]));
const top = k.explore(plate, 'face').find((f) => k.boundingBox(f).min[2] > 9.99);
const drilled = k.cut(plate, tool);
const op = k.lastOperation;
const imgs = k.modified(op, k.tag(top));
const resTags = k.explore(drilled, 'face').map((f) => k.tag(f));
const caps = k.explore(tool, 'face').filter((f) => { const bb = k.boundingBox(f); return bb.max[2] - bb.min[2] < 1e-9; });
ok(imgs.length === 1 && resTags.includes(imgs[0]) && caps.every((f) => k.isDeleted(op, k.tag(f))), `history: top face -> ${imgs.length} image(s) in result, ${caps.length} caps deleted`);
// inputs are not modified (non-destructive)
ok(k.counts(plate).faces === 6 && rel(k.massProperties(plate).volume, 16000) < 1e-12 && k.check(plate).valid, 'inputs unchanged after cut');

// errors
let threw = null;
try { k.fuse(123456, b); } catch (e) { threw = e.codeName; }
ok(threw === 'InvalidHandle' || threw === 'WrongKind', `invalid argument raises ${threw}`);

// 100-feature model: a plate drilled and bossed 99 times; peak heap and time
k.reset();
k.resetPeak();
const t100 = performance.now();
let part = k.box(200, 200, 20);
let nf = 1, worst = 0;
for (let i = 0; i < 99; i++) {
  const x = 10 + (i % 10) * 19, y = 10 + Math.floor(i / 10) * 19;
  const t1 = performance.now();
  if (i % 3 === 2) part = k.fuse(part, k.cylinder(3, 8, at([x, y, 18])));
  else part = k.cut(part, k.cylinder(2.5 + (i % 2), 30, at([x, y, -5])));
  worst = Math.max(worst, performance.now() - t1);
  nf++;
}
const ms100 = performance.now() - t100;
const m100 = k.massProperties(part), c100 = k.counts(part), mem = k.memory();
const holes = [...Array(99).keys()].filter((i) => i % 3 !== 2);
const bosses = 99 - holes.length;
const exact = 200 * 200 * 20 - holes.reduce((s, i) => s + Math.PI * (2.5 + (i % 2)) ** 2 * 20, 0) + bosses * Math.PI * 9 * 6;
ok(k.check(part).valid && rel(m100.volume, exact) < 1e-9 && mem.peak < 16e6,
  `100-feature model: ${c100.faces} faces, volume ${m100.volume.toFixed(6)} (exact ${exact.toFixed(6)}), valid, ${ms100.toFixed(0)} ms total, slowest op ${worst.toFixed(1)} ms, peak heap ${(mem.peak / 1e6).toFixed(2)} MB (< 16 MB)`);

// rebuild benchmark: replay a 10-feature model (median of 5)
const feat10 = () => {
  k.reset();
  let p = k.box(100, 60, 20);
  p = k.cut(p, k.cylinder(8, 30, at([25, 30, -5])));
  p = k.cut(p, k.cylinder(8, 30, at([75, 30, -5])));
  p = k.fuse(p, k.cylinder(12, 15, at([50, 30, 18])));
  p = k.cut(p, k.box(20, 70, 8, at([40, -5, -1])));
  p = k.fuse(p, k.sphere(6, at([50, 30, 33])));
  p = k.cut(p, k.cylinder(3, 60, at([50, 30, -10])));
  p = k.cut(p, k.box(6, 6, 30, at([5, 5, -5])));
  p = k.fuse(p, k.box(10, 10, 5, at([85, 45, 19])));
  return p;
};
const times = [];
let p10;
for (let i = 0; i < 5; i++) { const t = performance.now(); p10 = feat10(); times.push(performance.now() - t); }
times.sort((a, b) => a - b);
ok(k.check(p10).valid, `10-feature rebuild: median ${times[2].toFixed(1)} ms (host), result valid, ${k.counts(p10).faces} faces`);

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
