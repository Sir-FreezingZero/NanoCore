// Milestone 6 end-to-end test on the shipped package: fitting, lofts, sweeps, offsets,
// hollow solids, thickening, draft and patterns against analytic values.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-12);
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const at = (o, axis = [0, 0, 1]) => ({ origin: o, axis });
const circleWire = (c, r, axis = [0, 0, 1]) => {
  const x = Math.abs(axis[2]) < 0.9 ? [axis[1], -axis[0], 0] : [1, 0, 0];
  const xn = Math.hypot(...x); const xd = x.map((v) => v / xn);
  const v = k.vertex(c.map((q, i) => q + r * xd[i]));
  return k.wire([k.edge(k.circle({ origin: c, axis, xDir: xd }, r), 0, 2 * Math.PI, v, v)]);
};
const timed = (f) => { const t = performance.now(); const r = f(); return [r, performance.now() - t]; };
const vol = (s) => k.massProperties(s).volume;
const valid = (s) => k.check(s).valid;

// fitting
const helix = Array.from({ length: 60 }, (_, i) => { const a = i * 0.2; return [2 * Math.cos(a), 2 * Math.sin(a), 0.3 * a]; });
const ic = k.interpolateCurve(helix);
ok(Number.isInteger(ic) && Math.abs(k.curveEval(ic, 0).point[0] - 2) < 1e-12 && Math.abs(k.curveEval(ic, 1).point[2] - 0.3 * 59 * 0.2) < 1e-12, 'interpolateCurve passes through the end points');
const dense = Array.from({ length: 400 }, (_, i) => { const a = i * 0.03; return [2 * Math.cos(a), 2 * Math.sin(a), 0.3 * a]; });
const ac = k.approximateCurve(dense, 1e-4);
ok(ac.error <= 1e-4, `approximateCurve within 1e-4 (max error ${ac.error.toExponential(2)})`);
const grid = []; for (let i = 0; i < 7; i++) for (let j = 0; j < 9; j++) { const u = i / 6, v = j / 8; grid.push([u, v, u * u * v - 0.5 * v * v * v + u * v]); }
const is = k.interpolateSurface(grid, 7, 9);
ok(Number.isInteger(is) && Math.abs(k.surfaceEval(is, 0, 0).point[2]) < 1e-12, 'interpolateSurface through a 7 x 9 grid');
const as = k.approximateSurface(grid, 7, 9, 1e-3);
ok(as.error <= 1e-3, `approximateSurface within 1e-3 (max error ${as.error.toExponential(2)})`);

// lofts
k.reset();
let [s, ms] = timed(() => k.loft([circleWire([0, 0, 0], 2), circleWire([0, 0, 3], 1)], { ruled: true }));
ok(valid(s) && rel(vol(s), 7 * Math.PI) < 1e-12, `ruled loft circle r2 -> r1: cone frustum volume exact (${ms.toFixed(1)} ms)`);
const rz = (z) => 1 + 0.5 * z - 0.1 * z * z;
[s, ms] = timed(() => k.loft([0, 1, 2, 3].map((z) => circleWire([0, 0, z], rz(z)))));
const exact = Math.PI * [1, 1, 0.05, -0.1, 0.01].reduce((a, c, i) => a + c * 3 ** (i + 1) / (i + 1), 0);
ok(valid(s) && rel(vol(s), exact) < 1e-12, `smooth loft through 4 circles: pi int r(z)^2 dz exact (${ms.toFixed(1)} ms)`);
s = k.loft([k.polygon([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]]), circleWire([0, 0, 2], 1)], { ruled: true });
ok(valid(s) && k.counts(s).faces === 6, 'square -> circle loft: 6 faces, valid');

// sweeps
k.reset();
const disk = (c, axis, r) => k.planarFace([circleWire(c, r, axis)]);
const v0 = k.vertex([0, 0, 0]), v1 = k.vertex([4, 0, 0]), v2 = k.vertex([7, 3, 0]), v3 = k.vertex([7, 8, 0]);
const r2 = Math.SQRT1_2;
const spine = k.wire([k.lineEdge(v0, v1), k.arc3(v1, [4 + 3 * r2, 3 - 3 * r2, 0], v2), k.lineEdge(v2, v3)]);
[s, ms] = timed(() => k.sweep(disk([0, 0, 0], [1, 0, 0], 0.5), spine));
const L = 4 + 1.5 * Math.PI + 5;
ok(valid(s) && rel(vol(s), Math.PI * 0.25 * L) < 1e-8 && k.counts(s).faces === 5, `Frenet pipe line+arc+line: volume = A L (rel ${rel(vol(s), Math.PI * 0.25 * L).toExponential(1)}), 5 faces (${ms.toFixed(1)} ms)`);
const arcSp = k.wire([k.arc3(k.vertex([0, 0, 0]), [5 - 5 * r2, 0, 5 * r2], k.vertex([5, 0, 5]))]);
s = k.sweep(disk([0, 0, 0], [0, 0, 1], 1), arcSp, { mode: 'fixed' });
ok(valid(s) && rel(vol(s), 5 * Math.PI) < 1e-9, 'fixed-orientation sweep along an arc: volume = A dz');
const guide = k.polygon([[2, 0, 0], [1, 0, 3]], false);
s = k.sweep(disk([0, 0, 0], [0, 0, 1], 2), k.polygon([[0, 0, 0], [0, 0, 3]], false), { mode: { guide } });
ok(valid(s) && rel(vol(s), 7 * Math.PI) < 1e-12, 'guided sweep (taper): cone frustum exact');
const hc = k.interpolateCurve(Array.from({ length: 161 }, (_, i) => { const a = i * 2 * Math.PI / 40; return [5 * Math.cos(a), 5 * Math.sin(a), 4 * a / (2 * Math.PI)]; }));
const d0 = k.curveEval(hc, 0);
const hv0 = k.vertex(d0.point), hv1 = k.vertex(k.curveEval(hc, 1).point);
[s, ms] = timed(() => k.sweep(disk(d0.point, d0.d1.map((x) => x / Math.hypot(...d0.d1)), 1), k.edge(hc, 0, 1, hv0, hv1)));
ok(valid(s) && k.counts(s).faces === 3, `4-turn helical spring: valid (${ms.toFixed(1)} ms)`);

// offsets, hollow, thicken, draft
k.reset();
const bx = k.box(10, 20, 30);
const steiner = 6000 + 2 * 2 * (200 + 600 + 300) + Math.PI * 4 * 60 + 4 / 3 * Math.PI * 8;
[s, ms] = timed(() => k.offset(bx, 2));
ok(valid(s) && rel(vol(s), steiner) < 1e-12 && k.counts(s).faces === 26, `box offset +2 (arc): Steiner volume exact, 26 faces (${ms.toFixed(1)} ms)`);
s = k.offset(bx, 2, { join: 'intersection' });
ok(valid(s) && rel(vol(s), 14 * 24 * 34) < 1e-12, 'box offset +2 (intersection) exact');
s = k.offset(k.sphere(4), -1.5);
ok(valid(s) && rel(vol(s), 4 / 3 * Math.PI * 2.5 ** 3) < 1e-12, 'sphere offset -1.5 exact');
const cube = k.box(10, 10, 10);
const top = k.explore(cube, 'face').filter((f) => k.boundingBox(f).min[2] > 9.99);
[s, ms] = timed(() => k.hollow(cube, top, 1));
ok(valid(s) && rel(vol(s), 424) < 1e-12 && k.counts(s).faces === 11, `hollow box, top open, wall 1: volume 424, 11 faces (${ms.toFixed(1)} ms)`);
const sq = k.planarFace([k.polygon([[0, 0, 0], [4, 0, 0], [4, 4, 0], [0, 4, 0]])]);
s = k.thicken(sq, 2);
ok(valid(s) && rel(vol(s), 32) < 1e-12, 'thicken a 4 x 4 square by 2: volume 32');
const sides = k.explore(cube, 'face').filter((f) => { const b = k.boundingBox(f); return b.max[2] - b.min[2] > 9.99; });
const a5 = 5 * Math.PI / 180, s1 = 10 - 20 * Math.tan(a5);
[s, ms] = timed(() => k.draft(cube, sides, a5));
ok(valid(s) && rel(vol(s), 10 / 3 * (100 + s1 * s1 + 10 * s1)) < 1e-12, `draft 4 sides by 5 deg: pyramid frustum exact (${ms.toFixed(1)} ms)`);

// patterns, unify
k.reset();
const pin = k.cylinder(1, 4, at([5, 0, -1]));
const pins = k.circularPattern(pin, [0, 0, 0], [0, 0, 1], Math.PI / 3, 6);
const plate = k.cut(k.cylinder(8, 2), pins);
ok(valid(plate) && rel(vol(plate), Math.PI * 128 - 12 * Math.PI) < 1e-12, 'circular pattern: 6-hole bolt circle exact');
const bar = k.linearPattern(k.box(2, 2, 2), [1.5, 0, 0], 5);
ok(valid(bar) && rel(vol(bar), 32) < 1e-12 && k.counts(bar).faces === 6, 'linear pattern of 5 overlapping cubes: one 8 x 2 x 2 bar, 6 faces');
const l = k.fuse(k.box(20, 10, 10), k.box(10, 10, 20));
const u = k.unify(l);
ok(valid(u) && k.counts(l).faces === 14 && k.counts(u).faces === 8 && rel(vol(u), vol(l)) < 1e-14, `unify: L-block ${k.counts(l).faces} -> ${k.counts(u).faces} faces`);
let err = null;
try { k.offset(k.sphere(4), -5); } catch (e) { err = e.codeName; }
ok(err === 'Degenerate', `offset through a sphere's centre raises ${err}`);

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
