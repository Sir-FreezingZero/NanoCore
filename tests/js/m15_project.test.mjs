// Sheets (extrude / revolve of wires and edges) and projection of edges and wires onto
// shapes, on the shipped package: exact or independently integrated lengths and areas.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const near = (a, b, t = 1e-6) => Math.abs(a - b) <= t * (1 + Math.abs(b));
const PI = Math.PI;
const tryIt = (name, f) => { try { f(); } catch (e) { ok(false, `${name}: ${e.message}`); } };
const throws = (f) => { try { f(); return false; } catch { return true; } };
// length by a fine sum over the curve itself
const length = (s) => k.explore(s, 'edge').reduce((L, e) => {
  const i = k.edgeInfo(e), n = 4000; let l = 0, p = null;
  for (let j = 0; j <= n; j++) { const q = k.curveEval(i.curve, i.range[0] + (i.range[1] - i.range[0]) * j / n).point; if (p) l += Math.hypot(q[0] - p[0], q[1] - p[1], q[2] - p[2]); p = q; }
  return L + l; }, 0);
const integral = (f, a, b, n = 20000) => { let s = 0; const h = (b - a) / n; for (let i = 0; i < n; i++) s += f(a + (i + 0.5) * h); return s * h; };
const area = (s) => k.massProperties(s).area;

const circle = (r, z = 30, o = [0, 0]) => { const v = k.vertex([o[0] + r, o[1], z]); return k.wire([k.edge(k.circle({ origin: [...o, z] }, r), 0, 2 * PI, v, v)]); };
const square = (a, z = 30, o = [0, 0]) => k.polygon([[o[0] - a, o[1] - a, z], [o[0] + a, o[1] - a, z], [o[0] + a, o[1] + a, z], [o[0] - a, o[1] + a, z]], true);
const box = k.translate(k.box(20, 20, 20), [-10, -10, -10]);
const sph = k.sphere(10);
const cyl = k.rotate(k.translate(k.cylinder(10, 40), [0, 0, -20]), [0, 0, 0], [0, 1, 0], PI / 2); // along x

// ---------------------------------------------------------------- sheets
tryIt('extrude wire', () => { const s = k.extrude(square(3), [0, 0, 5]); ok(k.kind(s) === 'shell' && k.counts(s).faces === 4 && k.check(s).valid && near(area(s), 120), 'extrude a closed square wire: shell, 4 faces, area 120'); });
tryIt('extrude open wire', () => { const s = k.extrude(k.polygon([[0, 0, 0], [3, 0, 0], [3, 4, 0]], false), [0, 0, 2]); ok(k.kind(s) === 'shell' && k.check(s).valid && near(area(s), 14), 'extrude an open wire: shell, area 14'); });
tryIt('extrude edge', () => { const s = k.extrude(k.explore(circle(4), 'edge')[0], [0, 0, 3]); ok(k.kind(s) === 'face' && k.check(s).valid && near(area(s), 24 * PI), 'extrude a circle edge: one cylinder face, area 24 pi'); });
tryIt('oblique', () => { const s = k.extrude(k.polygon([[0, 0, 0], [5, 0, 0]], false), [3, 0, 4]); ok(near(area(s), 20) && k.check(s).valid, 'extrude a line obliquely: area 20'); });
tryIt('extrude face still solid', () => { const s = k.extrude(k.planarFace([square(3)]), [0, 0, 5]); ok(k.kind(s) === 'solid' && near(k.massProperties(s).volume, 180), 'extrude a face: still a solid, volume 180'); });
tryIt('revolve wire', () => { const s = k.revolve(k.polygon([[3, 0, 0], [5, 0, 0], [5, 0, 4]], false), [0, 0, 0], [0, 0, 1]); ok(k.kind(s) === 'shell' && k.check(s).valid && near(area(s), PI * 16 + 40 * PI), 'revolve an open wire: annulus and cylinder, area 56 pi'); });
tryIt('revolve part turn', () => { const s = k.revolve(k.polygon([[0, 0, 0], [5, 0, 0], [5, 0, 4]], false), [0, 0, 0], [0, 0, 1], PI / 2); ok(k.check(s).valid && near(area(s), (25 * PI + 40 * PI) / 4), 'revolve a wire from the axis a quarter turn: area 65 pi / 4'); });
tryIt('revolve closed', () => { const s = k.revolve(k.wire([k.edge(k.circle({ origin: [10, 0, 0], axis: [0, 1, 0] }, 2), 0, 2 * PI, ...(() => { const e = k.curveEval(k.circle({ origin: [10, 0, 0], axis: [0, 1, 0] }, 2), 0).point; const v = k.vertex([...e]); return [v, v]; })())]), [0, 0, 0], [0, 0, 1]); ok(k.check(s).valid && near(area(s), 4 * PI * PI * 20), 'revolve a circle: torus sheet, area 80 pi^2'); });
ok(throws(() => k.revolve(k.polygon([[3, 0, 0], [5, 0, 0], [5, 2, 4]], false), [0, 0, 0], [0, 0, 1])), 'revolve refuses a wire not in a plane with the axis');
ok(throws(() => k.extrude(box, [0, 0, 1])), 'extrude refuses a solid');

// ---------------------------------------------------------------- projection
const proj = (name, target, prof, dir, want, closed) => tryIt(name, () => {
  const r = k.project(target, prof, dir), ws = k.children(r);
  const ls = ws.map(length);
  const shut = ws.every(w => { const d = new Map(); for (const v of k.explore(w, 'edge').flatMap(e => { const i = k.explore(e, 'vertex'); return i.length === 1 ? [i[0], i[0]] : i; })) d.set(v & 0xfffffff, (d.get(v & 0xfffffff) || 0) + 1); return [...d.values()].every(x => x === 2); });
  ok(ws.length === want.length && want.every((w, i) => near(ls[i], w, 1e-5)) && shut === closed && ws.every(w => k.kind(w) === 'wire' && k.check(w).valid), `${name}: ${ls.map(x => x.toFixed(6))} (${want.map(x => x.toFixed(6))})${closed ? ', closed' : ', open'}`);
});
proj('square on a box, both sides', box, square(3), [0, 0, -1], [24, 24], true);
proj('circle on a sphere', sph, circle(4), [0, 0, -1], [8 * PI, 8 * PI], true);
const onCyl = 4 * integral(t => { const y = 4 * Math.sin(t), dz = y * 4 * Math.cos(t) / Math.sqrt(100 - y * y); return Math.hypot(4, dz); }, 0, PI / 2);
proj('circle on a cylinder', cyl, circle(4), [0, 0, -1], [onCyl, onCyl], true);
proj('square on a cylinder', cyl, square(3), [0, 0, -1], [12 + 40 * Math.asin(0.3), 12 + 40 * Math.asin(0.3)], true);
// (its image runs down the walls the direction is parallel to: one closed loop, OCCT 80.55175)
proj('line across a box, longer than it', box, k.polygon([[-15, 0, 30], [15, 5, 30]], false), [0, 0, -1], [40 + 40 * Math.hypot(1, 1 / 6)], true);
proj('one edge', box, k.explore(circle(4), 'edge')[0], [0, 0, -1], [8 * PI, 8 * PI], true);
proj('from inside, one face target', k.explore(box, 'face').find(f => k.boundingBox(f).min[2] > 9), square(3, 0), [0, 0, 1], [24], true);
proj('oblique onto a box top', k.explore(box, 'face').find(f => k.boundingBox(f).min[2] > 9), square(2, 30, [-6, 0]), [0.3, 0, -1], [16], true);
{ // around a hole wider than half the square: four corners stay on the plate's top
  const top = (s) => k.explore(s, 'face').find(f => k.boundingBox(f).min[2] > 9);
  const plate = k.cut(box, k.translate(k.cylinder(5, 40), [0, 0, -20]));
  const L = 4 - 3; // square half-side 4, hole meets it at 3
  proj('square over a hole, four corners', top(plate), square(4), [0, 0, -1], Array(4).fill(2 * L), false); }
{ // a free curve on a sphere: every projected point stays on both
  tryIt('spline on a sphere', () => {
    const c = k.interpolateCurve([[-5, -3, 30], [-2, 3, 30], [2, -2, 30], [5, 4, 30]]);
    const a = k.vertex([-5, -3, 30]), b = k.vertex([5, 4, 30]), i0 = k.curveEval(c, 0).point;
    ok(near(i0[0], -5), 'spline starts at parameter 0');
    const r = k.project(sph, k.edge(c, 0, 1, a, b), [0, 0, -1]), ws = k.children(r);
    let off = 0;
    for (const e of k.explore(ws[0], 'edge')) { const i = k.edgeInfo(e); for (let j = 0; j <= 50; j++) off = Math.max(off, Math.abs(Math.hypot(...k.curveEval(i.curve, i.range[0] + (i.range[1] - i.range[0]) * j / 50).point) - 10)); }
    ok(ws.length === 2 && off < 1e-6 && k.massProperties(ws[0]).area === 0 && k.boundingBox(ws[0]).min[2] > 0, `spline on a sphere: 2 runs, nearest first, within ${off.toExponential(1)} of it`);
  }); }
tryIt('miss', () => ok(k.children(k.project(box, square(3, 30, [100, 0]), [0, 0, -1])).length === 0, 'a miss is an empty compound'));
ok(throws(() => k.project(box, square(3), [0, 0, 0])), 'zero direction refused');
ok(throws(() => k.project(box, box, [0, 0, 1])), 'a solid profile refused');

// ---------------------------------------------------------------- imprint, emboss, engrave
const same = (name, s, tool, faces) => tryIt(name, () => { const r = k.imprint(s, tool); ok(k.kind(r) === (k.kind(s) === 'face' && faces > 1 ? 'shell' : k.kind(s)) && k.counts(r).faces === faces && k.check(r).valid && near(area(r), area(s)) && near(k.massProperties(r).volume, k.massProperties(s).volume), `${name}: ${faces} faces, same area and volume, valid`); });
const down = (w) => k.extrude(w, [0, 0, -30]);
const side = k.explore(cyl, 'face').find(f => area(f) > 1000);
same('imprint a circle on a cylinder', cyl, down(circle(4)), 4);
same('imprint a cylinder face alone', side, down(circle(4)), 2);
same('imprint a circle on a sphere', sph, down(circle(4)), 2);
same('imprint a line across a box', box, down(k.polygon([[-15, 0, 30], [15, 5, 30]], false)), 7);
same('imprint two circles', box, [down(circle(2, 30, [-5, 0])), down(circle(2, 30, [5, 0]))], 8);
same('imprint a line ending inside a face: nothing divided', box, down(k.polygon([[-15, 0, 30], [0, 0, 30]], false)), 6);
same('imprint that misses', box, down(circle(2, 30, [50, 0])), 6);
tryIt('emboss', () => { // a pad of height h on a cylinder of radius R over area A: A h (1 + h / 2R)
  const patch = k.explore(k.imprint(cyl, down(circle(4))), 'face').find(f => { const b = k.boundingBox(f); return b.min[2] > 5 && b.max[0] - b.min[0] < 9; });
  const A = 4 * integral(t => 4 * Math.cos(t) * 4 * Math.cos(t) * 10 / Math.sqrt(100 - 16 * Math.sin(t) ** 2), 0, PI / 2);
  ok(near(area(patch), A), `circle's patch on the cylinder: area ${area(patch).toFixed(6)} (${A.toFixed(6)})`);
  const up = k.fuse(cyl, k.thicken(patch, 1)), inn = k.cut(cyl, k.thicken(patch, -1));
  ok(k.check(up).valid && near(k.massProperties(up).volume, 4000 * PI + A * 1.05), `emboss 1 mm: volume ${k.massProperties(up).volume.toFixed(5)}`);
  ok(k.check(inn).valid && near(k.massProperties(inn).volume, 4000 * PI - A * 0.95), `engrave 1 mm: volume ${k.massProperties(inn).volume.toFixed(5)}`);
});

console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
