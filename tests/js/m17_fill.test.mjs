// Filling a closed run of edges: the surface the boundary lies on where it is a simple one,
// else the least-bending face; on the shipped package, against exact surfaces.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const near = (a, b, t = 1e-6) => Math.abs(a - b) <= t * (1 + Math.abs(b));
const PI = Math.PI;
const tryIt = (name, f) => { try { f(); } catch (e) { ok(false, `${name}: ${e.message}`); } };
const area = (s) => k.massProperties(s).area;
const throws = (f) => { try { f(); return false; } catch { return true; } };
const key = (e) => (e & ~0x10000000) >>> 0;
const edges = (f) => k.explore(f, 'edge').map(key).filter(e => k.edgeInfo(e).curve !== null);
// a solid without its faces that `pick` takes: [the rest, the open edges, the area lost]
const open = (s, pick) => {
  const all = k.explore(s, 'face'), gone = all.filter(pick), rest = all.filter(f => !gone.includes(f));
  const n = new Map(); for (const f of rest) for (const e of edges(f)) n.set(e, (n.get(e) || 0) + 1);
  return [rest, [...n].filter(x => x[1] === 1).map(x => x[0]), gone.reduce((a, f) => a + area(f), 0)];
};
const boxAt = (f, lo, hi) => { const b = k.boundingBox(f); return b.min.every((x, i) => x >= lo[i] - 1e-6) && b.max.every((x, i) => x <= hi[i] + 1e-6); };

// ---------------------------------------------------------------- the surface it lies on
const exact = (name, s, pick, opt) => tryIt(name, () => {
  const v = k.massProperties(s).volume, [rest, es, want] = open(s, pick);
  const f = k.fill(es, opt), r = k.sew([...rest, f]);
  ok(k.check(f).valid && near(area(f), want, 1e-9) && k.kind(r) === 'solid' && k.check(r).valid && near(k.massProperties(r).volume, v, 1e-9), `${name}: area ${area(f).toFixed(6)} (${want.toFixed(6)}), solid of the same volume`);
});
const filleted = (s, r) => k.fillet(s, k.explore(s, 'edge'), r);
const rb = filleted(k.box(20, 30, 10), 2);
exact('corner of a rounded box (sphere)', rb, f => boxAt(f, [18, 28, 8], [20, 30, 10]));
exact('edge of a rounded box (cylinder)', rb, f => boxAt(f, [18, 2, 8], [20, 28, 10]));
exact('edge of a rounded box, tangent to its neighbours', rb, f => boxAt(f, [18, 2, 8], [20, 28, 10]), { tangentTo: k.explore(rb, 'face') });
exact('flat side', rb, f => boxAt(f, [2, 2, 10], [18, 28, 10]));
const wedge = (pts, a) => k.revolve(k.planarFace([k.polygon(pts, true)]), [0, 0, 0], [0, 0, 1], a);
exact('cone sector', wedge([[2, 0, 0], [8, 0, 0], [5, 0, 7], [2, 0, 7]], 1.2), f => { const b = k.boundingBox(f); return b.max[2] > 6.9 && b.min[2] < 0.1 && b.max[0] > 7.9 && b.min[1] < 0.1 && b.max[1] > 4; });
{ const c = k.circle({ origin: [10, 0, 0], axis: [0, -1, 0] }, 3), v = k.vertex([13, 0, 0]), w = k.vertex([10, 0, 3]), o = k.vertex([10, 0, 0]);
  const e = k.edge(c, 0, PI / 2, v, w), l1 = k.edge(k.line([10, 0, 0], [1, 0, 0]), 0, 3, o, v), l2 = k.edge(k.line([10, 0, 3], [0, 0, -1]), 0, 3, w, o);
  exact('torus sector', k.revolve(k.planarFace([k.wire([l1, e, l2])]), [0, 0, 0], [0, 0, 1], 1.5), f => { const b = k.boundingBox(f); return b.max[2] > 2.9 && b.max[0] > 12.9 && b.min[1] < 0.1 && b.max[1] > 9 && near(area(f), 3 * 1.5 * (10 * PI / 2 + 3), 1e-6); }); }

// ---------------------------------------------------------------- the least-bending face
// a square patch of z = sum c x^p y^q (degree <= 3), its edges lines of constant x or y
const polar = (n, p, a, b, i) => { const t = Array.from({ length: n }, (_, j) => j < i ? b : a); let e = [1]; for (const x of t) e = [1, ...e.slice(1).map((v, j) => v + x * e[j]), x * e[e.length - 1]]; const C = [[1, 3, 3, 1]][0][p]; return e[p] / C; };
const K4 = [0, 0, 0, 0, 1, 1, 1, 1];
const grid = (terms, xs, ys) => { // faces sharing edges: [i][j] over the cells
  const z = (x, y) => terms.reduce((s, [c, p, q]) => s + c * x ** p * y ** q, 0);
  const V = xs.map(x => ys.map(y => k.vertex([x, y, z(x, y)])));
  const lerp = (a, b, i) => a + (b - a) * i / 3, I = [0, 1, 2, 3];
  const curve = (pts) => k.nurbsCurve({ degree: 3, points: pts, knots: K4 });
  const H = ys.map((y, j) => xs.slice(1).map((x1, i) => k.edge(curve(I.map(m => [lerp(xs[i], x1, m), y, terms.reduce((s, [c, p, q]) => s + c * polar(3, p, xs[i], x1, m) * y ** q, 0)])), 0, 1, V[i][j], V[i + 1][j])));
  const W = xs.map((x, i) => ys.slice(1).map((y1, j) => k.edge(curve(I.map(m => [x, lerp(ys[j], y1, m), terms.reduce((s, [c, p, q]) => s + c * polar(3, q, ys[j], y1, m) * x ** p, 0)])), 0, 1, V[i][j], V[i][j + 1])));
  return xs.slice(1).map((x1, i) => ys.slice(1).map((y1, j) => {
    const s = k.nurbsSurface({ degree: [3, 3], knotsU: K4, knotsV: K4, points: I.map(a => I.map(b => [lerp(xs[i], x1, a), lerp(ys[j], y1, b), terms.reduce((t, [c, p, q]) => t + c * polar(3, p, xs[i], x1, a) * polar(3, q, ys[j], y1, b), 0)])) });
    const [b, r, t, l] = [H[j][i], W[i + 1][j], H[j + 1][i], W[i][j]];
    k.pcurve(b, s, k.line2([0, 0], [1, 0])); k.pcurve(t, s, k.line2([0, 1], [1, 0])); k.pcurve(l, s, k.line2([0, 0], [0, 1])); k.pcurve(r, s, k.line2([1, 0], [0, 1]));
    return k.face(s, [k.wire([b, r, k.reversed(t), k.reversed(l)])]);
  }));
};
const plate = (name, terms, tangent, tol, opt = {}) => tryIt(name, () => {
  const g = grid(terms, [-15, -5, 6, 15], [-14, -4, 5, 14]), mid = g[1][1], ring = g.flat().filter(f => f !== mid);
  const f = k.fill(edges(mid), { ...opt, ...(tangent ? { tangentTo: ring } : {}) }), s = k.faceSurface(f);
  const z = (x, y) => terms.reduce((t, [c, p, q]) => t + c * x ** p * y ** q, 0);
  let dev = 0; for (let x = -4.8; x < 6; x += 0.6) for (let y = -3.8; y < 5; y += 0.6) dev = Math.max(dev, k.closestPoint(f, [x, y, z(x, y)]).distance);
  const sh = k.sew([...ring, f], { tolerance: 1e-3 });
  const r = k.check(sh), one = k.explore(sh, 'shell').length === 1;
  ok(k.check(f).valid && r.valid && one && dev < tol && near(area(f), area(mid), 1e-4), `${name}: ${dev.toExponential(1)} off it, area ${area(f).toFixed(5)} (${area(mid).toFixed(5)}), sews to the rest`);
});
plate('bilinear saddle, boundary alone', [[0.05, 1, 1]], false, 4e-3); // (OCCT 8.7e-4: neither is told the slopes)
plate('saddle x^2 - y^2, tangent', [[0.03, 2, 0], [-0.03, 0, 2]], true, 1e-4);
plate('dome, tangent', [[-0.03, 2, 0], [-0.02, 0, 2], [0.01, 1, 1]], true, 1e-4);
plate('x^3 - 3 x y^2, tangent', [[0.002, 3, 0], [-0.006, 1, 2]], true, 5e-4); // (OCCT 2.1e-2)
tryIt('five-sided', () => {
  const p = [[0, 0, 0], [10, 0, 2], [13, 8, -1], [5, 14, 3], [-3, 8, 0]], w = k.polygon(p, true), f = k.fill(w);
  const gap = Math.max(...p.map((a, i) => { const b = p[(i + 1) % 5]; let d = 0; for (let t = 0; t <= 1; t += 1 / 64) d = Math.max(d, k.closestPoint(f, a.map((x, j) => x + (b[j] - x) * t)).distance); return d; }));
  ok(k.check(f).valid && gap < 1e-3, `five straight sides out of plane: valid, ${gap.toExponential(1)} off its boundary, area ${area(f).toFixed(4)}`);
});
tryIt('through a point', () => {
  const v = k.vertex([10, 0, 0]), w = k.wire([k.edge(k.circle({ origin: [0, 0, 0] }, 10), 0, 2 * PI, v, v)]);
  const f = k.fill(w, { through: [[0, 0, 3]] }), d = k.closestPoint(f, [0, 0, 3]).distance;
  ok(k.check(f).valid && d < 1e-4 && area(f) > 100 * PI * 1.02 && area(f) < 100 * PI * 1.15, `a disc raised through a point 3 up: ${d.toExponential(1)} off it, area ${area(f).toFixed(3)}`);
  ok(near(area(k.fill(w)), 100 * PI), 'a circle alone: a flat disc');
});
ok(throws(() => k.fill(k.polygon([[0, 0, 0], [5, 0, 0], [5, 5, 1]], false))), 'refuses an open boundary');
ok(throws(() => k.fill(k.explore(k.box(1, 2, 3), 'edge'))), 'refuses edges that are not one run');
console.log(fails ? `${fails} failed` : 'all passed');
process.exit(fails ? 1 : 0);
