// Milestone 7 end-to-end test on the shipped package: distance, closest point, ray
// casting, adjacency and lineage queries, native files, undo/redo, STL.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const at = (o, axis = [0, 0, 1], xDir = [1, 0, 0]) => ({ origin: o, axis, xDir });
const near = (a, b, t = 1e-10) => Math.abs(a - b) <= t * (1 + Math.abs(b));

// distances
const b1 = k.box(10, 10, 10);
let d = k.distance(b1, k.box(5, 5, 5, at([13, 14, 15])));
ok(near(d.distance, Math.sqrt(50), 1e-12) && k.kind(d.shapeA) === 'vertex' && k.kind(d.shapeB) === 'vertex', `box corner to box corner: ${d.distance.toFixed(12)} between two vertices`);
d = k.distance(k.sphere(4), k.sphere(3, at([7, 8, 9])));
ok(near(d.distance, Math.sqrt(194) - 7) && Math.abs(Math.hypot(...d.pointA) - 4) < 1e-10, `sphere to sphere: ${d.distance.toFixed(12)} (exact ${(Math.sqrt(194) - 7).toFixed(12)})`);
d = k.distance(k.cylinder(2, 20, at([0, 0, -10])), k.cylinder(2, 20, at([-10, 8, 0], [1, 0, 0], [0, 1, 0])));
ok(near(d.distance, 4), `skew cylinders: ${d.distance.toFixed(12)}`);
ok(k.distance(b1, k.box(2, 2, 2, at([4, 4, 4]))).distance === 0, 'box inside box: 0');
const tor = k.torus(10, 2);
const c = k.closestPoint(tor, [0, 0, 5]);
ok(near(c.distance, Math.sqrt(125) - 2) && k.kind(c.shape) === 'face', `closest point on a torus: ${c.distance.toFixed(12)}`);

// rays
let h = k.ray(tor, [-20, 0, 0], [1, 0, 0]);
ok(h.length === 4 && [8, 12, 28, 32].every((t, i) => near(h[i].t, t)), `ray through a torus: t = ${h.map((x) => x.t.toFixed(6)).join(', ')}`);
const plate = k.cut(k.box(20, 20, 4, at([-10, -10, 0])), k.cylinder(3, 6, at([0, 0, -1])));
ok(k.ray(plate, [1, 1, 10], [0, 0, -1]).length === 0, 'ray down a hole misses');
h = k.ray(plate, [5, 1, 10], [0, 0, -1]);
ok(h.length === 2 && near(h[0].t, 6) && k.kind(h[0].face) === 'face', 'ray beside the hole: top and bottom faces');

// adjacency and lineage
const e = k.explore(b1, 'edge')[0];
ok(k.ancestors(b1, e, 'face').length === 2 && k.ancestors(b1, k.explore(b1, 'vertex')[0], 'edge').length === 3, 'adjacency: 2 faces per edge, 3 edges per vertex of a box');
const top = k.explore(b1, 'face').find((f) => k.boundingBox(f).min[2] > 9.99);
const t0 = k.tag(top);
const cut = k.cut(b1, k.cylinder(2, 20, at([5, 5, -5])));
const fl = k.fillet(cut, k.explore(cut, 'edge').filter((x) => { const b = k.boundingBox(x); return b.min[2] > 9.99 && b.max[0] - b.min[0] < 4.1; }), 0.5);
const desc = k.descendants(t0);
const finalTags = new Set(k.explore(fl, 'face').map((f) => k.tag(f)));
const inFinal = desc.filter((t) => finalTags.has(t));
const topNow = k.explore(fl, 'face').filter((f) => inFinal.includes(k.tag(f)) && k.boundingBox(f).min[2] > 9.99);
ok(topNow.length === 1 && k.parents(k.tag(topNow[0])).length >= 1, `the box's top face traced through cut and fillet: ${desc.length} descendants, ${inFinal.length} in the final solid (its trimmed image and a fillet face grown from its hole edge)`);

// native files
const parts = [fl, tor, k.loft([0, 1, 2].map((z) => { const v = k.vertex([1 + z * 0.3, 0, z * 2]); return k.wire([k.edge(k.circle(at([0, 0, z * 2]), 1 + z * 0.3), 0, 2 * Math.PI, v, v)]); }))];
const files = parts.map((s) => [k.save(s), k.massProperties(s)]);
k.reset();
for (const [bytes, m0] of files) {
  // into a fresh kernel: identical numbers and tags, so saving again gives the same bytes
  const r = k.load(bytes);
  const m1 = k.massProperties(r);
  const again = k.save(r);
  ok(k.check(r).valid && m0.volume === m1.volume && m0.area === m1.area && again.length === bytes.length && again.every((x, i) => x === bytes[i]),
    `native save/load (${bytes.length} bytes): valid, volume and area bit-identical, re-save identical`);
  k.reset();
}
const tor2 = k.torus(10, 2);
let err = null;
try { const b = k.save(tor2); b[10] ^= 1; k.load(b); } catch (x) { err = x.codeName; }
ok(err === 'Parse', `damaged file raises ${err}`);

// undo / redo
k.reset();
const base = k.box(10, 10, 10);
const m = k.mark();
const h0 = k.hash();
const s2 = k.fillet(base, k.explore(base, 'edge'), 1);
const v1 = k.massProperties(s2).volume;
const h1 = k.hash();
k.rollback(m);
const undone = k.hash() === h0;
k.redo();
ok(undone && k.hash() === h1 && k.massProperties(s2).volume === v1, 'rollback then redo restores the exact states');

// STL
const sp = k.sphere(10);
const bin = k.exportStl(sp, { deflection: 0.05 });
const n = new DataView(bin.buffer).getUint32(80, true);
const asc = k.exportStl(sp, { deflection: 0.05, ascii: true });
let vol = 0;
const dv = new DataView(bin.buffer);
for (let i = 0; i < n; i++) {
  const o = 84 + 50 * i + 12, p = [0, 1, 2].map((j) => [0, 1, 2].map((q) => dv.getFloat32(o + 12 * j + 4 * q, true)));
  vol += (p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1]) - p[0][1] * (p[1][0] * p[2][2] - p[1][2] * p[2][0]) + p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0])) / 6;
}
ok(bin.length === 84 + 50 * n && asc.split('\n').filter((l) => l.startsWith('vertex')).length === 3 * n && Math.abs(vol / (4 / 3 * Math.PI * 1000) - 1) < 5e-3,
  `STL: ${n} triangles, binary ${bin.length} bytes, ASCII ${asc.length} bytes, enclosed volume within ${(Math.abs(vol / (4 / 3 * Math.PI * 1000) - 1)).toExponential(1)}`);

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
