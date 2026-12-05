// Milestone 2 end-to-end test on the shipped package: primitives, sweeps, mass
// properties vs OCCT references, tessellation, queries, timings, memory.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const rel = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-9);
const ref = JSON.parse(readFileSync(new URL('../models/reference.json', import.meta.url)));
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));

const prims = {
  box: () => k.box(10, 20, 30), cylinder: () => k.cylinder(5, 12), cone: () => k.cone(6, 2, 10),
  sphere: () => k.sphere(7), torus: () => k.torus(10, 2),
};
for (const [name, make] of Object.entries(prims)) {
  const t0 = performance.now();
  const s = make();
  const t1 = performance.now();
  const r = ref[`synthetic/${name}.step`];
  const m = k.massProperties(s);
  const c = k.counts(s);
  const bb = k.boundingBox(s);
  const ine = m.inertia.flat();
  const imax = Math.max(...r.inertia.flat().map(Math.abs));
  const err = Math.max(rel(m.volume, r.volume), rel(m.area, r.area),
    ...m.center.map((x, i) => Math.abs(x - r.center[i]) / 30), ...ine.map((x, i) => Math.abs(x - r.inertia.flat()[i]) / imax),
    ...[...bb.min, ...bb.max].map((x, i) => Math.max(0, Math.abs(x - r.bbox[i]) - 1.01e-7) / 30));
  ok(err < 1e-9 && c.faces === r.faces && c.edges === r.edges && c.vertices === r.vertices && k.check(s).valid,
    `${name}: V/E/F ${c.vertices}/${c.edges}/${c.faces}, volume ${m.volume.toFixed(9)} (OCCT ${r.volume.toFixed(9)}), worst rel diff ${err.toExponential(2)}, build ${(t1 - t0).toFixed(3)} ms`);
}

// sweep from JS-built profile: L-shape with an arc corner, extruded and revolved
const v = [[0, 0, 0], [6, 0, 0], [6, 2, 0], [2, 2, 0]].map(p => k.vertex(p));
const v4 = k.vertex([0, 4, 0]);
const es = [k.lineEdge(v[0], v[1]), k.lineEdge(v[1], v[2]), k.lineEdge(v[2], v[3]), k.arc3(v[3], [Math.SQRT2, 2 + Math.SQRT2, 0], v4), k.lineEdge(v4, v[0])];
const face = k.planarFace([k.wire(es)]);
const fa = k.massProperties(face).area;
const pr = k.extrude(face, [0, 0, 3]);
ok(k.check(pr).valid && rel(k.massProperties(pr).volume, fa * 3) < 1e-12, `extruded JS profile: valid, volume = area x 3 (${(fa * 3).toFixed(6)})`);
const rv = k.revolve(face, [0, -1, 0], [1, 0, 0], Math.PI / 2);
const pm = k.massProperties(face);
ok(k.check(rv).valid && rel(k.massProperties(rv).volume, fa * (pm.areaCenter[1] + 1) * Math.PI / 2) < 1e-10, `revolved JS profile 90 deg: valid, Pappus volume`);

// tessellation: watertight by welded ids, normals unit
for (const [name, s] of [['sphere', k.sphere(7)], ['torus', k.torus(10, 2)], ['revolved', rv]]) {
  const t0 = performance.now();
  const m = k.tessellate(s, { deflection: 0.01, angle: 0.3 });
  const t1 = performance.now();
  const edges = new Map();
  for (let i = 0; i < m.indices.length; i += 3) for (let j = 0; j < 3; j++) {
    const a = m.ids[m.indices[i + j]], b = m.ids[m.indices[i + (j + 1) % 3]];
    const key = a < b ? `${a},${b}` : `${b},${a}`;
    edges.set(key, (edges.get(key) || 0) + (a < b ? 1 : -1) * 1000 + 1);
  }
  const bad = [...edges.values()].filter(x => x !== 2).length;
  let nbad = 0; for (let i = 0; i < m.normals.length; i += 3) if (Math.abs(Math.hypot(m.normals[i], m.normals[i + 1], m.normals[i + 2]) - 1) > 1e-5) nbad++;
  ok(bad === 0 && nbad === 0, `${name} mesh: ${m.indices.length / 3} triangles, ${m.faces.length} faces, ${m.edges.length} edge polylines, watertight, ${(t1 - t0).toFixed(1)} ms`);
}

// entity queries
const cyl = k.cylinder(2, 5);
const fcs = k.explore(cyl, 'face');
const side = fcs.find(f => { const s = k.faceSurface(f); const e = k.surfaceEval(s, 0.3, 1); return Math.abs(Math.hypot(e.point[0], e.point[1]) - 2) < 1e-12; });
ok(fcs.length === 3 && side !== undefined, 'explore + faceSurface + surfaceEval find the cylindrical face');
const ev = k.surfaceEval(k.faceSurface(side), 0, 0);
ok(Math.abs(ev.normal[0] - 1) < 1e-12, `surface normal at (0,0): ${ev.normal.map(x => x.toFixed(3))}`);
ok(k.children(k.explore(cyl, 'edge')[0]).every(x => k.kind(x) === 'vertex'), 'children of an edge are vertices');
try { k.extrude(fcs[0], [0, 0, 0]); ok(false, 'zero extrusion'); } catch (e) { ok(e.codeName === 'Degenerate', `zero extrusion -> ${e.codeName}`); }
try { k.torus(1, 2); ok(false, 'bad torus'); } catch (e) { ok(e.codeName === 'Degenerate', `torus r > R -> ${e.codeName}`); }

// timing and memory: 100 primitive builds + mass props
k.reset(); k.resetPeak();
const t0 = performance.now();
for (let i = 0; i < 20; i++) { k.box(1 + i, 2, 3); k.cylinder(1, 2 + i); k.cone(2, 1, 3); k.sphere(1 + i); k.torus(5, 1 + i * 0.1); }
const t1 = performance.now();
console.log(`INFO 100 primitives: ${((t1 - t0) / 100).toFixed(3)} ms each; heap used ${k.memory().used} B, peak ${k.memory().peak} B`);
const big = k.sphere(50);
const t2 = performance.now(); const mm = k.tessellate(big, { deflection: 0.01, angle: 0.2 }); const t3 = performance.now();
console.log(`INFO sphere r=50 at deflection 0.01: ${mm.indices.length / 3} triangles in ${(t3 - t2).toFixed(1)} ms; peak heap ${k.memory().peak} B`);
const t4 = performance.now(); for (let i = 0; i < 10; i++) k.massProperties(big); const t5 = performance.now();
console.log(`INFO sphere mass properties: ${((t5 - t4) / 10).toFixed(2)} ms`);
console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
