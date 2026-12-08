// B-rep view data: per face its own triangles (to colour faces apart), every edge sampled
// from its own 3D curve (not the mesh), every vertex. Writes JSON for tools/brep_view.py.
// usage: node tools/brep_view.mjs DEFS.json PART [STEPS] > out.json   (or FILE.nk instead of DEFS PART)
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { step } from '../tests/parts/parts.mjs';
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
let p;
if (process.argv[2].endsWith('.nk')) p = k.load(readFileSync(process.argv[2]));
else {
  const d = JSON.parse(readFileSync(process.argv[2])).find((x) => x.name === process.argv[3]);
  const n = process.argv[4] ? +process.argv[4] : d.steps.length;
  d.steps.slice(0, n).forEach((s) => { p = step(k, p, s); });
}
const m = k.tessellate(p, { deflection: 0.005, angle: 0.1 });
const P = Array.from(m.positions), I = m.indices;
const faces = m.faces.map((f) => ({ id: f.face >>> 0, area: k.massProperties(f.face).area, tri: Array.from(I.slice(3 * f.start, 3 * (f.start + f.count))) }));
const edges = k.explore(p, 'edge').map((e) => {
  const { curve, range } = k.edgeInfo(e);
  if (curve === null) return null; // degenerate (pole)
  const pts = [];
  for (let i = 0; i <= 96; i++) pts.push(...k.curveEval(curve, range[0] + (range[1] - range[0]) * i / 96).point);
  return { id: e >>> 0, pts };
}).filter(Boolean);
const verts = k.explore(p, 'vertex').map((v) => Array.from(k.vertexPoint(v)));
console.log(JSON.stringify({ pos: P, faces, edges, verts, valid: k.check(p).valid }));
