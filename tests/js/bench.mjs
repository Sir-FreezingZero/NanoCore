// Benchmarks against the targets in docs/DESIGN.md section 8 (host threshold = LE-1
// target / 8). Run on the shipped package in Node. Each figure is the median of runs.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const med = (f, n = 7) => { const t = []; for (let i = 0; i < n; i++) { const a = performance.now(); f(); t.push(performance.now() - a); } t.sort((a, b) => a - b); return t[n >> 1]; };
const poly = (n, r) => Array.from({ length: n }, (_, i) => { const a = 2 * Math.PI * i / n, rr = i % 2 ? r * 0.6 : r; return [rr * Math.cos(a), rr * Math.sin(a), 0]; });
const rows = [];
const row = (name, ms, target) => rows.push({ name, ms, target, ok: ms <= target });
k.reset();
row('primitive (avg of box/cyl/cone/sphere/torus)', med(() => { k.box(1, 2, 3); k.cylinder(1, 2); k.cone(2, 1, 3); k.sphere(1); k.torus(5, 1); }) / 5, 0.125);
const f32 = k.planarFace([k.polygon(poly(32, 10))]);
row('extrude 32-edge profile', med(() => k.extrude(f32, [0, 0, 5])), 0.625);
const p32 = k.planarFace([k.polygon(poly(32, 3).map(([x, y]) => [x + 6, 0, y]))]);
row('revolve 32-edge profile (full turn)', med(() => k.revolve(p32, [0, 0, 0], [0, 0, 1])), 0.625);
const big = k.extrude(k.planarFace([k.polygon(poly(998, 50))]), [0, 0, 10]);
const bigTor = (() => { const ts = []; for (let i = 0; i < 10; i++) ts.push(k.torus(10 + i, 2)); return k.compound(ts); })();
console.log(`model A: ${k.counts(big).faces} faces (extruded 998-gon); model B: 10 tori`);
row('mass properties, 1000-face model A', med(() => k.massProperties(big)), 12.5);
row('tessellate 1000-face model A (defl 0.1)', med(() => k.tessellate(big, { deflection: 0.1 }), 5), 25);
row('tessellate 10 tori (defl 0.1, curved)', med(() => k.tessellate(bigTor, { deflection: 0.1 }), 5), 25);
row('bounding box, model A', med(() => k.boundingBox(big)), 12.5);
k.resetPeak();
k.tessellate(big, { deflection: 0.1 });
console.log(`peak heap during model A tessellation: ${k.memory().peak} B, total used ${k.memory().used} B`);
console.log('| Benchmark | Host median (ms) | Host threshold (ms) | LE-1 estimate (x8) | Met |');
console.log('|---|---|---|---|---|');
for (const r of rows) console.log(`| ${r.name} | ${r.ms.toFixed(3)} | ${r.target} | ${(r.ms * 8).toFixed(2)} ms | ${r.ok ? 'yes' : 'NO'} |`);
