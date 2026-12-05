// Milestone 1 end-to-end test of the shipped package (dist/nano.wasm + dist/nano.js) in Node.
import { readFileSync } from 'node:fs';
import { init, NanoError } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const eq = (a, b) => JSON.stringify(a) === JSON.stringify(b);

const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
ok(k.version === '0.1.0', `version ${k.version}`);

function cube(s) {
  const P = [[0, 0, 0], [s, 0, 0], [s, s, 0], [0, s, 0], [0, 0, s], [s, 0, s], [s, s, s], [0, s, s]];
  const F = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];
  const V = P.map(p => k.vertex(p));
  const E = new Map();
  const faces = F.map(f => {
    const es = f.map((a, i) => {
      const b = f[(i + 1) % 4], key = Math.min(a, b) + ',' + Math.max(a, b);
      if (!E.has(key)) {
        const [i0, i1] = [Math.min(a, b), Math.max(a, b)];
        const d = P[i1].map((x, j) => x - P[i0][j]);
        E.set(key, k.edge(k.line(P[i0], d), 0, s, V[i0], V[i1]));
      }
      return a < b ? E.get(key) : k.reversed(E.get(key));
    });
    const [p0, p1, p3] = [P[f[0]], P[f[1]], P[f[3]]];
    const u = p1.map((x, j) => x - p0[j]), v = p3.map((x, j) => x - p0[j]);
    const n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    return k.face(k.planeSurface({ origin: p0, axis: n, xDir: u }), [k.wire(es)]);
  });
  return { solid: k.solid([k.shell(faces)]), faces };
}

const { solid, faces } = cube(10);
ok(k.kind(solid) === 'solid', 'kind solid');
const c = k.counts(solid);
ok(eq(c, { vertices: 8, edges: 12, wires: 6, faces: 6, shells: 1, solids: 1, compounds: 0 }), `counts ${JSON.stringify(c)}`);
const eu = k.euler(solid);
ok(eu.genus === 0 && eu.vertices - eu.edges + eu.faces === 2, `euler ${JSON.stringify(eu)}`);
const chk = k.check(solid);
ok(chk.valid, `check ${JSON.stringify(chk)}`);

// orientation defect through the API
const bad = k.solid([k.shell([k.reversed(faces[0]), ...faces.slice(1)])]);
const chk2 = k.check(bad);
ok(!chk2.valid && chk2.badOrientation === 4 && chk2.first.codeName === 'Orientation', `flipped face detected ${JSON.stringify(chk2)}`);
ok(k.check(solid).valid, 'input solid unchanged (non-destructive)');

// structured errors
try { k.cylinderSurface({}, -1); ok(false, 'negative radius rejected'); }
catch (e) { ok(e instanceof NanoError && e.codeName === 'Degenerate' && e.info === -1 && e.entity === null, `error ${e.message}`); }
try { k.edge(k.line([0, 0, 0], [1, 0, 0]), 0, 1, faces[0], faces[1]); ok(false, 'wrong kind'); }
catch (e) { ok(e.codeName === 'WrongKind' && e.entity === faces[0], `error ${e.message}`); }
try { k.setTolerance({ lin: -1 }); ok(false, 'bad tolerance'); }
catch (e) { ok(e.codeName === 'InvalidArg', `error ${e.message}`); }
try { k.nurbsCurve({ degree: 2, points: [[0, 0, 0], [1, 1, 0], [2, 0, 0]], knots: [0, 0, 1, 0.5, 1, 1] }); ok(false, 'bad knots'); }
catch (e) { ok(e.codeName === 'InvalidArg', `error ${e.message}`); }

// geometry table entries all construct
const curve = k.nurbsCurve({ degree: 2, points: [[1, 0, 0], [1, 1, 0], [0, 1, 0]], weights: [1, Math.SQRT1_2, 1], knots: [0, 0, 0, 1, 1, 1] });
const surf = k.nurbsSurface({ degree: [1, 1], points: [[[0, 0, 0], [0, 1, 0]], [[1, 0, 0], [1, 1, 1]]], knotsU: [0, 0, 1, 1], knotsV: [0, 0, 1, 1] });
const ids = [k.circle({}, 2), k.ellipse({ axis: [0, 1, 0] }, 3, 1), curve, surf, k.coneSurface({}, 1, 0.3), k.sphereSurface({}, 2), k.torusSurface({}, 5, 1),
  k.extrusionSurface(curve, [0, 0, 1]), k.revolutionSurface(curve, [0, 0, 0], [0, 0, 1]), k.offsetSurface(surf, 0.5),
  k.line2([0, 0], [1, 0]), k.circle2([0, 0], [1, 0], 1), k.nurbsCurve2({ degree: 1, points: [[0, 0], [1, 1]], knots: [0, 0, 1, 1] })];
ok(ids.every(i => Number.isInteger(i) && i >= 0), `geometry ids ${ids}`);

// tolerance model round trip
k.setTolerance({ lin: 1e-6 });
ok(k.tolerance.lin === 1e-6 && k.tolerance.ang === 1e-12, `tolerance ${JSON.stringify(k.tolerance)}`);
k.setTolerance({ lin: 1e-7 });

// rollback restores the exact state
const h0 = k.hash();
const m = k.mark();
cube(3);
ok(k.hash() !== h0, 'state changed');
k.rollback(m);
ok(k.hash() === h0, `rollback restores hash ${h0.toString(16)}`);

// determinism: same build in a fresh kernel gives the same hash
k.reset(); cube(7); const ha = k.hash();
k.reset(); cube(7); const hb = k.hash();
ok(ha === hb, `deterministic hash ${ha.toString(16)}`);

// memory accounting and a lineage tag
const mem = k.memory();
ok(mem.used > 0 && mem.peak >= mem.used && mem.footprint >= mem.used, `memory ${JSON.stringify(mem)}`);
ok(k.tag(faces[0]) > 0, 'tags');

// memory: build 200 cubes, report peak heap
k.reset(); k.resetPeak();
const t0 = performance.now();
for (let i = 0; i < 200; i++) cube(1 + i);
const t1 = performance.now();
console.log(`INFO 200 hand-built cubes: ${(t1 - t0).toFixed(1)} ms, heap used ${k.memory().used} B, peak ${k.memory().peak} B`);

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
