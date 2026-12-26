// Grooves deleted from flat, round and free-form walls, plain and chamfered, one at a time and
// after a trip through STEP. Volumes against the part before the grooves were cut.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
let bad = 0;
const ok = (c, m) => { console.log(`${c ? 'PASS' : 'FAIL'} ${m}`); if (!c) bad++; };
const at = (x, y, z) => ({ origin: [x, y, z] }), vol = (s) => k.massProperties(s).volume, faces = (s) => k.explore(s, 'face');
const R = 60, r = 2.5, arc = [-0.2, -0.07, 0.07, 0.2].map((a) => [R * Math.sin(a), -R * Math.cos(a)]);
const c = k.interpolateCurve([[0, 0, 0], [15, 1.5, 0], [30, -1, 0], [45, -3, 0], [60, 1, 0], [80, 0, 0]]);
const v = [[0, 0, 0], [80, 0, 0], [80, 30, 0], [0, 30, 0]].map((p) => k.vertex(p));
const wavy = k.extrude(k.planarFace([k.wire([k.edge(c, 0, 1, v[0], v[1]), k.lineEdge(v[1], v[2]), k.lineEdge(v[2], v[3]), k.lineEdge(v[3], v[0])])]), [0, 0, 10]);
const onWavy = [20, 28, 36, 44].map((x) => { let lo = 0, hi = 1; for (let i = 0; i < 50; i++) { const m = (lo + hi) / 2; if (k.curveEval(c, m).point[0] < x) lo = m; else hi = m; } return k.curveEval(c, lo).point; });
const box = (e) => k.boundingBox(e), rim = (e) => box(e).min[2] > 9.999 || box(e).max[2] < 1e-3;
const parts = {
  flat: [k.box(80, 30, 10), [20, 28, 36, 44].map((x) => [x, 0]), (e) => rim(e) && box(e).max[1] < 1e-6],
  round: [k.cylinder(R, 10), arc, rim],
  'free-form': [wavy, onWavy, (e) => rim(e) && box(e).max[0] - box(e).min[0] > 70 && box(e).max[1] < 6],
};
for (const [name, [plain, spots, edge]] of Object.entries(parts)) for (const chamfered of [false, true]) {
  const part = chamfered ? k.chamfer(plain, k.explore(plain, 'edge').filter(edge), 1.5) : plain;
  let cut = part;
  for (const [x, y] of spots) cut = k.unify(k.cut(cut, k.cylinder(r, 60, at(x, y, -20))));
  for (const via of ['', ' after STEP']) {
    let s = via ? k.explore(k.importStep(k.exportStep(cut)), 'solid')[0] : cut;
    let done = 0;
    try {
      for (const [x, y] of spots) {
        const f = faces(s).filter((f) => k.faceType(f) === 'cylinder').find((f) => { const b = box(f); return b.max[0] < x + r + 0.01 && b.min[0] > x - r - 0.01 && b.max[1] < y + r + 0.01 && b.min[1] > y - r - 0.01 && b.max[1] - b.min[1] > 1.2; });
        s = k.removeFaces(s, [f]); done++;
      }
    } catch (e) { console.log('  ', e.message); }
    ok(done === 4 && k.check(s).valid && Math.abs(vol(s) - vol(part)) < 1e-5 * vol(part), `${name} wall${chamfered ? ', chamfered' : ''}${via}: ${done} grooves gone, volume ${vol(s).toFixed(3)} (${vol(part).toFixed(3)}), ${faces(s).length} faces (${faces(part).length})`);
  }
}
console.log(bad ? `${bad} FAILED` : 'all passed'); process.exit(bad ? 1 : 0);
