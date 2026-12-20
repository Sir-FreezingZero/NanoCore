// The core's parallel ray caster and face queries; and hidden-line views from the
// drawing add-on (dist/nanodraw.js, loaded as a plain script, as an app would): exact
// lengths of the visible and hidden lines of simple parts.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
await import('../../dist/nanodraw.js');
const NanoDraw = globalThis.NanoDraw;

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));

// total length of the lines by visibility (and by kind)
function lengths(ls) {
  const r = { vis: 0, hid: 0, sharp: 0, smooth: 0, silhouette: 0 };
  for (const l of ls) {
    let L = 0;
    for (let i = 2; i < l.points.length; i += 2) L += Math.hypot(l.points[i] - l.points[i - 2], l.points[i + 1] - l.points[i - 1]);
    r[l.visible ? 'vis' : 'hid'] += L;
    r[l.kind] += L;
  }
  return r;
}
const near = (a, b, rel) => Math.abs(a - b) <= rel * Math.max(1, Math.abs(b));

// the ray caster: rays down through a box with a hole meet the top and bottom faces, or
// none in the hole; against the general ray query
{
  const b = k.cut(k.box(40, 30, 20), k.translate(k.cylinder(6, 40), [20, 15, -10]));
  const c = k.rayCaster(b, [0, 0, -1]);
  const r = c.cast([[5, 5, 30], [20, 15, 30], [26.5, 15, 30]]);
  ok(r[0].length === 2 && near(r[0][0].t, 10, 1e-9) && near(r[0][1].t, 30, 1e-9) && r[1].length === 0 && r[2].length === 2,
    `caster: hits ${r.map((x) => x.length)} (2, 0, 2), t ${r[0].map((h) => h.t)}`);
  const g = k.ray(b, [26.5, 15, 30], [0, 0, -1]);
  ok(g.length === 2 && r[2].every((h, i) => near(h.t, g[i].t, 1e-9) && (h.face & ~0x10000000) === (g[i].face & ~0x10000000)), 'caster agrees with ray()');
  // a cylinder's side seen edge-on is touched, not crossed
  const cy = k.cylinder(10, 30);
  const t = k.rayCaster(cy, [0, 1, 0]).cast([[10, -20, 15]])[0];
  ok(t.length >= 1 && t.every((h) => h.tangent), `caster: tangent touch on a cylinder (${t.length} hit, tangent ${t.map((h) => h.tangent)})`);
  k.rayCaster(cy, [1, 0, 0]);
  let threw = false;
  try { c.cast([[0, 0, 0]]); } catch { threw = true; }
  ok(threw, 'a newer caster retires the old one');
}
// face queries
{
  const cy = k.cylinder(10, 30);
  const side = k.explore(cy, 'face').find((f) => k.faceDomain(f).periods[0] > 0);
  const dm = k.faceDomain(side);
  ok(near(dm.periods[0], 2 * Math.PI, 1e-12) && near(dm.uv[3] - dm.uv[2], 30, 1e-9) && dm.spans[0] === 0, `faceDomain: period ${dm.periods[0].toFixed(6)}, height ${dm.uv[3] - dm.uv[2]}`);
  const fp = k.faceParam(side, [0, 12, 5]);
  ok(near(fp.distance, 2, 1e-9) && near(fp.uv[1], 5, 1e-9), `faceParam: distance ${fp.distance}, v ${fp.uv[1]}`);
  ok(k.inFace(side, [1, 5]) === 'in' && k.inFace(side, [1, 40]) === 'out' && k.inFace(side, [1, 30]) === 'on', 'inFace: in, out, on');
}

const front = { dir: [0, 1, 0], up: [0, 0, 1], deflection: 1e-3 };

// a box with a vertical hole, from the front: the outline visible; hidden, the hole's two
// sides (40), the back edges behind the outline (120) and the hole's circles, whose halves
// lie along the top and bottom of the outline (4 x 12)
{
  const b = k.cut(k.box(40, 30, 20), k.translate(k.cylinder(6, 40), [20, 15, -10]));
  const r = lengths(NanoDraw.hiddenLines(k, b, front));
  ok(near(r.vis, 120, 1e-6) && near(r.hid, 208, 2e-5), `box with hole, front: visible ${r.vis.toFixed(6)} (120), hidden ${r.hid.toFixed(6)} (208)`);
}
// a cylinder: two silhouettes and the circles' front halves; the back halves hidden
{
  const r = lengths(NanoDraw.hiddenLines(k, k.cylinder(10, 30), front));
  ok(near(r.vis, 100, 1e-5) && near(r.hid, 40, 1e-5) && near(r.silhouette, 60, 1e-6), `cylinder, front: visible ${r.vis.toFixed(6)} (100), hidden ${r.hid.toFixed(6)} (40), silhouettes ${r.silhouette.toFixed(6)} (60)`);
}
// a sphere: one silhouette circle, from any side; its seams are not drawn
for (const v of [front, { dir: [-1, 1, -0.8], up: [0, 0, 1], deflection: 1e-3 }]) {
  const r = lengths(NanoDraw.hiddenLines(k, k.sphere(12), v));
  ok(near(r.vis, 2 * Math.PI * 12, 1e-5) && r.hid === 0 && r.sharp === 0, `sphere: silhouette ${r.vis.toFixed(6)} (${(24 * Math.PI).toFixed(6)}), hidden ${r.hid}`);
}
// a fillet's borders are smooth edges
{
  const b = k.box(40, 30, 20);
  const r = lengths(NanoDraw.hiddenLines(k, k.fillet(b, k.explore(b, 'edge'), 4), front));
  ok(r.smooth > 0 && r.vis > 0, `filleted box: smooth edges ${r.smooth.toFixed(3)}`);
}
// bad input is refused
{
  let threw = false;
  try { NanoDraw.hiddenLines(k, k.box(1, 1, 1), { dir: [0, 0, 1], up: [0, 0, 1] }); } catch { threw = true; }
  ok(threw, 'up along the view direction is refused');
}
console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
