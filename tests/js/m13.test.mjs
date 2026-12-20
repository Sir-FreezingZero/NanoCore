// Hidden-line views: exact lengths of the visible and hidden lines of simple parts.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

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
const front = { dir: [0, 1, 0], up: [0, 0, 1], deflection: 1e-3 };

// a box with a vertical hole, from the front: the outline visible; hidden, the hole's two
// sides (40), the back edges behind the outline (120) and the hole's circles, whose halves
// lie along the top and bottom of the outline (4 x 12)
{
  const b = k.cut(k.box(40, 30, 20), k.translate(k.cylinder(6, 40), [20, 15, -10]));
  const r = lengths(k.hiddenLines(b, front));
  ok(near(r.vis, 120, 1e-6) && near(r.hid, 208, 2e-5), `box with hole, front: visible ${r.vis.toFixed(6)} (120), hidden ${r.hid.toFixed(6)} (208)`);
}
// a cylinder: two silhouettes and the circles' front halves; the back halves hidden
{
  const r = lengths(k.hiddenLines(k.cylinder(10, 30), front));
  ok(near(r.vis, 100, 1e-5) && near(r.hid, 40, 1e-5) && near(r.silhouette, 60, 1e-6), `cylinder, front: visible ${r.vis.toFixed(6)} (100), hidden ${r.hid.toFixed(6)} (40), silhouettes ${r.silhouette.toFixed(6)} (60)`);
}
// a sphere: one silhouette circle, from any side; its seams are not drawn
for (const v of [front, { dir: [-1, 1, -0.8], up: [0, 0, 1], deflection: 1e-3 }]) {
  const r = lengths(k.hiddenLines(k.sphere(12), v));
  ok(near(r.vis, 2 * Math.PI * 12, 1e-5) && r.hid === 0 && r.sharp === 0, `sphere: silhouette ${r.vis.toFixed(6)} (${(24 * Math.PI).toFixed(6)}), hidden ${r.hid}`);
}
// a fillet's borders are smooth edges
{
  const b = k.box(40, 30, 20);
  const r = lengths(k.hiddenLines(k.fillet(b, k.explore(b, 'edge'), 4), front));
  ok(r.smooth > 0 && r.vis > 0, `filleted box: smooth edges ${r.smooth.toFixed(3)}`);
}
// bad input is refused
{
  let threw = false;
  try { k.hiddenLines(k.box(1, 1, 1), { dir: [0, 0, 1], up: [0, 0, 1] }); } catch { threw = true; }
  ok(threw, 'up along the view direction is refused');
}
console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
