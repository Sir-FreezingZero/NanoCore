// Defeaturing (removeFaces) on the shipped package: hand-made features with exact
// expected volumes, and STEP parts (OCCT exports of the battery parts) checked against
// OCCT's BRepAlgoAPI_Defeaturing or an analytic value. A removal that cannot be healed
// must be refused, never returned with the face (or a strip of it) still in place.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const vol = (s) => k.massProperties(s).volume;
const near = (a, b, t) => Math.abs(a - b) <= t * Math.abs(b);
const healed = (name, s, fs, v, faces) => {
  try {
    const r = k.removeFaces(s, fs);
    const n = k.counts(r).faces;
    ok(k.check(r).valid && near(vol(r), v, 1e-6) && (faces == null || n === faces), `${name}: valid, volume ${vol(r).toFixed(6)} (${v.toFixed(6)})${faces == null ? '' : `, ${n} faces (${faces})`}`);
  } catch (e) { ok(false, `${name}: ${e.message}`); }
};
const refused = (name, s, fs) => {
  let threw = false;
  try { k.removeFaces(s, fs); } catch { threw = true; }
  ok(threw, `${name}: refused`);
};
const bb = (f) => k.boundingBox(f);
const box = () => k.box(40, 30, 20);

// ---------------------------------------------------------------- hand-made features
{ const s = k.cut(box(), k.translate(k.cylinder(6, 40), [20, 15, -10]));
  healed('through hole', s, k.explore(s, 'face').filter(f => k.faceDomain(f).periods[0] > 0), 24000, 6); }
{ const s = k.cut(box(), k.translate(k.cylinder(5, 30), [20, 15, 10]));
  healed('blind hole (side and bottom)', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.max[2] > 10 + 1e-6 && b.min[2] >= 10 - 1e-6 && b.max[0] - b.min[0] < 11; }), 24000, 6); }
{ const s = k.fuse(box(), k.translate(k.cylinder(5, 8), [20, 15, 20]));
  healed('boss', s, k.explore(s, 'face').filter(f => bb(f).min[2] >= 20 - 1e-6 && bb(f).max[2] > 20 + 1e-6), 24000, 6); }
{ const s = k.cut(box(), k.translate(k.box(10, 8, 30), [5, 5, 12]));
  healed('pocket', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.max[2] > 12 + 1e-6 && b.min[2] >= 12 - 1e-6 && b.max[0] <= 15 + 1e-6 && b.min[0] >= 5 - 1e-6 && b.max[1] <= 13 + 1e-6 && b.min[1] >= 5 - 1e-6; }), 24000, 6); }
{ const b0 = box(); const e = k.explore(b0, 'edge').find(e => { const b = bb(e); return b.max[0] - b.min[0] > 39 && b.min[1] < 1e-9 && b.min[2] > 19.9; });
  const s = k.fillet(b0, [e], 4);
  healed('convex fillet', s, k.explore(s, 'face').filter(f => { const b = bb(f); return k.counts(f).edges === 4 && b.max[0] - b.min[0] > 39 && b.max[2] - b.min[2] < 4.01 && b.max[1] - b.min[1] < 4.01 && b.max[1] - b.min[1] > 1; }), 24000, 6); }
{ const b0 = box(); const e = k.explore(b0, 'edge').find(e => { const b = bb(e); return b.max[0] - b.min[0] > 39 && b.min[1] < 1e-9 && b.min[2] > 19.9; });
  const s = k.chamfer(b0, [e], 3);
  healed('chamfer', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.max[1] - b.min[1] < 3.01 && b.max[2] - b.min[2] < 3.01 && b.min[2] > 16.9 && b.max[0] - b.min[0] > 39; }), 24000, 6); }
{ const l = k.fuse(k.box(40, 30, 5), k.box(5, 30, 30));
  const e = k.explore(l, 'edge').find(e => { const b = bb(e); return b.max[1] - b.min[1] > 29 && Math.abs(b.min[0] - 5) < 1e-9 && Math.abs(b.min[2] - 5) < 1e-9; });
  const s = k.fillet(l, [e], 3);
  healed('concave fillet', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.min[0] >= 5 - 1e-6 && b.max[0] <= 8 + 1e-6 && b.min[2] >= 5 - 1e-6 && b.max[2] <= 8 + 1e-6 && b.max[1] - b.min[1] > 29; }), 40 * 30 * 5 + 5 * 30 * 25, null); }
{ const c = k.cylinder(10, 30); const e = k.explore(c, 'edge').filter(e => bb(e).min[2] > 29.9 && bb(e).max[0] - bb(e).min[0] > 19);
  const s = k.fillet(c, e, 2);
  healed('cylinder end fillet (torus)', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.min[2] > 27.99 && b.max[2] - b.min[2] > 1.99 && b.max[2] - b.min[2] < 2.01; }), Math.PI * 100 * 30, 3); }
{ const s0 = k.cut(box(), k.translate(k.cylinder(4, 40), [20, 15, -10]));
  const s = k.cut(s0, k.translate(k.cylinder(7, 20), [20, 15, 15]));
  healed('counterbored hole', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.max[0] - b.min[0] < 14.01 && b.max[0] - b.min[0] > 1 && b.min[0] > 12.99; }), 24000, 6); }
{ const pipe = k.cut(k.cylinder(20, 60), k.translate(k.cylinder(15, 80), [0, 0, -10]));
  const s = k.cut(pipe, k.translate(k.rotate(k.cylinder(4, 40), [0, 0, 0], [0, 1, 0], Math.PI / 2), [0, 0, 30]));
  healed('radial hole in a pipe', s, k.explore(s, 'face').filter(f => { const b = bb(f); return b.max[2] - b.min[2] < 8.01 && b.max[2] - b.min[2] > 1 && b.min[2] > 25.99; }), Math.PI * (400 - 225) * 60, null); }
{ // one of four mitred top fillets: the neighbouring fillets' extensions split its volume
  // in three cells, added together; the same as filleting the other three edges
  const top = (b) => k.explore(b, 'edge').filter(e => bb(e).min[2] > 19.9);
  const front = (e) => bb(e).max[0] - bb(e).min[0] > 39 && bb(e).max[1] < 1e-9;
  const b0 = box(), s = k.fillet(b0, top(b0), 4), b1 = box();
  healed('one of four mitred fillets', s, k.explore(s, 'face').filter(f => { const x = bb(f); return x.max[1] < 4.001 && x.min[2] > 15.99 && x.max[0] - x.min[0] > 30; }), vol(k.fillet(b1, top(b1).filter(e => !front(e)), 4)), 9); }
{ const b0 = box(); refused('box side (its neighbours never meet beyond it)', b0, [k.explore(b0, 'face').find(f => bb(f).max[0] < 1e-9)]); }

// ---------------------------------------------------------------- STEP parts
const part = (name) => k.explore(k.importStep(readFileSync(new URL(`../models/defeature/${name}.step`, import.meta.url))), 'solid')[0];
const at = (s, c) => {
  let best = null, bd = Infinity;
  for (const f of k.explore(s, 'face')) {
    const m = k.massProperties(f).areaCenter, d = Math.hypot(m[0] - c[0], m[1] - c[1], m[2] - c[2]);
    if (d < bd) { bd = d; best = f; }
  }
  return best;
};
{ // a small torus blend where a counterbore meets the top face: OCCT 57750.65045733281
  const s = part('w12_counterbored_block');
  healed('counterbored block, corner torus (OCCT)', s, [at(s, [40, 10, 20.031244891207663])], 57750.65045733281, null); }
{ // one of the two bore faces a keyway splits: the other one's surface heals it: OCCT 48709.81881158181
  const s = part('r2_pulley_keyway');
  healed('pulley, bore piece beside the keyway (OCCT)', s, [at(s, [-1.0654991712938622, -1.6275768684556144, 10])], 48709.81881158181, null); }
{ // a 45 degree chamfer tangent to the bore's top fillet: the fillet runs on to the top
  // face, removing the sliver between it and the chamfer line: 0.0294569131 by Pappus
  // (sliver area 2.93524e-4 at radius 15.9721505); OCCT adds 234 here
  const s = part('r16_stepped_bore_block');
  healed('stepped bore, tangent chamfer (analytic)', s, [at(s, [25, 25, 29.93941677947161])], 63785.667749285734 - 0.029456913120171704, null); }
{ // a pocket rim fillet between two corner blends (the blend tori touch its extension's
  // planes): OCCT 45066.59264862056
  const s = part('b05_pocket_all_edges');
  healed('pocket rim fillet between corner blends (OCCT)', s, [at(s, [40, 9.273239544735164, 14.273239544735166])], 45066.59256421, null); }

{ // an outer edge fillet of a shelled box, ending in corner blends: once returned with the
  // fillet kept and only the end cells added (+8.7); the cells together add 70.036, as OCCT
  const s = part('e18_fillet_all_then_shell');
  healed('shelled box, edge fillet between corner blends (OCCT)', s, [at(s, [20, 1.0838870964797775, 1.083887096479767])], 5282.8570316692285, null); }

{ // the fillet round a pipe's branch (a B-spline between two cylinders): back to the sharp
  // edge, the branch and the pipe one face each: OCCT 20599.508247
  const s = part('b10_cross_cylinders_saddle');
  healed('branch fillet to a sharp edge (OCCT)', s, [at(s, [29.9999999998618, 7.910342343221916e-15, 9.618500200470903])], 20599.508, 5); }
{ // the rim fillet of a slanted hole: OCCT 15289.138741
  const s = part('ff3_angled_hole_in_plate');
  healed('slanted hole rim fillet (OCCT)', s, [at(s, [22.757697295675776, 19.99999999985815, 9.578884353924419])], 15289.13874, 8); }
{ // a slot's two straight rim fillets, mirror images: OCCT 15886.818029
  const s = part('e13_slot_fillet_top');
  healed('slot rim fillet, one side (OCCT)', s, [at(s, [30.000000000000004, 10.636619772367583, 9.636619772367581])], 15886.818, null);
  healed('slot rim fillet, other side (OCCT)', s, [at(s, [30.000000000000007, 19.363380227632423, 9.63661977236758])], 15886.818, null); }
{ // the wall of a boss with a screw hole through it: OCCT 21387.849224
  const s = part('r07_enclosure_bosses');
  healed('screw boss wall (OCCT)', s, [at(s, [8.000000000000002, 8, 11.499999999999996])], 21387.849224, null); }
{ // a counterbore's wall alone: the counterbore filled, the hole under it blind
  const s = k.cut(k.cut(box(), k.translate(k.cylinder(4, 40), [20, 15, -10])), k.translate(k.cylinder(7, 20), [20, 15, 15]));
  healed('counterbore wall alone', s, k.explore(s, 'face').filter(f => { const b = bb(f); return Math.abs(b.max[0] - b.min[0] - 14) < 0.01 && b.max[2] - b.min[2] > 1; }), 24000 - Math.PI * 16 * 15, null); }
{ // a flange's rim: no neighbour goes on across the gap, so nothing is healed
  const s = k.fuse(k.cylinder(20, 5), k.cylinder(8, 30));
  refused("a flange's rim", s, [k.explore(s, 'face').find(f => { const b = bb(f); return b.max[0] - b.min[0] > 39 && b.max[2] - b.min[2] > 1; })]); }
{ // a removal undone leaves the solid as it was, tolerances and all
  const s = part('r07_enclosure_bosses'), h = k.hash(), m = k.mark();
  k.removeFaces(s, [at(s, [8.000000000000002, 8, 11.499999999999996])]); k.rollback(m);
  ok(k.check(s).valid && k.hash() === h, 'rolled back: the store is bit for bit as it was'); }
console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
