// Damaged STEP files (tests/models/damaged, made by tools/bench/damage.py from parts whose
// volume is known): each must come back as one valid solid of the undamaged volume, from
// the import alone or with repair(). OCCT's reader and ShapeFix recover 9 of the 14.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const V = { b03_plate_holes_all_top_edges: 17526.18880347056, e01_box_fillet_all: 23340.849375055404, e10_counterbore: 22727.654975296213, r04_shaft_keyway: 18554.184263143357, l2_ruled_twist: 5360 };
const needsRepair = ['soup_drift_big', 'face_missing', 'face_missing_curved'];
for (const [part, kinds] of Object.entries({
  b03_plate_holes_all_top_edges: ['edges_shuffled', 'edge_flags'],
  e01_box_fillet_all: ['shell_flipped', 'faces_flipped', 'vertex_drift', 'soup_drift_big'],
  e10_counterbore: ['no_seams', 'loop_flags', 'face_twice', 'edge_missing', 'face_missing', 'face_missing_curved'],
  r04_shaft_keyway: ['shell_flipped'], l2_ruled_twist: ['tiny_edges'],
})) for (const kind of kinds) {
  try {
    k.reset();
    let s = k.importStep(readFileSync(new URL(`../models/damaged/${part}__${kind}.step`, import.meta.url)));
    const direct = k.kind(s) === 'solid' && k.check(s).valid;
    if (!direct) s = k.repair(s);
    const v = k.massProperties(s).volume;
    ok(direct === !needsRepair.includes(kind) && k.kind(s) === 'solid' && k.check(s).valid && Math.abs(v - V[part]) < 1e-4 * V[part], `${part}, ${kind}: volume ${v.toFixed(4)} (${V[part].toFixed(4)}), ${direct ? 'from the import' : 'with repair()'}`);
  } catch (e) { ok(false, `${part}, ${kind}: ${e.message}`); }
}
{ // repair leaves a sound shape alone, and does not pretend about a hopeless one
  k.reset(); const b = k.box(10, 10, 10); ok(k.repair(b) === b, 'a sound solid is returned as it is');
  const f = k.explore(b, 'face'); const r = k.repair(k.compound([f[0], f[1]])); ok(!(k.kind(r) === 'solid' && k.check(r).valid && Math.abs(k.massProperties(r).volume - 1000) > 1), 'two faces of a box do not become some other solid');
}
console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
