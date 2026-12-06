// Milestone 8 end-to-end test on the shipped package: names and colours, STEP
// assemblies with names/colours both ways, glTF and OBJ export, variable fillets.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const at = (o, axis = [0, 0, 1], xDir = [1, 0, 0]) => ({ origin: o, axis, xDir });
const near = (a, b, t = 1e-10) => Math.abs(a - b) <= t * (1 + Math.abs(b));
const model = (f) => readFileSync(new URL(`../models/external/${f}`, import.meta.url));

// attributes
const base = k.box(40, 40, 5, at([-20, -20, 0]));
const post = k.cylinder(4, 30, at([0, 0, 5]));
ok(k.name(base) === null && k.color(base) === null, 'a new shape has no name and no colour');
k.setName(base, 'Base plate');
k.setColor(base, [0.6, 0.6, 0.65]);
k.setName(post, "Post 'A' – Ø8");
k.setColor(post, [0.9, 0.5, 0.1]);
ok(k.name(base) === 'Base plate' && k.name(post) === "Post 'A' – Ø8", `names read back: ${k.name(base)}, ${k.name(post)}`);
ok(k.color(base).every((x, i) => Math.abs(x - [0.6, 0.6, 0.65, 1][i]) < 1e-7), `colour read back: ${k.color(base).map((x) => x.toFixed(3))}`);
let err = null;
try { k.setColor(base, [1.5, 0, 0]); } catch (e) { err = e; }
ok(err && err.codeName === 'InvalidArg', 'a colour component outside 0..1 is InvalidArg');
const moved = k.translate(post, [5, 0, 0]);
ok(k.name(moved) === k.name(post) && k.color(moved)[0] === k.color(post)[0], 'a transformed copy keeps name and colour');

// STEP round trip of a named, coloured assembly
k.reset();
const step = (() => {
  const b = k.box(40, 40, 5, at([-20, -20, 0])); k.setName(b, 'Base plate'); k.setColor(b, [0.6, 0.6, 0.65]);
  const p = k.cylinder(4, 30, at([0, 0, 5])); k.setName(p, 'Post'); k.setColor(p, [0.9, 0.5, 0.1]);
  const sub = k.compound([p]); k.setName(sub, 'Post assembly');
  const root = k.compound([b, sub]); k.setName(root, 'Stand');
  return k.exportStep(root);
})();
ok(/PRODUCT\('Stand'/.test(step) && /NEXT_ASSEMBLY_USAGE_OCCURRENCE/.test(step) && /COLOUR_RGB/.test(step), 'STEP export writes products, assembly usages and colours');
k.reset();
const back = k.importStep(step);
const kids = k.children(back);
ok(k.name(back) === 'Stand' && kids.length === 2, `re-import: root '${k.name(back)}' with ${kids.length} children`);
const names = kids.map((c) => k.name(c)).sort();
ok(names[0] === 'Base plate' && names[1] === 'Post assembly', `children named ${names.join(', ')}`);
const postBack = k.children(kids.find((c) => k.name(c) === 'Post assembly'))[0];
ok(k.name(postBack) === 'Post' && Math.abs(k.color(postBack)[0] - 0.9) < 1e-6, `nested part '${k.name(postBack)}' keeps its colour ${k.color(postBack).slice(0, 3).map((x) => x.toFixed(2))}`);
ok(near(k.massProperties(back).volume, 40 * 40 * 5 + Math.PI * 16 * 30, 1e-12), 'assembly volume is exact after the round trip');

// a real assembly: FreeCAD as1 (names and pre-defined colours)
k.reset();
const as1 = k.importStep(model('freecad__as1-ac-214.stp'));
let named = 0, coloured = 0;
const walk = (s) => { if (k.name(s) !== null) named++; if (k.color(s) !== null) coloured++; if (k.kind(s) === 'compound') k.children(s).forEach(walk); };
walk(as1);
ok(named >= 18 && coloured >= 10, `as1-ac-214: ${named} named nodes, ${coloured} coloured`);
ok(k.load(k.save(as1)) !== null, 'native file keeps the assembly');
const re = k.load(k.save(as1));
let named2 = 0; const walk2 = (s) => { if (k.name(s) !== null) named2++; if (k.kind(s) === 'compound') k.children(s).forEach(walk2); }; walk2(re);
ok(named2 === named, `native round trip keeps ${named2} names`);

// glTF and OBJ
k.reset();
const cube = k.importStep(model('trimesh__two_color_cube.STEP'));
const glb = k.exportGltf(cube, { deflection: 0.01 });
const dv = new DataView(glb.buffer, glb.byteOffset, glb.byteLength);
const jlen = dv.getUint32(12, true);
const gj = JSON.parse(new TextDecoder().decode(glb.subarray(20, 20 + jlen)));
ok(dv.getUint32(0, true) === 0x46546c67 && dv.getUint32(4, true) === 2 && dv.getUint32(8, true) === glb.length, `GLB header: magic, version 2, length ${glb.length}`);
ok(gj.meshes[0].primitives.length === 2 && gj.materials.length === 2, `two-colour cube: ${gj.meshes[0].primitives.length} primitives, ${gj.materials.length} materials`);
const tris = gj.meshes[0].primitives.reduce((a, p) => a + gj.accessors[p.indices].count / 3, 0);
ok(tris === 12, `cube: ${tris} triangles`);
const obj = k.exportObj(cube);
const mtl = k.exportObj(cube, { mtl: true });
ok(obj.split('\n').filter((l) => l.startsWith('f ')).length === 12 && /mtllib nano.mtl/.test(obj) && (mtl.match(/newmtl/g) || []).length === 2, 'OBJ: 12 faces, 2 materials in the MTL');

// variable-radius fillets
for (const [law, r0, r1, want] of [['linear', 2, 4, null], ['occt', 2, 4, 1959.5872801380028]]) {
  k.reset();
  const b = k.box(20, 10, 10);
  const e = k.explore(b, 'edge').find((x) => { const bb = k.boundingBox(x); return bb.min[1] > -1e-9 && bb.max[1] < 1e-9 && bb.min[2] > 9.99 && bb.max[0] - bb.min[0] > 19; });
  const f = k.filletVariable(b, e, r0, r1, { law });
  const lw = law === 'linear' ? (x) => x : (x) => (3 * x + 12 * x * x - 8 * x * x * x) / 7;
  // section integral of r^2 (Simpson on 200 panels; exact enough for the polynomial)
  let I = 0; const n = 200;
  for (let i = 0; i <= n; i++) { const r = r0 + (r1 - r0) * lw(i / n); I += (i === 0 || i === n ? 1 : i % 2 ? 4 : 2) * r * r; }
  I *= 20 / n / 3;
  const v = k.massProperties(f).volume, ex = 2000 - (1 - Math.PI / 4) * I;
  ok(near(v, ex, 1e-8) && k.explore(f, 'face').length === 7 && k.check(f).valid, `${law} fillet ${r0} -> ${r1}: volume ${v.toFixed(9)} (section integral ${ex.toFixed(9)})${want ? `, OCCT ${want.toFixed(9)}` : ''}`);
  if (want) ok(near(v, want, 1e-8), `occt law matches OCCT's Add(r1, r2, E) to ${(Math.abs(v - want) / want).toExponential(1)}`);
}

// two variable fillets on one box: tangential contacts must not split the touched edges
k.reset();
{
  let b = k.box(60, 30, 24);
  const edgeAt = (s, y, z) => k.explore(s, 'edge').find((e) => { const bb = k.boundingBox(e); return bb.max[0] - bb.min[0] > 59 && Math.abs(bb.min[1] - y) < 1e-6 && Math.abs(bb.min[2] - z) < 1e-6; });
  b = k.filletVariable(b, edgeAt(b, 0, 24), 2, 10);
  b = k.filletVariable(b, edgeAt(b, 30, 24), 10, 2, { law: 'occt' });
  const c = k.counts(b);
  ok(c.vertices === 12 && c.edges === 18 && c.faces === 8 && k.check(b).valid, `two variable fillets: V/E/F ${c.vertices}/${c.edges}/${c.faces}, valid`);
}

console.log(fails ? `${fails} FAILED` : 'ALL PASS');
process.exit(fails ? 1 : 0);
