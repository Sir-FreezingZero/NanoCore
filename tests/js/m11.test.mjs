// STL import on the shipped package: binary and ASCII, welding, coplanar merging, open
// meshes, inward winding, garbage.
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const near = (a, b, t = 1e-9) => Math.abs(a - b) <= t * (1 + Math.abs(b));
const faces = s => k.explore(s, 'face').length;

// a box: 12 triangles, 6 faces when merged
const b = k.box(10, 20, 30);
for (const ascii of [false, true]) {
  const stl = k.exportStl(b, { ascii });
  const t = k.importStl(stl, { merge: false }), m = k.importStl(stl);
  ok(k.kind(t) === 'solid' && faces(t) === 12 && k.check(t).valid && near(k.massProperties(t).volume, 6000, 1e-6), `${ascii ? 'ASCII' : 'binary'} box, triangles: solid, 12 faces, volume 6000`);
  ok(k.kind(m) === 'solid' && faces(m) === 6 && k.check(m).valid && near(k.massProperties(m).volume, 6000, 1e-6), `${ascii ? 'ASCII' : 'binary'} box, merged: solid, 6 faces, volume 6000`);
}
// a curved part: valid either way, the mesh's volume (its hole is a polygon inside the round one: a little more)
const c = k.cut(k.box(40, 40, 10), k.cylinder(8, 30, { origin: [20, 20, -5] }));
const stl = k.exportStl(c, { deflection: 0.01 });
const ct = k.importStl(stl, { merge: false }), cm = k.importStl(stl);
ok(k.check(ct).valid && k.check(cm).valid && faces(cm) < faces(ct), `plate with a hole: valid, ${faces(ct)} triangles, ${faces(cm)} merged faces`);
ok(near(k.massProperties(ct).volume, k.massProperties(cm).volume, 1e-6) && near(k.massProperties(ct).volume, k.massProperties(c).volume, 2e-4), `plate with a hole: volume ${k.massProperties(cm).volume.toFixed(4)} (exact ${k.massProperties(c).volume.toFixed(4)})`);
// further modelling on an imported solid
const cut = k.cut(cm, k.box(5, 5, 20, { origin: [1, 1, -5] }));
ok(k.check(cut).valid && near(k.massProperties(cut).volume, k.massProperties(cm).volume - 250, 1e-6), 'cut from an imported solid');
// ASCII by hand: one triangle open (a shell), a tetrahedron wound inward (turned outward)
const tri = 'solid t\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 0\nendloop\nendfacet\nendsolid t\n';
const s1 = k.importStl(tri);
ok(k.kind(s1) === 'shell' && faces(s1) === 1, 'one triangle: an open shell');
const P = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]];
const inward = [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]].map(t => t.reverse());
const tet = 'solid t\n' + inward.map(t => `facet normal 0 0 0\nouter loop\n${t.map(i => `vertex ${P[i].join(' ')}`).join('\n')}\nendloop\nendfacet\n`).join('') + 'endsolid t\n';
const s2 = k.importStl(tet);
ok(k.kind(s2) === 'solid' && near(k.massProperties(s2).volume, 1 / 6, 1e-12), `inward tetrahedron: volume ${k.massProperties(s2).volume}`);
let threw = false;
try { k.importStl('not an stl'); } catch (e) { threw = e.codeName === 'Parse'; }
ok(threw, 'garbage: Parse error');
console.log(fails ? `${fails} FAILED` : 'all passed');
process.exit(fails ? 1 : 0);
