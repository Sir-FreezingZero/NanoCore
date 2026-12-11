// Sketch tools on the shipped package: planar offsets (offset2d) and corner fillets and
// chamfers (fillet2d, chamfer2d), against closed forms and OCCT (tools/occt_sketch.py).
import { readFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';

let fails = 0;
const ok = (c, msg) => { console.log(`${c ? 'PASS' : 'FAIL'} ${msg}`); if (!c) fails++; };
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const near = (a, b, t = 1e-9) => Math.abs(a - b) <= t * Math.abs(b);
const area = (s) => k.kind(s) === 'compound' ? k.children(s).reduce((x, c) => x + area(c), 0) : k.massProperties(k.kind(s) === 'wire' ? k.planarFace([s]) : s).area;

const w = k.polygon([[0, 0, 0], [10, 0, 0], [10, 5, 0], [0, 5, 0]], true);
const f = k.planarFace([w]);
ok(near(area(k.offset2d(f, 1)), 80 + Math.PI), 'face grown by 1 with round corners');
ok(near(area(k.offset2d(w, -1, { join: 'intersection' })), 24), 'wire shrunk by 1');
ok(near(area(k.offset2d(w, 1, { join: 'intersection' })), 84), 'wire grown by 1 with sharp corners');
const vs = k.explore(f, 'vertex');
const fr = k.fillet2d(f, vs, 1);
ok(k.check(fr).valid && near(area(fr), 46 + Math.PI), 'all four corners filleted');
ok(near(area(k.chamfer2d(f, vs[0], 1, 2)), 49), 'one corner chamfered 1 x 2');
let threw = false; try { k.fillet2d(f, vs, 3); } catch (e) { threw = e.codeName === 'InvalidArg'; }
ok(threw, 'fillet larger than the sides is refused');
const seg = k.polygon([[0, 0, 0], [10, 0, 0]], false);
ok(near(area(k.offset2d(seg, 2, { normal: [0, 0, 1] })), 40 + 4 * Math.PI), 'slot around a segment');
// two squares joined by a thin bridge: shrinking past the bridge gives two faces (OCCT 49.24007878473943 each)
const db = k.planarFace([k.polygon([[0, 0], [10, 0], [10, 4], [20, 4], [20, 0], [30, 0], [30, 10], [20, 10], [20, 6], [10, 6], [10, 10], [0, 10]].map(([x, y]) => [x, y, 0]), true)]);
const sp = k.offset2d(db, -1.5);
ok(k.kind(sp) === 'compound' && k.children(sp).length === 2 && near(area(sp), 2 * 49.24007878473943), 'shrunk past a bridge: two faces, as OCCT');
// a pocket outlined by an offset sketch
const pocket = k.extrude(k.translate(k.fillet2d(f, vs, 1), [10, 7.5, 3]), [0, 0, 3]);
const r = k.cut(k.box(30, 20, 5), pocket);
ok(k.check(r).valid && near(k.massProperties(r).volume, 3000 - 2 * (46 + Math.PI), 1e-12), 'rounded pocket cut from a sketch');
console.log(fails ? `${fails} FAILED` : 'ALL PASS');
