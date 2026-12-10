// usage: node tools/mc_hollow.mjs DEFS.json PART [SAMPLES]  (the part's last step must be the hollow)
// Monte Carlo check of a hollow (open at the faces `sel` picks) against its definition:
// a point is in the wall iff it is in the solid and within t of the solid's other faces
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { step, select } from '../tests/parts/parts.mjs';
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const d = JSON.parse(readFileSync(process.argv[2])).find((x) => x.name === process.argv[3]);
const N = +process.argv[4] || 20000;
const n = d.steps.length - 1, hs = d.steps[n];
let p; d.steps.slice(0, n).forEach((s) => { p = step(k, p, s); });
const sel = select(k, p, 'face', hs[1]);
// faces coplanar with a selected one count as the same face (hollow unifies them first);
// planes told by their bounding box being flat in one axis at the same level
const flat = (f) => { const b = k.boundingBox(f); for (let a = 0; a < 3; a++) if (Math.abs(b.max[a] - b.min[a]) < 1e-7) return [a, b.min[a]]; return null; };
const keys = sel.map(flat).filter(Boolean);
const open = new Set(k.explore(p, 'face').filter((f) => sel.includes(f) || (flat(f) && keys.some(([a, z]) => flat(f)[0] === a && Math.abs(flat(f)[1] - z) < 1e-7))));
const keep = k.explore(p, 'face').filter((f) => !open.has(f));
const bnd = k.compound(keep);
const r = step(k, p, hs);
const bb = k.boundingBox ? k.boundingBox(p) : null;
const box = bb ? [...bb.min, ...bb.max] : JSON.parse(process.argv[5]);
// xorshift64 (a 31-bit LCG's consecutive triples lie on a few planes: its volume
// estimates of thin axis-aligned walls came out several sigma off)
let s64 = 0x9E3779B97F4A7C15n; const M64 = 0xFFFFFFFFFFFFFFFFn;
const rnd = () => { s64 ^= (s64 << 13n) & M64; s64 ^= s64 >> 7n; s64 ^= (s64 << 17n) & M64; return Number(s64 >> 11n) / 9007199254740992; };
let mism = 0, inW = 0, conv = 0;
// edges and vertices bordering an opened face: there the wall ends flush with the open
// face's plane (CAD convention), not rounded as the bare distance definition has it
const rim = new Set();
for (const f of open) { for (const e of k.explore(f, 'edge')) rim.add(e); for (const v of k.explore(f, 'vertex')) rim.add(v); }
const V = (box[3]-box[0])*(box[4]-box[1])*(box[5]-box[2]);
for (let i = 0; i < N; i++) {
  const q = [box[0]+rnd()*(box[3]-box[0]), box[1]+rnd()*(box[4]-box[1]), box[2]+rnd()*(box[5]-box[2])];
  const inS = k.classify(p, q) === 'in';
  const wall = inS && k.closestPoint(bnd, q).distance < hs[2];
  const inR = k.classify(r, q) !== 'out';
  if (wall) inW++;
  if (wall !== inR && rim.has(k.closestPoint(bnd, q).shape)) { conv++; continue; }
  if (wall !== inR) { mism++; if (mism <= 8) console.log("  mismatch", q.map(x=>x.toFixed(4)).join(","), "inS", inS, "dist", k.closestPoint(bnd, q).distance.toFixed(6), "kernel", k.classify(r, q)); }
}
console.log(`samples ${N}: definition volume ${(inW/N*V).toFixed(2)}, kernel volume ${k.massProperties(r).volume.toFixed(4)}, disagreements ${mism} (${(mism/N*V).toFixed(3)} volume), at open rims ${conv}`);
