// Bit-exact record of what the kernel builds: for every part of the sets under
// tests/baselines and the batteries, and for single blends of tests/parts/blends.json, a hash
// of the saved result (or the error). Two records of the same code are equal; use it before
// and after a change that must not change results (a clean-up).
// Usage: node tools/fingerprint.mjs OUT.json [old.json] [set ...]   (sets: s1, bat_corners,
// cad, ...; all of them by default; a directory: the STEP files in it, imported. env WASM:
// another build; EVERY: one edge in so many; MESH=0.1: the parts' meshes at that deflection
// too)
// Runs in two processes.
import { readFileSync, writeFileSync, readdirSync, unlinkSync } from 'node:fs';
import { createHash } from 'node:crypto';
import { spawn } from 'node:child_process';
import { init } from '../dist/nano.js';
import { step } from '../tests/parts/parts.mjs';
const at = (p) => new URL('../' + p, import.meta.url), json = (p) => JSON.parse(readFileSync(p, 'utf8'));
const k = await init(readFileSync(process.env.WASM ?? at('dist/nano.wasm')));
const [out, old, ...only] = process.argv.slice(2), share = process.env.SHARE; // (SHARE: which half, in a child)
const wanted = (set) => !only.length || only.includes(set);
let count = 0;
const mine = () => count++ % 2 === +share;
const sha = (s) => createHash('sha1').update(k.save(s)).digest('hex').slice(0, 16);
const rec = {};
const mesh = (name, p) => {
  if (!process.env.MESH) return;
  try { const m = k.tessellate(p, { deflection: +process.env.MESH }), h = createHash('sha1'); for (const a of Object.values(m)) if (ArrayBuffer.isView(a)) h.update(Buffer.from(a.buffer, a.byteOffset, a.byteLength)); rec[name + '#mesh'] = h.digest('hex').slice(0, 16); } catch (e) { rec[name + '#mesh'] = e.message; }
};
const middle = (e) => { // the point at the middle of an edge's parameter range
  const i = k.edgeInfo(e); return i.curve === null ? null : [...k.curveEval(i.curve, (i.range[0] + i.range[1]) / 2).point];
};
const build = (name, steps) => {
  k.reset(); let p = null, n = 0;
  try { for (const s of steps) { n++; p = step(k, p, s); } rec[name] = sha(p); mesh(name, p); return p; } catch (e) { rec[name] = `step ${n}: ${e.message}`; return null; }
};
const work = () => {
  const sets = [];
  for (const f of readdirSync(at('tests/baselines')).filter((f) => f.endsWith('.defs.json')).sort()) sets.push([f.split('.')[0], json(at('tests/baselines/' + f))]);
  for (const d of ['everyday', 'freeform', 'features', 'corners', 'blends', 'workflows', 'realistic']) sets.push(['bat_' + d, json(at(`tools/${d}_defs.json`))]);
  for (const [s, defs] of sets) if (wanted(s)) for (const d of defs) if (mine()) build(`${s}/${d.name}`, d.steps);
  for (const dir of only.filter((d) => d.includes('/'))) for (const f of readdirSync(dir, { recursive: true }).filter((f) => /\.ste?p$/i.test(f)).sort()) {
    if (!mine()) continue;
    k.reset(); try { const p = k.importStep(readFileSync(dir + f)); rec[`${dir}${f}`] = sha(p); mesh(dir + f, p); } catch (e) { rec[`${dir}${f}`] = e.message; }
  }
  // every edge of the random CAD-like parts (one in `every`), filleted and chamfered alone
  const every = +(process.env.EVERY ?? 3);
  if (wanted('cad')) for (const d of json(at('tests/parts/blends.json'))) {
    if (!mine()) continue;
    const p = build(`cad/${d.name}`, d.steps); if (!p) continue;
    k.explore(p, 'edge').forEach((e, i) => {
      if (i % every || !middle(e)) return;
      for (const kind of ['fillet', 'chamfer']) {
        const m = k.mark();
        try { rec[`cad/${d.name}/${i}${kind[0]}`] = sha(k[kind](p, [e], 1)); } catch (x) { rec[`cad/${d.name}/${i}${kind[0]}`] = x.message; }
        k.rollback(m);
      }
    });
  }
};
if (share !== undefined) { work(); writeFileSync(`${out}.${share}`, JSON.stringify(rec)); process.exit(0); }
await Promise.all([0, 1].map((i) => new Promise((done, bad) => spawn(process.execPath, process.argv.slice(1), { stdio: 'inherit', env: { ...process.env, SHARE: i } }).on('exit', (c) => (c ? bad(new Error('share ' + i)) : done())))));
for (const i of [0, 1]) { Object.assign(rec, json(`${out}.${i}`)); unlinkSync(`${out}.${i}`); }
writeFileSync(out, JSON.stringify(rec, null, 0));
let diff = 0;
if (old && old !== '-') { const o = json(old); if (only.length) for (const n of Object.keys(o)) if (!only.some((d) => n.startsWith(d.endsWith('/') ? d : d + '/'))) delete o[n]; for (const n of new Set([...Object.keys(o), ...Object.keys(rec)])) if (o[n] !== rec[n]) { if (diff++ < 40) console.log(n, '|', o[n], '|', rec[n]); } }
const err = Object.values(rec).filter((v) => !/^[0-9a-f]{16}$/.test(v)).length;
console.log(`${Object.keys(rec).length} results, ${err} errors${old && old !== '-' ? `, ${diff} differ` : ''}`);
