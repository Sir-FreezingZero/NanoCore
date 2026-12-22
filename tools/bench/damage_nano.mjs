// Nano on damaged files: import, then if that is not a valid solid, repair() (or sew).
// usage: node damage_nano.mjs dir out.json [nano.wasm]
import { readFileSync, writeFileSync, readdirSync } from 'node:fs';
import { init } from '../../dist/nano.js';
const wasm = await WebAssembly.compile(readFileSync(process.argv[4] || new URL('../../dist/nano.wasm', import.meta.url)));
let k = await init(wasm); const [dir, out] = process.argv.slice(2), R = {};
const rate = (s) => { const so = k.explore(s, 'solid'); let v = 0; for (const x of so) v += k.massProperties(x).volume; return { solids: so.length, volume: v, valid: so.length > 0 && so.every(x => k.check(x).valid), faces: k.counts(s).faces }; };
for (const p of readdirSync(dir).filter(x => x.endsWith('.step')).sort()) {
  const r = {}, t = performance.now(); let s = null; k.reset();
  try { s = k.importStep(readFileSync(`${dir}/${p}`)); r.read = rate(s); } catch (e) { r.error = 'import ' + e.message; }
  if (s !== null && !(r.read?.valid && r.read.volume > 0)) {
    try { r.repair = rate(k.repair ? k.repair(s) : k.sew(k.explore(s, 'face'), { tolerance: 2e-2 })); } catch (e) { r.error = 'repair ' + e.message; }
  }
  r.ms = performance.now() - t; R[p.slice(0, -5)] = r;
}
writeFileSync(out, JSON.stringify(R));
