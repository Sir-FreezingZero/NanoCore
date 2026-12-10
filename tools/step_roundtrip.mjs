// STEP round trip of battery parts: build, export, import; the import must be valid and
// keep the volume to 1e-9. Usage: node tools/step_roundtrip.mjs tools/*_defs.json
import { readFileSync, writeFileSync, mkdirSync } from 'node:fs';
import { init } from '/home/claude/nano-kernel/dist/nano.js';
import { step } from '/home/claude/nano-kernel/tests/parts/parts.mjs';
const k = await init(readFileSync('/home/claude/nano-kernel/dist/nano.wasm'));
mkdirSync('/tmp/nano-step-rt', { recursive: true });
let bad = 0, n = 0;
for (const f of process.argv.slice(2)) for (const d of JSON.parse(readFileSync(f))) {
  k.reset(); let p = null;
  try { for (const s of d.steps) p = step(k, p, s); } catch { continue; }
  n++;
  const v0 = k.massProperties(p).volume;
  try {
    const txt = k.exportStep(p); writeFileSync(`/tmp/nano-step-rt/${d.name}.step`, txt);
    const q = k.importStep(txt); const v1 = k.massProperties(q).volume; const ok = k.check(q).valid;
    const rel = Math.abs(v1 - v0) / Math.abs(v0);
    if (!ok || rel > 1e-9) { bad++; console.log('BAD', d.name, ok, rel.toExponential(2)); }
  } catch (e) { bad++; console.log('ERR', d.name, e.message); }
}
console.log(`${n} parts, ${bad} bad`);
