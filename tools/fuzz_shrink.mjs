// Shrinks failing random parts to minimal reproductions: drops steps (never the base)
// while the kernel still fails the same way (an error that is not Unsupported, or an
// invalid result), then replaces earlier Booleans by nothing where possible.
// Usage: node tools/fuzz_shrink.mjs DEFS.json name [name ...]   -> JSON of minimal parts
import { readFileSync } from 'node:fs';
import { init } from '../dist/nano.js';
import { step } from '../tests/parts/parts.mjs';

const [defsPath, ...names] = process.argv.slice(2);
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));
const defs = JSON.parse(readFileSync(defsPath, 'utf8'));
const run = (steps) => {
  k.reset();
  let p = null;
  try {
    for (const s of steps) p = step(k, p, s);
    const c = k.check(p);
    return c.valid ? null : `invalid ${c.first.codeName}`;
  } catch (e) {
    return e.message.startsWith('Unsupported') ? null : e.message.split(' (')[0];
  }
};
const out = [];
for (const n of names) {
  const d = defs.find((x) => x.name === n);
  let steps = d.steps;
  const kind = run(steps);
  if (!kind) { console.error(`${n}: does not fail`); continue; }
  for (let changed = true; changed;) {
    changed = false;
    for (let i = steps.length - 1; i >= 1; i--) {
      const t = steps.slice(0, i).concat(steps.slice(i + 1));
      if (run(t) === kind) { steps = t; changed = true; }
    }
  }
  out.push({ name: n, fails: kind, steps });
}
console.log(JSON.stringify(out, null, 1));
