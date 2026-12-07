// API robustness fuzzer: every public method of the shipped package, called with random
// arguments drawn from valid handles, stale handles (from before a reset or a rollback),
// handles of the wrong kind, NaN, infinities, zero, negative and huge numbers, empty and
// ragged arrays, wrong types and random bytes for the file importers.
//
// Allowed outcomes of a call: a result, a NanoError (the kernel's own error), or a JS
// TypeError/RangeError raised by the glue for an argument of the wrong JS type. Failures:
// the module stopping inside a call (a trap) other than a genuine out-of-memory, any
// other exception, a call taking longer than 10 s, or the kernel no longer working after a
// call (a fresh box's volume checked every 50 calls).
// Usage: node tools/api_fuzz.mjs [seed] [calls]
import { readFileSync, writeFileSync } from 'node:fs';
import { init, NanoError } from '../dist/nano.js';

const seed = Number(process.argv[2] || 1);
const calls = Number(process.argv[3] || 20000);
const k = await init(readFileSync(new URL('../dist/nano.wasm', import.meta.url)));

let s = seed >>> 0 || 1;
const rnd = () => ((s = (s * 1664525 + 1013904223) >>> 0) / 4294967296);
const pick = (a) => a[Math.floor(rnd() * a.length)];

const BAD_NUM = [NaN, Infinity, -Infinity, 0, -0, -1, -1e-300, 1e-300, 1e300, -1e300, 2 ** 32, 2 ** 31 - 1, 0xffffffff, 1e-12, 0.5, 3];
const num = () => (rnd() < 0.5 ? pick(BAD_NUM) : (rnd() - 0.5) * 200);
const vec = () => (rnd() < 0.2 ? pick([[], [1], [NaN, NaN, NaN], [0, 0, 0], [1, 2], [1, 2, 3, 4]]) : [num(), num(), num()]);

// a pool of live handles of every kind, rebuilt now and then
let pool = [], stale = [], geom = [];
function refill() {
  pool = [];
  geom = [];
  const tryp = (f) => { try { const r = f(); if (r !== undefined) pool.push(r); return r; } catch { return undefined; } };
  const b = tryp(() => k.box(10, 20, 30));
  const c = tryp(() => k.cylinder(5, 10));
  const sp = tryp(() => k.sphere(4));
  const t = tryp(() => k.torus(6, 2));
  tryp(() => k.cone(4, 2, 6));
  if (b !== undefined && c !== undefined) tryp(() => k.cut(b, c));
  if (b !== undefined) {
    for (const kind of ['vertex', 'edge', 'wire', 'face', 'shell', 'solid']) {
      try { pool.push(...k.explore(b, kind).slice(0, 3)); } catch { /* */ }
    }
  }
  for (const f of [() => k.line([0, 0, 0], [1, 0, 0]), () => k.circle({}, 2), () => k.planeSurface({}), () => k.cylinderSurface({}, 3)]) {
    try { geom.push(f()); } catch { /* */ }
  }
  void sp; void t;
}
const handle = () => {
  const r = rnd();
  if (r < 0.45 && pool.length) return pick(pool);
  if (r < 0.6 && geom.length) return pick(geom);
  if (r < 0.75 && stale.length) return pick(stale);
  return pick([0, 1, 2, 0x1fffffff, 0x20000000, 0x30000001, 0x60000000, 0xffffffff, -1, NaN, 1e9, 2 ** 31]);
};
const bytes = () => {
  const n = Math.floor(rnd() * 600);
  const a = new Uint8Array(n);
  for (let i = 0; i < n; i++) a[i] = Math.floor(rnd() * 256);
  const heads = ['ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT(\'\',(0.,0.,0.));\n', 'NK', 'solid x\n', ''];
  const h = new TextEncoder().encode(pick(heads));
  return rnd() < 0.5 ? Uint8Array.from([...h, ...a]) : a;
};
const arg = () => {
  const r = rnd();
  if (r < 0.3) return handle();
  if (r < 0.5) return num();
  if (r < 0.62) return vec();
  if (r < 0.7) return Array.from({ length: Math.floor(rnd() * 6) }, () => (rnd() < 0.5 ? handle() : vec()));
  if (r < 0.76) return { origin: vec(), axis: vec(), xDir: vec() };
  if (r < 0.8) return pick(['vertex', 'edge', 'face', 'solid', 'bogus', '', 'fillet']);
  if (r < 0.85) return bytes();
  if (r < 0.9) return pick([undefined, null, true, {}, () => 0]);
  return { degree: pick([0, 1, 3, 30, -1, NaN]), poles: Array.from({ length: Math.floor(rnd() * 6) }, vec), knots: [num(), num()], weights: [num()] };
};

const methods = Object.getOwnPropertyNames(Object.getPrototypeOf(k)).filter((m) => m !== 'constructor' && !m.startsWith('_') && typeof k[m] === 'function' && !['reset', 'setMemoryCap', 'compact'].includes(m));
const failures = [];
const okBox = () => { try { const b = k.box(1, 2, 3); return Math.abs(k.massProperties(b).volume - 6) < 1e-9; } catch { return false; } };
refill();
const t0 = performance.now();
const counts = { ok: 0, nano: 0, type: 0 };
for (let i = 0; i < calls; i++) {
  if (i % 400 === 0) {
    // stale handles: a reset or a rollback invalidates what came before
    stale = pool.slice();
    if (rnd() < 0.5) k.reset(); else { try { const m = k.mark(); k.box(1, 1, 1); k.rollback(m); } catch { k.reset(); } }
    refill();
  }
  const m = pick(methods);
  const n = Math.floor(rnd() * 5);
  const a = Array.from({ length: n }, arg);
  const desc = `${m}(${a.map((x) => (x instanceof Uint8Array ? `<${x.length} bytes>` : JSON.stringify(x))).join(', ')})`;
  writeFileSync('/tmp/api_fuzz_last.txt', desc);
  const c0 = performance.now();
  try {
    const r = k[m](...a);
    if (r && typeof r.then === 'function') await r;
    counts.ok++;
  } catch (e) {
    if (e instanceof NanoError && (k.stopped === 0 || k.stopped === 10)) counts.nano++;
    else if ((e instanceof TypeError || e instanceof RangeError) && !k.stopped) counts.type++;
    else failures.push({ call: desc, error: `${e.name}: ${e.message}`, stopped: k.stopped });
    if (k.stopped) { k.reset(); refill(); }
  }
  const dt = performance.now() - c0;
  if (dt > 10000) {
    failures.push({ call: desc, error: `slow: ${dt.toFixed(0)} ms` });
    // the shapes involved, as native files, for a replay
    a.forEach((x, j) => { try { writeFileSync(`/tmp/api_fuzz_slow_${i}_${j}.nk`, k.save(x)); } catch { /* not a shape */ } });
  }
  if (i % 50 === 49 && !okBox()) {
    failures.push({ call: desc, error: 'kernel not working after this call' });
    k.reset();
    refill();
  }
  if (rnd() < 0.05 && pool.length < 60) {
    try { const h = k[pick(['box', 'cylinder', 'sphere'])](1 + rnd() * 5, 1 + rnd() * 5, 1 + rnd() * 5); pool.push(h); } catch { /* */ }
  }
}
const secs = ((performance.now() - t0) / 1000).toFixed(1);
console.log(`api fuzz seed ${seed}: ${calls} calls over ${methods.length} methods in ${secs} s: ${counts.ok} returned, ${counts.nano} NanoError, ${counts.type} JS type errors, ${failures.length} failures`);
for (const f of failures.slice(0, 30)) console.log(`FAIL ${f.error}${f.stopped ? ` (stopped ${f.stopped})` : ''}\n     ${f.call.slice(0, 300)}`);
process.exit(failures.length ? 1 : 0);
