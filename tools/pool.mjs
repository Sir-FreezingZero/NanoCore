// Last step of the build, after wasm-opt; both rewrites are exact.
// 1. Constants used often become immutable globals: `global.get` takes 2 bytes where
//    `f64.const` takes 9 (and wide integer constants 4 to 11).
// 2. Functions are numbered by how often they are called (short numbers for the most).
// usage: node tools/pool.mjs in.wasm out.wasm
import { readFileSync, writeFileSync } from 'node:fs';
import { Op, I32, I64, F32, F64, uleb, instr, isConst, decode, encode } from './shrink/wasm.mjs';

const [, , IN, OUT] = process.argv, bytes = readFileSync(IN), m = decode(bytes);
const each = (f) => { for (const { code } of m.functions) code.forEach((i, n) => f(i, n, code)); };

// ---- constants
const uses = new Map(); // instruction (hex) -> {bytes, count}
const text = (i) => Buffer.from(i.bytes).toString('hex');
each((i) => { if (isConst(i.op) && i.bytes.length > 3) { const u = uses.get(text(i)); if (u) u.count++; else uses.set(text(i), { bytes: i.bytes, count: 1 }); } });
const typeOf = { [Op.i32Const]: I32, [Op.i64Const]: I64, [Op.f32Const]: F32, [Op.f64Const]: F64 }, gain = (u) => (u.bytes.length - 2) * u.count;
const before = m.globals.length, pooled = new Map();
for (const [hex, u] of [...uses].sort((x, y) => gain(y[1]) - gain(x[1]))) {
  const g = m.globals.length, l = u.bytes.length;
  if ((l - 1 - uleb(g).length) * u.count <= l + 3) continue; // (l + 3: the global itself)
  const type = typeOf[u.bytes[0]];
  pooled.set(hex, instr(Op.globalGet, g)); m.globals.push(type);
  m.globalBodies.push({ type, bytes: [type, 0, ...u.bytes, Op.end] });
}
each((i, n, code) => { if (isConst(i.op) && pooled.has(text(i))) code[n] = pooled.get(text(i)); });

// ---- function numbers by use
const calls = m.functions.map(() => 0), number = [];
each((i) => { if (i.op === Op.call) calls[i.arg]++; });
calls.map((_, f) => f).sort((x, y) => calls[y] - calls[x] || x - y).forEach((f, n) => { number[f] = n; });

const out = encode(m, number);
new WebAssembly.Module(out); // (throws if it does not validate)
writeFileSync(OUT, out);
console.log(`pool: ${bytes.length} -> ${out.length} bytes (${m.globals.length - before} constants)`);
