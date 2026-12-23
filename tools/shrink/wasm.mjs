// Reads a WebAssembly module into lists that can be changed, and writes it back.
//
// module: { types: [{params, results}], globals: [type], functions, sections, functionTypes }
// function: { type, locals: [type of each local, parameters first], code: [instruction] }
// instruction: { op, arg, more, bytes }: arg is the index (local, global, function, label or
//   type), the offset of a load or store, or a block's result type; more is the alignment of a
//   load or store, or the table of a call_indirect; br_table has its labels in arg.
// Only what the kernel's build contains is handled; anything else is refused.

export const I32 = 0x7f, I64 = 0x7e, F32 = 0x7d, F64 = 0x7c, NO_RESULT = 0x40;
export const Op = {
  unreachable: 0x00, block: 0x02, loop: 0x03, if: 0x04, else: 0x05, end: 0x0b, br: 0x0c, brIf: 0x0d, brTable: 0x0e, return: 0x0f,
  call: 0x10, callIndirect: 0x11, select: 0x1b, localGet: 0x20, localSet: 0x21, localTee: 0x22, globalGet: 0x23, globalSet: 0x24,
  firstLoad: 0x28, firstStore: 0x36, lastStore: 0x3e, i32Const: 0x41, i64Const: 0x42, f32Const: 0x43, f64Const: 0x44, i32Add: 0x6a, f64Add: 0xa0, refFunc: 0xd2, bulk: 0xfc,
};
export const opensBlock = (op) => op === Op.block || op === Op.loop || op === Op.if;
export const isConst = (op) => op >= Op.i32Const && op <= Op.f64Const;

/** Unsigned and signed LEB128. */
export const uleb = (n) => { const o = []; do { let x = n % 128; n = Math.floor(n / 128); if (n) x |= 128; o.push(x); } while (n); return o; };
export const sleb = (n) => { const o = []; for (;;) { const x = n & 127; n >>= 7; if ((n === 0 && !(x & 64)) || (n === -1 && x & 64)) { o.push(x); return o; } o.push(x | 128); } };
/** An instruction with one index. */
export const instr = (op, arg) => ({ op, arg, more: 0, bytes: [op, ...uleb(arg)] });

// ---- what each plain instruction takes from the operand stack (count) and leaves (type or 0)
const EFFECT = [];
for (const [from, to, takes, leaves] of [
  [0x00, 0x01, 0, 0], [0x1a, 0x1a, 1, 0], // unreachable, nop; drop
  [0x28, 0x28, 1, I32], [0x29, 0x29, 1, I64], [0x2a, 0x2a, 1, F32], [0x2b, 0x2b, 1, F64], [0x2c, 0x2f, 1, I32], [0x30, 0x35, 1, I64], [0x36, 0x3e, 2, 0], // memory
  [0x3f, 0x3f, 0, I32], [0x40, 0x40, 1, I32], [0x41, 0x41, 0, I32], [0x42, 0x42, 0, I64], [0x43, 0x43, 0, F32], [0x44, 0x44, 0, F64],
  [0x45, 0x45, 1, I32], [0x46, 0x4f, 2, I32], [0x50, 0x50, 1, I32], [0x51, 0x66, 2, I32], // comparisons
  [0x67, 0x69, 1, I32], [0x6a, 0x78, 2, I32], [0x79, 0x7b, 1, I64], [0x7c, 0x8a, 2, I64], [0x8b, 0x91, 1, F32], [0x92, 0x98, 2, F32], [0x99, 0x9f, 1, F64], [0xa0, 0xa6, 2, F64],
  [0xa7, 0xab, 1, I32], [0xac, 0xb1, 1, I64], [0xb2, 0xb6, 1, F32], [0xb7, 0xbb, 1, F64], [0xbc, 0xbc, 1, I32], [0xbd, 0xbd, 1, I64], [0xbe, 0xbe, 1, F32], [0xbf, 0xbf, 1, F64], // conversions
  [0xc0, 0xc1, 1, I32], [0xc2, 0xc4, 1, I64],
]) for (let o = from; o <= to; o++) EFFECT[o] = [takes, leaves];
/** [operands taken, type left or 0] of an instruction that is not a block, branch or select. */
export function effect(m, f, { op, arg }) {
  const of = (t, extra) => [t.params.length + extra, t.results[0] ?? 0];
  switch (op) {
    case Op.localGet: return [0, f.locals[arg]];
    case Op.localSet: return [1, 0];
    case Op.localTee: return [1, f.locals[arg]];
    case Op.globalGet: return [0, m.globals[arg]];
    case Op.globalSet: return [1, 0];
    case Op.call: return of(m.functions[arg].type, 0);
    case Op.callIndirect: return of(m.types[arg], 1);
    case Op.bulk: return arg < 4 ? [1, I32] : arg < 8 ? [1, I64] : [3, 0]; // saturating casts; memory.copy, fill
    default: return EFFECT[op];
  }
}

export function decode(b) {
  let p = 0;
  const read = () => { let r = 0, m = 1, x; do { x = b[p++]; r += (x & 127) * m; m *= 128; } while (x & 128); return r; };
  const skip = () => { while (b[p++] & 128); };
  const list = (f) => { const n = read(), r = []; for (let i = 0; i < n; i++) r.push(f(i)); return r; };
  const sections = [];
  for (p = 8; p < b.length;) { const id = b[p++], n = read(); sections.push({ id, body: b.subarray(p, p + n), at: p }); p += n; }
  const section = (id, f) => { const s = sections.find((x) => x.id === id); if (!s) return []; p = s.at; return list(f); };
  const bad = (what) => { throw new Error('not handled: ' + what); };

  const types = section(1, () => { p++; return { params: list(() => b[p++]), results: list(() => b[p++]) }; });
  if (section(2, () => bad('imports')).length || types.some((t) => t.results.length > 1)) bad('several results');
  const functionTypes = section(3, read);
  const constant = () => { const s = p; while (b[p] !== Op.end) { if (b[p++] === Op.f64Const) p += 8; else skip(); } p++; return b.subarray(s, p); };
  const globalBodies = section(6, () => { const type = b[p++], mutable = b[p++]; return { type, bytes: [type, mutable, ...constant()] }; });
  const instruction = () => {
    const from = p, op = b[p++]; let arg = 0, more = 0;
    if (opensBlock(op)) { arg = b[p]; skip(); if (arg < NO_RESULT) bad('blocks with parameters'); }
    else if (op === Op.br || op === Op.brIf || op === Op.call || op === Op.refFunc || (op >= Op.localGet && op <= Op.globalSet)) arg = read();
    else if (op === Op.brTable) { arg = list(read); arg.push(read()); }
    else if (op === Op.callIndirect) { arg = read(); more = read(); }
    else if (op >= Op.firstLoad && op <= Op.lastStore) { more = read(); arg = read(); }
    else if (op === 0x3f || op === 0x40) p++;
    else if (op === Op.i32Const || op === Op.i64Const) skip();
    else if (op === Op.f32Const) p += 4;
    else if (op === Op.f64Const) p += 8;
    else if (op === Op.bulk) { arg = read(); if (arg === 10) p += 2; else if (arg === 11) p++; else if (arg > 7) bad('opcode fc ' + arg); }
    else if (![Op.else, Op.end, Op.return, Op.select].includes(op) && !EFFECT[op]) bad('opcode ' + op.toString(16));
    return { op, arg, more, bytes: [...b.subarray(from, p)] };
  };
  const functions = section(10, (i) => {
    const end = read() + p, type = types[functionTypes[i]], locals = [...type.params], code = [];
    list(() => { const n = read(), t = b[p++]; for (let k = 0; k < n; k++) locals.push(t); });
    while (p < end) code.push(instruction());
    return { type, locals, code };
  });
  const exports = section(7, () => ({ name: list(() => b[p++]), kind: b[p++], index: read() }));
  const elements = section(9, () => { // (active, table 0: an offset, then function numbers)
    if (read() !== 0 || b[p] !== Op.i32Const) bad('element segment form');
    return { offset: constant(), functions: list(read) };
  });
  if (sections.some((s) => s.id === 8)) bad('start function');
  return { header: b.subarray(0, 8), sections, types, globals: globalBodies.map((g) => g.type), globalBodies, functions, exports, elements };
}

/** The module's bytes. Functions get the numbers `number[i]` and are written in that order. */
export function encode(m, number = m.functions.map((_, i) => i)) {
  const order = []; number.forEach((n, i) => { order[n] = m.functions[i]; });
  const key = (t) => t.params + '>' + t.results, ids = new Map(m.types.map((t, i) => [key(t), i]));
  const typeId = (t) => { if (!ids.has(key(t))) { ids.set(key(t), m.types.length); m.types.push(t); } return ids.get(key(t)); };
  const functionTypes = order.map((f) => typeId(f.type));
  const vec = (items) => Buffer.concat([Buffer.from(uleb(items.length)), ...items.map((x) => Buffer.from(x))]);
  const sized = (c) => Buffer.concat([Buffer.from(uleb(c.length)), c]);
  const body = (f) => {
    const runs = []; // locals after the parameters, equal types together
    for (const t of f.locals.slice(f.type.params.length)) if (runs.at(-1)?.[1] === t) runs.at(-1)[0]++; else runs.push([1, t]);
    const code = f.code.flatMap((i) => (i.op === Op.call || i.op === Op.refFunc ? [i.op, ...uleb(number[i.arg])] : i.bytes));
    return sized(Buffer.concat([vec(runs.map(([n, t]) => [...uleb(n), t])), Buffer.from(code)]));
  };
  const write = {
    1: () => vec(m.types.map((t) => [0x60, ...vec(t.params.map((x) => [x])), ...vec(t.results.map((x) => [x]))])),
    3: () => vec(functionTypes.map(uleb)),
    6: () => vec(m.globalBodies.map((g) => g.bytes)),
    7: () => vec(m.exports.map((e) => [...uleb(e.name.length), ...e.name, e.kind, ...uleb(e.kind === 0 ? number[e.index] : e.index)])),
    9: () => vec(m.elements.map((e) => [0, ...e.offset, ...vec(e.functions.map((f) => uleb(number[f])))])),
    10: () => vec(order.map(body)),
  };
  return Buffer.concat([m.header, ...m.sections.flatMap((s) => [Buffer.from([s.id]), sized(write[s.id]?.() ?? s.body)])]);
}
