// Pieces of code that occur several times become one function and a call at each place.
//
// A piece is a run of whole instructions entered only at its start and left only at its end:
// blocks inside it are complete and no branch leads out of it. Two pieces are the same if they
// run the same instructions and differ only in which locals they use: those become the
// function's parameters (needed values), its own locals (values nobody reads afterwards) or
// its result (one value left on the stack or in a local). They may also differ
// - by a constant distance in the addresses taken from a local: `local + distance` is passed;
// - in constants: each constant that is not the same everywhere is passed.
// So the same operations run in the same order on the same values: results cannot change.
//
// A call takes time, so places that run often (`share` of profile.mjs) are left as they are.
import { Op, uleb, sleb, instr, isConst, opensBlock, effect, NO_RESULT } from './wasm.mjs';
import { liveLocals, operandTypes } from './flow.mjs';

const LONGEST = 200;          // instructions in a piece
const LEAST_PIECE = 7;        // bytes
const MOST_OPERANDS = 4;      // values a piece takes from the operand stack
const MOST_PARAMETERS = 10;
const CALL = 3;               // bytes of a call
const LEAST_GAIN = 4;         // bytes a new function must save in all
const LEAST_ROUND = 500;      // bytes a round must save for another one to follow

/** Bytes of an instruction in the end (long constants become globals, see pool.mjs). */
const size = (i) => (isConst(i.op) && i.bytes.length > 3 ? 2.6 : i.bytes.length);
const plain = (op, ...bytes) => ({ op, arg: 0, more: 0, bytes: [op, ...bytes] });
const total = (list, f) => list.reduce((t, x) => t + f(x), 0);
const getSize = (x) => 1 + uleb(x).length;
const distanceSize = (d) => (d ? 2 + sleb(d).length : 0);

/** Two 32-bit hashes of a sequence of numbers. */
class Hash {
  a = 17; b = 91;
  add(x) {
    this.a = Math.imul(this.a ^ x, 0x9E3779B1); this.a ^= this.a >>> 15;
    this.b = Math.imul((this.b + x) | 0, 0x85EBCA6B); this.b ^= this.b >>> 13;
  }
}

/** The ways in which pieces may be called the same; each has its own key. */
const LIKENESS = [{ relative: false, open: false }, { relative: true, open: false }, { relative: false, open: true }, { relative: true, open: true }];

/** A piece starting at instruction `from`, grown by one instruction at a time. */
class Piece {
  used = [];              // locals in the order of their first use, and the number of each
  numbers = new Map();
  written = new Set();
  offsets = new Map();    // local used as an address: the first offset used with it
  otherwise = new Set();  // locals used in another way too, or written
  addresses = new Map();  // load or store (its place): the local that is its address
  stack = [];             // values the piece has made: {local (if just read from one), type}
  blocks = [];
  operands = 0;           // values taken from the operand stack before the piece
  bytes = 0;
  reached = true;
  constants = 0;
  hashes = LIKENESS.map(() => new Hash()); // of the code, as alike as each of LIKENESS wants it
  constructor(m, f, from) { this.m = m; this.f = f; this.from = this.to = from; }

  hash(x) { for (const h of this.hashes) h.add(x); }
  pop() { // -> the local the value was read from, or undefined
    if (this.stack.length > (this.blocks.at(-1)?.height ?? 0)) return this.stack.pop().local;
    this.operands++;
  }
  use(times) { for (let i = 0; i < times; i++) { const x = this.pop(); if (x !== undefined) this.otherwise.add(x); } }
  push(type, local) { this.stack.push({ type, local }); }
  /** Leaves the current block or its first half: its values, if any, have been used. */
  drop(height) { this.use(this.stack.length - height); }

  /** Adds the next instruction; false if the piece cannot go on. */
  grow() {
    const i = this.f.code[this.to], { op, arg } = i, block = this.blocks.at(-1);
    if (op === Op.return || ((op === Op.else || op === Op.end) && !block)) return false;
    const labels = op === Op.br || op === Op.brIf ? [arg] : op === Op.brTable ? arg : [];
    if (labels.some((l) => l >= this.blocks.length)) return false;
    if (op >= Op.localGet && op <= Op.localTee) this.local(op, arg);
    else if (op >= Op.firstLoad && op <= Op.lastStore) this.memory(op, arg);
    else {
      this.hash(op);
      if (op === Op.call) this.hash(arg);
      else if (isConst(op)) { this.constants++; this.hashes.forEach((h, l) => { if (!LIKENESS[l].open) for (const x of i.bytes) h.add(x); }); }
      else if (i.bytes.length > 1) for (const x of i.bytes) this.hash(x);
      if (opensBlock(op)) {
        if (op === Op.if && this.reached) this.use(1);
        this.blocks.push({ height: this.stack.length, result: arg === NO_RESULT ? 0 : arg, reached: this.reached });
      } else if (op === Op.else || op === Op.end) {
        this.drop(block.height); this.reached = block.reached;
        if (op === Op.end) { this.blocks.pop(); if (block.result) this.push(block.result); }
      } else if (this.reached) {
        if (labels.length) { if (op !== Op.br) this.use(1); if (op !== Op.brIf) { this.drop(block.height); this.reached = false; } }
        else if (op === Op.unreachable) this.reached = false;
        else if (op === Op.select) { this.use(1); const type = this.stack.at(-1)?.type; this.use(2); this.push(type); }
        else { const [takes, leaves] = effect(this.m, this.f, i); this.use(takes); if (leaves) this.push(leaves); }
      }
    }
    this.bytes += size(i); this.to++;
    return this.operands <= MOST_OPERANDS;
  }
  local(op, x) {
    if (!this.numbers.has(x)) { this.numbers.set(x, this.used.length); this.used.push(x); }
    this.hash(op); this.hash(this.numbers.get(x)); this.hash(this.f.locals[x]);
    if (op !== Op.localGet) { this.use(1); this.written.add(x); this.otherwise.add(x); }
    if (op !== Op.localSet) this.push(this.f.locals[x], op === Op.localGet ? x : undefined);
  }
  memory(op, offset) {
    const store = op >= Op.firstStore;
    if (store) this.use(1);
    const x = this.pop();
    if (x !== undefined) { this.addresses.set(this.to, x); if (!this.offsets.has(x)) this.offsets.set(x, offset); }
    const first = this.offsets.get(x) ?? 0;
    this.hash(op); this.hashes.forEach((h, l) => h.add(LIKENESS[l].relative ? offset - first : offset));
    if (!store) this.push(effect(this.m, this.f, { op })[1]);
  }

  /** Whether the piece could be a function as it stands: at most one result. */
  complete(needed) {
    if (this.blocks.length || !this.reached || this.stack.length > 1) return false;
    if (this.stack.length && this.stack[0].type === undefined) return false; // (a select between operands)
    const results = [...this.written].filter((x) => needed(this.to, x));
    this.result = results[0];
    return results.length + this.stack.length <= 1;
  }
  parameters(needed) { return this.used.filter((x) => needed(this.from, x)); }
  /** Locals that are only the base of addresses: these can be passed with a distance added. */
  bases(needed) { return [...this.offsets.keys()].filter((x) => !this.otherwise.has(x) && !this.stack.some((v) => v.local === x) && needed(this.from, x)); }
}

/** Everything about a function that finding pieces needs. */
const analyse = (m, f) => ({ f, needed: liveLocals(f), operands: operandTypes(m, f) });

/** Calls visit(from, to, key, likeness, bytes saved, bytes of the piece) for all pieces of a function. */
function pieces(m, { f, needed, operands }, mostRuns, visit) {
  for (let from = 0; from < f.code.length - 1; from++) {
    if (!operands[from] || f.code[from].share > mostRuns) continue;
    const piece = new Piece(m, f, from);
    while (piece.to < f.code.length && piece.to - from < LONGEST && piece.grow()) {
      if (piece.bytes < LEAST_PIECE || !piece.complete(needed)) continue;
      const params = piece.parameters(needed), { result, bytes } = piece;
      if (params.length > MOST_PARAMETERS) continue;
      const bases = piece.bases(needed), gain = bytes - total(params, getSize) - CALL - (result === undefined ? 0 : getSize(result));
      const distances = total(bases, (x) => distanceSize(piece.offsets.get(x)));
      // the roles of the locals belong to what must be equal
      const roles = new Hash();
      for (const x of [piece.operands, piece.stack.length, result === undefined ? -1 : piece.numbers.get(result), ...params.map((q) => piece.numbers.get(q))]) roles.add(x);
      LIKENESS.forEach(({ relative, open }, l) => {
        if ((open && !piece.constants) || (relative && (!bases.length || bases.length < piece.offsets.size))) return;
        const h = piece.hashes[l], key = ((h.a ^ roles.a) >>> 0) + (((h.b ^ roles.b) & 0x3ffff) * LIKENESS.length + l) * 2 ** 32;
        visit(from, piece.to, key, l, gain - (relative ? distances : 0) - (open ? 2 : 0), bytes);
      });
    }
  }
}

/** The function for the piece [from, to) and the call of it, `call` still without its number.
 * varying: the constants to be passed (places in the piece). */
function extract(m, { f, needed, operands }, from, to, relative, varying) {
  const piece = new Piece(m, f, from);
  while (piece.to < to) piece.grow();
  piece.complete(needed);
  const { result, addresses, stack } = piece, taken = operands[from].slice(operands[from].length - piece.operands);
  const params = piece.parameters(needed), own = piece.used.filter((x) => !params.includes(x)), typeOf = (x) => f.locals[x];
  const given = [...taken, ...params.map(typeOf), ...varying.map((v) => effect(m, f, f.code[from + v])[1])]; // (types of the parameters)
  const number = new Map([...params.map((x, i) => [x, taken.length + i]), ...own.map((x, i) => [x, given.length + i])]);
  // the distance of a base: its smallest offset
  const distance = new Map(relative ? piece.bases(needed).map((x) => [x, Infinity]) : []);
  for (const [i, x] of addresses) if (distance.has(x)) distance.set(x, Math.min(distance.get(x), f.code[i].arg));

  const body = taken.map((_, i) => instr(Op.localGet, i));
  for (let i = from; i < to; i++) {
    const { op, arg, more } = f.code[i], d = distance.get(addresses.get(i)), v = varying.indexOf(i - from);
    if (op >= Op.localGet && op <= Op.localTee) body.push(instr(op, number.get(arg)));
    else if (v >= 0) body.push(instr(Op.localGet, taken.length + params.length + v));
    else if (d) body.push({ op, arg: arg - d, more, bytes: [op, ...uleb(more), ...uleb(arg - d)] });
    else body.push({ ...f.code[i] });
  }
  if (result !== undefined) body.push(instr(Op.localGet, number.get(result)));
  body.push(plain(Op.end));
  const type = { params: given, results: result !== undefined ? [typeOf(result)] : stack.map((v) => v.type) };
  const made = { type, locals: [...given, ...own.map(typeOf)], code: body };

  const call = { op: Op.call, arg: -1, more: 0, bytes: [Op.call, 0, 0] }, site = [];
  for (const x of params) {
    site.push(instr(Op.localGet, x)); const d = distance.get(x);
    if (d) site.push(plain(Op.i32Const, ...sleb(d)), plain(Op.i32Add));
  }
  site.push(...varying.map((v) => ({ ...f.code[from + v] })), call); if (result !== undefined) site.push(instr(Op.localSet, result));
  for (const i of site) i.share = f.code[from].share;
  return {
    made, site, call, from, to,
    gain: given.length > MOST_PARAMETERS ? 0 : total(f.code.slice(from, to), size) - total(site, size),
    cost: total(body, size) + 3 + 2 * new Set(own.map(typeOf)).size, // (its size, its type and its locals)
    text: JSON.stringify([type, made.locals, body.map((i) => (i.op === Op.call ? [i.op, i.arg] : i.bytes))]),
  };
}

/** The constants (places in the piece) that are not the same at all places of a candidate. */
function varyingConstants(functions, places) {
  const at = (p, o) => functions[places[p]].f.code[places[p + 1] + o], varying = [];
  for (let o = 0; o < places[2] - places[1]; o++) {
    if (!isConst(at(0, o).op)) continue;
    const bytes = at(0, o).bytes.join();
    for (let p = 3; p < places.length; p += 3) if (at(p, o)?.bytes.join() !== bytes) { varying.push(o); break; }
  }
  return varying;
}

/** Candidates: [{likeness, places: [function, from, to, ...]}] by what they may save. */
function candidates(m, functions, mostRuns) {
  const bits = 26, seen = new Uint8Array(2 ** bits), slot = (key) => key % 2 ** bits;
  const all = (visit) => functions.forEach((a, n) => pieces(m, a, mostRuns, (from, to, key, likeness, gain, bytes) => { if (gain > 0) visit(n, from, to, key, likeness, gain, bytes); }));
  all((n, from, to, key) => { if (seen[slot(key)] < 2) seen[slot(key)]++; }); // (only what occurs twice is worth a record)
  const found = new Map();
  all((n, from, to, key, likeness, gain, bytes) => {
    if (seen[slot(key)] < 2) return;
    let c = found.get(key); if (!c) found.set(key, c = { likeness, places: [], gain: -bytes });
    c.places.push(n, from, to); c.gain += gain;
  });
  return [...found.values()].filter((c) => c.gain >= LEAST_GAIN);
}

/** The best use of a candidate where nothing else has been taken yet: equal extracts and what they save. */
function best(m, functions, taken, c) {
  const { relative, open } = LIKENESS[c.likeness], varying = open ? varyingConstants(functions, c.places) : [];
  const groups = new Map(); let last = -1, end = 0;
  for (let i = 0; i < c.places.length; i += 3) {
    const [n, from, to] = c.places.slice(i, i + 3);
    if ((n === last && from < end) || taken[n].subarray(from, to).includes(1)) continue;
    const x = extract(m, functions[n], from, to, relative, varying);
    if (x.gain <= 0) continue;
    last = n; end = to; x.n = n;
    if (!groups.has(x.text)) groups.set(x.text, []);
    groups.get(x.text).push(x);
  }
  const saved = (g) => total(g, (x) => x.gain) - g[0].cost;
  const uses = [...groups.values()].sort((x, y) => saved(y) - saved(x))[0];
  return uses && { uses, saved: saved(uses) };
}

/** One pass over the module, best candidates first; returns the bytes saved. */
function round(m, mostRuns) {
  const functions = m.functions.map((f) => analyse(m, f)), taken = m.functions.map((f) => new Uint8Array(f.code.length)), changes = m.functions.map(() => []);
  const queue = []; // candidates by whole bytes saved
  const put = (c, gain) => (queue[Math.floor(gain)] ??= []).push(c);
  for (const c of candidates(m, functions, mostRuns)) put(c, c.gain);
  let bytes = 0;
  for (let g = queue.length - 1; g >= LEAST_GAIN; g--) for (const c of queue[g] ?? []) {
    const b = best(m, functions, taken, c);
    if (!b || b.saved < LEAST_GAIN) continue;
    if (b.saved < g) { put(c, b.saved); continue; } // (parts of it are taken by now: its turn comes later)
    const number = m.functions.push(b.uses[0].made) - 1, runs = total(b.uses, (x) => x.site[0].share);
    for (const i of m.functions[number].code) i.share = runs;
    for (const x of b.uses) { x.call.arg = number; taken[x.n].fill(1, x.from, x.to); changes[x.n].push(x); }
    bytes += b.saved;
  }
  changes.forEach((list, n) => { for (const x of list.sort((x, y) => y.from - x.from)) m.functions[n].code.splice(x.from, x.to - x.from, ...x.site); });
  return bytes;
}

/** Shares repeated code of the module where a place makes up at most `mostRuns` of what runs. */
export function shareCode(m, mostRuns) {
  const before = m.functions.length;
  while (round(m, mostRuns) > LEAST_ROUND);
  return m.functions.length - before;
}
