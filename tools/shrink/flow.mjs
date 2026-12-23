// What is known at each place of a function: which locals are still needed, which types lie on
// the operand stack, and whether the place can be reached.
import { Op, NO_RESULT, opensBlock, effect } from './wasm.mjs';

/** The matching `end` of each block (by its first instruction), and its `else`. */
function blocks(code) {
  const end = new Map(), otherwise = new Map(), open = [];
  code.forEach(({ op }, i) => {
    if (opensBlock(op)) open.push(i);
    else if (op === Op.else) otherwise.set(open.at(-1), i);
    else if (op === Op.end && open.length) end.set(open.pop(), i);
  });
  return { end, otherwise };
}

/** needed(i, x): may the value that local x has before instruction i still be read? */
export function liveLocals(f) {
  const { code } = f, n = code.length, W = (f.locals.length + 31) >> 5; // (sets of locals as bits)
  const { end, otherwise } = blocks(code), start = new Map([...end].map(([s, e]) => [e, s]));
  const live = new Uint32Array((n + 1) * W), now = new Uint32Array(W);
  const only = (i) => { for (let w = 0; w < W; w++) now[w] = live[i * W + w]; };
  const also = (i) => { for (let w = 0; w < W; w++) now[w] |= live[i * W + w]; };
  // backwards; again until nothing changes, as a loop's end needs what its start needs
  for (let changed = true; changed;) {
    changed = false; now.fill(0);
    const open = [{ target: n }]; // the blocks around i, each with the place a branch to it goes to
    const target = (depth) => open[open.length - 1 - depth].target;
    for (let i = n - 1; i >= 0; i--) {
      const { op, arg } = code[i];
      if (op === Op.end) { const s = start.get(i); if (s !== undefined) open.push({ s, target: code[s].op === Op.loop ? s : i + 1 }); }
      else if (op === Op.else) only(end.get(open.at(-1).s) + 1);
      else if (opensBlock(op)) { if (op === Op.if) also((otherwise.get(i) ?? end.get(i)) + 1); open.pop(); }
      else if (op === Op.br) only(target(arg));
      else if (op === Op.brIf) also(target(arg));
      else if (op === Op.brTable) { now.fill(0); for (const d of arg) also(target(d)); }
      else if (op === Op.return || op === Op.unreachable) now.fill(0);
      else if (op === Op.localSet || op === Op.localTee) now[arg >> 5] &= ~(1 << (arg & 31));
      else if (op === Op.localGet) now[arg >> 5] |= 1 << (arg & 31);
      for (let w = 0; w < W; w++) if (live[i * W + w] !== now[w]) { live[i * W + w] = now[w]; changed = true; }
    }
  }
  return (i, x) => (live[i * W + (x >> 5)] >>> (x & 31)) & 1;
}

/** For each instruction the types on the operand stack before it; null where it cannot be reached. */
export function operandTypes(m, f) {
  const at = [], open = []; let stack = [], reached = true;
  for (const i of f.code) {
    const { op, arg } = i;
    if ((op === Op.end || op === Op.else) && open.length) {
      const block = open.at(-1);
      stack = [...block.stack]; reached = block.reached;
      if (op === Op.end) { open.pop(); if (block.result) stack.push(block.result); }
    }
    at.push(reached ? [...stack] : null);
    if (opensBlock(op)) {
      if (reached && op === Op.if) stack.pop();
      open.push({ stack: [...stack], reached, result: arg === NO_RESULT ? 0 : arg });
    } else if (reached && op !== Op.end && op !== Op.else) {
      if (op === Op.br || op === Op.brTable || op === Op.return || op === Op.unreachable) reached = false;
      else if (op === Op.brIf) stack.pop();
      else if (op === Op.select) stack.length -= 2;
      else { const [takes, leaves] = effect(m, f, i); stack.length -= takes; if (leaves) stack.push(leaves); }
    }
  }
  return at;
}
