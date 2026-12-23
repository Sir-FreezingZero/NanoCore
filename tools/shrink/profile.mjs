// How often does each place of the code run? Measured by running the samples of
// tools/workload.mjs on a copy of the module with counters in it.
import { Kernel } from '../../js/nano.js';
import { works } from '../workload.mjs';
import { Op, I64, uleb, instr, opensBlock, encode } from './wasm.mjs';

/** Where a new count starts: at the function's start and after everything that branches or is a target. */
const newCount = (op) => opensBlock(op) || op === Op.else || op === Op.end || op === Op.brIf;

/** Sets `share` of every instruction: its runs as a part of all the instructions run, in the
 * kind of work in which that part is largest. Same module, same samples: same numbers. */
export async function profile(m) {
  const places = []; // per counter the instructions it counts
  const count = () => { // one more global, and the code that adds 1 to it
    const g = m.globals.length + places.push([]) - 1;
    return [instr(Op.globalGet, g), { op: Op.i64Const, arg: 0, bytes: [Op.i64Const, 1] }, { op: 0x7c, arg: 0, bytes: [0x7c] }, instr(Op.globalSet, g)];
  };
  const functions = m.functions.map((f) => {
    const code = count();
    for (const i of f.code) { places.at(-1).push(i); code.push(i); if (newCount(i.op)) code.push(...count()); }
    if (!places.at(-1).length) code.splice(-4); // (nothing after the function's last `end`)
    return { ...f, code };
  });
  const counted = new WebAssembly.Module(encode({
    ...m, functions,
    globalBodies: [...m.globalBodies, ...places.map(() => ({ bytes: [I64, 1, Op.i64Const, 0, Op.end] }))],
    exports: [...m.exports, ...places.map((_, i) => ({ name: Buffer.from('count' + i), kind: 3, index: m.globals.length + i }))],
  }));
  for (const f of m.functions) for (const i of f.code) i.share = 0;
  for (const work of Object.values(works)) {
    const { exports } = await WebAssembly.instantiate(counted);
    work(new Kernel(exports), () => {});
    const runs = places.map((_, i) => Number(exports['count' + i].value));
    const all = places.reduce((t, is, i) => t + runs[i] * is.length, 0);
    places.forEach((is, i) => { for (const x of is) x.share = Math.max(x.share, runs[i] / all); });
  }
}
