// Build step after wasm-opt: pieces of code that occur several times (once per place where the
// compiler put them inline: pushing to a list, copying a struct, an error return, a dot
// product...) are kept once, as a function, and called; exact (see shrink/share.mjs).
// Only where the code does not run often: that is measured on the samples of workload.mjs.
// Run wasm-opt again afterwards (it tidies up the locals; it must not put the calls inline).
// usage: node tools/share.mjs in.wasm out.wasm
import { readFileSync, writeFileSync } from 'node:fs';
import { decode, encode } from './shrink/wasm.mjs';
import { profile } from './shrink/profile.mjs';
import { shareCode } from './shrink/share.mjs';

/** A place is left as it is if it makes up more than this part of all instructions run, in any
 * kind of work. (1e-6: two calls more per 1,000 instructions, no difference in time that could
 * be measured. 1e-5 saves 8 KB more and costs a tenth to a third of the speed.) */
const MOST_RUNS = 1e-6;

const [, , IN, OUT] = process.argv, bytes = readFileSync(IN), m = decode(bytes);
await profile(m);
const added = shareCode(m, MOST_RUNS), out = encode(m);
new WebAssembly.Module(out); // (throws if it does not validate)
writeFileSync(OUT, out);
console.log(`share: ${bytes.length} -> ${out.length} bytes (${added} functions)`);
