import { init } from 'nano-kernel';
import { readFileSync } from 'node:fs';
const k = await init(readFileSync('node_modules/nano-kernel/nano.wasm'));
// an editing session: each edit rebuilds the part from its feature list, keeps only the result
let keep = [];
for (let i = 0; i < 400; i++) {
  let b = k.box(40 + (i % 7), 30, 20);
  b = k.cut(b, k.cylinder(4 + (i % 3), 30, { origin: [20, 15, -5] }));
  b = k.fillet(b, k.explore(b, 'edge').filter((e, j) => j % 5 === 0), 1);
  k.tessellate(b, {});
  keep = k.compact([b]);
  if (i % 100 === 99) console.log(i + 1, JSON.stringify(k.memory()));
}
