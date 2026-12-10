import { init, type Kernel, type Shape } from 'nano-kernel';
declare const wasmBytes: ArrayBuffer;
const k: Kernel = await init(wasmBytes);
let body: Shape = k.box(40, 30, 20);
const hole = k.cylinder(5, 30, { origin: [20, 15, -5] });
body = k.cut(body, hole);
const m = k.tessellate(body, {});
const v: number = k.massProperties(body).volume;
console.log(v, m.indices.length / 3);
