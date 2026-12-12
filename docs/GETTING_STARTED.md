# Getting started with Nano Kernel

Nano Kernel is a B-rep solid modelling kernel compiled to WebAssembly: one `.wasm` file
(about 760 KB, 330 KB gzipped) and one small ES module with TypeScript declarations. It
runs in browsers, Web Workers and Node, with no dependencies.

The package (`dist/` after `tools/build.sh`):

| File | What it is |
|---|---|
| `nano.wasm` | the kernel |
| `nano.js` | the JavaScript API (ES module) |
| `nano.d.ts` | TypeScript declarations for the whole API |
| `package.json` | npm manifest (`import { init } from 'nano-kernel'`) |

Full reference: [API.md](API.md). What is supported and how it was verified:
[CAPABILITIES.md](../CAPABILITIES.md). Known limits: [NOTES.md](../NOTES.md).

## Loading

```js
import { init, NanoError } from 'nano-kernel';           // or './nano.js'

// browser / bundler
const k = await init(fetch(new URL('nano-kernel/nano.wasm', import.meta.url)));
// Node
import { readFileSync } from 'node:fs';
const k2 = await init(readFileSync('node_modules/nano-kernel/nano.wasm'));
```

`init` accepts the bytes, a `Response` (or a promise of one) or a compiled
`WebAssembly.Module`. Each call creates an independent kernel with its own memory.

For an interactive app, run the kernel in a **Web Worker**: modelling operations are
synchronous and some (Booleans of large parts, fillets, STEP import) take tens to
hundreds of milliseconds. Send commands to the worker; send meshes back as transferable
typed arrays (`positions.buffer`, `normals.buffer`, `indices.buffer`).

## Core ideas

- **Handles are numbers.** Shapes (vertices up to compounds) are oriented references;
  geometry (curves, surfaces) are ids. `k.kind(s)` gives the kind.
- **Operations never change their inputs.** `fuse`, `fillet`, `hollow`, `translate`, ...
  return new shapes; the old ones stay valid, so a feature history can keep every
  intermediate shape.
- **Errors throw `NanoError`** with a stable `code`, its `codeName` (e.g. `'Unsupported'`)
  and the offending `entity`. Failed operations leave nothing behind.
- **Memory grows until you free it.** Everything stays in the kernel until `k.reset()`.
  To keep only some shapes, `k.compact([a, b])` frees the rest and returns new handles
  for `a` and `b`. `k.memory()` reports usage; `k.setMemoryCap(bytes)` bounds it.
- **Undo** is built in: `const m = k.mark(); ...; k.rollback(m); k.redo();`.
- **History**: `k.tag(face)` is a persistent id; after an operation, `k.modified(op, tag)`,
  `k.generated(op, tag)` and `k.isDeleted(op, tag)` (with `op = k.lastOperation`) say
  what became of it. This is what keeps a parametric model's references (a filleted edge,
  a sketch on a face) attached when the model is rebuilt.

## A first part

```js
// a plate with a boss, the boss's top edge rounded, shelled from below, then drilled
const plate = k.box(40, 30, 10);
const boss = k.cylinder(5, 8, { origin: [20, 15, 10] });
let part = k.fuse(plate, boss);

const topEdges = k.explore(part, 'edge').filter((e) => k.boundingBox(e).min[2] > 18 - 1e-6);
part = k.fillet(part, topEdges, 1);

const bottom = k.explore(part, 'face').filter((f) => k.boundingBox(f).max[2] < 1e-6);
part = k.hollow(part, bottom, 1);                    // walls 1 thick, open at the bottom

part = k.cut(part, k.cylinder(3, 20, { origin: [8, 15, -5] }));

k.check(part).valid;                                  // true
k.massProperties(part).volume;                        // 2609.7849...
```

Primitives take an optional frame `{origin, axis, xDir}`. Profiles: `k.polygon(points)`
gives a wire, `k.planarFace([outer, ...holes])` a face; `extrude`, `revolve`, `loft` and
`sweep` make solids from faces.

## Selecting edges and faces

`k.explore(shape, kind)` lists sub-shapes; filter them by geometry:
`k.boundingBox(s)`, `k.edgeInfo(e)` (curve and range), `k.faceSurface(f)` with
`k.surfaceEval`, `k.massProperties(f).area`, or `k.ancestors(part, edge, 'face')` (the faces
of an edge). For a picked face, `k.ray` (below). For selections that must survive edits,
store `k.tag(s)` and follow it with the history calls.

## Display

```js
const mesh = k.tessellate(part, { deflection: 0.05, angle: 0.3 });
// three.js
const g = new THREE.BufferGeometry();
g.setAttribute('position', new THREE.BufferAttribute(mesh.positions, 3));
g.setAttribute('normal', new THREE.BufferAttribute(mesh.normals, 3));
g.setIndex(new THREE.BufferAttribute(mesh.indices, 1));
// per-face groups (highlighting, colours): triangles start .. start + count of each face
mesh.faces.forEach(({ start, count }, i) => g.addGroup(3 * start, 3 * count, i));
// edges as lines: points start .. start + count - 1 of mesh.edgePoints for each edge
```

`deflection` is the maximum distance from the mesh to the exact surface (model units);
`angle` bounds the turn between neighbouring normals. Meshes are watertight: vertices on
a shared edge carry the same `ids` value (weld by it for 3D printing or analysis).

## Picking and measuring

```js
const [hit] = k.ray(part, rayOrigin, rayDir);         // nearest first: {t, point, face, uv}
k.distance(a, b);                                     // {distance, pointA, pointB, shapeA, shapeB}
k.classify(part, [x, y, z]);                          // 'in' | 'out' | 'on'
```

## Files

```js
const step = k.exportStep(part);                      // STEP AP214 text (AP203 on request)
const back = k.importStep(stepText);                  // solid, or compound of placed parts
const stl = k.exportStl(part, { deflection: 0.01 });  // binary STL (ascii: true for text)
const glb = k.exportGltf(part);                       // glTF 2.0 binary, colours per face
const bytes = k.save(part);  const same = k.load(bytes);   // native exact format
```

Names and colours (`setName`, `setColor`) travel through STEP, glTF, OBJ and native files.

## Errors and recovery

```js
try {
  part = k.fillet(part, edges, 5);
} catch (e) {
  if (!(e instanceof NanoError)) throw e;
  // e.codeName: 'InvalidArg', 'Unsupported', 'Geometry', ... ; e.entity: the shape at fault
}
```

An operation that fails leaves the kernel as it was. If the kernel stops inside a call
(out of memory mid-operation), every later call throws until `k.reset()`; keep work
small with `k.compact(...)` and a memory cap, and save shapes you cannot lose with
`k.save`.

## Tolerances

`k.tolerance` is `{lin: 1e-7, ang, par, approx}` by default (model units are yours: mm is
typical). Imported STEP files keep their own vertex and edge tolerances. Booleans take
`{fuzzy}` to close gaps larger than the tolerance for one operation.

## What to expect

Verified against OCCT on thousands of generated parts (CAPABILITIES.md). Known limits
(NOTES.md): some fillet and chamfer configurations raise `Unsupported` (the operation
refuses rather than producing a bad solid); `hollow` with `join: 'intersection'` and
certain curved corners fails where the inner body changes topology; Booleans between
tori touching other surfaces tangentially can fail with `NotClosed`.
