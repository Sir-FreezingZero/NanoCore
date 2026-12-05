# Nano Kernel JavaScript API (milestone 1 subset)

```js
import { init, NanoError } from './nano.js';
const k = await init(fetch('nano.wasm'));       // bytes, Response, Promise or WebAssembly.Module
```

All handles are numbers. Failures throw `NanoError { code, codeName, entity, info }` (codes in docs/DESIGN.md §4).

## Kernel state
| Call | Result |
|---|---|
| `k.version` | `"0.1.0"` |
| `k.tolerance`, `k.setTolerance({lin, ang, par, approx})` | global tolerance model |
| `k.memory()` | `{used, peak, footprint, cap}` bytes; `k.resetPeak()`, `k.setMemoryCap(bytes)` |
| `k.mark()`, `k.rollback(mark)` | kernel-level undo to a mark |
| `k.hash()` | BigInt hash of the whole state (determinism checks) |
| `k.reset()` | discard everything |

## Geometry (returns geometry ids)
Frames are `{origin, axis, xDir}` (each optional; defaults: origin 0, axis +Z, xDir any perpendicular).

`line(o, d)`, `circle(frame, r)`, `ellipse(frame, a, b)`, `nurbsCurve({degree, points, weights?, knots})`,
`plane(frame)`, `cylinder(frame, r)`, `cone(frame, r, semiAngle)`, `sphere(frame, r)`, `torus(frame, R, r)`,
`nurbsSurface({degree:[du,dv], points:[[p..]..], weights?, knotsU, knotsV})`, `extrusionSurface(curve, dir)`,
`revolutionSurface(curve, origin, axis)`, `offsetSurface(surface, d)`,
2D (pcurves): `line2(o, d)`, `circle2(o, xDir, r, ccw)`, `ellipse2(o, xDir, a, b, ccw)`, `nurbsCurve2({...})`.

## Topology (returns oriented shape references)
`vertex(p, tol)`, `edge(curve|null, t0, t1, v0, v1, tol)`, `pcurve(edge, surface, c, cSeam?)`, `wire(edges)`, `face(surface, wires, tol)`, `shell(faces)`, `solid(shells)`, `compound(shapes)`, `reversed(s)`.

## Queries
`kind(s)`, `isReversed(s)`, `counts(s)`, `check(s)` → `{valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, first}`, `euler(s)` → `{vertices, edges, faces, loops, shells, genus}`, `tag(s)`, `modified(op, tag)`, `generated(op, tag)`, `isDeleted(op, tag)`.
