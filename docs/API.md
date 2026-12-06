# Nano Kernel JavaScript API (milestones 1-2)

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
`planeSurface(frame)`, `cylinderSurface(frame, r)`, `coneSurface(frame, r, semiAngle)`, `sphereSurface(frame, r)`, `torusSurface(frame, R, r)`,
`nurbsSurface({degree:[du,dv], points:[[p..]..], weights?, knotsU, knotsV})`, `extrusionSurface(curve, dir)`,
`revolutionSurface(curve, origin, axis)`, `offsetSurface(surface, d)`,
2D (pcurves): `line2(o, d)`, `circle2(o, xDir, r, ccw)`, `ellipse2(o, xDir, a, b, ccw)`, `nurbsCurve2({...})`.

## Topology (returns oriented shape references)
`vertex(p, tol)`, `edge(curve|null, t0, t1, v0, v1, tol)`, `lineEdge(v0, v1)`, `arc3(v0, midPoint, v1)`, `polygon(points, closed=true)` (wire), `pcurve(edge, surface, c, cSeam?)`, `wire(edges)`, `face(surface, wires, tol)` (pcurves added automatically on planes), `planarFace(wires)` (plane fitted, outer loop counter-clockwise, holes reversed as needed), `shell(faces)`, `solid(shells)`, `compound(shapes)`, `reversed(s)`.

## Solids and sweeps
`box(dx, dy, dz, frame?)`, `cylinder(r, h, frame?)`, `cone(r1, r2, h, frame?)` (either radius may be 0), `sphere(r, frame?)`, `torus(R, r, frame?)`, `extrude(face, vector)`, `revolve(face, origin, axis, angle = 2*PI)` (axis in the profile plane). All return solids with OCCT-compatible topology and record Generated history.

## Properties and display
`massProperties(s)` → `{area, volume, center, inertia (3x3 about the centre, OCCT convention), areaCenter}`; `boundingBox(s)` → `{min, max}` (exact); `tessellate(s, {deflection, angle})` → `{positions, normals (Float32Array), ids (welding ids), indices, faces: [{face, start, count}], edgePoints, edges: [{edge, start, count}]}`.

## Queries
`kind(s)`, `isReversed(s)`, `counts(s)`, `explore(s, kind)`, `children(s)`, `vertexPoint(v)`, `edgeInfo(e)`, `faceSurface(f)`, `surfaceEval(surface, u, v)` → `{point, du, dv, normal}`, `curveEval(curve, t)`, `check(s)` → `{valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops, first}`, `euler(s)` → `{vertices, edges, faces, loops, shells, genus}`, `tag(s)`, `modified(op, tag)`, `generated(op, tag)`, `isDeleted(op, tag)`.

## Booleans (milestone 4)
All are non-destructive: the inputs are untouched and a new shape is returned. `b` may be one tool or an array of tools. `fuzzy` widens the tolerance for this operation only (e.g. to close small gaps).
`fuse(a, b, {fuzzy})`, `common(a, b, {fuzzy})`, `cut(a, b, {fuzzy})` → a solid, or a compound of solids (empty if nothing remains); `section(a, b)` → compound of the intersection edges; `split(a, b)` → compound of the pieces of `a` inside and outside `b` (sharing the cut faces); `generalFuse(shapes)` → compound of every piece of every argument, sharing faces. History of the operation (id: `lastOperation`): split faces are `modified` into their pieces, faces without image `isDeleted`, section edges are `generated` from both faces.
`classify(solid, point, tol?)` → `'in' | 'out' | 'on'`.

## Intersection engine
`intersectCurveSurface(curve, [t0, t1], surface)` → `[{t, point, uv}]` or `'on'` (curve lies on the surface); `intersectSurfaces(s1, s2, {min, max})` → `[{curve, range, closed, tangent}]` within the box (exact lines/circles/ellipses where they exist, fitted B-splines otherwise) or `'coincident'`; `intersectCurves(c1, [a0, a1], c2, [b0, b1])` → `[{t1, t2, distance}]` (overlaps give their end points).

## STEP (milestone 3)
`importStep(text | ArrayBuffer | Uint8Array)` → root shape (solid, shell or compound of placed parts); `exportStep(shape, {schema: 'AP214' | 'AP203'})` → STEP text.

## Fillets, chamfers, transforms, healing (milestone 5)
`fillet(solid, edges, radius)`; `chamfer(solid, edges, d1, d2 = d1, {face})` (d1 measured on `face`, default the edge's first face); `chamferAngle(solid, edges, d, angle, {face})`. Edges continuing a selected edge tangentially are included (as in OCCT). History: each new face is `generated` from its edge, the edge `isDeleted`, trimmed faces `modified`. Unsupported edge configurations raise `Unsupported` (see NOTES.md for the scope).
`translate(shape, v)`, `rotate(shape, origin, axis, angle)`, `scale(shape, centre, factor)`, `mirror(shape, point, normal)`: new shapes, exact geometry; every sub-shape is `modified` into its image.
`sew(shapes, {tolerance})` → a solid if the faces close, otherwise shell(s); `fixWire(edges, {tolerance, maxGap})` → a closed wire (edges reordered, gaps merged or bridged).
`check(shape)` also reports `selfIntersections`, `smallEdges` and `insideOut`.
