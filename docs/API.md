# Nano Kernel JavaScript API

TypeScript declarations: `dist/nano.d.ts`. A walk-through: docs/GETTING_STARTED.md.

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
`massProperties(s)` → `{area, volume, center, inertia (3x3 about the centre, OCCT convention), areaCenter}`; `boundingBox(s)` → `{min, max}` (exact); `tessellate(s, {deflection, angle})` → `{positions, normals (Float32Array), ids (welding ids), indices, faces: [{face, start, count}] (triangle ranges), edgePoints, edges: [{edge, start, count}]}`.

## Queries
`kind(s)`, `isReversed(s)`, `counts(s)`, `explore(s, kind)`, `children(s)`, `vertexPoint(v)`, `edgeInfo(e)`, `faceSurface(f)`, `surfaceEval(surface, u, v)` → `{point, du, dv, normal}`, `curveEval(curve, t)`, `check(s)` → `{valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops, first}`, `euler(s)` → `{vertices, edges, faces, loops, shells, genus}`, `tag(s)`, `modified(op, tag)`, `generated(op, tag)`, `isDeleted(op, tag)`.

## Booleans (milestone 4)
All are non-destructive: the inputs are untouched and a new shape is returned. `b` may be one tool or an array of tools. `fuzzy` widens the tolerance for this operation only (e.g. to close small gaps).
`fuse(a, b, {fuzzy})`, `common(a, b, {fuzzy})`, `cut(a, b, {fuzzy})` → a solid, or a compound of solids (empty if nothing remains); `section(a, b)` → compound of the intersection edges; `split(a, b)` → compound of the pieces of `a` inside and outside `b` (sharing the cut faces); `generalFuse(shapes)` → compound of every piece of every argument, sharing faces. History of the operation (id: `lastOperation`): split faces are `modified` into their pieces, faces without image `isDeleted`, section edges are `generated` from both faces.
`classify(solid, point, tol?)` → `'in' | 'out' | 'on'`.

## Intersection engine
`intersectCurveSurface(curve, [t0, t1], surface)` → `[{t, point, uv}]` or `'on'` (curve lies on the surface); `intersectSurfaces(s1, s2, {min, max})` → `[{curve, range, closed, tangent}]` within the box (exact lines/circles/ellipses where they exist, fitted B-splines otherwise) or `'coincident'`; `intersectCurves(c1, [a0, a1], c2, [b0, b1])` → `[{t1, t2, distance}]` (overlaps give their end points).

## STEP (milestone 3)
`importStep(text | ArrayBuffer | Uint8Array)` → root shape (solid, shell or compound of placed parts), loose faces joined into solids where they close (`repair` also caps missing faces); `exportStep(shape, {schema: 'AP214' | 'AP203'})` → STEP text.

## Fillets, chamfers, transforms, healing (milestone 5)
`fillet(solid, edges, radius)`; `chamfer(solid, edges, d1, d2 = d1, {face})` (d1 measured on `face`, default the edge's first face); `chamferAngle(solid, edges, d, angle, {face})`. Edges continuing a selected edge tangentially are included (as in OCCT). History: each new face is `generated` from its edge, the edge `isDeleted`, trimmed faces `modified`. Unsupported edge configurations raise `Unsupported` (see NOTES.md for the scope).
`translate(shape, v)`, `rotate(shape, origin, axis, angle)`, `scale(shape, centre, factor)`, `mirror(shape, point, normal)`: new shapes, exact geometry; every sub-shape is `modified` into its image.
`sew(shapes, {tolerance})` → a solid if the faces close, otherwise shell(s); `fixWire(edges, {tolerance, maxGap})` → a closed wire (edges reordered, gaps merged or bridged).
`check(shape)` also reports `selfIntersections`, `smallEdges` and `insideOut`.

## Fitting, lofts, sweeps, offsets, drafts, patterns (milestone 6)
Fitting (geometry ids): `interpolateCurve(points, degree = 3)` (chord-length parameters on [0, 1]); `approximateCurve(points, tol, degree = 3)` → `{curve, error}` (fewest poles found within `tol`); `interpolateSurface(points, nu, nv, degree = 3)` (row-major grid, i along u); `approximateSurface(points, nu, nv, tol, degree = 3)` → `{surface, error}`.
`loft(wires, {ruled = false, solid = true})`: B-spline faces through the sections (ruled: one face per span; smooth: one cubic interpolation, exact through every section). Sections need the same edge count, except that a single closed circle or ellipse is split to match. Start edges and direction are aligned automatically. `solid` closes planar end sections with caps; open sections give a shell.
`sweep(profile, spine, {mode})`: a face gives a solid, a wire a shell. `mode`: `'frenet'` (default; continued unchanged along straight spine edges), `'fixed'` (the profile keeps its orientation), or `{guide: curveShape}` (the profile turns towards the guide and scales with the distance to it). One face per (profile edge, spine edge). A straight spine is an exact extrusion and a circular arc (Frenet) an exact revolution; otherwise sections are placed until the surface is within the approximation tolerance (`tolerance.approx / 2`) of the exact sweep.
`offset(shape, d, {join = 'arc'})`: every face moved by d along its outward normal (exact offset surfaces for the analytic types). `'arc'` rounds the edges where faces separate with radius |d| (rolling ball, like OCCT GeomAbs_Arc); `'intersection'` extends the faces. Faces lying on one surface are merged first. `hollow(solid, openFaces, t, {join})`: walls of thickness t inside (negative: outside), open at `openFaces` (none: a closed void). `thicken(faceOrShell, t)`: a solid between the face (or smooth open shell) and its offset, with ruled side walls. `draft(solid, faces, angle, {direction = [0,0,1], origin = [0,0,0]})`: planes turn about their line in the neutral plane (through `origin`, normal to the pull `direction`), cylinders along the pull become cones; positive angles taper along the pull. History: changed vertices, edges and faces are `modified`.
`linearPattern(shape, step, n)`, `circularPattern(shape, origin, axis, angle, n)`: n copies (the first is the shape itself) fused into one shape; separate copies stay separate solids. `unify(shape)`: merges faces lying on one surface.
Limits: a face narrower than the offset vanishes (its neighbours meet); `hollow` with `join: 'arc'` also handles inner bodies that change topology further (ribs thinner than twice the wall become solid, overhanging bosses), built from the wall's definition; other topology changes, notably with `join: 'intersection'`, raise `Unsupported` or `Geometry`. Draft supports planes and cylinders along the pull; see NOTES.md.

## Queries, native files, undo/redo, STL (milestone 7)
`distance(a, b)` → `{distance, pointA, pointB, shapeA, shapeB}`: minimum distance between any two shapes, with the closest points and the sub-shapes (vertex, edge or face) they lie on; 0 when the shapes touch or one lies inside a solid (as OCCT BRepExtrema_DistShapeShape). `closestPoint(shape, p)` → `{distance, point, shape}`.
`ray(shape, origin, dir, {tmax})` → `[{t, point, face, uv, tangent}]`: every face hit, nearest first (`t` along the unit direction; `tangent` marks a touching hit). The demo uses it for picking.
`ancestors(root, s, kind)`: sub-shapes of `kind` in `root` that contain `s` (faces of an edge, edges of a vertex, the solid of a face). `descendants(tag)`: every tag derived from `tag` by later operations (Modified or Generated, transitively); `parents(tag)`: direct sources.
`save(shape)` → `Uint8Array` (native binary file: exact geometry, pcurves, tolerances and lineage tags, with a checksum; the same shape always gives the same bytes); `load(bytes)` → root shape (tags kept in a fresh kernel, shifted past existing tags otherwise; damaged files raise `Parse`).
`rollback(mark)` undoes; `redo()` puts back what the latest rollback removed, while nothing else has changed (a new operation clears the redo list).
`exportStl(shape, {deflection = 0.01, angle = 0.3, ascii = false})` → binary `Uint8Array` or ASCII string.

`importStl(data, {merge = true, tolerance})` → a solid when the mesh is closed, else a shell. `data` is binary or ASCII STL (`Uint8Array`, `ArrayBuffer` or string). Identical vertices are welded and degenerate triangles dropped. With `merge`, neighbouring triangles within `tolerance` (default 1e-6 of the model's size) of one plane become one planar face; `merge: false` keeps a face per triangle. Throws `Parse` for a file that is not STL.

## Names, colours, assemblies, glTF / OBJ, variable fillets (milestone 8)
`setName(s, name)`, `name(s)` → string or `null`; `setColor(s, [r, g, b, a = 1])` (components in 0..1, else `InvalidArg`; `null` takes the colour off), `color(s)` → `[r, g, b, a]` or `null`. Attributes belong to a shape (any kind; a face's own colour overrides its solid's), are undone/redone with the kernel state, kept by transforms, native files and STEP.
STEP import names every assembly node and part after its PRODUCT (an assembly is a nested compound placed as in the file) and reads surface colours of solids and faces (STYLED_ITEM, OVER_RIDING_STYLED_ITEM; RGB and pre-defined colours, and their transparency as alpha). `exportStep` writes a compound that has a name, or named / compound children, as an assembly (one product per node, NEXT_ASSEMBLY_USAGE_OCCURRENCE with placements); a single shape is one product named after it. AP214 also writes colours and transparency (presentation styles); AP203 has no colours.
`exportGltf(s, {deflection = 0.01, angle = 0.3})` → `Uint8Array` (glTF 2.0 binary: one mesh, one primitive and PBR material per face colour, node named after the root). `exportObj(s, {deflection, angle, mtl = false})` → OBJ text with normals and a group per colour (`mtllib nano.mtl`), or with `mtl: true` that MTL file.
`filletVariable(solid, edge, r0, r1, {law = 'linear'})`: fillet of one straight convex edge between two planar faces with radius r0 at the edge's start and r1 at its end; `law: 'occt'` gives the radius evolution of OCCT's `BRepFilletAPI_MakeFillet::Add(r1, r2, E)`. The blend surface is exact (every plane normal to the edge cuts it in a circle of radius r(s)). Other edges or faces raise `Unsupported`.

## Sketch tools (milestone 10)
`offset2d(s, d, {join = 'arc', normal})`: a planar wire or face offset by d in its own plane, outward for positive d (a face grows, its holes shrink). `join`: `'arc'` rounds the corners where the outline separates (radius |d|), `'intersection'` extends the edges to meet. Lines and circles are offset exactly, other curves by a fitted B-spline. Features narrower than 2|d| vanish; a region that falls apart gives a compound (of wires, or of faces). An open wire gives the closed outline at distance |d| around it, with round ends; `normal` sets its plane when its points are collinear. Nothing left (shrunk past its size) raises `Degenerate`. As OCCT `BRepOffsetAPI_MakeOffset`.
`fillet2d(s, vertices, r)`: the corners of a planar wire or face at `vertices` rounded with radius r (lines, arcs and other planar curves; the arc is tangent to both edges). `chamfer2d(s, vertices, d1, d2 = d1)`: corners bevelled, d1 measured back along the incoming edge and d2 along the outgoing one. A radius or length that does not fit on the edges raises `InvalidArg`. As OCCT `BRepFilletAPI_MakeFillet2d`.
