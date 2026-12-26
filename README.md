# Nano Kernel

A B-rep (boundary representation) CAD kernel written from scratch in Rust and compiled to
WebAssembly. The whole package, `nano.wasm` plus a small JavaScript module with TypeScript
declarations, is **800 KB** (419 KB gzipped). It runs in any browser or in Node, with no
dependencies, and does the modelling work a CAD app needs: solids, Booleans, fillets and
chamfers, shells, offsets, drafts, lofts, sweeps, sketch offsets and corner rounding, exact
mass properties, distance and ray queries, history, meshing for display, and STEP, STL,
glTF, OBJ and native files.

How it compares with Open CASCADE, the open-source kernel most CAD tools build on, is in
[COMPARISON.md](COMPARISON.md).

---

## Contents

1. [Using it](#1-using-it)
2. [What it can do](#2-what-it-can-do)
3. [How it works](#3-how-it-works)
4. [How it is checked](#4-how-it-is-checked)
5. [Building and testing](#5-building-and-testing)
6. [Repository layout](#6-repository-layout)
7. [Limits and known issues](#7-limits-and-known-issues)

---

## 1. Using it

Copy `dist/` into your app (or install it as the npm package it contains), then:

```js
import { init, NanoError } from './nano.js';

const k = await init(fetch('nano.wasm'));        // bytes, a Response, or a compiled module

// a 60 x 40 x 10 plate with a round-cornered pocket and a hole
const plate  = k.box(60, 40, 10);
const sketch = k.planarFace([k.polygon([[0,0,0],[30,0,0],[30,20,0],[0,20,0]], true)]);
const outline = k.fillet2d(sketch, k.explore(sketch, 'vertex'), 4);   // round its corners
const pocket = k.extrude(k.translate(outline, [15, 10, 5]), [0, 0, 6]);
const hole   = k.cylinder(4, 20, { origin: [50, 20, -5] });
let part = k.cut(plate, [pocket, hole]);

const props = k.massProperties(part);            // exact volume, area, centre, inertia
const mesh  = k.tessellate(part, { deflection: 0.05, angle: 0.3 });  // for three.js etc.
const step  = k.exportStep(part);                // STEP AP214 text
```

- Every shape is a number (a handle). Operations never change their inputs: they return new
  shapes and share every unchanged piece, so keeping old versions for undo costs little.
- A failure throws `NanoError { code, codeName, entity, info }`. There is never a half-built
  result: an operation succeeds completely or changes nothing.
- `k.mark()` / `k.rollback(mark)` / `k.redo()` give kernel-level undo and redo.
- The kernel is single-threaded. In a browser, run it in a Web Worker so long operations
  don't freeze the page.

Walk-through: [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md). Every call:
[docs/API.md](docs/API.md) and `dist/nano.d.ts`.

## 2. What it can do

| Area | Operations |
|---|---|
| Solids | box, cylinder, cone, sphere, torus; extrude, revolve; loft (ruled or smooth, sections of different edge counts); sweep (Frenet, fixed, or following a guide curve; round corners) |
| Booleans | fuse, cut, common (one or many tools, optional fuzzy tolerance); section; split; general fuse; point classification |
| Blends | constant fillets (rolling ball, including free-form surfaces); variable fillets; chamfers by two distances or distance and angle |
| Offsets | shell (hollow, open at chosen faces); offset solid (arc or sharp joins); thicken a face or shell; draft |
| Sketches | `offset2d` (planar wire or face offset in its plane, arc or sharp joins); `fillet2d`, `chamfer2d` (sketch corners) |
| Building | vertices, edges, wires, faces, shells, solids, compounds from exact geometry (lines, circles, ellipses, NURBS curves and surfaces, planes, cylinders, cones, spheres, tori, extrusion, revolution and offset surfaces) |
| Fitting | interpolate or approximate curves and surfaces through points |
| Transforms | translate, rotate, scale, mirror, linear and circular patterns; merge faces on one surface (`unify`) |
| Healing | sewing faces into shells and solids; fixing wires (reordering, closing gaps); repair of damaged imports (`repair`); filling an opening with a face (`fill`: the plane, cylinder, sphere, cone or torus it lies on, else a smooth face tangent to its neighbours) |
| Defeaturing | `removeFaces`: delete faces (a hole, pocket, boss, fillet, chamfer) and heal the gap by extending the faces around it (in progress: see NOTES) |
| Queries | mass properties, bounding box, distance between shapes, closest point, ray hits (for picking), validity check, topology exploration, ancestors |
| History | every vertex, edge and face carries a permanent tag; each operation records what was modified, generated or deleted |
| Files | STEP AP214/AP203 import and export (with names, colours and assemblies); STL import (a solid, coplanar triangles merged into faces); STL, glTF and OBJ export; native save/load (exact and byte-for-byte repeatable) |
| Display | tessellation with per-face triangle ranges, normals and edge polylines |
| Ray casting | `ray` (one ray), `rayCaster` (many parallel rays against a shape, set up once: picking in a parallel view, projection, visibility); face queries `faceDomain`, `inFace`, `faceParam` |
| Drawings (add-on) | `nanodraw.js`, a separate optional file beside the core: hidden-line views (`NanoDraw.hiddenLines`), built on the core's public queries |

## 3. How it works

### Geometry and topology

Geometry (`src/geom.rs`) has one rational B-spline representation for every free-form
curve and surface, plus exact analytic types: lines, circles, ellipses, planes, cylinders,
cones, spheres, tori, extrusion and revolution surfaces, and offset surfaces. Analytic
types keep results exact (a cylinder offset is a cylinder, a plane–cylinder section is an
exact line or ellipse), and they make the common cases fast.

Topology (`src/topo.rs`) follows the usual B-rep hierarchy: compound, solid, shell, face,
wire, edge, vertex. Shapes live in append-only arrays and are referred to by a 32-bit
handle that also carries the orientation, so one face can be used forward in one shell and
reversed in another. Entities never change once created, so:

- operations reuse every unchanged entity (structural sharing);
- inputs are never modified;
- undo is a cut-back of the arrays (`mark` / `rollback`).

Each edge stores its 2D curves on the faces it bounds (pcurves), as in OCCT, and every
vertex, edge and face has its own tolerance, alongside the global ones (the same values as
OCCT's `Precision`).

### Booleans (`src/boolean/`, `src/isect.rs`)

1. Intersect every pair of faces whose boxes overlap. Analytic pairs (plane–plane,
   plane–cylinder, cylinder–cylinder and so on) have exact solutions. Other pairs are
   traced: seed points found on a grid are marched along the intersection, and the traced
   points are fitted with a B-spline refined until it lies on both surfaces to 1e-9 of the
   model size.
2. Split the section curves where they cross each other and the faces' edges.
3. Rebuild each face's loops from its old edges and the new section edges.
4. Classify every new face as inside or outside the other solid.
5. Keep the faces the operation asks for (fuse: outside both, and so on) and sew them into
   shells and solids, merging coincident edges and vertices.

### Fillets and chamfers (`src/blend/`, `src/rollball/`)

The blend surface for each edge chain is built first. A fillet between planes and analytic
surfaces is exact: a cylinder, cone, torus or sphere. Between free-form surfaces it is a
rolling-ball surface: a ball of the given radius is rolled along the edge, its contact
points are solved to an angle tolerance of 1e-6, and the surface is a quintic fit through
the traced cross-sections. Most blends are then joined to the part in place: each face
next to a blend gets its loops again, with the blended edge replaced by the blend's
contact curve and the edges at changed corners cut back; the corners are built directly
(the end on a face, a mitre where two blends meet, a ball or triangle where three do).
Selections this does not cover (blends crossing other edges, some mixed corners) fall
back to a tool solid over each edge combined with the part by the Boolean engine; both
ways give the same result.

### Shells and offsets (`src/offset.rs`)

Every face is moved along its normal by the thickness: analytic surfaces exactly (a cylinder
of radius r becomes one of radius r ± d), free-form ones as offset surfaces. New edges are
the intersections of neighbouring offset faces, and vertices are solved where three faces
meet. Where faces separate, arc joins add a rolling-ball surface of radius |d|. A shell is
then put together directly: the solid's faces, the moved faces turned inside out, and a
rim face at each opening (the opening less its moved image). Where that does not apply
(an opening meeting its neighbours at concave or tangent edges) the inner body is cut out
with a Boolean; if the direct method fails on a complex part, a fallback builds the cavity
from slabs over every wall face, tubes along concave edges and balls at their corners.

### Sketch tools (`src/sketch.rs`)

`offset2d` offsets each piece of a planar outline: lines and circles exactly, other curves
by a fitted B-spline. At each corner it adds an arc (or extends both pieces to their
crossing, for sharp joins) where a gap opens, and trims both pieces where they overlap.
Then it splits the whole contour wherever it crosses itself. It keeps only the pieces that
lie at least |d| from the original, on the offset side, and chains them into loops. That
is why narrow features vanish and regions split into separate faces without special cases.
`fillet2d` puts the arc centre where the two edges, offset by r into the corner, cross.

### Meshing (`src/mesh/`)

Every edge is sampled once, to the requested deflection and angle, so neighbouring faces
share identical points and meet without cracks. Each face is then triangulated in its own
parameter space: interior points come from a grid whose spacing follows the surface's
curvature, and a constrained Delaunay triangulation connects them to the edge samples. It
measures in steps of that grid, so triangles run along a cylinder or cone from end to end and
no points are needed inside. Edge samples closer than the edge's own tolerance are left out.

### Parallel rays (`src/cast.rs`)

`rayCaster(shape, dir)` sets up once for many rays along one direction: a coarse mesh
of the faces seen along the rays, with each corner's surface parameters, bucketed on a
grid. Each ray is then solved exactly by damped Newton on (u, v, t), seeded from the
triangles near it; a ray that only passes a surface ends at its closest approach,
farther than the tolerance, which shows there is no crossing there. Near-tangent hits
are touches when the ray stays on one side of the surface. The caster also answers
`inFace` from its set-up, fast when asked many times.

### Drawings: the `nanodraw.js` add-on

Engineering drawings are not part of the core. `dist/nanodraw.js` (7.7 KB, 3.5 KB
gzipped) is an optional plain script loaded beside the core like three.js (`<script
src="nanodraw.js">` or `import './nanodraw.js'`); it defines
`NanoDraw.hiddenLines(kernel, shape, {dir, up, deflection})`. The lines are the edges
(seams left out) and the silhouettes of curved faces, traced where the normal is square
to the view and refined onto that contour; each is split where it passes behind the part
(the ray caster from each point towards the viewer), each switch placed by bisection.
It uses only the core's public functions. The earlier in-core version (faster, Rust) is
kept for reference in `archive/hlr/`.

### STEP (`src/step/`)

The reader parses the Part 21 text, then builds geometry and topology from the entities,
including assemblies, names and colours. It ends by checking every edge against its 2D
curves and raising tolerances only where the file's own geometry needs it. Voids and
disconnected pieces of a shell are oriented by how deep they are nested, not by the file's
flags. Loops that only retrace their own edges are dropped. Holes on a face that crosses the
seam of a closed surface are shifted into the outer loop. The writer
emits AP214 (or AP203) with one product per assembly node.

### Determinism, memory and size

- All transcendental math (sin, cos, sqrt, atan2, exp, log, pow) is implemented in
  `src/math.rs` instead of using the platform's library, so a given input gives
  bit-identical results on every machine and browser.
- A custom allocator tracks memory in use and its peak, and enforces a cap (default
  256 MB, settable with `setMemoryCap`). An operation that would exceed it fails cleanly
  with `OutOfMemory`.
- The kernel is `no_std` with no crate dependencies, built at `opt-level = "z"` with LTO
  and `wasm-opt` (`-Oz`, then once more after `--flatten --rereloop`); core and alloc
  are built with `optimize_for_size`; `tools/pool.mjs` then turns often-used constants into
  globals and struct copies into calls. Error messages live in the JavaScript glue, so the wasm contains no
  strings. `tools/size.py` tracks every module against a budget in `tools/budget.json`;
  the hard limit is 1,000,000 bytes, the target 900,000.

More detail: [docs/DESIGN.md](docs/DESIGN.md). Every engineering decision and every bug
found and fixed, with its cause: [NOTES.md](NOTES.md).

## 4. How it is checked

Nearly every result is checked against Open CASCADE 8.0.1 (through its Python bindings),
against closed-form answers, or both.

- **About 150 native tests and 10 JavaScript test files** on the shipped package. They
  cover every operation, error cases, determinism and memory.
- **Part batteries:** 127 realistic multi-step parts in 7 sets (everyday parts, blends,
  workflows, features, corners, free-form, realistic). Each part is built in both kernels
  and their volumes, areas and validity are compared (`tools/occt_fuzz.py`).
- **Random parts:** 2,340 generated parts in 13 seeds, compared with OCCT and with their own
  earlier results at 1e-9 after every change, so any unintended change shows up.
- **Independent checks** where OCCT fails: closed-form volumes, and Monte Carlo sampling of
  each shell's definition (`tools/mc_hollow.mjs`).
- **Files:** every battery part survives a STEP write and read (124 of 124); OCCT reads
  Nano's STEP files as valid solids; large real-world STEP files are imported and compared
  with OCCT's import.
- **Meshes:** every display mesh stays within twice the requested deflection of its faces.
- **Pictures:** `tools/compare_view.py` builds a part in both kernels and draws both from
  their B-rep (faces, edges from their own curves, vertices) for checking by eye.
- **Deployment:** `tools/deploy_check.sh` packs and installs the npm package, type-checks
  an app against it, runs a 400-edit session to confirm memory stays flat, and loads it in
  headless Chromium.

The verified feature list: [CAPABILITIES.md](CAPABILITIES.md).

## 5. Building and testing

Requirements:

- the Rust toolchain (1.97) with the `core`/`alloc` sources for `wasm32-unknown-unknown`;
  the build uses `-Zbuild-std`, enabled with `RUSTC_BOOTSTRAP=1`;
- binaryen's `wasm-opt`;
- Node 22;
- for the comparisons only, Python 3 with `cadquery-ocp` (OCCT's Python bindings).

| Command | What it does |
|---|---|
| `tools/build.sh` | Builds and writes the package to `dist/` (`nano.wasm`, `nano.js`, `nano.d.ts`, `package.json`, and `nano.names.wasm` for profiling) |
| `tools/real_models.py` | Real models of six public projects: read, cut, written, meshed, against recorded results (downloads them; not part of `test_all.sh`) |
| `tools/test_all.sh` | Runs everything: native and JS tests, OCCT comparisons, batteries, STEP round trips, mesh checks, demo views |
| `tools/deploy_check.sh` | Checks the npm package the way an app uses it |
| `tools/regress.sh` | Rebuilds every random and battery part with the current build and compares with recorded results (`tests/baselines/values.json`; only `--accept` changes them) |
| `node tools/fingerprint.mjs new.json old.json` | Compares two builds bit for bit (`WASM=` picks the build): for a change that should not change any result, such as a clean-up |
| `node tools/outputs.mjs old.wasm new.wasm` | The same for files, meshes, volumes, queries and sketches (samples in `tools/workload.mjs`) |
| `tools/share.mjs`, `tools/pool.mjs` | Build steps after wasm-opt that make the code smaller without changing it: repeated code as functions, repeated constants as globals |
| `node tools/blend_check.mjs` | Single fillets and chamfers on random CAD-like parts against OCCT's volumes, with the known differences listed |
| `python3 tools/size.py` | Reports package and per-module sizes against the budget |
| `RUSTC_BOOTSTRAP=1 cargo test --release` | Native tests only |
| `node tests/js/m10.test.mjs` | One JS test file against `dist/` |
| `node tools/bench/bench_nano.mjs out.json tools/*_defs.json` | Speed benchmark (Nano side) |
| `python3 tools/bench/bench_occt.py out.json tools/*_defs.json` | Speed benchmark (OCCT side) |
| `node tools/bench/extra_nano.mjs cold\|cross DIR ref.json\|big FILE` | Cold start, reading OCCT's STEP files, one large STEP file (Nano side; `extra_occt.py` is the OCCT side) |
| `python3 tools/bench/report.py DIR` | Comparison tables from one benchmark run's JSON |
| `POLY=1 node tools/bench/hlr_nano.mjs out.json DIR` | Hidden-line drawings (the `nanodraw.js` add-on) of every STEP file in DIR (`POLY=1 python3 tools/bench/hlr_occt.py out.json DIR/*.step` for OCCT; `hlr_raster.py nano.json occt.json` compares them) |
| `python3 tools/compare_view.py tools/blends_defs.json b16_rib_fillets out.png` | Side-by-side B-rep picture of one part in both kernels |

## 6. Repository layout

| Path | Contents |
|---|---|
| `src/` | The kernel, about 32,000 lines of Rust. Largest modules: STEP reader, Booleans, blends, intersections, offsets, meshing, the wasm API |
| `js/` | The JavaScript glue and TypeScript declarations |
| `dist/` | The built package, ready to ship |
| `tests/` | Native tests (`m1`–`m10`), JavaScript tests (`tests/js`), test parts (`tests/parts`), STEP models (`tests/models`, with their licences) |
| `tools/` | Build, size, benchmark, OCCT comparison, fuzzing, viewing and deployment scripts; the part batteries (`*_defs.json`) |
| `demo/` | A browser demo app |
| `docs/` | Getting started, API reference, design |
| `reports/` | Latest test and size reports, demo pictures |
| `CAPABILITIES.md` | Feature checklist with how each item was verified |
| `NOTES.md` | Engineering notes: decisions, bugs found and their causes, known limits |
| `COMPARISON.md` | Nano Kernel against Open CASCADE |

## 7. Limits and known issues

- **Speed outliers:** every modelling operation is faster than OCCT at the median, but
  a few parts are not: two shells still go through Booleans (a plain pipe tee, a shell
  opened where its top meets rounded edges). Mass properties on parts with long fitted
  curves or offset fillets are exact but slower than OCCT's default integration (a
  shelled filleted tee 191 ms against 15 ms). One large imported STEP file is a
  little slower in WebAssembly (a 4,121-face robot arm 4.1 s against OCCT's 3.8 s; 1.5 s
  native), as are exact mass properties of its solids. See COMPARISON.md.
- **Missing features:** IGES files, text;
  defeaturing heals 637 of the 1,117 single curved faces of the
  test parts against OCCT's 556. Damaged imports: 2,108 of 2,128 test files give the part
  back, OCCT 1,660.
- **Failures shared with OCCT:** an equal-diameter pipe cross shelled 1 mm fails in both
  kernels. Nano reports the cross's failure after
  about 4.8 s in WebAssembly.
- **Corner conventions:** where three blended edges meet at a corner, Nano may roll the
  fillets into one smooth elbow where OCCT inserts a corner patch. Both are valid, and
  volumes differ by about 1e-5.
- **Large messy STEP files:** on a 4,121-face robot arm and a 10,504-face suspension, the
  volume differs from OCCT's import by 1.9% and 0.9%; both kernels flag the suspension as
  invalid.
- Among the 2,340 random parts, a small number that OCCT builds fail in Nano: mostly
  fillets on tori (left at low priority), plus a few sphere shells and blend cases.

## Licence and sources

Written from scratch; no code is copied from OCCT or other kernels. OCCT (LGPL-2.1) was used
for ideas, its precision values and history semantics, and as the reference in tests. Test
models come from FreeCAD, OCCT, pythonocc-demos, trimesh and CadQuery; their licences are
in `tests/models/SOURCES.md`.

What is left to do: [ROADMAP.md](ROADMAP.md).
