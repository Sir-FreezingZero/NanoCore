# Nano Kernel design (milestone 1)

## 1. Build and toolchain

- Rust (stable 1.97 compiler, `RUSTC_BOOTSTRAP=1` for `-Zbuild-std` and `core_float_math`), `no_std` + `alloc` on wasm32, `std` only in native tests.
- The wasm32 standard library could not be downloaded (static.rust-lang.org is blocked by the network policy), so `core`/`alloc` are built from the matching 1.97.0 sources fetched from GitHub (`-Zbuild-std=core,alloc`). This also enables `panic = "immediate-abort"`, which removes all panic strings.
- Shipped profile `wasm`: `opt-level=z`, LTO, 1 codegen unit, immediate-abort. Then `wasm-opt -Oz --converge`, names/producers stripped. JS glue minified with terser.
- No crate dependencies. No threads, no SIMD.

## 2. Data model

**Geometry** (`src/geom.rs`): one rational B-spline representation (`Nurbs` header + packed `f64` pool) for curves, pcurves and surfaces, plus exact analytic fast paths:

| Kind | Variants |
|---|---|
| 3D curve | Line, Conic (circle when a = b, ellipse), Nurbs (Bezier = clamped NURBS) |
| 2D curve (pcurve) | Line, Conic (with sense), Nurbs |
| Surface | Plane, Cylinder, Cone, Sphere, Torus, Nurbs, Extrusion (curve + dir), Revolution (curve + axis), Offset (surface + d) |

Other conics in imported files (parabola, hyperbola) are exactly representable as rational quadratic NURBS and will be converted on import. Parameterisations follow OCCT so values compare directly (listed at the top of `geom.rs`). Uniform weights are dropped so polynomial splines take the non-rational path. Validation on insertion: finite values, positive weights, knot count `n+p+1`, non-decreasing knots, end multiplicity ≤ p+1, interior multiplicity ≤ p, non-empty domain, degree 1..25 (OCCT's maximum).

**Topology** (`src/topo.rs`): Compound > Solid > Shell > Face > Wire > Edge > Vertex, in append-only arenas.
- References are `S(u32)`: kind (3 bits) | reversed (1 bit) | index (28 bits). Orientation lives in the reference (as in OCCT), so one face can be used forward in one shell and reversed in another.
- Child lists are ranges in a single packed `refs: Vec<S>`.
- Edge: 3D curve (or NONE = degenerate edge at a pole), parameter range, two vertex indices, tolerance, tag. Closed edges have equal vertices.
- pcurves are stored per (edge, surface) in a small linked table (like OCCT's curve-on-surface representations); a seam edge carries two pcurves. Attaching a pcurve is the only permitted append to an existing entity, because it does not change the edge's 3D meaning.
- A face's first wire is its outer boundary. Faces with no wires use the natural bounds of a closed surface (sphere, torus).

**Immutability and sharing.** Entities never change after creation. An operation returns new entities and reuses every unchanged one, which gives structural sharing between rebuilds and guarantees inputs are never mutated. `mark()`/`rollback()` restore the store to an earlier state (kernel-level undo). Compaction (garbage collection of unreachable entities) is planned for milestone 7; tags survive compaction because they are separate from indices.

## 3. Tolerance model

Three layers (`src/tol.rs`):

1. **Global**: `lin` 1e-7 (linear confusion), `ang` 1e-12 rad, `par` 1e-9 (parametric), `approx` 1e-6 (fitting). Same values as OCCT `Precision`, so results compare directly. Settable at run time; must satisfy `par ≤ lin ≤ approx`, all finite and positive.
2. **Per entity**: vertices, edges and faces store their own tolerance (0 = global). Effective tolerance = max(stored, global lin). Two points coincide when their distance ≤ the sum of the effective tolerances. Validity rule (as in OCCT): tol(vertex) ≥ tol(edge) ≥ tol(face) for incident entities; `check` reports violations. Healing and imported geometry raise entity tolerances locally instead of loosening the global value.
3. **Per operation ("fuzzy")**: an operation may carry a fuzzy value; it widens `lin` (and scales `ang`, `par`) for that operation only, and is stored with the operation's parameters so a rebuild reproduces the result.

## 4. Errors

`Error { code, entity, info }` with stable numeric codes (`src/err.rs`): InvalidArg, InvalidHandle, WrongKind, Degenerate, NotClosed, NotManifold, SelfIntersect, NoIntersection, Tolerance, OutOfMemory, Unsupported, NotConverged, Parse, Topology, Geometry, Orientation, Internal, Limit. `entity` names the offending shape or geometry; `info` is one number (gap size, argument index, offset). Messages live in the JS glue to keep strings out of the wasm. Every operation returns a valid result or an error; there is no partial output.

## 5. Lineage and history

Every vertex, edge and face has a `tag` (u32, unique, never reused). Each operation stores an `OpRec` (kind, serialized parameters, inputs, output, history range) and `HRec` records: Modified(from, to), Generated(from, to), Deleted(from), following OCCT's BRepTools_History semantics. Unchanged entities are shared, so they keep their tag and need no record. Queries: `modified`, `generated`, `deleted`, `parents`, `descendants`. Splits are several Modified records with one `from`; merges several with one `to`.

## 6. Determinism

- All transcendental math is implemented in `src/math.rs` (Cody–Waite reduction + Taylor polynomials with exact factorial coefficients), not taken from a platform libm, so results are bit-identical across hosts and browsers. Accuracy vs. host libm is measured in tests (≤ 2e-15 abs/rel, pow ≤ 2e-14).
- Containers are Vec-based, traversal order is creation order; no hash maps with random state.
- `Store::hash()` (FNV-1a over the full state) is used by tests to show identical inputs give identical state.

## 7. Memory

- Custom wasm allocator (`src/rt.rs`): size classes 16 B–64 KiB with free lists, best-fit list for large blocks, no headers (Rust supplies the layout on free). Tracks used and peak bytes. Hard cap (default 256 MB, settable); growth beyond it fails.
- Operations check `used()` against the cap at their boundaries and return `OutOfMemory` before the allocator's hard stop.
- Recursion is bounded (topology walk depth ≤ 64 checked by `check`; algorithms will use explicit stacks with limits and return `Limit`).
- Lazy evaluation: tessellation and derived data are computed only on request and not stored in the B-rep.

## 8. Resource targets (stated in milestone 1)

Low-end device class **LE-1**: 4× Cortex-A53 at ~1.4 GHz, 2 GB RAM, Chrome on Android 8 (2017 budget phone). Measurement method: Node (V8) on the development host, then multiplied by an assumed slowdown factor of **8** for LE-1. The factor is an assumption, not a measurement; it will be replaced by a measured ratio if a real low-end device is available.

| Operation | LE-1 target | Host threshold (÷8) |
|---|---|---|
| Primitive (box, cylinder, sphere...) | ≤ 1 ms | ≤ 0.125 ms |
| Extrude / revolve a 32-edge profile | ≤ 5 ms | ≤ 0.6 ms |
| Boolean of two 200-face solids | ≤ 150 ms | ≤ 19 ms |
| Constant fillet on 12 edges | ≤ 250 ms | ≤ 31 ms |
| Tessellate a 1000-face model (default deflection) | ≤ 200 ms | ≤ 25 ms |
| Mass properties, 1000 faces | ≤ 100 ms | ≤ 12 ms |
| STEP import, 1 MB file | ≤ 1.5 s | ≤ 190 ms |
| STEP export, 1000 faces | ≤ 500 ms | ≤ 62 ms |
| Rebuild of a 10-feature model | ≤ 300 ms | ≤ 37 ms |
| Peak heap, 100-feature model | ≤ 16 MB | ≤ 16 MB |

## 9. Size budgets

`tools/budget.json` (sum 900,000 = target; hard limit 1,000,000): js_glue 25k, runtime 25k, math 8k, core_types 3k, topo 30k, lineage 20k, api 45k, geom 95k, build 60k, isect 140k, bool 100k, blend 70k, offset 50k, heal 45k, mesh 35k, query 30k, step 90k, io 20k, reserve 9k.

`tools/size.py` measures the shipped files and estimates per-module bytes from DWARF line tables of an otherwise identical build (inlined code counts toward the module it came from; generic `core`/`alloc` code inlined anywhere counts as runtime).

## 10. Interpretation decisions

- **"Self-contained"**: the package is `nano.wasm` + `nano.js`. The glue accepts the wasm as bytes, a `Response` or a compiled module, so an app can ship both files together; nothing outside the package is ever loaded. Embedding the wasm as base64 inside the JS would add ~33% to the counted size and is not done.
- **Test data licenses** (test-only, never shipped): FreeCAD samples (LGPL-2.1), OCCT samples (LGPL-2.1 with exception), pythonocc-demos models (no license declared: local testing only, check before redistributing), trimesh models (MIT), CadQuery test data (Apache-2.0). See `tests/models/SOURCES.md`.
- **Conceptual sources**: OCCT (LGPL-2.1, data model ideas, Precision values, history semantics) and Truck (Apache-2.0/MIT, modular Rust B-rep layout). No code copied from either.
