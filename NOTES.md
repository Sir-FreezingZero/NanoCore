# Nano Kernel: Notes

## Status after milestone 2 (2026-12-05)

**Milestone 2 complete**: geometry evaluation, primitives, extrude, revolve, tessellation, mass properties, bounding boxes, plus geometric validity checks, orientation fixing and a browser demo.

| Measure | Value |
|---|---|
| Checklist Done | 38 / 91 (41.8%), 8 Partial (was 8 Done) |
| Package | 114,558 B (nano.wasm 107,661 + nano.js 6,897); limit headroom 885,442; gzip 49,348 |
| Tests | 34 native (12 unit + 10 M1 + 8 M2 build + 3 M2 mesh + 1 helper) + 35 JS end-to-end checks: all pass (reports/test-m2.txt) |
| vs OCCT | box, cylinder, cone, sphere, torus, 24-edge star prism: topology counts, volume, area, centre, full inertia, bbox within 1e-9 relative (worst 1.0e-12) |
| Tessellation | watertight on every test shape (welded ids), every triangle centroid within the requested deflection of the exact surface |
| Benchmarks (host, wasm in Node) | primitive 0.047 ms, extrude 32 edges 0.34 ms, revolve 32 edges 0.40 ms, mass props 1000 faces 3.4 ms, tessellate 1000 faces 12.5 ms, bbox 1000 faces 1.2 ms: all 6 stated targets met. Extra case (10 tori, ~30k triangles) 26.8 ms vs 25 |
| Memory | 1000-face tessellation peak 3.1 MB; 100k-triangle sphere mesh 12.2 MB peak |

### Milestone 2 decisions and findings
- **One sweep path builds every primitive**: box/cylinder by extrusion, cone/sphere/torus by revolution. Sweeps recognise exact surfaces (plane, cylinder, cone, sphere, torus) and fall back to surfaces of extrusion/revolution. Topology matches OCCT counts exactly (sphere 2/3/1 with degenerate pole edges, torus 1/2/1).
- **Face convention**: loops are counter-clockwise in (u,v) with material on the left; orientation in a shell is fixed by propagation across shared edges, outward by volume sign (coarse 4-point rule: the sign only).
- **Mass properties**: Green's theorem on pcurves + Gauss (8-point, 4-point on planes where integrands are low-degree polynomials). Matches OCCT to ~1e-12.
- **OCCT pads numerically found bbox extremes by 1e-7** (torus); our boxes are exact. Comparisons allow that padding.
- **Tessellation**: edges sampled once (watertight); grid steps from normal curvature with factor 0.7 * sqrt(4 d / k) so grid triangles and boundary-bridging triangles stay within deflection; CDT by Lawson insertion + flip recovery + crossing parity. Faces built through the API on planes get pcurves automatically.
- **Size work this milestone**: replaced every generic sort (one instantiation per element type, ~2-5 KB each) with one u64 heapsort on packed keys, and store-sized bitsets with a local hash map (also a scaling bug: explore() was O(store size)). 118.8 KB -> 107.7 KB wasm.
- **Size attribution changed**: per-function (twiggy on the names build) with an export map, replacing DWARF line attribution, which counted inlined iterator code as "runtime". Current: build 34.0 KB (57% of budget), geom 17.1, mesh 16.3, topo 12.5, runtime 8.5, query 8.2.
- **Watch**: `build` is at 57% of its 60 KB budget before sweeps/lofts/patterns/transforms (M5-M6). Plan: factor the cap-copy and pcurve code shared by extrude and revolve when sweeps arrive; rebalance from api (8.8% used) if needed.
- Demo: demo/index.html (not shipped), verified in headless Chrome with tools/demo_check.mjs (screenshots in reports/demo-*.png).

### Next steps (milestone 3: STEP export and import)
1. STEP Part 21 tokenizer/parser (streaming, low memory), entity table driven by a data table of AP203/AP214 entity types.
2. Import: geometry (cartesian points, directions, axis placements, lines, circles, ellipses, B-spline curves/surfaces with knots, rational variants, conics -> NURBS, surfaces of revolution/extrusion, offset surfaces, trimmed curves), topology (vertex_point, edge_curve, oriented_edge, edge_loop, face_bound/face_outer_bound, advanced_face, closed_shell, manifold_solid_brep, brep_with_voids, shell_based_surface_model), units (mm/m/inch, radians/degrees), assemblies flattened with placements (names/colors later, M8).
3. pcurve computation for imported faces on non-planar surfaces (analytic inversion for cylinder/cone/sphere/torus; projection + approximation for NURBS), periodic seam handling, and face orientation from STEP's same_sense flags to our CCW convention.
4. Export: AP214 writer from the data model; round-trip tests; validation of exported files by OCCT (independent reader).
5. Run all 39 models: import, check, compare volume/area/inertia/bbox/counts with reference.json.

## Status after milestone 1 (2026-12-05)

**Milestone 1 complete**: data model, tolerance model, per-module size budgets, test harness, parity matrix.

| Measure | Value |
|---|---|
| Checklist Done | 8 / 91 (8.8%), 21 Partial |
| Package | 31,364 B (nano.wasm 26,878 + nano.js 4,486); limit headroom 968,636; gzip 13,512 |
| Tests | 16 native (6 unit + 10 integration) + 18 JS end-to-end checks on the shipped package: all pass (reports/test-m1.txt) |
| Model test set | 39 models (20 hand-built + 19 external STEP from CATIA V5, Inventor, AutoCAD, SolidWorks-style, Euclid, Onshape-style, OCCT), OCCT reference values in tests/models/reference.json |
| Memory | 200 hand-built cubes: 987,648 B in use, 1,045,120 B peak (no modelling ops yet) |
| Math accuracy vs host libm | sin/cos 1.1e-16 abs, atan 6.2e-16 rel, atan2 6.4e-16, exp 2.2e-16, ln 2.2e-16, asin 5.6e-16, acos 8.9e-16, pow 1.8e-15 |

Size report: reports/size-m1.txt (command `tools/size.py m1`). Biggest contributors (twiggy): `nk_geom` table dispatcher, `nk_check`, `nk_hash`; by module: generic core/alloc code (runtime 12.6 KB), topo 5.2 KB, geom 4.1 KB, api 3.5 KB. Shrink pass done this milestone: unified NURBS construction on flat arrays (29,668 → 26,878 B wasm).

## Environment facts

- static.rust-lang.org is blocked, so `rustup target add wasm32-unknown-unknown` fails. Workaround: Rust 1.97.0 `library/` sources fetched from GitHub into the toolchain's `rustlib/src`, then `-Zbuild-std=core,alloc` with `RUSTC_BOOTSTRAP=1`. Reinstall step if the environment is reset:
  `git clone --depth 1 --branch 1.97.0 --filter=blob:none --sparse https://github.com/rust-lang/rust.git && git sparse-checkout set library && cp -r library $(rustc --print sysroot)/lib/rustlib/src/rust/`
- Available: wasm-opt 132 (npm binaryen), twiggy 0.8, terser 5 (tools/node_modules), llvm-dwarfdump 18, Node 22, OCCT via `pip install cadquery-ocp` (8.0.1; OCP 8 renamed collections, e.g. `OCP.OCP.collections.Array1_gp_Pnt`, `TopoDS.Edge`).
- nist.gov is blocked (no NIST PMI test models). GitHub is reachable.

## Decisions

- Package = nano.wasm + nano.js; the wasm is passed to `init()` as bytes/Response/Module. Not base64-embedded (would cost ~33% of wasm size). See docs/DESIGN.md §10.
- Own deterministic transcendental math instead of libm (determinism across browsers).
- Immutable append-only entities + oriented references: non-destructive ops and structural sharing come for free; GC/compaction deferred to M7.
- Error messages live in JS; wasm carries only codes.
- Euler–Poincaré excludes degenerate edges (sphere poles), which makes sphere/cylinder/torus seam topologies come out right (genus 0/0/1).
- Size attribution uses DWARF line tables (handles inlining). Generic core/alloc code is counted as runtime.

## Honest assessment of the overall targets

Milestone 1 is small and was always going to fit. The hard parts are ahead and should be judged by measurement, not by plan:
- **Capability count**: 87 of 91 rows must be Done. The checklist is reachable in principle because most items reduce to a few shared engines (evaluation, intersection, face rebuilding, sewing).
- **Robustness parity on real models** (thin walls, tangent and coincident faces, small radii, dirty imported STEP such as RC_Buggy, which OCCT itself reports as invalid) is the real risk. OCCT reached its robustness over decades; matching it within tolerance on 30+ diverse models is the target most likely to need several iterations of M4/M5.
- **Size**: budgets total 900 KB; intersection (140 KB) and Booleans (100 KB) are the largest and least certain lines.

## Next steps (milestone 2: geometry core, primitives, extrude, revolve, tessellation, mass properties, bounding boxes)

1. `geom` evaluation: point/derivatives for every curve and surface type (one de Boor / rational path for NURBS + analytic fast paths), point inversion and projection.
2. Primitives as B-rep with OCCT-compatible topology (box 6/12/8, cylinder 3/3/2 with seam, sphere 1 face with 2 degenerate edges, torus, cone), with pcurves.
3. Extrude (prism) and revolve of wires/faces, with lineage (Generated from profile edges/vertices).
4. Tessellation with deflection + angle controls, watertight across shared edges.
5. Mass properties by Gauss integration over trimmed faces (divergence theorem) and bounding boxes; compare to OCCT references for the synthetic primitives.
6. Geometric validity checks (vertex-on-curve, pcurve consistency) to move "validity checking" toward Done.
7. Browser demo page (dist/demo.html, not shipped) once there is geometry to tessellate.
