# Nano Kernel: Notes

## Milestone 5 in progress (2026-12-05, work-in-progress commit)

Done and tested (native tests; not yet exposed in the wasm/JS API, size report not yet rerun):
- **Transforms** (src/xform.rs): translate, rotate, uniform scale, mirror as exact similarity transforms of every curve/surface type with diagonal parameter maps for pcurves; reflections reverse wires or flip faces so solids stay outward. tests/m5_xform.rs: 8 shapes (primitives, Boolean results, imported B-spline model) x 6 transforms, all valid, volume/area/centre exact to 1e-9; non-similarity refused.
- **Fillet (constant radius) and chamfer (two distances; distance + angle)** (src/blend.rs): per-edge 2D section problem (lines/circles across straight edges or in the meridian of circular edges), exact tool solids (extruded or revolved), spherical / tetrahedral corner tools at fully treated convex trihedral corners, applied by one multi-tool Boolean. tests/m5_blend.rs: OCCT fillet_box (r 3), small_fillet (r 0.05), chamfer_box (d 2) match OCCT topology exactly (26/56/24, 26/48/24) and volume/area to 3e-14; single edge, chamfers 2x3 and 2@30deg, mitre of two edges, cylinder rim (torus / cone), concave L-block fillet and chamfer, hole rim after a cut: all exact vs analytic (<= 1e-11).
- **Validity checking** (src/valid.rs): added wire self-intersection / intersecting wires in (u,v) (tolerance aware), small edges, inside-out solids; report and JS check() extended.
- **Boolean fixes found by fillets**: n-ary selection rules (tool faces inside other tools), exact lift of merged pcurves (closed curves, seam pairs), degenerate edges on merged pole vertices, branches cut at every vertex on them, tangent roots polished (Newton on h'), tangent/edge-on-surface vertices merged within 10x tolerance.
- **STEP reader**: the fitted seam of an unaligned periodic band is now the shortest one crossing neither loop. This fixes the known 11752 issue (our new self-intersection check flagged it, as OCCT did on export): the import test set is again 35 strict / 37 within tolerance, all valid.
- A `debug` cargo feature keeps diagnostics of failed operations (tests only; not in the release build).

Remaining for milestone 5:
1. Healing: sewing of loose faces (vertex/edge merging within tolerance, pcurve recomputation, shells -> solid) and gap fixing of wires (merge or bridge gaps); tests.
2. wasm API + JS: fillet, chamfer, chamferAngle, translate/rotate/scale/mirror, sew, fixWire; docs/API.md; JS test m5; demo scenes with screenshots.
3. Run test_all m5, size report, OCCT validation of exported fillet/chamfer results, update matrix (Fillet, 2 chamfers, 4 transforms, validity, sewing, gap fixing -> expected 66/91), commit milestone 5.
4. Limitations to record: fillets/chamfers need planar or cylindrical faces parallel to straight edges, or coaxial surfaces of revolution at circular edges; corners need three convex planar faces with all edges treated (else mitre or Unsupported error); concave edges cannot meet other treated edges.

## Status after milestone 4 (2026-12-05)

**Milestone 4 complete**: one intersection engine (curve/surface, curve/curve, surface/surface), point-in-solid, and the Boolean family (fuse, common, cut, section, split, general fuse) with lineage, fuzzy tolerance and a public intersection API; Boolean scenes in the browser demo, checked by screenshots.

| Measure | Value |
|---|---|
| Checklist Done | 55 / 91 (60.4%), 6 Partial (was 42) |
| Package | 314,688 B (nano.wasm 306,028 + nano.js 8,660); limit headroom 685,312; target headroom 585,312; gzip 135,300. isect 29.8 KB (21% of budget), bool 53.0 KB (53%) |
| vs OCCT (same inputs) | box_hole, coincident_boxes, partial_coincident, sphere_minus_box, sphere_lens: identical S/F/E/V, valid, volume/area within 6e-11. tangent_cylinders, torus_cylinder_tangent: same solids/faces, valid, volume within 2e-14; E/V differ (8/4 vs 9/6 and 9/5): we share the touching edge between the two solids, OCCT keeps two copies |
| Independent check | all 11 Boolean results exported to STEP: OCCT reads them valid, volume within 1e-9, area within 3e-14 (reports/test-m4.txt) |
| Analytic | Steinmetz solid (traced) volume rel 5e-9, area 4e-9; crossed cylinders 1e-9; corner sphere, internal void, coaxial cone, sphere on a face exact to 1e-12; section length 9e-10 |
| Degenerate cases (one test each) | coincident faces (full and partial), tangent along a line and along a circle, identical shapes, disjoint, face-touching, internal void, fuzzy gap, branches crossing at singular points, cuts through sphere poles |
| Memory / time | 100-feature model (plate drilled/bossed 99 times): peak heap 1.75 MB (target < 16 MB), 1.35 s total, slowest op 30.5 ms (host); 10-feature rebuild 10.5 ms median (host) |
| Tests | native: 15 unit + 10 M1 + 8 M2 + 3 mesh + 2 export + 1 import + 5 M4 Boolean + 4 M4 isect; JS: M1-M4 all pass; OCCT checks of M3 and M4 exports pass |

### Milestone 4 decisions and findings
- **One idea for every intersection**: a surface becomes a signed distance F (closed form for the five analytic surfaces with |grad F| = 1, projection otherwise). Curve/surface = roots of F(C(t)); surface/surface = zero contour of F_Q(S_P(u, v)); tangential contacts = minima of |F| reaching zero. Traced branches are fitted by cubic interpolation and refined (midpoints pulled onto both surfaces) until within 1e-9 relative.
- **Exact cases where they exist**: plane/plane, coaxial surfaces of revolution (incl. plane/sphere, sphere/sphere, plane perpendicular to an axis) by intersecting meridians in the half plane, plane/cylinder lines and ellipse, parallel cylinders, equal cylinders with crossing axes (two ellipses - the tracer cannot pass their singular crossing points).
- **The cone's distance function covers both nappes and is continuous** (switches at the apex plane). A min-|F| choice flipped sign there and produced phantom ray hits: point-in-solid parity was inverted for a pointed cone.
- **Booleans as one pipeline** (General-Fuse style): edge/face hits split edges; a piece registry keyed by end vertices + midpoint merges coincident edges of different arguments; face/face branches are cut at those vertices (and at branch crossings); faces with new edges are rebuilt from a uv half-edge graph (smallest clockwise turn), holes assigned by a probe on the material side; classification by point-in-solid of an interior point chosen farthest from the boundary; sewing pairs faces radially around edges used more than twice, ordering them by a point a short way into each face (tangent faces are then ordered by curvature).
- **Graph nodes are (vertex, uv) within the vertex tolerance mapped through the surface metric**, so fuzzy merges and seam/pole copies both work.
- **Shared `pcurve` module**: the STEP reader's pcurve computation now serves Booleans too (section edges on both faces), size-neutral.
- **Display fixes found by screenshot**: a dark spot at every sphere pole (singular points took the normal of the wrong side; now from a point nudged toward the face) and seam edges drawn as black lines (the demo now hides edges used twice by one face).
- Benchmark note: "tessellate 10 tori" (an extra case, not one of the six targets) measures 22.3-22.6 ms on an idle machine and 28.3 ms inside the full test run under load; threshold 25 ms.
- Shrink pass at the start of M4: twiggy shows generic duplication of 531 bytes only, and an inlining threshold of 0 changes the wasm by 8 bytes: the size is intrinsic code. `step` is at 91% of its budget.

### Known issues (open)
- From M3: one face of pythonocc__11752 after export (reader seam placement); KR600 and RC_Buggy.
- Topology of tangent-contact fuses differs from OCCT in edge/vertex counts (shared vs duplicated touching edge); both valid.
- Mass properties of faces bounded by interpolated pcurves are slower (lens 37 ms, Steinmetz 40 ms in the browser): the pcurves have many spans. Exact pcurves for conic sections on spheres/cylinders would remove most of it.
- Surface/surface tracing does not yet handle tangential contact of general (non-analytic) surfaces, or branches through singular points outside the exact cases.

### Next steps (milestone 5: fillet, chamfer, transforms, validity checking, healing)
1. Shape-level transforms (translate/rotate exist in xform.rs; add scale and mirror, which reverses orientation) with lineage; expose in the API.
2. Constant-radius fillet and chamfer (two distances; distance and angle) as compositions: rolling-ball/offset-intersection spine from the intersection engine, blend surfaces (cylinder/torus/sphere fast paths, NURBS otherwise), face trimming by the Boolean face rebuild; compare with OCCT's fillet_box, chamfer_box, small_fillet references.
3. Validity checking to OCCT's level (wire self-intersection, SameRange, face self-intersection sampling).
4. Healing: sewing of loose faces, gap fixing (vertex/edge tolerances), orientation fixing (exists), small-edge removal.

## Status after milestone 3 (2026-12-05)

**Milestone 3 complete**: STEP AP203/AP214 import and export (geometry, topology, units, assemblies flattened with placements), exposed in the wasm API and JS (`importStep`, `exportStep`).

| Measure | Value |
|---|---|
| Checklist Done | 42 / 91 (46.2%), 9 Partial (was 38): 4 STEP rows Done; STEP assemblies Partial |
| Package | 225,241 B (nano.wasm 217,921 + nano.js 7,320); limit headroom 774,759; target headroom 674,759; gzip 96,024. STEP costs 78.8 KB (88% of its 90 KB budget) |
| Import vs OCCT | 37/37 regular test-set files (20 synthetic, 17 external; AP203 + AP214) match OCCT solid/face counts and volume/area: 35 within 1e-6 relative, linkrods and Ventilator within the file's own tolerance band (3% and 6% of the band) |
| Export | kernel primitives + sweeps and 9 imported models: written, re-imported valid, volume/area within 1e-7 (tests/m3_export.rs). OCCT reads all 48 exported files; 46 valid with volume within 1e-6 and area within 1e-5 of the kernel (reports/occt-export-m3.txt); 2 = known issue below |
| JS end to end | 46/46 checks on the shipped package (tests/js/m3.test.mjs): 37 imports, 8 export/re-import round trips, malformed-file error |
| Import time (wasm in Node) | the 37 regular files: 2.0 s total. Large files (native): KR600 1.5 s vs OCCT 12.8 s, RC_Buggy 2.3 s vs OCCT 37.9 s |

### Milestone 3 decisions and findings
- **Reference values use OCCT's adaptive Gauss-Kronrod integration** (`VolumePropertiesGK`, eps 1e-10, 1e-6 for files over 3 MB, with centre and inertia flags). OCCT's default `VolumeProperties` is only accurate to ~4e-4 on featuretype; we first saw that as our error.
- **OCCT's SurfaceProperties is the less accurate side on extrusion surfaces**: slot_oblique, kernel 83.906924404993 equals the analytic area; OCCT 83.9069122 even at eps 1e-12. The export check allows 1e-5 on area for that reason.
- **Tolerance-aware comparison**: a STEP model is only defined to within its edge tolerances, so the second criterion is |dV| <= A * tol_avg and |dA| <= L * tol_avg, with OCCT's own average tolerance.
- **pcurves on import**: exact for iso lines and plane projections (including offset curves), file pcurves re-parameterised on planes/B-splines and used directly when same-parameter by sampling, otherwise cubic interpolation of inverted samples; tolerance raised to the measured gap. Singular (pole) junctions get degenerate edges by a direction rule, including at loop closure. Unaligned periodic bands get a fitted uv-straight seam.
- **Export writes pcurves** on planes, B-splines, cylinders, spheres and tori (parameterisations equal STEP's), as SURFACE_CURVE / SEAM_CURVE. Cones are not given pcurves (STEP's v runs along the axis, ours along the generatrix). Narrowing cones are written with the axis reversed, because STEP needs a positive semi-angle.
- **Deterministic output**: a fixed header timestamp, so the same model exports to identical bytes.
- New wasm exports: `nk_blob`, `nk_blob_ptr`, `nk_blob_len`, `nk_step_read`, `nk_step_write`.

### Known issues (open)
- **pythonocc__11752 export, 1 of 1018 faces**: a cylinder band with a notch whose reader-fitted seam runs along the notch top. Our checker and our re-import accept it; OCCT's BRepCheck reports the wire as not closed in 2D (a gap of one period). Fix: place the fitted seam away from boundary edges (choose the seam u from the largest uv gap in the loop).
- **KR600** (60/61 solids, 4121/4123 faces, volume off 5%) and **RC_Buggy** (10504/10665 faces; OCCT also reports it invalid): very large dirty files, excluded from the pass count and tracked here.
- **Size watch**: `step` uses 88% of its budget; `Reader::shell` alone is 21.7 KB after inlining. Planned shrink: outline the per-entity-type matching in `shell`, share the pcurve fitting with `fit.rs` (M6 approximation).

### Next steps planned at the end of milestone 3 (done in M4)
1. One intersection engine: curve/curve (2D), curve/surface and surface/surface by subdivision + marching with analytic fast paths (plane/plane, plane/quadric, quadric/quadric where closed-form).
2. Face splitting by intersection curves in uv (reuse the CDT/loop assembly code from import), classification of split faces (point-in-solid by ray parity with the mass-property face integrator as fallback).
3. Section, split, fuse/cut/common with lineage (Modified/Deleted/Generated), fuzzy tolerance option.
4. Run the synthetic Boolean models (box_hole, coincident_boxes, partial_coincident, sphere_minus_box, ...) built from primitives against OCCT references.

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

### Next steps planned at the end of milestone 2 (done in M3)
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
