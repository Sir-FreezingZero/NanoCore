# Nano Kernel: Notes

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
