# Nano Kernel: Standing Rules

## Goal
An original B-Rep CAD kernel in WebAssembly with 95%+ of OCCT's capabilities and usability, under 1,000,000 bytes. It is the engine of a parametric 3D CAD application. Both targets will be met.

## Priority order
1. Size limit (never exceeded)
2. Correctness and genuine B-Rep (meshes are display output only, tessellated on request)
3. Memory use
4. Speed
5. Everything else

## Size (hard limit)
- Everything shipped (.wasm, .js, glue, runtime, STEP module, embedded tables) counts, measured uncompressed, under 1,000,000 bytes (decimal). Aim for 900,000 or less.
- Self-contained: nothing loaded from a network, CDN, or external file.
- Set a size budget per module in milestone 1 and track it every milestone.
- At the end of every milestone: build release artifacts, report exact bytes per file and total, the command used, and headroom. A milestone is complete only when it is within the limit. If over, refactor and share code until under, then continue.
- Run twiggy (or equivalent) every milestone and shrink the largest contributors before adding features.
- Report gzip size separately, for information only.

## Design strategy
- One geometry core: a single rational B-spline (NURBS) representation for curves and surfaces, with planes, cylinders, cones, spheres, and tori as exact fast paths.
- One intersection engine (surface/surface, curve/surface, curve/curve) serving Booleans, fillets, sweeps, lofts, section, split, offset, and healing.
- Build operations as compositions of a few primitives (intersection, offsetting, face rebuilding, sewing) instead of separate algorithms: fillet, chamfer, shell, draft, thicken, pattern, mirror, split.
- Data-driven code: tables and parameters instead of per-case code. Avoid generics that multiply code size.
- Compact representation: integer handles, packed arrays, arena allocation, small integer lineage IDs, structural sharing between rebuilds.
- Rust no_std preferred (or C/C++), wasm32, -Oz, LTO, wasm-opt, panic=abort, no heavy standard-library features.
- Take architectural inspiration from Truck (modular Rust B-Rep kernel) and OpenCascade (data model, algorithms, Modified/Generated/IsDeleted history). Write original code and do not copy any existing kernel's code. Note the license of anything borrowed conceptually or depended on.

## Parametric readiness
The feature tree, history UI, and 2D sketch solver are separate modules. Design the API so they plug in cleanly. The kernel provides:
- Determinism (identical inputs, identical outputs)
- Non-destructive operations (new bodies returned, inputs never mutated)
- Fully serializable operation parameters
- Persistent topology lineage on every operation, including splits, merges, deletions
- Geometric entity queries (normal, area, adjacency, type, etc.)
- Structured errors: always a valid solid or a clear error code with details
- Fast rebuild, shown by a benchmark replaying a 10-feature model

## Resource efficiency
- Minimum memory and CPU, so it performs well on weak and old devices. No threads or SIMD requirement. No heavy dependencies.
- Hard memory cap, lazy evaluation (compute and tessellate only what is requested), bounded recursion.
- Targets: peak heap under 16 MB on a 100-feature model, plus per-operation time targets for a low-end device class (state the figures in milestone 1).

## Accuracy and robustness
- Document a global tolerance model and support per-entity tolerances.
- Handle coincident faces, tangent intersections, and degenerate cases in every operation, with a test for each.
- Compare against OCCT output where possible (for example through pythonocc/OCP or FreeCAD if available in the environment), and validate exported STEP files in an independent tool.
- Build the 30+ model test set early. Use STEP files from other CAD systems where available (publicly available sample sets, if network access allows) plus hand-built tricky cases.

## API
One small, stable JavaScript API covering every capability in CAPABILITIES.md, documented, with a minimal working browser demo.

## Proof rules
- Every capability gets a test against an analytic value, a known-good result, or OCCT output. Paste raw output.
- Never stub a feature and present it as working. Never report a measurement you did not take.
- When a feature or size target is not yet met, treat it as work still to do: measure the gap, find the biggest contributors, try a different algorithm or a more shared design, and keep going. Record the current state honestly in NOTES.md.

## Every milestone
1. Re-read CLAUDE.md, CAPABILITIES.md, and NOTES.md.
2. Implement the milestone.
3. Run all tests so far (Euler characteristic, watertightness, orientation, volume/area vs. analytic, STEP round-trip, determinism, lineage, memory/time).
4. Build release artifacts and report exact sizes and headroom.
5. Update the parity matrix in CAPABILITIES.md and NOTES.md (status, sizes, memory numbers, next steps).
6. Commit, including the size report.
