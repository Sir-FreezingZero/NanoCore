# Nano Kernel vs Open CASCADE

Nano Kernel is about 1/75 the size of Open CASCADE (OCCT), starts 28× faster and uses a
fraction of its memory. It builds more of the test parts, and is faster at the median on
every modelling operation, on meshing, checks, exact mass properties and files. Building
the whole test set takes about a third of OCCT's time. Each kernel reads every STEP file
the other writes. Nano is slower on large imported STEP files, and it lacks a few
less-used OCCT features: hidden-line drawings, text and others.

Measured on 19 December 2026. The scripts are in `tools/bench/` (`bench_nano.mjs`,
`bench_occt.py`, `extra_nano.mjs`, `extra_occt.py`, `rusage.py`, `knob*.{mjs,py}`,
summarised by `report.py`), `tools/occt_*.py` and `tools/compare_view.py`, so every
number here can be measured again.

---

## Where Nano is better

- **Size: 886 KB against 65.9 MB.** The OCCT libraries that do the same job (modelling,
  meshing, STEP) are 18 shared libraries; Nano is one file. Gzipped, as a browser
  downloads it: 384 KB against 17.9 MB.
- **Start-up:** loading the library takes 34 ms against 951 ms; a whole process that
  loads the kernel and builds a box takes 0.08 s against 1.34 s.
- **Memory:** a process with the kernel loaded and one box built is 49 MB against 275 MB.
  Nano's own working memory peaked at 3.5 MB on the heaviest test part (0.4 MB on a
  typical one). On the two large STEP files the whole process peaked at 162 and 208 MB,
  against OCCT's 362 and 397 MB.
- **More parts built:** of 127 test parts, Nano built 126 valid solids and OCCT 118. OCCT
  failed on 8 parts that Nano built (invalid on 4, crashed on 2). Nano built every part
  that OCCT built.
- **Speed:** faster than native OCCT at the median on every modelling operation: shells
  (11×), cuts (5.5×), fillets (5.4×), chamfers (4.1×), fuses (3.6×), offsets (2.6×), and on
  meshing (3.4×), validity checks (2.2×), exact mass properties (7×), STEP write (13×),
  STEP read (8×), native save (8×) and load (4×). Its slowest cases are faster too: at the
  90th percentile and the maximum, Nano is ahead on every operation but fuse. Building
  all the parts both kernels built takes 1.04 s against 2.91 s. That is with Nano running
  as WebAssembly and OCCT as native machine code.
- **Watertight meshes:** 117 of 118 meshes are closed (6 open edges in all), against
  OCCT's 101 (77 open edges), at the same accuracy (median volume error 5.6e-4 and 5.7e-4).
- **Tight geometry:** Nano's largest edge tolerance on any part is 9.3e-6 (most edges
  are exact); OCCT's reaches 1.3e-2. A STEP round trip keeps the volume to 2.1e-11 at
  worst, against OCCT's 3.2e-6.
- **Queries never change a shape:** meshing, checks, mass properties and STEP export leave
  the shape as it was, and the same build always saves to the same bytes (118 of 118).
  In OCCT, meshing or STEP export changes what the shape saves to on 83 of 118 parts.
- **Large messy STEP imports:** every solid of a 4,121-face robot arm and a 10,504-face
  suspension is valid in Nano; OCCT reports 9 of the suspension's 211 solids invalid.
  Remaining per-solid differences from OCCT were traced to OCCT (see NOTES.md).
- **Exact mass properties:** Nano's volumes are accurate to about 1e-9. OCCT's default
  integration, the one most apps call, was off by up to 1e-6 on these parts; its exact
  mode is 7× slower than Nano at the median.
- **Runs anywhere:** one wasm file in any browser or Node, no install, no native builds.
  Results are bit-identical on every machine, because Nano does its own math instead of
  using each platform's library.
- **Smaller files:** Nano's STEP files are 74% of OCCT's at the median (smaller on 99 of
  118) and its native files 75% of OCCT's binary format (smaller on 98).
- **Simpler API for a web app:** shapes are numbers, operations never change their
  inputs, failures are all-or-nothing, and undo/redo is built in.

## Where Nano is worse

- **Large imported STEP files are slower** in the WebAssembly build: a 4,121-face robot
  arm imports in 12.1 s against OCCT's 5.4 s, a 10,504-face suspension in 16.5 s against
  11.0 s. Native Nano takes 3.0 s and 4.5 s; the shipped build is compiled for size
  first, and B-spline evaluation dominates these files. Exact mass properties of all the
  robot arm's solids take 81 s against OCCT's 16 s (its default mode: 1.8 s).
- **Mass properties against OCCT's default mode:** equal at the median (1.3 against
  1.1 ms) and slower on 62 of 118 parts. Where a part carries long fitted curves or the
  offset of a rolling-ball fillet, Nano integrates them exactly, span by span: a shelled
  filleted tee takes 378 ms against OCCT's default 13 ms (exact mode 110 ms).
- **More triangles:** meshes at the same settings and accuracy have 1.36× OCCT's
  triangles in total (1.22× at the median).
- **A few cases are slower:** validity checks on 25 parts, STEP read on 7 (an imported
  shelled tee with long fitted curves reads in 0.8 s), fuses on 5. Shelling an
  equal-diameter pipe cross, which both kernels fail, takes 4.8 s before Nano reports the
  failure.
- **Fewer features in regular and occasional use:** no hidden-line views for 2D
  drawings, no IGES (out of scope: STEP and STL only), no text, no projecting wires onto
  shapes, no n-sided filling surfaces, no defeaturing. Repair of messy imports is
  narrower than OCCT's full ShapeFix set.
- **No multithreading:** OCCT can spread Booleans and meshing over several cores; Nano's
  WebAssembly build uses one.
- **Maturity:** OCCT has decades of use in production. Nano's testing is broad, with 127
  realistic parts, 2,340 random parts and real STEP files, but it is new.

---

## Speed

Time per operation on the parts both kernels built: median, 90th percentile and maximum,
in milliseconds. "Nano is" is the median of the per-part ratios. OCCT 8.0.1 ran natively
through its Python bindings; Nano ran as WebAssembly in Node 22. The machine had 2 Intel
Xeon cores at 2.1 GHz.

| Operation | Parts | Nano p50 / p90 / max | OCCT p50 / p90 / max | Nano is | Nano slower on |
|---|---|---|---|---|---|
| Native save | 118 | 0.14 / 0.34 / 4.0 | 1.17 / 2.65 / 12.5 | 8.3× faster | 1 |
| Native load | 118 | 0.11 / 0.35 / 1.0 | 0.42 / 0.83 / 2.1 | 4.1× faster | 6 |
| STEP write | 118 | 0.66 / 2.14 / 7.7 | 7.46 / 12.95 / 41.0 | 12.6× faster | 0 |
| STEP read | 118 | 2.13 / 13.12 / 827 | 15.80 / 39.51 / 113 | 8.3× faster | 7 |
| Validity check | 118 | 1.12 / 4.06 / 20.5 | 2.30 / 5.37 / 19.6 | 2.2× faster | 25 |
| Mesh (0.1 mm, 0.5 rad) | 118 | 1.51 / 5.71 / 26.9 | 5.45 / 13.38 / 68.4 | 3.4× faster | 4 |
| Mass properties (exact) | 118 | 1.34 / 28.2 / 378 | 8.23 / 62.6 / 288 | 7.0× faster | 7 |
| Mass properties (OCCT default) | 118 | 1.34 / 28.2 / 378 | 1.07 / 12.3 / 47.6 | equal | 62 |
| Cut | 91 | 0.83 / 7.29 / 73.8 | 5.40 / 20.38 / 295 | 5.5× faster | 4 |
| Fillet | 88 | 0.89 / 12.53 / 30.5 | 6.08 / 24.75 / 85.9 | 5.4× faster | 5 |
| Fuse | 48 | 1.06 / 18.19 / 25.1 | 4.28 / 15.25 / 30.1 | 3.6× faster | 5 |
| Chamfer | 20 | 0.48 / 10.15 / 14.6 | 2.58 / 30.10 / 40.1 | 4.1× faster | 2 |
| Shell | 16 | 1.27 / 24.92 / 31.7 | 16.75 / 47.67 / 81.6 | 11× faster | 2 |
| Offset | 3 | 1.57 / 2.98 / 3.0 | 4.72 / 6.61 / 6.6 | 2.6× faster | 0 |

Single-part timings (a knob, best of 5) show OCCT's native speed on simple operations:
2.5× faster than Nano on a bore cut and mass properties; Nano is 2× faster at meshing it
and 3.4× faster on an 8-groove cut (91 ms against 308 ms).

## Large STEP files

| | Robot arm (4,121 faces) | | Suspension (10,504 faces) | |
|---|---|---|---|---|
| | Nano | OCCT | Nano | OCCT |
| Import | 12.1 s | 5.4 s | 16.5 s | 11.0 s |
| Valid solids | 60 of 60 | 61 of 61 | 211 of 211 | 202 of 211 |
| Check all solids | 1.4 s | 2.2 s | 3.6 s | 5.5 s |
| Exact mass, all solids | 81 s | 16 s | 37 s | 35 s |
| Process memory, peak | 162 MB | 362 MB | 208 MB | 397 MB |
| Kernel memory, peak | 59 MB | not separable | 125 MB | not separable |

OCCT's robot arm has one solid more: a shell in the file lists the same 10 faces twice,
and OCCT's healing makes a second solid of it.

## Memory

| Measure | OCCT | Nano |
|---|---|---|
| Kernel loaded, one box built (whole process) | 275 MB | 49 MB |
| Peak over all 127 parts (whole process) | 318 MB | 153 MB |
| Kernel working memory, typical part | not separable | 0.4 MB |
| Kernel working memory, largest part | not separable | 3.5 MB |

OCCT's figure is mostly its libraries and Python bindings mapped into memory; a C++ app
linking OCCT directly would carry less, but still tens of megabytes. Nano's process figure
is mostly Node itself and JavaScript-side data such as meshes and STEP text. WebAssembly
memory grows but never shrinks.

## CPU and start-up

| Measure | OCCT | Nano |
|---|---|---|
| Loading the library | 951 ms | 34 ms |
| First box after loading | 1.6 ms | 3.6 ms |
| Whole process: load, build a box, exit | 1.34 s | 0.08 s |
| Full benchmark run, CPU time (user + system) | 20.4 s | 23.5 s |
| Cores used | 1 (parallel mode off) | 1 |

The full run does more than build the parts: each part is also checked, meshed,
integrated, written and read back as STEP and native files, rebuilt, and Nano's run
includes 4.8 s on the pipe cross that both kernels fail.

## Accuracy and consistency

Measured on the 118 parts both kernels built.

| Measure | OCCT | Nano |
|---|---|---|
| Mesh volume error (0.1 mm, 0.5 rad), median / max | 5.7e-4 / 1.1e-2 | 5.6e-4 / 8.4e-3 |
| Watertight meshes | 101 (77 open edges in all) | 117 (6 open edges) |
| Triangles, all parts | 90,705 | 123,300 |
| Largest edge tolerance, median / max | 1e-7 / 1.3e-2 | 0 (exact) / 9.3e-6 |
| STEP round trip: valid / volume error, max | 118 / 3.2e-6 | 118 / 2.1e-11 |
| Same saved bytes after meshing and STEP export | 35 | 118 |
| Faces in all | 2,073 | 2,025 (fewer on 11 parts, where Nano merges a corner's blends) |

## Interoperability

Each kernel read the STEP file the other wrote for each of the 118 parts.

| | Valid | Volume against the writer's, median / max | Read time, median |
|---|---|---|---|
| Nano reads OCCT's files | 118 | 2e-13 / 3.2e-6 | 4.9 ms |
| OCCT reads Nano's files | 118 | 3.9e-15 / 3.6e-4 | 23.8 ms |

The largest differences are not read errors. On two L-brackets the kernels built
different corners (their own volumes differ by 1e-5). On a shelled tee, OCCT's exact
integration of an offset surface is 3.6e-4 off; its own mesh of what it read agrees with
Nano.

## File sizes

| What | OCCT | Nano |
|---|---|---|
| Library: modelling, mesh and STEP | 65.9 MB (58.1 MB stripped) | 886 KB |
| Same, gzipped | 17.9 MB | 384 KB |
| STEP files, 118 parts | 7.90 MB | 7.02 MB (74% of OCCT's at the median, smaller on 99) |
| Native files, 118 parts, geometry only | 2.85 MB text, 2.36 MB binary | 2.17 MB (75% of OCCT's binary at the median, smaller on 98) |

Earlier versions of this table counted OCCT's native files with the meshes it stores in
them (7.37 MB binary); both columns now hold geometry only.

## Capabilities

The list covers what OCCT-based CAD tools (CadQuery, FreeCAD's Part workbench) put in front
of users. Viewer code is left out: a web app draws with its own renderer.

| Use | Nano has | Missing |
|---|---|---|
| Everyday (21 features) | All 21: primitives, extrude, revolve, loft, sweep, Booleans, section, split, constant and variable fillets, chamfers, shell, offset, thicken, draft, transforms and patterns, topology building, mass properties, distance and ray queries, validity check, meshing, STEP, sketch offset, sketch fillet and chamfer | none |
| Regular (14) | 11, plus one in part: unify faces, sewing, curve and surface fitting, intersections, bounding box, history, names/colours/assemblies, undo/redo, STL/glTF/OBJ export, STL import, native files; repair (partial) | hidden-line views, IGES |
| Occasional (4) | none | text, projecting wires, filling surfaces, defeaturing |

Counting everyday and regular use (35 features), Nano covers 32.5, or 93%. Adding
hidden-line views would make 33.5 (96%); IGES is out of scope.

STL import reads a 13,692-triangle file into a valid solid in 85 ms (42 ms with coplanar
triangles merged into 4,470 faces) where OCCT's reader takes 292 ms and returns loose
triangles; a plain box comes back as its 6 faces.

## Agreement where both succeed

Of the 118 parts both kernels built:

| Volume difference | Parts | Why |
|---|---|---|
| Within 1e-7 | 102 | |
| 1e-7 to 1e-6 | 6 | five free-form fillets, one chamfer round a slanted pocket |
| 1e-6 to 1e-5 | 8 | seven free-form rolling-ball fillets (both kernels approximate the surface), one rounded corner |
| Above 1e-5 | 2 | corner conventions where three blends meet (hex prism chamfer 8.4e-5, L-bracket 1.8e-5) |

At such corners Nano rolls the convex fillets into one smooth elbow where OCCT adds a
three-sided patch. Both are valid. Pictures of the same parts from both kernels, drawn from
their B-rep, match everywhere else.

## Results by part

| Outcome | Parts |
|---|---|
| Both built a valid solid | 118 |
| Only Nano built it | 8: five fillets (OCCT crashed on two; on two box–cylinder unions its result was invalid, with spikes), a rounded enclosure shell (OCCT's result was invalid with no cavity), a box filleted all round then shelled (OCCT: command not done), an inward bracket offset (OCCT's invalid), a counterbored block (OCCT found no edges to chamfer) |
| Only OCCT built it | 0 |
| Both failed | 1: an equal-diameter pipe cross shelled |

Among 2,340 random parts, Nano also builds three shells that OCCT cannot. A small number
that OCCT builds fail in Nano: mostly fillets on tori, plus a few sphere shells and blend
cases.

## What would close the gaps

1. Faster B-spline evaluation and pcurve sampling for large STEP imports (samples are
   taken again from scratch in each refinement round), and faster exact mass properties
   on long fitted curves.
2. Meshes with fewer triangles at the same accuracy.
3. The shells still built by Booleans (a plain pipe tee, a box rounded on every edge).
4. Hidden-line views for drawings (OCCT's HLRBRep).
5. STEP curves written to the model's tolerance, for smaller files.
6. Broader repair of messy imported files.
7. Occasional features as needed: text, wire projection, filling surfaces, defeaturing.

Item 4 takes everyday and regular coverage to 96%.

## Fillets and chamfers

Most blends are built in place: the blend faces are made directly and the faces next to
them trimmed, with no Boolean. This covers straight edges and arcs, chains that go on
tangentially (rounded pockets, slots, rounded bosses), corners where one, two or three
blended edges meet (box, pocket and boss corners, square, oblique or on walls of
different slants), blends ending on a slanting face, blends crossing the seams a fuse
leaves (the faces on one surface are merged first), and round edges between planes,
cylinders, cones and spheres. The results equal the Boolean construction's to 1e-9 in
every test, and OCCT's to 1e-12 on the slanted-wall corners.

Warm timings of the blend step alone (best of 7, 96 parts): Nano is faster on all 96,
and takes 0.15 of OCCT's time at the geometric mean (all 96: 149 ms against 542 ms).
Examples: fillet every box edge 0.8 ms (OCCT 5.9 ms); chamfer every box edge 0.3 ms
(5.6 ms); L-bracket filleted all round 1.4 ms (28 ms); slanted boss base 0.6 ms
(4.4 ms); slotted lever 1.5 ms (12.6 ms); drilled block's hole edges 12.6 ms (27.9 ms).
The closest are fillets where two curved surfaces meet (rolling ball): pipe tees and
crossed cylinders at 0.91–0.95 of OCCT's time.

