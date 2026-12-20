# Nano Kernel vs Open CASCADE

Nano Kernel is about 1/75 the size of Open CASCADE (OCCT), starts 36× faster and uses a
fraction of its memory. It builds more of the test parts, and is faster at the median on
every modelling operation, on meshing, checks, exact mass properties and files. Building
the whole test set takes about a third of OCCT's time. Each kernel reads every STEP file
the other writes. Nano is slower on large imported STEP files, and it lacks a few
less-used OCCT features: text, wire projection and others.

Measured on 19 December 2026, both kernels in one run on the same machine. The scripts are in `tools/bench/` (`bench_nano.mjs`,
`bench_occt.py`, `extra_nano.mjs`, `extra_occt.py`, `rusage.py`, `knob*.{mjs,py}`,
summarised by `report.py`), `tools/occt_*.py` and `tools/compare_view.py`, so every
number here can be measured again.

---

## Where Nano is better

- **Size: 905 KB against 65.9 MB.** The OCCT libraries that do the same job (modelling,
  meshing, STEP) are 18 shared libraries; Nano is one file. Gzipped, as a browser
  downloads it: 393 KB against 17.9 MB.
- **Start-up:** loading the library takes 22 ms against 791 ms; a whole process that
  loads the kernel and builds a box takes 0.05 s against 1.14 s.
- **Memory:** a process with the kernel loaded and one box built is 49 MB against 275 MB.
  Nano's own working memory peaked at 3.5 MB on the heaviest test part (0.4 MB on a
  typical one). On the two large STEP files the whole process peaked at 163 and 210 MB,
  against OCCT's 366 and 397 MB.
- **More parts built:** of 127 test parts, Nano built 126 valid solids and OCCT 118. OCCT
  failed on 8 parts that Nano built (invalid on 4, crashed on 2). Nano built every part
  that OCCT built.
- **Speed:** faster than native OCCT at the median on every modelling operation: shells
  (9.6×), cuts (5×), fillets (5.4×), chamfers (4×), fuses (3.3×), offsets (2×), and on
  meshing (3.7×), validity checks (2.2×), exact mass properties (7.6×), STEP write (11×),
  STEP read (8×), native save (7×) and load (4×). Its slowest cases are faster too: at the
  90th percentile and the maximum, Nano is ahead on every modelling operation. Building
  all the parts both kernels built takes 0.59 s against 1.75 s. That is with Nano running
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
  mode is 7.6× slower than Nano at the median.
- **Runs anywhere:** one wasm file in any browser or Node, no install, no native builds.
  Results are bit-identical on every machine, because Nano does its own math instead of
  using each platform's library.
- **Smaller files:** Nano's STEP files are 74% of OCCT's at the median (smaller on 99 of
  118) and its native files 75% of OCCT's binary format (smaller on 98).
- **Simpler API for a web app:** shapes are numbers, operations never change their
  inputs, failures are all-or-nothing, and undo/redo is built in.

## Where Nano is worse

- **Large imported STEP files are slower** in the WebAssembly build: a 4,121-face robot
  arm imports in 6.5 s against OCCT's 3.8 s, a 10,504-face suspension in 9.3 s against
  8.7 s. Native Nano takes 1.7 s and 2.4 s; the shipped build is compiled for size
  first, and B-spline evaluation dominates these files. Exact mass properties of all the
  robot arm's solids take 17 s against OCCT's 11 s (its default mode: 0.9 s).
- **Mass properties against OCCT's default mode:** close at the median (0.82 against
  0.75 ms) and slower on 60 of 118 parts. Where a part carries long fitted curves or the
  offset of a rolling-ball fillet, Nano integrates them exactly, span by span: a shelled
  filleted tee takes 191 ms against OCCT's default 15 ms (exact mode 94 ms).
- **More triangles:** meshes at the same settings and accuracy have 1.36× OCCT's
  triangles in total (1.22× at the median).
- **A few cases are slower:** validity checks on 16 parts, native load on 7, STEP read on
  2 (an imported shelled tee with long fitted curves reads in 0.6 s). Shelling an
  equal-diameter pipe cross, which both kernels fail, takes 4.8 s before Nano reports the
  failure.
- **Hidden-line views are slower:** a drawing view takes about 4.6 times OCCT's time at
  the median (15 ms against 3 ms); all 354 test views take 21 s against 14 s. The worst
  is a pipe tee with saddle blends seen from above, 1.9 s against 0.08 s (it was 22 s
  before ray tests were solved by Newton from the view's mesh).
- **Fewer features in occasional use:** no IGES (out of scope: STEP and STL only), no text, no projecting wires onto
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
Xeon cores at 2.3 GHz.

| Operation | Parts | Nano p50 / p90 / max | OCCT p50 / p90 / max | Nano is | Nano slower on |
|---|---|---|---|---|---|
| Native save | 118 | 0.09 / 0.24 / 0.9 | 0.70 / 1.62 / 3.9 | 7.1× faster | 0 |
| Native load | 118 | 0.08 / 0.23 / 0.9 | 0.28 / 0.52 / 1.1 | 4.0× faster | 7 |
| STEP write | 118 | 0.43 / 1.91 / 5.8 | 4.57 / 7.95 / 26.9 | 10.8× faster | 1 |
| STEP read | 118 | 1.40 / 7.15 / 619 | 10.93 / 19.72 / 73.5 | 7.8× faster | 2 |
| Validity check | 118 | 0.67 / 2.68 / 9.5 | 1.52 / 3.31 / 14.8 | 2.2× faster | 16 |
| Mesh (0.1 mm, 0.5 rad) | 118 | 1.07 / 3.60 / 17.6 | 3.80 / 8.56 / 32.9 | 3.7× faster | 3 |
| Mass properties (exact) | 118 | 0.82 / 13.2 / 191 | 5.30 / 47.9 / 193 | 7.6× faster | 5 |
| Mass properties (OCCT default) | 118 | 0.82 / 13.2 / 191 | 0.75 / 8.28 / 31.9 | 1.0× | 60 |
| Cut | 91 | 0.56 / 6.39 / 38.7 | 3.25 / 13.96 / 143 | 5.0× faster | 3 |
| Fillet | 88 | 0.54 / 6.20 / 13.7 | 3.52 / 13.05 / 63.9 | 5.4× faster | 2 |
| Fuse | 48 | 0.67 / 7.97 / 13.2 | 2.68 / 12.92 / 18.0 | 3.3× faster | 0 |
| Chamfer | 20 | 0.35 / 1.84 / 8.4 | 1.82 / 23.03 / 28.5 | 4.0× faster | 0 |
| Shell | 16 | 0.97 / 14.22 / 19.8 | 8.99 / 35.70 / 36.5 | 9.6× faster | 2 |
| Offset | 3 | 0.96 / 1.71 / 1.7 | 3.23 / 3.47 / 3.5 | 2.0× faster | 0 |

Single-part timings (a knob, best of 5) show OCCT's native speed on simple operations:
3.4× faster than Nano on a bore cut and 3.6× on mass properties; Nano is 1.8× faster at
meshing it and 3.4× faster on an 8-groove cut (43 ms against 146 ms).

## Large STEP files

| | Robot arm (4,121 faces) | | Suspension (10,504 faces) | |
|---|---|---|---|---|
| | Nano | OCCT | Nano | OCCT |
| Import | 6.5 s | 3.8 s | 9.3 s | 8.7 s |
| Valid solids | 60 of 60 | 61 of 61 | 211 of 211 | 202 of 211 |
| Check all solids | 0.8 s | 1.4 s | 2.3 s | 5.1 s |
| Exact mass, all solids | 17 s | 11 s | 21 s | 30 s |
| Process memory, peak | 163 MB | 366 MB | 210 MB | 397 MB |
| Kernel memory, peak | 59 MB | not separable | 125 MB | not separable |

OCCT's robot arm has one solid more: a shell in the file lists the same 10 faces twice,
and OCCT's healing makes a second solid of it.

## Memory

| Measure | OCCT | Nano |
|---|---|---|
| Kernel loaded, one box built (whole process) | 275 MB | 49 MB |
| Peak over all 127 parts (whole process) | 321 MB | 164 MB |
| Kernel working memory, typical part | not separable | 0.4 MB |
| Kernel working memory, largest part | not separable | 3.5 MB |

OCCT's figure is mostly its libraries and Python bindings mapped into memory; a C++ app
linking OCCT directly would carry less, but still tens of megabytes. Nano's process figure
is mostly Node itself and JavaScript-side data such as meshes and STEP text. WebAssembly
memory grows but never shrinks.

## CPU and start-up

| Measure | OCCT | Nano |
|---|---|---|
| Loading the library | 791 ms | 22 ms |
| First box after loading | 1.4 ms | 2.3 ms |
| Whole process: load, build a box, exit | 1.14 s | 0.05 s |
| Full benchmark run, CPU time (user + system) | 12.6 s | 15.6 s |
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
| Nano reads OCCT's files | 118 | 2e-13 / 3.2e-6 | 2.1 ms |
| OCCT reads Nano's files | 118 | 3.9e-15 / 3.6e-4 | 9.5 ms |

The largest differences are not read errors. On two L-brackets the kernels built
different corners (their own volumes differ by 1e-5). On a shelled tee, OCCT's exact
integration of an offset surface is 3.6e-4 off; its own mesh of what it read agrees with
Nano.

## File sizes

| What | OCCT | Nano |
|---|---|---|
| Library: modelling, mesh and STEP | 65.9 MB (58.1 MB stripped) | 905 KB |
| Same, gzipped | 17.9 MB | 393 KB |
| STEP files, 118 parts | 7.90 MB | 7.00 MB (74% of OCCT's at the median, smaller on 99) |
| Native files, 118 parts, geometry only | 2.85 MB text, 2.36 MB binary | 2.17 MB (75% of OCCT's binary at the median, smaller on 98) |

Earlier versions of this table counted OCCT's native files with the meshes it stores in
them (7.37 MB binary); both columns now hold geometry only.

## Capabilities

The list covers what OCCT-based CAD tools (CadQuery, FreeCAD's Part workbench) put in front
of users. Viewer code is left out: a web app draws with its own renderer.

| Use | Nano has | Missing |
|---|---|---|
| Everyday (21 features) | All 21: primitives, extrude, revolve, loft, sweep, Booleans, section, split, constant and variable fillets, chamfers, shell, offset, thicken, draft, transforms and patterns, topology building, mass properties, distance and ray queries, validity check, meshing, STEP, sketch offset, sketch fillet and chamfer | none |
| Regular (14) | 12, plus one in part: unify faces, sewing, curve and surface fitting, intersections, bounding box, history, names/colours/assemblies, undo/redo, STL/glTF/OBJ export, STL import, native files, hidden-line views; repair (partial) | IGES |
| Occasional (4) | none | text, projecting wires, filling surfaces, defeaturing |

Counting everyday and regular use (35 features), Nano covers 33.5, or 96%; IGES is out
of scope.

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

1. Faster large STEP imports in WebAssembly (B-spline basis evaluation is still a third
   of the time; samples are taken again in each refinement round), and faster exact mass
   properties on faces bounded by long fitted pcurves (the robot arm's remaining 17 s).
2. The shells still built by Booleans (a plain pipe tee, a box rounded on every edge).
3. Faster hidden-line views on curved parts seen along an axis (silhouette tracing),
   and the package back under 900 KB.
4. STEP curves written to the model's tolerance, for smaller files.
5. Broader repair of messy imported files.
6. Occasional features as needed: text, wire projection, filling surfaces, defeaturing.

Kept as future options, not planned (decided 20 December 2026):
- **Multithreading.** Nano stays single-threaded: it is already faster than OCCT on every
  modelling operation on one core, browser threads need cross-origin isolation that a
  single-file app often cannot get, and threads would cost size and the bit-identical
  results. Where more cores would help (large imports, several drawing views), the app
  can run the kernel in Web Workers. Revisit if users need it.
- **Meshes with fewer triangles** at the same accuracy (now 1.2-1.4x OCCT's). Meshing is
  already 3.7x faster and kernel memory small; the cost is GPU load, STL size and app-side
  memory on very large assemblies. Revisit if those become a problem.

## Hidden-line views

Both kernels read OCCT's STEP exports of the 118 parts and drew front, top and isometric
views; the drawings were rasterised at 400 px and compared pixel by pixel (within 1 px).

| | Views agreeing to 99% | to 95% |
|---|---|---|
| Visible lines | 295 of 354 | 338 |
| Hidden lines (not under a visible line) | 251 | 295 |

The differences, checked by eye: OCCT draws seam lines (along a pipe, down a sphere or a
shaft), which are not edges of the part; on lines lying exactly behind others (a box's
back edges seen from the front) the kernels may differ on which copy is hidden, which does
not change the drawing; and OCCT hides two of the four lower edges of a symmetric loft in a
symmetric view, where Nano shows all four, as a check by sampling points along the sight
lines agrees. Nano's lines are exact: edges on their own geometry, silhouettes refined
onto the contour where the normal is square to the view, each switch between visible and
hidden found by bisection. Each ray test is solved exactly, by Newton (damped, with the
doubled step at a touching double root) from seeds on a coarse mesh of the view; a ray
that only passes the surface ends at its closest approach, which shows no crossing is
there.

Building the views found and fixed three bugs in the kernel's ray tests, which every
Boolean's point classification uses: edge boxes missed a curve's extreme sampled exactly
at its turning point (so face boxes were too small and rays skipped those faces), the
distance to a B-spline face jumped sign where its nearest point left a side (losing
crossings near edges), and such jumps were reported as crossings.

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

