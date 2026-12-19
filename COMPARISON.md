# Nano Kernel vs Open CASCADE

Nano Kernel is about 1/75 the size of Open CASCADE (OCCT) and uses a small fraction of its
memory. It builds more of the test parts and is faster on Booleans, fillets, chamfers, shells,
offsets, meshing, mass properties and files, and builds the whole test set in less than
half OCCT's time. It lacks a few less-used OCCT features: hidden-line drawings, IGES and
others.

Measured on 11 December 2026; operation timings and total build time again on 12 December. The scripts are in `tools/bench/`, `tools/occt_*.py` and
`tools/compare_view.py`, so every number here can be measured again.

---

## Where Nano is better

- **Size: 847 KB against 65.9 MB.** The OCCT libraries that do the same job (modelling,
  meshing, STEP) are 18 shared libraries; Nano is one file. Gzipped, as a browser
  downloads it: 367 KB against 17.9 MB.
- **Memory:** Nano's own working memory peaked at 5.9 MB on the heaviest test part (0.5 MB
  on a typical one). OCCT's process used 269 MB just to load, before modelling anything.
- **More parts built:** of 126 test parts, Nano built 125 valid solids and OCCT 118. OCCT
  failed on 7 parts that Nano built (invalid on 2 of them, crashed on 2). Nano built every
  part that OCCT built.
- **Speed:** faster than native OCCT at the median on Booleans (2.4×), fillets (8.5×),
  chamfers (8×), shells (13×), offsets (4×), meshing (4×), validity checks (2.4×), mass
  properties (8×), STEP write (15×), STEP read (13×) and native saves (17×). Building
  all the parts both kernels built takes 0.98 s against 2.18 s. That is with Nano running
  as WebAssembly and OCCT as native machine code.
- **Large messy STEP imports:** on a 4,121-face robot arm and a 10,504-face suspension,
  every remaining per-solid difference from OCCT was traced to OCCT. On the suspension,
  202 of 211 solids agree within 0.1%, and the other 9 are solids OCCT itself reports
  invalid. On the robot arm, all solids agree with OCCT's exact mode within 1.4e-5, except
  where OCCT splits a valid shell, leaves windows untrimmed or trims 8 tilted cylinder
  faces short. Nano's results agree with its own fine meshes.
- **IGES import:** trimmed-surface files are sewn into solids, with cavities found. B-rep
  files are imported as they are. On 14 OCCT-written models, each matches its STEP import,
  typically to 1e-11. B-rep IGES is often faster than OCCT's reader (11752: 306 ms against
  752 ms; Schenkel 41 ms against 242 ms). OCCT is still faster on some trimmed-surface files
  (Ventilator: 1975 ms against 804 ms for OCCT's read and sew).
- **Exact mass properties:** Nano's volumes are accurate to about 1e-9. OCCT's default
  integration, the one most apps call, was off by up to 1e-6 on these parts; its exact
  mode is 8× slower than Nano.
- **Runs anywhere:** one wasm file in any browser or Node, no install, no native builds.
  Results are bit-identical on every machine, because Nano does its own math instead of
  using each platform's library.
- **Smaller native files:** Nano's save files are 27% of OCCT's binary format at the
  median, and the same shape always gives the same bytes.
- **Simpler API for a web app:** shapes are numbers, operations never change their
  inputs, failures are all-or-nothing, and undo/redo is built in.

## Where Nano is worse

- **A few shells are slower:** a plain pipe tee (36 ms against 3.5 ms) and a box rounded
  on every edge, open where its top meets the rounds tangentially (86 ms against 11 ms).
  Shelling an equal-diameter pipe cross, which both kernels fail, takes 4.8 s before Nano
  reports the failure.
- **Mass properties on some curved parts are slower:** where a part carries long fitted
  curves or the offset of a rolling-ball fillet, Nano integrates them exactly, span by
  span, and stays slower than OCCT's default integration: a pipe tee 14 ms against 1.2 ms,
  a shelled filleted tee 260 ms against 14 ms. Over the 118 parts Nano is faster at the
  median (0.78 against 1.04 ms) and slower on 39.
- **Fewer features in regular and occasional use:** no hidden-line views for 2D
  drawings, no IGES export, no text, no projecting wires onto shapes, no n-sided
  filling surfaces, no defeaturing. Repair of messy imports is narrower than OCCT's full
  ShapeFix set.
- **No multithreading:** OCCT can spread Booleans and meshing over several cores; Nano's
  WebAssembly build uses one.
- **Maturity:** OCCT has decades of use in production. Nano's testing is broad, with 127
  realistic parts, 2,340 random parts and real STEP files, but it is new.

---

## Speed

Median time per operation on the parts both kernels built. OCCT 8.0.1 ran natively
through its Python bindings; Nano ran as WebAssembly in Node 22. The machine had 2 Intel
Xeon cores at 2.1 GHz.

| Operation | Parts | Nano (ms) | OCCT (ms) | Nano is |
|---|---|---|---|---|
| Native save | 118 | 0.12 | 1.98 | 17× faster |
| STEP write | 118 | 0.34 | 5.07 | 15× faster |
| STEP read | 118 | 1.03 | 13.57 | 13× faster |
| Mass properties (exact) | 118 | 0.85 | 7.15 | 8.4× faster |
| Mesh (0.1 mm, 0.5 rad) | 118 | 1.19 | 4.88 | 4.1× faster, with 1.4× the triangles in total |
| Fuse | 48 | 1.32 | 3.35 | 2.5× faster |
| Cut | 91 | 1.75 | 4.15 | 2.4× faster |
| Validity check | 118 | 0.80 | 1.95 | 2.4× faster |
| Shell | 16 | 0.83 | 11.01 | 13× faster; 3.4× faster in total |
| Fillet | 88 | 0.53 | 4.57 | 8.5× faster |
| Chamfer | 20 | 0.28 | 2.33 | 8.2× faster |
| Offset | 3 | 0.98 | 4.2 | 4.3× faster |

Single-part timings (a knob, best of 5) show OCCT's native speed on simple operations:
10–12× faster than Nano on a bore cut, meshing and mass properties, and about equal on an
8-hole groove cut (195 ms OCCT, 178 ms Nano). Native Nano runs 1.6–2.4× faster than its
WebAssembly build.

## Memory

| Measure | OCCT | Nano |
|---|---|---|
| Runtime alone (Python / Node) | 13 MB | 34 MB |
| Kernel loaded, one box built | 269 MB | 48 MB |
| Peak over all 127 parts (whole process) | 319 MB | 133 MB |
| Kernel working memory, typical part | not separable | 0.5 MB |
| Kernel working memory, largest part | not separable | 5.9 MB |

OCCT's figure is mostly its libraries and Python bindings mapped into memory; a C++ app
linking OCCT directly would carry less, but still tens of megabytes. Nano's process figure
is mostly Node itself and JavaScript-side data such as meshes and STEP text. WebAssembly
memory grows but never shrinks; the most Nano reserved during the run was 30 MB.

## CPU

| Measure (full run) | OCCT | Nano |
|---|---|---|
| CPU time, user + system | 9.8 s | 21.9 s |
| Loading the library | 1.0 s | 0.06 s |
| Cores used | 1 (parallel mode off) | 1 |

## File sizes

| What | OCCT | Nano |
|---|---|---|
| Library: modelling, mesh and STEP | 65.9 MB (58.1 MB stripped) | 772 KB |
| Same, gzipped | 17.9 MB | 332 KB |
| STEP files, 118 parts | 7.90 MB | 7.02 MB (74% of OCCT's at the median, smaller on 99) |
| Native files, 118 parts | 9.88 MB text, 7.37 MB binary | 2.44 MB (27% of OCCT's binary at the median) |

## Capabilities

The list covers what OCCT-based CAD tools (CadQuery, FreeCAD's Part workbench) put in front
of users. Viewer code is left out: a web app draws with its own renderer.

| Use | Nano has | Missing |
|---|---|---|
| Everyday (21 features) | All 21: primitives, extrude, revolve, loft, sweep, Booleans, section, split, constant and variable fillets, chamfers, shell, offset, thicken, draft, transforms and patterns, topology building, mass properties, distance and ray queries, validity check, meshing, STEP, sketch offset, sketch fillet and chamfer | none |
| Regular (14) | 11, plus one in part: unify faces, sewing, curve and surface fitting, intersections, bounding box, history, names/colours/assemblies, undo/redo, STL/glTF/OBJ export, STL import, native files; repair (partial) | hidden-line views, IGES |
| Occasional (4) | none | text, projecting wires, filling surfaces, defeaturing |

Counting everyday and regular use (35 features), Nano covers 32.5, or 93%. Adding
hidden-line views and IGES would make 34.5 (99%).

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
| Only Nano built it | 7: five fillets (OCCT crashed on two; on two box–cylinder unions its result was invalid, with spikes), a rounded enclosure shell (OCCT's result was invalid with no cavity), an inward bracket offset |
| Only OCCT built it | 0 |
| Both failed | 1: an equal-diameter pipe cross shelled |

Among 2,340 random parts, Nano also builds three shells that OCCT cannot. A small number
that OCCT builds fail in Nano: mostly fillets on tori, plus a few sphere shells and blend
cases.

## What would close the gaps

1. The shells still built by Booleans (the two shells above).
3. Hidden-line views for drawings (OCCT's HLRBRep).
4. IGES write (read is done).
5. STEP curves written to the model's tolerance, for smaller files.
6. Broader repair of messy imported files.
7. Occasional features as needed: text, wire projection, filling surfaces, defeaturing.

Items 3 and 4 take everyday and regular coverage past 95%.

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

