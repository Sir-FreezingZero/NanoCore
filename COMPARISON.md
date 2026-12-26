# Nano Kernel vs Open CASCADE

Nano Kernel is about 1/73 the size of Open CASCADE (OCCT), starts 36× faster and uses a
fraction of its memory. It builds more of the test parts, and is faster at the median on
every modelling operation, on meshing, checks, exact mass properties and files. Building
the whole test set takes about a third of OCCT's time. Each kernel reads every STEP file
the other writes. Nano is slower on large imported STEP files, and it lacks a few
less-used OCCT features, text above all.

Measured on 19 December 2026, both kernels in one run on the same machine. The scripts are in `tools/bench/` (`bench_nano.mjs`,
`bench_occt.py`, `extra_nano.mjs`, `extra_occt.py`, `rusage.py`, `knob*.{mjs,py}`,
summarised by `report.py`), `tools/occt_*.py` and `tools/compare_view.py`, so every
number here can be measured again.

---

## Where Nano is better

- **Size: 777 KB against 65.9 MB.** The OCCT libraries that do the same job (modelling,
  meshing, STEP) are 18 shared libraries; Nano is one file. Gzipped, as a browser
  downloads it: 413 KB against 17.9 MB.
- **Start-up:** loading the library takes 22 ms against 791 ms; a whole process that
  loads the kernel and builds a box takes 0.05 s against 1.14 s.
- **Memory:** a process with the kernel loaded and one box built is 49 MB against 275 MB.
  Nano's own working memory peaked at 3.5 MB on the heaviest test part (0.4 MB on a
  typical one). On the two large STEP files the whole process peaked at 154 and 182 MB,
  against OCCT's 362 and 396 MB (re-run 21 December 2026).
- **More parts built:** of 127 test parts, Nano built 126 valid solids and OCCT 118. OCCT
  failed on 8 parts that Nano built (invalid on 4, crashed on 2). Nano built every part
  that OCCT built.
- **Speed:** faster than native OCCT at the median on every modelling operation: shells
  (11×), cuts (6.1×), fillets (6×), chamfers (5×), fuses (4.3×), offsets (2.3×), and on
  meshing (4.4×), validity checks (2.8×), exact mass properties (8.4×), STEP write
  (12.5×), STEP read (10.6×), native save (8.4×) and load (4.7×). Its slowest cases are
  faster too: at the 90th percentile and the maximum, Nano is ahead on every modelling
  operation. Building all the parts both kernels built takes 0.45 s against 1.75 s
  (re-run 20 December 2026; OCCT's figures from 19 December). That is with Nano running
  as WebAssembly and OCCT as native machine code.
- **Watertight meshes:** all 118 meshes are closed, with 0.84× OCCT's triangles, against
  OCCT's 101 (77 open edges), at the same settings (median volume error 7.6e-4 and 5.7e-4; meshes
  measured again 25 December 2026).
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

- **One large imported STEP file is a little slower** in the WebAssembly build: a
  4,121-face robot arm imports in 3.5 s against OCCT's 3.3 s, both measured on 21
  December 2026 (a 10,504-face suspension: 4.8 s against 7.2 s, faster). Native Nano takes 1.5 s and 2.1 s; B-spline evaluation
  dominates these files. Exact mass properties of all the robot arm's solids take 12 s
  against OCCT's 11 s (its default mode: 0.9 s).
- **Mass properties against OCCT's default mode:** close at the median (0.82 against
  0.75 ms) and slower on 60 of 118 parts. Where a part carries long fitted curves or the
  offset of a rolling-ball fillet, Nano integrates them exactly, span by span: a shelled
  filleted tee takes 191 ms against OCCT's default 15 ms (exact mode 94 ms).
- **A few cases are slower:** validity checks on 16 parts, native load on 7, STEP read on
  2 (an imported shelled tee with long fitted curves reads in 0.6 s). Shelling an
  equal-diameter pipe cross, which both kernels fail, takes 4.8 s before Nano reports the
  failure.
- **Hidden-line drawings (optional add-on) are slower:** drawings are not part of the
  core; the separate `nanodraw.js` add-on draws all 354 test views in 81 s against
  OCCT's 14 s (a pipe tee seen from above 5 s against 0.08 s).
- **Fewer features in occasional use:** no IGES (out of scope: STEP and STL only), no text;
  defeaturing is partial (see below).
- **No multithreading:** OCCT can spread Booleans and meshing over several cores; Nano's
  WebAssembly build uses one.
- **Loose real files:** on models from public projects (see "Real models" in NOTES.md) four
  sections that OCCT makes are still refused, all on parts whose own edges miss their faces.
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
| Native save | 118 | 0.08 / 0.21 / 12.3 | 0.70 / 1.62 / 3.9 | 8.4× faster | 1 |
| Native load | 118 | 0.06 / 0.20 / 0.7 | 0.28 / 0.52 / 1.1 | 4.7× faster | 4 |
| STEP write | 118 | 0.38 / 1.33 / 4.4 | 4.57 / 7.95 / 26.9 | 12.5× faster | 0 |
| STEP read | 118 | 1.12 / 5.01 / 278 | 10.93 / 19.72 / 73.5 | 10.6× faster | 1 |
| Validity check | 118 | 0.52 / 1.76 / 5.6 | 1.52 / 3.31 / 14.8 | 2.8× faster | 9 |
| Mesh (0.1 mm, 0.5 rad) | 118 | 0.88 / 3.09 / 12.8 | 3.80 / 8.56 / 32.9 | 4.4× faster | 2 |
| Mass properties (exact) | 118 | 0.84 / 9.36 / 147 | 5.30 / 47.9 / 193 | 8.4× faster | 5 |
| Mass properties (OCCT default) | 118 | 0.84 / 9.36 / 147 | 0.75 / 8.28 / 31.9 | 1.1× faster | 49 |
| Cut | 91 | 0.47 / 3.15 / 23.1 | 3.25 / 13.96 / 143 | 6.1× faster | 1 |
| Fillet | 88 | 0.48 / 5.11 / 11.1 | 3.52 / 13.05 / 63.9 | 6.0× faster | 1 |
| Fuse | 48 | 0.58 / 6.67 / 16.8 | 2.68 / 12.92 / 18.0 | 4.3× faster | 2 |
| Chamfer | 20 | 0.28 / 1.76 / 9.2 | 1.82 / 23.03 / 28.5 | 5.0× faster | 0 |
| Shell | 16 | 0.85 / 10.65 / 10.9 | 8.99 / 35.70 / 36.5 | 11.0× faster | 2 |
| Offset | 3 | 0.92 / 1.52 / 1.5 | 3.23 / 3.47 / 3.5 | 2.3× faster | 0 |

Single-part timings (a knob, best of 5) show OCCT's native speed on simple operations:
3.4× faster than Nano on a bore cut and 3.6× on mass properties; Nano is 1.8× faster at
meshing it and 3.4× faster on an 8-groove cut (43 ms against 146 ms).

## Large STEP files

| | Robot arm (4,121 faces) | | Suspension (10,504 faces) | |
|---|---|---|---|---|
| | Nano | OCCT | Nano | OCCT |
| Import | 3.5 s | 3.3 s | 4.8 s | 7.2 s |
| Valid solids | 60 of 60 | 61 of 61 | 211 of 211 | 202 of 211 |
| Check all solids | 0.6 s | 1.2 s | 1.3 s | 4.1 s |
| Exact mass, all solids | 9.0 s | 10.7 s | 13.3 s | 26.9 s |
| Process memory, peak | 154 MB | 362 MB | 182 MB | 396 MB |
| Kernel memory, peak | 60 MB | not separable | 82 MB | not separable |

(Both kernels re-run on 21 December 2026, one after the other, after the import memory
work; earlier runs on this machine were up to 1.5 times slower for both.)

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
| Mesh volume error (0.1 mm, 0.5 rad), median / max | 5.7e-4 / 1.1e-2 | 7.6e-4 / 1.2e-2 |
| Watertight meshes | 101 (77 open edges in all) | 118 |
| Triangles, all parts | 90,705 | 75,976 |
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
| Library: modelling, mesh and STEP | 65.9 MB (58.1 MB stripped) | 849 KB |
| Same, gzipped | 17.9 MB | 390 KB |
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
| Regular (14) | 13: unify faces, sewing, curve and surface fitting, intersections, bounding box, history, names/colours/assemblies, undo/redo, STL/glTF/OBJ export, STL import, native files, hidden-line views, repair of damaged imports | IGES |
| Occasional (5) | projecting wires, dividing faces by curves, filling surfaces; defeaturing (642 of 1,117 test removals; OCCT 556) | text |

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

## Blends on random CAD-like parts (22 December 2026)

The parts above are ones Nano was developed on. For a fairer look, `tools/cad_gen.py`
makes random parts the way a user would (sketches extruded and turned, pockets, slots,
bosses, ribs, counterbores, tapered blocks), OCCT writes them as STEP, and both kernels
fillet and chamfer the same edges one at a time (`tools/bench/edge_*`). The first run
showed Nano clearly behind; the causes were fixed on set 1 and partly on set 2. Set 3 was
measured before and after, and none of its cases was looked at.

| Set (edges x fillet and chamfer) | OCCT builds | Nano builds | Both | Only OCCT | Only Nano |
|---|---|---|---|---|---|
| 3, untouched (radius 1.5), before | 784 | 635 | 559 | 225 | 76 |
| 3, untouched (radius 1.5), now | 784 | 909 | 729 | 55 | 180 |
| 1 (radius 1), now | 1,583 | 1,831 | 1,549 | 34 | 282 |
| 1, 23 December | 1,583 | 1,882 | 1,559 | 24 | 323 |
| 3, 23 December (its cases now looked at) | 784 | 959 | 749 | 35 | 210 |
| 4, new and untouched (radius 1.5), before 23 December | 808 | 936 | 785 | 23 | 151 |
| 4, new and untouched, 23 December | 808 | 977 | 796 | 12 | 181 |

"Builds" means a valid solid; where only one kernel builds, there is no second opinion on
the shape. Where both build, 96% (set 1), 92% (set 3) and 89% (set 2, radius 2) agree in volume
(within 0.1% of the change). The rest are mostly
conventions: where a fillet runs over a hole's edge OCCT rolls the ball on over that edge
and adds small patches, while Nano keeps one clean fillet, cut by the hole; where an edge
is interrupted OCCT sometimes goes on past the gap. At corners tighter than the fillet
OCCT's corner patch is smooth and Nano's has a crease (OCCT's is the better one).

Shells opened at a face, same parts: Nano builds 26 of 84 on set 3, OCCT none.

**In NanoCAD** (24 December 2026): 43 small models, one for each kind of feature, built by both
kernels. 42 have the same volume, exact and as drawn; a loft from a hexagon to a square pairs
its sides differently (0.3%). Along bends Nano sweeps the curve itself (a bent pipe has 4 faces),
where replicad's OCCT build is given short lines (96 faces). The three example models rebuild
5 to 11 times faster (gear: 0.45 s against 5.0 s, both on a busy two-core machine). On random
shells, seven disagreements were decided by random points: Nano right in all seven.


On 300 random parts with all their finishing steps: both right 100, only Nano 44, only
OCCT 13, different 3, neither 140 (mostly selections in which one edge is impossible).

Two warnings. The median blend on set 3 takes 76 ms, against 33 ms before, and the slowest
13 s: the hard cases are built with several Booleans. And on set 2 OCCT alone builds 71 of
1,540, Nano alone 591 (this set was partly developed on).

Imports: 13 of the 111 STEP files of set 1 were refused or read wrong before (no
hyperbolas or parabolas, two vertices at one point, a torus outline written mirrored);
all are read now.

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

1. Faster large STEP imports in WebAssembly (B-spline basis and surface evaluation are
   half of the time), and faster exact mass properties on faces bounded by long fitted
   pcurves (the robot arm's 12 s).
2. The shells still built by Booleans (a plain pipe tee, a box rounded on every edge).
3. STEP curves written to the model's tolerance, for smaller files.
4. (done 22 December 2026) Repair of damaged imported files and filling surfaces: see
   below.
5. Defeaturing on the faces it still refuses (neighbours that are B-splines or corner
   patches), then text.

Kept as future options, not planned (decided 20 December 2026):
- **Multithreading.** Nano stays single-threaded: it is already faster than OCCT on every
  modelling operation on one core, browser threads need cross-origin isolation that a
  single-file app often cannot get, and threads would cost size and the bit-identical
  results. Where more cores would help (large imports, several drawing views), the app
  can run the kernel in Web Workers. Revisit if users need it.

## Damaged files

124 parts of known volume, their STEP files damaged in 18 ways that real exporters and
translators produce (tools/bench/damage.py; 2,128 files, 22 December 2026). A file counts
when one valid solid of the undamaged volume (to 0.1%) comes back. "Import" is the reader
alone (OCCT's runs ShapeFix); "repair" adds repair() for Nano, sewing + ShapeFix_Shape +
ShapeFix_Solid for OCCT.

| Damage | Files | Nano import | Nano + repair | OCCT read | OCCT + repair |
|---|---|---|---|---|---|
| Outer loop not marked, holes listed first | 124 | 124 | 124 | 123 | 123 |
| Edge direction flags wrong | 124 | 122 | 122 | 114 | 114 |
| An edge missing from a loop | 96 | 96 | 96 | 0 | 0 |
| Edges of a loop out of order | 124 | 122 | 122 | 123 | 123 |
| A flat face missing | 113 | 0 | 113 | 0 | 0 |
| A curved face missing | 117 | 0 | 105 | 0 | 0 |
| A face listed twice | 124 | 124 | 124 | 102 | 117 |
| A third of the faces flipped | 124 | 124 | 124 | 107 | 107 |
| A third of the loop flags wrong | 124 | 124 | 124 | 110 | 110 |
| Round faces without seams | 66 | 65 | 65 | 65 | 65 |
| No 2D curves (most exporters) | 124 | 124 | 124 | 123 | 123 |
| Coordinates rounded to 3 decimals | 124 | 123 | 123 | 121 | 121 |
| Whole shell inside out | 124 | 124 | 124 | 106 | 106 |
| No shared edges | 124 | 0 | 124 | 0 | 123 |
| No shared edges, corners off by 1e-4 | 124 | 0 | 122 | 0 | 111 |
| No shared edges, corners off by 5e-3 | 124 | 0 | 122 | 0 | 106 |
| Tiny stray edges | 124 | 124 | 124 | 119 | 123 |
| Vertices off their curves by 1e-3 | 124 | 124 | 124 | 88 | 88 |
| **All** | 2128 | 1520 | 2107 | 1301 | 1660 |

Neither kernel returns every failure as an error: a valid solid of the wrong volume comes
back from Nano for 5 files, from OCCT for 67. Those 5 openings fit more than one surface: a
45 degree chamfer's edges are also a fillet's (3), and the inside of a free-form face is not
in its boundary (2). The missing free-form fillets of branches and slanted holes (7 files)
are reported as not closed rather than guessed.
The damage is synthetic: it covers the kinds listed, not every real broken file.

## Filling surfaces

`fill` against BRepOffsetAPI_MakeFilling: a four-sided opening in a known surface, tangent
to the faces round it (the bilinear one: boundary alone), 11 x 9 units. Greatest distance of
the new face from the true one, and time:

| Surface | Nano | OCCT |
|---|---|---|
| Saddle x^2 - y^2 | 1.0e-5, 16 ms | 3.9e-4, 9 ms |
| Dome | 9.9e-6, 21 ms | 1.7e-4, 10 ms |
| Cubic x^3 - 3xy^2 | 3.3e-4, 29 ms | 2.1e-2, 19 ms |
| Bilinear, no tangency given | 2.0e-3, 36 ms | 8.7e-4, 7 ms |

Openings whose edges lie on a plane, cylinder, sphere, cone or torus get that surface
exactly from Nano (volumes equal to 1e-9 in the tests); OCCT always fits a B-spline.
Nano's free-form fill needs an opening that is seen whole from one side (no closed bands).

## Working on imported parts

53 STEP files of public projects opened in NanoCAD with either kernel (OCCT as replicad's
opencascade.js), up to four flat faces each extruded by a twentieth of the part's size, joined
and cut (26 December 2026; one core, WebAssembly):

| | Nano | OCCT |
|---|---|---|
| Opening the files | 32 s | 163 s |
| The 287 steps both were asked | 35 s | 526 s |
| Steps refused | 7 | 41 |

On 201 steps both change the volume by the same to 0.2 %; on 38 they do not (not all looked into).
Natively, every flat face of the parts extruded: 62 of 2,642 steps fail.
Deleting faces: 3 of 373 took more than 5 s (the worst 69 s), all without a healing.

## Defeaturing

Each curved face of 124 parts removed on its own (1,117 cases), from OCCT's STEP exports
of the battery parts (22 December 2026). A removal counts for OCCT only when it changes the
part (BRepAlgoAPI_Defeaturing often reports success and returns the input unchanged), and
for Nano only when the result is valid and none of the removed faces is left in it:

| | Cases |
|---|---|
| Both heal | 530 |
| Only OCCT heals | 26 |
| Only Nano heals | 105 |
| Neither | 456 |

Nano heals 642 (26 December 2026; the table: 22 December), OCCT 556. Where both heal, the volumes agree to 1e-4 on 472 of 530; the
others are mostly corner patches between fillets and two chamfers meeting, whose healed
shape is not unique.

Of the 26 only OCCT heals, most have no sensible answer: a tee's whole main pipe removed
(OCCT returns a part of 0.03 mm^3 in one case), or the wall of a hole removed but not the
fillet round it. "Neither" is mostly the same kind: a shaft's or flange's outside.

Time (wasm, 1,117 cases): about 95 s in all.

## Hidden-line views

Drawings are an optional add-on (`nanodraw.js`), outside the core. Both kernels read OCCT's STEP exports of the 118 parts and drew front, top and isometric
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

