# Nano Kernel: Notes

## Multi-feature and stacked-feature test parts (2026-12-06, after M8)

**18 new test parts**, 9 multi-feature (independent features on one base: mounting plate, pillow block, flanged hub with keyway, manifold block drilled on three axes, heat sink, enclosure, connecting rod, ball knob, angle bracket) and 9 stacked-feature (each feature built on the previous ones: tiered bosses, stepped tower with a ball, pocket in a pocket with a pin, holes drilled into a fillet, a boss on a filleted block, a block and boss shelled as one, a three-tier cake with chamfers and bolt circles through one and two tiers, a cylinder/cone/cylinder/ball pin with groove, cross hole and flat, a mirrored U channel). Up to 7 steps each.
- One description, two builders: tests/parts/parts.json (steps: base / fuse / cut / common / fillet / chamfer / hollow / mirror; tools box, cyl, cone, sphere, torus, prism, polar and grid patterns; edges and faces picked by bounding-box regions); tests/parts/parts.mjs builds them with the kernel (used by the JS test and the demo), tools/occt_parts.py builds the same steps in OCCT.
- Checks: tests/js/parts.test.mjs (valid, one solid, STEP export; pin_stack's volume against an independent integral of its exact cross sections, 4.7e-11); tools/occt_parts.py (volume and area against OCCT, face/edge counts, the kernel's STEP files read by OCCT); tools/mesh_check.mjs (display mesh against the faces); demo groups "Multi-feature parts" and "Stacked-feature parts" with six-view sheets (reports/demo-<part>-views.png), all looked at; tests/m9_parts.rs holds the smallest failing case of every fault below.
- **Result**: all 18 valid; against OCCT (its adaptive integration, eps 1e-12) volume and area within 1.1e-8, 16 of 18 within 1e-11; face and edge counts equal on all 18; every STEP file valid in OCCT with the kernel's volume. The 1.1e-8 (pin_stack) is OCCT's: the independent integral agrees with the kernel to 4.7e-11. OCCT's default (non-adaptive) GProp was off by up to 3.2e-6 on these parts (radial cross hole r 10 / r 3: exact 15148.911980937 by quadrature, kernel 15148.911980951, OCCT default 15148.932337).

- **Size** (reports/size-m9.txt): package 581,490 bytes (nano.wasm 568,733 + nano.js 12,757), +11,497 over M8; headroom 418,510 to the limit, 318,510 to the target. Module budgets: step still over (118,448 / 115,000, as at M8); runtime back under (a second sort instantiation had pushed it to 32,459). Full run reports/test-m9.txt: 84 native tests, every JS test, all OCCT checks as at M8 plus the parts sections.

### Faults the parts found (7 of 18 failed at first), all fixed
- **Small closed intersection loops missed** (every radial cross hole: pillow block oil hole, ball knob, pin stack, drilled fillet, manifold block): the tracer's seed grid covered the whole face (a 50 mm cylinder in 8 rows) and a 4 mm loop fell between rows. The grid is now clipped to the faces' overlap box (with the callers' 2% margin: a box ending exactly at the faces' edges left branch ends next to the edge-hit vertices, i.e. tiny edges), and a second grid sized from the other surface's radius adds seeds; seeds on curves already traced are used up (by distance to the traced segments, not points), so existing results stand (a denser first grid split a fillet's section at a tangent point, which broke a tangent-chain fillet).
- **Closed traced branch split at one vertex** ran past its B-spline's end (the edge extrapolated the curve): the branch is fitted again to start at that vertex (as many points as the original fit; 4x as many gave 1025-pole curves that OCCT's STEP reader mis-handled).
- **Overlapping tools in one Boolean** (bore + keyway; three boxes gave 4000 for 4320): where a section curve of two arguments crosses a face of a third inside all three faces, no edge passes, so no vertex was made and the curves could not split each other. All branches are now computed first, these triple points made vertices, then the branches cut.
- **Loop walking at tangent vertices** (hole touching both rims of an annulus): departure directions from chords at equal parameter fractions are identical for any two circles (equal turned angles); now chords of equal 2D length, which see the curvature.
- **Holes assigned by octagons**: loop polygons had 8 points per edge, so a whole-circle rim was an octagon and a hole near the rim fell outside it and was dropped; arcs are sampled by angle (128 per turn).
- **Checker false self-intersections** where two curves touch: their chords cross ~0.1 mm from the touching point. Each chord crossing is now confirmed on the true curves (closest approach), and the coincidence test runs at the true contact.
- **Concave blends left split faces** (pocket corners: 27 faces vs OCCT 23): the fill tool's end faces lie in the solid's own faces; they are merged with them (unification restricted to faces of the tools; history mapped through the merge).
- **Mesher meshed a face as its own hole** (manifold block: the X-hole wall, cut by the Y-hole, showed as a dark patch through the Y-hole): a 1e-7 boundary segment could not be recovered by flips, and the inside/outside flood leaked through it and inverted the face. Points within 1e-8 of the face's size are merged, and if a constraint is still missing each triangle is classified by its own ray parity. Plus a refinement step: triangles more than 1.5x the deflection off the surface along the normal get a point (3 rounds, each kept only if it lowers the worst deviation; a first version measured the full distance to the surface point at the uv centroid, which includes a tangential offset, and made a cone worse).

### Open
- (fixed, see "Meshing speed") Tessellation benchmark "10 tori" was over its host threshold (about 28 ms vs 25); now ~16.5 ms.
- Traced intersection curves keep many poles (409 for a 4 mm loop) because the fit targets 1e-9 relative.
- Demo: edges on curved faces (the pillow block's oil-hole rim) looked dashed where the tessellated face rose above the line: fixed with a polygon offset on the face pass (screenshot reports/demo-pillow_block.png).

## Status after milestone 8 (2026-12-06): final report

**Milestone 8 complete**: names and colours as kernel attributes; STEP names, colours and assembly trees on import and export (XCAF level, checked both ways with OCCT); glTF 2.0 binary and OBJ/MTL export with per-face colours; variable-radius fillets (linear law and OCCT's law) with an exact blend surface; intersection-engine fixes for bounded NURBS found on the way; the demo gained coloured assemblies, an assembly tree, variable fillets, glTF/STEP downloads and opening a STEP file, checked by screenshots.

### Against the targets
| Target | Result |
|---|---|
| >= 95% of the capability checklist, verified by tests | **91 / 91 rows Done (100%)**, 0 Partial (CAPABILITIES.md; evidence per row) |
| Package < 1,000,000 bytes (aim <= 900,000) | **569,993 B** (nano.wasm 557,236 + nano.js 12,757); headroom 430,007 to the limit, 330,007 to the aim; gzip 244,527 (after the robustness fixes; 536,745 B before) (reports/size-m8b.txt) |
| >= 30 real-world models matching OCCT | **37 / 39** files import with OCCT's solid/face counts and volume/area (35 within 1e-6, 2 within the file's tolerance band), all valid; plus 4 assembly files whose XCAF trees (names, solid and face colours) OCCT reads identically from our re-exports |
| Evidence as raw test output | reports/test-m8b.txt (native tests, OCCT checks M3-M8, large models, JS tests on the shipped package, benchmarks), reports/size-m8b.txt |

| Measure | Value |
|---|---|
| vs OCCT (M8, tools/occt_m8.py) | RWGltf_CafReader reads our GLB: 5620 triangles (= kernel), the 4 colours exactly; OBJ checked by an independent parser (this OCP build has no OBJ reader); XCAF trees of as1 (28 nodes), two_color_cube, red_cube_blue_cylinder, box_sides identical after our re-export; a 'Stand' assembly built in code read back with all names and colours; 3 variable fillets vs BRepFilletAPI_MakeFillet.Add(r1, r2, E) on the same edge: volume within 3.2e-9, area within 1.9e-9, same 7 faces (OCCT's own blend is an approximation: it differs from the exact section integral by 1.6e-9) |
| Analytic | variable fillets: removed volume = (1 - pi/4) * integral of r(s)^2 (circle sections), 5 single cases 2.1e-10 .. 1.5e-9 and two fillets on one box 1.5e-9 (the section curves where the end faces cut the blend are fitted to 1e-9) |
| Memory / time | 100-feature model peak heap 1.78 MB (< 16 MB), 1086 ms host; 10-feature rebuild 9.2 ms host median; benchmark thresholds all met; variable fillet 25-60 ms host, two on one box ~400 ms in the browser (mass properties of the fitted trims dominate) |
| Tests | native 23 suites pass (new: m8_io, m8_step x2, m8_fillet x2, m8_robust); JS M1-M8 pass on the shipped package; OCCT checks M3 48/48, M4 11/11, M5 6/6, M6 17/17, M7, M8 5/5 + XCAF 4/4 + fillets 3/3 |

### Milestone 8 decisions and findings
- **Attributes** (name, RGBA colour) live in the store as an append-only table keyed by shape, part of every mark, so undo/redo, transforms (copied through the image map), native files (format v2, an attribute section) and STEP all carry them. A face's own colour overrides its solid's.
- **STEP XCAF**: names from PRODUCT via PRODUCT_DEFINITION(_FORMATION); colours by walking STYLED_ITEM / OVER_RIDING_STYLED_ITEM down to COLOUR_RGB or a pre-defined colour (curve styles skipped); assemblies as nested named compounds. Export writes one product per assembly node (NAUO, CDSR, placed SHAPE_REPRESENTATION_RELATIONSHIP) and, in AP214, the presentation chain down to MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION. Compounds were numbered post-order in native files (a nested compound read failed before).
- **glTF / OBJ** reuse the tessellator: one primitive / group per colour, colours converted sRGB -> linear for glTF's baseColorFactor (OCCT reads them back exactly), JSON numbers written finite-safe.
- **Variable fillet = exact rational Bezier patch**: OCCT's evolving fillet puts a circle of radius r(s) in every plane normal to the spine. With r of degree <= 3 the surface E(s) + r(s) U(theta) is a quadratic x cubic rational Bezier patch (U the unit arc about the ball-centre offset), so the blend is exact. OCCT's `Add(r1, r2, E)` is not linear: measured from its results the law is r0 + (r1 - r0)(3t + 12t^2 - 8t^3)/7 (cubic, end slopes 3/7 of the linear one; fitted residual 8e-8); `law: 'occt'` reproduces it, 'linear' is the default. The tool (patch, two planar strips, two end caps sharing edges) is removed by one Boolean cut.
- **Intersection engine fixes for bounded NURBS** (found by the fillet; full suites re-run, no regression):
  - point projection sampled a NURBS over +-1e9 when asked for an unbounded search (extrapolation): now clamped to the domain;
  - the signed distance of a point whose foot clamps to the patch boundary was the normal component only, so every point on the tangent-plane extension counted as ON: it is now the full distance there;
  - sign changes of that distance away from the surface (across the extension) are rejected as hits, and trace seeds must lie on both surfaces;
  - Boolean face/face boxes no longer extend NURBS faces past their domain, and a traced branch that leaves the box ends exactly on the box side (Newton along the side) instead of at a bisected uv midpoint;
  - the Newton polish of tangential roots only keeps steps that do not increase |h| (a one-sided kink had moved a contact by 2.5e-4 and split the touched edge);
  - shells are oriented in the Boolean with the coarse volume sign (was full mass properties: 2x faster on NURBS-heavy results).
- **Demo**: per-face colours from the attributes (a face's own, else the nearest coloured ancestor's), an assembly tree with colour swatches, glTF / STEP / native downloads, opening a local STEP file. Screenshots (as1, stand, varfillet) checked: a first version mapped triangle ranges as index ranges and scrambled the colours; the variable-fillet scene showed 13/19/8 in wasm vs 12/18/8 native, which led to the tangential-root fix above.

### Robustness fixes on the two large files (KR600 robot, RC buggy suspension)
Diagnosed solid by solid and face by face against OCCT (new tools/step_extract.py cuts a solid or face out of a file); every fix has a fixture in tests/models/regress and a check in tests/m8_robust.rs.
- **Edges through a sphere's pole** (a meridian great circle): split at the pole for every face of the shell, so the loop gets a junction there; KR600's hemispherical faces were inverted (area 3.3x, two solids half their volume). Now exact (1.8e-12; OCCT is 3.3e-6 off).
- **Sphere faces bounded only by holes** (a band between two caps): the sphere's natural boundary becomes the outer loop, the seam in a gap between the holes (exact area, 1.3e-9; OCCT 3.7e-5 off).
- **Unclamped closed B-splines** (periodic-form knots, end rows not equal): closure detected by evaluating the iso curves at both domain ends; such faces had no seam and lost or doubled area. Seams on them take the iso curve inside the domain.
- **Helical B-spline surfaces** (threads): the first projection of a pcurve used a 12x12 seed grid and could land on the next turn (edge tolerance 18 mm): a coarse grid, then a dense one (two seeds per knot span) when the result is off the curve, and a dense search again when the distance jumps between samples.
- **Seams that crossed the face's own loops**: cap seams (loop to pole) take the first vertex whose iso line crosses nothing, else a slanted seam to the pole; band seams (between two wrapping loops) require an iso line clear of every loop and hole; when no vertex pair qualifies the loops are split at a clear parameter. **Edge splits** are global: the face asks for them, they are made, and the faces of the shell that already used the edge are rebuilt with the pieces.
- **Torus bands** go to the material side (B on A's left), not always upwards (the inner half of a tube was taken for the outer).
- **Seam used also by two other faces** (an edge used 4 times in the file): the face gets a private copy of its seam, so the shell stays manifold (OCCT accepts the file).
- **Validity on dirty data**: wire crossings within the file's uncertainty of a vertex raise that vertex's tolerance (as shape healing does); two edges leaving a vertex in a cusp that stay within tolerance of each other up to their crossing are coincident, not crossing; degenerate edges are checked within their vertex's tolerance; vertices of seams and poles cover their distance to the surface. The crossing search uses a grid (it was O(n^2)).
- **Results**: KR600 now imports **valid** (OCCT valid), was invalid in 7 solids; RC buggy: 2 invalid solids left, both invalid in OCCT too (was 23). Import 1.7 s and 3.1 s (OCCT 12.8 s and 37.9 s). Volume/area still differ from OCCT by 1.9e-2 / 3.0e-3 (KR600) and 9.1e-3 / 1.1e-3 (RC): (1) one KR600 shell holds the same 10 faces twice, which OCCT's healing turns into a second solid with two invented end faces; (2) OCCT's own face integrals on these files are off: checked face by face against an independent quadrature or OCCT's own fine triangulation, ours agree and OCCT's GProp differs by up to 2.8e-3 (30997, 30998, 32141, 29907, 89073, 90690); (3) OCCT splits some faces (C0 surfaces), so face counts differ (4121/4123, 10504/10665).
- **Six-view review of every demo scene** (tools/demo_check.mjs, 33 sheets): two display faults fixed in the demo renderer: (1) the overlay (rays, hits, distance lines) was drawn without depth testing, so hits on a top face showed through the part in the bottom view; now the parts behind the model are drawn faint and the rest in full; (2) faces turned away from the key light fell to 25% brightness, as dark as the edge lines, so edges between them vanished (square-to-circle loft, draft, cone from the top); the floor is now 36% plus a small headlight term. Checked and not faults: the lines across the lens, Steinmetz and coplanar-fuse faces are real edges (periodic faces split at their seam, coplanar faces left split), and OCCT's results have the same topology (2/3/3 and 20/32/14; Steinmetz 5/8/5 against our 4/7/5); the flange meshes are watertight (no open, doubled or degenerate triangle edges); a one-pixel break in the flange's rim outline in the back view is line anti-aliasing at that canvas size (absent at 1000x640 and 1300x800).

### Known issues (open)
- KR600's duplicated-face shell (one solid where OCCT heals two: a defect of the file, whose shell lists the same 10 faces twice) and RC buggy's two solids that OCCT also rejects. (pythonocc__11752's exported face: fixed, see M3 round trips 48/48.)
- Variable fillets: one straight convex edge between two planar faces per call (curved edges or faces: Unsupported); the end faces must lie within the tool's overshoot (a quarter of the edge length).
- Distance queries are box-pruned element pairs (Limit beyond 4M pairs); topology-preserving offsets/drafts; loft edge counts; fillet/chamfer scope and sewing T-junctions as before.
- runtime 95% and io 79% of their budgets (io raised to 25 KB from bool).

## Status after milestone 7 (2026-12-06)

**Milestone 7 complete**: minimum distance between shapes, closest point, ray casting, adjacency and lineage queries, the native file format, redo, and STL export (binary and ASCII); exposed in the wasm API and JS; the demo gained distance and ray scenes, click-to-pick by ray casting, and STL / native downloads, checked by screenshots.

| Measure | Value |
|---|---|
| Checklist Done | 85 / 91 (93.4%), 1 Partial (was 79) |
| Package | 506,760 B (nano.wasm 494,726 + nano.js 12,034); limit headroom 493,240; target headroom 393,240; gzip 218,026. query 26.9 KB, io (STL + native read entry) 12.8 KB, lineage (incl. native write) 6.0 KB, topo (undo/redo) 23.2 KB |
| vs OCCT | 12 distance pairs: BRepExtrema_DistShapeShape agrees within 7.6e-12 (the kernel matches the analytic values to 2e-15; OCCT's own error is the difference); 6 rays: identical hit lists from IntCurvesFace_ShapeIntersector; OCCT's STL reader reads our 4 files with identical triangle counts and volumes |
| Native files | 10 shapes incl. 3 imported STEP models: bit-identical volume/area, tags, re-saved bytes; 0.7 KB (torus) to 26 KB (lens); write/read < 0.1 ms; damaged files rejected (checksum) with the store untouched |
| Memory / time | 100-feature model peak heap 1.78 MB, 1.44 s; 10-feature rebuild 11.8 ms (host); distance queries 0.1-1.8 ms (host) |
| Tests | native 20 suites pass (new: m7_query x3, m7_io x3); JS M1-M7 pass; OCCT checks M3 48/48, M4 11/11, M5 6/6, M6 17/17, M7 distances/rays/STL |

### Milestone 7 decisions and findings
- **Distance by element pairs**: vertices, edges and faces of both shapes; pairs visited in order of bounding-box gap and cut off by the best distance so far; each pair starts from its three closest sample pairs and is refined by damped Gauss-Newton on the parameters of both elements. A face result counts only strictly inside the face and an edge result only inside its range, so a closest point on a boundary is reported on the edge or vertex (as OCCT does). A shape inside a solid is at distance 0 (OCCT's inner solution).
- **Rays** reuse line/surface roots and the in-face classifier of the Booleans; the demo's picking is one ray per click.
- **Native format = the shape subgraph**, written in traversal order and read back through the ordinary constructors, so a file is validated like any input and lands in any store; exact f64 numbers and lineage tags (kept in a fresh store, shifted otherwise), deterministic bytes, FNV-1a checksum (a flipped bit in a coordinate was accepted before the checksum: found by the corruption test).
- **Redo** keeps what an undo removes (arena tails plus pcurve links of older edges) and puts it back while the store is unchanged; every new operation clears it. Internal error recovery keeps using the non-saving rollback.
- Budgets rebalanced: isect 140 -> 100 KB (the whole engine uses 33 KB), query +15 KB, step +25 KB for M8's names, colors and assemblies.

### Known issues (open)
- KR600 and RC_Buggy (from M3).
- Distance pairs are all candidate element pairs (box-pruned): fine for models up to a few thousand elements; a hierarchy would be needed for very large models (Limit error beyond 4M pairs).
- From M6: topology-preserving offsets/drafts; loft edge counts; many-span sweeps are slow to integrate/tessellate.
- Fillet/chamfer scope, sewing T-junctions as before; variable-radius fillets not implemented (M8).
- `step` at 73% of its rebalanced budget.

### Next steps (milestone 8: remaining capabilities, robustness, final size optimization)
1. Variable-radius fillets (linear law along a straight edge: a ruled/conical blend from the 2D section at both ends; general laws by sweeping the section).
2. STEP names, colors and assembly structure (XCAF: PRODUCT names, STYLED_ITEM colours, NAUO tree) on import and export.
3. glTF 2.0 (binary .glb) and OBJ export from the tessellation, with per-face colours.
4. Robustness pass on the open issues (KR600, RC_Buggy), final size optimization (twiggy top contributors), and the final report against all targets.

## Status after milestone 6 (2026-12-06)

**Milestone 6 complete**: lofts (ruled, smooth), sweeps (Frenet, fixed, guide curve), offsets (arc and intersection joins), hollow solids, thickening, draft, linear and circular patterns, curve and surface interpolation/approximation, and face unification; all exposed in the wasm API and JS, with nine new demo scenes checked by screenshots.

| Measure | Value |
|---|---|
| Checklist Done | 79 / 91 (86.8%), 3 Partial (was 65) |
| Package | 466,158 B (nano.wasm 455,417 + nano.js 10,741); limit headroom 533,842; target headroom 433,842; gzip 202,136. offset (now offsets + sweeps + lofts) 59.6 KB (79% of 75 KB after rebalancing), build 42.4 KB (71%), step 83.8 KB (93%: watch) |
| vs OCCT (same inputs, tools/occt_m6.py) | 16 operations: 15 same face count; 11 volume within 1.3e-12 (ruled loft, offsets incl. arc joins on box/cylinder/filleted box/L-block, hollow box and cup, drafts, thicken), pipe 2.3e-10, fixed sweep 3.6e-12; OCCT's smooth loft (5.9e-4), square-circle loft (1.6e-3, 7 faces vs 6) and helix pipe (1.4e-6) are its own approximations: ours match the analytic values |
| Independent check | 17 results exported to STEP: OCCT reads all valid, volume within 4e-9 |
| Analytic | Steiner formula (box rolling-ball offset) 2e-15; tube theorem V = A L for a Frenet pipe 2e-10 and a 4-turn spring 4.4e-9; Pappus; frustums from ruled lofts, guided taper and drafts 1e-15; smooth loft through quadratic radii exact; hollow box/cup exact |
| Memory / time | 100-feature model peak heap 1.78 MB, 1.38 s; 10-feature rebuild 10.5 ms (host). Wasm: box arc offset 437 ms (one 21-tool fillet), hollow box 0.6 ms, draft 0.2 ms, pipe sweep 1.8 ms, 4-turn spring 15 ms (mass properties 280 ms, tessellation 380 ms) |
| Tests | native 18 suites pass (new: m6_sweep x3, m6_offset x4, m6_pattern, fit unit tests); JS M1-M6 pass; OCCT checks M3 48/48, M4 11/11, M5 6/6, M6 17/17 |

### Milestone 6 decisions and findings
- **One skinning routine for lofts and sweeps**: section curves are made compatible exactly (lines and conics as homogeneous B-splines, then degree elevation, knot merging and trimming by collocation at Greville points: no special-purpose algorithms, 1e-15) and interpolated along v in homogeneous coordinates, so every section is an exact iso curve. Sweeps are skinning through exact images of the profile under the moving frame; stations are doubled per spine knot interval until the control net is within approx/2 of the exact sweep at every mid-station. C0 joints at the spine's knots: a cubic spline spine's Frenet frame is only piecewise smooth, and one C2 interpolation across it needed 20,225 poles where joints need 961.
- **Exact fast paths**: a straight spine is an extrusion, a circular one (Frenet) a revolution, so the pipe's bend is a torus.
- **One resurfacing engine for offsets, hollow solids, thickening and draft**: new surfaces per face (exact offsets of planes, cylinders, cones, spheres, tori, offset surfaces otherwise), vertices by Gauss-Newton with minimum-norm steps on the distance functions, edges by the intersection engine or, where both faces move together (seams, free edges, tangent junctions), as the image of the edge's pcurve (exact line/circle detection, else a fit with the same parameter) so pcurves carry over. Arc joins are fillets of radius |d| on the edges where the offset faces separate: the rolling-ball offset, OCCT's result face for face.
- **Faces on one surface are merged first** (`unify`, ShapeUpgrade_UnifySameDomain for faces): Boolean results split coplanar faces, and an offset of split faces would move the split edges inconsistently.
- **Precision of tangent contacts** (affects every Boolean): two grazing crossings closer than the tolerance band are now one tangential contact placed at the extremum of the distance (secant on grad F . C'), not at one of the rounded crossings. The cylinder-torus rim junction moved by 3.7e-8; volumes of filleted rims went from ~1e-9 to 1e-14 (fixes the M5 known issue; M5 tests tightened to 1e-12).
- **Mass properties**: Gauss segments are cut at pcurve knots and where pcurves cross surface knots (rational circles had 4e-5 errors on lofted caps); untrimmed B-spline faces (lofts, sweeps) use tensor Gauss over knot cells, rational directions split, polynomial ones one cell each: the spring's mass properties went from 287 to 78 ms (host).
- **Tessellation fix found by screenshot**: a pipe showed dark wedges: faces straight in one direction got no interior points and Delaunay fans crossed the tube. Grid rows are now at most 6x the curved direction's step apart.
- **Draft sign convention** matches OCCT (verified by building the same drafts there).
- Budgets rebalanced: sweep shares the offset budget (75 KB), api 45 -> 20 KB (exports are attributed to their modules), runtime +5 KB from reserve.

### Known issues (open)
- KR600 and RC_Buggy (from M3).
- Offsets, hollow solids and drafts keep the topology: a face that would vanish, or a vertex where more than three offset faces do not meet in one point, gives an error (OCCT changes the topology there). Draft supports planes and cylinders along the pull direction. Thickening needs open shells that are smooth across internal edges.
- Lofts need equal edge counts (except a single closed circle/ellipse, which is split); no point sections or guide rails. OCCT splits a circle against a square differently (7 faces vs our 6).
- Sweeps: one guide curve (turn + uniform scale); corners in the spine are only meaningful with fixed orientation. Many-span spines give many-span surfaces: a 5-turn spring has 9 x 1201 poles; mass properties 280 ms and tessellation 380 ms in wasm.
- Fillet/chamfer scope and sewing T-junctions as in M5. Variable-radius fillets not implemented (planned M8).
- `step` at 93% of its budget.

### Next steps (milestone 7: queries, history/lineage, serialization, STL)
1. Shape-level minimum distance (BRepExtrema) and closest point: candidate pairs by bounding boxes, then point/curve/surface projections from the intersection engine.
2. Ray casting against shapes (line/surface roots + in-face classification, which exist).
3. Native serialization format (table-driven: geometry already flattens to typed number records) with round trip of geometry, topology, tolerances and lineage; redo by replaying recorded operations (undo exists).
4. STL export (binary/ASCII) from the tessellation.
5. Persistent lineage queries across chains of operations.

## Status after milestone 5 (2026-12-06)

**Milestone 5 complete**: fillets (constant radius), chamfers (two distances; distance and angle), shape transforms (translate, rotate, uniform scale, mirror), validity checking to OCCT's level, healing (sewing, wire gap fixing); all exposed in the wasm API and JS, with demo scenes checked by screenshots.

| Measure | Value |
|---|---|
| Checklist Done | 65 / 91 (71.4%), 3 Partial (was 55) |
| Package | 370,482 B (nano.wasm 361,052 + nano.js 9,430); limit headroom 629,518; target headroom 529,518; gzip 159,846. blend 32.7 KB (47% of budget), heal 13.2 KB (29%), build 41.1 KB (69%), step 84.0 KB (93%: watch) |
| vs OCCT (same inputs) | fillet_box, small_fillet: F/E/V 26/56/24 identical, volume/area within 3e-14; chamfer_box: 26/48/24 identical, volume 1.4e-15 (native and JS) |
| Independent check | 6 results (all-edge fillet and chamfer, rim fillet, concave fillet, mirrored and scaled results) exported to STEP: OCCT valid, volume within 5e-14; M3 round trips now 48/48 (11752 fixed) |
| Analytic | all-edge fillet and chamfer at 10 sizes each (0.01 .. 9) on a 20x30x40 box vs closed form: 20/20 within 1e-9; single edge, unequal and angled chamfers, mitre, rim (torus/cone), concave L-block, hole rim, plate outline (tangent chain): <= 1e-8 |
| Transforms | 8 shapes x 6 transforms (incl. mirror, scale 0.1 and 2.5): valid, volume/area/centre exact to 1e-9 |
| Healing | 6 shapes (box .. 26-face filleted cube) exploded into loose faces sew back into valid solids, exactly and with 1e-5 gaps; gap fixing merges and bridges |
| Memory / time | 100-feature model peak heap 1.78 MB, 1.39 s; 10-feature rebuild 10.8 ms (host); fillet of all 12 cube edges 420 ms in wasm (one 21-argument Boolean) |
| Tests | native 15 suites all pass (new: m5_xform, m5_blend x3, m5_heal x3); JS M1-M5 pass; OCCT checks M3 48/48, M4 11/11, M5 6/6 |

### Milestone 5 decisions and findings
- **Fillets and chamfers by composition**: a per-edge 2D section problem (faces become lines/circles across a straight edge or in the meridian of a circular one; offsets meet at the ball centre) gives an exact tool solid (extruded or revolved); spherical corner tools (corner polyhedron minus the ball) and tetrahedral chamfer corners where three convex planar faces have all edges treated; one multi-tool Boolean applies them. The result matches OCCT's topology exactly on its reference models.
- **Tangent chains are propagated** (as OCCT does) and tools meeting at a smooth junction end exactly on the plane normal to the tangent: a fillet stopping inside a smooth outline left visible notches (found by screenshot).
- **Robustness found by a size sweep**: fillets failed at 2.5, 3.5, 4, 5, 6 but not at 3: near-tangent contacts were only resolved to sqrt(eps). Fixes: grazing roots flagged tangent (|grad F . C'| < 1e-3 |C'|), tangent hits and edge-on-surface crossings merged within 100x tolerance, tangential curve/curve meetings snapped to end points, plane-sphere "circles" thinner than the tolerance treated as point contacts. Now 20/20 sizes.
- **Booleans**: n-ary selection (a tool face inside another tool is internal), merged pcurves lifted from the original's own parameter at the traversal start (closed edges) and given seam pairs, degenerate edges moved onto merged pole vertices, branches cut at every vertex on them.
- **Validity**: self-intersecting / intersecting wires (tolerance aware, half-open sign test so crossings at sample points count once), small edges, inside-out solids. The new check exposed the open 11752 import issue; the reader's fitted seam is now the shortest one crossing neither loop (any period copy), which fixed it.
- **Transforms**: similarity maps keep exact types; a reflection reverses wires (when the uv map flips orientation) or flips the face (when it does not), so pcurves stay counter-clockwise and solids outward.
- A `debug` cargo feature keeps diagnostics of failed operations for tests; not in the release build.

### Known issues (open)
- KR600 and RC_Buggy (from M3).
- Fillet/chamfer scope: straight edges between planes or cylinders parallel to the edge, circular edges between coaxial surfaces of revolution; corner blends only at convex trihedral corners of planar faces with all edges treated (two treated edges give a mitre); concave edges may not meet other treated edges except along a tangent chain; others return Unsupported. Variable-radius fillets are not implemented (Tier 2 row).
- Sewing does not split edges at T-junctions.
- Torus faces bounded by partial arcs integrate to ~1e-9 relative (tests use 1e-8 there). [fixed in M6: tangent contacts are now exact]
- `step` is at 93% of its budget.

### Next steps (milestone 6: sweeps, lofts, shell, thicken, offset, draft, patterns)
1. Offset surfaces of analytic types exactly (plane/cylinder/sphere/cone/torus), NURBS approximately; offset of a solid's faces + intersection of neighbours (the Boolean face rebuild) -> shell (hollow) and thicken.
2. Sweep along a path (pipe) with exact cylinders/tori for line/arc paths, NURBS otherwise; loft through sections (ruled and smooth).
3. Draft angle on faces (rotate planes about the neutral line); linear and circular patterns as transforms + one general fuse.
4. Compare with OCCT's sweep_pipe, loft, thin_wall references.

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
- From M3: KR600 and RC_Buggy (file defects). pythonocc__11752's export face is fixed.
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
- **(fixed) pythonocc__11752 export, 1 of 1018 faces**: a cylinder band with a notch whose reader-fitted seam runs along the notch top. Our checker and our re-import accept it; OCCT's BRepCheck reports the wire as not closed in 2D (a gap of one period). Fix: place the fitted seam away from boundary edges (choose the seam u from the largest uv gap in the loop).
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

## Fuzzing against OCCT (differential) and API robustness fuzzing

Tools: `tools/fuzz_gen.py SEED N OUT [--blends] [--no-torus]` (random CSG parts: grid mode
puts features on a 2.5 grid for coincidences and tangencies, free mode is generic),
`tools/fuzz_run.mjs`, `tools/occt_fuzz.py` (classes ok / empty / occt-bad / gap / FAIL;
an invalid kernel result is always FAIL; OCCT results with an odd edge, or an empty or
mismatched volume that an independent Monte Carlo estimate (point membership against the
primitives, no Booleans) refutes, are occt-bad), `tools/fuzz_shrink.mjs` (step removal),
`tools/api_fuzz.mjs SEED CALLS` (every public method with NaN, infinities, bad sizes, stale
and wrong-kind handles, wrong JS types, random file bytes).

State at this commit: seeds 1-5 (780 parts): 774 match OCCT (volume and area to 1e-6,
solid count), 4 where OCCT's own result is wrong (Monte Carlo / closed form side with
the kernel), 2 FAIL (f5_26, f5_146: a torus tangent to a face along a circle with the
contact passing a second tangency or a box edge at the same point - triple degeneracies).
API fuzz seeds 1-8 x 20,000 calls: no traps, no hangs.

Kernel faults fixed (regressions in tests/m9_fuzz.rs, 15 cases):
- projection onto a closed B-spline stuck at its start (Newton retried from the other end)
- split_poles lost later degenerate edges (index not advanced after inserts)
- tracer reversing at a tangential contact (legs now end at the critical point of G,
  found by Newton on grad G = 0); open branches ending on a contact get the vertex at
  both ends
- two crossings within one sample interval reported as one tangent root (signed valley
  search); tangent roots before the second / after the last sample
- loop walk: a departure along the arrival's own tangent (within 1e-3 rad, the position
  error of a tangential vertex) ordered by bending
- faces sampled on a contact line classified ON (other interior points confirm);
  exact near-boundary point-in-face test on the true pcurve; lenient ON test for
  coincidence
- vertex tolerances raised to their edges' when Boolean splits create edges
- tracer steps capped at a quarter of the box (long steps jumped across thin boxes)
API: blob allocation failure is OutOfMemory (not a trap); fitting validates degree and
point count; classify and blend validate handles; meshing has per-face boundary and
per-mesh edge point budgets (Limit) and thins the denser grid direction first.

### Blend fuzzing (seed 11, 100 parts with fillets, chamfers, hollows, mirrors)

Fuzz blend steps now carry `optional` selections (an empty selection skips the step in
both kernels; before, most cases had no reference). The comparator treats an invalid
OCCT intermediate step as no reference. Result: 65 match OCCT, 24 OCCT-side failures,
3 gaps (Unsupported), 7 clean kernel errors where OCCT succeeds, 0 invalid solids.
Fixed: Booleans, fillets, chamfers, hollow and thicken check their result's shells and
fail cleanly instead of returning an open or non-manifold solid (Store::closed_op);
unify no longer merges faces across a seam (the loop jumped a period); offset pcurves
are placed in the period of the old ones; inward hollows keep the open faces in place
(moving them by +t turned short edges inside out). Open: hollows whose offset changes
the topology (a tangency that becomes two crossings, an edge shorter than the wall, a
section through a pole moving off it) and a mirror fuse of an oblique torus crossing the
mirror plane (plane and both tori share one traced curve) - all clean errors.

### Second blend seed (12) and follow-ups

- Fillet on an edge standing out of a face (f12_3): the convex tool ran 2r past the end
  and grooved the face; it now stops where the solid continues past the end (exact for a
  face normal to the edge, Unsupported otherwise), and its end cap merges into that face
  (13 faces, OCCT 13; volume to 3.8e-14).
- Sections too small for the seed grid (f12_43: an oblique torus clipping a box corner
  over 0.04): the faces' edge crossings of the other face seed the tracer (after the grid,
  and only where the surfaces cross), and a branch whose chords pass two of them is kept
  even when its long steps leave no point inside the box.
- Offset topology changes (an edge the offset turns inside out) report Unsupported.
- Comparator: an OCCT hollow that leaves the volume unchanged (MakeThickSolid giving back
  its input) is no reference; nor is an invalid OCCT intermediate step.
- Module budgets rebalanced (isect 100,000 -> 90,000, step 115,000 -> 125,000; sum still
  900,000); no module is over.

Fuzz state at this commit: CSG seeds 1-5 (780 parts) 771 match OCCT, 7 OCCT-side, 2 clean
errors (f5_26, f5_146: torus triple tangencies); blend seeds 11-12 (200 parts) 133 match,
60 without an OCCT reference, 4 gaps (Unsupported), 2 clean errors (mirror fuses where
plane and tools share one curve or line), 0 invalid results anywhere.

### Meshing speed (tori benchmark)

Profiled (callgrind): a third of the time on curved faces went to the interior grid's
point-in-face test (every loop edge per point) and boundary clearance test (every boundary
segment per point). Both now go row by row: the loops' crossings of each grid row, sorted,
give the winding number by a sweep (the same half-open rule as mass::inside_uv; identical
grids, 22,464 triangles before and after), and each row tests only the boundary segments
within the clearance of it. 10 tori: ~16.5 ms (target 25; ~30 ms before, alternating
builds on the same machine); 1000-face model A ~12 ms. All parts' meshes within 2x the
deflection of their faces (tools/mesh_check.mjs); screenshots unchanged.

### CSG seed 6 and follow-ups

- Traced sections near a cone's apex (f6_68): the refinement's exact points can be
  non-finite there; fit_refined drops non-finite and repeated points.
- Loop walk: departures in the same direction to within 1e-4 rad (fitted curves leaving a
  tangential junction together; f6_160, where four sections meet on a torus) are ordered
  by the longer chords; before only within 1e-9. This also fixed f5_26 and the mirror fuse
  f11_97.
- Comparator: the Monte Carlo referee takes ten times the points when undecided; solid
  count disagreements with different volumes are refereed too (f6_150: OCCT's cut removed
  nothing and split the part in 3; ours removes the cylinder's 417 and gives 2 solids,
  Monte Carlo agreeing). f6_112 stays flagged: OCCT's second step is off by 21 (Monte Carlo
  with 1.6M points: 5141.6 +- 1.3, ours 5143.0, OCCT 5122.0), but the final volumes are
  too close for the referee's box.

Fuzz state: CSG seeds 1-6 (980 parts) 967 match OCCT, 11 OCCT-side, 1 OCCT-wrong-but-
unrefereed (f6_112), 1 clean error (f5_146); blend seeds 11-12 134 match, 4 gaps, 1 clean
error (f12_42); API fuzz 10 seeds x 20,000 calls clean; 0 invalid results anywhere.

### CSG seed 7

- Loop walk: arms continuing straight on through a tangential junction (a torus touching
  a box face along a circle that also touches the face's edge, f7_168) are tied within
  1e-3 rad and ordered by the longer chords: the fitted section up to the junction left
  it 1.2e-4 rad to the wrong side. Elsewhere the tie stays 1e-4.
- Check: two edges bounding a lens (meeting tangentially at both ends, f7_118) - the
  crossing near one end is judged against the nearer shared vertex.
- Open: f3_20, f3_160 (tori; also failing before these changes), f7_90.

### Everyday fillets, chamfers and shells (blend seed 22, no tori)

- A fillet or chamfer ending against a wall went 2r on into it: the end test probed a
  point on the continuation of a face (on the boundary, so not "inside"). The probe now
  sits a little way into the removed region (along the faces' inward bisector).
- Ends against an oblique planar wall: the extended tool is trimmed by the wall's plane
  (before: silently wrong, then Unsupported). Matches OCCT to 1e-10 for leans both ways.
- Concave fillets meeting at a corner (boss bases, pocket floors), exact at any angles
  (the first versions held only for square corners):
  - Outside corners (two fills, the third edge untreated): the material lies under both
    extended fillets. Each fill is extended past the corner by
    reach (1 + |cos phi|) / sin phi and cut by the region in front of the other edge's
    two faces and over its fillet. This also trims a fill where a drafted wall leans
    away. Inside corners: the union of the fills.
  - Three concave fillets at a pocket corner: ball centres lie in
    C = {n_i.p >= d_i + r}. A filled point's nearest centre is the apex c (the corner
    piece), on an edge ray of C (the edge fills, which start on the plane through c
    normal to their edge), or on a face of C (swept). So the corner piece is the cone
    through c bounded by the planes spanned by two face normals each, within the pocket,
    less the ball at c: the convex corner's construction.
  - A concave fill ending on a face that is not square to its edge (a slanted pocket
    wall reaching the top) goes on through it and is trimmed by that face's plane.
  - Before: the parallelepiped cell, the mitre of two section prisms and perpendicular
    ends were exact only for square faces. The sliver faces they left (f22_67) and the
    errors that cancelled in centrally symmetric pockets are gone.
  - Battery tools/corners_defs.json, 9 parts (oblique and slanted pockets, triangular
    pockets, oblique, drafted and L-shaped bosses, hollows with oblique pockets): all
    match OCCT in volume and area. Three concave chamfers at a corner stay Unsupported.
  - The offsets' gap fills use the same corners (the switch that turned them off is
    gone).
- Boolean meeting points carry their own uncertainty instead of a tuned radius (was 100
  x tol for tangential hits and edge crossings). Near a contact the gap grows as
  g(s) = sin(theta) s + dk s^2 / 2. With the entities known to e (their tolerances), the
  meeting is known out to 2e / (sin(theta) + sqrt(sin(theta)^2 + 2 e dk)) along it: e /
  sin(theta) when crossing, sqrt(2 e / dk) when tangential (isect::contact_band, with
  band_curve_surf and band_curve_curve). An existing vertex is the meeting only if it lies
  within that band and on both entities within their tolerances, and the edges are split
  at that vertex's own parameters (so vertex tolerances no longer grow to cover the
  distance). Fixes CSG seed 3 part 20 (torus; now OCCT's volume); f5_26 loses two split
  faces; nothing else changed.
- Convex blends on a pocket's rim (two treated convex straight edges at a reflex vertex):
  the removal lies under both extended blends, as the material does at a concave outside
  corner. Each tool goes on past the corner (reach (1 + |cos phi|) / sin phi) and is cut
  by the material side of the other edge's blend (the same construction). Before, the
  tools stopped on planes normal to their edges, leaving a spike of material at each
  corner (2 (5/6 - pi/4) r^3 per square corner short). Square, oblique, triangular and
  drafted pocket rims (tools/corners_defs.json k10-k13) match OCCT, except the drafted
  rim chamfer, where ours equals the closed form (the frustum of the chamfer planes'
  hole sides) to 1e-11 and OCCT is off by 6e-7. Fixes f24_99 (now OCCT's volume).
- Boolean piece registry: a closed piece (both ends one vertex: a full circle) matched to
  a registered one took the registered direction unconditionally; its direction now comes
  from the two curves' tangents at the match point. A mirror image reverses closed cap
  circles, so the mirrored cap's loop came out wound backwards (f24_84, Topology; now
  OCCT's volume). Nothing else changed on any seed.
- Unify merges faces on the same cylinder, cone, sphere or torus held by different
  surface objects (another frame: origin moved along the axis, another x direction),
  as it did for planes only. The faces' pcurves are computed on the reference surface;
  no merge across an edge along either surface's seam (within the edge's tolerance in
  space); a merged face that fails the face check leaves the faces as they were. Blend
  results lose the extra face each mitred corner left (the other tool's cut leaves a
  piece of this fillet's cylinder on its own surface object): oblique/drafted boss bases
  and pocket rims now have OCCT's face counts. Seeds: only face counts fell (f22_90,
  f22_120, f24_141, f11_26, f12_27, f12_28), volumes and areas unchanged.
- Concave fills ending on a face not square to their edge (a plane normal to a straight
  edge; a plane through the axis of a circular one) go on past the end and keep the side
  of that face's surface the edge is on: a half-space for a plane, the bounded primitive
  for a cylinder, cone, sphere or torus (blend::side_of); other surfaces Unsupported.
  Before: curved end faces were Unsupported for straight fills, and circular fills always
  stopped on a radial plane (an exposed end cap; f22_102 now equals OCCT). Changed hollow
  results f22_10, f22_72, f22_98, f11_92, f12_36 checked by tools/mc_hollow.mjs: no
  disagreeing samples.
- A blend that reaches other geometry is refused (Unsupported, info 7): the tool's
  section with the solid must lie on the faces at the edge's two ends (its own faces and
  the faces its extensions pass through); a section curve on any other face means the
  blend would cut or fill other geometry (a wall thinner than the radius, a feature in
  its way). f24_52 (r 2 on a 0.5 wall's corner; ours and OCCT's results differed, both
  meaningless) is now refused; no other result changed.
- Threshold audit, status. Done: the 100 x tol merge radius (above); the loop walk's
  angle windows; the ellipse projection; the concave-corner switch. Not yet done: the
  10 x tol windows on section branches (a vertex on a branch, a point inside a face),
  about 50 in boolean.rs. Replacing them with derived bounds (the branch's measured fit
  deviation + tol + the vertex's own uncertainty) was tried and showed that these
  windows absorb errors the producers do not report:
  - curve_curve crossings are found to within tol in distance, not in position (off up
    to ~1.5 x tol);
  - the end of an overlap is estimated by a foot-point search (off ~1e-7) where it is
    exactly an end vertex of one curve;
  - section branches clipped near a sphere's pole end ~1.5e-7 off the pole vertex.
  The fix is systematic: each producer reports its own position error (or refines its
  result to the least gap, then measures the band there, as isect's meet_band attempt
  did), then the windows become sums of reported errors. Patching the failing cases one
  by one would be the band-aid pattern ruled out, so the windows stay until that rework.
  Attempt patches kept outside the repository; findings recorded here.
- Sewing splits an edge where another face's vertex lies inside it (T-junction), so
  coincident pieces pair. A corner piece's arc against a tool's seam-split arc no longer
  leaves the merged tools open.
- A fillet or chamfer whose contact line leaves its face (a strip narrower than the
  blend's reach; faces joined across seams or coplanar splits count as one) is refused
  (Unsupported, info 6). Before, it was built on the strip's extended plane, past the
  solid (f12_67), or a gap fill carved through a 0.006-high step face (f22_67). OCCT fails
  on both too. Overflowing onto the next face is not implemented.
- Hollows checked against their definition by Monte Carlo (tools/mc_hollow.mjs: in the
  solid and within t of the faces kept; at an opened face's rim the wall ends flush, as
  in CAD): f12_27, f12_28, f22_10, f22_72, f22_86, f22_91 have no disagreeing samples.
  OCCT's MakeThickSolid fails on all six.
- Hollow: the search box of a re-intersected edge is sized from eight projected samples
  of the old edge (a hole's offset curve is larger than the old one); the chosen branch
  must pass near all of them.
- Known, clean errors: shelling a dome centred on a side face (sphere poles on the
  boundary circle move off it: a topology change), a cup with a radial through-hole
  (OCCT's result is invalid too).

### Everyday parts battery (tools/everyday_defs.json)

30 parts built the way a CAD user builds them (filleted and chamfered boxes and cylinders,
plates with holes, L brackets, counterbores, countersinks, slots, bosses, shells, tee
pipes, ribs, pockets, a stepped shaft, a flange, an enclosure), compared with OCCT:
`node tools/fuzz_run.mjs tools/everyday_defs.json DIR; python3 tools/occt_fuzz.py
tools/everyday_defs.json DIR`. Now 26 match OCCT, 2 OCCT-side failures, 2 gaps
(a fillet along a tee's saddle curve; convex and concave fillets meeting at a vertex).

- Blend selections skip what is not an edge between two faces: seams, poles, and edges
  between faces tangent along them (coplanar faces a Boolean left apart); tangent-chain
  growth skips them too (a cylinder's both ends; every edge of an L bracket; a half-round
  end's whole top).
- Boolean: sections running along existing edges are those edges' pieces. Section
  branches are now found before the edges are cut; a vertex where two branches cross
  (or a branch crosses a third argument's face) also splits every edge of the faces
  involved that passes through it, so the edge and the section along it end at the same
  vertices and the piece registry makes them one piece. This replaced a filter that
  dropped section pieces lying along both faces' boundaries (a slot's tangential fillet
  tools; a part fused with its mirror image through a tilted cone, where the two cones'
  section conics cross on the mirror plane). No result changed on any seed or battery;
  test `fuse_with_mirror_image_through_a_tilted_cone` fails without the split.
- Loop walk: curves leaving a node are ordered where they leave a disc around it, grown
  (doubling, from the node's tolerance) until every two exits, the arrival's included,
  are further apart than the curves' and vertex's tolerances; curves that never part are
  the same within tolerance. This replaced chord directions at two fixed lengths with
  1e-4/1e-3 angle tie windows. Fixes CSG seed 1 part 114 (torus groove, sphere, drill:
  was NotClosed, now OCCT's volume); no other result changed.
- Point-to-circle/ellipse projection is exact: the foot-point condition is a quartic in
  tan(t/2), whose real roots are isolated between its derivatives' roots (inside twice
  Cauchy's bound) and bisected to the last bit; the foot is the nearest of those in range,
  t = PI and the ends. This replaced samples scaled by the axis ratio (capped at 128x).
  Test `ellipse_projection_is_exact` (ratios up to 70000:1, arcs, off-plane points).
- Pocket corners with three concave fillets: spherical corner.

### Fillet every edge (mixed corners)

- Where a convex and two concave treated edges meet (or the reverse) at a vertex of three
  edges, the blend runs in two stages: every treated edge of the odd kind first (a
  pocket's concave edges, a boss's convex ones), then the rest, found again in the result
  as the edges along them; tangent chains pick up the new arcs. Pocket, box boss and notch
  with every edge filleted match OCCT to 1e-10 (same face counts).
- Edges are taken in walk order along their chains; a cut with many tools flush in one
  face that fails (an imprint missed, the face dropped) is retried with the tools in the
  other order.
- A vertex's degree leaves out seams and edges between coplanar faces.
- Battery now: 32 of 37 match OCCT, 3 OCCT-side, 2 gaps (tee saddle; a selection taking
  part of a straight edge), 0 failures.

### Free-form fillets (src/rollball.rs)

- Fillets along edges that are neither straight nor circles of constant section (a tee's
  saddle, a boss on a shaft, a hole through a pipe wall, angled holes and bosses: closed
  chains between two faces) by the rolling ball: sections solved by Newton on both
  surfaces (centre in the edge's normal plane; at a vertex on a face's seam, the contact
  on the seam so it can be cut back), a rational surface through the sections (exact arcs
  at the stations, stations doubled until the midway sections are within 1e-6 of the
  part's size), then the two faces trimmed to the contact curves and the fillet faces
  inserted (no Boolean: the tangential contacts are never intersected). The stations run
  along the whole chain's parameter between the vertex sections' own positions.
- Checked against the exact ball-centre curve of a tee: within 5e-7; OCCT's B-spline
  fillet there is up to 6e-4 off (mean -1.8e-4: its volume 2e-3 relative of the fillet
  larger). The comparator takes OCCT results with fillet B-spline faces within 2e-5.
- tools/freeform_defs.json: 8 free-form parts, 8 match OCCT within its approximation.

### Long thin ellipses

- A plane nearly along a cylinder (a hole tilted almost parallel to a face it grazes)
  cuts it in an ellipse hundreds of times longer than wide. Projection onto it (32
  samples, then Newton) started at an end, where the distance has a maximum, and stayed:
  the hit vertices were not found on the branch and the face's opening was lost. Samples
  now scale with the ratio of the axes (up to 128 x 32). Fixed f1_143 and f2_191.

### Planes through a cone's apex (CSG seed 23)

- Exact: the generators in the plane (two, one tangent, or the apex alone), each ending
  at the apex on the cone's own nappe. Tangency is judged by how near |C/R| is to 1 (a
  chamfer plane meeting its cone along a generator: acos near 1 turned rounding into two
  lines 1e-8 apart, which broke the mounting plate's chamfer). Two line branches' crossing
  is solved exactly (the general search left a second vertex beside the apex: f6_68).
- f23_164: OCCT's area is 200 pi too large (the hole's two disc faces kept inside a box
  whose faces the hole is tangent to); the volume agrees and ours is the closed form.
- CSG seed 23 (no tori): 199/200, the other OCCT's.

### Chamfer distances on curved faces: chords (blend seed 24)

- On a face curved across the edge (a sphere's), OCCT measures a chamfer's distance as
  the straight distance from the edge, not along the face: a hemisphere's rim with d 1
  removes 30.8013938 (chord, OCCT 30.80142) vs 30.7882017 (arc). Ours now uses chords.
- f24_38 stays apart by 4e-7 in volume: the corners where two chamfers along a sphere's
  circles meet beside a straight edge are built differently (both valid).

### Feature battery (tools/features_defs.json)

The part language now has revolve and loft tools and an offset step (tests/parts/parts.mjs,
tools/occt_parts.py). 13 parts: pulleys (with a keyway), a flanged bushing with a polar
hole pattern, a knob with a fillet, a half revolution, a revolution about x with a cross
hole, ruled and smooth lofts (frustum, twisted, three sections, a hollow duct), offsets.
11 match OCCT; on the other two OCCT's offset gives no solid and ours equal the closed
forms exactly (an L bracket shrunk by 1: 5298.0088514; a plate with two holes grown by 1:
13105.9137978).

### Root causes instead of workarounds (1): tool order in a blend's cut

The reverse-order retry of a blend's cut is gone. Its causes:
- Consecutive tools of a tangent chain (a straight edge's cylinder and the next arc's
  torus) are tangent along the circle where they meet; as separate Boolean arguments that
  singular intersection was traced near its singular points to ~sqrt(tol), and the
  vertices it made depended on the order. Now each chain's tools are one solid: the caps
  they share (two where the chain closes into a ring) are dropped and the rest sewn
  (blend::merge_chains); history per edge by its own tool's surfaces. Faster too (the
  notch with every edge filleted: 1.5 s -> 0.13 s) and closer to OCCT (4e-13).
- Tangential meetings of two curves were located only to ~sqrt(eps) (the distance is
  quadratic there): now at the root of psi(t) = (unit a' - unit b').n (tangents parallel;
  a simple root where the curvatures differ), and where that root lies beyond a curve's
  end, at that end (replaces the snap to an end within 2% of the curve's length).

### Seams along section lines; plane triangulation (blend seed 22 parts 146, 148; 12/42)

- A periodic face whose seam coincides with a section line (a cylinder whose seam lies on
  a mirror plane, fused with its image): pieces lying on the seam iso-line (tested at the
  piece's middle, where |S_u| is not 0 at a pole) get both lifts; each piece's pcurve is
  lifted next to its own midpoint projected onto the original edge (not its start, which
  fails at poles), and a lift is chosen by lying within half a period of that anchor
  (boolean::on_seam_iso, pc_lift). f22_146, f22_148, f12_42: Topology -> valid; 148 and
  12_42 match OCCT, 146 (OCCT invalid) agrees with a Monte Carlo referee with mirror
  support (13485 +- 50 over 260k points vs 13566.3).
- Mesh constraint recovery could cycle: picking any flippable edge crossing a constraint
  could flip the same quad's diagonal back and forth until the 100k guard (NotConverged).
  Now Sloan's queue: crossing edges collected once; a non-convex one, or a new diagonal
  that still crosses, goes to the back; a full pass without a flip (a point on the
  constraint) leaves it to the parity fallback. Also no full rescan per flip.
- Lawson legalisation flipped on the incircle sign alone; next to the far super-triangle
  corners that sign can be wrong and a non-convex quad was flipped (an inverted sliver,
  then an unrecoverable constraint and open mesh edges). Flips now require a strictly
  convex quad (always true in exact arithmetic for an illegal edge).
- orient() is evaluated on the points in a canonical order and signed by the permutation,
  so it is exactly antisymmetric: a point on an edge is never outside both triangles
  (planar face of f22_46: point location failed, Internal).
- Mesh sweep (every saved fuzz part tessellated at 0.01/0.3, edges welded by global id,
  mesh vs B-rep volume): seed 22 went from 15 NotConverged + 1 Internal to none. Left:
  f22_106, a sliver solid where a section curve has high-order tangency with a straight
  edge and a sample lies 2.4e-9 across it (within tolerance): that constraint is left to
  the parity fallback, a gap below tolerance. Edges used by four faces (edge contact, e.g.
  a torus tangent to a face along a circle) and zero-length one-sided segments (near-
  coincident samples merged in one face only) are legitimate, not gaps.

### Face boundaries that cross themselves in (u, v) (mesh::untangle)

Edges are sampled once (shared by both faces), then each face's (u, v) boundary is
triangulated. Where two boundary curves of a face meet tangentially the polygon could
cross itself, and cdt then lost a constraint: open mesh edges, sometimes a whole straight
edge (open length 25 to 60 on parts whose gap is 1e-9). Two causes, two remedies, before
any face is triangulated:
- Curves meeting tangentially sampled at different rates (a circle touching a larger one
  from inside: the larger one's chords cut across the smaller one near the tangent
  point). Where chords of a face's boundary cross, the longer one is halved in its own
  edge (so both faces keep the same samples); up to 12 rounds. Chords whose ends are one
  point (cdt's merge distance, or the entities' tolerance) do not count, nor pairs of
  chords that are whole straight pcurves (they cannot cross in a valid face, and skipping
  them keeps polyhedral parts at their old speed: a sweep over all chords cost model A
  14 -> 25 ms in wasm; a uniform grid was worse on star-shaped boundaries).
- Chords that only cross within tolerance (a flat tangency: a section curve weaving about
  a straight edge by 1e-9; an edge ending within its vertex's tolerance): halving cannot
  part them. The end of one chord lying across the other is moved back across it in that
  face's (u, v) only; its 3D point, and the samples shared with the neighbour face, stay.
  The moves are an alternative the triangulation decides on: a face is triangulated as
  sampled, and only if cdt leaves constraints missing is it redone with the moves, kept if
  fewer are missing. (Judging by a count of crossings and near-touches was not enough:
  on f3_104, a torus touching a plane along a circle, the moves lowered the count but
  left a straight edge of length 20 unrecoverable.)
The triangulation reuses untangle's uses and (u, v) samples instead of evaluating them
again. On the 54 fuzz parts that had open mesh edges: total open length 488 -> 52, 33 ->
17 parts (f11_40: 38 open edges -> what lies within its tangent vertex's tolerance).
Left: straight edges of length 5 to 15 on f11_64, f6_112, f2_118, f3_94, f3_46, f7_186,
where a curve's samples lie on the straight edge itself (a torus touching a plane along a
circle: no crossing to remove; cdt would have to split the constraint at those points,
and the faces then meet along the edge without shared points).

### Unify on periodic surfaces: lifts of taken-over edges, loops by (u, v) (f22_102)

heal::unify_sel merges faces of one domain onto a reference surface. Two faults when that
surface is periodic:
- Edges coming from faces on another surface had no pcurve on the reference surface and
  got one at the principal lift (pcurve::compute): a fillet's contact line on a torus
  whose face spans u 0..2pi, v -2pi..0 landed at u -2.2, v 0.7, one period off in both.
  The face's area integral and (u, v) box were wrong (the fillet's volume 12423.38 vs
  OCCT 12515.97) and the next Boolean's loop walk could not close the loop (Topology).
  Now each missing pcurve is lifted to start where the use before it ends, walking from a
  use whose pcurve was there (lift_missing); an edge met twice gets its second lift.
- Loops were chained by vertex, and on a periodic surface a chain closes on its vertex
  after going once round a period: the torus face's rectangle (two seam meridians and
  the edges along v -2pi and v 0) became four wires, each with zero (u, v) area (invalid:
  bad loop orientation). Chains open in (u, v) are now joined end to start (join_uv).
f22_102 matches OCCT (fillet 12515.966990515 vs ...715; result 9723.622152361 vs
...633, two solids). Elsewhere: unify now also merges faces it had to leave (f11_26,
f12_27, f12_28: same volumes, fewer faces); every other fuzz part and battery unchanged.

### Tracing: closure by the step, duplicate branches (f2_120)

A torus touching the faces of a box (its tube tangent to the plane y = 0 along a circle),
intersected with the same box twice: the second time NotClosed. The plane z = 15 / torus
section came back as the true closed curve (length 31.1) and an open branch of parameter
length 1764: a trace on the plane (no periodic runaway guard there) whose steps, grown to
a quarter of the box, passed the seed with neither end near it, and went round 57 times
to the step limit. Its "crossings" with the real branch cut the section into pieces that
matched none of the input's edges (the same curve from the first common), so the shell
had free edges. Closure now tests whether the step passes the seed (its foot on the
step in (u, v) and in space). The same curve was also traced twice from two seeds (a
known seed is claimed only within 0.05 grid cells of the polyline, and chords sag more):
after fitting, a branch lying on a kept one is dropped, and one it covers replaced.
Now valid and equal to OCCT (6126.312118692 vs ...671, three solids) both times.
Still failing in this family: f2_140, f3_160, f5_146, f7_90, f24_74 (f3_160: the plane
y = 0 touches the second torus at its inner equator, a figure-eight section with its
double point within 0.03 of the first torus; the pieces near that point do not match).

### Hollow when the inner body changes topology

The offset engine (resurface) keeps the topology: every face gets its offset surface and
every vertex and edge is recomputed from its neighbours' new surfaces. Shelling showed
where that is not enough, on everyday parts:
- A face narrower than the wall vanishes (a box clipped by a sphere: a corner patch 0.18
  deep, shelled 0.5; f22_2 SelfIntersect). resurface now detects edges the offset carries
  past each other (new chord against the old), merges their ends (union-find), drops the
  faces left with two vertices or fewer, and puts each merged vertex where the remaining
  faces' new surfaces meet; a vanishing strip's two long edges become one edge between its
  neighbours. Containers are rebuilt over the faces that remain. f22_2 = OCCT
  (923.259155303 vs ...154114).
- Whole features vanish or merge (a rib thinner than twice the wall becomes solid: its
  side faces' offsets pass each other; a boss hanging over the part's edge). For rounded
  joins (OCCT's default) the wall is then built from its definition: the solid's points
  within t of its non-removed faces = the solid minus the cavity, the cavity = the solid
  less every face's inward slab (offset::thicken by -t) and, for every concave edge, the
  tube of radius t about it (cylinder, torus sector by revolving a disk, otherwise a swept
  disk) with balls at its ends. Cut one by one (a many-argument fuse of the slabs failed
  where it should not). Used only when the topology-keeping path refuses. Rib: = OCCT
  2771.598815764 vs ...781 (t 1; OCCT's result is invalid there), 1438.233037272 vs ...278
  (t 0.5); the overhanging boss (OCCT returns the solid unshelled): Monte Carlo against
  the definition, no disagreement in 30000 points each at t 1 and 0.5.
- Still failing: the same parts with sharp (intersection) joins (the slab construction is
  the rounded wall), and the box fused with a sphere at walls over 0.33 (f22_133): the
  slab walls along curved edges are fitted ruled surfaces, and where several slab walls
  and offset planes meet at one corner the Boolean fails (NotManifold).
- Across the blend fuzz seeds 21 parts that failed in hollow (SelfIntersect, Geometry,
  Unsupported) are now valid; OCCT fails on 20 of them (no reference), f22_2 matches it.
  The four whose last step is the hollow (f11_35, f12_69, f22_67, f24_149) agree with the
  definition in every one of 10000 Monte Carlo points. Nothing that worked changed.
- Point classification (boolean::in_poly) on surfaces periodic in one parameter now
  counts crossings of a ray along the other parameter with the unwrapped loops: a face
  whose hole crosses the seam away from any seam edge has a loop that winds round the
  period (its pcurves jump a period there), which no closed polygon describes (the
  sphere face of that inner body said a point inside the box was on it).

### Fillet ends and chains across coplanar faces (everyday e33)

A fuse leaves faces on one plane apart (as OCCT's does), so an L bracket's front is
several coplanar faces with flat edges between them. Two consequences for blends: (1) at
the end of a selected convex edge that goes on straight as an unselected edge, the faces
there continue the edge's own faces: they are not walls, the blend ends square there
(before: two oblique walls, Unsupported); (2) the tangent chain (as OCCT's) grows into
an edge continuing a selected one when it borders one of its faces or a face on the same
surface (before: the chain stopped at the split, 12 more volume than OCCT). e33 now
9700.327742 vs OCCT 9700.150057 (1.8e-5: OCCT's approximated corner blends).

### Realistic parts battery; mass properties on surfaces of revolution

tools/realistic_defs.json: 18 parts built as a designer would (mounting bracket with hole
grid and fillets, bracket with gusset and cross holes, flange with bolt circle, shaft
with keyway and chamfers, pocketed plates with corner and floor fillets, enclosure with
rounded edges, shell and screw bosses, rounded shelled box with a slot, clevis,
countersunk plate, boss array, revolved knob with grooves, shelled cup, ribbed housing,
slotted plate, stepped bore block, tee bracket, lofted handle). All 18 valid and equal to
OCCT (tools/test_all.sh runs it with the other batteries).

The knob showed mass properties as slow (790 ms; one grooved cone face 713 ms). Green's
theorem integrates across u for every Gauss point of the boundary; that inner integral
was Gauss over segments of pi/8 (256 surface evaluations for a full turn). On a cylinder,
cone, sphere, torus or surface of revolution, u is the angle: points and normals are
linear in cos u, sin u and |n| does not depend on u, so every integrand (area, volume,
moments, inertia) is a trigonometric polynomial of degree <= 4 in u: nine samples give it
exactly and its integral in closed form (sample angles' sines and cosines tabled per
face, multiples of u by recurrence). Fitted pcurves also get one Gauss segment per knot
span instead of three (the integrand is smooth within a span). Knob: mass 790 -> 146 ms,
its Booleans 245/106 -> 144/63 ms (they use face integrals); every fuzz part and battery
unchanged to 1e-9 in volume, 1e-8 in area.

### Blends battery (tools/blends_defs.json); pinches, mixed selections, rib ends

20 fillet/chamfer parts a designer makes (every edge of a box, plate holes, pocket and
round pocket rims, boss, cylinder and tube ends, cross cylinders, slot, stepped block,
L-bracket, drilled block, counterbore, rib, wedge, hex prism, sphere on a box, cone boss).
First run: 16 equal to OCCT, 2 errors, 1 difference, 1 that OCCT cannot build. Root causes:

- A fillet mixing free-form edges (two holes' intersection: rolling ball) with sectioned
  ones (the holes' rims) was refused: the two dispatches each wanted every edge. Now
  (blend::apart) when the two kinds share no vertex (nor do their tangent chains) the
  free-form chains go first and the rims are found again on the result (blend::refind,
  shared with the staged corners).
- Two equal holes crossing: the intersection is two ellipses crossing where the walls are
  tangent. The strip along each arc narrows to nothing there (pinch). Chains now part at
  pinches (blend::free_form) and the rolling ball takes open chains whose two ends are
  pinches: the end section is the vertex itself (nil arc), the patch's end edge is
  degenerate (as at a pole) and the vertex is kept for the other faces meeting there.
  Midway sections start between their neighbours (a pinch's nil section is a singular
  Newton start). OCCT's B-spline fillet agrees within 2e-7 (its approximation).
- Rib with every edge rounded (OCCT fails): at each rib end a convex vertical edge meets
  the concave base with the plate's front edge untreated. stages() now takes that corner
  (two treated edges, one of each kind) convex first. The base's tangent chain then ran
  on from the corner's arc into the front face's edge, convex: tangent chains now keep to
  one kind (a ball cannot roll from a concave edge onto a convex one). The arc's end is
  on a wall tangent to its own cylinder (blend::tangent_end): nothing to fill past it, no
  extension, the wall trims the fill. Walls on one plane (a fuse leaves the plate's and
  rib's fronts apart) count once. Volume equal to OCCT's convex-only result plus the fills
  in closed form to 5e-13. Only for fillets: with chamfers the base would end on the
  other chamfer's narrow face, and the fill, trimmed by that face's plane, reaches past
  the face (fuzz f11_72 came out 8.5e-5 from OCCT, which builds a corner patch there):
  that corner stays Unsupported for chamfers.
- Side effects on the fuzz seeds: f12_78 (fillet, was Unsupported) now equal to OCCT;
  f24_24 and f24_58 (fillets with such rib-end corners, OCCT fails) now built and checked
  by eye (brep_view); f12_28's hollow (arc join gap fills) changed by 6.5 in 4966: Monte
  Carlo against the hollow's definition (20000 samples) went from 3 disagreements to 0.
- Hex prism, every edge chamfered: 8.4e-5 from OCCT. Not an error: where the two square
  top edges meet the 120 degree side edge, the kernel ends the three chamfers on the
  triangle through their rails' meeting points (the half-spaces less 12 tetrahedra:
  closed form, equal to 1e-12, tests/m9_fuzz.rs chamfer_hex_prism_corners); OCCT ends each
  chamfer square to its edge and closes the corner with a four-sided patch. On square
  corners the two agree (box chamfers equal OCCT).

Battery now: 20/20 valid; 17 equal to OCCT, b16 (rib) in closed form, b12 (stepped block,
every edge) without a reference (OCCT segfaults), b18 the chamfer corner convention.

### Blend speed (box every edge 501 -> ~120 ms native; 2.87G -> 1.00G instructions)

Profiling the box with every edge filleted showed four costs, all in the Booleans of the
blend tools, none in the blend itself:

- math::poly_roots bisected every bracket to the last bit (about 60 halvings, through
  each derivative level): now safeguarded Newton (Newton while it stays inside the
  bracket and at least halves the step, bisection otherwise; signs keep the bracket), the
  same roots. project_curve on a circle no longer solves the conic quartic at all: the
  feet are along the point's direction (atan2) and opposite.
- The loop walk's node exits (where each curve leaves a small disc about the node) went
  outward from 2^-52 of the curve in halvings, then bisected 60 times: now the scan
  starts a few halvings inside where the curve's speed at the node says it leaves (and
  goes further in while still outside), and regula falsi (Illinois) finds the crossing.
- isect::curve_curve sampled curve b 65 times for each of a's 65 samples: once now. Two
  branches of one surface intersection whose boxes (eval::curve_hull: exact for lines
  and conics, control points for B-splines) lie apart skip the crossing search.
- isect::roots' golden-section search of a valley of |h| ran 120 steps even where the
  valley clearly stays above the tolerance: it stops once the secant bounds of a convex
  valley (through the bracket's and inner points) are above twice the tolerance.
- blend::merge_chains recomputed every cap's area and centre for every pair of tools on
  every restart: each face's key is worked out once.

Also isect::coplanar: a line and a conic, or two circles, in one plane cross in closed
form (the general search kept for near-tangent pairs). Every fuzz part and battery
unchanged to 1e-9; blends battery 8.8 s -> 3.5 s, realistic 3.7 s -> 2.1 s (wasm).

### Trimming a spline next to one of its knots (fit::Hc::trim)

A trimmed curve keeps the interior knots that fall inside the trim, mapped to [0, 1].
The test was 1e-12 in the original parameter, so a knot just inside an end (an edge
ending 1e-11 past a joint of its curve) became a span of 1e-11 at the end of the new
knot vector: two collocation sites equal, a singular system (Degenerate). Hollow's slab
fallback hit it on a fillet's torus face (fuzz f22_63, side walls of the slab). Knots are
now judged in the trimmed parameter and dropped within 1e-9 of an end (the piece they
bound is the neighbour's polynomial far below any tolerance). Side effect: hollows f11_81
and f12_63 now build (OCCT fails both; f11_81 agrees with the hollow's definition at
every one of 20000 Monte Carlo samples, and its volume with a 25000-sample estimate to
0.5 sigma). tools/mc_hollow.mjs now draws from xorshift64: its 31-bit LCG put
consecutive triples on a few planes, and its volume estimates of thin axis-aligned walls
were several sigma off (the per-sample agreement it reports was not affected). f22_63 itself still fails later, in a cut of
the slabs (coincident sphere faces).

### Long fitted curves: pcurve samples and Gauss order (knob: mass 159 -> ~50 ms)

The knob's grooves meet its cone in traced curves of about 300 control points; their
pcurves started from twice as many samples as the 3D curve has control points (611
spans) and mass properties put 8 Gauss points on each span. Now pcurves start from as
many samples as the 3D curve has control points (doubling as before while off tolerance:
310), and a pcurve with four or more spans per angular step of its surface takes 4 Gauss
points a span (each span is then a smooth piece that 4 points take to rounding). Every
fuzz part and battery unchanged to 1e-9.

Tried and dropped: thinning the traced points under a quintic fit (151 control points,
grooves 130 -> 50 ms). Within the 1e-9 target, and within twice the dense fit's own
deviation, it still moved two fragile results: a plane tangent to a torus at a curve's
end (f3_84, where any change of the curve moves the touching point by the square root
of it) and a hollow whose slab fallback has coincident walls (f11_81). Correctness
first; the dense fit stays.

### CDT insertion order (knob mesh 99 -> 44 ms native)

Points went into the Delaunay triangulation in input order: boundary samples one after
another along each curve. Inserting a curve's samples in order builds fans that later
points have to flip apart (flips were 15% of all instructions on the knob, the CDT 94%
of meshing). Points now go in along a Z-order curve (Morton keys sorted with sort_u64):
each next point is near the last (short walks), no long runs along one curve. Same
triangles counted on every part checked; mesh_check all within deflection; mesh sweeps
of seeds 1, 22, 24 flag the same parts as before.

### Triangulation in the size profile (knob mesh in wasm 195 -> 82 ms)

Profiling the wasm build (node --cpu-prof on dist/nano.names.wasm) showed the -Oz profile
leaving core's iterators (Range::next, array iterators) and core::mem::swap as calls,
and the CDT's helpers with them: orient alone was the top function. orient, incircle and
the triangle structure's opp / touch are now plain code marked inline(always), and the
point-location walk a while loop. Same triangles (orient's canonical-order evaluation
unchanged); the wasm is 2 KB smaller. (opt-level "s" for the whole crate would have been
1.6x faster everywhere but 115 KB bigger: size comes first.)

### Deployment checks; workflows battery (fillet then shell, pipe fittings, lofts)

tools/deploy_check.sh packs dist/, installs it into a scratch project, type-checks
consumer code against nano.d.ts (tsc, strict), runs a 400-edit session (memory flat at
24 KB used with compact) and loads the package in headless Chromium (playwright).

tools/workflows_defs.json: 18 multi-feature parts as a designer builds them (enclosure
rounded then shelled, cup with chamfered rim, boss and rib shelled, flange, revolved
shaft with groove, mirrored bracket, loft then fillet, pocketed plate, rounded pipe tee
shelled, knob shelled, counterbored block, cone spout, slotted lever, sphere handle,
offset rounded box, plain tee shelled, cross fitting shelled). 17 valid: 15 equal to
OCCT, the offset rounded box in closed form (Minkowski sum: 31038.145596345, OCCT gives an
empty shape), the cross fitting (equal tubes) fails in both kernels. Root causes found:

- Loft: a ruled strip between two straight edges in one plane was a B-spline, its
  edges degree-1 splines: a fillet then saw free-form edges and refused the corners. Such
  strips are now planes, straight section and side edges lines (parameter by length; the
  pcurves on curved strips follow it).
- Offset (hollow): a closed traced edge whose vertex sits mid-period was given the range
  [ta, ta + period], past the end of its (non-periodic) spline: evaluated by
  extrapolation, 100 units off, and its tolerance raised to match. Such a run is now
  refitted on [ta, tb] (offset::rewrap). Carried closed edges look for their ends within a
  quarter of their span (the far end is the same point).
- Rolling-ball blends met their faces at up to 2.4e-4 rad (cubic along the edge, checked
  on position only). Strips are now quintic along the edge and refined until the blend's
  normal agrees with the face's to 1e-6 at every midpoint: 4e-7 on the tee, fewer
  stations than before. All free-form fillets moved by 1e-9..1e-8 relative, still equal
  to OCCT.
- Offset of such a blend: vertices and edges where the faces are smooth to within an
  angle a are carried along the normal when a^2 d is below the approximation tolerance
  (offsetting strays d a, intersecting nearly tangent surfaces ltol / a).
- A pinch vertex now holds its degenerate edge's tolerance.

Tried and dropped: refusing section/offset edges whose deviation from their surfaces
exceeds 1e3 times the approximation tolerance. Three fuzz hollows that OCCT cannot build
carry such edges (0.37..0.48), yet one checked by Monte Carlo against the hollow's
definition agrees at all 8000 samples: the deviation measure overstates there; refusing
would trade usable results for errors.
- Offset vertex where a blend narrows to a pinch: the collapsing blend face has no normal
  of its own there (its limit is its neighbours'), so it no longer spoils the smoothness
  test (it put the solve 5000 units off). Equal-diameter tee rounded then shelled still
  fails later (edges on the pinched blends' offsets 2d off); OCCT cannot round that tee at
  all. Equal tee shelled without the round: valid, equal to OCCT.
- Open rolling-ball chains start at the end where their edge runs forward (as closed
  chains follow their edges' direction).

### Pocketed plate chamfer 801 -> 391 ms (wasm)

Profile of the workflows battery's slowest part: blend::not_an_edge explored every face's
edges for every edge it judged (41% of the chamfer), and mass::face_uses walked the
whole tree, wires, edges and vertices included, to list faces (called per edge across
the blend). not_an_edge now takes the faces from one pass over the wires (as edge_faces);
face_uses stops at faces. isect::coplanar also takes a line crossing a conic's plane
(well away from lying in it): the one crossing point, kept if on the conic. All results
unchanged.

### STEP round trip of every battery part

tools/step_roundtrip.mjs (in test_all.sh) builds each battery part, writes STEP, reads it
back: valid and the same volume to 1e-9. 124 parts. One failed: the rounded pipe tee
shelled, whose offset-blend edges carry raised tolerances that STEP does not hold; the
import measured its pcurve gaps at 32 samples, too coarse for a 65-span curve. Import now
ends by settling tolerances as a same-parameter fix does (pcurve::settle_tol: every
pcurve against its curve, four samples a span, at least 16). Rolling-ball tangency to
1e-6 (above) costs about 2x on free-form fillets (drilled block 544 -> 846 ms): kept, the
shell of a rounded part needs it (1e-5 breaks the tee).

### Offsets of NURBS: projected inside the base's domain (tee shell 8.4 s -> 1.4 s, wasm)

Found while benchmarking against OCCT (tools/bench). Shelling the rounded pipe tee took
8.4 s in wasm, all in one section curve: the inner offset of the fillet against the branch
cylinder. Its refinement doubled the points every round (236 -> 3703) and never reached
its 1e-8 target. Cause: project_surf_n sampled a NURBS over its own domain, but an Offset
of one over the caller's box (fval passes +-1e9). On the fillet, periodic in u with period
1, the best seed lay near u = -1.7e8, and newton_uv converged there. Reducing such a u
modulo the period keeps about 1e-8 of it, so every foot was off by ~1e-6 mm, and the
residual floor sat above the target. newton_uv likewise clamped only plain NURBS.
Fix: eval::param_nurbs resolves an offset to the NURBS whose parameters it uses; sampling
domain, sample counts and Newton limits all come from it. onto_both also takes the
caller's hints (the neighbouring foot), not a fresh global search per point. Results:
identical at 1e-9 on all seeds and batteries; the refinement converges in 4 rounds
(236 -> 357 points). Unit test eval::offset_of_closed_nurbs_projects_inside_its_domain
fails on the old code.

### Open: cross fitting shell fails slowly in wasm

w18 (equal-diameter cross, shelled 1 mm; OCCT fails too) ends Unsupported in both
builds, but takes 19.9 s in wasm (time in isect::trace, inside the shell's Boolean) and
85 ms natively, failing at different entities. The two builds take different paths on
this input; the cause is not yet known. To find: trace the wasm run (names build) and
compare the per-call section results with the native run on the saved shape
(/tmp/kr/w18.nk, from tools/workflows_defs.json steps 1-2).

### Cross fitting shell: flat side rings planar (fallback 20 s -> ~1-5 s); debug builds hide the fallback

The "native 85 ms" for w18 above was a debug build: `hollow` skips its slab fallback
(hollow_slabs) under feature "debug" so failures stay visible; release builds run it,
natively too (15 s). The time was three section traces, each ending 33-46 legs at the
20,000-step cap: thicken_raw's side wall along a closed edge (a circle at a pipe's end)
was a rational ruled B-spline even when flat, here the ring between r 10 and r 9 lying
exactly in the end plane x = 80. The cut against the part's own end plane met two
coincident surfaces it could not tell apart. offset::wall now makes such a ring a plane
(outer and inner boundary, the larger first so the plane's normal is the ruled wall's).
w18 still fails, as in OCCT, but in ~1.2 s natively. Three fuzz parts that failed before
now build (f11_86, f12_93, f24_132; OCCT fails all three): Monte Carlo against the
shell's definition (tools/mc_hollow.mjs; 40,000 samples for the first two, 8,000 for
f24_132, whose torus makes each sample slow) finds no disagreement.
Lesson: time and reproduce failures with the release build; the debug feature changes paths.

### Sketch tools: offset2d, fillet2d, chamfer2d (src/sketch.rs)

BRepOffsetAPI_MakeOffset and BRepFilletAPI_MakeFillet2d equivalents, the two everyday
gaps in the OCCT comparison. Offset: each piece offset (lines and circles exactly, other
curves fitted to 1e-10 x extent), corners joined (arc about the vertex, or the pieces
extended to their crossing for sharp joins) or trimmed where they overlap; the raw contour
is split wherever pieces cross and a piece is kept only if its middle lies >= |d| (less
1e-6 |d|) from the original and on the offset side (winding number), then chained into
loops. So narrow features vanish and regions split without special cases. Faces: loops
counter-clockwise about the normal are outlines, clockwise ones holes of the smallest
outline around them. An open wire runs there and back: half-turn arcs make its ends round.
Wire uses that are reversed (holes in planar_face) are walked backwards. Fillet: centre
where both edges offset by r into the corner cross; chamfer by length along each edge.
Checked against closed forms and OCCT (tools/occt_sketch.py): squares, circles, holes,
dumbbell split, open L, notched plate (both joins), ellipse, D-shape fillets; a sketch
pocket gives OCCT's volume to every printed digit and the same 17/42/28 topology
(B-rep views compared side by side: tools/compare_view.py, tools/brep_view_occt.py).

## 2026-12-11: fillets and chamfers built in place (speed vs OCCT)

Blends no longer go through a Boolean when the selection allows it (`blend::direct`):
- `network`: lines between planes and arcs between a plane and a coaxial cylinder/cone,
  meeting at corners of three faces (one blended edge into a normal end face; an
  outside right-angle corner of two, with the ellipse mitre; three all-convex/all-concave,
  with the ball patch or chamfer triangle), or going on tangentially (rounded pockets,
  slots, rounded bosses). Coplanar end faces from fuses (L-brackets, ribs) are joined
  through a concave fill. Collinear runs share one blend face. Each face is rebuilt from
  its loops; room checks use exact distances between coplanar lines and arcs.
- `isolated_rim`: closed rims between any two of plane, cylinder, cone and sphere.
- Staged (mixed-convexity) selections try the direct path per stage.
- Rolling ball: refinement reuses its stations; the global precise volume check is
  replaced by a uv side test of the trimmed faces at each strip's middle.
- pcurve sampling no longer unwraps a period against a pole sample (a sphere patch with
  its pole at a corner: degenerate pole edge added).
Results equal the Boolean construction's to 1e-9 in every battery and the fuzz sets.
k1/k3/k4 now have one fewer face: a sphere corner patch is no longer split in two.
f24_74 and f24_158 now succeed: OCCT agrees on one and cannot build the other.
Warm blend step vs OCCT: of 96 parts, 77 are faster before the last changes (geometric
mean 0.28). Still slower: oblique/slanted pocket and boss corners (k2..k13: concave
mitres and end faces not normal to the edge), b13, w09, w14, e33 (mixed corners) and a
few free-form tees (about 1.0 to 1.3x).
Not kept: a pruned `Store::explore` miscounted shared entities in compounds.
Diagnostics: feature "debug" builds export `nk_dbg` (decline reason codes, `err::LOC`).

### 2026-12-12: more of the blends in place
- Two blended edges at a corner: any corner where the two cylinders' axes meet (pocket
  rims, boss bases, oblique corners), the mitre being the ellipse through both corner
  points; blends ending on a slanting face end on its plane (an ellipse or a line).
- Two blended edges going on tangentially: each side's contact shared, the edge between
  a side's two faces (tangent, or a fuse's coplanar pieces) cut back; seams split a
  straight edge in several (collinear runs share one face).
- Room checks: a line's strip (to where its contact line runs) instead of its distance;
  a line tangent to an arc's circle away from the arc no longer counts as touching.
- Reference values updated: s24 (f24_74, f24_158 now built), bat_corners (k1..k5, k9:
  one face fewer, the ball patch whole).
- Cold benchmark: fillet median 0.53 ms (OCCT 4.57), chamfer 0.28 ms (2.33); all parts
  2.71 s (was 11.26 s; OCCT 2.18 s). Warm blend steps: 86 of 96 parts faster, geomean
  0.21. Still slower: k7, k13 (blends on slanted walls meeting), b13, e33, w14 (blend
  strips crossing fuse seams), free-form tees and crossed holes (1.1-1.6x).

### 2026-12-12: shells without the Boolean
- `offset::hollow_direct`: inward shells assembled from the solid's faces, the inner body's
  faces flipped, and per opening one rim face per loop (the opening's loop and its image's
  loop reversed: edges reversed in reverse order, not the wire flag). Conditions: one
  shell each, each opening's image the inner face on its surface, openings not meeting
  each other and meeting their neighbours at convex edges (else the image can stick out
  of the opening: f22_10), the image loop wholly inside. The result is checked for
  topology and rim loop orientation (the inner body had the full check).
- Cold benchmark: shell median 0.83 ms (OCCT 11.01), total 69 ms (235); all parts 0.98 s
  (OCCT 2.18). Slower: w17 plain tube tee (36 ms vs 3.5: resurface pcurve fitting, the
  inner body's full check, the rolling-ball join), w02 (opening tangent to the rounds:
  slab fallback, 86 ms vs 11), w10 (1.4x).
- Full fuzz regression and all batteries identical.

### 2026-12-12: STL import
- `io::stl_read` (JS `importStl`, nk_io 7): binary or ASCII (binary when the size fits
  84 + 50n); vertices welded on identical coordinates; degenerate triangles dropped;
  neighbours across edges with exactly two triangles; a solid when every edge has two
  (flipped if the volume is negative), else a shell.
- Merging (default; tolerance 1e-6 of the largest coordinate): regions grown from a seed
  triangle while every vertex stays within tolerance of the seed's plane; one planar face
  per region, edges only between regions. Tolerances: face = 2 x region flatness,
  vertex = largest of its regions', edge = the smaller of its two vertices' (OCCT's
  vertex >= edge >= face). Pcurves on tolerant faces are the edges projected into the
  plane (pcurve_plane only takes edges exactly in it).
- Nano's own exported mesh of w10 (shelled tee) is not watertight (cracks between faces),
  so it reads back as a shell: an export question, not the reader's.

### 2026-12-12: one sort (size)
- Standard-library sorts had crept back in (29 call sites, 118 instantiated functions,
  about 50 KB). `math::order` is a heapsort of indices with the comparison behind a
  reference (stable: ties go by index), and `math::sort_by<T: Copy>` sorts any slice
  through it; every call site uses it. Package 891,479 -> 847,274 bytes; all tests,
  batteries and the fuzz regression identical; timings unchanged.
- Rule for new code: no slice::sort*; use math::sort_by or math::sort_u64.

### 2026-12-12: smaller pcurves, pole limits (STEP size)
- `pcurve::compute` interpolates quintic (error falls with the sixth power of the
  spacing) and first tries a quarter as many samples as the 3D B-spline has spans; if that
  misses the tolerance it goes to one sample a span and doubles from there, as before.
- Pole samples: a point within the edge tolerance of a surface's collapsed point (not only
  exactly on it) is at the pole, and its parameter along the collapsed direction is the
  limit along the curve, extrapolated (quadratic) from the neighbours on one side. The
  copy of the neighbour's value it replaced was off by a spacing's turn, an O(h) error
  that only very dense sampling hid: sewing a filleted cube's 26 nudged faces now gives
  volume within 1.1e-8 (was 1.8e-6) in one round.
- Tried and dropped: stopping refinement when the error stops halving. Curves passing
  near a pole converge slowly at first (f5_2, f23_101 stopped with errors of 0.02), and
  B-spline images below one sample a span can even get worse before settling (f11_46);
  no rate test separated those from a genuine floor (w10 edge on a NURBS boundary at
  2.6e-7) without guessing.
- 118 parts: STEP 8.98 -> 7.96 MB (OCCT 7.90; Nano smaller on 95, 74% at the median);
  native files 3.12 -> 2.73 MB; STEP write total 111 -> 80 ms, read 1169 -> 1016 ms,
  check 214 -> 172 ms. Fuzz regression: f4_127, f4_197, f23_101 move by about 1e-9 (each
  closer to OCCT); everything else and all batteries identical.

### 2026-12-12: every blend part faster than OCCT
Measured first: of 96 fillet/chamfer parts, 10 were slower than OCCT (k7 9.8x, b13 6.3x,
k13 4.1x, w14 3.6x, b14 1.6x, e33, e20, ff8, ff6, b10 1.0-1.2x). Volumes already agreed
with OCCT (differences are OCCT's approximations or the documented chamfer corner). Of 74
random fuzz parts whose blend fails in Nano, OCCT fails or is invalid on 69; f24_44
(torus), f24_8, f24_52 (r 2 on 0.5 walls), f11_72 and f22_63 (a shell) remain.
- Seams: `direct` first merges the blended edges' faces with neighbours on the same
  surface (`heal::unify_sel`, only those surfaces), so a strip may cross where a fuse's
  seam was (b13 176 -> 1.4 ms, e33 19 -> 0.9 ms; volumes unchanged, fewer faces: the
  references of f11_26, f24_84, e08, e09, e33, b12, b13, w14, r01 updated). History goes
  through the merge (`note` now updates every original face merged into one).
- Two blends at a corner on walls of different slants (k7, k13; tests sl1..sl4 in
  /tmp/kr/sl, from the Boolean construction's topology, which equals OCCT's): the blend
  whose contact on the third edge is the farther from the shared face runs on to it; the
  other's contact line goes on past the third edge in its wall's plane to the mitre (X);
  the mitre is the arc of the cylinders' ellipse (frame from the axes' crossing, the
  common normal and the corner's diagonal) from the shared face's corner to X; the first
  blend's second end curve crosses the other wall from X back to the third edge (an
  ellipse, a circle when square to it, or a line). k7 43 -> 0.6 ms, k13 9.6 -> 0.2 ms;
  volumes and areas equal OCCT's to 1e-12.
- Tangent continuation across a face's own seam (a hole's rim): the seam is cut back to
  the contact like the edge between two side faces. Room check for arcs on a curved face:
  a line along the axis outside the arc's angle is clear of it. w14 55 -> 1.5 ms.
- Rolling ball: the tolerance scale is the solid's box before the blend, found once (it
  was found again per chain, bounding the B-spline faces of the chains before: 70% of
  b14); the final side test samples one point a span (the probes are a tenth of the
  strip's width from the boundary). b14 47 -> 12.6 ms, tees 0.91-0.95 of OCCT.
- Warm blend step, 96 parts: all faster than OCCT, geometric mean 0.15 (was 0.20, 86
  faster), total 149 ms against OCCT's 542 ms (was 479 ms).
- Still open: e21/e35 (box-cylinder union filleted where the box face meets the cylinder:
  a convex blend ending against a curved wall with the concave one there; OCCT's result
  is invalid with spikes, Nano declines).

### 2026-12-12: box–cylinder union fillet (e21, e35)
Fillet every edge of the box face a cylinder boss is fused onto (the face's top, bottom
and corner edges convex, its two joints with the boss concave). OCCT's result is invalid
(spikes at the joints). Nano now builds it, valid, 25 faces, volume 10542.778766.
- Stage order (`stages`): of two treated edges at a vertex, the one whose blend ends
  square on the third face (a plane normal to it) goes first when the other's does not:
  the concave joint fills end square on the top and bottom, and the face's top edge
  fillet then follows each fill round its arc. (Convex first ran the top fillet into the
  boss, leaving a crease of varying angle for the fill: OCCT's failure.)
- Second stage grows its selection by tangency only through curves the first stage
  made (`tangent_chains_from`); the rest is grown on the input solid first (else the
  boss's top circle, tangent to the new fill arcs but not to anything selected, was
  rounded all round; e33's legitimate run across the fuse seam needs the input growth).
- Convex Boolean-built ends against one curved wall (the boss): the tool goes on through
  it and keeps the side of the wall's surface the edge is on (`side_of`), as for slanting
  planes and concave ends.
- Check: OCCT run in the same two stages (fills, then the convex edges, OCCT propagating
  round the boss circles) is valid and gives 10501.057088659 / area 3328.798136967; Nano
  with the same propagation gave 10501.057090 / 3328.798137 (1e-10).
- 53 ms (OCCT's invalid result: 40 ms): the second stage is Boolean-built; doing it in
  place needs the torus blend's end on the boss as a traced curve.

### 2026-12-13: compact intersection curves; fitted splines in mass and mesh
Curved-intersection parts were slow in mass, mesh and check because traced intersection
curves were cubics through every traced point (500-1000 spans), and fitted B-splines
were integrated and meshed span by span.
- `isect::compact`: after the dense cubic fit, a degree-7 spline through exact points
  (projected onto both surfaces) spread evenly over it, at their chord-length
  parameters, on its own domain; checked at 8 points a span against both surfaces to the
  same target (1e-9 of the part's size); count grows by a third until within; kept only
  if smaller, and only where the surfaces cross at more than about 11 degrees all along
  (near a tangency the curve turns ever faster; an even spacing broke a mesh there,
  m9 mesh_of_circles_touching_from_inside). Pipe tee loops 513-1047 -> 97-105 control
  points. Tried: quintic (2-4x fewer only), degree 9 (no better), arc-length parameters
  (no better: the floor is the samples' own precision, ~1e-9).
- Mass, B-spline faces covering their whole domain: along a finely fitted direction (cubic
  or higher, simple knots, 16+ spans: `fine_runs`, runs of spans turning at most pi/16),
  8x8 Gauss over a run's cell, taken where the same over its halves agrees to 1e-10, else
  the knot cells (and the rest of that face by knot cells: the fit's parameter is not
  smooth there; a swept quarter arc was off 1.4e-9 without this check). Not on offsets
  (their integrand takes the base's second derivatives). Steps of fitted NURBS faces are
  the runs' shortest. Offsets of a whole-domain B-spline face take the tensor path too.
- Tried and dropped: runs along fitted pcurves (any rule). A traced curve round a sharp
  apex (f3_13's cone sliver) has a rippling parameter; 8 Gauss points over runs were off
  2e-5 there, and gating with halves or 4-vs-8 comparisons fell back so often it was
  slower. Pcurves stay exact per span; they are shorter now through the compact curves.
- Mesh: fitted 3D curves are seeded at their runs, not every knot (then refined by
  deflection and angle as before).
- Same session, best of 3, 118 parts (OCCT rerun now): mass total 1840 -> 846 ms
  (OCCT default 406; median 0.78 vs 1.04; slower on 39), mesh 760 -> 240 ms (OCCT 698;
  slower on 4, at most 1.3x; triangles 173k -> 123k, OCCT 91k), check 222 -> 184 ms
  (OCCT 291), STEP 7.92 -> 7.02 MB (OCCT 7.90). Mass on a pipe tee 25 -> 14 ms, shelled
  filleted tee 550 -> 260 ms, filleted tee 94 -> 11 ms, drilled block 245 -> 20 ms.
- Regression: all fuzz sets and batteries the same except f22_104 (was SelfIntersect,
  now valid; OCCT fails it), f3_152 and f5_26 (one and two more faces, same volume: now
  OCCT's face counts), w10 2.2e-9 (its intersection geometry).
- Still slow: e19 mass (pcurve spans x 9 surface samples a Gauss point on cylinders),
  w10/w17 (the offset of the rolling-ball surface, by knot cells), l2_ruled_twist.

## 2026-12-18: large STEP imports (robot arm, buggy suspension)

- **Voids and nested pieces:** a `BREP_WITH_VOIDS` void or a disconnected piece of one shell
  is oriented by how deep it is nested (ray parity against the other pieces, at points inside
  its faces, skipping points on the other piece): even depth is material, odd depth is a
  cavity. Flags in the file are not trusted; the suspension's voids were authored already
  facing their cavity and flagged `.F.` on top of that. Fixes solids 72/73, 91/92, 98/99, 2/3,
  117/118 and so on (481.05 against OCCT 481.19, for example).
- **Slit loops:** a loop that runs every edge both ways bounds nothing. It is dropped, and
  a sphere left with no loop is the whole sphere (the bearing's balls: 8 of 10 had been empty).
- **Holes on a face across the seam of a closed surface:** each loop took its period from
  the first loop's start point, so a window could land one period outside the outer loop
  (robot base face 62: the mesh lost the holes, 27% too much area). Every inner loop is now
  shifted by whole periods to where the outer loop holds it.
- **Robot solid 7 verdict, revised:** the file's 351-face shell is connected, every edge is
  used once each way, and Nano's exact volume (347,719,914) now matches its mesh (347,716,400).
  OCCT splits off a 10-face pocket, counts it as material, and leaves the four windows untrimmed.
- **Spring faces (pcurves on long swept B-splines):** a seeded projection more than half a
  coil turn from the last sample landed on the wrong turn, and the check for that only fired
  when the error was also a quarter of the sample spacing. Now any tenfold jump past the
  tolerance is followed along the curve in short steps (16, then 128), then checked against
  a dense search. Pole detection now compares derivative × parameter span with the
  tolerance (a length with a length). Before, a tolerance raised by one failed fit made
  every later sample a "pole", which gave a constant pcurve on the next face.
- **Edges just past the side of a B-spline surface:** a projection pinned at the domain
  boundary tries the surface's end spans continued, up to 5% of the span, and keeps the
  result if it halves the distance (suspension 171: a face 0.87 short along an 87 mm edge).
- **Verdicts:** suspension solid 0's drill-point cone is the cone minus a breakthrough
  opening (8.65). OCCT keeps only the opening and reports its own solid invalid. On robot
  solid 58, OCCT trims 8 tilted-cylinder faces 0.70 short, while Nano's area equals
  r × the uv area of the exact edges.

## 2026-12-19: IGES built, then removed

IGES import was built and then taken out: the kernel supports STEP and STL only. The
reader, its tests and how it worked are in `archive/iges/`, which is not compiled.
The fixes made along the way stay, since STEP import uses them too:
- path-following pcurve projection on every surface type;
- `pcurve::follow`;
- revolution poles inside a generatrix;
- sewing: merged edges carry the face's own pcurve; coincident edges of one face become
  a seam; control-hull boxes;
- mass: knot-crossing breakpoints for curved pcurves; the 4-point rule on lines only;
- nesting by vote with `classify_all`.

## 2026-12-19: more comparison measures, and what they found

New measures in `tools/bench/` (both kernels, the same parts and settings): mesh
fidelity (enclosed volume against the exact one, open edges after welding), face and
edge counts, largest edge tolerance, STEP round-trip volume and validity, native load
time, whether a shape saves to the same bytes (Nano: a fresh rebuild; OCCT: after
meshing and STEP export), tail latency (p90, max) per operation, cold start
(`extra_*.py/mjs cold`), each kernel reading the other's STEP files (`cross`), and the
two large STEP files timed for import, checks and mass with process memory (`big`).
`report.py` prints the tables. Measuring fairly needed two fixes to the OCCT side:
OCCT's native files were written with its meshes in them (7.37 MB; geometry only is
2.36 MB, so Nano's files are 75% of OCCT's, not 27%), and its rebuilt copy was compared
unmeshed with a meshed original.

What the measures found, fixed:
- **OCCT's STEP files with fillets on round edges read inside out** (21 of 118 parts):
  OCCT keeps left-handed surface frames; a STEP placement is right-handed, so its writer
  flips the torus axis, which mirrors the (u, v) domain but not the loops. The torus band
  then encloses negative area, and every edge it shares with its neighbours runs the
  same way in both. The reader now reverses such a face's loops (seam pcurves trade
  uses), but only when both hold: inside out and contradicted by every neighbour that is
  not, since on a torus the complementary band is a face too. 118 of 118 now read valid,
  volumes within 2e-13 of OCCT's at the median.
- **Nano's STEP files lost faces in OCCT** (a shelled tee, 3% volume): pcurves on offset
  surfaces were not written (an offset has its basis's (u, v), so they are valid), a face
  on a closed B-spline could sit a period past the knot domain (now shifted back by whole
  periods: a B-spline in a file is defined on its knots only), and the file declared an
  uncertainty of 1e-7 for a model whose fitted edges hold to 9e-6, so OCCT rebuilt their
  pcurves and folded the seam. The uncertainty is now the model's largest edge or vertex
  tolerance. OCCT reads 118 of 118 valid; the 3.6e-4 left on the tee is OCCT's exact
  integration of an offset surface, its own mesh agrees with Nano.
- **Large STEP imports had slowed 4×** since dacefa9 (the robot arm 2.0 s to 9.0 s
  native): a projection whose distance grew tenfold past the edge tolerance set off path
  following and a 1,024-seed search, which in loose files (curves 1e-5 off their surface)
  is every other sample. Now, when following the curve lands on the same point, the
  projection stands (the curve lies off the surface; no search can do better), and the
  extended-domain Newton step runs only where the gap points outwards along the surface,
  past its side. 3.0 s and 4.5 s native, identical results.
- Size 886,329 bytes (+7.6 KB for the three reader/writer fixes).

Still behind OCCT: large imports in the WebAssembly build (12.1 s and 16.5 s against 5.4 s
and 11.0 s; the build is compiled for size and B-spline evaluation dominates), exact mass
of the robot arm's solids (81 s against 16 s), mass against OCCT's default mode (equal at
the median, slower on 62 parts), 1.36× the triangles at the same mesh accuracy.

## 2026-12-19: faster B-spline evaluation (large STEP imports)

The thing most likely to hold a user up was importing large STEP files: in the shipped
WebAssembly build a 4,121-face robot arm took 10 s to import and a 10,504-face
suspension 15 s, before 1.5-2 s of meshing for display. Two thirds of the import is
pcurve computation, and that is B-spline evaluation:
- **Point-only evaluation** (`eval::point`, `curve_pt`, `curve2_pt`): `surf`, `curve` and
  `curve2` always computed first and second derivatives, and 334 call sites read only the
  position. The new functions run the same arithmetic for the position alone (433,258
  points compared bit for bit on the robot arm's surfaces; closed B-splines wrap their
  parameters as `surf` does).
- **Basis functions with one division a term:** each N_{j,d-1}/(U_{j+d}-U_j) is shared by
  its two neighbours of degree d (Piegl and Tiller's A2.2), with the denominators still
  taken as knot differences so repeated knots stay exact.
- Tried and dropped: a 4-step path follow to confirm projections before the 16-step one.
  It changed the suspension's volume by 2.4e-5: steps that long can land on the same
  wrong sheet as the projection, so they confirm nothing.

Native imports 3.0/4.5 s to 1.7/2.4 s; WebAssembly, same machine as OCCT: robot arm 6.5 s
against OCCT's 3.8 s (was 2.2x OCCT's time, now 1.7x), suspension 9.3 s against 8.7 s
(was 1.5x, now 1.07x). Every other operation gained too (all 118 parts build in 0.59 s
against OCCT's 1.75 s). Results unchanged: batteries, 20-set regression, STEP corpus.
Package 884,181 bytes (-2.8 KB: less derivative code inlined).

## 2026-12-19: exact mass properties of large imported solids

Exact mass properties of the robot arm's 60 solids took 52 s in WebAssembly (OCCT's
exact mode 11 s); two solids took 43 s of it, nearly all in two B-spline faces. A
trimmed face is integrated by Green's theorem: for each boundary Gauss point, an inner
integral from a reference line, cut at the knots of its direction. It always ran along
u, and these faces have 73 and 103 knot spans along u but one along v.
- **Inner direction:** along v where v has fewer knot spans (Green's theorem either
  way: -∮(∫ F dv) du), so each boundary point costs the short direction's spans. Along
  v the outer rule is 8 points a pcurve span: the 4-point rule a fine pcurve gets along u
  assumes an outer integrand the long inner integral does not give (on a face closed in
  u it was 2e-6 off). A cost estimate (knots crossed, weighted by outer points) chose
  worse than the plain span count on both large files and was dropped.
- **Loop gaps closed:** in loose files trims meet within their tolerance, not exactly in
  (u, v) (up to 0.037 mm here), and Green's theorem over an open loop depends on the
  reference line and the direction: per face the two directions differed by up to 3e-5.
  Each gap between consecutive uses of a loop is now integrated along the straight (u, v)
  segment (a whole-period jump is a seam, not a gap). The directions then agree on every
  face to the boundary data's own noise (about 1e-7 of a face with 1,500-span fitted
  pcurves). Volumes of loose imports move by a few 1e-6 (within dV/(A tol) of the file).
- **First derivatives only** (`eval::surf1`): the integrand needs S, Su, Sv; where the
  normal degenerates (a pole) it is `surf` itself, so the same bits as before.

Robot arm 52 s to 17 s (OCCT exact 11 s, default 0.9 s), suspension 31 s to 21 s (OCCT
exact 30 s); native 3.6 s and 6.9 s. Test parts: exact mass median 0.92 to 0.82 ms,
worst 235 to 191 ms; slower than OCCT's default mode on 60 parts (was 66). Clean parts
unchanged (20-set regression to 1e-9, batteries, STEP corpus). Package 886,013 bytes
(+1.8 KB).

## 2026-12-19: hidden-line views (`src/hlr.rs`, `hiddenLines`)

The biggest feature gap with OCCT for everyday CAD use: 2D drawings. `hlr::hlr(st, s,
dir, up, defl)` returns the edges and silhouettes of a shape seen along `dir`, split into
visible and hidden pieces and projected to the view plane (`hiddenLines` in JS; query
kind 4).
- Edges: sampled on their geometry; sharp or smooth (normals of the two faces within
  0.5°); seams (one face using the edge both ways) and degenerate edges not drawn.
- Silhouettes: n·d over |Su||Sv| on a grid over each curved face's (u, v) box (by knot
  spans, or by turning), marching squares, zeros by bisection on grid segments, refined
  between them onto the contour (Newton along the gradient, kept within 1e4 h of its
  start: where the gradient flattens it ran off the part), clipped to the face, and not
  where they run along a drawn edge. Over a whole period the grid is shifted half a cell
  (a silhouette on the seam crossed no grid segment), elsewhere widened half a cell but not
  past the surface's own range (a sphere folds back over its poles). Samples between
  contour points are found on the contour again in (u, v): chord points dipped inside a
  sphere and hid its whole outline.
- Visibility: the ray from the point towards the viewer, exact (`line_surf` with
  `in_face`): hits on the point's own faces count from 2 sqrt(size tol) (a grazing root),
  on others from 100 tol; a hit on a face's boundary counts (a line exactly behind an
  edge is hidden, as in OCCT), a ray tangent to the surface there does not (a face seen
  edge-on hides nothing). Switches by bisection to tol.
- Speed: a coarse mesh (1e-3 of the size) in view coordinates on a 64 x 64 grid. The
  exact search runs only over the depths the face's nearby triangles leave its surface,
  with 12 samples, and not at all where no triangle of the face comes near. (A shortcut
  that called a point hidden without an exact test, inside a front triangle away from its
  face's mesh outline, was removed in the size pass: no measurable speed, 3 KB.) Tried and dropped: samples where curves cross mesh outlines
  (principled, but no faster here and 1.3 KB).
- Results on OCCT's STEP exports of the 118 parts, 3 views each, rasterised at 400 px:
  visible lines agree with OCCT's exact HLRBRep to 99% on 294 of 354 views (95%: 335);
  hidden lines 249 (293). Checked by eye: OCCT draws seams; coincident lines (a box's
  back edges behind its front ones) may differ in which copy is hidden; on a symmetric
  loft OCCT hides 2 of 4 symmetric edges where Nano (and sampling the sight lines) shows
  all 4. Time: 121 s against OCCT's 14 s over all views (median 5.8x): a simple part 20
  ms a view against 1-3 ms; B-spline saddle blends cost exact ray tests (a pipe tee 8 s a
  view against 0.6 s).
- Size: +29 KB (915,239 bytes: over the 900 KB aim, under the 1 MB limit).

Bugs found on the way, in code every Boolean's point classification uses:
- `mass::edge_box` missed a coordinate's extreme sampled exactly at the derivative's
  root (a symmetric quadratic's middle): no sign change either side. The face boxes of a
  smooth loft were flat, rays skipped its faces, and `classify` called points beside
  its waist inside.
- `isect::fval`: beyond a B-spline's side the clamped foot's signed distance jumps;
  a crossing near a side and that jump in one sample interval cancelled. The distance is
  now to the surface continued past its side (`newton_uv_ext`, one span's worth).
- `isect::line_surf` reported those jumps as roots: a root off its surface is dropped.
- Classification on the loft is right everywhere now; tests, batteries and the 20-set
  regression unchanged.

## 2026-12-20: size pass, back under 900 KB

- Package 915,239 -> 899,303 bytes (gzip 390,186); wasm 885,218.
- Sorts: three new generic `sort_unstable` instances (hlr outline sides, hlr edge-face
  pairs, STEP `inside_out` edge uses) were 9 KB. Keys now pack into u64 and go through the
  kernel's one `math::sort_u64`; lookups by `math::lower_bound`. -9.9 KB.
- hlr: the mesh's "definitely hidden" shortcut and its outline segments removed; the
  depth-window restriction of the exact search stays. All 118 parts x 3 views 118 s
  before and after. -3 KB. (Correction, found on the next change: the drawings did
  change on 11 views, in hidden lines lying exactly behind visible ones, where which copy
  is hidden is a tie; agreement with OCCT to 99%: visible 297 -> 295 views, hidden
  251 -> 250. The earlier check read the end of a list sorted worst first.)
- Build: `wasm-opt ... --converge --flatten --rereloop -Oz --converge` (rebuilding the
  control flow once from a flat form, then shrinking again) -3.1 KB on the wasm. Tried:
  `--merge-similar-functions`, `--local-cse`, `--dae-optimizing`, `--inlining-optimizing`,
  `--precompute-propagate`, `--simplify-globals-optimizing`: no change; `--gufa-optimizing`
  larger. Speed on the everyday, blends and realistic batteries unchanged (within noise);
  20-set regression the same.

## 2026-12-20: hidden-line ray tests by Newton from the view's mesh

The B-spline faces' ray tests sampled the ray (12 points in the mesh's depth window),
each sample a full point inversion onto the surface: a pipe tee seen from above took 22 s.
- Each mesh vertex is inverted onto its surface once (from the last vertex's parameters,
  or from none when that settles off the vertex); a triangle's corners across a periodic
  seam are put on one side of it.
- For a point, each triangle within the margin of its view position seeds (barycentric,
  clamped into the triangle) a solve of S(u, v) = p + t d. The solver is Levenberg-
  Marquardt on |S - p - t d|^2: it ends at a crossing, or at the ray's closest approach
  to the surface (residual square to both), which, farther than tol, shows that no
  crossing is near the seed: where the mesh pokes past a silhouette by its deflection,
  no search is needed. Undamped first; at a double root (the ray touching the surface,
  as at a point on its own face's silhouette) Newton only halves the error, so when the
  residual falls by less than 10 a step the doubled step (Schroeder, multiplicity 2) is
  tried. Damping is floored by the trace (a surface collapsed to a point along a side has
  a zero derivative there); a B-spline's parameters are wrapped where it is closed and
  held at its sides elsewhere, with the descent past a side removed (projected
  gradient), so a closest approach on a side ends cleanly.
- A seed is skipped when one facing the same way in the view (its triangle's
  orientation), within the margin in depth, has settled. (Depth alone lost the second
  crossing near a silhouette, where the ray enters and leaves a face within the margin:
  the cylinder test's visible length came out 100.0014 for 100. Two crossings that near
  each other lie on the two sheets of a fold, which face opposite ways.) Every face,
  analytic too, goes this way; the sampled search remains for faces the mesh lacks and
  for a seed that settles nowhere (none on the 118 parts).
- `in_face`: each face info keeps its edges' boxes; the boundary distance is measured
  only on edges whose box is nearer than what it is needed for (tol, or 2e-3 of the
  face's size), and the nearest-use search skips edges farther than the best so far.
  This is shared with every Boolean; the 20-set regression is unchanged.
- Silhouette points are tested against the face's drawn edges only where inside an
  edge's box.
- Results (wasm): 118 parts x 3 views 119 s -> 21 s (OCCT 13.8 s), median 4.6x OCCT.
  Pipe tee top 22.0 s -> 1.9 s (OCCT 0.08 s); drilled block top 6.3 s -> 0.68 s
  (0.60 s); knob top 0.77 s -> 0.23 s. Drawings: every view within 99% of before;
  against OCCT 295 / 251 views to 99% (visible / hidden).
- Remaining time on the slowest views: silhouette tracing on B-spline faces (`Sil::onto`
  and marching squares), point-in-face tests.
- Size: 899,303 -> 904,950 bytes. The new solver and seeds +6.8 KB; a generic sort
  for the face list avoided (+3 KB); `-Zbuild-std-features=optimize_for_size` -1.2 KB
  (speed unchanged). 5 KB over the 900 KB aim.

## 2026-12-20: decisions on two gaps (future options, not planned)

- Multithreading: stay single-core. Faster than OCCT on one core already; wasm threads
  need COOP/COEP headers a single-file app often lacks; size and determinism costs.
  The app can use Web Workers for large imports or several views. Revisit on need.
- Fewer mesh triangles (1.2-1.4x OCCT's): matters only for GPU load, STL size and
  app-side memory on very large assemblies. Revisit on need.

## 2026-12-20: drawings moved out of the core (nanodraw.js add-on)

The program is for 3D modelling only, so engineering drawings left the core.
- Core: `src/hlr.rs` removed (kept in `archive/hlr/hlr.rs`). Its ray engine stays as a
  general query, `src/cast.rs`: `rayCaster(shape, dir)` sets up once (face infos, the
  mesh in view coordinates with corner (u, v), the grid) and casts any number of
  parallel rays, each hit with face, (u, v) and a touch flag; `caster.inFace` answers
  from the set-up. Hits are reported once (seeds converging on one hit); a near-tangent
  hit (|n·r| < 1e-3) is a touch when the signed distance has one sign at t ± sqrt(2 R tol)
  scale, as at a double root, which Newton places only to about that.
- New face queries: `faceDomain` (boundary uv box, periods, surface range, knot spans),
  `inFace`, `faceParam` (nearest point's (u, v)). `nk_query` 4-9.
- Add-on: `js/nanodraw.js` -> `dist/nanodraw.js` (7.7 KB, 3.5 KB gzipped), a plain script
  defining `globalThis.NanoDraw.hiddenLines(kernel, shape, opts)`, same output as before.
  Visibility through the caster in batches (all samples at once, then one call per
  bisection round across all switches); edge distances by Newton on the edge curve.
- Results: core 904,950 -> 897,528 bytes (under the 900 KB aim). Drawings: visible lines
  identical to the in-core version on all 354 views; hidden lines differ only on the 11
  coincident-line ties; against OCCT 297 / 250 views to 99%. All views 81 s (in-core
  21-33 s, OCCT 14 s): silhouette tracing calls surfaceEval ~280k times on the pipe tee.
  Not worked on further while drawings are parked.

## 2026-12-20: faster large STEP imports

Parity check first: with drawings and IGES out of the core's scope, everyday and regular
modelling covers 32.5 of 33 features (98%; repair of messy imports partial). So: the
one compute measure where OCCT still led, large imports in WebAssembly.
- Profile (robot arm, native): 70% computing pcurves (the file has none), nearly all
  point inversion on B-splines; a third of `newton_uv_ext` calls hit the 16-step cap.
  They were points whose nearest surface point is on a side of the domain: Newton
  stepped out, the clamp pulled back, and the unclamped step never fell below the
  test. Now projected Newton: a parameter the step would take past a side stays there
  and the other is solved alone (1D Newton); convergence on the step actually taken.
  Native 1.89 -> 1.46 s. (Shared by every projection; regression unchanged.)
- WebAssembly: 8% in a non-inlined `RangeInclusive::next` (`a..=b` loops are not inlined
  at opt-level z and carry an end flag). All 84 `for x in a..=b` loops in src became
  `a..b + 1` (no bound is a type's maximum): -1.8 KB.
- Tried, no gain, reverted: reusing the previous round's samples in pcurve refinement
  (few edges take a second round); seeding each sample's Newton by extrapolating the
  last two (it already converges in 2-3 steps).
- Results (wasm): robot arm 7.7 -> 4.1 s (OCCT 3.8 s); suspension 9.0 -> 5.2 s (OCCT
  8.7 s). Exact mass of all solids 15.8 -> 11.5 s and 22.6 -> 14.5 s (OCCT 11 / 30 s).
  Core 897,528 -> 895,756 bytes.
- Remaining on the robot arm: B-spline basis and surface evaluation, half the time.

## 2026-12-20: defeaturing (removeFaces), first stage

`removeFaces(solid, faces)` (nk_offset kind 5, `src/defeature.rs`), after OCCT's
BRepAlgoAPI_Defeaturing:
- Faces to remove group into features (connected through edges); each feature's
  neighbours are extended: a plane to a big square on its own surface, a cylinder, cone,
  sphere or torus to a whole primitive's face on the same geometry; other surfaces stay
  as they are (so B-spline neighbours cannot grow: a known limit).
- New Boolean mode `Op::Cells` (nk_bool 6): the cells into which faces divide a solid
  (OCCT's MakerVolume in effect): the object's pieces plus the tools' pieces inside it,
  each once facing each way, dangling pieces dropped until none is left, sewn. This
  needed the radial pairing at an edge to order the two sides of one face (same angle)
  with the side whose material is behind first.
- A box around the feature (its box widened by its size) is divided by the feature's
  faces and the extended neighbours; a cell is the feature's when it touches no box face,
  is bounded by a feature face, has a piece on a neighbour's extension (not only on the
  neighbours as they are: the inside of a box rounded on every edge), and is
  orientation-consistent: on each piece on a neighbour's surface its outward normal
  agrees with the neighbour's exactly where that piece becomes boundary (an extension of
  a cell added, the face itself of a cell cut) - a full cylinder's extension wrapping back
  through the solid fails this. Cells outside the solid are fused, inside cut, then
  same-surface faces unified.
- unify fixes found on the way: loops traced by vertex no longer turn straight back
  along the edge just taken (a seam split at a vertex: the loop closed early and the
  face got two wires); an edge between merged faces lying on the merged surface's seam
  is kept (a hole on a cylinder's seam lost its seam segment).
- Exact on: through, blind and counterbored holes, a radial hole in a pipe wall, pocket,
  boss, convex and concave fillets, chamfer, a chain of fillets with corner blends, a box
  rounded on every edge (20 faces), a cylinder's end fillet (torus). A box side (its
  neighbours never close) is refused.
- Against OCCT (each curved face of the 118 parts removed alone, 918 cases), before the
  orientation rule: Nano 468 valid results, OCCT 875; both 430, volumes agreeing to 1e-6
  on 258; Nano 2.6x faster at the median, but some failures took minutes (tee parts:
  whole tori and cylinders intersected in a large box). Work remains: B-spline and
  corner-patch neighbours, the slow failures, and the volume differences.
- After the orientation rule (same 918 cases): Nano 448 valid, OCCT 855; both 427,
  volumes agreeing to 1e-6 on 259 and to 1e-3 on 377; Nano 3.1x faster at the median;
  all cases 685 s, the slowest 51 s (was 275 s).
- Size +10 KB (core 907,709 bytes): over the 900 KB aim again.

## 2026-12-20: defeaturing, second stage (corrected comparison, unify guard)

- OCCT's "successes" include no-ops: BRepAlgoAPI_Defeaturing reports done and returns
  the shape unchanged when it cannot heal (all 26 faces of a box rounded on every edge
  still there after removing one fillet). Counting a removal only when the volume
  changes, on the 918 single curved faces: both remove 419, only OCCT 96, only Nano 27,
  neither 337 (OCCT returned the input unchanged 340 times; Nano refuses those).
- Volume disagreements traced: two were Nano's (convex end fillets on cylinders lost
  volume): the cell was right, `unify` then merged the cylinder side with its extension
  wrongly in (u, v) (a seam lifted from the helper primitive's surface got both uses on
  one side of the period) and the topological check passed. unify now keeps a merge only
  if the merged face covers the area its pieces did; otherwise the pieces stay (the
  cylinder side stays two faces). Carrying the extension onto the neighbour's own surface
  instead (pcurves shifted by the axial offset) made the Boolean lose the feature face:
  not pursued.
- Now: where both remove the face, volumes agree to 1e-6 on 305 of 419 (was 259) and to
  1e-3 on 410 (was 375). The rest: corner patches between fillets, whose healed shape is
  not unique (Nano extends the direct neighbours only), and one ill-posed removal (a
  shaft's main face: both kernels grow the part several times).
- Left: the 96 OCCT heals and Nano does not (B-spline and corner-patch neighbours), and
  slow failures (up to 53 s, tee parts).

## 2026-12-20: defeaturing, third stage (cones, limited extensions, unify loop guard)

Of the 96 single-face removals only OCCT healed, few had B-spline neighbours (6); most
were chamfered or countersunk holes (cone neighbours) and fillets meeting equal-radius
neighbours (non-manifold cells). Checked visually (tools/bench/dfx_view.mjs and
tools/brep_view.py, B-rep renders before and after).
- Cones are extended exactly to the apex (they stopped 1e-6 of the reach short: a pinhole
  through which the filled region leaked). A countersink whose hole is removed now closes
  at its apex. OCCT instead continues the cone through its apex into the second nappe,
  leaving an hourglass hole through the plate (rendered): the volumes differ there, and
  Nano's is the natural reading.
- Curved neighbours that are not (nearly) all the way round are first extended as
  patches on their own surface (`patch`: sides are exact iso-curves - circles, lines,
  meridians - with exact pcurves on the rectangle's own branch), a quarter turn and along
  their length, and only across the sides of their (u, v) box the gap's edges run along
  (a pocket-corner torus tangent to the top face would otherwise wrap over it). Full
  turns met equal-radius neighbours in singular (Steinmetz) intersections and built
  non-manifold cells.
- If the limited extension closes no cell (corner patches between three fillets need the
  full surfaces), the feature is tried again with the neighbours extended all the way
  round; the cell rules (closed, an extension piece, orientation-consistent) judge both.
- unify: a merged face must have exactly one outer loop (a boundary pinched at a vertex
  traced as two outer loops: a pocket-corner torus merged with its extension).
- Result on the 918 single curved faces: both heal 465, only OCCT 50, only Nano 30
  (Nano heals 495, OCCT 515); where both heal, volumes agree to 1e-6 on 359, 1e-3 on 440.
  No case healed before is lost. Time: all 918 in 1,099 s, slowest 72 s (the fallback
  doubles the work on hard failures). Core 914,320 bytes (+6.6 KB): 14 KB over the 900 KB aim.

## 2026-12-20: defeaturing, extensions on the neighbour's own surface

- Full extensions of cylinders, cones and tori are now `patch` faces on the neighbour's
  own surface (a whole period in u closing on a seam edge used both ways with its pcurve
  pair; a side collapsing at an apex a degenerate edge with its pcurve), not faces of
  primitives on new surfaces. Merges after the Booleans no longer re-host edges: the
  countersink's cone and its extension merge (7 faces, as OCCT's count). A whole sphere
  stays the sphere primitive's face (a pole-to-pole patch broke the face rebuild).
- Sweep: unchanged within two cases (both heal 463-465, only OCCT 50-52, only Nano 30).
- Slow failures profiled (ff2_boss_on_shaft, 27 s native): 96% in surface/surface
  tracing between a B-spline saddle fillet and its neighbours' extensions, which it
  touches tangentially along the edges it shares with them. Next: the Boolean should
  take a shared edge along which two faces are tangent as their intersection there,
  instead of tracing it.

## 2026-12-20: defeaturing fails fast (tangent pairs not traced)

- `boolean_skip`: the Boolean can be told argument pairs whose faces are not intersected
  surface with surface. Defeaturing passes each (feature face, neighbour extension) pair
  that is tangent all along the edges they share (normals within 1e-4 rad at samples:
  fillets read from STEP files are B-spline approximations, tangent only to ~1e-5). That
  shared edge is their intersection and is imprinted by the edge/face stage; tracing a
  tangential contact was 96% of the slow cases' time.
- Sweep: identical results (both heal 465, only OCCT 50, only Nano 30; volumes agree to
  1e-3 on 440), none lost; all 918 cases 338 s (was 1,099 s), median 8 ms, slowest 53 s
  (a failing branch-pipe case; two pipe-wall holes that heal take 44-46 s).


## 2026-12-21: size pass back under 900 KB

Package 915,879 -> 898,211 bytes (nano.wasm 900,873 -> 883,205; gzip 396,735 -> 389,637);
no behaviour change.
- wasm-opt `--low-memory-unused` (-6.0 KB): the stack takes the first 1 MB and data
  follows it, so addresses below 1024 are only reached by a stack overflow, which is
  already fatal; constant pointer offsets fold into load/store offsets.
- A float `%` (closed-chain wrap in rollball) pulled in libm's exact fmod with 128-bit
  integer helpers (-2.1 KB): replaced by `x - floor(x / total) * total`; the chain lookup
  takes x in [0, total].
- `math::sort_by` applies the order in place by following the permutation (no gathered
  copy per element type).
- Result-collecting iterators (`collect::<R<Vec<_>>>`, a try_process + GenericShunt
  instance each) became loops with `?`; `Store::vertices` for the four vertex lists.
- A few large filter/map/flat_map chains became loops (rollball chain ends, STEP
  close_wraps hole spans and loop polygons, line_surf_n hits); the section reversal in
  loft is one closure. Sharing closures in `query::distance` made it larger (inlined
  twice) and was not kept. opt-level "s" was tried: 1,054,817 bytes, not kept.
- Measured and kept as they are: `blend::direct` (in-place fillets, 78.5 KB incl. what it
  inlines) is the fillet speed advantage; removing it would leave 822 KB but every
  fillet would go through the Boolean.
- Tests: test_all as before (the same two large-assembly volume tolerances as the last
  report), regression 20/20 same, JS 12/12, defeature hand tests unchanged.

## 2026-12-21: intersection traces stop where the surfaces only touch

- The slowest defeaturing cases (drilled block with filleted hole edges: 116-162 s each)
  spent 97% of their time in `isect::trace`. Seeds lay where a B-spline fillet and the
  hole's cylinder are tangent to 1e-7 rad. There the march step fell to 1e-23 and the leg
  still ran its 20,000 steps of up to 30 halvings each: about 3 million surface
  evaluations a leg, 198 million in one removal, to end where it started.
- A leg now ends once its step is below 1e-3 of the tolerance. Points that close are one
  point, so the march no longer follows a curve there. Such legs end at the same place
  as before, without the wasted evaluations.
- Defeaturing sweep over /tmp/kr/stp (124 files, 1,117 cases): every result the same
  (volumes to 1e-6); total 829 s -> 60 s, slowest 162 s -> 3.4 s. On the 914 cases of the
  earlier comparison: 825 s -> 56 s, median 5 ms. (The 338 s recorded on 20 Dec was
  measured differently: the same build now takes 825 s on today's files, mostly in five
  b14 cases.)
- What remains in the slowest (b14, 2-3 s, refused or NotClosed) is ordinary
  B-spline/B-spline tracing, mostly closest-point inversion on the other surface.
- Tests: test_all identical to the previous run apart from timings, regression 20/20 same.

## 2026-12-21: STEP import memory

Measured with a counting allocator around the import (native) and with `k.memory()` (wasm).
The kernel's peak was the parsed file (values arena and entity table) plus the store,
plus an array doubling at the end; a third to two fifths of the store's reals were dead.

- **Pcurve trials:** `pcurve::compute` refines its fit in up to six rounds and stored a
  curve each round. Rejected trials are now popped (`Geo::pop_c2`), and a better trial is
  moved down over the one it replaces (`Geo::supersede_c2`): the same curves, no garbage.
  This was all of the dead 2D-curve data (robot arm: 400k of 1.22M reals).
- **Assemblies read in place:** a placed part was read in its own coordinates and copied
  into place (`xform::shape`), leaving the original as garbage. The reader now applies the
  placement as it reads (`pt`, `dir`, lengths via `lu()`; its entity cache starts afresh
  for each placement), so parts are built where they go. A second placement of the same
  part copies the first; a mirroring placement still reads, then copies (a reflection
  turns B-spline surfaces inside out, which the copy handles).
- **`Tr::factor` is exactly 1 for rotations** (within 1e-12): row lengths of 1 + 1e-16 made
  every copy rescale its 2D curves into new ones instead of sharing them.
- **Parse arena sized once:** values counted from the ',' and ')' bytes (plus 1/16 for
  typed values), instances from ';'. No doubling copies, and the arena is about 1.06
  times what it holds instead of up to 2 times.
- Tried and dropped: growing `reals` by half instead of doubling. The peak moved with
  where the last growth fell and was higher on the robot arm.

| wasm | robot arm before | after | suspension before | after |
|---|---|---|---|---|
| store after import | 16.8 MB | 16.8 MB | 56.3 MB | 31.7 MB |
| kernel peak (import) | 56.7 MB | 56.9 MB | 118.8 MB | 78.5 MB |
| footprint (wasm memory) | 65.2 MB | 62.9 MB | 127.6 MB | 86.8 MB |
| process peak, whole bench | 159.5 MB | 153.5 MB | 207.7 MB | 182.4 MB |

The robot arm's peak is still its last `reals` doubling (5 -> 10 MB), with the parsed
file alive. Import time is unchanged under the same conditions (3.50 s, 4.83 s).
Results: regression 20/20 same, defeaturing sweep 1,117 of 1,117 same, test_all the same
statuses (volumes of rotated and assembly parts differ in the last digits, about 1e-16).

## 2026-12-21: defeaturing: two patch bugs, removed faces must be gone

Compared again with OCCT on 1,117 removals (124 parts, OCCT re-run against today's sweep
so the faces line up). Grouping the cases only OCCT healed by the removed face and its
neighbours pointed at two bugs in `defeature::patch`, the extended neighbour faces:
- **Arc sides on the wrong branch:** a sphere's or torus's side along v is an arc whose
  parameter is the angle v itself, but its pcurve was offset as a cylinder line's is
  (v = t - t0), a quarter or half turn from the rest of the loop. Every limited sphere or
  torus patch not starting at v = 0 had a broken loop, so those features fell back to the
  cruder full extension or failed with Topology errors.
- **Whole-turn torus without its meridian seam:** a side whose two ends are one vertex was
  dropped as having no length, which on a torus whole in v is the closed meridian. The
  face then had one seam pair only, and splitting it found no outer loop.

Checking the healed results showed a worse problem. A fillet ending in corner blends
was "healed" by adding the small cells at its ends while the fillet itself stayed in
place: valid, and wrong (pocket rim +2.6 mm^3 against OCCT's +37). So `remove_faces` now
refuses any result with a face on a removed face's surface (compared by geometry: a bore
split by a keyway, one piece removed, is healed by the other piece's identical surface).
41 earlier "successes" were of this kind and are now refused.

Also tried: tracing the tangent (feature, neighbour) pairs `boolean_skip` leaves out
(they can also cross away from their shared edge). It heals some corner-blend cases but
loses tee cases that match OCCT, so the skip stays.

- Sweep: Nano heals 541 (was 579 counted, 41 of them wrong), OCCT 556; both 439, only
  OCCT 117, only Nano 102, neither 459. Volumes where both heal agree to 1e-3 on 413 of 439
  (94%, was 431 of 477). Gained: two w12 counterbore-corner tori (equal to OCCT's to 1e-11)
  and r16's chamfer tangent to a bore fillet (equal to the analytic 0.0294569 mm^3 by
  Pappus; OCCT adds 234 mm^3).
- New committed test tests/js/m14_defeature.test.mjs: 11 hand-made features with exact
  volumes, 5 STEP parts (tests/models/defeature/) against OCCT or the analytic value,
  including two removals that must be refused. The build before these changes fails 3.
- Next: fillets ending in corner blends (the cell between the fillet and the extended
  blends does not close: the blend's extension crosses the fillet, a crossing the skip
  hides) and B-spline neighbours (saddle fillets of tees and cross holes).

## 2026-12-21: defeaturing: cells chosen together, one extension per surface

- **Cells chosen together.** Removing one of four mitred fillets on a box: each
  neighbouring fillet's limited extension grows a quarter turn round its axis and so
  wraps past it, splitting the feature's volume in three cells. Judged one by one, the
  middle cell broke the orientation rule on the wrapped pieces (which it shares with the
  end cells) and only the end cells were added: the fillet stayed (since this morning
  refused). Now a piece that two kept cells share, both added or both cut, lies inside
  what they make and is exempt; cells that still break the rule are dropped until the
  rest agree. The box heals to the volume of filleting the other three edges
  (23668.908464917877 against 23668.908464917888). In the sweep, 39 more heals, all equal
  to OCCT's to 1e-3 (e18, e23, e33, e34, k7, k8, r01, w08, b03), none lost.
- **One extension per surface.** A knob's rim cut by eight notches is eight faces on one
  cylinder; removing a notch, its two rim neighbours were each extended and the two
  extensions lay on each other across the gap (NotManifold). Neighbours on one surface
  (equal surfaces, or planes through each other facing the same way) now share one
  extension. 11 more heals (the eight notches equal OCCT's 34.418), none lost.
- Synthetic corner cases against OCCT: mitred box equal; a box with every edge filleted
  (sphere corners, which only touch the planes) and a pocket floor fillet between
  corner tori are refused by both (OCCT returns the part unchanged); a pocket rim fillet
  between corner tori equal to 4e-10.
- Sweep: Nano 591, OCCT 556; both 487, only OCCT 69, only Nano 104, neither 457; volumes
  agree to 1e-3 on 461 of 487. Old and new builds timed back to back: 83 s and 86 s
  (median 7.2 and 7.1 ms); single runs on this machine vary by up to 1.7 times.
- Tests: m14 adds the mitred box (exact oracle) and the shelled box fillet now healed to
  OCCT's volume; test_all otherwise unchanged; regression 20/20 same.

## 2026-12-21: sheets, projection, imprint; the B-rep viewer

- **Sheets.** `extrude` and `revolve` take a wire (shell) or an edge (face) as well as a
  planar face (solid), as BRepPrimAPI does. This gap was not in the checklist. The far
  edges and cap are built by code the two share (`far_edge`, `far_cap`).
- **project(shape, profile, dir)** (BRepProj_Projection): the profile's sheet through the
  whole shape, sectioned with it, the pieces chained into wires, in order along dir. Same
  lengths as OCCT on five cases (OCCT's order varies). As in OCCT, walls parallel to dir
  belong to the image: a line longer than a box projects to one closed loop round it.
- **imprint(a, tools)** (Op::Imprint; BRepFeat_SplitShape): every piece of the object's
  faces, no tool, no classification. A solid stays one solid; a face gives a shell. An
  open face or shell keeps its free border (the closed-shell check allows for it). A line
  ending inside a face divides nothing.
- Emboss / engrave on a curved face: imprint, thicken the patch, fuse or cut. On a
  cylinder both equal A h (1 +- h / 2R).
- **tools/brep_view.py rewritten with a depth buffer.** It painted whole faces in depth
  order, so small faces on large ones could vanish: a raised star looked like a hole and
  e33's inner fillet looked missing after a defeaturing heal (the kernel's result and mesh
  were right: watertight, same fillet area). Pictures taken before today can show such
  gaps. Hidden edges are now left out and the box cuts the part open.
- Size: `math::spread` (evenly spaced values) replaces nine compiled copies; `op_gen`
  records lineage; loops for a few chains in loft, on_seam and the Boolean's loop walk.

## 2026-12-22: damaged STEP files

Measured first: tools/bench/damage.py damages the 124 parts (known volumes) in 18 ways;
damage_nano.mjs / damage_occt.py import and repair; damage_report.py counts parts back.
Before: Nano 928 of 2,004, OCCT 1,550 (16 kinds x parts; one kind added and "no seams"
corrected since). Now of 2,128: Nano 2,034 (1,520 from the import alone), OCCT 1,660
(1,301 read alone). Valid solids of the wrong volume: Nano 16, OCCT 67.

In the reader (src/step/read.rs), each only when the data is inconsistent:
- `chain`: a loop's edges walked vertex to vertex, turned where needed; a missing edge
  taken from the shell's edges with one use; tiny there-and-back spurs dropped.
- `settle`: a vertex off its curves moves to where they meet (least squares over tangent
  lines), if that puts it 10x closer and moves it at most 3x the gap. Without it a ball
  corner's vertex near a sphere's pole broke the face. Limit needed: curves at a shallow
  angle cross nowhere in particular.
- `right_ways` / `wrong_loops`: loop directions from (u, v): outer counter-clockwise,
  holes clockwise, a band's two rims opposite. Judged from 8 points an edge, from 64
  before anything is turned. Spheres and tori cannot tell (patch or complement): they
  follow the flag unless others in the shell had wrong flags.
- `agree`: exact duplicate faces dropped, senses made to match across edges. `nested`: a
  single shell enclosing negative volume is turned.
- `repair()` (heal.rs): sew at growing tolerance; then openings: two circles on one axis
  become a cylinder or cone (capping both would plug a hole), other flat ones a face.

Mistakes caught on clean files: both large assemblies went valid -> invalid while the
suite still said "2 failures" (they fail on volume anyway): compare the lines, not the
count. Cause: `wire_area` measured about the origin with 8 points an edge; a thin ring's
sign and a sliver with a small corner gap 131 mm out came out wrong. Now about a point of
the loop, and rechecked with 256 points.
- 141 of 143 clean files import bit-equal; the two assemblies differ by 3e-9 (settled
  vertices). Import 6% slower (interleaved best of 4: 12.3 -> 13.1 s over 19 files), half
  of it the inside-out check. Suspension peak 78 -> 96 MB with identical data: the reals
  array doubled at another moment (capacity 2.36M -> 3.67M for 1.93M used).
- Size +15.7 KB. Tried -inline-threshold: 15 makes the compiler's output 1.3% smaller but
  the wasm-opt result 1% larger; not used.
- Left: curved faces missing other than cylinders and cones (needs n-sided filling), two
  sphere caps with unshared drifted edges read as the complement.

## Filling openings, and the size pass (22 December 2026)

**fill.rs.** `known`: axes from the boundary's lines and circles and the neighbours' axes
(or two neighbouring planes), radii by least squares; cylinder, sphere, cone, torus in that
order. `plate`: height field over the boundary's mean plane, bicubic B-spline, bending
energy from 4 x 4 points a cell *inside the boundary* (over the whole rectangle the result
was 10x farther off), conditions by the method of multipliers on one banded Cholesky factor.
Energy weight 1e-8 of the conditions': 1e-6 left the slopes visibly unmet, 1e-4 worse.

**repair().** All sewing tolerances first, then capping from the tightest: capping early
plugged openings that a wider tolerance closes. Two coaxial circles: the arc tangent to
both neighbours (a fillet) unless the radii are equal (a hole's wall), else a line. One of
several openings is not filled flush with its one neighbour: that plugs a branch.

**Faults found on the way, older than this work:**
- A face with a reversed wire: `sew` failed on it, and mass integrals closed the loop in
  the wrong order (a sphere patch of 14.14 measured 24.54). `Store::face` now lays such
  wires out in walking order, so every loop is walked as stored.
- `spread(a, b, n)` could end one rounding off b (a knot vector then went backwards).
- Import: a file's seam that stopped just short of the pole was kept as a spur and the
  sphere face vanished on sewing (the two "complement" cases noted above).

**Size: 943,908 -> 842,075 bytes** (building parts about 6% slower, imports 0-5%):
| Change | Saved |
|---|---|
| `Error` one 64-bit word (code, entity, detail to 5 digits) instead of a 16-byte struct: `?` copied it field by field at about 1,450 places | 45 KB |
| `tools/pool.mjs`: 150 constants as globals (2 bytes a use for 4 to 11) | 36 KB |
| `Tab<T>`: the store's and the Boolean's tables index through one function | 14 KB |
| `tools/pool.mjs`: struct copies as calls | 7 KB |
A 32-bit handle into a ring of the last 256 errors was 8 KB smaller still, but a failed
operation makes up to 40,000 errors inside and the first one's details were gone by the
time it was reported. Not used.
Found by counting opcodes and repeated instruction sequences in the shipped wasm, not
functions: the waste was spread over all of them. Tried without gain: vector functions
(`dot`, `sub`, `cross`...) kept out of line (+-1 KB), the reals array as a `Tab` (0.6 KB).

## A regression that had gone unseen, and its repair (22 December 2026)

The regression script tested a snapshot of the build copied on 19 December and never
again: its "20 of 20 sets same" since then proved nothing. Now `tools/regress.sh`, which
always runs the current dist/. It showed seven random parts whose shells had broken:
- `fval` (19 December): beyond a B-spline's side the distance went to the surface's
  continuation up to one whole domain away, where the polynomial is meaningless. Now 0.15
  of the domain (0.02 is too little for one part, 1.0 breaks five).
- `hollow_slabs`: one order of cuts can pass through a shape where two cutters only just
  touch. Now also the reverse order. (All cutters at once as a third try healed nothing
  more and took a failing pipe cross from 6 s to 48 s; the suite does not see such a
  slowdown, only a timing run does.)
- Point classification (`exact_side`): probes at 1% of the face's size both left the face
  by a corner, and the coarse polygon decided. Now nearer probes too.
All seven build again, and ten random parts that never had. 13 of these shells checked
against the definition by Monte Carlo (tools/mc_hollow.mjs): no disagreement (one point in
f11_93 is nearest to a wall only through the opened face, where the checker's definition
does not hold).

## Defeaturing finished (22 December 2026): 591 -> 635 of 1,117 (OCCT 556)

- **The last step without a Boolean** (`swap`): where nothing else of the solid lies in or
  on a feature's cell, the healed solid is its faces with the feature's exchanged for the
  cell's others, sewn. The Boolean laid the cell's side on the B-spline fillet, tangent to
  everything about it, and failed on every branch and slanted-hole fillet. Its guard
  matters: without it a boss lost its screw hole's volume too, and the result was *valid*;
  only the comparison with OCCT showed it.
- **The only cell the gap closes** is taken even if a side faces the wrong way (a
  counterbore's plug over the hole below), if some neighbour goes on across the gap; none
  does round a flange's rim. Only after the full extensions were tried.
- Boolean, general: where an edge only *touches* another, its split parameter was good to
  the root of the tolerance (1e-4); it now comes from the vertex. One of two mirror-image
  slot fillets failed on this.
- A thin cell's shell was taken for a cavity: `volume_sign` integrates coarsely, and the
  error was larger than the volume. Worked out in full where small for the surface.
- `sew`: an edge whose ends merge into one point is dropped (it stayed as a loop of no
  area). `sound` uses the full check (`valid::check`), which sees such loops; `Store::check`
  does not.
- `unify`: two round faces whose seams meet at a vertex join into one (the loops jump in
  (u, v) there and are taken apart first); a group that does not go into one face is merged
  as far as it goes. Volumes cannot show a leftover line: the picture did.
- **Rollback was not complete:** `sew` rewrote pcurve entries of older edges in place
  (dangling after a rollback: a crash), and tolerances raised on older edges and vertices
  stayed raised. `Store::set_pcurve` puts a new entry before the old one, `Store::set_tol`
  keeps a log; undo and redo carry both. One heal had only worked by leaked tolerances.
- Tried without gain: repeating the cells with a wider (fuzzy) tolerance. It let wrong
  limited cells through instead of moving on to the full extensions (120 heals lost).
- With rollback complete, the reader's rule "no split next to a vertex" lost the edge
  tolerance its failed assembly had found (17 micro-edges in the suspension assembly, then
  invalid): the split request now carries it. The full volume in `volume_sign` is for the
  Boolean's shells only; on import it cost 40% and changed nothing.

Results: suite 588 pass, 2 fail (the two large assemblies' volumes, as before, both
valid); regression 10 differ, all parts that did not build before; 142 of 143 clean files
the same (suspension: 6 more vertices, volume within 1e-9); package 849,385 bytes.

## Random CAD-like parts (22 December 2026): blends that end at walls

`tools/cad_gen.py` + `tools/bench/edge_occt.py`, `edge_nano.mjs`, `edge_report.py`; the gains
are kept as `tests/parts/blends.json` (`tools/blend_check.mjs`) and `tests/m11_cad.rs`.

The parity figures so far came from parts the kernel was developed on. On unseen parts a
quarter of the blends OCCT builds were refused, and some that were built were *valid and
wrong* (a dent instead of a chamfer, bands ending in mid air). Causes and repairs:
- **Ends at walls.** The tool was trimmed by the wall's whole surface (a full cylinder, an
  endless plane) and convex arcs not at all. Now (`reached`) the tool goes on past the end,
  only its piece at the edge counts, and what stands on one of the two faces is carried on
  through the blend; else the wall trims the end piece alone (`trim_end`). The result must
  cover the whole edge and must not stop inside the wall. Before, anything in a blend's
  way was simply refused.
- **Chains turned back at cusps:** tangency was compared without direction.
- **Edges with a changing section** (two curved faces): chamfers did not exist, fillets only
  on closed loops. `rollball::tool` marches both faces and builds the tool; closed loops
  go through `fillet_loop` (no Boolean), now for chamfers too.
- **Corners tighter than the fillet:** the corner's section ends at its axis, the
  neighbours are mitred there. Checked against an integral over the plan.
- **Blends check their own new faces** for crossing edges (`sound`); a selected edge left as it
  was is an error, not a silent success.
- **STEP:** hyperbolas and parabolas as exact rational quadratics; flat splines as planes and
  straight ones as lines; a second reading with vertices at one point joined if a loop
  does not close; reversed outlines repaired loop by loop.
- **`isect::roots`:** a sample exactly on a root hid a second root before the next sample. A
  hole grazing a slanted side failed on it. Only a *clear* change of sign counts: the first
  version took rounding for one and broke a shell.
- A trap: a fillet as wide as its circle (a rim closing to a point).

Known: w12 (random battery) is now refused: its earlier fillets overlap, and the chamfer after
them used to skip the edges it could not do. OCCT cannot build it either.

Results: suite as before (only the two large assemblies' volumes off); regression: no part
lost but w12, 17 differ, nearly all parts that did not build before; damaged files 2,107 and defeaturing 635
unchanged; 897,849 bytes (+48 KB, 17 of them in the blend
module by the size report).

## Clean-up (23 December 2026)

Asked for by the user: a person must be able to read and maintain the kernel. 19 functions
were over 200 lines, the longest 1,135 and 800. They are now steps with names, on a type that
holds what they share, one file per stage:

| Was | Is |
|---|---|
| `blend.rs` | `blend/`: section, edges, edge_tool, reach, ends, corners, tools, variable; `in_place/`: net (the edges), corner (the plan at each vertex), room, rebuild, rim |
| `rollball.rs` | `rollball/`: the ball's sections, surface, chain (in place), tool |
| `boolean.rs` | `boolean/`: face, meet, cut, rebuild, select (the pipeline's stages) |
| `mesh.rs` | `mesh/`: edges, untangle, cdt, face |
| parts of `isect`, `mass`, `offset`, `heal`, `io`, `step/read` | `isect/trace`, `mass/face`, `offset/resurface`, `heal/sew`, `io/facets`, `step/boundary` |

`serial::write` (247 lines) stays whole: it is the file format, field by field.

**How it was checked.** `tools/fingerprint.mjs` hashes the saved bytes of 4,200 results
(parts, single blends, errors), and of imports and meshes if asked. After every step the
new build was compared with the one before. Where a step changed anything, the cause had to be
found. Hashes hold tags, so two runs compare only with the same sets and the same EVERY.

**Faults this brought out:**
- *Contours closed too early* (`isect::trace`): "is the last step near the start?" is also
  true for a walk just leaving it with growing steps. A contour could end after 6 points,
  marked closed, and another flaw (keeping the first walk where the second closed) hid it. Now
  the start must lie beside the step, passed the same way as at the start.
- *The regression records were overwritten by the test suite* for the 127 battery parts, so
  these compared a build with itself. Records are now one file that only `--accept` writes.
- The closed form of the integrals on surfaces of revolution is a 9-point rule with weights
  that depend on the angle: same result, face integrals a fifth faster.

**Tried and dropped: one computed length for a blend's tool past its end,** in place of trying
up to three. Four versions were run on 4,000 blends (from the slant of the end faces; the first
place where the section is in the air; the same from the diameter on; with more test
points): the best lost 8 blends. Where an edge ends at a small hole there is material past the
hole, so the section is never all in the air, yet the length is right, as only the piece at the
edge counts. Only the Boolean shows what is connected (comment at `LAST_RESORTS`).

Results: suite 589 pass, the same 2 fail (the two large assemblies' volumes); regression one
part of 2,540 differs (c1_38: same shape, its volume integrated from another reference line,
5e-7; recorded); blend check 94 right, 8 known differences as recorded; defeaturing 636;
899,979 bytes: 21 under the target, so the next feature has to be paid for with size work.

## Size pass (23 December 2026): 899,979 -> 747,930 bytes, same results

- **Source** (about 53 KB): repeated pieces became functions with a name (`topo`: holds, only,
  ids, each_use, edges_at, over_faces; `geom`: nearest, normal_near; `math`: boxes, toward,
  square_part, common_point), and long iterator chains, which the compiler builds anew at every
  use, plain loops where a chain cost more than it said.
- **Build step `tools/share.mjs`**, after wasm-opt: machine code that occurs several times
  becomes one function and a call at each place (the compiler puts small functions inline
  hundreds of times). Exact: the same instructions run in the same order on the same values.
  It is in `tools/shrink/`: wasm (read and write a module), flow (which locals are still
  needed), profile (how often each place runs, on the samples of `tools/workload.mjs`), share.
  Places that run often are left alone (`MOST_RUNS`): without this it cost up to a third of
  the speed. `tools/pool.mjs` still shares the constants.
- Consequence: a new feature adds less than its raw code. When a new kind of work is added,
  add a sample to `workload.mjs`, or its hot loops may get calls put into them.
- For profiling and size attribution use `dist/nano.names.wasm` (before sharing, so its sum is
  larger than what is shipped).
- `tools/outputs.mjs old.wasm new.wasm`: bit-exact comparison of files, meshes, masses,
  queries, sketches; `tools/fingerprint.mjs` for thousands of parts.

Results, against the build before: 5,641 saved parts and blends and 1,525 other outputs equal
to the last bit; 2,128 repairs of damaged files the same; regression 0 of 2,540 differ; suite
589 pass, the same 2 fail; blend check as before. CPU time: STEP import +3%, fillets +0.3%.
Gzip 421 -> 391 KB. The build takes 5 minutes (was 2.5).

## Blends only OCCT could do (23 December 2026)

From 160 single blends on random parts that only OCCT built, traced one by one. Causes, by how
many cases each had:

- **Blends that end at walls** (`edge_tool`): whether a tool runs into a wall was asked at one
  point past the edge's end; a hole or a round boss there hid the wall, and then the tool was
  not trimmed. Now, where the usual plans fail, the faces that stand at the end decide, any
  number of them (`stop_at_walls`), for straight, round and free-form edges, cuts and fills.
  `Halfway`: past the middle of a round wall the tool would find what is behind. Where two blends
  end at one hole (`shared_wall`) both stop at its middle, or they overlap beside it.
- **Two arcs of one circle:** the tool of a chain could overlap itself in a small gap: the limit
  counted one arc only (`most`).
- **Chamfers on round faces:** the chamfer's line can meet the face before its end point
  (`first_crossing` in `section`): the outline crossed itself.
- **Inside or outside of free-form shapes was wrong in places** (`boolean::classify`): 187 of
  2,890 points about a spring. Roots along a ray were refined from the *last* sample's foot on
  the surface, and with 48 samples a ray can pass a turn unseen. Now a free-form face is a net
  of small patches (`isect/patches.rs`, made when first needed), and a search starts at every
  patch near the ray, with the exact solver the ray caster has: 0 of 2,890 (test
  `classify_in_a_spring`). Curve against surface keeps the samples but starts from the feet on
  both sides (`DistanceAlong`).
- **A torus or sphere touching a face** came out as two circles 1e-8 apart, which "crossed" at
  their start: one touch now (`exact` in `isect.rs`; mind the wrap of the meridian's angle).

**Tried and dropped:** asking for round edges too whether the contact leaves its face. It refused
two real undercuts, but gave a gash or a step on ordinary parts where the fillet had run smoothly
over a rounded neighbour. The volumes hardly showed it, only the pictures did: look at pictures
when a blend's result changes.

**OCCT is no judge everywhere:** of the seven regression parts that changed it builds none; and
it has blends that take off 25 where 4.5 is right (c777_60).

Results: single blends built, before -> now: set 1 1,833 -> 1,882, set 2 2,060 -> 2,189,
set 3 909 -> 959, set 4 (new, never looked at) 936 -> 977; none lost. Only OCCT on set 4: 23 -> 12
of 808. Regression: 2 of 2,540 more build, 2 volumes differ by under 2e-6 (recorded); suite 589 pass,
the same 2 fail; repairs the same; defeaturing 637. 755,908 bytes (+7,977). Speed: parts and
fillets the same, STEP import +4%, blends that end in a refusal a little slower (more is tried).
Known: c4242_24 #8, #10 and c777_25 #16 (blends beside a surface of extrusion or a cylinder) return a
shape that `check` calls invalid instead of an error.

## Real models (23 December 2026)

STEP files of six public projects (`tools/real_models.py`; nothing of them is kept here, the
licences are not all clear). A first run on 211 of them against OCCT found, most serious first,
18 of 1,557 plane cuts silently wrong and 68 refused, parts of inch assemblies misplaced, own
exports not read back, open meshes. Causes, each with a small part of our own in
`tests/m12_real.rs` where one could be made:

- **Crossings missed on loose edges** (`boolean/cut.rs`, `meet.rs`): a face's edge lies off the
  surface by up to its tolerance, so where it meets the other solid is not on the traced section.
  `join_hits` moves such vertices onto the nearest section within the edge's own tolerance and
  no further (`band_surf_surf`); exact geometry is left alone.
- **A cut with an open outline was handed on.** Where a real crossing had to be pruned as a slit
  (`torn`), every face of a region is now classified for itself, and In against Out fails with
  NotClosed. Failing on any pruned crossing was tried: too strict, spurs are harmless.
- **Slanted extrusions** (`eval::slanted_foot`, `isect::param_box`): foot and reach assumed a
  profile square to the direction.
- **Winding surfaces** (threads, springs): nearest points also start from the control points.
- **A whole circle touching a surface at its start** has a touch at either end of its range.
  They were merged into a point half a turn away; then, for a while, kept as two points 1e-7
  apart, which cost two defeaturings. `touch` in `curve_surf` now closes over the start.
- **Reading:** placements in the unit of their own representation; curves without knots; edges
  given by curves on surfaces; closed splines that start elsewhere than their vertex; several
  pieces in one face; loops whose edges contradict one another run against their neighbours
  (`runs_with_neighbours`); a faulty face is left out and counted (`facesLeftOut`), where it
  used to cost the whole file.
- **Writing:** numbers next to a power of ten sent `fmt_num` round for ever.
- **2D images of edges** (`pcurve::Image::end`): the branch at a closed surface's seam is taken
  from a point a third of the way along.

Results: 205 files, 2,974 solids; 188 files pass every step (read, valid, cut at nine planes,
written and read back, closed mesh). The first set again against OCCT: silently wrong 18 -> 0,
refused 68 -> 12 of 1,557, four of which OCCT makes (measured before the last fixes to reading).
Regression: 6 of 2,540 more build, one wrong record corrected (c1_102, OCCT agrees),
three no longer do: c1_281 (a fillet, depends on edge order), f24_137 and f24_57 (hollows that
fall back on cuts between grazing free-form faces). Single blends: 20 gained, 5 lost (three
where the touching line is traced in fragments, two whose edges cross 5e-6 from a corner, which
the check used to miss; OCCT calls those invalid too). Repairs 2,108 of 2,128, defeaturing 637.

**The files that still fail are faulty themselves**, as far as looked at: `housing` has an edge 1.06 mm past
the end of its face (Nano gives it a tolerance of 1.2 mm; no volume is right to better than
0.5%, OCCT's neither), MeshOS part12 has 36 faces without a usable outline. Not looked into:
the remaining open meshes (56 sides in the battery handle, 15 in MINI-minda-holder).

Known weakness seen on the way: the end faces of a rolling-ball tool are splines through 13
points whatever their shape, up to 0.17 mm off on a face nearly along the end (c777_75).

## NanoCAD on this kernel (24 December 2026)

NanoCAD can run Open Cascade and this kernel side by side; what differed at once:

- **Outward `hollow`** ended its walls one thickness below the opening: the opening's own
  plane was moved too. It stays now (`dist_of`), as in OCCT. The old test had the wrong value.
- **Two halves of a bore** did not become one face in `unify`: the edge that becomes the seam
  needs a second image, a period away (`second_image`). Only where the other face had none on
  that surface: given to an edge both faces used, it broke the neighbour (29 defeaturings
  valid with wrong volumes; the count of valid ones did not show it). Merged faces are now
  also checked for the centre of their area.
- **`unify` joins edges too** (`heal/edges.rs`): pieces of one line or circle with nothing else
  at the vertex between them. Only in the public call; the kernel's own uses are as before.
- `edgeInfo().type`, `faceType()`: what kind of curve or surface.

### Shells: walls as thick as asked for, or an error

Random points against the definition of the wall (within t of a kept face) showed that shells
could come out valid with walls too thin, and that others failed needlessly. `offset.rs` now:

- **Roundings no larger than the wall** are taken away first (`without_vanishing`): a solid
  rounded by r and moved in by r or more leaves the same body as the sharp one.
- **From the definition** (`cavity_by_slabs`): slabs, and at concave edges the wedge between
  them (`slice`) or the whole tube, in both orders: they give the same body, but on the way two
  cutters can only just touch.
- **Leaning walls** at the opening: a slab ends square to its face and would stop short. A
  `skirt` runs a flat wall, or a cone (countersinks), on past the opening; other curved walls
  need the solid grown at the opening (`grown_slabs`), which not every solid allows.
- **`carve` checks the cavity**: valid, and every face of it t away from the walls. About the
  rim of the opening there is a choice (under a boss on the opened face the wall may end square
  or round), so there only leaning walls are held to t.

18 of 2,540 recorded parts changed: eight more build, three are refused: c1_11 and f24_149 are
all wall (nothing to hollow; they used to come back unchanged), f24_108 opens beside a sphere.
Still weak: walls to the outside about blended pockets; hard parts take 5 to 25 s.

### Also found through NanoCAD

- **`closest` / `distance`** stopped up to 0.01 short at a surface's radius of curvature:
  `refine` is a full Newton step now (second derivatives).
- **`unify` made a face with its outline in two parts** (the hub of the example gear): two half
  cylinders whose rims start at different corners. The exact volume was right, the picture
  closed over. `meet_ends` starts the rim where the seam ends; a merge whose chains stay open
  is refused. Lesson: compare the mesh's volume with the exact one, too.
- **`approximateCurve`** met its tolerance at the points and swung out by 8 mm between two of
  them. It must now stay with the interpolant half-way between points.
- **Sweeps:** corners in the spine (round, as OCCT's), and flat spines that turn both ways.
- **Lofts** of closed sections with different numbers of edges: divided at each other's
  vertices, by length; a circle in several arcs counts as one circle.
- `explore(face)` lists faces without their sense; the connector walks `children` for it.

Every feature of NanoCAD on both kernels (43 small models, volume exact and meshed): 42 agree;
a loft from a hexagon to a square pairs its sides differently (0.3%).

- **A ring cut through its middle** (25 December 2026, found by NanoCAD's Split): the round
  meridian was searched from 0 to a full turn; with an axis off by 1e-16 a crossing at the
  start fell between start and end, and the cut silently found nothing. The search now starts
  where the meridian is farthest from the other surface.

- **A seam line left across a round wall** (25 December 2026, found by NanoCAD's Boolean tool):
  a bore opened at its side is two faces where it still crosses its seam, and `unify` never
  merged across a seam. Where the faces do not go all the way round, `seam_aside` turns the
  surface about its axis so that the seam falls in the opening, and they become one face, as
  in OCCT. Not done where the outline goes to a pole of a sphere.

- **Millions of triangles on long pipes** (25 December 2026, found by NanoCAD's STEP check): the
  triangulation measured (u, v) in millimetres, so a straight wall needed rows of points inside
  or triangles would cut across it: 35,452 triangles for a pipe 1,148 mm long and 1 mm in
  radius, 5.3 million for a part of 1,018 faces, and out of memory at a finer angle. It measures
  in the grid's own steps now. The same part: 58,000 triangles, 0.12 s for 6.7 s. On the 118
  parts of COMPARISON.md 123,298 triangles became 75,976 (OCCT 90,705), and triangles bridging
  to a boundary stay within 0.6x the deflection (were up to 2.2x).
- **Hooks at the ends of fitted edges** (same part): what a curve does within its own tolerance
  was sampled and folded a face's outline over itself: 32 open mesh edges. `thinned` leaves such
  samples out. Lesson: an edge is not to be sampled finer than it is known.
- `tests/js/m11.test.mjs`: a polygon hole against a round one is 1.4e-4 apart; the limit of 1e-4
  only held through the points inside the wall.

- **STEP import joins faces** (26 December 2026; it was in NanoCAD's connector): `heal::joined`, at
  the end of `step::read::import`. Loose faces are sewn with tolerance growing to 0.05 (at most
  1/2000 of their size) and make solids where they close; a solid in the material of another is
  its hollow; solids with gaps are closed. Nothing is made up (missing faces: `repair`), and
  what does not close stays as read. Damaged files valid straight from the import: 1,520 -> 1,889
  of 2,128; after `repair` 2,108 as before.

- **Grooves in a curved wall** (26 December 2026, a user's part: `tests/js/m17_grooves.test.mjs`).
  `removeFaces` refused them:
  - free-form neighbours were taken as they are; now, if that closes nothing, `free_patch` grows
    them over what is left of their own surface (a wall a groove was cut from is still whole);
  - the reader gives a free-form surface that a file repeats for every face only once (`once`);
  - wall pieces on one cylinder in two frames were extended twice, one on the other
    (`one_surface` compares the geometry);
  - a groove across a surface's u = 0 has edges a turn apart: the extension is made on the same
    surface turned (`patch_about`);
  - one bad cell no longer costs all the others (`boolean::closed`).
  Sweep: 640 of 1,117 (637). Still refused: neighbours whose own surface ends at the gap. Several
  free-form grooves removed at once can leave lines where the pieces meet.

## Working on imported parts (26 December 2026)

The user: extruding from and deleting faces of a STEP part is very slow in Nanocore and often
fails, and Open Cascade does it with ease. True: an extrude on a part of 302 faces took 13 to
24 s, one on another never ended. 211 real files (public projects, no part of this repository)
were opened, and extruded from, cut into and rid of faces one by one.

**What was slow**
- Exact boxes were found again at every question: 16 s of a step. `Store::known` keeps the boxes
  of edges and faces and the integrals of faces (`topo::Known`); changes and `rollback` forget.
- A face's integrals were taken about its own point, a body's about another, so they were worked
  out twice. `mass::props_in(face, body)` takes the body's (JS: `massProperties(face, body)`), a
  point on a coarse grid, which stays when a part of the body changes.
- B-splines: basis tables as big as the degree needs (`LOW`), and for integrals the controls are
  summed up across an iso line once (`eval::Row`).
- Section tracing crept where faces share no more than a corner; edges were tried against far
  spline faces along their whole length (`curve_surf_in`, `FInfo::search_box`); every corner was
  projected on every fitted section (`piece_boxes`: 15.7 s -> 1.2 s on one part).
- A curve on a surface (pcurve) for an edge lying 5e-4 off its surface, as loose files have, was refined to 2,048
  samples for a tolerance out of reach, each looked for all over the surface: refining ends when
  twice the samples do not halve the distance.
- For every edge near a spline face its ends, and every corner in the band of a grazing hit, were
  looked for all over the surface: 15 s of a cut of 16 s. `edge_through` asks the box first, and
  starts at the hit.
- A failed try of `removeFaces` left its geometry until the end: out of memory once. Rolled back.
  Chains of slits were pruned one at a time from the start (`without_slits`).

**What failed**
- Files keep edges and corners to 1e-3 or worse. The Boolean merged two corners of one body
  nearer than that, and a short edge was gone and its faces open. Vertices and edges of one
  argument stay apart now, unless they are at one place (a side shrunk to nothing is one).
  A crossing found beside a corner is the corner (`settle`).
- A body with a fault the file came with could not be worked on: `closed` counts new faults only.
- A wall extruded along the edge of a face often runs along the next face, off it by the file's
  looseness: two faces nearly in each other. `build::extrude_from(…, body)` makes such walls on
  the neighbour's own surface (`build/along.rs`; JS: `extrude(face, vector, body)`).

**Deleting faces**
- Two neighbours tangent to each other were traced, extension against face (the removed faces'
  own tangent contacts were spared already): fragments, right by luck. Spared too: on the block
  with two crossing bores all six fillets heal (were five), in 0.03 s (were up to 0.9 s).
- Extended neighbours nearly all cross each other. The side of a gear or a plate full of holes
  took minutes or did not end, and never healed. `Limit` now: more than 200 surfaces, or 2,500
  curves between them. Of 2,120 single faces of 105 real parts those that heal need up to 130
  surfaces and 1,000 curves. A try that can only repeat the one before is left out.

**Results** (native, 26 December)
- Extruding from every flat face of the real parts, joined and cut: 102 of 2,722 failed or came
  out wrong, then 62 of 2,642; 0.045 s a step. Not looked into yet: what the 62 have in common (nearly
  all end in `NotClosed`).
- Single faces removed: 623 of 2,120 have a healing. Most of the rest are outer faces of the
  part.

**Lessons**
- A rule for loose files (corners of one body are never one) broke exact ones, where two corners
  of a patch are one point. Both cases belong in a rule's test.
- Changes that only shift a grid can turn a fit of luck: `f22_141` (a fillet on a torus cut by a
  cone) is refused now. c101_114's chamfer, `c1_201`, `c1_295` and `f22_38`, refused before, work.
- Rounding puts a quadrature point a hair outside its own interval: `Row` clamps its span.

- **Draft of walls that meet smoothly** (26 December 2026; NanoCAD's loft angle): the two halves of
  a round wall, or a flat wall running into a round one, lean into surfaces that are one or touch,
  and no crossing was found (circle refused, a slot leaning in too). A straight edge now stays
  the line between its new ends where both new surfaces hold it (`Resurfacing::straight`).
