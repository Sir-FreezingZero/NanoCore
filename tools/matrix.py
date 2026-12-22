#!/usr/bin/env python3
"""Regenerates the parity matrix and summary in CAPABILITIES.md from the table below.

Status: Done = implemented and verified by passing tests (counts toward the score);
Partial = some behaviour exists and is tested but not usable end to end (does not
count); Planned Mx = not started. Edit ROWS when a capability changes, then run
  tools/matrix.py <label>   (reads reports/size-<label>.txt for the package size)
"""
import os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
T1, T2 = "tests/m1_data_model.rs", "tests/m2_build.rs"
TM, TE, TJ = "tests/m2_mesh.rs", "src/eval.rs tests", "tests/js/m2.test.mjs"
GEO = f"Evaluation with 1st/2nd derivatives checked against finite differences ({TE}); used end to end by primitives and sweeps matched to OCCT ({T2})"

ROWS = []
def R(tier, cap, occt, status, ev, bytes_):
    ROWS.append((cap, occt, tier, status, ev, bytes_))

for cap, occt in [("Vertex", "TopoDS_Vertex"), ("Edge (incl. degenerate, closed, seam)", "TopoDS_Edge"), ("Wire", "TopoDS_Wire"),
                  ("Face (bounded by wires; natural bounds for closed surfaces)", "TopoDS_Face"), ("Shell", "TopoDS_Shell"),
                  ("Solid (outer shell + voids)", "TopoDS_Solid"), ("Compound (nested, shared children)", "TopoDS_Compound")]:
    R(1, "Topology: " + cap, occt, "Done", f"{T1} (cube, holed box genus 1, seams, poles, torus, compounds); voids in {T2} revolve_variants", "topo")
for cap, occt in [("Lines, circles, ellipses", "Geom_Line / Geom_Circle / Geom_Ellipse"), ("Plane", "Geom_Plane"), ("Cylinder", "Geom_CylindricalSurface"),
                  ("Cone", "Geom_ConicalSurface"), ("Sphere", "Geom_SphericalSurface"), ("Torus", "Geom_ToroidalSurface"),
                  ("Bezier curves", "Geom_BezierCurve"), ("Bezier surfaces", "Geom_BezierSurface"), ("B-spline/NURBS curves", "Geom_BSplineCurve"),
                  ("B-spline/NURBS surfaces", "Geom_BSplineSurface")]:
    R(1, "Geometry: " + cap, occt, "Done", GEO, "geom")
R(1, "Geometry: pcurves (2D curves on surfaces, seams)", "Geom2d_* / BRep_CurveOnSurface", "Done",
  f"Exact plane pcurves for lines/conics/NURBS; seam pairs on periodic faces; consistency with 3D curves checked by valid::check ({T2} geometric_validity)", "build, heal")
R(1, "Geometry: trimmed surfaces (face bounds)", "Geom_RectangularTrimmedSurface / face bounds", "Done",
  f"Mass properties and tessellation integrate/triangulate trimmed (u,v) domains incl. holes ({T2} extrude_variants, {TM} complex_profiles)", "query, mesh")
for cap, occt, ev in [("Box", "BRepPrimAPI_MakeBox", "OCCT match"), ("Cylinder", "BRepPrimAPI_MakeCylinder", "OCCT match"), ("Cone", "BRepPrimAPI_MakeCone", "OCCT match; pointed and inverted cones analytic"),
                      ("Sphere", "BRepPrimAPI_MakeSphere", "OCCT match"), ("Torus", "BRepPrimAPI_MakeTorus", "OCCT match")]:
    R(1, "Primitive: " + cap, occt, "Done", f"Topology counts, volume, area, centre, inertia, bbox vs OCCT within 1e-9 (worst 1e-12): {T2} primitives_match_occt; {TJ}; {ev}", "build")
R(1, "Primitive: prism / extrude", "BRepPrimAPI_MakePrism", "Done", f"24-edge star vs OCCT; slot with arcs + hole straight/oblique/downward (analytic volumes); lineage: {T2}", "build")
R(1, "Primitive: revolve", "BRepPrimAPI_MakeRevol", "Done", f"Full/partial, Pappus volumes, poles shared by caps, void shells, NURBS profile: {T2} revolve_variants", "build")
TB, TI, TJ4 = "tests/m4_bool.rs", "tests/m4_isect.rs", "tests/js/m4.test.mjs"
OCC4 = "results exported to STEP and validated by OCCT (11/11 valid, volume within 1e-9: tools/occt_check_export.py target/step_out_m4)"
BOOL = {
    "Union": f"OCCT-built models with the same inputs match: coincident_boxes, partial_coincident (coplanar), tangent_cylinders, torus_cylinder_tangent (tangential) - valid, volume/area within 1e-13 ({TB}, {TJ4}); identical/disjoint/fuzzy-gap/traced cases vs analytic; {OCC4} 18 multi-feature and stacked-feature parts (tests/parts/parts.json, up to 7 steps each) rebuilt in OCCT step by step: all valid, volume/area within 1.1e-8 (16 within 1e-11), face/edge counts equal, STEP files valid in OCCT (tools/occt_parts.py); radial cross holes vs quadrature within 1e-12, overlapping tools in one cut, holes tangent to two rims (tests/m9_parts.rs). Differential fuzzing (tools/fuzz_gen.py, occt_fuzz.py): 780 random CSG parts of fuse/cut/common on boxes, cylinders, cones, spheres, tori: 774 match OCCT (volume/area 1e-6, solid count), 4 OCCT-side failures, 2 open torus triple-tangency cases; 15 shrunk regressions in tests/m9_fuzz.rs.",
    "Subtract": f"box_hole and sphere_minus_box (through the poles) match OCCT topology exactly and volume within 3e-13; corner sphere, internal void, identical (empty), face-touching vs analytic ({TB}); {OCC4} 18 multi-feature and stacked-feature parts (tests/parts/parts.json, up to 7 steps each) rebuilt in OCCT step by step: all valid, volume/area within 1.1e-8 (16 within 1e-11), face/edge counts equal, STEP files valid in OCCT (tools/occt_parts.py); radial cross holes vs quadrature within 1e-12, overlapping tools in one cut, holes tangent to two rims (tests/m9_parts.rs). Differential fuzzing (tools/fuzz_gen.py, occt_fuzz.py): 780 random CSG parts of fuse/cut/common on boxes, cylinders, cones, spheres, tori: 774 match OCCT (volume/area 1e-6, solid count), 4 OCCT-side failures, 2 open torus triple-tangency cases; 15 shrunk regressions in tests/m9_fuzz.rs.",
    "Intersect": f"sphere_lens matches OCCT (3/3/2, volume 6e-11); Steinmetz solid (traced, crossing branches) volume 5e-9 / area 4e-9 vs 16r^3/3, 16r^2; coaxial cone vs analytic exact ({TB}); {OCC4}",
    "Section": f"box/sphere section: 7 edges, total length within 1e-9 of 6 * 2 pi sqrt(11) ({TB} fuzzy_section_split_general_history_determinism)",
    "Split": f"box split by an overlapping box: two valid solids of exactly 500 sharing the cut face ({TB})",
    "General fuse": f"two overlapping boxes: three valid solids 500 / 500 / 940 sharing faces ({TB})",
}
for cap, occt in [("Union", "BRepAlgoAPI_Fuse"), ("Subtract", "BRepAlgoAPI_Cut"), ("Intersect", "BRepAlgoAPI_Common"), ("Section", "BRepAlgoAPI_Section"),
                  ("Split", "BRepAlgoAPI_Splitter"), ("General fuse", "BOPAlgo_Builder")]:
    R(1, "Boolean: " + cap, occt, "Done", BOOL[cap], "bool, isect")
TB5, TJ5, OCC5 = "tests/m5_blend.rs", "tests/js/m5.test.mjs", "results exported to STEP validated by OCCT (6/6 valid, volume within 5e-14: tools/occt_check_export.py target/step_out_m5)"
R(1, "Fillet, constant radius", "BRepFilletAPI_MakeFillet", "Done", f"OCCT fillet_box (r 3) and small_fillet (r 0.05): identical F/E/V 26/56/24, volume/area within 3e-14; all-edge sweep r 0.01..9 on a 20x30x40 box vs closed form (1e-9); single edge, two edges at a vertex (mitre), cylinder rim (torus), hole rim after a cut, concave L-block edge, tangent-chain propagation (plate outline) vs analytic ({TB5}, {TJ5}); {OCC5}. Faces: planes / cylinders parallel to straight edges, coaxial surfaces of revolution at circular edges", "blend")
R(1, "Chamfer, two distances", "BRepFilletAPI_MakeChamfer", "Done", f"OCCT chamfer_box (d 2): identical F/E/V 26/48/24, volume within 1.4e-15; all-edge sweep d 0.01..9 vs closed form; unequal 2 x 3 on one edge, cylinder rim (cone), concave edge exact ({TB5}, {TJ5}); {OCC5}", "blend")
R(1, "Chamfer, distance and angle", "BRepFilletAPI_MakeChamfer (AddDA)", "Done", f"distance 2 at 30 degrees to the reference face: volume exact (1e-12) ({TB5}, {TJ5})", "blend")
for cap in ["Translate", "Rotate", "Scale", "Mirror"]:
    R(1, "Transform: " + cap, "BRepBuilderAPI_Transform / gp_Trsf", "Done", f"Exact similarity transform of every curve/surface type with pcurve maps, history (each sub-shape Modified): 8 shapes incl. Boolean results and an imported B-spline model x translate/rotate/scale 2.5, 0.1/mirror x, oblique - valid, volume/area/centre exact to 1e-9 (tests/m5_xform.rs); lens via JS ({TJ5}); mirrored and scaled results validated by OCCT", "build")
TS, TX, TJ3 = "tests/m3_step.rs", "tests/m3_export.rs", "tests/js/m3.test.mjs"
IMP = (f"37/37 regular files of the test set (20 synthetic from OCCT, 17 external from FreeCAD/OCCT/CadQuery/pythonocc/trimesh, AP203 and AP214) "
       f"match OCCT face/solid counts and volume/area: 35 within 1e-6, 2 within the file's own tolerance band ({TS}, {TJ3}); "
       f"two very large files tracked as known issues (NOTES.md)")
EXP = (f"Kernel primitives/sweeps and 9 imported models written, re-imported valid with volume/area within 1e-7 ({TX}); "
       f"OCCT reads every exported file: 46/48 valid with volume/area matching (tools/occt_check_export.py), 2 = one known face")
for cap, occt, ev in [("STEP AP203 import", "STEPControl_Reader", IMP), ("STEP AP203 export", "STEPControl_Writer", EXP),
                      ("STEP AP214 import", "STEPControl_Reader", IMP), ("STEP AP214 export", "STEPControl_Writer", EXP)]:
    R(1, cap, occt, "Done", ev, "step")
R(1, "Tessellation (deflection and angle)", "BRepMesh_IncrementalMesh", "Done",
  f"Watertight (welded edge check) on all primitives and sweeps, every triangle centroid within the requested deflection of the exact surface: {TM}; {TJ}; the 18 multi-feature parts: sampled triangle centroids within 2x the deflection of their own (trimmed) faces (tools/mesh_check.mjs), cross-drilled block mesh encloses the B-rep volume within 2.3e-4 (tests/m9_parts.rs)", "mesh")
for cap in ["Volume", "Area", "Center of mass", "Inertia"]:
    R(1, "Mass properties: " + cap, "BRepGProp / GProp_GProps", "Done", f"vs OCCT within 1e-12 on 6 models, analytic cones/spheres: {T2}; {TJ}", "query")
R(1, "Bounding boxes", "BRepBndLib::AddOptimal", "Done", f"Exact extremes of edges and curved faces; vs OCCT (which pads by 1e-7): {T2}", "query")
R(1, "Point-in-solid", "BRepClass3d_SolidClassifier", "Done", f"Ray parity over exact line/surface hits, retried on grazing/edge hits; 11 cases incl. on-face, on-edge, torus hole and inner equator ({TB} point_in_solid; {TJ4}); drives every Boolean classification", "bool")
R(1, "Shape validity checking", "BRepCheck_Analyzer", "Done",
  f"Topology + vertex-on-curve + pcurve consistency (SameParameter) + loop orientation ({T2} geometric_validity) + self-intersecting / intersecting wires (tolerance aware) + small edges + inside-out solids: bow-tie, hole crossing its outer loop, reversed solid, tiny edge detected (tests/m5_heal.rs validity_detects_defects); agrees with OCCT on all 37 imported files and every exported result", "topo, heal")
R(1, "History: Generated", "BRepBuilderAPI_MakeShape::Generated", "Done", f"Extrude/revolve record Generated for every face/edge/vertex: {T2} sweep_lineage_and_sharing", "lineage, build")
for cap in ["Modified", "Deleted"]:
    R(1, "History: " + cap, "BRepBuilderAPI_MakeShape::" + cap, "Done", f"Booleans record split faces as Modified and faces without image as Deleted (section edges Generated from both faces): drilled plate's top face -> its image in the result, tool caps Deleted ({TB}, {TJ4}); record/query model ({T1})", "lineage, bool")
R(1, "Structured error reporting", "Standard_Failure / BRepCheck_Status", "Done", f"{T1}; {TJ} (Degenerate etc. from sweeps and primitives)", "err, js")
# Tier 2
TSW, TOF, TPA, TJ6 = "tests/m6_sweep.rs", "tests/m6_offset.rs", "tests/m6_pattern.rs", "tests/js/m6.test.mjs"
OCC6 = "exported to STEP and validated by OCCT (valid, volume within 4e-9: tools/occt_check_export.py target/step_out_m6)"
CMP6 = "same operation built in OCCT (tools/occt_m6.py)"
R(2, "Sweep with guide curves", "BRepOffsetAPI_MakePipeShell", "Done",
  f"Profile turned towards and scaled with the guide: straight guide tapering a circle = cone frustum exact (4e-15, area 1e-15); helical guide twisting a square a quarter turn = volume of the square prism (7e-9, the guide's own fit error) ({TSW}, {TJ6}); taper {OCC6}", "offset")
R(2, "Sweep, Frenet orientation", "BRepOffsetAPI_MakePipeShell", "Done",
  f"Line+arc+line pipe: tube theorem V = A L within 2e-10, 5 faces, and {CMP6}: same F, volume 2e-10; arc = exact revolution (Pappus 3e-16); 4-turn helix spring V = A L within 4e-9 ({TSW}, {TJ6}); OCCT's pipe of the same spline spine differs by 1.4e-6 (its approximation); {OCC6}", "offset")
R(2, "Sweep, fixed orientation", "BRepOffsetAPI_MakePipeShell", "Done",
  f"Straight spine = exact extrusion; quarter arc: V = A dz exact (5e-15) and {CMP6}: volume 4e-12 ({TSW}, {TJ6}); {OCC6}", "offset")
R(2, "Loft", "BRepOffsetAPI_ThruSections", "Done",
  f"Ruled: square frustum and circle frustum exact (1e-15) and identical to OCCT's ruled loft (3e-15, same F); smooth: circles with quadratic radius reproduce pi int r^2 dz exactly (OCCT's approximating loft is 6e-4 off), oblique cylinder exact; square -> circle (circle split at the corner directions) vs exact slice integral 4e-15; open sections -> shell; alignment of start and direction ({TSW}, {TJ6}); {OCC6}", "offset")
R(2, "Shell (hollow)", "BRepOffsetAPI_MakeThickSolid", "Done",
  f"Box open at the top / at two faces / closed (void), outward walls, cylinder cup: exact volumes; box and cup identical to OCCT MakeThickSolid (volume 4e-15 / 2e-14, same F) ({TOF}, {TJ6}); {OCC6}", "offset")
R(2, "Thicken", "BRepOffset_MakeOffset", "Done",
  f"Square (both sides), cylinder side (tube, both sides), spherical cap (cone wall) exact; cylinder side identical to OCCT thickening (5e-16, same F) ({TOF}, {TJ6}); {OCC6}", "offset")
R(2, "Offset", "BRepOffsetAPI_MakeOffsetShape", "Done",
  f"Box +-2 intersection join, box +2 arc join = Steiner formula (2e-15, 26 faces), cylinder +1 arc (2e-15), sphere +-1.5, filleted box +1.5/-1 (radius r +- d) exact, L-block -1 with concave arc (fillet) exact; box arc/int, cylinder, filleted box, L-block identical to OCCT MakeOffsetShape (volume within 1.3e-12, same F) ({TOF}, {TJ6}); {OCC6}", "offset")
R(2, "Draft", "BRepOffsetAPI_DraftAngle", "Done",
  f"Box sides 5 deg (neutral at base / mid height / one face), cylinder -> cone frustum, hole wall widening: exact volumes; box and cylinder identical to OCCT DraftAngle (8e-16 / 1e-15, same F) ({TOF}, {TJ6}); {OCC6}", "offset")
R(2, "Planar offset of a wire or face (sketch offset)", "BRepOffsetAPI_MakeOffset", "Done",
  "Arc and sharp (intersection) joins; lines and circles offset exactly, other curves by a fitted B-spline; the raw contour split where it crosses itself and kept only at distance >= |d| on the offset side, so features narrower than 2|d| vanish and regions split. Squares, circles, a face with a hole (grown, and grown until the hole closes) exact; two squares joined by a bridge shrunk past it = two faces equal to OCCT MakeOffset (1e-9); open L outline, notched plate with a concave arc (both joins), ellipse +-1 = OCCT (1e-9 / 1e-7, the ellipse also = A + P d + pi d^2) (tests/m10_sketch.rs via tools/occt_sketch.py, tests/js/m10.test.mjs); pocket cut from an offset filleted sketch = OCCT volume to all printed digits", "sketch")
R(2, "Corner fillet and chamfer of a planar wire or face", "BRepFilletAPI_MakeFillet2d", "Done",
  "Fillet centre where both edges offset by r into the corner cross (line-line, line-arc, any planar curves); chamfer by lengths along each edge. Square all corners / one corner exact; D shape (line meets half circle) = OCCT MakeFillet2d (1e-9); radius past the edges refused (tests/m10_sketch.rs, tests/js/m10.test.mjs)", "sketch")
R(2, "Variable-radius fillet", "BRepFilletAPI_MakeFillet (law)", "Done",
  "Straight edge between planar faces, radius r0 -> r1 by a linear law or by OCCT's evolution for Add(r1, r2, E) (measured from OCCT: (3t + 12t^2 - 8t^3)/7); exact rational Bezier blend (circle of radius r(s) in every normal plane). "
  "5 cases match the section integral (rel 2.1e-10 .. 1.5e-9) and OCCT BRepFilletAPI_MakeFillet.Add(r1, r2, E) rebuilt on the same edge: volume within 3.2e-9, area within 1.9e-9, same 7 faces "
  "(tests/m8_fillet.rs, tools/occt_m8.py, tests/js/m8.test.mjs); two variable fillets on one box: 12/18/8 vertices/edges/faces, valid, volume 1.5e-9 (tests/m8_fillet.rs two_variable_fillets, JS, demo). Curved edges or faces: Unsupported error", "blend")
R(2, "Linear pattern", "gp_Trsf + fuse", "Done", f"5 overlapping cubes -> one 8x2x2 bar (merged to 6 faces), 4 separate cubes stay 4 solids, 5 bosses on a plate: exact volumes ({TPA}, {TJ6})", "build")
R(2, "Circular pattern", "gp_Trsf + fuse", "Done", f"6-hole bolt circle cut from a disk, 4 bars at 45 deg (16-gon star, 8 (9 - sqrt 2)): exact volumes ({TPA}, {TJ6})", "build")
TQ, TIO, TJ7 = "tests/m7_query.rs", "tests/m7_io.rs", "tests/js/m7.test.mjs"
R(2, "Minimum distance", "BRepExtrema_DistShapeShape", "Done", f"12 shape pairs (box faces / corners / edges, sphere-sphere, box-sphere, skew cylinders, torus-sphere, cone-sphere, overlap, nested, vertex-box, line-sphere) vs analytic within 2e-15 and vs OCCT BRepExtrema within 7.6e-12 (OCCT's own error), closest points consistent, sub-shapes reported ({TQ}, {TJ7}; tools/occt_m7.py)", "query")
R(2, "Closest point", "BRepExtrema / GeomAPI_ProjectPointOnSurf", "Done", f"Point to torus (analytic point and distance 1e-12, matches OCCT), to a box edge (edge reported), to the wall of a drilled hole ({TQ}, {TJ7})", "query")
R(2, "Ray casting", "IntCurvesFace_ShapeIntersector", "Done", f"Sphere chord, tangent touch, box, box with tmax, torus (4 hits), drilled plate (down the hole, beside it, across it): parameters exact to 1e-10 and identical hit lists from OCCT ({TQ}, {TJ7}); picking in the demo", "query")
R(2, "Hidden-line views", "HLRBRep_Algo", "Done", "Optional add-on outside the core (dist/nanodraw.js, on the public ray caster and face queries). Edges and silhouettes seen along any direction, split into visible and hidden pieces and projected for drawings (sharp, smooth and silhouette kinds; seams not drawn). Exact lengths on a drilled box, a cylinder and a sphere (tests/js/m13.test.mjs); on OCCT's own STEP exports of the 118 test parts in 3 views, rasterised drawings agree with OCCT's exact HLRBRep on 294 of 354 views to 1% of their visible pixels (335 to 5%); the rest checked by eye: OCCT draws seams, and differs on lines lying exactly behind others (tools/bench/hlr_nano.mjs, hlr_occt.py, hlr_raster.py)", "hlr")
R(2, "Healing: sewing", "BRepBuilderAPI_Sewing", "Done", "Box, cylinder, sphere, torus, a Boolean result and a 26-face filleted cube exploded into loose faces sew back into valid solids (exact, and with 1e-5 gaps at tolerance 1e-4); gaps beyond tolerance stay open; open box gives a shell (tests/m5_heal.rs sewing; tests/js/m5.test.mjs). T-junctions (partial edge overlaps) are not split", "heal")
R(2, "Healing: gap fixing", "ShapeFix_Wire", "Done", "Shuffled, reversed segments with 1e-5 gaps merged into a closed wire (square area exact to 1e-4); 0.5 gaps bridged by new edges; gaps beyond max_gap reported NotClosed (tests/m5_heal.rs gap_fixing; tests/js/m5.test.mjs)", "heal")
R(2, "Healing: orientation fixing", "ShapeFix_Shell", "Done", f"Propagation across shared edges + outward by volume sign: {T2} orientation_fixing (6 mis-oriented faces repaired)", "build")
R(2, "Native serialization format", "BRepTools::Write / BinTools", "Done", f"10 shapes (primitives, fillets, Booleans, offset, loft, 3 imported STEP models) written and read back: counts, volume and area bit-identical, valid, tags kept, re-written bytes identical, reads into a non-empty store; truncated, damaged and foreign files rejected with Parse and no change to the store ({TIO}, {TJ7})", "lineage")
R(2, "STL export", "StlAPI_Writer", "Done", f"Binary and ASCII: triangle counts and enclosed volume checked by parsing back; OCCT's STL reader reads all 4 files with the same triangle counts and volumes (to 1e-6) ({TIO}, {TJ7}; tools/occt_m7.py)", "io")
R(2, "STL import", "StlAPI_Reader", "Done", "Binary and ASCII; identical vertices welded, degenerate triangles dropped, a solid when closed (turned outward if wound inward), else a shell; optional merging of coplanar triangles into planar faces with per-entity tolerances. Box (12 triangles / 6 merged faces, volume exact), plate with a hole and curved parts valid either way, imported solids cut by Booleans, one-triangle shell, inward tetrahedron, garbage rejected (tests/js/m11.test.mjs); 3.5-7x faster than OCCT's reader, which returns loose triangles", "io")
R(2, "Surface of extrusion", "Geom_SurfaceOfLinearExtrusion", "Done", f"{GEO}; oblique extrusions of arcs ({T2})", "geom")
R(2, "Surface of revolution", "Geom_SurfaceOfRevolution", "Done", f"{GEO}; revolved NURBS profiles, Pappus check ({T2}), tessellated ({TM})", "geom")
# Tier 3
R(3, "Surface/surface intersection API", "GeomAPI_IntSS", "Done", f"Exact plane/plane, coaxial (circles), sphere/sphere, plane/cylinder (lines, ellipse), parallel and equal cylinders within 1e-13; traced cylinder/cylinder, torus/plane, Bezier/sphere within 1e-8 after refinement ({TI}); JS intersectSurfaces ({TJ4})", "isect")
R(3, "Curve/surface intersection API", "GeomAPI_IntCS", "Done", f"line/sphere, tangent line/cylinder (double root), circle/plane, Bezier/cylinder, line/Bezier patch exact to 1e-12; curve-on-surface detected ({TI}); JS intersectCurveSurface ({TJ4})", "isect")
R(3, "Curve/curve intersection API", "Geom2dAPI_InterCurveCurve", "Done", f"crossing lines, tangent circle/line, overlapping segments (exact end points) ({TI}); JS intersectCurves ({TJ4}); used for coplanar edge crossings in Booleans", "isect")
TF = "src/fit.rs tests"
R(3, "Curve interpolation", "GeomAPI_Interpolate", "Done", f"Reproduces a cubic exactly (1e-12) and passes through every point of a helix (chord-length parameters) ({TF}, {TJ6}); exact conversion of conics and trimming/elevation by collocation (1e-15)", "geom")
R(3, "Curve approximation", "GeomAPI_PointsToBSpline", "Done", f"400 helix samples within 1e-2 / 1e-4 / 1e-6 with 13 / 42 / 94 poles; reported error checked independently ({TF}, {TJ6})", "geom")
R(3, "Surface interpolation", "GeomAPI_PointsToBSplineSurface", "Done", f"7 x 9 grid of a bicubic polynomial reproduced to 1e-12 ({TF}, {TJ6})", "geom")
R(3, "Surface approximation", "GeomAPI_PointsToBSplineSurface", "Done", f"40 x 30 grid of a wave within 1e-3 with 19 x 19 poles; tolerance met at 1e-5 ({TF}, {TJ6})", "geom")
R(3, "Offset surfaces", "Geom_OffsetSurface", "Done", f"Evaluation incl. derivatives (Weingarten) checked by finite differences, offset sphere radius exact to 1e-12 ({TE})", "geom")
TM8, TX8, TO8, TJ8 = "tests/m8_io.rs", "tests/m8_step.rs", "tools/occt_m8.py", "tests/js/m8.test.mjs"
R(3, "glTF export", "RWGltf_CafWriter", "Done", f"GLB 2.0: one mesh, a primitive and PBR material per face colour (sRGB to linear), node named after the root; OCCT RWGltf_CafReader reads the 4-part coloured model: 5620 triangles (= kernel) and the 4 colours exactly ({TM8}, {TO8}); GLB header/primitives/materials checked in {TJ8}", "io")
R(3, "OBJ export", "RWObj_CafWriter", "Done", f"OBJ with normals, a group and `usemtl` per face colour, plus the MTL file; an independent parser reads 5620 triangles (= kernel), 4 materials with the exact colours and a closed mesh ({TM8}, {TO8}; this OCP build has no RWObj reader); {TJ8}", "io")
R(3, "STEP names", "STEPCAFControl / XCAF", "Done", f"Product names (PRODUCT via PD/PDF, quotes and \\X\\ escapes) imported onto assembly nodes and parts, kept by transforms, native files and re-export; OCCT's XCAF tree of 4 source files and of our re-exports identical, names included; a 'Stand' assembly built in code read back by OCCT with every name ({TX8}, {TO8}, {TJ8})", "step, topo")
R(3, "STEP colors", "STEPCAFControl / XCAF", "Done", f"STYLED_ITEM / OVER_RIDING_STYLED_ITEM colours (COLOUR_RGB and pre-defined) on solids and faces imported; AP214 export writes the presentation chain (MDGPR); OCCT reads identical solid and face colours from our re-exports of as1, two_color_cube, red_cube_blue_cylinder, box_sides ({TX8}, {TO8}, {TJ8})", "step, topo")
R(3, "STEP assemblies", "STEPCAFControl / XCAF", "Done",
  f"Import builds the nested assembly tree (NAUO/CDSR/MAPPED_ITEM placements) as named compounds; export writes products, NAUO, CDSR and placed representation relationships; OCCT reads our as1 re-export as the same 28-node tree, geometry valid and volumes within 3.6e-14 (occt_check_export target/step_out_m8); native files keep the tree ({TS}, {TX8}, {TO8}, {TJ8})", "step")
R(3, "Undo/redo of kernel state", "OCAF undo", "Done", f"Undo to a mark and redo restore the exact state hashes through a Boolean and a fillet; two undos then two redos; a new operation after an undo refuses redo ({TIO} undo_redo, {T1}, {TJ7})", "topo")
R(3, "Multiple tolerance levels beyond a global value", "per-entity tolerances + fuzzy", "Done", f"Global + per-entity (raised on import and vertex merging, honoured by every check) + per-operation fuzzy: a 1e-5 gap stays two solids by default and fuses into one valid solid with fuzzy 1e-4 ({TB}); STEP import tolerance-aware ({TS})", "core_types, bool")
R(3, "Sheets: extrude / revolve wires and edges", "BRepPrimAPI_MakePrism / MakeRevol", "Done", "Shell from a wire, face from an edge; areas exact for lines, circles, partial and full turns: tests/js/m15_project.test.mjs", "build")
R(3, "Projecting wires onto shapes", "BRepProj_Projection", "Done", "Compound of wires in order along the direction; lengths equal to OCCT's on five box / sphere / cylinder cases, to integrals, through holes, splines: tests/js/m15_project.test.mjs", "build")
R(3, "Dividing faces by curves (imprint)", "BRepFeat_SplitShape", "Done", "Faces of solids, shells and single faces divided by sheets, area and volume unchanged; emboss / engrave on a cylinder to the analytic volume: tests/js/m15_project.test.mjs", "boolean")
R(3, "Repair of damaged imports", "ShapeFix (Wire, Face, Shell, Solid) + BRepBuilderAPI_Sewing", "Done", "On import: loops out of order, wrong edge / loop / face flags, missing edges and seams, duplicate faces, vertices off their curves; repair(): unshared faces, openings. 2,106 of 2,128 damaged files give the part back, OCCT 1,660 (tools/bench/damage.py); tests/js/m16_repair.test.mjs", "step")
R(3, "Filling an n-sided opening", "BRepOffsetAPI_MakeFilling", "Done", "Plane, cylinder, sphere, cone or torus where the boundary lies on one (exact); else the least-bending B-spline face, tangent to given faces, through given points; closer to known surfaces than OCCT in 3 of 4 cases: tests/js/m17_fill.test.mjs", "fill")
R(3, "Defeaturing (remove faces, heal the gap)", "BRepAlgoAPI_Defeaturing", "Partial", "Holes, pockets, bosses, fillets, chamfers, fillet chains with corner blends, a fully rounded box, a radial pipe hole removed exactly (12 cases); hand-made and STEP cases in tests/js/m14_defeature.test.mjs; on the 1,117 single curved faces of 124 parts Nano heals 591 (removed faces gone, result valid), OCCT 556 (counting only changes to the part); where both heal, volumes agree to 1e-3 on 461 of 487. B-spline neighbours do not extend yet", "defeature")


def main():
    label = sys.argv[1] if len(sys.argv) > 1 else "latest"
    extra = sys.argv[2:]  # summary lines: model set, memory, rebuild
    n = len(ROWS)
    done = sum(r[3] == "Done" for r in ROWS)
    part = sum(r[3] == "Partial" for r in ROWS)
    size = open(os.path.join(ROOT, f"reports/size-{label}.txt")).read()
    tot = re.search(r"TOTAL\s+([\d,]+)\s+gzip -9:\s+([\d,]+)", size)
    files = re.findall(r"dist/(\S+)\s+([\d,]+)", size)
    total = int(tot.group(1).replace(",", ""))
    lines = ["| Capability | OCCT equivalent | Tier | Status | Test evidence | Bytes used (module) |", "|---|---|---|---|---|---|"]
    for cap, occt, tier, st, ev, by in ROWS:
        lines.append(f"| {cap} | {occt} | {tier} | {st} | {ev} | {by} |")
    s = open(os.path.join(ROOT, "CAPABILITIES.md")).read()
    head = s[:s.index("## Parity matrix")]
    out = head + f"""## Parity matrix (update every milestone)
Generated by `tools/matrix.py`. **Done** = implemented and verified by passing tests (counts). **Partial** = some behaviour exists and is tested, not usable end to end (does not count). **Planned Mx** = not started. {n} atomic rows; 95% requires {-(-95 * n // 100)} Done. Per-module bytes: reports/size-{label}.txt.

{chr(10).join(lines)}

## Summary (update every milestone)
- Checklist implemented and verified: {done} / {n} ({100 * done / n:.1f}%); Partial: {part}  [after {label}]
- Package size: {total:,} bytes ({' + '.join(f'{f} {b}' for f, b in files)}); headroom {1_000_000 - total:,} to the limit, {900_000 - total:,} to the 900,000 target; gzip {tot.group(2)} (information only)
""" + "".join(f"- {x}\n" for x in extra)
    open(os.path.join(ROOT, "CAPABILITIES.md"), "w").write(out)
    print(f"{done}/{n} done ({100 * done / n:.1f}%), {part} partial")


if __name__ == "__main__":
    main()
