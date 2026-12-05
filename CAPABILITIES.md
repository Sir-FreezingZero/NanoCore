# Capability Checklist (95% required)

Score = capabilities implemented AND verified by passing tests, divided by total. Implement in tier order, and pursue all tiers.

## Tier 1
- Topology: vertex, edge, wire, face, shell, solid, compound, with exact geometry
- Geometry: planes, cylinders, cones, spheres, tori, Bezier and B-spline/NURBS curves and surfaces, pcurves (2D curves on surfaces), trimmed surfaces
- Primitives: box, cylinder, cone, sphere, torus, prism/extrude, revolve
- Booleans: union, subtract, intersect, section, split, general fuse
- Fillet (constant radius) and chamfer (two distances; distance and angle)
- Transforms: translate, rotate, scale, mirror
- STEP AP203/AP214 import and export (geometry and topology)
- Tessellation with controllable deflection and angle
- Mass properties (volume, area, center of mass, inertia), bounding boxes, point-in-solid
- Shape validity checking
- Topology history (Modified / Generated / Deleted)
- Structured error reporting

## Tier 2
- Sweep (guide curves; Frenet and fixed orientation), loft
- Shell / thicken, offset, draft
- Variable-radius fillets
- Linear and circular patterns
- Minimum distance, closest point, ray casting
- Shape healing: sewing, gap fixing, orientation fixing
- Native serialization format
- STL export
- Surfaces of extrusion and revolution

## Tier 3
- Public surface/surface, curve/surface, curve/curve intersection API
- Curve and surface interpolation and approximation
- Offset surfaces
- glTF and OBJ export
- STEP names, colors, assemblies
- Undo/redo of kernel state
- Multiple tolerance levels beyond a global value

## Parity matrix (update every milestone)
Status: **Done** = implemented and verified by passing tests (counts toward the score). **Partial** = data model or part of the behaviour exists and is tested, not yet usable end to end (does not count). **Planned Mx** = not started. Checklist items are split into 91 atomic rows; 95% requires 87 Done.

| Capability | OCCT equivalent | Tier | Status | Test evidence | Bytes used |
|---|---|---|---|---|---|
| Topology: Vertex | TopoDS_Vertex / BRep_TVertex | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Edge (incl. degenerate, closed, seam) | TopoDS_Edge / BRep_TEdge | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Wire | TopoDS_Wire | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Face (bounded by wires; natural bounds for closed surfaces) | TopoDS_Face / BRep_TFace | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Shell | TopoDS_Shell | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Solid (outer shell + voids) | TopoDS_Solid | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Topology: Compound (nested, shared children) | TopoDS_Compound | 1 | Done | tests/m1_data_model.rs: cube, holed box (genus 1), cylinder with seam, sphere with degenerate edges, torus (genus 1), compound sharing; tests/js/m1.test.mjs | topo ~5.2 KB shared |
| Geometry: Lines, circles, ellipses | Geom_Line / Geom_Circle / Geom_Ellipse | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Plane | Geom_Plane | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Cylinder | Geom_CylindricalSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Cone | Geom_ConicalSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Sphere | Geom_SphericalSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Torus | Geom_ToroidalSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Bezier curves | Geom_BezierCurve | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Bezier surfaces | Geom_BezierSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: B-spline/NURBS curves | Geom_BSplineCurve | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: B-spline/NURBS surfaces | Geom_BSplineSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: pcurves (2D curves on surfaces, seams) | Geom2d_* / BRep_CurveOnSurface | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Geometry: Trimmed surfaces (face bounds) | Geom_RectangularTrimmedSurface / BRepLib face bounds | 1 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom ~4.1 KB shared |
| Primitive: Box | BRepPrimAPI_MakeBox | 1 | Planned M2 | - | 0 |
| Primitive: Cylinder | BRepPrimAPI_MakeCylinder | 1 | Planned M2 | - | 0 |
| Primitive: Cone | BRepPrimAPI_MakeCone | 1 | Planned M2 | - | 0 |
| Primitive: Sphere | BRepPrimAPI_MakeSphere | 1 | Planned M2 | - | 0 |
| Primitive: Torus | BRepPrimAPI_MakeTorus | 1 | Planned M2 | - | 0 |
| Primitive: Prism / extrude | BRepPrimAPI_MakePrism | 1 | Planned M2 | - | 0 |
| Primitive: Revolve | BRepPrimAPI_MakeRevol | 1 | Planned M2 | - | 0 |
| Boolean: Union | BRepAlgoAPI_Fuse | 1 | Planned M4 | - | 0 |
| Boolean: Subtract | BRepAlgoAPI_Cut | 1 | Planned M4 | - | 0 |
| Boolean: Intersect | BRepAlgoAPI_Common | 1 | Planned M4 | - | 0 |
| Boolean: Section | BRepAlgoAPI_Section | 1 | Planned M4 | - | 0 |
| Boolean: Split | BRepAlgoAPI_Splitter | 1 | Planned M4 | - | 0 |
| Boolean: General fuse | BOPAlgo_Builder / BRepAlgoAPI_BuilderAlgo | 1 | Planned M4 | - | 0 |
| Fillet, constant radius | BRepFilletAPI_MakeFillet | 1 | Planned M5 | - | 0 |
| Chamfer, two distances | BRepFilletAPI_MakeChamfer | 1 | Planned M5 | - | 0 |
| Chamfer, distance and angle | BRepFilletAPI_MakeChamfer (AddDA) | 1 | Planned M5 | - | 0 |
| Transform: Translate | BRepBuilderAPI_Transform / gp_Trsf | 1 | Planned M5 | - | 0 |
| Transform: Rotate | BRepBuilderAPI_Transform / gp_Trsf | 1 | Planned M5 | - | 0 |
| Transform: Scale | BRepBuilderAPI_Transform / gp_Trsf | 1 | Planned M5 | - | 0 |
| Transform: Mirror | BRepBuilderAPI_Transform / gp_Trsf | 1 | Planned M5 | - | 0 |
| STEP AP203 import | STEPControl_Reader | 1 | Planned M3 | - | 0 |
| STEP AP203 export | STEPControl_Writer | 1 | Planned M3 | - | 0 |
| STEP AP214 import | STEPControl_Reader / STEPCAFControl | 1 | Planned M3 | - | 0 |
| STEP AP214 export | STEPControl_Writer / STEPCAFControl | 1 | Planned M3 | - | 0 |
| Tessellation (deflection and angle) | BRepMesh_IncrementalMesh | 1 | Planned M2 | - | 0 |
| Mass properties: Volume | BRepGProp / GProp_GProps | 1 | Planned M2 | - | 0 |
| Mass properties: Area | BRepGProp / GProp_GProps | 1 | Planned M2 | - | 0 |
| Mass properties: Center of mass | BRepGProp / GProp_GProps | 1 | Planned M2 | - | 0 |
| Mass properties: Inertia | BRepGProp / GProp_GProps | 1 | Planned M2 | - | 0 |
| Bounding boxes | BRepBndLib / Bnd_Box | 1 | Planned M2 | - | 0 |
| Point-in-solid | BRepClass3d_SolidClassifier | 1 | Planned M7 | - | 0 |
| Shape validity checking | BRepCheck_Analyzer | 1 | Partial | Topological checks done (refs, closed wires, free / non-manifold / mis-oriented edges, tolerance ordering, Euler): tests/m1_data_model.rs defects_are_detected; geometric checks (vertex on curve, pcurve vs 3D curve, self-intersection) in M5 | topo ~5.2 KB shared |
| History: Modified | BRepTools_History / BRepBuilderAPI_MakeShape::Modified | 1 | Partial | Records + queries + lineage chains: tests/m1_data_model.rs lineage_records_and_queries; no modelling operation emits history yet | lineage ~0.3 KB |
| History: Generated | BRepTools_History / BRepBuilderAPI_MakeShape::Generated | 1 | Partial | Records + queries + lineage chains: tests/m1_data_model.rs lineage_records_and_queries; no modelling operation emits history yet | lineage ~0.3 KB |
| History: Deleted | BRepTools_History / BRepBuilderAPI_MakeShape::Deleted | 1 | Partial | Records + queries + lineage chains: tests/m1_data_model.rs lineage_records_and_queries; no modelling operation emits history yet | lineage ~0.3 KB |
| Structured error reporting | Standard_Failure / BRepCheck_Status | 1 | Done | Stable codes + entity + info: tests/m1_data_model.rs builder_errors_are_structured; tests/js/m1.test.mjs (NanoError) | err ~0.7 KB + JS table |
| Sweep with guide curves | BRepOffsetAPI_MakePipeShell (auxiliary spine) | 2 | Planned M6 | - | 0 |
| Sweep, Frenet orientation | BRepOffsetAPI_MakePipeShell SetMode(Frenet) | 2 | Planned M6 | - | 0 |
| Sweep, fixed orientation | BRepOffsetAPI_MakePipeShell SetMode(fixed) | 2 | Planned M6 | - | 0 |
| Loft | BRepOffsetAPI_ThruSections | 2 | Planned M6 | - | 0 |
| Shell (hollow) | BRepOffsetAPI_MakeThickSolid | 2 | Planned M6 | - | 0 |
| Thicken | BRepOffset_MakeOffset (thick) | 2 | Planned M6 | - | 0 |
| Offset | BRepOffsetAPI_MakeOffsetShape | 2 | Planned M6 | - | 0 |
| Draft | BRepOffsetAPI_DraftAngle | 2 | Planned M6 | - | 0 |
| Variable-radius fillet | BRepFilletAPI_MakeFillet (law) | 2 | Planned M5/M8 | - | 0 |
| Linear pattern | (gp_Trsf + BRepAlgoAPI_Fuse) | 2 | Planned M6 | - | 0 |
| Circular pattern | (gp_Trsf + BRepAlgoAPI_Fuse) | 2 | Planned M6 | - | 0 |
| Minimum distance | BRepExtrema_DistShapeShape | 2 | Planned M7 | - | 0 |
| Closest point | BRepExtrema_DistShapeShape / GeomAPI_ProjectPointOnSurf | 2 | Planned M7 | - | 0 |
| Ray casting | IntCurvesFace_ShapeIntersector | 2 | Planned M7 | - | 0 |
| Healing: sewing | BRepBuilderAPI_Sewing | 2 | Planned M5 | - | 0 |
| Healing: gap fixing | ShapeFix_Wire / ShapeFix_Shape | 2 | Planned M5 | - | 0 |
| Healing: orientation fixing | ShapeFix_Shell / BRepLib::OrientClosedSolid | 2 | Planned M5 | - | 0 |
| Native serialization format | BRepTools::Write / BinTools | 2 | Planned M7 | - | 0 |
| STL export | StlAPI_Writer | 2 | Planned M7 | - | 0 |
| Surface of extrusion | Geom_SurfaceOfLinearExtrusion | 2 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom (shared) |
| Surface of revolution | Geom_SurfaceOfRevolution | 2 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom (shared) |
| Surface/surface intersection API | GeomAPI_IntSS | 3 | Planned M4 | - | 0 |
| Curve/surface intersection API | GeomAPI_IntCS | 3 | Planned M4 | - | 0 |
| Curve/curve intersection API | GeomAPI_ExtremaCurveCurve / Geom2dAPI_InterCurveCurve | 3 | Planned M4 | - | 0 |
| Curve interpolation | GeomAPI_Interpolate | 3 | Planned M6 | - | 0 |
| Curve approximation | GeomAPI_PointsToBSpline | 3 | Planned M6 | - | 0 |
| Surface interpolation | GeomAPI_PointsToBSplineSurface (interp) | 3 | Planned M6 | - | 0 |
| Surface approximation | GeomAPI_PointsToBSplineSurface | 3 | Planned M6 | - | 0 |
| Offset surfaces | Geom_OffsetSurface | 3 | Partial | Data model + validation only (geom.rs unit tests); evaluation arrives in M2 | geom (shared) |
| glTF export | RWGltf_CafWriter | 3 | Planned M8 | - | 0 |
| OBJ export | RWObj_CafWriter | 3 | Planned M8 | - | 0 |
| STEP names | STEPCAFControl / XCAF | 3 | Planned M8 | - | 0 |
| STEP colors | STEPCAFControl / XCAF | 3 | Planned M8 | - | 0 |
| STEP assemblies | STEPCAFControl / XCAF | 3 | Planned M8 | - | 0 |
| Undo/redo of kernel state | TDocStd_Document undo (OCAF) | 3 | Partial | mark/rollback (undo) with exact state hash restore: tests/m1_data_model.rs determinism_and_rollback, tests/js/m1.test.mjs; redo needs op replay (M7) | topo (shared) |
| Multiple tolerance levels beyond a global value | BRep_Tool::Tolerance per entity + fuzzy Booleans | 3 | Partial | Global + per-entity + per-op fuzzy model, tolerance-ordering check: src/tol.rs tests, tests/m1_data_model.rs; used by operations from M4 | core_types (shared) |

## Summary (update every milestone)
- Checklist implemented and verified: 8 / 91 (8.8%); Partial: 21  [after milestone 1]
- Model test set passing vs. OCCT: 0 / 39 (set built: 20 hand-built + 19 external STEP files; OCCT reference values in tests/models/reference.json; kernel cannot import STEP until M3)
- Package size: 31,364 bytes (nano.wasm 26,878 + nano.js 4,486); headroom 968,636 to the 1,000,000 limit, 868,636 to the 900,000 target; gzip 13,512 (information only)
- Peak memory (100-feature model): not measurable yet (no modelling operations). Measured: 200 hand-built cubes = 987,648 B heap in use, 1,045,120 B peak
- Rebuild benchmark (10 features): not measurable yet (no features)
