#!/usr/bin/env python3
"""Model test set and OCCT reference values (volume, centre and inertia from OCCT's
adaptive Gauss-Kronrod integration with eps 1e-10; area with eps 1e-10).

1. Builds the hand-made tricky cases with OCCT (cadquery-ocp, OCCT 7.8+) and writes them
   as STEP to tests/models/synthetic/.
2. Reads every model in tests/models/external/ and tests/models/synthetic/ with OCCT.
3. Writes tests/models/reference.json: per model the topology counts, validity,
   volume, area, centre of mass, inertia about the centre of mass and the bounding box.
   Later milestones compare the kernel against these values.

Run: python3 tools/occt_ref.py
"""
import json, math, os, sys, time

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeWire, BRepBuilderAPI_Transform
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipe, BRepOffsetAPI_MakeThickSolid, BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus)
from OCP.Bnd import Bnd_Box
from OCP.GC import GC_MakeCircle
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX
from OCP.TopExp import TopExp
from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as TopTools_IndexedMapOfShape, List_TopoDS_Shape as TopTools_ListOfShape
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SYN = os.path.join(ROOT, "tests/models/synthetic")
EXT = os.path.join(ROOT, "tests/models/external")


def P(x, y, z):
    return gp_Pnt(x, y, z)


def edges(s):
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(s, TopAbs_EDGE, m)
    return [m.FindKey(i) for i in range(1, m.Extent() + 1)]


def fillet_all(s, r):
    f = BRepFilletAPI_MakeFillet(s)
    for e in edges(s):
        f.Add(r, TopoDS.Edge(e))
    return f.Shape()


def chamfer_all(s, d):
    f = BRepFilletAPI_MakeChamfer(s)
    for e in edges(s):
        f.Add(d, TopoDS.Edge(e))
    return f.Shape()


def bspline(pts):
    a = TColgp_Array1OfPnt(1, len(pts))
    for i, p in enumerate(pts):
        a.SetValue(i + 1, P(*p))
    return GeomAPI_PointsToBSpline(a).Curve()


def polygon_face(pts):
    poly = BRepBuilderAPI_MakePolygon()
    for p in pts:
        poly.Add(P(*p))
    poly.Close()
    return BRepBuilderAPI_MakeFace(poly.Wire()).Face()


def synthetic():
    """Hand-built cases. Each targets a known-hard situation (see 'why')."""
    m = {}
    box = lambda x, y, z, o=(0, 0, 0): BRepPrimAPI_MakeBox(P(*o), x, y, z).Shape()
    m["box"] = (box(10, 20, 30), "primitive")
    m["cylinder"] = (BRepPrimAPI_MakeCylinder(5, 12).Shape(), "primitive, seam edge")
    m["cone"] = (BRepPrimAPI_MakeCone(6, 2, 10).Shape(), "primitive, truncated cone")
    m["sphere"] = (BRepPrimAPI_MakeSphere(7).Shape(), "primitive, degenerate pole edges")
    m["torus"] = (BRepPrimAPI_MakeTorus(10, 2).Shape(), "primitive, genus 1, two seams")
    hole = BRepPrimAPI_MakeCylinder(gp_Ax2(P(20, 20, -1), gp_Dir(0, 0, 1)), 5, 12).Shape()
    m["box_hole"] = (BRepAlgoAPI_Cut(box(40, 40, 10), hole).Shape(), "boolean cut, inner loops, genus 1")
    tl = TopTools_ListOfShape()
    b50 = box(50, 50, 50)
    top = [f for f in _faces(b50) if _face_center_z(f) > 49.9][0]
    tl.Append(top)
    ts = BRepOffsetAPI_MakeThickSolid()
    ts.MakeThickSolidByJoin(b50, tl, -0.2, 1e-4)
    m["thin_wall"] = (ts.Shape(), "shell with 0.2 walls on a 50 box (thin walls)")
    c1 = BRepPrimAPI_MakeCylinder(gp_Ax2(P(0, 0, 0), gp_Dir(0, 0, 1)), 5, 10).Shape()
    c2 = BRepPrimAPI_MakeCylinder(gp_Ax2(P(10, 0, 0), gp_Dir(0, 0, 1)), 5, 10).Shape()
    m["tangent_cylinders"] = (BRepAlgoAPI_Fuse(c1, c2).Shape(), "fuse of cylinders tangent along a line")
    m["coincident_boxes"] = (BRepAlgoAPI_Fuse(box(10, 10, 10), box(10, 10, 10, (10, 0, 0))).Shape(), "fuse with a fully shared face")
    m["partial_coincident"] = (BRepAlgoAPI_Fuse(box(10, 10, 10), box(10, 10, 10, (5, 5, 0))).Shape(), "coplanar top/bottom faces partly overlapping")
    m["small_fillet"] = (fillet_all(box(20, 20, 20), 0.05), "all edges filleted r=0.05 (small radii)")
    m["fillet_box"] = (fillet_all(box(20, 20, 20), 3), "all edges filleted r=3, vertex blends")
    m["chamfer_box"] = (chamfer_all(box(20, 20, 20), 2), "all edges chamfered 2")
    prof = BRepBuilderAPI_MakeWire()
    sp = bspline([(4, 0, 0), (6, 0, 4), (3, 0, 9), (5, 0, 14)])
    for e in [BRepBuilderAPI_MakeEdge(P(0, 0, 0), P(4, 0, 0)).Edge(), BRepBuilderAPI_MakeEdge(sp).Edge(),
              BRepBuilderAPI_MakeEdge(P(5, 0, 14), P(0, 0, 14)).Edge(), BRepBuilderAPI_MakeEdge(P(0, 0, 14), P(0, 0, 0)).Edge()]:
        prof.Add(e)
    pf = BRepBuilderAPI_MakeFace(prof.Wire()).Face()
    m["revolve_spline"] = (BRepPrimAPI_MakeRevol(pf, gp_Ax1(P(0, 0, 0), gp_Dir(0, 0, 1))).Shape(), "revolved B-spline profile, axis on boundary")
    ts2 = BRepOffsetAPI_ThruSections(True)
    sq = BRepBuilderAPI_MakePolygon(P(-5, -5, 0), P(5, -5, 0), P(5, 5, 0), P(-5, 5, 0), True).Wire()
    ci = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(P(0, 0, 15), gp_Dir(0, 0, 1)), 4)).Edge()).Wire()
    ts2.AddWire(sq)
    ts2.AddWire(ci)
    m["loft_square_circle"] = (ts2.Shape(), "loft between incompatible sections")
    path = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(bspline([(0, 0, 0), (10, 5, 10), (20, -5, 20), (30, 0, 30)])).Edge()).Wire()
    disk = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(P(0, 0, 0), _tan(path)), 1.5)).Edge()).Wire()).Face()
    m["sweep_pipe"] = (BRepOffsetAPI_MakePipe(path, disk).Shape(), "circle swept along a B-spline")
    m["sphere_minus_box"] = (BRepAlgoAPI_Cut(BRepPrimAPI_MakeSphere(10).Shape(), box(20, 20, 20)).Shape(), "cut through sphere poles' region")
    tor = BRepPrimAPI_MakeTorus(10, 2).Shape()
    cyl = BRepPrimAPI_MakeCylinder(gp_Ax2(P(0, 0, -5), gp_Dir(0, 0, 1)), 8, 10).Shape()
    m["torus_cylinder_tangent"] = (BRepAlgoAPI_Fuse(tor, cyl).Shape(), "cylinder tangent to torus inner equator")
    star = [(math.cos(i * math.pi / 12) * (10 if i % 2 == 0 else 4), math.sin(i * math.pi / 12) * (10 if i % 2 == 0 else 4), 0) for i in range(24)]
    m["star_extrude"] = (BRepPrimAPI_MakePrism(polygon_face(star), gp_Vec(0, 0, 5)).Shape(), "24-edge polygon extruded")
    s1 = BRepPrimAPI_MakeSphere(P(0, 0, 0), 10).Shape()
    s2 = BRepPrimAPI_MakeSphere(P(12, 0, 0), 10).Shape()
    m["sphere_lens"] = (BRepAlgoAPI_Common(s1, s2).Shape(), "common of two spheres (lens, sharp edge)")
    return m


def _tan(path):
    from OCP.BRepAdaptor import BRepAdaptor_CompCurve
    c = BRepAdaptor_CompCurve(path)
    p, v = gp_Pnt(), gp_Vec()
    c.D1(c.FirstParameter(), p, v)
    return gp_Dir(v)


def _faces(s):
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(s, TopAbs_FACE, m)
    return [m.FindKey(i) for i in range(1, m.Extent() + 1)]


def _face_center_z(f):
    g = GProp_GProps()
    BRepGProp.SurfaceProperties_s(f, g)
    return g.CentreOfMass().Z()


def count(s, t):
    m = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(s, t, m)
    return m.Extent()


def props(s, eps=1e-10, gk_moments=True):
    out = {k: count(s, t) for k, t in [("solids", TopAbs_SOLID), ("shells", TopAbs_SHELL), ("faces", TopAbs_FACE), ("edges", TopAbs_EDGE), ("vertices", TopAbs_VERTEX)]}
    out["valid"] = bool(BRepCheck_Analyzer(s).IsValid())
    # high-precision adaptive integration (OCCT's default rule is off by up to 4e-4
    # relative on B-spline-heavy models; the default value is kept for information)
    g0 = GProp_GProps()
    BRepGProp.VolumeProperties_s(s, g0)
    out["volume_occt_default"] = g0.Mass()
    g = GProp_GProps()
    # moments by GK where it is affordable (synthetic models); on large external files
    # GK with centre/inertia flags runs for minutes, so their centre and inertia come
    # from the default rule (recorded in "moments")
    BRepGProp.VolumePropertiesGK_s(s, g, eps, False, False, gk_moments, gk_moments)
    out["volume"] = g.Mass()
    if not gk_moments:
        g = g0
    out["moments"] = "gk" if gk_moments else "occt_default"
    c = g.CentreOfMass()
    out["center"] = [c.X(), c.Y(), c.Z()]
    mat = g.MatrixOfInertia()
    out["inertia"] = [[mat.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)]
    a = GProp_GProps()
    BRepGProp.SurfaceProperties_s(s, a, eps)
    out["area"] = a.Mass()
    b = Bnd_Box()
    BRepBndLib.AddOptimal_s(s, b, False, False)
    if not b.IsVoid():
        lo, hi = b.CornerMin(), b.CornerMax()
        out["bbox"] = [lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()]
    return out


def read_step(path):
    r = STEPControl_Reader()
    if r.ReadFile(path) != IFSelect_RetDone:
        raise RuntimeError("read failed")
    r.TransferRoots()
    return r.OneShape()


def main():
    os.makedirs(SYN, exist_ok=True)
    Interface_Static.SetCVal_s("write.step.schema", "AP214")
    meta = {}
    for name, (shape, why) in synthetic().items():
        w = STEPControl_Writer()
        w.Transfer(shape, STEPControl_AsIs)
        w.Write(os.path.join(SYN, name + ".step"))
        meta[name] = why
    ref = {}
    for folder, kind in [(SYN, "synthetic"), (EXT, "external")]:
        for f in sorted(os.listdir(folder)):
            path = os.path.join(folder, f)
            t = time.time()
            try:
                s = read_step(path)
                # adaptive integration to 1e-10 is very slow on the largest files
                eps = 1e-10 if os.path.getsize(path) < 3_000_000 else 1e-6
                p = props(s, eps, kind == "synthetic")
                p["integration_eps"] = eps
                p["status"] = "ok"
            except Exception as e:  # noqa
                p = {"status": f"occt error: {e}"}
            p["occt_seconds"] = round(time.time() - t, 3)
            p["kind"] = kind
            p["bytes"] = os.path.getsize(path)
            if kind == "synthetic":
                p["why"] = meta[f.rsplit(".", 1)[0]]
            else:
                head = open(path, "rb").read(4000).decode("latin-1")
                i = head.find("FILE_NAME")
                p["origin"] = " ".join(head[i:i + 400].split())[:300] if i >= 0 else ""
            ref[os.path.relpath(path, os.path.join(ROOT, "tests/models"))] = p
            print(f"{kind:9s} {f:45s} {p.get('status')} solids={p.get('solids')} faces={p.get('faces')} valid={p.get('valid')} vol={p.get('volume', 0):.6g} ({p['occt_seconds']}s)", flush=True)
    json.dump(ref, open(os.path.join(ROOT, "tests/models/reference.json"), "w"), indent=1)
    print(f"{len(ref)} models written to tests/models/reference.json")


if __name__ == "__main__":
    main()
