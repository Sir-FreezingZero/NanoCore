#!/usr/bin/env python3
"""Milestone 6: the same lofts and sweeps built in OCCT from the same inputs, compared with
the kernel's results (target/step_out_m6/values.json, written by tests/m6_sweep.rs).

OCCT: BRepOffsetAPI_ThruSections (ruled / smooth), BRepOffsetAPI_MakePipeShell (Frenet,
fixed trihedron). Reports volume, face count and validity side by side. OCCT's smooth
ThruSections and pipe shells are approximations (its own tolerances), so the comparison
is by relative volume difference; the kernel's own accuracy is checked against analytic
values in tests/m6_sweep.rs.
"""
import json, math, os, sys
from OCP.gp import gp_Pnt, gp_Ax2, gp_Dir, gp_Circ, gp_Vec
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections, BRepOffsetAPI_MakePipeShell
from OCP.GC import GC_MakeArcOfCircle
from OCP.Geom import Geom_BSplineCurve
from OCP.OCP.collections import Array1_gp_Pnt as TColgp_Array1OfPnt, Array1_double as TColStd_Array1OfReal, Array1_int as TColStd_Array1OfInteger
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "target/step_out_m6")
vals = json.load(open(os.path.join(D, "values.json")))


def circle(c, r, n=(0, 0, 1)):
    e = BRepBuilderAPI_MakeEdge(gp_Circ(gp_Ax2(gp_Pnt(*c), gp_Dir(*n)), r)).Edge()
    return BRepBuilderAPI_MakeWire(e).Wire()


def square(c, a):
    h = a / 2
    p = BRepBuilderAPI_MakePolygon()
    for x, y in ((-h, -h), (h, -h), (h, h), (-h, h)):
        p.Add(gp_Pnt(c[0] + x, c[1] + y, c[2]))
    p.Close()
    return p.Wire()


def loft(ws, ruled):
    t = BRepOffsetAPI_ThruSections(True, ruled)
    for w in ws:
        t.AddWire(w)
    t.Build()
    return t.Shape()


def pipe(spine, prof, mode):
    m = BRepOffsetAPI_MakePipeShell(spine)
    if mode == "frenet":
        m.SetMode(True)
    else:
        m.SetMode(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)))
    m.Add(prof)
    m.Build()
    m.MakeSolid()
    return m.Shape()


def wire_of(*edges):
    w = BRepBuilderAPI_MakeWire()
    for e in edges:
        w.Add(e)
    return w.Wire()


s2 = 1 / math.sqrt(2)
cases = {}
cases["loft_ruled_frustum"] = loft([circle((0, 0, 0), 2), circle((0, 0, 3), 1)], True)
cases["loft_square_circle"] = loft([square((0, 0, 0), 2), circle((0, 0, 2), 1)], True)
rz = lambda z: 1 + 0.5 * z - 0.1 * z * z
cases["loft_smooth_vase"] = loft([circle((0, 0, i), rz(i)) for i in range(4)], False)
e0 = BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(4, 0, 0)).Edge()
e1 = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(4, 0, 0), gp_Pnt(4 + 3 * s2, 3 - 3 * s2, 0), gp_Pnt(7, 3, 0)).Value()).Edge()
e2 = BRepBuilderAPI_MakeEdge(gp_Pnt(7, 3, 0), gp_Pnt(7, 8, 0)).Edge()
cases["sweep_pipe"] = pipe(wire_of(e0, e1, e2), circle((0, 0, 0), 0.5, (1, 0, 0)), "frenet")
hj = json.load(open(os.path.join(D, "helix_spine.json")))
kn, cp = hj["knots"], hj["poles"]
n = len(cp) // 3
deg = len(kn) - n - 1
poles = TColgp_Array1OfPnt(1, n)
for i in range(n):
    poles.SetValue(i + 1, gp_Pnt(*cp[3 * i:3 * i + 3]))
uniq = []
for k in kn:
    if uniq and abs(uniq[-1][0] - k) < 1e-15:
        uniq[-1][1] += 1
    else:
        uniq.append([k, 1])
ka = TColStd_Array1OfReal(1, len(uniq))
ma = TColStd_Array1OfInteger(1, len(uniq))
for i, (k, m) in enumerate(uniq):
    ka.SetValue(i + 1, k)
    ma.SetValue(i + 1, m)
hc = Geom_BSplineCurve(poles, ka, ma, deg)
he = BRepBuilderAPI_MakeEdge(hc).Edge()
p0, v0 = gp_Pnt(), gp_Vec()
hc.D1(hc.FirstParameter(), p0, v0)
cases["sweep_helix"] = pipe(wire_of(he), circle((p0.X(), p0.Y(), p0.Z()), 1, (v0.X(), v0.Y(), v0.Z())), "frenet")
arc = BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(0, 0, 0), gp_Pnt(5 - 5 * s2, 0, 5 * s2), gp_Pnt(5, 0, 5)).Value()).Edge()
cases["sweep_fixed_arc"] = pipe(wire_of(arc), circle((0, 0, 0), 1), "fixed")

# ---- offsets, hollow solids, draft, thicken (kernel values: kernel_values.json)
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakeThickSolid, BRepOffsetAPI_DraftAngle
from OCP.BRepOffset import BRepOffset_Skin
from OCP.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse
from OCP.OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.TopoDS import TopoDS
from OCP.gp import gp_Pln
from OCP.BRep import BRep_Tool
vals.update(json.load(open(os.path.join(D, "kernel_values.json"))))


def faces(shp):
    ex = TopExp_Explorer(shp, TopAbs_FACE)
    out = []
    while ex.More():
        out.append(TopoDS.Face(ex.Current()))
        ex.Next()
    return out


def centre(f):
    g = GProp_GProps()
    BRepGProp.SurfaceProperties_s(f, g)
    c = g.CentreOfMass()
    return (c.X(), c.Y(), c.Z())


def offset_shape(shp, d, join):
    m = BRepOffsetAPI_MakeOffsetShape()
    m.PerformByJoin(shp, d, 1e-7, BRepOffset_Skin, False, False, join)
    return m.Shape()


def thick(shp, rm, t):
    l = TopTools_ListOfShape()
    for f in rm:
        l.Append(f)
    m = BRepOffsetAPI_MakeThickSolid()
    m.MakeThickSolidByJoin(shp, l, t, 1e-7, BRepOffset_Skin, False, False, GeomAbs_Arc)
    return m.Shape()


box = BRepPrimAPI_MakeBox(10, 20, 30).Shape()
cases["offset_box_arc"] = offset_shape(box, 2, GeomAbs_Arc)
cases["offset_box_int"] = offset_shape(box, 2, GeomAbs_Intersection)
cyl = BRepPrimAPI_MakeCylinder(5, 10).Shape()
cases["offset_cyl_arc"] = offset_shape(cyl, 1, GeomAbs_Arc)
fm = BRepFilletAPI_MakeFillet(box)
ex = TopExp_Explorer(box, __import__("OCP.TopAbs", fromlist=["TopAbs_EDGE"]).TopAbs_EDGE)
while ex.More():
    fm.Add(2.0, TopoDS.Edge(ex.Current()))
    ex.Next()
cases["offset_fillet_box"] = offset_shape(fm.Shape(), 1.5, GeomAbs_Arc)
lb = BRepAlgoAPI_Fuse(BRepPrimAPI_MakeBox(20, 10, 10).Shape(), BRepPrimAPI_MakeBox(10, 10, 20).Shape()).Shape()
from OCP.ShapeUpgrade import ShapeUpgrade_UnifySameDomain
u = ShapeUpgrade_UnifySameDomain(lb)
u.Build()
cases["offset_lblock_in_arc"] = offset_shape(u.Shape(), -1, GeomAbs_Arc)
cube = BRepPrimAPI_MakeBox(10, 10, 10).Shape()
cases["hollow_box"] = thick(cube, [f for f in faces(cube) if abs(centre(f)[2] - 10) < 1e-9], -1)
cases["hollow_cup"] = thick(cyl, [f for f in faces(cyl) if abs(centre(f)[2] - 10) < 1e-9], -1)


def draft(shp, pick, ang):
    d = BRepOffsetAPI_DraftAngle(shp)
    for f in faces(shp):
        if pick(f):
            d.Add(f, gp_Dir(0, 0, 1), math.radians(ang), gp_Pln(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)))
    d.Build()
    return d.Shape()


vertical = lambda f: abs(BRepAdaptor_Surface(f).Plane().Axis().Direction().Z()) < 1e-9 if BRepAdaptor_Surface(f).GetType() == 0 else True
cases["draft_box"] = draft(cube, lambda f: abs(centre(f)[2] - 5) < 1e-9, 5)
cases["draft_cyl"] = draft(cyl, lambda f: abs(centre(f)[2] - 5) < 1e-9, 10)
from OCP.BRepOffset import BRepOffset_MakeOffset
side = [f for f in faces(cyl) if abs(centre(f)[2] - 5) < 1e-9][0]
mo = BRepOffset_MakeOffset()
mo.Initialize(side, 1.0, 1e-7, BRepOffset_Skin, False, False, GeomAbs_Arc, True)
mo.MakeOffsetShape()
cases["thicken_cyl_side"] = mo.Shape()

print(f"{'case':22} {'kernel vol':>16} {'OCCT vol':>16} {'rel diff':>9}  faces k/OCCT  OCCT valid")
worst = 0
for name, shp in cases.items():
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(shp, g, 1e-9)
    ov = g.Mass()
    ex = TopExp_Explorer(shp, TopAbs_FACE)
    nf = 0
    while ex.More():
        nf += 1
        ex.Next()
    kv, ka_, kf = vals[name]
    r = abs(kv - ov) / abs(ov)
    worst = max(worst, r)
    print(f"{name:22} {kv:16.9f} {ov:16.9f} {r:9.1e}  {kf:5d}/{nf:<5d}  {BRepCheck_Analyzer(shp).IsValid()}")
print(f"worst relative volume difference {worst:.1e}")
