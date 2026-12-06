#!/usr/bin/env python3
"""Milestone 7: minimum distances and ray hits of the same shapes computed by OCCT
(BRepExtrema_DistShapeShape, IntCurvesFace_ShapeIntersector), compared with the kernel's
values written by tests/m7_query.rs (target/m7_values.json)."""
import json, math, os
from OCP.gp import gp_Pnt, gp_Ax2, gp_Dir, gp_Lin
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeTorus, BRepPrimAPI_MakeCone
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeVertex
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
vals = json.load(open(os.path.join(ROOT, "target/m7_values.json")))
ax = lambda o, z=(0, 0, 1), x=(1, 0, 0): gp_Ax2(gp_Pnt(*o), gp_Dir(*z), gp_Dir(*x))
box = lambda o, a, b, c: BRepPrimAPI_MakeBox(gp_Pnt(*o), a, b, c).Shape()
sph = lambda o, r: BRepPrimAPI_MakeSphere(gp_Pnt(*o), r).Shape()
b1 = box((0, 0, 0), 10, 10, 10)
cases = {
    "box_box_faces": (b1, box((15, 2, 3), 10, 10, 10)),
    "box_box_corners": (b1, box((13, 14, 15), 5, 5, 5)),
    "box_box_edges": (b1, box((15, 15, -3), 5, 5, 20)),
    "sphere_sphere": (sph((0, 0, 0), 4), sph((7, 8, 9), 3)),
    "box_sphere": (b1, sph((20, 5, 5), 3)),
    "skew_cylinders": (BRepPrimAPI_MakeCylinder(ax((0, 0, -10)), 2, 20).Shape(), BRepPrimAPI_MakeCylinder(ax((-10, 8, 0), (1, 0, 0), (0, 1, 0)), 2, 20).Shape()),
    "torus_sphere_on_axis": (BRepPrimAPI_MakeTorus(ax((0, 0, 0)), 10, 2).Shape(), sph((0, 0, 6), 1)),
    "cone_sphere": (BRepPrimAPI_MakeCone(ax((0, 0, 0)), 5, 0, 10).Shape(), sph((10, 0, 5), 1)),
    "box_box_overlap": (b1, box((5, 5, 5), 10, 10, 10)),
    "box_inside_box": (b1, box((4, 4, 4), 2, 2, 2)),
    "line_sphere": (BRepBuilderAPI_MakeEdge(gp_Pnt(-5, -5, 7), gp_Pnt(5, 5, 7)).Edge(), sph((0, 0, 0), 4)),
    "closest_torus": (BRepPrimAPI_MakeTorus(ax((0, 0, 0)), 10, 2).Shape(), BRepBuilderAPI_MakeVertex(gp_Pnt(0, 0, 5)).Vertex()),
}
worst = 0
print(f"{'case':24} {'kernel':>18} {'OCCT':>18} {'diff':>9}")
for name, (a, b) in cases.items():
    d = BRepExtrema_DistShapeShape(a, b)
    o = d.Value()
    k = vals[name]
    worst = max(worst, abs(k - o))
    print(f"{name:24} {k:18.12f} {o:18.12f} {abs(k - o):9.1e}")
print(f"worst absolute distance difference {worst:.1e}")
# rays
plate = BRepAlgoAPI_Cut(box((-10, -10, 0), 20, 20, 4), BRepPrimAPI_MakeCylinder(ax((0, 0, -1)), 3, 6).Shape()).Shape()
rays = [("sphere chord", sph((0, 0, 0), 5), (-10, 1, 2), (1, 0, 0), 100), ("box", b1, (-5, 3, 4), (1, 0, 0), 100),
        ("torus", BRepPrimAPI_MakeTorus(ax((0, 0, 0)), 10, 2).Shape(), (-20, 0, 0), (1, 0, 0), 100),
        ("down the hole", plate, (1, 1, 10), (0, 0, -1), 100), ("beside the hole", plate, (5, 1, 10), (0, 0, -1), 100),
        ("across the hole", plate, (-10, 0.5, 2), (1, 0, 0), 100)]
for name, s, o, dr, tmax in rays:
    it = IntCurvesFace_ShapeIntersector()
    it.Load(s, 1e-7)
    it.Perform(gp_Lin(gp_Pnt(*o), gp_Dir(*dr)), 0, tmax)
    ts = sorted(round(it.WParameter(i), 9) for i in range(1, it.NbPnt() + 1))
    print(f"OCCT ray {name:18} hits {ts}")
# STL files written by tests/m7_io.rs read by OCCT's STL reader
from OCP.RWStl import RWStl
from OCP.Message import Message_ProgressRange
D = os.path.join(ROOT, "target/stl_out")
sv = json.load(open(os.path.join(D, "values.json")))
for name, (n, vol) in sv.items():
    for f in (f"{name}.stl", f"{name}_ascii.stl"):
        tri = RWStl.ReadFile_s(os.path.join(D, f), Message_ProgressRange())
        v = 0.0
        for i in range(1, tri.NbTriangles() + 1):
            a, b, c = tri.Triangle(i).Get()
            p = [tri.Node(k) for k in (a, b, c)]
            v += (p[0].X() * (p[1].Y() * p[2].Z() - p[1].Z() * p[2].Y()) - p[0].Y() * (p[1].X() * p[2].Z() - p[1].Z() * p[2].X()) + p[0].Z() * (p[1].X() * p[2].Y() - p[1].Y() * p[2].X())) / 6
        ok = tri.NbTriangles() == n and abs(v - vol) <= 1e-6 * abs(vol)
        print(f"{'PASS' if ok else 'FAIL'} OCCT reads {f:26} {tri.NbTriangles()} triangles (kernel {n}), volume {v:.6f} (kernel {vol:.6f})")
