"""Reference areas from OCCT for tests/m10_sketch.rs: planar offsets
(BRepOffsetAPI_MakeOffset) and corner fillets/chamfers (BRepFilletAPI_MakeFillet2d)."""
import math
from OCP.gp import gp_Pnt, gp_Ax2, gp_Dir, gp_Circ
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeOffset
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet2d
from OCP.GeomAbs import GeomAbs_Arc, GeomAbs_Intersection
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_WIRE, TopAbs_VERTEX, TopAbs_FACE
from OCP.TopoDS import TopoDS

def poly(pts, closed=True):
    m = BRepBuilderAPI_MakePolygon()
    for p in pts: m.Add(gp_Pnt(p[0], p[1], 0))
    if closed: m.Close()
    return m.Wire()

def area_of(shape):
    g = GProp_GProps(); BRepGProp.SurfaceProperties_s(shape, g, 1e-12, False); return g.Mass()

def wires(s):
    e = TopExp_Explorer(s, TopAbs_WIRE); out = []
    while e.More(): out.append(TopoDS.Wire(e.Current())); e.Next()
    return out

def offset_area(face_or_wire, d, join=GeomAbs_Arc, open_=False):
    m = BRepOffsetAPI_MakeOffset(); m.Init(join, open_)
    if face_or_wire.ShapeType().name == 'TopAbs_FACE':
        m.Init(TopoDS.Face(face_or_wire), join, open_)
    else:
        m.AddWire(face_or_wire)
    m.Perform(d); s = m.Shape()
    # faces from the offset wires (outer first by area, the rest holes)
    ws = sorted(wires(s), key=lambda w: -abs(area_of(BRepBuilderAPI_MakeFace(w, True).Face())))
    total = 0.0
    for w in ws: total += area_of(BRepBuilderAPI_MakeFace(w, True).Face())
    return s, ws

dumb = [(0, 0), (10, 0), (10, 4), (20, 4), (20, 0), (30, 0), (30, 10), (20, 10), (20, 6), (10, 6), (10, 10), (0, 10)]
f = BRepBuilderAPI_MakeFace(poly(dumb)).Face()
s, ws = offset_area(f, -0.5)
print('dumbbell -0.5 wires', len(ws), 'areas', [area_of(BRepBuilderAPI_MakeFace(w, True).Face()) for w in ws])
s, ws = offset_area(f, -1.5)
print('dumbbell -1.5 wires', len(ws), 'areas', [area_of(BRepBuilderAPI_MakeFace(w, True).Face()) for w in ws])
L = poly([(0, 0), (10, 0), (10, 10)], closed=False)
s, ws = offset_area(L, 1.0, open_=False)
print('open L +1 wires', len(ws), 'areas', [area_of(BRepBuilderAPI_MakeFace(w, True).Face()) for w in ws])
# D shape fillets
a, b = gp_Pnt(0, -5, 0), gp_Pnt(0, 5, 0)
ln = BRepBuilderAPI_MakeEdge(a, b).Edge()
circ = gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(0, 1, 0)), 5.0)
ar = BRepBuilderAPI_MakeEdge(circ, 0.0, math.pi).Edge()
dw = BRepBuilderAPI_MakeWire(ln, ar).Wire()
df = BRepBuilderAPI_MakeFace(dw).Face()
m = BRepFilletAPI_MakeFillet2d(df)
e = TopExp_Explorer(df, TopAbs_VERTEX); seen = []
while e.More():
    v = TopoDS.Vertex(e.Current()); e.Next()
    if any(v.IsSame(x) for x in seen): continue
    seen.append(v); m.AddFillet(v, 1.0)
m.Build(); print('D fillet 1 area', repr(area_of(m.Shape())), 'D area', repr(area_of(df)))
# ellipse 6 x 3, offsets +-1 (both kernels fit the offset curve)
from OCP.gp import gp_Elips
el = BRepBuilderAPI_MakeEdge(gp_Elips(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0)), 6.0, 3.0)).Edge()
ef = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(el).Wire()).Face()
for d in (1.0, -1.0):
    s, ws = offset_area(ef, d)
    print('ellipse', d, 'areas', [repr(area_of(BRepBuilderAPI_MakeFace(w, True).Face())) for w in ws])
# plate 20 x 10 with a half-circle notch of radius 3 in its top edge (a concave arc)
pts = [gp_Pnt(0, 0, 0), gp_Pnt(20, 0, 0), gp_Pnt(20, 10, 0), gp_Pnt(13, 10, 0), gp_Pnt(7, 10, 0), gp_Pnt(0, 10, 0)]
es = [BRepBuilderAPI_MakeEdge(pts[0], pts[1]).Edge(), BRepBuilderAPI_MakeEdge(pts[1], pts[2]).Edge(), BRepBuilderAPI_MakeEdge(pts[2], pts[3]).Edge()]
from OCP.GC import GC_MakeArcOfCircle
es.append(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(pts[3], gp_Pnt(10, 7, 0), pts[4]).Value()).Edge())
es += [BRepBuilderAPI_MakeEdge(pts[4], pts[5]).Edge(), BRepBuilderAPI_MakeEdge(pts[5], pts[0]).Edge()]
mw = BRepBuilderAPI_MakeWire()
for e in es: mw.Add(e)
nf = BRepBuilderAPI_MakeFace(mw.Wire()).Face()
print('notch area', repr(area_of(nf)))
for d, j, nm in ((1.0, GeomAbs_Intersection, 'sharp'), (-1.0, GeomAbs_Arc, 'arc'), (1.0, GeomAbs_Arc, 'arc')):
    s, ws = offset_area(nf, d, j)
    print('notch', d, nm, 'areas', [repr(area_of(BRepBuilderAPI_MakeFace(w, True).Face())) for w in ws])
