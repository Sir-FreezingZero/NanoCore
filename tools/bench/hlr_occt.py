import sys, os, json, time
from OCP.STEPControl import STEPControl_Reader
from OCP.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape
from OCP.HLRAlgo import HLRAlgo_Projector
from OCP.gp import gp_Ax2, gp_Pnt, gp_Dir
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE
from OCP.TopoDS import TopoDS
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.GCPnts import GCPnts_AbscissaPoint, GCPnts_QuasiUniformDeflection
VIEWS = {'front': ([0, 1, 0], [0, 0, 1]), 'top': ([0, 0, -1], [0, 1, 0]), 'iso': ([-1, 1, -0.8], [0, 0, 1])}
def unit(v):
    l = sum(x * x for x in v) ** 0.5; return [x / l for x in v]
def cross(a, b): return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
def length(c):
    if c is None or c.IsNull(): return 0.0
    e = TopExp_Explorer(c, TopAbs_EDGE); L = 0.0
    while e.More():
        try: L += GCPnts_AbscissaPoint.Length_s(BRepAdaptor_Curve(TopoDS.Edge(e.Current())))
        except Exception: pass
        e.Next()
    return L
def polys(c):
    res = []
    if c is None or c.IsNull(): return res
    e = TopExp_Explorer(c, TopAbs_EDGE)
    while e.More():
        try:
            a = BRepAdaptor_Curve(TopoDS.Edge(e.Current())); q = GCPnts_QuasiUniformDeflection(a, 0.01)
            res.append([[a.Value(q.Parameter(i)).X(), a.Value(q.Parameter(i)).Y()] for i in range(1, q.NbPoints() + 1)])
        except Exception: pass
        e.Next()
    return res
POLY = os.environ.get('POLY')
out = {}
for f in sys.argv[2:]:
    name = os.path.basename(f)[:-5]
    r = STEPControl_Reader(); r.ReadFile(f); r.TransferRoots(); s = r.OneShape()
    res = {}
    for vn, (d, up) in VIEWS.items():
        d = unit(d); x = unit(cross(up, [-c for c in d]))
        t = time.perf_counter()
        a = HLRBRep_Algo(); a.Add(s)
        a.Projector(HLRAlgo_Projector(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(*[-c for c in d]), gp_Dir(*x))))
        a.Update(); a.Hide()
        h = HLRBRep_HLRToShape(a)
        ms = (time.perf_counter() - t) * 1e3
        L = lambda fn: length(fn())
        if POLY:
            res[vn] = {'vis': sum((polys(fn()) for fn in [h.VCompound, h.Rg1LineVCompound, h.RgNLineVCompound, h.OutLineVCompound]), []),
                       'hid': sum((polys(fn()) for fn in [h.HCompound, h.Rg1LineHCompound, h.RgNLineHCompound, h.OutLineHCompound]), [])}
            continue
        res[vn] = {'ms': ms, 'sharp': [L(h.VCompound), L(h.HCompound)], 'smooth': [L(h.Rg1LineVCompound) + L(h.RgNLineVCompound), L(h.Rg1LineHCompound) + L(h.RgNLineHCompound)],
                   'silhouette': [L(h.OutLineVCompound), L(h.OutLineHCompound)]}
    out[name] = res
json.dump(out, open(sys.argv[1], 'w'))
print(len(out))
