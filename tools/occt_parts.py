#!/usr/bin/env python3
"""Multi-feature and stacked-feature test parts (tests/parts/parts.json) built again in
OCCT, step by step from the same file, and compared with the kernel's results
(target/parts/values.json, written by tests/js/parts.test.mjs). Also reads the kernel's
STEP export of every part (target/parts/<name>.step) with OCCT's reader and checks it.

Per part: OCCT's own result valid; kernel volume and area against OCCT's (relative
difference); face / edge / vertex counts side by side; the kernel's STEP file valid in
OCCT with the kernel's volume. PASS needs volume and area within 1e-7 relative (exact
geometry everywhere except the traced intersection curves of cross holes, which both
kernels fit to their own tolerance) and a valid STEP file.
Usage: tools/occt_parts.py [name ...]
"""
import json, math, os, sys
from OCP.gp import gp_Pnt, gp_Ax1, gp_Ax2, gp_Dir, gp_Vec, gp_Trsf
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeCone, BRepPrimAPI_MakeSphere, BRepPrimAPI_MakeTorus, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections, BRepOffsetAPI_MakeOffsetShape
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace, BRepBuilderAPI_Transform
from OCP.BRepAlgoAPI import BRepAlgoAPI_Fuse, BRepAlgoAPI_Cut, BRepAlgoAPI_Common
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet, BRepFilletAPI_MakeChamfer
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCP.BRepOffset import BRepOffset_Skin
from OCP.GeomAbs import GeomAbs_Arc
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.BRepBndLib import BRepBndLib
from OCP.Bnd import Bnd_Box
from OCP.TopExp import TopExp
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as ShapeMap, List_TopoDS_Shape as ShapeList
from OCP.STEPControl import STEPControl_Reader
from OCP.IFSelect import IFSelect_RetDone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFS = json.load(open(os.path.join(ROOT, "tests/parts/parts.json")))
OUT = os.path.join(ROOT, "target/parts")


def perp(a):
    x = (-a[1], a[0], 0.0) if abs(a[2]) < 0.9 else (1.0, 0.0, 0.0)
    n = math.hypot(*x)
    return tuple(q / n for q in x)


def ax2(o, a=(0, 0, 1)):
    return gp_Ax2(gp_Pnt(*o), gp_Dir(*a), gp_Dir(*perp(a)))


def path(start, segs, closed):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire, BRepBuilderAPI_MakeVertex
    from OCP.GC import GC_MakeArcOfCircle
    v0 = BRepBuilderAPI_MakeVertex(gp_Pnt(*start)).Vertex()
    w, v, a = BRepBuilderAPI_MakeWire(), v0, start
    for i, g in enumerate(segs):
        b = g[-1]
        x = v0 if closed and i == len(segs) - 1 else BRepBuilderAPI_MakeVertex(gp_Pnt(*b)).Vertex()
        w.Add((BRepBuilderAPI_MakeEdge(v, x) if g[0] == "l" else BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(gp_Pnt(*a), gp_Pnt(*g[1]), gp_Pnt(*b)).Value(), v, x)).Edge())
        v, a = x, b
    return w.Wire()


def tool(t):
    if isinstance(t[0], list):
        return [s for x in t for s in tool(x)]
    k = t[0]
    if k == "box":
        return [BRepPrimAPI_MakeBox(ax2(t[4] if len(t) > 4 else (0, 0, 0)), t[1], t[2], t[3]).Shape()]
    if k == "cyl":
        return [BRepPrimAPI_MakeCylinder(ax2(t[3], t[4] if len(t) > 4 else (0, 0, 1)), t[1], t[2]).Shape()]
    if k == "cone":
        return [BRepPrimAPI_MakeCone(ax2(t[4], t[5] if len(t) > 5 else (0, 0, 1)), t[1], t[2], t[3]).Shape()]
    if k == "sphere":
        return [BRepPrimAPI_MakeSphere(ax2(t[2]), t[1]).Shape()]
    if k == "torus":
        return [BRepPrimAPI_MakeTorus(ax2(t[3], t[4] if len(t) > 4 else (0, 0, 1)), t[1], t[2]).Shape()]
    if k == "prism":
        p = BRepBuilderAPI_MakePolygon()
        for q in t[1]:
            p.Add(gp_Pnt(*q))
        p.Close()
        return [BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(p.Wire()).Face(), gp_Vec(*t[2])).Shape()]
    if k == "revolve":
        # ["revolve", polygon, axis origin, axis direction, angle]
        p = BRepBuilderAPI_MakePolygon()
        for q in t[1]:
            p.Add(gp_Pnt(*q))
        p.Close()
        return [BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(p.Wire()).Face(), gp_Ax1(gp_Pnt(*t[2]), gp_Dir(*t[3])), t[4]).Shape()]
    if k == "loft":
        # ["loft", [polygon, ...], ruled]
        m = BRepOffsetAPI_ThruSections(True, bool(t[2]) if len(t) > 2 else False)
        for sec in t[1]:
            p = BRepBuilderAPI_MakePolygon()
            for q in sec:
                p.Add(gp_Pnt(*q))
            p.Close()
            m.AddWire(p.Wire())
        m.Build()
        return [m.Shape()]
    if k == "extrude":
        return [BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(path(t[1], t[2], True)).Face(), gp_Vec(*t[3])).Shape()]
    if k == "turn":
        return [BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(path(t[1], t[2], True)).Face(), gp_Ax1(gp_Pnt(*t[3]), gp_Dir(*t[4])), t[5]).Shape()]
    if k == "sweep":
        from OCP.BRepOffsetAPI import BRepOffsetAPI_MakePipe
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
        from OCP.gp import gp_Circ
        e = BRepBuilderAPI_MakeEdge(gp_Circ(ax2(t[3], t[2]), t[1])).Edge()
        return [BRepOffsetAPI_MakePipe(path(t[3], t[4], False), BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(e).Wire()).Face()).Shape()]
    if k == "polar":
        base, out = tool(t[5]), []
        for i in range(t[1]):
            tr = gp_Trsf()
            tr.SetRotation(gp_Ax1(gp_Pnt(*t[3]), gp_Dir(*t[4])), i * t[2])
            out += [BRepBuilderAPI_Transform(s, tr, True).Shape() for s in base]
        return out
    if k == "grid":
        base, out = tool(t[3]), []
        for i in range(t[1][0]):
            for j in range(t[1][1]):
                tr = gp_Trsf()
                tr.SetTranslation(gp_Vec(i * t[2][0], j * t[2][1], 0))
                out += [BRepBuilderAPI_Transform(s, tr, True).Shape() for s in base]
        return out
    raise ValueError(k)


def bop(cls, a, tools):
    op = cls()
    args, tl = ShapeList(), ShapeList()
    args.Append(a)
    for t in tools:
        tl.Append(t)
    op.SetArguments(args)
    op.SetTools(tl)
    op.Build()
    if not op.IsDone():
        raise RuntimeError("Boolean failed")
    return op.Shape()


def subshapes(s, t):
    m = ShapeMap()
    TopExp.MapShapes_s(s, t, m)
    return [m.FindKey(i) for i in range(1, m.Extent() + 1)]


def select(s, t, sel):
    boxes = sel["in"] if isinstance(sel["in"][0], list) else [sel["in"]]
    e, out = 1e-6, []
    for x in subshapes(s, t):
        b = Bnd_Box()
        BRepBndLib.AddOptimal_s(x, b, False, False)
        lo, hi = b.CornerMin(), b.CornerMax()
        lo, hi = (lo.X(), lo.Y(), lo.Z()), (hi.X(), hi.Y(), hi.Z())
        ext = max(hi[i] - lo[i] for i in range(3))
        if ext < sel.get("minExtent", 0) - e or ext > sel.get("maxExtent", math.inf) + e:
            continue
        if any(all(lo[i] >= bx[i] - e and hi[i] <= bx[i + 3] + e for i in range(3)) for bx in boxes):
            out.append(x)
    return out


def step(p, s):
    k = s[0]
    if k == "base":
        ts = tool(s[1])
        return ts[0] if len(ts) == 1 else bop(BRepAlgoAPI_Fuse, ts[0], ts[1:])
    if k in ("fuse", "cut", "common"):
        return bop({"fuse": BRepAlgoAPI_Fuse, "cut": BRepAlgoAPI_Cut, "common": BRepAlgoAPI_Common}[k], p, tool(s[1]))
    if k in ("fillet", "chamfer", "hollow", "draft") and isinstance(s[1], dict) and s[1].get("optional") \
            and not select(p, TopAbs_FACE if k in ("hollow", "draft") else TopAbs_EDGE, s[1]):
        return p  # an optional step whose selection is empty: skipped
    if k == "fillet":
        m = BRepFilletAPI_MakeFillet(p)
        es = select(p, TopAbs_EDGE, s[1])
        for e in es:
            m.Add(s[2], TopoDS.Edge(e))
        m.Build()
        return m.Shape()
    if k == "chamfer":
        m = BRepFilletAPI_MakeChamfer(p)
        for e in select(p, TopAbs_EDGE, s[1]):
            m.Add(s[2], TopoDS.Edge(e))
        m.Build()
        return m.Shape()
    if k == "hollow":
        l = ShapeList()
        for f in select(p, TopAbs_FACE, s[1]):
            l.Append(f)
        m = BRepOffsetAPI_MakeThickSolid()
        m.MakeThickSolidByJoin(p, l, -s[2], 1e-7, BRepOffset_Skin, False, False, GeomAbs_Arc)
        return m.Shape()
    if k == "draft":
        from OCP.BRepOffsetAPI import BRepOffsetAPI_DraftAngle
        from OCP.gp import gp_Pln
        d = BRepOffsetAPI_DraftAngle(p)
        for f in select(p, TopAbs_FACE, s[1]):
            d.Add(TopoDS.Face(f), gp_Dir(*s[3]), s[2], gp_Pln(gp_Pnt(*s[4]), gp_Dir(*s[3])))
        d.Build()
        return d.Shape()
    if k == "offset":
        m = BRepOffsetAPI_MakeOffsetShape()
        m.PerformByJoin(p, s[1], 1e-7, BRepOffset_Skin, False, False, GeomAbs_Arc)
        return m.Shape()
    if k == "mirror":
        tr = gp_Trsf()
        tr.SetMirror(gp_Ax2(gp_Pnt(*s[1]), gp_Dir(*s[2])))
        return bop(BRepAlgoAPI_Fuse, p, [BRepBuilderAPI_Transform(p, tr, True).Shape()])
    raise ValueError(k)


def props(s):
    # OCCT's adaptive integration (eps 1e-12): its default Gauss rule is off by up to
    # 1e-6 on faces bounded by traced B-spline curves (a radial cross hole: exact value
    # by quadrature 15148.911980937, OCCT default 15148.932337, adaptive 15148.911981)
    g = GProp_GProps()
    BRepGProp.VolumeProperties_s(s, g, 1e-12, False)
    a = GProp_GProps()
    BRepGProp.SurfaceProperties_s(s, a, 1e-12, False)
    return g.Mass(), a.Mass()


def counts(s):
    return [len(subshapes(s, t)) for t in (TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX)]


def main():
    vals = json.load(open(os.path.join(OUT, "values.json")))
    only = sys.argv[1:]
    worst, fails = 0.0, 0
    print(f"{'part':17} {'kind':7} {'kernel volume':>15} {'OCCT volume':>15} {'dV rel':>8} {'dA rel':>8}  faces k/O  edges k/O  OCCT valid  STEP read by OCCT")
    for d in DEFS:
        n = d["name"]
        if only and n not in only:
            continue
        kv = vals.get(n, {})
        try:
            p = None
            for s in d["steps"]:
                p = step(p, s)
            ov, oa = props(p)
            oc = counts(p)
            ovalid = BRepCheck_Analyzer(p).IsValid() and len(subshapes(p, TopAbs_SOLID)) == 1
        except Exception as e:
            print(f"{n:17} OCCT could not build it: {e}")
            fails += 1
            continue
        if "volume" not in kv:
            print(f"{n:17} {d['kind']:7} kernel failed: {kv.get('error', 'no result')}; OCCT volume {ov:.6f}, valid {ovalid}")
            fails += 1
            continue
        dv, da = abs(kv["volume"] - ov) / ov, abs(kv["area"] - oa) / oa
        # the kernel's STEP export, read back by OCCT
        r = STEPControl_Reader()
        sv, svalid = float("nan"), False
        if r.ReadFile(os.path.join(OUT, n + ".step")) == IFSelect_RetDone:
            r.TransferRoots()
            sh = r.OneShape()
            sv = props(sh)[0]
            svalid = BRepCheck_Analyzer(sh).IsValid()
        sok = svalid and abs(sv - kv["volume"]) / kv["volume"] < 1e-6
        good = kv["valid"] and ovalid and dv < 1e-7 and da < 1e-7 and sok
        worst = max(worst, dv, da)
        fails += not good
        print(f"{n:17} {d['kind']:7} {kv['volume']:15.6f} {ov:15.6f} {dv:8.1e} {da:8.1e}  {kv['faces']:4}/{oc[0]:<4} {kv['edges']:4}/{oc[1]:<4} {str(ovalid):10}  "
              f"{'valid' if svalid else 'INVALID'}, volume {sv:.6f}  {'PASS' if good else 'FAIL'}")
    print(f"worst relative volume/area difference {worst:.1e}; {fails} failed")


if __name__ == "__main__":
    main()
