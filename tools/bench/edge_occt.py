#!/usr/bin/env python3
"""One blend at a time on realistic parts: every part of DEFS (tools/cad_gen.py --plain) is
built in OCCT, written as STEP to DIR, and up to N of its edges (chosen by a fixed random
order) are filleted and chamfered one by one, then the part is shelled open at its largest
planar faces. Each try runs in a process of its own (OCCT can crash). Results to
DIR/occt.json: per part the edges (middle point, length), and per try valid, volume, or the
error. tools/bench/edge_nano.mjs does the same tries on the same files.
Usage: edge_occt.py DEFS.json DIR [N] [radius]
"""
import json, os, random, sys
import multiprocessing as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import occt_parts as op
from concurrent.futures import ThreadPoolExecutor
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.GeomAbs import GeomAbs_Plane
from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs, STEPControl_Reader
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopoDS import TopoDS
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet, BRepFilletAPI_MakeChamfer
from OCP.OCP.collections import List_TopoDS_Shape as ShapeList
from OCP.BRepOffsetAPI import BRepOffsetAPI_MakeThickSolid
from OCP.BRepOffset import BRepOffset_Skin
from OCP.GeomAbs import GeomAbs_Arc


def edges(s):
    out = []
    for e in op.subshapes(s, TopAbs_EDGE):
        e = TopoDS.Edge(e)
        if BRep_Tool.Degenerated_s(e):
            continue
        c = BRepAdaptor_Curve(e)
        l = GCPnts_AbscissaPoint.Length_s(c)
        u = GCPnts_AbscissaPoint(c, l / 2, c.FirstParameter()).Parameter()
        p = c.Value(u)
        out.append((e, [p.X(), p.Y(), p.Z()], l))
    return out


def attempt(s, kind, x, r):
    try:
        if kind == "hollow":
            l = ShapeList()
            l.Append(x)
            m = BRepOffsetAPI_MakeThickSolid()
            m.MakeThickSolidByJoin(s, l, -r, 1e-7, BRepOffset_Skin, False, False, GeomAbs_Arc)
        else:
            m = (BRepFilletAPI_MakeFillet if kind == "fillet" else BRepFilletAPI_MakeChamfer)(s)
            m.Add(r, x)
            m.Build()
        q = m.Shape()
        v = op.props(q)[0]
        n = len(op.subshapes(q, TopAbs_SOLID))
        return {"valid": bool(BRepCheck_Analyzer(q).IsValid()) and n == 1 and v > 0 and abs(v - op.props(s)[0]) > 1e-9 * v, "volume": v}
    except Exception as e:
        return {"error": str(e).split("\n")[0][:80]}


def child(c, a):
    os.dup2(os.open(os.devnull, os.O_WRONLY), 2)
    c.send(attempt(*a))


def alone(a):
    p, q = mp.Pipe(False)
    pr = mp.Process(target=child, args=(q, a))
    pr.start()
    q.close()
    try:
        r = p.recv() if p.poll(30) else {"error": "timeout"}
    except EOFError:
        r = {"error": "crash"}
    if pr.is_alive():
        pr.kill()
    pr.join()
    return r


def main():
    defs, d = json.load(open(sys.argv[1])), sys.argv[2]
    n, r = int(sys.argv[3]) if len(sys.argv) > 3 else 10, float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    os.makedirs(d, exist_ok=True)
    out = {}
    for x in defs:
        try:
            s = None
            for st in x["steps"]:
                s = op.step(s, st)
            sol = op.subshapes(s, TopAbs_SOLID)
            if len(sol) != 1 or not BRepCheck_Analyzer(sol[0]).IsValid():
                continue
        except Exception:
            continue
        f = os.path.join(d, x["name"] + ".step")
        w = STEPControl_Writer()
        w.Transfer(sol[0], STEPControl_AsIs)
        w.Write(f)
        rd = STEPControl_Reader()
        rd.ReadFile(f)
        rd.TransferRoots()
        s = op.subshapes(rd.OneShape(), TopAbs_SOLID)[0]
        es = [e for e in edges(s) if len({hash(TopoDS.Face(g).TShape()) for g in op.subshapes(s, TopAbs_FACE) if any(k.IsSame(e[0]) for k in op.subshapes(g, TopAbs_EDGE))}) == 2]
        random.Random(x["name"]).shuffle(es)
        fs = []
        for g in op.subshapes(s, TopAbs_FACE):
            g = TopoDS.Face(g)
            if BRepAdaptor_Surface(g).GetType() == GeomAbs_Plane:
                from OCP.BRepGProp import BRepGProp
                from OCP.GProp import GProp_GProps
                q = GProp_GProps()
                BRepGProp.SurfaceProperties_s(g, q)
                c = q.CentreOfMass()
                fs.append((g, [c.X(), c.Y(), c.Z()], q.Mass()))
        fs.sort(key=lambda q: -q[2])
        tries = [(k, e) for e in es[:n] for k in ("fillet", "chamfer")] + [("hollow", g) for g in fs[:2]]
        with ThreadPoolExecutor(2) as pool:
            res = list(pool.map(lambda t: alone((s, t[0], t[1][0], r)), tries))
        out[x["name"]] = {"volume": op.props(s)[0], "tries": [dict(kind=k, at=e[1], size=e[2], r=r, **q) for (k, e), q in zip(tries, res)]}
        json.dump(out, open(os.path.join(d, "occt.json"), "w"))
    t = [q for x in out.values() for q in x["tries"]]
    print(len(out), "parts,", len(t), "tries, valid", sum(1 for q in t if q.get("valid")))


if __name__ == "__main__":
    main()
