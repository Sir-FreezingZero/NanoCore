#!/usr/bin/env python3
"""Differential check of random parts (tools/fuzz_gen.py) against OCCT. Builds every
part in OCCT with the step builder of tools/occt_parts.py (each in a process of its
own, 60 s) and sorts the kernel's results (DIR/values.json from tools/fuzz_run.mjs):

  ok        both valid, same solid count, volume and area within 1e-6 relative (2e-5
            where OCCT's result has a fillet's B-spline faces: its approximation)
  empty     both empty (a common or cut that leaves nothing)
  occt-bad  OCCT fails, times out or gives an invalid shape (BRepCheck): no reference (not
            counted); also a disagreement where OCCT's shell has an edge with an odd
            number of face uses (BRepCheck lets those through);
            also a volume disagreement where an independent Monte Carlo estimate (point
            membership against the primitives, no Booleans) sides with the kernel
  gap       the kernel refuses with Unsupported (an operation outside its scope)
  FAIL      anything else: kernel error, invalid result, other solid count, other volume
Usage: tools/occt_fuzz.py DEFS.json DIR [name ...]
"""
import json, os, sys, multiprocessing as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def closed(p):
    """Every edge of the shape is used an even number of times by the faces' wires (2, or
    4 at a pinch; a seam counts twice in its face): BRepCheck passes some Boolean results
    with free or odd edges."""
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
    from OCP.TopExp import TopExp, TopExp_Explorer
    from OCP.OCP.collections import IndexedMap_TopoDS_Shape_TopTools_ShapeMapHasher as TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS
    from OCP.BRep import BRep_Tool
    em = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(p, TopAbs_EDGE, em)
    uses = [0] * (em.Extent() + 1)
    fx = TopExp_Explorer(p, TopAbs_FACE)
    while fx.More():
        ex = TopExp_Explorer(fx.Current(), TopAbs_EDGE)
        while ex.More():
            uses[em.FindIndex(ex.Current())] += 1
            ex.Next()
        fx.Next()
    for i in range(1, em.Extent() + 1):
        if not BRep_Tool.Degenerated_s(TopoDS.Edge(em.FindKey(i))) and uses[i] % 2:
            return False
    return True


def occt_case(steps):
    import occt_parts as op
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE
    try:
        p = None
        for i, s in enumerate(steps):
            # a hollow that leaves the volume as it was, with faces selected, did nothing
            # (OCCT gives back its input when MakeThickSolid fails quietly)
            hollow = p is not None and s[0] == "hollow" and len(op.select(p, TopAbs_FACE, s[1])) > 0
            before = op.props(p)[0] if hollow else None
            p = op.step(p, s)
            if hollow and abs(op.props(p)[0] - before) <= 1e-9 * abs(before):
                return {"error": f"OCCT step {i} (hollow) left the solid unchanged"}
            # an invalid intermediate result poisons every later step: no reference
            if i < len(steps) - 1 and len(op.subshapes(p, TopAbs_SOLID)) and not BRepCheck_Analyzer(p).IsValid():
                return {"error": f"OCCT step {i} ({s[0]}) invalid"}
        n = len(op.subshapes(p, TopAbs_SOLID))
        if n == 0:
            return {"empty": True}
        v, a = op.props(p)
        # OCCT's fillets along free-form edges are B-spline approximations of the
        # rolling-ball surface (about 1e-3 off: tools/NOTES "free-form fillets")
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.GeomAbs import GeomAbs_BSplineSurface
        from OCP.TopoDS import TopoDS
        approx = any(s_[0] == "fillet" for s_ in steps) and any(BRepAdaptor_Surface(TopoDS.Face(f)).GetType() == GeomAbs_BSplineSurface for f in op.subshapes(p, TopAbs_FACE))
        return {"valid": bool(BRepCheck_Analyzer(p).IsValid()), "closed": closed(p), "solids": n, "volume": v, "area": a, "faces": op.counts(p)[0], "approx": approx}
    except Exception as e:
        return {"error": str(e)}


def csg_volume(steps, n=40000):
    """Independent volume estimate of a pure CSG part (base/fuse/cut/common of
    primitives): Monte Carlo point membership against the primitives themselves, each
    point classified by OCCT's solid classifier (no Boolean operation involved).
    Returns (estimate, standard error) or None for other steps."""
    import random
    import occt_parts as op
    from OCP.BRepClass3d import BRepClass3d_SolidClassifier
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_IN
    prog, box = [], Bnd_Box()
    for s in steps:
        if s[0] not in ("base", "fuse", "cut", "common"):
            return None
        ts = op.tool(s[1])
        if s[0] == "common" and len(ts) > 1:
            return None
        prog.append((s[0], [BRepClass3d_SolidClassifier(t) for t in ts]))
        if s[0] in ("base", "fuse"):
            for t in ts:
                BRepBndLib.Add_s(t, box)
    lo, hi = box.CornerMin(), box.CornerMax()
    x0, y0, z0, x1, y1, z1 = lo.X(), lo.Y(), lo.Z(), hi.X(), hi.Y(), hi.Z()
    vb = (x1 - x0) * (y1 - y0) * (z1 - z0)
    rnd = random.Random(12345)
    hits = 0

    def inside(cs, p):
        for c in cs:
            c.Perform(p, 1e-9)
            if c.State() == TopAbs_IN:
                return True
        return False
    for _ in range(n):
        p = gp_Pnt(x0 + (x1 - x0) * rnd.random(), y0 + (y1 - y0) * rnd.random(), z0 + (z1 - z0) * rnd.random())
        m = False
        for k, cs in prog:
            if k == "base":
                m = inside(cs, p)
            elif k == "fuse":
                m = m or inside(cs, p)
            elif k == "cut":
                m = m and not inside(cs, p)
            else:
                m = m and inside(cs, p)
        hits += m
    f = hits / n
    return vb * f, vb * (f * (1 - f) / n) ** 0.5 + vb / n


def referee(steps, kvol, ovol):
    """When the kernel and OCCT disagree on volume: True if the Monte Carlo estimate
    sides with the kernel (OCCT's result is then the wrong one)."""
    for n in (40000, 400000):
        r = csg_volume(steps, n)
        if r is None:
            return None, None
        est, se = r
        band = 4.0 * se
        kin, oin = abs(kvol - est) <= band, abs(ovol - est) <= band
        if kin != oin:
            break
    # (undecided at the first size - both inside or both outside the band - once more
    # with ten times the points)
    return kin and not oin, est


def _child(q, fn, args):
    os.dup2(os.open(os.devnull, os.O_WRONLY), 2)
    q.send(fn(*args))
    q.close()


def alone(fn, args, limit):
    """fn(*args) in a process of its own (OCCT can crash or hang inside C++)."""
    a, b = mp.Pipe(False)
    pr = mp.Process(target=_child, args=(b, fn, args))
    pr.start()
    b.close()
    try:
        r = a.recv() if a.poll(limit) else {"error": "timeout"}
    except EOFError:
        r = {"error": "OCCT crashed"}
    if pr.is_alive():
        pr.kill()
    pr.join()
    return r


def main():
    defs = json.load(open(sys.argv[1]))
    d = sys.argv[2]
    only = sys.argv[3:]
    vals = json.load(open(os.path.join(d, "values.json")))
    cases = [x for x in defs if (not only or x["name"] in only) and x["name"] in vals]
    tally = {"ok": 0, "empty": 0, "occt-bad": 0, "gap": 0, "FAIL": 0}
    fails, classes = [], {}
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as pool:
        jobs = [(c, pool.submit(alone, occt_case, (c["steps"],), 60)) for c in cases]
        for c, j in jobs:
            n, kv = c["name"], vals[c["name"]]
            o = j.result()
            if "error" not in kv and not kv["valid"]:
                # an invalid result is the kernel's fault whatever OCCT does
                cls, why = "FAIL", f"kernel result invalid: {kv['first']}"
            elif "error" in o or (not o.get("empty") and (not o["valid"] or o["volume"] <= 0)):
                cls, why = "occt-bad", o.get("error", "OCCT result invalid")
            elif o.get("empty"):
                kempty = "error" in kv or kv.get("volume", 0) < 1e-9
                cls, why = ("empty", "") if kempty else ("FAIL", f"OCCT empty, kernel volume {kv.get('volume')}")
            elif "error" in kv:
                cls = "gap" if kv["error"].startswith("Unsupported") else "FAIL"
                why = f"kernel step {kv['step']}: {kv['error']}"
            elif not kv["valid"]:
                cls, why = "FAIL", f"kernel result invalid: {kv['first']}"
            elif kv["solids"] != o["solids"]:
                cls, why = "FAIL", f"solids {kv['solids']} vs OCCT {o['solids']}"
            else:
                dv, da = abs(kv["volume"] - o["volume"]) / o["volume"], abs(kv["area"] - o["area"]) / o["area"]
                cls, why = ("ok", "") if dv < 1e-6 and da < 1e-6 else ("FAIL", f"volume {kv['volume']:.6f} vs {o['volume']:.6f} ({dv:.1e}), area rel {da:.1e}")
                # within OCCT's own approximation of a free-form fillet
                if cls == "FAIL" and o.get("approx") and dv < 2e-5 and da < 2e-5:
                    cls, why = "ok", f"(OCCT fillet approximated: {dv:.1e})"
            # a disagreement where OCCT's own result has an edge with an odd number of face
            # uses (a hole in its shell, which BRepCheck lets through): no reference
            if cls == "FAIL" and "error" not in kv and kv.get("valid") and not o.get("empty") and "error" not in o and not o.get("closed", True):
                cls, why = "occt-bad", f"{why}; OCCT's shell has an odd edge"
            # a volume disagreement with a valid kernel result: an independent estimate
            # decides whose volume is wrong
            if cls == "FAIL" and "error" not in kv and kv.get("valid") and (o.get("empty") or ("volume" in o and "OCCT" not in why and why.startswith("volume")) or ("volume" in o and why.startswith("solids") and abs(kv["volume"] - o["volume"]) > 1e-6 * abs(o["volume"]))):
                r = alone(referee, (c["steps"], kv["volume"], 0.0 if o.get("empty") else o["volume"]), 600)
                side, est = (None, None) if isinstance(r, dict) else r
                if side:
                    cls, why = "occt-bad", f"{why}; Monte Carlo {est:.2f} sides with the kernel"
                elif est is not None:
                    why = f"{why}; Monte Carlo {est:.2f}"
            tally[cls] += 1
            classes[n] = [cls, why, kv.get("error"), "error" in o or not o.get("valid", True)]
            if cls in ("FAIL", "gap"):
                fails.append((n, cls, why))
            if cls in ("FAIL", "gap") or "Monte Carlo" in why:
                print(f"{cls:5} {n:12} {c['kind']:5} {why}", flush=True)
    print(" ".join(f"{k} {v}" for k, v in tally.items()))
    # (all classes: with the kernel's own error, and whether OCCT gave nothing usable)
    json.dump(classes, open(os.path.join(d, "classes.json"), "w"), indent=0)
    json.dump(fails, open(os.path.join(d, "fails.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
