"""Defeaturing over STEP files with OCCT (BRepAlgoAPI_Defeaturing), for comparison with
tools/bench/dfx_nano.mjs: the faces Nano tried (matched by centroid and area) removed one
at a time.
    python3 dfx_occt.py out.json DIR nano.json
"""
import json, sys, time
from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
from OCP.BRepCheck import BRepCheck_Analyzer

out_path, d, nano_path = sys.argv[1], sys.argv[2], sys.argv[3]
nano = json.load(open(nano_path))
out = {}


def vol(s):
    p = GProp_GProps()
    BRepGProp.VolumeProperties_s(s, p)
    return p.Mass()


for name, rec in nano.items():
    r = STEPControl_Reader()
    if r.ReadFile(f"{d}/{name}.step") != 1:
        continue
    r.TransferRoots()
    shp = r.OneShape()
    ex = TopExp_Explorer(shp, TopAbs_SOLID)
    if not ex.More():
        continue
    sol = TopoDS.Solid(ex.Current())
    faces = []
    fx = TopExp_Explorer(sol, TopAbs_FACE)
    while fx.More():
        f = TopoDS.Face(fx.Current())
        p = GProp_GProps()
        BRepGProp.SurfaceProperties_s(f, p)
        c = p.CentreOfMass()
        faces.append((f, (c.X(), c.Y(), c.Z()), p.Mass()))
        fx.Next()
    res = []
    for nf in rec["faces"]:
        size = max(1.0, nf["a"] ** 0.5)
        m = [f for f, c, a in faces if abs(a - nf["a"]) <= 1e-6 * max(1.0, a) and max(abs(c[i] - nf["c"][i]) for i in range(3)) <= 1e-6 * size]
        o = {"c": nf["c"], "a": nf["a"]}
        if len(m) != 1:
            o["error"] = "unmatched"
            res.append(o)
            continue
        t = time.perf_counter()
        try:
            df = BRepAlgoAPI_Defeaturing()
            df.SetShape(sol)
            df.AddFaceToRemove(m[0])
            df.SetRunParallel(False)
            df.SetToFillHistory(False)
            df.Build()
            o["ms"] = (time.perf_counter() - t) * 1e3
            if not df.IsDone():
                o["error"] = "not done"
            else:
                rs = df.Shape()
                o["valid"] = bool(BRepCheck_Analyzer(rs).IsValid())
                o["volume"] = vol(rs)
        except Exception as e:
            o["ms"] = (time.perf_counter() - t) * 1e3
            o["error"] = str(e)[:60]
        res.append(o)
    out[name] = {"volume": vol(sol), "faces": res}
json.dump(out, open(out_path, "w"))
allf = [f for x in out.values() for f in x["faces"]]
print(f"files {len(out)}, faces {len(allf)}, ok {sum('volume' in f for f in allf)}, valid {sum(bool(f.get('valid')) for f in allf)}")
