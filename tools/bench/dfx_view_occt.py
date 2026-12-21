"""OCCT side of dfx_view.mjs: a STEP part after BRepAlgoAPI_Defeaturing removed the face
matching (centroid, area) the Nano sweep's entry, as JSON for tools/brep_view.py.
    python3 dfx_view_occt.py FILE.step NANO.json PART INDEX > out.json"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from brep_view_occt import dump
from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepAlgoAPI import BRepAlgoAPI_Defeaturing
f, nj, part, idx = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
nf = json.load(open(nj))[part]['faces'][idx]
r = STEPControl_Reader(); r.ReadFile(f); r.TransferRoots()
sol = TopoDS.Solid(TopExp_Explorer(r.OneShape(), TopAbs_SOLID).Current())
fx = TopExp_Explorer(sol, TopAbs_FACE); best = None
while fx.More():
    fc = TopoDS.Face(fx.Current()); p = GProp_GProps(); BRepGProp.SurfaceProperties_s(fc, p); c = p.CentreOfMass()
    d = max(abs(c.X() - nf['c'][0]), abs(c.Y() - nf['c'][1]), abs(c.Z() - nf['c'][2])) + abs(p.Mass() - nf['a'])
    if best is None or d < best[0]: best = (d, fc)
    fx.Next()
df = BRepAlgoAPI_Defeaturing(); df.SetShape(sol); df.AddFaceToRemove(best[1]); df.SetRunParallel(False); df.Build()
print(dump(df.Shape()))
