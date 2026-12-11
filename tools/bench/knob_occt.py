"""The knob of tools/bench/knob.mjs in OCCT (best of 5)."""
import math, time
from OCP.gp import gp_Pnt, gp_Ax1, gp_Ax2, gp_Dir
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeFace
from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeCylinder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
from OCP.OCP.collections import List_TopoDS_Shape as TopTools_ListOfShape
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
best = dict(grooves=1e9, bore=1e9, mesh=1e9, mass=1e9)
for rep in range(5):
    pg = BRepBuilderAPI_MakePolygon()
    for p in [(0, 0, 0), (20, 0, 0), (20, 0, 6), (16, 0, 14), (6, 0, 16), (6, 0, 26), (0, 0, 26)]: pg.Add(gp_Pnt(*p))
    pg.Close()
    kn = BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(pg.Wire()).Face(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2 * math.pi).Shape()
    t = time.perf_counter()
    tl = TopTools_ListOfShape()
    for i in range(8):
        a = i * math.pi / 4
        tl.Append(BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(21 * math.cos(a), 21 * math.sin(a), -1), gp_Dir(0, 0, 1)), 2.5, 10).Shape())
    args = TopTools_ListOfShape(); args.Append(kn)
    op = BRepAlgoAPI_Cut(); op.SetArguments(args); op.SetTools(tl); op.Build(); r = op.Shape()
    best['grooves'] = min(best['grooves'], (time.perf_counter() - t) * 1e3)
    c = BRepPrimAPI_MakeCylinder(gp_Ax2(gp_Pnt(0, 0, 16), gp_Dir(0, 0, 1)), 3, 12).Shape()
    t = time.perf_counter(); r = BRepAlgoAPI_Cut(r, c).Shape(); best['bore'] = min(best['bore'], (time.perf_counter() - t) * 1e3)
    t = time.perf_counter(); BRepMesh_IncrementalMesh(r, 0.1, False, 0.5, False); best['mesh'] = min(best['mesh'], (time.perf_counter() - t) * 1e3)
    t = time.perf_counter(); g = GProp_GProps(); BRepGProp.VolumeProperties_s(r, g); best['mass'] = min(best['mass'], (time.perf_counter() - t) * 1e3)
    if rep == 0: print('volume', round(g.Mass(), 4))
print(best)
