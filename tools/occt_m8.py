#!/usr/bin/env python3
"""Milestone 8: files read by OCCT's own readers.
glTF (RWGltf_CafReader) and OBJ (RWObj_CafReader) written by tests/m8_io.rs: triangle
counts and colours. STEP names / colours / assembly tree: see the second part."""
import json, os, sys
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString, TCollection_AsciiString
from OCP.XCAFDoc import XCAFDoc_DocumentTool, XCAFDoc_ColorType
from OCP.OCP.collections import Sequence_TDF_Label as TDF_LabelSequence
from OCP.TDF import TDF_Label
from OCP.Message import Message_ProgressRange
from OCP.RWGltf import RWGltf_CafReader
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.Quantity import Quantity_ColorRGBA

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, "target/mesh_out")
want = json.load(open(os.path.join(D, "values.json")))["triangles"]


def read(reader, path):
    doc = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    r = reader()
    r.SetDocument(doc)
    ok = r.Perform(TCollection_AsciiString(path), Message_ProgressRange())
    return ok, doc


def mesh_stats(doc):
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    ct = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())
    vm = XCAFDoc_DocumentTool.VisMaterialTool_s(doc.Main())
    labels = TDF_LabelSequence()
    st.GetFreeShapes(labels)
    tris, cols = 0, set()
    for i in range(1, labels.Length() + 1):
        s = st.GetShape_s(labels.Value(i))
        ex = TopExp_Explorer(s, TopAbs_FACE)
        while ex.More():
            f = TopoDS.Face(ex.Current())
            t = BRep_Tool.Triangulation_s(f, TopLoc_Location())
            if t is not None:
                tris += t.NbTriangles()
            c = Quantity_ColorRGBA()
            ml = TDF_Label()
            if vm.GetShapeMaterial(f, ml):
                c = vm.GetMaterial_s(ml).BaseColor()
                rgb = c.GetRGB()
                cols.add(tuple(round(x, 2) for x in rgb.Values(__import__("OCP.Quantity", fromlist=["Quantity_TOC_sRGB"]).Quantity_TOC_sRGB)))
            ex.Next()
    return tris, cols


ok, doc = read(RWGltf_CafReader, os.path.join(D, "parts.glb"))
tris, cols = mesh_stats(doc)
print(f"{'PASS' if ok and tris == want and len(cols) >= 3 else 'FAIL'} OCCT reads parts.glb: triangles {tris} (kernel {want}), colours {sorted(cols)}")
# this OCP build has no RWObj: a plain parser of the OBJ + MTL instead (independent of the kernel)
v, f, mats, cur, per = [], [], {}, None, {}
for line in open(os.path.join(D, "nano.mtl")):
    if line.startswith("newmtl"):
        cur = line.split()[1]
    elif line.startswith("Kd"):
        mats[cur] = tuple(round(float(x), 2) for x in line.split()[1:4])
for line in open(os.path.join(D, "parts.obj")):
    t = line.split()
    if not t:
        continue
    if t[0] == "v":
        v.append(tuple(map(float, t[1:4])))
    elif t[0] == "usemtl":
        cur = t[1]
    elif t[0] == "f":
        f.append([int(x.split("/")[0]) - 1 for x in t[1:4]])
        per[cur] = per.get(cur, 0) + 1
vol = sum((lambda a, b, c: (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6)(v[a], v[b], v[c]) for a, b, c in f)
print(f"{'PASS' if len(f) == want and len(mats) == 4 else 'FAIL'} parsed parts.obj: {len(v)} vertices, {len(f)} triangles (kernel {want}), enclosed volume {vol:.3f}, materials {mats}, triangles per material {per}")

# ---- STEP names / colours / assembly tree: OCCT's XCAF view of each source file and of
# our re-export of it (tests/m8_step.rs) must agree; plus our own built assembly
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TDataStd import TDataStd_Name
from OCP.Quantity import Quantity_Color, Quantity_TOC_sRGB
from OCP.TopAbs import TopAbs_SOLID


def xcaf_tree(path):
    doc = TDocStd_Document(TCollection_ExtendedString("XmlXCAF"))
    r = STEPCAFControl_Reader()
    r.SetColorMode(True)
    r.SetNameMode(True)
    r.ReadFile(path)
    r.Transfer(doc)
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    ct = XCAFDoc_DocumentTool.ColorTool_s(doc.Main())

    def name(l):
        n = TDataStd_Name()
        return n.Get().ToExtString() if l.FindAttribute(TDataStd_Name.GetID_s(), n) else "?"

    def col(sh):
        c = Quantity_Color()
        for t in (XCAFDoc_ColorType.XCAFDoc_ColorSurf, XCAFDoc_ColorType.XCAFDoc_ColorGen):
            if ct.GetColor(sh, t, c):
                return tuple(round(x, 3) for x in c.Values(Quantity_TOC_sRGB))
        return None

    out = []

    def walk(l, d):
        lab = l
        if st.IsReference_s(l):
            ref = TDF_Label()
            st.GetReferredShape_s(l, ref)
            lab = ref
        sh = st.GetShape_s(lab)
        kids = TDF_LabelSequence()
        st.GetComponents_s(lab, kids)
        fc = {}
        ex = TopExp_Explorer(sh, TopAbs_FACE)
        while ex.More():
            c = col(ex.Current())
            if c:
                fc[c] = fc.get(c, 0) + 1
            ex.Next()
        if kids.Length():
            fc = {}
        out.append((d, name(lab), kids.Length(), col(sh), tuple(sorted(fc.items()))))
        for i in range(1, kids.Length() + 1):
            walk(kids.Value(i), d + 1)

    fr = TDF_LabelSequence()
    st.GetFreeShapes(fr)
    for i in range(1, fr.Length() + 1):
        walk(fr.Value(i), 0)
    return out


SD = os.path.join(ROOT, "target/step_out_m8")
for src in ["freecad__as1-ac-214.stp", "trimesh__two_color_cube.STEP", "cadquery__red_cube_blue_cylinder.step", "trimesh__box_sides.STEP"]:
    a = xcaf_tree(os.path.join(ROOT, "tests/models/external", src))
    b = xcaf_tree(os.path.join(SD, src.split(".")[0] + "_ap214.step"))
    # an unnamed root of several free shapes becomes one assembly 'Assembly' in our export
    if len(a) and a[0][0] == 0 and sum(1 for x in a if x[0] == 0) > 1:
        a = [(0, "Assembly", sum(1 for x in a if x[0] == 0), None, ())] + [(d + 1, *r) for d, *r in a]
    key = lambda t: [(d, n, k, c, f) for d, n, k, c, f in t]
    # sibling order may differ: compare sorted subtrees by (depth, name, colour, face colours)
    same = sorted(key(a)) == sorted(key(b))
    print(f"{'PASS' if same else 'FAIL'} OCCT XCAF tree of {src} and of our re-export: {len(a)} / {len(b)} nodes, names, solid and face colours {'identical' if same else 'differ'}")
    if not same:
        for x in sorted(set(key(a)) ^ set(key(b)))[:8]:
            print("   ", x)
t = xcaf_tree(os.path.join(SD, "stand_ap214.step"))
for d, n, k, c, f in t:
    print(f"    OCCT reads stand_ap214.step: {'  ' * d}{n!r} kids {k} colour {c} face colours {dict(f)}")

# ---- variable-radius fillets: OCCT BRepFilletAPI_MakeFillet.Add(r1, r2, E) on the same
# box edge against our Law::Occt values (tests/m8_fillet.rs -> target/fillet_m8)
import json, math
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE
from OCP.TopoDS import TopoDS

vals = json.load(open(os.path.join(ROOT, "target/fillet_m8/values.json")))
box = BRepPrimAPI_MakeBox(20, 10, 10).Shape()
ex = TopExp_Explorer(box, TopAbs_EDGE)
edge = None
while ex.More():
    e = TopoDS.Edge(ex.Current()); c = BRepAdaptor_Curve(e)
    p = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()))
    if abs(p.X() - 10) < 1e-9 and abs(p.Y()) < 1e-9 and abs(p.Z() - 10) < 1e-9:
        edge = e
        break
    ex.Next()
p0 = BRepAdaptor_Curve(edge).Value(BRepAdaptor_Curve(edge).FirstParameter())
assert abs(p0.X()) < 1e-9, "OCCT edge must start at x = 0 like ours"
worst = 0.0
for name, (r0, r1) in [("occt_2_4", (2, 4)), ("occt_4_1", (4, 1)), ("occt_1_1.5", (1, 1.5))]:
    mk = BRepFilletAPI_MakeFillet(box)
    mk.Add(r0, r1, edge)
    mk.Build()
    s = mk.Shape()
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g)
    ga = GProp_GProps(); BRepGProp.SurfaceProperties_s(s, ga)
    nf = 0
    fx = TopExp_Explorer(s, TopAbs_FACE)
    while fx.More():
        nf += 1; fx.Next()
    ours = vals[name]
    rv = abs(g.Mass() - ours[0]) / ours[0]
    ra = abs(ga.Mass() - ours[1]) / ours[1]
    worst = max(worst, rv, ra)
    ok = rv < 1e-7 and ra < 1e-6 and nf == ours[2] and BRepCheck_Analyzer(s).IsValid()
    print(f"{'PASS' if ok else 'FAIL'} variable fillet {name}: OCCT volume {g.Mass():.10f} ours {ours[0]:.10f} (rel {rv:.1e}), area rel {ra:.1e}, faces {nf}/{ours[2]}")
print(f"variable fillets: worst relative difference to OCCT {worst:.1e}")
