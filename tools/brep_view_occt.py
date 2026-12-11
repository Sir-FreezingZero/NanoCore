"""OCCT side of tools/brep_view.mjs: the same part built by OCCT (tools/occt_parts.py
steps), as the same JSON (per face its own triangles, every edge sampled from its own
3D curve, every vertex) for tools/brep_view.py.
usage: python3 tools/brep_view_occt.py DEFS.json PART [STEPS] > out.json"""
import json, os, sys
sys.path.insert(0, os.path.dirname(__file__))
import occt_parts as op
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopLoc import TopLoc_Location
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_VERTEX, TopAbs_REVERSED

def dump(p):
    """View JSON of OCCT shape p (as tools/brep_view.mjs writes it)."""
    BRepMesh_IncrementalMesh(p, 0.005, False, 0.1, False)
    pos, faces = [], []
    for f in op.subshapes(p, TopAbs_FACE):
        f = op.TopoDS.Face(f)
        loc = TopLoc_Location()
        t = BRep_Tool.Triangulation_s(f, loc)
        if t is None:
            continue
        tr = loc.Transformation()
        base = len(pos) // 3
        for i in range(1, t.NbNodes() + 1):
            q = t.Node(i).Transformed(tr)
            pos += [q.X(), q.Y(), q.Z()]
        tri = []
        for i in range(1, t.NbTriangles() + 1):
            a, b, c = t.Triangle(i).Get()
            if f.Orientation() == TopAbs_REVERSED:
                b, c = c, b
            tri += [base + a - 1, base + b - 1, base + c - 1]
        g = GProp_GProps(); BRepGProp.SurfaceProperties_s(f, g)
        faces.append({'id': len(faces), 'area': g.Mass(), 'tri': tri})
    edges = []
    for e in op.subshapes(p, TopAbs_EDGE):
        e = op.TopoDS.Edge(e)
        if BRep_Tool.Degenerated_s(e):
            continue
        c = BRepAdaptor_Curve(e)
        a, b = c.FirstParameter(), c.LastParameter()
        pts = []
        for i in range(97):
            q = c.Value(a + (b - a) * i / 96)
            pts += [q.X(), q.Y(), q.Z()]
        edges.append({'id': len(edges), 'pts': pts})
    verts = []
    for v in op.subshapes(p, TopAbs_VERTEX):
        q = BRep_Tool.Pnt_s(op.TopoDS.Vertex(v))
        verts.append([q.X(), q.Y(), q.Z()])
    return json.dumps({'pos': pos, 'faces': faces, 'edges': edges, 'verts': verts, 'valid': BRepCheck_Analyzer(p).IsValid()})

if __name__ == '__main__':
    d = next(x for x in json.load(open(sys.argv[1])) if x['name'] == sys.argv[2])
    n = int(sys.argv[3]) if len(sys.argv) > 3 else len(d['steps'])
    p = None
    for s in d['steps'][:n]:
        p = op.step(p, s)
    print(dump(p))
