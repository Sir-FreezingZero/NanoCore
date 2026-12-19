"""OCCT side of tools/bench: every battery part built step by step with timings per step
kind, then mesh, mass properties, STEP write/read and native file sizes. JSON on stdout.
Usage: python3 bench_occt.py out.json defs.json..."""
import json, sys, time, os, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import occt_parts as op
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.STEPControl import STEPControl_Writer, STEPControl_AsIs, STEPControl_Reader
from OCP.BRepTools import BRepTools
from OCP.BinTools import BinTools, BinTools_FormatVersion
from OCP.TopTools import TopTools_FormatVersion
from OCP.Interface import Interface_Static
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE, TopAbs_EDGE, TopAbs_REVERSED
from OCP.TopTools import TopTools_ShapeMapHasher
import hashlib
from OCP.TopLoc import TopLoc_Location
from OCP.BRep import BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

def mesh_stats(s):
    """enclosed volume of the triangulation and edges used once after welding by position"""
    v = 0.0; use = {}
    e = TopExp_Explorer(s, TopAbs_FACE)
    while e.More():
        f = op.TopoDS.Face(e.Current()); loc = TopLoc_Location()
        t = BRep_Tool.Triangulation_s(f, loc)
        if t is not None:
            tr = loc.Transformation(); rev = f.Orientation() == TopAbs_REVERSED
            pts = [t.Node(i).Transformed(tr) for i in range(1, t.NbNodes() + 1)]
            key = [(round(p.X(), 6), round(p.Y(), 6), round(p.Z(), 6)) for p in pts]
            for i in range(1, t.NbTriangles() + 1):
                a, b, c = t.Triangle(i).Get()
                if rev: b, c = c, b
                A, B, C = pts[a-1], pts[b-1], pts[c-1]
                v += (A.X()*(B.Y()*C.Z()-B.Z()*C.Y()) - A.Y()*(B.X()*C.Z()-B.Z()*C.X()) + A.Z()*(B.X()*C.Y()-B.Y()*C.X())) / 6
                for x, y in ((a, b), (b, c), (c, a)):
                    k = tuple(sorted((key[x-1], key[y-1]))); use[k] = use.get(k, 0) + 1
        e.Next()
    return v, sum(1 for n in use.values() if n == 1)

_hasher = TopTools_ShapeMapHasher()
def count(s, kind):
    seen = set(); e = TopExp_Explorer(s, kind)
    while e.More(): seen.add(_hasher(e.Current())); e.Next()
    return len(seen)

def tris(s):
    n = 0
    e = TopExp_Explorer(s, TopAbs_FACE)
    while e.More():
        t = BRep_Tool.Triangulation_s(op.TopoDS.Face(e.Current()), TopLoc_Location())
        if t is not None: n += t.NbTriangles()
        e.Next()
    return n

out = {}
tmp = tempfile.mkdtemp()
Interface_Static.SetCVal_s("write.step.schema", "AP214IS")
for f in sys.argv[2:]:
    for d in json.load(open(f)):
        if d['name'] in os.environ.get('SKIP','').split(','):
            out[d['name']] = {'error': 'crash (segfault)'}; continue
        print('PART', d['name'], file=sys.stderr, flush=True)
        r = {'steps': []}
        p = None
        try:
            for s in d['steps']:
                t0 = time.perf_counter(); p = op.step(p, s); dt = time.perf_counter() - t0
                r['steps'].append([s[0], dt * 1e3])
            t0 = time.perf_counter(); ok = p is not None and not p.IsNull() and BRepCheck_Analyzer(p).IsValid(); r['check_ms'] = (time.perf_counter() - t0) * 1e3
            if not ok:
                r['error'] = 'invalid'; out[d['name']] = r; continue
        except Exception as e:
            r['error'] = str(e)[:80]; out[d['name']] = r; continue
        t0 = time.perf_counter(); g = GProp_GProps(); BRepGProp.VolumeProperties_s(p, g); r['mass_ms'] = (time.perf_counter() - t0) * 1e3; r['volume_default'] = g.Mass()
        # adaptive integration to 1e-12 (the default rule is off by up to 1e-6; Nano's is ~1e-9)
        t0 = time.perf_counter(); g = GProp_GProps(); BRepGProp.VolumeProperties_s(p, g, 1e-12, False); r['mass_precise_ms'] = (time.perf_counter() - t0) * 1e3; r['volume'] = g.Mass()
        t0 = time.perf_counter(); BRepMesh_IncrementalMesh(p, 0.1, False, 0.5, False); r['mesh_ms'] = (time.perf_counter() - t0) * 1e3; r['tris'] = tris(p)
        mv, fe = mesh_stats(p); r['mesh_vol_err'] = abs(mv - r['volume']) / abs(r['volume']); r['mesh_free_edges'] = fe
        r['faces'] = count(p, TopAbs_FACE); r['edges'] = count(p, TopAbs_EDGE)
        mt = 0.0; ex = TopExp_Explorer(p, TopAbs_EDGE)
        while ex.More(): mt = max(mt, BRep_Tool.Tolerance_s(op.TopoDS.Edge(ex.Current()))); ex.Next()
        r['max_tol'] = mt
        fn = os.path.join(tmp, d['name'] + '.step')
        t0 = time.perf_counter(); w = STEPControl_Writer(); w.Transfer(p, STEPControl_AsIs); w.Write(fn); r['step_write_ms'] = (time.perf_counter() - t0) * 1e3
        r['step_bytes'] = os.path.getsize(fn)
        t0 = time.perf_counter(); rd = STEPControl_Reader(); rd.ReadFile(fn); rd.TransferRoots(); q = rd.OneShape(); r['step_read_ms'] = (time.perf_counter() - t0) * 1e3
        import shutil; shutil.copy(fn, '/tmp/kr/bench/occt_step/' + d['name'] + '.step')
        g = GProp_GProps(); BRepGProp.VolumeProperties_s(q, g, 1e-12, False); r['step_rt_vol_err'] = abs(g.Mass() - r['volume']) / abs(r['volume']); r['step_rt_valid'] = BRepCheck_Analyzer(q).IsValid()
        bfn = os.path.join(tmp, d['name'] + '.brep'); t0 = time.perf_counter(); BRepTools.Write_s(p, bfn, False, False, TopTools_FormatVersion.TopTools_FormatVersion_CURRENT); r['save_ms'] = (time.perf_counter() - t0) * 1e3; r['brep_bytes'] = os.path.getsize(bfn)
        bbn = os.path.join(tmp, d['name'] + '.bbrep'); BinTools.Write_s(p, bbn, False, False, BinTools_FormatVersion.BinTools_FormatVersion_CURRENT); r['binbrep_bytes'] = os.path.getsize(bbn)
        from OCP.TopoDS import TopoDS_Shape; from OCP.BRep import BRep_Builder
        t0 = time.perf_counter(); sh = TopoDS_Shape(); BinTools.Read_s(sh, bbn); r['load_ms'] = (time.perf_counter() - t0) * 1e3
        # side effects: the part built again saves to the same bytes as the original after it was
        # meshed and written to STEP (geometry only: no mesh). A fresh rebuild alone always matches;
        # a mismatch means a query changed the shape
        try:
            p2 = None
            for s2 in d['steps']: p2 = op.step(p2, s2)
            bb2 = bbn + '2'; BinTools.Write_s(p2, bb2, False, False, BinTools_FormatVersion.BinTools_FormatVersion_CURRENT)
            r['deterministic'] = open(bbn, 'rb').read() == open(bb2, 'rb').read()
        except Exception: r['deterministic'] = False
        out[d['name']] = r
json.dump(out, open(sys.argv[1], 'w'))
