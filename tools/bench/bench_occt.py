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
from OCP.BinTools import BinTools
from OCP.Interface import Interface_Static
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_FACE
from OCP.TopLoc import TopLoc_Location
from OCP.BRep import BRep_Tool
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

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
        fn = os.path.join(tmp, d['name'] + '.step')
        t0 = time.perf_counter(); w = STEPControl_Writer(); w.Transfer(p, STEPControl_AsIs); w.Write(fn); r['step_write_ms'] = (time.perf_counter() - t0) * 1e3
        r['step_bytes'] = os.path.getsize(fn)
        t0 = time.perf_counter(); rd = STEPControl_Reader(); rd.ReadFile(fn); rd.TransferRoots(); q = rd.OneShape(); r['step_read_ms'] = (time.perf_counter() - t0) * 1e3
        bfn = os.path.join(tmp, d['name'] + '.brep'); t0 = time.perf_counter(); BRepTools.Write_s(p, bfn); r['save_ms'] = (time.perf_counter() - t0) * 1e3; r['brep_bytes'] = os.path.getsize(bfn)
        bbn = os.path.join(tmp, d['name'] + '.bbrep'); BinTools.Write_s(p, bbn); r['binbrep_bytes'] = os.path.getsize(bbn)
        out[d['name']] = r
json.dump(out, open(sys.argv[1], 'w'))
