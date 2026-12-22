"""OCCT on damaged files: read (its reader runs ShapeFix), then if that is not a valid
solid: sewing, ShapeFix_Shape, ShapeFix_Solid. usage: damage_occt.py dir out.json"""
import sys, glob, os, json, time, signal, select
from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_SHELL, TopAbs_FACE
from OCP.TopoDS import TopoDS
from OCP.GProp import GProp_GProps
from OCP.BRepGProp import BRepGProp
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing, BRepBuilderAPI_MakeSolid
from OCP.BRepLib import BRepLib
from OCP.ShapeFix import ShapeFix_Shape, ShapeFix_Solid
def kids(s, k):
    e = TopExp_Explorer(s, k); o = []
    while e.More(): o.append(e.Current()); e.Next()
    return o
def rate(s):
    if s is None or s.IsNull(): return None
    so = kids(s, TopAbs_SOLID); v = 0
    for x in so: g = GProp_GProps(); BRepGProp.VolumeProperties_s(x, g); v += g.Mass()
    return dict(solids=len(so), volume=v, valid=bool(so) and all(BRepCheck_Analyzer(x).IsValid() for x in so), faces=len(kids(s, TopAbs_FACE)))
def one(p):
    r = {}
    rd = STEPControl_Reader(); rd.ReadFile(p); rd.TransferRoots(); s = rd.OneShape(); r['read'] = a = rate(s)
    if not (a and a['valid'] and a['volume'] > 0) and s is not None and not s.IsNull():
        sw = BRepBuilderAPI_Sewing(2e-2)
        for f in kids(s, TopAbs_FACE): sw.Add(f)
        sw.Perform(); q = sw.SewedShape(); fx = ShapeFix_Shape(q); fx.Perform(); q = fx.Shape(); best = None
        for sh in kids(q, TopAbs_SHELL):
            m = BRepBuilderAPI_MakeSolid(TopoDS.Shell(sh)); so = m.Solid(); BRepLib.OrientClosedSolid_s(so)
            fs = ShapeFix_Solid(so); fs.Perform(); c = rate(fs.Solid())
            if c and (best is None or abs(c['volume']) > abs(best['volume'])): best = c
        r['repair'] = best
    return r
R = {}
# each file in a process of its own (a hang inside OCCT cannot be interrupted): 20 s limit
for p in sorted(glob.glob(sys.argv[1] + '/*.step')):
    n = os.path.basename(p)[:-5]; t = time.perf_counter(); rf, wf = os.pipe(); pid = os.fork()
    if pid == 0:
        os.close(rf); os.dup2(os.open(os.devnull, os.O_WRONLY), 1)
        try: r = one(p)
        except Exception as ex: r = {'error': str(ex)[:80]}
        os.write(wf, json.dumps(r).encode()); os._exit(0)
    os.close(wf); d = b''; end = time.time() + 20
    while True:
        a, _, _ = select.select([rf], [], [], max(0, end - time.time()))
        if not a: os.kill(pid, signal.SIGKILL); d = b'{"error": "timeout"}'; break
        c = os.read(rf, 65536)
        if not c: break
        d += c
    os.close(rf); os.waitpid(pid, 0)
    R[n] = json.loads(d) if d else {'error': 'crash'}; R[n]['ms'] = (time.perf_counter() - t) * 1000
json.dump(R, open(sys.argv[2], 'w'))
