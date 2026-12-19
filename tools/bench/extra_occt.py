"""Extra OCCT measures for COMPARISON.md, the counterpart of extra_nano.mjs. Usage:
  python3 extra_occt.py cold                   library load + first box, in a fresh process
  python3 extra_occt.py cross DIR nano.json    read each DIR/<part>.step, volume vs Nano's
  python3 extra_occt.py big FILE               import time, solids, valid solids, volume"""
import time; t0 = time.perf_counter()
import sys, os, json
from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
from OCP.STEPControl import STEPControl_Reader
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import TopAbs_SOLID, TopAbs_FACE
def vol(s):
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s, g, 1e-12, False); return g.Mass()
def read(fn):
    r = STEPControl_Reader(); r.ReadFile(fn); r.TransferRoots(); return r.OneShape()
mode = sys.argv[1]
if mode == 'cold':
    tl = time.perf_counter(); b = BRepPrimAPI_MakeBox(10, 20, 30).Shape(); v = vol(b)
    print(json.dumps({'load_ms': (tl - t0) * 1e3, 'first_box_ms': (time.perf_counter() - tl) * 1e3, 'volume': v}))
elif mode == 'cross':
    ref = json.load(open(sys.argv[3])); out = {}
    for f in sorted(os.listdir(sys.argv[2])):
        if not f.endswith('.step'): continue
        name = f[:-5]; r = {}
        try:
            t = time.perf_counter(); s = read(os.path.join(sys.argv[2], f)); r['ms'] = (time.perf_counter() - t) * 1e3
            r['valid'] = BRepCheck_Analyzer(s).IsValid(); v = vol(s)
            if name in ref and ref[name].get('volume'): r['vol_err'] = abs(v - ref[name]['volume']) / abs(ref[name]['volume'])
        except Exception as e: r['error'] = str(e)[:80]
        out[name] = r
    print(json.dumps(out))
elif mode == 'big':
    t = time.perf_counter(); s = read(sys.argv[2]); ms = (time.perf_counter() - t) * 1e3
    e = TopExp_Explorer(s, TopAbs_SOLID); n = valid = 0; v = 0.0; cm = mm = md = 0.0
    while e.More():
        x = e.Current(); n += 1
        t1 = time.perf_counter(); valid += BRepCheck_Analyzer(x).IsValid(); cm += time.perf_counter() - t1
        t1 = time.perf_counter(); v += vol(x); mm += time.perf_counter() - t1
        t1 = time.perf_counter(); g = GProp_GProps(); BRepGProp.VolumeProperties_s(x, g); md += time.perf_counter() - t1
        e.Next()
    f = TopExp_Explorer(s, TopAbs_FACE); nf = 0
    while f.More(): nf += 1; f.Next()
    print(json.dumps({'ms': ms, 'check_ms': cm * 1e3, 'mass_ms': mm * 1e3, 'mass_default_ms': md * 1e3, 'solids': n, 'valid': valid, 'volume': v, 'faces': nf}))
