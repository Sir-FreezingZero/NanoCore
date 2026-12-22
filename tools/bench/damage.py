"""Damaged copies of STEP parts, each kind a way real files go wrong.
usage: python3 tools/bench/damage.py stepdir outdir   ->  outdir/<part>~<kind>.step"""
import re, sys, os, glob, random, math
REF = re.compile(r'#(\d+)')
class F:
    def __init__(s, path):
        t = open(path).read(); a = t.index('DATA;') + 5; b = t.index('ENDSEC;', a)
        s.head, s.tail = t[:a], t[b:]
        s.e = {}
        for m in re.finditer(r'#(\d+)\s*=\s*(.*?);\s*(?=#\d+\s*=|$)', t[a:b], re.S): s.e[int(m[1])] = re.sub(r'\s*\n\s*', '', m[2])
        s.n = max(s.e) + 1
    def name(s, i): return s.e[i].split('(')[0].strip()
    def refs(s, i): return [int(x) for x in REF.findall(s.e[i])]
    def all(s, k): return [i for i in s.e if s.name(i) == k]
    def new(s, x): i = s.n; s.n += 1; s.e[i] = x; return i
    def setrefs(s, i, m): s.e[i] = REF.sub(lambda q: '#%d' % m.get(int(q[1]), int(q[1])), s.e[i])
    def write(s, p): open(p, 'w').write(s.head + '\n' + '\n'.join('#%d=%s;' % x for x in sorted(s.e.items())) + '\n' + s.tail)
    def pt(s, i): return [float(x) for x in re.search(r"\(([^()]*)\)", s.e[i][s.e[i].index('(') + 1:])[1].split(',')]
    def setpt(s, i, p): s.e[i] = "CARTESIAN_POINT('',(%s))" % ','.join(repr(float(x)) for x in p)
    def loops(s): return {l: re.findall(r'#(\d+)', s.e[l]) for l in s.all('EDGE_LOOP')}
    def vpt(s, v): return s.refs(v)[0]
    def ends(s, oe):  # start, end vertex of an ORIENTED_EDGE
        ec = s.refs(oe)[0]; v = s.refs(ec)[:2]; return v if s.e[oe].rstrip(') ').endswith('.T.') else v[::-1]
    def curve(s, ec): c = s.refs(ec)[2]; return s.refs(c)[0] if s.name(c) in ('SURFACE_CURVE', 'SEAM_CURVE') else c
def toggle(x): return x[:-3] + ('F.)' if x.endswith('T.)') else 'T.)')

def nopc(f):       # no 2D curves (most CAD exporters write none)
    for c in f.all('SURFACE_CURVE') + f.all('SEAM_CURVE'):
        base = f.refs(c)[0]
        for i in f.all('EDGE_CURVE'):
            if c in f.refs(i): f.setrefs(i, {c: base})
        del f.e[c]
def soup(f, move=None):      # every face its own edges and vertices
    nopc(f)
    for fa in f.all('ADVANCED_FACE'):
        em, vm = {}, {}
        for b in f.refs(fa)[:-1]:
            l = f.refs(b)[0]
            for oe in f.refs(l):
                ec = f.refs(oe)[0]
                if ec not in em:
                    m = {}
                    for v in f.refs(ec)[:2]:
                        if v not in vm:
                            p = f.pt(f.vpt(v)); p = move(p) if move else p
                            q = f.new(''); f.setpt(q, p); vm[v] = f.new("VERTEX_POINT('',#%d)" % q)
                        m[v] = vm[v]
                    em[ec] = f.new(f.e[ec]); f.setrefs(em[ec], m)
                no = f.new(f.e[oe]); f.setrefs(no, {ec: em[ec]}); f.setrefs(l, {oe: no})
def jit(d):
    def m(p): v = [random.gauss(0, 1) for _ in p]; n = math.hypot(*v); return [a + d * b / n for a, b in zip(p, v)]
    return m
def openshell(f):  # a closed surface, sent as a surface model
    s = f.all('CLOSED_SHELL')[0]; f.e[s] = f.e[s].replace('CLOSED_SHELL', 'OPEN_SHELL')
    b = f.all('MANIFOLD_SOLID_BREP')[0]; f.e[b] = "SHELL_BASED_SURFACE_MODEL('',(#%d))" % s
    r = f.all('ADVANCED_BREP_SHAPE_REPRESENTATION')[0]; f.e[r] = f.e[r].replace('ADVANCED_BREP_SHAPE_REPRESENTATION', 'MANIFOLD_SURFACE_SHAPE_REPRESENTATION')
def K_nopcurves(f): nopc(f)
def K_soup(f): soup(f); openshell(f)
def K_soup_drift(f): soup(f, jit(1e-4)); openshell(f)
def K_soup_drift_big(f): soup(f, jit(5e-3)); openshell(f)
def K_vertex_drift(f):
    nopc(f)
    for v in f.all('VERTEX_POINT'): p = f.vpt(v); q = f.new(''); f.setpt(q, jit(1e-3)(f.pt(p))); f.setrefs(v, {p: q})
def K_rounded(f):       # three decimals
    nopc(f)
    for i in f.all('CARTESIAN_POINT'):
        p = f.pt(i)
        if len(p) == 3: f.setpt(i, [round(x, 3) for x in p])
def K_faces_flipped(f):
    nopc(f)
    fs = f.all('ADVANCED_FACE')
    for i in random.sample(fs, max(1, len(fs) // 3)): f.e[i] = toggle(f.e[i])
def K_shell_flipped(f):   # the whole shell inside out
    nopc(f)
    for i in f.all('ADVANCED_FACE'): f.e[i] = toggle(f.e[i])
def K_edges_shuffled(f):
    nopc(f)
    for l in f.all('EDGE_LOOP'):
        r = f.refs(l)
        if len(r) > 3: random.shuffle(r); f.e[l] = "EDGE_LOOP('',(%s))" % ','.join('#%d' % x for x in r)
def K_edge_flags(f):      # some oriented edges marked the wrong way
    nopc(f); os_ = [o for l in f.all('EDGE_LOOP') if len(f.refs(l)) > 2 for o in f.refs(l) if f.ends(o)[0] != f.ends(o)[1]]
    if not os_: return False
    for o in random.sample(os_, max(1, len(os_) // 5)): f.e[o] = toggle(f.e[o])
def K_bounds_unmarked(f): # no outer bound named, holes first
    nopc(f)
    for i in f.all('FACE_OUTER_BOUND'): f.e[i] = f.e[i].replace('FACE_OUTER_BOUND', 'FACE_BOUND')
    for i in f.all('ADVANCED_FACE'):
        r = f.refs(i); b = r[:-1][::-1]; f.e[i] = "ADVANCED_FACE('',(%s),#%d,%s" % (','.join('#%d' % x for x in b), r[-1], f.e[i][-4:])
def K_loop_flags(f):      # a third of the loops marked the wrong way
    nopc(f); b = f.all('FACE_OUTER_BOUND') + f.all('FACE_BOUND')
    for i in random.sample(b, max(1, len(b) // 3)): f.e[i] = toggle(f.e[i])
def K_no_seams(f):        # full cylinders etc. bounded by their circles only
    nopc(f); hit = False
    for fa in f.all('ADVANCED_FACE'):
        bs = f.refs(fa)[:-1]
        for b in bs:
            l = f.refs(b)[0]; r = f.refs(l); ec = [f.refs(o)[0] for o in r]
            seam = [x for x in set(ec) if ec.count(x) == 2]
            rest = [o for o, x in zip(r, ec) if x not in seam]
            if seam and len(rest) == 2 and all(f.ends(o)[0] == f.ends(o)[1] for o in rest):
                hit = True; f.e[l] = "EDGE_LOOP('',(#%d))" % rest[0]
                l2 = f.new("EDGE_LOOP('',(#%d))" % rest[1]); b2 = f.new(re.sub(r'^FACE_OUTER_BOUND', 'FACE_BOUND', f.e[b]).replace('#%d' % l, '#%d' % l2))
                f.e[fa] = f.e[fa].replace('#%d' % b, '#%d,#%d' % (b, b2), 1)
    return hit
def K_face_missing(f):    # a flat face with one loop left out
    nopc(f); s = f.all('CLOSED_SHELL')[0]; r = f.refs(s)
    c = [i for i in r if f.name(f.refs(i)[-1]) == 'PLANE' and len(f.refs(i)) == 2]
    if not c or len(r) < 3: return False
    x = random.choice(c); r.remove(x); f.e[s] = "CLOSED_SHELL('',(%s))" % ','.join('#%d' % q for q in r)
def K_face_missing_curved(f):
    nopc(f); s = f.all('CLOSED_SHELL')[0]; r = f.refs(s)
    c = [i for i in r if f.name(f.refs(i)[-1]) != 'PLANE' and len(f.refs(i)) == 2]
    if not c or len(r) < 3: return False
    x = random.choice(c); r.remove(x); f.e[s] = "CLOSED_SHELL('',(%s))" % ','.join('#%d' % q for q in r)
def K_face_twice(f):
    nopc(f); s = f.all('CLOSED_SHELL')[0]; r = f.refs(s)
    f.e[s] = "CLOSED_SHELL('',(%s))" % ','.join('#%d' % q for q in r + [f.new(f.e[random.choice(r)])])
def K_edge_missing(f):    # a straight edge left out of one loop
    nopc(f); c = [(l, o) for l in f.all('EDGE_LOOP') for o in f.refs(l) if len(f.refs(l)) > 2 and f.name(f.curve(f.refs(o)[0])) == 'LINE' and [f.refs(q)[0] for q in f.refs(l)].count(f.refs(o)[0]) == 1]
    if not c: return False
    l, o = random.choice(c); f.e[l] = "EDGE_LOOP('',(%s))" % ','.join('#%d' % q for q in f.refs(l) if q != o)
def K_tiny_edges(f):      # vertices drawn apart, bridged by edges far shorter than useful
    nopc(f); done = 0
    for l in random.sample(f.all('EDGE_LOOP'), len(f.all('EDGE_LOOP'))):
        r = f.refs(l)
        if len(r) < 3 or done >= 4: continue
        a = f.ends(r[0])[1]
        p = f.pt(f.vpt(a)); q = jit(2e-5)(p)
        pa, pb = f.new(''), f.new(''); f.setpt(pa, p); f.setpt(pb, q)
        va = f.new("VERTEX_POINT('',#%d)" % pb)
        d = f.new("DIRECTION('',(%r,%r,%r))" % tuple((y - x) / 2e-5 for x, y in zip(p, q))); vec = f.new("VECTOR('',#%d,1.)" % d)
        ln = f.new("LINE('',#%d,#%d)" % (pa, vec)); e1 = f.new("EDGE_CURVE('',#%d,#%d,#%d,.T.)" % (a, va, ln))
        o1 = f.new("ORIENTED_EDGE('',*,*,#%d,.T.)" % e1); o2 = f.new("ORIENTED_EDGE('',*,*,#%d,.F.)" % e1)
        f.e[l] = "EDGE_LOOP('',(%s))" % ','.join('#%d' % x for x in [r[0], o1, o2] + r[1:]); done += 1
    return done > 0
if __name__ == '__main__':
    out = sys.argv[2]; os.makedirs(out, exist_ok=True); n = 0
    for p in sorted(glob.glob(sys.argv[1] + '/*.step')):
        for k in [x for x in list(globals()) if x.startswith('K_')]:
            name = os.path.basename(p)[:-5]; random.seed(name + k); f = F(p)
            if len(f.all('MANIFOLD_SOLID_BREP')) != 1 or len(f.all('CLOSED_SHELL')) != 1: continue
            if globals()[k](f) is False: continue
            f.write('%s/%s~%s.step' % (out, name, k[2:])); n += 1
    print(n, 'files')
