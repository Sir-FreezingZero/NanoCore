"""Render B-rep view data from tools/brep_view.mjs: every face its own colour, edges drawn
from their own curves, vertices as dots; optional close-up box.
usage: python3 tools/brep_view.py data.json out.png [x0 y0 z0 x1 y1 z1] [--views el,az ...]"""
import json, sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
a = [x for x in sys.argv[1:] if not x.startswith('--')]
views = [(25, -60), (55, 35)]
if '--views' in sys.argv:
    views = [tuple(map(float, v.split(','))) for v in sys.argv[sys.argv.index('--views') + 1:]]
    a = a[:len(a) - len(views)]
d = json.load(open(a[0])); box = list(map(float, a[2:8])) if len(a) >= 8 else None
P = np.array(d['pos']).reshape(-1, 3)
inb = (lambda q: np.all((q >= box[:3]) & (q <= box[3:]), axis=-1)) if box else (lambda q: np.ones(q.shape[:-1], bool))
cmap = plt.get_cmap('tab20'); light = np.array([0.4, -0.5, 0.75]); light /= np.linalg.norm(light)
fig = plt.figure(figsize=(7 * len(views), 6.5))
for j, (el, az) in enumerate(views):
    ax = fig.add_subplot(1, len(views), j + 1, projection='3d')
    for i, f in enumerate(d['faces']):
        T = np.array(f['tri']).reshape(-1, 3); tri = P[T]
        # keep a triangle whose bounds overlap the box (a long triangle can span it with
        # every corner outside)
        tri = tri[np.all((tri.max(1) >= box[:3]) & (tri.min(1) <= box[3:]), axis=1)] if box else tri
        if not len(tri): continue
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None] + 1e-30
        sh = (0.55 + 0.45 * np.clip(n @ light, 0, 1))[:, None]
        col = np.array(cmap(i % 20)[:3]) * sh
        ax.add_collection3d(Poly3DCollection(tri, facecolors=col, edgecolors='none', alpha=0.95))
    for e in d['edges']:
        E = np.array(e['pts']).reshape(-1, 3); E = E[inb(E)] if box else E
        if len(E) > 1: ax.plot(E[:, 0], E[:, 1], E[:, 2], 'k-', lw=1.0)
    V = np.array(d['verts']); V = V[inb(V)] if box else V
    if len(V): ax.scatter(V[:, 0], V[:, 1], V[:, 2], c='red', s=8, depthshade=False)
    lo, hi = (np.array(box[:3]), np.array(box[3:])) if box else (P.min(0), P.max(0))
    c = (lo + hi) / 2; r = (hi - lo).max() / 2
    ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
    ax.view_init(el, az); ax.set_axis_off()
    ax.set_title(f"{len(d['faces'])} faces, {len(d['edges'])} edges, {len(d['verts'])} vertices, valid {d['valid']} (el {el:g}, az {az:g})", fontsize=9)
plt.tight_layout(); plt.savefig(a[1], dpi=110)
