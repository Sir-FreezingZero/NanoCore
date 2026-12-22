"""Render B-rep view data from tools/brep_view.mjs: every face its own colour, edges drawn
from their own curves (hidden parts left out), vertices as dots; optional box, which cuts
the part open (inner sides dark).
Orthographic, with a depth buffer: what is in front is decided per pixel, so a small face
on a large one is never painted over (drawing whole faces in depth order did that).
usage: python3 tools/brep_view.py data.json out.png [x0 y0 z0 x1 y1 z1] [--views el,az ...]"""
import json, sys, numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
a = [x for x in sys.argv[1:] if not x.startswith('--')]
views = [(25, -60), (55, 35)]
if '--views' in sys.argv:
    views = [tuple(map(float, v.split(','))) for v in sys.argv[sys.argv.index('--views') + 1:]]
    a = a[:len(a) - len(views)]
d = json.load(open(a[0])); box = np.array(list(map(float, a[2:8]))) if len(a) >= 8 else None
P = np.array(d['pos'], float).reshape(-1, 3)
cmap = plt.get_cmap('tab20')
lo, hi = (box[:3], box[3:]) if box is not None else (P.min(0), P.max(0))
c, r = (lo + hi) / 2, np.linalg.norm(hi - lo) / 2 * 1.03
N = 900
inb = (lambda q: np.all((q >= lo - 1e-9) & (q <= hi + 1e-9), axis=-1)) if box is not None else (lambda q: np.ones(q.shape[:-1], bool))
fig = plt.figure(figsize=(7 * len(views), 7.4))
for j, (el, az) in enumerate(views):
    e, z = np.radians(el), np.radians(az)
    w = np.array([np.cos(e) * np.cos(z), np.cos(e) * np.sin(z), np.sin(e)])      # to the eye
    x = np.array([-np.sin(z), np.cos(z), 0.0]); y = np.cross(w, x)
    M = np.array([x, y, w])
    scr = lambda q: np.concatenate([((q - c) @ M.T)[..., :2] * [1, -1] * (N / 2 / r) + N / 2, ((q - c) @ M.T)[..., 2:]], -1)
    light = M.T @ (np.array([-0.35, 0.55, 0.76]))
    img = np.ones((N, N, 3)); depth = np.full((N, N), -np.inf)
    for i, f in enumerate(d['faces']):
        tri = P[np.array(f['tri']).reshape(-1, 3)]
        n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]); n /= np.linalg.norm(n, axis=1)[:, None] + 1e-300
        S = scr(tri); base = np.array(cmap(i % 20)[:3])
        back = n @ w < 0
        sh = np.where(back, 0.30, 0.45 + 0.55 * np.clip(n @ light, 0, 1))
        for t, T, s in zip(S, tri, sh):
            x0, y0 = np.maximum(np.floor(t[:, :2].min(0)).astype(int), 0); x1, y1 = np.minimum(np.ceil(t[:, :2].max(0)).astype(int) + 1, N)
            if x0 >= x1 or y0 >= y1: continue
            A, B, C = t
            D = (B[0] - A[0]) * (C[1] - A[1]) - (B[1] - A[1]) * (C[0] - A[0])
            if abs(D) < 1e-12: continue
            X, Y = np.meshgrid(np.arange(x0, x1) + 0.5, np.arange(y0, y1) + 0.5)
            v = ((X - A[0]) * (C[1] - A[1]) - (Y - A[1]) * (C[0] - A[0])) / D
            u = ((B[0] - A[0]) * (Y - A[1]) - (B[1] - A[1]) * (X - A[0])) / D
            zz = A[2] + v * (B[2] - A[2]) + u * (C[2] - A[2])
            m = (v >= -1e-9) & (u >= -1e-9) & (u + v <= 1 + 1e-9) & (zz > depth[y0:y1, x0:x1])
            if box is not None and m.any():
                m &= inb(T[0] + v[..., None] * (T[1] - T[0]) + u[..., None] * (T[2] - T[0]))
            depth[y0:y1, x0:x1][m] = zz[m]; img[y0:y1, x0:x1][m] = base * s
    ax = fig.add_subplot(1, len(views), j + 1); ax.imshow(img, extent=(0, N, N, 0), interpolation='antialiased')
    # a point is seen when nothing around its pixel is nearer by more than the slope allows
    eps = 2.5 * 2 * r / N
    def seen(q, s):
        ix, iy = np.clip(s[:, 0].astype(int), 0, N - 1), np.clip(s[:, 1].astype(int), 0, N - 1)
        near = np.min([depth[np.clip(iy + b, 0, N - 1), np.clip(ix + a_, 0, N - 1)] for a_ in (-1, 0, 1) for b in (-1, 0, 1)], 0)
        return inb(q) & (s[:, 2] > near - eps)
    for ed in d['edges']:
        E = np.array(ed['pts'], float).reshape(-1, 3)
        if len(E) < 2: continue
        q = np.concatenate([E[k] + np.linspace(0, 1, m, endpoint=False)[:, None] * (E[k + 1] - E[k]) for k in range(len(E) - 1) for m in [max(2, int(np.linalg.norm(E[k + 1] - E[k]) * N / 2 / r / 3))]] + [E[-1:]])
        s = scr(q); o = seen(q, s); L = s[:, :2].copy(); L[~o] = np.nan
        ax.plot(L[:, 0], L[:, 1], 'k-', lw=1.0)
    V = np.array(d['verts'], float).reshape(-1, 3)
    if len(V):
        s = scr(V); o = seen(V, s); ax.scatter(s[o, 0], s[o, 1], c='red', s=8, zorder=3)
    ax.set_xlim(0, N); ax.set_ylim(N, 0); ax.set_axis_off()
    ax.set_title(f"{len(d['faces'])} faces, {len(d['edges'])} edges, {len(d['verts'])} vertices, valid {d['valid']} (el {el:g}, az {az:g})", fontsize=9)
plt.tight_layout(); plt.savefig(a[1], dpi=110)
