import json, sys, numpy as np
from PIL import Image, ImageDraw
from scipy.ndimage import binary_dilation
n = json.load(open(sys.argv[1])); o = json.load(open(sys.argv[2])); N = 400
res = []
for k in n:
    if k not in o: continue
    for v in ['front', 'top', 'iso']:
        a, b = n[k].get(v), o[k].get(v)
        if not a or not b or 'error' in a: res.append((k, v, None, None)); continue
        pts = [p for side in (a, b) for kk in ('vis', 'hid') for l in side[kk] for p in l]
        if not pts: continue
        P = np.array(pts); lo, hi = P.min(0), P.max(0); sc = (N - 10) / max((hi - lo).max(), 1e-9)
        def ras(ls):
            im = Image.new('1', (N, N), 0); d = ImageDraw.Draw(im)
            for l in ls:
                if len(l) >= 2: d.line([((x - lo[0]) * sc + 5, N - 5 - (y - lo[1]) * sc) for x, y in l], fill=1, width=1)
            return np.array(im)
        va, vb = ras(a['vis']), ras(b['vis']); ha, hb = ras(a['hid']), ras(b['hid'])
        st = np.ones((3, 3), bool)
        ha &= ~binary_dilation(va, st, 2); hb &= ~binary_dilation(vb, st, 2)
        def agree(x, y):
            u = x | y
            if u.sum() == 0: return 1.0
            miss = (x & ~binary_dilation(y, st)) | (y & ~binary_dilation(x, st))
            return 1 - miss.sum() / u.sum()
        res.append((k, v, agree(va, vb), agree(ha, hb)))
ok = [r for r in res if r[2] is not None]
for th in [0.99, 0.95, 0.9]:
    print(f'visible agree >= {th}: {sum(r[2] >= th for r in ok)}/{len(ok)}   hidden agree >= {th}: {sum(r[3] >= th for r in ok)}/{len(ok)}')
print('errors', [r[:2] for r in res if r[2] is None])
for r in sorted(ok, key=lambda r: min(r[2], r[3]))[:int(sys.argv[3]) if len(sys.argv) > 3 else 20]: print(r[0][:30].ljust(30), r[1].ljust(5), 'vis %.3f hid %.3f' % (r[2], r[3]))
