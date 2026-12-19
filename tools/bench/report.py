"""Summary of a benchmark run for COMPARISON.md: reads the JSON written by bench_nano.mjs,
bench_occt.py, extra_nano.mjs, extra_occt.py and rusage.py from one directory and prints
the tables (speed with tail latency, fidelity, files, memory, cold start, large files).
Usage: python3 report.py DIR"""
import json, os, statistics as S, sys, glob

D = sys.argv[1] if len(sys.argv) > 1 else '/tmp/kr/bench'
J = lambda f: json.load(open(os.path.join(D, f)))
n, o = J('nano.json'), J('occt.json')
ok = lambda r: 'error' not in r
both = [k for k in n if ok(n[k]) and k in o and ok(o[k])]
med = S.median


def q(xs, p):
    xs = sorted(xs); return xs[min(len(xs) - 1, int(p * len(xs)))]


print(f'parts: {len(n)}; both built {len(both)}; only Nano {sum(ok(n[k]) and not ok(o.get(k, {"error": 1})) for k in n)}; '
      f'only OCCT {sum(ok(o[k]) and not ok(n.get(k, {"error": 1})) for k in o)}')

print('\n## Speed (ms): median, p90 and max per kernel; ratio OCCT/Nano at the median of per-part ratios')
rows = {}
for k in both:
    for (a, ta), (b, tb) in zip(n[k]['steps'], o[k]['steps']):
        if a == b and a != 'base':
            rows.setdefault(a, []).append((ta, tb))
    for m, lab in [('save_ms', 'native save'), ('load_ms', 'native load'), ('step_write_ms', 'STEP write'), ('step_read_ms', 'STEP read'),
                   ('check_ms', 'validity check'), ('mesh_ms', 'mesh')]:
        rows.setdefault(lab, []).append((n[k][m], o[k][m]))
    rows.setdefault('mass (exact)', []).append((n[k]['mass_ms'], o[k]['mass_precise_ms']))
    rows.setdefault('mass (OCCT default)', []).append((n[k]['mass_ms'], o[k]['mass_ms']))
print('| Operation | Parts | Nano p50 / p90 / max | OCCT p50 / p90 / max | Nano is (median ratio) | Nano slower on |')
print('|---|---|---|---|---|---|')
for lab, v in sorted(rows.items(), key=lambda x: -len(x[1])):
    a = [x[0] for x in v]; b = [x[1] for x in v]; r = [y / x for x, y in v]
    f = lambda xs: f'{med(xs):.2f} / {q(xs, .9):.2f} / {max(xs):.1f}'
    print(f'| {lab} | {len(v)} | {f(a)} | {f(b)} | {med(r):.1f}x | {sum(x < 1 for x in r)} |')
tn = sum(t for k in both for _, t in n[k]['steps']); to = sum(t for k in both for _, t in o[k]['steps'])
print(f'build all {len(both)} parts: Nano {tn / 1e3:.2f} s, OCCT {to / 1e3:.2f} s')

print('\n## Fidelity')
g = lambda d, key: [d[k][key] for k in both if d[k].get(key) is not None]
for key, lab in [('mesh_vol_err', 'mesh volume error'), ('step_rt_vol_err', 'STEP round trip volume error'), ('max_tol', 'largest edge tolerance')]:
    a, b = g(n, key), g(o, key)
    print(f'{lab}: Nano median {med(a):.2g} max {max(a):.2g} | OCCT median {med(b):.2g} max {max(b):.2g}')
print('watertight meshes: Nano', sum(n[k]['mesh_free_edges'] == 0 for k in both), 'OCCT', sum(o[k]['mesh_free_edges'] == 0 for k in both),
      '| free edges total: Nano', sum(n[k]['mesh_free_edges'] for k in both), 'OCCT', sum(o[k]['mesh_free_edges'] for k in both))
print('triangles: Nano', sum(n[k]['tris'] for k in both), 'OCCT', sum(o[k]['tris'] for k in both))
print('STEP round trip valid: Nano', sum(bool(n[k]['step_rt_valid']) for k in both), 'OCCT', sum(bool(o[k]['step_rt_valid']) for k in both))
print('same bytes after queries (Nano: fresh rebuild; OCCT: after mesh + STEP write): Nano', sum(bool(n[k].get('deterministic')) for k in both),
      'OCCT', sum(bool(o[k].get('deterministic')) for k in both))
print('faces equal', sum(n[k]['faces'] == o[k]['faces'] for k in both), '| Nano fewer', sum(n[k]['faces'] < o[k]['faces'] for k in both),
      '| more', sum(n[k]['faces'] > o[k]['faces'] for k in both), '| total faces Nano', sum(n[k]['faces'] for k in both), 'OCCT', sum(o[k]['faces'] for k in both))
dv = sorted(abs(n[k]['volume'] - o[k]['volume']) / abs(o[k]['volume']) for k in both)
print('volume agreement: <=1e-7', sum(x <= 1e-7 for x in dv), '1e-7..1e-6', sum(1e-7 < x <= 1e-6 for x in dv), '1e-6..1e-5', sum(1e-6 < x <= 1e-5 for x in dv), '>1e-5', sum(x > 1e-5 for x in dv))

print('\n## Interop (each kernel reads the other\'s STEP files)')
for f, lab in [('x_nano_reads_occt.json', "Nano reads OCCT's"), ('x_occt_reads_nano.json', "OCCT reads Nano's")]:
    d = J(f); ks = [k for k in d if k in both]; e = [d[k]['vol_err'] for k in ks if 'vol_err' in d[k]]
    print(f"{lab}: {len(ks)} files, valid {sum(bool(d[k].get('valid')) for k in ks)}, volume vs writer median {med(e):.2g} max {max(e):.2g}, "
          f"read ms median {med([d[k]['ms'] for k in ks]):.2f}")

print('\n## Files')
for key, lab in [('step_bytes', 'STEP'), ('native_bytes', 'native')]:
    a = sum(n[k][key] for k in both)
    if key == 'native_bytes':
        b, b2 = sum(o[k]['binbrep_bytes'] for k in both), sum(o[k]['brep_bytes'] for k in both)
        r = [n[k][key] / o[k]['binbrep_bytes'] for k in both]
        print(f'{lab}: Nano {a / 1e6:.2f} MB; OCCT binary {b / 1e6:.2f} MB, text {b2 / 1e6:.2f} MB; Nano/OCCT binary median {med(r):.2f}, smaller on {sum(x < 1 for x in r)}')
    else:
        b = sum(o[k][key] for k in both); r = [n[k][key] / o[k][key] for k in both]
        print(f'{lab}: Nano {a / 1e6:.2f} MB, OCCT {b / 1e6:.2f} MB; median ratio {med(r):.2f}, smaller on {sum(x < 1 for x in r)}')

print('\n## Process (rusage)')
for side in ['nano', 'occt']:
    p = os.path.join(D, f'ru_{side}.json')
    if os.path.exists(p):
        print(side, open(p).read().strip())
for side in ['nano', 'occt']:
    c = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(D, f'cold_{side}_*.json'))) if os.path.getsize(f)]
    ru = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(D, f'ru_cold_{side}_*.json')))]
    if c:
        print(f'cold start {side}: library load median {med([x["load_ms"] for x in c]):.1f} ms, first box {med([x["first_box_ms"] for x in c]):.2f} ms, '
              f'whole process wall {med([x["wall_s"] for x in ru]) if ru and "wall_s" in ru[0] else ru[:1]}')
print('kernel working memory (Nano): typical', med([n[k]['peak'] for k in both]) / 1e6, 'MB, largest', max(n[k]['peak'] for k in n if ok(n[k])) / 1e6, 'MB')

print('\n## Large STEP files')
for m in ['KR600_R2830-4', 'RC_Buggy_2_front_suspension']:
    for side in ['nano', 'occt']:
        p = os.path.join(D, f'big_{side}_{m}.json'); r = os.path.join(D, f'ru_big_{side}_{m}.json')
        if os.path.exists(p) and os.path.getsize(p):
            print(m, side, open(p).read().strip(), '|', open(r).read().strip() if os.path.exists(r) else '')
