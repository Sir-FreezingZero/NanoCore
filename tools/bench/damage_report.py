"""usage: damage_report.py stepdir nano.json occt.json [-v kind]: parts got back (valid, one
solid or as many as before, volume within 1e-3 of the undamaged part's) per kind of damage"""
import json, sys, collections
truth = json.load(open(sys.argv[1])); N, O = json.load(open(sys.argv[2])), json.load(open(sys.argv[3]))
def ok(r, v, w): c = r.get(w); return bool(c and c['valid'] and abs(c['volume'] - v) <= 1e-3 * abs(v))
T = collections.defaultdict(lambda: [0] * 6); lost = collections.defaultdict(list)
for n in sorted(N):
    part, kind = n.split('~'); v = truth[part]; t = T[kind]; t[0] += 1
    a, b = ok(N[n], v, 'read'), ok(N[n], v, 'read') or ok(N[n], v, 'repair'); c, d = ok(O[n], v, 'read'), ok(O[n], v, 'read') or ok(O[n], v, 'repair')
    t[1] += a; t[2] += b; t[3] += c; t[4] += d
    if d and not b: t[5] += 1
    if not b: lost[kind].append((part, d, N[n], O[n]))
print('%-20s %5s | %9s %9s | %9s %9s | only OCCT' % ('damage', 'cases', 'N import', 'N repair', 'O read', 'O repair'))
S = [0] * 6
for k, t in sorted(T.items()): print('%-20s %5d | %9d %9d | %9d %9d | %d' % (k, *t)); S = [x + y for x, y in zip(S, t)]
print('%-20s %5d | %9d %9d | %9d %9d | %d' % ('TOTAL', *S))
if '-v' in sys.argv:
    for p, d, a, b in lost[sys.argv[sys.argv.index('-v') + 1]]: print(p, 'OCCT ok' if d else '', truth[p], {k: a[k] for k in a if k != 'ms'}, '' if d else b)
