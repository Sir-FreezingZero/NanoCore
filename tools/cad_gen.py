#!/usr/bin/env python3
"""Random parts the way parts are drawn in a CAD program, in the step language of
tests/parts/parts.mjs: a base from a sketch (rounded plate, L or U profile, slot, turned
shaft or flange, tapered block), then features placed on it (pockets, bosses, holes,
counterbores, countersinks, patterns, slots, ribs, cross holes, pipes), then drafts,
fillets, chamfers and shells. Sizes on a 0.5 mm grid. Deterministic for a seed; built with
tools/fuzz_run.mjs and compared with OCCT by tools/occt_fuzz.py.
--plain leaves the finishing (drafts, fillets, chamfers, shells) out: base parts for the
edge sweep of tools/bench/edge_occt.py.
Usage: tools/cad_gen.py SEED COUNT OUT.json [--plain]
"""
import json, math, random, sys

H = math.sqrt(0.5)
PLAIN = "--plain" in sys.argv


def rrect(x0, y0, x1, y1, r, z):
    """rounded rectangle at height z: (start, segments)"""
    p = lambda x, y: [round(x, 9), round(y, 9), z]
    if r <= 0:
        return p(x0, y0), [["l", p(x1, y0)], ["l", p(x1, y1)], ["l", p(x0, y1)], ["l", p(x0, y0)]]
    k = r * (1 - H)
    segs = []
    if x1 - x0 > 2 * r + 1e-9:
        segs.append(["l", p(x1 - r, y0)])
    segs.append(["a", p(x1 - k, y0 + k), p(x1, y0 + r)])
    if y1 - y0 > 2 * r + 1e-9:
        segs.append(["l", p(x1, y1 - r)])
    segs.append(["a", p(x1 - k, y1 - k), p(x1 - r, y1)])
    if x1 - x0 > 2 * r + 1e-9:
        segs.append(["l", p(x0 + r, y1)])
    segs.append(["a", p(x0 + k, y1 - k), p(x0, y1 - r)])
    if y1 - y0 > 2 * r + 1e-9:
        segs.append(["l", p(x0, y0 + r)])
    segs.append(["a", p(x0 + k, y0 + k), p(x0 + r, y0)])
    return p(x0 + r, y0), segs


def poly(pts):
    return pts[0], [["l", q] for q in pts[1:] + pts[:1]]


def gen(rng):
    q = lambda lo, hi: round(rng.uniform(lo, hi) * 2) / 2
    steps, kind = [], rng.choices(["plate", "L", "U", "slot", "turned", "taper"], [35, 15, 10, 8, 20, 12])[0]
    X, Y, Z = q(30, 80), q(24, 60), q(6, 30)
    round_part = kind == "turned"
    if kind == "plate":
        s, g = rrect(0, 0, X, Y, rng.choice([0, 0, 3, 5, 8]), 0)
        steps.append(["base", ["extrude", s, g, [0, 0, Z]]])
    elif kind in ("L", "U"):
        Z, t = q(20, 45), q(4, 9)
        P = [[0, 0, 0], [X, 0, 0], [X, 0, t], [t, 0, t], [t, 0, Z], [0, 0, Z]] if kind == "L" else [[0, 0, 0], [X, 0, 0], [X, 0, Z], [X - t, 0, Z], [X - t, 0, t], [t, 0, t], [t, 0, Z], [0, 0, Z]]
        s, g = poly(P)
        steps.append(["base", ["extrude", s, g, [0, Y, 0]]])
    elif kind == "slot":
        Y = q(16, 30)
        s, g = rrect(0, 0, X, Y, Y / 2, 0)
        steps.append(["base", ["extrude", s, g, [0, 0, Z]]])
    elif kind == "taper":
        d = rng.choice([1, 2, 3, 5])
        steps.append(["base", ["loft", [[[0, 0, 0], [X, 0, 0], [X, Y, 0], [0, Y, 0]], [[d, d, Z], [X - d, d, Z], [X - d, Y - d, Z], [d, Y - d, Z]]], True]])
    else:
        # half section in the XZ plane, about Z
        r, z, P = q(12, 28), 0.0, [[0, 0, 0]]
        R = r
        for i in range(rng.randint(1, 4)):
            h = q(4, 18)
            P += [[r, 0, z], [r, 0, z + h]]
            z += h
            r = max(4.0, r - q(2, 8)) if rng.random() < 0.75 else r + q(1, 4)
            if P[-1][0] == r:
                r -= 1
            R = max(R, P[-1][0])
        P.append([0, 0, z])
        s, g = poly(P)
        if rng.random() < 0.3:
            # a round groove or domed end: an arc in the last wall
            a, b = P[-3], P[-2]
            m = [a[0] - min(1.5, (b[2] - a[2]) / 3), 0, (a[2] + b[2]) / 2]
            g[len(P) - 3] = ["a", m, b]
        steps.append(["base", ["turn", s, g, [0, 0, 0], [0, 0, 1], 2 * math.pi]])
        X = Y = 2 * R
        Z = z
    cx, cy = (0.0, 0.0) if round_part else (X / 2, Y / 2)
    x0, y0 = cx - X / 2, cy - Y / 2
    x1, y1 = x0 + X, y0 + Y
    top, zb = Z, 0.0
    m = 4.0
    px = lambda e=0.0: q(x0 + m + e, max(x0 + m + e, x1 - m - e))
    py = lambda e=0.0: q(y0 + m + e, max(y0 + m + e, y1 - m - e))
    floor = q(4, 9) if kind in ("L", "U") else top
    if kind in ("L", "U"):
        floor = steps[0][1][2][1][1][2]
    for _ in range(rng.randint(2, 6)):
        f = rng.choices(["hole", "cbore", "csink", "pocket", "boss", "ring", "grid", "polar", "groove", "rib", "cross", "pipe", "ballcut", "turncut"],
                        [14, 9, 6, 16, 12, 5, 7, 6, 8, 6, 9, 4, 3, 4])[0]
        if round_part and f in ("grid", "rib", "groove") and rng.random() < 0.6:
            f = "polar"
        if f == "hole":
            r, x, y = q(1.5, 5), px(), py()
            steps.append(["cut", ["cyl", r, top + 2, [x, y, -1]]] if rng.random() < 0.6 else ["cut", ["cyl", r, floor * 0.6 + 1, [x, y, round(floor * 0.4, 6)]]])
        elif f == "cbore":
            r, x, y, t = q(1.5, 3), px(), py(), floor
            steps.append(["cut", [["cyl", r, top + 2, [x, y, -1]], ["cyl", r + q(1, 3), top, [x, y, round(t - min(t / 2, 3), 6)]]]])
        elif f == "csink":
            r, x, y, t = q(1.5, 3), px(), py(), floor
            steps.append(["cut", [["cyl", r, top + 2, [x, y, -1]], ["cone", r, r + 2, 2, [x, y, t - 2]]]])
        elif f == "pocket":
            w, h = q(6, max(7, X * 0.5)), q(6, max(7, Y * 0.5))
            x, y, d = px(), py(), rng.choice([0.3, 0.5, 0.7, 1.2])
            r = rng.choice([0, 1, 2, 3])
            r = min(r, w / 2, h / 2)
            z = round(floor * (1 - d), 6)
            s, g = rrect(x - w / 2, y - h / 2, x + w / 2, y + h / 2, r, z)
            steps.append(["cut", ["extrude", s, g, [0, 0, round(top - z + 1, 6)]]])
        elif f == "boss":
            x, y, h = px(), py(), q(3, 15)
            if rng.random() < 0.6:
                steps.append(["fuse", ["cyl", q(2, 7), h + floor / 2, [x, y, floor / 2]]])
            else:
                w, l = q(5, 15), q(5, 15)
                s, g = rrect(x - w / 2, y - l / 2, x + w / 2, y + l / 2, rng.choice([0, 1, 2]), floor / 2)
                steps.append(["fuse", ["extrude", s, g, [0, 0, h + floor / 2]]])
        elif f == "ring":
            x, y, r, h = px(), py(), q(3, 7), q(4, 12)
            steps.append(["fuse", ["cyl", r, h + floor / 2, [x, y, floor / 2]]])
            steps.append(["cut", ["cyl", r - 1.5, h, [x, y, floor]]])
        elif f == "grid":
            nx, ny, r = rng.randint(2, 4), rng.randint(1, 3), q(1, 2.5)
            sx, sy = round((X - 12) / max(1, nx - 1), 6), round((Y - 12) / max(1, ny - 1), 6)
            steps.append(["cut", ["grid", [nx, ny], [sx, sy], ["cyl", r, top + 2, [x0 + 6, y0 + 6, -1]]]])
        elif f == "polar":
            n, r = rng.randint(3, 8), q(1, 3)
            R = q(5, min(X, Y) / 2 - 3) if min(X, Y) / 2 - 3 > 5 else 5
            steps.append(["cut", ["polar", n, round(2 * math.pi / n, 12), [cx, cy, 0], [0, 0, 1], ["cyl", r, top + 2, [cx + R, cy, -1]]]])
        elif f == "groove":
            w, d = q(2, 6), q(1, max(1.5, floor * 0.5))
            if rng.random() < 0.5:
                steps.append(["cut", ["box", X + 2, w, top, [x0 - 1, py() - w / 2, floor - d]]])
            else:
                steps.append(["cut", ["box", w, Y + 2, top, [px() - w / 2, y0 - 1, floor - d]]])
        elif f == "rib":
            t, l, h, x, y = q(2, 4), q(8, 20), q(5, 15), px(), py()
            steps.append(["fuse", ["prism", [[x, y - t / 2, floor - 1], [x + l, y - t / 2, floor - 1], [x, y - t / 2, floor + h]], [0, t, 0]]])
        elif f == "cross":
            r = min(q(1.5, 4), max(1.0, floor / 2 - 1))
            z = round(floor / 2, 6)
            steps.append(["cut", ["cyl", r, X + 2, [x0 - 1, py(), z], [1, 0, 0]] if rng.random() < 0.5 else ["cyl", r, Y + 2, [px(), y0 - 1, z], [0, 1, 0]]])
        elif f == "pipe":
            # up out of the top, a quarter bend, along X
            r, b, x, y, h = q(1.5, 3), q(5, 8), px(), py(), q(6, 12)
            z = floor - 2
            steps.append([rng.choice(["fuse", "fuse", "cut"]), ["sweep", r, [0, 0, 1], [x, y, z], [["l", [x, y, z + h]], ["a", [round(x + b * (1 - H), 9), y, round(z + h + b * H, 9)], [x + b, y, z + h + b]], ["l", [x + b + 8, y, z + h + b]]]]])
        elif f == "ballcut":
            steps.append(["cut", ["sphere", q(3, 9), [px(), py(), floor + rng.choice([0, 1, 2])]]])
        elif f == "turncut":
            a, b = q(2, 4), q(1, 3)
            x, y = px(), py()
            steps.append(["cut", ["turn", [x, y, floor - b - 2], [["l", [x + a, y, floor - b - 2]], ["a", [round(x + a + b * H, 9), y, round(floor - b - 2 + b * (1 - H), 9)], [x + a + b, y, floor - 2]], ["l", [x + a + b, y, top + 1]], ["l", [x, y, top + 1]], ["l", [x, y, floor - b - 2]]], [x, y, 0], [0, 0, 1], 2 * math.pi]])
    if PLAIN:
        return kind, steps
    # finishing
    zmax = top + 16
    box = [x0 - 20, y0 - 20, zb - 1, x1 + 40, y1 + 20, zmax + 20]
    if kind == "plate" and rng.random() < 0.12:
        steps.insert(1, ["draft", {"in": [[x0 + a, y0 + b, -0.1, x1 + c, y1 + d, top + 0.1] for a, b, c, d in ((-1, -1, 1, 0.01 - Y), (-1, Y - 0.01, 1, 1), (-1, -1, 0.01 - X, 1), (X - 0.01, -1, 1, 1), (-1, -1, 8.1 - X, 8.1 - Y), (X - 8.1, -1, 1, 8.1 - Y), (X - 8.1, Y - 8.1, 1, 1), (-1, Y - 8.1, 8.1 - X, 1))], "minExtent": top}, round(math.radians(rng.choice([2, 5])), 9), [0, 0, 1], [0, 0, 0]])
    for _ in range(rng.choices([0, 1, 2, 3], [15, 40, 30, 15])[0]):
        k = rng.choices(["fillet", "chamfer", "hollow"], [60, 25, 15])[0]
        r = rng.choice([0.5, 0.5, 1, 1, 1.5, 2])
        w = rng.choice(["top", "bottom", "region", "vertical", "tiny"])
        if k == "hollow":
            z = zb if rng.random() < 0.6 else top
            steps.append(["hollow", {"in": [x0 - 1, y0 - 1, z - 0.01, x1 + 1, y1 + 1, z + 0.01], "optional": True}, rng.choice([1, 1.5, 2])])
            continue
        if w == "top":
            sel = [x0 - 1, y0 - 1, floor - 0.01, x1 + 1, y1 + 1, floor + 0.01]
        elif w == "bottom":
            sel = [x0 - 1, y0 - 1, -0.01, x1 + 1, y1 + 1, 0.01]
        elif w == "vertical":
            c = rng.choice([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
            sel = [c[0] - 0.01, c[1] - 0.01, -1, c[0] + 0.01, c[1] + 0.01, zmax]
        elif w == "region":
            a, b = px(), py()
            sel = [a - X / 3, b - Y / 3, -1, a + X / 3, b + Y / 3, zmax]
        else:
            a, b = px(), py()
            sel = [a - 8, b - 8, floor - 0.01, a + 8, b + 8, zmax]
        steps.append([k, {"in": [round(c, 6) for c in sel], "optional": True}, r])
    return kind, steps


def main():
    seed, count, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    rng = random.Random(seed)
    defs = []
    for i in range(count):
        kind, steps = gen(rng)
        defs.append({"name": f"c{seed}_{i}", "kind": kind, "desc": "", "steps": steps})
    json.dump(defs, open(out, "w"), indent=0)


main()
