#!/usr/bin/env python3
"""Random test parts in the tests/parts/parts.json step language, for differential
testing against OCCT (tools/fuzz_run.mjs builds them with the kernel, tools/occt_parts.py
--defs/--dir compares). Deterministic for a seed.

Two flavours, alternating:
  grid  sizes and positions on a 2.5 mm grid, axes along X/Y/Z: coincident faces,
        shared edges, tangent cylinders and touching tools are frequent (the hard cases)
  free  arbitrary sizes, positions and axis directions (the generic cases)
Steps: a base box, then 2-5 Booleans (cut 55%, fuse 35%, common 10%) with a box,
cylinder, cone, sphere, torus or prism placed to meet the current bounding box;
with --blends, also fillets / chamfers on edges picked in a random region, hollow
and mirror steps.
Usage: tools/fuzz_gen.py SEED COUNT OUT.json [--blends] [--no-torus]
"""
import json, math, random, sys

NOTORUS = False
AX = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


def gen(rng, grid, blends):
    q = (lambda x: round(x / 2.5) * 2.5) if grid else (lambda x: round(x, 4))
    qs = (lambda lo, hi: max(2.5, q(rng.uniform(lo, hi)))) if grid else (lambda lo, hi: round(rng.uniform(lo, hi), 4))
    def axis():
        if grid or rng.random() < 0.6:
            return list(rng.choice(AX))
        v = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(c * c for c in v))
        return [round(c / n, 6) for c in v]
    bx = [qs(10, 40), qs(10, 40), qs(10, 40)]
    lo, hi = [0.0, 0.0, 0.0], list(bx)
    steps = [["base", ["box", bx[0], bx[1], bx[2], [0, 0, 0]]]]
    def point(m=0.0):
        return [q(rng.uniform(lo[i] - m, hi[i] + m)) for i in range(3)]
    def tool():
        k = rng.choice([x for x in ["box", "box", "cyl", "cyl", "cone", "sphere", "torus", "prism"] if not (NOTORUS and x == "torus")])
        size = max(hi[i] - lo[i] for i in range(3))
        if k == "box":
            d = [qs(2.5, size * 0.8) for _ in range(3)]
            o = point(2.5)
            o = [o[i] - (d[i] / 2 if rng.random() < 0.5 else 0) for i in range(3)]
            return ["box", d[0], d[1], d[2], [q(c) for c in o]]
        if k == "cyl":
            a = axis()
            r, h = qs(1, size * 0.3), qs(5, size * 1.5)
            c = point()
            o = [q(c[i] - a[i] * h / 2) if rng.random() < 0.7 else c[i] for i in range(3)]
            return ["cyl", r, h, o, a]
        if k == "cone":
            a = axis()
            r1, r2, h = qs(1, size * 0.3), (0 if rng.random() < 0.3 else qs(1, size * 0.3)), qs(5, size)
            if r1 == r2:
                r2 = r1 / 2
            return ["cone", r1, r2, h, point(), a]
        if k == "sphere":
            return ["sphere", qs(1, size * 0.4), point(2.5)]
        if k == "torus":
            r = qs(1, size * 0.1)
            return ["torus", max(qs(2, size * 0.4), 2 * r), r, point(), axis()]
        # prism: a triangle or quad in a coordinate plane, extruded along the third axis
        a = rng.choice([0, 1, 2])
        u, v = [i for i in range(3) if i != a]
        c = point()
        n = rng.choice([3, 4])
        rad = qs(2.5, size * 0.4)
        pts = []
        for j in range(n):
            t = 2 * math.pi * j / n + (0 if grid else rng.uniform(0, 1))
            p = list(c)
            p[u] = q(c[u] + rad * math.cos(t))
            p[v] = q(c[v] + rad * math.sin(t))
            pts.append(p)
        if len({tuple(p) for p in pts}) < n:
            return ["sphere", qs(1, size * 0.4), point(2.5)]
        d = [0.0, 0.0, 0.0]
        d[a] = qs(5, size)
        return ["prism", pts, d]
    for _ in range(rng.randint(2, 5)):
        op = rng.choices(["cut", "fuse", "common"], [55, 35, 10])[0]
        t = tool()
        if op == "common":
            # a common with a small tool leaves little: use a big box or sphere
            t = ["box", q(bx[0] * 0.8), q(bx[1] * 0.9), q(bx[2] * 1.2), [q(bx[0] * 0.1), q(-bx[1] * 0.1), q(-bx[2] * 0.1)]] if rng.random() < 0.5 else ["sphere", q(max(bx) * 0.7), [q(bx[0] / 2), q(bx[1] / 2), q(bx[2] / 2)]]
        steps.append([op, t])
        if op == "fuse":
            # keep a rough bounding box of the part for placing tools
            for i in range(3):
                lo[i] = min(lo[i], lo[i] - 0)
        if blends and rng.random() < 0.35:
            kind = rng.choice(["fillet", "chamfer", "fillet", "hollow", "mirror"])
            if kind in ("fillet", "chamfer"):
                c = point()
                w = [qs(2.5, (hi[i] - lo[i])) for i in range(3)]
                region = [q(c[i] - w[i] / 2) for i in range(3)] + [q(c[i] + w[i] / 2) for i in range(3)]
                steps.append([kind, {"in": region, "optional": True}, rng.choice([0.5, 1, 1.5, 2])])
            elif kind == "hollow":
                z = hi[2] if rng.random() < 0.5 else lo[2]
                steps.append(["hollow", {"in": [lo[0] - 1, lo[1] - 1, z - 0.01, hi[0] + 1, hi[1] + 1, z + 0.01], "optional": True}, rng.choice([0.5, 1])])
            else:
                steps.append(["mirror", [0, 0, 0], list(rng.choice(AX[::2]))])
    return steps


def main():
    seed, count, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    blends = "--blends" in sys.argv
    global NOTORUS
    NOTORUS = "--no-torus" in sys.argv
    rng = random.Random(seed)
    defs = []
    for i in range(count):
        grid = i % 2 == 0
        defs.append({"name": f"f{seed}_{i}", "kind": "grid" if grid else "free", "desc": "", "steps": gen(rng, grid, blends)})
    json.dump(defs, open(out, "w"), indent=0)


main()
