#!/usr/bin/env python3
"""Compares DIR/occt.json with DIR/nano.json (tools/bench/edge_*). Usage: edge_report.py DIR [-v]"""
import collections, json, sys
d = sys.argv[1]
O, N = json.load(open(d + "/occt.json")), json.load(open(d + "/" + (sys.argv[3] if len(sys.argv) > 3 else "nano.json")))
T, L, D = collections.defaultdict(collections.Counter), [], []
for p, x in O.items():
    if p not in N:
        continue
    if N[p].get("error"):
        print("import", p, N[p]["error"])
    for i, (o, n) in enumerate(zip(x["tries"], N[p]["tries"])):
        a, b = bool(o.get("valid")), bool(n.get("valid"))
        k = "both" if a and b else "only OCCT" if a else "only Nano" if b else "neither"
        T[o["kind"]][k] += 1
        if k == "both":
            r = abs(o["volume"] - n["volume"]) / abs(o["volume"] - x["volume"])
            T[o["kind"]]["agree" if r < 1e-3 else "differ"] += 1
            if r >= 1e-3:
                D.append((p, i, o["kind"], "%.4f" % x["volume"], "OCCT %+.4f" % (o["volume"] - x["volume"]), "Nano %+.4f" % (n["volume"] - x["volume"])))
        if k == "only OCCT":
            L.append((n.get("error", "INVALID"), p, i, o["kind"], [round(c, 2) for c in o["at"]], round(o["size"], 2), "%+.4f" % (o["volume"] - x["volume"])))
        if "volume" in n and not n["valid"]:
            print("INVALID", p, i, o["kind"], n)
for k, c in T.items():
    print(k.ljust(8), dict(c))
if "-v" in sys.argv:
    for x in sorted(L, key=str):
        print("only OCCT:", *x)
    for x in D:
        print("differ:", *x)
