#!/usr/bin/env python3
"""Real models from public projects, read, cut, written and meshed (nothing of them is kept
in this repository: they belong to their projects). What earlier runs found is in NOTES.md.

usage: python3 tools/real_models.py FOLDER [--accept]
FOLDER holds clones of the projects (made if missing; about 2 GB) and is where results go.
Reports, against the values recorded in tests/baselines/real.json:
  read     solids, faces left out, validity and volume of every solid
  cut      each file's largest valid solid of up to 400 faces at nine planes: the two parts'
           volumes add up to the whole, and grow with the height
  write    every solid read back from its own STEP file: same volume, same validity
  mesh     sides of triangles without a neighbour
"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = ["AngelLM/Thor", "Appiko/3D_models", "adafruit/Adafruit_CAD_Parts",
           "MeshOS-AI/engineering-design-models", "prusa3d/Original-Prusa-MINI", "snt-arg/smapper"]
RECORD = os.path.join(HERE, "..", "tests", "baselines", "real.json")


def models(folder):
    """The STEP files recorded (all up to 10 MB in a first run): name -> path."""
    out = {}
    for s in SOURCES:
        at = os.path.join(folder, s.replace("/", "_"))
        if not os.path.isdir(at):
            subprocess.run(["git", "clone", "-q", "--depth", "1", f"https://github.com/{s}", at], check=True)
        for d, _, files in os.walk(at):
            for f in files:
                p = os.path.join(d, f)
                if f.lower().endswith((".step", ".stp")) and 2000 < os.path.getsize(p) < 10e6:
                    out[os.path.relpath(p, folder)] = p
    return out


def one(item):
    name, path = item
    try:
        r = subprocess.run(["node", os.path.join(HERE, "real_models.mjs"), path], capture_output=True, text=True, timeout=600)
        return name, json.loads(r.stdout)
    except subprocess.TimeoutExpired:
        return name, {"error": "more than 600 s"}
    except ValueError:
        return name, {"error": r.stderr[-200:]}


def main():
    folder, accept = sys.argv[1], "--accept" in sys.argv
    old = json.load(open(RECORD)) if os.path.exists(RECORD) else {}
    found = models(folder)
    if old and "--all" not in sys.argv:
        found = {k: v for k, v in found.items() if k in old}
    with ThreadPoolExecutor(2) as pool:
        new = dict(pool.map(one, sorted(found.items())))
    json.dump(new, open(os.path.join(folder, "results.json"), "w"), indent=0)
    n = 0
    for k, r in new.items():
        if r != old.get(k):
            n += 1
            print(k, *(f"\n   {f}: {old.get(k, {}).get(f)} -> {r.get(f)}" for f in sorted(set(r) | set(old.get(k, {}))) if r.get(f) != old.get(k, {}).get(f)))
    print(f"{len(new)} files, {n} differ from the record")
    if accept:
        json.dump(new, open(RECORD, "w"), indent=0)


if __name__ == "__main__":
    main()
