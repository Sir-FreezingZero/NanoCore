#!/usr/bin/env python3
"""Adds OCCT's edge tolerances (average and maximum) of every model to
tests/models/reference.json (fields tol_avg, tol_max). They bound how precisely the
model's geometry is defined, for tolerance-aware comparisons."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from occt_ref import read_step, ROOT
from OCP.ShapeAnalysis import ShapeAnalysis_ShapeTolerance
from OCP.TopAbs import TopAbs_EDGE
p = os.path.join(ROOT, "tests/models/reference.json")
ref = json.load(open(p))
for k, v in ref.items():
    if v.get("status") != "ok" or v.get("edges", 0) == 0:
        continue
    s = read_step(os.path.join(ROOT, "tests/models", k))
    t = ShapeAnalysis_ShapeTolerance()
    v["tol_avg"] = t.Tolerance(s, 0, TopAbs_EDGE)
    v["tol_max"] = t.Tolerance(s, 1, TopAbs_EDGE)
    print(k, v["tol_avg"], v["tol_max"], flush=True)
json.dump(ref, open(p, "w"), indent=1)
