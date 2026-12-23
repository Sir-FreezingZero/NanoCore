"""Results of tools/regress.sh against the recorded ones. Usage: regress.py OUTDIR RECORDS [--accept]"""
import json, os, sys

out, records = sys.argv[1:3]


def brief(v):
    """What is recorded of one part: its error, or validity, faces, volume and area."""
    return v["error"] if "error" in v else [v["valid"], v["faces"], v["volume"], v["area"]]


def same(new, old):
    if isinstance(new, str) or isinstance(old, str):
        # (which entity an error names is no matter)
        return isinstance(new, str) and isinstance(old, str)
    return new[:2] == old[:2] and abs(new[2] - old[2]) <= 1e-9 * abs(old[2]) + 1e-9 and abs(new[3] - old[3]) <= 1e-8 * abs(old[3])


old = json.load(open(records)) if os.path.exists(records) else {}
new = {}
for line in open(os.path.join(out, "sets")):
    name = line.split()[0]
    values = json.load(open(os.path.join(out, name, "values.json")))
    new[name] = {part: brief(v) for part, v in values.items()}
differ = 0
for name, parts in new.items():
    was = old.get(name, {})
    bad = [p for p in sorted(set(parts) | set(was)) if p not in parts or p not in was or not same(parts[p], was[p])]
    for p in bad:
        print(p, "NEW", parts.get(p, "missing"), "| OLD", was.get(p, "missing"))
    print(f"== {name}: {len(parts) - len([p for p in bad if p in parts])} same")
    differ += len(bad)
if "--accept" in sys.argv:
    json.dump(new, open(records, "w"), separators=(",", ":"))
    print("recorded")
print("differ:", differ)
