#!/usr/bin/env python3
"""Release size report.

Builds the shipped package (tools/build.sh), measures every shipped file in bytes
(uncompressed, decimal limit 1,000,000), and attributes wasm code to kernel modules.

Attribution: dist/nano.names.wasm is the code with names before tools/share.mjs. Each
function's bytes (including everything inlined into it) count toward the module named
in its path (budget.json module_map); exported nk_* functions are mapped through
export_map. core/alloc functions, the allocator and non-code sections are runtime.
The module figures are scaled to the shipped code section, so they add up to the shipped
size (a module with much repeated code is in truth a little smaller than its figure).

Usage: tools/size.py [label] [--no-build]
Writes reports/size-<label>.txt and appends to reports/size-history.json.
Exit status 1 if the package is at or over the hard limit.
"""
import gzip, json, os, re, subprocess, sys, datetime

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LIMIT, TARGET = 1_000_000, 900_000
SHIPPED = ["dist/nano.wasm", "dist/nano.js"]
DWARF = "/usr/lib/llvm-18/bin/llvm-dwarfdump"


def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, cwd=ROOT, capture_output=True, text=True, **kw).stdout


def wasm_sections(path):
    """Return {section name: size} for a wasm binary."""
    b = open(path, "rb").read()
    i, out = 8, {}
    names = {0: "custom", 1: "type", 2: "import", 3: "function", 4: "table", 5: "memory", 6: "global",
             7: "export", 8: "start", 9: "elem", 10: "code", 11: "data", 12: "datacount"}
    while i < len(b):
        sid = b[i]; i += 1
        n, s = 0, 0
        while True:
            c = b[i]; i += 1
            n |= (c & 0x7F) << s; s += 7
            if c < 0x80:
                break
        out[names.get(sid, str(sid))] = out.get(names.get(sid, str(sid)), 0) + n + 1 + ((n.bit_length() + 6) // 7 or 1)
        i += n
    return out


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    label = args[0] if args else "latest"
    if "--no-build" not in sys.argv:
        subprocess.run([os.path.join(ROOT, "tools/build.sh")], check=True)
    budget = json.load(open(os.path.join(ROOT, "tools/budget.json")))
    files = {f: os.path.getsize(os.path.join(ROOT, f)) for f in SHIPPED}
    total = sum(files.values())
    gz = {f: len(gzip.compress(open(os.path.join(ROOT, f), "rb").read(), 9)) for f in SHIPPED}
    secs = wasm_sections(os.path.join(ROOT, "dist/nano.wasm"))
    code = secs.get("code", 0)
    tw = json.loads(sh("twiggy top -n 100000 -f json dist/nano.names.wasm"))
    mod_line, exp_map = budget["module_map"], budget.get("export_map", {})
    attr = {}
    for it in tw:
        name = it["name"]
        if "subsection" in name or name.startswith("custom section") or name.startswith('"'):
            continue
        m = re.search(r"nano_kernel\[[0-9a-f]+\]::(\w+)", name)
        if name.startswith("nk_"):
            line = exp_map.get(name, "api")
        elif m:
            line = mod_line.get(m.group(1), "runtime")
        else:
            line = "runtime"
        attr[line] = attr.get(line, 0) + it["shallow_size"]
    asum = sum(attr.values()) or 1
    used = {k: 0 for k in budget["budgets"]}
    for k2, v in attr.items():
        used[k2] = used.get(k2, 0) + round(v * code / asum)
    used["runtime"] += files["dist/nano.wasm"] - code  # non-code wasm sections
    used["js_glue"] += files["dist/nano.js"]

    out = []
    p = out.append
    p(f"Nano Kernel size report: {label}  ({datetime.datetime.now().isoformat(timespec='seconds')})")
    p(f"Command: tools/size.py {label}   (runs tools/build.sh: cargo --profile wasm -Oz LTO panic=immediate-abort, wasm-opt -Oz, terser)")
    p("")
    p("Shipped files (uncompressed bytes):")
    for f in SHIPPED:
        p(f"  {f:16s} {files[f]:>9,d}   gzip -9: {gz[f]:>8,d}")
    p(f"  {'TOTAL':16s} {total:>9,d}   gzip -9: {sum(gz.values()):>8,d}")
    p(f"  Hard limit {LIMIT:,d}: headroom {LIMIT - total:,d} bytes ({100 * (LIMIT - total) / LIMIT:.1f}%)")
    p(f"  Target     {TARGET:,d}: headroom {TARGET - total:,d} bytes")
    ad = os.path.join(ROOT, "dist/nanodraw.js")
    if os.path.exists(ad):
        b = open(ad, "rb").read()
        p(f"  Add-on (not in the core): dist/nanodraw.js {len(b):,d}   gzip -9: {len(gzip.compress(b, 9)):,d}")
    p("")
    p("wasm sections: " + ", ".join(f"{k} {v:,d}" for k, v in sorted(secs.items(), key=lambda x: -x[1])))
    p("")
    p("Per-module budget (estimated shipped bytes; see tools/size.py docstring):")
    p(f"  {'module':12s} {'used':>9s} {'budget':>9s} {'use%':>6s}")
    over = []
    for k, b in budget["budgets"].items():
        u = used.get(k, 0)
        flag = "  OVER" if u > b else ""
        if u > b:
            over.append(k)
        p(f"  {k:12s} {u:>9,d} {b:>9,d} {100 * u / b:>5.1f}%{flag}")
    p(f"  {'sum':12s} {sum(used.values()):>9,d} {sum(budget['budgets'].values()):>9,d}")
    p("")
    top = sh("twiggy top -n 12 dist/nano.names.wasm")
    p("twiggy top (shipped code with names, after inlining):")
    p(top)
    rep = "\n".join(out)
    print(rep)
    os.makedirs(os.path.join(ROOT, "reports"), exist_ok=True)
    open(os.path.join(ROOT, f"reports/size-{label}.txt"), "w").write(rep + "\n")
    hist_p = os.path.join(ROOT, "reports/size-history.json")
    hist = json.load(open(hist_p)) if os.path.exists(hist_p) else []
    hist = [h for h in hist if h["label"] != label] + [{"label": label, "files": files, "total": total, "gzip": sum(gz.values()), "modules": used}]
    json.dump(hist, open(hist_p, "w"), indent=1)
    if total >= LIMIT:
        print("FAIL: over the hard size limit")
        sys.exit(1)
    if over:
        print("WARNING: modules over budget: " + ", ".join(over))


if __name__ == "__main__":
    main()
