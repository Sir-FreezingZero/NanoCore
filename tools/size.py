#!/usr/bin/env python3
"""Release size report.

Builds the shipped package (tools/build.sh), measures every shipped file in bytes
(uncompressed, decimal limit 1,000,000), and attributes wasm code to kernel modules.

Attribution: a second build with DWARF line tables maps every code byte, including
inlined code, to the source file it came from. Module shares of that build's code
section are scaled to the shipped (wasm-opt'd) code section, so the per-module numbers
are estimates that add up to the shipped size. Data, imports and other wasm sections
are reported as 'wasm sections'.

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


def module_of(path):
    path = os.path.normpath(path.replace("\\", "/"))
    m = re.search(r"/nano-kernel/src/(\w+)", path)
    if m:
        return m.group(1).replace(".rs", "")
    for k in ("core", "alloc", "compiler-builtins", "std"):
        if f"/library/{k}/" in path:
            return k
    return "other"


def attribute():
    env = dict(os.environ, RUSTC_BOOTSTRAP="1", CARGO_PROFILE_WASM_DEBUG="line-tables-only")
    subprocess.run("cargo build --profile wasm --target wasm32-unknown-unknown -Zbuild-std=core,alloc --lib -q "
                   "--target-dir target/attr", shell=True, check=True, cwd=ROOT, env=env)
    f = os.path.join(ROOT, "target/attr/wasm32-unknown-unknown/wasm/nano_kernel.wasm")
    txt = subprocess.run([DWARF, "--debug-line", f], check=True, capture_output=True, text=True).stdout
    info = subprocess.run([DWARF, "--debug-info", f], check=True, capture_output=True, text=True).stdout
    # DWARF 4: directory 0 is the CU's comp_dir; match line tables to CUs by stmt_list
    comp, stmt = {}, None
    for line in info.splitlines():
        m = re.search(r"DW_AT_stmt_list\s+\((0x[0-9a-f]+)\)", line)
        if m:
            stmt = int(m.group(1), 16)
        m = re.search(r'DW_AT_comp_dir\s+\("(.*)"\)', line)
        if m and stmt is not None:
            comp[stmt] = m.group(1); stmt = None
    sizes = {}
    dirs, files = {}, {}
    rows = []
    for line in txt.splitlines():
        if line.startswith("debug_line["):
            # new line table: flush rows of the previous one
            flush(rows, files, dirs, sizes); rows = []; files = {}; cur = None
            dirs = {0: comp.get(int(line[11:21], 16), "")}
            continue
        m = re.match(r'include_directories\[\s*(\d+)\] = "(.*)"', line)
        if m:
            dirs[int(m.group(1))] = m.group(2); continue
        m = re.match(r"file_names\[\s*(\d+)\]:", line)
        if m:
            cur = int(m.group(1)); files[cur] = ["", 0]; continue
        m = re.match(r'\s+name: "(.*)"', line)
        if m:
            files[cur][0] = m.group(1); continue
        m = re.match(r"\s+dir_index: (\d+)", line)
        if m:
            files[cur][1] = int(m.group(1)); continue
        m = re.match(r"^0x([0-9a-f]+)\s+\d+\s+\d+\s+(\d+)\s+\d+\s+\d+\s+\d+\s*(.*)$", line)
        if m:
            rows.append((int(m.group(1), 16), int(m.group(2)), "end_sequence" in m.group(3)))
    flush(rows, files, dirs, sizes)
    return sizes


def flush(rows, files, dirs, sizes):
    base = dirs.get(0, "")
    for (a, fi, end), (b, _, _) in zip(rows, rows[1:]):
        if end or b <= a:
            continue
        name, di = files.get(fi, ("?", 0))
        d = dirs.get(di, "")
        if not d.startswith("/"):
            d = base + "/" + d
        full = name if name.startswith("/") else d + "/" + name
        mod = module_of(full)
        sizes[mod] = sizes.get(mod, 0) + (b - a)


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
    attr = attribute()
    asum = sum(attr.values()) or 1
    est = {m: round(v * code / asum) for m, v in attr.items()}
    # map source modules to budget lines
    mod_line = budget["module_map"]
    used = {k: 0 for k in budget["budgets"]}
    for m, v in est.items():
        used[mod_line.get(m, "runtime")] += v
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
    p("Source attribution of code (pre-wasm-opt bytes, from DWARF line tables):")
    for m, v in sorted(attr.items(), key=lambda x: -x[1]):
        p(f"  {m:12s} {v:>9,d}  ({100 * v / asum:.1f}%)")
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
