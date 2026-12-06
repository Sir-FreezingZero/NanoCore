#!/usr/bin/env python3
"""Cut a self-contained STEP file out of a larger one, for debugging one solid or face.

  tools/step_extract.py in.step out.step ID [ID ...]

Each ID is a MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, CLOSED_SHELL or ADVANCED_FACE entity.
Solids are written as they are; shells and faces are wrapped in an OPEN_SHELL of a
SHELL_BASED_SURFACE_MODEL. The geometric context (units, uncertainty) of the source
file's first shape representation is kept, styles and products are dropped.
"""
import re
import sys


def parse(path):
    txt = open(path, errors="replace").read()
    data = txt[txt.index("DATA;") + 5: txt.rindex("ENDSEC")]
    ents = {}
    for m in re.finditer(r"#(\d+)\s*=\s*(.*?);\s*(?=#\d+\s*=|$)", data, re.S):
        ents[int(m.group(1))] = m.group(2).strip()
    return ents


def closure(ents, roots):
    seen, stack = set(), list(roots)
    while stack:
        i = stack.pop()
        if i in seen or i not in ents:
            continue
        seen.add(i)
        stack.extend(int(x) for x in re.findall(r"#(\d+)", ents[i]))
    return seen


def main():
    src, dst, ids = sys.argv[1], sys.argv[2], [int(x.lstrip("#")) for x in sys.argv[3:]]
    ents = parse(src)
    rep = next(k for k, v in sorted(ents.items()) if re.match(r"(ADVANCED_BREP_SHAPE_REPRESENTATION|MANIFOLD_SURFACE_SHAPE_REPRESENTATION|SHAPE_REPRESENTATION)\s*\(", v))
    ctx = int(re.findall(r"#(\d+)", ents[rep])[-1])
    items, faces = [], []
    for i in ids:
        name = ents[i].split("(")[0].strip()
        if name in ("MANIFOLD_SOLID_BREP", "BREP_WITH_VOIDS"):
            items.append(i)
        elif name in ("CLOSED_SHELL", "OPEN_SHELL"):
            faces += [int(x) for x in re.findall(r"#(\d+)", ents[i])]
        else:
            faces.append(i)
    keep = closure(ents, items + faces + [ctx])
    nid = max(ents) + 1
    extra = []
    if faces:
        sh, sb = nid, nid + 1
        extra += [f"#{sh}=OPEN_SHELL('',({','.join('#%d' % f for f in faces)}));", f"#{sb}=SHELL_BASED_SURFACE_MODEL('',(#{sh}));"]
        items.append(sb)
        nid += 2
    kind = "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" if faces and len(items) == 1 else "ADVANCED_BREP_SHAPE_REPRESENTATION"
    r, pds, pd, pdf, prod, pc, ac, pdc, apd = range(nid, nid + 9)
    extra += [
        f"#{apd}=APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2000,#{ac});",
        f"#{ac}=APPLICATION_CONTEXT('core data for automotive mechanical design processes');",
        f"#{pc}=PRODUCT_CONTEXT('',#{ac},'mechanical');",
        f"#{prod}=PRODUCT('extract','extract','',(#{pc}));",
        f"#{pdf}=PRODUCT_DEFINITION_FORMATION('','',#{prod});",
        f"#{pdc}=PRODUCT_DEFINITION_CONTEXT('part definition',#{ac},'design');",
        f"#{pd}=PRODUCT_DEFINITION('design','',#{pdf},#{pdc});",
        f"#{pds}=PRODUCT_DEFINITION_SHAPE('','',#{pd});",
        f"#{r}={kind}('',({','.join('#%d' % i for i in items)}),#{ctx});",
        f"#{nid + 9}=SHAPE_DEFINITION_REPRESENTATION(#{pds},#{r});",
    ]
    with open(dst, "w") as o:
        o.write("ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('extract'),'2;1');\nFILE_NAME('extract','',(''),(''),'','','');\n"
                "FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }'));\nENDSEC;\nDATA;\n")
        for k in sorted(keep):
            o.write(f"#{k}={ents[k]};\n")
        o.write("\n".join(extra) + "\nENDSEC;\nEND-ISO-10303-21;\n")
    print(f"{dst}: {len(keep)} entities, items {items}")


if __name__ == "__main__":
    main()
