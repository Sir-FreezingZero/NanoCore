// Builds the test parts of tests/parts/parts.json with the kernel's JS API. The same
// file is read by tools/occt_parts.py, which builds every part again in OCCT, step by
// step, so the two results can be compared. Used by tests/js/parts.test.mjs and the demo.
//
// A part is a list of steps applied to the current solid p:
//   ["base", TOOL]                    p = TOOL
//   ["fuse" | "cut" | "common", TOOL] p = p op TOOL (TOOL may be a list: one Boolean)
//   ["fillet", SEL, r]  ["chamfer", SEL, d]       on the edges SEL picks
//   ["hollow", SEL, t]                 shell inward by t, the faces SEL picks open
//   (SEL.optional: an empty selection skips the step instead of failing)
//   ["draft", SEL, angle, direction, origin]  the faces SEL picks tilted by angle
//   ["mirror", point, normal]          p = p fused with its mirror image
// TOOL:
//   ["revolve", polygon, axisOrigin, axisDir, angle]  ["loft", [polygon, ...], ruled?]  step ["offset", d]
//   ["box", dx, dy, dz, origin]  ["cyl", r, h, origin, axis?]  ["cone", r1, r2, h, origin, axis?]
//   ["sphere", r, centre]  ["torus", R, r, centre, axis?]  ["prism", [[x,y,z]...], vector]
//   ["polar", n, angle, centre, axis, TOOL]  n copies turned by angle about the axis
//   ["grid", [nx, ny], [dx, dy], TOOL]       nx x ny copies stepped in X and Y
//   ["extrude", start, SEGS, vector]  ["turn", start, SEGS, axisOrigin, axisDir, angle]
//       a closed planar profile of lines and arcs; SEGS: ["l", to] or ["a", through, to]
//   ["sweep", r, dir, start, SEGS]           a round bar of radius r along a path leaving
//                                            start in direction dir
//   [TOOL, TOOL, ...]                        several tools
// SEL: { in: [x0, y0, z0, x1, y1, z1] } the edges (faces) whose bounding box lies in that
//   box (or in one of a list of such boxes), optionally { minExtent: d } (largest box side at least d) and { maxExtent: d }.

const perp = (a) => {
  const x = Math.abs(a[2]) < 0.9 ? [-a[1], a[0], 0] : [1, 0, 0];
  const n = Math.hypot(...x);
  return x.map((q) => q / n);
};
const frame = (o, axis = [0, 0, 1]) => ({ origin: o, axis, xDir: perp(axis) });

const path = (k, start, segs, closed) => {
  const v0 = k.vertex(start), es = [];
  let v = v0;
  segs.forEach((g, i) => {
    const w = closed && i === segs.length - 1 ? v0 : k.vertex(g[g.length - 1]);
    es.push(g[0] === 'l' ? k.lineEdge(v, w) : k.arc3(v, g[1], w));
    v = w;
  });
  return k.wire(es);
};

export function tool(k, t) {
  if (Array.isArray(t[0])) return t.flatMap((x) => tool(k, x));
  switch (t[0]) {
    case 'box': return [k.box(t[1], t[2], t[3], frame(t[4] ?? [0, 0, 0]))];
    case 'cyl': return [k.cylinder(t[1], t[2], frame(t[3], t[4]))];
    case 'cone': return [k.cone(t[1], t[2], t[3], frame(t[4], t[5]))];
    case 'sphere': return [k.sphere(t[1], frame(t[2]))];
    case 'torus': return [k.torus(t[1], t[2], frame(t[3], t[4]))];
    case 'prism': return [k.extrude(k.planarFace([k.polygon(t[1])]), t[2])];
    case 'revolve': return [k.revolve(k.planarFace([k.polygon(t[1])]), t[2], t[3], t[4])];
    case 'loft': return [k.loft(t[1].map((q) => k.polygon(q)), { ruled: !!t[2], solid: true })];
    case 'extrude': return [k.extrude(k.planarFace([path(k, t[1], t[2], true)]), t[3])];
    case 'turn': return [k.revolve(k.planarFace([path(k, t[1], t[2], true)]), t[3], t[4], t[5])];
    case 'sweep': {
      const f = frame(t[3], t[2]), v = k.vertex(t[3].map((c, i) => c + t[1] * f.xDir[i]));
      return [k.sweep(k.planarFace([k.wire([k.edge(k.circle(f, t[1]), 0, 2 * Math.PI, v, v)])]), path(k, t[3], t[4], false))];
    }
    case 'polar': {
      const base = tool(k, t[5]), out = [];
      for (let i = 0; i < t[1]; i++) for (const s of base) out.push(i ? k.rotate(s, t[3], t[4], i * t[2]) : s);
      return out;
    }
    case 'grid': {
      const base = tool(k, t[3]), out = [];
      for (let i = 0; i < t[1][0]; i++) for (let j = 0; j < t[1][1]; j++) for (const s of base) out.push(i || j ? k.translate(s, [i * t[2][0], j * t[2][1], 0]) : s);
      return out;
    }
  }
  throw new Error(`unknown tool ${t[0]}`);
}

export function select(k, s, kind, sel) {
  const boxes = Array.isArray(sel.in[0]) ? sel.in : [sel.in], e = 1e-6;
  return k.explore(s, kind).filter((x) => {
    const b = k.boundingBox(x);
    const ext = Math.max(...[0, 1, 2].map((i) => b.max[i] - b.min[i]));
    return ext >= (sel.minExtent ?? 0) - e && ext <= (sel.maxExtent ?? Infinity) + e
      && boxes.some(([x0, y0, z0, x1, y1, z1]) => b.min[0] >= x0 - e && b.min[1] >= y0 - e && b.min[2] >= z0 - e && b.max[0] <= x1 + e && b.max[1] <= y1 + e && b.max[2] <= z1 + e);
  });
}

export function step(k, p, s) {
  const one = (ts) => (ts.length === 1 ? ts[0] : ts);
  switch (s[0]) {
    case 'base': { const ts = tool(k, s[1]); return ts.length === 1 ? ts[0] : k.fuse(ts[0], ts.slice(1)); }
    case 'fuse': return k.fuse(p, one(tool(k, s[1])));
    case 'cut': return k.cut(p, one(tool(k, s[1])));
    case 'common': return k.common(p, one(tool(k, s[1])));
    case 'fillet': { const es = select(k, p, 'edge', s[1]); if (!es.length) { if (s[1].optional) return p; throw new Error('fillet: no edges selected'); } return k.fillet(p, es, s[2]); }
    case 'chamfer': { const es = select(k, p, 'edge', s[1]); if (!es.length) { if (s[1].optional) return p; throw new Error('chamfer: no edges selected'); } return k.chamfer(p, es, s[2]); }
    case 'hollow': { const fs = select(k, p, 'face', s[1]); if (!fs.length) { if (s[1].optional) return p; throw new Error('hollow: no faces selected'); } return k.hollow(p, fs, s[2]); }
    case 'mirror': return k.fuse(p, k.mirror(p, s[1], s[2]));
    case 'draft': { const fs = select(k, p, 'face', s[1]); if (!fs.length) { if (s[1].optional) return p; throw new Error('draft: no faces selected'); } return k.draft(p, fs, s[2], { direction: s[3], origin: s[4] }); }
    case 'offset': return k.offset(p, s[1]);
  }
  throw new Error(`unknown step ${s[0]}`);
}

/** Builds a part; returns the solid, or throws with the failing step's number. */
export function buildPart(k, def) {
  let p = null;
  def.steps.forEach((s, i) => {
    try { p = step(k, p, s); } catch (e) { e.message = `step ${i + 1} (${s[0]}): ${e.message}`; throw e; }
  });
  return p;
}
