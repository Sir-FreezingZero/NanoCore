// NanoDraw: hidden-line drawings for Nano Kernel, kept out of the core. Load it beside
// nano.js when drawings are wanted, as a plain script (<script src="nanodraw.js">) or an
// import ('./nanodraw.js'); it defines globalThis.NanoDraw:
//
//   NanoDraw.hiddenLines(kernel, shape, { dir, up, deflection })
//     -> [{ kind: 'sharp' | 'smooth' | 'silhouette', visible, points: Float64Array [x0, y0, ...] }]
//
// The view looks along `dir` (default [0, 1, 0], the front view) with `up` towards the top
// (default [0, 0, 1]); points are in view coordinates (x right, y up). Sharp edges join
// faces at an angle, smooth ones join tangent faces (as at a fillet's border); silhouettes
// are the outlines of curved faces, where the surface normal is square to the view.
// deflection: chord tolerance of the polylines (0: 1/1000 of the shape's size).
//
// Everything is exact to the kernel's tolerance: edges are sampled on their own curves,
// silhouettes traced where n·d = 0 and refined onto that contour, and a point is hidden
// when the ray from it towards the viewer meets a face of the shape (the kernel's ray
// caster); each switch between visible and hidden is placed by bisection. Seams and
// degenerate edges are not drawn.
(function () {
  'use strict';
  const REV = 0x10000000;
  const fwd = (s) => (s & ~REV) >>> 0;
  const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const len = (a) => Math.sqrt(dot(a, a));
  const sub = (a, b) => [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
  const dist = (a, b) => len(sub(a, b));
  const unit = (a) => { const l = len(a); if (!(l > 1e-12)) throw new Error('NanoDraw: degenerate view direction'); return [a[0] / l, a[1] / l, a[2] / l]; };

  // distance from p to an edge's curve: Newton on (C(t) - p)·C'(t) = 0 from its nearest
  // sample, kept in the edge's range
  function curveDist(k, ed, p) {
    let i = 0, best = Infinity;
    ed.pts.forEach((q, j) => { const dd = dist(q, p); if (dd < best) { best = dd; i = j; } });
    let t = ed.ts[i];
    for (let it = 0; it < 20; it++) {
      const e = k.curveEval(ed.c, t), w = sub(e.point, p);
      const g = dot(w, e.d1), h = dot(e.d1, e.d1) + dot(w, e.d2);
      if (!(Math.abs(h) > 1e-300)) break;
      const t2 = Math.min(ed.t1, Math.max(ed.t0, t - g / h));
      const done = Math.abs(t2 - t) <= 1e-15 * (1 + Math.abs(t));
      t = t2;
      if (done) break;
    }
    return Math.min(best, dist(k.curveEval(ed.c, t).point, p));
  }

  // distance from p to a polyline of 3D points
  function polyDist(p, pts) {
    let best = Infinity;
    for (let i = 0; i + 1 < pts.length; i++) {
      const a = pts[i], ab = sub(pts[i + 1], a), l2 = dot(ab, ab);
      const w = l2 > 0 ? Math.min(1, Math.max(0, dot(sub(p, a), ab) / l2)) : 0;
      best = Math.min(best, dist(p, [a[0] + ab[0] * w, a[1] + ab[1] * w, a[2] + ab[2] * w]));
    }
    return best;
  }

  function hiddenLines(k, s, { dir = [0, 1, 0], up = [0, 0, 1], deflection = 0 } = {}) {
    const d = unit(dir);
    const nd = [-d[0], -d[1], -d[2]];
    const x = unit(cross(up, nd));
    const y = cross(nd, x);
    const proj = (p) => [dot(p, x), dot(p, y)];
    const tol = k.tolerance.lin;
    const bb = k.boundingBox(s);
    const size = dist(bb.min, bb.max);
    const defl = deflection > 0 ? deflection : 1e-3 * Math.max(size, tol);
    const gap = size / 200; // samples no further apart in the view, so a short switch is not missed
    const eps = Math.max(100 * tol, 1e-9 * size);
    // a ray grazing its own face at a silhouette meets it again within about sqrt(2 R tol)
    const ownEps = 2 * Math.max(Math.sqrt(size * tol), 100 * tol);

    // faces with their orientation in the shape (outward normals), each once
    const faces = [], frev = new Map();
    (function walk(t, rev) {
      for (const c of k.children(fwd(t))) {
        const r = rev !== k.isReversed(c);
        if (k.kind(c) === 'face') { if (!frev.has(fwd(c))) { frev.set(fwd(c), r); faces.push(fwd(c)); } }
        else walk(c, r);
      }
    })(s, k.isReversed(s));

    // visibility of many points at once: hidden when a face (other than its own within
    // ownEps) meets the ray towards the viewer, not merely touching it
    const caster = k.rayCaster(s, nd);
    const hidden = (pts, owns) => {
      const o = new Float64Array(3 * pts.length);
      pts.forEach((p, i) => o.set(p, 3 * i));
      const r = caster.castFlat(o, { tmin: eps }), out = [];
      for (let i = 0, j = 0; j < pts.length; j++) {
        const m = r[i++];
        let h = false;
        for (let q = 0; q < m; q++, i += 5) {
          if (h || r[i + 4]) continue;
          if (!(owns[j].has(fwd(r[i + 1] >>> 0)) && r[i] < ownEps)) h = true;
        }
        out.push(h);
      }
      return out;
    };

    // curves to draw: { kind, own, at(t), ts }
    const curves = [];

    // edges: each with the faces using it; seams (one face using it both ways) and
    // degenerate edges are not drawn
    const efaces = new Map(), uses = new Map();
    for (const f of faces) {
      for (const w of k.children(f)) for (const e of k.children(w)) {
        const id = fwd(e);
        if (!efaces.has(id)) efaces.set(id, new Set());
        efaces.get(id).add(f);
        const key = id + ':' + f;
        uses.set(key, (uses.get(key) || 0) + 1);
      }
    }
    const drawn = new Map(faces.map((f) => [f, []])); // per face: [edge, its polyline]
    for (const [e, fs] of efaces) {
      const info = k.edgeInfo(e);
      if (info.curve === null) continue;
      if (fs.size === 1 && uses.get(e + ':' + [...fs][0]) > 1) continue; // a seam
      const c = info.curve, [t0, t1] = info.range;
      const at = (t) => Array.from(k.curveEval(c, t).point);
      // smooth: the faces' outward normals agree at the middle
      const pm = at(0.5 * (t0 + t1));
      const ns = [...fs].map((f) => {
        const uv = k.faceParam(f, pm).uv, n = Array.from(k.surfaceEval(k.faceSurface(f), uv[0], uv[1]).normal);
        return frev.get(f) ? [-n[0], -n[1], -n[2]] : n;
      });
      const smooth = ns.length === 2 && dot(ns[0], ns[1]) > Math.cos(0.5 * Math.PI / 180);
      // samples: chords within defl of the curve and turning at most 0.2 rad
      const ts = [t0];
      const sample = (a, b, pa, pb, depth) => {
        const m = 0.5 * (a + b), pmid = at(m);
        const ab = sub(pb, pa), l2 = dot(ab, ab);
        const dev = l2 > 0 ? dist(pmid, [pa[0] + ab[0] * dot(sub(pmid, pa), ab) / l2, pa[1] + ab[1] * dot(sub(pmid, pa), ab) / l2, pa[2] + ab[2] * dot(sub(pmid, pa), ab) / l2]) : dist(pmid, pa);
        const turn = Math.acos(Math.min(1, Math.max(-1, l2 > 0 && dist(pmid, pa) > 0 && dist(pb, pmid) > 0 ? dot(unit(sub(pmid, pa)), unit(sub(pb, pmid))) : 1)));
        if (depth < 12 && (dev > defl || turn > 0.2 || depth < 2)) { sample(a, m, pa, pmid, depth + 1); sample(m, b, pmid, pb, depth + 1); }
        else ts.push(b);
      };
      sample(t0, t1, at(t0), at(t1), 0);
      const own = new Set(fs);
      curves.push({ kind: smooth ? 'smooth' : 'sharp', own, at, ts });
      const ed = { c, t0, t1, ts: ts.slice(), pts: ts.map(at) };
      for (const f of fs) drawn.get(f).push(ed);
    }

    // silhouettes of curved faces
    for (const f of faces) {
      for (const c of contours(k, caster, f, d, drawn.get(f), defl, tol)) {
        const srf = k.faceSurface(f);
        const sil = silFn(k, srf, d, c.h);
        // between its points the contour is found again in (u, v): every sample lies on
        // the surface, as a chord would not
        const at = (t) => {
          const i = Math.min(Math.floor(t), c.pts.length - 2), w = t - i;
          const q = sil.onto([c.pts[i][0] + (c.pts[i + 1][0] - c.pts[i][0]) * w, c.pts[i][1] + (c.pts[i + 1][1] - c.pts[i][1]) * w]);
          return Array.from(k.surfaceEval(srf, q[0], q[1]).point);
        };
        curves.push({ kind: 'silhouette', own: new Set([f]), at, ts: c.pts.map((_, i) => i) });
      }
    }

    // samples no further apart than gap in the view
    for (const cv of curves) {
      const o = [];
      for (let i = 0; i + 1 < cv.ts.length; i++) {
        const [a, b] = [cv.ts[i], cv.ts[i + 1]];
        o.push(a);
        const l = Math.hypot(...sub3(proj(cv.at(a)), proj(cv.at(b))));
        const n = Math.min(64, Math.max(1, Math.ceil(l / gap)));
        for (let q = 1; q < n; q++) o.push(a + (b - a) * q / n);
      }
      o.push(cv.ts[cv.ts.length - 1]);
      cv.ts = o;
      cv.pts = o.map(cv.at);
    }

    // visibility at every sample, all curves at once
    const all = [], owns = [];
    for (const cv of curves) for (const p of cv.pts) { all.push(p); owns.push(cv.own); }
    const vis = hidden(all, owns).map((h) => !h);
    // each switch between samples placed by bisection, all switches a round at a time
    const sw = [];
    let n0 = 0;
    for (const cv of curves) {
      cv.vis = vis.slice(n0, n0 + cv.pts.length);
      n0 += cv.pts.length;
      cv.cut = new Map();
      for (let i = 0; i + 1 < cv.ts.length; i++) {
        if (cv.vis[i] !== cv.vis[i + 1]) sw.push({ cv, i, a: cv.ts[i], b: cv.ts[i + 1], va: cv.vis[i] });
      }
    }
    for (let round = 0; round < 60; round++) {
      for (const w of sw) if (!w.done && dist(w.cv.at(w.a), w.cv.at(w.b)) <= tol) w.done = true;
      const act = sw.filter((w) => !w.done);
      if (!act.length) break;
      const v = hidden(act.map((w) => w.cv.at(0.5 * (w.a + w.b))), act.map((w) => w.cv.own));
      act.forEach((w, i) => { const m = 0.5 * (w.a + w.b); if (!v[i] === w.va) w.a = m; else w.b = m; });
    }
    for (const w of sw) w.cv.cut.set(w.i, proj(w.cv.at(0.5 * (w.a + w.b))));

    // the pieces
    const out = [];
    for (const cv of curves) {
      if (cv.pts.length < 2) continue;
      let cur = { visible: cv.vis[0], pts: [proj(cv.pts[0])] };
      for (let i = 0; i + 1 < cv.pts.length; i++) {
        if (cv.cut.has(i)) {
          const q = cv.cut.get(i);
          cur.pts.push(q);
          out.push({ kind: cv.kind, visible: cur.visible, points: Float64Array.from(cur.pts.flat()) });
          cur = { visible: !cur.visible, pts: [q] };
        }
        cur.pts.push(proj(cv.pts[i + 1]));
      }
      out.push({ kind: cv.kind, visible: cur.visible, points: Float64Array.from(cur.pts.flat()) });
    }
    return out;
  }
  const sub3 = (a, b) => [a[0] - b[0], a[1] - b[1]];

  // the silhouette function n·d / (|Su||Sv|) of surface srf, zero on the contour, and a
  // Newton step onto the contour along its gradient (steps h)
  function silFn(k, srf, d, h) {
    const f = (u, v) => { const e = k.surfaceEval(srf, u, v); return dot(cross(e.du, e.dv), d) / Math.max(len(e.du) * len(e.dv), 1e-300); };
    // onto the contour from a nearby (u, v): Newton along the gradient, within 1e4 h of the
    // start (where the gradient flattens Newton can run off: the start stands then)
    const onto = (q0) => {
      let q = q0;
      const f0 = Math.abs(f(q0[0], q0[1]));
      for (let i = 0; i < 8; i++) {
        const g0 = f(q[0], q[1]);
        const gu = (f(q[0] + h[0], q[1]) - g0) / h[0], gv = (f(q[0], q[1] + h[1]) - g0) / h[1];
        const n2 = gu * gu + gv * gv;
        if (n2 < 1e-300) break;
        q = [q[0] - g0 * gu / n2, q[1] - g0 * gv / n2];
        if (Math.abs(q[0] - q0[0]) > 1e4 * h[0] || Math.abs(q[1] - q0[1]) > 1e4 * h[1]) return q0;
      }
      return Math.abs(f(q[0], q[1])) > f0 ? q0 : q;
    };
    return { f, onto };
  }

  // the silhouette curves of face f: where n·d = 0, traced on a grid over its (u, v) box,
  // refined onto the contour to defl, clipped to the face and off its drawn edges;
  // polylines in (u, v)
  function contours(k, caster, f, d, drawn, defl, tol) {
    const srf = k.faceSurface(f), dm = k.faceDomain(f);
    let [u0, u1, v0, v1] = dm.uv;
    if (!(u1 > u0 && v1 > v0)) return [];
    const h = [1e-7 * (u1 - u0), 1e-7 * (v1 - v0)];
    const sil = silFn(k, srf, d, h), gv = sil.f;
    const per = dm.periods, lim = dm.range;
    // grid: by knot spans on a B-spline, by turning on analytic surfaces
    const nk = (a, b, p) => (p > 0 ? Math.min(96, Math.max(8, Math.ceil(48 * (b - a) / p))) : 16);
    const nu = dm.spans[0] > 0 ? Math.min(160, Math.max(16, 4 * dm.spans[0])) : nk(u0, u1, per[0]);
    const nv = dm.spans[1] > 0 ? Math.min(160, Math.max(16, 4 * dm.spans[1])) : nk(v0, v1, per[1]);
    // a contour on the box's side (a silhouette along a seam) must cross grid segments:
    // over a whole period the grid is shifted half a cell, elsewhere widened by half a
    // cell each side (not past the surface's own range: a sphere folds back at its poles)
    const sh = (a, b, n, p, r0, r1) => {
      const dd = (b - a) / n;
      if (p > 0 && b - a >= p - 1e-9 * p) return [a + 0.5 * dd, dd];
      const a2 = Math.max(a - 0.5 * dd, r0), b2 = Math.min(b + 0.5 * dd, r1);
      return [a2, (b2 - a2) / n];
    };
    let du, dv;
    [u0, du] = sh(u0, u1, nu, per[0], lim[0], lim[1]);
    [v0, dv] = sh(v0, v1, nv, per[1], lim[2], lim[3]);
    const gr = new Float64Array((nu + 1) * (nv + 1));
    let big = 0;
    for (let i = 0; i <= nu; i++) for (let j = 0; j <= nv; j++) {
      const z = gv(u0 + du * i, v0 + dv * j);
      gr[i * (nv + 1) + j] = z;
      big = Math.max(big, Math.abs(z));
    }
    if (big < 1e-9) return []; // seen edge-on all over (a plane along the view): its edges outline it
    const at = (i, j) => gr[i * (nv + 1) + j];
    // the zero on a grid segment, by bisection
    const zero = (a, b, ga) => {
      for (let i = 0; i < 50; i++) {
        const m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
        if ((gv(m[0], m[1]) < 0) === (ga < 0)) a = m; else b = m;
      }
      return [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
    };
    // crossings keyed by grid segment: horizontal (i, j, 0), vertical (i, j, 1)
    const key = (i, j, o) => (i * (nv + 1) + j) * 2 + o;
    const segs = [];
    for (let i = 0; i < nu; i++) for (let j = 0; j < nv; j++) {
      const c = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
      const sk = [key(i, j, 0), key(i + 1, j, 1), key(i, j + 1, 0), key(i, j, 1)];
      const xs = [];
      for (let q = 0; q < 4; q++) if ((c[q] < 0) !== (c[(q + 1) % 4] < 0)) xs.push(sk[q]);
      if (xs.length === 2) segs.push([xs[0], xs[1]]);
      else if (xs.length === 4) {
        const m = gv(u0 + du * (i + 0.5), v0 + dv * (j + 0.5));
        if ((m < 0) === (c[0] < 0)) segs.push([xs[0], xs[1]], [xs[2], xs[3]]);
        else segs.push([xs[0], xs[3]], [xs[1], xs[2]]);
      }
    }
    // chain segments into polylines of keys
    const byKey = new Map();
    segs.forEach((sg, i) => { for (const e of sg) { if (!byKey.has(e)) byKey.set(e, []); byKey.get(e).push(i); } });
    const used = new Uint8Array(segs.length), chains = [];
    for (let s0 = 0; s0 < segs.length; s0++) {
      if (used[s0]) continue;
      used[s0] = 1;
      let ch = [segs[s0][0], segs[s0][1]];
      for (let side = 0; side < 2; side++) {
        for (;;) {
          const end = ch[ch.length - 1];
          const nx = (byKey.get(end) || []).find((q) => !used[q]);
          if (nx === undefined) break;
          used[nx] = 1;
          ch.push(segs[nx][0] === end ? segs[nx][1] : segs[nx][0]);
        }
        if (side === 0) ch.reverse();
      }
      chains.push(ch);
    }
    const kuv = (kk) => {
      const o = kk % 2, ij = (kk - o) / 2, i = Math.floor(ij / (nv + 1)), j = ij % (nv + 1);
      const a = [u0 + du * i, v0 + dv * j];
      return zero(a, o === 0 ? [a[0] + du, a[1]] : [a[0], a[1] + dv], at(i, j));
    };
    const p3 = (q) => Array.from(k.surfaceEval(srf, q[0], q[1]).point);
    // points of the contour between a and b (b last), halved until the chord is within
    // defl of the contour's midpoint
    const refine = (a, b, depth, out) => {
      const m = sil.onto([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
      const pa = p3(a), pb = p3(b), pm = p3(m), ab = sub(pb, pa), l2 = dot(ab, ab);
      const w = l2 > 0 ? dot(sub(pm, pa), ab) / l2 : 0;
      const dev = dist(pm, [pa[0] + ab[0] * w, pa[1] + ab[1] * w, pa[2] + ab[2] * w]);
      if (depth < 10 && dev > defl) { refine(a, m, depth + 1, out); refine(m, b, depth + 1, out); } else out.push(b);
    };
    // in the face and off its drawn edges (on a seam it is inside)
    const inside = (q) => {
      if (caster.inFace(f, q) === 'out') return false;
      const p = p3(q);
      for (const ed of drawn) {
        if (polyDist(p, ed.pts) > 10 * tol + 2 * defl) continue;
        if (curveDist(k, ed, p) <= 10 * tol) return false;
      }
      return true;
    };
    const out = [];
    for (const ch of chains) {
      const uvs = ch.map(kuv);
      const pts = [uvs[0]];
      for (let i = 0; i + 1 < uvs.length; i++) refine(uvs[i], uvs[i + 1], 0, pts);
      // clip to the face, placing each crossing of its boundary by bisection
      let cur = [], was = inside(pts[0]);
      if (was) cur.push(pts[0]);
      for (let i = 0; i + 1 < pts.length; i++) {
        const now = inside(pts[i + 1]);
        if (now !== was) {
          let a = pts[i], b = pts[i + 1];
          for (let r = 0; r < 40; r++) {
            if (dist(p3(a), p3(b)) <= tol) break;
            const m = sil.onto([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
            if (inside(m) === was) a = m; else b = m;
          }
          const q = was ? a : b;
          cur.push(q);
          if (was && cur.length >= 2) out.push({ pts: cur, h });
          cur = now ? [q] : [];
        }
        if (now) cur.push(pts[i + 1]);
        was = now;
      }
      if (cur.length >= 2) out.push({ pts: cur, h });
    }
    return out;
  }

  globalThis.NanoDraw = { hiddenLines };
})();
