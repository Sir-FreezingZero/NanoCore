//! Hidden-line views: the edges and silhouettes of a shape seen along a direction (a
//! parallel projection), each split into its visible and hidden pieces and projected to
//! the view plane, for 2D drawings.
//!
//! The curves are exact: edges are sampled on their own geometry, silhouettes are traced
//! where the surface normal is square to the view (n·d = 0) and refined onto that
//! contour, and each switch between visible and hidden is found by bisection to the
//! tolerance. A point is hidden when the ray from it towards the viewer meets a face of
//! the shape.

use crate::boolean::{self, FInfo};
use crate::err::R;
use crate::eval;
use crate::geom::Surf;
use crate::isect;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

const INF: f64 = f64::INFINITY;

/// A piece of the drawing: kind 0 a sharp edge, 1 a smooth edge (tangent faces, as at a
/// fillet's border), 2 a silhouette; its points in view coordinates (x right, y up).
pub struct Line {
    pub kind: u8,
    pub visible: bool,
    pub pts: Vec<V2>,
}

struct View<'a> {
    st: &'a Store,
    fis: Vec<FInfo>,
    /// view-plane box (x0, x1, y0, y1) and nearest depth of each face
    pb: Vec<[f64; 5]>,
    d: V3,
    x: V3,
    y: V3,
    tol: f64,
    /// hits on other faces count from this far along the ray
    eps: f64,
    /// and on the point's own faces from this far (a ray grazing its own face at a
    /// silhouette meets it again within about sqrt(2 R tol))
    own_eps: f64,
    /// a coarse mesh of the faces in the view, to settle most tests without the exact
    /// geometry: triangles (x, y, depth at each corner), their face, a grid over the view
    /// (origin, cell, cells a side, triangles per cell), its margin, and the faces it
    /// lacks (always tested exactly)
    tris: Vec<[f64; 9]>,
    tface: Vec<usize>,
    /// each face's outline in the view: its mesh sides used by one triangle only (x, y,
    /// depth at each end)
    segs: Vec<[f64; 6]>,
    sface: Vec<usize>,
    grid: (V2, f64, usize, Vec<Vec<u32>>, Vec<Vec<u32>>),
    margin: f64,
    bare: Vec<usize>,
}

impl<'a> View<'a> {
    fn proj(&self, p: V3) -> V2 {
        [dot(p, self.x), dot(p, self.y)]
    }

    /// Whether a face of the shape lies between p and the viewer: the ray from p towards
    /// the viewer meets one (at its boundary too: a line seen exactly behind an edge is
    /// hidden by it). `own`: the faces p lies on.
    fn hidden(&self, p: V3, own: &[usize]) -> bool {
        let (q, z) = (self.proj(p), dot(p, self.d));
        let back = scale(self.d, -1.0);
        // the mesh: a triangle well inside around q and well in front of p is a face
        // crossing the ray; faces with no triangle near q in front of p are clear; the
        // rest are tested exactly
        let m = self.margin;
        let mut amb: Vec<usize> = self.bare.clone();
        let mut rng: Vec<(usize, f64, f64)> = Vec::new();
        let (o, cell, n, cells, scells) = &self.grid;
        let (ci, cj) = (((q[0] - o[0]) / cell) as isize, ((q[1] - o[1]) / cell) as isize);
        if ci >= 0 && cj >= 0 && (ci as usize) < *n && (cj as usize) < *n {
            let c0 = ci as usize * n + cj as usize;
            // faces q lies inside of, well in front of p, through a triangle not seen edge-on;
            // and for each face, the depths its surface can have at q (its triangles within
            // the margin of q, widened by it)
            let mut front: Vec<usize> = Vec::new();
            for &ti in &cells[c0] {
                let t = &self.tris[ti as usize];
                let k = self.tface[ti as usize];
                let e0 = if own.contains(&k) { self.own_eps } else { self.eps };
                let c = [[t[0], t[1]], [t[3], t[4]], [t[6], t[7]]];
                let area = (c[1][0] - c[0][0]) * (c[2][1] - c[0][1]) - (c[2][0] - c[0][0]) * (c[1][1] - c[0][1]);
                let mut w = [0.0; 3];
                let mut dmin = INF;
                for i in 0..3 {
                    let (a, b) = (c[(i + 1) % 3], c[(i + 2) % 3]);
                    let cr = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0]);
                    w[i] = cr / area;
                    let l = dist2(a, b);
                    dmin = dmin.min(if l > 0.0 { cr * area.signum() / l } else { -dist2(q, a) });
                }
                if dmin >= -m {
                    let (lo, hi) = (t[2].min(t[5]).min(t[8]) - m, t[2].max(t[5]).max(t[8]) + m);
                    match rng.iter_mut().find(|r| r.0 == k) {
                        Some(r) => {
                            r.1 = r.1.min(lo);
                            r.2 = r.2.max(hi);
                        }
                        None => rng.push((k, lo, hi)),
                    }
                }
                if !(abs(area) > 0.0) || w.iter().any(|&x| x < 0.0) {
                    continue; // edge-on (its face's outline decides), or q not inside
                }
                let zt = w[0] * t[2] + w[1] * t[5] + w[2] * t[8];
                // on p's own face, within the margin of p it is the surface p lies on
                let band = if own.contains(&k) { -m } else { m };
                if zt > z - e0 + band {
                    continue; // behind p
                }
                let nz = cross(sub([t[3], t[4], t[5]], [t[0], t[1], t[2]]), sub([t[6], t[7], t[8]], [t[0], t[1], t[2]]));
                if zt < z - e0 - m && abs(nz[2]) > 0.1 * len(nz) {
                    if !front.contains(&k) {
                        front.push(k);
                    }
                } else if !amb.contains(&k) {
                    amb.push(k);
                }
            }
            // faces whose outline passes within the margin of q in front of p: not settled
            // by the mesh (an outline behind p, as p's own edge, leaves its face behind p
            // there: the mesh's faces are not steeper than 10 to the view)
            let mut near: Vec<usize> = Vec::new();
            for &si in &scells[c0] {
                let g = &self.segs[si as usize];
                let k = self.sface[si as usize];
                if near.contains(&k) {
                    continue;
                }
                let (a, ab) = ([g[0], g[1]], [g[3] - g[0], g[4] - g[1]]);
                let l2 = ab[0] * ab[0] + ab[1] * ab[1];
                let tt = if l2 > 0.0 { (((q[0] - a[0]) * ab[0] + (q[1] - a[1]) * ab[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
                let e0 = if own.contains(&k) { self.own_eps } else { self.eps };
                if dist2(q, [a[0] + ab[0] * tt, a[1] + ab[1] * tt]) <= m && g[2] + (g[5] - g[2]) * tt < z - e0 + 10.0 * m {
                    near.push(k);
                }
            }
            for &k in &front {
                if !near.contains(&k) {
                    return true;
                }
            }
            // near an outline: the exact test (unless the face lies wholly behind p)
            for k in near.into_iter().chain(front) {
                if self.pb[k][4] < z - self.eps && !amb.contains(&k) {
                    amb.push(k);
                }
            }
        } else {
            amb = (0..self.fis.len()).collect();
        }
        for k in amb {
            let (fi, b) = (&self.fis[k], &self.pb[k]);
            let e0 = if own.contains(&k) { self.own_eps } else { self.eps };
            if q[0] < b[0] || q[0] > b[1] || q[1] < b[2] || q[1] > b[3] || b[4] > z - e0 {
                continue;
            }
            // the ray p - t d, clipped to the face's box and to the depths the mesh leaves
            // its surface at q (none: the face does not reach q)
            let (mut t0, mut t1) = (e0, z - b[4] + self.eps);
            let mut ns = 48;
            if !self.bare.contains(&k) {
                match rng.iter().find(|r| r.0 == k) {
                    Some(r) => {
                        t0 = t0.max(z - r.2);
                        t1 = t1.min(z - r.1);
                        ns = 12;
                    }
                    None => continue,
                }
            }
            for k in 0..3 {
                if abs(back[k]) < 1e-300 {
                    continue;
                }
                let (a, c) = ((fi.b3[k] - p[k]) / back[k], (fi.b3[k + 3] - p[k]) / back[k]);
                t0 = t0.max(a.min(c));
                t1 = t1.min(a.max(c));
            }
            if t1 < t0 {
                continue;
            }
            for h in isect::line_surf_n(&self.st.g, p, back, t0, t1, fi.s, self.tol, ns) {
                // (a ray tangent to the surface there touches it, as along a face seen
                // edge-on: no occlusion)
                if h.t < e0 {
                    continue;
                }
                // (a ray tangent to the surface there touches it, as along a face seen
                // edge-on: no occlusion)
                let e = eval::surf1(&self.st.g, fi.s, h.uv[0], h.uv[1]);
                if abs(dot(unit(eval::normal(&e), 1e-300).unwrap_or(self.d), self.d)) < 1e-6 {
                    continue;
                }
                if boolean::in_face(self.st, fi, h.uv, h.p, self.tol) != 0 {
                    return true;
                }
            }
        }
        false
    }

    /// The pieces of a curve given as `at(t)` on [t0, t1] with seed parameters `ts`:
    /// visibility at each sample, each switch placed by bisection.
    fn split(&self, kind: u8, ts: &[f64], at: &dyn Fn(f64) -> V3, own: &[usize], out: &mut Vec<Line>) {
        if ts.len() < 2 {
            return;
        }
        let vis = |t: f64| !self.hidden(at(t), own);
        let pt = |t: f64| self.proj(at(t));
        let mut cur = Line { kind, visible: vis(ts[0]), pts: alloc::vec![pt(ts[0])] };
        for w in ts.windows(2) {
            let vb = vis(w[1]);
            if vb != cur.visible {
                let (mut a, mut b) = (w[0], w[1]);
                for _ in 0..60 {
                    let m = 0.5 * (a + b);
                    if dist(at(a), at(b)) <= self.tol {
                        break;
                    }
                    if vis(m) == cur.visible {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                let q = pt(0.5 * (a + b));
                cur.pts.push(q);
                let vis = !cur.visible;
                out.push(core::mem::replace(&mut cur, Line { kind, visible: vis, pts: alloc::vec![q] }));
            }
            cur.pts.push(pt(w[1]));
        }
        out.push(cur);
    }
}

/// The drawing of shape `s` seen along `dir` (from the viewer into the scene) with `up`
/// towards the top of the view; curves sampled to `defl`.
pub fn hlr(st: &Store, s: S, dir: V3, up: V3, defl: f64) -> R<Vec<Line>> {
    st.chk(s, None)?;
    let bad = || crate::err::Error::new(crate::err::Code::Degenerate, s.0, 0.0);
    let d = unit(dir, 1e-300).ok_or_else(bad)?;
    let x = unit(cross(up, scale(d, -1.0)), 1e-12).ok_or_else(bad)?;
    let y = cross(scale(d, -1.0), x);
    let tol = st.tol.lin;
    // faces with their orientation in the shape (outward normals), each once
    let mut faces: Vec<S> = Vec::new();
    for f in crate::mass::face_uses(st, s) {
        if !faces.iter().any(|x| x.idx() == f.idx()) {
            faces.push(f);
        }
    }
    let mut fis = Vec::with_capacity(faces.len());
    let mut pb = Vec::with_capacity(faces.len());
    let mut size: f64 = 0.0;
    for &f in &faces {
        let fi = boolean::finfo(st, f, 0, tol)?;
        let mut b = [INF, -INF, INF, -INF, INF];
        for k in 0..8 {
            let c = [fi.b3[if k & 1 == 0 { 0 } else { 3 }], fi.b3[if k & 2 == 0 { 1 } else { 4 }], fi.b3[if k & 4 == 0 { 2 } else { 5 }]];
            let (u, v, z) = (dot(c, x), dot(c, y), dot(c, d));
            b = [b[0].min(u), b[1].max(u), b[2].min(v), b[3].max(v), b[4].min(z)];
        }
        size = size.max(dist([fi.b3[0], fi.b3[1], fi.b3[2]], [fi.b3[3], fi.b3[4], fi.b3[5]]));
        fis.push(fi);
        pb.push(b);
    }
    // the coarse mesh in view coordinates (x, y, depth), bucketed on a 64 x 64 grid
    let md = 1e-3 * size;
    let margin = 2.0 * md + 1e-6 * size;
    let (mut tris, mut tface): (Vec<[f64; 9]>, Vec<usize>) = (Vec::new(), Vec::new());
    let (mut segs, mut sface): (Vec<[f64; 6]>, Vec<usize>) = (Vec::new(), Vec::new());
    let bare: Vec<usize>;
    match crate::mesh::tessellate(st, s, md, 0.5) {
        Ok(me) => {
            let mut has = alloc::vec![false; faces.len()];
            for fr in &me.faces {
                let Some(k) = faces.iter().position(|f| f.idx() == S(fr[0]).idx()) else { continue };
                has[k] = true;
                for ti in fr[1]..fr[1] + fr[2] {
                    let mut t = [0.0; 9];
                    for c in 0..3 {
                        let vi = me.tri[3 * ti as usize + c] as usize;
                        let p = [me.pos[3 * vi] as f64, me.pos[3 * vi + 1] as f64, me.pos[3 * vi + 2] as f64];
                        t[3 * c] = dot(p, x);
                        t[3 * c + 1] = dot(p, y);
                        t[3 * c + 2] = dot(p, d);
                    }
                    tris.push(t);
                    tface.push(k);
                }
            }
            bare = (0..faces.len()).filter(|&k| !has[k]).collect();
            // outline sides: used once within their face
            for fr in &me.faces {
                let Some(k) = faces.iter().position(|f| f.idx() == S(fr[0]).idx()) else { continue };
                let mut es: Vec<(u32, u32)> = Vec::new();
                for ti in fr[1]..fr[1] + fr[2] {
                    for c in 0..3 {
                        let (a, b) = (me.tri[3 * ti as usize + c], me.tri[3 * ti as usize + (c + 1) % 3]);
                        es.push((a.min(b), a.max(b)));
                    }
                }
                es.sort_unstable();
                let pt = |vi: u32| {
                    let vi = vi as usize;
                    let p = [me.pos[3 * vi] as f64, me.pos[3 * vi + 1] as f64, me.pos[3 * vi + 2] as f64];
                    [dot(p, x), dot(p, y), dot(p, d)]
                };
                let mut i = 0;
                while i < es.len() {
                    let mut j = i + 1;
                    while j < es.len() && es[j] == es[i] {
                        j += 1;
                    }
                    if j - i == 1 {
                        let (a, b) = (pt(es[i].0), pt(es[i].1));
                        segs.push([a[0], a[1], a[2], b[0], b[1], b[2]]);
                        sface.push(k);
                    }
                    i = j;
                }
            }

        }
        Err(_) => bare = (0..faces.len()).collect(),
    }
    let mut lo = [INF, INF];
    let mut hi = [-INF, -INF];
    for t in &tris {
        for c in 0..3 {
            lo = [lo[0].min(t[3 * c]), lo[1].min(t[3 * c + 1])];
            hi = [hi[0].max(t[3 * c]), hi[1].max(t[3 * c + 1])];
        }
    }
    const NG: usize = 64;
    let cell = ((hi[0] - lo[0]).max(hi[1] - lo[1]) + 2.0 * margin) / NG as f64 + 1e-300;
    let o = [lo[0] - margin, lo[1] - margin];
    // (triangles and outline sides into every cell their box, widened by the margin,
    // touches)
    let bucket = |pts: &[V2], i: usize, cs: &mut Vec<Vec<u32>>| {
        let (mut a, mut b) = ([INF, INF], [-INF, -INF]);
        for p in pts {
            a = [a[0].min(p[0]), a[1].min(p[1])];
            b = [b[0].max(p[0]), b[1].max(p[1])];
        }
        let r = |v: f64, o: f64| (((v - o) / cell) as isize).clamp(0, NG as isize - 1) as usize;
        for ci in r(a[0] - margin, o[0])..=r(b[0] + margin, o[0]) {
            for cj in r(a[1] - margin, o[1])..=r(b[1] + margin, o[1]) {
                cs[ci * NG + cj].push(i as u32);
            }
        }
    };
    let mut cells: Vec<Vec<u32>> = alloc::vec![Vec::new(); NG * NG];
    for (i, t) in tris.iter().enumerate() {
        bucket(&[[t[0], t[1]], [t[3], t[4]], [t[6], t[7]]], i, &mut cells);
    }
    let mut scells: Vec<Vec<u32>> = alloc::vec![Vec::new(); NG * NG];
    for (i, g) in segs.iter().enumerate() {
        bucket(&[[g[0], g[1]], [g[3], g[4]]], i, &mut scells);
    }
    let vw = View {
        st,
        fis,
        pb,
        d,
        x,
        y,
        tol,
        eps: (100.0 * tol).max(1e-9 * size),
        own_eps: 2.0 * sqrt(size * tol).max(100.0 * tol),
        tris,
        tface,
        segs,
        sface,
        grid: (o, cell, NG, cells, scells),
        margin,
        bare,
    };
    let defl = if defl > 0.0 { defl } else { 1e-3 * size.max(tol) };
    // samples no further apart in the view than this, so a short switch is not skipped
    let gap = size / 200.0;
    let mut out = Vec::new();
    let g = &st.g;

    // edges: sharp or smooth by their faces' normals; seams and degenerate edges are not
    // drawn
    let mut ef: Vec<(u32, S)> = Vec::new();
    for &f in &faces {
        for e in st.explore(f, Kind::Edge) {
            ef.push((e.idx(), f));
        }
    }
    ef.sort_unstable_by_key(|x| x.0);
    // the drawn edges of each face (a silhouette along one is that edge)
    let mut drawn: Vec<Vec<(u32, [f64; 2])>> = alloc::vec![Vec::new(); faces.len()];
    let mut i = 0;
    while i < ef.len() {
        let mut j = i;
        while j < ef.len() && ef[j].0 == ef[i].0 {
            j += 1;
        }
        let e = S::new(Kind::Edge, ef[i].0);
        let ed = st.e[e.i()];
        // a seam: one face, using the edge both ways
        let seam = ef[i..j].iter().all(|x| x.1.idx() == ef[i].1.idx()) && {
            let f = ef[i].1;
            st.kids(f.fwd()).iter().map(|&w| st.kids(w).iter().filter(|x| x.idx() == ef[i].0).count()).sum::<usize>() > 1
        };
        if ed.c != crate::err::NONE && !seam {
            let fs: Vec<S> = ef[i..j].iter().map(|x| x.1).collect();
            let own: Vec<usize> = fs.iter().filter_map(|f| faces.iter().position(|x| x.idx() == f.idx())).collect();
            for &k in &own {
                drawn[k].push((ed.c, ed.t));
            }
            // smooth: the faces' outward normals agree at the middle (through their pcurves)
            let tm = 0.5 * (ed.t[0] + ed.t[1]);
            let n: Vec<V3> = fs
                .iter()
                .filter_map(|&f| {
                    let s = st.f[f.i()].s;
                    let c = st.pcurve(e, s)?;
                    let q = eval::curve2_pt(g, c[0], tm);
                    let n = unit(eval::normal(&eval::surf1(g, s, q[0], q[1])), 1e-300)?;
                    Some(if f.rev() { scale(n, -1.0) } else { n })
                })
                .collect();
            let smooth = n.len() == 2 && dot(n[0], n[1]) > cos(0.5 * PI / 180.0);
            let at = |t: f64| eval::curve_pt(g, ed.c, t);
            let mut ts = crate::mesh::edge_params(st, e, defl, 0.2);
            densify(&mut ts, &at, &vw, gap);
            vw.split(smooth as u8, &ts, &at, &own, &mut out);
        }
        i = j;
    }

    // silhouettes of curved faces
    for (fk, fi) in vw.fis.iter().enumerate() {
        if matches!(g.surfs[fi.s as usize], Surf::Plane { .. }) {
            continue;
        }
        let gs = Sil { g, s: fi.s, d, h: [1e-7 * (fi.uvb[1] - fi.uvb[0]), 1e-7 * (fi.uvb[3] - fi.uvb[2])] };
        for c in contours(st, fi, &gs, &drawn[fk], defl, tol) {
            // (between its points the contour is found again in (u, v): every sample lies
            // on the surface, as a chord would not)
            let at = |t: f64| {
                let k = (t as usize).min(c.len() - 2);
                let w = t - k as f64;
                let q = gs.onto([c[k][0] + (c[k + 1][0] - c[k][0]) * w, c[k][1] + (c[k + 1][1] - c[k][1]) * w]);
                eval::point(g, fi.s, q[0], q[1])
            };
            let mut ts: Vec<f64> = (0..c.len()).map(|k| k as f64).collect();
            densify(&mut ts, &at, &vw, gap);
            vw.split(2, &ts, &at, &[fk], &mut out);
        }
    }
    Ok(out)
}

/// The silhouette function of a surface for view direction d: n·d over |Su||Sv| (zero
/// on the contour), with steps h for its gradient.
struct Sil<'a> {
    g: &'a crate::geom::Geo,
    s: u32,
    d: V3,
    h: [f64; 2],
}

impl<'a> Sil<'a> {
    fn f(&self, u: f64, v: f64) -> f64 {
        let e = eval::surf1(self.g, self.s, u, v);
        dot(cross(e.su, e.sv), self.d) / (len(e.su) * len(e.sv)).max(1e-300)
    }

    /// Onto the contour from a nearby (u, v): Newton along the gradient, within 1e4 h of
    /// the start (where the gradient flattens Newton can run off: the start stands then).
    fn onto(&self, q0: V2) -> V2 {
        let mut q = q0;
        let f0 = abs(self.f(q0[0], q0[1]));
        for _ in 0..8 {
            let g0 = self.f(q[0], q[1]);
            let gu = (self.f(q[0] + self.h[0], q[1]) - g0) / self.h[0];
            let gw = (self.f(q[0], q[1] + self.h[1]) - g0) / self.h[1];
            let n2 = gu * gu + gw * gw;
            if n2 < 1e-300 {
                break;
            }
            q = [q[0] - g0 * gu / n2, q[1] - g0 * gw / n2];
            if abs(q[0] - q0[0]) > 1e4 * self.h[0] || abs(q[1] - q0[1]) > 1e4 * self.h[1] {
                return q0;
            }
        }
        if abs(self.f(q[0], q[1])) > f0 { q0 } else { q }
    }
}

/// Splits sample intervals longer than `gap` in the view.
fn densify(ts: &mut Vec<f64>, at: &dyn Fn(f64) -> V3, vw: &View, gap: f64) {
    let mut o = Vec::with_capacity(ts.len());
    for w in ts.windows(2) {
        o.push(w[0]);
        let l = dist2(vw.proj(at(w[0])), vw.proj(at(w[1])));
        let n = (ceil(l / gap) as usize).clamp(1, 64);
        for k in 1..n {
            o.push(w[0] + (w[1] - w[0]) * k as f64 / n as f64);
        }
    }
    o.push(*ts.last().unwrap());
    *ts = o;
}

fn dist2(a: V2, b: V2) -> f64 {
    sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]))
}

/// The silhouette curves of a face: where n·d = 0, traced on a grid over its (u, v) box,
/// refined onto the contour to `defl`, and clipped to the face; polylines in (u, v).
fn contours(st: &Store, fi: &FInfo, sil: &Sil, drawn: &[(u32, [f64; 2])], defl: f64, tol: f64) -> Vec<Vec<V2>> {
    let g = &st.g;
    let s = fi.s;
    let gv = |u: f64, v: f64| sil.f(u, v);
    let [mut u0, mut u1, mut v0, mut v1] = fi.uvb;
    if !(u1 > u0 && v1 > v0) {
        return Vec::new();
    }
    // grid: by knot spans on a B-spline, by turning on analytic surfaces
    let (nu, nv) = match &g.surfs[s as usize] {
        Surf::Nurbs(h) => (((h.n[0] - h.deg[0] as u32) as usize * 4).clamp(16, 160), ((h.n[1] - h.deg[1] as u32) as usize * 4).clamp(16, 160)),
        _ => {
            let per = eval::periods(g, s);
            let k = |a: f64, b: f64, p: f64| if p > 0.0 { (ceil(48.0 * (b - a) / p) as usize).clamp(8, 96) } else { 16 };
            (k(u0, u1, per[0]), k(v0, v1, per[1]))
        }
    };
    let (du, dv) = ((u1 - u0) / nu as f64, (v1 - v0) / nv as f64);
    // a contour on the box's side (a silhouette along a seam) must cross grid segments:
    // over a whole period the grid is shifted half a cell, elsewhere widened by half a
    // cell each side (the clipping to the face trims it)
    let per = eval::periods(g, s);
    let lim = range(g, s);
    let (du, dv) = {
        let sh = |a: &mut f64, b: &mut f64, d: f64, n: usize, p: f64, r: [f64; 2]| -> f64 {
            if p > 0.0 && *b - *a >= p - 1e-9 * p {
                *a += 0.5 * d;
                *b += 0.5 * d;
                d
            } else {
                // (not past the surface's own range: a sphere folds back over its poles)
                *a = (*a - 0.5 * d).max(r[0]);
                *b = (*b + 0.5 * d).min(r[1]);
                (*b - *a) / n as f64
            }
        };
        (sh(&mut u0, &mut u1, du, nu, per[0], [lim[0], lim[1]]), sh(&mut v0, &mut v1, dv, nv, per[1], [lim[2], lim[3]]))
    };
    let mut gr = alloc::vec![0.0; (nu + 1) * (nv + 1)];
    let mut big: f64 = 0.0;
    for i in 0..=nu {
        for j in 0..=nv {
            let x = gv(u0 + du * i as f64, v0 + dv * j as f64);
            gr[i * (nv + 1) + j] = x;
            big = big.max(abs(x));
        }
    }
    if big < 1e-9 {
        return Vec::new(); // seen edge-on all over: its edges outline it
    }
    let at = |i: usize, j: usize| gr[i * (nv + 1) + j];
    // the zero on a grid segment (exact, by bisection on g)
    let zero = |a: V2, b: V2, ga: f64| -> V2 {
        let (mut a, mut b, ga) = (a, b, ga);
        for _ in 0..50 {
            let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            if (gv(m[0], m[1]) < 0.0) == (ga < 0.0) {
                a = m;
            } else {
                b = m;
            }
        }
        [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]
    };
    // crossing points keyed by grid segment (horizontal: (i, j, 0), vertical: (i, j, 1))
    let key = |i: usize, j: usize, o: usize| (i * (nv + 1) + j) * 2 + o;
    let mut segs: Vec<(usize, usize)> = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let c = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
            // cell sides: bottom (i,j)-(i+1,j), right, top, left
            let sk = [key(i, j, 0), key(i + 1, j, 1), key(i, j + 1, 0), key(i, j, 1)];
            let mut xs: Vec<usize> = Vec::new();
            for k in 0..4 {
                if (c[k] < 0.0) != (c[(k + 1) % 4] < 0.0) {
                    xs.push(sk[k]);
                }
            }
            if xs.len() == 2 {
                segs.push((xs[0], xs[1]));
            } else if xs.len() == 4 {
                let m = gv(u0 + du * (i as f64 + 0.5), v0 + dv * (j as f64 + 0.5));
                if (m < 0.0) == (c[0] < 0.0) {
                    segs.push((xs[0], xs[1]));
                    segs.push((xs[2], xs[3]));
                } else {
                    segs.push((xs[0], xs[3]));
                    segs.push((xs[1], xs[2]));
                }
            }
        }
    }
    // chain segments into polylines of keys
    let mut used = alloc::vec![false; segs.len()];
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for s0 in 0..segs.len() {
        if used[s0] {
            continue;
        }
        used[s0] = true;
        let mut ch = alloc::vec![segs[s0].0, segs[s0].1];
        for side in 0..2 {
            loop {
                let end = *ch.last().unwrap();
                let nx = (0..segs.len()).find(|&k| !used[k] && (segs[k].0 == end || segs[k].1 == end));
                match nx {
                    Some(k) => {
                        used[k] = true;
                        ch.push(if segs[k].0 == end { segs[k].1 } else { segs[k].0 });
                    }
                    None => break,
                }
            }
            if side == 0 {
                ch.reverse();
            }
        }
        chains.push(ch);
    }
    // key -> exact uv on the contour
    let kuv = |k: usize| -> V2 {
        let (o, ij) = (k % 2, k / 2);
        let (i, j) = (ij / (nv + 1), ij % (nv + 1));
        let a = [u0 + du * i as f64, v0 + dv * j as f64];
        let b = if o == 0 { [a[0] + du, a[1]] } else { [a[0], a[1] + dv] };
        zero(a, b, at(i, j))
    };
    let onto = |q: V2| sil.onto(q);
    let p3 = |q: V2| eval::point(g, s, q[0], q[1]);
    let mut out: Vec<Vec<V2>> = Vec::new();
    for ch in chains {
        let uvs: Vec<V2> = ch.iter().map(|&k| kuv(k)).collect();
        // refine between grid points to the deflection
        let mut pts: Vec<V2> = alloc::vec![uvs[0]];
        for w in uvs.windows(2) {
            refine(w[0], w[1], &onto, &p3, defl, 0, &mut pts);
        }
        // clip to the face, placing each crossing of its boundary by bisection
        // (in the face and off its drawn edges: on a seam it is inside)
        let inside = |q: V2| {
            let p = p3(q);
            boolean::in_face(st, fi, q, p, tol) != 0 && drawn.iter().all(|&(c, t)| eval::project_curve(g, c, t[0], t[1], p).1 > 10.0 * tol)
        };
        let mut cur: Vec<V2> = Vec::new();
        let mut was = inside(pts[0]);
        if was {
            cur.push(pts[0]);
        }
        for w in pts.windows(2) {
            let now = inside(w[1]);
            if now != was {
                let (mut a, mut b) = (w[0], w[1]);
                for _ in 0..40 {
                    let m = onto([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
                    if dist(p3(a), p3(b)) <= tol {
                        break;
                    }
                    if inside(m) == was {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                let q = if was { a } else { b };
                cur.push(q);
                if was && cur.len() >= 2 {
                    out.push(core::mem::take(&mut cur));
                }
                cur.clear();
                if now {
                    cur.push(q);
                }
            }
            if now {
                cur.push(w[1]);
            }
            was = now;
        }
        if cur.len() >= 2 {
            out.push(cur);
        }
    }
    out
}

/// Points of the contour between uv a and b (b pushed last), halved until the chord is
/// within `defl` of the contour's midpoint.
fn refine(a: V2, b: V2, onto: &dyn Fn(V2) -> V2, p3: &dyn Fn(V2) -> V3, defl: f64, depth: u32, out: &mut Vec<V2>) {
    let m = onto([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])]);
    let (pa, pb, pm) = (p3(a), p3(b), p3(m));
    let chord = sub(pb, pa);
    let l2 = dot(chord, chord);
    let dev = if l2 > 0.0 { dist(pm, madd(pa, chord, dot(sub(pm, pa), chord) / l2)) } else { dist(pm, pa) };
    if depth < 10 && dev > defl {
        refine(a, m, onto, p3, defl, depth + 1, out);
        refine(m, b, onto, p3, defl, depth + 1, out);
    } else {
        out.push(b);
    }
}

/// The (u, v) range a surface is defined on (unbounded where it is not limited).
fn range(g: &crate::geom::Geo, s: u32) -> [f64; 4] {
    match &g.surfs[s as usize] {
        Surf::Sphere { .. } => [-INF, INF, -0.5 * PI, 0.5 * PI],
        Surf::Nurbs(h) => {
            let (a, b) = (g.domain(h, 0), g.domain(h, 1));
            [a[0], a[1], b[0], b[1]]
        }
        Surf::Offset { s: b, .. } => range(g, *b),
        _ => [-INF, INF, -INF, INF],
    }
}
