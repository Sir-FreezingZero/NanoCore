//! New surfaces for some faces of a shape, with its topology rebuilt around them.
//!
//! The structure stays the same: every vertex touching a changed face moves to the common
//! point of its faces' new surfaces (Gauss-Newton on the signed distance functions of the
//! intersection engine, minimum-norm steps), every edge between two changed or differently
//! changed faces becomes the branch of their new intersection through its new vertices, and
//! an edge whose faces move together (a seam, a free boundary, or a tangent junction offset by
//! the same distance) becomes the image of its pcurve on the new surface (exact lines and
//! circles where the image is one, otherwise a fitted curve with the same parameter), so its
//! pcurves carry over unchanged. Only faces narrower than the offset vanish (`collapse`).

use crate::build::M;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::fit;
use crate::geom::{Curve, Curve2};
use crate::isect;
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::pcurve;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

/// A face's new surface and the distance it moved along its outward normal (0 when the
/// surface is replaced otherwise, e.g. by draft).
#[derive(Clone, Copy)]
pub struct New {
    pub s: u32,
    pub d: f64,
}

/// Natural normal (su x sv direction) at uv; at singular points (poles) of analytic
/// surfaces the gradient of the distance function, which has the same sense.
pub(super) fn natural_normal(st: &Store, s: u32, uv: V2) -> V3 {
    let e = eval::surf(&st.g, s, uv[0], uv[1]);
    let n = cross(e.su, e.sv);
    if len(n) > 1e-12 * (1.0 + dot(e.su, e.su) + dot(e.sv, e.sv)) {
        return unit(n, 1e-300).unwrap();
    }
    isect::implicit(&st.g, s, e.p).map_or([0.0, 0.0, 1.0], |x| x.1)
}

/// uv of point p on face surface s (near `hint`).
pub(super) fn uv_on(st: &Store, s: u32, p: V3, hint: Option<V2>) -> V2 {
    let (u, v, _) = eval::invert(&st.g, s, p, hint, [-1e9, 1e9, -1e9, 1e9]);
    [u, v]
}

/// Point nearest x on all surfaces (signed distance functions; Gauss-Newton with
/// minimum-norm steps, so a vertex on fewer than three independent surfaces moves
/// perpendicularly to them).
fn solve_point(st: &Store, ss: &[u32], x0: V3, tol: f64) -> R<V3> {
    let mut x = x0;
    let k = ss.len();
    let mut hints: Vec<Option<V2>> = alloc::vec![None; k];
    for _ in 0..200 {
        let mut f = [0.0f64; 8];
        let mut j = [[0.0f64; 3]; 8];
        let mut res: f64 = 0.0;
        for i in 0..k.min(8) {
            let (v, gr) = isect::fval(&st.g, ss[i], x, &mut hints[i]);
            f[i] = v;
            j[i] = gr;
            res = res.max(abs(v));
        }
        if res <= tol * 1e-3 {
            return Ok(x);
        }
        // (J J^T + l I) y = f; dx = -J^T y
        let n = k.min(8);
        let mut a = [[0.0f64; 9]; 8];
        for r in 0..n {
            for c in 0..n {
                a[r][c] = dot(j[r], j[c]) + if r == c { 1e-14 } else { 0.0 };
            }
            a[r][8] = f[r];
        }
        for c in 0..n {
            let mut p = c;
            for r in c + 1..n {
                if abs(a[r][c]) > abs(a[p][c]) {
                    p = r;
                }
            }
            a.swap(c, p);
            let pv = a[c][c];
            if abs(pv) < 1e-300 {
                break;
            }
            for r in 0..n {
                if r != c {
                    let m = a[r][c] / pv;
                    for cc in c..9 {
                        a[r][cc] -= m * a[c][cc];
                    }
                }
            }
        }
        let mut dx = [0.0; 3];
        for r in 0..n {
            let y = if abs(a[r][r]) > 1e-300 { a[r][8] / a[r][r] } else { 0.0 };
            dx = madd(dx, j[r], -y);
        }
        x = add(x, dx);
        if len(dx) < 1e-16 * (1.0 + len(x)) {
            break;
        }
    }
    let mut res: f64 = 0.0;
    for (i, &s) in ss.iter().enumerate() {
        res = res.max(abs(isect::fval(&st.g, s, x, &mut hints[i]).0));
    }
    if res <= tol {
        Ok(x)
    } else {
        fail(Code::Geometry, NONE, res)
    }
}

/// Curve t -> S(pc(t)) over [t0, t1]: a line or circle with the same parameter when the
/// image is one, otherwise an interpolating cubic with the same parameter.
fn image_curve(st: &mut Store, s: u32, pc: u32, t0: f64, t1: f64) -> R<u32> {
    let g = &st.g;
    let at = |t: f64| -> (V3, V3, V3) {
        let [q, d1, d2] = eval::curve2(g, pc, t);
        let e = eval::surf(g, s, q[0], q[1]);
        let c1 = madd(scale(e.su, d1[0]), e.sv, d1[1]);
        let mut c2 = add(scale(e.suu, d1[0] * d1[0]), add(scale(e.suv, 2.0 * d1[0] * d1[1]), scale(e.svv, d1[1] * d1[1])));
        c2 = add(c2, madd(scale(e.su, d2[0]), e.sv, d2[1]));
        (e.p, c1, c2)
    };
    let (p, c1, c2) = at(t0);
    let sz = 1.0 + len(p);
    let probe: Vec<(f64, V3)> = crate::math::spread(t0, t1, 8).iter().map(|&t| (t, at(t).0)).collect();
    // line: constant unit velocity
    if len(c2) < 1e-12 * sz && abs(len(c1) - 1.0) < 1e-12 {
        let o = madd(p, c1, -t0);
        if probe.iter().all(|(t, q)| dist(madd(o, c1, *t), *q) < 1e-11 * sz) {
            return st.g.line(o, c1);
        }
    }
    // circle traversed at unit angular speed: C'' = -(C - centre), |C'| = r
    let r = len(c1);
    if r > 1e-12 && abs(len(c2) - r) < 1e-10 * sz {
        let ctr = add(p, c2);
        let x = scale(sub(p, ctr), 1.0 / r);
        let y = scale(c1, 1.0 / r);
        let (sn, cs) = sincos(t0);
        let fx = sub(scale(x, cs), scale(y, sn));
        let fy = add(scale(x, sn), scale(y, cs));
        let z = cross(fx, fy);
        let f = Frame { o: ctr, x: fx, z };
        if probe.iter().all(|(t, q)| { let (s1, c1_) = sincos(*t); dist(madd(madd(ctr, fx, r * c1_), fy, r * s1), *q) < 1e-11 * sz }) {
            return st.g.conic(f, r, r);
        }
    }
    // interpolation at the edge's own parameters, refined to the approximation tolerance
    let tol = st.tol.approx * 0.1;
    let mut n = 16;
    loop {
        let ts: Vec<f64> = crate::math::spread(t0, t1, n);
        let pts: Vec<f64> = ts.iter().flat_map(|&t| at(t).0).collect();
        let (kn, cp) = fit::interpolate(&ts, &pts, 3, 3)?;
        let mut q = [0.0; 3];
        let mut err: f64 = 0.0;
        for i in 0..n {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            fit::value(&kn, 3, &cp, 3, t, &mut q);
            err = err.max(dist(q, at(t).0));
        }
        if err <= tol || n >= 1024 {
            let cps: Vec<V3> = cp.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            return st.g.nurbs_curve(3, &cps, None, &kn);
        }
        n *= 2;
    }
}

/// Closed spline curve c (one period over [r0, r0 + per]) as a new spline over [ta, tb],
/// tb past r0 + per: interpolated through its points at t wrapped into the period,
/// refined to a tenth of the approximation tolerance (as image_curve).
fn rewrap(st: &mut Store, c: u32, r0: f64, per: f64, ta: f64, tb: f64) -> R<u32> {
    let g = &st.g;
    let at = |t: f64| eval::curve_pt(g, c, r0 + eval::rem(t - r0, per));
    let tol = st.tol.approx * 0.1;
    let mut n = match &g.curves[c as usize] {
        Curve::Nurbs(h) => h.n[0] as usize,
        _ => 16,
    };
    loop {
        let ts: Vec<f64> = crate::math::spread(ta, tb, n);
        let pts: Vec<f64> = ts.iter().flat_map(|&t| at(t)).collect();
        let (kn, cp) = fit::interpolate(&ts, &pts, 3, 3)?;
        let mut q = [0.0; 3];
        let mut err: f64 = 0.0;
        for i in 0..n {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            fit::value(&kn, 3, &cp, 3, t, &mut q);
            err = err.max(dist(q, at(t)));
        }
        if err <= tol || n >= 4096 {
            let cps: Vec<V3> = cp.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            return st.g.nurbs_curve(3, &cps, None, &kn);
        }
        n *= 2;
    }
}

/// The same curve run backwards: (curve, new range).
fn reversed(st: &mut Store, c: u32, t0: f64, t1: f64) -> R<(u32, f64, f64)> {
    Ok(match st.g.curves[c as usize] {
        Curve::Line { o, d } => (st.g.line(o, scale(d, -1.0))?, -t1, -t0),
        Curve::Conic { f, a, b } => (st.g.conic(Frame { o: f.o, x: f.x, z: scale(f.z, -1.0) }, a, b)?, -t1, -t0),
        Curve::Nurbs(_) => {
            let h = fit::to_hc(&st.g, c, t1, t0)?;
            (h.to_geo(&mut st.g)?, 0.0, 1.0)
        }
    })
}

/// One face use of an edge.
#[derive(Clone, Copy)]
pub(super) struct EUse {
    pub f: u32,
    /// edge traversed backwards by the face entity's loop
    pub back: bool,
    /// face used reversed in the shape (outward = -natural normal)
    pub frev: bool,
}

pub(super) struct Adj {
    /// (edge idx, uses)
    pub e: Vec<(u32, Vec<EUse>)>,
}

pub(super) fn adjacency(st: &Store, faces: &[S]) -> Adj {
    let mut e: Vec<(u32, Vec<EUse>)> = Vec::new();
    for &f in faces {
        for &w in st.kids(f.fwd()) {
            for &eu in st.kids(w) {
                let u = EUse { f: f.idx(), back: eu.rev() ^ w.rev(), frev: f.rev() };
                match e.binary_search_by_key(&eu.idx(), |x| x.0) {
                    Ok(i) => e[i].1.push(u),
                    Err(i) => e.insert(i, (eu.idx(), alloc::vec![u])),
                }
            }
        }
    }
    Adj { e }
}

/// Outward normal of face use u at the edge's parameter t, and the direction from the
/// edge into the face.
pub(super) fn side(st: &Store, e: S, u: &EUse, t: f64) -> Option<(V3, V3)> {
    let ed = st.e[e.i()];
    let s = st.f[u.f as usize].s;
    let pc = st.pcurve(e, s)?;
    let c2 = if u.back && pc[1] != NONE { pc[1] } else { pc[0] };
    let q = eval::curve2_pt(&st.g, c2, t);
    let nn = natural_normal(st, s, q);
    let mut tg = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300)?;
    if u.back {
        tg = scale(tg, -1.0);
    }
    let into = cross(nn, tg);
    Some((if u.frev { scale(nn, -1.0) } else { nn }, into))
}

/// Edge kind between its two face uses: 0 tangent (smooth), 1 convex, 2 concave.
pub(super) fn edge_kind(st: &Store, e: S, uses: &[EUse]) -> u8 {
    let ed = st.e[e.i()];
    if uses.len() < 2 || uses[0].f == uses[1].f || ed.c == NONE {
        return 0;
    }
    let mut kind = 0;
    for i in 0..3 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * (0.25 + 0.25 * i as f64);
        let (Some((n1, _)), Some((n2, i2))) = (side(st, e, &uses[0], t), side(st, e, &uses[1], t)) else { return 0 };
        if len(cross(n1, n2)) < 1e-7 && dot(n1, n2) > 0.0 {
            continue;
        }
        kind = if dot(i2, n1) < 0.0 { 1 } else { 2 };
    }
    kind
}

/// Largest angle (as |n1 x n2|) between the two faces' normals along edge e, None where
/// they face apart (a fold) or cannot be evaluated.
fn kink(st: &Store, e: S, uses: &[EUse]) -> Option<f64> {
    let ed = st.e[e.i()];
    if uses.len() < 2 || uses[0].f == uses[1].f || ed.c == NONE {
        return Some(0.0);
    }
    let mut m: f64 = 0.0;
    for i in 0..5 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * (0.1 + 0.2 * i as f64);
        let ((n1, _), (n2, _)) = (side(st, e, &uses[0], t)?, side(st, e, &uses[1], t)?);
        if dot(n1, n2) <= 0.0 {
            return None;
        }
        m = m.max(len(cross(n1, n2)));
    }
    Some(m)
}

/// The rebuilt shape and the images of the old edges (edge idx -> new edge ref).
pub struct Rebuilt {
    pub shape: S,
    pub emap: M,
}

/// Rebuild `shape` (solid or shell) with new surfaces for the faces in `news`
/// (face idx -> New).
pub fn resurface(st: &mut Store, shape: S, news: &[(u32, New)], op: u32) -> R<Rebuilt> {
    let faces = mass::face_uses(st, shape);
    let adj = adjacency(st, &faces);
    let ltol = st.tol.approx.max(st.tol.lin * 10.0);
    let mut r = Resurfacing { st, news, op, ltol, faces, adj, around: Vec::new(), vertices: M::default(), edges: M::default(), gone_edges: Vec::new(), gone_faces: Vec::new(), joined: Vec::new() };
    r.move_vertices()?;
    r.collapse()?;
    r.move_edges()?;
    let faces = r.new_faces()?;
    let shape = rebuild(r.st, shape, &mut faces.into_iter())?;
    Ok(Rebuilt { shape, emap: r.edges })
}

struct Resurfacing<'a> {
    st: &'a mut Store,
    news: &'a [(u32, New)],
    op: u32,
    /// what new points and curves are found to
    ltol: f64,
    faces: Vec<S>,
    /// (an edge into which two merged has the uses of both)
    adj: Adj,
    /// (vertex, the faces around it), sorted
    around: Vec<(u32, Vec<u32>)>,
    /// what vertices and edges became (edges with their sense)
    vertices: M,
    edges: M,
    gone_edges: Vec<u32>,
    gone_faces: Vec<u32>,
    /// edges merged into others: (edge, the one it is now, same direction)
    joined: Vec<(u32, u32, bool)>,
}

/// An edge's new curve.
struct NewCurve {
    c: u32,
    range: [f64; 2],
    /// the edge's pcurves hold for it
    same_pcurves: bool,
    /// how far it strays from the new surfaces
    stray: f64,
}

impl Resurfacing<'_> {
    fn new_of(&self, f: u32) -> Option<New> {
        self.news.iter().find(|x| x.0 == f).map(|x| x.1)
    }

    /// The surface a face has now.
    fn surface(&self, f: u32) -> u32 {
        self.new_of(f).map_or(self.st.f[f as usize].s, |x| x.s)
    }

    /// The vertex a vertex became.
    fn vertex(&self, v: u32) -> u32 {
        self.vertices.get(v).unwrap_or(v)
    }

    fn vertex_point(&self, v: u32) -> V3 {
        self.st.v[self.vertex(v) as usize].p
    }

    // --------------------------------------------------------------------- vertices

    fn move_vertices(&mut self) -> R<()> {
        for (e, uses) in &self.adj.e {
            for v in self.st.e[*e as usize].v {
                let i = match self.around.binary_search_by_key(&v, |x| x.0) {
                    Ok(i) => i,
                    Err(i) => {
                        self.around.insert(i, (v, Vec::new()));
                        i
                    }
                };
                for u in uses {
                    if !self.around[i].1.contains(&u.f) {
                        self.around[i].1.push(u.f);
                    }
                }
            }
        }
        for i in 0..self.around.len() {
            if self.around[i].1.iter().any(|f| self.new_of(*f).is_some()) {
                self.move_vertex(i)?;
            }
        }
        Ok(())
    }

    /// Vertex number i to the common point of its faces' new surfaces.
    fn move_vertex(&mut self, i: usize) -> R<()> {
        let (v, ref around) = self.around[i];
        let vd = self.st.v[v as usize];
        // the distance all faces move by, if they do so together along one normal
        let (normal, angle) = self.shared_normal(v, around);
        let by: Vec<Option<f64>> = around.iter().map(|f| self.new_of(*f).map(|x| x.d)).collect();
        // (offsetting along a normal that is only nearly shared, as at a rolling-ball blend's
        // fitted tangency, strays from the new surfaces' meeting point by d times the angle:
        // less than solving for that point, where they are all but tangent, can be trusted to)
        let together = by[0].filter(|d| by.iter().all(|x| *x == Some(*d)) && (angle < 1e-9 || angle * angle * abs(*d).max(self.st.tol.lin) <= self.ltol));
        let (p, tol) = match together {
            Some(d) => (madd(vd.p, normal, d), if angle >= 1e-9 { vd.tol.max(1.1 * abs(d) * angle) } else { vd.tol }),
            None => {
                let mut surfaces: Vec<u32> = Vec::new();
                for f in around {
                    let s = self.surface(*f);
                    if !surfaces.contains(&s) {
                        surfaces.push(s);
                    }
                }
                let p = solve_point(self.st, &surfaces, vd.p, self.ltol).map_err(|e| Error::new(e.code(), S::new(Kind::Vertex, v).0, e.info()))?;
                (p, vd.tol)
            }
        };
        let new = self.st.vertex(p, tol)?;
        self.vertices.set(v, new.idx());
        self.st.op_rec(self.op, H::Modified, vd.tag, self.st.v[new.i()].tag)
    }

    /// The outward normal of the faces at a vertex, and the largest angle (its sine) one of
    /// theirs is from it. A face that collapses to this vertex (a blend narrowing to a pinch)
    /// has no normal of its own there: its limit is its neighbours', so it does not count.
    fn shared_normal(&self, v: u32, around: &[u32]) -> (V3, f64) {
        let p = self.st.v[v as usize].p;
        let normal = |f: u32| {
            let s = self.st.f[f as usize].s;
            let n = natural_normal(self.st, s, uv_on(self.st, s, p, None));
            if self.faces.iter().any(|x| x.idx() == f && x.rev()) { scale(n, -1.0) } else { n }
        };
        let collapses = |f: u32| {
            self.adj.e.iter().any(|(e, uses)| {
                let ed = self.st.e[*e as usize];
                ed.c == NONE && ed.v[0] == v && uses.iter().any(|u| u.f == f)
            })
        };
        let mut normals: Vec<V3> = around.iter().filter(|f| !collapses(**f)).map(|f| normal(*f)).collect();
        if normals.is_empty() {
            normals.push(normal(around[0]));
        }
        let first = normals[0];
        let angle = normals.iter().map(|n| if dot(*n, first) > 0.0 { len(cross(*n, first)) } else { f64::INFINITY }).fold(0.0, max);
        (first, angle)
    }

    // -------------------------------------------------------------------- collapses

    /// A face narrower than the offset vanishes. An edge whose ends the offset carries past
    /// each other (new chord against the old) shrinks to a point: its ends merge. A face with
    /// such an edge left with two distinct vertices or fewer vanishes (a corner patch to a
    /// point, a strip to an edge between its long sides' neighbours); a merged vertex is where
    /// the remaining faces' new surfaces meet.
    fn collapse(&mut self) -> R<()> {
        // vertices that merge
        let mut groups: Vec<Vec<u32>> = Vec::new();
        for (e, uses) in &self.adj.e {
            let ed = self.st.e[*e as usize];
            if ed.c == NONE || ed.v[0] == ed.v[1] || !uses.iter().any(|u| self.new_of(u.f).is_some()) {
                continue;
            }
            let old = sub(self.st.v[ed.v[1] as usize].p, self.st.v[ed.v[0] as usize].p);
            let new = sub(self.vertex_point(ed.v[1]), self.vertex_point(ed.v[0]));
            if dot(old, new) < 0.0 || len(new) <= self.ltol {
                self.gone_edges.push(*e);
                let (touched, rest): (Vec<_>, Vec<_>) = groups.into_iter().partition(|g| ed.v.iter().any(|v| g.contains(v)));
                let mut one = touched.concat();
                one.extend(ed.v.into_iter().filter(|v| !one.contains(v)).collect::<Vec<_>>());
                groups = rest;
                groups.push(one);
            }
        }
        if groups.is_empty() {
            return Ok(());
        }
        let merged = |v: u32| groups.iter().find(|g| g.contains(&v)).map_or(v, |g| g[0]);
        for &f in &self.faces {
            let edges = self.st.explore(f, Kind::Edge);
            if self.gone_faces.contains(&f.idx()) || !edges.iter().any(|e| self.gone_edges.contains(&e.idx())) {
                continue;
            }
            let mut left: Vec<u32> = edges.iter().flat_map(|e| self.st.e[e.i()].v).map(merged).collect();
            crate::math::sort_by(&mut left, |a, b| a < b);
            left.dedup();
            if left.len() <= 2 {
                self.gone_faces.push(f.idx());
            }
        }
        for group in &groups {
            self.merge_vertices(group)?;
        }
        for i in 0..self.gone_faces.len() {
            self.join_sides(self.gone_faces[i], &merged)?;
        }
        Ok(())
    }

    /// Merged vertices go where the new surfaces of the faces still there around them meet.
    fn merge_vertices(&mut self, group: &[u32]) -> R<()> {
        let mut surfaces: Vec<u32> = Vec::new();
        for v in group {
            let Ok(i) = self.around.binary_search_by_key(v, |x| x.0) else { continue };
            for f in self.around[i].1.iter().filter(|f| !self.gone_faces.contains(f)) {
                let s = self.surface(*f);
                if !surfaces.contains(&s) {
                    surfaces.push(s);
                }
            }
        }
        let middle = scale(group.iter().fold([0.0; 3], |c, v| add(c, self.vertex_point(*v))), 1.0 / group.len() as f64);
        let p = solve_point(self.st, &surfaces, middle, self.ltol)?;
        let tol = group.iter().map(|v| self.st.v[*v as usize].tol).fold(0.0, max);
        let new = self.st.vertex(p, tol)?;
        for v in group {
            self.vertices.set(*v, new.idx());
        }
        Ok(())
    }

    /// A vanishing strip's two long edges become one, between their other faces.
    fn join_sides(&mut self, strip: u32, merged: &dyn Fn(u32) -> u32) -> R<()> {
        let mut long: Vec<(u32, EUse)> = Vec::new();
        for (e, uses) in &self.adj.e {
            if !self.gone_edges.contains(e) && uses.iter().any(|u| u.f == strip) {
                long.extend(uses.iter().find(|u| u.f != strip).map(|other| (*e, *other)));
            }
        }
        let [(kept, beside), (other, mut across)] = match long[..] {
            [] => return Ok(()),
            [a, b] => [a, b],
            _ => return fail(Code::Unsupported, S::new(Kind::Face, strip).0, 6.0),
        };
        let start = |e: u32| merged(self.st.e[e as usize].v[0]);
        let same = start(kept) == start(other);
        across.back ^= !same;
        if let Ok(i) = self.adj.e.binary_search_by_key(&kept, |x| x.0) {
            self.adj.e[i].1 = alloc::vec![beside, across];
        }
        self.joined.push((other, kept, same));
        Ok(())
    }

    // ------------------------------------------------------------------------ edges

    fn move_edges(&mut self) -> R<()> {
        for i in 0..self.adj.e.len() {
            let (e, uses) = (self.adj.e[i].0, self.adj.e[i].1.clone());
            if self.gone_edges.contains(&e) || self.joined.iter().any(|j| j.0 == e) {
                continue;
            }
            let ed = self.st.e[e as usize];
            if uses.iter().any(|u| self.new_of(u.f).is_some()) || ed.v.iter().any(|v| self.vertices.get(*v).is_some()) {
                let new = if ed.c == NONE { self.move_pole(e, &uses)? } else { self.move_edge(e, &uses)? };
                self.edges.set(e, new.0);
            }
        }
        for &(e, kept, same) in &self.joined {
            let new = S(self.edges.get(kept).ok_or(Error::new(Code::Internal, e, 0.0))?);
            self.edges.set(e, new.xor(!same).0);
        }
        Ok(())
    }

    /// A degenerate (pole) edge: made again at the moved vertex, its pcurve at the new v.
    fn move_pole(&mut self, e: u32, uses: &[EUse]) -> R<S> {
        let ed = self.st.e[e as usize];
        let v = ed.v.map(|v| S::new(Kind::Vertex, self.vertex(v)));
        let p = self.vertex_point(ed.v[0]);
        let new = self.st.edge(NONE, ed.t[0], ed.t[1], v[0], v[1], ed.tol)?;
        for u in uses {
            let s = self.surface(u.f);
            let pc = self.old_pcurve(e, u.f, 0.0)?;
            let Curve2::Line { o, d } = self.st.g.curves2[pc[0] as usize] else { return fail(Code::Unsupported, e, 3.0) };
            let uv = uv_on(self.st, s, p, Some(o));
            let c2 = self.st.g.line2(if abs(d[0]) > abs(d[1]) { [o[0], uv[1]] } else { [uv[0], o[1]] }, d)?;
            self.st.add_pcurve(new, s, [c2, NONE])?;
        }
        Ok(new)
    }

    fn old_pcurve(&self, e: u32, f: u32, info: f64) -> R<[u32; 2]> {
        self.st.pcurve(S::new(Kind::Edge, e), self.st.f[f as usize].s).ok_or(Error::new(Code::Geometry, e, info))
    }

    fn move_edge(&mut self, e: u32, uses: &[EUse]) -> R<S> {
        let ed = self.st.e[e as usize];
        let new = match self.moves_whole(e, uses) {
            Some(stray) => self.carried(e, uses, stray)?,
            None => self.crossing(e, uses)?,
        };
        let [t0, t1] = new.range;
        // an edge the offset turns inside out (shorter than the distance, its ends cross): the
        // offset changes the topology there, which this rebuild does not do
        if !(t1 - t0 > self.st.tol.par) {
            return fail(Code::Unsupported, e, t1 - t0);
        }
        let v = ed.v.map(|v| S::new(Kind::Vertex, self.vertex(v)));
        let tol = if new.same_pcurves { ed.tol.max(new.stray) } else if new.stray > self.st.tol.lin { new.stray * 1.05 } else { ed.tol };
        let edge = self.st.edge(new.c, t0, t1, v[0], v[1], tol)?;
        if !new.same_pcurves && new.stray > self.st.tol.lin {
            pcurve::raise_vtol(self.st, v[0], new.stray * 1.06);
            pcurve::raise_vtol(self.st, v[1], new.stray * 1.06);
        }
        for (i, u) in uses.iter().enumerate() {
            if uses[..i].iter().any(|x| x.f == u.f) {
                continue;
            }
            let s = self.surface(u.f);
            let pc = if new.same_pcurves { self.old_pcurve(e, u.f, 5.0)? } else { [self.new_pcurve(edge, s, e, u.f)?, NONE] };
            self.st.add_pcurve(edge, s, pc)?;
        }
        self.st.op_rec(self.op, H::Modified, ed.tag, self.st.e[edge.i()].tag)?;
        Ok(edge)
    }

    /// The pcurve of a new edge on a new surface; if that is periodic, in the period the old
    /// pcurve was in (an offset surface keeps its parameters): next to a seam the face's loop
    /// needs it.
    fn new_pcurve(&mut self, new: S, s: u32, old: u32, f: u32) -> R<u32> {
        let c2 = pcurve::compute(self.st, new, s)?;
        let period = eval::periods(&self.st.g, s);
        let Some(before) = self.st.pcurve(S::new(Kind::Edge, old), self.st.f[f as usize].s) else { return Ok(c2) };
        let middle = |c: u32, t: [f64; 2]| eval::curve2_pt(&self.st.g, c, 0.5 * (t[0] + t[1]));
        let (was, is) = (middle(before[0], self.st.e[old as usize].t), middle(c2, self.st.e[new.i()].t));
        let by = [0, 1].map(|k| if period[k] > 0.0 { period[k] * round((was[k] - is[k]) / period[k]) } else { 0.0 });
        pcurve::shifted(&mut self.st.g, c2, by)
    }

    /// Whether an edge's faces move so that it goes along with them, as the image of its
    /// pcurve, and how far that strays from the faces: if neither changes, it is a seam or a
    /// free boundary, or both move by one distance and are smooth across it; exactly so, or so
    /// nearly (a rolling-ball blend's fitted tangency) that the image strays less from the
    /// other new surface (about d times the angle) than an intersection of the two, nearly
    /// tangent there, could be trusted to (tol / angle).
    fn moves_whole(&self, e: u32, uses: &[EUse]) -> Option<f64> {
        let new: Vec<Option<New>> = uses.iter().map(|u| self.new_of(u.f)).collect();
        if new.iter().all(|x| x.is_none()) {
            return Some(0.0);
        }
        if self.joined.iter().any(|j| j.1 == e) {
            return None;
        }
        if uses.len() < 2 || uses[0].f == uses[1].f {
            return Some(0.0);
        }
        let (Some(a), Some(b)) = (new[0], new[1]) else { return None };
        if !(a.d == b.d && a.d != 0.0 || a.s == b.s) {
            return None;
        }
        let edge = S::new(Kind::Edge, e);
        if edge_kind(self.st, edge, uses) == 0 {
            return Some(0.0);
        }
        let (d, angle) = (max(abs(a.d), abs(b.d)), kink(self.st, edge, uses)?);
        (angle * angle * d.max(self.st.tol.lin) <= self.ltol).then_some(1.1 * d * angle)
    }

    /// The curve of an edge that moves whole: the image of its first use's pcurve.
    fn carried(&mut self, e: u32, uses: &[EUse], stray: f64) -> R<NewCurve> {
        let ed = self.st.e[e as usize];
        let c = match self.new_of(uses[0].f) {
            Some(new) => { let pc = self.old_pcurve(e, uses[0].f, 1.0)?; image_curve(self.st, new.s, pc[0], ed.t[0], ed.t[1])? }
            None => ed.c,
        };
        // its ends near the old parameters: a closed curve has other copies a period away, and
        // a closed edge's two ends are one point (the far end's parameter would run the edge
        // past its curve)
        let span = ed.t[1] - ed.t[0];
        let near = if matches!(self.st.g.curves[c as usize], Curve::Line { .. }) { 1e12 } else { min(1.0, 0.25 * abs(span)) };
        let mut range = ed.t;
        for k in 0..2 {
            if self.vertices.get(ed.v[k]).is_some() {
                range[k] = eval::project_curve(&self.st.g, c, ed.t[k] - near, ed.t[k] + near, self.vertex_point(ed.v[k])).0;
            }
        }
        if self.vertex(ed.v[0]) == self.vertex(ed.v[1]) {
            range[1] = range[0] + span;
        }
        Ok(NewCurve { c, range, same_pcurves: true, stray })
    }

    /// The curve of an edge whose faces move apart: where their new surfaces cross, through
    /// the new vertices.
    fn crossing(&mut self, e: u32, uses: &[EUse]) -> R<NewCurve> {
        let ed = self.st.e[e as usize];
        let (sa, sb) = (self.surface(uses[0].f), self.surface(uses[1].f));
        let ends = ed.v.map(|v| self.vertex_point(v));
        // points of the old edge carried onto both new surfaces
        let carried = |t: f64| solve_point(self.st, &[sa, sb], eval::curve_pt(&self.st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * t), self.ltol);
        let mut points = alloc::vec![ends[0], ends[1], carried(0.5)?];
        points.extend([1, 2, 3, 5, 6, 7].iter().filter_map(|i| carried(*i as f64 / 8.0).ok()));
        let found = self.branch_through(e, sa, sb, &points)?;
        let (mut c, mut range) = (found.c, found.t);
        let start = |st: &Store, c: u32, r: [f64; 2]| eval::project_curve(&st.g, c, r[0], r[1], ends[0]).0;
        let mut t0 = start(self.st, c, range);
        if dot(eval::curve(&self.st.g, c, t0).d1, eval::curve(&self.st.g, ed.c, ed.t[0]).d1) < 0.0 {
            let (back, r0, r1) = reversed(self.st, c, range[0], range[1])?;
            (c, range) = (back, [r0, r1]);
            t0 = start(self.st, c, range);
        }
        let mut t1 = eval::project_curve(&self.st.g, c, range[0], range[1], ends[1]).0;
        if found.closed {
            let period = found.t[1] - found.t[0];
            if self.vertex(ed.v[0]) == self.vertex(ed.v[1]) {
                t1 = t0 + period;
            } else {
                while t1 <= t0 + 1e-12 {
                    t1 += period;
                }
            }
            // a closed spline is not periodic in its parameter: past its end it would be
            // extrapolated, so the run from t0 is refitted on [t0, t1]
            if t1 > range[1] + 1e-12 * period.max(1.0) && matches!(self.st.g.curves[c as usize], Curve::Nurbs(_)) {
                c = rewrap(self.st, c, range[0], period, t0, t1)?;
            }
        } else if t1 <= t0 {
            // ends crossed over: a change of topology
            return fail(Code::Unsupported, e, 4.0);
        }
        let last = self.surface(uses[uses.len() - 1].f);
        let stray = isect::deviation(&self.st.g, c, [t0, t1], sa, last);
        Ok(NewCurve { c, range: [t0, t1], same_pcurves: false, stray })
    }

    /// The branch of two surfaces' intersection that passes all the points.
    fn branch_through(&mut self, e: u32, sa: u32, sb: u32, points: &[V3]) -> R<isect::Branch> {
        // the new curve's extent: the old edge's and the points' (an offset curve can be larger
        // than the old one: a hole's grows with it), and some
        let mut bb = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        mass::edge_box(self.st, S::new(Kind::Edge, e), &mut bb);
        for q in points {
            for k in 0..3 {
                bb[k] = bb[k].min(q[k]);
                bb[k + 3] = bb[k + 3].max(q[k]);
            }
        }
        let more = 0.05 * dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]) + 10.0 * self.ltol;
        for k in 0..3 {
            bb[k] -= more;
            bb[k + 3] += more;
        }
        let g = &mut self.st.g;
        let (ba, bb_) = (isect::param_box(g, sa, &bb), isect::param_box(g, sb, &bb));
        let isect::Ss::Curves(branches) = isect::surf_surf(g, sa, ba, sb, bb_, &bb, self.ltol)? else { return fail(Code::Geometry, e, 2.0) };
        let mut best: Option<(f64, isect::Branch)> = None;
        for b in branches {
            let off = points.iter().map(|q| eval::project_curve(g, b.c, b.t[0], b.t[1], *q).1).fold(0.0, max);
            if best.map_or(true, |b| off < b.0) {
                best = Some((off, b));
            }
        }
        let (off, branch) = best.ok_or(Error::new(Code::Geometry, e, 3.0))?;
        if off > 100.0 * self.ltol { fail(Code::Geometry, e, off) } else { Ok(branch) }
    }

    // ------------------------------------------------------------------------ faces

    /// Every face use again, on its new surface with its new edges (None: vanished).
    fn new_faces(&mut self) -> R<Vec<Option<S>>> {
        let mut made = M::default();
        let mut out: Vec<Option<S>> = Vec::new();
        for i in 0..self.faces.len() {
            let f = self.faces[i];
            if self.gone_faces.contains(&f.idx()) {
                out.push(None);
                continue;
            }
            if let Some(new) = made.get(f.idx()) {
                out.push(Some(S::new(Kind::Face, new).xor(f.rev())));
                continue;
            }
            let changes = |e: &S| self.edges.get(e.idx()).is_some() || self.gone_edges.contains(&e.idx());
            if self.new_of(f.idx()).is_none() && !self.st.explore(f, Kind::Edge).iter().any(changes) {
                out.push(Some(f));
                continue;
            }
            let mut wires = Vec::new();
            for w in self.st.kids(f.fwd()).to_vec() {
                let kept = self.st.kids(w).iter().filter(|e| !self.gone_edges.contains(&e.idx()));
                let edges: Vec<S> = kept.map(|e| self.edges.get(e.idx()).map_or(*e, |n| S(n).xor(e.rev()))).collect();
                wires.push(self.st.wire(&edges)?.xor(w.rev()));
            }
            let fd = self.st.f[f.i()];
            let new = self.st.face(self.surface(f.idx()), &wires, fd.tol)?;
            made.set(f.idx(), new.idx());
            self.st.op_rec(self.op, H::Modified, fd.tag, self.st.f[new.i()].tag)?;
            out.push(Some(new.xor(f.rev())));
        }
        Ok(out)
    }
}

/// The containers again over the new faces (None: a face that vanished).
fn rebuild(st: &mut Store, s: S, faces: &mut dyn Iterator<Item = Option<S>>) -> R<S> {
    Ok(rebuild_o(st, s, faces)?.ok_or(Error::new(Code::Degenerate, s.0, 0.0))?)
}

fn rebuild_o(st: &mut Store, s: S, faces: &mut dyn Iterator<Item = Option<S>>) -> R<Option<S>> {
    match s.kind() {
        Kind::Face => faces.next().ok_or(Error::new(Code::Internal, s.0, 0.0)),
        Kind::Shell | Kind::Solid | Kind::Compound => {
            let kids = st.kids(s.fwd()).to_vec();
            let mut nk = Vec::new();
            for k in kids {
                if let Some(x) = rebuild_o(st, k.xor(s.rev()), faces)? {
                    nk.push(x.xor(s.rev()));
                }
            }
            if nk.is_empty() {
                return Ok(None);
            }
            let r = match s.kind() {
                Kind::Shell => st.shell(&nk)?,
                Kind::Solid => st.solid(&nk)?,
                _ => st.compound(&nk)?,
            };
            Ok(Some(r.xor(s.rev())))
        }
        _ => fail(Code::WrongKind, s.0, 0.0),
    }
}
