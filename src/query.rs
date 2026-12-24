//! Shape queries: minimum distance between shapes (BRepExtrema_DistShapeShape), closest
//! point on a shape, and ray casting (IntCurvesFace_ShapeIntersector).
//!
//! Distance: the shapes break into vertices, edges and faces; element pairs are visited
//! in order of their bounding-box distance and skipped once that bound exceeds the best
//! distance found. A pair's distance starts from the closest of its sample pairs and is
//! refined by Gauss-Newton on the parameters of both elements (points, curve parameters,
//! surface (u, v)); a face result counts only inside the face (its boundary is covered
//! by the edge and vertex pairs). A shape inside a solid is at distance 0, as in OCCT.
//!
//! Rays: line/surface roots from the intersection engine, kept where they fall inside
//! the face, sorted along the ray.

use crate::boolean::{self, FInfo};
use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::isect;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

/// Result of a distance query: distance, the closest points and the sub-shapes they lie on.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Near {
    pub d: f64,
    pub pa: V3,
    pub pb: V3,
    pub sa: S,
    pub sb: S,
}

/// A parametric element: point, curve over a range, or face surface over a uv box.
#[derive(Clone, Copy)]
enum Ent {
    P(V3),
    C(u32, [f64; 2]),
    F(u32, [f64; 4]),
}

impl Ent {
    fn k(&self) -> usize {
        match self {
            Ent::P(_) => 0,
            Ent::C(..) => 1,
            Ent::F(..) => 2,
        }
    }
    fn at(&self, st: &Store, x: &[f64; 2]) -> (V3, [V3; 2]) {
        match *self {
            Ent::P(p) => (p, [[0.0; 3]; 2]),
            Ent::C(c, _) => {
                let d = eval::curve(&st.g, c, x[0]);
                (d.p, [d.d1, [0.0; 3]])
            }
            Ent::F(s, _) => {
                let e = eval::surf(&st.g, s, x[0], x[1]);
                (e.p, [e.su, e.sv])
            }
        }
    }
    /// Second derivatives in its parameters: 00, 01, 11.
    fn bend(&self, st: &Store, x: &[f64; 2]) -> [V3; 3] {
        match *self {
            Ent::P(_) => [[0.0; 3]; 3],
            Ent::C(c, _) => [eval::curve(&st.g, c, x[0]).d2, [0.0; 3], [0.0; 3]],
            Ent::F(s, _) => {
                let e = eval::surf(&st.g, s, x[0], x[1]);
                [e.suu, e.suv, e.svv]
            }
        }
    }
    fn clamp(&self, x: &mut [f64; 2]) {
        match *self {
            Ent::C(_, r) => x[0] = clamp(x[0], r[0], r[1]),
            Ent::F(_, b) => {
                x[0] = clamp(x[0], b[0], b[1]);
                x[1] = clamp(x[1], b[2], b[3]);
            }
            _ => {}
        }
    }
    /// Sample parameters.
    fn samples(&self, st: &Store, fi: Option<&FInfo>) -> Vec<[f64; 2]> {
        match *self {
            Ent::P(_) => alloc::vec![[0.0; 2]],
            Ent::C(c, r) => {
                let n = isect::nsamples(&st.g, c, r[0], r[1]);
                spread(r[0], r[1], n).iter().map(|t| [*t, 0.0]).collect()
            }
            Ent::F(_, b) => {
                const N: usize = 14;
                let mut o = Vec::new();
                for i in 0..N + 1 {
                    for j in 0..N + 1 {
                        let q = [b[0] + (b[1] - b[0]) * (i as f64 + 0.5) / (N + 1) as f64, b[2] + (b[3] - b[2]) * (j as f64 + 0.5) / (N + 1) as f64];
                        if fi.map_or(true, |f| mass::inside_uv(&f.loops, q)) {
                            o.push(q);
                        }
                    }
                }
                o
            }
        }
    }
}

/// The closest points of a and b from the parameters given: Newton's method on half the squared
/// distance, damped. (Without the second derivatives, Gauss-Newton, it stalls where the distance
/// comes near a radius of curvature; it stands in where they lead uphill.)
fn refine(st: &Store, a: Ent, b: Ent, xa: &mut [f64; 2], xb: &mut [f64; 2]) -> f64 {
    let (ka, kb) = (a.k(), b.k());
    let n = ka + kb;
    let mut cur = { let (p, _) = a.at(st, xa); let (q, _) = b.at(st, xb); dist(p, q) };
    if n == 0 {
        return cur;
    }
    let mut lam = 1e-9;
    let mut newton = true;
    for _ in 0..100 {
        let (p, da) = a.at(st, xa);
        let (q, db) = b.at(st, xb);
        let r = sub(p, q);
        let mut j: [V3; 4] = [[0.0; 3]; 4];
        for i in 0..ka {
            j[i] = da[i];
        }
        for i in 0..kb {
            j[ka + i] = scale(db[i], -1.0);
        }
        // (J^T J + lam D) dz = -J^T r
        let mut m = [[0.0f64; 5]; 4];
        for i in 0..n {
            for k in 0..n {
                m[i][k] = dot(j[i], j[k]);
            }
            m[i][i] += lam * m[i][i].max(1e-30);
            m[i][4] = -dot(j[i], r);
        }
        if newton {
            for (e, x, at, k, sign) in [(a, &*xa, 0, ka, 1.0), (b, &*xb, ka, kb, -1.0)] {
                let h = e.bend(st, x).map(|h| sign * dot(h, r));
                for i in 0..k {
                    for l in 0..k {
                        m[at + i][at + l] += h[i + l];
                    }
                }
            }
        }
        for c in 0..n {
            let mut pv = c;
            for rr in c + 1..n {
                if abs(m[rr][c]) > abs(m[pv][c]) {
                    pv = rr;
                }
            }
            m.swap(c, pv);
            if abs(m[c][c]) < 1e-300 {
                continue;
            }
            for rr in 0..n {
                if rr != c {
                    let f = m[rr][c] / m[c][c];
                    for cc in c..5 {
                        m[rr][cc] -= f * m[c][cc];
                    }
                }
            }
        }
        let dz: Vec<f64> = (0..n).map(|i| if abs(m[i][i]) > 1e-300 { m[i][4] / m[i][i] } else { 0.0 }).collect();
        let (mut na, mut nb) = (*xa, *xb);
        for i in 0..ka {
            na[i] += dz[i];
        }
        for i in 0..kb {
            nb[i] += dz[ka + i];
        }
        a.clamp(&mut na);
        b.clamp(&mut nb);
        let d = dist(a.at(st, &na).0, b.at(st, &nb).0);
        if d < cur {
            let step = (0..ka).map(|i| abs(na[i] - xa[i])).chain((0..kb).map(|i| abs(nb[i] - xb[i]))).fold(0.0, max);
            *xa = na;
            *xb = nb;
            let gain = cur - d;
            cur = d;
            lam = (lam * 0.3).max(1e-12);
            if step < 1e-15 * (1.0 + abs(xa[0]) + abs(xb[0])) || gain < 1e-16 * (1.0 + d) {
                break;
            }
        } else if newton && lam < 1e-3 {
            newton = false;
        } else {
            newton = true;
            lam *= 10.0;
            if lam > 1e8 {
                break;
            }
        }
    }
    cur
}

struct Elems {
    v: Vec<S>,
    e: Vec<S>,
    f: Vec<FInfo>,
}

fn elems(st: &Store, s: S, tol: f64) -> R<Elems> {
    let v = st.explore(s, Kind::Vertex);
    let e: Vec<S> = st.explore(s, Kind::Edge).into_iter().filter(|e| st.e[e.i()].c != NONE).collect();
    let mut f = Vec::new();
    for x in st.explore(s, Kind::Face) {
        f.push(boolean::finfo(st, x, 0, tol)?);
    }
    Ok(Elems { v, e, f })
}

fn ent_box(st: &Store, el: &Elems, i: usize) -> [f64; 6] {
    let (nv, ne) = (el.v.len(), el.e.len());
    if i < nv {
        let p = st.v[el.v[i].i()].p;
        [p[0], p[1], p[2], p[0], p[1], p[2]]
    } else if i < nv + ne {
        let mut b = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
        mass::edge_box(st, el.e[i - nv], &mut b);
        b
    } else {
        el.f[i - nv - ne].b3
    }
}

fn ent_of(st: &Store, el: &Elems, i: usize) -> (Ent, S, Option<usize>) {
    let (nv, ne) = (el.v.len(), el.e.len());
    if i < nv {
        (Ent::P(st.v[el.v[i].i()].p), el.v[i], None)
    } else if i < nv + ne {
        let e = el.e[i - nv];
        let ed = st.e[e.i()];
        (Ent::C(ed.c, ed.t), e, None)
    } else {
        let fi = &el.f[i - nv - ne];
        (Ent::F(fi.s, fi.uvb), fi.f, Some(i - nv - ne))
    }
}

fn box_gap(a: &[f64; 6], b: &[f64; 6]) -> f64 {
    let mut s = 0.0;
    for k in 0..3 {
        let g = (a[k] - b[k + 3]).max(b[k] - a[k + 3]).max(0.0);
        s += g * g;
    }
    sqrt(s)
}

/// Minimum distance between two shapes (any kinds).
pub fn distance(st: &Store, a: S, b: S) -> R<Near> {
    st.chk(a, None)?;
    st.chk(b, None)?;
    let tol = st.tol.lin;
    let (ea, eb) = (elems(st, a, tol)?, elems(st, b, tol)?);
    let (na, nb) = (ea.v.len() + ea.e.len() + ea.f.len(), eb.v.len() + eb.e.len() + eb.f.len());
    if na == 0 || nb == 0 {
        return fail(Code::InvalidArg, if na == 0 { a.0 } else { b.0 }, 0.0);
    }
    // a shape inside a solid: distance 0 (OCCT's inner solution)
    for (x, ex, y, ey) in [(a, &ea, b, &eb), (b, &eb, a, &ea)] {
        if !st.explore(x, Kind::Solid).is_empty() {
            let probe = if let Some(v) = ey.v.first() { st.v[v.i()].p } else { continue };
            if boolean::classify(st, x, probe, tol)? == 1 {
                let near = Near { d: 0.0, pa: probe, pb: probe, sa: if x == a { a } else { ey.v[0] }, sb: if x == a { ey.v[0] } else { b } };
                let _ = (ex, y);
                return Ok(near);
            }
        }
    }
    let ba: Vec<[f64; 6]> = (0..na).map(|i| ent_box(st, &ea, i)).collect();
    let bb: Vec<[f64; 6]> = (0..nb).map(|i| ent_box(st, &eb, i)).collect();
    // pairs ordered by box gap (packed key: gap bits, then pair index)
    let mut keys: Vec<u64> = Vec::with_capacity(na * nb);
    let mut gaps: Vec<f64> = Vec::with_capacity(na * nb);
    for i in 0..na {
        for j in 0..nb {
            gaps.push(box_gap(&ba[i], &bb[j]));
        }
    }
    let mut order: Vec<u32> = (0..(na * nb) as u32).collect();
    for (k, g) in gaps.iter().enumerate() {
        keys.push(((g.to_bits() >> 22) << 22) | k as u64);
    }
    sort_u64(&mut keys);
    for (k, key) in keys.iter().enumerate() {
        order[k] = (key & ((1 << 22) - 1)) as u32;
    }
    if na * nb >= 1 << 22 {
        return fail(Code::Limit, NONE, (na * nb) as f64);
    }
    let mut best = Near { d: f64::MAX, pa: [0.0; 3], pb: [0.0; 3], sa: S(NONE), sb: S(NONE) };
    for &pi in &order {
        let (i, j) = (pi as usize / nb, pi as usize % nb);
        if gaps[pi as usize] >= best.d {
            break;
        }
        let (enta, sa, fa) = ent_of(st, &ea, i);
        let (entb, sb, fb) = ent_of(st, &eb, j);
        let fia = fa.map(|k| &ea.f[k]);
        let fib = fb.map(|k| &eb.f[k]);
        let (sa_, sb_) = (enta.samples(st, fia), entb.samples(st, fib));
        if sa_.is_empty() || sb_.is_empty() {
            continue;
        }
        let pa: Vec<V3> = sa_.iter().map(|x| enta.at(st, x).0).collect();
        let pb: Vec<V3> = sb_.iter().map(|x| entb.at(st, x).0).collect();
        // the three closest sample pairs as seeds
        let mut seeds: [(f64, usize, usize); 3] = [(f64::MAX, 0, 0); 3];
        for (x, p) in pa.iter().enumerate() {
            for (y, q) in pb.iter().enumerate() {
                let d = dist(*p, *q);
                if d < seeds[2].0 {
                    let mut k = 2;
                    while k > 0 && seeds[k - 1].0 > d {
                        seeds[k] = seeds[k - 1];
                        k -= 1;
                    }
                    seeds[k] = (d, x, y);
                }
            }
        }
        for sd in seeds {
            if sd.0 == f64::MAX {
                continue;
            }
            let (mut xa, mut xb) = (sa_[sd.1], sb_[sd.2]);
            let d = refine(st, enta, entb, &mut xa, &mut xb);
            if d >= best.d {
                continue;
            }
            let (p, q) = (enta.at(st, &xa).0, entb.at(st, &xb).0);
            // a face result must be inside the face and an edge result inside its range:
            // results on a boundary belong to the edge or vertex there
            let inside = |e: Ent, fi: Option<&FInfo>, x: [f64; 2], p: V3| match e {
                Ent::F(..) => boolean::in_face(st, fi.unwrap(), x, p, tol) == 1,
                Ent::C(_, r) => x[0] > r[0] + 1e-12 * (1.0 + abs(r[0])) && x[0] < r[1] - 1e-12 * (1.0 + abs(r[1])),
                Ent::P(_) => true,
            };
            if !inside(enta, fia, xa, p) || !inside(entb, fib, xb, q) {
                continue;
            }
            best = Near { d, pa: p, pb: q, sa, sb };
        }
    }
    if best.d == f64::MAX {
        return fail(Code::NotConverged, a.0, 0.0);
    }
    Ok(best)
}

/// Closest point of shape s to point p: distance d, the point pa on s and its sub-shape sa.
pub fn closest(st: &mut Store, s: S, p: V3) -> R<Near> {
    let m = st.mark();
    let v = st.vertex(p, 0.0)?;
    let r = distance(st, v, s);
    let _ = st.rollback(m);
    let r = r?;
    Ok(Near { d: r.d, pa: r.pb, pb: p, sa: r.sb, sb: S(NONE) })
}

/// One ray hit: parameter along the (unit) ray, point, face and its (u, v).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RayHit {
    pub t: f64,
    pub p: V3,
    pub f: S,
    pub uv: V2,
    pub tangent: bool,
}

/// Faces of s hit by the ray o + t d, 0 <= t <= tmax, sorted by t.
pub fn ray(st: &Store, s: S, o: V3, d: V3, tmax: f64) -> R<Vec<RayHit>> {
    st.chk(s, None)?;
    let d = unit(d, 1e-300).ok_or(crate::err::Error::new(Code::Degenerate, NONE, 0.0))?;
    let tol = st.tol.lin;
    let mut out: Vec<RayHit> = Vec::new();
    for f in st.explore(s, Kind::Face) {
        let fi = boolean::finfo(st, f, 0, tol)?;
        // clip the ray to the face's box
        let (mut t0, mut t1) = (0.0f64, tmax);
        for k in 0..3 {
            if abs(d[k]) < 1e-300 {
                if o[k] < fi.b3[k] || o[k] > fi.b3[k + 3] {
                    t1 = -1.0;
                }
                continue;
            }
            let (a, b) = ((fi.b3[k] - o[k]) / d[k], (fi.b3[k + 3] - o[k]) / d[k]);
            t0 = t0.max(a.min(b));
            t1 = t1.min(a.max(b));
        }
        if t1 < t0 {
            continue;
        }
        let m = 1e-6 * (1.0 + t1 - t0);
        for h in fi.line(st, o, d, (t0 - m).max(0.0), (t1 + m).min(tmax), tol) {
            if boolean::in_face(st, &fi, h.uv, h.p, tol) != 0 {
                out.push(RayHit { t: h.t, p: h.p, f, uv: h.uv, tangent: h.tangent });
            }
        }
    }
    crate::math::sort_by(&mut out, |x, y| x.t < y.t);
    Ok(out)
}

/// Sub-shapes of kind `k` of `root` that contain `s` (adjacency: faces of an edge, edges
/// of a vertex, the solid of a face, ...), forward references in first-visit order.
pub fn ancestors(st: &Store, root: S, s: S, k: Kind) -> R<Vec<S>> {
    st.chk(root, None)?;
    st.chk(s, None)?;
    let mut out: Vec<S> = Vec::new();
    st.walk(root, &mut |x, path| {
        if x.kind() == s.kind() && x.idx() == s.idx() {
            for p in path {
                if p.kind() == k && !out.iter().any(|q| q.idx() == p.idx()) {
                    out.push(p.fwd());
                }
            }
        }
    });
    Ok(out)
}
