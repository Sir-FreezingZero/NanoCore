//! Similarity transforms of geometry and shapes: rotation, translation, uniform scale and
//! reflection (mirror). Used by sweeps for caps and by the public transform operations.
//!
//! Every curve and surface keeps an exact representation. A curve keeps its parameter
//! (lines scale it by the factor s). A surface's parameters map by a diagonal map
//! (u, v) -> (ku u, kv v): planes (s, +-s), cylinders/cones/spheres/tori/revolutions
//! (+-1 in u, s or 1 in v), extrusions and B-splines (identity up to s on line
//! parameters). pcurves are mapped the same way. A reflection either reverses the uv
//! orientation (wires are then reversed) or flips the normal (the face is then reversed),
//! so faces stay outward with counter-clockwise loops.

use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::topo::{IdMap, Kind, Store, S};
use crate::geom::{Curve, Geo, Surf};
use crate::math::*;
use alloc::vec::Vec;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tr {
    /// rows of the rotation matrix
    pub m: [V3; 3],
    pub t: V3,
}

impl Tr {
    pub const ID: Tr = Tr { m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] };
    pub fn translate(t: V3) -> Tr {
        Tr { t, ..Tr::ID }
    }
    /// Rotation by angle about the axis through `o` with unit direction `a`.
    pub fn rotate(o: V3, a: V3, ang: f64) -> Tr {
        let (s, c) = sincos(ang);
        let k = 1.0 - c;
        let [x, y, z] = a;
        let m = [
            [c + x * x * k, x * y * k - z * s, x * z * k + y * s],
            [y * x * k + z * s, c + y * y * k, y * z * k - x * s],
            [z * x * k - y * s, z * y * k + x * s, c + z * z * k],
        ];
        let r = Tr { m, t: [0.0; 3] };
        Tr { m, t: sub(o, r.dir(o)) }
    }
    /// The move that takes frame a (rows, right-handed) at p to frame b at q.
    pub fn between(a: &[V3; 3], p: V3, b: &[V3; 3], q: V3) -> Tr {
        let m = [0, 1, 2].map(|i| [0, 1, 2].map(|j| (0..3).map(|k| b[k][i] * a[k][j]).sum()));
        let r = Tr { m, t: [0.0; 3] };
        Tr { m, t: sub(q, r.dir(p)) }
    }
    /// Uniform scale by `k` about point c.
    pub fn scale(c: V3, k: f64) -> Tr {
        let m = [[k, 0.0, 0.0], [0.0, k, 0.0], [0.0, 0.0, k]];
        Tr { m, t: sub(c, scale(c, k)) }
    }
    /// Reflection in the plane through o with unit normal n.
    pub fn mirror(o: V3, n: V3) -> Tr {
        let m = [
            [1.0 - 2.0 * n[0] * n[0], -2.0 * n[0] * n[1], -2.0 * n[0] * n[2]],
            [-2.0 * n[1] * n[0], 1.0 - 2.0 * n[1] * n[1], -2.0 * n[1] * n[2]],
            [-2.0 * n[2] * n[0], -2.0 * n[2] * n[1], 1.0 - 2.0 * n[2] * n[2]],
        ];
        let r = Tr { m, t: [0.0; 3] };
        Tr { m, t: sub(o, r.dir(o)) }
    }
    /// Scale factor of a similarity: exactly 1 for a rotation, whose rows computed in
    /// floating point are of length 1 only to a few ulps (no copy then rescales lengths,
    /// parameters and 2D curves by 1 + 1e-16).
    pub fn factor(&self) -> f64 {
        let k = len(self.m[0]);
        if abs(k - 1.0) <= 1e-12 { 1.0 } else { k }
    }
    /// True for a reflection (negative determinant).
    pub fn improper(&self) -> bool {
        dot(self.m[0], cross(self.m[1], self.m[2])) < 0.0
    }
    /// A similarity: rows orthogonal and of equal length.
    pub fn is_similarity(&self) -> bool {
        let s = self.factor();
        s > 1e-12
            && (0..3).all(|i| abs(len(self.m[i]) - s) < 1e-9 * s && (0..3).all(|j| j == i || abs(dot(self.m[i], self.m[j])) < 1e-9 * s * s))
            && self.t.iter().all(|x| x.is_finite())
    }
    /// Unit direction of a transformed unit vector (scale removed).
    pub fn udir(&self, v: V3) -> V3 {
        scale(self.dir(v), 1.0 / self.factor())
    }
    #[inline]
    pub fn dir(&self, v: V3) -> V3 {
        [dot(self.m[0], v), dot(self.m[1], v), dot(self.m[2], v)]
    }
    #[inline]
    pub fn pt(&self, p: V3) -> V3 {
        add(self.dir(p), self.t)
    }
    /// Transformed frame (right-handed: a reflection flips the y axis, see `surf`).
    pub fn frame(&self, f: &Frame) -> Frame {
        Frame { o: self.pt(f.o), x: self.udir(f.x), z: self.udir(f.z) }
    }
}

fn copy_reals(g: &mut Geo, h: &crate::geom::Nurbs, tr: &Tr) -> crate::geom::Nurbs {
    let mut nh = *h;
    nh.off = g.reals.len() as u32;
    let n = h.len();
    let start = h.off as usize;
    let cp = h.cps() - start;
    let ncp = h.ncp() as usize;
    for i in 0..n {
        let x = g.reals[start + i];
        g.reals.push(x);
    }
    if h.dim == 3 {
        for k in 0..ncp {
            let o = nh.off as usize + cp + 3 * k;
            let p = tr.pt([g.reals[o], g.reals[o + 1], g.reals[o + 2]]);
            g.reals[o..o + 3].copy_from_slice(&p);
        }
    }
    nh
}

/// Factor on the parameter of curve c under tr (s for lines, 1 otherwise).
pub fn curve_k(g: &Geo, c: u32, tr: &Tr) -> f64 {
    if c != NONE && matches!(g.curves[c as usize], Curve::Line { .. }) { tr.factor() } else { 1.0 }
}

/// Transformed curve with the same parameter (lines: parameter times the factor).
pub fn curve(g: &mut Geo, c: u32, tr: &Tr) -> R<u32> {
    let s = tr.factor();
    let n = match g.curves[c as usize] {
        Curve::Line { o, d } => Curve::Line { o: tr.pt(o), d: tr.udir(d) },
        Curve::Conic { f, a, b } => {
            // a reflection keeps the parameter if the frame's z is flipped (then y = M y)
            let mut nf = tr.frame(&f);
            if tr.improper() {
                nf.z = scale(nf.z, -1.0);
            }
            Curve::Conic { f: nf, a: a * s, b: b * s }
        }
        Curve::Nurbs(h) => Curve::Nurbs(copy_reals(g, &h, tr)),
    };
    g.curves.push(n);
    Ok(g.curves.len() as u32 - 1)
}

pub fn surf(g: &mut Geo, s: u32, tr: &Tr) -> R<u32> {
    Ok(surf_map(g, s, tr)?.0)
}

/// Transformed surface and the diagonal map of its parameters (ku, kv): a point at
/// (u, v) on s lands at (ku u, kv v) on the new surface.
pub fn surf_map(g: &mut Geo, s: u32, tr: &Tr) -> R<(u32, V2)> {
    let k = tr.factor();
    let sg = if tr.improper() { -1.0 } else { 1.0 };
    let (n, map) = match g.surfs[s as usize] {
        Surf::Plane { f } => (Surf::Plane { f: tr.frame(&f) }, [k, sg * k]),
        Surf::Cyl { f, r } => (Surf::Cyl { f: tr.frame(&f), r: r * k }, [sg, k]),
        Surf::Cone { f, r, a } => (Surf::Cone { f: tr.frame(&f), r: r * k, a }, [sg, k]),
        Surf::Sphere { f, r } => (Surf::Sphere { f: tr.frame(&f), r: r * k }, [sg, 1.0]),
        Surf::Torus { f, big, r } => (Surf::Torus { f: tr.frame(&f), big: big * k, r: r * k }, [sg, 1.0]),
        Surf::Nurbs(h) => (Surf::Nurbs(copy_reals(g, &h, tr)), [1.0, 1.0]),
        Surf::Extrusion { c, d } => {
            let kc = curve_k(g, c, tr);
            (Surf::Extrusion { c: curve(g, c, tr)?, d: tr.udir(d) }, [kc, k])
        }
        Surf::Revolution { c, o, a } => {
            let kc = curve_k(g, c, tr);
            (Surf::Revolution { c: curve(g, c, tr)?, o: tr.pt(o), a: tr.udir(a) }, [sg, kc])
        }
        Surf::Offset { s: b, d } => {
            let (nb, m) = surf_map(g, b, tr)?;
            // the base normal flips when the map keeps uv orientation under a reflection
            let flip = if m[0] * m[1] > 0.0 { sg } else { -sg };
            (Surf::Offset { s: nb, d: d * k * flip }, m)
        }
    };
    g.surfs.push(n);
    Ok((g.surfs.len() as u32 - 1, map))
}

/// The parameter map of surface s under tr (as `surf_map`, without a new surface).
fn surf_k(st: &mut Store, s: u32, tr: &Tr) -> V2 {
    let n = st.g.surfs.len();
    let r = surf_map(&mut st.g, s, tr).map(|x| x.1).unwrap_or([1.0, 1.0]);
    st.g.surfs.truncate(n);
    r
}

/// A 2D curve mapped by (u, v) -> (m0 u, m1 v) and reparameterised by t -> ts t.
pub fn map_c2(g: &mut Geo, c: u32, m: V2, ts: f64) -> R<u32> {
    if m == [1.0, 1.0] && ts == 1.0 {
        return Ok(c);
    }
    match g.curves2[c as usize] {
        crate::geom::Curve2::Line { o, d } => g.line2([m[0] * o[0], m[1] * o[1]], [m[0] * d[0] / ts, m[1] * d[1] / ts]),
        crate::geom::Curve2::Conic { o, x, a, b, ccw } => {
            if abs(abs(m[0]) - abs(m[1])) > 1e-12 * abs(m[0]) || ts != 1.0 {
                return fail(Code::Unsupported, c, 0.0);
            }
            let kk = abs(m[0]);
            g.conic2([m[0] * o[0], m[1] * o[1]], [m[0] * x[0] / kk, m[1] * x[1] / kk], a * kk, b * kk, ccw != (m[0] * m[1] < 0.0))
        }
        crate::geom::Curve2::Nurbs(h) => {
            let n = h.n[0] as usize;
            let cp = h.cps();
            let pts: alloc::vec::Vec<V2> = (0..n).map(|i| [m[0] * g.reals[cp + 2 * i], m[1] * g.reals[cp + 2 * i + 1]]).collect();
            let (ko, nk) = h.knots_u();
            let kn: alloc::vec::Vec<f64> = g.reals[ko..ko + nk].iter().map(|t| t * ts).collect();
            let w: Option<alloc::vec::Vec<f64>> = if h.rational { Some(g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
            g.nurbs_curve2(h.deg[0] as u32, &pts, w.as_deref(), &kn)
        }
    }
}

/// The transform as a recorded operation: every face, edge and vertex of `s` is
/// Modified into its image (BRepBuilderAPI_Transform history).
pub fn transform(st: &mut Store, s: S, tr: &Tr) -> R<S> {
    st.chk(s, None)?;
    if !tr.is_similarity() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    let mut maps: [IdMap; 8] = core::array::from_fn(|_| IdMap::new(64));
    let r = copy(st, s, tr, &mut maps)?;
    copy_attrs(st, &maps);
    let mut params = alloc::vec::Vec::new();
    for row in tr.m {
        for x in row {
            params.extend_from_slice(&x.to_le_bytes());
        }
    }
    for x in tr.t {
        params.extend_from_slice(&x.to_le_bytes());
    }
    let op = st.op_begin(40, &params, &[s]);
    for k in [Kind::Vertex, Kind::Edge, Kind::Face] {
        for x in st.explore(s, k) {
            if let Some(n) = maps[k as usize].get(x.idx()) {
                let (a, b) = match k {
                    Kind::Vertex => (st.v[x.i()].tag, st.v[n as usize].tag),
                    Kind::Edge => (st.e[x.i()].tag, st.e[n as usize].tag),
                    _ => (st.f[x.i()].tag, st.f[n as usize].tag),
                };
                st.op_rec(op, crate::lineage::H::Modified, a, b)?;
            }
        }
    }
    st.op_end(op, r);
    Ok(r)
}

/// Deep copy of a shape under a similarity transform. Shared sub-shapes stay shared in
/// the copy; pcurves are mapped with their surfaces.
pub fn shape(st: &mut Store, s: S, tr: &Tr) -> R<S> {
    if !tr.is_similarity() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    let mut maps: [IdMap; 8] = core::array::from_fn(|_| IdMap::new(64));
    let r = copy(st, s, tr, &mut maps)?;
    copy_attrs(st, &maps);
    Ok(r)
}

/// Names and colours of copied sub-shapes go to their images.
fn copy_attrs(st: &mut Store, m: &[IdMap; 8]) {
    let n = st.attrs.len();
    for i in 0..n {
        let a = st.attrs[i];
        let s = S(a.s);
        if let Some(j) = m[s.kind() as usize].get(s.idx()) {
            st.attrs.push(crate::topo::Attr { s: S::new(s.kind(), j).0, ..a });
        }
    }
}

fn copy(st: &mut Store, s: S, tr: &Tr, m: &mut [IdMap; 8]) -> R<S> {
    let k = s.kind() as usize;
    if let Some(i) = m[k].get(s.idx()) {
        return Ok(S::new(s.kind(), i).xor(s.rev()));
    }
    let n = match s.kind() {
        Kind::Vertex => {
            let v = st.v[s.i()];
            st.vertex(tr.pt(v.p), v.tol * tr.factor())?
        }
        Kind::Edge => {
            let e = st.e[s.i()];
            let a = copy(st, S::new(Kind::Vertex, e.v[0]), tr, m)?;
            let b = copy(st, S::new(Kind::Vertex, e.v[1]), tr, m)?;
            let kc = curve_k(&st.g, e.c, tr);
            let c = if e.c == NONE { NONE } else { curve(&mut st.g, e.c, tr)? };
            st.edge(c, e.t[0] * kc, e.t[1] * kc, a, b, e.tol * tr.factor())?
        }
        Kind::Face => {
            let f = st.f[s.i()];
            let (ns, map) = match m[7].get(f.s) {
                Some(x) => (x, surf_k(st, f.s, tr)),
                None => {
                    let (x, mp) = surf_map(&mut st.g, f.s, tr)?;
                    m[7].insert(f.s, x);
                    (x, mp)
                }
            };
            let reverse_uv = map[0] * map[1] < 0.0;
            let mut ws = alloc::vec::Vec::new();
            for w in st.kids(s.fwd()).to_vec() {
                let es: alloc::vec::Vec<S> = st.kids(w).to_vec();
                let mut ne = alloc::vec::Vec::with_capacity(es.len());
                for e in &es {
                    ne.push(copy(st, e.xor(w.rev()), tr, m)?);
                }
                if reverse_uv {
                    // the uv orientation is reversed: traverse the loop the other way
                    ne.reverse();
                    for e in ne.iter_mut() {
                        *e = e.flip();
                    }
                }
                ws.push(st.wire(&ne)?);
            }
            for w in st.kids(s.fwd()).to_vec() {
                for e in st.kids(w).to_vec() {
                    let ne = S::new(Kind::Edge, m[1].get(e.idx()).unwrap());
                    if let Some(pc) = st.pcurve(e, f.s) {
                        if st.pcurve(ne, ns).is_none() {
                            let ts = curve_k(&st.g, st.e[e.i()].c, tr);
                            let a = map_c2(&mut st.g, pc[0], map, ts)?;
                            let b = if pc[1] == NONE { NONE } else { map_c2(&mut st.g, pc[1], map, ts)? };
                            // a reversed traversal swaps the roles of a seam's two curves
                            let pair = if reverse_uv && b != NONE { [b, a] } else { [a, b] };
                            st.add_pcurve(ne, ns, pair)?;
                        }
                    }
                }
            }
            let nf = st.face(ns, &ws, f.tol * tr.factor())?;
            // a reflection that keeps the uv orientation flips the normal
            if tr.improper() && !reverse_uv { nf.flip() } else { nf }
        }
        _ => {
            let mut kids = alloc::vec::Vec::new();
            for c in st.kids(s.fwd()).to_vec() {
                kids.push(copy(st, c, tr, m)?);
            }
            match s.kind() {
                Kind::Wire => st.wire(&kids)?,
                Kind::Shell => st.shell(&kids)?,
                Kind::Solid => st.solid(&kids)?,
                _ => st.compound(&kids)?,
            }
        }
    };
    m[k].insert(s.idx(), n.idx());
    Ok(n.xor(s.rev()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval;
    #[test]
    fn rigid_transforms_commute_with_evaluation() {
        let mut g = Geo::default();
        let tr = Tr::rotate([1.0, 2.0, 0.0], unit([0.2, 0.3, 1.0], 0.0).unwrap(), 0.7);
        let tr2 = Tr { t: add(tr.t, [5.0, -1.0, 2.0]), ..tr };
        let f = Frame::new([0.5, 0.0, 1.0], [0.0, 1.0, 1.0], None).unwrap();
        let cs = [g.conic(f, 2.0, 1.0).unwrap(), g.bezier_curve(&[[0.0; 3], [1.0, 2.0, 0.0], [3.0, 0.0, 1.0]], Some(&[1.0, 3.0, 1.0])).unwrap()];
        for c in cs {
            let c2 = curve(&mut g, c, &tr2).unwrap();
            for t in [0.1, 0.5, 0.9] {
                assert!(dist(tr2.pt(eval::curve_pt(&g, c, t)), eval::curve_pt(&g, c2, t)) < 1e-13);
            }
        }
        let ss = [g.torus(f, 4.0, 1.0).unwrap(), g.revolution(cs[1], [0.0; 3], [0.0, 0.0, 1.0]).unwrap(), g.cone(f, 1.0, 0.3).unwrap()];
        for s in ss {
            let s2 = surf(&mut g, s, &tr2).unwrap();
            let a = eval::surf(&g, s, 0.3, 0.6);
            let b = eval::surf(&g, s2, 0.3, 0.6);
            assert!(dist(tr2.pt(a.p), b.p) < 1e-12 && dist(tr2.dir(a.su), b.su) < 1e-12);
        }
        // rotation about an axis keeps axis points fixed
        let p = [1.0, 2.0, 0.0];
        assert!(dist(tr.pt(madd(p, unit([0.2, 0.3, 1.0], 0.0).unwrap(), 3.0)), madd(p, unit([0.2, 0.3, 1.0], 0.0).unwrap(), 3.0)) < 1e-14);
    }
}

/// Linear pattern: `n` copies of `s` translated by 0, step, 2 step, ... fused into one
/// shape (a compound of solids where copies do not touch).
pub fn linear_pattern(st: &mut Store, s: S, step: V3, n: usize) -> R<S> {
    pattern(st, s, n, &|i| Tr::translate(scale(step, i as f64)))
}

/// Circular pattern: `n` copies of `s` rotated by 0, ang, 2 ang, ... about the axis
/// through `o` along `axis`, fused.
pub fn circular_pattern(st: &mut Store, s: S, o: V3, axis: V3, ang: f64, n: usize) -> R<S> {
    let a = unit(axis, 1e-300).ok_or(crate::err::Error::new(Code::Degenerate, NONE, 0.0))?;
    pattern(st, s, n, &|i| Tr::rotate(o, a, ang * i as f64))
}

fn pattern(st: &mut Store, s: S, n: usize, tr: &dyn Fn(usize) -> Tr) -> R<S> {
    st.chk(s, None)?;
    if n == 0 || n > 10000 {
        return fail(Code::InvalidArg, NONE, n as f64);
    }
    let mut copies = alloc::vec![s];
    for i in 1..n {
        let t = tr(i);
        copies.push(transform(st, s, &t)?);
    }
    if n == 1 {
        return Ok(s);
    }
    let r = crate::boolean::boolean(st, crate::boolean::Op::Fuse, &copies, 0.0)?;
    crate::heal::unify(st, r)
}

/// 3D iso-parametric curve of surface s at parameter `at` in direction k (k = 0:
/// u fixed, curve in v; k = 1: v fixed, curve in u). Its parameter equals the free
/// surface parameter.
pub fn iso_curve(g: &mut Geo, s: u32, k: usize, at: f64) -> R<u32> {
    let sf = g.surfs[s as usize];
    match (sf, k) {
        (Surf::Cyl { f, r }, 0) => {
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            g.line(madd(f.o, rad, r), f.z)
        }
        (Surf::Cone { f, r, a }, 0) => {
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            let (sa, ca) = sincos(a);
            g.line(madd(f.o, rad, r), add(scale(rad, sa), scale(f.z, ca)))
        }
        (Surf::Sphere { f, r }, 0) | (Surf::Torus { f, r, .. }, 0) => {
            let big = if let Surf::Torus { big, .. } = sf { big } else { 0.0 };
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            let fr = Frame { o: madd(f.o, rad, big), x: rad, z: cross(rad, f.z) };
            g.conic(fr, r, r)
        }
        (Surf::Torus { f, big, r }, 1) => {
            let (sn, cs) = sincos(at);
            g.conic(Frame { o: madd(f.o, f.z, r * sn), x: f.x, z: f.z }, big + r * cs, big + r * cs)
        }
        (Surf::Revolution { c, o, a }, 0) => curve(g, c, &Tr::rotate(o, a, at)),
        (Surf::Revolution { c, o, a }, 1) => {
            let p = eval::curve_pt(g, c, at);
            let foot = madd(o, a, dot(sub(p, o), a));
            let out = sub(p, foot);
            let r = len(out);
            g.conic(Frame { o: foot, x: scale(out, 1.0 / r.max(1e-300)), z: a }, r, r)
        }
        (Surf::Extrusion { c, d }, 1) => curve(g, c, &Tr::translate(scale(d, at))),
        (Surf::Extrusion { c, d }, 0) => {
            let q = eval::curve_pt(g, c, at);
            g.line(q, d)
        }
        (Surf::Nurbs(h), _) => {
            // exact iso-curve: combine control rows with the basis at `at`
            let (dirk, other) = (k, 1 - k);
            let (ko, nk) = if dirk == 0 { h.knots_u() } else { h.knots_v() };
            let kn: Vec<f64> = g.reals[ko..ko + nk].to_vec();
            let p = h.deg[dirk] as usize;
            let nn = h.n[dirk] as usize;
            let i = eval::span(&kn, nn, p, at);
            let mut b = [[0.0; eval::MAXP]; 3];
            eval::basis(&kn, i, p, at, 0, &mut b);
            let m = h.n[other] as usize;
            let nv = h.n[1] as usize;
            let cp = h.cps();
            let wo = h.weights();
            let mut pts = Vec::with_capacity(m);
            let mut ws = Vec::with_capacity(m);
            for j in 0..m {
                let mut acc = [0.0; 4];
                for r in 0..p + 1 {
                    let ii = i - p + r;
                    let idx = if dirk == 0 { ii * nv + j } else { j * nv + ii };
                    let w = if h.rational { g.reals[wo + idx] } else { 1.0 };
                    for c in 0..3 {
                        acc[c] += b[0][r] * w * g.reals[cp + 3 * idx + c];
                    }
                    acc[3] += b[0][r] * w;
                }
                pts.push([acc[0] / acc[3], acc[1] / acc[3], acc[2] / acc[3]]);
                ws.push(acc[3]);
            }
            let (ko2, nk2) = if other == 0 { h.knots_u() } else { h.knots_v() };
            let kn2: Vec<f64> = g.reals[ko2..ko2 + nk2].to_vec();
            g.nurbs_curve(h.deg[other] as u32, &pts, if h.rational { Some(&ws) } else { None }, &kn2)
        }
        _ => fail(Code::Unsupported, s, 10.0 + k as f64),
    }
}
