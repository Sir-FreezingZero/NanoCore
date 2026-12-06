//! Rigid transforms (rotation + translation) of geometry. Used by sweeps for caps and,
//! from milestone 5, by the public transform operations (scale and mirror added there).
//! A rigid motion preserves every surface parameterisation, so pcurves are reused.

use crate::err::{R, NONE};
use crate::topo::{IdMap, Kind, Store, S};
use crate::geom::{Curve, Geo, Surf};
use crate::math::*;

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
    #[inline]
    pub fn dir(&self, v: V3) -> V3 {
        [dot(self.m[0], v), dot(self.m[1], v), dot(self.m[2], v)]
    }
    #[inline]
    pub fn pt(&self, p: V3) -> V3 {
        add(self.dir(p), self.t)
    }
    pub fn frame(&self, f: &Frame) -> Frame {
        Frame { o: self.pt(f.o), x: self.dir(f.x), z: self.dir(f.z) }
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

pub fn curve(g: &mut Geo, c: u32, tr: &Tr) -> R<u32> {
    let n = match g.curves[c as usize] {
        Curve::Line { o, d } => Curve::Line { o: tr.pt(o), d: tr.dir(d) },
        Curve::Conic { f, a, b } => Curve::Conic { f: tr.frame(&f), a, b },
        Curve::Nurbs(h) => Curve::Nurbs(copy_reals(g, &h, tr)),
    };
    g.curves.push(n);
    Ok(g.curves.len() as u32 - 1)
}

pub fn surf(g: &mut Geo, s: u32, tr: &Tr) -> R<u32> {
    let n = match g.surfs[s as usize] {
        Surf::Plane { f } => Surf::Plane { f: tr.frame(&f) },
        Surf::Cyl { f, r } => Surf::Cyl { f: tr.frame(&f), r },
        Surf::Cone { f, r, a } => Surf::Cone { f: tr.frame(&f), r, a },
        Surf::Sphere { f, r } => Surf::Sphere { f: tr.frame(&f), r },
        Surf::Torus { f, big, r } => Surf::Torus { f: tr.frame(&f), big, r },
        Surf::Nurbs(h) => Surf::Nurbs(copy_reals(g, &h, tr)),
        Surf::Extrusion { c, d } => Surf::Extrusion { c: curve(g, c, tr)?, d: tr.dir(d) },
        Surf::Revolution { c, o, a } => Surf::Revolution { c: curve(g, c, tr)?, o: tr.pt(o), a: tr.dir(a) },
        Surf::Offset { s: b, d } => Surf::Offset { s: surf(g, b, tr)?, d },
    };
    g.surfs.push(n);
    Ok(g.surfs.len() as u32 - 1)
}

/// Deep copy of a shape under a rigid transform. Shared sub-shapes stay shared in the
/// copy; pcurves are reused (a rigid motion keeps surface parameterisations).
pub fn shape(st: &mut Store, s: S, tr: &Tr) -> R<S> {
    let mut maps: [IdMap; 8] = core::array::from_fn(|_| IdMap::new(64));
    copy(st, s, tr, &mut maps)
}

fn copy(st: &mut Store, s: S, tr: &Tr, m: &mut [IdMap; 8]) -> R<S> {
    let k = s.kind() as usize;
    if let Some(i) = m[k].get(s.idx()) {
        return Ok(S::new(s.kind(), i).xor(s.rev()));
    }
    let n = match s.kind() {
        Kind::Vertex => {
            let v = st.v[s.i()];
            st.vertex(tr.pt(v.p), v.tol)?
        }
        Kind::Edge => {
            let e = st.e[s.i()];
            let a = copy(st, S::new(Kind::Vertex, e.v[0]), tr, m)?;
            let b = copy(st, S::new(Kind::Vertex, e.v[1]), tr, m)?;
            let c = if e.c == NONE { NONE } else { curve(&mut st.g, e.c, tr)? };
            st.edge(c, e.t[0], e.t[1], a, b, e.tol)?
        }
        Kind::Face => {
            let f = st.f[s.i()];
            let ns = match m[7].get(f.s) {
                Some(x) => x,
                None => {
                    let x = surf(&mut st.g, f.s, tr)?;
                    m[7].insert(f.s, x);
                    x
                }
            };
            let mut ws = alloc::vec::Vec::new();
            for w in st.kids(s.fwd()).to_vec() {
                ws.push(copy(st, w, tr, m)?);
            }
            for w in st.kids(s.fwd()).to_vec() {
                for e in st.kids(w).to_vec() {
                    let ne = S::new(Kind::Edge, m[1].get(e.idx()).unwrap());
                    if let Some(pc) = st.pcurve(e, f.s) {
                        if st.pcurve(ne, ns).is_none() {
                            st.add_pcurve(ne, ns, pc)?;
                        }
                    }
                }
            }
            st.face(ns, &ws, f.tol)?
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
                assert!(dist(tr2.pt(eval::curve(&g, c, t).p), eval::curve(&g, c2, t).p) < 1e-13);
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
