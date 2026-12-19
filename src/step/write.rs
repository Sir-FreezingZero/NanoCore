//! STEP export (AP214 "automotive_design" or AP203 "config_control_design").
//!
//! Writes a minimal product structure (one part), the unit context (millimetre,
//! radian, steradian, uncertainty = the kernel's linear tolerance) and an
//! ADVANCED_BREP_SHAPE_REPRESENTATION with every solid (MANIFOLD_SOLID_BREP or
//! BREP_WITH_VOIDS) and every free shell (SHELL_BASED_SURFACE_MODEL) under the root.
//! Geometry is written exactly (lines, circles, ellipses, B-splines incl. rational,
//! analytic surfaces, extrusion/revolution/offset surfaces). Degenerate edges are
//! omitted (STEP has none); readers rebuild them at poles. Output is deterministic.

use super::p21::{fmt_num, fmt_uint};
use crate::math::Frame;
use crate::err::{fail, Code, R, NONE};
use crate::geom::{Curve, Nurbs, Surf};
use crate::math::*;
use crate::topo::{IdMap, Kind, Store, S};
use alloc::vec::Vec;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Schema {
    Ap214,
    Ap203,
}

struct W<'a> {
    st: &'a Store,
    out: Vec<u8>,
    n: u32,
    curves: IdMap,
    surfs: IdMap,
    verts: IdMap,
    edges: IdMap,
    faces: IdMap,
    /// 2D parameter-space context (created on first pcurve)
    ctx2: u32,
    /// (representation, its origin placement) of written assembly nodes
    origins: Vec<(u32, u32)>,
    /// surface -> whole periods added to its pcurves (closed B-splines: see `shift`)
    shifts: Vec<(u32, V2)>,
}

/// A small builder for one entity's text.
struct E(Vec<u8>);
impl E {
    fn new(name: &str) -> E {
        let mut v = Vec::with_capacity(64);
        v.extend_from_slice(name.as_bytes());
        v.push(b'(');
        E(v)
    }
    fn sep(&mut self) {
        let l = *self.0.last().unwrap();
        if l != b'(' {
            self.0.push(b',');
        }
    }
    fn s(mut self, t: &str) -> E {
        self.sep();
        self.0.push(b'\'');
        self.0.extend_from_slice(t.as_bytes());
        self.0.push(b'\'');
        self
    }
    /// Quoted text from bytes: ' doubled, non-printable / non-ASCII bytes as \X\hh.
    fn t(mut self, t: &[u8]) -> E {
        self.sep();
        self.0.push(b'\'');
        for &c in t {
            if c == b'\'' {
                self.0.extend_from_slice(b"''");
            } else if c == b'\\' {
                self.0.extend_from_slice(b"\\\\");
            } else if (32..127).contains(&c) {
                self.0.push(c);
            } else {
                const H: &[u8; 16] = b"0123456789ABCDEF";
                self.0.extend_from_slice(b"\\X\\");
                self.0.push(H[(c >> 4) as usize]);
                self.0.push(H[(c & 15) as usize]);
            }
        }
        self.0.push(b'\'');
        self
    }
    fn raw(mut self, t: &str) -> E {
        self.sep();
        self.0.extend_from_slice(t.as_bytes());
        self
    }
    fn r(mut self, id: u32) -> E {
        self.sep();
        self.0.push(b'#');
        fmt_uint(id as u64, &mut self.0);
        self
    }
    fn f(mut self, x: f64) -> E {
        self.sep();
        fmt_num(x, &mut self.0);
        self
    }
    fn i(mut self, x: u64) -> E {
        self.sep();
        fmt_uint(x, &mut self.0);
        self
    }
    fn b(self, x: bool) -> E {
        self.raw(if x { ".T." } else { ".F." })
    }
    fn refs(mut self, ids: &[u32]) -> E {
        self.sep();
        self.0.push(b'(');
        for (k, id) in ids.iter().enumerate() {
            if k > 0 {
                self.0.push(b',');
            }
            self.0.push(b'#');
            fmt_uint(*id as u64, &mut self.0);
        }
        self.0.push(b')');
        self
    }
    fn nums(mut self, xs: &[f64]) -> E {
        self.sep();
        self.0.push(b'(');
        for (k, x) in xs.iter().enumerate() {
            if k > 0 {
                self.0.push(b',');
            }
            fmt_num(*x, &mut self.0);
        }
        self.0.push(b')');
        self
    }
    fn ints(mut self, xs: &[u64]) -> E {
        self.sep();
        self.0.push(b'(');
        for (k, x) in xs.iter().enumerate() {
            if k > 0 {
                self.0.push(b',');
            }
            fmt_uint(*x, &mut self.0);
        }
        self.0.push(b')');
        self
    }
    fn done(mut self) -> Vec<u8> {
        self.0.push(b')');
        self.0
    }
}

/// "(#a,#b,...)"
fn ref_list(ids: &[u32]) -> Vec<u8> {
    let mut v = alloc::vec![b'('];
    for (k, id) in ids.iter().enumerate() {
        if k > 0 {
            v.push(b',');
        }
        v.push(b'#');
        fmt_uint(*id as u64, &mut v);
    }
    v.push(b')');
    v
}
/// "(x,y,...)"
fn num_list(xs: &[f64]) -> Vec<u8> {
    let mut v = alloc::vec![b'('];
    for (k, x) in xs.iter().enumerate() {
        if k > 0 {
            v.push(b',');
        }
        fmt_num(*x, &mut v);
    }
    v.push(b')');
    v
}

/// Distinct knots and multiplicities.
fn knots(k: &[f64]) -> (Vec<u64>, Vec<f64>) {
    let (mut m, mut v): (Vec<u64>, Vec<f64>) = (Vec::new(), Vec::new());
    for &x in k {
        if v.last() == Some(&x) {
            *m.last_mut().unwrap() += 1;
        } else {
            v.push(x);
            m.push(1);
        }
    }
    (m, v)
}

impl<'a> W<'a> {
    fn emit(&mut self, body: Vec<u8>) -> u32 {
        self.n += 1;
        self.out.push(b'#');
        fmt_uint(self.n as u64, &mut self.out);
        self.out.push(b'=');
        self.out.extend_from_slice(&body);
        self.out.extend_from_slice(b";\n");
        self.n
    }
    fn pt(&mut self, p: V3) -> u32 {
        let b = E::new("CARTESIAN_POINT").s("").nums(&p).done();
        self.emit(b)
    }
    fn dir(&mut self, d: V3) -> u32 {
        let b = E::new("DIRECTION").s("").nums(&d).done();
        self.emit(b)
    }
    fn ax3(&mut self, f: &Frame) -> u32 {
        let (p, z, x) = (self.pt(f.o), self.dir(f.z), self.dir(f.x));
        let b = E::new("AXIS2_PLACEMENT_3D").s("").r(p).r(z).r(x).done();
        self.emit(b)
    }
    fn cps(&mut self, h: &Nurbs, from: usize, count: usize) -> Vec<u32> {
        let g = &self.st.g;
        let cp = h.cps();
        let pts: Vec<V3> = (from..from + count).map(|k| [g.reals[cp + 3 * k], g.reals[cp + 3 * k + 1], g.reals[cp + 3 * k + 2]]).collect();
        pts.into_iter().map(|p| self.pt(p)).collect()
    }

    fn curve(&mut self, c: u32) -> R<u32> {
        if let Some(id) = self.curves.get(c) {
            return Ok(id);
        }
        let g = &self.st.g;
        let id = match g.curves[c as usize] {
            Curve::Line { o, d } => {
                let p = self.pt(o);
                let dd = self.dir(d);
                let v = E::new("VECTOR").s("").r(dd).f(1.0).done();
                let v = self.emit(v);
                let b = E::new("LINE").s("").r(p).r(v).done();
                self.emit(b)
            }
            Curve::Conic { f, a, b } => {
                let ax = self.ax3(&f);
                let body = if a == b { E::new("CIRCLE").s("").r(ax).f(a).done() } else { E::new("ELLIPSE").s("").r(ax).f(a).f(b).done() };
                self.emit(body)
            }
            Curve::Nurbs(h) => {
                let n = h.n[0] as usize;
                let pts = self.cps(&h, 0, n);
                let g = &self.st.g;
                let (ko, nk) = h.knots_u();
                let (m, kv) = knots(&g.reals[ko..ko + nk]);
                let deg = h.deg[0] as u64;
                if h.rational {
                    let w: Vec<f64> = g.reals[h.weights()..h.weights() + n].to_vec();
                    let mut b = Vec::new();
                    b.extend_from_slice(b"(BOUNDED_CURVE()");
                    b.extend_from_slice(&E::new("B_SPLINE_CURVE").i(deg).refs(&pts).raw(".UNSPECIFIED.").b(false).b(false).done());
                    b.extend_from_slice(&E::new("B_SPLINE_CURVE_WITH_KNOTS").ints(&m).nums(&kv).raw(".UNSPECIFIED.").done());
                    b.extend_from_slice(b"CURVE()GEOMETRIC_REPRESENTATION_ITEM()");
                    b.extend_from_slice(&E::new("RATIONAL_B_SPLINE_CURVE").nums(&w).done());
                    b.extend_from_slice(b"REPRESENTATION_ITEM(''))");
                    self.emit(b)
                } else {
                    let b = E::new("B_SPLINE_CURVE_WITH_KNOTS").s("").i(deg).refs(&pts).raw(".UNSPECIFIED.").b(false).b(false).ints(&m).nums(&kv).raw(".UNSPECIFIED.").done();
                    self.emit(b)
                }
            }
        };
        self.curves.insert(c, id);
        Ok(id)
    }

    fn surf(&mut self, s: u32) -> R<u32> {
        if let Some(id) = self.surfs.get(s) {
            return Ok(id);
        }
        let g = &self.st.g;
        let id = match g.surfs[s as usize] {
            Surf::Plane { f } => {
                let ax = self.ax3(&f);
                self.emit(E::new("PLANE").s("").r(ax).done())
            }
            Surf::Cyl { f, r } => {
                let ax = self.ax3(&f);
                self.emit(E::new("CYLINDRICAL_SURFACE").s("").r(ax).f(r).done())
            }
            Surf::Cone { f, r, a } => {
                // STEP needs a positive semi-angle: a narrowing cone is the same point set
                // with z reversed (u -> -u, v -> -v keeps the normal)
                let (f, a) = if a < 0.0 { (Frame { o: f.o, x: f.x, z: [-f.z[0], -f.z[1], -f.z[2]] }, -a) } else { (f, a) };
                let ax = self.ax3(&f);
                self.emit(E::new("CONICAL_SURFACE").s("").r(ax).f(r).f(a).done())
            }
            Surf::Sphere { f, r } => {
                let ax = self.ax3(&f);
                self.emit(E::new("SPHERICAL_SURFACE").s("").r(ax).f(r).done())
            }
            Surf::Torus { f, big, r } => {
                let ax = self.ax3(&f);
                self.emit(E::new("TOROIDAL_SURFACE").s("").r(ax).f(big).f(r).done())
            }
            Surf::Extrusion { c, d } => {
                let cc = self.curve(c)?;
                let dd = self.dir(d);
                let v = self.emit(E::new("VECTOR").s("").r(dd).f(1.0).done());
                self.emit(E::new("SURFACE_OF_LINEAR_EXTRUSION").s("").r(cc).r(v).done())
            }
            Surf::Revolution { c, o, a } => {
                let cc = self.curve(c)?;
                let (p, d) = (self.pt(o), self.dir(a));
                let ax = self.emit(E::new("AXIS1_PLACEMENT").s("").r(p).r(d).done());
                self.emit(E::new("SURFACE_OF_REVOLUTION").s("").r(cc).r(ax).done())
            }
            Surf::Offset { s: b, d } => {
                let bb = self.surf(b)?;
                self.emit(E::new("OFFSET_SURFACE").s("").r(bb).f(d).b(false).done())
            }
            Surf::Nurbs(h) => {
                let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
                let mut rows: Vec<Vec<u32>> = Vec::with_capacity(nu);
                for i in 0..nu {
                    let r = self.cps(&h, i * nv, nv);
                    rows.push(r);
                }
                let g = &self.st.g;
                let (ko, nk) = h.knots_u();
                let (mu, ku) = knots(&g.reals[ko..ko + nk]);
                let (ko, nk) = h.knots_v();
                let (mv, kv) = knots(&g.reals[ko..ko + nk]);
                let mut net = Vec::new();
                net.push(b'(');
                for (i, r) in rows.iter().enumerate() {
                    if i > 0 {
                        net.push(b',');
                    }
                    net.extend_from_slice(&ref_list(r));
                }
                net.push(b')');
                let net = core::str::from_utf8(&net).unwrap_or("()");
                let (du, dv) = (h.deg[0] as u64, h.deg[1] as u64);
                if h.rational {
                    let wo = h.weights();
                    let mut wl = Vec::new();
                    wl.push(b'(');
                    for i in 0..nu {
                        if i > 0 {
                            wl.push(b',');
                        }
                        wl.extend_from_slice(&num_list(&g.reals[wo + i * nv..wo + (i + 1) * nv]));
                    }
                    wl.push(b')');
                    let mut b = Vec::new();
                    b.extend_from_slice(b"(BOUNDED_SURFACE()");
                    b.extend_from_slice(&E::new("B_SPLINE_SURFACE").i(du).i(dv).raw(net).raw(".UNSPECIFIED.").b(false).b(false).b(false).done());
                    b.extend_from_slice(&E::new("B_SPLINE_SURFACE_WITH_KNOTS").ints(&mu).ints(&mv).nums(&ku).nums(&kv).raw(".UNSPECIFIED.").done());
                    b.extend_from_slice(b"GEOMETRIC_REPRESENTATION_ITEM()");
                    let mut r = E::new("RATIONAL_B_SPLINE_SURFACE").0;
                    r.extend_from_slice(&wl);
                    r.push(b')');
                    b.extend_from_slice(&r);
                    b.extend_from_slice(b"REPRESENTATION_ITEM('')SURFACE())");
                    self.emit(b)
                } else {
                    let b = E::new("B_SPLINE_SURFACE_WITH_KNOTS").s("").i(du).i(dv).raw(net).raw(".UNSPECIFIED.").b(false).b(false).b(false).ints(&mu).ints(&mv).nums(&ku).nums(&kv).raw(".UNSPECIFIED.").done();
                    self.emit(b)
                }
            }
        };
        self.surfs.insert(s, id);
        Ok(id)
    }

    fn vertex(&mut self, v: u32) -> u32 {
        if let Some(id) = self.verts.get(v) {
            return id;
        }
        let p = self.pt(self.st.v[v as usize].p);
        let id = self.emit(E::new("VERTEX_POINT").s("").r(p).done());
        self.verts.insert(v, id);
        id
    }

    fn pt2(&mut self, p: V2) -> u32 {
        let b = E::new("CARTESIAN_POINT").s("").nums(&p).done();
        self.emit(b)
    }
    /// A 2D curve, moved by `sh` (whole periods of its surface).
    fn curve2(&mut self, c: u32, sh: V2) -> u32 {
        let g = &self.st.g;
        let mv = |p: V2| [p[0] + sh[0], p[1] + sh[1]];
        match g.curves2[c as usize] {
            crate::geom::Curve2::Line { o, d } => {
                let p = self.pt2(mv(o));
                let dd = self.emit(E::new("DIRECTION").s("").nums(&d).done());
                let v = self.emit(E::new("VECTOR").s("").r(dd).f(1.0).done());
                self.emit(E::new("LINE").s("").r(p).r(v).done())
            }
            crate::geom::Curve2::Conic { o, x, a, b, ccw } => {
                // a clockwise conic is written as the reflected placement: STEP 2D
                // placements are right-handed, so mirror x and use the reversed sense via
                // a B-spline would be needed; analytic surfaces are not given pcurves, and
                // on planes our conics are counter-clockwise or exported as B-splines
                let p = self.pt2(mv(o));
                let dx = self.emit(E::new("DIRECTION").s("").nums(&x).done());
                let ax = self.emit(E::new("AXIS2_PLACEMENT_2D").s("").r(p).r(dx).done());
                let _ = ccw;
                if a == b { self.emit(E::new("CIRCLE").s("").r(ax).f(a).done()) } else { self.emit(E::new("ELLIPSE").s("").r(ax).f(a).f(b).done()) }
            }
            crate::geom::Curve2::Nurbs(h) => {
                let n = h.n[0] as usize;
                let cp = h.cps();
                let pts: Vec<V2> = (0..n).map(|k| mv([g.reals[cp + 2 * k], g.reals[cp + 2 * k + 1]])).collect();
                let (ko, nk) = h.knots_u();
                let (m, kv) = knots(&g.reals[ko..ko + nk]);
                let w: Option<Vec<f64>> = if h.rational { Some(g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
                let ids: Vec<u32> = pts.into_iter().map(|p| self.pt2(p)).collect();
                let deg = h.deg[0] as u64;
                match w {
                    Some(w) => {
                        let mut b = Vec::new();
                        b.extend_from_slice(b"(BOUNDED_CURVE()");
                        b.extend_from_slice(&E::new("B_SPLINE_CURVE").i(deg).refs(&ids).raw(".UNSPECIFIED.").b(false).b(false).done());
                        b.extend_from_slice(&E::new("B_SPLINE_CURVE_WITH_KNOTS").ints(&m).nums(&kv).raw(".UNSPECIFIED.").done());
                        b.extend_from_slice(b"CURVE()GEOMETRIC_REPRESENTATION_ITEM()");
                        b.extend_from_slice(&E::new("RATIONAL_B_SPLINE_CURVE").nums(&w).done());
                        b.extend_from_slice(b"REPRESENTATION_ITEM(''))");
                        self.emit(b)
                    }
                    None => self.emit(E::new("B_SPLINE_CURVE_WITH_KNOTS").s("").i(deg).refs(&ids).raw(".UNSPECIFIED.").b(false).b(false).ints(&m).nums(&kv).raw(".UNSPECIFIED.").done()),
                }
            }
        }
    }

    /// Edges on planes, B-spline surfaces, cylinders, spheres, tori and offsets of these
    /// carry their pcurves (STEP's parameterisation equals ours there; cones differ:
    /// STEP's v runs along the axis), so readers need not recompute them. A seam needs
    /// them most: without its two pcurves a reader cannot tell the sides apart.
    fn edge(&mut self, e: S) -> R<u32> {
        if let Some(id) = self.edges.get(e.idx()) {
            return Ok(id);
        }
        let ed = self.st.e[e.i()];
        let (a, b) = (self.vertex(ed.v[0]), self.vertex(ed.v[1]));
        let c3 = self.curve(ed.c)?;
        let mut pcs: Vec<u32> = Vec::new();
        let mut seam = false;
        let mut i = ed.pc;
        while i != NONE && pcs.len() < 2 {
            let pc = self.st.pc[i as usize];
            i = pc.next;
            let ok_surf = same_uv(&self.st.g.surfs, pc.s);
            let ccw_ok = pc.c.iter().filter(|c| **c != NONE).all(|c| !matches!(self.st.g.curves2[*c as usize], crate::geom::Curve2::Conic { ccw: false, .. }));
            if !ok_surf || !ccw_ok || !self.surfs.get(pc.s).is_some() {
                continue;
            }
            if self.ctx2 == 0 {
                self.ctx2 = self.emit(b"(GEOMETRIC_REPRESENTATION_CONTEXT(2)PARAMETRIC_REPRESENTATION_CONTEXT()REPRESENTATION_CONTEXT('2D SPACE',''))".to_vec());
            }
            let sid = self.surfs.get(pc.s).unwrap();
            for k in 0..2 {
                if pc.c[k] == NONE || pcs.len() >= 2 {
                    continue;
                }
                seam |= k == 1;
                let sh = self.shifts.iter().find(|x| x.0 == pc.s).map_or([0.0; 2], |x| x.1);
                let c2 = self.curve2(pc.c[k], sh);
                let ctx2 = self.ctx2;
                let dr = self.emit(E::new("DEFINITIONAL_REPRESENTATION").s("").refs(&[c2]).r(ctx2).done());
                pcs.push(self.emit(E::new("PCURVE").s("").r(sid).r(dr).done()));
            }
        }
        let c = if pcs.is_empty() {
            c3
        } else {
            let kind = if seam { "SEAM_CURVE" } else { "SURFACE_CURVE" };
            self.emit(E::new(kind).s("").r(c3).refs(&pcs).raw(".CURVE_3D.").done())
        };
        let id = self.emit(E::new("EDGE_CURVE").s("").r(a).r(b).r(c).b(true).done());
        self.edges.insert(e.idx(), id);
        Ok(id)
    }

    /// Whole periods to add to the pcurves of face `f` so they lie in its surface's knot
    /// domain: a closed B-spline (or an offset of one) is periodic here, so a face may sit
    /// a period over, but in the file it is defined on its knots only.
    fn shift(&self, f: S) -> R<V2> {
        let g = &self.st.g;
        let s = self.st.f[f.i()].s;
        let (h, per) = match crate::eval::param_nurbs(g, s) {
            Some(h) => (h, crate::eval::periods(g, s)),
            None => return Ok([0.0; 2]),
        };
        if per == [0.0; 2] {
            return Ok([0.0; 2]);
        }
        let mut lo = [f64::MAX; 2];
        for u in crate::mass::uses(self.st, f)? {
            for t in [u.t0, 0.5 * (u.t0 + u.t1), u.t1] {
                let p = crate::eval::curve2_pt(g, u.c2, t);
                lo = [lo[0].min(p[0]), lo[1].min(p[1])];
            }
        }
        let mut sh = [0.0; 2];
        for d in 0..2 {
            if per[d] > 0.0 && lo[d] < f64::MAX {
                let d0 = g.domain(h, d)[0];
                sh[d] = -floor((lo[d] - d0) / per[d] + 1e-6) * per[d];
            }
        }
        Ok(sh)
    }

    /// A face as used with orientation `f.rev()`.
    fn face(&mut self, f: S) -> R<u32> {
        let key = f.0;
        if let Some(id) = self.faces.get(key) {
            return Ok(id);
        }
        let fe = self.st.f[f.i()];
        let s = self.surf(fe.s)?;
        if !self.shifts.iter().any(|x| x.0 == fe.s) {
            let sh = self.shift(f)?;
            self.shifts.push((fe.s, sh));
        }
        let mut bounds = Vec::new();
        for (wi, w) in self.st.kids(f.fwd()).to_vec().iter().enumerate() {
            let mut oes = Vec::new();
            let mut pole = NONE;
            for e in self.st.kids(*w).to_vec() {
                let ed = self.st.e[e.i()];
                if ed.c == NONE {
                    pole = ed.v[0];
                    continue;
                }
                let ec = self.edge(e)?;
                let fwd = !(e.rev() ^ w.rev());
                oes.push(self.emit(E::new("ORIENTED_EDGE").s("").raw("*").raw("*").r(ec).b(fwd).done()));
            }
            let lp = if oes.is_empty() {
                if pole == NONE {
                    continue;
                }
                let v = self.vertex(pole);
                self.emit(E::new("VERTEX_LOOP").s("").r(v).done())
            } else {
                self.emit(E::new("EDGE_LOOP").s("").refs(&oes).done())
            };
            let kind = if wi == 0 { "FACE_OUTER_BOUND" } else { "FACE_BOUND" };
            bounds.push(self.emit(E::new(kind).s("").r(lp).b(!f.rev()).done()));
        }
        let id = self.emit(E::new("ADVANCED_FACE").s("").refs(&bounds).r(s).b(!f.rev()).done());
        self.faces.insert(key, id);
        Ok(id)
    }

    fn shell(&mut self, sh: S, closed: bool, flip: bool) -> R<u32> {
        let mut fs = Vec::new();
        for f in self.st.kids(sh.fwd()).to_vec() {
            fs.push(self.face(f.xor(sh.rev() ^ flip))?);
        }
        let name = if closed { "CLOSED_SHELL" } else { "OPEN_SHELL" };
        Ok(self.emit(E::new(name).s("").refs(&fs).done()))
    }
}

/// Shared contexts of the product structure.
struct Cx {
    pc: u32,
    pdcx: u32,
    ctx: u32,
    ap203: bool,
}

/// PRODUCT .. PRODUCT_DEFINITION_SHAPE for one product: (definition, definition shape).
fn product(w: &mut W, cx: &Cx, name: &[u8]) -> (u32, u32) {
    let prod = w.emit(E::new("PRODUCT").t(name).t(name).s("").refs(&[cx.pc]).done());
    if cx.ap203 {
        w.emit(E::new("PRODUCT_RELATED_PRODUCT_CATEGORY").s("part").raw("$").refs(&[prod]).done());
    }
    let pdf = w.emit(E::new("PRODUCT_DEFINITION_FORMATION").s("").s("").r(prod).done());
    let pd = w.emit(E::new("PRODUCT_DEFINITION").s("design").s("").r(pdf).r(cx.pdcx).done());
    let pds = w.emit(E::new("PRODUCT_DEFINITION_SHAPE").s("").s("").r(pd).done());
    (pd, pds)
}

/// One node of an assembly tree: (product definition, representation, origin placement).
/// Shapes used more than once are written once and instanced.
fn node(w: &mut W, cx: &Cx, s: S, done: &mut Vec<(u32, u32, u32)>, solids: &mut Vec<(u32, u32)>) -> R<(u32, u32, u32)> {
    let key = s.fwd().0;
    if let Some(&(_, pd, rep)) = done.iter().find(|x| x.0 == key) {
        let o = rep_origin(w, rep);
        return Ok((pd, rep, o));
    }
    let st = w.st;
    let origin = w.ax3(&Frame::WORLD);
    let r = if s.kind() == Kind::Compound {
        let (pd, pds) = product(w, cx, st.name(s).unwrap_or(b"Assembly"));
        let rep = w.emit(E::new("SHAPE_REPRESENTATION").s("").refs(&[origin]).r(cx.ctx).done());
        w.emit(E::new("SHAPE_DEFINITION_REPRESENTATION").r(pds).r(rep).done());
        for (i, k) in st.kids(s).to_vec().into_iter().enumerate() {
            let (cpd, crep, corigin) = node(w, cx, k, done, solids)?;
            let mut id = alloc::vec::Vec::from(&b"NAUO"[..]);
            fmt_uint(w.n as u64 + 1, &mut id);
            let nm = st.name(k).map(|n| n.to_vec()).unwrap_or_else(|| { let mut v = b"Component ".to_vec(); fmt_uint(i as u64 + 1, &mut v); v });
            let nauo = w.emit(E::new("NEXT_ASSEMBLY_USAGE_OCCURRENCE").t(&id).t(&nm).s("").r(pd).r(cpd).raw("$").done());
            let npds = w.emit(E::new("PRODUCT_DEFINITION_SHAPE").s("Placement").s("Placement of an item").r(nauo).done());
            let idt = w.emit(E::new("ITEM_DEFINED_TRANSFORMATION").s("").s("").r(corigin).r(origin).done());
            let mut rr = alloc::vec::Vec::new();
            rr.extend_from_slice(b"(REPRESENTATION_RELATIONSHIP('',''");
            for x in [crep, rep] {
                rr.extend_from_slice(b",#");
                fmt_uint(x as u64, &mut rr);
            }
            rr.extend_from_slice(b")REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#");
            fmt_uint(idt as u64, &mut rr);
            rr.extend_from_slice(b")SHAPE_REPRESENTATION_RELATIONSHIP())");
            let rel = w.emit(rr);
            w.emit(E::new("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION").r(rel).r(npds).done());
        }
        (pd, rep)
    } else {
        let (pd, pds) = product(w, cx, st.name(s).unwrap_or(b"Part"));
        let mut items = alloc::vec![origin];
        items.extend(part_items(w, s, solids)?);
        let rep = w.emit(E::new("ADVANCED_BREP_SHAPE_REPRESENTATION").s("").refs(&items).r(cx.ctx).done());
        w.emit(E::new("SHAPE_DEFINITION_REPRESENTATION").r(pds).r(rep).done());
        (pd, rep)
    };
    done.push((key, r.0, r.1));
    w.origins.push((r.1, origin));
    Ok((r.0, r.1, origin))
}

fn rep_origin(w: &W, rep: u32) -> u32 {
    w.origins.iter().find(|x| x.0 == rep).map(|x| x.1).unwrap_or(0)
}

/// B-rep items for the solids, shells and loose faces of `root`; records (solid index,
/// item id) for styling.
fn part_items(w: &mut W, root: S, solids: &mut Vec<(u32, u32)>) -> R<Vec<u32>> {
    let st = w.st;
    let mut items = Vec::new();
    let mut free_shells = Vec::new();
    let in_solid: Vec<u32> = st.explore(root, Kind::Solid).iter().flat_map(|so| st.kids(*so).iter().map(|x| x.idx()).collect::<Vec<_>>()).collect();
    for so in st.explore(root, Kind::Solid) {
        let shells = st.kids(so).to_vec();
        let outer = w.shell(shells[0], true, false)?;
        let nm = st.name(so).unwrap_or(b"");
        let id = if shells.len() == 1 {
            w.emit(E::new("MANIFOLD_SOLID_BREP").t(nm).r(outer).done())
        } else {
            let mut voids = Vec::new();
            for v in &shells[1..] {
                // written outward, flagged reversed
                let cs = w.shell(*v, true, true)?;
                voids.push(w.emit(E::new("ORIENTED_CLOSED_SHELL").s("").raw("*").r(cs).b(false).done()));
            }
            w.emit(E::new("BREP_WITH_VOIDS").t(nm).r(outer).refs(&voids).done())
        };
        solids.push((so.idx(), id));
        items.push(id);
    }
    for sh in st.explore(root, Kind::Shell) {
        if !in_solid.contains(&sh.idx()) {
            free_shells.push(w.shell(sh, false, false)?);
        }
    }
    // faces not in any shell go into an open shell
    let mut loose = Vec::new();
    let in_shell: Vec<u32> = st.explore(root, Kind::Shell).iter().flat_map(|s| st.kids(*s).iter().map(|x| x.idx()).collect::<Vec<_>>()).collect();
    for f in st.explore(root, Kind::Face) {
        if !in_shell.contains(&f.idx()) {
            loose.push(w.face(f)?);
        }
    }
    if !loose.is_empty() {
        free_shells.push(w.emit(E::new("OPEN_SHELL").s("").refs(&loose).done()));
    }
    if !free_shells.is_empty() {
        items.push(w.emit(E::new("SHELL_BASED_SURFACE_MODEL").s("").refs(&free_shells).done()));
    }
    Ok(items)
}

/// Serialise `root` (solid, shell, face or compound of those) as a STEP file.
pub fn export(st: &Store, root: S, schema: Schema) -> R<Vec<u8>> {
    st.chk(root, None)?;
    let mut w = W { st, out: Vec::new(), n: 0, curves: IdMap::new(64), surfs: IdMap::new(64), verts: IdMap::new(64), edges: IdMap::new(64), faces: IdMap::new(64), ctx2: 0, origins: Vec::new(), shifts: Vec::new() };
    // surfaces first, so every edge's pcurves can refer to them
    for f in st.explore(root, Kind::Face) {
        w.surf(st.f[f.i()].s)?;
    }
    let (sch, apd, app, pdc_kind) = match schema {
        Schema::Ap214 => ("AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }", "automotive_design", "core data for automotive mechanical design processes", "design"),
        Schema::Ap203 => ("CONFIG_CONTROL_DESIGN", "config_control_design", "configuration controlled 3d designs of mechanical parts and assemblies", "detailed design"),
    };
    let mut head = Vec::new();
    head.extend_from_slice(b"ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('Nano Kernel model'),'2;1');\nFILE_NAME('model','1970-01-01T00:00:00',(''),(''),'Nano Kernel 0.1','Nano Kernel','');\nFILE_SCHEMA(('");
    head.extend_from_slice(sch.as_bytes());
    head.extend_from_slice(b"'));\nENDSEC;\nDATA;\n");
    // contexts, units and uncertainty
    let ac = w.emit(E::new("APPLICATION_CONTEXT").s(app).done());
    let year = if schema == Schema::Ap214 { 2000 } else { 1994 };
    w.emit(E::new("APPLICATION_PROTOCOL_DEFINITION").s("international standard").s(apd).i(year).r(ac).done());
    let pc = if schema == Schema::Ap203 { w.emit(E::new("MECHANICAL_CONTEXT").s("").r(ac).s("mechanical").done()) } else { w.emit(E::new("PRODUCT_CONTEXT").s("").r(ac).s("mechanical").done()) };
    let pdcx = if schema == Schema::Ap203 { w.emit(E::new("DESIGN_CONTEXT").s("").r(ac).s(pdc_kind).done()) } else { w.emit(E::new("PRODUCT_DEFINITION_CONTEXT").s("part definition").r(ac).s(pdc_kind).done()) };
    let mm = w.emit(b"(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".to_vec());
    let rad = w.emit(b"(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))".to_vec());
    let sr = w.emit(b"(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())".to_vec());
    // the uncertainty covers the model's own tolerances: a reader holding the data to a
    // tighter one finds fitted edges off their pcurves and rebuilds them
    let mut unc_v = st.tol.lin;
    for e in st.explore(root, Kind::Edge) {
        unc_v = unc_v.max(st.e[e.i()].tol);
    }
    for v in st.explore(root, Kind::Vertex) {
        unc_v = unc_v.max(st.v[v.i()].tol);
    }
    let mut u = E::new("UNCERTAINTY_MEASURE_WITH_UNIT").raw("LENGTH_MEASURE(").0;
    fmt_num(unc_v, &mut u);
    u.push(b')');
    let unc = w.emit(E(u).r(mm).s("distance_accuracy_value").s("confusion accuracy").done());
    let mut ctx = Vec::new();
    ctx.extend_from_slice(b"(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT(");
    ctx.extend_from_slice(&ref_list(&[unc]));
    ctx.extend_from_slice(b")GLOBAL_UNIT_ASSIGNED_CONTEXT(");
    ctx.extend_from_slice(&ref_list(&[mm, rad, sr]));
    ctx.extend_from_slice(b")REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))");
    let ctx = w.emit(ctx);
    let cx = Cx { pc, pdcx, ctx, ap203: schema == Schema::Ap203 };
    let mut solids: Vec<(u32, u32)> = Vec::new();
    // an assembly: a compound with a name, or with named or compound children; every
    // compound is an assembly product, everything else a part product
    let assembly = root.kind() == Kind::Compound && (st.name(root).is_some() || st.kids(root).iter().any(|k| k.kind() == Kind::Compound || st.name(*k).is_some()));
    if assembly {
        let mut done: Vec<(u32, u32, u32)> = Vec::new();
        node(&mut w, &cx, root, &mut done, &mut solids)?;
    } else {
        let (_, pds) = product(&mut w, &cx, st.name(root).unwrap_or(b"Part"));
        let mut items = alloc::vec![w.ax3(&Frame::WORLD)];
        items.extend(part_items(&mut w, root, &mut solids)?);
        if items.len() == 1 {
            return fail(Code::InvalidArg, root.0, 0.0);
        }
        let rep = w.emit(E::new("ADVANCED_BREP_SHAPE_REPRESENTATION").s("").refs(&items).r(ctx).done());
        w.emit(E::new("SHAPE_DEFINITION_REPRESENTATION").r(pds).r(rep).done());
    }
    // colours (AP214): one styled item per coloured solid or face
    if schema == Schema::Ap214 {
        let mut styled = Vec::new();
        let mut cols: Vec<([f32; 4], u32)> = Vec::new();
        let mut targets: Vec<(u32, [f32; 4])> = solids.iter().filter_map(|&(so, id)| st.color(S::new(Kind::Solid, so)).map(|c| (id, c))).collect();
        for f in st.explore(root, Kind::Face) {
            if let Some(c) = st.color(f) {
                if let Some(id) = w.faces.get(f.0).or_else(|| w.faces.get(f.flip().0)) {
                    targets.push((id, c));
                }
            }
        }
        for (id, c) in targets {
            let psa = match cols.iter().find(|x| x.0 == c) {
                Some(x) => x.1,
                None => {
                    let col = w.emit(E::new("COLOUR_RGB").s("").f(c[0] as f64).f(c[1] as f64).f(c[2] as f64).done());
                    let fac = w.emit(E::new("FILL_AREA_STYLE_COLOUR").s("").r(col).done());
                    let fas = w.emit(E::new("FILL_AREA_STYLE").s("").refs(&[fac]).done());
                    let ssfa = w.emit(E::new("SURFACE_STYLE_FILL_AREA").r(fas).done());
                    let sss = w.emit(E::new("SURFACE_SIDE_STYLE").s("").refs(&[ssfa]).done());
                    let ssu = w.emit(E::new("SURFACE_STYLE_USAGE").raw(".BOTH.").r(sss).done());
                    let psa = w.emit(E::new("PRESENTATION_STYLE_ASSIGNMENT").refs(&[ssu]).done());
                    cols.push((c, psa));
                    psa
                }
            };
            styled.push(w.emit(E::new("STYLED_ITEM").s("color").refs(&[psa]).r(id).done()));
        }
        if !styled.is_empty() {
            w.emit(E::new("MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION").s("").refs(&styled).r(ctx).done());
        }
    }
    let mut out = head;
    out.extend_from_slice(&w.out);
    out.extend_from_slice(b"ENDSEC;\nEND-ISO-10303-21;\n");
    Ok(out)
}

/// Whether STEP parameterises surface `s` as we do, so our pcurves are valid in the file:
/// an offset surface has its basis surface's (u, v).
fn same_uv(surfs: &[Surf], s: u32) -> bool {
    match surfs[s as usize] {
        Surf::Plane { .. } | Surf::Nurbs(_) | Surf::Cyl { .. } | Surf::Sphere { .. } | Surf::Torus { .. } => true,
        Surf::Offset { s: b, .. } => same_uv(surfs, b),
        _ => false,
    }
}
