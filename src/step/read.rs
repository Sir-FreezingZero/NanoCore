//! STEP import: Part 21 entities -> kernel geometry and topology.
//!
//! * Geometry maps one to one (lines, conics, B-splines incl. rational complex forms,
//!   analytic surfaces, extrusion/revolution/offset surfaces); lengths are converted to
//!   millimetres and angles to radians from the representation's unit context.
//! * Edge parameter ranges come from projecting the vertices onto the curve; vertex
//!   tolerances are raised to the measured gaps (as OCCT does).
//! * pcurves are computed from the 3D geometry (the file's own PCURVEs use other
//!   parameterisations): exact lines for iso-parametric edges, otherwise a cubic
//!   interpolation of inverted samples refined until within tolerance; edge
//!   tolerances are raised to the achieved accuracy.
//! * Loops are assembled in (u,v) with periodic shifts; gaps at singular points get
//!   degenerate edges; loops that wrap around a periodic direction are closed with seam
//!   edges (two-loop bands) or a seam to the pole plus a degenerate edge (caps).
//! * Assemblies: representation relationships with transformations and mapped items
//!   are followed from the roots; each placed part is a transformed copy.

use super::p21::{P21, V};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Curve2, Surf};
use crate::math::*;
use crate::topo::{IdMap, Kind, Store, S};
use crate::xform::{self, Tr};
use alloc::vec::Vec;

pub struct Reader<'a, 'b> {
    p: &'a P21<'a>,
    pub st: &'b mut Store,
    /// length unit in mm, angle unit in radians
    len: f64,
    ang: f64,
    cache: IdMap,
    /// number of pcurves approximated and tolerance raises (diagnostics)
    pub approx: u32,
    /// file pcurves per edge: edge index -> slot in `fpc` (up to two (surface, curve2d))
    fpc_map: IdMap,
    fpc: Vec<[(u32, u32); 2]>,
    /// STEP surface id of each face's surface (our surface id -> step id)
    face_sid: IdMap,
}

#[derive(Clone, Copy)]
struct Use {
    e: S,
    /// base pcurve of the edge on this face's surface
    c2: u32,
    /// shift applied to the base pcurve for this use
    sh: V2,
}

fn perr(id: u32) -> Error {
    Error::new(Code::Parse, id, 0.0)
}

impl<'a, 'b> Reader<'a, 'b> {
    pub fn new(p: &'a P21<'a>, st: &'b mut Store) -> Self {
        Reader { p, st, len: 1.0, ang: 1.0, cache: IdMap::new(p.ents.len() / 4 + 16), approx: 0, fpc_map: IdMap::new(64), fpc: Vec::new(), face_sid: IdMap::new(64) }
    }

    fn ent(&self, id: u32) -> R<&'a super::p21::Ent> {
        self.p.get(id).ok_or(perr(id))
    }
    fn args(&self, id: u32) -> R<&'a [V]> {
        let e = self.ent(id)?;
        Ok(self.p.args(e))
    }
    fn nm(&self, id: u32) -> &'a [u8] {
        match self.p.get(id) {
            Some(e) => self.p.name(e),
            None => b"",
        }
    }
    fn list(&self, v: &V) -> &'a [V] {
        // P21 data outlives the reader; re-borrow through p
        let p: &'a P21<'a> = self.p;
        p.list(v)
    }
    fn nums(&self, v: &V) -> Vec<f64> {
        self.list(v).iter().map(|x| self.p.num(x)).collect()
    }

    // ------------------------------------------------------------ units

    /// Unit factor of a NAMED_UNIT entity (length -> mm, angle -> rad); kind 0 length, 1 angle.
    fn unit(&self, id: u32, depth: u32) -> Option<(u32, f64)> {
        let e = self.p.get(id)?;
        let p = self.p;
        let kind = if p.is(e, b"LENGTH_UNIT") { 0 } else if p.is(e, b"PLANE_ANGLE_UNIT") { 1 } else { return None };
        if let Some(si) = p.part(e, b"SI_UNIT") {
            let pre = p.enm(&si[0]);
            let f = match pre {
                b"MILLI" => 1e-3,
                b"CENTI" => 1e-2,
                b"DECI" => 1e-1,
                b"KILO" => 1e3,
                b"MICRO" => 1e-6,
                b"NANO" => 1e-9,
                _ => 1.0,
            };
            return Some((kind, if kind == 0 { f * 1000.0 } else { f }));
        }
        if let Some(cb) = p.part(e, b"CONVERSION_BASED_UNIT") {
            let m = p.rf(&cb[1]);
            let ma = p.args(p.get(m)?);
            let v = p.num(&ma[0]);
            if depth < 4 {
                if let Some((_, base)) = self.unit(p.rf(&ma[1]), depth + 1) {
                    return Some((kind, v * base));
                }
            }
            let name = p.text(&cb[0]);
            return Some((kind, if kind == 0 { if name.eq_ignore_ascii_case(b"INCH") { 25.4 } else { v } } else { v }));
        }
        None
    }

    fn set_units(&mut self, ctx: u32) {
        let (mut l, mut a) = (1.0, 1.0);
        if let Some(e) = self.p.get(ctx) {
            if let Some(g) = self.p.part(e, b"GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                for u in self.list(&g[0]) {
                    match self.unit(self.p.rf(u), 0) {
                        Some((0, f)) => l = f,
                        Some((1, f)) => a = f,
                        _ => {}
                    }
                }
            }
        }
        self.len = l;
        self.ang = a;
    }

    // ------------------------------------------------------------ geometry

    fn pt(&self, id: u32) -> R<V3> {
        let a = self.args(id)?;
        let c = self.nums(&a[1]);
        if c.len() < 2 {
            return fail(Code::Parse, id, 1.0);
        }
        Ok([c[0] * self.len, c[1] * self.len, c.get(2).copied().unwrap_or(0.0) * self.len])
    }
    fn dir(&self, id: u32) -> R<V3> {
        let a = self.args(id)?;
        let c = self.nums(&a[1]);
        let d = [c[0], c.get(1).copied().unwrap_or(0.0), c.get(2).copied().unwrap_or(0.0)];
        unit(d, 0.0).ok_or(Error::new(Code::Degenerate, id, 0.0))
    }
    fn ax3(&self, id: u32) -> R<Frame> {
        let a = self.args(id)?;
        let o = self.pt(self.p.rf(&a[1]))?;
        let z = if let Some(V::Ref(r)) = a.get(2) { self.dir(*r)? } else { [0.0, 0.0, 1.0] };
        let x = if let Some(V::Ref(r)) = a.get(3) { Some(self.dir(*r)?) } else { None };
        Frame::new(o, z, x).or_else(|| Frame::new(o, z, None)).ok_or(Error::new(Code::Degenerate, id, 0.0))
    }

    fn cached(&self, id: u32) -> Option<u32> {
        self.cache.get(id)
    }

    /// Expand (multiplicities, distinct knots) into a full knot vector.
    fn knots(&self, m: &V, k: &V) -> Vec<f64> {
        let ms = self.nums(m);
        let ks = self.nums(k);
        let mut out = Vec::new();
        for (i, x) in ks.iter().enumerate() {
            for _ in 0..ms.get(i).copied().unwrap_or(1.0) as usize {
                out.push(*x);
            }
        }
        out
    }

    pub fn curve(&mut self, id: u32) -> R<u32> {
        if let Some(c) = self.cached(id) {
            return Ok(c);
        }
        let e = self.ent(id)?;
        let p = self.p;
        let a = p.args(e);
        let g_len = self.len;
        let c = match p.name(e) {
            b"LINE" => {
                let o = self.pt(p.rf(&a[1]))?;
                let va = self.args(p.rf(&a[2]))?;
                let d = self.dir(p.rf(&va[1]))?;
                self.st.g.line(o, d)?
            }
            b"CIRCLE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                let r = p.num(&a[2]) * g_len;
                self.st.g.conic(f, r, r)?
            }
            b"ELLIPSE" => {
                let mut f = self.ax3(p.rf(&a[1]))?;
                let (mut s1, mut s2) = (p.num(&a[2]) * g_len, p.num(&a[3]) * g_len);
                if s2 > s1 {
                    f.x = f.y();
                    core::mem::swap(&mut s1, &mut s2);
                }
                self.st.g.conic(f, s1, s2)?
            }
            b"SURFACE_CURVE" | b"SEAM_CURVE" | b"BOUNDED_SURFACE_CURVE" | b"TRIMMED_CURVE" => self.curve(p.rf(&a[1]))?,
            _ => self.bspline_curve(id)?,
        };
        self.cache.insert(id, c);
        Ok(c)
    }

    fn bspline_curve(&mut self, id: u32) -> R<u32> {
        let e = self.ent(id)?;
        let p = self.p;
        let (deg, cps, kn, w) = if let Some(b) = p.part(e, b"B_SPLINE_CURVE_WITH_KNOTS").filter(|_| e.name.1 > 0) {
            (p.num(&b[1]), &b[2], self.knots(&b[6], &b[7]), None)
        } else if let Some(bc) = p.part(e, b"B_SPLINE_CURVE") {
            let w = p.part(e, b"RATIONAL_B_SPLINE_CURVE").map(|r| self.nums(&r[0]));
            let kn = match p.part(e, b"B_SPLINE_CURVE_WITH_KNOTS") {
                Some(k) => self.knots(&k[0], &k[1]),
                None => {
                    let n = self.list(&bc[1]).len();
                    crate::geom::bezier_knots(n)
                }
            };
            (p.num(&bc[0]), &bc[1], kn, w)
        } else if let Some(b) = p.part(e, b"BEZIER_CURVE") {
            let n = self.list(&b[2]).len();
            (p.num(&b[1]), &b[2], crate::geom::bezier_knots(n), None)
        } else {
            return fail(Code::Unsupported, id, 1.0);
        };
        let mut pts = Vec::new();
        for r in self.list(cps) {
            let q = self.pt(p.rf(r))?;
            pts.push(q);
        }
        self.st.g.nurbs_curve(deg as u32, &pts, w.as_deref(), &kn).map_err(|x| Error::new(x.code, id, x.info))
    }

    fn surface(&mut self, id: u32) -> R<u32> {
        if let Some(s) = self.cached(id) {
            return Ok(s);
        }
        let e = self.ent(id)?;
        let p = self.p;
        let a = p.args(e);
        let l = self.len;
        let s = match p.name(e) {
            b"PLANE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                self.st.g.plane(f)?
            }
            b"CYLINDRICAL_SURFACE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                self.st.g.cylinder(f, p.num(&a[2]) * l)?
            }
            b"CONICAL_SURFACE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                self.st.g.cone(f, p.num(&a[2]) * l, p.num(&a[3]) * self.ang)?
            }
            b"SPHERICAL_SURFACE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                self.st.g.sphere(f, p.num(&a[2]) * l)?
            }
            b"TOROIDAL_SURFACE" | b"DEGENERATE_TOROIDAL_SURFACE" => {
                let f = self.ax3(p.rf(&a[1]))?;
                self.st.g.torus(f, p.num(&a[2]) * l, p.num(&a[3]) * l)?
            }
            b"SURFACE_OF_LINEAR_EXTRUSION" => {
                let c = self.curve(p.rf(&a[1]))?;
                let va = self.args(p.rf(&a[2]))?;
                let d = self.dir(p.rf(&va[1]))?;
                self.st.g.extrusion(c, d)?
            }
            b"SURFACE_OF_REVOLUTION" => {
                let c = self.curve(p.rf(&a[1]))?;
                let ax = self.args(p.rf(&a[2]))?;
                let o = self.pt(p.rf(&ax[1]))?;
                let d = self.dir(p.rf(&ax[2]))?;
                self.st.g.revolution(c, o, d)?
            }
            b"OFFSET_SURFACE" => {
                let b = self.surface(p.rf(&a[1]))?;
                self.st.g.offset(b, p.num(&a[2]) * l)?
            }
            b"RECTANGULAR_TRIMMED_SURFACE" | b"CURVE_BOUNDED_SURFACE" => self.surface(p.rf(&a[1]))?,
            _ => self.bspline_surface(id)?,
        };
        self.cache.insert(id, s);
        Ok(s)
    }

    fn bspline_surface(&mut self, id: u32) -> R<u32> {
        let e = self.ent(id)?;
        let p = self.p;
        let (du, dv, net, ku, kv, w): (f64, f64, &V, Vec<f64>, Vec<f64>, Option<Vec<f64>>) =
            if let Some(b) = p.part(e, b"B_SPLINE_SURFACE_WITH_KNOTS").filter(|_| e.name.1 > 0) {
                (p.num(&b[1]), p.num(&b[2]), &b[3], self.knots(&b[8], &b[10]), self.knots(&b[9], &b[11]), None)
            } else if let Some(bs) = p.part(e, b"B_SPLINE_SURFACE") {
                let w = p.part(e, b"RATIONAL_B_SPLINE_SURFACE").map(|r| self.list(&r[0]).iter().flat_map(|row| self.nums(row)).collect());
                let (ku, kv) = match p.part(e, b"B_SPLINE_SURFACE_WITH_KNOTS") {
                    Some(k) => (self.knots(&k[0], &k[2]), self.knots(&k[1], &k[3])),
                    None => {
                        let rows = self.list(&bs[2]);
                        (crate::geom::bezier_knots(rows.len()), crate::geom::bezier_knots(self.list(&rows[0]).len()))
                    }
                };
                (p.num(&bs[0]), p.num(&bs[1]), &bs[2], ku, kv, w)
            } else {
                return fail(Code::Unsupported, id, 2.0);
            };
        let rows = self.list(net);
        let nu = rows.len();
        let nv = rows.first().map(|r| self.list(r).len()).unwrap_or(0);
        let mut pts = Vec::with_capacity(nu * nv);
        for r in rows {
            for q in self.list(r) {
                pts.push(self.pt(p.rf(q))?);
            }
        }
        self.st.g.nurbs_surf([du as u32, dv as u32], [nu as u32, nv as u32], &pts, w.as_deref(), &ku, &kv).map_err(|x| Error::new(x.code, id, x.info))
    }

    // ------------------------------------------------------------ edges

    /// Parameter of point q on curve c (closest point within the curve's domain).
    fn param(&self, c: u32, q: V3) -> f64 {
        let g = &self.st.g;
        match &g.curves[c as usize] {
            Curve::Line { o, d } => dot(sub(q, *o), *d),
            Curve::Conic { f, a, b } => {
                let l = f.to_local(q);
                atan2(l[1] / b, l[0] / a)
            }
            Curve::Nurbs(h) => {
                let d = g.domain(h, 0);
                eval::project_curve(g, c, d[0], d[1], q).0
            }
        }
    }

    fn period(&self, c: u32) -> f64 {
        let g = &self.st.g;
        match &g.curves[c as usize] {
            Curve::Conic { .. } => TAU,
            Curve::Nurbs(h) => {
                let d = g.domain(h, 0);
                if dist(eval::curve(g, c, d[0]).p, eval::curve(g, c, d[1]).p) < 1e-9 { d[1] - d[0] } else { 0.0 }
            }
            _ => 0.0,
        }
    }

    fn vertex(&mut self, id: u32) -> R<S> {
        if let Some(v) = self.cached(id) {
            return Ok(S(v));
        }
        let a = self.args(id)?;
        let q = self.pt(self.p.rf(&a[1]))?;
        let v = self.st.vertex(q, 0.0)?;
        self.cache.insert(id, v.0);
        Ok(v)
    }

    fn raise_vtol(&mut self, v: S, d: f64) {
        let t = &mut self.st.v[v.i()].tol;
        if d > *t && d > self.st.tol.lin {
            *t = d * 1.001;
        }
    }

    /// EDGE_CURVE -> our edge, with the reversed bit set when the STEP edge runs
    /// against our edge's direction.
    fn edge(&mut self, id: u32) -> R<S> {
        if let Some(v) = self.cached(id) {
            return Ok(S(v));
        }
        let a = self.args(id)?;
        let p = self.p;
        let (vs, ve) = (self.vertex(p.rf(&a[1]))?, self.vertex(p.rf(&a[2]))?);
        let c = self.curve(p.rf(&a[3]))?;
        let same = p.flag(&a[4]);
        let (v0, v1) = if same { (vs, ve) } else { (ve, vs) };
        let (p0, p1) = (self.st.v[v0.i()].p, self.st.v[v1.i()].p);
        let mut t0 = self.param(c, p0);
        let mut t1 = self.param(c, p1);
        let per = self.period(c);
        let closed = v0 == v1;
        let mut flip = !same;
        if per > 0.0 {
            if let Curve::Nurbs(h) = &self.st.g.curves[c as usize] {
                let d = self.st.g.domain(h, 0);
                if closed {
                    t0 = d[0];
                    t1 = d[1];
                } else {
                    // vertices at the curve's closure point: pick the end that orders them
                    if (t0 - d[1]).abs() < 1e-9 * (d[1] - d[0]) {
                        t0 = d[0];
                    }
                    if (t1 - d[0]).abs() < 1e-9 * (d[1] - d[0]) {
                        t1 = d[1];
                    }
                    if t1 <= t0 {
                        t1 += per;
                    }
                }
            } else if closed || t1 <= t0 + 1e-12 {
                t1 += per * if closed { 1.0 } else { 1.0 + floor((t0 - t1) / per) };
                if t1 <= t0 {
                    t1 += per;
                }
            }
        }
        let (mut v0, mut v1) = (v0, v1);
        if t1 <= t0 {
            // inconsistent sense in the file: use the curve's own direction
            core::mem::swap(&mut t0, &mut t1);
            core::mem::swap(&mut v0, &mut v1);
            flip = !flip;
        }
        let g = &self.st.g;
        let (d0, d1) = (dist(eval::curve(g, c, t0).p, self.st.v[v0.i()].p), dist(eval::curve(g, c, t1).p, self.st.v[v1.i()].p));
        self.raise_vtol(v0, d0);
        self.raise_vtol(v1, d1);
        let e = self.st.edge(c, t0, t1, v0, v1, 0.0).map_err(|x| Error::new(x.code, id, x.info))?;
        // the file's own pcurves (SURFACE_CURVE / SEAM_CURVE associated geometry)
        let gid = p.rf(&a[3]);
        if matches!(self.nm(gid), b"SURFACE_CURVE" | b"SEAM_CURVE") {
            let ga = self.args(gid)?;
            let mut slot = [(NONE, NONE); 2];
            for (k, pc) in self.list(&ga[2]).iter().enumerate().take(2) {
                let pid = p.rf(pc);
                if self.nm(pid) == b"PCURVE" {
                    let pa = self.args(pid)?;
                    let dr = self.args(p.rf(&pa[2]))?;
                    if let Some(item) = self.list(&dr[1]).first() {
                        slot[k] = (p.rf(&pa[1]), p.rf(item));
                    }
                }
            }
            self.fpc_map.insert(e.idx(), self.fpc.len() as u32);
            self.fpc.push(slot);
        }
        let r = e.xor(flip);
        self.cache.insert(id, r.0);
        Ok(r)
    }

    // ------------------------------------------------------------ pcurves

    /// Base pcurve of edge e on surface s (any periodic branch), exact when the edge is
    /// iso-parametric or planar, otherwise interpolated and refined. Raises the edge
    /// tolerance to the achieved accuracy.
    fn pcurve(&mut self, e: S, s: u32) -> R<u32> {
        if let Some(c) = self.file_pcurve(e, s)? {
            return Ok(c);
        }
        let ed = self.st.e[e.i()];
        if let Surf::Plane { f } = self.st.g.surfs[s as usize] {
            if let Ok(c) = crate::build::plane_c2(self.st, e.fwd(), s) {
                return Ok(c);
            }
            // curve parallel to the plane but offset (loose files): exact projection,
            // tolerance raised by the offset
            let ed = self.st.e[e.i()];
            let l2 = |p: V3| { let q = f.to_local(p); [q[0], q[1]] };
            let y = f.y();
            let c2 = match self.st.g.curves[ed.c as usize] {
                Curve::Line { o, d } if abs(dot(d, f.z)) < 1e-9 => Some(self.st.g.line2(l2(o), [dot(d, f.x), dot(d, y)])?),
                Curve::Conic { f: cf, a, b } if abs(abs(dot(cf.z, f.z)) - 1.0) < 1e-12 => Some(self.st.g.conic2(l2(cf.o), [dot(cf.x, f.x), dot(cf.x, y)], a, b, dot(cf.z, f.z) > 0.0)?),
                Curve::Nurbs(h) => {
                    let n = h.n[0] as usize;
                    let cp = h.cps();
                    let g = &self.st.g;
                    let q: Vec<V2> = (0..n).map(|i| l2([g.reals[cp + 3 * i], g.reals[cp + 3 * i + 1], g.reals[cp + 3 * i + 2]])).collect();
                    let (ko, nk) = h.knots_u();
                    let k: Vec<f64> = g.reals[ko..ko + nk].to_vec();
                    let w: Option<Vec<f64>> = if h.rational { Some(g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
                    Some(self.st.g.nurbs_curve2(h.deg[0] as u32, &q, w.as_deref(), &k)?)
                }
                _ => None,
            };
            if let Some(c2) = c2 {
                let g = &self.st.g;
                let mut gap: f64 = 0.0;
                for i in 0..=8 {
                    let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0;
                    let q = eval::curve2(g, c2, t)[0];
                    gap = gap.max(dist(eval::surf(g, s, q[0], q[1]).p, eval::curve(g, ed.c, t).p));
                }
                if gap < 0.1 {
                    if gap > self.st.tol.eff(ed.tol) {
                        self.st.e[e.i()].tol = gap * 1.05;
                        for k in 0..2 {
                            self.raise_vtol(S::new(Kind::Vertex, ed.v[k]), gap * 1.06);
                        }
                    }
                    return Ok(c2);
                }
            }
        }
        let g = &self.st.g;
        let per = eval::periods(g, s);
        let [t0, t1] = ed.t;
        // samples with continuous (unwrapped) parameters
        let sample = |g: &crate::geom::Geo, n: usize, seed: Option<V2>| -> Vec<(f64, V2, V3)> {
            let mut out: Vec<(f64, V2, V3)> = Vec::with_capacity(n + 1);
            let mut prev: Option<V2> = None;
            for i in 0..=n {
                let t = t0 + (t1 - t0) * i as f64 / n as f64;
                let q = eval::curve(g, ed.c, t).p;
                let (mut u, mut v, _) = eval::invert(g, s, q, prev.or(seed), [-1e5, 1e5, -1e5, 1e5]);
                if prev.is_none() && seed.is_none() {
                    // first sample of a non-analytic surface: global search over its domain
                    if let Surf::Nurbs(h) = &g.surfs[s as usize] {
                        let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
                        let r = eval::project_surf(g, s, [du[0], du[1], dv[0], dv[1]], q);
                        u = r.0;
                        v = r.1;
                    } else if !matches!(g.surfs[s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } | Surf::Extrusion { .. } | Surf::Revolution { .. }) {
                        let r = eval::project_surf(g, s, surf_box(g, s), q);
                        let r2 = eval::newton_uv(g, s, [r.0, r.1], q);
                        u = r2.0;
                        v = r2.1;
                    }
                }
                if let Some(pp) = prev {
                    for (k, x) in [&mut u, &mut v].into_iter().enumerate() {
                        if per[k] > 0.0 {
                            *x += per[k] * round((pp[k] - *x) / per[k]);
                        }
                    }
                }
                prev = Some([u, v]);
                out.push((t, [u, v], q));
            }
            // singular points (poles): the parameter along the collapsed direction is
            // undefined; take it from the neighbours
            for i in 0..out.len() {
                let e = eval::surf(g, s, out[i].1[0], out[i].1[1]);
                for k in 0..2 {
                    let d = if k == 0 { e.su } else { e.sv };
                    if len(d) < 1e-9 * (1.0 + len(e.p)) {
                        let nb = if i + 1 < out.len() { out[i + 1].1[k] } else if i > 0 { out[i - 1].1[k] } else { out[i].1[k] };
                        out[i].1[k] = nb;
                    }
                }
            }
            out
        };
        // exact iso-parametric case: one parameter constant, the other linear in t
        let smp = sample(g, 8, None);
        let seed = Some(smp[0].1);
        let tol = 1e-9 * (1.0 + smp.iter().map(|x| abs(x.1[0]) + abs(x.1[1])).fold(0.0, max));
        for k in 0..2 {
            let c0 = smp[0].1[k];
            if smp.iter().all(|x| abs(x.1[k] - c0) <= tol) {
                let o = 1 - k;
                let (a, b) = (smp[0].1[o], smp[smp.len() - 1].1[o]);
                let slope = (b - a) / (t1 - t0);
                if abs(abs(slope) - 1.0) < 1e-9 && smp.iter().all(|x| abs(a + slope * (x.0 - t0) - x.1[o]) <= tol) {
                    let mut org = [0.0; 2];
                    org[k] = c0;
                    org[o] = a - slope * t0;
                    let mut d = [0.0; 2];
                    d[o] = slope;
                    // the 3D curve may sit off the surface: tolerance covers the gap
                    let gap = smp.iter().map(|x| dist(eval::surf(g, s, x.1[0], x.1[1]).p, x.2)).fold(0.0, max);
                    if gap > self.st.tol.eff(self.st.e[e.i()].tol) {
                        self.st.e[e.i()].tol = gap * 1.05;
                        for kk in 0..2 {
                            self.raise_vtol(S::new(Kind::Vertex, ed.v[kk]), gap * 1.06);
                        }
                    }
                    return self.st.g.line2(org, d);
                }
            }
        }
        // interpolation, refined until the midpoints are within tolerance
        self.approx += 1;
        let etol = self.st.tol.eff(ed.tol).max(1e-7);
        let mut n = match &g.curves[ed.c as usize] {
            Curve::Nurbs(h) => (2 * (h.n[0] as usize) + 8).max(16),
            Curve::Conic { .. } => 16 + (ceil((t1 - t0) / (PI / 8.0)) as usize) * 2,
            Curve::Line { .. } => 16,
        };
        let mut best: Option<(u32, f64)> = None;
        for _round in 0..6 {
            let smp = sample(&self.st.g, n, seed);
            // irreducible part: distance of the 3D curve from the surface at the samples
            let sgap = smp.iter().map(|x| dist(eval::surf(&self.st.g, s, x.1[0], x.1[1]).p, x.2)).fold(0.0, max);
            let ts: Vec<f64> = smp.iter().map(|x| x.0).collect();
            let uv: Vec<f64> = smp.iter().flat_map(|x| x.1).collect();
            let (kn, cp) = crate::fit::interpolate(&ts, &uv, 2, 3)?;
            let cps: Vec<V2> = cp.chunks(2).map(|q| [q[0], q[1]]).collect();
            let c2 = self.st.g.nurbs_curve2(3.min(cps.len() as u32 - 1), &cps, None, &kn)?;
            // error at midpoints
            let g = &self.st.g;
            let mut err: f64 = 0.0;
            for i in 0..n {
                let t = 0.5 * (ts[i] + ts[i + 1]);
                let uv = eval::curve2(g, c2, t)[0];
                err = err.max(dist(eval::surf(g, s, uv[0], uv[1]).p, eval::curve(g, ed.c, t).p));
            }
            let err = err.max(sgap);
            if best.map_or(true, |b| err < b.1) {
                best = Some((c2, err));
            }
            if err <= etol.max(1.5 * sgap) || n > 2048 {
                break;
            }
            n *= 2;
        }
        let (c2, err) = best.unwrap();
        if err > self.st.tol.eff(self.st.e[e.i()].tol) {
            self.st.e[e.i()].tol = err * 1.05;
            for k in 0..2 {
                let v = S::new(Kind::Vertex, ed.v[k]);
                self.raise_vtol(v, err * 1.06);
            }
        }
        Ok(c2)
    }

    /// A 2D curve entity of a PCURVE, in the surface's parameter units.
    fn curve2d(&mut self, id: u32, scale: f64) -> R<u32> {
        let e = self.ent(id)?;
        let p = self.p;
        let a = p.args(e);
        let pt2 = |rd: &Self, pid: u32| -> R<V2> {
            let c = rd.nums(&rd.args(pid)?[1]);
            Ok([c[0] * scale, c.get(1).copied().unwrap_or(0.0) * scale])
        };
        let dir2 = |rd: &Self, did: u32| -> R<V2> {
            let c = rd.nums(&rd.args(did)?[1]);
            Ok([c[0], c.get(1).copied().unwrap_or(0.0)])
        };
        match p.name(e) {
            b"LINE" => {
                let o = pt2(self, p.rf(&a[1]))?;
                let va = self.args(p.rf(&a[2]))?;
                let d = dir2(self, p.rf(&va[1]))?;
                self.st.g.line2(o, d)
            }
            b"CIRCLE" | b"ELLIPSE" => {
                let pa = self.args(p.rf(&a[1]))?;
                let o = pt2(self, p.rf(&pa[1]))?;
                let x = if let Some(V::Ref(r)) = pa.get(2) { dir2(self, *r)? } else { [1.0, 0.0] };
                let (r1, r2) = (p.num(&a[2]) * scale, if p.name(e) == b"ELLIPSE" { p.num(&a[3]) * scale } else { p.num(&a[2]) * scale });
                if r2 > r1 {
                    self.st.g.conic2(o, [-x[1], x[0]], r2, r1, true)
                } else {
                    self.st.g.conic2(o, x, r1, r2, true)
                }
            }
            _ => {
                // 2D B-spline (simple or rational complex)
                let (deg, cps, kn, w) = if let Some(b) = p.part(e, b"B_SPLINE_CURVE_WITH_KNOTS").filter(|_| e.name.1 > 0) {
                    (p.num(&b[1]), &b[2], self.knots(&b[6], &b[7]), None)
                } else if let Some(bc) = p.part(e, b"B_SPLINE_CURVE") {
                    let w = p.part(e, b"RATIONAL_B_SPLINE_CURVE").map(|r| self.nums(&r[0]));
                    let kn = match p.part(e, b"B_SPLINE_CURVE_WITH_KNOTS") {
                        Some(k) => self.knots(&k[0], &k[1]),
                        None => crate::geom::bezier_knots(self.list(&bc[1]).len()),
                    };
                    (p.num(&bc[0]), &bc[1], kn, w)
                } else {
                    return fail(Code::Unsupported, id, 3.0);
                };
                let mut pts = Vec::new();
                for r in self.list(cps) {
                    pts.push(pt2(self, p.rf(r))?);
                }
                self.st.g.nurbs_curve2(deg as u32, &pts, w.as_deref(), &kn)
            }
        }
    }

    /// pcurve from the file's own 2D curve, re-parameterised to the edge's 3D curve:
    /// on planes and B-spline surfaces STEP's parameterisation equals ours. Returns None
    /// when the file has none (or it does not fit).
    fn file_pcurve(&mut self, e: S, s: u32) -> R<Option<u32>> {
        let Some(slot) = self.fpc_map.get(e.idx()) else { return Ok(None) };
        let Some(sid) = self.face_sid.get(s) else { return Ok(None) };
        let unit_scale = match self.st.g.surfs[s as usize] {
            Surf::Plane { .. } => self.len,
            Surf::Nurbs(_) => 1.0,
            _ => return Ok(None),
        };
        let ent = self.fpc[slot as usize];
        let Some(&(_, cid)) = ent.iter().find(|x| x.0 == sid) else { return Ok(None) };
        let c2 = match self.curve2d(cid, unit_scale) {
            Ok(c) => c,
            Err(_) => return Ok(None),
        };
        let ed = self.st.e[e.i()];
        let g = &self.st.g;
        // parameter range of the 2D curve: project the edge's end points
        let dom = match &g.curves2[c2 as usize] {
            Curve2::Nurbs(h) => g.domain(h, 0),
            Curve2::Conic { .. } => [-TAU, 2.0 * TAU],
            Curve2::Line { .. } => [-1e9, 1e9],
        };
        let on = |g: &crate::geom::Geo, t: f64| { let q = eval::curve2(g, c2, t)[0]; eval::surf(g, s, q[0], q[1]) };
        // closest 2D-curve parameter to a 3D point, from a seed
        let proj = |g: &crate::geom::Geo, q: V3, seed: f64, lo: f64, hi: f64| -> f64 {
            // Gauss-Newton with the analytic derivative d/ds S(c(s)) = Su u' + Sv v'
            let mut x = seed;
            for _ in 0..20 {
                let [w, dw, _] = eval::curve2(g, c2, x);
                let e = eval::surf(g, s, w[0], w[1]);
                let d = add(scale(e.su, dw[0]), scale(e.sv, dw[1]));
                let dd = dot(d, d);
                if dd < 1e-300 {
                    break;
                }
                let step = dot(sub(e.p, q), d) / dd;
                x = clamp(x - step, lo, hi);
                if abs(step) < 1e-12 * (1.0 + abs(x)) {
                    break;
                }
            }
            x
        };
        let n = 32;
        let mut sgap: f64 = 0.0;
        for i in 0..=n {
            let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / n as f64;
            sgap = sgap.max(dist(on(g, t).p, eval::curve(g, ed.c, t).p));
        }
        // same parameterisation as the 3D curve (checked at the edge's own parameters)
        let same = sgap <= self.st.tol.eff(ed.tol).max(1e-7) * 10.0;
        
        if same {
            if sgap > self.st.tol.eff(ed.tol) {
                self.st.e[e.i()].tol = sgap * 1.05;
                for k in 0..2 {
                    self.raise_vtol(S::new(Kind::Vertex, ed.v[k]), sgap * 1.06);
                }
            }
            return Ok(Some(c2));
        }
        let p0 = eval::curve(g, ed.c, ed.t[0]).p;
        let p1 = eval::curve(g, ed.c, ed.t[1]).p;
        let per = eval::periods(g, s);
        let sbox = surf_box(g, s);
        let seed_scan = |g: &crate::geom::Geo, q: V3| -> f64 {
            if let Curve2::Line { o, d } = g.curves2[c2 as usize] {
                // closest point in uv to the point's parameters (any periodic branch)
                let (u, v, _) = eval::invert(g, s, q, None, sbox);
                let mut best = (0.0, f64::MAX);
                for ku in -1..=1 {
                    for kv in -1..=1 {
                        let w = [u + ku as f64 * per[0] - o[0], v + kv as f64 * per[1] - o[1]];
                        if (ku != 0 && per[0] == 0.0) || (kv != 0 && per[1] == 0.0) {
                            continue;
                        }
                        let t = w[0] * d[0] + w[1] * d[1];
                        let off = abs(w[0] * d[1] - w[1] * d[0]);
                        if off < best.1 {
                            best = (t, off);
                        }
                    }
                }
                return proj(g, q, best.0, best.0 - 1e3, best.0 + 1e3);
            }
            let (lo, hi) = (dom[0], dom[1]);
            let mut best = (lo, f64::MAX);
            for i in 0..=64 {
                let x = lo + (hi - lo) * i as f64 / 64.0;
                let d = dist(on(g, x).p, q);
                if d < best.1 {
                    best = (x, d);
                }
            }
            proj(g, q, best.0, dom[0], dom[1])
        };
        let (s0, mut s1) = (seed_scan(g, p0), seed_scan(g, p1));
        if ed.v[0] == ed.v[1] {
            // closed edge: the 2D curve spans a full period (or its whole domain)
            let mid = eval::curve(g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).p;
            let span = match g.curves2[c2 as usize] {
                Curve2::Line { d, .. } => (0..2).filter(|&k| per[k] > 0.0 && abs(d[k]) > 1e-9).map(|k| per[k] / abs(d[k])).next().unwrap_or(0.0),
                _ => dom[1] - dom[0],
            };
            if span > 0.0 {
                let fwd = proj(g, mid, s0 + 0.5 * span, s0 - 2.0 * span, s0 + 2.0 * span);
                let bwd = proj(g, mid, s0 - 0.5 * span, s0 - 2.0 * span, s0 + 2.0 * span);
                let (df, db) = (dist(on(g, fwd).p, mid), dist(on(g, bwd).p, mid));
                s1 = if df <= db { s0 + span } else { s0 - span };
            }
        }
        // same-parameter already? use the file curve as is
        // re-parameterise: points of the 2D curve matched to the 3D curve samples
        let m = 24usize;
        let mut ts = Vec::with_capacity(m + 1);
        let mut uv = Vec::with_capacity(2 * (m + 1));
        let mut gap: f64 = 0.0;
        let mut sp = s0;
        for i in 0..=m {
            let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / m as f64;
            let q = eval::curve(g, ed.c, t).p;
            let x = if i == 0 { s0 } else if i == m { s1 } else { proj(g, q, sp + (s1 - s0) / m as f64, dom[0].min(s0.min(s1)), dom[1].max(s0.max(s1))) };
            sp = x;
            let w = eval::curve2(g, c2, x)[0];
            gap = gap.max(dist(eval::surf(g, s, w[0], w[1]).p, q));
            ts.push(t);
            uv.extend_from_slice(&w);
        }
        // reject a curve that does not follow this edge
        if !gap.is_finite() || uv.iter().any(|x| !x.is_finite()) || gap > 1e-2 * (1.0 + dist(p0, p1)) {
            return Ok(None);
        }
        let (kn, cp) = crate::fit::interpolate(&ts, &uv, 2, 3)?;
        let cps: Vec<V2> = cp.chunks(2).map(|q| [q[0], q[1]]).collect();
        let r = self.st.g.nurbs_curve2(3, &cps, None, &kn)?;
        if gap > self.st.tol.eff(self.st.e[e.i()].tol) {
            self.st.e[e.i()].tol = gap * 1.05;
            for k in 0..2 {
                self.raise_vtol(S::new(Kind::Vertex, ed.v[k]), gap * 1.06);
            }
        }
        Ok(Some(r))
    }

    fn shifted(&mut self, c: u32, sh: V2) -> R<u32> {
        if sh == [0.0, 0.0] {
            return Ok(c);
        }
        let g = &mut self.st.g;
        match g.curves2[c as usize] {
            Curve2::Line { o, d } => g.line2([o[0] + sh[0], o[1] + sh[1]], d),
            Curve2::Conic { o, x, a, b, ccw } => g.conic2([o[0] + sh[0], o[1] + sh[1]], x, a, b, ccw),
            Curve2::Nurbs(h) => {
                let n = h.n[0] as usize;
                let cp = h.cps();
                let cps: Vec<V2> = (0..n).map(|i| [g.reals[cp + 2 * i] + sh[0], g.reals[cp + 2 * i + 1] + sh[1]]).collect();
                let (ko, nk) = h.knots_u();
                let kn = g.reals[ko..ko + nk].to_vec();
                let w = if h.rational { Some(g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
                g.nurbs_curve2(h.deg[0] as u32, &cps, w.as_deref(), &kn)
            }
        }
    }

    /// uv at the start and end of an oriented use.
    fn ends(&self, u: &Use) -> [V2; 2] {
        let ed = &self.st.e[u.e.i()];
        let a = eval::curve2(&self.st.g, u.c2, ed.t[0])[0];
        let b = eval::curve2(&self.st.g, u.c2, ed.t[1])[0];
        let (a, b) = ([a[0] + u.sh[0], a[1] + u.sh[1]], [b[0] + u.sh[0], b[1] + u.sh[1]]);
        if u.e.rev() { [b, a] } else { [a, b] }
    }

    // ------------------------------------------------------------ faces

    fn face(&mut self, id: u32) -> R<S> {
        let a = self.args(id)?;
        let p = self.p;
        let base = self.surface(p.rf(&a[2]))?;
        // each face gets its own surface record (pcurves are keyed by surface)
        let sf = self.st.g.surfs[base as usize];
        self.st.g.surfs.push(sf);
        let s = self.st.g.surfs.len() as u32 - 1;
        self.face_sid.insert(s, p.rf(&a[2]));
        let same = p.flag(&a[3]);
        let mut loops: Vec<Vec<S>> = Vec::new();
        let mut poles: Vec<S> = Vec::new();
        let mut outer = None;
        for b in self.list(&a[1]) {
            let bid = p.rf(b);
            let ba = self.args(bid)?;
            let lid = p.rf(&ba[1]);
            let ori = p.flag(&ba[2]);
            let la = self.args(lid)?;
            if self.nm(lid) == b"VERTEX_LOOP" {
                poles.push(self.vertex(p.rf(&la[1]))?);
                continue;
            }
            let mut es = Vec::new();
            for oe in self.list(&la[1]) {
                let oa = self.args(p.rf(oe))?;
                let e = self.edge(p.rf(&oa[3]))?;
                es.push(e.xor(!p.flag(&oa[4])));
            }
            if !ori {
                es.reverse();
                for x in es.iter_mut() {
                    *x = x.flip();
                }
            }
            if !same {
                es.reverse();
                for x in es.iter_mut() {
                    *x = x.flip();
                }
            }
            if self.nm(bid) == b"FACE_OUTER_BOUND" {
                outer = Some(loops.len());
            }
            loops.push(es);
        }
        let mark = self.st.mark();
        let wires = match self.assemble(s, &mut loops.clone(), &poles, outer) {
            Ok(w) => w,
            Err(x) => {
                // a sliver face (negligible area, e.g. a zero-height band) is kept as
                // given, like OCCT does; anything else is an error
                self.st.rollback(mark)?;
                match self.sliver(s, &loops) {
                    Some(w) => w,
                    None => return Err(if x.entity == NONE { Error::new(x.code, id, x.info) } else { x }),
                }
            }
        };
        let f = self.st.face(s, &wires, 0.0)?;
        Ok(f.xor(!same))
    }

    /// Build wires in (u,v): pcurves with periodic shifts, degenerate edges at
    /// singular junctions, seams for wrapping loops. Returns wires, outer first.
    fn assemble(&mut self, s: u32, loops: &mut Vec<Vec<S>>, poles: &[S], outer: Option<usize>) -> R<Vec<S>> {
        let per = eval::periods(&self.st.g, s);
        if loops.is_empty() {
            return self.natural(s, poles);
        }
        // base pcurve per edge (computed once per face)
        let mut base = IdMap::new(16);
        let mut uses: Vec<Vec<Use>> = Vec::new();
        let mut anchor: Option<V2> = None;
        for lp in loops.iter_mut() {
            // start the loop at a vertex where the surface is regular, so that branch
            // choices at singular points (poles) are made between placed neighbours
            if let Some(k) = (0..lp.len()).find(|&i| !self.singular_vertex(s, S::new(Kind::Vertex, self.st.ends(lp[i])[0]))) {
                lp.rotate_left(k);
            }
            let mut out: Vec<Use> = Vec::new();
            for (ui, &e) in lp.iter().enumerate() {
                let c2 = match base.get(e.idx()) {
                    Some(c) => c,
                    None => {
                        let c = self.pcurve(e, s)?;
                        base.insert(e.idx(), c);
                        c
                    }
                };
                let mut u = Use { e, c2, sh: [0.0, 0.0] };
                let st_uv = self.ends(&u)[0];
                // target: previous end, or the anchor for a loop's first use
                let target = match out.last() {
                    Some(prev) => Some(self.ends(prev)[1]),
                    None => anchor,
                };
                if let Some(tg) = target {
                    for k in 0..2 {
                        if per[k] > 0.0 {
                            u.sh[k] = per[k] * round((tg[k] - st_uv[k]) / per[k]);
                        }
                    }
                }
                if let Some(prev) = out.last().copied() {
                    let a = self.ends(&prev)[1];
                    // singular junction: the parameter along the collapsed direction is
                    // free; the boundary must run with the material on its left
                    if let Some(k) = self.singular_dir(s, a) {
                        if per[k] > 0.0 {
                            let o = 1 - k;
                            let e_far = self.ends(&u)[1];
                            // material side relative to the singular row
                            let side = e_far[o] - a[o];
                            let pair = prev.e.idx() == u.e.idx();
                            let mut d = self.ends(&u)[0][k] - a[k];
                            // moving +k keeps material on the left when it lies at -o for
                            // k = 1 or at +o for k = 0
                            let want_pos = if k == 0 { side > 0.0 } else { side < 0.0 };
                            let p = per[k];
                            if want_pos {
                                while d < -1e-9 { d += p; u.sh[k] += p; }
                                while d >= p - 1e-9 && !(pair && abs(d - p) < 1e-9) { d -= p; u.sh[k] -= p; }
                                if pair && abs(d) < 1e-9 { u.sh[k] += p; }
                            } else {
                                while d > 1e-9 { d -= p; u.sh[k] -= p; }
                                while d <= -p + 1e-9 && !(pair && abs(d + p) < 1e-9) { d += p; u.sh[k] += p; }
                                if pair && abs(d) < 1e-9 { u.sh[k] -= p; }
                            }
                        }
                    }
                    let b = self.ends(&u)[0];
                    let gap = [b[0] - a[0], b[1] - a[1]];
                    let gl = sqrt(gap[0] * gap[0] + gap[1] * gap[1]);
                    if gl > 1e-7 && self.singular_dir(s, a).is_some() {
                        let v = S::new(Kind::Vertex, self.st.ends(prev.e)[1]);
                        let vp = self.st.v[v.i()].p;
                        let mid = eval::surf(&self.st.g, s, 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])).p;
                        if dist(mid, vp) <= 1e-6 * (1.0 + len(vp)) + self.st.tol.eff(self.st.v[v.i()].tol) {
                            let de = self.st.edge(NONE, 0.0, gl, v, v, 0.0)?;
                            let c2 = self.st.g.line2(a, [gap[0] / gl, gap[1] / gl])?;
                            out.push(Use { e: de, c2, sh: [0.0, 0.0] });
                        }
                    }
                }
                let _ = ui;
                out.push(u);
            }
            if anchor.is_none() {
                anchor = out.first().map(|u| self.ends(u)[0]);
            }
            uses.push(out);
        }
        // closure of each loop: singular closure gap, or wrapping
        let mut wrap: Vec<(usize, usize, f64)> = Vec::new(); // (loop, direction, signed periods)
        for (li, out) in uses.iter_mut().enumerate() {
            let a = self.ends(out.last().unwrap())[1];
            let b = self.ends(&out[0])[0];
            let gap = [b[0] - a[0], b[1] - a[1]];
            let gl = sqrt(gap[0] * gap[0] + gap[1] * gap[1]);
            if gl <= 1e-7 {
                continue;
            }
            // a closure at a singular point (pole) is a degenerate edge, not a wrap
            if let Some(k) = self.singular_dir(s, a) {
                if abs(gap[1 - k]) < 1e-7 {
                    let v = S::new(Kind::Vertex, self.st.ends(out.last().unwrap().e)[1]);
                    let de = self.st.edge(NONE, 0.0, gl, v, v, 0.0)?;
                    let c2 = self.st.g.line2(a, [gap[0] / gl, gap[1] / gl])?;
                    out.push(Use { e: de, c2, sh: [0.0, 0.0] });
                    continue;
                }
            }
            let mut wrapped = false;
            // parameter tolerance from the vertex tolerance and the surface metric
            let vtx = S::new(Kind::Vertex, self.st.ends(out.last().unwrap().e)[1]);
            let tv = 2.0 * self.st.tol.eff(self.st.v[vtx.i()].tol) + 1e-9;
            let em = eval::surf(&self.st.g, s, a[0], a[1]);
            let ptol = [1e-6f64.max(tv / len(em.su).max(1e-300)), 1e-6f64.max(tv / len(em.sv).max(1e-300))];
            for k in 0..2 {
                if per[k] > 0.0 && abs(gap[1 - k]) < ptol[1 - k] {
                    let n = round(gap[k] / per[k]);
                    if n != 0.0 && abs(gap[k] - n * per[k]) < ptol[k] {
                        // end - start = -gap: the loop advanced by -n periods
                        wrap.push((li, k, -n));
                        wrapped = true;
                    }
                }
            }
            if wrapped {
                continue;
            }
            {
                // a small mismatch at a regular point is within the vertex tolerance
                let v = S::new(Kind::Vertex, self.st.ends(out.last().unwrap().e)[1]);
                let (pa, pb) = (eval::surf(&self.st.g, s, a[0], a[1]).p, eval::surf(&self.st.g, s, b[0], b[1]).p);
                let d = dist(pa, pb);
                if self.singular_dir(s, a).is_none() && d <= 2.0 * self.st.tol.eff(self.st.v[v.i()].tol) * 1.01 + 1e-6 * (1.0 + len(pa)) {
                    self.raise_vtol(v, d);
                    continue;
                }
            }
            let v = S::new(Kind::Vertex, self.st.ends(out.last().unwrap().e)[1]);
            let vp = self.st.v[v.i()].p;
            let mid = eval::surf(&self.st.g, s, 0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])).p;
            if self.singular_dir(s, a).is_some() && dist(mid, vp) <= 1e-6 * (1.0 + len(vp)) + self.st.tol.eff(self.st.v[v.i()].tol) {
                let de = self.st.edge(NONE, 0.0, gl, v, v, 0.0)?;
                let c2 = self.st.g.line2(a, [gap[0] / gl, gap[1] / gl])?;
                out.push(Use { e: de, c2, sh: [0.0, 0.0] });
            } else {
                return fail(Code::NotClosed, NONE, gl);
            }
        }
        if !wrap.is_empty() {
            self.close_wraps(s, &mut uses, &wrap, poles)?;
        }
        // attach pcurves (seam edges: one per orientation of use) and build wires
        let mut seen: Vec<(u32, bool, u32)> = Vec::new(); // (edge, rev, curve)
        for out in &uses {
            for u in out {
                let c = self.shifted(u.c2, u.sh)?;
                seen.push((u.e.idx(), u.e.rev(), c));
            }
        }
        let mut done = IdMap::new(seen.len());
        for i in 0..seen.len() {
            let (e, r, c) = seen[i];
            if !done.insert(e, 0) {
                continue;
            }
            let other = seen.iter().skip(i + 1).find(|x| x.0 == e && x.1 != r).map(|x| x.2);
            let pc = match other {
                Some(o) => if r { [o, c] } else { [c, o] },
                None => [c, NONE],
            };
            let es = S::new(Kind::Edge, e);
            if self.st.pcurve(es, s).is_none() {
                self.st.add_pcurve(es, s, pc)?;
            }
        }
        let mut wires = Vec::new();
        let order: Vec<usize> = match outer {
            Some(o) => core::iter::once(o).chain((0..uses.len()).filter(|i| *i != o)).collect(),
            None => (0..uses.len()).collect(),
        };
        for i in order {
            if uses[i].is_empty() {
                continue;
            }
            let es: Vec<S> = uses[i].iter().map(|u| u.e).collect();
            wires.push(self.st.wire(&es)?);
        }
        // the first wire must be the outer one: largest positive uv area
        if outer.is_none() && wires.len() > 1 {
            let mut best = 0;
            let mut ba = f64::MIN;
            for (i, w) in wires.iter().enumerate() {
                let a = self.wire_area(s, *w);
                if a > ba {
                    ba = a;
                    best = i;
                }
            }
            wires.swap(0, best);
        }
        Ok(wires)
    }

    /// Wires for a face whose loops do not assemble but which encloses (almost) no area:
    /// pcurves placed by continuity only. None if the face is not a sliver.
    fn sliver(&mut self, s: u32, loops: &[Vec<S>]) -> Option<Vec<S>> {
        let per = eval::periods(&self.st.g, s);
        let mut wires = Vec::new();
        let mut pts: Vec<V3> = Vec::new();
        for lp in loops {
            let mut prev: Option<V2> = None;
            for &e in lp {
                let c = self.pcurve(e, s).ok()?;
                let mut u = Use { e, c2: c, sh: [0.0, 0.0] };
                if let Some(p) = prev {
                    let st_uv = self.ends(&u)[0];
                    for k in 0..2 {
                        if per[k] > 0.0 {
                            u.sh[k] = per[k] * round((p[k] - st_uv[k]) / per[k]);
                        }
                    }
                }
                prev = Some(self.ends(&u)[1]);
                let c = self.shifted(u.c2, u.sh).ok()?;
                if self.st.pcurve(e, s).is_none() {
                    self.st.add_pcurve(e, s, [c, NONE]).ok()?;
                }
                for v in self.st.ends(e) {
                    pts.push(self.st.v[v as usize].p);
                }
            }
            wires.push(self.st.wire(lp).ok()?);
        }
        // sliver: negligible extent in some parameter direction (3D width < tolerance)
        let mut lo = [f64::MAX; 2];
        let mut hi = [f64::MIN; 2];
        let mut metric: [f64; 2] = [0.0; 2];
        for w in &wires {
            for &e in self.st.kids(*w) {
                let c = self.st.pcurve(e, s)?[0];
                let ed = &self.st.e[e.i()];
                for k in 0..=8 {
                    let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 8.0;
                    let q = eval::curve2(&self.st.g, c, t)[0];
                    let d = eval::surf(&self.st.g, s, q[0], q[1]);
                    for j in 0..2 {
                        lo[j] = min(lo[j], q[j]);
                        hi[j] = max(hi[j], q[j]);
                    }
                    metric[0] = max(metric[0], len(d.su));
                    metric[1] = max(metric[1], len(d.sv));
                }
            }
        }
        let width = min((hi[0] - lo[0]) * metric[0], (hi[1] - lo[1]) * metric[1]);
        let _ = pts;
        if width <= 10.0 * self.st.tol.lin { Some(wires) } else { None }
    }

    /// Direction k in which the surface collapses at uv (|dS/dk| ~ 0), if any.
    fn singular_dir(&self, s: u32, uv: V2) -> Option<usize> {
        let e = eval::surf(&self.st.g, s, uv[0], uv[1]);
        let sc = 1e-9 * (1.0 + len(e.p));
        if len(e.su) < sc {
            Some(0)
        } else if len(e.sv) < sc {
            Some(1)
        } else {
            None
        }
    }

    fn singular_vertex(&self, s: u32, v: S) -> bool {
        let g = &self.st.g;
        let q = self.st.v[v.i()].p;
        let (u, w, d) = eval::invert(g, s, q, None, surf_box(g, s));
        d < 1e-6 * (1.0 + len(q)) && self.singular_dir(s, [u, w]).is_some()
    }

    fn wire_area(&self, s: u32, w: S) -> f64 {
        let mut a = 0.0;
        for &e in self.st.kids(w) {
            let pc = self.st.pcurve(e, s).unwrap();
            let c = if e.rev() && pc[1] != NONE { pc[1] } else { pc[0] };
            let ed = &self.st.e[e.i()];
            let n = 8;
            for k in 0..n {
                let (ta, tb) = (ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / n as f64, ed.t[0] + (ed.t[1] - ed.t[0]) * (k + 1) as f64 / n as f64);
                let (p, q) = (eval::curve2(&self.st.g, c, ta)[0], eval::curve2(&self.st.g, c, tb)[0]);
                let d = 0.5 * (p[0] * q[1] - q[0] * p[1]);
                a += if e.rev() { -d } else { d };
            }
        }
        a
    }

    /// 3D iso-parametric curve of surface s at parameter `at` in direction k (k = 0:
    /// u fixed, curve in v; k = 1: v fixed, curve in u). Its parameter equals the free
    /// surface parameter.
    fn iso(&mut self, s: u32, k: usize, at: f64) -> R<u32> {
        let g = &mut self.st.g;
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
            (Surf::Revolution { c, o, a }, 0) => xform::curve(g, c, &Tr::rotate(o, a, at)),
            (Surf::Extrusion { c, d }, 0) => {
                let q = eval::curve(g, c, at).p;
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
                let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
                let _ = nu;
                let cp = h.cps();
                let wo = h.weights();
                let mut pts = Vec::with_capacity(m);
                let mut ws = Vec::with_capacity(m);
                for j in 0..m {
                    let mut acc = [0.0; 4];
                    for r in 0..=p {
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

    /// Seam edge along the iso-curve at `at` (direction k) between parameters f0 < f1.
    fn seam(&mut self, s: u32, k: usize, at: f64, f0: f64, f1: f64, v0: S, v1: S) -> R<S> {
        let c = self.iso(s, k, at)?;
        // the iso-curve parameter is the free surface parameter, up to a branch shift
        let q0 = self.st.v[v0.i()].p;
        let mut t0 = f0;
        let p0 = eval::curve(&self.st.g, c, t0).p;
        if dist(p0, q0) > 1e-6 * (1.0 + len(q0)) {
            // conic iso-curves are periodic: shift into the curve's branch
            let tt = self.param(c, q0);
            t0 = tt;
        }
        let t1 = t0 + (f1 - f0);
        let e = self.st.edge(c, t0, t1, v0, v1, 0.0)?;
        let d = dist(eval::curve(&self.st.g, c, t1).p, self.st.v[v1.i()].p);
        self.raise_vtol(v1, d);
        let _ = t1;
        Ok(e)
    }

    /// Close loops that wrap around a periodic direction.
    fn close_wraps(&mut self, s: u32, uses: &mut Vec<Vec<Use>>, wrap: &[(usize, usize, f64)], poles: &[S]) -> R<()> {
        let per = eval::periods(&self.st.g, s);
        if wrap.len() == 2 && wrap[0].1 == wrap[1].1 {
            // band between loops A and B: seam along the iso-curve through a vertex of A
            // and a vertex of B at the same parameter
            let k = wrap[0].1;
            let o = 1 - k;
            let (la, na) = (wrap[0].0, wrap[0].2);
            let (lb, nb) = (wrap[1].0, wrap[1].2);
            for ia in 0..uses[la].len() {
                let pa = self.ends(&uses[la][ia])[0];
                for ib in 0..uses[lb].len() {
                    let pb = self.ends(&uses[lb][ib])[0];
                    let m = round((pa[k] - pb[k]) / per[k]);
                    if abs(pa[k] - pb[k] - m * per[k]) > 1e-7 {
                        continue;
                    }
                    // rotate both loops to start at those vertices, keeping uv continuous
                    let mut a: Vec<Use> = uses[la].clone();
                    for u in a.iter_mut().take(ia) {
                        u.sh[k] += na * per[k];
                    }
                    a.rotate_left(ia);
                    let mut bl: Vec<Use> = uses[lb].clone();
                    for u in bl.iter_mut().take(ib) {
                        u.sh[k] += nb * per[k];
                    }
                    bl.rotate_left(ib);
                    let va = S::new(Kind::Vertex, self.st.ends(a[0].e)[0]);
                    let vb = S::new(Kind::Vertex, self.st.ends(bl[0].e)[0]);
                    let ua = pa[k];
                    let ua_end = ua + na * per[k];
                    // B starts where A ends
                    let shb = ua_end - pb[k];
                    for u in bl.iter_mut() {
                        u.sh[k] += shb;
                    }
                    let (fa, fb) = (pa[o], pb[o]);
                    let (lo, hi, vlo, vhi) = if fa < fb { (fa, fb, va, vb) } else { (fb, fa, vb, va) };
                    let sm = self.seam(s, k, ua, lo, hi, vlo, vhi)?;
                    let t0e = self.st.e[sm.i()].t[0];
                    let mk = |rd: &mut Self, at: f64| -> R<u32> {
                        let mut org = [0.0; 2];
                        org[k] = at;
                        org[o] = lo - t0e;
                        let mut d = [0.0; 2];
                        d[o] = 1.0;
                        rd.st.g.line2(org, d)
                    };
                    let to_b = if vlo == va { sm } else { sm.flip() };
                    let c_end = mk(self, ua_end)?;
                    let c_start = mk(self, ua)?;
                    let mut merged = a;
                    merged.push(Use { e: to_b, c2: c_end, sh: [0.0, 0.0] });
                    merged.extend(bl);
                    merged.push(Use { e: to_b.flip(), c2: c_start, sh: [0.0, 0.0] });
                    uses[la] = merged;
                    uses[lb] = Vec::new();
                    return Ok(());
                }
            }
            // no vertex pair at the same parameter: a seam straight in (u,v) between the
            // nearest pair; its 3D curve is fitted to the surface and is used by this
            // face only, so neighbouring faces keep their edges
            let a = uses[la].clone();
            let mut bl = uses[lb].clone();
            let pa = self.ends(&a[0])[0];
            let (mut ib, mut bd) = (0usize, f64::MAX);
            for (i, u) in bl.iter().enumerate() {
                let pb = self.ends(u)[0];
                let d = abs(eval::rem(pb[k] - pa[k] + 0.5 * per[k], per[k]) - 0.5 * per[k]);
                if d < bd {
                    bd = d;
                    ib = i;
                }
            }
            for u in bl.iter_mut().take(ib) {
                u.sh[k] += nb * per[k];
            }
            bl.rotate_left(ib);
            let pb = self.ends(&bl[0])[0];
            let ua_end = pa[k] + na * per[k];
            // put B's start next to A's end
            let shb = per[k] * round((ua_end - pb[k]) / per[k]);
            for u in bl.iter_mut() {
                u.sh[k] += shb;
            }
            let pb = self.ends(&bl[0])[0];
            let mut from = pa;
            from[k] = ua_end;
            let d = [pb[0] - from[0], pb[1] - from[1]];
            let l = sqrt(d[0] * d[0] + d[1] * d[1]);
            let dir = [d[0] / l, d[1] / l];
            let n = 32;
            let ts: Vec<f64> = (0..=n).map(|i| l * i as f64 / n as f64).collect();
            let mut pts = Vec::with_capacity(3 * (n + 1));
            for &t in &ts {
                pts.extend_from_slice(&eval::surf(&self.st.g, s, from[0] + dir[0] * t, from[1] + dir[1] * t).p);
            }
            let (kn, cp) = crate::fit::interpolate(&ts, &pts, 3, 3)?;
            let cps: Vec<V3> = cp.chunks(3).map(|q| [q[0], q[1], q[2]]).collect();
            let c3 = self.st.g.nurbs_curve(3, &cps, None, &kn)?;
            let va = S::new(Kind::Vertex, self.st.ends(a[0].e)[0]);
            let vb = S::new(Kind::Vertex, self.st.ends(bl[0].e)[0]);
            let sm = self.st.edge(c3, 0.0, l, va, vb, 0.0)?;
            let mut err: f64 = 0.0;
            for i in 0..n {
                let t = 0.5 * (ts[i] + ts[i + 1]);
                err = err.max(dist(eval::curve(&self.st.g, c3, t).p, eval::surf(&self.st.g, s, from[0] + dir[0] * t, from[1] + dir[1] * t).p));
            }
            if err > self.st.tol.lin {
                self.st.e[sm.i()].tol = err * 1.05;
                self.raise_vtol(va, err * 1.06);
                self.raise_vtol(vb, err * 1.06);
            }
            let c_fwd = self.st.g.line2(from, dir)?;
            let mut back = from;
            back[k] -= na * per[k];
            let c_rev = self.st.g.line2(back, dir)?;
            let mut merged = a;
            merged.push(Use { e: sm, c2: c_fwd, sh: [0.0, 0.0] });
            merged.extend(bl);
            merged.push(Use { e: sm.flip(), c2: c_rev, sh: [0.0, 0.0] });
            uses[la] = merged;
            uses[lb] = Vec::new();
            return Ok(());
        }
        if wrap.len() == 1 && wrap[0].1 == 0 {
            // cap: one loop wrapping in u; the face reaches a pole in v
            let (li, _, n) = wrap[0];
            let up = n > 0.0; // advancing +u: material above (towards v max)
            let u0 = uses[li][0];
            let p0 = self.ends(&u0)[0];
            let vpole = self.pole_v(s, p0[1], up).ok_or(Error::new(Code::Unsupported, NONE, 21.0))?;
            let pp = eval::surf(&self.st.g, s, p0[0], vpole).p;
            let pv = match poles.iter().find(|v| dist(self.st.v[v.i()].p, pp) < 1e-6 * (1.0 + len(pp))) {
                Some(v) => *v,
                None => self.st.vertex(pp, 0.0)?,
            };
            let va = S::new(Kind::Vertex, self.st.ends(u0.e)[0]);
            let (lo, hi, vlo, vhi) = if p0[1] < vpole { (p0[1], vpole, va, pv) } else { (vpole, p0[1], pv, va) };
            let sm = self.seam(s, 0, p0[0], lo, hi, vlo, vhi)?;
            let t0e = self.st.e[sm.i()].t[0];
            let uend = p0[0] + n * per[0];
            let line_at = |rd: &mut Self, uk: f64| rd.st.g.line2([uk, lo - t0e], [0.0, 1.0]);
            let to_pole = if vlo == va { sm } else { sm.flip() };
            let c_end = line_at(self, uend)?;
            let c_start = line_at(self, p0[0])?;
            let de = self.st.edge(NONE, 0.0, abs(uend - p0[0]), pv, pv, 0.0)?;
            let dc = self.st.g.line2([uend, vpole], [if uend > p0[0] { -1.0 } else { 1.0 }, 0.0])?;
            let l = &mut uses[li];
            l.push(Use { e: to_pole, c2: c_end, sh: [0.0, 0.0] });
            l.push(Use { e: de, c2: dc, sh: [0.0, 0.0] });
            l.push(Use { e: to_pole.flip(), c2: c_start, sh: [0.0, 0.0] });
            return Ok(());
        }
        fail(Code::Unsupported, NONE, 22.0 + wrap.len() as f64)
    }

    /// v of the singular row (pole) on the material side, if the surface has one.
    fn pole_v(&self, s: u32, v: f64, up: bool) -> Option<f64> {
        let g = &self.st.g;
        let cand: Vec<f64> = match &g.surfs[s as usize] {
            Surf::Sphere { .. } => alloc::vec![-HALF_PI, HALF_PI],
            Surf::Cone { r, a, .. } => alloc::vec![-r / sin(*a)],
            Surf::Nurbs(h) => g.domain(h, 1).to_vec(),
            Surf::Revolution { c, .. } => curve_ends(g, *c),
            _ => Vec::new(),
        };
        cand.into_iter()
            .filter(|&pv| if up { pv > v } else { pv < v })
            .find(|&pv| {
                let a = eval::surf(g, s, 0.0, pv).p;
                let b = eval::surf(g, s, 2.0, pv).p;
                let c = eval::surf(g, s, 4.0, pv).p;
                dist(a, b) + dist(a, c) < 1e-7 * (1.0 + len(a))
            })
    }

    /// Face without edge loops (full sphere or torus given by its surface).
    fn natural(&mut self, s: u32, poles: &[S]) -> R<Vec<S>> {
        let g = &self.st.g;
        match g.surfs[s as usize] {
            Surf::Sphere { .. } => {
                let pn = eval::surf(g, s, 0.0, HALF_PI).p;
                let ps = eval::surf(g, s, 0.0, -HALF_PI).p;
                let find = |rd: &mut Self, q: V3| -> R<S> {
                    match poles.iter().find(|v| dist(rd.st.v[v.i()].p, q) < 1e-6 * (1.0 + len(q))) {
                        Some(v) => Ok(*v),
                        None => rd.st.vertex(q, 0.0),
                    }
                };
                let (vn, vs) = (find(self, pn)?, find(self, ps)?);
                let sm = self.seam(s, 0, 0.0, -HALF_PI, HALF_PI, vs, vn)?;
                let t0 = self.st.e[sm.i()].t[0];
                let (dn, ds) = (self.st.edge(NONE, 0.0, TAU, vn, vn, 0.0)?, self.st.edge(NONE, 0.0, TAU, vs, vs, 0.0)?);
                let c0 = self.st.g.line2([0.0, -HALF_PI - t0], [0.0, 1.0])?;
                let c1 = self.st.g.line2([TAU, -HALF_PI - t0], [0.0, 1.0])?;
                self.st.add_pcurve(sm, s, [c1, c0])?;
                let a = self.st.g.line2([0.0, -HALF_PI], [1.0, 0.0])?;
                let b = self.st.g.line2([TAU, HALF_PI], [-1.0, 0.0])?;
                self.st.add_pcurve(ds, s, [a, NONE])?;
                self.st.add_pcurve(dn, s, [b, NONE])?;
                Ok(alloc::vec![self.st.wire(&[ds, sm, dn, sm.flip()])?])
            }
            _ => fail(Code::Unsupported, s, 30.0),
        }
    }

    // ------------------------------------------------------------ shells, solids

    fn shell(&mut self, id: u32) -> R<S> {
        if let Some(v) = self.cached(id) {
            return Ok(S(v));
        }
        let a = self.args(id)?;
        let p = self.p;
        let r = if self.nm(id) == b"ORIENTED_CLOSED_SHELL" || self.nm(id) == b"ORIENTED_OPEN_SHELL" {
            let sh = self.shell(p.rf(&a[2]))?;
            if p.flag(&a[3]) {
                sh
            } else {
                let fs: Vec<S> = self.st.kids(sh).iter().map(|f| f.flip()).collect();
                self.st.shell(&fs)?
            }
        } else {
            let mut fs = Vec::new();
            for f in self.list(&a[1]) {
                fs.push(self.face(p.rf(f))?);
            }
            self.st.shell(&fs)?
        };
        self.cache.insert(id, r.0);
        Ok(r)
    }

    /// A representation item -> shape (solid, shell compound), or None if not geometric.
    fn item(&mut self, id: u32) -> R<Option<S>> {
        if let Some(v) = self.cached(id) {
            return Ok(Some(S(v)));
        }
        let a = self.args(id)?;
        let p = self.p;
        let r = match self.nm(id) {
            b"MANIFOLD_SOLID_BREP" => {
                let sh = self.shell(p.rf(&a[1]))?;
                self.st.solid(&[sh])?
            }
            b"BREP_WITH_VOIDS" => {
                let mut shs = alloc::vec![self.shell(p.rf(&a[1]))?];
                for v in self.list(&a[2]) {
                    let x = self.shell(p.rf(v))?;
                    shs.push(x);
                }
                self.st.solid(&shs)?
            }
            b"SHELL_BASED_SURFACE_MODEL" => {
                let mut shs = Vec::new();
                for v in self.list(&a[1]) {
                    shs.push(self.shell(p.rf(v))?);
                }
                if shs.len() == 1 { shs[0] } else { self.st.compound(&shs)? }
            }
            b"CLOSED_SHELL" | b"OPEN_SHELL" => self.shell(id)?,
            _ => return Ok(None),
        };
        self.cache.insert(id, r.0);
        Ok(Some(r))
    }

    // ------------------------------------------------------------ assemblies

    fn frame_tr(&self, a: u32, b: u32) -> R<Tr> {
        // rigid transform taking placement a onto placement b
        let fa = self.ax3(a)?;
        let fb = self.ax3(b)?;
        Ok(frames_tr(&fa, &fb))
    }

    /// Whole-file import: a single shape (solid/shell) or a compound of placed parts.
    pub fn run(&mut self) -> R<S> {
        let p = self.p;
        // representations and their relationships
        let is_rep = |n: &[u8]| n.ends_with(b"SHAPE_REPRESENTATION");
        let mut reps: Vec<u32> = Vec::new();
        let mut same: Vec<(u32, u32)> = Vec::new();
        let mut placed: Vec<(u32, u32, Tr)> = Vec::new(); // (parent rep, child rep, T)
        // (rep_1, rep_2, item_1, item_2, relationship id)
        let mut rels: Vec<(u32, u32, u32, u32, u32)> = Vec::new();
        // product structure: PDS -> definition, SDR: PDS -> rep, CDSR: relation -> PDS
        let mut pds_def = IdMap::new(64);
        let mut pd_rep = IdMap::new(64);
        let mut sdr: Vec<(u32, u32)> = Vec::new();
        let mut cdsr: Vec<(u32, u32)> = Vec::new();
        for e in &p.ents {
            let n = p.name(e);
            if is_rep(n) && p.args(e).len() >= 3 && matches!(p.args(e)[1], V::List(..)) {
                reps.push(e.id);
            } else if n == b"SHAPE_REPRESENTATION_RELATIONSHIP" {
                let a = p.args(e);
                same.push((p.rf(&a[2]), p.rf(&a[3])));
            } else if n == b"PRODUCT_DEFINITION_SHAPE" {
                pds_def.insert(e.id, p.rf(&p.args(e)[2]));
            } else if n == b"SHAPE_DEFINITION_REPRESENTATION" {
                let a = p.args(e);
                sdr.push((p.rf(&a[0]), p.rf(&a[1])));
            } else if n == b"CONTEXT_DEPENDENT_SHAPE_REPRESENTATION" {
                let a = p.args(e);
                cdsr.push((p.rf(&a[0]), p.rf(&a[1])));
            } else if e.name.1 == 0 {
                if let (Some(rr), Some(rt)) = (p.part(e, b"REPRESENTATION_RELATIONSHIP"), p.part(e, b"REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")) {
                    let t = p.rf(&rt[0]);
                    if self.nm(t) == b"ITEM_DEFINED_TRANSFORMATION" {
                        let ta = p.args(self.ent(t)?);
                        rels.push((p.rf(&rr[2]), p.rf(&rr[3]), p.rf(&ta[2]), p.rf(&ta[3]), e.id));
                    }
                }
            }
        }
        for (d, r) in &sdr {
            if let Some(pd) = pds_def.get(*d) {
                pd_rep.insert(pd, *r);
            }
        }
        if reps.is_empty() {
            // no representation structure: take every solid / shell model at face value
            let mut out = Vec::new();
            for e in &p.ents {
                if matches!(p.name(e), b"MANIFOLD_SOLID_BREP" | b"BREP_WITH_VOIDS" | b"SHELL_BASED_SURFACE_MODEL") {
                    if let Some(s) = self.item(e.id)? {
                        out.push(s);
                    }
                }
            }
            return self.finish(out);
        }
        // groups of representations sharing a frame (union-find over SRRs)
        let mut grp: Vec<u32> = (0..reps.len() as u32).collect();
        let idx = |id: u32| reps.iter().position(|r| *r == id);
        fn root(g: &mut [u32], mut i: u32) -> u32 {
            while g[i as usize] != i {
                g[i as usize] = g[g[i as usize] as usize];
                i = g[i as usize];
            }
            i
        }
        for (a, b) in &same {
            if let (Some(x), Some(y)) = (idx(*a), idx(*b)) {
                let (rx, ry) = (root(&mut grp, x as u32), root(&mut grp, y as u32));
                grp[rx as usize] = ry;
            }
        }
        let gid = |g: &mut Vec<u32>, id: u32| idx(id).map(|i| root(g, i as u32));
        // which representation of each transformed relationship is the child: from the
        // product structure (NAUO related = child) when available, else rep_1
        let mut child_of_rel = IdMap::new(16);
        for (rel, pds) in &cdsr {
            let Some(nauo) = pds_def.get(*pds) else { continue };
            let Ok(na) = self.args(nauo) else { continue };
            if na.len() >= 5 {
                if let Some(rep) = pd_rep.get(p.rf(&na[4])) {
                    child_of_rel.insert(*rel, rep);
                }
            }
        }
        for &(r1, r2, i1, i2, rid) in &rels {
            let (child, parent) = match child_of_rel.get(rid) {
                Some(c) if gid(&mut grp, c) == gid(&mut grp, r2) && gid(&mut grp, c) != gid(&mut grp, r1) => (r2, r1),
                _ => (r1, r2),
            };
            // the transform maps the child's placement item onto the parent's
            let child_items: Vec<u32> = self.args(child).map(|a| self.list(&a[1]).iter().map(|v| p.rf(v)).collect()).unwrap_or_default();
            let tr = if child_items.contains(&i2) && !child_items.contains(&i1) { self.frame_tr(i2, i1)? } else { self.frame_tr(i1, i2)? };
            placed.push((parent, child, tr));
        }
        // children per group
        let mut kids: Vec<(u32, u32, Tr)> = Vec::new();
        let mut is_child = alloc::vec![false; reps.len()];
        for (pa, ch, tr) in &placed {
            if let (Some(a), Some(b)) = (gid(&mut grp, *pa), gid(&mut grp, *ch)) {
                if a != b {
                    kids.push((a, b, *tr));
                    is_child[b as usize] = true;
                }
            }
        }
        // roots: representations of top-level products (product definitions that are not
        // the child of any assembly usage); without product structure, every group that
        // is nobody's child
        let mut child_pd = IdMap::new(16);
        for e in &p.ents {
            if p.name(e) == b"NEXT_ASSEMBLY_USAGE_OCCURRENCE" {
                let a = p.args(e);
                if a.len() >= 5 {
                    child_pd.insert(p.rf(&a[4]), 0);
                }
            }
        }
        let mut root_grp: Vec<u32> = Vec::new();
        for (d, r) in &sdr {
            if let Some(pd) = pds_def.get(*d) {
                if self.nm(pd).starts_with(b"PRODUCT_DEFINITION") && child_pd.get(pd).is_none() {
                    if let Some(g) = gid(&mut grp, *r) {
                        if !root_grp.contains(&g) {
                            root_grp.push(g);
                        }
                    }
                }
            }
        }
        let mut out = Vec::new();
        let mut base_cache = IdMap::new(16);
        for i in 0..reps.len() as u32 {
            let is_root = if root_grp.is_empty() { !is_child[i as usize] } else { root_grp.contains(&i) };
            if root(&mut grp, i) == i && is_root {
                self.place(&reps, &mut grp, &kids, i, Tr::ID, 0, &mut out, &mut base_cache)?;
            }
        }
        self.finish(out)
    }

    #[allow(clippy::too_many_arguments)]
    fn place(&mut self, reps: &[u32], grp: &mut Vec<u32>, kids: &[(u32, u32, Tr)], g: u32, tr: Tr, depth: u32, out: &mut Vec<S>, base: &mut IdMap) -> R<()> {
        if depth > 32 {
            return fail(Code::Limit, NONE, depth as f64);
        }
        let p = self.p;
        fn root(g: &mut [u32], mut i: u32) -> u32 {
            while g[i as usize] != i {
                i = g[i as usize];
            }
            i
        }
        for (i, rid) in reps.iter().enumerate() {
            if root(grp, i as u32) != g {
                continue;
            }
            let e = self.ent(*rid)?;
            let a = p.args(e);
            self.set_units(p.rf(&a[2]));
            for it in self.list(&a[1]) {
                let iid = p.rf(it);
                if self.nm(iid) == b"MAPPED_ITEM" {
                    // REPRESENTATION_MAP(origin, rep), target
                    let ma = self.args(iid)?;
                    let rm = self.args(p.rf(&ma[1]))?;
                    let sub = p.rf(&rm[1]);
                    let t = self.frame_tr(p.rf(&rm[0]), p.rf(&ma[2]))?;
                    if let Some(j) = reps.iter().position(|r| *r == sub) {
                        let gj = root(grp, j as u32);
                        self.place(reps, grp, kids, gj, compose(&tr, &t), depth + 1, out, base)?;
                        self.set_units(p.rf(&a[2]));
                    }
                    continue;
                }
                if let Some(s) = self.item(iid)? {
                    let placed = if tr == Tr::ID { s } else { xform::shape(self.st, s, &tr)? };
                    let _ = base;
                    out.push(placed);
                }
            }
        }
        for (pa, ch, t) in kids.iter().copied().collect::<Vec<_>>() {
            if pa == g {
                self.place(reps, grp, kids, ch, compose(&tr, &t), depth + 1, out, base)?;
            }
        }
        Ok(())
    }

    fn finish(&mut self, out: Vec<S>) -> R<S> {
        match out.len() {
            0 => self.st.compound(&[]),
            1 => Ok(out[0]),
            _ => self.st.compound(&out),
        }
    }
}

/// Parameter range box of a surface for global searches.
fn surf_box(g: &crate::geom::Geo, s: u32) -> [f64; 4] {
    match &g.surfs[s as usize] {
        Surf::Nurbs(h) => {
            let (a, b) = (g.domain(h, 0), g.domain(h, 1));
            [a[0], a[1], b[0], b[1]]
        }
        Surf::Revolution { c, .. } => {
            let d = curve_ends(g, *c);
            [0.0, TAU, d[0], d[1]]
        }
        Surf::Extrusion { c, .. } => {
            let d = curve_ends(g, *c);
            [d[0], d[1], -1e3, 1e3]
        }
        Surf::Offset { s: b, .. } => surf_box(g, *b),
        _ => [0.0, TAU, -1e3, 1e3],
    }
}

fn curve_ends(g: &crate::geom::Geo, c: u32) -> Vec<f64> {
    match &g.curves[c as usize] {
        Curve::Nurbs(h) => g.domain(h, 0).to_vec(),
        Curve::Conic { .. } => alloc::vec![0.0, TAU],
        Curve::Line { .. } => alloc::vec![-1e3, 1e3],
    }
}

/// Rigid transform mapping frame a onto frame b.
pub fn frames_tr(a: &Frame, b: &Frame) -> Tr {
    let (ay, by) = (a.y(), b.y());
    // R = B * A^T (columns x, y, z)
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = b.x[i] * a.x[j] + by[i] * ay[j] + b.z[i] * a.z[j];
        }
    }
    let r = Tr { m, t: [0.0; 3] };
    Tr { m, t: sub(b.o, r.dir(a.o)) }
}

/// a after b: x -> a(b(x)).
pub fn compose(a: &Tr, b: &Tr) -> Tr {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = a.m[i][0] * b.m[0][j] + a.m[i][1] * b.m[1][j] + a.m[i][2] * b.m[2][j];
        }
    }
    Tr { m, t: a.pt(b.t) }
}

/// Parse and import a STEP file into the store.
pub fn import(st: &mut Store, src: &[u8]) -> R<S> {
    let p = P21::parse(src)?;
    let mut r = Reader::new(&p, st);
    r.run()
}
