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
//! * Loops are laid out on their surfaces by `boundary`.
//! * Assemblies: representation relationships with transformations and mapped items
//!   are followed from the roots; each placed part is a transformed copy.

use super::boundary::{collapsed, pole_row, wire_area, Boundary};
use super::p21::{P21, V};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Surf};
use crate::math::*;
use crate::topo::{IdMap, Kind, Store, S};
use crate::xform::{self, Tr};
use alloc::vec::Vec;

/// How much of the kernel's tolerance a spline may be off a line or a plane to be read as one.
const FLAT: f64 = 0.1;

pub struct Reader<'a, 'b> {
    p: &'a P21<'a>,
    pub st: &'b mut Store,
    /// length unit in mm, angle unit in radians
    len: f64,
    ang: f64,
    cache: IdMap,
    /// the free-form surfaces so far
    free: Vec<u32>,
    /// number of pcurves approximated and tolerance raises (diagnostics)
    pub approx: u32,
    /// file pcurves per edge: edge index -> slot in `fpc` (up to two (surface, curve2d))
    fpc_map: IdMap,
    fpc: Vec<[(u32, u32); 2]>,
    /// STEP surface id of each face's surface (our surface id -> step id)
    face_sid: IdMap,
    /// styled items: (item id, colour, applied)
    styles: Vec<(u32, [f32; 4], bool)>,
    /// representation id -> product name (span in the source)
    rep_name: Vec<(u32, &'a [u8])>,
    /// edges split where they pass through a pole of a sphere they bound: edge index ->
    /// slot in `pieces` (forward pieces, in order)
    esplit: IdMap,
    pieces: Vec<Vec<S>>,
    /// the file's distance uncertainty (mm), 0 if none
    uncert: f64,
    /// whether the face last read had its loops running against its own flag; None when
    /// the geometry does not tell
    pub(super) turned: Option<bool>,
    /// edges only one face of the current shell uses
    lone: Vec<S>,
    /// faces read with their sense flag the other way
    unsaid: Vec<u32>,
    /// whether the face last read had a loop whose own edges contradict one another
    doubtful: bool,
    /// faces whose loops run the other way than their edges were taken to say
    backwards: Vec<u32>,
    /// placement the geometry being read is put in as it is read (points, directions and
    /// lengths): an assembly's parts are built where they go, not built and copied
    tr: Tr,
    /// items read so far: (item id, its shape, the placement it was read in)
    placed: Vec<(u32, S, Tr)>,
    /// edge splits a face's assembly asked for (edge, parameter), applied before it is
    /// assembled again
    pub(super) want_split: Vec<(S, f64, f64)>,
    /// whether assembly may still ask for splits (bounded retries)
    pub(super) split_ok: bool,
    /// vertex id -> the vertex at the same point it is read as (see `import`)
    weld: IdMap,
    /// edge index -> number of oriented uses in the current shell
    euse: IdMap,
    /// faces that cannot be read are left out and counted, not refused with the whole file
    leave_out: bool,
    left_out: u32,
}

fn perr(id: u32) -> Error {
    Error::new(Code::Parse, id, 0.0)
}

impl<'a, 'b> Reader<'a, 'b> {
    pub fn new(p: &'a P21<'a>, st: &'b mut Store) -> Self {
        Reader { p, st, len: 1.0, ang: 1.0, cache: IdMap::new(p.ents.len() / 4 + 16), free: Vec::new(), approx: 0, fpc_map: IdMap::new(64), fpc: Vec::new(), face_sid: IdMap::new(64), styles: Vec::new(), rep_name: Vec::new(), esplit: IdMap::new(16), pieces: Vec::new(), uncert: 0.0, turned: None, unsaid: Vec::new(), doubtful: false, backwards: Vec::new(), lone: Vec::new(), tr: Tr::ID, placed: Vec::new(), want_split: Vec::new(), split_ok: false, weld: IdMap::new(16), euse: IdMap::new(16), leave_out: false, left_out: 0 }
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

    /// The unit of angles where a file names none: radians, unless a cone's half angle, which
    /// is less than a right one, says that they are degrees.
    fn unnamed_angle(&self) -> f64 {
        let p = self.p;
        let steep = p.ents.iter().any(|e| p.name(e) == b"CONICAL_SURFACE" && p.args(e).get(3).is_some_and(|x| p.num(x) >= HALF_PI));
        if steep { PI / 180.0 } else { 1.0 }
    }

    fn set_units(&mut self, ctx: u32) {
        let (mut l, mut a) = (1.0, None);
        if let Some(e) = self.p.get(ctx) {
            if let Some(g) = self.p.part(e, b"GLOBAL_UNIT_ASSIGNED_CONTEXT") {
                for u in self.list(&g[0]) {
                    match self.unit(self.p.rf(u), 0) {
                        Some((0, f)) => l = f,
                        Some((1, f)) => a = Some(f),
                        _ => {}
                    }
                }
            }
        }
        self.len = l;
        self.ang = a.unwrap_or_else(|| self.unnamed_angle());
        // GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(x), unit, ..)))
        self.uncert = 0.0;
        if let Some(e) = self.p.get(ctx) {
            if let Some(g) = self.p.part(e, b"GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT") {
                for u in self.list(&g[0]) {
                    if let Some(ue) = self.p.get(self.p.rf(u)) {
                        let ua = self.p.args(ue);
                        let x = ua.first().map(|v| self.p.num(v)).unwrap_or(0.0);
                        let f = ua.get(1).and_then(|v| self.unit(self.p.rf(v), 0)).map_or(l, |x| x.1);
                        if x > 0.0 && x.is_finite() {
                            self.uncert = self.uncert.max(x * f);
                        }
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------ geometry

    fn pt(&self, id: u32) -> R<V3> {
        let a = self.args(id)?;
        let c = self.nums(&a[1]);
        if c.len() < 2 {
            return fail(Code::Parse, id, 1.0);
        }
        Ok(self.tr.pt([c[0] * self.len, c[1] * self.len, c.get(2).copied().unwrap_or(0.0) * self.len]))
    }
    /// The length unit in the placement read in (mm per file unit).
    fn lu(&self) -> f64 {
        self.len * self.tr.factor()
    }
    fn dir(&self, id: u32) -> R<V3> {
        let a = self.args(id)?;
        let c = self.nums(&a[1]);
        let d = [c[0], c.get(1).copied().unwrap_or(0.0), c.get(2).copied().unwrap_or(0.0)];
        unit(d, 0.0).map(|d| self.tr.udir(d)).ok_or(Error::new(Code::Degenerate, id, 0.0))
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
        let g_len = self.lu();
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
            x if on_surfaces(x) || x == b"TRIMMED_CURVE" => self.curve(p.rf(&a[1]))?,
            _ => self.bspline_curve(id)?,
        };
        self.cache.insert(id, c);
        Ok(c)
    }

    /// The knots of a B-spline whose entity gives none: n control points of degree d in one
    /// direction, spaced as the kind of its entity says.
    fn implied_knots(&self, e: &crate::step::p21::Ent, n: usize, d: f64) -> Vec<f64> {
        let d = (d as usize).max(1);
        let is = |x: &[&[u8]]| x.iter().any(|x| self.p.is(e, x));
        if is(&[b"UNIFORM_CURVE", b"UNIFORM_SURFACE"]) {
            return (0..n + d + 1).map(|i| i as f64 - d as f64).collect();
        }
        // (evenly spaced, but the end knots repeated; a Bezier's inner knots repeat too, one
        // piece after another)
        let each = if is(&[b"QUASI_UNIFORM_CURVE", b"QUASI_UNIFORM_SURFACE"]) { 1 } else { d };
        let last = n.saturating_sub(1 + d).div_ceil(each) + 1;
        (0..n + d + 1).map(|i| if i <= d { 0 } else { ((i - d - 1) / each + 1).min(last) } as f64).collect()
    }

    /// Degree, control points, knots and weights of a B-spline curve entity, simple or
    /// complex (2D or 3D).
    fn bspline_curve_data(&self, id: u32) -> R<Option<(f64, &'a V, Vec<f64>, Option<Vec<f64>>)>> {
        let (e, p) = (self.ent(id)?, self.p);
        if e.name.1 > 0 {
            // (a simple one: its name comes first)
            let b = p.args(e);
            return Ok(match p.name(e) {
                b"B_SPLINE_CURVE_WITH_KNOTS" => Some((p.num(&b[1]), &b[2], self.knots(&b[6], &b[7]), None)),
                b"QUASI_UNIFORM_CURVE" | b"UNIFORM_CURVE" | b"BEZIER_CURVE" => Some((p.num(&b[1]), &b[2], self.implied_knots(e, self.list(&b[2]).len(), p.num(&b[1])), None)),
                _ => None,
            });
        }
        Ok(p.part(e, b"B_SPLINE_CURVE").map(|b| {
            let knots = match p.part(e, b"B_SPLINE_CURVE_WITH_KNOTS") {
                Some(k) => self.knots(&k[0], &k[1]),
                None => self.implied_knots(e, self.list(&b[1]).len(), p.num(&b[0])),
            };
            (p.num(&b[0]), &b[1], knots, p.part(e, b"RATIONAL_B_SPLINE_CURVE").map(|r| self.nums(&r[0])))
        }))
    }

    fn bspline_curve(&mut self, id: u32) -> R<u32> {
        let p = self.p;
        let Some((deg, cps, kn, w)) = self.bspline_curve_data(id)? else { return fail(Code::Unsupported, id, 1.0) };
        let mut pts = Vec::new();
        for r in self.list(cps) {
            let q = self.pt(p.rf(r))?;
            pts.push(q);
        }
        self.st.g.nurbs_curve(deg as u32, &pts, w.as_deref(), &kn).map_err(|x| Error::new(x.code(), id, x.info()))
    }

    fn surface(&mut self, id: u32) -> R<u32> {
        if let Some(s) = self.cached(id) {
            return Ok(s);
        }
        let e = self.ent(id)?;
        let p = self.p;
        let a = p.args(e);
        let l = self.lu();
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
        let s = self.once(s);
        self.cache.insert(id, s);
        Ok(s)
    }

    /// A free-form surface the file has given before, in place of the same again.
    fn once(&mut self, s: u32) -> u32 {
        if !matches!(self.st.g.surfs[s as usize], Surf::Nurbs(_) | Surf::Extrusion { .. }) {
            return s;
        }
        if let Some(x) = self.free.iter().find(|x| self.st.g.same_surf(**x, s)) {
            return *x;
        }
        self.free.push(s);
        s
    }

    fn bspline_surface(&mut self, id: u32) -> R<u32> {
        let e = self.ent(id)?;
        let p = self.p;
        // (a simple entity's name comes first)
        let simple = (e.name.1 > 0) as usize;
        let known = [&b"B_SPLINE_SURFACE_WITH_KNOTS"[..], b"QUASI_UNIFORM_SURFACE", b"UNIFORM_SURFACE", b"BEZIER_SURFACE"];
        let head = if simple == 1 { known.contains(&p.name(e)).then(|| p.args(e)) } else { p.part(e, b"B_SPLINE_SURFACE") };
        let Some(b) = head else { return fail(Code::Unsupported, id, 2.0) };
        let (du, dv, net) = (p.num(&b[simple]), p.num(&b[simple + 1]), &b[simple + 2]);
        let w: Option<Vec<f64>> = p.part(e, b"RATIONAL_B_SPLINE_SURFACE").map(|r| self.list(&r[0]).iter().flat_map(|row| self.nums(row)).collect());
        let (ku, kv) = match p.part(e, b"B_SPLINE_SURFACE_WITH_KNOTS") {
            Some(k) => {
                let k = &k[8 * simple..];
                (self.knots(&k[0], &k[2]), self.knots(&k[1], &k[3]))
            }
            None => {
                let rows = self.list(net);
                (self.implied_knots(e, rows.len(), du), self.implied_knots(e, rows.first().map_or(0, |r| self.list(r).len()), dv))
            }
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
        // a flat one is read as the plane it is: every later operation knows what to do with
        // a plane, while a spline could be anything
        if w.as_ref().map_or(true, |w| w.iter().all(|x| *x > 0.0)) && nu * nv == pts.len() && nu > 1 && nv > 1 {
            if let Some(f) = crate::geom::flat_net(&pts, nv, FLAT * self.st.tol.lin) {
                return self.st.g.plane(f);
            }
        }
        self.st.g.nurbs_surf([du as u32, dv as u32], [nu as u32, nv as u32], &pts, w.as_deref(), &ku, &kv).map_err(|x| Error::new(x.code(), id, x.info()))
    }

    // ------------------------------------------------------------ edges

    /// Parameter of point q on curve c (closest point within the curve's domain).
    /// The piece between p and q of a hyperbola or parabola, as the rational quadratic it
    /// is; None for any other curve.
    fn open_conic(&mut self, id: u32, p0: V3, p1: V3) -> R<Option<u32>> {
        let mut id = id;
        while on_surfaces(self.nm(id)) || self.nm(id) == b"TRIMMED_CURVE" {
            id = self.p.rf(&self.args(id)?[1]);
        }
        let hyp = match self.nm(id) {
            b"HYPERBOLA" => true,
            b"PARABOLA" => false,
            _ => return Ok(None),
        };
        let p = self.p;
        let a = self.args(id)?;
        let f = self.ax3(p.rf(&a[1]))?;
        let ra = p.num(&a[2]) * self.lu();
        let rb = if hyp { p.num(&a[3]) * self.lu() } else { 2.0 * ra };
        // (a cosh t, b sinh t), or (f t^2, 2 f t), at a point's height off the axis
        let at = |q: V3| {
            let y = f.to_local(q)[1] / rb;
            if hyp { let r = abs(y); let t = ln(r + sqrt(1.0 + r * r)); if y < 0.0 { -t } else { t } } else { y }
        };
        let (s, t) = (at(p0), at(p1));
        let (s, t) = (min(s, t), max(s, t));
        // the middle control point: where the tangents at the ends meet
        let (m, h) = (0.5 * (s + t), 0.5 * (t - s));
        let ch = |x: f64| 0.5 * (exp(x) + exp(-x));
        let sh = |x: f64| 0.5 * (exp(x) - exp(-x));
        let w = if hyp { ch(h) } else { 1.0 };
        let pt = |x: f64| if hyp { [ra * ch(x), rb * sh(x), 0.0] } else { [ra * x * x, rb * x, 0.0] };
        let mid = if hyp { scale(pt(m), 1.0 / w) } else { [ra * s * t, rb * m, 0.0] };
        let c = [pt(s), mid, pt(t)].map(|q| f.to_world(q));
        Ok(Some(self.st.g.nurbs_curve(2, &c, Some(&[1.0, w, 1.0]), &crate::geom::bezier_knots(3))?))
    }

    pub(super) fn param(&self, c: u32, q: V3) -> f64 {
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

    pub(super) fn period(&self, c: u32) -> f64 {
        let g = &self.st.g;
        match &g.curves[c as usize] {
            Curve::Conic { .. } => TAU,
            Curve::Nurbs(h) => {
                let d = g.domain(h, 0);
                if dist(eval::curve_pt(g, c, d[0]), eval::curve_pt(g, c, d[1])) < 1e-9 { d[1] - d[0] } else { 0.0 }
            }
            _ => 0.0,
        }
    }

    fn vertex(&mut self, id: u32) -> R<S> {
        if let Some(v) = self.cached(id) {
            return Ok(S(v));
        }
        if let Some(x) = self.weld.get(id) {
            return self.vertex(x);
        }
        let a = self.args(id)?;
        let q = self.pt(self.p.rf(&a[1]))?;
        let v = self.st.vertex(q, 0.0)?;
        self.cache.insert(id, v.0);
        Ok(v)
    }

    /// Vertices at one point (within tolerance) to be read as one.
    fn weld(&mut self) -> R<()> {
        let mut at: Vec<(V3, u32)> = Vec::new();
        for e in &self.p.ents {
            if self.p.name(e) == b"VERTEX_POINT" {
                let q = self.pt(self.p.rf(&self.p.args(e)[1]))?;
                at.push((q, e.id));
            }
        }
        let tol = self.st.tol.lin;
        crate::math::sort_by(&mut at, |a, b| a.0[0] < b.0[0]);
        for i in 0..at.len() {
            let mut j = i;
            while j > 0 && at[i].0[0] - at[j - 1].0[0] <= tol {
                j -= 1;
                if dist(at[i].0, at[j].0) <= tol {
                    self.weld.insert(at[i].1, self.weld.get(at[j].1).unwrap_or(at[j].1));
                    break;
                }
            }
        }
        Ok(())
    }

    pub(super) fn raise_vtol(&mut self, v: S, d: f64) {
        crate::pcurve::raise_vtol(self.st, v, d)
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
        let same = p.flag(&a[4]);
        let (v0, v1) = if same { (vs, ve) } else { (ve, vs) };
        let (p0, p1) = (self.st.v[v0.i()].p, self.st.v[v1.i()].p);
        let c = match self.open_conic(p.rf(&a[3]), p0, p1)? {
            Some(c) => c,
            None => self.curve(p.rf(&a[3]))?,
        };
        // a spline that is a straight line is read as one (see `bspline_surface`)
        let c = match self.st.g.curves[c as usize] {
            Curve::Nurbs(h) => {
                let q: Vec<V3> = self.st.g.reals[h.cps()..][..3 * h.n[0] as usize].chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
                match crate::geom::straight_net(&q, FLAT * self.st.tol.lin) {
                    Some(d) => self.st.g.line(q[0], d)?,
                    None => c,
                }
            }
            // a line given from a point far away (some systems do, by a hundred metres) is
            // only known here to the digits its direction was written with: the edge's ends
            // say better where it runs
            Curve::Line { o, d } if dist(o, p0) > 1e3 * max(1.0, dist(p0, p1)) => match unit(sub(p1, p0), 1e-6) {
                Some(x) if abs(dot(x, d)) > 1.0 - 1e-9 => self.st.g.line(p0, if dot(x, d) > 0.0 { x } else { scale(x, -1.0) })?,
                _ => c,
            },
            _ => c,
        };
        let mut t0 = self.param(c, p0);
        // a closed spline need not start at the vertex of its edge
        let mut c = c;
        if v0 == v1 && self.period(c) > 0.0 {
            let start = eval::curve_domain(&self.st.g, c)[0];
            let off = |rd: &Self, t: f64| dist(eval::curve_pt(&rd.st.g, c, t), p0);
            if off(self, start) > max(self.st.tol.eff(self.st.v[v0.i()].tol), 2.0 * off(self, t0)) {
                c = self.st.g.restarted(c, t0)?.unwrap_or(c);
            }
        }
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
        let (d0, d1) = (dist(eval::curve_pt(g, c, t0), self.st.v[v0.i()].p), dist(eval::curve_pt(g, c, t1), self.st.v[v1.i()].p));
        self.raise_vtol(v0, d0);
        self.raise_vtol(v1, d1);
        let e = self.st.edge(c, t0, t1, v0, v1, 0.0).map_err(|x| Error::new(x.code(), id, x.info()))?;
        // the file's own pcurves (the associated geometry of a curve on surfaces)
        let gid = p.rf(&a[3]);
        if on_surfaces(self.nm(gid)) {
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
    pub(super) fn pcurve(&mut self, e: S, s: u32) -> R<u32> {
        if let Some(c) = self.file_pcurve(e, s)? {
            return Ok(c);
        }
        crate::pcurve::compute(self.st, e, s)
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
                let Some((deg, cps, kn, w)) = self.bspline_curve_data(id)? else {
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
            Surf::Plane { .. } => self.lu(),
            Surf::Nurbs(_) => 1.0,
            _ => return Ok(None),
        };
        let ent = self.fpc[slot as usize];
        let Some(&(_, cid)) = ent.iter().find(|x| x.0 == sid) else { return Ok(None) };
        let c2 = match self.curve2d(cid, unit_scale) {
            Ok(c) => c,
            Err(_) => return Ok(None),
        };
        self.fit_c2(e, s, c2)
    }

    /// A given 2D curve as the pcurve of edge e on surface s: as it is when it has the
    /// edge's own parameter, else re-parameterised (points of the 2D curve matched to the
    /// 3D curve's samples). None when it does not follow the edge.
    fn fit_c2(&mut self, e: S, s: u32, c2: u32) -> R<Option<u32>> {
        crate::pcurve::follow(self.st, e, s, c2)
    }

    // ------------------------------------------------------------ faces

    fn face(&mut self, id: u32) -> R<S> {
        self.face_d(id, 0)
    }

    /// A loop whose edges do not follow one another (listed out of order, or with wrong
    /// direction flags) put in order: a walk from vertex to vertex over all of them. An
    /// edge closed on its vertex is taken when met, and one just run is not run back
    /// while there is another way. Edges are turned round where the walk needs it; the
    /// direction most of them had stays the loop's. Left as it is when no walk takes all.
    ///
    /// Returns whether its edges contradicted one another: then they only suggest which way
    /// the loop runs.
    fn chain(&self, es: &mut Vec<S>) -> bool {
        let st = &self.st;
        // an edge run and at once run back, too short to be a seam to an apex: a spur
        let mut i = 0;
        while es.len() > 3 && i < es.len() {
            let j = (i + 1) % es.len();
            let ed = &st.e[es[i].i()];
            if es[i] == es[j].flip() && dist(st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p) < 1e-4 && ed.t[1] - ed.t[0] < 1e-3 {
                es.remove(i.max(j));
                es.remove(i.min(j));
                i = 0;
            } else {
                i += 1;
            }
        }
        // an edge left out: a gap that an edge used only once in the shell fits exactly
        if !self.lone.is_empty() {
            let mut full = Vec::with_capacity(es.len() + 1);
            for (i, &e) in es.iter().enumerate() {
                let (a, b) = (st.ends(e)[1], st.ends(es[(i + 1) % es.len()])[0]);
                full.push(e);
                if a != b {
                    for &x in &self.lone {
                        let v = st.ends(x);
                        if (v == [a, b] || v == [b, a]) && !es.iter().any(|y| y.idx() == x.idx()) {
                            full.push(x.xor(v != [a, b]));
                            break;
                        }
                    }
                }
            }
            if (0..full.len()).all(|i| st.ends(full[i])[1] == st.ends(full[(i + 1) % full.len()])[0]) {
                *es = full;
                return false;
            }
        }
        let n = es.len();
        if n < 2 || (0..n).all(|i| st.ends(es[i])[1] == st.ends(es[(i + 1) % n])[0]) {
            return false;
        }
        let mut out: Vec<S> = Vec::with_capacity(n);
        let mut left: Vec<S> = es.to_vec();
        let mut flips = 0;
        // keep the first edge as given, unless it is one closed on itself
        let k = left.iter().position(|e| { let v = st.ends(*e); v[0] != v[1] }).unwrap_or(0);
        out.push(left.remove(k));
        while !left.is_empty() {
            let prev = out[out.len() - 1];
            let at = st.ends(prev)[1];
            // (rank, slot, turned): closed edges first, as given before turned, the way
            // just come last
            let mut best = (9u8, 0usize, false);
            for (i, &e) in left.iter().enumerate() {
                let v = st.ends(e);
                for turned in [false, true] {
                    if v[turned as usize] != at {
                        continue;
                    }
                    let r = turned as u8 + if v[0] == v[1] { 0 } else { 2 } + if e.idx() == prev.idx() { 4 } else { 0 };
                    if r < best.0 {
                        best = (r, i, turned);
                    }
                }
            }
            if best.0 == 9 {
                return false;
            }
            flips += best.2 as usize;
            out.push(left.remove(best.1).xor(best.2));
        }
        if st.ends(out[n - 1])[1] != st.ends(out[0])[0] {
            return false;
        }
        if 2 * flips > n {
            out.reverse();
            for e in out.iter_mut() {
                *e = e.flip();
            }
        }
        es.copy_from_slice(&out);
        flips > 0
    }

    fn face_d(&mut self, id: u32, depth: u32) -> R<S> {
        let a = self.args(id)?;
        let p = self.p;
        let base = self.surface(p.rf(&a[2]))?;
        // each face gets its own surface record (pcurves are keyed by surface)
        let sf = self.st.g.surfs[base as usize];
        self.st.g.surfs.push(sf);
        let s = self.st.g.surfs.len() as u32 - 1;
        self.face_sid.insert(s, p.rf(&a[2]));
        self.turned = None;
        self.doubtful = false;
        let same = p.flag(&a[3]) != self.unsaid.contains(&id);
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
                let e = self.edge(p.rf(&oa[3]))?.xor(!p.flag(&oa[4]));
                self.expand(e, &mut es);
            }
            self.doubtful |= self.chain(&mut es);
            if (ori != same) != self.backwards.contains(&id) {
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
        // a seam that stops just short of the pole it should reach (its end moved): dropped,
        // and made anew by the assembly
        for l in loops.iter_mut().filter(|l| l.len() > 2) {
            let n = l.len();
            let short = (0..n).find(|&i| {
                let q = self.st.ends(l[i]).map(|v| self.st.v[v as usize].p);
                l[i] == l[(i + 1) % n].flip() && {
                    let g = &self.st.g;
                    let (u, v, _) = eval::invert(g, s, q[1], None, surf_box(g, s));
                    collapsed(g, s, [u, v]).is_none() && [false, true].iter().filter_map(|up| pole_row(g, s, v, *up)).any(|pv| dist(eval::point(g, s, u, pv), q[1]) < 1e-2 * dist(q[0], q[1]))
                }
            });
            if let Some(i) = short {
                l.rotate_left(i);
                l.drain(..2);
            }
        }
        // a seam (an edge used both ways by this face) that other faces use as well: the
        // face gets its own copy, so the shell stays manifold (dirty data)
        {
            let all: Vec<S> = loops.iter().flatten().copied().collect();
            for x in all {
                if x.rev() || !loops.iter().flatten().any(|y| *y == x.flip()) || self.euse.get(x.idx()).unwrap_or(0) <= 2 {
                    continue;
                }
                let ed = self.st.e[x.i()];
                let c = self.st.edge(ed.c, ed.t[0], ed.t[1], S::new(Kind::Vertex, ed.v[0]), S::new(Kind::Vertex, ed.v[1]), ed.tol)?;
                for l in loops.iter_mut() {
                    for y in l.iter_mut() {
                        if y.idx() == x.idx() {
                            *y = c.xor(y.rev());
                        }
                    }
                }
            }
        }
        let mark = self.st.mark();
        self.want_split.clear();
        self.split_ok = depth < 2;
        let wires = match Boundary::wires(self, s, &loops, &poles, outer) {
            Ok(w) => w,
            Err(_) if !self.want_split.is_empty() && depth < 3 => {
                // the seam needs vertices the loops lack: split those edges (for every
                // face of the shell) and assemble again
                self.st.rollback(mark)?;
                let req = core::mem::take(&mut self.want_split);
                for (e, t, tol) in req {
                    self.split_edge(e, t, tol)?;
                }
                return self.face_d(id, depth + 1);
            }
            Err(x) => {
                // a sliver face (negligible area, e.g. a zero-height band) is kept as
                // given, like OCCT does; anything else is an error
                self.st.rollback(mark)?;
                match Boundary::sliver(self, s, &loops) {
                    Some(w) => w,
                    None => return Err(if x.entity() == NONE { Error::new(x.code(), id, x.info()) } else { x }),
                }
            }
        };
        let f = self.st.face(s, &wires, 0.0)?;
        // wires crossing in (u, v) within the file's uncertainty of a vertex (dirty
        // trims): the vertex tolerance grows to cover the crossing, as shape healing does
        let uncert = self.uncert * self.tr.factor();
        if uncert > 0.0 {
            if let Ok(us) = crate::mass::uses(self.st, f) {
                for (_, v, d, _) in crate::valid::crossings_n(self.st, f, &us, 2) {
                    if v != NONE && d <= uncert {
                        self.raise_vtol(S::new(Kind::Vertex, v), d * 1.01);
                    }
                }
            }
        }
        Ok(f.xor(!same))
    }

    /// Whether face `fid` uses an edge split at or after split number `n0`.
    fn uses_split(&mut self, fid: u32, n0: usize) -> R<bool> {
        fn after(rd: &Reader, e: S, n0: usize) -> bool {
            match rd.esplit.get(e.idx()) {
                Some(k) => k as usize >= n0 || rd.pieces[k as usize].iter().any(|x| after(rd, *x, n0)),
                None => false,
            }
        }
        let p = self.p;
        let a = self.args(fid)?;
        for b in self.list(&a[1]) {
            let ba = self.args(p.rf(b))?;
            let lid = p.rf(&ba[1]);
            if self.nm(lid) != b"EDGE_LOOP" {
                continue;
            }
            for oe in self.list(&self.args(lid)?[1]) {
                let oa = self.args(p.rf(oe))?;
                let e = self.edge(p.rf(&oa[3]))?;
                if after(self, e, n0) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The edge, or the pieces it was split into (recursively), along its direction.
    fn expand(&self, e: S, out: &mut Vec<S>) {
        match self.esplit.get(e.idx()) {
            Some(k) => {
                let ps = self.pieces[k as usize].clone();
                // the stored pieces run along the edge's forward direction
                if e.rev() {
                    for x in ps.iter().rev() {
                        self.expand(x.flip(), out);
                    }
                } else {
                    for x in ps {
                        self.expand(x, out);
                    }
                }
            }
            None => out.push(e),
        }
    }

    /// Split edge e (forward) at parameter t, for every face that uses it from now on. `tol`:
    /// the tolerance the face asking for it needed on e.
    fn split_edge(&mut self, e: S, t: f64, tol: f64) -> R<()> {
        let e = e.fwd();
        if self.esplit.get(e.idx()).is_some() {
            return Ok(());
        }
        let ed = self.st.e[e.i()];
        if ed.c == NONE || !(t > ed.t[0] && t < ed.t[1]) {
            return Ok(());
        }
        let p = eval::curve_pt(&self.st.g, ed.c, t);
        // never a sliver next to an existing vertex
        let near = 10.0 * self.st.tol.eff(ed.tol.max(tol));
        if ed.v.iter().any(|&v| dist(self.st.v[v as usize].p, p) <= near) {
            return Ok(());
        }
        let vm = self.st.vertex(p, ed.tol)?;
        let a = self.st.edge(ed.c, ed.t[0], t, S::new(Kind::Vertex, ed.v[0]), vm, ed.tol)?;
        let b = self.st.edge(ed.c, t, ed.t[1], vm, S::new(Kind::Vertex, ed.v[1]), ed.tol)?;
        self.esplit.insert(e.idx(), self.pieces.len() as u32);
        self.pieces.push(alloc::vec![a, b]);
        Ok(())
    }

    /// Vertices that lie off the curves ending at them (points written with few digits, or
    /// drifted between systems) moved to where the curves meet: least squares over the
    /// curves, each holding the point to its tangent line, or to its end where a free curve
    /// ends there; a direction no curve fixes keeps the file's position. Taken only when it
    /// puts the vertex on all of its curves, ten times closer at least, without going far (curves
    /// at a shallow angle cross nowhere in particular). The tolerance then
    /// need not cover the gap, and a corner at a sphere's pole is at the pole.
    fn settle(&mut self, eids: &[u32]) -> R<()> {
        let mut at: Vec<(u32, u32, usize)> = Vec::new(); // (vertex, edge, end)
        for &id in eids {
            let e = self.edge(id)?;
            for k in 0..2 {
                at.push((self.st.e[e.i()].v[k], e.idx(), k));
            }
        }
        crate::math::sort_by(&mut at, |a, b| a < b);
        at.dedup();
        let mut i = 0;
        while i < at.len() {
            let v = at[i].0;
            let n = at[i..].iter().take_while(|x| x.0 == v).count();
            let uses = &at[i..i + n];
            i += n;
            let old = self.st.v[v as usize];
            if old.tol < 1e-5 || uses.iter().any(|u| self.st.e[u.1 as usize].pc != NONE) {
                continue;
            }
            // the point of each curve nearest p, its unit tangent, whether p is held there
            let near = |rd: &Reader, p: V3, c: u32| -> (V3, V3, bool) {
                let g = &rd.st.g;
                let t = rd.param(c, p);
                let d = eval::curve(g, c, t);
                let end = match &g.curves[c as usize] {
                    Curve::Nurbs(h) if rd.period(c) == 0.0 => {
                        let r = g.domain(h, 0);
                        min(abs(t - r[0]), abs(t - r[1])) * len(d.d1) < 3.0 * old.tol
                    }
                    _ => false,
                };
                (d.p, unit(d.d1, 1e-300).unwrap_or([0.0; 3]), end)
            };
            let off = |rd: &Reader, p: V3| uses.iter().map(|u| dist(near(rd, p, rd.st.e[u.1 as usize].c).0, p)).fold(0.0, max);
            let was = off(self, old.p);
            let mut p = old.p;
            for _ in 0..12 {
                let (mut a, mut b) = ([[0.0f64; 3]; 3], [0.0f64; 3]);
                for u in uses {
                    let (q, t, end) = near(self, p, self.st.e[u.1 as usize].c);
                    let d = sub(q, p);
                    for r in 0..3 {
                        for c in 0..3 {
                            let m = (r == c) as u8 as f64 - if end { 0.0 } else { t[r] * t[c] };
                            a[r][c] += m;
                            b[r] += m * d[c];
                        }
                        a[r][r] += 1e-9;
                    }
                }
                let co = [cross(a[1], a[2]), cross(a[2], a[0]), cross(a[0], a[1])];
                let det = dot(a[0], co[0]);
                if abs(det) < 1e-300 {
                    break;
                }
                let step = scale(add(add(scale(co[0], b[0]), scale(co[1], b[1])), scale(co[2], b[2])), 1.0 / det);
                p = add(p, step);
                if len(step) < 1e-13 {
                    break;
                }
            }
            if !(off(self, p) <= max(0.1 * was, 1e-9)) || dist(p, old.p) > 3.0 * was {
                continue;
            }
            self.st.v[v as usize].p = p;
            self.st.forget(0, 0);
            self.st.v[v as usize].tol = 0.0;
            for &(_, e, k) in uses {
                let ed = self.st.e[e as usize];
                let (t, per) = (self.param(ed.c, p), self.period(ed.c));
                let t = if per > 0.0 { t + per * round((ed.t[k] - t) / per) } else { t };
                self.st.e[e as usize].t[k] = t;
                let d = dist(eval::curve_pt(&self.st.g, ed.c, t), p);
                self.raise_vtol(S::new(Kind::Vertex, v), d);
            }
        }
        Ok(())
    }

    /// Edges that pass through a pole of a sphere they bound (a meridian circle) are split
    /// there, for every face of the shell: a pcurve cannot cross a pole (its u jumps by
    /// pi), and the face's loop needs a junction there to go round the right way.
    fn split_at_poles(&mut self, fids: &[u32]) -> R<()> {
        let p = self.p;
        for &fid in fids {
            if self.nm(fid) != b"ADVANCED_FACE" {
                continue;
            }
            let a = self.args(fid)?;
            let sid = p.rf(&a[2]);
            if self.nm(sid) != b"SPHERICAL_SURFACE" {
                continue;
            }
            let s = self.surface(sid)?;
            let Surf::Sphere { f, r } = self.st.g.surfs[s as usize] else { continue };
            let poles = [madd(f.o, f.z, r), madd(f.o, f.z, -r)];
            // the face's edges and their vertices
            let mut edges = Vec::new();
            for b in self.list(&a[1]) {
                let ba = self.args(p.rf(b))?;
                let lid = p.rf(&ba[1]);
                if self.nm(lid) != b"EDGE_LOOP" {
                    continue;
                }
                for oe in self.list(&self.args(lid)?[1]) {
                    let oa = self.args(p.rf(oe))?;
                    edges.push(self.edge(p.rf(&oa[3]))?.fwd());
                }
            }
            for &e in &edges {
                if self.esplit.get(e.idx()).is_some() {
                    continue;
                }
                let ed = self.st.e[e.i()];
                if ed.c == NONE {
                    continue;
                }
                let tol = 10.0 * self.st.tol.eff(ed.tol).max(1e-9 * (1.0 + r));
                let g = &self.st.g;
                let (q0, q1) = (eval::curve_pt(g, ed.c, ed.t[0]), eval::curve_pt(g, ed.c, ed.t[1]));
                let mut cuts: Vec<(f64, V3)> = Vec::new();
                for pp in poles {
                    let (t, d) = eval::project_curve(g, ed.c, ed.t[0], ed.t[1], pp);
                    if d <= tol && dist(q0, pp) > tol && dist(q1, pp) > tol {
                        cuts.push((t, pp));
                    }
                }
                if cuts.is_empty() {
                    continue;
                }
                crate::math::sort_by(&mut cuts, |x, y| x.0 < y.0);
                let mut ps = Vec::new();
                let (mut ta, mut va) = (ed.t[0], S::new(Kind::Vertex, ed.v[0]));
                for (t, pp) in cuts {
                    // a vertex of the face already at the pole, else a new one
                    let found = edges.iter().flat_map(|x| self.st.e[x.i()].v).find(|v| dist(self.st.v[*v as usize].p, pp) <= tol);
                    let vm = match found {
                        Some(v) => S::new(Kind::Vertex, v),
                        None => self.st.vertex(pp, ed.tol)?,
                    };
                    ps.push(self.st.edge(ed.c, ta, t, va, vm, ed.tol)?);
                    ta = t;
                    va = vm;
                }
                ps.push(self.st.edge(ed.c, ta, ed.t[1], va, S::new(Kind::Vertex, ed.v[1]), ed.tol)?);
                self.esplit.insert(e.idx(), self.pieces.len() as u32);
                self.pieces.push(ps);
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------ shells, solids

    /// A solid's boundary as closed pieces oriented by how deeply each is nested: the
    /// outermost encloses material (positive volume), a cavity in it is empty (negative),
    /// a body inside that cavity is material again, and so on. Each connected piece of the
    /// given shells (faces joined through edges) becomes a shell of its own. The flags
    /// cannot be trusted for this: some writers give a void shell already facing its
    /// cavity and still mark its use reversed, and put balls lying in a cavity into the
    /// cavity's own shell (the suspension's ball-joint housings). A single good piece is left
    /// as it is.
    pub(crate) fn nested(&mut self, shells: &[S]) -> R<Vec<S>> {
        // connected pieces: faces sharing an edge (union-find over face indices)
        let mut faces: Vec<S> = Vec::new();
        for sh in shells {
            faces.extend_from_slice(self.st.kids(*sh));
        }
        let n = faces.len();
        let mut up: Vec<usize> = (0..n).collect();
        let mut by_edge = IdMap::new(4 * n + 16);
        for (i, f) in faces.iter().enumerate() {
            for e in self.st.explore(*f, Kind::Edge) {
                match by_edge.get(e.idx()) {
                    Some(j) => {
                        let (a, b) = (root(&mut up, i), root(&mut up, j as usize));
                        up[a] = b;
                    }
                    None => {
                        by_edge.insert(e.idx(), i as u32);
                    }
                }
            }
        }
        let mut groups: Vec<(usize, Vec<S>)> = Vec::new();
        for (i, f) in faces.iter().enumerate() {
            let r = root(&mut up, i);
            match groups.iter_mut().find(|g| g.0 == r) {
                Some(g) => g.1.push(*f),
                None => groups.push((r, alloc::vec![*f])),
            }
        }
        if groups.len() == 1 && shells.len() == 1 && crate::mass::volume_sign(self.st, shells[0], false).map_or(true, |v| v >= 0.0) {
            return Ok(shells.to_vec());
        }
        let mut pieces: Vec<S> = Vec::new();
        for g in &groups {
            pieces.push(self.st.shell(&g.1)?);
        }
        // depth: how many other pieces hold this one (ray parity, whatever their
        // orientation). A piece may touch another (a cavity's wall on the body's face, its
        // vertices on the body's edges, a cap flush with a face round an opening): its
        // points are taken inside its faces, and those off the other piece vote.
        let tol = self.st.tol.lin.max(1e-9);
        let mut out = Vec::with_capacity(pieces.len());
        let boxes: Vec<[f64; 6]> = pieces.iter().map(|p| rough_box(self.st, *p)).collect();
        // (only a piece whose box lies in another's can be inside it: probes are made for
        // those, and each container's faces prepared once for all tried against it)
        let mut depth = alloc::vec![0usize; pieces.len()];
        let mut qs: Vec<Option<Vec<V3>>> = alloc::vec![None; pieces.len()];
        for j in 0..pieces.len() {
            let mut cand: Vec<usize> = Vec::new();
            for k in 0..pieces.len() {
                if k != j && boxed(&boxes[k], &boxes[j], tol) {
                    cand.push(k);
                }
            }
            if cand.is_empty() {
                continue;
            }
            let mut pts = Vec::new();
            for &k in &cand {
                if qs[k].is_none() {
                    qs[k] = Some(probes(self.st, pieces[k])?);
                }
                pts.extend_from_slice(qs[k].as_deref().unwrap());
            }
            let cl = crate::boolean::classify_all(self.st, pieces[j], &pts, tol)?;
            let mut at = 0;
            for &k in &cand {
                let n = qs[k].as_ref().unwrap().len();
                let (a, b) = cl[at..at + n].iter().fold((0, 0), |(a, b), c| (a + (*c == 1) as usize, b + (*c == 0) as usize));
                at += n;
                depth[k] += (a > b) as usize;
            }
        }
        for (k, &pc) in pieces.iter().enumerate() {
            let depth = depth[k];
            let vol = crate::mass::volume_sign(self.st, pc, false).unwrap_or(0.0);
            let want = if depth % 2 == 0 { 1.0 } else { -1.0 };
            out.push(if vol * want < 0.0 {
                let fs: Vec<S> = self.st.kids(pc).iter().map(|f| f.flip()).collect();
                self.st.shell(&fs)?
            } else {
                pc
            });
        }
        // (the outermost first)
        Ok(out)
    }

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
            let mut fids: Vec<u32> = self.list(&a[1]).iter().map(|f| p.rf(f)).collect();
            let mut eids = Vec::new();
            for &fid in &fids {
                if self.nm(fid) == b"ADVANCED_FACE" {
                    for b in self.list(&self.args(fid)?[1]) {
                        let l = p.rf(&self.args(p.rf(b))?[1]);
                        if self.nm(l) == b"EDGE_LOOP" {
                            for oe in self.list(&self.args(l)?[1]) {
                                eids.push(p.rf(&self.args(p.rf(oe))?[3]));
                            }
                        }
                    }
                }
            }
            self.settle(&eids)?;
            self.split_at_poles(&fids)?;
            // oriented uses per edge (a seam that other faces also use gets a copy)
            self.euse = IdMap::new(64);
            for &id in &eids {
                let e = self.edge(id)?;
                let n = self.euse.get(e.idx()).unwrap_or(0);
                self.euse.set(e.idx(), n + 1);
            }
            self.lone.clear();
            for &id in &eids {
                let e = self.edge(id)?.fwd();
                if self.euse.get(e.idx()) == Some(1) {
                    self.lone.push(e);
                }
            }
            let mut fs = Vec::new();
            let mut built = Vec::new();
            let mut says = Vec::new();
            let mut doubtful = Vec::new();
            let mut faulty = Vec::new();
            for &fid in &fids {
                let before = self.pieces.len();
                let x = match self.face(fid) {
                    Err(_) if self.leave_out && faulty.len() + 1 < fids.len() => {
                        faulty.push(fid);
                        continue;
                    }
                    x => x?,
                };
                built.push(before);
                // (what had no direction of its own tells nothing of the file's flags)
                says.push(if self.doubtful { self.turned.map(|_| false) } else { self.turned });
                doubtful.push(self.doubtful);
                // faces are cached only for styled-item lookups (colours)
                self.cache.insert(fid, x.0);
                fs.push(x);
            }
            fids.retain(|f| !faulty.contains(f));
            self.left_out += faulty.len() as u32;
            // faces built before an edge of theirs was split (for a later face's seam)
            // are built again with the pieces, so the shell shares them
            for _ in 0..3 {
                let n = self.pieces.len();
                let mut again = false;
                for (i, &fid) in fids.iter().enumerate() {
                    if built[i] < n && self.uses_split(fid, built[i])? {
                        built[i] = self.pieces.len();
                        let x = self.face(fid)?;
                        self.cache.insert(fid, x.0);
                        fs[i] = x;
                        again = true;
                    }
                }
                if !again {
                    break;
                }
            }
            // where neither its edges nor the surface say for sure which way a face's loop runs,
            // the faces across its edges do: they run the other way
            for i in (0..fids.len()).filter(|&i| doubtful[i] && says[i].is_none()).collect::<Vec<_>>() {
                if self.runs_with_neighbours(&fs, i) {
                    self.backwards.push(fids[i]);
                    let x = self.face(fids[i])?;
                    self.cache.insert(fids[i], x.0);
                    fs[i] = x;
                }
            }
            // the faces whose loops tell their own sense say how far the file's flags hold;
            // where they do not, a sphere's or torus's face takes the opposite of its flag
            // when all the others had to, else the reading that makes it the smaller
            let told = says.iter().filter(|x| x.is_some()).count();
            let wrong = says.iter().filter(|x| **x == Some(true)).count();
            if wrong > 0 {
                for i in 0..fids.len() {
                    if says[i].is_some() {
                        continue;
                    }
                    let mark = self.st.mark();
                    let size = |st: &Store, f: S| crate::mass::props(st, f).map_or(f64::INFINITY, |m| abs(m.area));
                    self.unsaid.push(fids[i]);
                    match self.face(fids[i]) {
                        Ok(x) if wrong == told || size(self.st, x) < size(self.st, fs[i]) => {
                            self.cache.insert(fids[i], x.0);
                            fs[i] = x;
                        }
                        _ => {
                            self.unsaid.pop();
                            self.st.rollback(mark)?;
                        }
                    }
                }
            }
            for sure in [false, true] {
                // (`right_ways` has seen to those whose geometry tells)
                for (i, f) in self.inside_out(&fs, sure.then_some(&says[..]))? {
                    self.cache.insert(fids[i], f.0);
                    fs[i] = f;
                }
            }
            self.part(&mut fs)?;
            self.agree(&mut fs);
            self.st.shell(&fs)?
        };
        self.cache.insert(id, r.0);
        Ok(r)
    }

    /// Whether a face uses most of its edges the same way as the other faces on them.
    fn runs_with_neighbours(&self, fs: &[S], i: usize) -> bool {
        let uses = |f: S| {
            let mut out = Vec::new();
            self.st.each_use(f, &mut |e| if self.st.e[e.i()].c != NONE { out.push(e.xor(f.rev())) });
            out
        };
        let own = uses(fs[i]);
        let (mut with, mut against) = (0, 0);
        for u in (0..fs.len()).filter(|&j| j != i).flat_map(|j| uses(fs[j])) {
            with += own.contains(&u) as usize;
            against += own.contains(&u.flip()) as usize;
        }
        with > against
    }

    /// Faces of several pieces apart (outlines beside one another, not one within another)
    /// made a face for each piece.
    fn part(&mut self, fs: &mut Vec<S>) -> R<()> {
        for i in 0..fs.len() {
            let f = fs[i];
            let wires = self.st.kids(f.fwd()).to_vec();
            if wires.len() < 2 {
                continue;
            }
            let info = crate::boolean::finfo(self.st, f.fwd(), 0, self.st.tol.lin)?;
            let groups = crate::boolean::nested(&info.loops, 0.0);
            if groups.len() < 2 || info.loops.len() != wires.len() || groups.iter().map(|g| g.len()).sum::<usize>() != wires.len() {
                continue;
            }
            for (k, g) in groups.iter().enumerate() {
                let own: Vec<S> = g.iter().map(|&w| wires[w]).collect();
                let piece = self.st.face(info.s, &own, 0.0)?.xor(f.rev());
                if k == 0 { fs[i] = piece } else { fs.push(piece) }
            }
        }
        Ok(())
    }

    /// The faces of a shell made to agree: where an edge is used by more than two faces, a
    /// face with the same surface and the same edges run the same way as an earlier one is
    /// left out; where two faces use an edge the same way, the senses are worked out from
    /// neighbour to neighbour. Which side is out is settled with the solid (`nested`).
    fn agree(&mut self, fs: &mut Vec<S>) {
        let key = |st: &Store, f: S| -> Vec<u64> {
            let mut k = Vec::new();
            for &w in st.kids(f.fwd()) {
                for &e in st.kids(w) {
                    if st.e[e.i()].c != NONE {
                        k.push(((e.idx() as u64) << 1) | (e.rev() ^ w.rev()) as u64);
                    }
                }
            }
            crate::math::sort_u64(&mut k);
            // (without a seam, which each copy of a face has of its own)
            let seam = |x: u64| k.binary_search(&(x ^ 1)).is_ok();
            k.iter().copied().filter(|x| !seam(*x)).collect()
        };
        let mut keys: Vec<Vec<u64>> = fs.iter().map(|f| key(self.st, *f)).collect();
        let mut uses = Vec::new();
        for (k, f) in keys.iter().zip(fs.iter()) {
            for x in k {
                uses.push(x ^ f.rev() as u64);
            }
        }
        crate::math::sort_u64(&mut uses);
        if uses.windows(2).all(|w| w[0] != w[1]) {
            return; // no edge used twice the same way
        }
        if uses.windows(3).any(|w| w[0] >> 1 == w[2] >> 1) {
            let mut i = 1;
            while i < fs.len() {
                let same = |j: usize| {
                    let (a, b) = (self.st.f[fs[i].i()].s, self.st.f[fs[j].i()].s);
                    !keys[i].is_empty() && keys[i] == keys[j] && self.st.g.surfs[a as usize] == self.st.g.surfs[b as usize]
                };
                if (0..i).any(same) {
                    fs.remove(i);
                    keys.remove(i);
                } else {
                    i += 1;
                }
            }
        }
        // (the way most faces had is kept)
        let old = fs.clone();
        crate::build::orient_faces(self.st, fs);
        if 2 * old.iter().zip(fs.iter()).filter(|x| x.0 != x.1).count() > fs.len() {
            for f in fs.iter_mut() {
                *f = f.flip();
            }
        }
    }

    /// Faces of a shell whose loops run against their surface, with the loops reversed.
    /// A face is inside out when its loops enclose negative (u, v) area; that alone does
    /// not say which way is wrong (on a torus the complementary band is a face too), so
    /// the neighbours decide: every edge it shares with a face that is not inside out
    /// runs the same way in both, where a closed shell needs opposite uses. Such data
    /// comes from writers that keep left-handed surface frames (OCCT's tori): the STEP
    /// placement is right-handed, which mirrors the (u, v) domain but not the loops.
    /// With `sure` (what each face's geometry told), the neighbours are not asked about the
    /// faces that told nothing: whatever they say, loops enclosing negative area bound no
    /// face (their senses may be wrong too; `agree` settles those).
    fn inside_out(&mut self, fs: &[S], sure: Option<&[Option<bool>]>) -> R<Vec<(usize, S)>> {
        let mut neg = Vec::with_capacity(fs.len());
        for &f in fs {
            let s = self.st.f[f.i()].s;
            // (a ring's two loops can differ by less than a coarse look at them errs)
            let area = |n: usize| self.st.kids(f.fwd()).iter().map(|&w| wire_area(self.st, s, w, n)).sum::<f64>();
            neg.push(area(8) < 0.0 && area(256) < 0.0);
        }
        if !neg.iter().any(|n| *n) {
            return Ok(Vec::new());
        }
        // uses of edges by faces not inside out: (edge << 32) | (face << 1) | direction in
        // the shell, for the kernel's one sort
        let mut by_edge: Vec<u64> = Vec::new();
        let uses = |st: &Store, f: S| -> Vec<(u32, bool)> {
            let mut out = Vec::new();
            for &w in st.kids(f.fwd()) {
                for &e in st.kids(w) {
                    out.push((e.idx(), e.rev() ^ w.rev() ^ f.rev()));
                }
            }
            out
        };
        for (j, &f) in fs.iter().enumerate() {
            if !neg[j] {
                for (e, d) in uses(self.st, f) {
                    by_edge.push(((e as u64) << 32) | ((j as u64) << 1) | d as u64);
                }
            }
        }
        crate::math::sort_u64(&mut by_edge);
        let mut out = Vec::new();
        for (i, &f) in fs.iter().enumerate() {
            if !neg[i] {
                continue;
            }
            let us = uses(self.st, f);
            let ws: Vec<S> = self.st.kids(f.fwd()).to_vec();
            // per loop: uses that run as a neighbour's, and against it
            let mut votes = alloc::vec![(0, 0); ws.len()];
            let mut n = 0;
            for (w, v) in ws.iter().zip(votes.iter_mut()) {
                for &(e, d) in &us[n..n + self.st.kids(*w).len()] {
                    if us.iter().filter(|x| x.0 == e).count() > 1 {
                        continue; // a seam of this face
                    }
                    let k = crate::math::lower_bound(&by_edge, (e as u64) << 32);
                    for x in by_edge[k..].iter().take_while(|x| (*x >> 32) as u32 == e) {
                        if (x & 1 != 0) == d { v.0 += 1 } else { v.1 += 1 }
                    }
                }
                n += self.st.kids(*w).len();
            }
            if sure.map_or(votes.iter().all(|v| v.0 == 0 || v.1 > 0), |t| t[i].is_some()) {
                continue;
            }
            // reverse every loop (only the wrong ones, where the neighbours say that others
            // are right: a face's outline can be mirrored and its holes not); a seam's two
            // pcurves trade uses
            let some = sure.is_none() && votes.iter().any(|v| v.1 > 0);
            let s = self.st.f[f.i()].s;
            let mut us = us;
            let mut out_ws = Vec::new();
            n = 0;
            for (&w, v) in ws.iter().zip(&votes) {
                let l = self.st.kids(w).len();
                if some && (v.0 == 0 || v.1 > 0) {
                    out_ws.push(w);
                    us.drain(n..n + l);
                    continue;
                }
                n += l;
                let es: Vec<S> = self.st.kids(w).iter().rev().map(|e| e.flip()).collect();
                out_ws.push(self.st.wire(&es)?);
            }
            let mut ws = out_ws;
            let mut done = Vec::new();
            for &(e, _) in &us {
                if done.contains(&e) || us.iter().filter(|x| x.0 == e).count() < 2 {
                    continue;
                }
                done.push(e);
                let mut k = self.st.e[e as usize].pc;
                while k != NONE {
                    let pc = &mut self.st.pc[k as usize];
                    if pc.s == s && pc.c[1] != NONE {
                        pc.c.swap(0, 1);
                    }
                    k = pc.next;
                }
            }
            // (the outline first)
            if let Some(k) = ws.iter().position(|w| wire_area(self.st, s, *w, 64) > 0.0) {
                ws.swap(0, k);
            }
            let g = self.st.face(s, &ws, self.st.f[f.i()].tol)?;
            self.st.f[g.i()].tag = self.st.f[f.i()].tag;
            out.push((i, g.xor(f.rev())));
        }
        Ok(out)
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
                let shs = self.nested(&[sh])?;
                self.st.solid(&shs)?
            }
            b"BREP_WITH_VOIDS" => {
                // (orientation from the geometry, not the flags: see `nested`)
                let mut shs = alloc::vec![self.shell(p.rf(&a[1]))?];
                for v in self.list(&a[2]) {
                    let x = self.shell(p.rf(v))?;
                    shs.push(x);
                }
                let shs = self.nested(&shs)?;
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

    // ------------------------------------------------------------ names and colours

    /// Surface colour (COLOUR_RGB or a pre-defined colour) and transparency reachable from a
    /// style entity, not looking into curve styles. The first colour found counts.
    fn colour(&self, id: u32) -> Option<[f32; 4]> {
        let (mut rgb, mut alpha) = (None, 1.0);
        self.style(id, 0, &mut rgb, &mut alpha);
        rgb.map(|c| [c[0], c[1], c[2], alpha])
    }
    fn style(&self, id: u32, depth: u32, rgb: &mut Option<[f32; 3]>, alpha: &mut f32) {
        let p = self.p;
        let Some(e) = p.get(id) else { return };
        let n = p.name(e);
        let a = p.args(e);
        if depth > 12 || n == b"CURVE_STYLE" {
            return;
        }
        if n == b"SURFACE_STYLE_TRANSPARENT" && !a.is_empty() {
            *alpha = (1.0 - p.num(&a[0]) as f32).clamp(0.0, 1.0);
            return;
        }
        if n == b"COLOUR_RGB" && a.len() >= 4 {
            *rgb = rgb.or(Some([p.num(&a[1]) as f32, p.num(&a[2]) as f32, p.num(&a[3]) as f32]));
            return;
        }
        if n == b"DRAUGHTING_PRE_DEFINED_COLOUR" {
            const T: [(&[u8], [f32; 3]); 8] = [(b"red", [1.0, 0.0, 0.0]), (b"green", [0.0, 1.0, 0.0]), (b"blue", [0.0, 0.0, 1.0]), (b"yellow", [1.0, 1.0, 0.0]), (b"magenta", [1.0, 0.0, 1.0]), (b"cyan", [0.0, 1.0, 1.0]), (b"black", [0.0; 3]), (b"white", [1.0; 3])];
            let nm = a.first().map(|v| p.text(v)).unwrap_or(b"");
            *rgb = rgb.or(T.iter().find(|t| t.0 == nm).map(|t| t.1));
            return;
        }
        fn refs(p: &P21, v: &V, out: &mut Vec<u32>) {
            match v {
                V::Ref(r) => out.push(*r),
                V::List(..) | V::Typed(..) => p.list(v).iter().for_each(|x| refs(p, x, out)),
                _ => {}
            }
        }
        let mut rs = Vec::new();
        a.iter().for_each(|v| refs(p, v, &mut rs));
        rs.into_iter().for_each(|r| self.style(r, depth + 1, rgb, alpha));
    }

    /// Give colours to the shapes created so far for styled items.
    fn paint(&mut self) -> R<()> {
        for k in 0..self.styles.len() {
            let (id, c, done) = self.styles[k];
            if done {
                continue;
            }
            if let Some(v) = self.cached(id) {
                self.st.set_color(S(v), c)?;
                self.styles[k].2 = true;
            }
        }
        Ok(())
    }

    // ------------------------------------------------------------ assemblies

    /// The rigid transform taking placement a onto placement b, each an item of the
    /// representation given with it.
    fn frame_tr(&mut self, a: (u32, u32), b: (u32, u32)) -> R<Tr> {
        Ok(frames_tr(&self.frame_in(a)?, &self.frame_in(b)?))
    }

    /// A placement as it stands in its representation: in that one's units, wherever the
    /// parts being read go.
    fn frame_in(&mut self, (item, rep): (u32, u32)) -> R<Frame> {
        let context = self.p.rf(&self.args(rep)?[2]);
        self.set_units(context);
        let there = core::mem::replace(&mut self.tr, Tr::ID);
        let f = self.ax3(item);
        self.tr = there;
        f
    }

    /// Whole-file import: a single shape (solid/shell) or a compound of placed parts.
    pub fn run(&mut self) -> R<S> {
        self.ang = self.unnamed_angle();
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
                // PRODUCT_DEFINITION -> formation -> PRODUCT (name, else id)
                let nm = self.args(pd).ok().and_then(|a| a.get(2).map(|v| p.rf(v))).and_then(|f| self.args(f).ok()).and_then(|a| a.get(2).map(|v| p.rf(v))).and_then(|pr| self.args(pr).ok()).map(|a| {
                    let n = a.get(1).map(|v| p.text(v)).unwrap_or(b"");
                    if n.is_empty() { a.first().map(|v| p.text(v)).unwrap_or(b"") } else { n }
                });
                if let Some(nm) = nm {
                    if !nm.is_empty() {
                        self.rep_name.push((*r, nm));
                    }
                }
            }
        }
        for e in &p.ents {
            let n = p.name(e);
            if n == b"STYLED_ITEM" || n == b"OVER_RIDING_STYLED_ITEM" {
                let a = p.args(e);
                if a.len() >= 3 {
                    if let Some(c) = p.list(&a[1]).iter().find_map(|v| self.colour(p.rf(v))) {
                        self.styles.push((p.rf(&a[2]), c, false));
                    }
                }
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
            self.paint()?;
            return self.finish(out);
        }
        // groups of representations sharing a frame (union-find over SRRs)
        let mut grp: Vec<usize> = (0..reps.len()).collect();
        let idx = |id: u32| reps.iter().position(|r| *r == id);
        for (a, b) in &same {
            if let (Some(x), Some(y)) = (idx(*a), idx(*b)) {
                let (rx, ry) = (root(&mut grp, x), root(&mut grp, y));
                grp[rx] = ry;
            }
        }
        let gid = |g: &mut Vec<usize>, id: u32| idx(id).map(|i| root(g, i));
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
            let (own, other) = if child_items.contains(&i2) && !child_items.contains(&i1) { (i2, i1) } else { (i1, i2) };
            let tr = self.frame_tr((own, child), (other, parent))?;
            placed.push((parent, child, tr));
        }
        // children per group
        let mut kids: Vec<(usize, usize, Tr)> = Vec::new();
        let mut is_child = alloc::vec![false; reps.len()];
        for (pa, ch, tr) in &placed {
            if let (Some(a), Some(b)) = (gid(&mut grp, *pa), gid(&mut grp, *ch)) {
                if a != b {
                    kids.push((a, b, *tr));
                    is_child[b] = true;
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
        let mut root_grp: Vec<usize> = Vec::new();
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
        for i in 0..reps.len() {
            let is_root = if root_grp.is_empty() { !is_child[i] } else { root_grp.contains(&i) };
            if root(&mut grp, i) == i && is_root {
                if let Some(n) = self.place(&reps, &mut grp, &kids, i, Tr::ID, 0)? {
                    out.push(n);
                }
            }
        }
        self.finish(out)
    }

    /// Item iid placed by tr. The first placement reads it in place; a later one copies
    /// the first. A mirroring placement reads it as given and copies it mirrored (a
    /// reflection turns surfaces inside out, which the copy deals with).
    fn item_at(&mut self, iid: u32, tr: &Tr) -> R<Option<S>> {
        if let Some(&(_, s, t0)) = self.placed.iter().find(|x| x.0 == iid) {
            return Ok(Some(if t0 == *tr { s } else { xform::shape(self.st, s, &compose(tr, &inverse(&t0)))? }));
        }
        let direct = !tr.improper();
        let rt = if direct { *tr } else { Tr::ID };
        if rt != self.tr {
            // entities read so far are in another placement: none is reused in this one
            self.tr = rt;
            self.cache = IdMap::new(64);
        }
        let Some(s) = self.item(iid)? else { return Ok(None) };
        self.paint()?;
        let s = if direct { s } else { xform::shape(self.st, s, tr)? };
        self.placed.push((iid, s, *tr));
        Ok(Some(s))
    }

    /// The shapes of representation group g placed by tr: its own items and its child
    /// products, as one node (a compound unless it is a single item), named after its
    /// product.
    fn place(&mut self, reps: &[u32], grp: &mut Vec<usize>, kids: &[(usize, usize, Tr)], g: usize, tr: Tr, depth: u32) -> R<Option<S>> {
        if depth > 32 {
            return fail(Code::Limit, NONE, depth as f64);
        }
        let p = self.p;
        let mut items = Vec::new();
        let mut nested = false;
        let mut name: Option<&'a [u8]> = None;
        for (i, rid) in reps.iter().enumerate() {
            if root(grp, i) != g {
                continue;
            }
            if name.is_none() {
                name = self.rep_name.iter().find(|x| x.0 == *rid).map(|x| x.1);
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
                    let t = self.frame_tr((p.rf(&rm[0]), sub), (p.rf(&ma[2]), *rid))?;
                    if let Some(j) = reps.iter().position(|r| *r == sub) {
                        let gj = root(grp, j);
                        if let Some(n) = self.place(reps, grp, kids, gj, compose(&tr, &t), depth + 1)? {
                            items.push(n);
                            nested = true;
                        }
                        self.set_units(p.rf(&a[2]));
                    }
                    continue;
                }
                if let Some(s) = self.item_at(iid, &tr)? {
                    items.push(s);
                }
            }
        }
        for (pa, ch, t) in kids.iter().copied().collect::<Vec<_>>() {
            if pa == g {
                if let Some(n) = self.place(reps, grp, kids, ch, compose(&tr, &t), depth + 1)? {
                    items.push(n);
                    nested = true;
                }
            }
        }
        let node = match items.len() {
            0 => return Ok(None),
            1 if !nested => items[0],
            _ => self.st.compound(&items)?,
        };
        if let Some(n) = name {
            self.st.set_name(node, &decode(n))?;
        }
        Ok(Some(node))
    }

    fn finish(&mut self, out: Vec<S>) -> R<S> {
        match out.len() {
            0 => self.st.compound(&[]),
            1 => Ok(out[0]),
            _ => self.st.compound(&out),
        }
    }
}

/// STEP string contents: '' -> ' and \\X\\hh -> byte hh.
fn decode(s: &[u8]) -> Vec<u8> {
    let mut o = Vec::with_capacity(s.len());
    let mut i = 0;
    let h = |c: u8| (c as char).to_digit(16).unwrap_or(0) as u8;
    while i < s.len() {
        if s[i] == b'\'' && s.get(i + 1) == Some(&b'\'') {
            o.push(b'\'');
            i += 2;
        } else if s[i..].starts_with(b"\\X\\") && i + 5 <= s.len() {
            o.push(h(s[i + 3]) * 16 + h(s[i + 4]));
            i += 5;
        } else {
            o.push(s[i]);
            i += 1;
        }
    }
    o
}

/// Parameter range box of a surface for global searches.
pub fn surf_box(g: &crate::geom::Geo, s: u32) -> [f64; 4] {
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

/// Parameters where curve c meets the axis (o, a): its ends, and any point between
/// where it touches the axis (an arc revolved into a sphere-like cap).
pub(super) fn on_axis(g: &crate::geom::Geo, c: u32, o: V3, a: V3) -> Vec<f64> {
    let mut out = curve_ends(g, c);
    let d = |t: f64| { let w = sub(eval::curve_pt(g, c, t), o); len(sub(w, scale(a, dot(w, a)))) };
    let r = match &g.curves[c as usize] {
        Curve::Line { .. } => [-1e3, 1e3],
        _ => [out[0], out[1]],
    };
    let n = 64;
    let h = (r[1] - r[0]) / n as f64;
    for i in 1..n {
        let t = r[0] + h * i as f64;
        if d(t) <= d(t - h) && d(t) <= d(t + h) {
            // golden-section on the bracket
            let (mut lo, mut hi) = (t - h, t + h);
            for _ in 0..80 {
                let (m1, m2) = (lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo));
                if d(m1) < d(m2) { hi = m2 } else { lo = m1 }
            }
            out.push(0.5 * (lo + hi));
        }
    }
    out
}

/// Box a within box b (to tol).
pub(crate) fn boxed(a: &[f64; 6], b: &[f64; 6], tol: f64) -> bool {
    // (rough boxes: a margin of a hundredth of the container's size)
    let m = tol + 0.01 * (0..3).map(|k| b[k + 3] - b[k]).fold(0.0, f64::max);
    (0..3).all(|k| a[k] >= b[k] - m && a[k + 3] <= b[k + 3] + m)
}

/// A shape's box from its vertices and points along its edges (faces may bulge past
/// it: enough to tell that one piece cannot lie in another).
pub(crate) fn rough_box(st: &Store, s: S) -> [f64; 6] {
    let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
    let mut add = |p: V3| {
        for k in 0..3 {
            b[k] = b[k].min(p[k]);
            b[k + 3] = b[k + 3].max(p[k]);
        }
    };
    for e in st.explore(s, Kind::Edge) {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        for i in 0..8 + 1 {
            add(eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0));
        }
    }
    b
}

/// Points of a shell to test it against another one: inside its faces first (they are
/// off the other shell even where the two touch along edges or vertices), then its
/// vertices.
pub(crate) fn probes(st: &Store, pc: S) -> R<Vec<V3>> {
    let mut qs: Vec<V3> = Vec::new();
    for f in st.explore(pc, Kind::Face) {
        let sf = st.f[f.i()].s;
        let loops = crate::mass::uv_loops(st, f, 1)?;
        if loops.iter().all(|l| l.is_empty()) {
            // (a closed surface without boundary, a whole sphere)
            qs.push(eval::point(&st.g, sf, 0.3, 0.3));
            continue;
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [-f64::INFINITY; 2]);
        for q in loops.iter().flatten() {
            for d in 0..2 {
                lo[d] = lo[d].min(q[d]);
                hi[d] = hi[d].max(q[d]);
            }
        }
        'grid: for i in 0..7 {
            for j in 0..7 {
                let p = [lo[0] + (hi[0] - lo[0]) * (i as f64 + 0.5) / 7.0, lo[1] + (hi[1] - lo[1]) * (j as f64 + 0.5) / 7.0];
                if crate::mass::winding_uv(&loops, p) != 0 {
                    qs.push(eval::point(&st.g, sf, p[0], p[1]));
                    break 'grid;
                }
            }
        }
    }
    qs.extend(st.explore(pc, Kind::Vertex).iter().map(|v| st.v[v.i()].p));
    Ok(qs)
}

/// The entities that give a curve in 3D along with the surfaces it lies on: the curve first,
/// its 2D curves after it.
fn on_surfaces(name: &[u8]) -> bool {
    matches!(name, b"SURFACE_CURVE" | b"SEAM_CURVE" | b"INTERSECTION_CURVE" | b"BOUNDED_SURFACE_CURVE")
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
/// The inverse of a similarity.
fn inverse(a: &Tr) -> Tr {
    let k2 = dot(a.m[0], a.m[0]);
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            m[i][j] = a.m[j][i] / k2;
        }
    }
    let r = Tr { m, t: [0.0; 3] };
    Tr { m, t: scale(r.dir(a.t), -1.0) }
}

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
    import_counted(st, src).map(|x| x.0)
}

/// `import`, and how many faces of the file are missing from the result: ones whose data
/// bound nothing (the shells they were in are open there, which `check` says).
pub fn import_counted(st: &mut Store, src: &[u8]) -> R<(S, u32)> {
    let p = P21::parse(src)?;
    let mark = st.mark();
    let mut s = Reader::new(&p, st).run();
    if matches!(&s, Err(e) if matches!(e.code(), Code::Topology | Code::NotClosed)) {
        // loops that do not close: where a hole just touches an edge some systems write two
        // vertices at the one point. Read again with those as one.
        st.rollback(mark)?;
        let mut r = Reader::new(&p, st);
        r.weld()?;
        if let Ok(x) = r.run() {
            s = Ok(x);
        } else {
            st.rollback(mark)?;
        }
    }
    let mut left_out = 0;
    if s.is_err() {
        // one faulty face is no reason to refuse all the others
        st.rollback(mark)?;
        let mut r = Reader::new(&p, st);
        r.leave_out = true;
        if let Ok(x) = r.run() {
            left_out = r.left_out;
            s = Ok(x);
        } else {
            st.rollback(mark)?;
        }
    }
    let s = s?;
    let s = crate::heal::joined(st, s)?;
    crate::pcurve::settle_tol(st, s);
    Ok((s, left_out))
}
