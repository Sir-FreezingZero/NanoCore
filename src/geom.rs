//! Geometry data model: one rational B-spline representation plus exact analytic fast
//! paths. Curves and surfaces are immutable once added; they are referenced by u32
//! index from topology. Variable-length NURBS data lives in one packed f64 pool.
//!
//! Parameterisations follow OCCT so values compare directly:
//!   Plane     P(u,v) = o + u x + v y
//!   Cylinder  P(u,v) = o + r (cos u x + sin u y) + v z
//!   Cone      P(u,v) = o + (r + v sin a)(cos u x + sin u y) + v cos a z
//!   Sphere    P(u,v) = o + r cos v (cos u x + sin u y) + r sin v z,  v in [-pi/2, pi/2]
//!   Torus     P(u,v) = o + (R + r cos v)(cos u x + sin u y) + r sin v z
//!   Conic     C(t)   = o + a cos t x + b sin t y   (circle when a == b)
//! Bezier curves/surfaces are stored as NURBS with clamped [0,1] knots.

use crate::err::{fail, Code, R, NONE};
use crate::math::{abs, dist, len, Frame, V2, V3, HALF_PI};
use alloc::vec::Vec;

pub const MAX_DEG: u32 = 25;

/// NURBS header; data in `Geo::reals`:
/// knots_u [, knots_v], control points (dim each), weights (if rational).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Nurbs {
    pub deg: [u8; 2],
    /// control point counts in u and v (v = 1 for curves)
    pub n: [u32; 2],
    pub dim: u8,
    pub rational: bool,
    /// bit 0: closed in u (first and last control rows equal), bit 1: closed in v.
    /// Closed directions are treated as periodic with the domain length as period.
    pub closed: u8,
    /// offset of the first knot in the pool
    pub off: u32,
}

impl Nurbs {
    #[inline]
    pub fn nk(&self, d: usize) -> u32 {
        if self.n[d] <= 1 && d == 1 { 0 } else { self.n[d] + self.deg[d] as u32 + 1 }
    }
    pub fn ncp(&self) -> u32 {
        self.n[0] * self.n[1]
    }
    pub fn knots_u(&self) -> (usize, usize) {
        (self.off as usize, self.nk(0) as usize)
    }
    pub fn knots_v(&self) -> (usize, usize) {
        ((self.off + self.nk(0)) as usize, self.nk(1) as usize)
    }
    pub fn cps(&self) -> usize {
        (self.off + self.nk(0) + self.nk(1)) as usize
    }
    pub fn weights(&self) -> usize {
        self.cps() + (self.ncp() * self.dim as u32) as usize
    }
    pub fn len(&self) -> usize {
        (self.nk(0) + self.nk(1) + self.ncp() * (self.dim as u32 + self.rational as u32)) as usize
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Curve {
    Line { o: V3, d: V3 },
    Conic { f: Frame, a: f64, b: f64 },
    Nurbs(Nurbs),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Curve2 {
    Line { o: V2, d: V2 },
    /// o + a cos t x + b sin t (sense * perp(x))
    Conic { o: V2, x: V2, a: f64, b: f64, ccw: bool },
    Nurbs(Nurbs),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Surf {
    Plane { f: Frame },
    Cyl { f: Frame, r: f64 },
    Cone { f: Frame, r: f64, a: f64 },
    Sphere { f: Frame, r: f64 },
    Torus { f: Frame, big: f64, r: f64 },
    Nurbs(Nurbs),
    /// Linear extrusion of 3D curve `c` along unit direction d: P(u,v) = C(u) + v d
    Extrusion { c: u32, d: V3 },
    /// Revolution of curve `c` about axis (o, a): P(u,v) = rot(a, u) C(v)   (OCCT convention)
    Revolution { c: u32, o: V3, a: V3 },
    /// Offset of surface `s` by distance d along its normal.
    Offset { s: u32, d: f64 },
}

#[derive(Default, Clone, Debug)]
pub struct Geo {
    pub curves: crate::topo::Tab<Curve>,
    pub curves2: crate::topo::Tab<Curve2>,
    pub surfs: crate::topo::Tab<Surf>,
    pub reals: Vec<f64>,
}

fn finite3(v: V3) -> bool {
    v[0].is_finite() && v[1].is_finite() && v[2].is_finite()
}
fn pos(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/// Validate a knot vector for `n` control points of degree `deg`.
fn check_knots(k: &[f64], n: usize, deg: usize) -> R<()> {
    if k.len() != n + deg + 1 {
        return fail(Code::InvalidArg, NONE, k.len() as f64);
    }
    if !k[0].is_finite() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    // runs of equal knots: end runs may reach deg+1, interior runs at most deg
    let mut s = 0usize;
    for i in 1..(k.len()) + 1 {
        if i < k.len() {
            if !k[i].is_finite() || k[i] < k[i - 1] {
                return fail(Code::InvalidArg, NONE, i as f64);
            }
            if k[i] == k[s] {
                continue;
            }
        }
        let m = i - s;
        let end = s == 0 || i == k.len();
        if m > deg + 1 || (!end && m > deg) {
            return fail(Code::InvalidArg, NONE, s as f64);
        }
        s = i;
    }
    // domain [k[deg], k[n]] must be non-empty
    if !(k[n] > k[deg]) {
        return fail(Code::Degenerate, NONE, 0.0);
    }
    Ok(())
}

impl Geo {
    /// Removes 2D curve c when it is the newest (a trial that was not kept), with its
    /// reals when they are the last ones.
    pub fn pop_c2(&mut self, c: u32) {
        if c as usize + 1 != self.curves2.len() {
            return;
        }
        if let Curve2::Nurbs(h) = self.curves2[c as usize] {
            if h.off as usize + h.len() == self.reals.len() {
                self.reals.truncate(h.off as usize);
            }
        }
        self.curves2.pop();
    }

    /// 2D curve `new`, the newest, takes the place of `old`, the one before it (a trial it
    /// supersedes), reals included; returns the index `new` then has.
    pub fn supersede_c2(&mut self, old: u32, new: u32) -> u32 {
        let n = self.curves2.len();
        if old as usize + 2 != n || new as usize + 1 != n {
            return new;
        }
        let (Curve2::Nurbs(ho), Curve2::Nurbs(mut hn)) = (self.curves2[old as usize], self.curves2[new as usize]) else { return new };
        let (oo, no, nl) = (ho.off as usize, hn.off as usize, hn.len());
        if oo + ho.len() != no || no + nl != self.reals.len() {
            return new;
        }
        self.reals.copy_within(no..no + nl, oo);
        self.reals.truncate(oo + nl);
        hn.off = oo as u32;
        self.curves2[old as usize] = Curve2::Nurbs(hn);
        self.curves2.pop();
        old
    }

    fn push_nurbs(&mut self, deg: [u32; 2], n: [u32; 2], dim: u8, cps: &[f64], w: Option<&[f64]>, ku: &[f64], kv: &[f64]) -> R<Nurbs> {
        for d in 0..2 {
            if n[d] == 1 && d == 1 {
                continue;
            }
            if deg[d] < 1 || deg[d] > MAX_DEG || n[d] < deg[d] + 1 {
                return fail(Code::InvalidArg, NONE, d as f64);
            }
        }
        let ncp = (n[0] * n[1]) as usize;
        if cps.len() != ncp * dim as usize || cps.iter().any(|v| !v.is_finite()) {
            return fail(Code::InvalidArg, NONE, cps.len() as f64);
        }
        check_knots(ku, n[0] as usize, deg[0] as usize)?;
        if n[1] > 1 {
            check_knots(kv, n[1] as usize, deg[1] as usize)?;
        }
        // all-ones weights are dropped: the curve is then polynomial (fast path)
        let w = match w {
            Some(w) => {
                if w.len() != ncp || w.iter().any(|x| !pos(*x)) {
                    return fail(Code::InvalidArg, NONE, w.len() as f64);
                }
                if w.iter().all(|x| *x == w[0]) { None } else { Some(w) }
            }
            None => None,
        };
        // closure: first and last control rows (and weights) coincide
        let (nu, nv, d) = (n[0] as usize, n[1] as usize, dim as usize);
        let same = |a: usize, b: usize| -> bool {
            (0..d).all(|c| (cps[a * d + c] - cps[b * d + c]).abs() <= 1e-9 * (1.0 + cps[a * d + c].abs())) && w.map_or(true, |w| (w[a] - w[b]).abs() <= 1e-12 * w[a])
        };
        let cu = nv > 1 && (0..nv).all(|j| same(j, (nu - 1) * nv + j));
        let cv = nv > 1 && (0..nu).all(|i| same(i * nv, i * nv + nv - 1));
        let closed = cu as u8 | ((cv as u8) << 1);
        let h = Nurbs { deg: [deg[0] as u8, deg[1] as u8], n, dim, rational: w.is_some(), closed, off: self.reals.len() as u32 };
        self.reals.extend_from_slice(ku);
        if n[1] > 1 {
            self.reals.extend_from_slice(kv);
        }
        self.reals.extend_from_slice(cps);
        if let Some(w) = w {
            self.reals.extend_from_slice(w);
        }
        Ok(h)
    }

    /// Table-driven NURBS constructor on flat data. kind: 0 = 3D curve, 1 = 2D curve,
    /// 2 = surface. cps are flat (dim per point; surfaces row-major i*nv + j).
    pub fn nurbs(&mut self, kind: u8, deg: [u32; 2], n: [u32; 2], cps: &[f64], w: Option<&[f64]>, ku: &[f64], kv: &[f64]) -> R<u32> {
        if kind == 2 && n[1] < 2 {
            return fail(Code::InvalidArg, NONE, 1.0);
        }
        let h = self.push_nurbs(deg, if kind == 2 { n } else { [n[0], 1] }, if kind == 1 { 2 } else { 3 }, cps, w, ku, kv)?;
        Ok(match kind {
            0 => {
                self.curves.push(Curve::Nurbs(h));
                self.curves.len()
            }
            1 => {
                self.curves2.push(Curve2::Nurbs(h));
                self.curves2.len()
            }
            _ => {
                let h = self.closure(h);
                self.surfs.push(Surf::Nurbs(h));
                self.surfs.len()
            }
        } as u32
            - 1)
    }

    /// Closed directions of a surface whose end rows differ (unclamped, periodic-form
    /// knots): the iso curves at both ends of the domain coincide.
    fn closure(&self, mut h: Nurbs) -> Nurbs {
        let (du, dv) = (self.domain(&h, 0), self.domain(&h, 1));
        for d in 0..2 {
            if h.closed & (1 << d) != 0 {
                continue;
            }
            let (a, b) = if d == 0 { (du, dv) } else { (dv, du) };
            let mut size: f64 = 0.0;
            let mut gap: f64 = 0.0;
            for k in 0..8 + 1 {
                let t = b[0] + (b[1] - b[0]) * k as f64 / 8.0;
                let (p, q) = if d == 0 { (crate::eval::nurbs_surf(self, &h, a[0], t).p, crate::eval::nurbs_surf(self, &h, a[1], t).p) } else { (crate::eval::nurbs_surf(self, &h, t, a[0]).p, crate::eval::nurbs_surf(self, &h, t, a[1]).p) };
                gap = gap.max(dist(p, q));
                size = size.max(len(p));
            }
            if gap <= 1e-9 * (1.0 + size) {
                h.closed |= 1 << d;
            }
        }
        h
    }

    // ------------------------------------------------------------ 3D curves
    pub fn line(&mut self, o: V3, d: V3) -> R<u32> {
        if !finite3(o) {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        let d = crate::math::unit(d, 1e-300).ok_or(crate::err::Error::new(Code::Degenerate, NONE, 0.0))?;
        self.curves.push(Curve::Line { o, d });
        Ok(self.curves.len() as u32 - 1)
    }
    /// Circle (a == b) or ellipse (a >= b) in frame f.
    pub fn conic(&mut self, f: Frame, a: f64, b: f64) -> R<u32> {
        if !pos(a) || !pos(b) || b > a * (1.0 + 1e-15) || !finite3(f.o) {
            return fail(Code::InvalidArg, NONE, a);
        }
        self.curves.push(Curve::Conic { f, a, b });
        Ok(self.curves.len() as u32 - 1)
    }
    pub fn nurbs_curve(&mut self, deg: u32, cps: &[V3], w: Option<&[f64]>, knots: &[f64]) -> R<u32> {
        self.nurbs(0, [deg, 0], [cps.len() as u32, 1], cps.as_flattened(), w, knots, &[])
    }
    /// Bezier curve of degree cps.len()-1 on [0,1].
    pub fn bezier_curve(&mut self, cps: &[V3], w: Option<&[f64]>) -> R<u32> {
        let k = bezier_knots(cps.len());
        self.nurbs_curve(cps.len() as u32 - 1, cps, w, &k)
    }

    // ------------------------------------------------------------ 2D curves (pcurves)
    pub fn line2(&mut self, o: V2, d: V2) -> R<u32> {
        let l = crate::math::sqrt(d[0] * d[0] + d[1] * d[1]);
        if !(l > 0.0) || !o[0].is_finite() || !o[1].is_finite() || !l.is_finite() {
            return fail(Code::Degenerate, NONE, l);
        }
        self.curves2.push(Curve2::Line { o, d: [d[0] / l, d[1] / l] });
        Ok(self.curves2.len() as u32 - 1)
    }
    pub fn conic2(&mut self, o: V2, x: V2, a: f64, b: f64, ccw: bool) -> R<u32> {
        let l = crate::math::sqrt(x[0] * x[0] + x[1] * x[1]);
        if !pos(a) || !pos(b) || !(l > 0.0) || b > a * (1.0 + 1e-15) {
            return fail(Code::InvalidArg, NONE, a);
        }
        self.curves2.push(Curve2::Conic { o, x: [x[0] / l, x[1] / l], a, b, ccw });
        Ok(self.curves2.len() as u32 - 1)
    }
    pub fn nurbs_curve2(&mut self, deg: u32, cps: &[V2], w: Option<&[f64]>, knots: &[f64]) -> R<u32> {
        self.nurbs(1, [deg, 0], [cps.len() as u32, 1], cps.as_flattened(), w, knots, &[])
    }

    // ------------------------------------------------------------ surfaces
    pub(crate) fn surf(&mut self, s: Surf) -> R<u32> {
        self.surfs.push(s);
        Ok(self.surfs.len() as u32 - 1)
    }
    pub fn plane(&mut self, f: Frame) -> R<u32> {
        if !finite3(f.o) {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        self.surf(Surf::Plane { f })
    }
    pub fn cylinder(&mut self, f: Frame, r: f64) -> R<u32> {
        if !pos(r) {
            return fail(Code::Degenerate, NONE, r);
        }
        self.surf(Surf::Cyl { f, r })
    }
    /// Cone with reference radius r (at v = 0, r >= 0) and semi-angle a, 0 < |a| < pi/2.
    pub fn cone(&mut self, f: Frame, r: f64, a: f64) -> R<u32> {
        if !(r >= 0.0) || !r.is_finite() || !(abs(a) > 1e-12 && abs(a) < HALF_PI - 1e-12) {
            return fail(Code::InvalidArg, NONE, a);
        }
        self.surf(Surf::Cone { f, r, a })
    }
    pub fn sphere(&mut self, f: Frame, r: f64) -> R<u32> {
        if !pos(r) {
            return fail(Code::Degenerate, NONE, r);
        }
        self.surf(Surf::Sphere { f, r })
    }
    pub fn torus(&mut self, f: Frame, big: f64, r: f64) -> R<u32> {
        if !pos(big) || !pos(r) {
            return fail(Code::Degenerate, NONE, r);
        }
        self.surf(Surf::Torus { f, big, r })
    }
    /// cps row-major: index = i*nv + j (i along u).
    pub fn nurbs_surf(&mut self, deg: [u32; 2], n: [u32; 2], cps: &[V3], w: Option<&[f64]>, ku: &[f64], kv: &[f64]) -> R<u32> {
        self.nurbs(2, deg, n, cps.as_flattened(), w, ku, kv)
    }
    pub fn bezier_surf(&mut self, n: [u32; 2], cps: &[V3], w: Option<&[f64]>) -> R<u32> {
        let ku = bezier_knots(n[0] as usize);
        let kv = bezier_knots(n[1] as usize);
        self.nurbs_surf([n[0] - 1, n[1] - 1], n, cps, w, &ku, &kv)
    }
    pub fn extrusion(&mut self, c: u32, d: V3) -> R<u32> {
        self.chk_curve(c)?;
        let d = crate::math::unit(d, 1e-300).ok_or(crate::err::Error::new(Code::Degenerate, NONE, 0.0))?;
        self.surf(Surf::Extrusion { c, d })
    }
    pub fn revolution(&mut self, c: u32, o: V3, a: V3) -> R<u32> {
        self.chk_curve(c)?;
        let a = crate::math::unit(a, 1e-300).ok_or(crate::err::Error::new(Code::Degenerate, NONE, 0.0))?;
        self.surf(Surf::Revolution { c, o, a })
    }
    pub fn offset(&mut self, s: u32, d: f64) -> R<u32> {
        if s as usize >= self.surfs.len() {
            return fail(Code::InvalidHandle, s, 0.0);
        }
        if !d.is_finite() {
            return fail(Code::InvalidArg, NONE, d);
        }
        self.surf(Surf::Offset { s, d })
    }

    /// Whether two splines have the same numbers.
    fn same_spline(&self, a: &Nurbs, b: &Nurbs) -> bool {
        let all = |h: &Nurbs| &self.reals[h.off as usize..h.off as usize + h.len()];
        Nurbs { off: 0, ..*a } == Nurbs { off: 0, ..*b } && all(a) == all(b)
    }

    /// Whether two free-form surfaces are one: files repeat it for every face that lies on it.
    pub fn same_surf(&self, a: u32, b: u32) -> bool {
        match (&self.surfs[a as usize], &self.surfs[b as usize]) {
            (Surf::Nurbs(x), Surf::Nurbs(y)) => self.same_spline(x, y),
            (Surf::Extrusion { c: x, d }, Surf::Extrusion { c: y, d: e }) if d == e => match (&self.curves[*x as usize], &self.curves[*y as usize]) {
                (Curve::Nurbs(x), Curve::Nurbs(y)) => self.same_spline(x, y),
                (x, y) => x == y,
            },
            (x, y) => x == y,
        }
    }

    /// The parameters of the point of surface s nearest p, and how far it is; `hint`: parameters
    /// near them.
    pub fn nearest(&self, s: u32, p: V3, hint: Option<V2>) -> (V2, f64) {
        let (u, v, off) = crate::eval::invert(self, s, p, hint, [-1e9, 1e9, -1e9, 1e9]);
        ([u, v], off)
    }

    /// Unit normal of surface s at its point nearest p.
    pub fn normal_near(&self, s: u32, p: V3) -> Option<V3> {
        let ([u, v], _) = self.nearest(s, p, None);
        crate::math::unit(crate::eval::normal(&crate::eval::surf(self, s, u, v)), 1e-300)
    }

    pub fn chk_curve(&self, c: u32) -> R<()> {
        if (c as usize) < self.curves.len() { Ok(()) } else { fail(Code::InvalidHandle, c, 0.0) }
    }
    pub fn chk_curve2(&self, c: u32) -> R<()> {
        if (c as usize) < self.curves2.len() { Ok(()) } else { fail(Code::InvalidHandle, c, 0.0) }
    }
    pub fn chk_surf(&self, s: u32) -> R<()> {
        if (s as usize) < self.surfs.len() { Ok(()) } else { fail(Code::InvalidHandle, s, 0.0) }
    }
    /// Parameter domain [lo, hi] of a NURBS in direction d.
    pub fn domain(&self, h: &Nurbs, d: usize) -> [f64; 2] {
        let (o, _) = if d == 0 { h.knots_u() } else { h.knots_v() };
        let p = h.deg[d] as usize;
        [self.reals[o + p], self.reals[o + h.n[d] as usize]]
    }
}

impl Geo {
    /// A closed B-spline curve made to start (and end) at parameter t of it, exactly: the
    /// knot t is inserted until the curve parts there, and its two pieces change places. None
    /// for a curve that is not a closed one with ends of its own.
    pub fn restarted(&mut self, c: u32, t: f64) -> R<Option<u32>> {
        let Curve::Nurbs(h) = self.curves[c as usize] else { return Ok(None) };
        let (p, d) = (h.deg[0] as usize, self.domain(&h, 0));
        let mut knots = self.reals[h.knots_u().0..][..h.knots_u().1].to_vec();
        let clamped = knots[0] == d[0] && knots[knots.len() - 1] == d[1];
        if h.dim != 3 || !clamped || !(t > d[0] && t < d[1]) {
            return Ok(None);
        }
        // (points times weights, and the weights)
        let mut points: Vec<[f64; 4]> = (0..h.n[0] as usize).map(|i| {
            let (q, w) = (&self.reals[h.cps() + 3 * i..], if h.rational { self.reals[h.weights() + i] } else { 1.0 });
            [q[0] * w, q[1] * w, q[2] * w, w]
        }).collect();
        while knots.iter().filter(|k| **k == t).count() < p {
            let k = knots.partition_point(|x| *x <= t) - 1;
            let old = points.clone();
            for i in k + 1 - p..k + 1 {
                let a = (t - knots[i]) / (knots[i + p] - knots[i]);
                let q = [0, 1, 2, 3].map(|j| a * old.get(i).map_or(0.0, |x| x[j]) + (1.0 - a) * old[i - 1][j]);
                if i < points.len() { points[i] = q } else { points.push(q) }
            }
            points.truncate(k + 1);
            points.extend_from_slice(&old[k..]);
            knots.insert(k + 1, t);
        }
        let k = knots.partition_point(|x| *x <= t) - 1;
        let (first, last) = points.split_at(k - p + 1);
        // (the pieces meet at the old start: one of its two points goes, their weights agree)
        let s = last.last().map_or(1.0, |x| x[3]) / first[0][3];
        let all: Vec<[f64; 4]> = core::iter::once(&first[k - p]).chain(last).copied().chain(first[1..].iter().map(|x| x.map(|v| v * s))).collect();
        let mut out = alloc::vec![t; p + 1];
        out.extend_from_slice(&knots[k + 1..knots.len() - 1]);
        out.extend(knots[p + 1..k - p + 1].iter().map(|x| x + d[1] - d[0]));
        out.extend(core::iter::repeat(t + d[1] - d[0]).take(p + 1));
        let q: Vec<V3> = all.iter().map(|x| [x[0] / x[3], x[1] / x[3], x[2] / x[3]]).collect();
        let w: Vec<f64> = all.iter().map(|x| x[3]).collect();
        self.nurbs_curve(p as u32, &q, h.rational.then_some(&w[..]), &out).map(Some)
    }
}

/// The plane a control net (nv points to a row) lies in within `tol`, its normal the way the
/// surface's own goes; None if it is not flat, or is folded or closed on itself.
pub fn flat_net(q: &[V3], nv: usize, tol: f64) -> Option<Frame> {
    use crate::math::{cross, dist, dot, sub};
    let (n, nu) = (q.len(), q.len() / nv);
    let (a, b, c, d) = (q[0], q[nv - 1], q[n - nv], q[n - 1]);
    // (diagonals: also right for a patch with one side shrunk to a point)
    let f = Frame::new(a, cross(sub(d, a), sub(b, c)), Some(sub(if dist(a, b) > tol { b } else { d }, a)))?;
    let near = |a: V3, b: V3| dist(a, b) <= tol;
    if near(a, b) && near(c, d) || near(a, c) && near(b, d) || q.iter().any(|p| abs(dot(sub(*p, a), f.z)) > tol) {
        return None;
    }
    let cell = |i: usize| dot(cross(sub(q[i + nv + 1], q[i]), sub(q[i + 1], q[i + nv])), f.z);
    (0..nu - 1).all(|i| (0..nv - 1).all(|j| cell(i * nv + j) > -tol * tol)).then_some(f)
}

/// Do control points run straight from the first to the last, never turning back?
pub fn straight_net(q: &[V3], tol: f64) -> Option<V3> {
    use crate::math::{dot, scale, sub, unit};
    let d = unit(sub(q[q.len() - 1], q[0]), tol)?;
    let on = |p: &V3| len(sub(sub(*p, q[0]), scale(d, dot(sub(*p, q[0]), d)))) <= tol;
    (q.iter().all(on) && q.windows(2).all(|w| dot(sub(w[1], w[0]), d) >= 0.0)).then_some(d)
}

pub fn bezier_knots(n: usize) -> Vec<f64> {
    let mut k = Vec::with_capacity(2 * n);
    k.resize(n, 0.0);
    k.resize(2 * n, 1.0);
    k
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A closed spline started elsewhere is the same curve.
    #[test]
    fn restarted_curve() {
        let mut g = Geo::default();
        // a circle as three rational arcs, and a plain cubic closed at a corner
        let (r, h) = (3.0f64.sqrt(), 0.5);
        let q = [[0.0, 1.0, 0.0], [-r, 1.0, 0.0], [-r / 2.0, -0.5, 0.0], [0.0, -2.0, 0.0], [r / 2.0, -0.5, 0.0], [r, 1.0, 0.0], [0.0, 1.0, 0.0]];
        let circle = g.nurbs_curve(2, &q, Some(&[1.0, h, 1.0, h, 1.0, h, 1.0]), &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 3.0]).unwrap();
        let q = [[0.0, 0.0, 0.0], [3.0, 1.0, 0.0], [4.0, 4.0, 1.0], [1.0, 5.0, 2.0], [-1.0, 2.0, 1.0], [0.0, 0.0, 0.0]];
        let cubic = g.nurbs_curve(3, &q, None, &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]).unwrap();
        for c in [circle, cubic] {
            for t in [0.3, 1.0, 1.7, 2.0, 2.9] {
                let n = g.restarted(c, t).unwrap().unwrap();
                assert_eq!(crate::eval::curve_domain(&g, n), [t, t + 3.0]);
                for i in 0..=60 {
                    let u = t + 3.0 * i as f64 / 60.0;
                    let old = if u > 3.0 { u - 3.0 } else { u };
                    assert!(dist(crate::eval::curve_pt(&g, n, u), crate::eval::curve_pt(&g, c, old)) < 1e-13, "{c} {t} {u}");
                }
            }
        }
    }
    #[test]
    fn nurbs_storage_and_validation() {
        let mut g = Geo::default();
        let c = g.bezier_curve(&[[0.0; 3], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]], None).unwrap();
        let Curve::Nurbs(h) = g.curves[c as usize] else { panic!() };
        assert_eq!(h.deg[0], 2);
        assert_eq!(h.nk(0), 6);
        assert_eq!(g.domain(&h, 0), [0.0, 1.0]);
        assert_eq!(&g.reals[h.cps()..h.cps() + 3], &[0.0, 0.0, 0.0]);
        // uniform weights collapse to polynomial
        let c2 = g.bezier_curve(&[[0.0; 3], [1.0, 0.0, 0.0]], Some(&[2.0, 2.0])).unwrap();
        let Curve::Nurbs(h2) = g.curves[c2 as usize] else { panic!() };
        assert!(!h2.rational);
        // rational quarter circle
        let s = core::f64::consts::FRAC_1_SQRT_2;
        let c3 = g.bezier_curve(&[[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]], Some(&[1.0, s, 1.0])).unwrap();
        let Curve::Nurbs(h3) = g.curves[c3 as usize] else { panic!() };
        assert!(h3.rational && h3.len() == 6 + 9 + 3);
        // bad: knots decreasing, wrong count, zero weight, degree too high
        assert_eq!(g.nurbs_curve(1, &[[0.0; 3], [1.0; 3]], None, &[0.0, 1.0, 0.5, 1.0]).unwrap_err().code(), Code::InvalidArg);
        assert!(g.nurbs_curve(1, &[[0.0; 3], [1.0; 3]], None, &[0.0, 0.0, 1.0]).is_err());
        assert!(g.bezier_curve(&[[0.0; 3], [1.0; 3]], Some(&[1.0, 0.0])).is_err());
        assert!(g.nurbs_curve(1, &[[0.0; 3], [1.0; 3]], None, &[0.0, 0.0, 0.0, 0.0]).is_err());
        let many: Vec<V3> = (0..30).map(|i| [i as f64, 0.0, 0.0]).collect();
        assert!(g.bezier_curve(&many, None).is_err());
        // interior multiplicity == degree is allowed (C0 joint)
        assert!(g.nurbs_curve(2, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [2.0, 2.0, 0.0]], None, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).is_ok());
        // interior multiplicity > degree is rejected
        assert!(g.nurbs_curve(1, &[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], None, &[0.0, 0.0, 0.5, 1.0, 1.0]).is_ok());
        assert!(g.nurbs_curve(1, &[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]], None, &[0.0, 0.5, 0.5, 1.0, 1.0]).is_err());
        assert!(g.nurbs_curve(1, &[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]], None, &[0.0, 0.0, 0.5, 0.5, 0.5, 1.0]).is_err());
    }
    #[test]
    fn analytic_validation() {
        let mut g = Geo::default();
        assert!(g.cylinder(Frame::WORLD, 0.0).is_err());
        assert!(g.cone(Frame::WORLD, 1.0, HALF_PI).is_err());
        assert!(g.cone(Frame::WORLD, 0.0, 0.3).is_ok());
        assert!(g.torus(Frame::WORLD, 5.0, 1.0).is_ok());
        assert!(g.conic(Frame::WORLD, 1.0, 2.0).is_err()); // b > a
        assert!(g.line([0.0; 3], [0.0; 3]).is_err());
        let c = g.line([0.0; 3], [0.0, 0.0, 2.0]).unwrap();
        assert_eq!(g.curves[c as usize], Curve::Line { o: [0.0; 3], d: [0.0, 0.0, 1.0] });
        assert!(g.extrusion(c, [1.0, 0.0, 0.0]).is_ok());
        assert!(g.extrusion(99, [1.0, 0.0, 0.0]).is_err());
        let s = g.bezier_surf([2, 3], &[[0.0; 3], [0.0, 1.0, 0.0], [0.0, 2.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [1.0, 2.0, 0.0]], None).unwrap();
        let Surf::Nurbs(h) = g.surfs[s as usize] else { panic!() };
        assert_eq!((h.nk(0), h.nk(1), h.len()), (4, 6, 4 + 6 + 18));
        assert_eq!(g.domain(&h, 1), [0.0, 1.0]);
    }
}

// ---------------------------------------------------------------- flattening
// Every geometry record flattens to (type id, numbers). Used by the determinism hash
// and, later, by the native serialization format, so both stay table-driven.

fn fr(f: &Frame, o: &mut dyn FnMut(f64)) {
    for v in [f.o, f.x, f.z] {
        o(v[0]);
        o(v[1]);
        o(v[2]);
    }
}
fn nb(h: &Nurbs, o: &mut dyn FnMut(f64)) {
    o(h.deg[0] as f64);
    o(h.deg[1] as f64);
    o(h.n[0] as f64);
    o(h.n[1] as f64);
    o(h.dim as f64);
    o(h.rational as u8 as f64);
    o(h.off as f64);
}
impl Curve {
    pub fn emit(&self, o: &mut dyn FnMut(f64)) {
        match self {
            Curve::Line { o: p, d } => {
                o(0.0);
                p.iter().chain(d.iter()).for_each(|x| o(*x));
            }
            Curve::Conic { f, a, b } => {
                o(1.0);
                fr(f, o);
                o(*a);
                o(*b);
            }
            Curve::Nurbs(h) => {
                o(2.0);
                nb(h, o);
            }
        }
    }
}
impl Curve2 {
    pub fn emit(&self, o: &mut dyn FnMut(f64)) {
        match self {
            Curve2::Line { o: p, d } => {
                o(0.0);
                p.iter().chain(d.iter()).for_each(|x| o(*x));
            }
            Curve2::Conic { o: p, x, a, b, ccw } => {
                o(1.0);
                p.iter().chain(x.iter()).for_each(|v| o(*v));
                o(*a);
                o(*b);
                o(*ccw as u8 as f64);
            }
            Curve2::Nurbs(h) => {
                o(2.0);
                nb(h, o);
            }
        }
    }
}
impl Surf {
    pub fn emit(&self, o: &mut dyn FnMut(f64)) {
        match self {
            Surf::Plane { f } => {
                o(0.0);
                fr(f, o);
            }
            Surf::Cyl { f, r } => {
                o(1.0);
                fr(f, o);
                o(*r);
            }
            Surf::Cone { f, r, a } => {
                o(2.0);
                fr(f, o);
                o(*r);
                o(*a);
            }
            Surf::Sphere { f, r } => {
                o(3.0);
                fr(f, o);
                o(*r);
            }
            Surf::Torus { f, big, r } => {
                o(4.0);
                fr(f, o);
                o(*big);
                o(*r);
            }
            Surf::Nurbs(h) => {
                o(5.0);
                nb(h, o);
            }
            Surf::Extrusion { c, d } => {
                o(6.0);
                o(*c as f64);
                d.iter().for_each(|x| o(*x));
            }
            Surf::Revolution { c, o: p, a } => {
                o(7.0);
                o(*c as f64);
                p.iter().chain(a.iter()).for_each(|x| o(*x));
            }
            Surf::Offset { s, d } => {
                o(8.0);
                o(*s as f64);
                o(*d);
            }
        }
    }
}
