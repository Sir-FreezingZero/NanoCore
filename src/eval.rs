//! Geometry evaluation: points and first/second derivatives of every curve, pcurve and
//! surface type, one shared rational B-spline path plus analytic fast paths, and
//! point projection (inversion) by sampling + Newton.

use crate::geom::{Curve, Curve2, Geo, Nurbs, Surf};
use crate::math::*;
use alloc::vec::Vec;

/// Curve point and derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CD {
    pub p: V3,
    pub d1: V3,
    pub d2: V3,
}
/// Surface point and partial derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct SD {
    pub p: V3,
    pub su: V3,
    pub sv: V3,
    pub suu: V3,
    pub suv: V3,
    pub svv: V3,
}

pub const MAXP: usize = 26;
/// Entries of the basis tables for low degrees (to 7, which nearly every spline is): small
/// ones, as filling the full ones with zeros takes longer than the sums do.
const LOW: usize = 8;
fn is_low(h: &Nurbs) -> bool {
    h.deg.iter().all(|p| (*p as usize) < LOW)
}

/// Knot span index i with U[i] <= t < U[i+1], clamped to [p, n-1].
pub fn span(u: &[f64], n: usize, p: usize, t: f64) -> usize {
    if t >= u[n] {
        // last non-empty span
        let mut i = n - 1;
        while i > p && u[i] == u[n] {
            i -= 1;
        }
        return i;
    }
    if t <= u[p] {
        let mut i = p;
        while i < n - 1 && u[i + 1] == u[p] {
            i += 1;
        }
        return i;
    }
    let (mut lo, mut hi) = (p, n);
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if t < u[mid] { hi = mid } else { lo = mid }
    }
    lo
}

#[inline]
fn qdiv(a: f64, b: f64) -> f64 {
    if b == 0.0 { 0.0 } else { a / b }
}

/// Non-zero basis functions of span i and their derivatives up to order `nd` (<= 2):
/// out[k][r] = k-th derivative of N_{i-p+r, p}(t).
pub fn basis<const M: usize>(u: &[f64], i: usize, p: usize, t: f64, nd: usize, out: &mut [[f64; M]; 3]) {
    // rows of the Cox-de Boor triangle, rolling: row d holds N_{i-d+m, d}(t), m = 0..=d;
    // only the last three rows are kept (degree p, p-1, p-2 are all the derivatives need)
    // (each N_{j,d-1}/(U_{j+d}-U_j) is shared by its two neighbours of degree d: one
    // division a term)
    let mut rows = [[0.0f64; M]; 3];
    rows[0][0] = 1.0;
    for d in 1..p + 1 {
        let (c, q) = (d % 3, (d - 1) % 3);
        let mut saved = 0.0;
        for r in 0..d {
            // N_{i-d+1+r, d-1} over its knot span U_{i+1+r} - U_{i+1+r-d}
            let x = qdiv(rows[q][r], u[i + 1 + r] - u[i + 1 + r - d]);
            rows[c][r] = saved + (u[i + 1 + r] - t) * x;
            saved = (t - u[i + 1 + r - d]) * x;
        }
        rows[c][d] = saved;
    }
    let row = |d: usize| -> &[f64; M] { &rows[d % 3] };
    // derivatives from the lower-degree rows: N' and N'' by the standard recurrences,
    // with 0/0 = 0 for repeated knots
    for r in 0..p + 1 {
        out[0][r] = row(p)[r];
    }
    if nd == 0 || p == 0 {
        for k in 1..nd + 1 {
            for r in 0..p + 1 {
                out[k][r] = 0.0;
            }
        }
        return;
    }
    // a[m] = N_{i-p+m, p-1} / (U[i-p+m+p] - U[i-p+m]) for m = 0..=p (out of range = 0)
    let pf = p as f64;
    let n1 = |m: isize| -> f64 { if m < 0 || m > (p - 1) as isize { 0.0 } else { row(p - 1)[m as usize] } };
    let mut a1 = [0.0f64; M];
    for m in 0..p + 1 {
        let j = i + m - p;
        a1[m] = qdiv(n1(m as isize - 1), u[j + p] - u[j]);
    }
    // N'_{j,p} = p (N_{j,p-1}/(U_{j+p}-U_j) - N_{j+1,p-1}/(U_{j+p+1}-U_{j+1}))
    // with N_{j,p-1} at row offset m-1 (degree p-1 row is indexed from i-p+1)
    for r in 0..p + 1 {
        out[1][r] = pf * (a1[r] - if r + 1 <= p { a1[r + 1] } else { 0.0 });
    }
    if nd >= 2 {
        if p < 2 {
            for r in 0..p + 1 {
                out[2][r] = 0.0;
            }
        } else {
            // first derivatives of degree p-1 functions N_{j,p-1}, j = i-p+1 .. i (offset q = 0..p-1)
            let n2 = |m: isize| -> f64 { if m < 0 || m > (p - 2) as isize { 0.0 } else { row(p - 2)[m as usize] } };
            let q1 = (p - 1) as f64;
            let mut d1 = [0.0f64; M]; // d1[q] = N'_{i-p+1+q, p-1}
            for q in 0..p {
                let j = i + 1 + q - p;
                let x = qdiv(n2(q as isize - 1), u[j + p - 1] - u[j]);
                let y = qdiv(n2(q as isize), u[j + p] - u[j + 1]);
                d1[q] = q1 * (x - y);
            }
            for r in 0..p + 1 {
                let j = i + r - p;
                let left = if r >= 1 { qdiv(d1[r - 1], u[j + p] - u[j]) } else { 0.0 };
                let right = if r < p { qdiv(d1[r], u[j + p + 1] - u[j + 1]) } else { 0.0 };
                out[2][r] = pf * (left - right);
            }
        }
    }
}

/// Homogeneous NURBS curve derivatives: returns (point, d1, d2) in `dim` coords.
/// Point and derivatives up to order `nd` (the rest zero) of a NURBS curve.
fn nurbs_curve(g: &Geo, h: &Nurbs, t: f64, nd: usize) -> [[f64; 3]; 3] {
    if is_low(h) { nurbs_curve_with::<LOW>(g, h, t, nd) } else { nurbs_curve_with::<MAXP>(g, h, t, nd) }
}
fn nurbs_curve_with<const M: usize>(g: &Geo, h: &Nurbs, t: f64, nd: usize) -> [[f64; 3]; 3] {
    let p = h.deg[0] as usize;
    let n = h.n[0] as usize;
    let (ko, nk) = h.knots_u();
    let u = &g.reals[ko..ko + nk];
    let i = span(u, n, p, t);
    let mut b = [[0.0; M]; 3];
    basis(u, i, p, t, nd, &mut b);
    let dim = h.dim as usize;
    let cp = h.cps();
    let wo = h.weights();
    let mut a = [[0.0f64; 4]; 3]; // homogeneous derivs
    for r in 0..p + 1 {
        let j = i - p + r;
        let w = if h.rational { g.reals[wo + j] } else { 1.0 };
        for k in 0..nd + 1 {
            let bk = b[k][r] * w;
            for c in 0..dim {
                a[k][c] += bk * g.reals[cp + j * dim + c];
            }
            a[k][3] += bk;
        }
    }
    rational(&a)
}

/// From homogeneous derivatives (x,y,z,w) of order 0..2 to Cartesian.
fn rational(a: &[[f64; 4]; 3]) -> [[f64; 3]; 3] {
    let w = a[0][3];
    let (w1, w2) = (a[1][3], a[2][3]);
    let mut o = [[0.0; 3]; 3];
    for c in 0..3 {
        o[0][c] = a[0][c] / w;
        o[1][c] = (a[1][c] - w1 * o[0][c]) / w;
        o[2][c] = (a[2][c] - 2.0 * w1 * o[1][c] - w2 * o[0][c]) / w;
    }
    o
}

pub fn curve(g: &Geo, c: u32, t: f64) -> CD {
    match &g.curves[c as usize] {
        Curve::Line { o, d } => CD { p: madd(*o, *d, t), d1: *d, d2: [0.0; 3] },
        Curve::Conic { f, a, b } => {
            let (s, co) = sincos(t);
            let y = f.y();
            CD {
                p: madd(madd(f.o, f.x, a * co), y, b * s),
                d1: madd(scale(f.x, -a * s), y, b * co),
                d2: madd(scale(f.x, -a * co), y, -b * s),
            }
        }
        Curve::Nurbs(h) => {
            let r = nurbs_curve(g, h, t, 2);
            CD { p: r[0], d1: r[1], d2: r[2] }
        }
    }
}

/// Position only: `curve_pt(..)` without the derivatives (the same bits).
pub fn curve_pt(g: &Geo, c: u32, t: f64) -> V3 {
    match &g.curves[c as usize] {
        Curve::Nurbs(h) => nurbs_curve(g, h, t, 0)[0],
        _ => curve(g, c, t).p,
    }
}

/// Position only: `curve2_pt(..)` without the derivatives (the same bits).
pub fn curve2_pt(g: &Geo, c: u32, t: f64) -> V2 {
    match &g.curves2[c as usize] {
        Curve2::Nurbs(h) => {
            let r = nurbs_curve(g, h, t, 0);
            [r[0][0], r[0][1]]
        }
        _ => curve2(g, c, t)[0],
    }
}

/// pcurve point and derivatives (uv, d/dt, d2/dt2).
pub fn curve2(g: &Geo, c: u32, t: f64) -> [V2; 3] {
    match &g.curves2[c as usize] {
        Curve2::Line { o, d } => [[o[0] + d[0] * t, o[1] + d[1] * t], *d, [0.0; 2]],
        Curve2::Conic { o, x, a, b, ccw } => {
            let sg = if *ccw { 1.0 } else { -1.0 };
            let y = [-x[1] * sg, x[0] * sg];
            let (s, co) = sincos(t);
            let f = |ca: f64, cb: f64| [x[0] * ca + y[0] * cb, x[1] * ca + y[1] * cb];
            let p = f(a * co, b * s);
            [[o[0] + p[0], o[1] + p[1]], f(-a * s, b * co), f(-a * co, -b * s)]
        }
        Curve2::Nurbs(h) => {
            let r = nurbs_curve(g, h, t, 2);
            [[r[0][0], r[0][1]], [r[1][0], r[1][1]], [r[2][0], r[2][1]]]
        }
    }
}

pub(crate) fn nurbs_surf(g: &Geo, h: &Nurbs, u: f64, v: f64) -> SD {
    nurbs_surf_n(g, h, u, v, 2)
}

/// Point and derivatives up to order `nd` (1 or 2; second derivatives zero for 1).
fn nurbs_surf_n(g: &Geo, h: &Nurbs, u: f64, v: f64, nd: usize) -> SD {
    if is_low(h) { nurbs_surf_with::<LOW>(g, h, u, v, nd) } else { nurbs_surf_with::<MAXP>(g, h, u, v, nd) }
}
fn nurbs_surf_with<const M: usize>(g: &Geo, h: &Nurbs, u: f64, v: f64, nd: usize) -> SD {
    let (pu, pv) = (h.deg[0] as usize, h.deg[1] as usize);
    let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
    let (ko, nk) = h.knots_u();
    let ku = &g.reals[ko..ko + nk];
    let (ko, nk) = h.knots_v();
    let kv = &g.reals[ko..ko + nk];
    let (iu, iv) = (span(ku, nu, pu, u), span(kv, nv, pv, v));
    let mut bu = [[0.0; M]; 3];
    let mut bv = [[0.0; M]; 3];
    basis(ku, iu, pu, u, nd, &mut bu);
    basis(kv, iv, pv, v, nd, &mut bv);
    let cp = h.cps();
    let wo = h.weights();
    // a[order index] homogeneous: 0 S, 1 Su, 2 Sv, 3 Suu, 4 Suv, 5 Svv
    const ORD: [(usize, usize); 6] = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)];
    let no = if nd < 2 { 3 } else { 6 };
    let mut a = [[0.0f64; 4]; 6];
    for r in 0..pu + 1 {
        let i = iu - pu + r;
        for s in 0..pv + 1 {
            let j = iv - pv + s;
            let k = i * nv + j;
            let w = if h.rational { g.reals[wo + k] } else { 1.0 };
            let q = [g.reals[cp + 3 * k], g.reals[cp + 3 * k + 1], g.reals[cp + 3 * k + 2]];
            for (o, &(du, dv)) in ORD[..no].iter().enumerate() {
                let b = bu[du][r] * bv[dv][s] * w;
                a[o][0] += b * q[0];
                a[o][1] += b * q[1];
                a[o][2] += b * q[2];
                a[o][3] += b;
            }
        }
    }
    let w = a[0][3];
    let c = |o: usize| [a[o][0], a[o][1], a[o][2]];
    let p = scale(c(0), 1.0 / w);
    let su = scale(madd(c(1), p, -a[1][3]), 1.0 / w);
    let sv = scale(madd(c(2), p, -a[2][3]), 1.0 / w);
    if nd < 2 {
        return SD { p, su, sv, suu: [0.0; 3], suv: [0.0; 3], svv: [0.0; 3] };
    }
    let suu = scale(madd(madd(c(3), su, -2.0 * a[1][3]), p, -a[3][3]), 1.0 / w);
    let suv = scale(madd(madd(madd(c(4), su, -a[2][3]), sv, -a[1][3]), p, -a[4][3]), 1.0 / w);
    let svv = scale(madd(madd(c(5), sv, -2.0 * a[2][3]), p, -a[5][3]), 1.0 / w);
    SD { p, su, sv, suu, suv, svv }
}

/// Rotation of w about unit axis a by angle u, and its first two u-derivatives.
fn rot3(a: V3, w: V3, u: f64) -> [V3; 3] {
    let (s, c) = sincos(u);
    let ax = cross(a, w);
    let ap = scale(a, dot(a, w));
    [
        add(add(scale(w, c), scale(ax, s)), scale(ap, 1.0 - c)),
        add(add(scale(w, -s), scale(ax, c)), scale(ap, s)),
        add(add(scale(w, -c), scale(ax, -s)), scale(ap, c)),
    ]
}

/// Position only: `surf(..).p` without the derivatives (a B-spline's with the same
/// arithmetic, so the same bits).
pub fn point(g: &Geo, s: u32, u: f64, v: f64) -> V3 {
    match &g.surfs[s as usize] {
        Surf::Nurbs(h) => {
            let [u, v] = wrapped(g, h, [u, v]);
            if is_low(h) { nurbs_point_with::<LOW>(g, h, u, v) } else { nurbs_point_with::<MAXP>(g, h, u, v) }
        }
        _ => surf(g, s, u, v).p,
    }
}

/// Parameters of a B-spline surface in its domain where it is closed (elsewhere as they are).
fn wrapped(g: &Geo, h: &Nurbs, uv: V2) -> V2 {
    [0, 1].map(|k| {
        let [a, b] = g.domain(h, k);
        if h.closed & (1 << k) != 0 && (uv[k] < a || uv[k] > b) { a + rem(uv[k] - a, b - a) } else { uv[k] }
    })
}

fn nurbs_point_with<const M: usize>(g: &Geo, h: &Nurbs, u: f64, v: f64) -> V3 {
    let (pu, pv) = (h.deg[0] as usize, h.deg[1] as usize);
    let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
    let (ko, nk) = h.knots_u();
    let ku = &g.reals[ko..ko + nk];
    let (ko, nk) = h.knots_v();
    let kv = &g.reals[ko..ko + nk];
    let (iu, iv) = (span(ku, nu, pu, u), span(kv, nv, pv, v));
    let mut bu = [[0.0; M]; 3];
    let mut bv = [[0.0; M]; 3];
    basis(ku, iu, pu, u, 0, &mut bu);
    basis(kv, iv, pv, v, 0, &mut bv);
    let (cp, wo) = (h.cps(), h.weights());
    let mut a = [0.0f64; 4];
    for r in 0..pu + 1 {
        for t in 0..pv + 1 {
            let k = (iu - pu + r) * nv + iv - pv + t;
            let w = if h.rational { g.reals[wo + k] } else { 1.0 };
            let b = bu[0][r] * bv[0][t] * w;
            a[0] += b * g.reals[cp + 3 * k];
            a[1] += b * g.reals[cp + 3 * k + 1];
            a[2] += b * g.reals[cp + 3 * k + 2];
            a[3] += b;
        }
    }
    scale([a[0], a[1], a[2]], 1.0 / a[3])
}

/// A B-spline surface along one of its iso lines, for many points on it (`surf1` of each): the
/// controls are summed up across the line once, and a point then costs the sums along it only.
pub struct Row<'g> {
    g: &'g Geo,
    s: u32,
    h: Nurbs,
    /// the parameter that runs (0 u, 1 v), and the other one's value
    along: usize,
    at: f64,
    /// the controls from this one on: homogeneous, and their derivatives across the line
    first: usize,
    sums: Vec<[[f64; 4]; 2]>,
}

impl<'g> Row<'g> {
    /// The iso line of B-spline surface s where its other parameter is `at`, to be asked for
    /// within `range`.
    pub fn new(g: &'g Geo, s: u32, along: usize, at: f64, range: [f64; 2]) -> Option<Row<'g>> {
        let Surf::Nurbs(h) = g.surfs[s as usize] else { return None };
        let mut uv = [at; 2];
        uv[along] = range[0];
        let at_in = wrapped(g, &h, uv)[1 - along];
        let knots = |k: usize| {
            let (o, n) = if k == 0 { h.knots_u() } else { h.knots_v() };
            &g.reals[o..o + n]
        };
        let (n, p) = ([h.n[0] as usize, h.n[1] as usize], [h.deg[0] as usize, h.deg[1] as usize]);
        // (a range that goes round a closed surface can need any of its controls)
        let (first, last) = if h.closed != 0 { (0, n[along] - 1) } else {
            let there = |x: f64| span(knots(along), n[along], p[along], x);
            (there(range[0]) - p[along], there(range[1]))
        };
        let across = 1 - along;
        let i = span(knots(across), n[across], p[across], at_in);
        let mut b = [[0.0; MAXP]; 3];
        basis(knots(across), i, p[across], at_in, 1, &mut b);
        let sums = (first..last + 1).map(|r| {
            let mut a = [[0.0; 4]; 2];
            for t in 0..p[across] + 1 {
                let c = i - p[across] + t;
                let k = if along == 0 { r * n[1] + c } else { c * n[1] + r };
                let w = if h.rational { g.reals[h.weights() + k] } else { 1.0 };
                let q = &g.reals[h.cps() + 3 * k..];
                for d in 0..2 {
                    let x = b[d][t] * w;
                    for c in 0..3 {
                        a[d][c] += x * q[c];
                    }
                    a[d][3] += x;
                }
            }
            a
        });
        Some(Row { g, s, h, along, at, first, sums: sums.collect() })
    }

    /// `surf1` at x along the line.
    pub fn at(&self, x: f64) -> SD {
        let e = if is_low(&self.h) { self.at_with::<LOW>(x) } else { self.at_with::<MAXP>(x) };
        let scl = len(e.su) + len(e.sv) + len(e.p) * 1e-3 + 1e-300;
        if len(cross(e.su, e.sv)) > 1e-12 * scl * scl {
            return e;
        }
        let uv = if self.along == 0 { [x, self.at] } else { [self.at, x] };
        surf(self.g, self.s, uv[0], uv[1])
    }

    fn at_with<const M: usize>(&self, x: f64) -> SD {
        let (h, k) = (&self.h, self.along);
        let mut uv = [self.at; 2];
        uv[k] = x;
        let x = wrapped(self.g, h, uv)[k];
        let (o, nk) = if k == 0 { h.knots_u() } else { h.knots_v() };
        let (knots, n, p) = (&self.g.reals[o..o + nk], h.n[k] as usize, h.deg[k] as usize);
        // (rounding can put x a hair outside the range that was asked for)
        let i = span(knots, n, p, x).clamp(self.first + p, self.first + self.sums.len() - 1);
        let mut b = [[0.0; M]; 3];
        basis(knots, i, p, x, 1, &mut b);
        // the point, and its derivatives along and across, homogeneous
        let mut a = [[0.0f64; 4]; 3];
        for r in 0..p + 1 {
            let [q, d] = &self.sums[i - p + r - self.first];
            for c in 0..4 {
                a[0][c] += b[0][r] * q[c];
                a[1][c] += b[1][r] * q[c];
                a[2][c] += b[0][r] * d[c];
            }
        }
        let w = 1.0 / a[0][3];
        let part = |o: usize| [a[o][0], a[o][1], a[o][2]];
        let point = scale(part(0), w);
        let slope = |o: usize| scale(madd(part(o), point, -a[o][3]), w);
        let (su, sv) = if k == 0 { (slope(1), slope(2)) } else { (slope(2), slope(1)) };
        SD { p: point, su, sv, ..SD::default() }
    }
}

/// Point and first derivatives (second ones zero): `surf` for integrands that need no
/// more, with the same bits. Where the normal degenerates (a pole) `normal` takes a
/// second derivative, so there it is `surf` itself.
pub fn surf1(g: &Geo, s: u32, u: f64, v: f64) -> SD {
    match &g.surfs[s as usize] {
        Surf::Nurbs(h) => {
            let [uw, vw] = wrapped(g, h, [u, v]);
            let e = nurbs_surf_n(g, h, uw, vw, 1);
            let scl = len(e.su) + len(e.sv) + len(e.p) * 1e-3 + 1e-300;
            if len(cross(e.su, e.sv)) > 1e-12 * scl * scl { e } else { surf(g, s, u, v) }
        }
        _ => surf(g, s, u, v),
    }
}

pub fn surf(g: &Geo, s: u32, u: f64, v: f64) -> SD {
    let z3 = [0.0; 3];
    match &g.surfs[s as usize] {
        Surf::Plane { f } => SD { p: f.to_world([u, v, 0.0]), su: f.x, sv: f.y(), suu: z3, suv: z3, svv: z3 },
        Surf::Cyl { f, r } => {
            let (sn, cs) = sincos(u);
            let y = f.y();
            let radial = madd(scale(f.x, cs), y, sn);
            let tang = madd(scale(f.x, -sn), y, cs);
            SD { p: madd(madd(f.o, radial, *r), f.z, v), su: scale(tang, *r), sv: f.z, suu: scale(radial, -r), suv: z3, svv: z3 }
        }
        Surf::Cone { f, r, a } => {
            let (sn, cs) = sincos(u);
            let (sa, ca) = sincos(*a);
            let y = f.y();
            let radial = madd(scale(f.x, cs), y, sn);
            let tang = madd(scale(f.x, -sn), y, cs);
            let rho = r + v * sa;
            SD {
                p: madd(madd(f.o, radial, rho), f.z, v * ca),
                su: scale(tang, rho),
                sv: madd(scale(radial, sa), f.z, ca),
                suu: scale(radial, -rho),
                suv: scale(tang, sa),
                svv: z3,
            }
        }
        Surf::Sphere { f, r } => {
            let (sn, cs) = sincos(u);
            let (sv_, cv) = sincos(v);
            let y = f.y();
            let radial = madd(scale(f.x, cs), y, sn);
            let tang = madd(scale(f.x, -sn), y, cs);
            SD {
                p: madd(madd(f.o, radial, r * cv), f.z, r * sv_),
                su: scale(tang, r * cv),
                sv: madd(scale(radial, -r * sv_), f.z, r * cv),
                suu: scale(radial, -r * cv),
                suv: scale(tang, -r * sv_),
                svv: madd(scale(radial, -r * cv), f.z, -r * sv_),
            }
        }
        Surf::Torus { f, big, r } => {
            let (sn, cs) = sincos(u);
            let (sv_, cv) = sincos(v);
            let y = f.y();
            let radial = madd(scale(f.x, cs), y, sn);
            let tang = madd(scale(f.x, -sn), y, cs);
            let rho = big + r * cv;
            SD {
                p: madd(madd(f.o, radial, rho), f.z, r * sv_),
                su: scale(tang, rho),
                sv: madd(scale(radial, -r * sv_), f.z, r * cv),
                suu: scale(radial, -rho),
                suv: scale(tang, -r * sv_),
                svv: madd(scale(radial, -r * cv), f.z, -r * sv_),
            }
        }
        Surf::Nurbs(h) => {
            let [u, v] = wrapped(g, h, [u, v]);
            nurbs_surf(g, h, u, v)
        }
        Surf::Extrusion { c, d } => {
            let k = curve(g, *c, u);
            SD { p: madd(k.p, *d, v), su: k.d1, sv: *d, suu: k.d2, suv: z3, svv: z3 }
        }
        Surf::Revolution { c, o, a } => {
            let k = curve(g, *c, v);
            let w = rot3(*a, sub(k.p, *o), u);
            let d1 = rot3(*a, k.d1, u);
            let d2 = rot3(*a, k.d2, u);
            SD { p: add(*o, w[0]), su: w[1], sv: d1[0], suu: w[2], suv: d1[1], svv: d2[0] }
        }
        Surf::Offset { s: b, d } => {
            let off = |u: f64, v: f64| -> [V3; 3] {
                let e = surf(g, *b, u, v);
                let n = normal(&e);
                let l = len(n);
                if l == 0.0 {
                    return [e.p, e.su, e.sv];
                }
                let nh = scale(n, 1.0 / l);
                let nu = add(cross(e.suu, e.sv), cross(e.su, e.suv));
                let nv = add(cross(e.suv, e.sv), cross(e.su, e.svv));
                let dn = |x: V3| scale(sub(x, scale(nh, dot(nh, x))), 1.0 / l);
                [madd(e.p, nh, *d), madd(e.su, dn(nu), *d), madd(e.sv, dn(nv), *d)]
            };
            let h = 1e-6;
            let c0 = off(u, v);
            let (a, b2) = (off(u + h, v), off(u - h, v));
            let (c, e) = (off(u, v + h), off(u, v - h));
            let k = 0.5 / h;
            SD {
                p: c0[0],
                su: c0[1],
                sv: c0[2],
                suu: scale(sub(a[1], b2[1]), k),
                suv: scale(sub(c[1], e[1]), k),
                svv: scale(sub(c[2], e[2]), k),
            }
        }
    }
}

/// Unnormalised normal Su x Sv, with the limit at a degenerate point (e.g. a pole).
pub fn normal(e: &SD) -> V3 {
    let n = cross(e.su, e.sv);
    let scl = len(e.su) + len(e.sv) + len(e.p) * 1e-3 + 1e-300;
    if len(n) > 1e-12 * scl * scl {
        return n;
    }
    if len(e.su) < len(e.sv) {
        cross(e.suv, e.sv)
    } else {
        cross(e.su, e.suv)
    }
}

/// Period of the surface in u and v (0 = not periodic).
/// The (u, v) range a surface is defined on (unbounded where it is not limited).
pub fn surf_range(g: &Geo, s: u32) -> [f64; 4] {
    match &g.surfs[s as usize] {
        Surf::Sphere { .. } => [-f64::INFINITY, f64::INFINITY, -0.5 * PI, 0.5 * PI],
        Surf::Nurbs(h) => {
            let (a, b) = (g.domain(h, 0), g.domain(h, 1));
            [a[0], a[1], b[0], b[1]]
        }
        Surf::Offset { s: b, .. } => surf_range(g, *b),
        _ => [-f64::INFINITY, f64::INFINITY, -f64::INFINITY, f64::INFINITY],
    }
}

pub fn periods(g: &Geo, s: u32) -> [f64; 2] {
    match &g.surfs[s as usize] {
        Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Revolution { .. } => [TAU, 0.0],
        Surf::Torus { .. } => [TAU, TAU],
        Surf::Offset { s: b, .. } => periods(g, *b),
        Surf::Nurbs(h) => {
            let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
            [if h.closed & 1 != 0 { du[1] - du[0] } else { 0.0 }, if h.closed & 2 != 0 { dv[1] - dv[0] } else { 0.0 }]
        }
        Surf::Extrusion { c, .. } => {
            // a closed profile curve makes the extrusion periodic in u
            let d = curve_domain(g, *c);
            match &g.curves[*c as usize] {
                Curve::Conic { .. } => [TAU, 0.0],
                Curve::Nurbs(_) if dist(curve_pt(g, *c, d[0]), curve_pt(g, *c, d[1])) < 1e-9 => [d[1] - d[0], 0.0],
                _ => [0.0, 0.0],
            }
        }
        _ => [0.0, 0.0],
    }
}

/// x mod p into [0, p).
pub fn rem(x: f64, p: f64) -> f64 {
    let r = x - p * floor(x / p);
    if r >= p { 0.0 } else { r }
}

/// Parameters (u, v) of a point on (or near) surface s. Closed form for analytic
/// surfaces; Newton from `hint` (or a global search) otherwise. Returns (u, v, distance).
pub fn invert(g: &Geo, s: u32, p: V3, hint: Option<V2>, box_: [f64; 4]) -> (f64, f64, f64) {
    let (u, v) = match &g.surfs[s as usize] {
        Surf::Plane { f } => {
            let l = f.to_local(p);
            (l[0], l[1])
        }
        Surf::Cyl { f, .. } => {
            let l = f.to_local(p);
            (atan2(l[1], l[0]), l[2])
        }
        Surf::Cone { f, r, a } => {
            // two nappes: radial factor r + v sin a may be negative (u shifted by pi)
            let l = f.to_local(p);
            let rho = sqrt(l[0] * l[0] + l[1] * l[1]);
            let (sa, ca) = sincos(*a);
            let u = atan2(l[1], l[0]);
            let c1 = (u, (rho - r) * sa + l[2] * ca);
            let c2 = (u + PI, (-rho - r) * sa + l[2] * ca);
            pick(g, s, p, hint, c1, c2)
        }
        Surf::Sphere { f, .. } => {
            let l = f.to_local(p);
            (atan2(l[1], l[0]), atan2(l[2], sqrt(l[0] * l[0] + l[1] * l[1])))
        }
        Surf::Torus { f, big, r } => {
            let l = f.to_local(p);
            let rho = sqrt(l[0] * l[0] + l[1] * l[1]);
            let u = atan2(l[1], l[0]);
            let c1 = (u, atan2(l[2], rho - big));
            if r <= big {
                c1
            } else {
                // spindle (lemon) torus: the inner part has R + r cos v < 0
                pick(g, s, p, hint, c1, (u + PI, atan2(l[2], -rho - big)))
            }
        }
        Surf::Extrusion { c, d } if hint.is_none() => {
            // project along the direction onto the profile: 1D search on the curve
            let dm = curve_domain(g, *c);
            let dm = if dm[1] - dm[0] > 1e6 { [-1e3, 1e3] } else { dm };
            let o = curve_pt(g, *c, dm[0]);
            let q = madd(p, *d, -dot(sub(p, o), *d));
            let (t, _) = project_curve(g, *c, dm[0], dm[1], q);
            let k = curve(g, *c, t);
            let w = sub(p, k.p);
            let v = dot(w, *d);
            // that is the foot when the profile is square to the direction. What is left of
            // the way to p then runs square to the profile; where it does not, the profile is
            // slanted, and what counts is its distance from p seen along the direction
            let left = madd(w, *d, -v);
            if abs(dot(left, k.d1)) <= 1e-6 * len(left) * len(k.d1) + 1e-12 { (t, v) } else { let x = slanted_foot(g, s, *c, *d, dm, p); (x[0], x[1]) }
        }
        Surf::Revolution { c, o, a } if hint.is_none() => {
            // match height and radius on the profile, then the angle
            let dm = curve_domain(g, *c);
            let dm = if dm[1] - dm[0] > 1e6 { [-1e3, 1e3] } else { dm };
            let hr = |x: V3| -> V2 { let w = sub(x, *o); let h = dot(w, *a); [h, len(madd(w, *a, -h))] };
            let target = hr(p);
            let f = |t: f64| -> f64 { let z = hr(curve_pt(g, *c, t)); (z[0] - target[0]) * (z[0] - target[0]) + (z[1] - target[1]) * (z[1] - target[1]) };
            let mut best = (dm[0], f64::MAX);
            for i in 0..64 + 1 {
                let t = dm[0] + (dm[1] - dm[0]) * i as f64 / 64.0;
                let v = f(t);
                if v < best.1 {
                    best = (t, v);
                }
            }
            // golden-section refinement around the best sample
            let h = (dm[1] - dm[0]) / 64.0;
            let (mut lo, mut hi) = (max(dm[0], best.0 - h), min(dm[1], best.0 + h));
            for _ in 0..80 {
                let m1 = lo + (hi - lo) * 0.381966;
                let m2 = lo + (hi - lo) * 0.618034;
                if f(m1) < f(m2) { hi = m2 } else { lo = m1 }
            }
            let t = 0.5 * (lo + hi);
            let base = sub(curve_pt(g, *c, t), *o);
            let b = madd(base, *a, -dot(base, *a));
            let w = sub(p, *o);
            let pw = madd(w, *a, -dot(w, *a));
            let ang = atan2(dot(cross(b, pw), *a), dot(b, pw));
            let r = newton_uv(g, s, [ang, t], p);
            (r.0, r.1)
        }
        _ => {
            let r = match hint {
                Some(h) => newton_uv(g, s, h, p),
                None => {
                    let q = project_surf(g, s, box_, p);
                    (q.0, q.1)
                }
            };
            return (r.0, r.1, dist(point(g, s, r.0, r.1), p));
        }
    };
    (u, v, dist(point(g, s, u, v), p))
}

/// Of two exact parameter candidates, the one on the surface; if both are, the one
/// nearest the hint (periodic directions compared modulo their period).
fn pick(g: &Geo, s: u32, p: V3, hint: Option<V2>, a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let (da, db) = (dist(point(g, s, a.0, a.1), p), dist(point(g, s, b.0, b.1), p));
    let tol = 1e-9 * (1.0 + len(p));
    if da > db + tol {
        return b;
    }
    if db > da + tol {
        return a;
    }
    if let Some(h) = hint {
        let per = periods(g, s);
        let d = |c: (f64, f64)| -> f64 {
            let mut x = [c.0 - h[0], c.1 - h[1]];
            for k in 0..2 {
                if per[k] > 0.0 {
                    x[k] -= per[k] * round(x[k] / per[k]);
                }
            }
            abs(x[0]) + abs(x[1])
        };
        if d(b) < d(a) {
            return b;
        }
    }
    a
}

/// The NURBS whose parameters a surface uses: itself, or the base of an offset (an
/// offset shares its base's parameters, domain included).
pub fn param_nurbs(g: &Geo, s: u32) -> Option<&Nurbs> {
    match &g.surfs[s as usize] {
        Surf::Nurbs(h) => Some(h),
        Surf::Offset { s: b, .. } => param_nurbs(g, *b),
        _ => None,
    }
}

/// A step towards the surface point nearest to a point q.
struct FootStep {
    /// gradient of half the squared distance, by u and by v
    fu: f64,
    fv: f64,
    /// its second derivatives, by u twice and by v twice
    a: f64,
    c: f64,
    /// what to take off u and v
    du: f64,
    dv: f64,
}

/// Newton's step from the surface point e, or a gradient step where that would not lead to
/// a minimum; None where the surface has no extent.
fn foot_step(e: &SD, q: V3) -> Option<FootStep> {
    let w = sub(e.p, q);
    let (fu, fv) = (dot(w, e.su), dot(w, e.sv));
    let a = dot(e.su, e.su) + dot(w, e.suu);
    let b = dot(e.su, e.sv) + dot(w, e.suv);
    let c = dot(e.sv, e.sv) + dot(w, e.svv);
    let det = a * c - b * b;
    let (du, dv) = if det > 1e-30 * (a * a + c * c) && a > 0.0 {
        ((c * fu - b * fv) / det, (a * fv - b * fu) / det)
    } else {
        let gg = dot(e.su, e.su) + dot(e.sv, e.sv);
        if gg <= 0.0 {
            return None;
        }
        (fu / gg, fv / gg)
    };
    Some(FootStep { fu, fv, a, c, du, dv })
}

/// Local Newton projection from a starting (u, v). Directions with a bounded domain
/// (NURBS, closed-form surfaces' natural limits excepted) are clamped to it; periodic
/// directions are not.
pub fn newton_uv(g: &Geo, s: u32, uv: V2, q: V3) -> (f64, f64) {
    newton_uv_ext(g, s, uv, q, 0.0)
}

/// As `newton_uv`, on a B-spline extended past its domain by `ext` times its span
/// (the end spans' own polynomials continued).
pub fn newton_uv_ext(g: &Geo, s: u32, uv: V2, q: V3, ext: f64) -> (f64, f64) {
    let per = periods(g, s);
    let lim: Option<[[f64; 2]; 2]> = param_nurbs(g, s).map(|h| [g.domain(h, 0), g.domain(h, 1)].map(|d| {
        let x = ext * (d[1] - d[0]);
        [d[0] - x, d[1] + x]
    }));
    let (mut u, mut v) = (uv[0], uv[1]);
    for _ in 0..16 {
        let Some(FootStep { fu, fv, a, c, du, dv }) = foot_step(&surf(g, s, u, v), q) else { break };
        // projected Newton: a parameter the step would take past a side of a bounded
        // domain stays at that side, and the other is solved alone (1D Newton); the
        // nearest point is then on the side, where the step taken goes to zero
        let (u0, v0) = (u, v);
        let (mut du, mut dv) = (du, dv);
        if let Some(l) = lim {
            let out = |x: f64, k: usize| per[k] == 0.0 && (x < l[k][0] || x > l[k][1]);
            match (out(u - du, 0), out(v - dv, 1)) {
                (true, false) if c > 0.0 => dv = fv / c,
                (false, true) if a > 0.0 => du = fu / a,
                _ => {}
            }
        }
        u -= du;
        v -= dv;
        if let Some(l) = lim {
            if per[0] == 0.0 {
                u = clamp(u, l[0][0], l[0][1]);
            }
            if per[1] == 0.0 {
                v = clamp(v, l[1][0], l[1][1]);
            }
        }
        if abs(u - u0) + abs(v - v0) < 1e-13 * (1.0 + abs(u) + abs(v)) {
            break;
        }
    }
    (u, v)
}

/// Parameter range of a curve's natural domain (NURBS) or a default for analytic ones.
pub fn curve_domain(g: &Geo, c: u32) -> [f64; 2] {
    match &g.curves[c as usize] {
        Curve::Nurbs(h) => g.domain(h, 0),
        Curve::Conic { .. } => [0.0, TAU],
        Curve::Line { .. } => [-1e100, 1e100],
    }
}

/// The point of an extrusion of curve c (over the range r) along d that is nearest to p,
/// whatever the angle between the two: every place where the curve, seen along d, comes
/// nearest to p among its samples is refined, and the best kept.
fn slanted_foot(g: &Geo, s: u32, c: u32, d: V3, r: [f64; 2], p: V3) -> V2 {
    const N: usize = 64;
    let at = |i: usize| r[0] + (r[1] - r[0]) * i as f64 / N as f64;
    let from = |t: f64| { let w = sub(p, curve_pt(g, c, t)); let v = dot(w, d); (len(madd(w, d, -v)), v) };
    let off: Vec<(f64, f64)> = (0..N + 1).map(|i| from(at(i))).collect();
    let mut best = (f64::INFINITY, [r[0], 0.0]);
    for i in 0..N + 1 {
        if (i > 0 && off[i - 1].0 < off[i].0) || (i < N && off[i + 1].0 < off[i].0) {
            continue;
        }
        let (u, v) = newton_uv(g, s, [at(i), off[i].1], p);
        let away = dist(point(g, s, u, v), p);
        if away < best.0 {
            best = (away, [u, v]);
        }
    }
    best.1
}

/// Closest parameter on curve c within [t0, t1] to point q: (t, distance).
pub fn project_curve(g: &Geo, c: u32, t0: f64, t1: f64, q: V3) -> (f64, f64) {
    if let Curve::Line { o, d } = &g.curves[c as usize] {
        let t = clamp(dot(sub(q, *o), *d), t0, t1);
        return (t, dist(madd(*o, *d, t), q));
    }
    // circle or ellipse: exactly. The distance is stationary where
    // (a^2-b^2) sin t cos t - a X sin t + b Y cos t = 0 (X, Y: q in the conic's plane),
    // a quartic in u = tan(t/2); the foot is the nearest of its roots in range, t = PI
    // (u infinite) and the range's ends
    if let Curve::Conic { f, a, b } = &g.curves[c as usize] {
        let w = sub(q, f.o);
        let (x, y) = (*a * dot(w, f.x), *b * dot(w, f.y()));
        let k = a * a - b * b;
        let full = t1 - t0 >= TAU * (1.0 - 1e-12);
        let mut ts = alloc::vec![t0, t1, PI];
        if k == 0.0 {
            // a circle: the stationary points are along q's direction and opposite
            let t = atan2(y, x);
            ts.extend_from_slice(&[t, t + PI]);
        } else {
            ts.extend(poly_roots(&[y, 2.0 * (k - x), 0.0, -2.0 * (k + x), -y]).into_iter().map(|u| 2.0 * atan(u)));
        }
        let (mut bt, mut bd) = (t0, f64::MAX);
        for t in ts {
            // into [t0, t0 + 2 PI): in range when not past t1
            let t = t0 + rem(t - t0, TAU);
            let t = if full || t <= t1 { t } else if t - t1 < t0 + TAU - t { t1 } else { t0 };
            let d = dist(curve_pt(g, c, t), q);
            if d < bd {
                bd = d;
                bt = t;
            }
        }
        return (bt, bd);
    }
    // other curves: the nearest of 32 samples, polished by Newton
    let n_ = 32;
    let (mut bt, mut bd) = (t0, f64::MAX);
    for i in 0..n_ + 1 {
        let t = t0 + (t1 - t0) * i as f64 / n_ as f64;
        let d = dist(curve_pt(g, c, t), q);
        if d < bd {
            bd = d;
            bt = t;
        }
    }
    // (the samples can miss a turn of a long winding one; its control points do not)
    if let Curve::Nurbs(h) = &g.curves[c as usize] {
        if h.n[0] > n_ {
            for (i, _) in nearest_controls(g, h, q) {
                let t = clamp(greville(g, h, 0, i), t0, t1);
                let (t, d) = newton_curve(g, c, t0, t1, q, t, false);
                if d < bd {
                    (bt, bd) = (t, d);
                }
            }
        }
    }
    // over a whole turn of a circle or ellipse, Newton wraps around instead of stopping
    // at the range's ends (a point just before 2*PI is near t = 0 too)
    let full = matches!(g.curves[c as usize], Curve::Conic { .. }) && t1 - t0 >= TAU * (1.0 - 1e-12);
    let (mut t, d) = newton_curve(g, c, t0, t1, q, bt, full);
    // a closed curve met at its start/end: the foot may lie just inside the other end
    if !full && (t == t0 || t == t1) && dist(curve_pt(g, c, t0), curve_pt(g, c, t1)) <= 1e-9 * (1.0 + bd) {
        let (u, e) = newton_curve(g, c, t0, t1, q, t0 + t1 - t, false);
        if e < d {
            t = u;
        }
    }
    let d = dist(curve_pt(g, c, t), q);
    if d < bd { (t, d) } else { (bt, bd) }
}

/// A box holding curve c over [t0, t1] (conservative: a B-spline's control points),
/// None when not known (non-positive weights).
pub fn curve_hull(g: &Geo, c: u32, t0: f64, t1: f64) -> Option<[f64; 6]> {
    let mut b = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
    let mut grow = |p: &[f64]| for k in 0..3 {
        b[k] = b[k].min(p[k]);
        b[k + 3] = b[k + 3].max(p[k]);
    };
    match &g.curves[c as usize] {
        Curve::Line { .. } => {
            grow(&curve_pt(g, c, t0));
            grow(&curve_pt(g, c, t1));
        }
        Curve::Conic { f, a, b: bb } => {
            grow(&curve_pt(g, c, t0));
            grow(&curve_pt(g, c, t1));
            // each coordinate's extremes in range
            let y = f.y();
            for k in 0..3 {
                let base = atan2(bb * y[k], a * f.x[k]);
                for j in -4..4 + 1 {
                    let t = base + PI * j as f64;
                    if t > t0 && t < t1 {
                        grow(&curve_pt(g, c, t));
                    }
                }
            }
        }
        Curve::Nurbs(h) => {
            if h.dim != 3 {
                return None;
            }
            for j in 0..h.n[0] as usize {
                if h.rational && !(g.reals[h.weights() + j] > 0.0) {
                    return None;
                }
                grow(&g.reals[h.cps() + 3 * j..h.cps() + 3 * j + 3]);
            }
        }
    }
    Some(b)
}

pub(crate) fn newton_curve(g: &Geo, c: u32, t0: f64, t1: f64, q: V3, mut t: f64, full: bool) -> (f64, f64) {
    for _ in 0..30 {
        let k = curve(g, c, t);
        let r = sub(k.p, q);
        let f = dot(k.d1, r);
        let df = dot(k.d2, r) + dot(k.d1, k.d1);
        if df.abs() < 1e-300 {
            break;
        }
        let nt = if full { let w = t - f / df - t0; t0 + w - TAU * floor(w / TAU) } else { clamp(t - f / df, t0, t1) };
        if (nt - t).abs() < 1e-15 * (1.0 + t.abs()) {
            t = nt;
            break;
        }
        t = nt;
    }
    (t, dist(curve_pt(g, c, t), q))
}

/// The four control points of a spline in 3D nearest to q: (index, distance).
fn nearest_controls(g: &Geo, h: &Nurbs, q: V3) -> Vec<(usize, f64)> {
    let at = h.cps();
    let mut out: Vec<(usize, f64)> = Vec::with_capacity(5);
    for i in 0..h.ncp() as usize {
        let p = &g.reals[at + 3 * i..at + 3 * i + 3];
        let d = dist([p[0], p[1], p[2]], q);
        if out.len() < 4 || d < out[3].1 {
            out.insert(out.partition_point(|x| x.1 <= d), (i, d));
            out.truncate(4);
        }
    }
    out
}

/// The parameter a spline's control point i of direction k stands for: the mean of the knots
/// it acts between.
fn greville(g: &Geo, h: &Nurbs, k: usize, i: usize) -> f64 {
    let p = h.deg[k] as usize;
    let (knots, _) = if k == 0 { h.knots_u() } else { h.knots_v() };
    if p == 0 { g.reals[knots + i] } else { g.reals[knots + i + 1..knots + i + 1 + p].iter().sum::<f64>() / p as f64 }
}

/// Closest (u, v) on surface s within the box `r` = [u0, u1, v0, v1] to q: (u, v, dist).
/// Grid seeds, then damped Newton from the best few (robust at poles and seams).
pub fn project_surf(g: &Geo, s: u32, r: [f64; 4], q: V3) -> (f64, f64, f64) {
    project_surf_n(g, s, r, q, 12)
}

/// As `project_surf`, with at most `cap` seed samples per direction on a B-spline.
pub fn project_surf_n(g: &Geo, s: u32, r: [f64; 4], q: V3, cap: usize) -> (f64, f64, f64) {
    // a NURBS (or an offset of one) is sampled over its own domain at most
    // (extrapolation is meaningless)
    let r = match param_nurbs(g, s) {
        Some(h) => {
            let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
            let c = |a: f64, b: [f64; 2]| a.clamp(b[0], b[1]);
            let r2 = [c(r[0], du), c(r[1], du), c(r[2], dv), c(r[3], dv)];
            if r2[1] > r2[0] && r2[3] > r2[2] { r2 } else { [du[0], du[1], dv[0], dv[1]] }
        }
        _ => r,
    };
    // samples: 12 per direction, or two per knot span of a long B-spline (a seed must
    // land on the right turn of a helical sweep)
    let (nu, nv) = match param_nurbs(g, s) {
        Some(h) => ((2 * (h.n[0] as usize - h.deg[0] as usize) + 2).clamp(12, cap.max(12)), (2 * (h.n[1] as usize - h.deg[1] as usize) + 2).clamp(12, cap.max(12))),
        _ => (12, 12),
    };
    let mut seeds: [(f64, f64, f64); 4] = [(0.0, 0.0, f64::MAX); 4];
    for i in 0..nu + 1 {
        for j in 0..nv + 1 {
            let u = r[0] + (r[1] - r[0]) * i as f64 / nu as f64;
            let v = r[2] + (r[3] - r[2]) * j as f64 / nv as f64;
            let d = dist(point(g, s, u, v), q);
            if d < seeds[3].2 {
                // insertion into the 4 best seeds
                let mut k = 3;
                while k > 0 && seeds[k - 1].2 > d {
                    seeds[k] = seeds[k - 1];
                    k -= 1;
                }
                seeds[k] = (u, v, d);
            }
        }
    }
    // a grid coarser than the spline can miss the turn of a winding surface (a thread) q is
    // at: the control points follow the surface, so the nearest of them say where to look too
    let mut near: Vec<(f64, f64, f64)> = Vec::new();
    if let Some(h) = param_nurbs(g, s).filter(|h| h.n[0] as usize > nu || h.n[1] as usize > nv) {
        for (i, away) in nearest_controls(g, h, q) {
            let at = [i / h.n[1] as usize, i % h.n[1] as usize];
            near.push((greville(g, h, 0, at[0]).clamp(r[0], r[1]), greville(g, h, 1, at[1]).clamp(r[2], r[3]), away));
        }
    }
    let per = periods(g, s);
    let (hu, hv) = ((r[1] - r[0]) / nu as f64, (r[3] - r[2]) / nv as f64);
    let mut best = seeds[0];
    for sd in seeds.into_iter().chain(near) {
        if sd.2 == f64::MAX {
            continue;
        }
        let (mut u, mut v) = (sd.0, sd.1);
        for _ in 0..50 {
            let Some(FootStep { mut du, mut dv, .. }) = foot_step(&surf(g, s, u, v), q) else { break };
            // damping: at most one grid cell per step
            let k = max(abs(du) / hu.max(1e-300), abs(dv) / hv.max(1e-300));
            if k > 1.0 {
                du /= k;
                dv /= k;
            }
            let nu = if per[0] > 0.0 { u - du } else { clamp(u - du, r[0], r[1]) };
            let nv = if per[1] > 0.0 { v - dv } else { clamp(v - dv, r[2], r[3]) };
            let done = (nu - u).abs() + (nv - v).abs() < 1e-15 * (1.0 + u.abs() + v.abs());
            u = nu;
            v = nv;
            if done {
                break;
            }
        }
        let d = dist(point(g, s, u, v), q);
        if d < best.2 {
            best = (u, v, d);
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Geo;

    /// Central differences of point/first derivatives agree with analytic derivatives.
    fn check_surf(g: &Geo, s: u32, u: f64, v: f64) {
        let h = 1e-5;
        let e = surf(g, s, u, v);
        let (a, b) = (surf(g, s, u + h, v), surf(g, s, u - h, v));
        let (c, d) = (surf(g, s, u, v + h), surf(g, s, u, v - h));
        let k = 0.5 / h;
        let err = |x: V3, y: V3| dist(x, y) / (1.0 + len(y));
        let worst = [
            err(scale(sub(a.p, b.p), k), e.su),
            err(scale(sub(c.p, d.p), k), e.sv),
            err(scale(sub(a.su, b.su), k), e.suu),
            err(scale(sub(c.su, d.su), k), e.suv),
            err(scale(sub(c.sv, d.sv), k), e.svv),
        ];
        for (i, w) in worst.iter().enumerate() {
            assert!(*w < 1e-6, "surface {} deriv {} err {}", s, i, w);
        }
    }

    /// A projection onto an offset of a closed NURBS from an unbounded search box stays
    /// in the base's domain (sampled there, not over the box: a parameter far out in a
    /// periodic direction keeps only ~1e-8 of its precision).
    #[test]
    fn offset_of_closed_nurbs_projects_inside_its_domain() {
        let mut g = Geo::default();
        let sq = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [1.0, 1.0]];
        let cps: Vec<V3> = sq.iter().flat_map(|c| [[c[0], c[1], 0.0], [c[0], c[1], 1.0]]).collect();
        let b = g.nurbs_surf([1, 1], [5, 2], &cps, None, &[0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0], &[0.0, 0.0, 1.0, 1.0]).unwrap();
        assert_eq!(periods(&g, b), [1.0, 0.0]);
        let s = g.offset(b, 0.1).unwrap();
        let p = [-1.5, 0.3, 0.4];
        let (u, v, d) = invert(&g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
        assert!((0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v), "u {} v {}", u, v);
        let foot = point(&g, s, u, v);
        assert!(abs(foot[1] - 0.3) < 1e-12 && abs(foot[2] - 0.4) < 1e-12 && abs(d - abs(-1.5 - foot[0])) < 1e-12, "{:?} {}", foot, d);
    }

    #[test]
    fn analytic_and_nurbs_derivatives() {
        let mut g = Geo::default();
        let f = Frame::new([1.0, 2.0, 3.0], [0.3, -0.4, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
        let mut ss = alloc::vec![
            g.plane(f).unwrap(),
            g.cylinder(f, 2.0).unwrap(),
            g.cone(f, 1.5, 0.4).unwrap(),
            g.sphere(f, 3.0).unwrap(),
            g.torus(f, 5.0, 1.2).unwrap(),
        ];
        // rational biquadratic patch (quarter cylinder x line) with nonuniform knots
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let cps = [[1.0, 0.0, 0.0], [1.0, 0.0, 1.0], [1.0, 0.0, 2.5], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [1.0, 1.0, 2.5], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0], [0.0, 1.0, 2.5]];
        let ws = [1.0, 1.0, 1.0, w, w, w, 1.0, 1.0, 1.0];
        ss.push(g.nurbs_surf([2, 2], [3, 3], &cps, Some(&ws), &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap());
        let c = g.bezier_curve(&[[2.0, 0.0, 0.0], [3.0, 0.0, 1.0], [2.5, 0.0, 2.0]], Some(&[1.0, 2.0, 1.0])).unwrap();
        ss.push(g.extrusion(c, [0.0, 1.0, 1.0]).unwrap());
        ss.push(g.revolution(c, [0.0; 3], [0.0, 0.0, 1.0]).unwrap());
        let base = ss[3];
        ss.push(g.offset(base, 0.5).unwrap());
        for &s in &ss {
            for (u, v) in [(0.3, 0.2), (0.7, 0.6), (0.1, 0.9)] {
                check_surf(&g, s, u, v);
            }
        }
        // the rational patch is a true quarter cylinder of radius 1 about z
        let e = surf(&g, ss[5], 0.37, 0.5);
        assert!((len([e.p[0], e.p[1], 0.0]) - 1.0).abs() < 1e-14);
        // sphere point lies on the sphere, offset sphere at radius 3.5
        let e = surf(&g, ss[3], 1.0, 0.5);
        assert!((dist(e.p, f.o) - 3.0).abs() < 1e-14);
        let e = surf(&g, ss[8], 1.0, 0.5);
        assert!((dist(e.p, f.o) - 3.5).abs() < 1e-12);
        // pole normal of the sphere is along the axis
        let e = surf(&g, ss[3], 0.4, HALF_PI);
        let n = unit(normal(&e), 0.0).unwrap();
        assert!(dist(n, f.z) < 1e-12 || dist(n, scale(f.z, -1.0)) < 1e-12);
    }

    #[test]
    fn nurbs_curve_partition_and_projection() {
        let mut g = Geo::default();
        // clamped cubic with interior knots of multiplicity 1 and 3 (C0 joint)
        let pts: alloc::vec::Vec<V3> = (0..7).map(|i| [i as f64, ((i * 7) % 5) as f64, 0.0]).collect();
        let c = g.nurbs_curve(3, &pts, None, &[0.0, 0.0, 0.0, 0.0, 0.3, 0.6, 0.6, 1.0, 1.0, 1.0, 1.0]).unwrap();
        // partition of unity via the basis
        let crate::geom::Curve::Nurbs(h) = g.curves[c as usize] else { panic!() };
        let u = &g.reals[h.off as usize..h.off as usize + 11];
        for t in [0.0, 0.1, 0.3, 0.45, 0.6, 0.99, 1.0] {
            let i = span(u, 7, 3, t);
            let mut b = [[0.0; MAXP]; 3];
            basis(u, i, 3, t, 2, &mut b);
            let s: f64 = b[0][..4].iter().sum();
            let s1: f64 = b[1][..4].iter().sum();
            assert!((s - 1.0).abs() < 1e-14 && s1.abs() < 1e-12, "t {} sum {} {}", t, s, s1);
        }
        assert_eq!(curve_pt(&g, c, 0.0), pts[0]);
        assert!(dist(curve_pt(&g, c, 1.0), pts[6]) < 1e-14);
        // derivative check
        let h = 1e-6;
        for t in [0.1, 0.4, 0.8] {
            let k = curve(&g, c, t);
            let d = scale(sub(curve_pt(&g, c, t + h), curve_pt(&g, c, t - h)), 0.5 / h);
            assert!(dist(d, k.d1) < 1e-6 * len(k.d1));
        }
        // projection recovers a parameter
        let q = add(curve_pt(&g, c, 0.42), [0.0, 0.0, 0.5]);
        let (t, d) = project_curve(&g, c, 0.0, 1.0, q);
        assert!((t - 0.42).abs() < 1e-9 && (d - 0.5).abs() < 1e-12, "{} {}", t, d);
        // surface projection on a torus
        let to = g.torus(Frame::WORLD, 5.0, 1.0).unwrap();
        let q = add(point(&g, to, 0.8, 1.1), scale(unit(normal(&surf(&g, to, 0.8, 1.1)), 0.0).unwrap(), 0.25));
        let (u, v, d) = project_surf(&g, to, [0.0, TAU, 0.0, TAU], q);
        assert!((u - 0.8).abs() < 1e-9 && (v - 1.1).abs() < 1e-9 && (d - 0.25).abs() < 1e-12);
    }
}
