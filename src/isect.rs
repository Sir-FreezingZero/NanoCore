//! The intersection engine: curve/surface, curve/curve and surface/surface.
//!
//! One idea serves every case: a surface is turned into a signed distance function
//! F(p) (closed form for plane, cylinder, cone, sphere and torus, |grad F| = 1; by
//! projection with a sign from the normal for every other surface), and an intersection
//! becomes the zero set of F composed with the other entity's parameterisation:
//!   curve/surface   roots of F(C(t)) on [t0, t1]
//!   surface/surface zero contour of F_Q(S_P(u, v)) over a box of P's parameters
//! Tangential contacts (double roots) are found as minima of |F| that reach zero.
//!
//! Surface pairs with an exact answer get exact curves: plane/plane (line), coaxial
//! surfaces of revolution incl. plane-quadric perpendicular, sphere/sphere and
//! plane/sphere (circles, by intersecting meridians in the half plane), parallel
//! cylinders and plane/cylinder (lines, ellipse). Everything else is traced (predictor-
//! corrector on the contour) and fitted by a cubic B-spline whose deviation is measured.

use crate::err::R;
use crate::eval;
use crate::geom::{Curve, Geo, Surf};
use crate::math::*;
use alloc::vec::Vec;

// ------------------------------------------------------------------ distance functions

/// Signed distance and unit gradient of an analytic surface; None for other surfaces.
pub fn implicit(g: &Geo, s: u32, p: V3) -> Option<(f64, V3)> {
    let radial = |f: &Frame, l: V3| -> (f64, V3) {
        let rho = sqrt(l[0] * l[0] + l[1] * l[1]);
        let d = if rho > 1e-300 { f.dir_world([l[0] / rho, l[1] / rho, 0.0]) } else { f.x };
        (rho, d)
    };
    Some(match &g.surfs[s as usize] {
        Surf::Plane { f } => (f.to_local(p)[2], f.z),
        Surf::Cyl { f, r } => {
            let (rho, d) = radial(f, f.to_local(p));
            (rho - r, d)
        }
        Surf::Cone { f, r, a } => {
            // both nappes: the nearer generatrix line in the half plane
            let l = f.to_local(p);
            let (rho, d) = radial(f, l);
            let (sa, ca) = sincos(*a);
            // f1 on the side of the apex plane that holds the base circle (h = 0,
            // rho = r), -f2 beyond it: both agree on the apex plane, so F is continuous
            let f1 = (rho - r) * ca - l[2] * sa;
            let main = if *r == 0.0 || sa == 0.0 { l[2] * ca >= 0.0 || sa == 0.0 } else { (l[2] + r * ca / sa) * sa > 0.0 };
            if main { (f1, sub(scale(d, ca), scale(f.z, sa))) } else { ((rho + r) * ca + l[2] * sa, add(scale(d, ca), scale(f.z, sa))) }
        }
        Surf::Sphere { f, r } => {
            let q = sub(p, f.o);
            let l = len(q);
            (l - r, if l > 1e-300 { scale(q, 1.0 / l) } else { f.z })
        }
        Surf::Torus { f, big, r } => {
            let l = f.to_local(p);
            let (rho, d) = radial(f, l);
            let (a, b) = (rho - big, l[2]);
            let m = sqrt(a * a + b * b);
            let gdir = if m > 1e-300 { add(scale(d, a / m), scale(f.z, b / m)) } else { d };
            (m - r, gdir)
        }
        _ => return None,
    })
}

/// Signed distance of p from any surface (projection for non-analytic ones; `hint`
/// carries the last foot point for continuity) and its gradient.
pub fn fval(g: &Geo, s: u32, p: V3, hint: &mut Option<V2>) -> (f64, V3) {
    if let Some(r) = implicit(g, s, p) {
        return r;
    }
    let (u, v, _) = eval::invert(g, s, p, *hint, [-1e9, 1e9, -1e9, 1e9]);
    let (u, v) = eval::newton_uv(g, s, [u, v], p);
    *hint = Some([u, v]);
    let e = eval::surf(g, s, u, v);
    let n = unit(eval::normal(&e), 1e-300).unwrap_or([0.0, 0.0, 1.0]);
    let w = sub(p, e.p);
    let d = dot(w, n);
    // a foot clamped to the domain boundary leaves a tangential residual: the point is
    // beyond the (bounded) surface. A B-spline continues past its sides (its end spans'
    // polynomials): the distance to that continuation keeps the function smooth, so a
    // crossing near a side is not lost in the jump of a clamped foot's sign. Beyond
    // that, the full distance.
    let tg = len(madd(w, n, -d));
    let off = |w: V3, n: V3, d: f64| len(madd(w, n, -d)) > 1e-6 * abs(d) + 1e-12 * (1.0 + len(p));
    if tg > 1e-6 * abs(d) + 1e-12 * (1.0 + len(p)) {
        if eval::param_nurbs(g, s).is_some() {
            let (u2, v2) = eval::newton_uv_ext(g, s, [u, v], p, 0.15);
            let e2 = eval::surf(g, s, u2, v2);
            if let Some(n2) = unit(eval::normal(&e2), 1e-300) {
                let w2 = sub(p, e2.p);
                let d2 = dot(w2, n2);
                if !off(w2, n2, d2) {
                    return (d2, n2);
                }
            }
        }
        return (if d < 0.0 { -len(w) } else { len(w) }, n);
    }
    (d, n)
}

// ------------------------------------------------------------------ 1D roots

/// Roots of a scalar function on [t0, t1] from `n` samples: sign changes refined by
/// Root of h in [a, b] with h(a) = fa, h(b) = fb of opposite signs: Illinois regula falsi
/// with a bisection fallback.
fn bracket(h: &mut dyn FnMut(f64) -> f64, mut a: f64, mut b: f64, mut fa: f64, mut fb: f64, eps: f64) -> f64 {
    let mut side = 0i32;
    for _ in 0..100 {
        let mut m = (a * fb - b * fa) / (fb - fa);
        if !(m > a && m < b) && !(m > b && m < a) {
            m = 0.5 * (a + b);
        }
        let fm = h(m);
        if fm * fb < 0.0 {
            a = b;
            fa = fb;
            side = 0;
        } else {
            if side == 1 {
                fa *= 0.5;
            }
            side = 1;
        }
        b = m;
        fb = fm;
        if fm == 0.0 || abs(b - a) < eps {
            break;
        }
    }
    b
}

/// safeguarded secant/bisection, plus tangential (double) roots where a local minimum of
/// |h| reaches `tol`. Returns (t, tangent).
pub fn roots(h: &mut dyn FnMut(f64) -> f64, t0: f64, t1: f64, n: usize, tol: f64) -> Vec<(f64, bool)> {
    let n = n.max(2);
    let ts: Vec<f64> = crate::math::spread(t0, t1, n);
    let hs: Vec<f64> = ts.iter().map(|&t| h(t)).collect();
    let mut out: Vec<(f64, bool)> = Vec::new();
    let eps = 1e-15 * (1.0 + abs(t0) + abs(t1));
    for i in 0..n {
        let (a, fa, fb) = (ts[i], hs[i], hs[i + 1]);
        if fa == 0.0 {
            // an exact zero sample: tangential if the neighbours agree in sign, unless h
            // clearly goes through zero here: then another crossing hides before one of them
            out.push((a, i > 0 && hs[i - 1] * fb > 0.0));
            let d = 1e-4 * (ts[i + 1] - a);
            let r = h(a + d);
            let l = if i > 0 { h(a - d) } else { -r };
            if l * r < 0.0 && abs(l).min(abs(r)) > 1e-3 * tol {
                if r * fb < 0.0 {
                    out.push((bracket(h, a + d, ts[i + 1], r, fb, eps), false));
                }
                if i > 0 && l * hs[i - 1] < 0.0 {
                    out.push((bracket(h, ts[i - 1], a - d, hs[i - 1], l, eps), false));
                }
                if let Some(x) = out.iter_mut().find(|x| x.0 == a) {
                    x.1 = false;
                }
            }
            continue;
        }
        if fa * fb < 0.0 {
            out.push((bracket(h, ts[i], ts[i + 1], fa, fb, eps), false));
        }
    }
    // valleys of |h| without a sign change (end samples too: a contact can lie before
    // the second sample): golden-section on h towards zero (signed: a valley dipping
    // through zero between two samples is two simple crossings)
    for i in 0..n + 1 {
        let (il, ir) = (i.saturating_sub(1), (i + 1).min(n));
        if hs[i] == 0.0 || abs(hs[i]) > abs(hs[il]) || abs(hs[i]) > abs(hs[ir]) || hs[il] * hs[i] <= 0.0 || hs[ir] * hs[i] <= 0.0 {
            continue;
        }
        let sg = if hs[i] < 0.0 { -1.0 } else { 1.0 };
        // at an end sample: only where |h| still falls going inwards
        if (i == 0 || i == n) && {
            let dt = 1e-6 * (ts[ir] - ts[il]);
            sg * h(if i == 0 { t0 + dt } else { t1 - dt }) >= sg * hs[i]
        } {
            continue;
        }
        let (mut a, mut b) = (ts[il], ts[ir]);
        let (mut fa, mut fb) = (sg * hs[il], sg * hs[ir]);
        const R: f64 = 0.618_033_988_749_894_8;
        let (mut c, mut d) = (b - R * (b - a), a + R * (b - a));
        let (mut fc, mut fd) = (sg * h(c), sg * h(d));
        let mut clear = false;
        for _ in 0..120 {
            if fc < fd {
                b = d;
                fb = fd;
                d = c;
                fd = fc;
                c = b - R * (b - a);
                fc = sg * h(c);
            } else {
                a = c;
                fa = fc;
                c = d;
                fc = fd;
                d = a + R * (b - a);
                fd = sg * h(d);
            }
            if b - a < eps {
                break;
            }
            // the valley (convex this close in) stays above the tolerance: outside
            // [c, d] it lies over the secant through c and d, inside it over the secants
            // through a, c and through d, b
            let sec = |x0: f64, f0: f64, x1: f64, f1: f64, x: f64| f0 + (f1 - f0) / (x1 - x0) * (x - x0);
            let lo = sec(c, fc, d, fd, a).min(sec(c, fc, d, fd, b)).min(fc).min(fd);
            let mid = if a < c && d < b { fc.min(sec(a, fa, c, fc, d)).max(fd.min(sec(d, fd, b, fb, c))) } else { fc.min(fd) };
            if lo.min(mid) > 2.0 * tol {
                clear = true;
                break;
            }
        }
        if clear {
            continue;
        }
        let mut m = 0.5 * (a + b);
        // at an end sample, only a contact strictly inside the range
        let span = ts[ir] - ts[il];
        if (i == 0 && m - t0 <= 1e-9 * span) || (i == n && t1 - m <= 1e-9 * span) {
            continue;
        }
        let hm = h(m);
        if sg * hm < -tol {
            out.push((bracket(h, ts[il], m, hs[il], hm, eps), false));
            out.push((bracket(h, m, ts[ir], hm, hs[ir], eps), false));
            continue;
        }
        // |h| is flat at a double root: polish with Newton on h' (central differences
        // are exact for the local quadratic)
        let dl = 1e-4 * span;
        for _ in 0..6 {
            let (hp, h0, hm) = (h(m + dl), h(m), h(m - dl));
            let d1 = (hp - hm) / (2.0 * dl);
            let d2 = (hp - 2.0 * h0 + hm) / (dl * dl);
            if abs(d2) < 1e-300 {
                break;
            }
            let step = d1 / d2;
            // only while it helps (one side may be a kink, e.g. a bounded surface's edge)
            if !(abs(step) < 2.0 * dl.max(abs(b - a))) || abs(h(m - step)) > abs(h0).max(1e-6 * tol) {
                break;
            }
            m -= step;
            if abs(step) < 1e-15 * (1.0 + abs(m)) {
                break;
            }
        }
        if abs(h(m)) <= tol && m >= t0 && m <= t1 {
            out.push((m, true));
        }
    }
    if hs[n] == 0.0 {
        out.push((ts[n], false));
        let d = 1e-4 * (ts[n] - ts[n - 1]);
        let l = h(ts[n] - d);
        if l * hs[n - 1] < 0.0 && abs(l) > 1e-3 * tol {
            out.push((bracket(h, ts[n - 1], ts[n] - d, hs[n - 1], l, eps), false));
        }
    }
    crate::math::sort_by(&mut out, |x, y| x.0 < y.0);
    // a root found twice (on a sample boundary) or a tangent root next to a crossing
    let mut res: Vec<(f64, bool)> = Vec::new();
    for r in out {
        match res.last_mut() {
            Some(l) if abs(l.0 - r.0) < 1e-9 * (1.0 + abs(r.0)) + (t1 - t0) * 1e-12 => l.1 &= r.1,
            _ => res.push(r),
        }
    }
    res
}

// ------------------------------------------------------------------ curve / surface

#[derive(Clone, Copy, Debug)]
pub struct Hit {
    pub t: f64,
    pub p: V3,
    pub uv: V2,
    pub tangent: bool,
}

/// How far along the contact a meeting is known when the two entities are each only
/// known to their tolerances (sum e). Near the contact the gap grows as
/// g(s) = sin(theta) s + dk s^2 / 2 (theta the angle of the meeting, dk the difference of
/// the curvatures across it); the meeting lies where |g| <= e, out to the positive root
/// 2e / (sin(theta) + sqrt(sin(theta)^2 + 2 e dk)): e / sin(theta) for a crossing,
/// sqrt(2 e / dk) for a tangential contact.
pub fn contact_band(e: f64, sin_t: f64, dk: f64) -> f64 {
    let (s, k) = (abs(sin_t), abs(dk));
    let den = s + sqrt(s * s + 2.0 * e * k);
    if den > 0.0 { 2.0 * e / den } else { f64::INFINITY }
}

/// contact_band for curve c (at t) meeting surface s (at uv): the angle between the
/// curve's tangent and the surface's tangent plane, and the difference of the curve's
/// normal curvature and the surface's along the curve's direction.
pub fn band_curve_surf(g: &Geo, c: u32, t: f64, s: u32, uv: V2, e: f64) -> f64 {
    let k = eval::curve(g, c, t);
    let sd = eval::surf(g, s, uv[0], uv[1]);
    let (Some(d), Some(n)) = (unit(k.d1, 1e-300), unit(cross(sd.su, sd.sv), 1e-300)) else { return e };
    let sin_t = dot(d, n);
    // normal curvatures along d: the curve's (its acceleration across the plane), the
    // surface's second fundamental form over the first in d's (u, v) direction
    let l2 = dot(k.d1, k.d1);
    let kc = dot(k.d2, n) / l2;
    let (a, b, cc) = (dot(sd.su, sd.su), dot(sd.su, sd.sv), dot(sd.sv, sd.sv));
    let det = a * cc - b * b;
    let (x, y) = (dot(d, sd.su), dot(d, sd.sv));
    let du = (cc * x - b * y) / det;
    let dv = (a * y - b * x) / det;
    let ii = du * du * dot(sd.suu, n) + 2.0 * du * dv * dot(sd.suv, n) + dv * dv * dot(sd.svv, n);
    let i1 = du * du * a + 2.0 * du * dv * b + dv * dv * cc;
    let ks = if i1 > 0.0 && det > 0.0 { ii / i1 } else { 0.0 };
    contact_band(e, sin_t, kc - ks)
}

/// contact_band for two curves meeting at a(ta), b(tb): the angle of their tangents and
/// the difference of their curvature vectors.
pub fn band_curve_curve(g: &Geo, a: u32, ta: f64, b: u32, tb: f64, e: f64) -> f64 {
    let (ka, kb) = (eval::curve(g, a, ta), eval::curve(g, b, tb));
    let (Some(da), Some(db)) = (unit(ka.d1, 1e-300), unit(kb.d1, 1e-300)) else { return e };
    let kv = |k: &eval::CD, d: V3| { let l2 = dot(k.d1, k.d1); scale(sub(k.d2, scale(d, dot(k.d2, d))), 1.0 / l2) };
    contact_band(e, len(cross(da, db)), len(sub(kv(&ka, da), kv(&kb, db))))
}

/// Number of samples for root isolation along curve c over [t0, t1].
pub fn nsamples(g: &Geo, c: u32, t0: f64, t1: f64) -> usize {
    match &g.curves[c as usize] {
        Curve::Line { .. } => 24,
        Curve::Conic { .. } => 16 + (ceil(abs(t1 - t0) / (PI / 16.0)) as usize),
        Curve::Nurbs(h) => {
            let d = g.domain(h, 0);
            ((abs(t1 - t0) / (d[1] - d[0]) * 8.0 * h.n[0] as f64) as usize).clamp(16, 512)
        }
    }
}

/// Curve/surface intersection of 3D curve c over [t0, t1] with surface s. Returns the
/// hits, or None when the curve lies on the surface (all samples within `tol`).
pub fn curve_surf(g: &Geo, c: u32, t0: f64, t1: f64, s: u32, tol: f64) -> Option<Vec<Hit>> {
    // a line and a plane: the one crossing, in closed form (the commonest pair by far)
    if let (Curve::Line { o, d }, Surf::Plane { f }) = (&g.curves[c as usize], &g.surfs[s as usize]) {
        let h = |t: f64| dot(sub(madd(*o, *d, t), f.o), f.z);
        let (h0, h1) = (h(t0), h(t1));
        if abs(h0) <= tol && abs(h1) <= tol {
            return None;
        }
        let dn = dot(*d, f.z);
        let mut out = Vec::new();
        let t = if abs(h0) <= tol {
            Some(t0)
        } else if abs(h1) <= tol {
            Some(t1)
        } else if (h0 < 0.0) != (h1 < 0.0) && dn != 0.0 {
            Some(clamp(t0 - h0 / dn, t0, t1))
        } else {
            None
        };
        if let Some(t) = t {
            out.push(hit_at(g, s, madd(*o, *d, t), t, abs(dn) < 1e-3 * len(*d)));
        }
        return Some(out);
    }
    let n = nsamples(g, c, t0, t1);
    let mut hint = None;
    let on = (0..=8).all(|i| abs(fval(g, s, eval::curve_pt(g, c, t0 + (t1 - t0) * i as f64 / 8.0), &mut hint).0) <= tol);
    if on {
        return None;
    }
    let mut hint = None;
    let mut h = |t: f64| fval(g, s, eval::curve_pt(g, c, t), &mut hint).0;
    let rs = roots(&mut h, t0, t1, n, tol);
    let mut out: Vec<Hit> = Vec::new();
    for (t, tangent) in rs {
        // a sign change of a bounded surface's distance away from the surface itself
        // (beyond its domain, across the extension of its tangent plane) is no hit
        if abs(h(t)) > 10.0 * tol {
            continue;
        }
        let d = eval::curve(g, c, t);
        let tg = tangent || grazing(g, s, d.p, d.d1);
        // two grazing crossings closer than the tolerance band are one tangential contact
        // shifted by rounding: put it at the extremum of the distance between them
        if let Some(l) = out.last_mut() {
            if tg && l.tangent && dist(l.p, d.p) < 1e3 * tol {
                let (mut a, mut b) = (l.t, t);
                let sg = if h(0.5 * (a + b)) < 0.0 { -1.0 } else { 1.0 };
                for _ in 0..100 {
                    let (c1, c2) = (a + 0.382 * (b - a), a + 0.618 * (b - a));
                    if sg * h(c1) > sg * h(c2) { b = c2 } else { a = c1 }
                }
                // the extremum is a simple root of h' = grad F . C' (no precision loss)
                let mut hg = None;
                let mut dh = |t: f64| { let e = eval::curve(g, c, t); dot(fval(g, s, e.p, &mut hg).1, e.d1) };
                let (mut x0, mut x1) = (a - 1e-6 * (1.0 + abs(a)), b + 1e-6 * (1.0 + abs(b)));
                let (mut f0, mut f1) = (dh(x0), dh(x1));
                for _ in 0..40 {
                    if f1 == f0 {
                        break;
                    }
                    let x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
                    (x0, f0) = (x1, f1);
                    x1 = x2;
                    f1 = dh(x1);
                    if abs(x1 - x0) < 1e-16 * (1.0 + abs(x1)) {
                        break;
                    }
                }
                let m = if abs(x1 - 0.5 * (a + b)) < 1e-4 * (1.0 + abs(a)) { x1 } else { 0.5 * (a + b) };
                *l = hit_at(g, s, eval::curve_pt(g, c, m), m, true);
                continue;
            }
        }
        out.push(hit_at(g, s, d.p, t, tg));
    }
    Some(out)
}

/// The curve (direction d) runs nearly tangent to the surface at p: a crossing found
/// there is only as precise as a double root.
fn grazing(g: &Geo, s: u32, p: V3, d: V3) -> bool {
    let mut h = None;
    let (_, n) = fval(g, s, p, &mut h);
    let l = len(d);
    l > 0.0 && abs(dot(n, d)) < 1e-3 * l
}

fn hit_at(g: &Geo, s: u32, p: V3, t: f64, tangent: bool) -> Hit {
    let (u, v, _) = eval::invert(g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
    Hit { t, p, uv: [u, v], tangent }
}

/// Ray / line (o + t d, t in [t0, t1]) against surface s.
pub fn line_surf(g: &Geo, o: V3, d: V3, t0: f64, t1: f64, s: u32, tol: f64) -> Vec<Hit> {
    line_surf_n(g, o, d, t0, t1, s, tol, 48)
}

/// As `line_surf`, from n samples of the range.
pub fn line_surf_n(g: &Geo, o: V3, d: V3, t0: f64, t1: f64, s: u32, tol: f64, n: usize) -> Vec<Hit> {
    let mut hint = None;
    let rs = roots(&mut |t| fval(g, s, madd(o, d, t), &mut hint).0, t0, t1, n, tol);
    // a root off the surface is where the distance to a bounded surface jumps sign (its
    // nearest point leaving a side), not a crossing
    let mut out = Vec::new();
    for (t, tg) in rs {
        let h = hit_at(g, s, madd(o, d, t), t, tg);
        if dist(eval::point(g, s, h.uv[0], h.uv[1]), h.p) <= (100.0 * tol).max(1e-9 * (1.0 + len(h.p))) {
            out.push(h);
        }
    }
    out
}

// ------------------------------------------------------------------ curve / curve

/// Points where two parameterised curves (3D, or 2D embedded with z = 0) come within
/// `tol`: minima of the distance from samples of `a` to `b`, refined by alternating
/// projection. Overlapping stretches give their end points. Returns (ta, tb, distance).
/// Crossings of two curves of g lying in one plane, exactly: a line and a conic (the
/// quadratic in the line's parameter), or two circles. Ranges as `curve_curve` (points
/// past an end by no more than tol count, at that end). None when the pair is not of
/// that kind, or when the curves come within tol of touching (tangent, or crossing at
/// points that close together): the general search decides those.
pub fn coplanar(g: &Geo, ca: u32, ra: [f64; 2], cb: u32, rb: [f64; 2], tol: f64) -> Option<Vec<(f64, f64, f64)>> {
    // a conic parameter of point (cos, sin) into range (within tol / radius)
    let conic_t = |r: [f64; 2], th: f64, rad: f64| -> Option<f64> {
        let t = r[0] + eval::rem(th - r[0], TAU);
        let slack = tol / rad.max(1e-300);
        if t <= r[1] + slack {
            Some(t.min(r[1]))
        } else if t - TAU >= r[0] - slack {
            Some(r[0])
        } else {
            None
        }
    };
    match (g.curves[ca as usize], g.curves[cb as usize]) {
        (Curve::Line { o, d }, Curve::Conic { f, a, b }) | (Curve::Conic { f, a, b }, Curve::Line { o, d }) => {
            let line_first = matches!(g.curves[ca as usize], Curve::Line { .. });
            let (rl, rc) = if line_first { (ra, rb) } else { (rb, ra) };
            let cc = if line_first { cb } else { ca };
            let dz = dot(d, f.z);
            if abs(dz) > 1e-3 {
                // the line crosses the conic's plane once (well away from lying in it): the
                // crossing point, if on the conic
                let tl = -dot(sub(o, f.o), f.z) / dz;
                if tl < rl[0] - tol || tl > rl[1] + tol {
                    return Some(Vec::new());
                }
                let tl = tl.clamp(rl[0], rl[1]);
                let p = madd(o, d, tl);
                let (tc, dd) = eval::project_curve(g, cc, rc[0], rc[1], p);
                return Some(if dd <= tol { alloc::vec![if line_first { (tl, tc, dd) } else { (tc, tl, dd) }] } else { Vec::new() });
            }
            if abs(dz) <= 1e-12 && abs(dot(sub(o, f.o), f.z)) > tol {
                // parallel to the conic's plane, off it: they cannot meet
                return Some(Vec::new());
            }
            if abs(dz) > 1e-12 || abs(dot(sub(o, f.o), f.z)) > 0.1 * tol {
                return None;
            }
            let y = f.y();
            let w = sub(o, f.o);
            let (x0, y0, dx, dy) = (dot(w, f.x) / a, dot(w, y) / b, dot(d, f.x) / a, dot(d, y) / b);
            let qa = dx * dx + dy * dy;
            let qb = 2.0 * (x0 * dx + y0 * dy);
            let qc = x0 * x0 + y0 * y0 - 1.0;
            let disc = qb * qb - 4.0 * qa * qc;
            if qa <= 0.0 {
                return None;
            }
            // the line's closest approach to the conic, in the conic's normalised metric
            let tm = -qb / (2.0 * qa);
            let half = if disc > 0.0 { sqrt(disc) / (2.0 * qa) } else { 0.0 };
            // tangent or nearly: the line's point of closest approach touches the conic
            // there (within tol: one meeting point), or misses it, or (two crossings close
            // together, farther than tol apart at their middle) crosses it twice
            if half <= 1e3 * tol {
                let p = madd(o, d, tm);
                let (tc, dd) = eval::project_curve(g, cc, rc[0], rc[1], p);
                if dd <= tol {
                    // a touching point past an end of either curve: the general search
                    // decides which end (if any) comes within tol
                    let inr = |t: f64, r: [f64; 2], sl: f64| t >= r[0] - sl && t <= r[1] + sl;
                    let q = sub(p, f.o);
                    let th = atan2(dot(q, f.y()) / b, dot(q, f.x) / a);
                    let Some(tc_in) = conic_t(rc, th, a.max(b)) else { return None };
                    if !inr(tm, rl, tol) || abs(tc_in - tc) > 1e-9 * (1.0 + abs(tc)) {
                        return None;
                    }
                    let tl = tm.clamp(rl[0], rl[1]);
                    let dd = dist(madd(o, d, tl), eval::curve_pt(g, cc, tc));
                    return Some(alloc::vec![if line_first { (tl, tc, dd) } else { (tc, tl, dd) }]);
                }
                if disc <= 0.0 {
                    return Some(Vec::new());
                }
            }
            let mut out = Vec::new();
            for tl in [tm - half, tm + half] {
                if tl < rl[0] - tol || tl > rl[1] + tol {
                    continue;
                }
                let tl = tl.clamp(rl[0], rl[1]);
                let q = sub(madd(o, d, tl), f.o);
                let Some(tc) = conic_t(rc, atan2(dot(q, y) / b, dot(q, f.x) / a), a.max(b)) else { continue };
                let dd = dist(madd(o, d, tl), eval::curve_pt(g, if line_first { cb } else { ca }, tc));
                out.push(if line_first { (tl, tc, dd) } else { (tc, tl, dd) });
            }
            Some(out)
        }
        (Curve::Conic { f: f1, a: a1, b: b1 }, Curve::Conic { f: f2, a: a2, b: b2 }) if a1 == b1 && a2 == b2 => {
            if 1.0 - abs(dot(f1.z, f2.z)) > 1e-12 {
                return None;
            }
            let off = abs(dot(sub(f2.o, f1.o), f1.z));
            if off > tol {
                // parallel planes apart: they cannot meet
                return Some(Vec::new());
            }
            if off > 0.1 * tol {
                return None;
            }
            let dv = sub(f2.o, f1.o);
            let dl = len(dv);
            if dl <= tol {
                if abs(a1 - a2) > tol {
                    // concentric, different radii
                    return Some(Vec::new());
                }
                if dl > 0.1 * tol || abs(a1 - a2) > 0.1 * tol {
                    return None;
                }
                return Some(same_circle(g, ca, ra, f1, a1, cb, rb, f2, a2, tol));
            }
            // touching (outside or inside): the point on the line of the centres
            let (ge, gi) = (abs(dl - (a1 + a2)), abs(dl - abs(a1 - a2)));
            if ge <= 1e3 * tol || gi <= 1e3 * tol {
                let gap = min(ge, gi);
                if gap > tol {
                    if (ge <= 1e3 * tol && dl > a1 + a2) || (gi <= 1e3 * tol && dl < abs(a1 - a2)) {
                        // apart by more than tol
                        return Some(Vec::new());
                    }
                    // crossing twice, the crossings apart: below
                } else {
                    let u = scale(dv, 1.0 / dl);
                    let p1 = if ge <= gi || a1 >= a2 { madd(f1.o, u, a1) } else { madd(f1.o, u, -a1) };
                    let (q1, q2) = (sub(p1, f1.o), sub(p1, f2.o));
                    let t1 = conic_t(ra, atan2(dot(q1, f1.y()), dot(q1, f1.x)), a1);
                    let t2 = conic_t(rb, atan2(dot(q2, f2.y()), dot(q2, f2.x)), a2);
                    return match (t1, t2) {
                        (Some(t1), Some(t2)) => Some(alloc::vec![(t1, t2, dist(eval::curve_pt(g, ca, t1), eval::curve_pt(g, cb, t2)))]),
                        // the touching point lies past an end: the general search
                        _ => None,
                    };
                }
            }
            if dl > a1 + a2 || dl < abs(a1 - a2) {
                return Some(Vec::new());
            }
            let u = scale(dv, 1.0 / dl);
            let v = cross(f1.z, u);
            let xa = (dl * dl + a1 * a1 - a2 * a2) / (2.0 * dl);
            let h = sqrt((a1 * a1 - xa * xa).max(0.0));
            let mut out = Vec::new();
            for sg in [-1.0, 1.0] {
                let p = add(madd(f1.o, u, xa), scale(v, sg * h));
                let (q1, q2) = (sub(p, f1.o), sub(p, f2.o));
                let t1 = conic_t(ra, atan2(dot(q1, f1.y()), dot(q1, f1.x)), a1);
                let t2 = conic_t(rb, atan2(dot(q2, f2.y()), dot(q2, f2.x)), a2);
                if let (Some(t1), Some(t2)) = (t1, t2) {
                    out.push((t1, t2, dist(eval::curve_pt(g, ca, t1), eval::curve_pt(g, cb, t2))));
                }
            }
            Some(out)
        }
        (Curve::Line { o: o1, d: d1 }, Curve::Line { o: o2, d: d2 }) => {
            let w = sub(o2, o1);
            let bb = dot(d1, d2);
            if 1.0 - bb * bb > 1e-12 {
                // closest points of the two lines
                let (dd, ee) = (dot(d1, w), dot(d2, w));
                let den = 1.0 - bb * bb;
                let (s1, s2) = ((dd - bb * ee) / den, (bb * dd - ee) / den);
                let gap = dist(madd(o1, d1, s1), madd(o2, d2, s2));
                let inr = |t: f64, r: [f64; 2]| t >= r[0] - tol && t <= r[1] + tol;
                return Some(if gap <= tol && inr(s1, ra) && inr(s2, rb) { alloc::vec![(s1.clamp(ra[0], ra[1]), s2.clamp(rb[0], rb[1]), gap)] } else { Vec::new() });
            }
            // parallel: apart, or on one line (the overlap's end points)
            if len(sub(w, scale(d1, dot(w, d1)))) > tol {
                return Some(Vec::new());
            }
            let on_a = |tb: f64| dot(sub(madd(o2, d2, tb), o1), d1);
            let on_b = |ta: f64| dot(sub(madd(o1, d1, ta), o2), d2);
            let (x0, x1) = (on_a(rb[0]), on_a(rb[1]));
            let (lo, hi) = (max(ra[0], min(x0, x1)), min(ra[1], max(x0, x1)));
            if lo > hi + tol {
                return Some(Vec::new());
            }
            let pt = |ta: f64| {
                let ta = ta.clamp(ra[0], ra[1]);
                let tb = on_b(ta).clamp(rb[0], rb[1]);
                (ta, tb, dist(madd(o1, d1, ta), madd(o2, d2, tb)))
            };
            Some(if hi - lo <= tol { alloc::vec![pt(0.5 * (lo + hi))] } else { alloc::vec![pt(lo), pt(hi)] })
        }
        _ => None,
    }
}

/// Two arcs of one circle (centres and radii within tol / 10; planes parallel, either
/// sense): the end points of their common stretches, in a's parameter order.
#[allow(clippy::too_many_arguments)]
fn same_circle(g: &Geo, ca: u32, ra: [f64; 2], f1: Frame, a1: f64, cb: u32, rb: [f64; 2], f2: Frame, a2: f64, tol: f64) -> Vec<(f64, f64, f64)> {
    let ang = |f: &Frame, p: V3| { let q = sub(p, f.o); atan2(dot(q, f.y()), dot(q, f.x)) };
    let slack = tol / a1.max(1e-300);
    // b's arc as an interval of a's angle: from its first point (b turning the same way as
    // a) or its last (turning the other way), as long as b's
    let same = dot(f1.z, f2.z) > 0.0;
    let lb = rb[1] - rb[0];
    let s0 = ang(&f1, eval::curve_pt(g, cb, if same { rb[0] } else { rb[1] }));
    let s0 = ra[0] + eval::rem(s0 - ra[0], TAU);
    let mut ts: Vec<f64> = Vec::new();
    for k in [-1.0, 0.0, 1.0] {
        let (lo, hi) = (max(ra[0], s0 + k * TAU), min(ra[1], s0 + lb + k * TAU));
        if lo > hi + slack {
            continue;
        }
        if hi - lo <= slack {
            ts.push(0.5 * (lo + hi));
        } else {
            ts.push(lo);
            ts.push(hi);
        }
    }
    crate::math::sort_by(&mut ts, |x, y| x < y);
    ts.dedup_by(|x, y| abs(*x - *y) <= slack);
    let mut out = Vec::new();
    for ta in ts {
        let ta = ta.clamp(ra[0], ra[1]);
        let p = eval::curve_pt(g, ca, ta);
        let th = ang(&f2, p);
        let tb = rb[0] + eval::rem(th - rb[0], TAU);
        let tb = if tb > rb[1] { if tb - rb[1] < TAU - tb + rb[0] { rb[1] } else { rb[0] } } else { tb };
        out.push((ta, tb, dist(p, eval::curve_pt(g, cb, tb))));
    }
    let _ = a2;
    out
}

pub fn curve_curve(a: &dyn Fn(f64) -> (V3, V3), ra: [f64; 2], b: &dyn Fn(f64) -> (V3, V3), rb: [f64; 2], tol: f64) -> Vec<(f64, f64, f64)> {
    let proj = |q: V3, t: f64| -> f64 {
        // Newton on the foot point of q on b from t, clamped to rb
        let mut t = t;
        for _ in 0..40 {
            let h = 1e-6 * (rb[1] - rb[0]);
            let (p, d) = b(t);
            let (p2, d2) = b(clamp(t + h, rb[0], rb[1]));
            let dd = scale(sub(d2, d), 1.0 / h.max(1e-300));
            let r = sub(p, q);
            let f = dot(d, r);
            let df = dot(dd, r) + dot(d, d);
            let _ = p2;
            if abs(df) < 1e-300 {
                break;
            }
            let nt = clamp(t - f / df, rb[0], rb[1]);
            if abs(nt - t) < 1e-15 * (1.0 + abs(t)) {
                return nt;
            }
            t = nt;
        }
        t
    };
    const N: usize = 64;
    // coarse foot points of samples of a on b
    let nb = 64;
    // (b's samples once, not per point of a)
    let bs: Vec<(f64, V3)> = (0..=nb).map(|j| {
        let t = rb[0] + (rb[1] - rb[0]) * j as f64 / nb as f64;
        (t, b(t).0)
    }).collect();
    let seed_b = |q: V3| -> f64 {
        let mut best = (rb[0], f64::MAX);
        for &(t, p) in &bs {
            let d = dist(p, q);
            if d < best.1 {
                best = (t, d);
            }
        }
        best.0
    };
    let mut ds: Vec<(f64, f64, f64)> = Vec::with_capacity(N + 1);
    for i in 0..N + 1 {
        let ta = ra[0] + (ra[1] - ra[0]) * i as f64 / N as f64;
        let q = a(ta).0;
        let tb = proj(q, seed_b(q));
        ds.push((ta, tb, dist(b(tb).0, q)));
    }
    let mut out: Vec<(f64, f64, f64)> = Vec::new();
    let mut i = 0;
    while i <= N {
        if ds[i].2 <= tol {
            // a run of close samples: an overlap (end points) or one touching point
            let mut j = i;
            while j < N && ds[j + 1].2 <= tol {
                j += 1;
            }
            if j > i {
                // an overlap ends where one of the curves ends: the run's ends are a's
                // ends, or b's end points projected onto a
                let foot_a = |q: V3, lo: f64, hi: f64| -> f64 {
                    let (mut x0, mut x1) = (lo, hi);
                    const R: f64 = 0.618_033_988_749_894_8;
                    for _ in 0..200 {
                        let c = x1 - R * (x1 - x0);
                        let d = x0 + R * (x1 - x0);
                        if dist(a(c).0, q) < dist(a(d).0, q) { x1 = d } else { x0 = c }
                        if x1 - x0 < 1e-16 * (1.0 + abs(x0)) {
                            break;
                        }
                    }
                    0.5 * (x0 + x1)
                };
                let ta_of = |k: usize| ra[0] + (ra[1] - ra[0]) * k as f64 / N as f64;
                for (k, inner, outer) in [(i, i, i.wrapping_sub(1)), (j, j, j + 1)] {
                    if outer > N {
                        out.push(ds[k]);
                        continue;
                    }
                    let (lo, hi) = (min(ta_of(inner), ta_of(outer)), max(ta_of(inner), ta_of(outer)));
                    let mut best = ds[k];
                    for tb in rb {
                        let q = b(tb).0;
                        let ta = foot_a(q, lo, hi);
                        let d = dist(a(ta).0, q);
                        if d <= tol {
                            best = (ta, tb, d);
                        }
                    }
                    out.push(best);
                }
                i = j + 1;
                continue;
            }
        }
        let lm = (i == 0 || ds[i].2 <= ds[i - 1].2) && (i == N || ds[i].2 <= ds[i + 1].2);
        let step = dist(a(ra[0] + (ra[1] - ra[0]) * i.min(N - 1) as f64 / N as f64).0, a(ra[0] + (ra[1] - ra[0]) * (i.min(N - 1) + 1) as f64 / N as f64).0);
        if lm && ds[i].2 < 1e3 * tol + step {
            // refine by alternating projection (golden section on ta, foot point on b)
            let lo = ra[0] + (ra[1] - ra[0]) * (i.max(1) - 1) as f64 / N as f64;
            let hi = ra[0] + (ra[1] - ra[0]) * (i + 1).min(N) as f64 / N as f64;
            let mut tb = ds[i].1;
            let f = |ta: f64, tb: &mut f64| -> f64 {
                let q = a(ta).0;
                *tb = proj(q, *tb);
                dist(b(*tb).0, q)
            };
            let (mut x0, mut x1) = (lo, hi);
            const R: f64 = 0.618_033_988_749_894_8;
            for _ in 0..100 {
                let c = x1 - R * (x1 - x0);
                let d = x0 + R * (x1 - x0);
                let (mut tc, mut td) = (tb, tb);
                if f(c, &mut tc) < f(d, &mut td) {
                    x1 = d;
                    tb = tc;
                } else {
                    x0 = c;
                    tb = td;
                }
                if x1 - x0 < 1e-15 * (1.0 + abs(x0)) {
                    break;
                }
            }
            let mut ta = 0.5 * (x0 + x1);
            let mut d = f(ta, &mut tb);
            // a tangential meeting: the distance grows only quadratically, so its minimum
            // is found to about sqrt(eps) only; it is where the tangents are parallel, a
            // simple root (the tangents turn at different rates where the curvatures
            // differ) of psi(t) = (unit a'(t) - unit b'(foot)).n, n the direction of the
            // curvature difference; a crossing has no such root nearby
            if d <= tol {
                if let Some((pa, pb)) = touching(a, b, &proj, ta, tb, lo, hi, ra) {
                    let pd = dist(a(pa).0, b(pb).0);
                    if pd <= tol {
                        (ta, tb, d) = (pa, pb, pd);
                    }
                } else {
                    // no parallel-tangent point on a here: the touching lies beyond an end
                    // of a curve, and the meeting is that end point (on the other curve)
                    let near_b = |q: V3| { let t = proj(q, tb); (t, dist(b(t).0, q)) };
                    let mut best: Option<(f64, f64, f64)> = None;
                    for ea in ra {
                        if ea >= lo && ea <= hi {
                            let (t, dd) = near_b(a(ea).0);
                            if dd <= tol && best.map_or(true, |x| dd < x.2) {
                                best = Some((ea, t, dd));
                            }
                        }
                    }
                    for eb in rb {
                        let q = b(eb).0;
                        // foot of b's end on a within the bracket
                        let (mut x0, mut x1) = (lo, hi);
                        for _ in 0..200 {
                            let c = x1 - R * (x1 - x0);
                            let e = x0 + R * (x1 - x0);
                            if dist(a(c).0, q) < dist(a(e).0, q) { x1 = e } else { x0 = c }
                            if x1 - x0 < 1e-16 * (1.0 + abs(x0)) {
                                break;
                            }
                        }
                        let t = 0.5 * (x0 + x1);
                        let dd = dist(a(t).0, q);
                        if dd <= tol && best.map_or(true, |x| dd < x.2) {
                            best = Some((t, eb, dd));
                        }
                    }
                    if let Some(x) = best {
                        (ta, tb, d) = x;
                    }
                }
                out.push((ta, tb, d));
            }
        }
        i += 1;
    }
    out.dedup_by(|x, y| abs(x.0 - y.0) < 1e-9 * (1.0 + abs(x.0)));
    out
}

/// Refined tangential meeting of a and b near (ta, tb) in the bracket [lo, hi] of a: the
/// parameter where the unit tangents are parallel (see curve_curve). None when the curves
/// do not touch there (no sign change: a crossing, or curves of equal curvature).
fn touching(a: &dyn Fn(f64) -> (V3, V3), b: &dyn Fn(f64) -> (V3, V3), proj: &dyn Fn(V3, f64) -> f64, ta: f64, tb: f64, lo: f64, hi: f64, ra: [f64; 2]) -> Option<(f64, f64)> {
    let tan = |f: &dyn Fn(f64) -> (V3, V3), t: f64| unit(f(t).1, 1e-300);
    // curvature difference at the found point, across the common tangent
    let curv = |f: &dyn Fn(f64) -> (V3, V3), t: f64| -> Option<V3> {
        let h = 1e-5 * (hi - lo).max(1e-300);
        let (t0, t1) = (t - h, t + h);
        let (u0, u1) = (tan(f, t0)?, tan(f, t1)?);
        let sp = dist(f(t1).0, f(t0).0);
        if sp <= 0.0 { return None; }
        Some(scale(sub(u1, u0), 1.0 / sp))
    };
    let ua = tan(a, ta)?;
    let ub = tan(b, tb)?;
    let u = if dot(ua, ub) < 0.0 { scale(ub, -1.0) } else { ub };
    let sgn = if dot(ua, ub) < 0.0 { -1.0 } else { 1.0 };
    let kd = sub(curv(a, ta)?, scale(curv(b, tb)?, 1.0));
    let kd = sub(kd, scale(ua, dot(kd, ua)));
    let n = unit(kd, 1e-300)?;
    let _ = u;
    let psi = |t: f64, tbh: &mut f64| -> Option<f64> {
        let q = a(t).0;
        *tbh = proj(q, *tbh);
        Some(dot(sub(tan(a, t)?, scale(tan(b, *tbh)?, sgn)), n))
    };
    let (lo, hi) = (lo.max(ra[0]), hi.min(ra[1]));
    let (mut x0, mut x1) = (lo, hi);
    let (mut t0b, mut t1b) = (tb, tb);
    let (mut f0, f1) = (psi(x0, &mut t0b)?, psi(x1, &mut t1b)?);
    if f0 == 0.0 {
        return Some((x0, t0b));
    }
    if (f0 < 0.0) == (f1 < 0.0) {
        return None;
    }
    let mut tm = tb;
    for _ in 0..200 {
        let m = 0.5 * (x0 + x1);
        let fm = psi(m, &mut tm)?;
        if (fm < 0.0) == (f0 < 0.0) {
            x0 = m;
            f0 = fm;
        } else {
            x1 = m;
        }
        if x1 - x0 <= 1e-15 * (1.0 + abs(x0)) {
            break;
        }
    }
    let t = 0.5 * (x0 + x1);
    let mut tq = tm;
    psi(t, &mut tq)?;
    Some((t, tq))
}

// ------------------------------------------------------------------ surface / surface

/// One intersection branch: 3D curve `c` over [t0, t1].
#[derive(Clone, Copy, Debug)]
pub struct Branch {
    pub c: u32,
    pub t: [f64; 2],
    pub closed: bool,
    pub tangent: bool,
}

#[derive(Clone, Debug)]
pub enum Ss {
    Coincident,
    Curves(Vec<Branch>),
}

/// Axis of revolution of a surface: (point, direction, kind). Planes and spheres accept
/// any axis (normal direction / through the centre); see `coaxial`.
fn axis_of(sf: &Surf) -> Option<(V3, V3)> {
    match sf {
        Surf::Cyl { f, .. } | Surf::Cone { f, .. } | Surf::Torus { f, .. } => Some((f.o, f.z)),
        _ => None,
    }
}

/// Meridian of a surface of revolution about axis (o, z): parameterised curve in the
/// (rho, h) half plane and its range, plus a 2D signed distance.
struct Mer {
    kind: u8, // 0 plane (h = c), 1 cyl, 2 cone, 3 sphere, 4 torus
    h0: f64,  // origin offset along the common axis
    sg: f64,  // +1 if the surface's own z agrees with the common axis
    r: f64,
    a: f64,
    big: f64,
}

impl Mer {
    fn of(sf: &Surf, o: V3, z: V3) -> Option<Mer> {
        let (f, kind, r, a, big) = match sf {
            Surf::Plane { f } => (f, 0, 0.0, 0.0, 0.0),
            Surf::Cyl { f, r } => (f, 1, *r, 0.0, 0.0),
            Surf::Cone { f, r, a } => (f, 2, *r, *a, 0.0),
            Surf::Sphere { f, r } => (f, 3, *r, 0.0, 0.0),
            Surf::Torus { f, big, r } => (f, 4, *r, 0.0, *big),
            _ => return None,
        };
        let sg = if dot(f.z, z) >= 0.0 { 1.0 } else { -1.0 };
        let d = sub(f.o, o);
        let h0 = dot(d, z);
        // on the axis (spheres: centre; planes: any normal line; others: own axis)
        let off = len(sub(d, scale(z, h0)));
        let par = abs(abs(dot(f.z, z)) - 1.0) < 1e-12;
        let ok = match kind {
            0 => par,
            3 => off < 1e-9 * (1.0 + len(d)),
            _ => par && off < 1e-9 * (1.0 + len(d)),
        };
        if !ok {
            return None;
        }
        Some(Mer { kind, h0, sg, r, a, big })
    }
    /// Signed distance in the half plane.
    fn f(&self, rho: f64, h: f64) -> f64 {
        let h = self.sg * (h - self.h0);
        match self.kind {
            0 => h,
            1 => rho - self.r,
            2 => {
                let (sa, ca) = sincos(self.a);
                (rho - self.r) * ca - h * sa
            }
            3 => sqrt(rho * rho + h * h) - self.r,
            _ => sqrt((rho - self.big) * (rho - self.big) + h * h) - self.r,
        }
    }
    /// Point of the meridian at parameter t, and the parameter range over [hlo, hhi].
    fn at(&self, t: f64) -> (f64, f64) {
        let (rho, h) = match self.kind {
            1 => (self.r, t),
            2 => {
                let (sa, ca) = sincos(self.a);
                (self.r + t * sa, t * ca)
            }
            3 => (self.r * cos(t), self.r * sin(t)),
            _ => (self.big + self.r * cos(t), self.r * sin(t)),
        };
        (rho, self.h0 + self.sg * h)
    }
    fn range(&self, hlo: f64, hhi: f64) -> [f64; 2] {
        let (a, b) = (self.sg * (hlo - self.h0), self.sg * (hhi - self.h0));
        let (a, b) = (min(a, b), max(a, b));
        match self.kind {
            1 => [a, b],
            2 => {
                let ca = cos(self.a);
                [a / ca, b / ca]
            }
            3 => [-HALF_PI, HALF_PI],
            _ => [0.0, TAU],
        }
    }
}

/// Clip the line o + t d to box b (slabs). None if it misses.
fn clip(o: V3, d: V3, b: &[f64; 6]) -> Option<[f64; 2]> {
    let (mut t0, mut t1) = (-1e300, 1e300);
    for k in 0..3 {
        if abs(d[k]) < 1e-300 {
            if o[k] < b[k] || o[k] > b[k + 3] {
                return None;
            }
        } else {
            let (a, c) = ((b[k] - o[k]) / d[k], (b[k + 3] - o[k]) / d[k]);
            t0 = max(t0, min(a, c));
            t1 = min(t1, max(a, c));
        }
    }
    if t1 > t0 { Some([t0, t1]) } else { None }
}

fn line_branch(g: &mut Geo, o: V3, d: V3, b: &[f64; 6], tangent: bool, out: &mut Vec<Branch>) -> R<()> {
    let d = unit(d, 1e-300).unwrap_or([0.0, 0.0, 1.0]);
    if let Some(t) = clip(o, d, b) {
        let c = g.line(o, d)?;
        out.push(Branch { c, t, closed: false, tangent });
    }
    Ok(())
}

fn circle_branch(g: &mut Geo, o: V3, z: V3, r: f64, tangent: bool, out: &mut Vec<Branch>) -> R<()> {
    let f = Frame::new(o, z, None).unwrap_or(Frame::WORLD);
    let c = g.conic(f, r, r)?;
    out.push(Branch { c, t: [0.0, TAU], closed: true, tangent });
    Ok(())
}

/// Exact intersections; None when the pair has no closed form here.
fn exact(g: &mut Geo, s1: u32, s2: u32, b: &[f64; 6], tol: f64) -> R<Option<Ss>> {
    let (a1, a2) = (g.surfs[s1 as usize], g.surfs[s2 as usize]);
    let mut out = Vec::new();
    // plane / plane
    if let (Surf::Plane { f: f1 }, Surf::Plane { f: f2 }) = (a1, a2) {
        let n = cross(f1.z, f2.z);
        let ln = len(n);
        if ln < 1e-12 {
            return Ok(Some(if abs(f1.to_local(f2.o)[2]) <= tol { Ss::Coincident } else { Ss::Curves(out) }));
        }
        let d = scale(n, 1.0 / ln);
        let (h1, h2) = (dot(f1.z, f1.o), dot(f2.z, f2.o));
        let p = scale(add(scale(cross(f2.z, d), h1), scale(cross(d, f1.z), h2)), 1.0 / ln);
        line_branch(g, p, d, b, false, &mut out)?;
        return Ok(Some(Ss::Curves(out)));
    }
    // plane / cylinder, parallel or oblique (perpendicular is coaxial below)
    for (pl, cy) in [(a1, a2), (a2, a1)] {
        if let (Surf::Plane { f: fp }, Surf::Cyl { f: fc, r }) = (pl, cy) {
            let c = dot(fp.z, fc.z);
            if abs(c) < 1e-12 {
                // lines parallel to the axis at distance h from it
                let h = fp.to_local(fc.o)[2];
                let foot = madd(fc.o, fp.z, -h);
                let w = unit(cross(fc.z, fp.z), 1e-300).unwrap();
                if abs(abs(h) - r) <= tol {
                    line_branch(g, foot, fc.z, b, true, &mut out)?;
                } else if abs(h) < r {
                    let k = sqrt(r * r - h * h);
                    line_branch(g, madd(foot, w, k), fc.z, b, false, &mut out)?;
                    line_branch(g, madd(foot, w, -k), fc.z, b, false, &mut out)?;
                }
                return Ok(Some(Ss::Curves(out)));
            }
            if abs(abs(c) - 1.0) > 1e-12 {
                // ellipse: centre where the axis meets the plane
                let t = -fp.to_local(fc.o)[2] / c;
                let o = madd(fc.o, fc.z, t);
                let minor = unit(cross(fc.z, fp.z), 1e-300).unwrap();
                let major = cross(fp.z, minor);
                let f = Frame { o, x: major, z: fp.z };
                let cc = g.conic(f, r / abs(c), r)?;
                out.push(Branch { c: cc, t: [0.0, TAU], closed: true, tangent: false });
                return Ok(Some(Ss::Curves(out)));
            }
        }
    }
    // plane through a cone's apex: the generators in the plane (two lines, one tangent
    // line, or the apex alone); traced, the contour pinches there and is lost
    for (pl, co) in [(a1, a2), (a2, a1)] {
        if let (Surf::Plane { f: fp }, Surf::Cone { f: fc, r, a }) = (pl, co) {
            let (sa, ca) = (sin(a), cos(a));
            if abs(sa) < 1e-12 {
                continue;
            }
            let apex = madd(fc.o, fc.z, -r * ca / sa);
            if abs(fp.to_local(apex)[2]) > tol || abs(abs(dot(fp.z, fc.z)) - 1.0) < 1e-12 {
                continue;
            }
            let y = cross(fc.z, fc.x);
            let (aa, bb, cc) = (sa * dot(fp.z, fc.x), sa * dot(fp.z, y), -ca * dot(fp.z, fc.z));
            let rr = sqrt(aa * aa + bb * bb);
            if rr < 1e-300 || abs(cc) > rr * (1.0 + 1e-12) {
                return Ok(Some(Ss::Curves(out)));
            }
            let ph = atan2(bb, aa);
            let dl = acos((cc / rr).clamp(-1.0, 1.0));
            let dir = |th: f64| add(scale(fc.z, ca), scale(add(scale(fc.x, cos(th)), scale(y, sin(th))), sa));
            // tangent along a generator (a chamfer's plane meeting its cone): acos near 1
            // turns rounding into an angle of 1e-8, two lines where there is one
            // the half on the cone's own nappe (radius sa * t >= 0), ending at the apex
            // itself: past it lies the other nappe, and a box-clipped end just beyond the
            // apex would make a vertex beside the cone's own
            let mut half = |d: V3, tg: bool| -> R<()> {
                let d = unit(d, 1e-300).unwrap_or(fc.z);
                if let Some(t) = clip(apex, d, b) {
                    let t = if sa > 0.0 { [max(t[0], 0.0), t[1]] } else { [t[0], min(t[1], 0.0)] };
                    if t[1] - t[0] > 0.0 {
                        let c = g.line(apex, d)?;
                        out.push(Branch { c, t, closed: false, tangent: tg });
                    }
                }
                Ok(())
            };
            if 1.0 - abs(cc / rr) < 1e-10 {
                half(dir(ph), true)?;
            } else {
                half(dir(ph + dl), false)?;
                half(dir(ph - dl), false)?;
            }
            return Ok(Some(Ss::Curves(out)));
        }
    }
    // equal cylinders with intersecting axes: two ellipses in the planes through the
    // axes' crossing point with normals z1 - z2 and z1 + z2
    if let (Surf::Cyl { f: f1, r: r1 }, Surf::Cyl { f: f2, r: r2 }) = (a1, a2) {
        let w = cross(f1.z, f2.z);
        let lw = len(w);
        if abs(r1 - r2) <= tol && lw > 1e-9 {
            // closest points of the axes
            let d = sub(f2.o, f1.o);
            let sep = dot(d, w) / lw;
            if abs(sep) <= tol {
                let n = scale(w, 1.0 / lw);
                let t1 = dot(cross(d, f2.z), n) / lw;
                let o = madd(f1.o, f1.z, t1);
                for k in [sub(f1.z, f2.z), add(f1.z, f2.z)] {
                    let nk = unit(k, 1e-300).unwrap();
                    let c = dot(nk, f1.z);
                    let minor = unit(cross(f1.z, nk), 1e-300).unwrap();
                    let major = cross(nk, minor);
                    let cc = g.conic(Frame { o, x: major, z: nk }, r1 / abs(c), r1)?;
                    out.push(Branch { c: cc, t: [0.0, TAU], closed: true, tangent: false });
                }
                return Ok(Some(Ss::Curves(out)));
            }
        }
    }
    // parallel cylinders (not coaxial)
    if let (Surf::Cyl { f: f1, r: r1 }, Surf::Cyl { f: f2, r: r2 }) = (a1, a2) {
        if abs(abs(dot(f1.z, f2.z)) - 1.0) < 1e-12 {
            let d = sub(f2.o, f1.o);
            let w = sub(d, scale(f1.z, dot(d, f1.z)));
            let dd = len(w);
            if dd > 1e-9 {
                let x = scale(w, 1.0 / dd);
                let y = cross(f1.z, x);
                if abs(dd - (r1 + r2)) <= tol || abs(dd - abs(r1 - r2)) <= tol {
                    let s = if abs(dd - (r1 + r2)) <= tol { r1 } else if r1 > r2 { r1 } else { -r1 };
                    line_branch(g, madd(f1.o, x, s), f1.z, b, true, &mut out)?;
                } else if dd < r1 + r2 && dd > abs(r1 - r2) {
                    let xa = (dd * dd + r1 * r1 - r2 * r2) / (2.0 * dd);
                    let ya = sqrt(max(0.0, r1 * r1 - xa * xa));
                    let base = madd(f1.o, x, xa);
                    line_branch(g, madd(base, y, ya), f1.z, b, false, &mut out)?;
                    line_branch(g, madd(base, y, -ya), f1.z, b, false, &mut out)?;
                }
                return Ok(Some(Ss::Curves(out)));
            }
        }
    }
    // coaxial surfaces of revolution: intersect meridians
    let axis = match (a1, a2) {
        (Surf::Sphere { f: f1, .. }, Surf::Sphere { f: f2, .. }) => {
            let d = sub(f2.o, f1.o);
            if len(d) < 1e-12 {
                // concentric
                let (Surf::Sphere { r: r1, .. }, Surf::Sphere { r: r2, .. }) = (a1, a2) else { unreachable!() };
                return Ok(Some(if abs(r1 - r2) <= tol { Ss::Coincident } else { Ss::Curves(out) }));
            }
            Some((f1.o, scale(d, 1.0 / len(d))))
        }
        (Surf::Plane { f }, Surf::Sphere { f: fs, .. }) | (Surf::Sphere { f: fs, .. }, Surf::Plane { f }) => Some((fs.o, f.z)),
        (Surf::Plane { f }, o) | (o, Surf::Plane { f }) => axis_of(&o).filter(|(_, z)| abs(abs(dot(*z, f.z)) - 1.0) < 1e-12),
        (Surf::Sphere { f, .. }, o) | (o, Surf::Sphere { f, .. }) => axis_of(&o).map(|(_, z)| (f.o, z)),
        (x, y) => axis_of(&x).filter(|_| axis_of(&y).is_some()),
    };
    let Some((o, z)) = axis else { return Ok(None) };
    let (Some(m1), Some(m2)) = (Mer::of(&a1, o, z), Mer::of(&a2, o, z)) else { return Ok(None) };
    // parameterise the non-planar meridian; the other is the distance function
    let (mp, mf) = if m1.kind == 0 { (&m2, &m1) } else { (&m1, &m2) };
    if mp.kind == 0 {
        return Ok(None);
    }
    // h range from the box corners
    let (mut hlo, mut hhi) = (f64::MAX, f64::MIN);
    for k in 0..8 {
        let c = [b[(k & 1) * 3], b[1 + ((k >> 1) & 1) * 3], b[2 + ((k >> 2) & 1) * 3]];
        let h = dot(sub(c, o), z);
        hlo = min(hlo, h);
        hhi = max(hhi, h);
    }
    let rg = mp.range(hlo - 1.0, hhi + 1.0);
    // coincident surfaces: the meridian lies on the other
    if (0..=8).all(|i| {
        let (rho, h) = mp.at(rg[0] + (rg[1] - rg[0]) * i as f64 / 8.0);
        abs(mf.f(rho, h)) <= tol
    }) {
        return Ok(Some(Ss::Coincident));
    }
    let n = if mp.kind >= 3 { 64 } else { 32 };
    // (a negative rho is the other nappe of a cone)
    for (t, tangent) in roots(&mut |t| { let (rho, h) = mp.at(t); mf.f(abs(rho), h) }, rg[0], rg[1], n, tol) {
        let (rho, h) = mp.at(t);
        // a circle so small that the surfaces are within tolerance of touching
        // (depth rho^2 / 2R) is a point contact, not a curve
        let curv_r = if mp.kind >= 3 { mp.r } else { f64::INFINITY };
        let depth_ok = !curv_r.is_finite() || rho * rho > 2.0 * curv_r * tol;
        if abs(rho) > tol && depth_ok && (mp.kind < 4 || t < TAU - 1e-12) {
            circle_branch(g, madd(o, z, h), z, abs(rho), tangent, &mut out)?;
        }
    }
    Ok(Some(Ss::Curves(out)))
}

/// Surface/surface intersection over parameter boxes `b1`, `b2` of the two surfaces and
/// the 3D box `b` (where both faces can meet).
pub fn surf_surf(g: &mut Geo, s1: u32, b1: [f64; 4], s2: u32, b2: [f64; 4], b: &[f64; 6], tol: f64) -> R<Ss> {
    surf_surf_at(g, s1, b1, s2, b2, b, tol, &[])
}

/// As `surf_surf`, with points known to lie on both surfaces (e.g. where the faces'
/// edges cross the other surface) as extra seeds for tracing: a branch too small for the
/// seed grid is still found through them.
pub fn surf_surf_at(g: &mut Geo, s1: u32, b1: [f64; 4], s2: u32, b2: [f64; 4], b: &[f64; 6], tol: f64, at: &[V3]) -> R<Ss> {
    if let Some(r) = exact(g, s1, s2, b, tol)? {
        return Ok(r);
    }
    // trace on the parameterisation of P, distance function of Q (closed form if any)
    let (p, bp, q) = if implicit(g, s2, [0.0; 3]).is_some() || implicit(g, s1, [0.0; 3]).is_none() { (s1, b1, s2) } else { (s2, b2, s1) };
    trace(g, p, bp, q, b, tol, at)
}

/// Contour tracing of G(u, v) = F_q(S_p(u, v)) = 0 over box bp of p.
fn trace(g: &mut Geo, p: u32, bp: [f64; 4], q: u32, b3: &[f64; 6], tol: f64, at: &[V3]) -> R<Ss> {
    let per = eval::periods(g, p);
    // only the part of P's box that maps into the 3D box can meet Q there: clip the
    // non-periodic directions of surfaces whose parameter box is a true bound
    let mut bp = bp;
    if matches!(g.surfs[p as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Extrusion { .. }) {
        // with a margin, as the callers' boxes have: a branch must not end right at a
        // face boundary, where the edge hits put vertices of their own
        let m3 = 0.02 * dist([b3[0], b3[1], b3[2]], [b3[3], b3[4], b3[5]]) + 1e-9;
        let pb = param_box(g, p, &[b3[0] - m3, b3[1] - m3, b3[2] - m3, b3[3] + m3, b3[4] + m3, b3[5] + m3]);
        for k in 0..2 {
            if per[k] == 0.0 {
                let m = 1e-9 * (1.0 + abs(pb[2 * k]) + abs(pb[2 * k + 1]));
                bp[2 * k] = max(bp[2 * k], pb[2 * k] - m);
                bp[2 * k + 1] = min(bp[2 * k + 1], pb[2 * k + 1] + m);
                if bp[2 * k + 1] < bp[2 * k] {
                    return Ok(Ss::Curves(Vec::new()));
                }
            }
        }
    }
    let gr = &*g;
    let mut hint: Option<V2> = None;
    // G and its uv gradient
    let gv = |u: f64, v: f64, hint: &mut Option<V2>| -> (f64, V2, eval::SD) {
        let e = eval::surf(gr, p, u, v);
        let (f, n) = fval(gr, q, e.p, hint);
        (f, [dot(n, e.su), dot(n, e.sv)], e)
    };
    let st = crate::mass::steps(gr, p);
    let du = bp[1] - bp[0];
    let dv = bp[3] - bp[2];
    let nu = (ceil(du / (0.5 * st[0])) as usize).clamp(8, 64);
    let nv = (ceil(dv / (0.5 * st[1])) as usize).clamp(8, 64);
    // a closed contour can be as small as Q's own size (a radial hole of radius r cuts a
    // loop about 2r across): a second, finer grid (cells of at most half that size in 3D)
    // adds seeds for contours the first one misses; seeds on curves already traced from
    // the first grid's seeds are used up by those branches, so its results stand
    let fs = feature(gr, q, b3);
    let (mut nu2, mut nv2) = (nu, nv);
    if fs < f64::INFINITY {
        let (mut lu, mut lv) = (0.0f64, 0.0f64);
        for i in 0..3 {
            for j in 0..3 {
                let e = eval::surf(gr, p, bp[0] + 0.5 * du * i as f64, bp[2] + 0.5 * dv * j as f64);
                lu = lu.max(len(e.su));
                lv = lv.max(len(e.sv));
            }
        }
        let h = 0.5 * fs;
        nu2 = nu.max((ceil(du * lu / h) as usize).min(256));
        nv2 = nv.max((ceil(dv * lv / h) as usize).min(256));
    }
    let (hu, hv) = (du / nu as f64, dv / nv as f64);
    // seeds: sign changes along the lines of an nu x nv grid, refined by bisection
    let scan = |nu: usize, nv: usize, hint: &mut Option<V2>| -> Vec<V2> {
        let (hu, hv) = (du / nu as f64, dv / nv as f64);
        let mut grid: Vec<f64> = Vec::with_capacity((nu + 1) * (nv + 1));
        for i in 0..nu + 1 {
            for j in 0..nv + 1 {
                grid.push(gv(bp[0] + hu * i as f64, bp[2] + hv * j as f64, hint).0);
            }
        }
        let at = |i: usize, j: usize| grid[i * (nv + 1) + j];
        let mut seeds: Vec<V2> = Vec::new();
        for i in 0..nu + 1 {
            for j in 0..nv + 1 {
                for (di, dj) in [(1usize, 0usize), (0, 1)] {
                    let (i2, j2) = (i + di, j + dj);
                    if i2 > nu || j2 > nv {
                        continue;
                    }
                    let (f0, f1) = (at(i, j), at(i2, j2));
                    if f0 * f1 < 0.0 {
                        let (mut a, mut c) = (0.0, 1.0);
                        let mut fa = f0;
                        for _ in 0..50 {
                            let m = 0.5 * (a + c);
                            let fm = gv(bp[0] + hu * (i as f64 + di as f64 * m), bp[2] + hv * (j as f64 + dj as f64 * m), hint).0;
                            if fm * fa > 0.0 {
                                a = m;
                                fa = fm;
                            } else {
                                c = m;
                            }
                        }
                        let m = 0.5 * (a + c);
                        let x = [bp[0] + hu * (i as f64 + di as f64 * m), bp[2] + hv * (j as f64 + dj as f64 * m)];
                        if abs(gv(x[0], x[1], hint).0) <= 1e3 * tol {
                            seeds.push(x);
                        }
                    }
                }
            }
        }
        seeds
    };
    // the grid, then known points (their parameters on P): those only start a branch the
    // grid's seeds did not reach (a known point can be a special one, e.g. on a tangency)
    let mut known: Vec<V2> = Vec::new();
    for x in at {
        let (u, v, d) = eval::invert(g, p, *x, None, bp);
        if d > 100.0 * tol {
            continue;
        }
        // only where the surfaces cross (a tangential contact is no place to start a leg)
        let e = eval::surf(g, p, u, v);
        let Some(np) = unit(cross(e.su, e.sv), 1e-300) else { continue };
        let (_, nq) = fval(g, q, e.p, &mut hint);
        let Some(nq) = unit(nq, 1e-300) else { continue };
        if len(cross(np, nq)) > 1e-4 {
            known.push([u, v]);
        }
    }
    let mut seeds = scan(nu, nv, &mut hint);
    if nu2 > nu || nv2 > nv {
        let extra = scan(nu2, nv2, &mut hint);
        seeds.extend(extra);
    }
    let n_grid = seeds.len();
    seeds.extend(known);
    let inbox = |x: V2| -> bool {
        (per[0] > 0.0 || (x[0] >= bp[0] - 1e-12 && x[0] <= bp[1] + 1e-12)) && (per[1] > 0.0 || (x[1] >= bp[2] - 1e-12 && x[1] <= bp[3] + 1e-12))
    };
    // near a tangential contact (normals within ~11 degrees): Newton on grad G = 0 from
    // x; the contact if it converges onto the curve (G = 0 there)
    let crit = |x: V2, hint: &mut Option<V2>| -> Option<V2> {
        let (_, g0, e) = gv(x[0], x[1], hint);
        let np = unit(cross(e.su, e.sv), 1e-300)?;
        let (_, nq) = fval(gr, q, e.p, hint);
        if len(cross(np, nq)) > 0.2 * len(nq) {
            return None;
        }
        let (ku, kv) = (1e-6 * hu, 1e-6 * hv);
        let mut y = x;
        let mut g = g0;
        for _ in 0..30 {
            let (a, b) = (gv(y[0] + ku, y[1], hint).1, gv(y[0] - ku, y[1], hint).1);
            let (c, d) = (gv(y[0], y[1] + kv, hint).1, gv(y[0], y[1] - kv, hint).1);
            let h = [(a[0] - b[0]) / (2.0 * ku), (a[1] - b[1]) / (2.0 * ku), (c[0] - d[0]) / (2.0 * kv), (c[1] - d[1]) / (2.0 * kv)];
            let det = h[0] * h[3] - h[2] * h[1];
            if abs(det) < 1e-300 {
                return None;
            }
            // solve [h0 h2; h1 h3] s = -g
            let su = -(g[0] * h[3] - g[1] * h[2]) / det;
            let sv = -(h[0] * g[1] - h[1] * g[0]) / det;
            y = [y[0] + su, y[1] + sv];
            if abs(su) > 4.0 * hu || abs(sv) > 4.0 * hv {
                return None;
            }
            let (f, g2, _) = gv(y[0], y[1], hint);
            g = g2;
            if abs(su) <= 1e-13 * (1.0 + abs(y[0])) && abs(sv) <= 1e-13 * (1.0 + abs(y[1])) {
                return if abs(f) <= 10.0 * tol { Some(y) } else { None };
            }
        }
        None
    };
    let mut branches: Vec<Vec<V2>> = Vec::new();
    let mut closed_flags: Vec<bool> = Vec::new();
    let near = |a: V2, b: V2| -> f64 {
        let mut d = [a[0] - b[0], a[1] - b[1]];
        for k in 0..2 {
            if per[k] > 0.0 {
                d[k] -= per[k] * round(d[k] / per[k]);
            }
        }
        sqrt(d[0] * d[0] / (hu * hu) + d[1] * d[1] / (hv * hv))
    };
    let hmax = (0.25 * dist([b3[0], b3[1], b3[2]], [b3[3], b3[4], b3[5]])).max(1e-9);
    let mut used = alloc::vec![false; seeds.len()];
    for si in 0..seeds.len() {
        if used[si] {
            continue;
        }
        let mut legs: Vec<Vec<V2>> = Vec::new();
        let mut closed = false;
        for dir in [1.0, -1.0] {
            let mut x = seeds[si];
            let mut pts = alloc::vec![x];
            let mut h3 = 0.25 * (hu * len(eval::surf(gr, p, x[0], x[1]).su)).max(hv * len(eval::surf(gr, p, x[0], x[1]).sv)).max(1e-9);
            let mut prev_t: Option<V3> = None;
            let mut sdir = dir;
            for step in 0..20000 {
                // a step far below the tolerance no longer follows a curve (points that
                // close are one point): the surfaces only touch here, and the leg ends
                if h3 < 1e-3 * tol {
                    break;
                }
                let (_, gg, e) = gv(x[0], x[1], &mut hint);
                let gl = sqrt(gg[0] * gg[0] + gg[1] * gg[1]);
                if gl < 1e-300 {
                    break;
                }
                let tuv = [-gg[1] / gl * sdir, gg[0] / gl * sdir];
                let t3 = add(scale(e.su, tuv[0]), scale(e.sv, tuv[1]));
                let l3 = len(t3);
                if l3 < 1e-300 {
                    break;
                }
                if let Some(pt) = prev_t {
                    if dot(pt, t3) < 0.0 {
                        sdir = -sdir;
                        continue;
                    }
                }
                // predictor + corrector, step halved until the turn is small
                let mut ok = None;
                for _ in 0..30 {
                    let s = h3 / l3;
                    let mut y = [x[0] + tuv[0] * s, x[1] + tuv[1] * s];
                    for _ in 0..12 {
                        let (f, g2, _) = gv(y[0], y[1], &mut hint);
                        let n2 = g2[0] * g2[0] + g2[1] * g2[1];
                        if n2 < 1e-300 {
                            break;
                        }
                        y = [y[0] - f * g2[0] / n2, y[1] - f * g2[1] / n2];
                        if abs(f) < 1e-14 * (1.0 + len(e.p)) {
                            break;
                        }
                    }
                    let (_, g3, e3) = gv(y[0], y[1], &mut hint);
                    let gl3 = sqrt(g3[0] * g3[0] + g3[1] * g3[1]);
                    let t3b = add(scale(e3.su, -g3[1] / gl3 * sdir), scale(e3.sv, g3[0] / gl3 * sdir));
                    let ang = dot(unit(t3, 1e-300).unwrap_or(t3), unit(t3b, 1e-300).unwrap_or(t3b));
                    let chord = dist(e3.p, e.p);
                    if ang > 0.99985 && chord < 2.0 * h3 {
                        ok = Some(y);
                        if ang > 0.999_99 {
                            // (no longer than a quarter of the box: a nearly straight
                            // curve must still leave points inside a box it crosses)
                            h3 = min(h3 * 1.5, hmax);
                        }
                        break;
                    }
                    h3 *= 0.5;
                }
                let Some(mut y) = ok else { break };
                prev_t = Some(t3);
                // a tangential contact on the way (the two surfaces' normals parallel, G
                // and its gradient both zero there: arms of the curve cross): the leg ends
                // exactly on it, as the arms through it are branches of their own
                if let Some(c) = crit(y, &mut hint) {
                    let pc = eval::point(gr, p, c[0], c[1]);
                    if dot(sub(pc, e.p), t3) > 0.0 && dist(pc, eval::point(gr, p, y[0], y[1])) <= 2.0 * h3 && inbox(c) {
                        pts.push(c);
                        break;
                    }
                }
                // leaving the box (non-periodic directions): stop on the boundary
                if !inbox(y) {
                    let (mut a, mut c) = (x, y);
                    for _ in 0..40 {
                        let m = [0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])];
                        if inbox(m) { a = m } else { c = m }
                    }
                    y = a;
                    // onto the box side that was crossed, exactly on the curve there
                    let side = if c[0] < bp[0] && per[0] == 0.0 { Some((0, bp[0])) } else if c[0] > bp[1] && per[0] == 0.0 { Some((0, bp[1])) } else if c[1] < bp[2] && per[1] == 0.0 { Some((1, bp[2])) } else if c[1] > bp[3] && per[1] == 0.0 { Some((1, bp[3])) } else { None };
                    if let Some((k, fix)) = side {
                        let mut z = y;
                        z[k] = fix;
                        let mut good = false;
                        for _ in 0..30 {
                            let (f, g2, _) = gv(z[0], z[1], &mut hint);
                            let dd = g2[1 - k];
                            if abs(dd) < 1e-300 {
                                break;
                            }
                            let step = f / dd;
                            z[1 - k] -= step;
                            if abs(step) <= 1e-15 * (1.0 + abs(z[1 - k])) {
                                good = true;
                                break;
                            }
                        }
                        if good && inbox(z) && near(z, y) < 0.5 {
                            y = z;
                        }
                    }
                    pts.push(y);
                    break;
                }
                // closed loop: back at the seed (modulo periods). The step, not only its
                // end, is tested: steps grow up to a quarter of the box, and one can pass
                // the seed with neither end near it (the trace then went round again and
                // again, a branch over the curve many times)
                let back = step > 3 && {
                    let ps = eval::point(gr, p, seeds[si][0], seeds[si][1]);
                    let (px, py) = (e.p, eval::point(gr, p, y[0], y[1]));
                    let d = sub(py, px);
                    let l2 = dot(d, d);
                    let tt = if l2 > 0.0 { (dot(sub(ps, px), d) / l2).clamp(0.0, 1.0) } else { 1.0 };
                    let foot = [x[0] + (y[0] - x[0]) * tt, x[1] + (y[1] - x[1]) * tt];
                    near(foot, seeds[si]) < 0.5 && dist(madd(px, d, tt), ps) < 1.5 * h3
                };
                if back {
                    let s0 = seeds[si];
                    let mut z = s0;
                    for k in 0..2 {
                        if per[k] > 0.0 {
                            z[k] = s0[k] + per[k] * round((y[0 + k] - s0[k]) / per[k]);
                        }
                    }
                    pts.push(z);
                    closed = true;
                    break;
                }
                // runaway in a periodic direction beyond one extra period
                if (per[0] > 0.0 && abs(y[0] - seeds[si][0]) > 2.0 * per[0]) || (per[1] > 0.0 && abs(y[1] - seeds[si][1]) > 2.0 * per[1]) {
                    break;
                }
                pts.push(y);
                x = y;
            }
            legs.push(pts);
            if closed {
                break;
            }
        }
        let mut pts: Vec<V2> = Vec::new();
        if closed {
            pts = core::mem::take(&mut legs[0]);
        } else {
            let a = core::mem::take(&mut legs[0]);
            let bl = if legs.len() > 1 { core::mem::take(&mut legs[1]) } else { Vec::new() };
            pts.extend(bl.iter().rev());
            pts.extend(a.iter().skip(if bl.is_empty() { 0 } else { 1 }));
        }
        // seeds this branch passes (by its segments: steps grow to many grid cells)
        let seg_near = |s: V2, a: V2, b: V2| -> f64 {
            let mut a = a;
            let mut b = b;
            for k in 0..2 {
                if per[k] > 0.0 {
                    let sh = per[k] * round((s[k] - a[k]) / per[k]);
                    a[k] += sh;
                    b[k] += sh;
                }
            }
            let (ax, ay, bx, by, sx, sy) = (a[0] / hu, a[1] / hv, b[0] / hu, b[1] / hv, s[0] / hu, s[1] / hv);
            let (dx, dy) = (bx - ax, by - ay);
            let l2 = dx * dx + dy * dy;
            let t = if l2 > 1e-300 { (((sx - ax) * dx + (sy - ay) * dy) / l2).clamp(0.0, 1.0) } else { 0.0 };
            let (ex, ey) = (ax + t * dx - sx, ay + t * dy - sy);
            sqrt(ex * ex + ey * ey)
        };
        for (k, s) in seeds.iter().enumerate() {
            // a known point only when the branch passes through it (it may be the start of
            // a branch next to this one, smaller than a grid cell)
            let r = if k < n_grid { 0.75 } else { 0.05 };
            if !used[k] && (pts.iter().any(|x| near(*x, *s) < r) || pts.windows(2).any(|w| seg_near(*s, w[0], w[1]) < r)) {
                used[k] = true;
            }
        }
        used[si] = true;
        if pts.len() >= 2 {
            branches.push(pts);
            closed_flags.push(closed);
        }
    }
    // fit each branch through its 3D points (chord-length parameters)
    let mut out = Vec::new();
    for (pts, closed) in branches.into_iter().zip(closed_flags) {
        let p3: Vec<V3> = pts.iter().map(|x| eval::point(g, p, x[0], x[1])).collect();
        let mut ts = alloc::vec![0.0];
        let mut keep = alloc::vec![p3[0]];
        for k in 1..p3.len() {
            let d = dist(p3[k], *keep.last().unwrap());
            if d > 1e-9 * (1.0 + len(p3[k])) {
                ts.push(ts.last().unwrap() + d);
                keep.push(p3[k]);
            }
        }
        if keep.len() < 2 {
            continue;
        }
        // outside the box: no point in it, and no pair of known points (edge crossings of
        // these faces) on its chords - long steps can pass a corner of the box between points
        let on_chord = |x: V3| keep.windows(2).any(|w| {
            let d = sub(w[1], w[0]);
            let l2 = dot(d, d);
            let t = if l2 > 1e-300 { (dot(sub(x, w[0]), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
            dist(madd(w[0], d, t), x) <= 10.0 * tol + 0.01 * sqrt(l2)
        });
        if keep.iter().all(|x| x[0] < b3[0] - tol || x[0] > b3[3] + tol || x[1] < b3[1] - tol || x[1] > b3[4] + tol || x[2] < b3[2] - tol || x[2] > b3[5] + tol) && {
            // (in and out: two distinct known points; one alone may be a mere touch)
            let on: Vec<V3> = at.iter().copied().filter(|x| on_chord(*x)).collect();
            !on.iter().any(|x| on.iter().any(|y| dist(*x, *y) > 100.0 * tol))
        } {
            continue;
        }
        let (c, t) = fit_refined(g, p, q, keep, tol)?;
        // the same curve traced again (from a seed the first trace's chords passed too
        // far from to claim): a branch lying on one already kept is dropped, and one
        // that the new branch covers is replaced by it
        let on = |g: &Geo, a: (u32, [f64; 2]), b: &Branch| (1..8).all(|k| {
            let x = eval::curve_pt(g, a.0, a.1[0] + (a.1[1] - a.1[0]) * k as f64 / 8.0);
            eval::project_curve(g, b.c, b.t[0], b.t[1], x).1 <= 10.0 * tol
        });
        if out.iter().any(|o| on(g, (c, t), o)) {
            continue;
        }
        let nb = Branch { c, t, closed, tangent: false };
        out.retain(|o| !on(g, (o.c, o.t), &nb));
        out.push(nb);
    }
    Ok(Ss::Curves(out))
}

/// A closed traced branch fitted again to start (and end) at parameter t of its curve,
/// so a vertex there needs no second vertex at the old start.
pub fn restart_closed(g: &mut Geo, br: &Branch, t: f64, s1: u32, s2: u32, tol: f64) -> R<Branch> {
    let per = br.t[1] - br.t[0];
    let n = match &g.curves[br.c as usize] {
        Curve::Nurbs(h) => (h.n[0] as usize).clamp(16, 512),
        _ => 128,
    };
    let mut pts: Vec<V3> = Vec::with_capacity(n + 1);
    let (mut h1, mut h2) = (None, None);
    for k in 0..n + 1 {
        let mut u = t + per * k as f64 / n as f64;
        if u > br.t[1] {
            u -= per;
        }
        let x = onto_both(g, s1, s2, eval::curve_pt(g, br.c, u.clamp(br.t[0], br.t[1])), &mut h1, &mut h2);
        if pts.last().map_or(true, |q| dist(*q, x) > 1e-9 * (1.0 + len(x))) || k == n {
            pts.push(x);
        }
    }
    let (c, tt) = fit_refined(g, s1, s2, pts, tol)?;
    Ok(Branch { c, t: tt, closed: true, tangent: br.tangent })
}

/// Point on both surfaces nearest to x (Newton on the two distance functions), the
/// projections started from the hints (a nearby point's feet), which it updates.
fn onto_both(g: &Geo, s1: u32, s2: u32, x: V3, h1: &mut Option<V2>, h2: &mut Option<V2>) -> V3 {
    let mut x = x;
    for _ in 0..8 {
        let (f1, n1) = fval(g, s1, x, h1);
        let (f2, n2) = fval(g, s2, x, h2);
        let (a, b, c) = (dot(n1, n1), dot(n1, n2), dot(n2, n2));
        let det = a * c - b * b;
        if abs(det) < 1e-24 {
            break;
        }
        let (k1, k2) = ((-f1 * c + f2 * b) / det, (-f2 * a + f1 * b) / det);
        x = add(x, add(scale(n1, k1), scale(n2, k2)));
        if abs(f1) + abs(f2) < 1e-15 * (1.0 + len(x)) {
            break;
        }
    }
    x
}

/// Cubic interpolation through intersection points (chord-length parameters), refined:
/// every interval whose fitted midpoint is off either surface gets the exact
/// intersection point there, until within 1e-9 relative or 4 rounds.
fn fit_refined(g: &mut Geo, s1: u32, s2: u32, pts: Vec<V3>, tol: f64) -> R<(u32, [f64; 2])> {
    // finite points, no two in a row the same (chord-length parameters must increase)
    let mut pts: Vec<V3> = pts.into_iter().filter(|x| x.iter().all(|c| c.is_finite())).collect();
    pts.dedup_by(|a, b| dist(*a, *b) <= 1e-12 * (1.0 + len(*b)));
    if pts.len() < 2 {
        return Err(crate::err::Error::new(crate::err::Code::NotConverged, u32::MAX, pts.len() as f64));
    }
    let scale_ = pts.iter().map(|x| len(*x)).fold(1.0, max);
    let target = min(1e-9 * scale_, 0.1 * tol);
    let mut last = None;
    let mut ts: Vec<f64> = Vec::new();
    for round in 0..5 {
        ts = alloc::vec![0.0];
        for k in 1..pts.len() {
            ts.push(ts[k - 1] + dist(pts[k], pts[k - 1]).max(1e-12));
        }
        let flat: Vec<f64> = pts.iter().flat_map(|x| *x).collect();
        let deg = 3.min(pts.len() - 1);
        let (kn, cp) = crate::fit::interpolate(&ts, &flat, 3, deg)?;
        let cps: Vec<V3> = cp.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
        let c = g.nurbs_curve(deg as u32, &cps, None, &kn)?;
        last = Some((c, [ts[0], ts[ts.len() - 1]]));
        if round == 4 || pts.len() > 8192 {
            break;
        }
        let gr = &*g;
        let mut add_: Vec<(usize, V3)> = Vec::new();
        let (mut h1, mut h2) = (None, None);
        for k in 0..pts.len() - 1 {
            let m = eval::curve_pt(gr, c, 0.5 * (ts[k] + ts[k + 1]));
            let e = abs(fval(gr, s1, m, &mut h1).0).max(abs(fval(gr, s2, m, &mut h2).0));
            if e > target {
                // (the solve can fail where a surface is singular, e.g. at a cone's apex:
                // a non-finite point, or one thrown far from the interval, is no refinement)
                let x = onto_both(gr, s1, s2, m, &mut h1, &mut h2);
                let span = dist(pts[k], pts[k + 1]);
                if x.iter().all(|c| c.is_finite()) && dist(x, m) <= span && dist(x, pts[k]) > 1e-9 * scale_ && dist(x, pts[k + 1]) > 1e-9 * scale_ {
                    add_.push((k + 1, x));
                }
            }
        }
        if add_.is_empty() {
            break;
        }
        for (k, x) in add_.into_iter().rev() {
            pts.insert(k, x);
        }
    }
    let (c, dom) = last.unwrap();
    Ok(compact(g, s1, s2, c, dom, ts.len(), target).unwrap_or((c, dom)))
}

/// The same intersection with fewer spans: a degree-7 spline through exact intersection
/// points spread evenly over the dense cubic `c` (by its parameter, near arc length), at
/// their own chord-length parameters, on its own domain. Its error falls with the eighth
/// power of the spacing where the cubic's falls with the fourth: at the same accuracy it
/// needs several times fewer points (about five times fewer on a pipe tee), where the
/// surfaces cross at an angle (above about 11 degrees) all along. Each try is
/// measured against both surfaces at eight points a span; the count grows by a third
/// until within `target`, and the cubic stays when the new curve would not be smaller.
fn compact(g: &mut Geo, s1: u32, s2: u32, c: u32, dom: [f64; 2], nd: usize, target: f64) -> Option<(u32, [f64; 2])> {
    let mut m = nd / 16;
    if m < 8 {
        return None;
    }
    // only where the surfaces cross at an angle all along: near a tangency the
    // intersection turns ever faster (its curvature grows as the angle closes), which the
    // trace follows with crowded points and an even spacing would not
    {
        let gr = &*g;
        let (mut h1, mut h2) = (None, None);
        for i in 0..nd + 1 {
            let p = eval::curve_pt(gr, c, dom[0] + (dom[1] - dom[0]) * i as f64 / nd as f64);
            let (n1, n2) = (fval(gr, s1, p, &mut h1).1, fval(gr, s2, p, &mut h2).1);
            let (l1, l2) = (len(n1), len(n2));
            if !(l1 > 0.0 && l2 > 0.0) || len(cross(n1, n2)) < 0.2 * l1 * l2 {
                return None;
            }
        }
    }
    while 2 * m < nd {
        // (a degree-7 spline through m + 1 points: m + 7 control points)
        let gr = &*g;
        let (mut h1, mut h2) = (None, None);
        let mut pts: Vec<V3> = Vec::with_capacity(m + 1);
        for i in 0..m + 1 {
            let p = eval::curve_pt(gr, c, dom[0] + (dom[1] - dom[0]) * i as f64 / m as f64);
            let e = if i == 0 || i == m { p } else { onto_both(gr, s1, s2, p, &mut h1, &mut h2) };
            if !e.iter().all(|v| v.is_finite()) || dist(e, p) > 1e-6 * (1.0 + len(p)) {
                return None;
            }
            pts.push(e);
        }
        let mut t = alloc::vec![0.0];
        for i in 1..m + 1 {
            t.push(t[i - 1] + dist(pts[i], pts[i - 1]).max(1e-12));
        }
        let flat: Vec<f64> = pts.iter().flat_map(|x| *x).collect();
        let (kn, cp) = crate::fit::interpolate(&t, &flat, 3, 7).ok()?;
        let cps: Vec<V3> = cp.chunks(3).map(|q| [q[0], q[1], q[2]]).collect();
        let q = g.nurbs_curve(7, &cps, None, &kn).ok()?;
        let gr = &*g;
        let mut worst: f64 = 0.0;
        'chk: for i in 0..m {
            for j in 1..8 {
                let p = eval::curve_pt(gr, q, t[i] + (t[i + 1] - t[i]) * j as f64 / 8.0);
                worst = worst.max(abs(fval(gr, s1, p, &mut h1).0).max(abs(fval(gr, s2, p, &mut h2).0)));
                if worst > target {
                    break 'chk;
                }
            }
        }
        if worst <= target {
            return Some((q, [0.0, t[m]]));
        }
        m += (m + 2) / 3;
    }
    None
}

/// Largest deviation of curve c over [t0, t1] from both surfaces (measured, for the
/// tolerance of a traced section edge).
pub fn deviation(g: &Geo, c: u32, t: [f64; 2], s1: u32, s2: u32) -> f64 {
    let mut m: f64 = 0.0;
    let (mut h1, mut h2) = (None, None);
    for i in 0..64 + 1 {
        let p = eval::curve_pt(g, c, t[0] + (t[1] - t[0]) * (i as f64 + 0.5) / 65.0);
        m = m.max(abs(fval(g, s1, p, &mut h1).0)).max(abs(fval(g, s2, p, &mut h2).0));
    }
    m
}

/// Size of the smallest closed contour surface s can cut within the 3D box b: its
/// radius (the least one over the box for a cone, the tube for a torus); INF if unknown.
fn feature(g: &Geo, s: u32, b: &[f64; 6]) -> f64 {
    match &g.surfs[s as usize] {
        Surf::Cyl { r, .. } | Surf::Sphere { r, .. } | Surf::Torus { r, .. } => *r,
        Surf::Cone { r, a, .. } => {
            let v = param_box(g, s, b);
            let (r0, r1) = (r + v[2] * sin(*a), r + v[3] * sin(*a));
            if r0 * r1 <= 0.0 { 0.05 * dist([b[0], b[1], b[2]], [b[3], b[4], b[5]]) } else { min(abs(r0), abs(r1)) }
        }
        _ => f64::INFINITY,
    }
}

/// Parameter box of surface s covering the 3D box b (for the public API).
pub fn param_box(g: &Geo, s: u32, b: &[f64; 6]) -> [f64; 4] {
    let corners: Vec<V3> = (0..8).map(|k| [b[(k & 1) * 3], b[1 + ((k >> 1) & 1) * 3], b[2 + ((k >> 2) & 1) * 3]]).collect();
    let span = |f: &dyn Fn(V3) -> f64| -> [f64; 2] {
        let (mut lo, mut hi) = (f64::MAX, f64::MIN);
        for c in &corners {
            let x = f(*c);
            lo = min(lo, x);
            hi = max(hi, x);
        }
        [lo, hi]
    };
    match &g.surfs[s as usize] {
        Surf::Plane { f } => {
            let (u, v) = (span(&|p| f.to_local(p)[0]), span(&|p| f.to_local(p)[1]));
            [u[0], u[1], v[0], v[1]]
        }
        Surf::Cyl { f, .. } => {
            let h = span(&|p| f.to_local(p)[2]);
            [0.0, TAU, h[0], h[1]]
        }
        Surf::Cone { f, a, .. } => {
            let h = span(&|p| f.to_local(p)[2]);
            let ca = cos(*a);
            let r = dist([b[0], b[1], b[2]], [b[3], b[4], b[5]]);
            [0.0, TAU, min(h[0] / ca, h[1] / ca) - r, max(h[0] / ca, h[1] / ca) + r]
        }
        Surf::Sphere { .. } => [0.0, TAU, -HALF_PI, HALF_PI],
        Surf::Torus { .. } => [0.0, TAU, 0.0, TAU],
        Surf::Nurbs(h) => {
            let (u, v) = (g.domain(h, 0), g.domain(h, 1));
            [u[0], u[1], v[0], v[1]]
        }
        Surf::Extrusion { c, d } => {
            let v = span(&|p| dot(p, *d));
            let u = match &g.curves[*c as usize] {
                Curve::Line { o, d: ld } => span(&|p| dot(sub(p, *o), *ld)),
                _ => eval::curve_domain(g, *c),
            };
            let o = eval::curve_pt(g, *c, u[0]);
            [u[0], u[1], v[0] - dot(o, *d) - 1.0, v[1] - dot(o, *d) + 1.0]
        }
        Surf::Revolution { c, .. } => {
            let d = eval::curve_domain(g, *c);
            [0.0, TAU, d[0], d[1]]
        }
        Surf::Offset { s: base, .. } => param_box(g, *base, b),
    }
}
