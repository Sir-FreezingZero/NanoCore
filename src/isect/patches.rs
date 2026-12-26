//! A free-form surface as a net of small, nearly flat patches, for lines against it: every
//! patch a line passes near starts one search for a crossing, so none is missed however the
//! surface winds (a thread has many turns along one line). They also tell which part of the
//! surface can be inside a box.

use super::*;

/// One patch: the parameters of its middle, half its extents in them, a ball around it.
struct Patch {
    uv: V2,
    half: V2,
    centre: V3,
    radius: f64,
    /// across it (not of unit length)
    normal: V3,
}

pub struct Patches {
    s: u32,
    all: Vec<Patch>,
}

impl Patches {
    /// The part of surface s in a (u, v) box (u0, u1, v0, v1).
    pub fn new(g: &Geo, s: u32, box_: &[f64; 4]) -> Patches {
        let per = eval::periods(g, s);
        let [nu, nv] = divisions(g, s, box_);
        let (us, vs) = (spread(box_[0], box_[1], nu), spread(box_[2], box_[3], nv));
        let mut corners = Vec::with_capacity(us.len() * vs.len());
        for u in &us {
            for v in &vs {
                let uv = into_domain(g, s, &per, [*u, *v]);
                corners.push(eval::point(g, s, uv[0], uv[1]));
            }
        }
        let mut all = Vec::with_capacity(nu * nv);
        for i in 0..nu {
            for j in 0..nv {
                let at = |di: usize, dj: usize| corners[(i + di) * vs.len() + j + dj];
                let four = [at(0, 0), at(1, 0), at(1, 1), at(0, 1)];
                let centre = scale(add(add(four[0], four[1]), add(four[2], four[3])), 0.25);
                // (some more, for its bulge)
                let radius = 1.3 * four.iter().fold(0.0, |r, p| max(r, dist(*p, centre)));
                let half = [0.5 * (us[i + 1] - us[i]), 0.5 * (vs[j + 1] - vs[j])];
                all.push(Patch { uv: [us[i] + half[0], vs[j] + half[1]], half, centre, radius, normal: cross(sub(four[2], four[0]), sub(four[3], four[1])) });
            }
        }
        Patches { s, all }
    }

    /// The (u, v) box of the patches that come into a 3D box, half a patch wider all round
    /// (it can lie outside the surface's own box by that much). None if none does.
    pub fn within(&self, b: &Box3) -> Option<[f64; 4]> {
        let mut out = [f64::INFINITY, -f64::INFINITY, f64::INFINITY, -f64::INFINITY];
        for p in &self.all {
            if box_dist(b, p.centre) <= p.radius {
                for k in 0..2 {
                    out[2 * k] = min(out[2 * k], p.uv[k] - 2.0 * p.half[k]);
                    out[2 * k + 1] = max(out[2 * k + 1], p.uv[k] + 2.0 * p.half[k]);
                }
            }
        }
        (out[0] <= out[1]).then_some(out)
    }

    /// Where the line o + t d (d of unit length), t in [t0, t1], crosses or touches the surface.
    pub fn line(&self, g: &Geo, o: V3, d: V3, t0: f64, t1: f64, tol: f64) -> Vec<Hit> {
        let mut out: Vec<Hit> = Vec::new();
        let mut take = |hits: &[Hit]| {
            for h in hits {
                if h.t >= t0 && h.t <= t1 && !out.iter().any(|x| abs(x.t - h.t) <= 10.0 * tol) {
                    out.push(*h);
                }
            }
        };
        for p in &self.all {
            let w = sub(p.centre, o);
            let t = dot(w, d);
            let reach = p.radius + tol;
            if t < t0 - reach || t > t1 + reach || dot(w, w) - t * t > reach * reach {
                continue;
            }
            let from = |x: f64, y: f64| ray_meet(g, self.s, o, d, [p.uv[0] + x * p.half[0], p.uv[1] + y * p.half[1]], t, tol);
            let mut lost = false;
            let mut start = |x: f64, y: f64| match from(x, y) {
                Ok(h) => take(h.as_slice()),
                Err(()) => lost = true,
            };
            start(0.0, 0.0);
            // (seen nearly along it, the line can cross a patch twice)
            if abs(dot(p.normal, d)) < 0.3 * len(p.normal) {
                for (x, y) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
                    start(x, y);
                }
            }
            if lost {
                take(&line_surf_n(g, o, d, max(t0, t - reach), min(t1, t + reach), self.s, tol, 12));
            }
        }
        out
    }
}

/// How many patches each way: so many for a knot span or an eighth of a half turn that each is
/// nearly flat.
fn divisions(g: &Geo, s: u32, box_: &[f64; 4]) -> [usize; 2] {
    let along_curve = |c: u32, range: f64| match g.curves[c as usize] {
        Curve::Line { .. } => 1.0,
        Curve::Conic { .. } => 8.0 * range / PI,
        Curve::Nurbs(h) => spans(&h, 0) * range / (g.domain(&h, 0)[1] - g.domain(&h, 0)[0]),
    };
    let ranges = [box_[1] - box_[0], box_[3] - box_[2]];
    let n = match g.surfs[s as usize] {
        Surf::Nurbs(h) => [0, 1].map(|k| spans(&h, k) * ranges[k] / (g.domain(&h, k)[1] - g.domain(&h, k)[0])),
        Surf::Extrusion { c, .. } => [along_curve(c, ranges[0]), 1.0],
        Surf::Revolution { c, .. } => [8.0 * ranges[0] / PI, along_curve(c, ranges[1])],
        Surf::Offset { s, .. } => return divisions(g, s, box_),
        _ => [16.0; 2],
    };
    n.map(|x| (ceil(x) as usize).clamp(2, 96))
}

/// Patches for the whole of a spline's direction k.
fn spans(h: &Nurbs, k: usize) -> f64 {
    let n = (h.n[k] - h.deg[k] as u32) as f64;
    if n <= 8.0 { 4.0 * n } else { 2.0 * n }
}

/// A B-spline's parameters in its domain: wrapped where it is closed (periodic only
/// geometrically), held at its sides elsewhere (a closest approach there is where no step
/// descends). Others are left as they are.
fn into_domain(g: &Geo, s: u32, per: &V2, mut uv: V2) -> V2 {
    if let Some(h) = eval::param_nurbs(g, s) {
        for k in 0..2 {
            let [a, b] = g.domain(h, k);
            uv[k] = if per[k] > 0.0 { a + eval::rem(uv[k] - a, per[k]) } else { uv[k].clamp(a, b) };
        }
    }
    uv
}

/// Where the ray o + t d meets surface s near a seed (u, v, t): Levenberg-Marquardt on
/// |S(u, v) - o - t d|^2, which converges to a crossing or to the ray's closest approach
/// to the surface there. Ok(Some) a crossing; Ok(None) the closest approach is farther
/// than tol (no crossing near the seed); Err no convergence.
pub fn ray_meet(g: &Geo, s: u32, o: V3, d: V3, mut uv: V2, mut t: f64, tol: f64) -> Result<Option<Hit>, ()> {
    let per = eval::periods(g, s);
    let wrap = |uv: V2| into_domain(g, s, &per, uv);
    uv = wrap(uv);
    let mut e = eval::surf1(g, s, uv[0], uv[1]);
    let mut f = sub(e.p, madd(o, d, t));
    let mut lam = 0.0;
    let mut prev = f64::INFINITY;
    for _ in 0..60 {
        let fl = len(f);
        if fl <= 1e-3 * tol {
            break;
        }
        let c = [e.su, e.sv, scale(d, -1.0)];
        // normal equations (J^T J + lam diag) x = -J^T f
        let mut a = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for i in 0..3 {
            for k in 0..3 {
                a[i][k] = dot(c[i], c[k]);
            }
            b[i] = -dot(c[i], f);
        }
        // a parameter at a side of the domain that descent would take past it is held
        if let Some(h) = eval::param_nurbs(g, s) {
            for k in 0..2 {
                let [lo, hi] = g.domain(h, k);
                if per[k] <= 0.0 && ((uv[k] <= lo && b[k] < 0.0) || (uv[k] >= hi && b[k] > 0.0)) {
                    for i in 0..3 {
                        a[k][i] = 0.0;
                        a[i][k] = 0.0;
                    }
                    a[k][k] = 1.0;
                    b[k] = 0.0;
                }
            }
        }
        // a closest approach: the residual square to the surface and the ray
        let gn = sqrt(b[0] * b[0] / a[0][0].max(1e-300) + b[1] * b[1] / a[1][1].max(1e-300) + b[2] * b[2] / a[2][2].max(1e-300));
        if gn <= 1e-4 * fl {
            return Ok((fl <= tol).then(|| Hit { t, uv, p: madd(o, d, t), tangent: true }));
        }
        loop {
            // (damping floored by the trace: a surface collapsed to a point along a side
            // has a zero derivative there)
            let mut m = a;
            let tr = a[0][0] + a[1][1] + a[2][2];
            for i in 0..3 {
                m[i][i] += lam * a[i][i].max(1e-9 * tr);
            }
            let det = dot(cross(m[0], m[1]), m[2]);
            if !(abs(det) > 1e-30 * tr * tr * tr) {
                lam = (lam * 8.0).max(1e-4);
                if lam > 1e12 {
                    return Err(());
                }
                continue;
            }
            // Cramer on the symmetric system
            let x = [dot(cross(m[1], m[2]), b) / det, dot(cross(m[2], m[0]), b) / det, dot(cross(m[0], m[1]), b) / det];
            let at = |k: f64| {
                let (uv2, t2) = (wrap([uv[0] + k * x[0], uv[1] + k * x[1]]), t + k * x[2]);
                let e2 = eval::surf1(g, s, uv2[0], uv2[1]);
                let f2 = sub(e2.p, madd(o, d, t2));
                (uv2, t2, f2, e2)
            };
            // converging only linearly (the residual falling by less than 10 a step): a
            // double root, as where the ray touches the surface; the doubled step
            // (Schroeder's, for multiplicity 2) is quadratic again
            let mut r = at(1.0);
            if lam == 0.0 && fl > 0.1 * prev {
                let r2 = at(2.0);
                if len(r2.2) < len(r.2) {
                    r = r2;
                }
            }
            if len(r.2) < fl {
                prev = fl;
                (uv, t, f, e) = r;
                lam = if lam < 1e-6 { 0.0 } else { lam / 10.0 };
                break;
            }
            lam = (lam * 8.0).max(1e-4);
            if lam > 1e12 {
                // no descent left: a closest approach
                return Ok((fl <= tol).then(|| Hit { t, uv, p: madd(o, d, t), tangent: true }));
            }
        }
    }
    if len(f) <= tol {
        Ok(Some(Hit { t, uv, p: madd(o, d, t), tangent: false }))
    } else {
        Err(())
    }
}
