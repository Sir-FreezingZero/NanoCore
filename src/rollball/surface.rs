//! The surfaces and curves through a blend's sections.

use super::*;

/// Tangency a fillet keeps with its faces (between the normals, sine of the angle).
pub(super) const ANG: f64 = 1e-6;

/// The rational quadratic arc of a section from q1 to q2 about c: control points and
/// middle weight.
pub(super) fn arc(sec: &Section) -> Option<([V3; 3], f64)> {
    let (a, b) = (sub(sec.q[0], sec.c), sub(sec.q[1], sec.c));
    let r = 0.5 * (len(a) + len(b));
    // a nil section (at a pinch): the point, as a flat arc
    if len(sub(sec.q[0], sec.q[1])) <= 1e-12 * r {
        return Some(([sec.q[0], sec.q[0], sec.q[1]], 1.0));
    }
    let cosf = (dot(a, b) / (len(a) * len(b))).clamp(-1.0, 1.0);
    let half = 0.5 * acos(cosf);
    if !(half > 1e-9) || half > 0.5 * PI - 1e-6 {
        return None;
    }
    let m = unit(add(a, b), 1e-300)?;
    let p1 = madd(sec.c, m, r / cos(half));
    Some(([sec.q[0], p1, sec.q[1]], cos(half)))
}

/// Interpolating data along u (parameters `tau`) of `dim` values per station.
/// (Quintic along the edge: the sections are smooth in it, and the blend's tangency to
/// its faces, which a cubic reaches only with hundreds of stations, comes with a few
/// dozen.)
pub(super) fn interp(tau: &[f64], pts: &[f64], dim: usize) -> R<(Vec<f64>, Vec<f64>)> {
    fit::interpolate(tau, pts, dim, (tau.len() - 1).min(5))
}

/// The fillet surface of a strip (u: tau along the edge, v: arc from side 0 to side 1).
pub(super) fn surface(g: &mut Geo, tau: &[f64], secs: &[Section]) -> R<u32> {
    let mut rows: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for sec in secs {
        let (p, w) = arc(sec).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
        for (j, ww) in [1.0, w, 1.0].iter().enumerate() {
            rows[j].extend_from_slice(&[p[j][0] * ww, p[j][1] * ww, p[j][2] * ww, *ww]);
        }
    }
    let mut kn = Vec::new();
    let mut ctl: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for j in 0..3 {
        let (k, c) = interp(tau, &rows[j], 4)?;
        kn = k;
        ctl[j] = c;
    }
    let nu = ctl[0].len() / 4;
    let deg = kn.len() - nu - 1;
    let mut cps = Vec::with_capacity(nu * 9);
    let mut ws = Vec::with_capacity(nu * 3);
    for i in 0..nu {
        for j in 0..3 {
            let q = &ctl[j][4 * i..4 * i + 4];
            if !(q[3] > 1e-9) {
                return fail(Code::Degenerate, NONE, 1.0);
            }
            cps.extend_from_slice(&[q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            ws.push(q[3]);
        }
    }
    g.nurbs(2, [deg as u32, 2], [nu as u32, 3], &cps, Some(&ws), &kn, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
}

/// A curve (3D, dim 3; or 2D, dim 2) interpolating values at tau.
pub(super) fn curve(g: &mut Geo, tau: &[f64], pts: &[f64], dim: usize) -> R<u32> {
    let (kn, c) = interp(tau, pts, dim)?;
    let n = c.len() / dim;
    g.nurbs(if dim == 3 { 0 } else { 1 }, [(kn.len() - n - 1) as u32, 0], [n as u32, 1], &c, None, &kn, &[])
}

/// How far the curve c3 strays from its pcurve c2 on surface s (both over 0 to 1, n spans).
pub(super) fn strays(g: &Geo, s: u32, c2: u32, c3: u32, n: usize) -> f64 {
    let mut off: f64 = 0.0;
    for j in 0..4 * n {
        let u = (j as f64 + 0.5) / (4 * n) as f64;
        let q = eval::curve2_pt(g, c2, u);
        off = off.max(dist(eval::point(g, s, q[0], q[1]), eval::curve_pt(g, c3, u)));
    }
    off
}

/// The sections' contacts on side k, coordinate by coordinate.
pub(super) fn contacts(secs: &[Section], k: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(3 * secs.len());
    for sec in secs {
        out.extend_from_slice(&sec.q[k]);
    }
    out
}

/// The surface between the contacts of a chamfer's sections: straight across.
pub(super) fn ruled(g: &mut Geo, tau: &[f64], secs: &[Section]) -> R<u32> {
    let (kn, a) = interp(tau, &contacts(secs, 0), 3)?;
    let (_, b) = interp(tau, &contacts(secs, 1), 3)?;
    let n = a.len() / 3;
    let mut cps: Vec<f64> = Vec::with_capacity(6 * n);
    for i in 0..n {
        cps.extend_from_slice(&a[3 * i..3 * i + 3]);
        cps.extend_from_slice(&b[3 * i..3 * i + 3]);
    }
    g.nurbs(2, [(kn.len() - n - 1) as u32, 1], [n as u32, 2], &cps, None, &kn, &[0.0, 0.0, 1.0, 1.0])
}

/// The blend through its sections: a fillet's (`ball`) or a chamfer's.
pub(super) fn skin(g: &mut Geo, ball: bool, tau: &[f64], secs: &[Section]) -> R<u32> {
    if ball { surface(g, tau, secs) } else { ruled(g, tau, secs) }
}

/// One section's own line: the ball's arc or a chamfer's straight one.
pub(super) fn across(g: &mut Geo, ball: bool, sec: &Section) -> Option<u32> {
    if ball {
        let (p, w) = arc(sec)?;
        g.bezier_curve(&p, Some(&[1.0, w, 1.0])).ok()
    } else {
        g.bezier_curve(&sec.q, None).ok()
    }
}

impl Rolling {
    /// How far a skin at u is from the section there: the distance of its borders from the
    /// contacts, and for a fillet the angle (its sine) between its normals and the faces'.
    /// (A fillet is smooth with its faces: later work, an offset above all, relies on it.)
    pub(super) fn misfit(&self, st: &Store, skin: u32, u: f64, sec: &Section) -> (f64, f64) {
        let (mut off, mut angle) = (0.0f64, 0.0f64);
        for k in 0..2 {
            let e = eval::surf(&st.g, skin, u, k as f64);
            off = off.max(dist(e.p, sec.q[k]));
            if self.is_fillet() {
                if let (Some((_, n)), Some(m)) = (self.sides[k].point_normal(st, sec.x[k]), unit(eval::normal(&e), 1e-300)) {
                    angle = angle.max(cross_len(&n, &m));
                }
            }
        }
        (off, angle)
    }
}
