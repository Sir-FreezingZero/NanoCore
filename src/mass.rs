//! Mass properties and bounding boxes of B-rep shapes, computed on the exact geometry.
//!
//! Integration: every surface integral over a trimmed face D in (u,v) is turned into a
//! boundary integral by Green's theorem, as OCCT's BRepGProp does:
//!     integral_D f du dv = loop_integral_{dD} F(u,v) dv,  F(u,v) = int_{u_ref}^{u} f(s,v) ds
//! The outer integral follows each edge's pcurve; both use 8-point Gauss-Legendre on
//! segments short enough that trigonometric and rational integrands converge to
//! round-off. Volume integrals use the divergence theorem on the face integrands.
//! Faces must have pcurves and loops that run counter-clockwise in (u,v) with material
//! on the left (the kernel's face convention); the face reference's orientation flips
//! the normal.

use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::geom::{Curve, Curve2, Geo, Surf};
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

const GX: [f64; 4] = [0.183_434_642_495_649_8, 0.525_532_409_916_329, 0.796_666_477_413_626_7, 0.960_289_856_497_536_3];
const GW: [f64; 4] = [0.362_683_783_378_362, 0.313_706_645_877_887_3, 0.222_381_034_453_374_5, 0.101_228_536_290_376_3];

// 4-point rule (exact to degree 7) for polynomial integrands (planar faces)
const G4X: [f64; 2] = [0.339_981_043_584_856_3, 0.861_136_311_594_052_6];
const G4W: [f64; 2] = [0.652_145_154_862_546_1, 0.347_854_845_137_453_9];

/// Gauss-Legendre nodes mapped to [a, b]: 8 points, or 4 when `low`.
fn gauss_n(a: f64, b: f64, low: bool, f: &mut dyn FnMut(f64, f64)) {
    let (m, h) = (0.5 * (a + b), 0.5 * (b - a));
    let (x, w): (&[f64], &[f64]) = if low { (&G4X, &G4W) } else { (&GX, &GW) };
    for i in 0..x.len() {
        f(m - h * x[i], h * w[i]);
        f(m + h * x[i], h * w[i]);
    }
}
#[cfg(test)]
fn gauss(a: f64, b: f64, f: &mut dyn FnMut(f64, f64)) {
    gauss_n(a, b, false, f)
}

const SEG: f64 = PI / 8.0;

/// Insertion sort (short lists; no generic sort instantiation).
fn sort_f(v: &mut [f64]) {
    for i in 1..v.len() {
        let mut j = i;
        while j > 0 && v[j - 1] > v[j] {
            v.swap(j - 1, j);
            j -= 1;
        }
    }
}
const INF: f64 = f64::INFINITY;

fn curve_step(g: &Geo, c: u32) -> f64 {
    match &g.curves[c as usize] {
        Curve::Line { .. } => INF,
        Curve::Conic { .. } => SEG,
        Curve::Nurbs(h) => {
            let d = g.domain(h, 0);
            (d[1] - d[0]) / (2 * (h.n[0] - h.deg[0] as u32)) as f64
        }
    }
}

/// Largest u and v step over which integrands of surface s are smooth enough for one
/// 8-point Gauss segment.
pub fn steps(g: &Geo, s: u32) -> [f64; 2] {
    match &g.surfs[s as usize] {
        Surf::Plane { .. } => [INF, INF],
        Surf::Cyl { .. } | Surf::Cone { .. } => [SEG, INF],
        Surf::Sphere { .. } | Surf::Torus { .. } => [SEG, SEG],
        Surf::Nurbs(h) => {
            // half a span; along a finely fitted direction, its shortest geometric segment
            let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
            let st = |d: usize, r: [f64; 2]| match fine_cuts(g, h, d) {
                Some(c) => c.windows(2).map(|x| x[1] - x[0]).fold(INF, min),
                None => (r[1] - r[0]) / (2 * (h.n[d] - h.deg[d] as u32)) as f64,
            };
            [st(0, du), st(1, dv)]
        }
        Surf::Extrusion { c, .. } => [curve_step(g, *c), INF],
        Surf::Revolution { c, .. } => [SEG, curve_step(g, *c)],
        Surf::Offset { s: b, .. } => {
            let t = steps(g, *b);
            [t[0].min(SEG * 2.0), t[1].min(SEG * 2.0)]
        }
    }
}

/// Gauss segment ends along direction d of a finely fitted B-spline surface (cubic or
/// higher, all interior knots simple, sixteen spans or more: an interpolant of a smooth
/// shape, as rolling-ball blends and lofts are): runs of knot spans that turn by at most
/// half the step a cylinder gets (the control net's turning, which bounds the surface's). Over such a run the integrand is smooth to the fit's own
/// accuracy (the joints are C2 or better, their jumps of the fit's size), so 8 Gauss points
/// take it as they take a cylinder's eighth of a turn; per span they were wasted.
/// None where the spline is not of that kind (designed shapes keep their joints).
fn fine_cuts(g: &Geo, h: &crate::geom::Nurbs, d: usize) -> Option<Vec<f64>> {
    let (o, nk) = if d == 0 { h.knots_u() } else { h.knots_v() };
    let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
    let dim = h.dim as usize;
    let cp = |i: usize, r: usize| -> V3 {
        let j = if d == 0 { i * nv + r } else { r * nv + i };
        let b = h.cps() + j * dim;
        let w = if h.rational { g.reals[h.weights() + j] } else { 1.0 };
        [g.reals[b] / w, g.reals[b + 1] / w, if dim > 2 { g.reals[b + 2] / w } else { 0.0 }]
    };
    fine_runs(&g.reals[o..o + nk], h.deg[d] as usize, h.n[d] as usize, if d == 0 { nv } else { nu }, &cp)
}

/// `fine_cuts` for a fitted 3D curve (an intersection traced and interpolated).
pub(crate) fn fine_cuts3(g: &Geo, h: &crate::geom::Nurbs) -> Option<Vec<f64>> {
    let (o, nk) = h.knots_u();
    let dim = h.dim as usize;
    let cp = |i: usize, _: usize| -> V3 {
        let b = h.cps() + i * dim;
        let w = if h.rational { g.reals[h.weights() + i] } else { 1.0 };
        [g.reals[b] / w, g.reals[b + 1] / w, g.reals[b + 2] / w]
    };
    fine_runs(&g.reals[o..o + nk], h.deg[0] as usize, h.n[0] as usize, 1, &cp)
}

/// The runs of knot spans of a fitted spline (knots k, degree deg, n control points in
/// each of `rows` rows given by cp): None unless cubic or higher with all interior knots
/// simple and sixteen spans or more.
fn fine_runs(k: &[f64], deg: usize, n: usize, rows: usize, cp: &dyn Fn(usize, usize) -> V3) -> Option<Vec<f64>> {
    if deg < 3 || n < deg + 16 || (deg..n).any(|i| !(k[i + 1] > k[i])) {
        return None;
    }
    // turning at each control point, the most over the rows
    let mut turn = alloc::vec![0.0f64; n];
    for r in 0..rows {
        for i in 1..n - 1 {
            let (a, b) = (sub(cp(i, r), cp(i - 1, r)), sub(cp(i + 1, r), cp(i, r)));
            let (la, lb) = (len(a), len(b));
            if la > 0.0 && lb > 0.0 {
                turn[i] = turn[i].max(acos((dot(a, b) / (la * lb)).clamp(-1.0, 1.0)));
            }
        }
    }
    // (control i's turning counted at its Greville abscissa)
    let grev = |i: usize| k[i + 1..i + deg + 1].iter().sum::<f64>() / deg as f64;
    let mut out = alloc::vec![k[deg]];
    let (mut acc, mut i) = (0.0, 0);
    for j in deg + 1..=n {
        while i < n && grev(i) <= k[j] {
            acc += turn[i];
            i += 1;
        }
        if j == n || acc > 0.5 * SEG {
            out.push(k[j]);
            acc = 0.0;
        }
    }
    Some(out)
}

/// One oriented boundary use of an edge in a face: 2D curve and traversal range.
#[derive(Clone, Copy, Debug)]
pub struct Use {
    pub e: S,
    pub c2: u32,
    pub t0: f64,
    pub t1: f64,
    pub wire: u32,
}

/// The face's boundary as pcurve uses, in loop order, ignoring the face reference's own
/// orientation (loops are intrinsic to the face entity).
pub fn uses(st: &Store, f: S) -> R<Vec<Use>> {
    let s = st.f[f.i()].s;
    let mut out = Vec::new();
    for (wi, w) in st.kids(f.fwd()).iter().enumerate() {
        for &e in st.kids(*w) {
            let r = e.rev() ^ w.rev();
            let pc = match st.pcurve(e, s) {
                Some(p) => p,
                None => return fail(Code::Geometry, e.0, s as f64),
            };
            let c2 = if r && pc[1] != NONE { pc[1] } else { pc[0] };
            let t = st.e[e.i()].t;
            let (t0, t1) = if r { (t[1], t[0]) } else { (t[0], t[1]) };
            out.push(Use { e: S(e.0 ^ if w.rev() { 0x1000_0000 } else { 0 }), c2, t0, t1, wire: wi as u32 });
        }
    }
    Ok(out)
}

/// Number of Gauss segments for a pcurve use.
pub fn nseg(g: &Geo, u: &Use, st: [f64; 2]) -> usize {
    let span = (u.t1 - u.t0).abs();
    let n = match &g.curves2[u.c2 as usize] {
        Curve2::Line { d, .. } => {
            let du = (d[0] * span).abs() / st[0];
            let dv = (d[1] * span).abs() / st[1];
            du.max(dv)
        }
        Curve2::Conic { a, .. } => {
            let k = (a * span / st[0].min(st[1])).max(span / SEG);
            k.max(span / (SEG * 0.5))
        }
        Curve2::Nurbs(h) => {
            let d = g.domain(h, 0);
            (span / (d[1] - d[0]) * (h.n[0] - h.deg[0] as u32) as f64).max(span / SEG)
        }
    };
    let n = if n.is_finite() { n } else { 1.0 };
    (ceil(n) as usize).clamp(1, 1024)
}

/// Integrated quantities (all relative to the reference point c0):
/// 0 area, 1 volume, 2..5 first volume moments, 5..8 int x^2,y^2,z^2 dV,
/// 8..11 int xy, xz, yz dV, 11..14 first area moments.
pub type Acc = [f64; 14];

#[inline]
fn integrand(e: &eval::SD, sgn: f64, c0: V3, w: f64, a: &mut Acc) {
    let n = scale(eval::normal(e), sgn);
    let q = sub(e.p, c0);
    let da = len(n);
    let [x, y, z] = q;
    a[0] += w * da;
    a[1] += w * dot(q, n) / 3.0;
    a[2] += w * 0.5 * x * x * n[0];
    a[3] += w * 0.5 * y * y * n[1];
    a[4] += w * 0.5 * z * z * n[2];
    a[5] += w * x * x * x * n[0] / 3.0;
    a[6] += w * y * y * y * n[1] / 3.0;
    a[7] += w * z * z * z * n[2] / 3.0;
    a[8] += w * 0.5 * x * x * y * n[0];
    a[9] += w * 0.5 * x * x * z * n[0];
    a[10] += w * 0.5 * y * y * z * n[1];
    a[11] += w * x * da;
    a[12] += w * y * da;
    a[13] += w * z * da;
}

/// Accumulate one face (with its orientation) into `acc`. `fast` uses one coarse
/// Gauss rule per boundary use (enough for the sign of a volume).
pub fn face(st: &Store, f: S, c0: V3, acc: &mut Acc, fast: bool) -> R<()> {
    let s = st.f[f.i()].s;
    let g = &st.g;
    let sgn = if f.rev() { -1.0 } else { 1.0 };
    let stp = steps(g, s);
    let us = uses(st, f)?;
    let mut uref = f64::NAN;
    // integrands on a plane are polynomials of degree <= 4 per direction: along a line
    // pcurve the 4-point rule is exact (a conic's are trigonometric: not)
    let low = fast || matches!(g.surfs[s as usize], Surf::Plane { .. });
    // an untrimmed B-spline face (boundary = the four iso lines of its domain, as made by
    // lofts and sweeps): tensor Gauss over the knot cells, no nested line integrals
    // (an offset of one too: the same domain, and the base's knots and segments)
    let base = match &g.surfs[s as usize] {
        Surf::Offset { s: b, .. } => *b,
        _ => s,
    };
    if let (Surf::Nurbs(h), false) = (&g.surfs[base as usize], fast) {
        let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
        let mut area = 0.0;
        let mut rect = st.kids(f.fwd()).len() == 1;
        for u in &us {
            let Curve2::Line { o, d } = g.curves2[u.c2 as usize] else {
                rect = false;
                break;
            };
            let e = [o[0] + d[0] * u.t1, o[1] + d[1] * u.t1];
            let b = [o[0] + d[0] * u.t0, o[1] + d[1] * u.t0];
            let on = |x: f64, r: [f64; 2]| abs(x - r[0]) < 1e-12 || abs(x - r[1]) < 1e-12;
            if !((d[1] == 0.0 && on(o[1], dv)) || (d[0] == 0.0 && on(o[0], du))) {
                rect = false;
                break;
            }
            area += b[0] * e[1] - e[0] * b[1];
        }
        let full = 2.0 * (du[1] - du[0]) * (dv[1] - dv[0]);
        if rect && abs(abs(area) - full) <= 1e-9 * full {
            let w = if area > 0.0 { 1.0 } else { -1.0 };
            let knots = |d: usize| -> Vec<f64> {
                let (o, n) = if d == 0 { h.knots_u() } else { h.knots_v() };
                let mut k: Vec<f64> = g.reals[o..o + n].to_vec();
                k.dedup();
                k
            };
            let (ku, kv) = (knots(0), knots(1));
            // rational directions (weights varying along them) are split to about half an
            // average span; polynomial ones keep one segment per knot cell, with the
            // 4-point rule when the cells are many and small
            let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
            let wt = |i: usize, j: usize| if h.rational { g.reals[h.weights() + i * nv + j] } else { 1.0 };
            let ne = |a: f64, b: f64| abs(a - b) > 1e-12 * abs(b);
            let rat = [(0..nu).any(|i| (0..nv).any(|j| ne(wt(i, j), wt(0, j)))), (0..nu).any(|i| (0..nv).any(|j| ne(wt(i, j), wt(i, 0))))];
            let cuts = |k: &[f64], step: f64, r: bool, deg: u8| -> Vec<f64> {
                let mut o = alloc::vec![k[0]];
                for x in k.windows(2).filter(|x| x[1] > x[0]) {
                    let m = if r { ceil((x[1] - x[0]) / step - 1e-9).max(1.0) as usize } else { (deg as usize + 3) / 4 };
                    for i in 1..m + 1 {
                        o.push(x[0] + (x[1] - x[0]) * i as f64 / m as f64);
                    }
                }
                o
            };
            // (not on an offset: its integrand takes the base's second derivatives, two
            // orders less smooth at the knots)
            let (fu, fv) = if base == s { (fine_cuts(g, h, 0), fine_cuts(g, h, 1)) } else { (None, None) };
            let cu = fu.clone().unwrap_or_else(|| cuts(&ku, stp[0], rat[0], h.deg[0]));
            let cv = fv.clone().unwrap_or_else(|| cuts(&kv, stp[1], rat[1], h.deg[1]));

            // the knot cells' own cuts and rules (where runs are not used, or where a run's
            // cell turns out not smooth enough for them)
            let (ou, ov) = (cuts(&ku, stp[0], rat[0], h.deg[0]), cuts(&kv, stp[1], rat[1], h.deg[1]));
            let (ou_l, ov_l) = (!rat[0] && h.deg[0] <= 3 && ou.len() > 17, !rat[1] && h.deg[1] <= 3 && ov.len() > 17);
            let cell = |a: [f64; 2], b: [f64; 2], lu: bool, lv: bool, acc: &mut Acc| {
                gauss_n(a[0], a[1], lu, &mut |uu, wu| {
                    gauss_n(b[0], b[1], lv, &mut |vv, wv| {
                        let e = eval::surf1(g, s, uu, vv);
                        integrand(&e, sgn, c0, w * wu * wv, acc);
                    })
                });
            };
            if fu.is_none() && fv.is_none() {
                for a in ou.windows(2) {
                    for b in ov.windows(2) {
                        cell([a[0], a[1]], [b[0], b[1]], ou_l, ov_l, acc);
                    }
                }
                return Ok(());
            }
            // a run's cell: 8x8 Gauss points over it, accepted where the same over its two
            // halves agrees (the surface smooth across the knots inside: a fit's knots are
            // smooth joints only where its parameter is), else its knot cells one by one
            let inside = |c: &[f64], x: [f64; 2]| -> Vec<f64> {
                let mut v = alloc::vec![x[0]];
                v.extend(c.iter().copied().filter(|k| *k > x[0] && *k < x[1]));
                v.push(x[1]);
                v
            };
            // (one cell found not smooth enough: the fit's parameter is not, and the rest
            // of the face goes by knot cells without trying)
            let mut trust = true;
            for a in cu.windows(2) {
                for b in cv.windows(2) {
                    let (a, b) = ([a[0], a[1]], [b[0], b[1]]);
                    if !trust {
                        for x in inside(&ou, a).windows(2) {
                            for y in inside(&ov, b).windows(2) {
                                cell([x[0], x[1]], [y[0], y[1]], ou_l, ov_l, acc);
                            }
                        }
                        continue;
                    }
                    // (the cell, and its halves at the middle knot of its longer run: the
                    // halves' sum is taken where the two agree)
                    let (iu, iv) = (inside(&ou, a), inside(&ov, b));
                    let (mut e1, mut e2) = ([0.0f64; 14], [0.0f64; 14]);
                    cell(a, b, false, false, &mut e1);
                    if iu.len() >= iv.len() && iu.len() > 2 {
                        let m = iu[iu.len() / 2];
                        cell([a[0], m], b, false, false, &mut e2);
                        cell([m, a[1]], b, false, false, &mut e2);
                    } else if iv.len() > 2 {
                        let m = iv[iv.len() / 2];
                        cell(a, [b[0], m], false, false, &mut e2);
                        cell(a, [m, b[1]], false, false, &mut e2);
                    } else {
                        e2 = e1;
                    }
                    let pm = eval::point(g, s, 0.5 * (a[0] + a[1]), 0.5 * (b[0] + b[1]));
                    let l = len(sub(pm, c0)) + 1.0;
                    if abs(e2[0] - e1[0]) <= 1e-10 * abs(e2[0]) && abs(e2[1] - e1[1]) <= 1e-10 * (abs(e2[1]) + abs(e2[0]) * l) {
                        for j in 0..14 {
                            acc[j] += e2[j];
                        }
                        continue;
                    }
                    trust = false;
                    for x in iu.windows(2) {
                        for y in iv.windows(2) {
                            cell([x[0], x[1]], [y[0], y[1]], ou_l, ov_l, acc);
                        }
                    }
                }
            }
            return Ok(());
        }
    }
    let sk = |d: usize| -> Vec<f64> {
        match &g.surfs[s as usize] {
            Surf::Nurbs(h) => {
                let (o, n) = if d == 0 { h.knots_u() } else { h.knots_v() };
                g.reals[o..o + n].to_vec()
            }
            _ => Vec::new(),
        }
    };
    let (ku, kv) = (sk(0), sk(1));
    let trig = matches!(g.surfs[s as usize], Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } | Surf::Revolution { .. });
    // the nine sample angles and sin, cos of m times them (m = 1..4); multiples of uref
    let mut tab = ([0.0f64; 9], [[0.0f64; 9]; 4], [[0.0f64; 9]; 4]);
    if trig {
        for k in 0..9 {
            tab.0[k] = 2.0 * PI * k as f64 / 9.0;
            for m in 0..4 {
                let (sn, cs) = sincos((m + 1) as f64 * tab.0[k]);
                tab.1[m][k] = sn;
                tab.2[m][k] = cs;
            }
        }
    }
    let mut ra: Option<[(f64, f64); 4]> = None;
    // the inner integral runs along `ia`: u, or on a B-spline v where v has fewer knot
    // spans (by Green's theorem either way; each boundary point then costs the short
    // direction's spans, not the long one's)
    let fine_pc = |u: &Use| match &g.curves2[u.c2 as usize] {
        Curve2::Nurbs(h) => {
            let tot = u.t1 - u.t0;
            let d = g.domain(h, 0);
            let spans = abs(tot) / (d[1] - d[0]) * (h.n[0] - h.deg[0] as u32) as f64;
            spans >= 4.0 * (abs(tot) / SEG).max(1.0)
        }
        _ => false,
    };
    let spans = |k: &[f64]| k.windows(2).filter(|x| x[1] > x[0]).count();
    let ia = if matches!(g.surfs[s as usize], Surf::Nurbs(_)) && !fast && spans(&kv) < spans(&ku) { 1 } else { 0 };
    let kin = if ia == 0 { &ku } else { &kv };
    let stp_per = eval::periods(g, s);
    // one boundary point (u, v) with tangent d and weight w: the inner integral to it
    let mut at = |p: V2, d: V2, w: f64| {
                    if uref.is_nan() {
                        uref = p[ia];
                    }
                    let wv = if ia == 0 { w * d[1] } else { -w * d[0] };
                    if wv == 0.0 {
                        return;
                    }
                    // on a surface of revolution about its frame (u the angle) every
                    // integrand is a trigonometric polynomial of degree <= 4 in u (points
                    // and normals linear in cos u, sin u; |n| free of u): nine samples at
                    // this v give it exactly, and its integral from uref to p[0] in closed form
                    if trig {
                        let mut c = [[0.0f64; 14]; 9];
                        for (k, ck) in c.iter_mut().enumerate() {
                            let e = eval::surf(g, s, tab.0[k], p[1]);
                            integrand(&e, sgn, c0, 1.0, ck);
                        }
                        // sin m x, cos m x for m = 1..4 by the double-angle recurrence
                        let mult = |x: f64| {
                            let (s1, c1) = sincos(x);
                            let mut r = [(s1, c1); 4];
                            for m in 1..4 {
                                let (sp, cp) = r[m - 1];
                                r[m] = (sp * c1 + cp * s1, cp * c1 - sp * s1);
                            }
                            r
                        };
                        let ma = *ra.get_or_insert_with(|| mult(uref));
                        let mb = mult(p[0]);
                        for j in 0..14 {
                            let mut mean = 0.0;
                            for ck in &c {
                                mean += ck[j];
                            }
                            let mut tot = mean / 9.0 * (p[0] - uref);
                            for m in 0..4 {
                                let (mut ac, mut bc) = (0.0, 0.0);
                                for (k, ck) in c.iter().enumerate() {
                                    ac += ck[j] * tab.2[m][k];
                                    bc += ck[j] * tab.1[m][k];
                                }
                                let mf = (m + 1) as f64;
                                tot += (2.0 / 9.0) * (ac * (mb[m].0 - ma[m].0) - bc * (mb[m].1 - ma[m].1)) / mf;
                            }
                            acc[j] += wv * tot;
                        }
                        return;
                    }
                    // inner integral along `ia` from uref to p[ia] at fixed p[ib], cut at
                    // that direction's knots
                    let mut ub = alloc::vec![uref, p[ia]];
                    let (ul, uh) = (uref.min(p[ia]), uref.max(p[ia]));
                    if !fast {
                        ub.extend(kin.iter().filter(|k| **k > ul && **k < uh));
                    }
                    sort_f(&mut ub);
                    let sg = if p[ia] < uref { -1.0 } else { 1.0 };
                    for c in ub.windows(2) {
                        let span = c[1] - c[0];
                        if span <= 0.0 {
                            continue;
                        }
                        let m = if fast { (ceil(span / stp[ia]) as usize).clamp(1, 2) } else { (ceil(span / stp[ia]) as usize).clamp(1, 1024) };
                        let h = span / m as f64;
                        for j in 0..m {
                            let ua = c[0] + h * j as f64;
                            gauss_n(ua, ua + h, low, &mut |uu, wu| {
                                let e = if ia == 0 { eval::surf1(g, s, uu, p[1]) } else { eval::surf1(g, s, p[0], uu) };
                                integrand(&e, sgn, c0, sg * wu * wv, acc);
                            });
                        }
                    }
    };
    for (ui, u) in us.iter().enumerate() {
        let n = if fast { nseg(g, u, stp).min(2) } else { nseg(g, u, stp) };
        // breakpoints: pcurve knots and the points where the pcurve crosses surface knots,
        // so no Gauss segment straddles a joint of lower continuity
        let mut bk = alloc::vec![u.t0, u.t1];
        if !fast {
            match &g.curves2[u.c2 as usize] {
                Curve2::Nurbs(h) => {
                    let (o, k) = h.knots_u();
                    bk.extend_from_slice(&g.reals[o..o + k]);
                }
                Curve2::Line { o, d } => {
                    for (dir, ks) in [(0, &ku), (1, &kv)] {
                        if d[dir] != 0.0 {
                            bk.extend(ks.iter().map(|k| (k - o[dir]) / d[dir]));
                        }
                    }
                }
                _ => {}
            }
        }
        let (lo, hi) = (u.t0.min(u.t1), u.t0.max(u.t1));
        // a curved pcurve on a B-spline: where it crosses the surface's knots too (each
        // component against the interior knots of its direction, found between samples
        // and bisected)
        if !fast && !matches!(g.curves2[u.c2 as usize], Curve2::Line { .. }) && (ku.len() > 2 || kv.len() > 2) {
            let ns = match &g.curves2[u.c2 as usize] {
                Curve2::Nurbs(h) => 4 * h.n[0] as usize,
                _ => 32,
            }
            .max(16);
            for (dir, ks) in [(0usize, &ku), (1, &kv)] {
                if ks.len() < 3 {
                    continue;
                }
                let inner = &ks[1..ks.len() - 1];
                let at = |t: f64| eval::curve2_pt(g, u.c2, t)[dir];
                let mut ta = lo;
                let mut xa = at(lo);
                for i in 1..ns + 1 {
                    let tb = lo + (hi - lo) * i as f64 / ns as f64;
                    let xb = at(tb);
                    let (mn, mx) = (xa.min(xb), xa.max(xb));
                    for &k in inner.iter().filter(|k| **k > mn && **k < mx) {
                        let (mut a, mut b) = (ta, tb);
                        let up = xb > xa;
                        for _ in 0..50 {
                            let m = 0.5 * (a + b);
                            if (at(m) < k) == up { a = m } else { b = m }
                        }
                        bk.push(0.5 * (a + b));
                    }
                    ta = tb;
                    xa = xb;
                }
            }
        }
        bk.retain(|t| *t >= lo && *t <= hi);
        sort_f(&mut bk);
        if u.t1 < u.t0 {
            bk.reverse();
        }
        let tot = u.t1 - u.t0;
        // a fitted pcurve's spans resolve its curve to the fit's accuracy: where they are
        // many (four or more per the step the surface needs), the integrand over one is a
        // smooth function that 4 Gauss points take to rounding, as 8 would
        // (along v the inner integral spans the face across: the outer integrand is not
        // the smooth function of a fine pcurve's span that this assumes, so 8 points)
        let fine = ia == 0 && fine_pc(u);
        for b in bk.windows(2) {
            let piece = b[1] - b[0];
            if abs(piece) <= 1e-15 * (1.0 + abs(tot)) {
                continue;
            }
            let np = (ceil(n as f64 * piece / tot) as usize).max(1);
            let dt = piece / np as f64;
            for k in 0..np {
                let a = b[0] + dt * k as f64;
                gauss_n(a, a + dt, fine || (low && matches!(g.curves2[u.c2 as usize], Curve2::Line { .. })), &mut |t, w| {
                    let [p, d, _] = eval::curve2(g, u.c2, t);
                    at(p, d, w);
                });
            }
        }
        // a gap to the next use of the loop (loose data: trims meeting within their
        // tolerance, not exactly in (u, v)) is closed by the straight (u, v) segment, so
        // the loop bounds a region and the result does not depend on the direction or
        // the reference line of the inner integrals; a whole period is a seam, not a gap
        if !fast {
            let nx = us.iter().skip(ui + 1).find(|x| x.wire == u.wire).or_else(|| us.iter().find(|x| x.wire == u.wire)).unwrap_or(u);
            let a = eval::curve2_pt(g, u.c2, u.t1);
            let b = eval::curve2_pt(g, nx.c2, nx.t0);
            let dd = [b[0] - a[0], b[1] - a[1]];
            let wrap = (0..2).any(|k| stp_per[k] > 0.0 && abs(dd[k]) > 0.5 * stp_per[k]);
            if (dd[0] != 0.0 || dd[1] != 0.0) && !wrap {
                gauss_n(0.0, 1.0, false, &mut |t, w| at([a[0] + dd[0] * t, a[1] + dd[1] * t], dd, w));
            }
        }
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mass {
    pub area: f64,
    pub volume: f64,
    /// centre of mass (of the volume; of the surface when the volume is ~0)
    pub center: V3,
    /// matrix of inertia about the centre, unit density (OCCT MatrixOfInertia convention)
    pub inertia: [V3; 3],
    /// centre of the surface area
    pub area_center: V3,
}

/// Faces under root with composed orientation, one entry per use.
pub fn face_uses(st: &Store, root: S) -> Vec<S> {
    // (down to the faces only: their wires, edges and vertices are not visited)
    fn rec(st: &Store, s: S, v: &mut Vec<S>) {
        match s.kind() {
            Kind::Face => v.push(s),
            Kind::Wire | Kind::Edge | Kind::Vertex => {}
            _ => {
                for &k in st.kids(s) {
                    rec(st, k.xor(s.rev()), v);
                }
            }
        }
    }
    let mut v = Vec::new();
    rec(st, root, &mut v);
    v
}

pub fn props(st: &Store, root: S) -> R<Mass> {
    st.chk(root, None)?;
    let faces = face_uses(st, root);
    // reference point: first vertex (reduces cancellation for models far from the origin)
    let c0 = st.explore(root, Kind::Vertex).first().map(|v| st.v[v.i()].p).unwrap_or([0.0; 3]);
    let mut a: Acc = [0.0; 14];
    for f in faces {
        face(st, f, c0, &mut a, false)?;
    }
    let (area, vol) = (a[0], a[1]);
    let ac = if area != 0.0 { [a[11] / area, a[12] / area, a[13] / area] } else { [0.0; 3] };
    let mut inertia = [[0.0; 3]; 3];
    let center;
    if vol.abs() > 1e-300 {
        let c = [a[2] / vol, a[3] / vol, a[4] / vol];
        let (sx, sy, sz) = (a[5] - vol * c[0] * c[0], a[6] - vol * c[1] * c[1], a[7] - vol * c[2] * c[2]);
        let pxy = a[8] - vol * c[0] * c[1];
        let pxz = a[9] - vol * c[0] * c[2];
        let pyz = a[10] - vol * c[1] * c[2];
        inertia = [[sy + sz, -pxy, -pxz], [-pxy, sx + sz, -pyz], [-pxz, -pyz, sx + sy]];
        center = add(c0, c);
    } else {
        center = add(c0, ac);
    }
    Ok(Mass { area, volume: vol, center, inertia, area_center: add(c0, ac) })
}

/// Signed volume only.
pub fn volume(st: &Store, root: S) -> R<f64> {
    Ok(props(st, root)?.volume)
}

/// Volume of `after` less that of `before`, two solids sharing most of their faces (an
/// operation's input and result): the faces both use add the same to either volume (one
/// origin for both), so only the faces of one and not the other are integrated. Exact as
/// `props`, without the cancellation of two large volumes, at the cost of the change.
pub fn volume_change(st: &Store, before: S, after: S) -> R<f64> {
    volume_change_q(st, before, after, false)
}

/// As `volume_change`, with the coarse rule when `fast`.
pub fn volume_change_q(st: &Store, before: S, after: S, fast: bool) -> R<f64> {
    let (fb, fa) = (face_uses(st, before), face_uses(st, after));
    let c0 = st.explore(before, Kind::Vertex).first().map(|v| st.v[v.i()].p).unwrap_or([0.0; 3]);
    let (mut a, mut b): (Acc, Acc) = ([0.0; 14], [0.0; 14]);
    for &f in &fa {
        if !fb.contains(&f) {
            face(st, f, c0, &mut a, fast)?;
        }
    }
    for &f in &fb {
        if !fa.contains(&f) {
            face(st, f, c0, &mut b, fast)?;
        }
    }
    Ok(a[1] - b[1])
}

/// Coarse signed volume, for deciding a closed shell's orientation. `thin`: worked out in
/// full where it is small for the surface (a thin shell's sides nearly cancel).
pub fn volume_sign(st: &Store, root: S, thin: bool) -> R<f64> {
    let c0 = st.explore(root, Kind::Vertex).first().map(|v| st.v[v.i()].p).unwrap_or([0.0; 3]);
    let mut a: Acc = [0.0; 14];
    for f in face_uses(st, root) {
        face(st, f, c0, &mut a, true)?;
    }
    if thin && abs(a[1]) < 0.01 * a[0] * sqrt(abs(a[0])) {
        return volume(st, root);
    }
    Ok(a[1])
}

// ------------------------------------------------------------------ boundary polygons

/// Sampled uv boundary of a face, one polyline per wire (closed).
pub fn uv_loops(st: &Store, f: S, per_seg: usize) -> R<Vec<Vec<V2>>> {
    let s = st.f[f.i()].s;
    let stp = steps(&st.g, s);
    let mut out: Vec<Vec<V2>> = Vec::new();
    for u in uses(st, f)? {
        if out.len() <= u.wire as usize {
            out.push(Vec::new());
        }
        let n = nseg(&st.g, &u, stp) * per_seg;
        let l = &mut out[u.wire as usize];
        for k in 0..n {
            let t = u.t0 + (u.t1 - u.t0) * k as f64 / n as f64;
            l.push(eval::curve2_pt(&st.g, u.c2, t));
        }
    }
    Ok(out)
}

/// Winding-number point-in-region test over closed polylines.
pub fn inside_uv(loops: &[Vec<V2>], p: V2) -> bool {
    winding_uv(loops, p) != 0
}

/// Winding number of the loops about p (outer loops counter-clockwise, holes clockwise).
pub fn winding_uv(loops: &[Vec<V2>], p: V2) -> i32 {
    let mut w = 0i32;
    for l in loops {
        for i in 0..l.len() {
            let (a, b) = (l[i], l[(i + 1) % l.len()]);
            let side = (b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1]);
            if a[1] <= p[1] {
                if b[1] > p[1] && side > 0.0 {
                    w += 1;
                }
            } else if b[1] <= p[1] && side < 0.0 {
                w -= 1;
            }
        }
    }
    w
}

// ------------------------------------------------------------------ bounding boxes

fn grow(b: &mut [f64; 6], p: V3) {
    for k in 0..3 {
        b[k] = min(b[k], p[k]);
        b[k + 3] = max(b[k + 3], p[k]);
    }
}

/// Extremes of an edge's curve along each axis inside its range.
pub fn edge_box(st: &Store, e: S, b: &mut [f64; 6]) {
    let ed = &st.e[e.i()];
    for v in ed.v {
        grow(b, st.v[v as usize].p);
    }
    if ed.c == NONE {
        return;
    }
    let g = &st.g;
    let [t0, t1] = ed.t;
    match &g.curves[ed.c as usize] {
        Curve::Line { .. } => {}
        Curve::Conic { f, a, b: bb } => {
            let y = f.y();
            for k in 0..3 {
                let base = atan2(bb * y[k], a * f.x[k]);
                for j in -4..4 + 1 {
                    let t = base + PI * j as f64;
                    if t > t0 && t < t1 {
                        grow(b, eval::curve_pt(g, ed.c, t));
                    }
                }
            }
        }
        Curve::Nurbs(_) => {
            let n = 64;
            for k in 0..3 {
                let mut prev = eval::curve(g, ed.c, t0).d1[k];
                for i in 1..n + 1 {
                    let t = t0 + (t1 - t0) * i as f64 / n as f64;
                    let d = eval::curve(g, ed.c, t).d1[k];
                    if d == 0.0 {
                        // a sample on the root itself (a symmetric curve's middle): no sign
                        // change either side of it, but the extreme is here
                        grow(b, eval::curve_pt(g, ed.c, t));
                    } else if prev * d < 0.0 {
                        // bisect + Newton on the derivative's root
                        let (mut lo, mut hi) = (t - (t1 - t0) / n as f64, t);
                        for _ in 0..60 {
                            let m = 0.5 * (lo + hi);
                            let dm = eval::curve(g, ed.c, m).d1[k];
                            if (dm < 0.0) == (prev < 0.0) { lo = m } else { hi = m }
                        }
                        grow(b, eval::curve_pt(g, ed.c, 0.5 * (lo + hi)));
                    }
                    if d != 0.0 {
                        prev = d;
                    }
                }
            }
        }
    }
}

/// Interior critical points of each coordinate on curved faces.
fn face_box(st: &Store, f: S, b: &mut [f64; 6]) -> R<()> {
    let s = st.f[f.i()].s;
    let g = &st.g;
    if matches!(g.surfs[s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Extrusion { .. }) {
        return Ok(()); // ruled: extremes lie on the boundary
    }
    let loops = uv_loops(st, f, 4)?;
    let mut r = [INF, -INF, INF, -INF];
    for l in &loops {
        for p in l {
            r = [min(r[0], p[0]), max(r[1], p[0]), min(r[2], p[1]), max(r[3], p[1])];
        }
    }
    const N: usize = 6;
    for k in 0..3 {
        for i in 0..N {
            for j in 0..N {
                let (mut u, mut v) = (r[0] + (r[1] - r[0]) * (i as f64 + 0.5) / N as f64, r[2] + (r[3] - r[2]) * (j as f64 + 0.5) / N as f64);
                let mut ok = false;
                for _ in 0..30 {
                    let e = eval::surf(g, s, u, v);
                    let (gu, gv) = (e.su[k], e.sv[k]);
                    let (a, bb, c) = (e.suu[k], e.suv[k], e.svv[k]);
                    let det = a * c - bb * bb;
                    if det.abs() < 1e-300 {
                        break;
                    }
                    let du = (c * gu - bb * gv) / det;
                    let dv = (a * gv - bb * gu) / det;
                    u -= du;
                    v -= dv;
                    if du.abs() + dv.abs() < 1e-14 * (1.0 + u.abs() + v.abs()) {
                        ok = true;
                        break;
                    }
                }
                if ok && u >= r[0] && u <= r[1] && v >= r[2] && v <= r[3] && inside_uv(&loops, [u, v]) {
                    grow(b, eval::point(g, s, u, v));
                }
            }
        }
    }
    Ok(())
}

/// Tight axis-aligned box [xmin, ymin, zmin, xmax, ymax, zmax] on exact geometry.
pub fn bbox(st: &Store, root: S) -> R<[f64; 6]> {
    st.chk(root, None)?;
    let mut b = [INF, INF, INF, -INF, -INF, -INF];
    for v in st.explore(root, Kind::Vertex) {
        grow(&mut b, st.v[v.i()].p);
    }
    for e in st.explore(root, Kind::Edge) {
        edge_box(st, e, &mut b);
    }
    for f in st.explore(root, Kind::Face) {
        face_box(st, f, &mut b)?;
    }
    Ok(b)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn gauss_rule_is_exact_to_degree_15() {
        let mut s = 0.0;
        gauss(-1.0, 1.0, &mut |x, w| s += w * x.powi(14));
        assert!((s - 2.0 / 15.0).abs() < 1e-15, "{}", s);
        let mut s = 0.0;
        gauss(0.0, 1.0, &mut |_, w| s += w);
        assert!((s - 1.0).abs() < 1e-15);
    }
    #[test]
    fn winding() {
        let sq = alloc::vec![alloc::vec![[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0]]];
        assert!(inside_uv(&sq, [1.0, 1.0]) && !inside_uv(&sq, [3.0, 1.0]));
    }
}
