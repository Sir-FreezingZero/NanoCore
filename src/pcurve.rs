//! pcurves (2D curves of edges on surfaces), shared by STEP import and Booleans.
//!
//! `compute` finds the pcurve of an edge on a surface: exact for curves lying in a plane
//! (including offset ones) and for iso-parametric curves, otherwise a cubic interpolation
//! of inverted samples refined until within tolerance. Any irreducible gap raises the
//! edge's (and its vertices') tolerance, never silently.

use crate::err::R;
use crate::eval;
use crate::geom::{Curve, Curve2, Geo, Surf};
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

/// Edge tolerances made to cover each pcurve's gap to its 3D curve (sampled four times a
/// span of the longer of the two, at least 16 times), vertices raised with them: what a
/// file that carries no tolerances needs after import (same-parameter, as ShapeFix).
pub fn settle_tol(st: &mut Store, root: S) {
    for f in crate::mass::face_uses(st, root) {
        let s = st.f[f.i()].s;
        let Ok(us) = crate::mass::uses(st, f) else { continue };
        for u in us {
            let ed = st.e[u.e.i()];
            if ed.c == crate::err::NONE {
                continue;
            }
            let spans = |n: Option<u32>| n.map_or(0, |x| x as usize);
            let n3 = match &st.g.curves[ed.c as usize] { crate::geom::Curve::Nurbs(h) => Some(h.n[0]), _ => None };
            let n2 = match &st.g.curves2[u.c2 as usize] { crate::geom::Curve2::Nurbs(h) => Some(h.n[0]), _ => None };
            let n = (4 * spans(n3).max(spans(n2))).max(16);
            let mut gap: f64 = 0.0;
            for k in 0..=n {
                let t = u.t0 + (u.t1 - u.t0) * k as f64 / n as f64;
                let q = eval::curve2(&st.g, u.c2, t)[0];
                gap = gap.max(dist(eval::surf(&st.g, s, q[0], q[1]).p, eval::curve(&st.g, ed.c, t).p));
            }
            if gap > st.tol.eff(ed.tol) {
                st.e[u.e.i()].tol = gap * 1.05;
                for v in ed.v {
                    raise_vtol(st, S::new(Kind::Vertex, v), gap * 1.06);
                }
            }
        }
    }
}

pub fn raise_vtol(st: &mut Store, v: S, d: f64) {
    let lin = st.tol.lin;
    let t = &mut st.v[v.i()].tol;
    if d > *t && d > lin {
        *t = d * 1.001;
    }
}

/// The same 2D curve translated by `sh` (a whole number of periods on periodic surfaces).
pub fn shifted(g: &mut Geo, c: u32, sh: V2) -> R<u32> {
    if sh == [0.0, 0.0] {
        return Ok(c);
    }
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

/// pcurve of edge `e` on surface `s` (in the edge's own parameter).
pub fn compute(st: &mut Store, e: S, s: u32) -> R<u32> {
        let ed = st.e[e.i()];
        if let Surf::Plane { f } = st.g.surfs[s as usize] {
            if let Ok(c) = crate::build::plane_c2(st, e.fwd(), s) {
                return Ok(c);
            }
            // curve parallel to the plane but offset (loose files): exact projection,
            // tolerance raised by the offset
            let ed = st.e[e.i()];
            let l2 = |p: V3| { let q = f.to_local(p); [q[0], q[1]] };
            let y = f.y();
            let c2 = match st.g.curves[ed.c as usize] {
                Curve::Line { o, d } if abs(dot(d, f.z)) < 1e-9 => Some(st.g.line2(l2(o), [dot(d, f.x), dot(d, y)])?),
                Curve::Conic { f: cf, a, b } if abs(abs(dot(cf.z, f.z)) - 1.0) < 1e-12 => Some(st.g.conic2(l2(cf.o), [dot(cf.x, f.x), dot(cf.x, y)], a, b, dot(cf.z, f.z) > 0.0)?),
                Curve::Nurbs(h) => {
                    let n = h.n[0] as usize;
                    let cp = h.cps();
                    let g = &st.g;
                    let q: Vec<V2> = (0..n).map(|i| l2([g.reals[cp + 3 * i], g.reals[cp + 3 * i + 1], g.reals[cp + 3 * i + 2]])).collect();
                    let (ko, nk) = h.knots_u();
                    let k: Vec<f64> = g.reals[ko..ko + nk].to_vec();
                    let w: Option<Vec<f64>> = if h.rational { Some(g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
                    Some(st.g.nurbs_curve2(h.deg[0] as u32, &q, w.as_deref(), &k)?)
                }
                _ => None,
            };
            if let Some(c2) = c2 {
                let g = &st.g;
                let mut gap: f64 = 0.0;
                for i in 0..=8 {
                    let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0;
                    let q = eval::curve2(g, c2, t)[0];
                    gap = gap.max(dist(eval::surf(g, s, q[0], q[1]).p, eval::curve(g, ed.c, t).p));
                }
                if gap < 0.1 {
                    if gap > st.tol.eff(ed.tol) {
                        st.e[e.i()].tol = gap * 1.05;
                        for k in 0..2 {
                            raise_vtol(st, S::new(Kind::Vertex, ed.v[k]), gap * 1.06);
                        }
                    }
                    return Ok(c2);
                }
            }
        }
        let g = &st.g;
        let per = eval::periods(g, s);
        let [t0, t1] = ed.t;
        // a point within the edge's tolerance of a pole is at the pole: its parameter
        // along the collapsed direction says nothing
        let ptol = st.tol.eff(ed.tol);
        // (a derivative times the parameter range it acts over is a length: moving
        // across the whole range in that direction moves less than the tolerance)
        let span = {
            let g = &st.g;
            match &g.surfs[s as usize] {
                Surf::Nurbs(h) => [g.domain(h, 0), g.domain(h, 1)].map(|d| d[1] - d[0]),
                _ => [TAU; 2],
            }
        };
        let at_pole = move |d: V3, p: V3, k: usize| len(d) * span[k] < max(1e-9 * (1.0 + len(p)), ptol);
        // samples with continuous (unwrapped) parameters
        let sample = |g: &crate::geom::Geo, n: usize, seed: Option<V2>| -> Vec<(f64, V2, V3)> {
            let mut out: Vec<(f64, V2, V3)> = Vec::with_capacity(n + 1);
            let mut prev: Option<V2> = None;
            let mut prev_d = 0.0;
            // a sample at a pole carries no parameter along the collapsed direction: the
            // next one is not unwrapped against it there
            let poles = matches!(g.surfs[s as usize], Surf::Sphere { .. } | Surf::Cone { .. } | Surf::Revolution { .. } | Surf::Nurbs(_));
            let mut lost = [false; 2];
            for i in 0..=n {
                let t = t0 + (t1 - t0) * i as f64 / n as f64;
                let q = eval::curve(g, ed.c, t).p;
                let (mut u, mut v, _) = eval::invert(g, s, q, prev.or(seed), [-1e5, 1e5, -1e5, 1e5]);
                if prev.is_none() && seed.is_none() {
                    // first sample of a non-analytic surface: global search over its domain
                    if let Surf::Nurbs(h) = &g.surfs[s as usize] {
                        let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
                        let mut r = eval::project_surf_n(g, s, [du[0], du[1], dv[0], dv[1]], q, 12);
                        // far from the curve: a long B-spline needs a denser seed grid
                        if r.2 > 1e-3 * (1.0 + len(q)) {
                            let r2 = eval::project_surf_n(g, s, [du[0], du[1], dv[0], dv[1]], q, 128);
                            if r2.2 < r.2 {
                                r = r2;
                            }
                        }
                        u = r.0;
                        v = r.1;
                    } else if !matches!(g.surfs[s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } | Surf::Extrusion { .. } | Surf::Revolution { .. }) {
                        let r = eval::project_surf(g, s, crate::step::read::surf_box(g, s), q);
                        let r2 = eval::newton_uv(g, s, [r.0, r.1], q);
                        u = r2.0;
                        v = r2.1;
                    }
                }
                // a seeded projection that landed off the curve (the next turn of a
                // helical B-spline, say): search the whole domain densely instead
                if let Surf::Nurbs(h) = &g.surfs[s as usize] {
                    // (a curve lying off the surface within its tolerance is no reason:
                    // only a jump of the distance from the previous sample past the
                    // tolerance is, however far apart the samples are)
                    let mut d = dist(eval::surf(g, s, u, v).p, q);
                    let jump = out.is_empty() || (d > 10.0 * prev_d && d > ptol);
                    if d > 1e-6 * (1.0 + len(q)) && jump {
                        // the curve is a path on the surface: follow it from the previous
                        // sample in steps short enough for each seed to hold
                        if let Some(&(tp, uvp, _)) = out.last() {
                            for m in [16usize, 128] {
                                let mut w = uvp;
                                for j in 1..=m {
                                    let tj = tp + (t - tp) * j as f64 / m as f64;
                                    let (a, b, _) = eval::invert(g, s, eval::curve(g, ed.c, tj).p, Some(w), [-1e5, 1e5, -1e5, 1e5]);
                                    w = [a, b];
                                }
                                let dm = dist(eval::surf(g, s, w[0], w[1]).p, q);
                                if dm < d {
                                    u = w[0];
                                    v = w[1];
                                    d = dm;
                                }
                                if d <= 10.0 * prev_d || d <= ptol {
                                    break;
                                }
                            }
                        }
                    }
                    let jump = out.is_empty() || (d > 10.0 * prev_d && d > ptol);
                    if d > 1e-6 * (1.0 + len(q)) && jump {
                        let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
                        let r = eval::project_surf_n(g, s, [du[0], du[1], dv[0], dv[1]], q, 1024);
                        if r.2 < d {
                            u = r.0;
                            v = r.1;
                            d = r.2;
                        }
                    }
                    // a curve running just past the side of the surface (a B-spline made
                    // a little short of the face it carries): the face reaches the curve, on
                    // the surface's end spans continued
                    let (du, dv) = (g.domain(h, 0), g.domain(h, 1));
                    let edge = |x: f64, r: [f64; 2]| abs(x - r[0]) <= 1e-12 * (1.0 + abs(r[0])) || abs(x - r[1]) <= 1e-12 * (1.0 + abs(r[1]));
                    if d > 1e-9 * (1.0 + len(q)) && ((per[0] == 0.0 && edge(u, du)) || (per[1] == 0.0 && edge(v, dv))) {
                        let (wu, wv) = eval::newton_uv_ext(g, s, [u, v], q, 0.05); let w = [wu, wv];
                        let dx = dist(eval::surf(g, s, w[0], w[1]).p, q);
                        if dx < 0.5 * d {
                            u = w[0];
                            v = w[1];
                            d = dx;
                        }
                    }
                    prev_d = d;
                }
                if let Some(pp) = prev {
                    for (k, x) in [&mut u, &mut v].into_iter().enumerate() {
                        if per[k] > 0.0 && !lost[k] {
                            *x += per[k] * round((pp[k] - *x) / per[k]);
                        }
                    }
                }
                if poles {
                    let e = eval::surf(g, s, u, v);
                    lost = [at_pole(e.su, e.p, 0), at_pole(e.sv, e.p, 1)];
                    // (a pole sample with an earlier one keeps that one's parameter)
                    if let Some(pp) = prev {
                        if lost[0] {
                            u = pp[0];
                            lost[0] = false;
                        }
                        if lost[1] {
                            v = pp[1];
                            lost[1] = false;
                        }
                    }
                }
                prev = Some([u, v]);
                out.push((t, [u, v], q));
            }
            // singular points (poles): the parameter along the collapsed direction is
            // undefined; its limit along the curve comes from the neighbours on one side
            // (quadratic extrapolation; a plain copy would be off by a spacing's turn)
            let m = out.len();
            for i in 0..m {
                let e = eval::surf(g, s, out[i].1[0], out[i].1[1]);
                for k in 0..2 {
                    if at_pole(if k == 0 { e.su } else { e.sv }, e.p, k) && m > 1 {
                        let x = |j: usize| out[j].1[k];
                        out[i].1[k] = if i + 3 < m {
                            3.0 * (x(i + 1) - x(i + 2)) + x(i + 3)
                        } else if i >= 3 {
                            3.0 * (x(i - 1) - x(i - 2)) + x(i - 3)
                        } else {
                            x(if i + 1 < m { i + 1 } else { i - 1 })
                        };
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
                    if gap > st.tol.eff(st.e[e.i()].tol) {
                        st.e[e.i()].tol = gap * 1.05;
                        for kk in 0..2 {
                            raise_vtol(st, S::new(Kind::Vertex, ed.v[kk]), gap * 1.06);
                        }
                    }
                    return st.g.line2(org, d);
                }
            }
        }
        // interpolation, refined until the midpoints are within tolerance
        let etol = st.tol.eff(ed.tol).max(1e-7);
        // (quintic: the error falls with the sixth power of the spacing, so a few points a
        // span of the 3D curve do)
        // the image of a B-spline is smooth only span by span: a few samples a span
        // do only where the curve is smoother than its knots
        let spans = match &g.curves[ed.c as usize] {
            Curve::Nurbs(h) => h.n[0] as usize,
            _ => 0,
        };
        let mut n = match &g.curves[ed.c as usize] {
            Curve::Nurbs(h) => (h.n[0] as usize / 4).max(16),
            Curve::Conic { .. } => 16 + (ceil((t1 - t0) / (PI / 8.0)) as usize) * 2,
            Curve::Line { .. } => 16,
        };
        let mut best: Option<(u32, f64)> = None;
        for _round in 0..6 {
            let smp = sample(&st.g, n, seed);
            // irreducible part: distance of the 3D curve from the surface at the samples
            let sgap = smp.iter().map(|x| dist(eval::surf(&st.g, s, x.1[0], x.1[1]).p, x.2)).fold(0.0, max);
            let ts: Vec<f64> = smp.iter().map(|x| x.0).collect();
            let uv: Vec<f64> = smp.iter().flat_map(|x| x.1).collect();
            let (kn, cp) = crate::fit::interpolate(&ts, &uv, 2, 5)?;
            let cps: Vec<V2> = cp.chunks(2).map(|q| [q[0], q[1]]).collect();
            let c2 = st.g.nurbs_curve2(5.min(cps.len() as u32 - 1), &cps, None, &kn)?;
            // error at midpoints
            let g = &st.g;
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
            // past a quick try, at least one sample a span
            n = (2 * n).max(spans + 8);
        }
        let (c2, err) = best.unwrap();
        if err > st.tol.eff(st.e[e.i()].tol) {
            st.e[e.i()].tol = err * 1.05;
            for k in 0..2 {
                let v = S::new(Kind::Vertex, ed.v[k]);
                raise_vtol(st, v, err * 1.06);
            }
        }
        Ok(c2)
    }

