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
            for k in 0..n + 1 {
                let t = u.t0 + (u.t1 - u.t0) * k as f64 / n as f64;
                let q = eval::curve2_pt(&st.g, u.c2, t);
                gap = gap.max(dist(eval::point(&st.g, s, q[0], q[1]), eval::curve_pt(&st.g, ed.c, t)));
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
                for i in 0..8 + 1 {
                    let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0;
                    let q = eval::curve2_pt(g, c2, t);
                    gap = gap.max(dist(eval::point(g, s, q[0], q[1]), eval::curve_pt(g, ed.c, t)));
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
                st.g.pop_c2(c2);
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
            for i in 0..n + 1 {
                let t = t0 + (t1 - t0) * i as f64 / n as f64;
                let q = eval::curve_pt(g, ed.c, t);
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
                // helical B-spline, a Newton step a turn or two round a surface of
                // revolution): follow the curve from the last sample, and on a B-spline
                // search the whole domain densely
                {
                    let nb = if let Surf::Nurbs(h) = &g.surfs[s as usize] { Some(*h) } else { None };
                    // (a curve lying off the surface within its tolerance is no reason:
                    // only a jump of the distance from the previous sample past the
                    // tolerance is, however far apart the samples are)
                    let mut d = dist(eval::point(g, s, u, v), q);
                    let jump = out.is_empty() || (d > 10.0 * prev_d && d > ptol);
                    // the projection agrees with following the curve: the curve lies off the
                    // surface there, no turn was skipped, and no search can do better
                    let mut held = false;
                    if d > 1e-6 * (1.0 + len(q)) && jump {
                        // the curve is a path on the surface: follow it from the previous
                        // sample in steps short enough for each seed to hold
                        if let Some(&(tp, uvp, _)) = out.last() {
                            for m in [16usize, 128] {
                                let mut w = uvp;
                                for j in 1..m + 1 {
                                    let tj = tp + (t - tp) * j as f64 / m as f64;
                                    let (a, b, _) = eval::invert(g, s, eval::curve_pt(g, ed.c, tj), Some(w), [-1e5, 1e5, -1e5, 1e5]);
                                    w = [a, b];
                                }
                                let dm = dist(eval::point(g, s, w[0], w[1]), q);
                                if dist(eval::point(g, s, w[0], w[1]), eval::point(g, s, u, v)) <= 1e-3 * d {
                                    held = true;
                                    break;
                                }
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
                    let jump = !held && (out.is_empty() || (d > 10.0 * prev_d && d > ptol));
                    if let Some(h) = nb.filter(|_| d > 1e-6 * (1.0 + len(q)) && jump) {
                        let (du, dv) = (g.domain(&h, 0), g.domain(&h, 1));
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
                    if let Some(h) = nb {
                    let (du, dv) = (g.domain(&h, 0), g.domain(&h, 1));
                    // (only where the curve leaves through that side: the gap from the side
                    // point has a part along the surface, outwards; a gap along the normal is
                    // a curve lying off the surface, and the side point is already nearest)
                    let side = |x: f64, r: [f64; 2]| if abs(x - r[0]) <= 1e-12 * (1.0 + abs(r[0])) { -1.0 } else if abs(x - r[1]) <= 1e-12 * (1.0 + abs(r[1])) { 1.0 } else { 0.0 };
                    let es = eval::surf(g, s, u, v);
                    let gap = sub(q, es.p);
                    let out_u = if per[0] == 0.0 { side(u, du) * dot(gap, es.su) / len(es.su).max(1e-300) } else { 0.0 };
                    let out_v = if per[1] == 0.0 { side(v, dv) * dot(gap, es.sv) / len(es.sv).max(1e-300) } else { 0.0 };
                    if d > 1e-9 * (1.0 + len(q)) && out_u.max(out_v) > 0.1 * d {
                        let (wu, wv) = eval::newton_uv_ext(g, s, [u, v], q, 0.05); let w = [wu, wv];
                        let dx = dist(eval::point(g, s, w[0], w[1]), q);
                        if dx < 0.5 * d {
                            u = w[0];
                            v = w[1];
                            d = dx;
                        }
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
                    let gap = smp.iter().map(|x| dist(eval::point(g, s, x.1[0], x.1[1]), x.2)).fold(0.0, max);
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
            let sgap = smp.iter().map(|x| dist(eval::point(&st.g, s, x.1[0], x.1[1]), x.2)).fold(0.0, max);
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
                let uv = eval::curve2_pt(g, c2, t);
                err = err.max(dist(eval::point(g, s, uv[0], uv[1]), eval::curve_pt(g, ed.c, t)));
            }
            let err = err.max(sgap);
            // only the best trial is kept: the others leave no geometry behind
            match best {
                Some(b) if err >= b.1 => st.g.pop_c2(c2),
                Some(b) => best = Some((st.g.supersede_c2(b.0, c2), err)),
                None => best = Some((c2, err)),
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

/// A given 2D curve c2 as the pcurve of edge e on surface s: as it is when it has the
/// edge's own parameter, else re-parameterised (points of the 2D curve matched to the 3D
/// curve's samples, refined to tolerance). The image of c2 is kept, so is the branch of a
/// periodic surface it lies on. None when it does not follow the edge.
pub fn follow(st: &mut Store, e: S, s: u32, c2: u32) -> R<Option<u32>> {
    let ed = st.e[e.i()];
    let g = &st.g;
    // parameter range of the 2D curve: project the edge's end points
    let dom = match &g.curves2[c2 as usize] {
        Curve2::Nurbs(h) => g.domain(h, 0),
        Curve2::Conic { .. } => [-TAU, 2.0 * TAU],
        Curve2::Line { .. } => [-1e9, 1e9],
    };
    let on = |g: &crate::geom::Geo, t: f64| { let q = eval::curve2_pt(g, c2, t); eval::surf(g, s, q[0], q[1]) };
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
    // (four samples a span of the curve at least: a long fitted curve deviates
    // between coarse samples)
    let n = match &g.curves[ed.c as usize] {
        crate::geom::Curve::Nurbs(h) => (4 * h.n[0] as usize).max(32),
        _ => 32,
    };
    let mut sgap: f64 = 0.0;
    for i in 0..n + 1 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / n as f64;
        sgap = sgap.max(dist(on(g, t).p, eval::curve_pt(g, ed.c, t)));
    }
    // same parameterisation as the 3D curve (checked at the edge's own parameters)
    let same = sgap <= st.tol.eff(ed.tol).max(1e-7) * 10.0;
    
    if same {
        if sgap > st.tol.eff(ed.tol) {
            st.e[e.i()].tol = sgap * 1.05;
            for k in 0..2 {
                raise_vtol(st, S::new(Kind::Vertex, ed.v[k]), sgap * 1.06);
            }
        }
        return Ok(Some(c2));
    }
    let p0 = eval::curve_pt(g, ed.c, ed.t[0]);
    let p1 = eval::curve_pt(g, ed.c, ed.t[1]);
    let per = eval::periods(g, s);
    let sbox = crate::step::read::surf_box(g, s);
    let seed_scan = |g: &crate::geom::Geo, q: V3| -> f64 {
        if let Curve2::Line { o, d } = g.curves2[c2 as usize] {
            // closest point in uv to the point's parameters (any periodic branch)
            let (u, v, _) = eval::invert(g, s, q, None, sbox);
            let mut best = (0.0, f64::MAX);
            for ku in -1..1 + 1 {
                for kv in -1..1 + 1 {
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
        for i in 0..64 + 1 {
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
        let mid = eval::curve_pt(g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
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
    // re-parameterise: points of the 2D curve matched to the 3D curve samples,
    // interpolated, and refined until the midpoints are within tolerance
    let etol = st.tol.eff(ed.tol).max(1e-7);
    let mut m = 24usize;
    let mut best: Option<(u32, f64)> = None;
    loop {
        let g = &st.g;
        let mut ts = Vec::with_capacity(m + 1);
        let mut uv = Vec::with_capacity(2 * (m + 1));
        let mut gap: f64 = 0.0;
        let mut sp = s0;
        for i in 0..m + 1 {
            let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / m as f64;
            let q = eval::curve_pt(g, ed.c, t);
            let x = if i == 0 { s0 } else if i == m { s1 } else { proj(g, q, sp + (s1 - s0) / m as f64, dom[0].min(s0.min(s1)), dom[1].max(s0.max(s1))) };
            sp = x;
            let w = eval::curve2_pt(g, c2, x);
            gap = gap.max(dist(eval::point(g, s, w[0], w[1]), q));
            ts.push(t);
            uv.extend_from_slice(&w);
        }
        // reject a curve that does not follow this edge
        if !gap.is_finite() || uv.iter().any(|x| !x.is_finite()) || gap > 1e-2 * (1.0 + dist(p0, p1)) {
            return Ok(best.map(|b| b.0));
        }
        let (kn, cp) = crate::fit::interpolate(&ts, &uv, 2, 3)?;
        let cps: Vec<V2> = cp.chunks(2).map(|q| [q[0], q[1]]).collect();
        let r = st.g.nurbs_curve2(3, &cps, None, &kn)?;
        let g = &st.g;
        let mut err = gap;
        for i in 0..m {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            let w = eval::curve2_pt(g, r, t);
            err = err.max(dist(eval::point(g, s, w[0], w[1]), eval::curve_pt(g, ed.c, t)));
        }
        if best.map_or(true, |b| err < b.1) {
            best = Some((r, err));
        }
        if err <= etol.max(1.5 * gap) || m >= 768 {
            break;
        }
        m *= 2;
    }
    let (r, gap) = best.unwrap();
    if gap > st.tol.eff(st.e[e.i()].tol) {
        st.e[e.i()].tol = gap * 1.05;
        for k in 0..2 {
            raise_vtol(st, S::new(Kind::Vertex, ed.v[k]), gap * 1.06);
        }
    }
    Ok(Some(r))
}
