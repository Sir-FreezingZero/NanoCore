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
            cover(st, u.e, gap);
        }
    }
}

/// Raises an edge's tolerance (and its vertices') to take in a gap between its curve and a
/// pcurve's image.
fn cover(st: &mut Store, e: S, gap: f64) {
    let ed = st.e[e.i()];
    if gap > st.tol.eff(ed.tol) {
        st.set_tol(e, gap * 1.05);
        for v in ed.v {
            raise_vtol(st, S::new(Kind::Vertex, v), gap * 1.06);
        }
    }
}

pub fn raise_vtol(st: &mut Store, v: S, d: f64) {
    if d > st.v[v.i()].tol && d > st.tol.lin {
        st.set_tol(v, d * 1.001);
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
    if let Surf::Plane { f } = st.g.surfs[s as usize] {
        if let Ok(c) = crate::build::plane_c2(st, e.fwd(), s) {
            return Ok(c);
        }
        if let Some(c) = projected(st, e, s, f)? {
            return Ok(c);
        }
    }
    let tracer = Tracer::new(st, e, s);
    let samples = tracer.samples(&st.g, 8, None);
    if let Some((o, d)) = tracer.iso_line(&samples) {
        // (the curve may lie off the surface)
        cover(st, e, tracer.off_surface(&st.g, &samples));
        return st.g.line2(o, d);
    }
    fitted(st, e, &tracer, samples[0].uv)
}

/// The exact projection of a curve parallel to a plane but offset from it (loose files), the
/// edge's tolerance raised by the offset.
fn projected(st: &mut Store, e: S, s: u32, f: Frame) -> R<Option<u32>> {
    let ed = st.e[e.i()];
    let g = &mut st.g;
    let y = f.y();
    let on = |p: V3| { let q = f.to_local(p); [q[0], q[1]] };
    let c2 = match g.curves[ed.c as usize] {
        Curve::Line { o, d } if abs(dot(d, f.z)) < 1e-9 => g.line2(on(o), [dot(d, f.x), dot(d, y)])?,
        Curve::Conic { f: cf, a, b } if abs(abs(dot(cf.z, f.z)) - 1.0) < 1e-12 => g.conic2(on(cf.o), [dot(cf.x, f.x), dot(cf.x, y)], a, b, dot(cf.z, f.z) > 0.0)?,
        Curve::Nurbs(h) => {
            let n = h.n[0] as usize;
            let points: Vec<V2> = g.reals[h.cps()..h.cps() + 3 * n].chunks(3).map(|p| on([p[0], p[1], p[2]])).collect();
            let (ko, nk) = h.knots_u();
            let knots = g.reals[ko..ko + nk].to_vec();
            let weights = h.rational.then(|| g.reals[h.weights()..h.weights() + n].to_vec());
            g.nurbs_curve2(h.deg[0] as u32, &points, weights.as_deref(), &knots)?
        }
        _ => return Ok(None),
    };
    let gap = (0..9).map(|i| gap_at(&st.g, s, c2, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0)).fold(0.0, max);
    if gap >= 0.1 {
        st.g.pop_c2(c2);
        return Ok(None);
    }
    cover(st, e, gap);
    Ok(Some(c2))
}

/// Distance at parameter t between a curve and a pcurve's image on surface s.
fn gap_at(g: &Geo, s: u32, c2: u32, c: u32, t: f64) -> f64 {
    let q = eval::curve2_pt(g, c2, t);
    dist(eval::point(g, s, q[0], q[1]), eval::curve_pt(g, c, t))
}

// ------------------------------------------------------- an edge's curve followed over a surface

/// Off the surface by more than this (times 1 + the point's distance from the origin), a
/// projection may have landed on the wrong place.
const LOOSE: f64 = 1e-6;

const SEARCH: [f64; 4] = [-1e5, 1e5, -1e5, 1e5];

struct Tracer {
    curve: u32,
    range: [f64; 2],
    s: u32,
    period: [f64; 2],
    /// a B-spline surface's domain
    domain: Option<[[f64; 2]; 2]>,
    tol: f64,
}

#[derive(Clone, Copy)]
struct Sample {
    t: f64,
    /// continuous along the curve (across a periodic surface's seam)
    uv: V2,
    p: V3,
}

impl Tracer {
    fn new(st: &Store, e: S, s: u32) -> Tracer {
        let ed = st.e[e.i()];
        let domain = if let Surf::Nurbs(h) = &st.g.surfs[s as usize] { Some([st.g.domain(h, 0), st.g.domain(h, 1)]) } else { None };
        Tracer { curve: ed.c, range: ed.t, s, period: eval::periods(&st.g, s), domain, tol: st.tol.eff(ed.tol) }
    }

    /// Distance of the surface's point from p.
    fn off(&self, g: &Geo, uv: V2, p: V3) -> f64 {
        dist(eval::point(g, self.s, uv[0], uv[1]), p)
    }

    fn off_surface(&self, g: &Geo, samples: &[Sample]) -> f64 {
        samples.iter().map(|x| self.off(g, x.uv, x.p)).fold(0.0, max)
    }

    /// In which directions the surface is collapsed at (u, v), as at a pole: a point within
    /// the edge's tolerance of a pole is at the pole, and its parameter along the collapsed
    /// direction says nothing. (A derivative times the parameter range it acts over is a
    /// length: moving across the whole range there moves less than the tolerance.)
    fn collapsed(&self, g: &Geo, uv: V2) -> [bool; 2] {
        let e = eval::surf(g, self.s, uv[0], uv[1]);
        let span = self.domain.map_or([TAU; 2], |d| d.map(|d| d[1] - d[0]));
        let least = max(1e-9 * (1.0 + len(e.p)), self.tol);
        [len(e.su) * span[0] < least, len(e.sv) * span[1] < least]
    }

    /// n + 1 samples; `seed`: parameters near the first, if known.
    fn samples(&self, g: &Geo, n: usize, seed: Option<V2>) -> Vec<Sample> {
        let mut out: Vec<Sample> = Vec::with_capacity(n + 1);
        let poles = matches!(g.surfs[self.s as usize], Surf::Sphere { .. } | Surf::Cone { .. } | Surf::Revolution { .. } | Surf::Nurbs(_));
        // how far the last sample lay off the surface; in which directions its parameter
        // means nothing (a pole): the next one is not unwrapped against it there
        let mut off = 0.0;
        let mut lost = [false; 2];
        for i in 0..n + 1 {
            let t = self.range[0] + (self.range[1] - self.range[0]) * i as f64 / n as f64;
            let p = eval::curve_pt(g, self.curve, t);
            let before = out.last().copied();
            let mut uv = match before.map(|b| b.uv).or(seed) {
                None => self.anywhere(g, p),
                near => { let (u, v, _) = eval::invert(g, self.s, p, near, SEARCH); [u, v] }
            };
            (uv, off) = self.corrected(g, uv, t, p, before, off);
            if let Some(b) = before {
                for k in 0..2 {
                    if self.period[k] > 0.0 && !lost[k] {
                        uv[k] += self.period[k] * round((b.uv[k] - uv[k]) / self.period[k]);
                    }
                }
            }
            if poles {
                lost = self.collapsed(g, uv);
                // (a pole sample with an earlier one keeps that one's parameter)
                if let Some(b) = before {
                    for k in 0..2 {
                        if lost[k] {
                            uv[k] = b.uv[k];
                            lost[k] = false;
                        }
                    }
                }
            }
            out.push(Sample { t, uv, p });
        }
        self.settle_poles(g, &mut out);
        out
    }

    /// The parameters of a point nothing is known about.
    fn anywhere(&self, g: &Geo, p: V3) -> V2 {
        if let Some([u, v]) = self.domain {
            let search = |n: usize| eval::project_surf_n(g, self.s, [u[0], u[1], v[0], v[1]], p, n);
            let mut best = search(12);
            // far from the curve: a long B-spline needs a denser seed grid
            if best.2 > 1e-3 * (1.0 + len(p)) {
                let denser = search(128);
                if denser.2 < best.2 {
                    best = denser;
                }
            }
            return [best.0, best.1];
        }
        if matches!(g.surfs[self.s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } | Surf::Extrusion { .. } | Surf::Revolution { .. }) {
            let (u, v, _) = eval::invert(g, self.s, p, None, SEARCH);
            return [u, v];
        }
        let r = eval::project_surf(g, self.s, crate::step::read::surf_box(g, self.s), p);
        let (u, v) = eval::newton_uv(g, self.s, [r.0, r.1], p);
        [u, v]
    }

    /// A seeded projection may have landed off the curve (the next turn of a helical
    /// B-spline, a Newton step a turn or two round a surface of revolution): then the curve
    /// is followed from the last sample, and a B-spline's whole domain searched densely.
    /// Returns the parameters and their distance from the point; `off` is the last sample's.
    fn corrected(&self, g: &Geo, mut uv: V2, t: f64, p: V3, before: Option<Sample>, off: f64) -> (V2, f64) {
        let mut d = self.off(g, uv, p);
        // (a curve lying off the surface within its tolerance is no reason: only a jump of
        // the distance from the last sample past the tolerance is, however far apart the
        // samples are)
        let jumped = |d: f64| before.is_none() || (d > 10.0 * off && d > self.tol);
        if d > LOOSE * (1.0 + len(p)) {
            let start = jumped(d); // else as far off as the last sample was, which was looked into
            let mut confirmed = before.is_some();
            if let Some(b) = before.filter(|_| jumped(d)) {
                (uv, d, confirmed) = self.followed(g, uv, d, b, t, p, &jumped);
            }
            if let Some([du, dv]) = self.domain.filter(|_| start && d > LOOSE * (1.0 + len(p))) {
                // (a quick look in any case: from a point where a side of the surface shrinks
                // to nothing, whose parameter says little, all can be stuck in one corner)
                let r = eval::project_surf_n(g, self.s, [du[0], du[1], dv[0], dv[1]], p, if confirmed || !jumped(d) { 12 } else { 1024 });
                if r.2 < 0.99 * d {
                    (uv, d) = ([r.0, r.1], r.2);
                }
            }
        }
        match self.past_side(g, uv, p, d) {
            Some(better) => better,
            None => (uv, d),
        }
    }

    /// The curve is a path on the surface: followed from the last sample in steps short
    /// enough for each seed to hold. The third result is whether that came to where the
    /// projection was: the curve lies off the surface there, no turn was skipped, and a dense
    /// search would hardly do better.
    fn followed(&self, g: &Geo, mut uv: V2, mut d: f64, before: Sample, t: f64, p: V3, jumped: &impl Fn(f64) -> bool) -> (V2, f64, bool) {
        for steps in [16usize, 128] {
            let mut w = before.uv;
            for j in 1..steps + 1 {
                let q = eval::curve_pt(g, self.curve, before.t + (t - before.t) * j as f64 / steps as f64);
                let (a, b, _) = eval::invert(g, self.s, q, Some(w), SEARCH);
                w = [a, b];
            }
            if self.off(g, w, eval::point(g, self.s, uv[0], uv[1])) <= 1e-3 * d {
                return (uv, d, true);
            }
            let there = self.off(g, w, p);
            if there < d {
                (uv, d) = (w, there);
            }
            if !jumped(d) {
                break;
            }
        }
        (uv, d, false)
    }

    /// A curve running just past the side of a B-spline surface (made a little short of the
    /// face it carries): the face reaches the curve, on the surface's end spans continued.
    /// Only where the curve leaves through that side: the gap from the side point has a part
    /// along the surface, outwards. (A gap along the normal is a curve lying off the surface,
    /// and the side point is already nearest.)
    fn past_side(&self, g: &Geo, uv: V2, p: V3, d: f64) -> Option<(V2, f64)> {
        let domain = self.domain?;
        let e = eval::surf(g, self.s, uv[0], uv[1]);
        let gap = sub(p, e.p);
        let outward = |k: usize, along: V3| {
            let at = |end: f64| abs(uv[k] - end) <= 1e-12 * (1.0 + abs(end));
            let side = if self.period[k] != 0.0 { 0.0 } else if at(domain[k][0]) { -1.0 } else if at(domain[k][1]) { 1.0 } else { 0.0 };
            side * dot(gap, along) / len(along).max(1e-300)
        };
        if d <= 1e-9 * (1.0 + len(p)) || outward(0, e.su).max(outward(1, e.sv)) <= 0.1 * d {
            return None;
        }
        let (u, v) = eval::newton_uv_ext(g, self.s, uv, p, 0.05);
        let there = self.off(g, [u, v], p);
        (there < 0.5 * d).then_some(([u, v], there))
    }

    /// At a pole the parameter along the collapsed direction is undefined: its limit along
    /// the curve comes from the neighbours on one side (quadratic extrapolation; a plain copy
    /// would be off by a spacing's turn).
    fn settle_poles(&self, g: &Geo, out: &mut [Sample]) {
        let n = out.len();
        for i in 0..n {
            let collapsed = self.collapsed(g, out[i].uv);
            for k in (0..2).filter(|&k| collapsed[k] && n > 1) {
                let x = |j: usize| out[j].uv[k];
                out[i].uv[k] = if i + 3 < n {
                    3.0 * (x(i + 1) - x(i + 2)) + x(i + 3)
                } else if i >= 3 {
                    3.0 * (x(i - 1) - x(i - 2)) + x(i - 3)
                } else {
                    x(if i + 1 < n { i + 1 } else { i - 1 })
                };
            }
        }
    }

    /// The exact pcurve (origin, direction) where one parameter is constant along the curve
    /// and the other runs as fast as the curve's own.
    fn iso_line(&self, samples: &[Sample]) -> Option<(V2, V2)> {
        let (first, last) = (samples[0], samples[samples.len() - 1]);
        let tol = 1e-9 * (1.0 + samples.iter().map(|x| abs(x.uv[0]) + abs(x.uv[1])).fold(0.0, max));
        (0..2).find_map(|k| {
            let o = 1 - k;
            let slope = (last.uv[o] - first.uv[o]) / (last.t - first.t);
            let fits = |x: &Sample| abs(x.uv[k] - first.uv[k]) <= tol && abs(first.uv[o] + slope * (x.t - first.t) - x.uv[o]) <= tol;
            if abs(abs(slope) - 1.0) >= 1e-9 || !samples.iter().all(fits) {
                return None;
            }
            let (mut origin, mut d) = (first.uv, [0.0; 2]);
            origin[o] = first.uv[o] - slope * first.t;
            d[o] = slope;
            Some((origin, d))
        })
    }
}

/// The best of several 2D curves tried: the others leave no geometry behind.
pub(crate) struct Best(pub Option<(u32, f64)>);

impl Best {
    pub fn offer(&mut self, g: &mut Geo, c2: u32, off: f64) {
        self.0 = match self.0 {
            Some(b) if off >= b.1 => { g.pop_c2(c2); Some(b) }
            Some(b) => Some((g.supersede_c2(b.0, c2), off)),
            None => Some((c2, off)),
        };
    }
}

/// A 2D curve through samples (parameters ts, points uv), with its distance from curve c
/// midway between them.
pub(crate) fn through(g: &mut Geo, s: u32, c: u32, ts: &[f64], uv: &[f64], degree: usize) -> R<(u32, f64)> {
    let (knots, points) = crate::fit::interpolate(ts, uv, 2, degree)?;
    let points: Vec<V2> = points.chunks(2).map(|q| [q[0], q[1]]).collect();
    let c2 = g.nurbs_curve2((degree as u32).min(points.len() as u32 - 1), &points, None, &knots)?;
    let off = ts.windows(2).map(|t| gap_at(g, s, c2, c, 0.5 * (t[0] + t[1]))).fold(0.0, max);
    Ok((c2, off))
}

/// The pcurve interpolated through samples, refined until it is within tolerance midway
/// between them. (Quintic: the error falls with the sixth power of the spacing.)
fn fitted(st: &mut Store, e: S, tracer: &Tracer, seed: V2) -> R<u32> {
    // the image of a B-spline is smooth only span by span: a few samples a span do only where
    // the curve is smoother than its knots
    let (mut n, spans) = match &st.g.curves[tracer.curve as usize] {
        Curve::Nurbs(h) => ((h.n[0] as usize / 4).max(16), h.n[0] as usize),
        Curve::Conic { .. } => (16 + (ceil((tracer.range[1] - tracer.range[0]) / (PI / 8.0)) as usize) * 2, 0),
        Curve::Line { .. } => (16, 0),
    };
    let mut best = Best(None);
    for _ in 0..6 {
        let samples = tracer.samples(&st.g, n, Some(seed));
        let ts: Vec<f64> = samples.iter().map(|x| x.t).collect();
        let uv: Vec<f64> = samples.iter().flat_map(|x| x.uv).collect();
        // (what no pcurve can do better than)
        let least = tracer.off_surface(&st.g, &samples);
        let (c2, off) = through(&mut st.g, tracer.s, tracer.curve, &ts, &uv, 5)?;
        let off = off.max(least);
        // (a curve that is itself off the surface, as in a file written with little care: where
        // twice the samples do not even halve the distance, more will not help)
        let stuck = least > tracer.tol && n >= spans + 8 && best.0.is_some_and(|b| off > 0.5 * b.1);
        best.offer(&mut st.g, c2, off);
        if off <= tracer.tol.max(1e-7).max(1.5 * least) || stuck || n > 2048 {
            break;
        }
        // past a quick try, at least one sample a span
        n = (2 * n).max(spans + 8);
    }
    let (c2, off) = best.0.unwrap();
    cover(st, e, off);
    Ok(c2)
}

// -------------------------------------------------------------------------- a given 2D curve

/// A given 2D curve c2 as the pcurve of edge e on surface s: as it is when it has the
/// edge's own parameter, else re-parameterised (points of the 2D curve matched to the 3D
/// curve's samples, refined to tolerance). The image of c2 is kept, so is the branch of a
/// periodic surface it lies on. None when it does not follow the edge.
pub fn follow(st: &mut Store, e: S, s: u32, c2: u32) -> R<Option<u32>> {
    let ed = st.e[e.i()];
    let tol = st.tol.eff(ed.tol).max(1e-7);
    // (four samples a span of the curve at least: a long fitted curve deviates between
    // coarse samples)
    let n = if let Curve::Nurbs(h) = &st.g.curves[ed.c as usize] { (4 * h.n[0] as usize).max(32) } else { 32 };
    let gap = (0..n + 1).map(|i| gap_at(&st.g, s, c2, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / n as f64)).fold(0.0, max);
    if gap <= tol * 10.0 {
        cover(st, e, gap);
        return Ok(Some(c2));
    }
    let image = Image::new(&st.g, s, c2);
    let ends = ed.t.map(|t| eval::curve_pt(&st.g, ed.c, t));
    let start = image.parameter(&st.g, ends[0]);
    let third = eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) / 3.0);
    let stop = image.end(&st.g, start, (ed.v[0] != ed.v[1]).then_some(ends[1]), third);
    let limits = [image.domain[0].min(start.min(stop)), image.domain[1].max(start.max(stop))];
    let mut n = 24usize;
    let mut best = Best(None);
    loop {
        let (mut ts, mut uv) = (Vec::with_capacity(n + 1), Vec::with_capacity(2 * (n + 1)));
        let (mut least, mut x) = (0.0f64, start);
        for i in 0..n + 1 {
            let t = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / n as f64;
            let p = eval::curve_pt(&st.g, ed.c, t);
            x = if i == 0 { start } else if i == n { stop } else { image.nearest(&st.g, p, x + (stop - start) / n as f64, limits) };
            let w = eval::curve2_pt(&st.g, c2, x);
            least = least.max(dist(eval::point(&st.g, s, w[0], w[1]), p));
            ts.push(t);
            uv.extend_from_slice(&w);
        }
        // it does not follow this edge
        if !least.is_finite() || uv.iter().any(|x| !x.is_finite()) || least > 1e-2 * (1.0 + dist(ends[0], ends[1])) {
            return Ok(best.0.map(|b| b.0));
        }
        let (new, off) = through(&mut st.g, s, ed.c, &ts, &uv, 3)?;
        let off = off.max(least);
        best.offer(&mut st.g, new, off);
        if off <= tol.max(1.5 * least) || n >= 768 {
            break;
        }
        n *= 2;
    }
    let (new, off) = best.0.unwrap();
    cover(st, e, off);
    Ok(Some(new))
}

/// A 2D curve's image on a surface.
struct Image {
    s: u32,
    c2: u32,
    domain: [f64; 2],
    period: [f64; 2],
}

impl Image {
    fn new(g: &Geo, s: u32, c2: u32) -> Image {
        let domain = match &g.curves2[c2 as usize] {
            Curve2::Nurbs(h) => g.domain(h, 0),
            Curve2::Conic { .. } => [-TAU, 2.0 * TAU],
            Curve2::Line { .. } => [-1e9, 1e9],
        };
        Image { s, c2, domain, period: eval::periods(g, s) }
    }

    fn point(&self, g: &Geo, x: f64) -> V3 {
        let q = eval::curve2_pt(g, self.c2, x);
        eval::point(g, self.s, q[0], q[1])
    }

    /// The parameter nearest a point, from x (Gauss-Newton).
    fn nearest(&self, g: &Geo, p: V3, mut x: f64, limits: [f64; 2]) -> f64 {
        for _ in 0..20 {
            let [w, dw, _] = eval::curve2(g, self.c2, x);
            let e = eval::surf(g, self.s, w[0], w[1]);
            let d = add(scale(e.su, dw[0]), scale(e.sv, dw[1]));
            let dd = dot(d, d);
            if dd < 1e-300 {
                break;
            }
            let step = dot(sub(e.p, p), d) / dd;
            x = clamp(x - step, limits[0], limits[1]);
            if abs(step) < 1e-12 * (1.0 + abs(x)) {
                break;
            }
        }
        x
    }

    /// The parameter nearest a point nothing is known about.
    fn parameter(&self, g: &Geo, p: V3) -> f64 {
        let mut best = (0.0, f64::MAX);
        let mut offer = |x: f64, off: f64| if off < best.1 { best = (x, off) };
        if let Curve2::Line { o, d } = g.curves2[self.c2 as usize] {
            // closest to the point's parameters, on any branch of a periodic surface
            let (u, v, _) = eval::invert(g, self.s, p, None, crate::step::read::surf_box(g, self.s));
            for ku in -1..2 {
                for kv in -1..2 {
                    if (ku == 0 || self.period[0] != 0.0) && (kv == 0 || self.period[1] != 0.0) {
                        let w = [u + ku as f64 * self.period[0] - o[0], v + kv as f64 * self.period[1] - o[1]];
                        offer(w[0] * d[0] + w[1] * d[1], abs(w[0] * d[1] - w[1] * d[0]));
                    }
                }
            }
            return self.nearest(g, p, best.0, [best.0 - 1e3, best.0 + 1e3]);
        }
        let [lo, hi] = self.domain;
        for i in 0..65 {
            let x = lo + (hi - lo) * i as f64 / 64.0;
            offer(x, dist(self.point(g, x), p));
        }
        self.nearest(g, p, best.0, self.domain)
    }

    /// Where an edge that starts at parameter `start` ends: at the point given, or back where
    /// it started (None). On a closed surface or a closed 2D curve several parameters are that
    /// point, a turn apart: the one is taken on the way to which a point a third of the way
    /// along the edge is passed (half way round a circle is the same place either way).
    fn end(&self, g: &Geo, start: f64, last: Option<V3>, third: V3) -> f64 {
        let turn = match g.curves2[self.c2 as usize] {
            Curve2::Line { d, .. } => (0..2).find(|&k| self.period[k] > 0.0 && abs(d[k]) > 1e-9).map(|k| self.period[k] / abs(d[k])),
            _ => last.is_none().then(|| self.domain[1] - self.domain[0]),
        };
        let one = last.map(|p| self.parameter(g, p));
        let Some(turn) = turn.filter(|t| *t > 0.0) else { return one.unwrap_or(start) };
        // (looked for in the first half of the way: in the other one it is passed going back)
        let off = |to: f64| {
            let at = |part: f64| start + part * (to - start);
            dist(self.point(g, self.nearest(g, third, at(1.0 / 3.0), [at(0.1).min(at(0.5)), at(0.1).max(at(0.5))])), third)
        };
        let ways = [0.0, 1.0, -1.0].map(|n| one.unwrap_or(start) + n * turn);
        // (no edge goes round more than once)
        ways.into_iter().filter(|to| abs(to - start) > 1e-6 * turn && abs(to - start) < 1.000001 * turn).map(|to| (to, off(to))).fold((start, f64::INFINITY), |a, b| if b.1 < a.1 { b } else { a }).0
    }
}
