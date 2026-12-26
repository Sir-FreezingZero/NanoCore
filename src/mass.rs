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
use crate::topo::{Kind, Known, Store, S};
use alloc::vec::Vec;

mod face;
pub use face::face;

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
        [g.reals[b], g.reals[b + 1], if dim > 2 { g.reals[b + 2] } else { 0.0 }]
    };
    fine_runs(&g.reals[o..o + nk], h.deg[d] as usize, h.n[d] as usize, if d == 0 { nv } else { nu }, &cp)
}

/// `fine_cuts` for a fitted 3D curve (an intersection traced and interpolated).
pub(crate) fn fine_cuts3(g: &Geo, h: &crate::geom::Nurbs) -> Option<Vec<f64>> {
    let (o, nk) = h.knots_u();
    let dim = h.dim as usize;
    let cp = |i: usize, _: usize| -> V3 {
        let b = h.cps() + i * dim;
        [g.reals[b], g.reals[b + 1], g.reals[b + 2]]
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
    props_in(st, root, root)
}

/// `props` of a part of a body (a face), worked out about the body's reference point: what is
/// worked out for its faces one by one serves the whole then, and the other way round.
pub fn props_in(st: &Store, root: S, body: S) -> R<Mass> {
    st.chk(root, None)?;
    st.chk(body, None)?;
    let faces = face_uses(st, root);
    let c0 = reference(st, body)?;
    let mut a: Acc = [0.0; 14];
    for f in faces {
        let own = known_sums(st, f.fwd(), c0)?;
        for k in 0..14 {
            // (turned round, a face counts against the volume, its area the same)
            a[k] += if f.rev() && (1..11).contains(&k) { -own[k] } else { own[k] };
        }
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

/// The point integrals over a shape are taken about: near it (less cancellation for models far
/// from the origin), for a body on a coarse grid: after a change to a part of it, the same again.
fn reference(st: &Store, shape: S) -> R<V3> {
    if shape.kind() == Kind::Face {
        return Ok(st.explore(shape, Kind::Vertex).first().map(|v| st.v[v.i()].p).unwrap_or([0.0; 3]));
    }
    if let Some((_, c)) = st.known.borrow().about.filter(|x| x.0 == shape) {
        return Ok(c);
    }
    let b = bbox(st, shape)?;
    let size = diagonal(&b);
    let mut step = 1.0;
    while step < 0.25 * size {
        step *= 2.0;
    }
    while step > 0.5 * size && step > 1e-9 {
        step *= 0.5;
    }
    let c = [0, 1, 2].map(|k| step * round(0.5 * (b[k] + b[k + 3]) / step));
    st.known.borrow_mut().about = Some((shape, c));
    Ok(c)
}

/// The integrals over a face about point c0, worked out once.
fn known_sums(st: &Store, f: S, c0: V3) -> R<Acc> {
    if let Some((c, a)) = st.known.borrow().sums.get(f.i()).copied().flatten() {
        if c == c0 {
            return Ok(a);
        }
    }
    let mut a: Acc = [0.0; 14];
    face(st, f, c0, &mut a, false)?;
    Known::note(&mut st.known.borrow_mut().sums, st.f.len(), f.i(), (c0, a));
    Ok(a)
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

fn grow(b: &mut Box3, p: V3) {
    for k in 0..3 {
        b[k] = min(b[k], p[k]);
        b[k + 3] = max(b[k + 3], p[k]);
    }
}

/// The box of the control points that shape a B-spline over a parameter range (one range a
/// direction): the curve or surface lies inside it. None where a weight is not positive, or the
/// range goes past the spline's ends.
pub fn net_box(g: &Geo, h: &crate::geom::Nurbs, range: [[f64; 2]; 2]) -> Option<Box3> {
    let used = |d: usize| {
        let (o, nk) = if d == 0 { h.knots_u() } else { h.knots_v() };
        let (n, p) = (h.n[d] as usize, h.deg[d] as usize);
        let at = |t: f64| eval::span(&g.reals[o..o + nk], n, p, t);
        if nk == 0 { 0..1 } else { at(range[d][0]) - p..at(range[d][1]) + 1 }
    };
    for d in 0..if h.nk(1) == 0 { 1 } else { 2 } {
        let own = g.domain(h, d);
        let slack = 1e-9 * (own[1] - own[0]);
        if range[d][0] < own[0] - slack || range[d][1] > own[1] + slack {
            return None;
        }
    }
    let mut b = NO_BOX;
    for i in used(0) {
        for j in used(1) {
            let k = i * h.n[1] as usize + j;
            let w = if h.rational { g.reals[h.weights() + k] } else { 1.0 };
            if !(w > 0.0) {
                return None;
            }
            let c = h.cps() + 3 * k;
            grow(&mut b, [g.reals[c], g.reals[c + 1], g.reals[c + 2]]);
        }
    }
    Some(b)
}

/// The axes along which something inside box `outer` (None: anywhere) could reach out of box b.
fn axes_open(b: &Box3, outer: Option<Box3>) -> [bool; 3] {
    outer.map_or([true; 3], |o| [0, 1, 2].map(|k| o[k] < b[k] || o[k + 3] > b[k + 3]))
}

/// Grows box b by edge e: its ends, and the extremes of its curve along each axis.
pub fn edge_box(st: &Store, e: S, b: &mut Box3) {
    let known = st.known.borrow().edge_boxes.get(e.i()).copied().flatten();
    let own = known.unwrap_or_else(|| {
        let own = find_edge_box(st, e);
        Known::note(&mut st.known.borrow_mut().edge_boxes, st.e.len(), e.i(), own);
        own
    });
    *b = with_box(b, &own);
}

fn find_edge_box(st: &Store, e: S) -> Box3 {
    let mut b = NO_BOX;
    let ed = &st.e[e.i()];
    for v in ed.v {
        grow(&mut b, st.v[v as usize].p);
    }
    if ed.c == NONE {
        return b;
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
                        grow(&mut b, eval::curve_pt(g, ed.c, t));
                    }
                }
            }
        }
        Curve::Nurbs(h) => {
            let open = axes_open(&b, net_box(g, h, [[t0, t1], [0.0; 2]]));
            if open == [false; 3] {
                return b;
            }
            const N: usize = 64;
            let at = |i: usize| t0 + (t1 - t0) * i as f64 / N as f64;
            let mut prev = eval::curve(g, ed.c, t0).d1;
            for i in 1..N + 1 {
                let c = eval::curve(g, ed.c, at(i));
                for k in (0..3).filter(|&k| open[k]) {
                    let d = c.d1[k];
                    if d == 0.0 {
                        // a sample on the root itself (a symmetric curve's middle): no sign
                        // change either side of it, but the extreme is here
                        grow(&mut b, c.p);
                    } else if prev[k] * d < 0.0 {
                        let (mut lo, mut hi) = (at(i - 1), at(i));
                        for _ in 0..60 {
                            let m = 0.5 * (lo + hi);
                            let dm = eval::curve(g, ed.c, m).d1[k];
                            if (dm < 0.0) == (prev[k] < 0.0) { lo = m } else { hi = m }
                        }
                        grow(&mut b, eval::curve_pt(g, ed.c, 0.5 * (lo + hi)));
                    }
                    if d != 0.0 {
                        prev[k] = d;
                    }
                }
            }
        }
    }
    b
}

/// The box of a face: its boundary's, and the critical points of each coordinate inside it.
fn face_box(st: &Store, f: S) -> R<Box3> {
    if let Some(b) = st.known.borrow().face_boxes.get(f.i()).copied().flatten() {
        return Ok(b);
    }
    let b = find_face_box(st, f)?;
    Known::note(&mut st.known.borrow_mut().face_boxes, st.f.len(), f.i(), b);
    Ok(b)
}

fn find_face_box(st: &Store, f: S) -> R<Box3> {
    let mut b = NO_BOX;
    for e in st.explore(f, Kind::Edge) {
        edge_box(st, e, &mut b);
    }
    let s = st.f[f.i()].s;
    let g = &st.g;
    if matches!(g.surfs[s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Extrusion { .. }) {
        return Ok(b); // ruled: extremes lie on the boundary
    }
    let loops = uv_loops(st, f, 4)?;
    let mut r = [INF, -INF, INF, -INF];
    for l in &loops {
        for p in l {
            r = [min(r[0], p[0]), max(r[1], p[0]), min(r[2], p[1]), max(r[3], p[1])];
        }
    }
    let net = match &g.surfs[s as usize] {
        Surf::Nurbs(h) => net_box(g, h, [[r[0], r[1]], [r[2], r[3]]]),
        _ => None,
    };
    const N: usize = 6;
    let (wu, wv) = (r[1] - r[0], r[3] - r[2]);
    for i in 0..N {
        for j in 0..N {
            let seed = [r[0] + wu * (i as f64 + 0.5) / N as f64, r[2] + wv * (j as f64 + 0.5) / N as f64];
            let open = axes_open(&b, net);
            if open == [false; 3] {
                return Ok(b);
            }
            let first = eval::surf(g, s, seed[0], seed[1]);
            for k in (0..3).filter(|&k| open[k]) {
                let [mut u, mut v] = seed;
                let mut e = first;
                let mut ok = false;
                for _ in 0..30 {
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
                    // far off the face: another seed finds what there is
                    if u < r[0] - wu || u > r[1] + wu || v < r[2] - wv || v > r[3] + wv {
                        break;
                    }
                    e = eval::surf(g, s, u, v);
                }
                if ok && u >= r[0] && u <= r[1] && v >= r[2] && v <= r[3] && inside_uv(&loops, [u, v]) {
                    grow(&mut b, eval::point(g, s, u, v));
                }
            }
        }
    }
    Ok(b)
}

/// Tight axis-aligned box [xmin, ymin, zmin, xmax, ymax, zmax] on exact geometry.
pub fn bbox(st: &Store, root: S) -> R<Box3> {
    st.chk(root, None)?;
    if root.kind() == Kind::Face {
        return face_box(st, root);
    }
    let mut b = NO_BOX;
    for v in st.explore(root, Kind::Vertex) {
        grow(&mut b, st.v[v.i()].p);
    }
    for e in st.explore(root, Kind::Edge) {
        edge_box(st, e, &mut b);
    }
    for f in st.explore(root, Kind::Face) {
        b = with_box(&b, &face_box(st, f)?);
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
