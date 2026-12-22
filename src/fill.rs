//! Filling a closed run of edges with a face (BRepOffsetAPI_MakeFilling, BRepFill_Filling).
//!
//! * `known`: a boundary that lies on a cylinder, sphere, cone or torus gets that surface,
//!   exactly (a missing fillet or blend comes back as it was). Axes are taken from the
//!   boundary's lines and circles and from the neighbouring faces; radii by least squares.
//! * `plate`: else a cubic B-spline height field over the boundary's mean plane, of least
//!   bending energy among those through the boundary, tangent to the neighbours given
//!   and through the points given. The conditions are met by the method of multipliers on
//!   one banded Cholesky factor; the grid is refined until the boundary is within
//!   tolerance.

use crate::build::{newell, wire_samples};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Surf};
use crate::math::*;
use crate::pcurve;
use crate::topo::{Kind, Store, S};
use alloc::vec;
use alloc::vec::Vec;

/// Solve the n x n system a x = b (rows of n + 1, the last column b) with pivoting.
fn solve(a: &mut [f64], n: usize) -> Option<Vec<f64>> {
    let w = n + 1;
    let big = a.iter().fold(0.0, |m: f64, x| m.max(abs(*x)));
    for k in 0..n {
        let mut p = k;
        for i in k..n {
            if abs(a[i * w + k]) > abs(a[p * w + k]) {
                p = i;
            }
        }
        if !(abs(a[p * w + k]) > 1e-13 * big) {
            return None;
        }
        for j in 0..w {
            a.swap(k * w + j, p * w + j);
        }
        for i in 0..n {
            if i != k {
                let f = a[i * w + k] / a[k * w + k];
                for j in k..w {
                    a[i * w + j] -= f * a[k * w + j];
                }
            }
        }
    }
    Some((0..n).map(|k| a[k * w + n] / a[k * w + k]).collect())
}

/// Centre and radius of the circle (dim 2) or sphere (dim 3) through the points in the
/// least-squares sense, when all are within tol of it.
fn round_fit(pts: &[V3], dim: usize, tol: f64) -> Option<(V3, f64)> {
    // |p|^2 = 2 c.p + k, about the first point
    let o = pts[0];
    let n = dim + 1;
    let mut a = vec![0.0; n * (n + 1)];
    for p in pts {
        let d = sub(*p, o);
        let mut row = [1.0; 5];
        row[..dim].copy_from_slice(&d[..dim]);
        row[n] = dot(d, d);
        for i in 0..n {
            for j in 0..n + 1 {
                a[i * (n + 1) + j] += row[i] * row[j];
            }
        }
    }
    let x = solve(&mut a, n)?;
    let mut c = [0.0; 3];
    for i in 0..dim {
        c[i] = 0.5 * x[i];
    }
    let r = sqrt(max(x[dim] + dot(c, c), 0.0));
    let c = add(o, c);
    pts.iter().all(|p| abs(dist(*p, c) - r) <= tol).then_some((c, r))
}

/// The surface normal of face f along its edge e at parameter t of the edge.
pub(crate) fn normal_at(st: &Store, f: S, e: S, t: f64) -> Option<V3> {
    let s = st.f[f.i()].s;
    let q = eval::curve2_pt(&st.g, st.pcurve(e, s)?[0], t);
    unit(eval::normal(&eval::surf(&st.g, s, q[0], q[1])), 1e-300)
}

/// The cylinder, sphere, cone or torus the closed wire w lies on.
fn known(st: &mut Store, w: S, by: &[Option<S>], tol: f64) -> R<Option<u32>> {
    let pts = wire_samples(st, w, 16);
    let mid = scale(pts.iter().fold([0.0; 3], |a, p| add(a, *p)), 1.0 / pts.len() as f64);
    let ext = pts.iter().fold(0.0, |m: f64, p| m.max(dist(*p, mid)));
    let tol = max(tol, 1e-7 * ext);
    // axes: (point, direction, whether the point is on it)
    let mut ax: Vec<(V3, V3, bool)> = Vec::new();
    let mut planes: Vec<V3> = Vec::new();
    for (e, f) in st.kids(w).iter().zip(by) {
        match st.g.curves[st.e[e.i()].c as usize] {
            Curve::Line { o, d } => ax.push((o, d, false)),
            Curve::Conic { f, a, b } if a == b => ax.push((f.o, f.z, true)),
            _ => {}
        }
        if let Some(f) = f {
            match st.g.surfs[st.f[f.i()].s as usize] {
                Surf::Cyl { f, .. } | Surf::Cone { f, .. } | Surf::Torus { f, .. } => ax.push((f.o, f.z, true)),
                Surf::Plane { f } => {
                    for p in &planes {
                        if let Some(d) = unit(cross(*p, f.z), 1e-3) {
                            ax.push((f.o, d, false));
                        }
                    }
                    planes.push(f.z);
                }
                _ => {}
            }
        }
    }
    // (x towards the middle of the boundary: seams and poles away from it)
    let frame = |o: V3, z: V3| -> Option<Frame> {
        let d = sub(mid, o);
        Frame::new(o, z, unit(madd(d, z, -dot(d, z)), 1e-9 * ext)).or_else(|| Frame::new(o, z, None))
    };
    for &(o, d, _) in &ax {
        let Some(f) = frame(o, d) else { continue };
        let flat: Vec<V3> = pts.iter().map(|p| { let l = f.to_local(*p); [l[0], l[1], 0.0] }).collect();
        if let Some((c, r)) = round_fit(&flat, 2, tol) {
            if r < 1e3 * ext {
                let Some(f) = frame(f.to_world(c), d) else { continue };
                return Ok(Some(st.g.cylinder(f, r)?));
            }
        }
    }
    if let Some((c, r)) = round_fit(&pts, 3, tol) {
        if r < 1e3 * ext {
            if let Some(x) = unit(sub(mid, c), 1e-6 * r) {
                let f = Frame { o: c, x, z: perp(x) };
                return Ok(Some(st.g.sphere(f, r)?));
            }
        }
    }
    for &(o, d, on) in &ax {
        let (true, Some(f)) = (on, frame(o, d)) else { continue };
        // the boundary turned into one half plane: (distance from the axis, height)
        let half: Vec<V3> = pts.iter().map(|p| { let l = f.to_local(*p); [sqrt(l[0] * l[0] + l[1] * l[1]), l[2], 0.0] }).collect();
        let (mut a, mut b) = (half[0], half[0]);
        for p in &half {
            if dist(*p, half[0]) > dist(a, half[0]) {
                a = *p;
            }
        }
        for p in &half {
            if dist(*p, a) > dist(b, a) {
                b = *p;
            }
        }
        if let Some(t) = unit(sub(b, a), tol) {
            if abs(t[0]) > 1e-9 && abs(t[1]) > 1e-9 && half.iter().all(|p| abs(cross(sub(*p, a), t)[2]) <= tol) {
                let t = if t[1] < 0.0 { scale(t, -1.0) } else { t };
                let f = Frame { o: madd(f.o, f.z, a[1]), ..f };
                return Ok(Some(st.g.cone(f, a[0], atan2(t[0], t[1]))?));
            }
        }
        if let Some((c, r)) = round_fit(&half, 2, tol) {
            if c[0] > r && r < 1e3 * ext {
                let f = Frame { o: madd(f.o, f.z, c[1]), ..f };
                return Ok(Some(st.g.torus(f, c[0], r)?));
            }
        }
    }
    Ok(None)
}

/// Face on surface s bounded by the closed wire w, which lies on it, its pcurves computed;
/// the wire turned if it runs clockwise there.
pub(crate) fn trimmed(st: &mut Store, s: u32, w: S) -> R<S> {
    let lp = st.kids(w).to_vec();
    if st.pcurve(lp[0], s).is_none() {
        let c = pcurve::compute(st, lp[0], s)?;
        st.add_pcurve(lp[0], s, [c, NONE])?;
    }
    let per = eval::periods(&st.g, s);
    crate::heal::lift_missing(st, &lp, s, per)?;
    let mut uv: Vec<V3> = Vec::new();
    for &e in &lp {
        let c = st.pcurve(e, s).ok_or(Error::new(Code::Geometry, e.0, 0.0))?[0];
        let ts = spread(st.e[e.i()].t[0], st.e[e.i()].t[1], 16);
        for k in 0..16 {
            let q = eval::curve2_pt(&st.g, c, ts[if e.rev() { 16 - k } else { k }]);
            uv.push([q[0], q[1], 0.0]);
        }
    }
    let f = st.face(s, &[if newell(&uv)[2] < 0.0 { w.flip() } else { w }], 0.0)?;
    if !crate::valid::check(st, f).ok() {
        return fail(Code::Unsupported, w.0, 1.0);
    }
    Ok(f)
}

/// One condition: value (or a derivative) of the height field at (x, y).
struct Cond {
    at: V2,
    /// derivative orders in x and y
    d: [usize; 2],
    h: f64,
    w: f64,
}

/// Coefficients (nx * ny, x fastest) of the bicubic spline on the knots `kn`, of least
/// bending energy within the closed line `rim`, meeting the conditions best.
fn plate_solve(kn: &[Vec<f64>; 2], cs: &[Cond], rim: &[Vec<V2>]) -> R<Vec<f64>> {
    let n = [kn[0].len() - 4, kn[1].len() - 4];
    let nn = n[0] * n[1];
    let bw = 3 * n[0] + 4; // stored entries per row of the lower band
    let mut a = vec![0.0f64; nn * bw];
    // a derivative's 16 factors at a point, and the slot of the first
    let row = |at: V2, d: [usize; 2], w: f64| -> ([usize; 2], [f64; 16]) {
        let (mut b, mut o, mut r) = ([[[0.0; eval::MAXP]; 3]; 2], [0; 2], [w; 16]);
        for k in 0..2 {
            o[k] = eval::span(&kn[k], n[k], 3, at[k]) - 3;
            eval::basis(&kn[k], o[k] + 3, 3, at[k], 2, &mut b[k]);
        }
        for i in 0..16 {
            r[i] *= b[0][d[0]][i % 4] * b[1][d[1]][i / 4];
        }
        (o, r)
    };
    let col = |o: &[usize; 2], k: usize| (o[1] + k / 4) * n[0] + o[0] + k % 4;
    let add = |a: &mut [f64], (o, v): &([usize; 2], [f64; 16]), w: f64| {
        let mut t = 0.0;
        for p in 0..16 {
            for q in 0..p + 1 {
                let (r, c) = (col(o, p), col(o, q));
                a[r * bw + bw - 1 - (r - c)] += w * v[p] * v[q];
            }
            t += w * v[p] * v[p];
        }
        t
    };
    // the bending energy from 8 x 8 points a cell: those within the rim, the others at a
    // weight that only keeps the surface calm there
    let mut et = 0.0;
    for q in 0..16 * (n[0] - 3) * (n[1] - 3) {
        let m = 4 * (n[0] - 3);
        let at = [q % m, q / m];
        let at = [0, 1].map(|k| kn[k][3] + (kn[k][4] - kn[k][3]) * (at[k] as f64 + 0.5) / 4.0);
        let w = if crate::mass::inside_uv(rim, at) { 1.0 } else { 1e-5 };
        for (d, w) in [([2, 0], w), ([1, 1], 2.0 * w), ([0, 2], w)] {
            et += add(&mut a, &row(at, d, 1.0), w);
        }
    }
    let rows: Vec<([usize; 2], [f64; 16])> = cs.iter().map(|c| row(c.at, c.d, c.w)).collect();
    let trace: f64 = rows.iter().flat_map(|r| &r.1).map(|x| x * x).sum();
    // (the energy against the conditions)
    let eps = 1e-8 * trace / et;
    for x in a.iter_mut() {
        *x *= eps;
    }
    for r in &rows {
        add(&mut a, r, 1.0);
    }
    // Cholesky in the band
    for r in 0..nn {
        let lo = r.saturating_sub(bw - 1);
        for c in lo..r + 1 {
            let k0 = lo.max(c.saturating_sub(bw - 1));
            let (x, y) = (r * bw + bw - 1 - r, c * bw + bw - 1 - c);
            let mut s = a[x + c];
            for k in k0..c {
                s -= a[x + k] * a[y + k];
            }
            if c < r {
                a[x + c] = s / a[y + c];
            } else {
                if !(s > 0.0) {
                    return fail(Code::Degenerate, NONE, r as f64);
                }
                a[x + c] = sqrt(s);
            }
        }
    }
    let mut x = vec![0.0; nn];
    let mut mu = vec![0.0; cs.len()];
    for _ in 0..40 {
        x.fill(0.0);
        for ((o, v), (c, m)) in rows.iter().zip(cs.iter().zip(&mu)) {
            for k in 0..16 {
                x[col(o, k)] += v[k] * (c.w * c.h + m);
            }
        }
        for r in 0..nn {
            let d = r * bw + bw - 1 - r;
            for k in r.saturating_sub(bw - 1)..r {
                x[r] -= a[d + k] * x[k];
            }
            x[r] /= a[d + r];
        }
        for r in (0..nn).rev() {
            let d = r * bw + bw - 1 - r;
            x[r] /= a[d + r];
            for k in r.saturating_sub(bw - 1)..r {
                x[k] -= a[d + k] * x[r];
            }
        }
        for ((o, v), (c, m)) in rows.iter().zip(cs.iter().zip(mu.iter_mut())) {
            let mut h = 0.0;
            for k in 0..16 {
                h += v[k] * x[col(o, k)];
            }
            *m += c.w * c.h - h;
        }
    }
    Ok(x)
}

/// The least-bending face in wire w; tangent to by[i] along edge i, through `thru`.
fn plate(st: &mut Store, w: S, by: &[Option<S>], thru: &[V3], tol: f64) -> R<S> {
    let es = st.kids(w).to_vec();
    let pts = wire_samples(st, w, 32);
    let mid = scale(pts.iter().fold([0.0; 3], |a, p| add(a, *p)), 1.0 / pts.len() as f64);
    let ext = pts.iter().fold(0.0, |m: f64, p| m.max(dist(*p, mid)));
    let z = unit(newell(&pts), 1e-9 * ext * ext).ok_or(Error::new(Code::Degenerate, w.0, 0.0))?;
    let far = pts.iter().fold(mid, |a, p| if dist(*p, mid) > dist(a, mid) { *p } else { a });
    let d = sub(far, mid);
    let f = Frame::new(mid, z, Some(madd(d, z, -dot(d, z)))).ok_or(Error::new(Code::Degenerate, w.0, 0.0))?;
    let (mut lo, mut hi) = ([f64::INFINITY; 2], [-f64::INFINITY; 2]);
    for p in pts.iter().chain(thru) {
        let l = f.to_local(*p);
        for k in 0..2 {
            lo[k] = min(lo[k], l[k]);
            hi[k] = max(hi[k], l[k]);
        }
    }
    for k in 0..2 {
        let m = 0.02 * max(hi[0] - lo[0], hi[1] - lo[1]);
        lo[k] -= m;
        hi[k] += m;
    }
    let size = max(hi[0] - lo[0], hi[1] - lo[1]);
    let rim: Vec<Vec<V2>> = vec![pts.iter().map(|p| f.to_local(*p)).map(|l| [l[0], l[1]]).collect()];
    let mut n = 16usize;
    loop {
        // square spans, n along the longer side
        let h = size / n as f64;
        let mut kn = [Vec::new(), Vec::new()];
        for k in 0..2 {
            let m = (((hi[k] - lo[k]) / h) as usize + 1).max(3);
            kn[k] = spread(lo[k], hi[k], m);
            for _ in 0..3 {
                kn[k].insert(0, lo[k]);
                kn[k].push(hi[k]);
            }
        }
        let mut cs: Vec<Cond> = Vec::new();
        // the boundary's points; the last pass (check) between the ones held
        let along = |st: &Store, cs: &mut Vec<Cond>, off: f64| {
            for (e, b) in es.iter().zip(by) {
                let ed = st.e[e.i()];
                let mut l = 0.0;
                let ts = spread(ed.t[0], ed.t[1], 16);
                for k in 0..16 {
                    l += dist(eval::curve_pt(&st.g, ed.c, ts[k]), eval::curve_pt(&st.g, ed.c, ts[k + 1]));
                }
                let m = ((3.0 * l / h) as usize).max(4);
                for k in 0..m + 1 {
                    let t = ed.t[0] + (ed.t[1] - ed.t[0]) * min((k as f64 + off) / m as f64, 1.0);
                    let p = f.to_local(eval::curve_pt(&st.g, ed.c, t));
                    cs.push(Cond { at: [p[0], p[1]], d: [0, 0], h: p[2], w: 1.0 });
                    let Some(q) = b.and_then(|b| normal_at(st, b, *e, t)) else { continue };
                    let q = [dot(q, f.x), dot(q, f.y()), dot(q, f.z)];
                    if abs(q[2]) > 0.15 {
                        cs.push(Cond { at: [p[0], p[1]], d: [1, 0], h: -q[0] / q[2], w: 0.1 * h });
                        cs.push(Cond { at: [p[0], p[1]], d: [0, 1], h: -q[1] / q[2], w: 0.1 * h });
                    }
                }
            }
        };
        along(st, &mut cs, 0.0);
        for p in thru {
            let p = f.to_local(*p);
            cs.push(Cond { at: [p[0], p[1]], d: [0, 0], h: p[2], w: 3.0 });
        }
        let c = plate_solve(&kn, &cs, &rim)?;
        let (nx, ny) = (kn[0].len() - 4, kn[1].len() - 4);
        // x and y are linear in the parameters: control points at the Greville abscissae
        let gr = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0;
        let mut cps = Vec::with_capacity(nx * ny);
        for i in 0..nx {
            for j in 0..ny {
                cps.push(f.to_world([gr(&kn[0], i), gr(&kn[1], j), c[j * nx + i]]));
            }
        }
        let mark = st.mark();
        let s = st.g.nurbs_surf([3, 3], [nx as u32, ny as u32], &cps, None, &kn[0], &kn[1])?;
        along(st, &mut cs, 0.5);
        let mut err = 0.0;
        for c in cs.iter().filter(|c| c.d == [0, 0]) {
            err = max(err, abs(f.to_local(eval::surf(&st.g, s, c.at[0], c.at[1]).p)[2] - c.h));
        }
        if err > tol && n < 64 {
            st.rollback(mark)?;
            n *= 2;
            continue;
        }
        if err > max(100.0 * tol, 1e-3 * ext) {
            return fail(Code::NotConverged, w.0, err);
        }
        // pcurves: the boundary seen along z, in the edge's own parameter
        for &e in &es {
            let ed = st.e[e.i()];
            let ts = spread(ed.t[0], ed.t[1], 128);
            let mut q = Vec::new();
            for t in &ts {
                let p = f.to_local(eval::curve_pt(&st.g, ed.c, *t));
                q.extend_from_slice(&p[..2]);
            }
            let (k, c, _) = crate::fit::approximate(&ts, &q, 2, 3, 1e-8 * ext)?;
            let c2: Vec<V2> = c.chunks(2).map(|x| [x[0], x[1]]).collect();
            let c2 = st.g.nurbs_curve2(3, &c2, None, &k)?;
            st.add_pcurve(e, s, [c2, NONE])?;
            if err > ed.tol {
                st.set_tol(e, err * 1.05);
                for k in 0..2 {
                    pcurve::raise_vtol(st, S::new(Kind::Vertex, ed.v[k]), err * 1.06);
                }
            }
        }
        return trimmed(st, s, w);
    }
}

/// A face in the closed wire (or loose edges) `b`: flat, or on the cylinder, sphere, cone
/// or torus its boundary lies on, or else the least-bending surface. `near`: faces to be
/// tangent to along the edges they share with b. `thru`: points to pass through.
pub fn fill(st: &mut Store, b: &[S], near: &[S], thru: &[V3], tol: f64) -> R<S> {
    for x in b.iter().chain(near) {
        st.chk(*x, None)?;
    }
    let w = match b {
        [w] if w.kind() == Kind::Wire => *w,
        _ => match crate::build::runs_of(st, b.to_vec())?[..] {
            [w] => w,
            _ => return fail(Code::InvalidArg, NONE, b.len() as f64),
        },
    };
    if !st.wire_closed(w) {
        return fail(Code::NotClosed, w.0, 0.0);
    }
    let mut by: Vec<Option<S>> = Vec::new();
    for e in st.kids(w) {
        by.push(near.iter().copied().find(|f| f.kind() == Kind::Face && st.explore(*f, Kind::Edge).iter().any(|x| x.idx() == e.idx())));
    }
    fill_by(st, w, &by, !near.is_empty(), thru, tol, true)
}

/// `fill` with the neighbour of each edge. The simple surfaces are taken if, with
/// `tangent`, they are tangent to the neighbours, and hold the points; the least-bending
/// one only if `free`.
pub fn fill_by(st: &mut Store, w: S, by: &[Option<S>], tangent: bool, thru: &[V3], tol: f64, free: bool) -> R<S> {
    let mark = st.mark();
    let fits = |st: &Store, f: S| {
        let s = st.f[f.i()].s;
        let flat = tangent && st.kids(w).iter().zip(by).any(|(e, b)| {
            let t = st.e[e.i()].t;
            let t = 0.5 * (t[0] + t[1]);
            let Some(n) = b.and_then(|b| normal_at(st, b, *e, t)) else { return false };
            normal_at(st, f, *e, t).map_or(true, |m| len(cross(n, m)) > 0.02)
        });
        !flat && thru.iter().all(|p| eval::project_surf(&st.g, s, eval::surf_range(&st.g, s), *p).2 <= tol)
    };
    if let Ok(f) = crate::build::planar_face(st, &[w]) {
        if fits(st, f) {
            return Ok(f);
        }
    }
    st.rollback(mark)?;
    let mark = st.mark();
    if let Some(s) = known(st, w, by, tol)? {
        if let Ok(f) = trimmed(st, s, w) {
            if fits(st, f) {
                return Ok(f);
            }
        }
    }
    st.rollback(mark)?;
    if !free {
        return fail(Code::Geometry, w.0, 0.0);
    }
    let none = vec![None; by.len()];
    plate(st, w, if tangent { by } else { &none }, thru, tol)
}

/// Whether the faces along w's edges meet smoothly at every corner (as round a missing
/// blend, which was tangent to them).
pub fn smooth_round(st: &Store, w: S, by: &[Option<S>]) -> bool {
    let es = st.kids(w);
    let n = es.len();
    (0..n).all(|i| {
        let j = (i + 1) % n;
        let at = |k: usize, end: bool| {
            let ed = &st.e[es[k].i()];
            by[k].and_then(|f| normal_at(st, f, es[k], ed.t[(end != es[k].rev()) as usize]))
        };
        matches!((at(i, true), at(j, false)), (Some(a), Some(b)) if len(cross(a, b)) < 0.05)
    })
}
