//! Fillets (constant radius) and chamfers (two distances; distance and angle), built as
//! compositions of the kernel's primitives:
//!
//!  * For every selected edge, a 2D section problem: in the plane across the edge
//!    (straight edges between planes / cylinders parallel to it) or in the meridian half
//!    plane (circular edges between coaxial surfaces of revolution), each face is a line
//!    or a circle. Offsetting both by the radius toward the ball gives the fillet centre,
//!    and its feet are the contact points; a chamfer takes points at given distances (or a
//!    distance and an angle) instead. The region between the edge and the fillet arc (or
//!    chamfer segment) is the edge's "tool": extruded along a straight edge, revolved
//!    about the axis of a circular one. Faces and arcs are exact (cylinders and tori for
//!    fillets, planes and cones for chamfers).
//!  * Where three convex planar faces meet and all three edges are filleted with the same
//!    radius, a corner tool (the corner polyhedron beyond the three end planes, minus the
//!    ball) gives the spherical vertex blend; for chamfers the corner tool is the
//!    tetrahedron beyond the plane through the three chamfer corners.
//!  * Convex tools are removed in one Boolean cut, concave ones added by a fuse, so the
//!    face trimming, coincident faces and tangent contacts are the Boolean engine's.
//! History: each fillet / chamfer face is Generated from its edge; the edge is Deleted;
//! trimmed faces are Modified.

use crate::boolean::{boolean, classify, classify_all, finfo, in_face, interior_uvs, Op};
use crate::build;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Surf};
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

/// Why the last direct blend declined (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut WHY: u32 = 0;
#[cfg(feature = "debug")]
pub static mut WHYX: [f64; 4] = [0.0; 4];
macro_rules! no {
    ($n:expr) => {{
        #[cfg(feature = "debug")]
        unsafe {
            WHY = $n;
        }
        return Ok(None);
    }};
}

/// The invalid result of the last failed blend (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LAST: u32 = 0;

/// What to build along an edge.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Blend {
    /// rolling-ball fillet of radius r
    Fillet(f64),
    /// chamfer: distance d1 on the reference face, d2 on the other
    Chamfer(f64, f64),
    /// chamfer: distance d on the reference face, angle (radians) to it
    ChamferAngle(f64, f64),
}

/// A face trace in the section: line (point, unit direction) or circle (centre, radius).
#[derive(Clone, Copy, Debug)]
enum T2 {
    L(V2, V2),
    C(V2, f64),
}

fn v2(a: V2, b: V2, s: f64) -> V2 {
    [a[0] + b[0] * s, a[1] + b[1] * s]
}
fn d2v(a: V2, b: V2) -> V2 {
    [a[0] - b[0], a[1] - b[1]]
}
fn n2(a: V2) -> f64 {
    sqrt(a[0] * a[0] + a[1] * a[1])
}
fn u2(a: V2) -> V2 {
    let l = n2(a).max(1e-300);
    [a[0] / l, a[1] / l]
}
fn dt2(a: V2, b: V2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// One use of an edge by a face of the solid.
#[derive(Clone, Copy)]
pub(crate) struct EUse {
    pub(crate) f: S,
    /// intrinsic traversal direction of the edge in the face's loop
    pub(crate) rev: bool,
}

/// The two faces of each edge in `solid` (oriented as in the solid).
fn edge_faces(st: &Store, solid: S, e: S) -> R<[EUse; 2]> {
    let mut out: Vec<EUse> = Vec::new();
    for f in mass::face_uses(st, solid) {
        for w in st.kids(f.fwd()) {
            for x in st.kids(*w) {
                if x.idx() == e.idx() {
                    out.push(EUse { f, rev: x.rev() ^ w.rev() });
                }
            }
        }
    }
    if out.len() != 2 || out[0].f.idx() == out[1].f.idx() {
        return fail(Code::NotManifold, e.0, out.len() as f64);
    }
    Ok([out[0], out[1]])
}

/// Outward normal and unit direction into the face (perpendicular to the edge, in the
/// face's tangent plane) at parameter t of the edge.
pub(crate) fn frame_at(st: &Store, u: &EUse, e: S, t: f64) -> R<(V3, V3)> {
    let s = st.f[u.f.i()].s;
    let pc = st.pcurve(e, s).ok_or(Error::new(Code::Geometry, e.0, s as f64))?;
    let c2 = if u.rev && pc[1] != NONE { pc[1] } else { pc[0] };
    let q = eval::curve2(&st.g, c2, t);
    let se = eval::surf(&st.g, s, q[0][0], q[0][1]);
    let mut n = unit(eval::normal(&se), 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 0.0))?;
    if u.f.rev() {
        n = scale(n, -1.0);
    }
    let d = if u.rev { [-q[1][0], -q[1][1]] } else { q[1] };
    let left = [-d[1], d[0]];
    let w = add(scale(se.su, left[0]), scale(se.sv, left[1]));
    let tg = unit(eval::curve(&st.g, st.e[e.i()].c, t).d1, 1e-300).unwrap_or([0.0, 0.0, 1.0]);
    let into = unit(sub(w, scale(tg, dot(w, tg))), 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 1.0))?;
    Ok((n, into))
}

/// A concave edge's end on a wall (normal n there) tangent to one of the edge's own faces
/// (a rounded corner's cylinder running into a flat face): the hollow the fill fills ends
/// there, nothing to fill past it; the wall trims the fill's section where it reaches
/// past.
fn tangent_end(st: &Store, uses: &[EUse; 2], e: S, t: f64, walls: &[S]) -> R<bool> {
    let p = eval::curve_pt(&st.g, st.e[e.i()].c, t);
    for u in uses {
        let (no, _) = frame_at(st, u, e, t)?;
        if walls.iter().any(|w| normal_near(st, *w, p).map_or(false, |n| abs(dot(no, n)) > 1.0 - 1e-9)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the solid ends at vertex v in a plane face square to the edge, which leaves v
/// along d.
fn square_end(st: &Store, solid: S, v: u32, d: V3) -> bool {
    mass::face_uses(st, solid).iter().any(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: pf } if dot(pf.z, d) * (if f.rev() { -1.0 } else { 1.0 }) <= 1e-12 - 1.0) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v))
}

/// Unit normal of a face's surface at the point nearest p.
fn normal_near(st: &Store, f: S, p: V3) -> Option<V3> {
    let s = st.f[f.i()].s;
    let (u, w, _) = eval::invert(&st.g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
    unit(eval::normal(&eval::surf(&st.g, s, u, w)), 1e-300)
}

/// How far a tool has to go on past vertex v (along d) to be through the walls there, as far
/// as its section reaches across their slant.
fn past_walls(st: &Store, walls: &[S], v: u32, d: V3, prof: &[(V2, Option<V2>)], sec: &Sec, rad: f64) -> Option<f64> {
    let reach = reach_all(prof, sec);
    let mut l = 2.0 * rad;
    for w in walls {
        // (no farther for one nearly along the edge: `reached` sees whether it was enough)
        let c = abs(dot(normal_near(st, *w, st.v[v as usize].p)?, d)).max(0.1);
        l = l.max(2.0 * (reach * sqrt(max(0.0, 1.0 - c * c)) / c + rad));
    }
    Some(l)
}

/// Whether edge e of solid is convex (its faces' material angle under 180 degrees),
/// taken half way along it.
fn convex_mid(st: &Store, solid: S, e: S) -> R<bool> {
    let u = edge_faces(st, solid, e)?;
    let ed = st.e[e.i()];
    let t = 0.5 * (ed.t[0] + ed.t[1]);
    let ((n1, _), (_, i2)) = (frame_at(st, &u[0], e, t)?, frame_at(st, &u[1], e, t)?);
    Ok(dot(n1, i2) < 0.0)
}

/// The section frame and the 2D problem for one edge.
struct Sec {
    /// 3D point of the 2D origin and axes; for revolved sections `axis` is the axis
    origin: V3,
    a: V3,
    b: V3,
    revolved: bool,
    /// edge point E in 2D, traces, outward normals at E, directions into the faces
    e: V2,
    tr: [T2; 2],
    nout: [V2; 2],
    into: [V2; 2],
    convex: bool,
    /// the section changes along the edge: this is the one half way, with the faces'
    /// tangents for traces (counted as revolved: no straight edge)
    free: bool,
}

/// The section half way along an edge that has no constant one.
fn free_section(st: &Store, e: S, uses: &[EUse; 2]) -> R<Sec> {
    let ed = st.e[e.i()];
    let t = 0.5 * (ed.t[0] + ed.t[1]);
    let (n1, i1) = frame_at(st, &uses[0], e, t)?;
    let (n2, i2) = frame_at(st, &uses[1], e, t)?;
    let q = eval::curve(&st.g, ed.c, t);
    let b = cross(unit(q.d1, 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 0.0))?, i1);
    let to = |x: V3| [dot(x, i1), dot(x, b)];
    let into = [to(i1), to(i2)];
    if abs(into[1][1]) < 1e-6 {
        return fail(Code::Unsupported, e.0, 0.0);
    }
    Ok(Sec { origin: q.p, a: i1, b, revolved: true, e: [0.0; 2], tr: into.map(|d| T2::L([0.0; 2], d)), nout: [to(n1), to(n2)], into, convex: dot(n1, i2) < 0.0, free: true })
}

fn section(st: &Store, e: S, uses: &[EUse; 2]) -> R<Sec> {
    let ed = st.e[e.i()];
    let c = ed.c;
    let t0 = ed.t[0];
    let p0 = eval::curve_pt(&st.g, c, t0);
    let (n1, i1) = frame_at(st, &uses[0], e, t0)?;
    let (n2_, i2) = frame_at(st, &uses[1], e, t0)?;
    let convex = dot(i1, n2_) < 0.0;
    let unsup = || Error::new(Code::Unsupported, e.0, 0.0);
    match st.g.curves[c as usize] {
        Curve::Line { d, .. } => {
            let a = i1;
            let b = cross(d, a);
            let to2 = |x: V3| [dot(sub(x, p0), a), dot(sub(x, p0), b)];
            let dir2 = |x: V3| [dot(x, a), dot(x, b)];
            let mut tr = [T2::L([0.0; 2], [1.0, 0.0]); 2];
            for (k, (u, into)) in [(uses[0], i1), (uses[1], i2)].iter().enumerate() {
                tr[k] = match st.g.surfs[st.f[u.f.i()].s as usize] {
                    Surf::Plane { .. } => T2::L([0.0, 0.0], u2(dir2(*into))),
                    Surf::Cyl { f, r } if abs(abs(dot(f.z, d)) - 1.0) < 1e-9 => T2::C(to2(f.o), r),
                    _ => return Err(unsup()),
                };
            }
            Ok(Sec { origin: p0, a, b, revolved: false, e: [0.0, 0.0], tr, nout: [u2(dir2(n1)), u2(dir2(n2_))], into: [u2(dir2(i1)), u2(dir2(i2))], convex, free: false })
        }
        Curve::Conic { f, a: ra, b: rb } if abs(ra - rb) < 1e-12 * ra => {
            let z = f.z;
            let rad = unit(sub(p0, f.o), 1e-300).ok_or(unsup())?;
            let to2 = |x: V3| [dot(sub(x, f.o), rad), dot(sub(x, f.o), z)];
            let dir2 = |x: V3| [dot(x, rad), dot(x, z)];
            let on_axis = |o: V3| len(cross(sub(o, f.o), z)) < 1e-9 * (1.0 + ra);
            let mut tr = [T2::L([0.0; 2], [1.0, 0.0]); 2];
            for (k, (u, into)) in [(uses[0], i1), (uses[1], i2)].iter().enumerate() {
                let e2 = to2(p0);
                tr[k] = match st.g.surfs[st.f[u.f.i()].s as usize] {
                    Surf::Plane { f: pf } if abs(abs(dot(pf.z, z)) - 1.0) < 1e-9 => T2::L(e2, u2(dir2(*into))),
                    Surf::Cyl { f: cf, .. } | Surf::Cone { f: cf, .. } if abs(abs(dot(cf.z, z)) - 1.0) < 1e-9 && on_axis(cf.o) => T2::L(e2, u2(dir2(*into))),
                    Surf::Sphere { f: sf, r } if on_axis(sf.o) => T2::C(to2(sf.o), r),
                    Surf::Torus { f: tf, big, r } if abs(abs(dot(tf.z, z)) - 1.0) < 1e-9 && on_axis(tf.o) => {
                        let h = dot(sub(tf.o, f.o), z);
                        T2::C([big, h], r)
                    }
                    _ => return Err(unsup()),
                };
            }
            Ok(Sec { origin: f.o, a: rad, b: z, revolved: true, e: to2(p0), tr, nout: [u2(dir2(n1)), u2(dir2(n2_))], into: [u2(dir2(i1)), u2(dir2(i2))], convex, free: false })
        }
        _ => Err(unsup()),
    }
}

/// Offset a trace by `d` along the outward normal `n` at the edge point e.
fn offset(t: T2, e: V2, n: V2, d: f64) -> T2 {
    match t {
        T2::L(p, dir) => T2::L(v2(p, n, d), dir),
        T2::C(c, r) => {
            let away = dt2(n, d2v(e, c)) > 0.0;
            T2::C(c, r + if away { d } else { -d })
        }
    }
}

/// Intersections of two traces.
fn meet(a: T2, b: T2) -> Vec<V2> {
    match (a, b) {
        (T2::L(p, d), T2::L(q, e)) => {
            let det = d[0] * e[1] - d[1] * e[0];
            if abs(det) < 1e-14 {
                return Vec::new();
            }
            let w = d2v(q, p);
            let s = (w[0] * e[1] - w[1] * e[0]) / det;
            alloc::vec![v2(p, d, s)]
        }
        (T2::L(p, d), T2::C(c, r)) | (T2::C(c, r), T2::L(p, d)) => {
            let w = d2v(p, c);
            let bq = dt2(w, d);
            let cq = dt2(w, w) - r * r;
            let disc = bq * bq - cq;
            if disc < 0.0 {
                return Vec::new();
            }
            let s = sqrt(disc);
            alloc::vec![v2(p, d, -bq - s), v2(p, d, -bq + s)]
        }
        (T2::C(c1, r1), T2::C(c2, r2)) => {
            let w = d2v(c2, c1);
            let dd = n2(w);
            if dd < 1e-14 {
                return Vec::new();
            }
            let x = (dd * dd + r1 * r1 - r2 * r2) / (2.0 * dd);
            let h2 = r1 * r1 - x * x;
            if h2 < 0.0 {
                return Vec::new();
            }
            let u = [w[0] / dd, w[1] / dd];
            let base = v2(c1, u, x);
            let h = sqrt(h2);
            alloc::vec![v2(base, [-u[1], u[0]], h), v2(base, [-u[1], u[0]], -h)]
        }
    }
}

/// Foot of p on a trace.
fn foot(t: T2, p: V2) -> V2 {
    match t {
        T2::L(q, d) => v2(q, d, dt2(d2v(p, q), d)),
        T2::C(c, r) => v2(c, u2(d2v(p, c)), r),
    }
}

/// Point at arc length s from e along a trace, in direction `into`.
/// The point of the trace at straight distance s from e (OCCT's chamfer distances: the
/// chord, not the arc, on a face curved across the edge).
fn along(t: T2, e: V2, into: V2, s: f64) -> V2 {
    match t {
        T2::L(..) => v2(e, into, s),
        T2::C(c, r) => {
            let w = d2v(e, c);
            let sg = if w[0] * into[1] - w[1] * into[0] > 0.0 { 1.0 } else { -1.0 };
            let ang = 2.0 * asin((0.5 * s / r).min(1.0));
            let (sn, cs) = sincos(sg * ang);
            [c[0] + w[0] * cs - w[1] * sn, c[1] + w[0] * sn + w[1] * cs]
        }
    }
}

/// Midpoint of the trace between e and p (on a circle: the arc through the short side).
fn mid_on(t: T2, e: V2, p: V2) -> V2 {
    match t {
        T2::L(..) => [0.5 * (e[0] + p[0]), 0.5 * (e[1] + p[1])],
        T2::C(c, r) => v2(c, u2([e[0] + p[0] - 2.0 * c[0], e[1] + p[1] - 2.0 * c[1]]), r),
    }
}

/// The tool's 2D boundary: closed list of (point, midpoint of the arc to the next point
/// or None for a straight segment).
fn profile(sec: &Sec, b: Blend, e: S) -> R<Vec<(V2, Option<V2>)>> {
    let bad = |x: f64| Error::new(Code::Geometry, e.0, x);
    let sg = if sec.convex { -1.0 } else { 1.0 };
    let (p1, p2, mid) = match b {
        Blend::Fillet(r) => {
            if !(r > 0.0) {
                return fail(Code::InvalidArg, e.0, r);
            }
            let o1 = offset(sec.tr[0], sec.e, sec.nout[0], sg * r);
            let o2 = offset(sec.tr[1], sec.e, sec.nout[1], sg * r);
            // the centre nearest the bisector guess
            let guess = v2(v2(sec.e, sec.nout[0], sg * r), sec.nout[1], sg * r);
            let c = meet(o1, o2).into_iter().min_by(|a, b| n2(d2v(*a, guess)).partial_cmp(&n2(d2v(*b, guess))).unwrap_or(core::cmp::Ordering::Equal)).ok_or(bad(0.0))?;
            let (p1, p2) = (foot(sec.tr[0], c), foot(sec.tr[1], c));
            let mut m = u2([p1[0] + p2[0] - 2.0 * c[0], p1[1] + p2[1] - 2.0 * c[1]]);
            if dt2(m, d2v(sec.e, c)) < 0.0 {
                m = [-m[0], -m[1]];
            }
            (p1, p2, Some(v2(c, m, r)))
        }
        Blend::Chamfer(d1, d2) => {
            if !(d1 > 0.0 && d2 > 0.0) {
                return fail(Code::InvalidArg, e.0, d1.min(d2));
            }
            (along(sec.tr[0], sec.e, sec.into[0], d1), along(sec.tr[1], sec.e, sec.into[1], d2), None)
        }
        Blend::ChamferAngle(d, ang) => {
            if !(d > 0.0 && ang > 0.0 && ang < HALF_PI) {
                return fail(Code::InvalidArg, e.0, ang);
            }
            let p1 = along(sec.tr[0], sec.e, sec.into[0], d);
            // the chamfer line leaves p1 at `ang` from the face (toward the edge side)
            let back = u2(d2v(sec.e, p1));
            let (sn, cs) = sincos(ang);
            let mut best: Option<V2> = None;
            for s in [1.0, -1.0] {
                let dir = [back[0] * cs - s * back[1] * sn, s * back[0] * sn + back[1] * cs];
                for q in meet(T2::L(p1, dir), sec.tr[1]) {
                    if dt2(d2v(q, sec.e), sec.into[1]) > 0.0 && dt2(d2v(q, p1), dir) > 0.0 && best.map_or(true, |b| n2(d2v(q, sec.e)) < n2(d2v(b, sec.e))) {
                        best = Some(q);
                    }
                }
            }
            (p1, best.ok_or(bad(ang))?, None)
        }
    };
    // contact points must lie on the faces' side of the edge
    for (k, p) in [p1, p2].iter().enumerate() {
        if dt2(d2v(*p, sec.e), sec.into[k]) <= 0.0 {
            return Err(bad(k as f64 + 1.0));
        }
    }
    Ok(alloc::vec![(sec.e, mid_on(sec.tr[0], sec.e, p1).into()), (p1, mid), (p2, Some(mid_on(sec.tr[1], p2, sec.e)))]
        .into_iter()
        .map(|(p, m): (V2, Option<V2>)| {
            // straight trace segments carry no midpoint
            (p, m)
        })
        .collect())
}

/// Planar face from a 2D profile mapped into 3D by `map`.
fn profile_face(st: &mut Store, prof: &[(V2, Option<V2>)], lines: &[bool], map: &dyn Fn(V2) -> V3) -> R<S> {
    let vs = st.vertices(&prof.iter().map(|(p, _)| map(*p)).collect::<Vec<V3>>())?;
    let mut es = Vec::new();
    for k in 0..prof.len() {
        let (a, b) = (vs[k], vs[(k + 1) % vs.len()]);
        let e = match prof[k].1 {
            Some(m) if !lines.get(k).copied().unwrap_or(true) => build::arc3(st, a, map(m), b)?,
            _ => build::line_edge(st, a, b)?,
        };
        es.push(e);
    }
    let w = st.wire(&es)?;
    build::planar_face(st, &[w])
}

/// Convex polyhedron {x : n_i . x <= h_i} as a solid (None if empty or unbounded).
pub fn polyhedron(st: &mut Store, planes: &[(V3, f64)]) -> R<S> {
    let n = planes.len();
    let scale_ = planes.iter().map(|p| abs(p.1)).fold(1.0, max);
    let eps = 1e-9 * scale_;
    let mut pts: Vec<V3> = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let (a, b, c) = (planes[i].0, planes[j].0, planes[k].0);
                let det = dot(a, cross(b, c));
                if abs(det) < 1e-12 {
                    continue;
                }
                let p = scale(add(add(scale(cross(b, c), planes[i].1), scale(cross(c, a), planes[j].1)), scale(cross(a, b), planes[k].1)), 1.0 / det);
                if planes.iter().all(|q| dot(q.0, p) <= q.1 + eps) && !pts.iter().any(|x| dist(*x, p) <= eps) {
                    pts.push(p);
                }
            }
        }
    }
    if pts.len() < 4 {
        return fail(Code::Degenerate, NONE, pts.len() as f64);
    }
    let vs = st.vertices(&pts)?;
    let mut edges: Vec<((usize, usize), S)> = Vec::new();
    let mut faces = Vec::new();
    for (nrm, h) in planes {
        let on: Vec<usize> = (0..pts.len()).filter(|&k| abs(dot(*nrm, pts[k]) - h) <= eps).collect();
        if on.len() < 3 {
            continue;
        }
        let cen = scale(on.iter().fold([0.0; 3], |a, &k| add(a, pts[k])), 1.0 / on.len() as f64);
        let f = Frame::new(cen, *nrm, None).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
        let mut ord: Vec<(f64, usize)> = on.iter().map(|&k| {
            let l = f.to_local(pts[k]);
            (atan2(l[1], l[0]), k)
        }).collect();
        crate::math::sort_by(&mut ord, |a, b| a.0 < b.0);
        let mut es = Vec::new();
        for m in 0..ord.len() {
            let (a, b) = (ord[m].1, ord[(m + 1) % ord.len()].1);
            let key = (a.min(b), a.max(b));
            let e = match edges.iter().find(|x| x.0 == key) {
                Some(x) => x.1,
                None => {
                    let e = build::line_edge(st, vs[key.0], vs[key.1])?;
                    edges.push((key, e));
                    e
                }
            };
            es.push(if a == key.0 { e } else { e.flip() });
        }
        let w = st.wire(&es)?;
        let s = st.g.plane(f)?;
        faces.push(build::face_auto(st, s, &[w], 0.0)?);
    }
    let sh = st.shell(&faces)?;
    let sh = if mass::volume(st, sh)? < 0.0 {
        let fl: Vec<S> = faces.iter().map(|f| f.flip()).collect();
        st.shell(&fl)?
    } else {
        sh
    };
    st.solid(&[sh])
}

/// Fillet or chamfer `edges` of `solid`. `refs` optionally names, per edge, the face that
/// the first distance is measured on (chamfers). Returns the new solid.

pub fn blend(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S]) -> R<S> {
    st.closed_op(|st| blend_raw(st, solid, edges, b, refs))
}

fn blend_raw(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S]) -> R<S> {
    st.chk(solid, None)?;
    if edges.is_empty() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    for &e in edges.iter().chain(refs) {
        st.chk(e, Some(if refs.contains(&e) && !edges.contains(&e) { Kind::Face } else { Kind::Edge }))?;
    }
    let size = {
        let bb = mass::bbox(st, solid)?;
        dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]])
    };
    let rad = match b {
        Blend::Fillet(r) => r,
        Blend::Chamfer(a, c) => max(a, c),
        Blend::ChamferAngle(d, a) => d * max(1.0, tan(a)),
    };
    if !(rad > 0.0) || rad > size {
        return fail(Code::InvalidArg, NONE, rad);
    }
    // a selection's seams (an edge between a face and itself) and degenerate edges (a
    // sphere's or cone's pole) are not edges between faces: skipped (with their references)
    let mut es: Vec<S> = Vec::new();
    let mut rs: Vec<S> = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        if !not_an_edge(st, solid, e) {
            es.push(e);
            if let Some(r) = refs.get(i) {
                rs.push(*r);
            }
        }
    }
    if es.is_empty() {
        return fail(Code::InvalidArg, edges[0].0, 0.0);
    }
    let (edges, refs) = (&es[..], &rs[..]);
    let mark = st.mark();
    if !matches!(b, Blend::Fillet(_)) || refs.is_empty() {
        if let Some(r) = free_form(st, solid, edges, b, refs, size) {
            let r = r.and_then(|x| sound(st, solid, edges, x));
            if r.is_err() {
                // (edges that end at walls, or go on in others with a constant section)
                if !cfg!(feature = "debug") {
                    let _ = st.rollback(mark);
                }
                if let Ok(x) = run(st, solid, edges, b, refs, rad, 0).and_then(|x| sound(st, solid, edges, x)) {
                    return Ok(x);
                }
                if !cfg!(feature = "debug") {
                    let _ = st.rollback(mark);
                }
            }
            return r;
        }
    }
    let r = match (b, refs.is_empty()) {
        (Blend::Fillet(_), true) => match apart(st, solid, edges) {
            Some((free, rest)) => (|| {
                let geo = curves_of(st, &rest);
                let r1 = free_form(st, solid, &free, b, &[], size).unwrap_or_else(|| fail(Code::Unsupported, solid.0, 22.0))?;
                let next = refind(st, r1, &geo, rad);
                if next.is_empty() {
                    return fail(Code::Unsupported, solid.0, 22.0);
                }
                sectioned(st, r1, &next, b, &[], rad)
            })(),
            None => sectioned(st, solid, edges, b, refs, rad),
        },
        _ => sectioned(st, solid, edges, b, refs, rad),
    };
    let r = r.and_then(|x| sound(st, solid, edges, x));
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}

/// The solid a blend made, if the edges are gone and the edges of no new face cross (the
/// blend ran into others it does not know of).
fn sound(st: &Store, solid: S, edges: &[S], r: S) -> R<S> {
    let there = st.explore(r, Kind::Edge);
    if let Some(e) = edges.iter().find(|e| there.iter().any(|x| st.e[x.i()].tag == st.e[e.i()].tag)) {
        return fail(Code::Unsupported, e.0, 8.0);
    }
    let old: Vec<u32> = st.explore(solid, Kind::Face).iter().map(|f| f.idx()).collect();
    for f in st.explore(r, Kind::Face) {
        if !old.contains(&f.idx()) {
            let us = mass::uses(st, f)?;
            if let Some(d) = crate::valid::crossed(st, f, &us).next() {
                return fail(Code::SelfIntersect, f.0, d);
            }
        }
    }
    Ok(r)
}

/// Edges with a constant section (straight, or circles about an axis of their faces):
/// rounded by sweeping that section, two kinds of edges meeting at corners in stages.
fn sectioned(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], rad: f64) -> R<S> {
    if let Some(r) = direct(st, solid, edges, b, refs, 0) {
        if sound(st, solid, edges, r).is_ok() {
            return Ok(r);
        }
    }
    match stages(st, solid, edges, refs, b) {
        Some(first) => staged(st, solid, edges, &first, b, rad),
        None => run(st, solid, edges, b, refs, rad, 0),
    }
}

/// Distance in its plane from the edge `x` (a line or a circle arc, in the plane of the
/// circle of centre c, axis z, radius r) to that circle; None for other curves.
fn edge_to_circle(st: &Store, x: S, c: V3, z: V3, r: f64) -> Option<f64> {
    let xd = st.e[x.i()];
    let g = &st.g;
    let rad = |p: V3| { let w = sub(p, c); len(sub(w, scale(z, dot(w, z)))) };
    // the range of the distance from the centre over the edge
    let (lo, hi) = match g.curves[xd.c as usize] {
        Curve::Line { .. } => {
            let (p, q) = (eval::curve_pt(g, xd.c, xd.t[0]), eval::curve_pt(g, xd.c, xd.t[1]));
            let pq = sub(q, p);
            let t = clamp(dot(sub(c, p), pq) / dot(pq, pq).max(1e-300), 0.0, 1.0);
            (rad(madd(p, pq, t)), max(rad(p), rad(q)))
        }
        Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a => {
            let (mut lo, mut hi) = (rad(eval::curve_pt(g, xd.c, xd.t[0])), rad(eval::curve_pt(g, xd.c, xd.t[1])));
            lo = min(lo, hi);
            hi = max(hi, rad(eval::curve_pt(g, xd.c, xd.t[0])));
            // the arc's points nearest and farthest from the centre, where on the arc
            let w = sub(c, f.o);
            let w = sub(w, scale(f.z, dot(w, f.z)));
            let dl = len(w);
            if dl <= 1e-12 * (1.0 + a) {
                (lo.min(a), hi.max(a))
            } else {
                for (sg, near) in [(1.0, true), (-1.0, false)] {
                    let q = add(f.o, scale(w, sg * a / dl));
                    let lq = f.to_local(q);
                    let t = xd.t[0] + eval::rem(atan2(lq[1], lq[0]) - xd.t[0], TAU);
                    if t <= xd.t[1] {
                        let d = rad(q);
                        if near { lo = min(lo, d) } else { hi = max(hi, d) }
                    }
                }
                (lo, hi)
            }
        }
        _ => return None,
    };
    Some(if lo <= r && r <= hi { 0.0 } else { min(abs(lo - r), abs(hi - r)) })
}

/// A closed circular edge between faces of revolution about its axis (a plane normal to
/// it, a cylinder or a cone: a hole's rim, a shaft's end, a counterbore's step), standing
/// alone: blended in place. The section revolved about the axis gives the blend face and
/// the two contact circles; a plane's loop gets its contact circle, a cylinder's (cone's)
/// its contact circle and its seam cut back to it. None where the edge is not of that kind.
fn isolated_rim(st: &mut Store, cur: S, e: S, b: Blend, rf: Option<S>) -> R<Option<(S, Vec<(S, S)>, S)>> {
    let tol = st.tol.lin;
    let ed = st.e[e.i()];
    let Curve::Conic { f: cf, a: r0, .. } = st.g.curves[ed.c as usize] else { no!(201) };
    if abs(ed.t[1] - ed.t[0] - TAU) > 1e-9 {
        no!(202);
    }
    let mut uses = match edge_faces(st, cur, e) {
        Ok(u) => u,
        Err(_) => no!(203),
    };
    if let Some(r) = rf {
        if uses[1].f.idx() == r.idx() {
            uses.swap(0, 1);
        } else if uses[0].f.idx() != r.idx() {
            no!(204);
        }
    }
    let planar = |st: &Store, f: S| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { .. });
    if uses.iter().any(|u| !matches!(st.g.surfs[st.f[u.f.i()].s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. })) {
        no!(205);
    }
    let Ok(sec) = section(st, e, &uses) else { no!(206) };
    if !sec.revolved {
        no!(207);
    }
    let Ok(prof) = profile(&sec, b, e) else { no!(208) };
    if prof.len() != 3 {
        no!(209);
    }
    let z = sec.b;
    let map = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
    let pe = map(sec.e);
    let pk = [map(prof[1].0), map(prof[2].0)];
    let v = ed.v[0];
    // at its vertex: the rim and the seams of the curved faces (lines used twice by them)
    let at: Vec<S> = st.explore(cur, Kind::Edge).into_iter().filter(|x| x.idx() != e.idx() && st.e[x.i()].v.contains(&v)).collect();
    let mut seam = [S::NONE; 2];
    for k in 0..2 {
        let f = uses[k].f;
        let fws: Vec<S> = st.kids(f.fwd()).to_vec();
        let count = |st: &Store, x: S| fws.iter().map(|w| st.kids(w.fwd()).iter().filter(|y| y.idx() == x.idx()).count()).sum::<usize>();
        if count(st, e) != 1 {
            no!(210);
        }
        if planar(st, f) {
            // the rim alone in its loop
            if !fws.iter().any(|w| { let kk = st.kids(w.fwd()); kk.len() == 1 && kk[0].idx() == e.idx() }) {
                no!(211);
            }
            continue;
        }
        // (a line on a cylinder or cone, a meridian arc on a sphere)
        let Some(s) = at.iter().copied().find(|x| count(st, *x) == 2) else { no!(212) };
        let sd = st.e[s.i()];
        if sd.c == NONE || !matches!(st.g.curves[sd.c as usize], Curve::Line { .. } | Curve::Conic { .. }) || sd.v[0] == sd.v[1] {
            no!(213);
        }
        seam[k] = s;
    }
    if at.len() != seam.iter().filter(|s| **s != S::NONE).count() {
        no!(214);
    }
    // room: the other edges of each face beyond the blend's reach (across a plane from the
    // rim's circle; along a cylinder's or cone's axis from the contact circle)
    let h0 = dot(sub(pe, cf.o), z);
    for k in 0..2 {
        let f = uses[k].f;
        let reach = dist(pk[k], pe);
        for x in st.explore(f, Kind::Edge) {
            if x.idx() == e.idx() || x.idx() == seam[k].idx() || st.e[x.i()].c == NONE {
                continue;
            }
            if planar(st, f) {
                match edge_to_circle(st, x, cf.o, z, r0) {
                    Some(m) if m > reach + 100.0 * tol => {}
                    _ => no!(215),
                }
            } else {
                let mut bx = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
                mass::edge_box(st, x, &mut bx);
                let (mut lo, mut hi) = (f64::INFINITY, -f64::INFINITY);
                for c in 0..8 {
                    let q = [bx[if c & 1 == 0 { 0 } else { 3 }], bx[if c & 2 == 0 { 1 } else { 4 }], bx[if c & 4 == 0 { 2 } else { 5 }]];
                    let h = dot(sub(q, cf.o), z) - h0;
                    lo = min(lo, h);
                    hi = max(hi, h);
                }
                // (the axial span wholly on one side of the contact circle, past it)
                let hc = dot(sub(pk[k], pe), z);
                let ok = if hc >= 0.0 { lo > hc + 100.0 * tol || hi < -100.0 * tol } else { hi < hc - 100.0 * tol || lo > 100.0 * tol };
                if !ok {
                    no!(216);
                }
            }
        }
    }
    // each seam's far end beyond its contact circle
    let mut cut_t = [0.0; 2];
    for k in 0..2 {
        if seam[k] == S::NONE {
            continue;
        }
        let sd = st.e[seam[k].i()];
        let (ts, ds) = eval::project_curve(&st.g, sd.c, sd.t[0], sd.t[1], pk[k]);
        let tv = if sd.v[0] == v { sd.t[0] } else { sd.t[1] };
        let tw = if sd.v[0] == v { sd.t[1] } else { sd.t[0] };
        if ds > 10.0 * tol || abs(ts - tv) <= 10.0 * tol || abs(ts - tw) <= 10.0 * tol {
            no!(217);
        }
        cut_t[k] = ts;
    }
    // the blend: the section revolved about the axis
    let lines = [matches!(sec.tr[0], T2::L(..)), !matches!(b, Blend::Fillet(_)), matches!(sec.tr[1], T2::L(..))];
    let pf = profile_face(st, &prof, &lines, &map)?;
    let tool = build::revolve(st, pf, sec.origin, z, TAU)?;
    let tv_: Vec<S> = st.explore(tool, Kind::Vertex);
    let vat = |st: &Store, p: V3| tv_.iter().copied().find(|x| dist(st.v[x.i()].p, p) <= 1e3 * tol);
    let (Some(vq0), Some(vq1)) = (vat(st, pk[0]), vat(st, pk[1])) else { no!(218) };
    let te: Vec<S> = st.explore(tool, Kind::Edge);
    let circ = |st: &Store, w: S| te.iter().copied().find(|x| { let xv = st.e[x.i()].v; xv[0] == w.idx() && xv[1] == w.idx() && st.e[x.i()].c != NONE && matches!(st.g.curves[st.e[x.i()].c as usize], Curve::Conic { .. }) });
    let (Some(c0), Some(c1)) = (circ(st, vq0), circ(st, vq1)) else { no!(219) };
    let cc = [c0, c1];
    let Some(bf) = mass::face_uses(st, tool).into_iter().find(|f| { let es = st.explore(*f, Kind::Edge); es.iter().any(|x| x.idx() == c0.idx()) && es.iter().any(|x| x.idx() == c1.idx()) }) else { no!(220) };
    // a circle oriented to turn about the axis as the rim does (as used in a wire)
    let sense = |st: &Store, x: S| -> f64 {
        let xd = st.e[x.i()];
        let q = eval::curve(&st.g, xd.c, xd.t[0]);
        let t = if x.rev() { scale(q.d1, -1.0) } else { q.d1 };
        dot(cross(sub(q.p, cf.o), t), z)
    };
    let like = |st: &Store, x: S, used: S| -> S { if (sense(st, x) > 0.0) == (sense(st, used) > 0.0) { x } else { x.flip() } };
    let mut reps = Vec::new();
    for k in 0..2 {
        let f = uses[k].f;
        let s = st.f[f.i()].s;
        let ftol = st.f[f.i()].tol;
        let fws: Vec<S> = st.kids(f.fwd()).to_vec();
        if planar(st, f) {
            let mut ws = Vec::new();
            for &w in &fws {
                let kk: Vec<S> = st.kids(w.fwd()).to_vec();
                if kk.len() == 1 && kk[0].idx() == e.idx() {
                    let nw = st.wire(&[like(st, cc[k], kk[0])])?;
                    ws.push(nw.xor(w.rev()));
                } else {
                    ws.push(w);
                }
            }
            reps.push((f, build::face_auto(st, s, &ws, ftol)?));
            continue;
        }
        // the seam cut back to the contact circle (its pcurves kept), the contact circle's
        // pcurve in the same turn of the period as the rim's
        let sd = st.e[seam[k].i()];
        let vc = S::new(Kind::Vertex, st.e[cc[k].i()].v[0]);
        let seam2 = if sd.v[0] == v { st.edge(sd.c, cut_t[k], sd.t[1], vc, S::new(Kind::Vertex, sd.v[1]), sd.tol)? } else { st.edge(sd.c, sd.t[0], cut_t[k], S::new(Kind::Vertex, sd.v[0]), vc, sd.tol)? };
        let Some(spc) = st.pcurve(seam[k], s) else { no!(221) };
        st.add_pcurve(seam2, s, spc)?;
        let Some(epc) = st.pcurve(e, s) else { no!(222) };
        let c2 = crate::pcurve::compute(st, cc[k], s)?;
        let cd = st.e[cc[k].i()];
        let (ea, eb) = (eval::curve2_pt(&st.g, epc[0], ed.t[0]), eval::curve2_pt(&st.g, epc[0], ed.t[1]));
        let (ca, cb) = (eval::curve2_pt(&st.g, c2, cd.t[0]), eval::curve2_pt(&st.g, c2, cd.t[1]));
        let per = eval::periods(&st.g, s);
        let mut sh = [0.0; 2];
        for j in 0..2 {
            if per[j] > 0.0 {
                sh[j] = per[j] * round((min(ea[j], eb[j]) - min(ca[j], cb[j])) / per[j]);
            }
        }
        let c2 = if sh != [0.0, 0.0] { crate::pcurve::shifted(&mut st.g, c2, sh)? } else { c2 };
        st.add_pcurve(cc[k], s, [c2, NONE])?;
        let mut ws = Vec::new();
        for &w in &fws {
            let mut out = Vec::new();
            for x in st.kids(w.fwd()).to_vec() {
                if x.idx() == e.idx() {
                    out.push(like(st, cc[k], x));
                } else if x.idx() == seam[k].idx() {
                    out.push(seam2.xor(x.rev()));
                } else {
                    out.push(x);
                }
            }
            let nw = st.wire(&out)?;
            ws.push(nw.xor(w.rev()));
        }
        reps.push((f, st.face(s, &ws, ftol)?));
    }
    let blend_face = if sec.convex { bf.flip() } else { bf };
    let mut shells = Vec::new();
    let mut placed = false;
    for &sh_ in st.kids(cur).to_vec().iter() {
        let fs: Vec<S> = st.kids(sh_.fwd()).to_vec();
        let mut nfs: Vec<S> = Vec::new();
        let mut hit = 0;
        for &f in &fs {
            match reps.iter().find(|r: &&(S, S)| r.0.idx() == f.idx()) {
                Some(&(_, n)) => {
                    nfs.push(n.xor(f.rev()));
                    hit += 1;
                }
                None => nfs.push(f),
            }
        }
        if hit > 0 {
            if placed || hit != 2 {
                no!(223);
            }
            nfs.push(blend_face.xor(sh_.rev()));
            placed = true;
        }
        let ns = st.shell(&nfs)?;
        shells.push(ns.xor(sh_.rev()));
    }
    if !placed {
        no!(224);
    }
    let out = st.solid(&shells)?.xor(cur.rev());
    if !st.check(out).ok() {
        no!(225);
    }
    Ok(Some((out, reps, blend_face)))
}


/// The point nearest two lines (and the gap between them there); None when parallel.
fn meet3(o1: V3, d1: V3, o2: V3, d2: V3) -> Option<(V3, f64)> {
    let w = sub(o1, o2);
    let (a, bb, c, dd, ee) = (dot(d1, d1), dot(d1, d2), dot(d2, d2), dot(d1, w), dot(d2, w));
    let den = a * c - bb * bb;
    if !(den > 1e-24 * a * c) {
        return None;
    }
    let (s, t) = ((bb * ee - c * dd) / den, (a * ee - bb * dd) / den);
    let (p, q) = (madd(o1, d1, s), madd(o2, d2, t));
    Some((scale(add(p, q), 0.5), dist(p, q)))
}

/// Vector area of a loop of edge uses (sampled): its direction is the loop's normal by the
/// right-hand rule.
fn loop_area(st: &Store, lp: &[S]) -> V3 {
    let mut pts: Vec<V3> = Vec::new();
    for u in lp {
        let ed = st.e[u.i()];
        if ed.c == NONE {
            continue;
        }
        for j in 0..8 {
            let k = j as f64 / 8.0;
            let t = if u.rev() { ed.t[1] - (ed.t[1] - ed.t[0]) * k } else { ed.t[0] + (ed.t[1] - ed.t[0]) * k };
            pts.push(eval::curve_pt(&st.g, ed.c, t));
        }
    }
    let mut a = [0.0; 3];
    for i in 0..pts.len() {
        a = add(a, cross(pts[i], pts[(i + 1) % pts.len()]));
    }
    scale(a, 0.5)
}

/// One blended edge of a network: a line between two planes, or an arc between a plane
/// normal to its axis and a coaxial cylinder or cone.
struct NEdge {
    e: S,
    uses: [EUse; 2],
    convex: bool,
    /// line: start point, unit direction, length; contact lines (points at the start) on
    /// uses[0] / uses[1], the blend's middle point and the fillet's axis point there
    o: V3,
    d: V3,
    len: f64,
    p: [V3; 2],
    mid: V3,
    axis: V3,
    /// arc: its circle's frame and range, and its section in (radius, height) about the
    /// axis: the edge's point, contact points, middle point, fillet centre
    arc: Option<(Frame, [f64; 2], V2, [V2; 2], V2, V2)>,
    /// the blend's reach on each face (from the edge to the contact)
    reach: [f64; 2],
}

impl NEdge {
    /// The section's point at vertex v (or anywhere along a line through v's plane):
    /// contact k (0, 1) or the blend's middle (2).
    fn at(&self, st: &Store, v: u32, k: usize) -> V3 {
        match self.arc {
            None => {
                let s = dot(sub(st.v[v as usize].p, self.o), self.d);
                madd(if k < 2 { self.p[k] } else { self.mid }, self.d, s)
            }
            Some((f, t, _, pr, m, _)) => {
                let tv = if st.e[self.e.i()].v[0] == v { t[0] } else { t[1] };
                let q = if k < 2 { pr[k] } else { m };
                let (sn, cs) = sincos(tv);
                add(madd(madd(f.o, f.x, q[0] * cs), f.y(), q[0] * sn), scale(f.z, q[1]))
            }
        }
    }
    /// Unit tangent at vertex v, pointing along the edge's own direction.
    fn tangent(&self, st: &Store, v: u32) -> V3 {
        match self.arc {
            None => self.d,
            Some((f, t, ..)) => {
                let tv = if st.e[self.e.i()].v[0] == v { t[0] } else { t[1] };
                let (sn, cs) = sincos(tv);
                add(scale(f.x, -sn), scale(f.y(), cs))
            }
        }
    }
}

/// Pcurves on surface s for a loop of edge uses, continuous in (u, v) round the loop:
/// edges that have one keep it (the loop starts from the first of them), new ones are
/// computed and shifted by whole periods to follow on. False where a kept one would have
/// to move.
fn loop_pcurves(st: &mut Store, s: u32, lp: &[S], wrev: bool) -> R<bool> {
    let per = eval::periods(&st.g, s);
    let mut pc: Vec<(u32, bool)> = Vec::new();
    for x in lp {
        match st.pcurve(*x, s) {
            // (a seam's use against its own direction in the face goes by the second)
            Some(c) => pc.push((if x.rev() ^ wrev && c[1] != NONE { c[1] } else { c[0] }, true)),
            None => {
                if lp.iter().filter(|y| y.idx() == x.idx()).count() != 1 {
                    return Ok(false);
                }
                pc.push((crate::pcurve::compute(st, *x, s)?, false))
            }
        }
    }
    let ends = |st: &Store, x: S, c: u32| -> (V2, V2) {
        let ed = st.e[x.i()];
        let (a, b) = (eval::curve2_pt(&st.g, c, ed.t[0]), eval::curve2_pt(&st.g, c, ed.t[1]));
        if x.rev() { (b, a) } else { (a, b) }
    };
    let n = lp.len();
    let k0 = pc.iter().position(|x| x.1).unwrap_or(0);
    for i in 1..n {
        let (j, pj) = ((k0 + i) % n, (k0 + i - 1) % n);
        let prev_end = ends(st, lp[pj], pc[pj].0).1;
        let start = ends(st, lp[j], pc[j].0).0;
        let mut sh = [0.0; 2];
        for k in 0..2 {
            if per[k] > 0.0 {
                sh[k] = per[k] * round((prev_end[k] - start[k]) / per[k]);
            }
        }
        if sh != [0.0, 0.0] {
            if pc[j].1 {
                return Ok(false);
            }
            pc[j].0 = crate::pcurve::shifted(&mut st.g, pc[j].0, sh)?;
        }
    }
    for (x, (c, kept)) in lp.iter().zip(pc) {
        if !kept {
            st.add_pcurve(x.fwd(), s, [c, NONE])?;
        }
    }
    Ok(true)
}

/// The outward normal of face use f at its point nearest p.
fn face_normal(st: &Store, f: S, p: V3) -> Option<V3> {
    let s = st.f[f.i()].s;
    let (u, v, _) = eval::invert(&st.g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
    let n = unit(eval::normal(&eval::surf(&st.g, s, u, v)), 1e-300)?;
    Some(if f.rev() { scale(n, -1.0) } else { n })
}

/// Distance between two edges lying in one plane, each a line or a circular arc: 0 where
/// they cross; None for other curves.
fn curve_gap(st: &Store, z: S, e: S, tol: f64) -> Option<f64> {
    let g = &st.g;
    let (zd, ed) = (st.e[z.i()], st.e[e.i()]);
    let circ = |c: u32| match g.curves[c as usize] {
        Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a => Some((f, a)),
        _ => None,
    };
    let ok = |c: u32| matches!(g.curves[c as usize], Curve::Line { .. }) || circ(c).is_some();
    if zd.c == NONE || ed.c == NONE || !ok(zd.c) || !ok(ed.c) {
        return None;
    }
    // (crossing: 0; near-tangent somewhere on the curves' lines or circles: the
    // nearest pair below decides)
    if crate::isect::coplanar(g, zd.c, zd.t, ed.c, ed.t, tol).map_or(false, |h| !h.is_empty()) {
        return Some(0.0);
    }
    // the nearest pair: an end point of one edge and its foot on the other, or a pair
    // normal to both inside both (on the line through a circle's centre normal to the
    // line, or through both centres)
    let foot = |c: u32, r: [f64; 2], p: V3| eval::project_curve(g, c, r[0], r[1], p).1;
    let mut m = f64::INFINITY;
    for (a, b) in [(zd, ed), (ed, zd)] {
        for t in a.t {
            m = min(m, foot(b.c, b.t, eval::curve_pt(g, a.c, t)));
        }
    }
    let mut pairs: Vec<(V3, (u32, [f64; 2]), (u32, [f64; 2]))> = Vec::new();
    let (zc, ec) = ((zd.c, zd.t), (ed.c, ed.t));
    match (circ(zd.c), circ(ed.c)) {
        (None, None) => {}
        (Some((f, r)), None) | (None, Some((f, r))) => {
            let (l, c) = if circ(zd.c).is_none() { (zc, ec) } else { (ec, zc) };
            let Curve::Line { o, d } = g.curves[l.0 as usize] else { return None };
            if let Some(u) = unit(sub(madd(o, d, dot(sub(f.o, o), d)), f.o), 1e-300) {
                for sg in [1.0, -1.0] {
                    pairs.push((madd(f.o, u, sg * r), c, l));
                }
            }
        }
        (Some((f1, r1)), Some((f2, r2))) => {
            if let Some(u) = unit(sub(f2.o, f1.o), 1e-300) {
                for sg in [1.0, -1.0] {
                    pairs.push((madd(f1.o, u, sg * r1), zc, ec));
                    pairs.push((madd(f2.o, u, sg * r2), ec, zc));
                }
            }
        }
    }
    for (q, on, other) in pairs {
        if foot(on.0, on.1, q) <= 1e-9 * (1.0 + len(q)) {
            m = min(m, foot(other.0, other.1, q));
        }
    }
    Some(m)
}

/// Whether edge z (a line or circular arc in the plane) enters the strip a straight blend
/// takes from a face: the rectangle along the edge (from o, unit direction d, from l0 to
/// l1) reaching `reach` toward w (unit, in the plane), grown by m. None for other curves.
fn in_strip(st: &Store, z: S, o: V3, d: V3, l: [f64; 2], w: V3, reach: f64, m: f64) -> Option<bool> {
    let zd = st.e[z.i()];
    if zd.c == NONE {
        return None;
    }
    let loc = |p: V3| [dot(sub(p, o), d), dot(sub(p, o), w)];
    let inside = |q: [f64; 2]| q[0] >= l[0] - m && q[0] <= l[1] + m && q[1] >= -m && q[1] <= reach + m;
    let (a, b) = (eval::curve_pt(&st.g, zd.c, zd.t[0]), eval::curve_pt(&st.g, zd.c, zd.t[1]));
    if inside(loc(a)) || inside(loc(b)) {
        return Some(true);
    }
    // the rectangle's sides (in local coordinates)
    let (u0, u1, t0, t1) = (l[0] - m, l[1] + m, -m, reach + m);
    let sides = [([u0, t0], [u1, t0]), ([u1, t0], [u1, t1]), ([u1, t1], [u0, t1]), ([u0, t1], [u0, t0])];
    match st.g.curves[zd.c as usize] {
        Curve::Line { .. } => {
            let (p, q) = (loc(a), loc(b));
            for (s0, s1) in sides {
                // proper crossing of two segments
                let cr = |o_: [f64; 2], a_: [f64; 2], b_: [f64; 2]| (a_[0] - o_[0]) * (b_[1] - o_[1]) - (a_[1] - o_[1]) * (b_[0] - o_[0]);
                let (d1, d2, d3, d4) = (cr(s0, s1, p), cr(s0, s1, q), cr(p, q, s0), cr(p, q, s1));
                if (d1 > 0.0) != (d2 > 0.0) && (d3 > 0.0) != (d4 > 0.0) {
                    return Some(true);
                }
            }
            Some(false)
        }
        Curve::Conic { f, a: ra, b: rb } if abs(ra - rb) <= 1e-12 * ra => {
            let c = loc(f.o);
            for (s0, s1) in sides {
                let dv = [s1[0] - s0[0], s1[1] - s0[1]];
                let fv = [s0[0] - c[0], s0[1] - c[1]];
                let (qa, qb, qc) = (dv[0] * dv[0] + dv[1] * dv[1], 2.0 * (fv[0] * dv[0] + fv[1] * dv[1]), fv[0] * fv[0] + fv[1] * fv[1] - ra * ra);
                let disc = qb * qb - 4.0 * qa * qc;
                if disc < 0.0 {
                    continue;
                }
                for sg in [-1.0, 1.0] {
                    let k = (-qb + sg * sqrt(disc)) / (2.0 * qa);
                    if (0.0..=1.0).contains(&k) {
                        let p = add(add(o, scale(d, s0[0] + k * dv[0])), scale(w, s0[1] + k * dv[1]));
                        if eval::project_curve(&st.g, zd.c, zd.t[0], zd.t[1], p).1 <= 1e-9 * (1.0 + len(p)) + m {
                            return Some(true);
                        }
                    }
                }
            }
            Some(false)
        }
        _ => None,
    }
}

/// A selection of edges blended in place, without a Boolean: lines between planes and arcs
/// between a plane and a coaxial cylinder (cone), meeting at corners of three faces or
/// going on tangentially. Each face around the blends gets its loops again, a blended edge
/// replaced by its contact curve and an edge ending at a changed corner cut back to it;
/// each blend its face (cylinder, torus, plane or cone) between its contact curves, ended
/// at each vertex by that corner's kind:
///  * two blended edges going on tangentially (the third edge between faces tangent to
///    each other): the shared section;
///  * one blended line, the corner's third face normal to it: the section, in that face;
///  * two blended lines of an outside right-angle corner (the third edge convex, sharp):
///    the mitre where the two blends meet (the ellipse of the two cylinders, or a line);
///  * three blended lines, all convex or all concave: the ball's patch (fillets) or the
///    triangle through the faces' corner points (chamfers), as the Boolean construction's
///    corner tools make them.
/// Returns the new solid, (old face, new face) pairs and (edge, blend face) pairs; None
/// where the selection is not of that kind or a blend would reach other geometry.
fn network(st: &mut Store, cur: S, es: &[S], rfs: &[Option<S>], b: Blend) -> R<Option<(S, Vec<(S, S)>, Vec<(S, S)>)>> {
    let tol = st.tol.lin;
    #[cfg(feature = "debug")]
    unsafe {
        WHY = 0;
    }
    let rad = match b {
        Blend::Fillet(r) => Some(r),
        _ => None,
    };
    // the faces using each edge, in the order edge_faces finds them
    let fus = mass::face_uses(st, cur);
    let mut eu: Vec<(u32, EUse)> = Vec::new();
    for &f in &fus {
        for w in st.kids(f.fwd()) {
            for x in st.kids(*w) {
                eu.push((x.idx(), EUse { f, rev: x.rev() ^ w.rev() }));
            }
        }
    }
    crate::math::sort_by(&mut eu, |a, b| a.0 < b.0);
    let uses_of = |x: u32| -> Vec<EUse> {
        let i = eu.partition_point(|y| y.0 < x);
        eu[i..].iter().take_while(|y| y.0 == x).map(|y| y.1).collect()
    };
    let plane = |st: &Store, f: S| match st.g.surfs[st.f[f.i()].s as usize] {
        Surf::Plane { f: pf } => {
            let n = if f.rev() { scale(pf.z, -1.0) } else { pf.z };
            Some((n, dot(n, pf.o)))
        }
        _ => None,
    };
    let line = |st: &Store, x: S| -> Option<(V3, V3, f64)> {
        let xd = st.e[x.i()];
        if xd.c == NONE || xd.v[0] == xd.v[1] || !matches!(st.g.curves[xd.c as usize], Curve::Line { .. }) {
            return None;
        }
        let (a, c) = (eval::curve_pt(&st.g, xd.c, xd.t[0]), eval::curve_pt(&st.g, xd.c, xd.t[1]));
        let l = dist(a, c);
        Some((a, unit(sub(c, a), 1e-300)?, l))
    };
    // the blended edges
    let mut ne: Vec<NEdge> = Vec::new();
    for (i, &e) in es.iter().enumerate() {
        let ed = st.e[e.i()];
        if ed.c == NONE || ed.v[0] == ed.v[1] {
            no!(1);
        }
        let u = uses_of(e.idx());
        if u.len() != 2 || u[0].f.idx() == u[1].f.idx() {
            no!(2);
        }
        let mut uses = [u[0], u[1]];
        if let Some(r) = rfs[i] {
            if uses[1].f.idx() == r.idx() {
                uses.swap(0, 1);
            } else if uses[0].f.idx() != r.idx() {
                no!(3);
            }
        }
        let Ok(sec) = section(st, e, &uses) else { no!(4) };
        let Ok(prof) = profile(&sec, b, e) else { no!(5) };
        if prof.len() != 3 || !matches!(sec.tr[0], T2::L(..)) || !matches!(sec.tr[1], T2::L(..)) {
            no!(6);
        }
        // the fillet's centre in the section: r from both contact points, away from its middle
        let cen2 = |p1: V2, p2: V2, m: V2, r: f64| -> V2 {
            let h = [0.5 * (p1[0] + p2[0]), 0.5 * (p1[1] + p2[1])];
            let half = 0.5 * n2(d2v(p1, p2));
            let k = sqrt((r * r - half * half).max(0.0));
            v2(h, u2(d2v(h, m)), k)
        };
        let (pa, pb) = (prof[1].0, prof[2].0);
        let m2 = match prof[1].1 {
            Some(m) if rad.is_some() => m,
            _ => [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])],
        };
        let c2 = rad.map_or([0.0; 2], |r| cen2(pa, pb, m2, r));
        let reach = [n2(d2v(pa, sec.e)), n2(d2v(pb, sec.e))];
        if !sec.revolved {
            let Some((o, d, len_)) = line(st, e) else { no!(7) };
            if plane(st, uses[0].f).is_none() || plane(st, uses[1].f).is_none() || dist(sec.origin, o) > tol {
                no!(8);
            }
            let map = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
            ne.push(NEdge { e: e.fwd(), uses, convex: sec.convex, o, d, len: len_, p: [map(pa), map(pb)], mid: map(m2), axis: map(c2), arc: None, reach });
        } else {
            let Curve::Conic { f, a, b: bb } = st.g.curves[ed.c as usize] else { no!(9) };
            if abs(a - bb) > 1e-12 * a || dot(f.z, sec.b) < 1.0 - 1e-12 || dist(f.o, sec.origin) > tol {
                no!(10);
            }
            // the section's radial axis at the arc's start is the frame's at angle t0: the
            // section coordinates hold at every angle
            let (sn, cs) = sincos(ed.t[0]);
            if dot(add(scale(f.x, cs), scale(f.y(), sn)), sec.a) < 1.0 - 1e-12 {
                no!(11);
            }
            ne.push(NEdge { e: e.fwd(), uses, convex: sec.convex, o: f.o, d: f.z, len: ed.t[1] - ed.t[0], p: [[0.0; 3]; 2], mid: [0.0; 3], axis: [0.0; 3], arc: Some((f, ed.t, sec.e, [pa, pb], m2, c2)), reach });
        }
    }
    let all: Vec<S> = st.explore(cur, Kind::Edge);
    let blended = |x: u32| ne.iter().position(|n| n.e.idx() == x);
    // the corners: per (vertex, face) its new point; per (edge, vertex) the new end of an
    // edge cut back
    let mut verts: Vec<u32> = ne.iter().flat_map(|n| st.e[n.e.i()].v).collect();
    crate::math::sort_by(&mut verts, |a, b| a < b);
    verts.dedup();
    let mut corner: Vec<((u32, u32), V3)> = Vec::new();
    let mut cut: Vec<((u32, u32), V3)> = Vec::new();
    // end curves: (blended edge index, vertex, kind, from point (face 0 side), to point,
    // middle point or ellipse centre); kinds: 0 a section shared by two edges going on
    // tangentially, 1 the section in an end face, 2 a mitre, 3 a ball / triangle arc
    let mut ends: Vec<(usize, u32, u8, V3, V3, V3)> = Vec::new();
    // corner patches: (vertex, ball centre, the three face corner points, concave)
    let mut patches: Vec<(u32, V3, [V3; 3], bool)> = Vec::new();
    // end-face insertions: (vertex, end face, blended edge index)
    let mut inserts: Vec<(u32, u32, usize)> = Vec::new();
    // vertices where one blend goes on in the next edge (one surface): (vertex, edges)
    let mut joints: Vec<(u32, usize, usize)> = Vec::new();
    // two end faces joined through a concave fill: (vertex, face with the contact on
    // uses[0]'s side, face on uses[1]'s side, blended edge index)
    let mut merges: Vec<(u32, S, S, usize)> = Vec::new();
    // blends ending on a slanting face: (edge index, vertex, the face's normal, where the
    // axis meets it)
    let mut slants: Vec<(usize, u32, V3, V3)> = Vec::new();
    // general mitres (vertex, the ellipse's frame: centre, x its major axis, z normal to
    // its plane; semi-axes): two cylinders crossing where the mitre does not end on its
    // major axis
    let mut mitres: Vec<(u32, Frame, f64, f64)> = Vec::new();
    // where the farther blend's end goes on along the other's wall past the mitre: (vertex,
    // that wall, blended edge index); its curve is the edge's second end curve there
    let mut onwall: Vec<(u32, u32, usize)> = Vec::new();
    for &v in &verts {
        let inc: Vec<S> = all.iter().copied().filter(|x| st.e[x.i()].v.contains(&v)).collect();
        // edges between coplanar faces (a fuse leaves them apart): not corners
        let split = |st: &Store, x: S| -> bool {
            let u = uses_of(x.idx());
            u.len() == 2 && u[0].f.idx() != u[1].f.idx() && blended(x.idx()).is_none() && matches!((plane(st, u[0].f), plane(st, u[1].f)), (Some(a), Some(c)) if dot(a.0, c.0) > 1.0 - 1e-10 && abs(a.1 - c.1) <= tol)
        };
        // (unless two blended edges go on tangentially there)
        let tr0: Vec<usize> = inc.iter().filter_map(|x| blended(x.idx())).collect();
        let goes_on = tr0.len() == 2 && abs(dot(ne[tr0[0]].tangent(st, v), ne[tr0[1]].tangent(st, v))) > 1.0 - 1e-12;
        let splits: Vec<S> = if goes_on { Vec::new() } else { inc.iter().copied().filter(|x| split(st, *x)).collect() };
        let inc: Vec<S> = if goes_on { inc } else { inc.into_iter().filter(|x| !splits.iter().any(|y| y.idx() == x.idx())).collect() };
        let tr: Vec<usize> = inc.iter().filter_map(|x| blended(x.idx())).collect();
        // a concave line ending on a plane normal to it made of coplanar faces (a fused
        // bracket's front): the fill joins the two faces it meets into one, with it (as the
        // Boolean construction's merge of the fill's end cap with the faces it lies on)
        if !splits.is_empty() {
            if tr.len() != 1 || ne[tr[0]].convex || ne[tr[0]].arc.is_some() {
                no!(69);
            }
            let n = &ne[tr[0]];
            let mut q = [[0.0; 3]; 2];
            let mut efs = [S::NONE; 2];
            for k in 0..2 {
                let fk = n.uses[k].f;
                let Some(x) = inc.iter().copied().find(|x| x.idx() != n.e.idx() && uses_of(x.idx()).iter().any(|u| u.f.idx() == fk.idx())) else { no!(70) };
                let Some(ef) = uses_of(x.idx()).iter().map(|u| u.f).find(|f| f.idx() != fk.idx()) else { no!(71) };
                let Some((nf, _)) = plane(st, ef) else { no!(72) };
                if 1.0 - abs(dot(nf, n.d)) > 1e-12 || line(st, x).is_none() {
                    no!(73);
                }
                q[k] = n.at(st, v, k);
                corner.push(((v, fk.idx()), q[k]));
                cut.push(((x.idx(), v), q[k]));
                efs[k] = ef;
            }
            // one plane, one sense (surfaces alike, faces used alike), the splits in it
            let (p0, p1) = (plane(st, efs[0]).unwrap(), plane(st, efs[1]).unwrap());
            let (Surf::Plane { f: s0 }, Surf::Plane { f: s1 }) = (st.g.surfs[st.f[efs[0].i()].s as usize], st.g.surfs[st.f[efs[1].i()].s as usize]) else { no!(74) };
            if efs[0].idx() == efs[1].idx() || efs[0].rev() != efs[1].rev() || dot(s0.z, s1.z) < 1.0 - 1e-10 || dot(p0.0, p1.0) < 1.0 - 1e-10 || abs(p0.1 - p1.1) > tol {
                no!(75);
            }
            for y in &splits {
                if uses_of(y.idx()).iter().any(|u| plane(st, u.f).map_or(true, |p| dot(p.0, p0.0) < 1.0 - 1e-10 || abs(p.1 - p0.1) > tol)) {
                    no!(76);
                }
            }
            ends.push((tr[0], v, 1, q[0], q[1], n.at(st, v, 2)));
            merges.push((v, efs[0], efs[1], tr[0]));
            continue;
        }
        // two blended edges going on tangentially: one section at the vertex. Each side's
        // contact point is shared; where a side's faces differ (tangent there, a fuse's
        // coplanar pieces or a plane going on in a cylinder) the edge between them is cut
        // back to it; no other edge meets the vertex
        if goes_on {
            let (i, j) = (tr0[0], tr0[1]);
            let (n, m) = (&ne[i], &ne[j]);
            if n.convex != m.convex {
                no!(13);
            }
            let q = [n.at(st, v, 0), n.at(st, v, 1)];
            let qm = n.at(st, v, 2);
            let Some(km0) = (0..2).find(|&k| dist(m.at(st, v, k), q[0]) <= tol) else { no!(14) };
            if dist(m.at(st, v, 1 - km0), q[1]) > tol || dist(m.at(st, v, 2), qm) > tol {
                no!(18);
            }
            let mut used = 0;
            for k in 0..2 {
                let (fa, fb) = (n.uses[k].f, m.uses[if k == 0 { km0 } else { 1 - km0 }].f);
                corner.push(((v, fa.idx()), q[k]));
                if fa.idx() == fb.idx() {
                    // the face's own seam there (a hole's wall): cut back to the contact
                    if let Some(x) = inc.iter().copied().find(|x| blended(x.idx()).is_none() && { let u = uses_of(x.idx()); u.len() == 2 && u.iter().all(|w| w.f.idx() == fa.idx()) }) {
                        cut.push(((x.idx(), v), q[k]));
                        used += 1;
                    }
                    continue;
                }
                corner.push(((v, fb.idx()), q[k]));
                let Some(x) = inc.iter().copied().find(|x| blended(x.idx()).is_none() && { let u = uses_of(x.idx()); u.len() == 2 && u.iter().any(|w| w.f.idx() == fa.idx()) && u.iter().any(|w| w.f.idx() == fb.idx()) }) else { no!(17) };
                match (face_normal(st, fa, q[k]), face_normal(st, fb, q[k])) {
                    (Some(a), Some(c)) if dot(a, c) > 1.0 - 1e-9 => {}
                    _ => no!(19),
                }
                cut.push(((x.idx(), v), q[k]));
                used += 1;
            }
            if inc.len() != 2 + used {
                no!(15);
            }
            // the same blend going on along collinear lines: one face (arcs of one circle
            // keep a face each, as the seam of the face they leave splits them)
            let same = n.arc.is_none() && m.arc.is_none() && len(cross(n.d, m.d)) <= 1e-12 && (0..2).all(|k| len(cross(sub(m.p[if k == 0 { km0 } else { 1 - km0 }], n.p[k]), n.d)) <= tol);
            if same {
                joints.push((v, i, j));
            }
            ends.push((i, v, 0, q[0], q[1], qm));
            let (a, c) = if km0 == 0 { (q[0], q[1]) } else { (q[1], q[0]) };
            ends.push((j, v, 0, a, c, qm));
            continue;
        }
        if inc.len() != 3 {
            #[cfg(feature = "debug")]
            unsafe {
                let pv = st.v[v as usize].p;
                WHYX = [pv[0] + 100.0, pv[1] + 100.0, pv[2] + 100.0, (inc.len() * 10 + splits.len()) as f64];
            }
            no!(12);
        }
        let tr: Vec<usize> = inc.iter().filter_map(|x| blended(x.idx())).collect();
        let onf = |n: &NEdge, f: S| n.uses.iter().position(|u| u.f.idx() == f.idx());
        // corners of three planes, blended lines only
        let mut faces: Vec<S> = Vec::new();
        let mut ln: Vec<(V3, V3, f64)> = Vec::new();
        for &x in &inc {
            let Some(l) = line(st, x) else { no!(20) };
            ln.push(l);
            let u = uses_of(x.idx());
            if u.len() != 2 || u[0].f.idx() == u[1].f.idx() {
                no!(21);
            }
            let (Some(a), Some(c)) = (plane(st, u[0].f), plane(st, u[1].f)) else { no!(22) };
            if dot(a.0, c.0) > 1.0 - 1e-10 {
                no!(23);
            }
            for g in u {
                if !faces.iter().any(|f| f.idx() == g.f.idx()) {
                    faces.push(g.f);
                }
            }
        }
        if faces.len() != 3 || tr.iter().any(|&i| ne[i].arc.is_some()) {
            no!(24);
        }
        match tr.len() {
            1 => {
                let n = &ne[tr[0]];
                let Some(ef) = faces.iter().copied().find(|f| onf(n, *f).is_none()) else { no!(25) };
                // the end face normal to the edge (the section), or slanting across it:
                // the blend then goes on to the face's plane and ends on it (an ellipse
                // of the cylinder, a line of the chamfer)
                let (nf, hf) = plane(st, ef).unwrap();
                let square = 1.0 - abs(dot(nf, n.d)) <= 1e-12;
                if !square && abs(dot(nf, n.d)) < 0.2 {
                    no!(26);
                }
                let onp = |p: V3| madd(p, n.d, (hf - dot(nf, p)) / dot(nf, n.d));
                let q = if square { [n.at(st, v, 0), n.at(st, v, 1)] } else { [onp(n.p[0]), onp(n.p[1])] };
                for (k, &qk) in q.iter().enumerate() {
                    corner.push(((v, n.uses[k].f.idx()), qk));
                    // the edge between this face and the end face: cut back to qk
                    let Some(x) = inc.iter().copied().find(|x| x.idx() != n.e.idx() && uses_of(x.idx()).iter().any(|u| u.f.idx() == n.uses[k].f.idx())) else { no!(27) };
                    cut.push(((x.idx(), v), qk));
                }
                if square {
                    ends.push((tr[0], v, 1, q[0], q[1], n.at(st, v, 2)));
                } else {
                    ends.push((tr[0], v, 4, q[0], q[1], onp(n.mid)));
                    slants.push((tr[0], v, nf, onp(n.axis)));
                }
                inserts.push((v, ef.idx(), tr[0]));
            }
            2 => {
                let (i, j) = (tr[0], tr[1]);
                let (n, m) = (&ne[i], &ne[j]);
                let Some(h) = inc.iter().copied().find(|x| blended(x.idx()).is_none()) else { no!(28) };
                let hl = ln[inc.iter().position(|x| x.idx() == h.idx()).unwrap()];
                // both the same way (the third edge either way): the two blends, carried
                // past the corner, meet where their surfaces cross
                if n.convex != m.convex || len(cross(n.d, m.d)) < 1e-6 {
                    no!(29);
                }
                // F0: the face both lie on; fe, fg their other faces (h between them)
                let Some(f0) = n.uses.iter().map(|u| u.f).find(|f| onf(m, *f).is_some()) else { no!(31) };
                let (k0n, k0m) = (onf(n, f0).unwrap(), onf(m, f0).unwrap());
                let (fe, fg) = (n.uses[1 - k0n].f, m.uses[1 - k0m].f);
                let hu = uses_of(h.idx());
                if !hu.iter().any(|u| u.f.idx() == fe.idx()) || !hu.iter().any(|u| u.f.idx() == fg.idx()) {
                    no!(32);
                }
                let Some((pp, g1)) = meet3(n.p[k0n], n.d, m.p[k0m], m.d) else { no!(33) };
                let Some((qe, g2)) = meet3(n.p[1 - k0n], n.d, hl.0, hl.1) else { no!(34) };
                let Some((qg, g3)) = meet3(m.p[1 - k0m], m.d, hl.0, hl.1) else { no!(35) };
                if g1 > tol || g2 > tol || g3 > tol {
                    no!(36);
                }
                if dist(qe, qg) > tol {
                    // the walls slant apart: the contact lines reach the third edge at two
                    // heights. The blend whose contact is the farther from F0 (i) runs on
                    // to the third edge; the other's (j) contact line goes on past it in
                    // its wall's plane to the mitre (X), and from X the blend i crosses
                    // that plane back to its own contact on the third edge (the Boolean
                    // construction's corner: blend i's tool trimmed by j's wall)
                    let (n0, h0) = plane(st, f0).unwrap();
                    let away = |q: V3| abs(dot(n0, q) - h0);
                    let (bi, bj, qi, qj, wi, wj, kj) = if away(qe) > away(qg) { (i, j, qe, qg, fe, fg, k0m) } else { (j, i, qg, qe, fg, fe, k0n) };
                    let (ni, nj) = (&ne[bi], &ne[bj]);
                    let Some((wn, wh)) = plane(st, wj) else { no!(84) };
                    let pv = st.v[v as usize].p;
                    let far = |x: &NEdge| { let ev = st.e[x.e.i()].v; st.v[if ev[0] == v { ev[1] } else { ev[0] } as usize].p };
                    let (Some(ai), Some(aj)) = (unit(sub(far(ni), pv), 1e-300), unit(sub(far(nj), pv), 1e-300)) else { no!(85) };
                    // the contact line of j on its wall, and where the mitre meets it
                    let (lo, ld) = (nj.p[1 - kj], nj.d);
                    let (x, c) = match rad {
                        Some(r) => {
                            let Some((c, g4)) = meet3(ni.axis, ni.d, nj.axis, nj.d) else { no!(37) };
                            let Some(w) = unit(sub(pp, c), 1e-300) else { no!(86) };
                            // the mitre's plane: through the axes' crossing, spanned by the
                            // common normal (to pp) and the corner's diagonal
                            let Some(u) = unit(sub(add(ai, aj), scale(w, dot(add(ai, aj), w))), 1e-300) else { no!(87) };
                            let np = cross(u, w);
                            let den = dot(ld, np);
                            if g4 > tol || abs(dist(pp, c) - r) > tol || abs(den) < 1e-9 {
                                no!(88);
                            }
                            let x = madd(lo, ld, dot(sub(c, lo), np) / den);
                            // the ellipse: centre c, minor axis r toward pp, major along the
                            // diagonal (the sign that holds X)
                            let u = if dot(sub(x, c), u) < 0.0 { scale(u, -1.0) } else { u };
                            let Some(fr) = Frame::new(c, cross(u, w), Some(u)) else { no!(89) };
                            mitres.push((v, fr, r / len(cross(u, ni.d)), r));
                            (x, c)
                        }
                        None => {
                            // chamfers: X where j's contact line meets i's plane
                            let Some(zi) = unit(cross(sub(ni.p[1], ni.p[0]), ni.d), 1e-300) else { no!(86) };
                            let den = dot(ld, zi);
                            if abs(den) < 1e-9 {
                                no!(88);
                            }
                            (madd(lo, ld, dot(sub(ni.p[0], lo), zi) / den), [0.0; 3])
                        }
                    };
                    // X past j's contact on the third edge (going toward the corner), off
                    // both contacts there, in j's wall plane
                    if dot(sub(x, qj), aj) > tol || dist(x, qj) <= tol || dist(x, qi) <= tol || abs(dot(wn, x) - wh) > tol {
                        no!(90);
                    }
                    corner.push(((v, f0.idx()), pp));
                    corner.push(((v, wi.idx()), qi));
                    corner.push(((v, wj.idx()), x));
                    cut.push(((h.idx(), v), qi));
                    for (b, k0) in [(i, k0n), (j, k0m)] {
                        let (fr, to) = if k0 == 0 { (pp, x) } else { (x, pp) };
                        ends.push((b, v, 2, fr, to, c));
                    }
                    // blend i's second end curve: across j's wall from X to its contact on
                    // the third edge (i's surface in that plane: an ellipse, or a line)
                    let mid = match rad {
                        Some(r) => {
                            let a0 = madd(ni.axis, ni.d, (wh - dot(wn, ni.axis)) / dot(wn, ni.d));
                            // (the axis square to the wall: a circle, any axes)
                            let Some(wd) = unit(sub(ni.d, scale(wn, dot(ni.d, wn))), 1e-9).or(unit(sub(x, a0), 1e-300)) else { no!(91) };
                            let Some(fr) = Frame::new(a0, wn, Some(wd)) else { no!(91) };
                            let (ma, mb) = (r / abs(dot(ni.d, wn)), r);
                            let ang = |p: V3| { let l = fr.to_local(p); atan2(l[1] / mb, l[0] / ma) };
                            let (t0, t1) = (ang(x), ang(qi));
                            let tm = t0 + 0.5 * (eval::rem(t1 - t0 + PI, TAU) - PI);
                            slants.push((bi, v, wn, a0));
                            fr.to_world([ma * cos(tm), mb * sin(tm), 0.0])
                        }
                        None => scale(add(x, qi), 0.5),
                    };
                    let (fr, to) = if onf(ni, wi) == Some(1) { (x, qi) } else { (qi, x) };
                    ends.push((bi, v, 6, fr, to, mid));
                    onwall.push((v, wj.idx(), bi));
                    continue;
                }
                let q = qe;
                let c = match rad {
                    Some(r) => {
                        // the axes meet at c: the cylinders (of one radius) cross in two
                        // ellipses about c; the one through the corner points, Q on the
                        // axes' plane (major axis) and P off it (minor, the radius)
                        let Some((c, g4)) = meet3(n.axis, n.d, m.axis, m.d) else { no!(37) };
                        let (a, bb) = (sub(q, c), sub(pp, c));
                        let off = |o: V3, d: V3, p: V3| len(cross(sub(p, o), d));
                        if g4 > tol || abs(len(bb) - r) > tol || abs(dot(a, bb)) > tol * r || abs(off(n.axis, n.d, q) - r) > tol || abs(off(m.axis, m.d, q) - r) > tol || len(a) < r - tol {
                            no!(38);
                        }
                        c
                    }
                    None => [0.0; 3],
                };
                corner.push(((v, f0.idx()), pp));
                corner.push(((v, fe.idx()), q));
                corner.push(((v, fg.idx()), q));
                cut.push(((h.idx(), v), q));
                // the mitre, from face 0's side to face 1's side of each blend
                let (fr_n, to_n) = if k0n == 0 { (pp, q) } else { (q, pp) };
                let (fr_m, to_m) = if k0m == 0 { (pp, q) } else { (q, pp) };
                ends.push((i, v, 2, fr_n, to_n, c));
                ends.push((j, v, 2, fr_m, to_m, c));
            }
            3 => {
                let cv = ne[tr[0]].convex;
                if tr.iter().any(|&i| ne[i].convex != cv) || (rad.is_none() && !cv) {
                    no!(39);
                }
                let mut pts = [[0.0; 3]; 3];
                for (fi, &f) in faces.iter().enumerate() {
                    let on: Vec<(usize, usize)> = tr.iter().filter_map(|&i| onf(&ne[i], f).map(|k| (i, k))).collect();
                    if on.len() != 2 {
                        no!(40);
                    }
                    let (a, c) = (&ne[on[0].0], &ne[on[1].0]);
                    let Some((p, g)) = meet3(a.p[on[0].1], a.d, c.p[on[1].1], c.d) else { no!(41) };
                    if g > tol {
                        no!(42);
                    }
                    pts[fi] = p;
                    corner.push(((v, f.idx()), p));
                }
                let mut cen = [0.0; 3];
                if let Some(r) = rad {
                    let pl: Vec<(V3, f64)> = faces.iter().map(|f| plane(st, *f).unwrap()).map(|(n, h)| (n, if cv { h - r } else { h + r })).collect();
                    let det = dot(pl[0].0, cross(pl[1].0, pl[2].0));
                    if abs(det) < 1e-12 {
                        no!(43);
                    }
                    cen = scale(add(add(scale(cross(pl[1].0, pl[2].0), pl[0].1), scale(cross(pl[2].0, pl[0].0), pl[1].1)), scale(cross(pl[0].0, pl[1].0), pl[2].1)), 1.0 / det);
                    if pts.iter().any(|p| abs(dist(*p, cen) - r) > tol) {
                        no!(44);
                    }
                }
                for &i in &tr {
                    let n = &ne[i];
                    let f0 = faces.iter().position(|f| f.idx() == n.uses[0].f.idx()).unwrap();
                    let f1 = faces.iter().position(|f| f.idx() == n.uses[1].f.idx()).unwrap();
                    let (a, c) = (pts[f0], pts[f1]);
                    let m = match rad {
                        Some(r) => madd(cen, unit(sub(add(a, c), scale(cen, 2.0)), 1e-300).unwrap_or([0.0; 3]), r),
                        None => scale(add(a, c), 0.5),
                    };
                    ends.push((i, v, 3, a, c, m));
                }
                patches.push((v, cen, pts, !cv));
            }
            _ => no!(45),
        }
    }
    // runs of edges with one blend surface (open runs only: a closed one keeps its pieces)
    let mut grp: Vec<usize> = (0..ne.len()).collect();
    let root = |g: &Vec<usize>, mut i: usize| -> usize {
        while g[i] != i {
            i = g[i];
        }
        i
    };
    for &(_, i, j) in &joints {
        let (a, c) = (root(&grp, i), root(&grp, j));
        if a != c {
            grp[c] = a;
        }
    }
    for i in 0..ne.len() {
        let r = root(&grp, i);
        let members = (0..ne.len()).filter(|&k| root(&grp, k) == r).count();
        let inner = joints.iter().filter(|x| root(&grp, x.1) == r).count();
        if members > 1 && inner + 1 != members {
            for k in 0..ne.len() {
                if root(&grp, k) == r {
                    grp[k] = k;
                }
            }
        }
    }
    let grp: Vec<usize> = (0..ne.len()).map(|i| root(&grp, i)).collect();
    joints.retain(|x| grp[x.1] == grp[x.2]);
    let corner_at = |v: u32, f: S| corner.iter().find(|x| x.0 == (v, f.idx())).map(|x| x.1);
    // each contact runs forward between its corners (an arc's contacts go round as the
    // arc does); each cut edge keeps its direction
    for n in &ne {
        let ed = st.e[n.e.i()];
        for k in 0..2 {
            let (Some(a), Some(c)) = (corner_at(ed.v[0], n.uses[k].f), corner_at(ed.v[1], n.uses[k].f)) else { no!(46) };
            match n.arc {
                None => {
                    if dot(sub(c, a), n.d) <= 10.0 * tol {
                        no!(47);
                    }
                }
                Some((_, _, _, pr, _, _)) => {
                    if pr[k][0] * (ed.t[1] - ed.t[0]) <= 10.0 * tol || dist(a, n.at(st, ed.v[0], k)) > tol || dist(c, n.at(st, ed.v[1], k)) > tol {
                        no!(48);
                    }
                }
            }
        }
    }
    let mut cuts: Vec<u32> = cut.iter().map(|c| c.0 .0).collect();
    crate::math::sort_by(&mut cuts, |a, b| a < b);
    cuts.dedup();
    let mut cut_range: Vec<(u32, [f64; 2], [Option<V3>; 2])> = Vec::new();
    for &x in &cuts {
        let xd = st.e[x as usize];
        let mut t = xd.t;
        let mut pts = [None, None];
        for k in 0..2 {
            if let Some(c) = cut.iter().find(|c| c.0 == (x, xd.v[k])) {
                let (tk, dd) = eval::project_curve(&st.g, xd.c, xd.t[0], xd.t[1], c.1);
                if dd > 10.0 * tol {
                    no!(49);
                }
                t[k] = tk;
                pts[k] = Some(c.1);
            }
        }
        if t[1] - t[0] <= 10.0 * tol {
            no!(50);
        }
        cut_range.push((x, t, pts));
    }
    // room: no other edge of a blended edge's faces within the blend's reach of it (nor of
    // another blend's on the same face); nothing else of an end face near its corner
    for (i, n) in ne.iter().enumerate() {
        let ed = st.e[n.e.i()];
        for k in 0..2 {
            let f = n.uses[k].f;
            let fpl = plane(st, f).is_some();
            for z in st.explore(f, Kind::Edge) {
                let zd = st.e[z.i()];
                if z.idx() == n.e.idx() || zd.c == NONE || zd.v.iter().any(|w| ed.v.contains(w)) {
                    continue;
                }
                // another blend joined to this one through a third (a rounded corner's
                // arc between two sides): their strips meet only through that one's
                let via = blended(z.idx()).is_some()
                    && ne.iter().any(|w| {
                        let wv = st.e[w.e.i()].v;
                        w.e.idx() != n.e.idx() && w.e.idx() != z.idx() && wv.iter().any(|x| ed.v.contains(x)) && wv.iter().any(|x| zd.v.contains(x))
                    });
                if via {
                    continue;
                }
                let rz = match blended(z.idx()) {
                    Some(j) if j != i => ne[j].uses.iter().position(|u| u.f.idx() == f.idx()).map_or(0.0, |kk| ne[j].reach[kk]),
                    _ => 0.0,
                };
                let room = n.reach[k] + rz + 100.0 * tol;
                let ok = match n.arc {
                    // in a plane: out of a line's strip (another blend's: clear of the
                    // edge by both reaches), clear of an arc; on the cylinder (cone):
                    // beyond the contact circle along the axis
                    None if fpl && rz == 0.0 => {
                        let w = unit(sub(n.p[k], madd(n.o, n.d, dot(sub(n.p[k], n.o), n.d))), 1e-300);
                        match w {
                            // (as far along as the contact line runs: past the edge's
                            // end where it meets another at a corner)
                            Some(w) => {
                                let ul = |p: Option<V3>| p.map_or(0.0, |p| dot(sub(p, n.o), n.d));
                                let (c0, c1) = (corner_at(ed.v[0], f), corner_at(ed.v[1], f));
                                let span = [min(0.0, ul(c0)), max(n.len, c1.map_or(n.len, |p| dot(sub(p, n.o), n.d)))];
                                in_strip(st, z, n.o, n.d, span, w, n.reach[k], 100.0 * tol).map_or(false, |x| !x)
                            }
                            None => false,
                        }
                    }
                    _ if fpl => curve_gap(st, z, n.e, tol).map_or(false, |m| m > room),
                    None => false,
                    // a line along the axis (a seam, a ruling) at an angle outside the
                    // arc's: clear of its strip
                    Some((af, at, _, _, _, _)) if matches!(st.g.curves[zd.c as usize], Curve::Line { d: zl, .. } if len(cross(zl, af.z)) < 1e-12) && {
                        let l = af.to_local(st.v[zd.v[0] as usize].p);
                        let a = atan2(l[1], l[0]);
                        let r = eval::rem(a - at[0], TAU);
                        let span = at[1] - at[0];
                        let gap = sqrt(l[0] * l[0] + l[1] * l[1]) * min(r, TAU - r).min(abs(r - span));
                        r >= span && gap > tol
                    } => true,
                    Some((af, _, e2, _, _, _)) => {
                        let mut bx = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
                        mass::edge_box(st, z, &mut bx);
                        let (mut lo, mut hi) = (f64::INFINITY, -f64::INFINITY);
                        for c in 0..8 {
                            let q = [bx[if c & 1 == 0 { 0 } else { 3 }], bx[if c & 2 == 0 { 1 } else { 4 }], bx[if c & 4 == 0 { 2 } else { 5 }]];
                            let h = dot(sub(q, af.o), af.z) - e2[1];
                            lo = min(lo, h);
                            hi = max(hi, h);
                        }
                        lo > room || hi < -room
                    }
                };
                if !ok {
                    #[cfg(feature = "debug")]
                    unsafe {
                        let ty = |c: u32| if c == NONE { 9.0 } else { match st.g.curves[c as usize] { Curve::Line { .. } => 1.0, Curve::Conic { .. } => 2.0, _ => 3.0 } };
                        let _ = ty;
                        let (zp, ep) = (st.v[zd.v[0] as usize].p, st.v[ed.v[0] as usize].p);
                        let (zq, eq) = (st.v[zd.v[1] as usize].p, st.v[ed.v[1] as usize].p);
                        let enc = |p: V3, q: V3| (round(p[0] + 50.0) * 1e4 + round(p[1] + 50.0) * 1e2 + round(p[2] + 50.0)) * 1e3 + 0.0 * q[0];
                        WHYX = [enc(zp, zq) / 1000.0, enc(zq, zq) / 1000.0, enc(ep, eq) / 1000.0, enc(eq, eq) / 1000.0];
                    }
                    no!(if n.arc.is_none() { 51 } else if fpl { 65 } else { 66 });
                }
            }
        }
    }
    let mut endchk: Vec<(u32, u32, usize)> = inserts.clone();
    for &(v, a, c, i) in &merges {
        endchk.push((v, a.idx(), i));
        endchk.push((v, c.idx(), i));
    }
    for &(v, ef, i) in &endchk {
        let pv = st.v[v as usize].p;
        let mut reach = max(ne[i].reach[0], ne[i].reach[1]);
        for e_ in ends.iter().filter(|x| x.0 == i && x.1 == v) {
            reach = max(reach, max(dist(pv, e_.3), max(dist(pv, e_.4), dist(pv, e_.5))));
        }
        for z in st.explore(S::new(Kind::Face, ef), Kind::Edge) {
            let zd = st.e[z.i()];
            if zd.c == NONE || zd.v.contains(&v) {
                continue;
            }
            if eval::project_curve(&st.g, zd.c, zd.t[0], zd.t[1], pv).1 <= reach + 100.0 * tol {
                no!(52);
            }
        }
    }
    // ---- topology
    let mut vtx: Vec<(V3, S)> = Vec::new();
    let mut vertex = |st: &mut Store, p: V3| -> R<S> {
        if let Some(x) = vtx.iter().find(|x| x.0 == p) {
            return Ok(x.1);
        }
        let s = st.vertex(p, 0.0)?;
        vtx.push((p, s));
        Ok(s)
    };
    // contact edges (blended edge, k) and cut edges
    let mut contact: Vec<[S; 2]> = Vec::new();
    for n in &ne {
        let ed = st.e[n.e.i()];
        let mut ce = [S::NONE; 2];
        for k in 0..2 {
            let a = vertex(st, corner_at(ed.v[0], n.uses[k].f).unwrap())?;
            let c = vertex(st, corner_at(ed.v[1], n.uses[k].f).unwrap())?;
            ce[k] = match n.arc {
                None => build::line_edge(st, a, c)?,
                Some((f, t, _, pr, _, _)) => {
                    let cf = Frame { o: add(f.o, scale(f.z, pr[k][1])), x: f.x, z: f.z };
                    let cc = st.g.conic(cf, pr[k][0], pr[k][0])?;
                    st.edge(cc, t[0], t[1], a, c, 0.0)?
                }
            };
        }
        contact.push(ce);
    }
    let mut cut_e: Vec<(u32, S)> = Vec::new();
    for &(x, t, pts) in &cut_range {
        let xd = st.e[x as usize];
        let va = match pts[0] { Some(p) => vertex(st, p)?, None => S::new(Kind::Vertex, xd.v[0]) };
        let vb = match pts[1] { Some(p) => vertex(st, p)?, None => S::new(Kind::Vertex, xd.v[1]) };
        let ne_ = st.edge(xd.c, t[0], t[1], va, vb, xd.tol)?;
        // on curved faces the cut edge keeps its pcurves (the same curve, a part of it)
        let mut surfs: Vec<u32> = uses_of(x).iter().map(|u| st.f[u.f.i()].s).collect();
        crate::math::sort_by(&mut surfs, |a, b| a < b);
        surfs.dedup();
        for s in surfs {
            if !matches!(st.g.surfs[s as usize], Surf::Plane { .. }) {
                if let Some(pc) = st.pcurve(S::new(Kind::Edge, x), s) {
                    st.add_pcurve(ne_, s, pc)?;
                }
            }
        }
        cut_e.push((x, ne_));
    }
    // end curves (blended edge, vertex) -> edge; one per vertex where two blends share it
    let mut end_e: Vec<(usize, u32, S)> = Vec::new();
    // second end curves (blended edge index, vertex, edge): across the other's wall
    let mut kedge: Vec<(usize, u32, S)> = Vec::new();
    let mut shared: Vec<(u32, S)> = Vec::new();
    for &(i, v, kind, a, c, m) in &ends {
        if kind == 0 && joints.iter().any(|x| x.0 == v) {
            continue;
        }
        if kind == 0 || kind == 2 {
            if let Some(x) = shared.iter().find(|x| x.0 == v) {
                end_e.push((i, v, x.1));
                continue;
            }
        }
        let (va, vc) = (vertex(st, a)?, vertex(st, c)?);
        let e_ = match (kind, rad) {
            (2, Some(_)) if mitres.iter().any(|x| x.0 == v) => {
                // a general mitre: the arc of the frame's ellipse between its end points
                let &(_, fr, ma, mb) = mitres.iter().find(|x| x.0 == v).unwrap();
                let ang = |p: V3| { let l = fr.to_local(p); atan2(l[1] / mb, l[0] / ma) };
                let cc = st.g.conic(fr, ma, mb)?;
                let (ta, tc) = (ang(a), ang(c));
                if dist(eval::curve_pt(&st.g, cc, ta), a) > tol || dist(eval::curve_pt(&st.g, cc, tc), c) > tol {
                    no!(92);
                }
                if ta < tc { st.edge(cc, ta, tc, va, vc, 0.0)? } else { st.edge(cc, tc, ta, vc, va, 0.0)? }
            }
            (2, Some(_)) => {
                // the ellipse of the two cylinders: centre m, through the corner point on
                // the shared face (minor axis) and the one on the sharp edge (major axis)
                let (q, pp) = if dist(a, m) > dist(c, m) { (a, c) } else { (c, a) };
                let (ma, mb) = (sub(q, m), sub(pp, m));
                let fr = Frame::new(m, cross(ma, mb), Some(ma)).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let cc = st.g.conic(fr, len(ma), len(mb))?;
                let (vq, vp) = (vertex(st, q)?, vertex(st, pp)?);
                st.edge(cc, 0.0, HALF_PI, vq, vp, 0.0)?
            }
            (4 | 6, Some(r)) => {
                // the cylinder across the plane: centre where the axis meets it, minor axis
                // r normal to the axis, major r / cos along the axis's slope in the plane;
                // from a to c by way of the middle m
                let &(_, _, nf, a0) = slants.iter().find(|x| x.0 == i && x.1 == v).ok_or(Error::new(Code::Topology, v, 0.0))?;
                let d = ne[i].d;
                // (the axis square to the plane: a circle, any axes)
                let w = unit(sub(d, scale(nf, dot(d, nf))), 1e-9).or(unit(sub(a, a0), 1e-300)).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let (ma, mb) = (r / abs(dot(d, nf)), r);
                let ang = |fr: &Frame, p: V3| { let l = fr.to_local(p); atan2(l[1] / mb, l[0] / ma) };
                let mut fr = Frame::new(a0, nf, Some(w)).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let span = |fr: &Frame| { let t0 = ang(fr, a); (t0, t0 + eval::rem(ang(fr, c) - t0, TAU), t0 + eval::rem(ang(fr, m) - t0, TAU)) };
                let (mut t0, mut t1, tm) = span(&fr);
                if tm > t1 {
                    fr = Frame::new(a0, scale(nf, -1.0), Some(w)).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                    (t0, t1, _) = span(&fr);
                }
                let cc = st.g.conic(fr, ma, mb)?;
                if dist(eval::curve_pt(&st.g, cc, t0), a) > tol || dist(eval::curve_pt(&st.g, cc, t1), c) > tol {
                    no!(83);
                }
                st.edge(cc, t0, t1, va, vc, 0.0)?
            }
            (_, Some(_)) => build::arc3(st, va, m, vc)?,
            (_, None) => build::line_edge(st, va, vc)?,
        };
        if kind == 0 || kind == 2 {
            shared.push((v, e_));
        }
        if kind == 6 {
            kedge.push((i, v, e_));
            continue;
        }
        end_e.push((i, v, e_));
    }
    let toward = |st: &Store, x: S, from: S| -> S { if st.e[x.i()].v[0] == from.idx() { x } else { x.flip() } };
    let head = |st: &Store, u: S| -> u32 { let v = st.e[u.i()].v; if u.rev() { v[0] } else { v[1] } };
    // the faces again
    let mut touched: Vec<S> = Vec::new();
    for &f in &fus {
        let fe = st.explore(f, Kind::Edge);
        if fe.iter().any(|x| blended(x.idx()).is_some() || cuts.contains(&x.idx())) || inserts.iter().any(|x| x.1 == f.idx()) {
            touched.push(f);
        }
    }
    let mut reps: Vec<(S, S)> = Vec::new();
    // per face: its wires again (as lists in the wire's own direction, and the wire's sense)
    let mut redone: Vec<(S, Vec<(Vec<S>, bool)>)> = Vec::new();
    for &f in &touched {
        let s = st.f[f.i()].s;
        let planar = matches!(st.g.surfs[s as usize], Surf::Plane { .. });
        let mut ws = Vec::new();
        for &w in st.kids(f.fwd()).to_vec().iter() {
            let xs: Vec<S> = st.kids(w.fwd()).to_vec();
            let mut out: Vec<S> = Vec::new();
            for &x in &xs {
                let n_ = if let Some(i) = blended(x.idx()) {
                    let Some(k) = ne[i].uses.iter().position(|u| u.f.idx() == f.idx()) else { no!(53) };
                    contact[i][k]
                } else if let Some(c) = cut_e.iter().find(|c| c.0 == x.idx()) {
                    c.1
                } else {
                    x.fwd()
                };
                let u = n_.xor(x.rev());
                out.push(u);
                let ov = { let v = st.e[x.i()].v; if x.rev() { v[0] } else { v[1] } };
                if let Some(&(_, _, i)) = inserts.iter().find(|y| y.0 == ov && y.1 == f.idx()) {
                    let ee = end_e.iter().find(|y| y.0 == i && y.1 == ov).unwrap().2;
                    let hv = S::new(Kind::Vertex, head(st, u));
                    out.push(toward(st, ee, hv));
                }
                if let Some(&(_, _, i)) = onwall.iter().find(|y| y.0 == ov && y.1 == f.idx()) {
                    let Some(ke) = kedge.iter().find(|y| y.0 == i && y.1 == ov).map(|y| y.2) else { no!(93) };
                    let hv = S::new(Kind::Vertex, head(st, u));
                    out.push(toward(st, ke, hv));
                }
            }
            if !planar && !loop_pcurves(st, s, &out, w.rev())? {
                no!(54);
            }
            ws.push((out, w.rev()));
        }
        redone.push((f, ws));
    }
    // joined end faces (and the fills' end curves between them): every use of their loops
    // but the edges they share, chained again; the loop going round counter-clockwise
    // first
    let tail = |st: &Store, u: S| -> u32 { let v = st.e[u.i()].v; if u.rev() { v[1] } else { v[0] } };
    let mut fgrp: Vec<(u32, usize)> = Vec::new(); // (face, group)
    for (gi, &(_, fa, fb, _)) in merges.iter().enumerate() {
        let ga = fgrp.iter().find(|x| x.0 == fa.idx()).map(|x| x.1);
        let gb = fgrp.iter().find(|x| x.0 == fb.idx()).map(|x| x.1);
        match (ga, gb) {
            (None, None) => {
                fgrp.push((fa.idx(), gi));
                fgrp.push((fb.idx(), gi));
            }
            (Some(g), None) => fgrp.push((fb.idx(), g)),
            (None, Some(g)) => fgrp.push((fa.idx(), g)),
            (Some(g), Some(h)) => {
                for x in fgrp.iter_mut() {
                    if x.1 == h {
                        x.1 = g;
                    }
                }
            }
        }
    }
    let mut gids: Vec<usize> = fgrp.iter().map(|x| x.1).collect();
    crate::math::sort_by(&mut gids, |a, b| a < b);
    gids.dedup();
    for g in gids {
        let members: Vec<usize> = (0..redone.len()).filter(|&k| fgrp.iter().any(|x| x.0 == redone[k].0.idx() && x.1 == g)).collect();
        if members.is_empty() {
            no!(77);
        }
        let mut uses: Vec<S> = Vec::new();
        for &k in &members {
            for (l, r) in &redone[k].1 {
                if *r {
                    uses.extend(l.iter().rev().map(|x| x.flip()));
                } else {
                    uses.extend_from_slice(l);
                }
            }
        }
        // shared edges drop out
        let all_u = uses.clone();
        uses.retain(|u| !all_u.iter().any(|w| w.idx() == u.idx() && w.rev() != u.rev()));
        // the fills' end curves, from where the loops leave off to where they go on
        for &(v, fa, _, i) in &merges {
            if !fgrp.iter().any(|x| x.0 == fa.idx() && x.1 == g) {
                continue;
            }
            let ee = end_e.iter().find(|y| y.0 == i && y.1 == v).ok_or(Error::new(Code::Topology, v, 0.0))?.2;
            let ev = st.e[ee.i()].v;
            let surplus = |w: u32| uses.iter().filter(|u| head(st, **u) == w).count() as i32 - uses.iter().filter(|u| tail(st, **u) == w).count() as i32;
            let u = if surplus(ev[0]) > 0 && surplus(ev[1]) < 0 { ee } else if surplus(ev[1]) > 0 && surplus(ev[0]) < 0 { ee.flip() } else { no!(78) };
            uses.push(u);
        }
        let mut loops: Vec<Vec<S>> = Vec::new();
        while !uses.is_empty() {
            let mut lp = alloc::vec![uses.remove(0)];
            loop {
                let hv = head(st, *lp.last().unwrap());
                if hv == tail(st, lp[0]) {
                    break;
                }
                let nx: Vec<usize> = (0..uses.len()).filter(|&k| tail(st, uses[k]) == hv).collect();
                if nx.len() != 1 {
                    no!(79);
                }
                lp.push(uses.remove(nx[0]));
            }
            loops.push(lp);
        }
        // the outer loop first: counter-clockwise about the surface's normal (the loops
        // are in the surface's sense)
        let f0 = redone[members[0]].0;
        let Surf::Plane { f: pf0 } = st.g.surfs[st.f[f0.i()].s as usize] else { no!(80) };
        let nrm = pf0.z;
        let Some(ko) = loops.iter().position(|l| dot(loop_area(st, l), nrm) > 0.0) else { no!(81) };
        if loops.iter().filter(|l| dot(loop_area(st, l), nrm) > 0.0).count() != 1 {
            no!(82);
        }
        loops.swap(0, ko);
        let ws: Vec<(Vec<S>, bool)> = loops.into_iter().map(|l| (l, false)).collect();
        redone[members[0]].1 = ws;
        for &k in &members[1..] {
            redone[k].1.clear();
        }
    }
    for (f, ws) in redone {
        if ws.is_empty() {
            continue;
        }
        let s = st.f[f.i()].s;
        let mut wires = Vec::new();
        for (out, r) in ws {
            let nw = st.wire(&out)?;
            wires.push(nw.xor(r));
        }
        let ftol = st.f[f.i()].tol;
        let nf = if matches!(st.g.surfs[s as usize], Surf::Plane { .. }) { build::face_auto(st, s, &wires, ftol)? } else { st.face(s, &wires, ftol)? };
        reps.push((f, nf));
        if let Some(g) = fgrp.iter().find(|x| x.0 == f.idx()).map(|x| x.1) {
            for &(fi, h) in &fgrp {
                if h == g && fi != f.idx() {
                    reps.push((S::new(Kind::Face, fi).xor(fus.iter().find(|u| u.idx() == fi).map_or(false, |u| u.rev())), nf));
                }
            }
        }
    }
    // a loop on a new surface: counter-clockwise about the surface's normal at the patch's
    // point pm, with pcurves; the face used the way `out` (away from the material) points
    let new_face = |st: &mut Store, s: u32, lp: Vec<S>, pm: V3, out: V3, planar: bool| -> R<Option<S>> {
        let (u, v, _) = eval::invert(&st.g, s, pm, None, [-1e9, 1e9, -1e9, 1e9]);
        let Some(nat) = unit(eval::normal(&eval::surf(&st.g, s, u, v)), 1e-300) else { return Ok(None) };
        let lp: Vec<S> = if dot(loop_area(st, &lp), nat) < 0.0 { lp.iter().rev().map(|x| x.flip()).collect() } else { lp };
        let w = st.wire(&lp)?;
        let f = if planar {
            build::face_auto(st, s, &[w], 0.0)?
        } else {
            if !loop_pcurves(st, s, &lp, false)? {
                return Ok(None);
            }
            st.face(s, &[w], 0.0)?
        };
        Ok(Some(if dot(nat, out) < 0.0 { f.flip() } else { f }))
    };
    let mut gens: Vec<(S, S)> = Vec::new();
    let mut added: Vec<S> = Vec::new();
    for (i, n) in ne.iter().enumerate() {
        if grp[i] != i {
            continue;
        }
        let ed = st.e[n.e.i()];
        let lp = if !joints.iter().any(|x| grp[x.1] == i) && !kedge.iter().any(|y| grp[y.0] == i) {
            let endv = |v: u32| end_e.iter().find(|y| y.0 == i && y.1 == v).unwrap().2;
            let c0 = contact[i][0];
            let c1 = contact[i][1];
            let e1 = toward(st, endv(ed.v[1]), S::new(Kind::Vertex, st.e[c0.i()].v[1]));
            let e0 = toward(st, endv(ed.v[0]), S::new(Kind::Vertex, st.e[c1.i()].v[0]));
            alloc::vec![c0, e1, c1.flip(), e0]
        } else {
            // a run: every member's contacts and the run's two end curves, chained
            let mut rest: Vec<S> = Vec::new();
            for k in (0..ne.len()).filter(|&k| grp[k] == i) {
                rest.extend_from_slice(&contact[k]);
                rest.extend(end_e.iter().filter(|y| y.0 == k).map(|y| y.2));
                rest.extend(kedge.iter().filter(|y| y.0 == k).map(|y| y.2));
            }
            let mut lp = alloc::vec![rest.remove(0)];
            while !rest.is_empty() {
                let hv = head(st, *lp.last().unwrap());
                let Some(k) = rest.iter().position(|a| st.e[a.i()].v.contains(&hv)) else { no!(67) };
                let a = rest.remove(k);
                lp.push(toward(st, a, S::new(Kind::Vertex, hv)));
            }
            if head(st, *lp.last().unwrap()) != { let u = lp[0]; let v = st.e[u.i()].v; if u.rev() { v[1] } else { v[0] } } {
                no!(68);
            }
            lp
        };
        // the blend's middle point and the direction from it toward the edge
        let (pm, toward_e) = match n.arc {
            None => {
                let pm = madd(n.mid, n.d, 0.5 * n.len);
                (pm, sub(madd(n.o, n.d, 0.5 * n.len), pm))
            }
            Some((f, t, e2, _, m2, _)) => {
                let (sn, cs) = sincos(0.5 * (t[0] + t[1]));
                let radial = add(scale(f.x, cs), scale(f.y(), sn));
                let at2 = |q: V2| add(madd(f.o, radial, q[0]), scale(f.z, q[1]));
                (at2(m2), sub(at2(e2), at2(m2)))
            }
        };
        let out_dir = if n.convex { toward_e } else { scale(toward_e, -1.0) };
        let (s, planar) = match (n.arc, rad) {
            (None, Some(r)) => {
                let ax = madd(n.axis, n.d, 0.5 * n.len);
                let out_ = unit(sub(pm, ax), 1e-300).ok_or(Error::new(Code::Degenerate, n.e.0, 0.0))?;
                let fr = Frame::new(n.axis, n.d, Some(out_)).ok_or(Error::new(Code::Degenerate, n.e.0, 1.0))?;
                (st.g.cylinder(fr, r)?, false)
            }
            (None, None) => {
                let z = unit(cross(sub(n.p[1], n.p[0]), n.d), 1e-300).ok_or(Error::new(Code::Degenerate, n.e.0, 2.0))?;
                (st.g.plane(Frame::new(n.p[0], z, Some(n.d)).ok_or(Error::new(Code::Degenerate, n.e.0, 3.0))?)?, true)
            }
            (Some((f, t, _, pr, m2, c2)), _) => {
                // the seam half a turn from the arc's middle
                let (sn, cs) = sincos(0.5 * (t[0] + t[1]));
                let radial = add(scale(f.x, cs), scale(f.y(), sn));
                match rad {
                    Some(r) => {
                        // a ring or horn torus (no spindle), the patch clear of the
                        // inner equator (where a horn torus pinches)
                        let (dm, d1) = (u2(d2v(m2, c2)), u2(d2v(pr[0], c2)));
                        if !(c2[0] >= r * (1.0 - 1e-12)) || (c2[0] <= r + 10.0 * tol && -dm[0] >= dt2(d1, dm) - 1e-9) {
                            no!(55);
                        }
                        (st.g.torus(Frame { o: add(f.o, scale(f.z, c2[1])), x: radial, z: f.z }, c2[0], r)?, false)
                    }
                    None => {
                        // the cone through both contact circles, its frame's z the way the
                        // section climbs
                        let (dr, dh) = (pr[1][0] - pr[0][0], pr[1][1] - pr[0][1]);
                        if abs(dh) <= 1e-12 * (abs(dr) + abs(dh)) {
                            no!(56);
                        }
                        let a = atan(dr / abs(dh));
                        if abs(a) <= 1e-9 {
                            no!(57);
                        }
                        let fr = Frame { o: add(f.o, scale(f.z, pr[0][1])), x: radial, z: if dh > 0.0 { f.z } else { scale(f.z, -1.0) } };
                        (st.g.cone(fr, pr[0][0], a)?, false)
                    }
                }
            }
        };
        let Some(bf) = new_face(st, s, lp, pm, out_dir, planar)? else { no!(58) };
        for k in (0..ne.len()).filter(|&k| grp[k] == i) {
            gens.push((ne[k].e, bf));
        }
        added.push(bf);
    }
    for &(v, cen, pts, concave) in &patches {
        let mut arcs: Vec<S> = end_e.iter().filter(|y| y.1 == v).map(|y| y.2).collect();
        // from the first corner point (a fillet's pole)
        let p0 = vertex(st, pts[0])?;
        let Some(k0) = arcs.iter().position(|a| st.e[a.i()].v.contains(&p0.idx())) else { no!(59) };
        let a0 = arcs.remove(k0);
        let mut lp = alloc::vec![toward(st, a0, p0)];
        while !arcs.is_empty() {
            let hv = head(st, *lp.last().unwrap());
            let Some(k) = arcs.iter().position(|a| st.e[a.i()].v.contains(&hv)) else { no!(60) };
            let a = arcs.remove(k);
            lp.push(toward(st, a, S::new(Kind::Vertex, hv)));
        }
        let pv = st.v[v as usize].p;
        let mean = scale(add(add(pts[0], pts[1]), pts[2]), 1.0 / 3.0);
        // the patch's point toward the vertex (the ball's, or the triangle's middle)
        let pm = match rad {
            Some(r) => madd(cen, unit(sub(mean, cen), 1e-300).unwrap_or([0.0; 3]), r),
            None => mean,
        };
        let out_dir = if concave { sub(pm, pv) } else { sub(pv, pm) };
        let (s, planar) = match rad {
            Some(r) => {
                // pole at one corner point, the seam through none: the arcs from the pole
                // are meridians, and at a square corner the third is the equator (exact
                // iso-parametric pcurves)
                let m = unit(sub(mean, cen), 1e-300).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let z = unit(sub(pts[0], cen), 1e-300).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let x = unit(sub(add(pts[1], pts[2]), scale(cen, 2.0)), 1e-300).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let fr = Frame::new(cen, z, Some(x)).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
                let s = st.g.sphere(fr, r)?;
                // the pole closes the loop in (u, v): a degenerate edge from the arriving
                // meridian's u to the leaving one's
                let uof = |p: V3| { let l = fr.to_local(p); atan2(l[1], l[0]) };
                let (hin, hout) = (st.e[lp[lp.len() - 1].i()].v, st.e[lp[0].i()].v);
                let pin = if hin[0] == p0.idx() { hin[1] } else { hin[0] };
                let pout = if hout[0] == p0.idx() { hout[1] } else { hout[0] };
                let (ui, uo) = (uof(st.v[pin as usize].p), uof(st.v[pout as usize].p));
                let de = st.edge(NONE, min(ui, uo), max(ui, uo), p0, p0, 0.0)?;
                let pc = st.g.line2([0.0, HALF_PI], [1.0, 0.0])?;
                st.add_pcurve(de, s, [pc, NONE])?;
                lp.push(if ui < uo { de } else { de.flip() });
                let _ = m;
                (s, false)
            }
            None => {
                let z = unit(cross(sub(pts[1], pts[0]), sub(pts[2], pts[0])), 1e-300).ok_or(Error::new(Code::Degenerate, v, 1.0))?;
                (st.g.plane(Frame::new(pts[0], z, None).ok_or(Error::new(Code::Degenerate, v, 2.0))?)?, true)
            }
        };
        let Some(cf) = new_face(st, s, lp, pm, out_dir, planar)? else { no!(61) };
        added.push(cf);
    }
    // the shell again
    let mut shells = Vec::new();
    let mut placed = false;
    for &sh in st.kids(cur).to_vec().iter() {
        let fs: Vec<S> = st.kids(sh.fwd()).to_vec();
        let mut nfs: Vec<S> = Vec::new();
        let mut hit = false;
        for &f in &fs {
            match reps.iter().find(|r| r.0.idx() == f.idx()) {
                Some(&(_, n)) => {
                    if !nfs.iter().any(|x| x.idx() == n.idx()) {
                        nfs.push(n.xor(f.rev()));
                    }
                    hit = true;
                }
                None => nfs.push(f),
            }
        }
        if hit {
            if placed {
                no!(62);
            }
            nfs.extend(added.iter().map(|a| a.xor(sh.rev())));
            placed = true;
        }
        let ns = st.shell(&nfs)?;
        shells.push(ns.xor(sh.rev()));
    }
    if !placed {
        no!(63);
    }
    let out = st.solid(&shells)?.xor(cur.rev());
    if !st.check(out).ok() {
        no!(64);
    }
    Ok(Some((out, reps, gens)))
}

/// Blends done in place (no Boolean): lines and arcs (`network`) and
/// closed circular rims standing alone (`isolated_rim`), when no edge continues another
/// tangentially and every blend keeps to its own faces. History as `run` records it.
fn direct(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], from: u32) -> Option<S> {
    // the selection grown along tangent chains (as `run` grows it); references only
    // for a selection that does not grow
    let Ok(grown) = tangent_chains_from(st, solid, edges, from) else { #[cfg(feature = "debug")] unsafe { WHY = 100; } return None; };
    if grown.len() != edges.len() && !refs.is_empty() {
        { #[cfg(feature = "debug")] unsafe { WHY = 101; } return None; }
    }
    let inputs_ = edges;
    let edges = &grown[..];
    let mut straight: Vec<(S, Option<S>)> = Vec::new();
    let mut rims: Vec<(S, Option<S>)> = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        let rf = refs.get(i).copied().filter(|r| *r != S::NONE);
        let ed = st.e[e.i()];
        if ed.c == NONE {
            { #[cfg(feature = "debug")] unsafe { WHY = 102; } return None; }
        }
        match st.g.curves[ed.c as usize] {
            Curve::Conic { .. } if ed.v[0] == ed.v[1] => rims.push((e.fwd(), rf)),
            Curve::Line { .. } | Curve::Conic { .. } => straight.push((e.fwd(), rf)),
            _ => return None,
        }
    }
    // a rim's vertex is its own
    for (e, _) in &rims {
        let v = st.e[e.i()].v[0];
        if edges.iter().filter(|x| st.e[x.i()].v.contains(&v)).count() != 1 {
            { #[cfg(feature = "debug")] unsafe { WHY = 103; } return None; }
        }
    }
    let mark = st.mark();
    let tags: Vec<u32> = mass::face_uses(st, solid).iter().map(|f| st.f[f.i()].tag).collect();
    let mut image: Vec<(u32, u32)> = Vec::new();
    let mut gen: Vec<(u32, u32)> = Vec::new();
    let note = |st: &Store, image: &mut Vec<(u32, u32)>, reps: &[(S, S)]| {
        for (old, new) in reps {
            let (ot, nt) = (st.f[old.i()].tag, st.f[new.i()].tag);
            // (every original face merged into the one replaced)
            let mut hit = false;
            for x in image.iter_mut().filter(|x| x.1 == ot) {
                x.1 = nt;
                hit = true;
            }
            if !hit {
                image.push((ot, nt));
            }
        }
    };
    // the blended edges' faces split from a neighbour on the same surface (the seams a
    // Boolean leaves) are merged with it first: a blend's strip may cross where a seam was
    let mut srf: Vec<u32> = Vec::new();
    for e in edges {
        let Ok(u) = edge_faces(st, solid, *e) else { #[cfg(feature = "debug")] unsafe { WHY = 107; } return None; };
        srf.extend(u.iter().map(|x| st.f[x.f.i()].s));
    }
    let mut cur = match crate::heal::unify_sel(st, solid, Some(&srf)) {
        Ok((out, map)) => {
            let reps: Vec<(S, S)> = map.iter().map(|&(o, n)| (S::new(Kind::Face, o), n)).collect();
            note(st, &mut image, &reps);
            out
        }
        Err(_) => {
            let _ = st.rollback(mark);
            { #[cfg(feature = "debug")] unsafe { WHY = 108; } return None; }
        }
    };
    if !straight.is_empty() {
        let es: Vec<S> = straight.iter().map(|x| x.0).collect();
        let rf: Vec<Option<S>> = straight.iter().map(|x| x.1).collect();
        match network(st, cur, &es, &rf, b) {
            Ok(Some((out, reps, gens))) => {
                note(st, &mut image, &reps);
                for (e, f) in gens {
                    gen.push((st.e[e.i()].tag, st.f[f.i()].tag));
                }
                cur = out;
            }
            _r => {
                #[cfg(feature = "debug")]
                unsafe {
                    WHYX = match &_r {
                        Err(e) => [e.code() as u32 as f64, e.info(), e.entity() as f64, 0.0],
                        _ => [WHYX[0], WHYX[1], WHYX[2], WHY as f64 / 1000.0],
                    };
                }
                let _ = st.rollback(mark);
                { #[cfg(feature = "debug")] unsafe { WHY = 104; } return None; }
            }
        }
    }
    for &(e, rf) in &rims {
        match isolated_rim(st, cur, e, b, rf) {
            Ok(Some((out, reps, bf))) => {
                note(st, &mut image, &reps);
                gen.push((st.e[e.i()].tag, st.f[bf.i()].tag));
                cur = out;
            }
            _ => {
                let _ = st.rollback(mark);
                #[cfg(feature = "debug")]
                unsafe {
                    WHYX[3] = WHY as f64 / 1000.0;
                }
                { #[cfg(feature = "debug")] unsafe { WHY = 104; } return None; }
            }
        }
    }
    let kind = match b {
        Blend::Fillet(_) => 30,
        _ => 31,
    };
    let (x, y) = match b {
        Blend::Fillet(r) => (r, 0.0),
        Blend::Chamfer(a, c) => (a, c),
        Blend::ChamferAngle(a, c) => (a, c),
    };
    let mut params = Vec::new();
    params.extend_from_slice(&x.to_le_bytes());
    params.extend_from_slice(&y.to_le_bytes());
    let mut inputs = alloc::vec![solid];
    inputs.extend_from_slice(inputs_);
    let op = st.op_begin(kind, &params, &inputs);
    let ok = (|| -> R<()> {
        for t in tags {
            if let Some(&(_, n)) = image.iter().find(|x| x.0 == t) {
                st.op_rec(op, H::Modified, t, n)?;
            }
        }
        for &(et, ft) in &gen {
            st.op_rec(op, H::Generated, et, ft)?;
        }
        for &(et, _) in &gen {
            st.op_rec(op, H::Deleted, et, 0)?;
        }
        Ok(())
    })();
    if ok.is_err() {
        let _ = st.rollback(mark);
        { #[cfg(feature = "debug")] unsafe { WHY = 106; } return None; }
    }
    st.op_end(op, cur);
    Some(cur)
}

/// A fillet selection mixing free-form edges (rolling ball) with sectioned ones, where the
/// two kinds share no vertex (nor do the tangent chains grown from them): the blends are
/// apart and independent, so the free-form ones go first and the others follow on the
/// result. Returns (free-form edges, the others), or None when not of that kind.
fn apart(st: &Store, solid: S, edges: &[S]) -> Option<(Vec<S>, Vec<S>)> {
    let free = |e: S| edge_faces(st, solid, e).and_then(|u| section(st, e.fwd(), &u)).is_err();
    let (f, s): (Vec<S>, Vec<S>) = edges.iter().partition(|e| free(**e));
    if f.is_empty() || s.is_empty() {
        return None;
    }
    let vs = |es: &[S]| -> Option<Vec<u32>> { Some(tangent_chains(st, solid, es).ok()?.iter().flat_map(|e| st.e[e.i()].v).collect()) };
    let (vf, vsec) = (vs(&f)?, vs(&s)?);
    if vf.iter().any(|v| vsec.contains(v)) {
        return None;
    }
    Some((f, s))
}

/// The curves (with ranges) of edges, to find them again after another operation.
fn curves_of(st: &Store, es: &[S]) -> Vec<(u32, [f64; 2])> {
    es.iter().map(|e| (st.e[e.i()].c, st.e[e.i()].t)).collect()
}

/// The edges of `solid` lying along one of the curves `geo` (within its range): what is
/// left of those edges after another blend trimmed or split them.
fn refind(st: &Store, solid: S, geo: &[(u32, [f64; 2])], rad: f64) -> Vec<S> {
    let tol = 1e-7 * (1.0 + rad);
    let mut next: Vec<S> = Vec::new();
    for e in st.explore(solid, Kind::Edge) {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        let ps = [0.2, 0.5, 0.8].map(|k| eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * k));
        let on = geo.iter().any(|(c, t)| ps.iter().all(|p| {
            let (u, d) = eval::project_curve(&st.g, *c, t[0], t[1], *p);
            d <= tol && u >= min(t[0], t[1]) - 1e-9 && u <= max(t[0], t[1]) + 1e-9
        }));
        if on {
            next.push(e);
        }
    }
    next
}

/// Fillets along free-form edges (neither straight nor circles with a constant section):
/// when every treated edge is one, each closed chain of them between two faces is rounded
/// by the rolling ball (crate::rollball). None when the selection is not of that kind.
fn free_form(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], size: f64) -> Option<R<S>> {
    let grown = tangent_chains(st, solid, edges).ok()?;
    let free = |st: &Store, sol: S, e: S| edge_faces(st, sol, e).and_then(|u| section(st, e.fwd(), &u)).map_or(true, |_| false);
    if !crate::rollball::FORCE.load(core::sync::atomic::Ordering::Relaxed) && !grown.iter().all(|e| free(st, solid, *e)) {
        return None;
    }
    // chains: connected components, apart at pinches (where an edge's two faces are
    // tangent: its strip ends there in a point, and the next edge's strip starts anew)
    let pinched = |st: &Store, e: S, v: u32| -> bool {
        let ed = st.e[e.i()];
        let t = if ed.v[0] == v { ed.t[0] } else { ed.t[1] };
        match edge_faces(st, solid, e) {
            Ok(u) => match (frame_at(st, &u[0], e, t), frame_at(st, &u[1], e, t)) {
                (Ok(a), Ok(b)) => dot(a.0, b.0) > 1.0 - 1e-9,
                _ => false,
            },
            Err(_) => false,
        }
    };
    let mut comps: Vec<Vec<S>> = Vec::new();
    let mut left = grown.clone();
    while let Some(e) = left.pop() {
        let mut comp = alloc::vec![e];
        let mut k = 0;
        while k < comp.len() {
            let ce = comp[k];
            let v: Vec<u32> = st.e[ce.i()].v.into_iter().filter(|&x| !pinched(st, ce, x)).collect();
            let mut j = 0;
            while j < left.len() {
                if st.e[left[j].i()].v.iter().any(|x| v.contains(x)) {
                    comp.push(left.remove(j));
                } else {
                    j += 1;
                }
            }
            k += 1;
        }
        comps.push(comp);
    }
    // (a chamfer's loops only: an open chain is cut with tools)
    let round = |st: &Store, c: &Vec<S>| {
        let vs: Vec<u32> = c.iter().flat_map(|e| st.e[e.i()].v).collect();
        vs.iter().all(|v| vs.iter().filter(|x| *x == v).count() == 2)
    };
    if !matches!(b, Blend::Fillet(_)) && !comps.iter().all(|c| round(st, c)) {
        return None;
    }
    let mut cur = solid;
    for comp in comps {
        let r_ = (|| {
            let mut uses = edge_faces(st, cur, comp[0])?;
            // (the face the first distance is on first)
            if edges.iter().zip(refs).any(|(e, f)| f.idx() == uses[1].f.idx() && comp.iter().any(|c| c.idx() == e.idx())) {
                uses.swap(0, 1);
            }
            for e in &comp {
                let u = edge_faces(st, cur, *e)?;
                let same = |a: &EUse| uses.iter().any(|b| b.f.idx() == a.f.idx());
                if !(same(&u[0]) && same(&u[1])) {
                    return fail(Code::Unsupported, e.0, 21.0);
                }
            }
            crate::rollball::fillet_loop(st, cur, &comp, b, uses, size)
        })();
        match r_ {
            Ok(s) => cur = s,
            Err(e) => return Some(Err(e)),
        }
    }
    Some(Ok(cur))
}

/// Mixed corners: where a convex and concave treated edges meet at a vertex of three
/// edges, two of one kind and one of the other (or one of each, the third untreated: the
/// convex one counts as odd), the odd one is rounded first (a pocket's
/// vertical edge before its rim, a boss's before its base); the others then follow the
/// rounded outline, a tangent chain of lines and arcs, as the rolling ball does. Returns
/// the edges to round first (every treated edge of the odd ones' kind), if any vertex is
/// mixed and all mixed vertices agree.
fn stages(st: &Store, solid: S, edges: &[S], refs: &[S], b: Blend) -> Option<Vec<S>> {
    if !refs.is_empty() {
        return None;
    }
    let mut conv: Vec<(S, bool)> = Vec::new();
    for &e in edges {
        let uses = edge_faces(st, solid, e).ok()?;
        conv.push((e, section(st, e.fwd(), &uses).ok()?.convex));
    }
    let all: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|e| !not_an_edge(st, solid, *e)).collect();
    let mut odd_kind: Option<bool> = None;
    let mut vs: Vec<u32> = conv.iter().flat_map(|(e, _)| st.e[e.i()].v).collect();
    crate::math::sort_by(&mut vs, |a, b| a < b);
    vs.dedup();
    for v in vs {
        let at: Vec<&(S, bool)> = conv.iter().filter(|(e, _)| st.e[e.i()].v.contains(&v)).collect();
        let cx = at.iter().filter(|x| x.1).count();
        if cx == 0 || cx == at.len() {
            continue;
        }
        let degree = all.iter().filter(|e| st.e[e.i()].v.contains(&v)).count();
        // (two treated edges only for fillets: the base then runs on along the corner's
        // arc into a face tangent to it; a chamfer's base would end on the other chamfer's
        // narrow face, its fill reaching past that face)
        if degree != 3 || at.len() < 2 || (at.len() == 2 && !matches!(b, Blend::Fillet(_))) {
            return None;
        }
        // the odd one's kind (convex when one convex edge meets two concave ones); with two
        // treated edges, one of each kind (a rib's end: its vertical edge and its base,
        // the third edge untreated), the convex one first: the base fillet then follows the
        // rounded outline round the corner, as the rolling ball would
        let mut kind = cx == 1;
        // two treated edges: the one whose blend ends square on the third face at the
        // vertex (normal to it, that face a plane) goes first when the other's does not
        // (a boss's concave foot ending on its top: the top edge's fillet then follows the
        // fill round, instead of running into the boss)
        if at.len() == 2 {
            let square = |x: S| -> Option<bool> {
                let u = edge_faces(st, solid, x).ok()?;
                let ed = st.e[x.i()];
                let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { return Some(false) };
                let third = mass::face_uses(st, solid).into_iter().find(|f| f.idx() != u[0].f.idx() && f.idx() != u[1].f.idx() && st.explore(*f, Kind::Vertex).iter().any(|y| y.idx() == v) && !continues(st, *f, &[u[0].f.idx(), u[1].f.idx()]))?;
                Some(matches!(st.g.surfs[st.f[third.i()].s as usize], Surf::Plane { f: pf } if len(cross(pf.z, d)) <= 1e-9))
            };
            match (square(at[0].0)?, square(at[1].0)?) {
                (true, false) => kind = at[0].1,
                (false, true) => kind = at[1].1,
                _ => {}
            }
        }
        match odd_kind {
            None => odd_kind = Some(kind),
            Some(k) if k != kind => return None,
            _ => {}
        }
    }
    // the whole kind first (all a pocket's concave edges, all a boss's convex ones), so the
    // stages agree at every corner
    let k = odd_kind?;
    let first: Vec<S> = conv.iter().filter(|x| x.1 == k).map(|x| x.0).collect();
    if first.is_empty() || first.len() == edges.len() {
        None
    } else {
        Some(first)
    }
}

/// Round `first`, then the rest: each remaining edge is found again in the result as the
/// edges lying along it (trimmed by the first blends); tangent chains add the new arcs.
fn staged(st: &mut Store, solid: S, edges: &[S], first: &[S], b: Blend, rad: f64) -> R<S> {
    let rest: Vec<S> = edges.iter().filter(|e| !first.iter().any(|x| x.idx() == e.idx())).copied().collect();
    // the rest's tangent chains in the solid as given (the second stage then grows only
    // along the first stage's new arcs)
    let rest: Vec<S> = tangent_chains(st, solid, &rest)?.into_iter().filter(|e| !first.iter().any(|x| x.idx() == e.idx())).collect();
    let geo = curves_of(st, &rest);
    let from = st.g.curves.len() as u32;
    let r1 = match direct(st, solid, first, b, &[], 0) {
        Some(r) => r,
        None => run(st, solid, first, b, &[], rad, 0)?,
    };
    let next = refind(st, r1, &geo, rad);
    if next.is_empty() {
        return fail(Code::Unsupported, solid.0, 5.0);
    }
    match direct(st, r1, &next, b, &[], from) {
        Some(r) => Ok(r),
        None => run(st, r1, &next, b, &[], rad, from),
    }
}

/// Not an edge between two faces to round: a seam (between a face and itself), a
/// degenerate edge (a pole), or an edge between faces tangent along it (coplanar faces a
/// Boolean left apart, a fillet's own edges).
/// Face f lies on the surface of one of the faces `own` (coplanar with the same sense, or
/// the same curved surface): it continues that face past a vertex.
fn continues(st: &Store, f: S, own: &[u32]) -> bool {
    let tol = st.tol.lin.max(st.f[f.i()].tol);
    let sf = &st.g.surfs[st.f[f.i()].s as usize];
    own.iter().any(|&o| {
        let so = &st.g.surfs[st.f[o as usize].s as usize];
        match (sf, so) {
            (Surf::Plane { f: a }, Surf::Plane { f: b }) => len(cross(a.z, b.z)) <= 1e-9 && abs(dot(sub(b.o, a.o), a.z)) <= tol,
            _ => crate::heal::same_domain(sf, so, tol),
        }
    })
}

fn not_an_edge(st: &Store, solid: S, e: S) -> bool {
    if st.e[e.i()].c == NONE {
        return true;
    }
    // the faces using it (one walk over the faces' wires, as edge_faces)
    let mut us: Vec<EUse> = Vec::new();
    for f in mass::face_uses(st, solid) {
        for w in st.kids(f.fwd()) {
            for x in st.kids(*w) {
                if x.idx() == e.idx() {
                    us.push(EUse { f, rev: x.rev() ^ w.rev() });
                }
            }
        }
    }
    if us.len() == 1 || (us.len() == 2 && us[0].f.idx() == us[1].f.idx()) {
        return true;
    }
    if us.len() != 2 {
        return false;
    }
    let u = [us[0], us[1]];
    let ed = st.e[e.i()];
    [0.25, 0.5, 0.75].iter().all(|k| {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k;
        match (frame_at(st, &u[0], e, t), frame_at(st, &u[1], e, t)) {
            (Ok(a), Ok(b)) => dot(a.0, b.0) > 1.0 - 1e-10,
            _ => false,
        }
    })
}

/// Unit direction in which edge e leaves its end at parameter t (one of its two).
fn leaving(st: &Store, e: S, t: f64) -> V3 {
    let ed = st.e[e.i()];
    let d = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300).unwrap_or([0.0; 3]);
    if t == ed.t[0] { d } else { scale(d, -1.0) }
}

/// The selection grown along tangent chains (as OCCT does): an edge that continues a
/// selected edge with the same tangent at a shared vertex and borders one of its faces
/// (or a face on the same surface) is filleted too, so a blend never stops abruptly inside a smooth outline.
fn tangent_chains(st: &Store, solid: S, edges: &[S]) -> R<Vec<S>> {
    tangent_chains_from(st, solid, edges, 0)
}

/// `tangent_chains` growing only into edges on curves made since index `from` (a second
/// stage's selection goes on along the first stage's new arcs, not into edges the input
/// solid had, which were not tangent to the selection there).
fn tangent_chains_from(st: &Store, solid: S, edges: &[S], from: u32) -> R<Vec<S>> {
    let all: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|e| st.e[e.i()].c != NONE).collect();
    let mut sel: Vec<S> = edges.iter().map(|e| e.fwd()).collect();
    let mut k = 0;
    while k < sel.len() {
        let e = sel[k];
        k += 1;
        let ed = st.e[e.i()];
        let fe: Vec<u32> = edge_faces(st, solid, e)?.iter().map(|u| u.f.idx()).collect();
        for (end, t) in [(ed.v[0], ed.t[0]), (ed.v[1], ed.t[1])] {
            let d = leaving(st, e, t);
            for &o in &all {
                let od = st.e[o.i()];
                if sel.iter().any(|x| x.idx() == o.idx()) || !od.v.contains(&end) || od.c < from || not_an_edge(st, solid, o) {
                    continue;
                }
                // (going on, not back: at a cusp two edges leave the vertex the same way)
                if !(0..2).any(|k| od.v[k] == end && dot(d, leaving(st, o, od.t[k])) <= 1e-9 - 1.0) {
                    continue;
                }
                // (or a face continuing one of them: a fuse leaves coplanar faces apart),
                // and of the same kind: a concave edge running tangentially into a convex
                // one (a base fillet's outline reaching a face's front edge) is no smooth
                // continuation, the ball cannot roll on from one to the other
                let fo = edge_faces(st, solid, o)?;
                if fo.iter().any(|u| fe.contains(&u.f.idx()) || continues(st, u.f, &fe)) && convex_mid(st, solid, o)? == convex_mid(st, solid, e)? {
                    sel.push(o.fwd());
                }
            }
        }
    }
    Ok(sel)
}

fn run(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], rad: f64, from: u32) -> R<S> {
    let size = {
        let bb = mass::bbox(st, solid)?;
        dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]])
    };
    let grown = tangent_chains_from(st, solid, edges, from)?;
    // in walk order along the chains (each next edge sharing a vertex with the last when
    // one does): the tools' Boolean is then built up along the outline
    let mut left = grown.clone();
    let mut grown: Vec<S> = Vec::new();
    while !left.is_empty() {
        let k = grown.last().and_then(|l: &S| {
            let lv = st.e[l.i()].v;
            left.iter().position(|e| st.e[e.i()].v.iter().any(|v| lv.contains(v)))
        });
        grown.push(left.remove(k.unwrap_or(0)));
    }
    let edges = &grown[..];
    // per edge: its faces (reference face first) and its section
    let mut info: Vec<(S, [EUse; 2], Sec)> = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        st.chk(e, Some(Kind::Edge))?;
        if st.e[e.i()].c == NONE {
            return fail(Code::Degenerate, e.0, 0.0);
        }
        let mut uses = edge_faces(st, solid, e)?;
        if let Some(rf) = refs.get(i) {
            if uses[1].f.idx() == rf.idx() {
                uses.swap(0, 1);
            } else if uses[0].f.idx() != rf.idx() && *rf != S::NONE {
                return fail(Code::InvalidArg, rf.0, i as f64);
            }
        }
        let sec = section(st, e.fwd(), &uses).or_else(|_| free_section(st, e.fwd(), &uses))?;
        info.push((e.fwd(), uses, sec));
    }
    // vertices: how many treated edges meet there
    let mut vcount: Vec<(u32, u32)> = Vec::new();
    for (e, _, _) in &info {
        let ed = st.e[e.i()];
        for v in ed.v {
            match vcount.iter_mut().find(|x| x.0 == v) {
                Some(x) => x.1 += 1,
                None => vcount.push((v, 1)),
            }
        }
    }
    // edges between faces that meet at an angle (a vertex's degree leaves out seams and
    // edges between coplanar faces a Boolean left apart)
    let all_edges: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|e| !not_an_edge(st, solid, *e)).collect();
    let degree = |st: &Store, v: u32| all_edges.iter().filter(|e| st.e[e.i()].v.contains(&v)).count() as u32;
    let mut cut_tools: Vec<S> = Vec::new();
    let mut fuse_tools: Vec<S> = Vec::new();
    let mut gen: Vec<(u32, usize)> = Vec::new(); // (edge tag, tool index in its list) per fillet face
    let mut corner_done: Vec<u32> = Vec::new();
    for (k, (e, uses, sec)) in info.iter().enumerate() {
        let ed = st.e[e.i()];
        let prof = profile(sec, b, *e)?;
        // straight pieces of the profile: traces that are lines; the blend segment is a
        // line for chamfers
        let lines = [matches!(sec.tr[0], T2::L(..)), !matches!(b, Blend::Fillet(_)), matches!(sec.tr[1], T2::L(..))];
        let free = ed.v.map(|v| { let n = vcount.iter().find(|x| x.0 == v).map_or(1, |x| x.1); n < degree(st, v) || n == 1 });
        // an end where another treated edge continues with the same tangent: the tools
        // meet exactly there (no extension), on the plane normal to the tangent
        let smooth = |st: &Store, v: u32, t: f64| -> bool {
            let d = leaving(st, *e, t);
            info.iter().any(|(o, _, _)| {
                let od = st.e[o.i()];
                o.idx() != e.idx() && (0..2).any(|k| od.v[k] == v && dot(d, leaving(st, *o, od.t[k])) <= 1e-9 - 1.0)
            })
        };
        let (sm0, sm1) = (smooth(st, ed.v[0], ed.t[0]), smooth(st, ed.v[1], ed.t[1]));
        // each contact line must lie on its face (or on faces joined to it across edges
        // that are no edges: seams, coplanar faces a Boolean left apart); where it does
        // not (a hole in the way, a face narrower than the blend) `reached` decides
        let mut crosses = false;
        if !sec.revolved {
            let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
            let len_ = ed.t[1] - ed.t[0];
            let tol = st.tol.lin;
            for (k, pk) in [(0usize, prof[1].0), (1usize, prof[2].0)] {
                let mut fs: Vec<S> = alloc::vec![uses[k].f];
                let mut i = 0;
                while i < fs.len() {
                    for be in st.explore(fs[i], Kind::Edge) {
                        if not_an_edge(st, solid, be) {
                            for g in mass::face_uses(st, solid) {
                                if !fs.iter().any(|x| x.idx() == g.idx()) && st.explore(g, Kind::Edge).iter().any(|x| x.idx() == be.idx()) {
                                    fs.push(g);
                                }
                            }
                        }
                    }
                    i += 1;
                }
                let a3 = add(add(sec.origin, scale(sec.a, pk[0])), scale(sec.b, pk[1]));
                let line = |t: f64| (madd(a3, d, t), d);
                let mut on = false;
                for &f in &fs {
                    let fi = crate::boolean::finfo(st, f, 0, tol)?;
                    let m = madd(a3, d, 0.5 * len_);
                    let (u, w, _) = eval::invert(&st.g, fi.s, m, None, [-1e9, 1e9, -1e9, 1e9]);
                    on |= crate::boolean::in_face(st, &fi, [u, w], m, tol) != 0;
                    for be in st.explore(f, Kind::Edge) {
                        let bd = st.e[be.i()];
                        // edges at the blended edge's ends: its corners trim the line there
                        if bd.c == NONE || not_an_edge(st, solid, be) || be.idx() == e.idx() || bd.v.iter().any(|v| ed.v.contains(v)) {
                            continue;
                        }
                        let g = &st.g;
                        let bc = |t: f64| { let x = eval::curve(g, bd.c, t); (x.p, x.d1) };
                        for (t, _, _) in crate::isect::curve_curve(&line, [0.0, len_], &bc, bd.t, tol) {
                            crosses |= t > tol && t < len_ - tol;
                        }
                    }
                }
                crosses |= !on;
            }
        }
        // where an end runs into a wall the tool first goes on past it and the wall is
        // carried on through the blend (`reached`); where that is not to be had, the tool is
        // trimmed by the wall's surface
        let mut make = |st: &mut Store, carve: bool, more: f64, past: &mut bool| -> R<S> { let flush = more == 0.0; Ok(if sec.free {
            if ed.v[0] == ed.v[1] {
                // round and closed: in two halves
                let t = 0.5 * (ed.t[0] + ed.t[1]);
                let mut two = Vec::new();
                for r in [[ed.t[0], t], [t, ed.t[1]]] {
                    two.push(crate::rollball::tool(st, *e, r, uses, b, sec.convex, [0.0; 2], size)?);
                }
                let ring = merge_chains(st, two)?;
                if ring.len() > 1 {
                    return fail(Code::Topology, e.0, 30.0);
                }
                ring[0]
            } else {
                let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                let mut ext = [0.0; 2];
                let mut trims: Vec<(S, usize, f64)> = Vec::new();
                for k in 0..2 {
                    let v = ed.v[k];
                    if if k == 0 { sm0 } else { sm1 } {
                        continue;
                    }
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|g| !own.contains(&g.idx()) && st.explore(*g, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *g, &own)).collect();
                    if walls.is_empty() {
                        continue;
                    }
                    ext[k] = past_walls(st, &walls, v, leaving(st, *e, ed.t[k]), &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 2.0))?;
                    if !vcount.iter().any(|x| x.0 == v && x.1 > 1) {
                        *past = true;
                        if !carve && walls.len() == 1 {
                            trims.push((walls[0], k, 0.5 * min(1.0, ext[k] / dist(st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p))));
                        }
                    }
                }
                let mut t = crate::rollball::tool(st, *e, ed.t, uses, b, sec.convex, ext, size)?;
                // (by the wall's whole surface: an end piece's sections, found anew, would lie
                // next to the tool's and not on them)
                for (w, k, z) in trims {
                    let keep = eval::curve_pt(&st.g, ed.c, ed.t[k] + 0.5 * z * (ed.t[1 - k] - ed.t[k]));
                    let Some((sd, inside)) = side_of(st, w, keep, eval::curve_pt(&st.g, ed.c, ed.t[k]), 2.0 * size)? else { return fail(Code::Unsupported, ed.v[k], 4.0) };
                    t = boolean(st, if inside { Op::Common } else { Op::Cut }, &[t, sd], 0.0)?;
                }
                t
            }
        } else if !sec.revolved {
            let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
            let len_ = ed.t[1] - ed.t[0];
            // free ends are extended through the end face; ends at a corner blend too
            // (the union of the tools is cut); concave tools stop at the edge's ends
            let ext = if sec.convex { 2.0 * rad * if flush { 1.0 } else { more } } else { 0.0 };
            let (mut m0, mut m1) = (if sm0 { 0.0 } else if sec.convex || free[0] { ext } else { 0.0 }, if sm1 { 0.0 } else if sec.convex || free[1] { ext } else { 0.0 });
            // an end where the solid goes on past the edge (the edge stands out of a face
            // there): no extension, which would cut into that material; exact when the
            // face there is normal to the edge, otherwise not supported
            let mut trims: Vec<(V3, V3)> = Vec::new();
            // corners where this tool goes on past the vertex and is cut by the region on
            // the far side of the other edge's fillet (vertex, other edge, extension)
            let mut ext_ends: Vec<(u32, usize, f64)> = Vec::new();
            // convex ends on a curved wall: (wall, a point of the edge, the vertex)
            let mut conv_side: Vec<(S, usize)> = Vec::new();
            if sec.convex {
                let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                for (k, m) in [(0usize, &mut m0), (1usize, &mut m1)] {
                    if *m == 0.0 {
                        continue;
                    }
                    let v = ed.v[k];
                    let out = if k == 0 { scale(d, -1.0) } else { d };
                    // a little way into the material the tool removes (along the faces'
                    // inward bisector), off the faces' planes: past the end, a point on
                    // the continuation of a face is on the boundary, not inside
                    let w = [-(sec.nout[0][0] + sec.nout[1][0]), -(sec.nout[0][1] + sec.nout[1][1])];
                    let wl = sqrt(w[0] * w[0] + w[1] * w[1]).max(1e-300);
                    let bis = add(scale(sec.a, w[0] / wl), scale(sec.b, w[1] / wl));
                    let q = madd(madd(st.v[v as usize].p, out, rad), bis, 0.1 * rad);
                    if flush && square_end(st, solid, v, scale(out, -1.0)) {
                        *m = 0.0;
                        continue;
                    }
                    if crate::boolean::classify(st, solid, q, st.tol.lin)? != 1 {
                        continue;
                    }
                    // a reflex corner where another treated convex straight edge meets this
                    // one (a pocket's rim): the removal lies under both extended fillets,
                    // as the concave outside corner's material does: this tool goes on
                    // past the vertex and is cut by the material side of the other fillet
                    let others: Vec<usize> = (0..info.len()).filter(|&j| info[j].0.idx() != e.idx() && st.e[info[j].0.i()].v.contains(&v)).collect();
                    if others.len() == 1 && degree(st, v) == 3 && info[others[0]].2.convex && !info[others[0]].2.revolved {
                        let oe = st.e[info[others[0]].0.i()];
                        let Curve::Line { d: od, .. } = st.g.curves[oe.c as usize] else { return fail(Code::Unsupported, v, 1.0) };
                        let c = abs(dot(d, od));
                        let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                        let el = reach * (1.0 + c) / sqrt(1.0 - c * c) + rad;
                        if !el.is_finite() {
                            return fail(Code::Unsupported, v, 1.0);
                        }
                        *m = el;
                        ext_ends.push((v, others[0], el));
                        continue;
                    }
                    // the faces standing at the end (not the edge's own, nor faces that
                    // merely continue them: on the same surface, the edge going on past
                    // the vertex unselected; the blend then ends there, square)
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|f| !own.contains(&f.idx()) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *f, &own)).collect();
                    let square = walls.is_empty() || walls.iter().any(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: pf } if len(cross(pf.z, d)) <= 1e-9));
                    if square {
                        *m = 0.0;
                        continue;
                    }
                    if carve && others.is_empty() {
                        *m = past_walls(st, &walls, v, d, &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 2.0))?;
                        *past = true;
                        continue;
                    }
                    // one oblique planar wall: the extended tool is trimmed by its plane
                    // (kept on the edge's side), so the blend ends on the wall
                    let planes: Vec<Frame> = walls.iter().filter_map(|f| match st.g.surfs[st.f[f.i()].s as usize] { Surf::Plane { f: pf } => Some(pf), _ => None }).collect();
                    // one curved wall (a boss's cylinder the edge runs into): the extended
                    // tool keeps the side of the wall's surface the edge is on, so the
                    // blend ends on that surface, as on a slanting plane
                    if walls.len() == 1 && planes.is_empty() {
                        let pv = st.v[v as usize].p;
                        let ws_ = st.f[walls[0].i()].s;
                        let (u, w, _) = eval::invert(&st.g, ws_, pv, None, [-1e9, 1e9, -1e9, 1e9]);
                        let sd = eval::surf(&st.g, ws_, u, w);
                        let Some(n) = unit(cross(sd.su, sd.sv), 1e-300) else { return fail(Code::Unsupported, v, 2.0) };
                        let c = abs(dot(n, d));
                        if c < 0.2 {
                            return fail(Code::Unsupported, v, 2.0);
                        }
                        let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                        *m = 2.0 * (reach * sqrt(1.0 - c * c) / c + rad);
                        conv_side.push((walls[0], k));
                        continue;
                    }
                    if walls.len() != 1 || planes.len() != 1 || abs(dot(planes[0].z, d)) < 0.2 {
                        return fail(Code::Unsupported, v, 2.0);
                    }
                    let pv = st.v[v as usize].p;
                    let n = if dot(planes[0].z, out) > 0.0 { scale(planes[0].z, -1.0) } else { planes[0].z };
                    trims.push((pv, n));
                }
            }
            // a concave end where no other treated edge meets it: the fill ends on the face
            // standing there. Square to the edge (a plane normal to it): the tool as it is;
            // one face otherwise: the tool goes on through it (as far as its section reaches
            // across the face's slant, and as much again) and keeps the side of the face's
            // surface the edge is on; anything else is not supported
            let mut side_trims: Vec<(S, usize)> = conv_side;
            if !sec.convex {
                let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                for (k, m) in [(0usize, &mut m0), (1usize, &mut m1)] {
                    let v = ed.v[k];
                    let cnt = vcount.iter().find(|x| x.0 == v).map_or(0, |x| x.1);
                    if (if k == 0 { sm0 } else { sm1 }) || cnt > 1 {
                        continue;
                    }
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|f| !own.contains(&f.idx()) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *f, &own)).collect();
                    // (faces on one surface count once: a fuse leaves coplanar faces apart)
                    let mut ws: Vec<S> = Vec::new();
                    for f in &walls {
                        if !ws.iter().any(|w| continues(st, *f, &[w.idx()])) {
                            ws.push(*f);
                        }
                    }
                    let square = |st: &Store, f: S| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: pf } if len(cross(pf.z, d)) <= 1e-9);
                    if ws.iter().all(|f| square(st, *f)) {
                        continue;
                    }
                    if carve && !tangent_end(st, &uses, *e, if k == 0 { ed.t[0] } else { ed.t[1] }, &ws)? {
                        *m = past_walls(st, &ws, v, d, &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 4.0))?;
                        *past = true;
                        continue;
                    }
                    if ws.len() != 1 {
                        return fail(Code::Unsupported, v, 4.0);
                    }
                    // the face's normal at the vertex: how far the section reaches across it
                    let pv = st.v[v as usize].p;
                    let ws_ = st.f[ws[0].i()].s;
                    let (u, w, _) = eval::invert(&st.g, ws_, pv, None, [-1e9, 1e9, -1e9, 1e9]);
                    let sd = eval::surf(&st.g, ws_, u, w);
                    let Some(n) = unit(cross(sd.su, sd.sv), 1e-300) else { return fail(Code::Unsupported, v, 4.0) };
                    let c = abs(dot(n, d));
                    *m = if tangent_end(st, &uses, *e, if k == 0 { ed.t[0] } else { ed.t[1] }, &ws)? {
                        0.0
                    } else {
                        let ext_ = 2.0 * (reach * sqrt(1.0 - c * c) / c + rad);
                        if !ext_.is_finite() {
                            return fail(Code::Unsupported, v, 4.0);
                        }
                        ext_
                    };
                    side_trims.push((ws[0], k));
                }
            }
            // concave ends where two treated concave straight edges meet (a vertex of three
            // edges): at an inside corner (material on past the end) the two fills overlap,
            // their union is the corner; at an outside corner (a boss's) each fill goes on
            // past the end and the corner is the common part of the two extensions (mitre)
            if !sec.convex {
                for (k0, (v, sm)) in [(ed.v[0], sm0), (ed.v[1], sm1)].into_iter().enumerate() {
                    let cnt = vcount.iter().find(|x| x.0 == v).map_or(0, |x| x.1);
                    if sm || cnt <= 1 {
                        continue;
                    }
                    let others: Vec<usize> = (0..info.len()).filter(|&j| j != k && st.e[info[j].0.i()].v.contains(&v)).collect();
                    if cnt == 3 && degree(st, v) == 3 && matches!(b, Blend::Fillet(_)) {
                        // three concave edges (a pocket's inside corner): the corner cell less
                        // the ball touching all three faces; the fills end at the vertex
                        let at: Vec<&(S, [EUse; 2], Sec)> = info.iter().filter(|x| st.e[x.0.i()].v.contains(&v)).collect();
                        if at.len() != 3 || at.iter().any(|x| x.2.convex || x.2.revolved) {
                            return fail(Code::Unsupported, v, 1.0);
                        }
                        if !corner_done.contains(&v) {
                            let t = concave_corner(st, v, &at, rad)?;
                            fuse_tools.push(t);
                            corner_done.push(v);
                        }
                        // this edge's fill starts on the plane through the ball centre
                        // normal to the edge
                        let (_, c) = concave_planes(st, v, &at, rad)?;
                        let tc = dot(sub(c, sec.origin), d);
                        if k0 == 0 { m0 = -tc } else { m1 = tc - len_ }
                        continue;
                    }
                    if cnt != 2 || degree(st, v) != 3 || others.len() != 1 || info[others[0]].2.convex || info[others[0]].2.revolved {
                        return fail(Code::Unsupported, v, 1.0);
                    }
                    let out = if k0 == 0 { scale(d, -1.0) } else { d };
                    let w = [sec.nout[0][0] + sec.nout[1][0], sec.nout[0][1] + sec.nout[1][1]];
                    let wl = sqrt(w[0] * w[0] + w[1] * w[1]).max(1e-300);
                    let bis = add(scale(sec.a, w[0] / wl), scale(sec.b, w[1] / wl));
                    let q = madd(madd(st.v[v as usize].p, out, 0.5 * rad), bis, 0.3 * rad);
                    match crate::boolean::classify(st, solid, q, st.tol.lin)? {
                        1 => {}
                        0 => {
                            // past the corner, the part under both fillets reaches along this
                            // edge as far as reach (1 + |cos phi|) / sin phi (phi: the angle
                            // between the edges)
                            let oe = st.e[info[others[0]].0.i()];
                            let Curve::Line { d: od, .. } = st.g.curves[oe.c as usize] else { return fail(Code::Unsupported, v, 1.0) };
                            let c = abs(dot(d, od));
                            let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                            let el = reach * (1.0 + c) / sqrt(1.0 - c * c) + rad;
                            if !el.is_finite() {
                                return fail(Code::Unsupported, v, 1.0);
                            }
                            if k0 == 0 { m0 = el } else { m1 = el }
                            ext_ends.push((v, others[0], el));
                        }
                        _ => return fail(Code::Unsupported, v, 1.0),
                    }
                }
            }
            let start = madd(sec.origin, d, -m0);
            let (a3, b3) = (sec.a, sec.b);
            let face = profile_face(st, &prof, &lines, &|p: V2| add(add(start, scale(a3, p[0])), scale(b3, p[1])))?;
            let mut t = build::extrude(st, face, scale(d, len_ + m0 + m1))?;
            for (v, o, el) in ext_ends {
                // past an outside corner of concave fills the material lies under both
                // (extended) fillets: this tool, extended by el, less what lies in front of
                // the other edge's faces and over its fillet, near the corner (which also
                // trims this fill where a drafted wall leans away from it)
                let (oe, _, osec) = &info[o];
                let oprof = profile(osec, b, *oe)?;
                if !(matches!(osec.tr[0], T2::L(..)) && matches!(osec.tr[1], T2::L(..))) {
                    return fail(Code::Unsupported, v, 5.0);
                }
                let Curve::Line { d: od, .. } = st.g.curves[st.e[oe.i()].c as usize] else { return fail(Code::Unsupported, v, 5.0) };
                let (e2, q1, q2) = (osec.e, oprof[1].0, oprof[2].0);
                let span = |p: V2| sqrt((p[0] - e2[0]) * (p[0] - e2[0]) + (p[1] - e2[1]) * (p[1] - e2[1]));
                let oreach = oprof.iter().fold(0.0f64, |a, (p, _)| a.max(span(*p)));
                let (l1, l2) = (span(q1), span(q2));
                let a1 = [(q1[0] - e2[0]) / l1, (q1[1] - e2[1]) / l1];
                let a2 = [(q2[0] - e2[0]) / l2, (q2[1] - e2[1]) / l2];
                let hb = 2.0 * el + oreach + rad;
                let at = |u: f64, w: f64| [e2[0] + u * a1[0] + w * a2[0], e2[1] + u * a1[1] + w * a2[1]];
                let front = alloc::vec![(q1, oprof[1].1), (q2, None), (at(0.0, hb), None), (at(hb, hb), None), (at(hb, 0.0), None)];
                let el2 = el + oreach + rad;
                let pv = st.v[v as usize].p;
                let s0 = madd(osec.origin, od, dot(sub(pv, osec.origin), od) - el2);
                let (oa, ob) = (osec.a, osec.b);
                let ff = profile_face(st, &front, &[!matches!(b, Blend::Fillet(_))], &|p: V2| add(add(s0, scale(oa, p[0])), scale(ob, p[1])))?;
                let vf = build::extrude(st, ff, scale(od, 2.0 * el2))?;
                t = crate::boolean::boolean(st, crate::boolean::Op::Cut, &[t, vf], 0.0)?;
            }
            // half-space boxes (a side of 4 tool lengths, centred on the end vertex)
            for (pv, n) in trims {
                let l = 4.0 * (len_ + m0 + m1 + 4.0 * rad);
                let Some(fr) = Frame::new(pv, n, None) else { return fail(Code::Unsupported, ed.v[0], 2.0) };
                let y = cross(fr.z, fr.x);
                let o = add(add(pv, scale(fr.x, -0.5 * l)), scale(y, -0.5 * l));
                let hb = build::make_box(st, Frame { o, x: fr.x, z: fr.z }, l, l, l)?;
                t = crate::boolean::boolean(st, crate::boolean::Op::Common, &[t, hb], 0.0)?;
            }
            for (wf, k) in side_trims {
                // (an end tangent to the wall reaches past it all along)
                let x = if k == 0 { m0 } else { m1 };
                let z = if x == 0.0 { len_ } else { min(0.5 * len_, 2.0 * rad + x) };
                let (from, l) = if k == 0 { (0.0, m0 + z) } else { (m0 + len_ - z, z + m1) };
                let f = profile_face(st, &prof, &lines, &|p: V2| madd(add(add(start, scale(a3, p[0])), scale(b3, p[1])), d, from))?;
                let end = build::extrude(st, f, scale(d, l))?;
                let (te, ti) = if k == 0 { (ed.t[0], ed.t[0] + 0.5 * z) } else { (ed.t[1], ed.t[1] - 0.5 * z) };
                let (keep, at) = (eval::curve_pt(&st.g, ed.c, ti), eval::curve_pt(&st.g, ed.c, te));
                t = trim_end(st, t, end, wf, keep, at, len_ + m0 + m1 + 4.0 * rad)?;
            }
            t
        } else {
            let Curve::Conic { f, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
            let closed = ed.v[0] == ed.v[1] && ed.t[1] - ed.t[0] >= TAU - 1e-9;
            let (a3, b3, o3) = (sec.a, sec.b, sec.origin);
            let rho = sec.e[0].max(1e-9);
            // concave free ends: square when the face there is a plane through the axis;
            // else the fill goes on past the end and keeps the side of that face's surface
            // the edge is on (as for straight fills)
            let mut side_trims: Vec<(S, usize)> = Vec::new();
            let mut cm = [0.0f64; 2];
            if !sec.convex && !closed {
                let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                for k in 0..2 {
                    let v = ed.v[k];
                    let cnt = vcount.iter().find(|x| x.0 == v).map_or(0, |x| x.1);
                    if (if k == 0 { sm0 } else { sm1 }) || cnt > 1 {
                        continue;
                    }
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|g| !own.contains(&g.idx()) && st.explore(*g, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *g, &own)).collect();
                    let mut ws: Vec<S> = Vec::new();
                    for g in &walls {
                        if !ws.iter().any(|w| continues(st, *g, &[w.idx()])) {
                            ws.push(*g);
                        }
                    }
                    let radial = |st: &Store, g: S| matches!(st.g.surfs[st.f[g.i()].s as usize], Surf::Plane { f: pf } if abs(dot(pf.z, f.z)) <= 1e-9 && abs(dot(pf.z, sub(f.o, pf.o))) <= st.tol.lin);
                    if ws.iter().all(|g| radial(st, *g)) {
                        continue;
                    }
                    let tk = if k == 0 { ed.t[0] } else { ed.t[1] };
                    if carve && !tangent_end(st, &uses, *e, tk, &ws)? {
                        let m = past_walls(st, &ws, v, leaving(st, *e, tk), &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 4.0))?;
                        cm[k] = min(m / rho, 0.25 * (TAU - (ed.t[1] - ed.t[0])));
                        *past = true;
                        continue;
                    }
                    if ws.len() != 1 {
                        return fail(Code::Unsupported, v, 4.0);
                    }
                    let pv = st.v[v as usize].p;
                    let wsur = st.f[ws[0].i()].s;
                    let (u, w, _) = eval::invert(&st.g, wsur, pv, None, [-1e9, 1e9, -1e9, 1e9]);
                    let sd = eval::surf(&st.g, wsur, u, w);
                    let (Some(n), Some(dk)) = (unit(cross(sd.su, sd.sv), 1e-300), unit(eval::curve(&st.g, ed.c, tk).d1, 1e-300)) else { return fail(Code::Unsupported, v, 4.0) };
                    let c = abs(dot(n, dk));
                    cm[k] = if tangent_end(st, &uses, *e, tk, &ws)? {
                        0.0
                    } else {
                        let ext_ = 2.0 * (reach * sqrt(1.0 - c * c) / c + rad);
                        if !ext_.is_finite() {
                            return fail(Code::Unsupported, v, 4.0);
                        }
                        min(ext_ / rho, 0.25 * (TAU - (ed.t[1] - ed.t[0])))
                    };
                    side_trims.push((ws[0], k));
                }
            }
            let (m_ang, span) = if closed { (0.0, TAU) } else {
                let most = 0.25 * (TAU - (ed.t[1] - ed.t[0]));
                let m = if sec.convex { min(2.0 * rad * if flush { 1.0 } else { more } / rho, most) } else { 0.0 };
                // convex ends where the solid goes on: square to a wall there (or with none,
                // the edge's own faces going on), else through the wall
                let mut m = [m; 2];
                for k in 0..2 {
                    let v = ed.v[k];
                    if !sec.convex || (if k == 0 { sm0 } else { sm1 }) || vcount.iter().any(|x| x.0 == v && x.1 > 1) {
                        continue;
                    }
                    let tk = if k == 0 { ed.t[0] } else { ed.t[1] };
                    let w = [-(sec.nout[0][0] + sec.nout[1][0]), -(sec.nout[0][1] + sec.nout[1][1])];
                    let wl = sqrt(w[0] * w[0] + w[1] * w[1]).max(1e-300);
                    let q = add(o3, add(scale(a3, sec.e[0] + 0.1 * rad * w[0] / wl), scale(b3, sec.e[1] + 0.1 * rad * w[1] / wl)));
                    if flush && square_end(st, solid, v, leaving(st, *e, tk)) {
                        m[k] = 0.0;
                        continue;
                    }
                    let turn = tk - ed.t[0] + if k == 0 { -m[k] } else { m[k] } * 0.5;
                    if crate::boolean::classify(st, solid, crate::xform::Tr::rotate(o3, f.z, turn).pt(q), st.tol.lin)? != 1 {
                        continue;
                    }
                    let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|g| !own.contains(&g.idx()) && st.explore(*g, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *g, &own)).collect();
                    let along = leaving(st, *e, tk);
                    if walls.is_empty() || walls.iter().any(|g| matches!(st.g.surfs[st.f[g.i()].s as usize], Surf::Plane { f: pf } if len(cross(pf.z, along)) <= 1e-9)) {
                        m[k] = 0.0;
                    } else if carve {
                        m[k] = min(past_walls(st, &walls, v, along, &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 2.0))? / rho, most);
                        *past = true;
                    } else if walls.len() == 1 {
                        m[k] = min(past_walls(st, &walls, v, along, &prof, sec, rad).ok_or(Error::new(Code::Unsupported, v, 2.0))? / rho, most);
                        side_trims.push((walls[0], k));
                    } else {
                        return fail(Code::Unsupported, v, 2.0);
                    }
                }
                let (ms, me) = (if sm0 { 0.0 } else { m[0].max(cm[0]) }, if sm1 { 0.0 } else { m[1].max(cm[1]) });
                (ms, ed.t[1] - ed.t[0] + ms + me)
            };
            // a corner tighter than the blend: its section ends at the axis (past it the blends
            // of the edges beside it go on, and meet)
            let (prof, lines) = if closed { (prof.clone(), [lines[0], lines[1], lines[2], true]) } else { at_axis(&prof, lines) };
            let lines = &lines[..prof.len()];
            let tr = crate::xform::Tr::rotate(o3, f.z, -m_ang);
            let face = profile_face(st, &prof, &lines, &|p: V2| tr.pt(add(add(o3, scale(a3, p[0])), scale(b3, p[1]))))?;
            let mut t = build::revolve(st, face, o3, f.z, span)?;
            for (wf, k) in side_trims {
                let l = ed.t[1] - ed.t[0];
                let past = if k == 0 { m_ang } else { span - l - m_ang };
                let z = if past == 0.0 { l } else { min(0.5 * l, past + 2.0 * rad / rho) };
                let from = if k == 0 { -m_ang } else { l - z };
                let tr = crate::xform::Tr::rotate(o3, f.z, from);
                let pf = profile_face(st, &prof, &lines, &|p: V2| tr.pt(add(add(o3, scale(a3, p[0])), scale(b3, p[1]))))?;
                let end = build::revolve(st, pf, o3, f.z, z + past)?;
                let (te, ti) = if k == 0 { (ed.t[0], ed.t[0] + 0.5 * z) } else { (ed.t[1], ed.t[1] - 0.5 * z) };
                let (keep, at) = (eval::curve_pt(&st.g, ed.c, ti), eval::curve_pt(&st.g, ed.c, te));
                t = trim_end(st, t, end, wf, keep, at, 2.0 * (rho + rad) + reach_all(&prof, sec))?;
            }
            t
        }) };
        // the middle of the section along the edge
        let core: Vec<V3> = if sec.free { Vec::new() } else {
            let (p, q) = (prof[1].0, prof[2].0);
            let m = prof[1].1.unwrap_or([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]);
            (1..8).map(|k| {
                let t = (ed.t[1] - ed.t[0]) * 0.125 * k as f64;
                let q = add(sec.origin, add(scale(sec.a, m[0]), scale(sec.b, m[1])));
                match st.g.curves[ed.c as usize] {
                    Curve::Line { d, .. } => madd(q, d, t),
                    Curve::Conic { f, .. } => crate::xform::Tr::rotate(sec.origin, f.z, t).pt(q),
                    _ => q,
                }
            }).collect()
        };
        let mut past = false;
        let mut tool = make(st, true, 1.0, &mut past);
        if past {
            tool = match tool { Ok(t) => reached(st, solid, *e, uses, sec.convex, false, &core, t), x => x };
            if tool.is_err() {
                tool = match make(st, false, 1.0, &mut false) { Ok(t) => reached(st, solid, *e, uses, sec.convex, false, &core, t), x => x };
            }
        }
        // the blend meets as a rule only the faces at the edge's two ends (its own two, and
        // the faces its tool passes through there); anything else has to be looked at
        if let (false, false, Ok(tool)) = (crosses, past, tool) {
            let tol = st.tol.lin;
            let mut infos: Vec<crate::boolean::FInfo> = Vec::new();
            for f in mass::face_uses(st, solid) {
                if st.explore(f, Kind::Vertex).iter().any(|x| ed.v.contains(&x.idx())) {
                    infos.push(crate::boolean::finfo(st, f, 0, tol)?);
                }
            }
            if let Ok(sect) = crate::boolean::boolean(st, crate::boolean::Op::Section, &[solid, tool], 0.0) {
                crosses = st.explore(sect, Kind::Edge).iter().any(|x| {
                    let xd = st.e[x.i()];
                    xd.c != NONE && {
                        let m = eval::curve_pt(&st.g, xd.c, 0.5 * (xd.t[0] + xd.t[1]));
                        !infos.iter().any(|fi| {
                            let (u, w, d) = eval::invert(&st.g, fi.s, m, None, [-1e9, 1e9, -1e9, 1e9]);
                            d <= tol + xd.tol && crate::boolean::in_face(st, fi, [u, w], m, tol + xd.tol) != 0
                        })
                    }
                });
            }
        }
        if crosses && !past {
            tool = match tool { Ok(t) => reached(st, solid, *e, uses, sec.convex, false, &core, t), x => x };
        }
        // something else may stand in the way past an end the solid seemed to stop at: gone
        // through (a wall flush with one of the faces), or, where a plane square to the edge
        // ends it, not gone into
        let tool = match tool {
            Err(x) if sec.convex && !sec.free => {
                let mut found = None;
                for more in [2.0, 4.0, 0.0] {
                    if more > 0.0 || ed.v.iter().enumerate().any(|(k, v)| square_end(st, solid, *v, leaving(st, *e, ed.t[k]))) {
                        found = make(st, true, more, &mut past).and_then(|t| reached(st, solid, *e, uses, true, more == 0.0, &core, t)).ok();
                    }
                    if found.is_some() {
                        break;
                    }
                }
                found.ok_or(x)?
            }
            x => x?,
        };
        if sec.convex {
            cut_tools.push(tool);
            gen.push((ed.tag, cut_tools.len() - 1));
        } else {
            fuse_tools.push(tool);
            gen.push((ed.tag | 0x8000_0000, fuse_tools.len() - 1));
        }
        // corner blends: three convex planar faces, all three edges treated
        for v in ed.v {
            if corner_done.contains(&v) || vcount.iter().find(|x| x.0 == v).map_or(0, |x| x.1) != 3 || degree(st, v) != 3 {
                continue;
            }
            corner_done.push(v);
            let es3: Vec<usize> = (0..info.len()).filter(|&j| st.e[info[j].0.i()].v.contains(&v)).collect();
            if es3.iter().any(|&j| !info[j].2.convex || info[j].2.revolved) {
                return fail(Code::Unsupported, v, 2.0);
            }
            let ct = corner(st, solid, v, &es3.iter().map(|&j| &info[j]).collect::<Vec<_>>(), b)?;
            cut_tools.push(ct);
        }
        let _ = (k, uses);
    }
    // beside a corner tighter than the blend the two neighbours' tools overlap past the
    // corner's axis: each ends at the plane half way round, where the other begins
    for (e, uses, sec) in &info {
        let ed = st.e[e.i()];
        let prof = profile(sec, b, *e)?;
        let Curve::Conic { f, .. } = st.g.curves[ed.c as usize] else { continue };
        if sec.free || !sec.revolved || ed.v[0] == ed.v[1] || at_axis(&prof, [matches!(sec.tr[0], T2::L(..)), !matches!(b, Blend::Fillet(_)), matches!(sec.tr[1], T2::L(..))]).0.len() == prof.len() {
            continue;
        }
        let _ = uses;
        let n = unit(eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).d1, 1e-300).unwrap_or(f.x);
        for (o, _, _) in &info {
            let od = st.e[o.i()];
            let Some(k) = (0..2).find(|&k| o.idx() != e.idx() && od.v.contains(&ed.v[k])) else { continue };
            let Some(&(t, i)) = gen.iter().find(|g| g.0 & 0x7fff_ffff == od.tag) else { continue };
            let l = 4.0 * size;
            let Some(fr) = Frame::new(sec.origin, if k == 0 { scale(n, -1.0) } else { n }, None) else { continue };
            let at = add(sec.origin, scale(add(fr.x, fr.y()), -0.5 * l));
            let hb = build::make_box(st, Frame { o: at, ..fr }, l, l, l)?;
            let tools = if t & 0x8000_0000 != 0 { &mut fuse_tools } else { &mut cut_tools };
            tools[i] = boolean(st, Op::Common, &[tools[i], hb], 0.0)?;
        }
    }
    // outside corners of concave fills: the common part of the two extensions
    // the tools of a tangent chain as one solid each: consecutive tools meet on a shared
    // end cap and their curved faces are tangent along its edge; as separate Boolean
    // arguments they would be intersected there, a singular (tangential) problem.
    // History per edge goes by the surfaces of its own tool's faces.
    let gen_s: Vec<(u32, Vec<u32>)> = gen
        .iter()
        .map(|(t, i)| {
            let tool = if t & 0x8000_0000 != 0 { fuse_tools[*i] } else { cut_tools[*i] };
            (*t, mass::face_uses(st, tool).iter().map(|f| st.f[f.i()].s).collect())
        })
        .collect();
    let cut_tools = merge_chains(st, cut_tools)?;
    let fuse_tools = merge_chains(st, fuse_tools)?;
    // apply: one cut with every convex tool, one fuse with every concave tool
    let mut cur = solid;
    let mut ops: Vec<(u32, Vec<S>, bool)> = Vec::new();
    if !cut_tools.is_empty() {
        let mut args = alloc::vec![cur];
        args.extend_from_slice(&cut_tools);
        cur = boolean(st, Op::Cut, &args, 0.0)?;
        ops.push((st.ops.len() as u32 - 1, cut_tools.clone(), false));
    }
    // faces merged after the last Boolean: (tag before, tag of the merged face)
    let mut merged: Vec<(u32, u32)> = Vec::new();
    // a convex tool ending flush on a face the edge stands out of leaves its end cap in
    // that face's plane: one face, as the solid had (only without a later fuse, whose
    // history starts from the faces before any merge)
    if !cut_tools.is_empty() && fuse_tools.is_empty() {
        let ts: Vec<u32> = cut_tools.iter().flat_map(|t| mass::face_uses(st, *t)).map(|f| st.f[f.i()].s).collect();
        let (u, um) = crate::heal::unify_sel(st, cur, Some(&ts))?;
        merged = um.iter().map(|(i, nf)| (st.f[*i as usize].tag, st.f[nf.i()].tag)).collect();
        cur = u;
    }
    if !fuse_tools.is_empty() {
        let mut args = alloc::vec![cur];
        args.extend_from_slice(&fuse_tools);
        cur = boolean(st, Op::Fuse, &args, 0.0)?;
        ops.push((st.ops.len() as u32 - 1, fuse_tools.clone(), true));
        // a concave blend's tool fills a corner: its end faces lie in the solid's own
        // faces there and become part of them (one face, as the solid had)
        let ts: Vec<u32> = fuse_tools.iter().flat_map(|t| mass::face_uses(st, *t)).map(|f| st.f[f.i()].s).collect();
        let (u, um) = crate::heal::unify_sel(st, cur, Some(&ts))?;
        merged = um.iter().map(|(i, nf)| (st.f[*i as usize].tag, st.f[nf.i()].tag)).collect();
        cur = u;
    }
    let chk = st.check(cur);
    if !chk.ok() || st.counts(cur)[Kind::Solid as usize] == 0 {
        #[cfg(feature = "debug")]
        unsafe {
            LAST = cur.0;
        }
        return fail(Code::Topology, cur.0, 0.0);
    }
    // history of the whole operation
    let kind = match b {
        Blend::Fillet(_) => 30,
        _ => 31,
    };
    let mut params = Vec::new();
    let (x, y) = match b {
        Blend::Fillet(r) => (r, 0.0),
        Blend::Chamfer(a, c) => (a, c),
        Blend::ChamferAngle(a, c) => (a, c),
    };
    params.extend_from_slice(&x.to_le_bytes());
    params.extend_from_slice(&y.to_le_bytes());
    let mut inputs = alloc::vec![solid];
    inputs.extend_from_slice(edges);
    let result_faces: Vec<S> = st.explore(cur, Kind::Face);
    let rtags: Vec<u32> = result_faces.iter().map(|f| st.f[f.i()].tag).collect();
    // images of a face tag through the Boolean ops (Modified records, or unchanged)
    let images = |st: &Store, tag: u32| -> Vec<u32> {
        let mut cur_t = alloc::vec![tag];
        for (op, _, _) in &ops {
            let mut next = Vec::new();
            for t in &cur_t {
                let m = st.modified(*op, *t);
                if m.is_empty() {
                    if !st.deleted(*op, *t) {
                        next.push(*t);
                    }
                } else {
                    next.extend(m);
                }
            }
            cur_t = next;
        }
        let mut out: Vec<u32> = Vec::new();
        for t in cur_t {
            let t = merged.iter().find(|m| m.0 == t).map_or(t, |m| m.1);
            if rtags.contains(&t) && !out.contains(&t) {
                out.push(t);
            }
        }
        out
    };
    let mut recs: Vec<(H, u32, u32)> = Vec::new();
    for f in mass::face_uses(st, solid) {
        let t = st.f[f.i()].tag;
        let im = images(st, t);
        if im.is_empty() {
            recs.push((H::Deleted, t, 0));
        } else if im != [t] {
            for x in im {
                recs.push((H::Modified, t, x));
            }
        }
    }
    for (etag, surfs) in &gen_s {
        let concave = etag & 0x8000_0000 != 0;
        // the faces (of the tool, merged or not) on this edge's own tool's surfaces
        for &tool in if concave { &fuse_tools } else { &cut_tools } {
            for f in mass::face_uses(st, tool) {
                if !surfs.contains(&st.f[f.i()].s) {
                    continue;
                }
                let t = st.f[f.i()].tag;
                for x in images(st, t) {
                    recs.push((H::Generated, etag & 0x7fff_ffff, x));
                }
            }
        }
    }
    let present: Vec<u32> = st.explore(cur, Kind::Edge).iter().map(|e| st.e[e.i()].tag).collect();
    for e in edges {
        let t = st.e[e.i()].tag;
        if !present.contains(&t) {
            recs.push((H::Deleted, t, 0));
        }
    }
    let op = st.op_begin(kind, &params, &inputs);
    for (k, a, c) in recs {
        st.op_rec(op, k, a, c)?;
    }
    st.op_end(op, cur);
    Ok(cur)
}

/// The part of an edge's tool that belongs to it, where the tool meets more than the faces
/// at the edge's ends. A hole or a pocket in the blend's way notches it, a face narrower
/// than the blend is used up. What the tool finds across a gap (another wall, past the one
/// the edge is on) is left alone: only the piece at the edge counts. Where something stands
/// on one of the two faces inside the blend (a boss over the contact line; for a concave
/// edge a hole in the floor), the blend ends at its walls, carried on down (up) into the
/// blend: that needs a plane with walls square to it, anything else is not supported.
fn reached(st: &mut Store, solid: S, e: S, uses: &[EUse; 2], convex: bool, flush: bool, core: &[V3], tool: S) -> R<S> {
    let tol = st.tol.lin;
    let ed = st.e[e.i()];
    let mid = eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
    let no = || fail(Code::Unsupported, e.0, 7.0);
    let off = |st: &Store, u: &EUse, q: V3| eval::invert(&st.g, st.f[u.f.i()].s, q, None, [-1e9, 1e9, -1e9, 1e9]).2;
    // (`core`: middles of the blend along the edge) somewhere away from its ends the blend
    // itself must be there, not only its two borders on either side of a wall thinner than it
    if !core.is_empty() {
        let c = classify_all(st, solid, core, tol)?;
        if !c.contains(&(if convex { 1 } else { 0 })) {
            return no();
        }
    }
    // the planes the tool ends in past the edge's ends (`flush`: or in a face that ends the
    // solid there): each has a corner on both faces
    let ends = ed.t.map(|t| eval::curve_pt(&st.g, ed.c, t));
    let mut caps: Vec<Frame> = Vec::new();
    for f in mass::face_uses(st, tool) {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[f.i()].s as usize] else { continue };
        let vs = st.explore(f, Kind::Vertex);
        let corner = |w: &S| { let p = st.v[w.i()].p; (0..2).all(|k| dist(ends[k], p) > 100.0 * tol || flush && square_end(st, solid, ed.v[k], leaving(st, e, ed.t[k]))) && uses.iter().all(|u| off(st, u, p) <= 10.0 * tol) };
        if vs.iter().any(corner) && !uses.iter().any(|u| vs.iter().all(|w| off(st, u, st.v[w.i()].p) <= 10.0 * tol)) {
            caps.push(pf);
        }
    }
    let mut tool = tool;
    for round in 0..2 {
        let what = if convex { boolean(st, Op::Common, &[solid, tool], 0.0)? } else { boolean(st, Op::Cut, &[tool, solid], 0.0)? };
        let all = st.explore(what, Kind::Solid);
        // the solid the middle of the edge is on
        let at_edge = |st: &Store, of: &[S]| of.iter().copied().find(|p| matches!(classify(st, *p, mid, 10.0 * tol), Ok(2)));
        let Some(own) = at_edge(st, &all) else { return no() };
        let bb = mass::bbox(st, own)?;
        let size = dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]);
        let mut args = alloc::vec![tool];
        let (mut bare, mut blunt) = (false, false);
        for f in mass::face_uses(st, own) {
            let fi = finfo(st, f, 0, tol)?;
            let Some(&(_, uv)) = interior_uvs(&fi, false).first() else { continue };
            let q = eval::surf(&st.g, fi.s, uv[0], uv[1]).p;
            let Some(u) = uses.iter().find(|u| off(st, u, q) <= tol) else {
                // the tool's end inside the material (the air, for a fill): it stopped short
                blunt |= caps.iter().any(|c| abs(dot(sub(q, c.o), c.z)) <= tol) && classify(st, solid, q, tol)? != 2;
                continue;
            };
            if classify(st, solid, q, tol)? == 2 {
                continue;
            }
            // (what shows on a curved face may go with a plane's)
            let Surf::Plane { f: pf } = st.g.surfs[st.f[u.f.i()].s as usize] else { bare = true; continue };
            // from the face into the blend
            let into = if u.f.rev() == convex { pf.z } else { scale(pf.z, -1.0) };
            for x in st.explore(f, Kind::Edge) {
                let xd = st.e[x.i()];
                if xd.c != NONE {
                    let m = eval::curve_pt(&st.g, xd.c, 0.5 * (xd.t[0] + xd.t[1]));
                    if classify(st, solid, m, tol)? == 2 && classify(st, solid, madd(m, into, -1e-3 * size), tol)? != 2 {
                        return no();
                    }
                }
            }
            args.push(build::extrude(st, f, scale(into, size))?);
        }
        if args.len() == 1 {
            // all of the edge is to be blended
            for k in 0..9 {
                let p = eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * (0.02 + 0.12 * k as f64));
                if bare || blunt || classify(st, own, p, 10.0 * tol)? != 2 {
                    return no();
                }
            }
            return Ok(if all.len() == 1 { tool } else { own });
        }
        if round == 0 {
            // (carved, it can be in several pieces)
            let t = boolean(st, Op::Cut, &args, 0.0)?;
            let ts = st.explore(t, Kind::Solid);
            let Some(t) = at_edge(st, &ts) else { return no() };
            tool = t;
        }
    }
    no()
}

/// Tools sharing an end cap (the same planar face, opposite sides: consecutive tools of a
/// tangent chain) joined into one solid: both caps dropped, the other faces sewn.
fn merge_chains(st: &mut Store, mut tools: Vec<S>) -> R<Vec<S>> {
    let tol = st.tol.lin;
    // a planar face's plane (outward), centroid and area
    let key = |st: &Store, f: S| -> Option<(V3, V3, f64)> {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[f.i()].s as usize] else { return None };
        let m = mass::props(st, f).ok()?;
        let n = if f.rev() { scale(pf.z, -1.0) } else { pf.z };
        Some((n, m.area_center, m.area))
    };
    // (each face's key worked out once: the search starts over after every merge)
    let mut keys: Vec<(u32, Option<(V3, V3, f64)>)> = Vec::new();
    let mut key_of = |st: &Store, f: S| -> Option<(V3, V3, f64)> {
        if let Some(k) = keys.iter().find(|k| k.0 == f.0) {
            return k.1;
        }
        let k = key(st, f);
        keys.push((f.0, k));
        k
    };
    'outer: loop {
        for i in 0..tools.len() {
            for j in i + 1..tools.len() {
                let (fi, fj) = (mass::face_uses(st, tools[i]), mass::face_uses(st, tools[j]));
                // every cap the two share (a chain closing into a ring shares two)
                let mut caps: Vec<u32> = Vec::new();
                for &a in &fi {
                    let Some((na, ca, aa)) = key_of(st, a) else { continue };
                    for &b in &fj {
                        let Some((nb, cb, ab)) = key_of(st, b) else { continue };
                        if dot(na, nb) < -1.0 + 1e-10 && dist(ca, cb) <= 10.0 * tol && abs(aa - ab) <= 1e-6 * aa.max(1.0) {
                            caps.push(a.idx());
                            caps.push(b.idx());
                        }
                    }
                }
                if caps.is_empty() {
                    continue;
                }
                let rest: Vec<S> = fi.iter().chain(fj.iter()).copied().filter(|f| !caps.contains(&f.idx())).collect();
                let m = crate::heal::sew(st, &rest, 10.0 * tol)?;
                if m.kind() != Kind::Solid || !st.check(m).ok() {
                    return fail(Code::Topology, m.0, 30.0);
                }
                tools[i] = m;
                tools.remove(j);
                continue 'outer;
            }
        }
        break;
    }
    Ok(tools)
}

/// Corner tool at vertex v where three treated convex edges between planar faces meet.
/// A pocket's inside corner of three concave fillets of radius r: the cell between the
/// three face planes and the planes r away from them (into the void), less the ball of
/// radius r touching the three faces. With the fills (each ending at the vertex) it is the
/// rolling ball's corner: inside the cell the fills lie in it.
/// The farthest a blend section's points lie from its edge point.
fn reach_all(prof: &[(V2, Option<V2>)], sec: &Sec) -> f64 {
    prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))))
}

/// A tool less what of its `end` piece lies past the wall there (the wall's surface goes on
/// and can meet the tool again elsewhere: only the end is trimmed).
fn trim_end(st: &mut Store, t: S, end: S, wall: S, keep: V3, at: V3, size: f64) -> R<S> {
    let Some((sd, inside)) = side_of(st, wall, keep, at, size)? else { return fail(Code::Unsupported, wall.0, 4.0) };
    let far = boolean(st, if inside { Op::Cut } else { Op::Common }, &[end, sd], 0.0)?;
    if st.counts(far)[Kind::Solid as usize] == 0 { Ok(t) } else { boolean(st, Op::Cut, &[t, far], 0.0) }
}

/// A revolved section (edge point, contacts; first coordinate the distance from the axis)
/// of which one contact lies past the axis, cut off there.
fn at_axis(prof: &[(V2, Option<V2>)], lines: [bool; 3]) -> (Vec<(V2, Option<V2>)>, [bool; 4]) {
    let (e, p, q) = (prof[0].0, prof[1].0, prof[2].0);
    let all = [lines[0], lines[1], lines[2], true];
    let far = if q[0] < 0.0 && p[0] > 0.0 { 2 } else if p[0] < 0.0 && q[0] > 0.0 { 1 } else { return (prof.to_vec(), all) };
    let (near, over) = if far == 2 { (p, q) } else { (q, p) };
    // (the side of the contact past the axis: straight, along a plane square to it)
    if !lines[if far == 2 { 2 } else { 0 }] || abs(over[1] - e[1]) > 1e-9 {
        return (prof.to_vec(), all);
    }
    let (x, mid) = match prof[1].1.filter(|_| !lines[1]) {
        Some(m) => {
            // the ball's circle through the contacts and the middle
            let c = circle(near, m, over);
            let r = n2(d2v(near, c));
            let h = sqrt(max(0.0, r * r - c[0] * c[0]));
            let y = if (c[1] + h - e[1]).abs() < (c[1] - h - e[1]).abs() { c[1] + h } else { c[1] - h };
            let x = [0.0, y];
            let d = u2(d2v([0.5 * near[0], 0.5 * (near[1] + y)], c));
            (x, Some(v2(c, d, r)))
        }
        None => {
            let t = near[0] / (near[0] - over[0]);
            ([0.0, near[1] + t * (over[1] - near[1])], None)
        }
    };
    let o = [0.0, e[1]];
    if far == 2 {
        (alloc::vec![(e, prof[0].1), (near, mid), (x, None), (o, None)], [lines[0], lines[1], true, true])
    } else {
        (alloc::vec![(e, None), (o, None), (x, mid), (near, prof[2].1)], [true, true, lines[1], lines[2]])
    }
}

/// Centre of the circle through three points.
fn circle(a: V2, b: V2, c: V2) -> V2 {
    let (p, q) = (d2v(b, a), d2v(c, a));
    let (l, m) = (0.5 * dt2(p, p), 0.5 * dt2(q, q));
    let det = p[0] * q[1] - p[1] * q[0];
    [a[0] + (l * q[1] - m * p[1]) / det, a[1] + (m * p[0] - l * q[0]) / det]
}

/// The side of a face's surface that holds `keep`, as a solid around `at` (reaching
/// `size` from it): a half-space box for a plane, the primitive the surface bounds for a
/// cylinder, cone, sphere or torus, with whether `keep` is inside it (else the tool keeps
/// the outside). None for other surfaces.
fn side_of(st: &mut Store, face: S, keep: V3, at: V3, size: f64) -> R<Option<(S, bool)>> {
    let srf = st.g.surfs[st.f[face.i()].s as usize];
    let along = |f: &Frame| dot(sub(at, f.o), f.z);
    let solid = match srf {
        Surf::Plane { f } => {
            let n = if dot(f.z, sub(keep, f.o)) >= 0.0 { f.z } else { scale(f.z, -1.0) };
            let pv = sub(at, scale(f.z, dot(sub(at, f.o), f.z)));
            let Some(fr) = Frame::new(pv, n, None) else { return Ok(None) };
            let l = 4.0 * size;
            let y = cross(fr.z, fr.x);
            let o = add(add(pv, scale(fr.x, -0.5 * l)), scale(y, -0.5 * l));
            return Ok(Some((build::make_box(st, Frame { o, x: fr.x, z: fr.z }, l, l, l)?, true)));
        }
        Surf::Cyl { f, r } => {
            let h0 = along(&f) - 2.0 * size;
            build::cylinder(st, Frame { o: madd(f.o, f.z, h0), x: f.x, z: f.z }, r, 4.0 * size)?
        }
        Surf::Sphere { f, r } => build::sphere(st, f, r)?,
        Surf::Torus { f, big, r } => build::torus(st, f, big, r)?,
        Surf::Cone { f, r, a } => {
            // axial height h has radius r + h tan(a); as far as the apex
            let (sa, ca) = sincos(a);
            let (mut h0, mut h1) = (along(&f) - 2.0 * size, along(&f) + 2.0 * size);
            let apex = -r * ca / sa;
            if sa > 0.0 { h0 = max(h0, apex) } else { h1 = min(h1, apex) }
            let rad = |h: f64| if h == apex { 0.0 } else { max(0.0, r + h * sa / ca) };
            if !(h1 > h0) {
                return Ok(None);
            }
            build::cone(st, Frame { o: madd(f.o, f.z, h0), x: f.x, z: f.z }, rad(h0), rad(h1), h1 - h0)?
        }
        _ => return Ok(None),
    };
    let inside = crate::boolean::classify(st, solid, keep, st.tol.lin)? == 1;
    Ok(Some((solid, inside)))
}

/// Planes of the three faces at a pocket corner (normals into the pocket) and the centre
/// of the ball touching all three.
fn concave_planes(st: &Store, v: u32, es: &[&(S, [EUse; 2], Sec)], r: f64) -> R<(Vec<(V3, f64)>, V3)> {
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for (e, uses, _) in es {
        for u in uses.iter() {
            let Surf::Plane { f } = st.g.surfs[st.f[u.f.i()].s as usize] else { return fail(Code::Unsupported, e.0, 3.0) };
            let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
            if !planes.iter().any(|p| dot(p.0, n) > 1.0 - 1e-12 && abs(p.1 - dot(n, f.o)) < 1e-9 * (1.0 + abs(p.1))) {
                planes.push((n, dot(n, f.o)));
            }
        }
    }
    if planes.len() != 3 {
        return fail(Code::Unsupported, v, planes.len() as f64);
    }
    let (a, b_, c3) = (planes[0].0, planes[1].0, planes[2].0);
    let det = dot(a, cross(b_, c3));
    if det == 0.0 {
        return fail(Code::Degenerate, v, 0.0);
    }
    let dc: Vec<f64> = planes.iter().map(|p| p.1 + r).collect();
    let c = scale(add(add(scale(cross(b_, c3), dc[0]), scale(cross(c3, a), dc[1])), scale(cross(a, b_), dc[2])), 1.0 / det);
    Ok((planes, c))
}

/// Pocket corner of three concave fillets. Ball centres lie in C = {n_i.p >= d_i + r}
/// (apex c); a filled point's nearest centre is c, or on an edge ray of C (the edge
/// tools, which start on the plane through c normal to their edge), or on a face of C
/// (then the point is swept). Points whose nearest centre is c fill the cone through c
/// bounded by the three planes spanned by two face normals each: the corner piece is that
/// cone within the pocket, less the ball at c. Exact for any angles; with square faces it
/// is the cell [d, d + r]^3 less the ball.
fn concave_corner(st: &mut Store, v: u32, es: &[&(S, [EUse; 2], Sec)], r: f64) -> R<S> {
    let (planes, c) = concave_planes(st, v, es, r)?;
    let mut hs: Vec<(V3, f64)> = planes.iter().map(|p| (scale(p.0, -1.0), -p.1)).collect();
    for i in 0..3 {
        let (p, q, k) = (planes[(i + 1) % 3].0, planes[(i + 2) % 3].0, planes[i].0);
        let mut m = unit(cross(p, q), 1e-300).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
        if dot(m, k) < 0.0 {
            m = scale(m, -1.0);
        }
        hs.push((m, dot(m, c)));
    }
    let poly = polyhedron(st, &hs)?;
    let ball = build::sphere(st, Frame::new(c, [0.0, 0.0, 1.0], None).unwrap(), r)?;
    boolean(st, Op::Cut, &[poly, ball], 0.0)
}

fn corner(st: &mut Store, solid: S, v: u32, es: &[&(S, [EUse; 2], Sec)], b: Blend) -> R<S> {
    let vp = st.v[v as usize].p;
    // the three faces (planes) around the corner, outward
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for (e, uses, _) in es {
        for u in uses.iter() {
            let s = st.f[u.f.i()].s;
            let Surf::Plane { f } = st.g.surfs[s as usize] else { return fail(Code::Unsupported, e.0, 3.0) };
            let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
            if !planes.iter().any(|p| dot(p.0, n) > 1.0 - 1e-12 && abs(p.1 - dot(n, f.o)) < 1e-9 * (1.0 + abs(p.1))) {
                planes.push((n, dot(n, f.o)));
            }
        }
    }
    if planes.len() != 3 {
        return fail(Code::Unsupported, v, planes.len() as f64);
    }
    let solve3 = |p: &[(V3, f64)]| -> Option<V3> {
        let (a, b_, c) = (p[0].0, p[1].0, p[2].0);
        let det = dot(a, cross(b_, c));
        if abs(det) < 1e-12 {
            return None;
        }
        Some(scale(add(add(scale(cross(b_, c), p[0].1), scale(cross(c, a), p[1].1)), scale(cross(a, b_), p[2].1)), 1.0 / det))
    };
    let deg = Error::new(Code::Degenerate, v, 0.0);
    match b {
        Blend::Fillet(r) => {
            // ball centre: on all three planes offset inward by r
            let off: Vec<(V3, f64)> = planes.iter().map(|p| (p.0, p.1 - r)).collect();
            let c = solve3(&off).ok_or(deg)?;
            // corner region: inside the faces, beyond the end planes (normal to each edge
            // through the centre, toward the vertex)
            let mut hs = planes.clone();
            for (e, _, _) in es {
                let ed = st.e[e.i()];
                let other = if ed.v[0] == v { ed.v[1] } else { ed.v[0] };
                let w = unit(sub(st.v[other as usize].p, vp), 1e-300).ok_or(deg)?;
                hs.push((w, dot(w, c)));
            }
            let poly = polyhedron(st, &hs)?;
            let ball = build::sphere(st, Frame::new(c, [0.0, 0.0, 1.0], None).unwrap(), r)?;
            let _ = solid;
            boolean(st, Op::Cut, &[poly, ball], 0.0)
        }
        _ => {
            // the chamfer corners on each face: face plane and the two chamfer planes of
            // the face's edges at v
            let mut cham: Vec<(V3, f64)> = Vec::new();
            for (e, _, sec) in es {
                let prof = profile(sec, b, *e)?;
                let map = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
                let (p1, p2) = (map(prof[1].0), map(prof[2].0));
                let Curve::Line { d, .. } = st.g.curves[st.e[e.i()].c as usize] else { return fail(Code::Unsupported, e.0, 4.0) };
                let mut n = unit(cross(sub(p2, p1), d), 1e-300).ok_or(deg)?;
                // oriented away from the solid's material (toward the edge)
                if dot(n, sub(st.v[st.e[e.i()].v[0] as usize].p, p1)) < 0.0 {
                    n = scale(n, -1.0);
                }
                cham.push((n, dot(n, p1)));
            }
            let mut q: Vec<V3> = Vec::new();
            for pl in &planes {
                // the two chamfer planes whose edges lie on this face
                let mut sel = alloc::vec![*pl];
                for (j, (e, uses, _)) in es.iter().enumerate() {
                    let _ = e;
                    if uses.iter().any(|u| {
                        let Surf::Plane { f } = st.g.surfs[st.f[u.f.i()].s as usize] else { return false };
                        let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
                        dot(n, pl.0) > 1.0 - 1e-12
                    }) {
                        sel.push(cham[j]);
                    }
                }
                if sel.len() != 3 {
                    return fail(Code::Unsupported, v, 5.0);
                }
                q.push(solve3(&sel).ok_or(deg)?);
            }
            let mut n = unit(cross(sub(q[1], q[0]), sub(q[2], q[0])), 1e-300).ok_or(deg)?;
            if dot(n, sub(vp, q[0])) < 0.0 {
                n = scale(n, -1.0);
            }
            // tetrahedron: inside the three faces, beyond the corner plane
            let mut hs = planes.clone();
            hs.push((scale(n, -1.0), -dot(n, q[0])));
            polyhedron(st, &hs)
        }
    }
}

/// Faces of a solid that use edge e (for the API: pick the reference face).
pub fn faces_of_edge(st: &Store, solid: S, e: S) -> R<[S; 2]> {
    let u = edge_faces(st, solid, e)?;
    Ok([u[0].f, u[1].f])
}

#[allow(dead_code)]
fn unused(st: &Store, f: S) -> R<()> {
    let _ = (finfo(st, f, 0, 1e-7)?, in_face);
    Ok(())
}

/// Radius law of a variable fillet along its edge (t = arc length / edge length).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Law {
    /// r = r0 + (r1 - r0) t
    Linear,
    /// the evolution OCCT gives BRepFilletAPI_MakeFillet::Add(r1, r2, E):
    /// r = r0 + (r1 - r0) (3t + 12t^2 - 8t^3) / 7
    Occt,
}

/// Variable-radius fillet of a straight convex edge between two planar faces: radius r0
/// at the edge's start, r1 at its end, evolving by `law`. Each plane normal to the edge
/// holds the circle of radius r(s) tangent to both faces; with r a polynomial of degree
/// <= 3 these circles sweep X(s, th) = E(s) + r(s) U(th) (U: an arc of the unit circle
/// centred at the ball-centre offset), an exact rational Bezier patch (quadratic in th,
/// cubic in s). The tool between the edge and that patch is built from its faces and
/// removed by one Boolean cut.
pub fn fillet_var(st: &mut Store, solid: S, e: S, r0: f64, r1: f64, law: Law) -> R<S> {
    st.closed_op(|st| fillet_var_raw(st, solid, e, r0, r1, law))
}

fn fillet_var_raw(st: &mut Store, solid: S, e: S, r0: f64, r1: f64, law: Law) -> R<S> {
    st.chk(solid, None)?;
    st.chk(e, Some(Kind::Edge))?;
    if !(r0 > 0.0 && r1 > 0.0) {
        return fail(Code::InvalidArg, e.0, r0.min(r1));
    }
    if abs(r0 - r1) <= 1e-12 * r0 {
        return blend(st, solid, &[e], Blend::Fillet(r0), &[]);
    }
    let ed = st.e[e.i()];
    let Curve::Line { .. } = st.g.curves[ed.c as usize] else { return fail(Code::Unsupported, e.0, 1.0) };
    let uses = edge_faces(st, solid, e)?;
    for u in &uses {
        if !matches!(st.g.surfs[st.f[u.f.i()].s as usize], Surf::Plane { .. }) {
            return fail(Code::Unsupported, u.f.0, 2.0);
        }
    }
    let p0 = eval::curve_pt(&st.g, ed.c, ed.t[0]);
    let p1 = eval::curve_pt(&st.g, ed.c, ed.t[1]);
    let l = dist(p0, p1);
    let t = scale(sub(p1, p0), 1.0 / l);
    let (n1, i1) = frame_at(st, &uses[0], e, ed.t[0])?;
    let (n2, _) = frame_at(st, &uses[1], e, ed.t[0])?;
    if dot(i1, n2) >= 0.0 {
        return fail(Code::Unsupported, e.0, 3.0); // concave
    }
    // ball-centre offset: w . n1 = w . n2 = -1
    let w = scale(add(n1, n2), -1.0 / (1.0 + dot(n1, n2)));
    let dr = r1 - r0;
    let rad = |s: f64| -> f64 {
        let x = s / l;
        r0 + dr * match law { Law::Linear => x, Law::Occt => (3.0 * x + 12.0 * x * x - 8.0 * x * x * x) / 7.0 }
    };
    // overshoot past both ends (a linear law stays clear of its apex)
    let mut m = 0.25 * l;
    if law == Law::Linear {
        let sa = -r0 * l / dr;
        m = m.min(0.5 * sa.abs().min((sa - l).abs()));
    }
    let (s_lo, s_hi) = (-m, l + m);
    if !(rad(s_lo) > 0.0 && rad(s_hi) > 0.0 && rad(0.5 * l) > 0.0) {
        return fail(Code::InvalidArg, e.0, 4.0);
    }
    // the arc of U: from n1 (contact on face 1) to n2, through the edge side
    let z = if dot(cross(n1, n2), t) > 0.0 { t } else { scale(t, -1.0) };
    let y = cross(z, n1);
    let phi = atan2(dot(n2, y), dot(n2, n1));
    let wm = cos(0.5 * phi);
    let us = [add(w, n1), add(w, scale(add(scale(n1, wm), scale(y, sin(0.5 * phi))), 1.0 / wm)), add(w, n2)];
    let ws = [1.0, wm, 1.0];
    // Bezier coefficients in sigma (s = s_lo + sigma (s_hi - s_lo)) of E and r
    let sd = s_hi - s_lo;
    let rv: Vec<f64> = (0..4).map(|k| rad(s_lo + sd * k as f64 / 3.0)).collect();
    let rb = [rv[0], (-5.0 * rv[0] + 18.0 * rv[1] - 9.0 * rv[2] + 2.0 * rv[3]) / 6.0, (2.0 * rv[0] - 9.0 * rv[1] + 18.0 * rv[2] - 5.0 * rv[3]) / 6.0, rv[3]];
    let eb: Vec<V3> = (0..4).map(|k| madd(p0, t, s_lo + sd * k as f64 / 3.0)).collect();
    let mut cps = Vec::with_capacity(12);
    let mut wts = Vec::with_capacity(12);
    for i in 0..3 {
        for j in 0..4 {
            cps.push(madd(eb[j], us[i], rb[j]));
            wts.push(ws[i]);
        }
    }
    let mark = st.mark();
    let r = (|| {
        let sf = st.g.bezier_surf([3, 4], &cps, Some(&wts))?;
        let k3 = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let k4 = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let at = |i: usize, j: usize| cps[i * 4 + j];
        let vx = |st: &mut Store, p: V3| st.vertex(p, 0.0);
        let (va0, vb0, va1, vb1) = (vx(st, at(0, 0))?, vx(st, at(2, 0))?, vx(st, at(0, 3))?, vx(st, at(2, 3))?);
        let (ve0, ve1) = (vx(st, eb[0])?, vx(st, eb[3])?);
        // end arcs (rows j = 0, 3) and contact curves (columns i = 0, 2)
        let mut arc = Vec::new();
        for (j, a, b) in [(0usize, va0, vb0), (3, va1, vb1)] {
            let c = st.g.nurbs_curve(2, &[at(0, j), at(1, j), at(2, j)], Some(&ws), &k3)?;
            let ae = st.edge(c, 0.0, 1.0, a, b, 0.0)?;
            let pc = st.g.line2([0.0, j as f64 / 3.0], [1.0, 0.0])?;
            st.add_pcurve(ae, sf, [pc, NONE])?;
            arc.push(ae);
        }
        let mut side = Vec::new();
        for (i, a, b) in [(0usize, va0, va1), (2, vb0, vb1)] {
            let c = st.g.nurbs_curve(3, &[at(i, 0), at(i, 1), at(i, 2), at(i, 3)], None, &k4)?;
            let se = st.edge(c, 0.0, 1.0, a, b, 0.0)?;
            let pc = st.g.line2([i as f64 / 2.0, 0.0], [0.0, 1.0])?;
            st.add_pcurve(se, sf, [pc, NONE])?;
            side.push(se);
        }
        let wf = st.wire(&[arc[0], side[1], arc[1].flip(), side[0].flip()])?;
        let mut faces = alloc::vec![st.face(sf, &[wf], 0.0)?];
        let le = build::line_edge(st, ve0, ve1)?;
        let mut ends = Vec::new();
        for (k, ve) in [ve0, ve1].into_iter().enumerate() {
            let (a, b) = if k == 0 { (va0, vb0) } else { (va1, vb1) };
            let ea = build::line_edge(st, ve, a)?;
            let eb_ = build::line_edge(st, b, ve)?;
            let w = st.wire(&[ea, arc[k], eb_])?;
            faces.push(build::planar_face(st, &[w])?);
            ends.push((ea, eb_));
        }
        // strips on the two face planes
        let w = st.wire(&[le, ends[1].0, side[0].flip(), ends[0].0.flip()])?;
        faces.push(build::planar_face(st, &[w])?);
        let w = st.wire(&[le, ends[1].1.flip(), side[1].flip(), ends[0].1])?;
        faces.push(build::planar_face(st, &[w])?);
        let sh = build::oriented_shell(st, &mut faces, false)?;
        let tool = st.solid(&[sh])?;
        boolean(st, Op::Cut, &[solid, tool], 0.0)
    })();
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}
