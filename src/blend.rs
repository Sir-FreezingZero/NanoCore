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

use crate::boolean::{boolean, in_face, finfo, Op};
use crate::build;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Surf};
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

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
fn tangent_end(st: &Store, uses: &[EUse; 2], e: S, t: f64, n: V3) -> R<bool> {
    for u in uses {
        let (no, _) = frame_at(st, u, e, t)?;
        if abs(dot(no, n)) > 1.0 - 1e-9 {
            return Ok(true);
        }
    }
    Ok(false)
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
}

fn section(st: &Store, e: S, uses: &[EUse; 2]) -> R<Sec> {
    let ed = st.e[e.i()];
    let c = ed.c;
    let t0 = ed.t[0];
    let p0 = eval::curve(&st.g, c, t0).p;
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
            Ok(Sec { origin: p0, a, b, revolved: false, e: [0.0, 0.0], tr, nout: [u2(dir2(n1)), u2(dir2(n2_))], into: [u2(dir2(i1)), u2(dir2(i2))], convex })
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
            Ok(Sec { origin: f.o, a: rad, b: z, revolved: true, e: to2(p0), tr, nout: [u2(dir2(n1)), u2(dir2(n2_))], into: [u2(dir2(i1)), u2(dir2(i2))], convex })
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
    let vs: Vec<S> = prof.iter().map(|(p, _)| st.vertex(map(*p), 0.0)).collect::<R<Vec<S>>>()?;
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
    let vs: Vec<S> = pts.iter().map(|p| st.vertex(*p, 0.0)).collect::<R<Vec<S>>>()?;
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
        ord.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(core::cmp::Ordering::Equal));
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
    if let (Blend::Fillet(fr), true) = (b, refs.is_empty()) {
        if let Some(r) = free_form(st, solid, edges, fr) {
            if r.is_err() && !cfg!(feature = "debug") {
                let _ = st.rollback(mark);
            }
            return r;
        }
    }
    let r = match (b, refs.is_empty()) {
        (Blend::Fillet(fr), true) => match apart(st, solid, edges) {
            Some((free, rest)) => (|| {
                let geo = curves_of(st, &rest);
                let r1 = free_form(st, solid, &free, fr).unwrap_or_else(|| fail(Code::Unsupported, solid.0, 22.0))?;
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
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}

/// Edges with a constant section (straight, or circles about an axis of their faces):
/// rounded by sweeping that section, two kinds of edges meeting at corners in stages.
fn sectioned(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], rad: f64) -> R<S> {
    match stages(st, solid, edges, refs, b) {
        Some(first) => staged(st, solid, edges, &first, b, rad),
        None => run(st, solid, edges, b, refs, rad),
    }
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
        let ps = [0.2, 0.5, 0.8].map(|k| eval::curve(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * k).p);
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
fn free_form(st: &mut Store, solid: S, edges: &[S], r: f64) -> Option<R<S>> {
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
    let mut cur = solid;
    for comp in comps {
        let r_ = (|| {
            let uses = edge_faces(st, cur, comp[0])?;
            for e in &comp {
                let u = edge_faces(st, cur, *e)?;
                let same = |a: &EUse| uses.iter().any(|b| b.f.idx() == a.f.idx());
                if !(same(&u[0]) && same(&u[1])) {
                    return fail(Code::Unsupported, e.0, 21.0);
                }
            }
            crate::rollball::fillet_loop(st, cur, &comp, r, uses)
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
    vs.sort_unstable();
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
        let kind = cx == 1;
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
    let geo = curves_of(st, &rest);
    let r1 = run(st, solid, first, b, &[], rad)?;
    let next = refind(st, r1, &geo, rad);
    if next.is_empty() {
        return fail(Code::Unsupported, solid.0, 5.0);
    }

    run(st, r1, &next, b, &[], rad)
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

/// The selection grown along tangent chains (as OCCT does): an edge that continues a
/// selected edge with the same tangent at a shared vertex and borders one of its faces
/// (or a face on the same surface) is filleted too, so a blend never stops abruptly inside a smooth outline.
fn tangent_chains(st: &Store, solid: S, edges: &[S]) -> R<Vec<S>> {
    let all: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|e| st.e[e.i()].c != NONE).collect();
    let mut sel: Vec<S> = edges.iter().map(|e| e.fwd()).collect();
    let mut k = 0;
    while k < sel.len() {
        let e = sel[k];
        k += 1;
        let ed = st.e[e.i()];
        let fe: Vec<u32> = edge_faces(st, solid, e)?.iter().map(|u| u.f.idx()).collect();
        for (end, t) in [(ed.v[0], ed.t[0]), (ed.v[1], ed.t[1])] {
            let d = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300).unwrap_or([0.0; 3]);
            for &o in &all {
                let od = st.e[o.i()];
                if sel.iter().any(|x| x.idx() == o.idx()) || !od.v.contains(&end) || not_an_edge(st, solid, o) {
                    continue;
                }
                let to = if od.v[0] == end { od.t[0] } else { od.t[1] };
                let dd = unit(eval::curve(&st.g, od.c, to).d1, 1e-300).unwrap_or([0.0; 3]);
                if abs(abs(dot(d, dd)) - 1.0) > 1e-9 {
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

fn run(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], rad: f64) -> R<S> {
    let grown = tangent_chains(st, solid, edges)?;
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
        let sec = section(st, e.fwd(), &uses)?;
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
        let free = |v: u32| vcount.iter().find(|x| x.0 == v).map_or(1, |x| x.1) < degree(st, v) || vcount.iter().find(|x| x.0 == v).map_or(1, |x| x.1) == 1;
        // an end where another treated edge continues with the same tangent: the tools
        // meet exactly there (no extension), on the plane normal to the tangent
        let smooth = |st: &Store, v: u32, t: f64| -> bool {
            let d = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300).unwrap_or([0.0; 3]);
            info.iter().any(|(o, _, _)| {
                let od = st.e[o.i()];
                o.idx() != e.idx() && od.v.contains(&v) && {
                    let to = if od.v[0] == v { od.t[0] } else { od.t[1] };
                    let dd = unit(eval::curve(&st.g, od.c, to).d1, 1e-300).unwrap_or([0.0; 3]);
                    abs(abs(dot(d, dd)) - 1.0) <= 1e-9
                }
            })
        };
        let (sm0, sm1) = (smooth(st, ed.v[0], ed.t[0]), smooth(st, ed.v[1], ed.t[1]));
        // each contact line must lie on its face (or on faces joined to it across edges
        // that are no edges: seams, coplanar faces a Boolean left apart); a face narrower
        // than the blend's reach would need the blend to overflow it: not supported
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
                            if t > tol && t < len_ - tol {
                                return fail(Code::Unsupported, e.0, 6.0);
                            }
                        }
                    }
                }
                if !on {
                    return fail(Code::Unsupported, e.0, 6.0);
                }
            }
        }
        let tool = if !sec.revolved {
            let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
            let len_ = ed.t[1] - ed.t[0];
            // free ends are extended through the end face; ends at a corner blend too
            // (the union of the tools is cut); concave tools stop at the edge's ends
            let ext = if sec.convex { 2.0 * rad } else { 0.0 };
            let (mut m0, mut m1) = (if sm0 { 0.0 } else if sec.convex || free(ed.v[0]) { ext } else { 0.0 }, if sm1 { 0.0 } else if sec.convex || free(ed.v[1]) { ext } else { 0.0 });
            // an end where the solid goes on past the edge (the edge stands out of a face
            // there): no extension, which would cut into that material; exact when the
            // face there is normal to the edge, otherwise not supported
            let mut trims: Vec<(V3, V3)> = Vec::new();
            // corners where this tool goes on past the vertex and is cut by the region on
            // the far side of the other edge's fillet (vertex, other edge, extension)
            let mut ext_ends: Vec<(u32, usize, f64)> = Vec::new();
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
                    // one oblique planar wall: the extended tool is trimmed by its plane
                    // (kept on the edge's side), so the blend ends on the wall
                    let planes: Vec<Frame> = walls.iter().filter_map(|f| match st.g.surfs[st.f[f.i()].s as usize] { Surf::Plane { f: pf } => Some(pf), _ => None }).collect();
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
            let mut side_trims: Vec<(S, V3, V3)> = Vec::new();
            if !sec.convex {
                let own: Vec<u32> = uses.iter().map(|u| u.f.idx()).collect();
                let reach = prof.iter().fold(0.0f64, |a, (p, _)| a.max(sqrt((p[0] - sec.e[0]) * (p[0] - sec.e[0]) + (p[1] - sec.e[1]) * (p[1] - sec.e[1]))));
                for (k, m) in [(0usize, &mut m0), (1usize, &mut m1)] {
                    let v = ed.v[k];
                    let cnt = vcount.iter().find(|x| x.0 == v).map_or(0, |x| x.1);
                    if (if k == 0 { sm0 } else { sm1 }) || cnt > 1 {
                        continue;
                    }
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|f| !own.contains(&f.idx()) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v)).collect();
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
                    *m = if tangent_end(st, &uses, *e, if k == 0 { ed.t[0] } else { ed.t[1] }, n)? {
                        0.0
                    } else {
                        let ext_ = 2.0 * (reach * sqrt(1.0 - c * c) / c + rad);
                        if !ext_.is_finite() {
                            return fail(Code::Unsupported, v, 4.0);
                        }
                        ext_
                    };
                    let inward = if k == 0 { ed.t[0] + 0.25 * len_ } else { ed.t[1] - 0.25 * len_ };
                    side_trims.push((ws[0], eval::curve(&st.g, ed.c, inward).p, pv));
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
            for (wf, keep, at) in side_trims {
                let size = len_ + m0 + m1 + 4.0 * rad;
                let Some((sd, inside)) = side_of(st, wf, keep, at, size)? else { return fail(Code::Unsupported, ed.v[0], 4.0) };
                t = crate::boolean::boolean(st, if inside { crate::boolean::Op::Common } else { crate::boolean::Op::Cut }, &[t, sd], 0.0)?;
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
            let mut side_trims: Vec<(S, V3, V3)> = Vec::new();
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
                    let walls: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|g| !own.contains(&g.idx()) && st.explore(*g, Kind::Vertex).iter().any(|x| x.idx() == v)).collect();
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
                    if ws.len() != 1 {
                        return fail(Code::Unsupported, v, 4.0);
                    }
                    let pv = st.v[v as usize].p;
                    let wsur = st.f[ws[0].i()].s;
                    let (u, w, _) = eval::invert(&st.g, wsur, pv, None, [-1e9, 1e9, -1e9, 1e9]);
                    let sd = eval::surf(&st.g, wsur, u, w);
                    let tk = if k == 0 { ed.t[0] } else { ed.t[1] };
                    let (Some(n), Some(dk)) = (unit(cross(sd.su, sd.sv), 1e-300), unit(eval::curve(&st.g, ed.c, tk).d1, 1e-300)) else { return fail(Code::Unsupported, v, 4.0) };
                    let c = abs(dot(n, dk));
                    cm[k] = if tangent_end(st, &uses, *e, tk, n)? {
                        0.0
                    } else {
                        let ext_ = 2.0 * (reach * sqrt(1.0 - c * c) / c + rad);
                        if !ext_.is_finite() {
                            return fail(Code::Unsupported, v, 4.0);
                        }
                        min(ext_ / rho, 0.25 * (TAU - (ed.t[1] - ed.t[0])))
                    };
                    let inward = if k == 0 { ed.t[0] + 0.25 * (ed.t[1] - ed.t[0]) } else { ed.t[1] - 0.25 * (ed.t[1] - ed.t[0]) };
                    side_trims.push((ws[0], eval::curve(&st.g, ed.c, inward).p, pv));
                }
            }
            let (m_ang, span) = if closed { (0.0, TAU) } else {
                let m = if sec.convex { min(2.0 * rad / rho, 0.25 * (TAU - (ed.t[1] - ed.t[0]))) } else { 0.0 };
                let (ms, me) = (if sm0 { 0.0 } else { m.max(cm[0]) }, if sm1 { 0.0 } else { m.max(cm[1]) });
                (ms, ed.t[1] - ed.t[0] + ms + me)
            };
            let tr = crate::xform::Tr::rotate(o3, f.z, -m_ang);
            let face = profile_face(st, &prof, &lines, &|p: V2| tr.pt(add(add(o3, scale(a3, p[0])), scale(b3, p[1]))))?;
            let mut t = build::revolve(st, face, o3, f.z, span)?;
            for (wf, keep, at) in side_trims {
                let size = 2.0 * (rho + rad) + reach_all(&prof, sec);
                let Some((sd, inside)) = side_of(st, wf, keep, at, size)? else { return fail(Code::Unsupported, ed.v[0], 4.0) };
                t = crate::boolean::boolean(st, if inside { crate::boolean::Op::Common } else { crate::boolean::Op::Cut }, &[t, sd], 0.0)?;
            }
            t
        };
        // the blend may meet only the faces at the edge's two ends (its own two, and the
        // faces its tool passes through there): where the tool's section with the solid
        // lies on any other face, the blend reaches other geometry (a wall thinner than
        // its radius, a feature in its way) and would cut or fill it: not supported
        {
            let ends: Vec<S> = mass::face_uses(st, solid).into_iter().filter(|f| st.explore(*f, Kind::Vertex).iter().any(|x| ed.v.contains(&x.idx()))).collect();
            let sect = crate::boolean::boolean(st, crate::boolean::Op::Section, &[solid, tool], 0.0);
            if let Ok(sect) = sect {
                let tol = st.tol.lin;
                let infos: Vec<crate::boolean::FInfo> = ends.iter().map(|f| crate::boolean::finfo(st, *f, 0, tol)).collect::<R<Vec<_>>>()?;
                for x in st.explore(sect, Kind::Edge) {
                    let xd = st.e[x.i()];
                    if xd.c == NONE {
                        continue;
                    }
                    let m = eval::curve(&st.g, xd.c, 0.5 * (xd.t[0] + xd.t[1])).p;
                    let on = infos.iter().any(|fi| {
                        let (u, w, d) = eval::invert(&st.g, fi.s, m, None, [-1e9, 1e9, -1e9, 1e9]);
                        d <= tol + xd.tol && crate::boolean::in_face(st, fi, [u, w], m, tol + xd.tol) != 0
                    });
                    if !on {
                        return fail(Code::Unsupported, e.0, 7.0);
                    }
                }
            }
        }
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
                        if dot(na, nb) < -1.0 + 1e-12 && dist(ca, cb) <= 10.0 * tol && abs(aa - ab) <= 1e-9 * aa.max(1.0) {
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
            // axial height h has radius r + h tan(a); the frustum must stay clear of the apex
            let (sa, ca) = sincos(a);
            let (h0, h1) = (along(&f) - 2.0 * size, along(&f) + 2.0 * size);
            let rad = |h: f64| r + h * sa / ca;
            if !(rad(h0) > 0.0 && rad(h1) > 0.0) {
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
    let p0 = eval::curve(&st.g, ed.c, ed.t[0]).p;
    let p1 = eval::curve(&st.g, ed.c, ed.t[1]).p;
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
