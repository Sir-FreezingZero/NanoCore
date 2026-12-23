//! The section across an edge: the two faces as lines or circles in a plane, and the
//! profile of the blend between them.

use super::*;

/// A face trace in the section: line (point, unit direction) or circle (centre, radius).
#[derive(Clone, Copy, Debug)]
pub(super) enum T2 {
    L(V2, V2),
    C(V2, f64),
}

pub(super) fn v2(a: V2, b: V2, s: f64) -> V2 {
    [a[0] + b[0] * s, a[1] + b[1] * s]
}

pub(super) fn d2v(a: V2, b: V2) -> V2 {
    [a[0] - b[0], a[1] - b[1]]
}

pub(super) fn n2(a: V2) -> f64 {
    sqrt(a[0] * a[0] + a[1] * a[1])
}

pub(super) fn u2(a: V2) -> V2 {
    let l = max(n2(a), 1e-300);
    [a[0] / l, a[1] / l]
}

pub(super) fn dt2(a: V2, b: V2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// The section frame and the 2D problem for one edge.
pub(super) struct Sec {
    /// 3D point of the 2D origin and axes; for revolved sections on the axis, `a` away from it, `b` along it
    pub(super) origin: V3,
    pub(super) a: V3,
    pub(super) b: V3,
    pub(super) revolved: bool,
    /// edge point E in 2D, traces, outward normals at E, directions into the faces
    pub(super) e: V2,
    pub(super) tr: [T2; 2],
    pub(super) nout: [V2; 2],
    pub(super) into: [V2; 2],
    pub(super) convex: bool,
    /// the section changes along the edge: this is the one half way, with the faces'
    /// tangents for traces (counted as revolved: no straight edge)
    pub(super) free: bool,
}

/// A corner of a section's outline, and a point half way on to the next where that piece is
/// an arc.
pub(super) type ProfilePoint = (V2, Option<V2>);

/// A blend's section: the edge, the contact on the first face, the contact on the second.
pub(super) type Profile = Vec<ProfilePoint>;

impl Sec {
    /// Which pieces of the section's outline are straight: along the first face, the blend
    /// itself, along the second face.
    pub(super) fn lines(&self, b: Blend) -> [bool; 3] {
        [matches!(self.tr[0], T2::L(..)), !matches!(b, Blend::Fillet(_)), matches!(self.tr[1], T2::L(..))]
    }

    /// Point `[x, y]` of the section's plane in space.
    pub(super) fn place(&self, p: V2) -> V3 {
        self.place_from(self.origin, p)
    }

    /// The same in the parallel plane whose origin is o.
    pub(super) fn place_from(&self, o: V3, p: V2) -> V3 {
        add(add(o, scale(self.a, p[0])), scale(self.b, p[1]))
    }

    /// Unit direction half way between the faces' outward normals (side 1) or against it (-1).
    pub(super) fn between(&self, side: f64) -> V3 {
        let w = [side * (self.nout[0][0] + self.nout[1][0]), side * (self.nout[0][1] + self.nout[1][1])];
        let l = n2(w).max(1e-300);
        add(scale(self.a, w[0] / l), scale(self.b, w[1] / l))
    }
}

/// The section half way along an edge that has no constant one.
pub(super) fn free_section(st: &Store, e: S, uses: &[EUse; 2]) -> R<Sec> {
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

/// The section across an edge that has the same one all along: a straight edge between planes
/// and cylinders along it, or a circle between surfaces of revolution about its axis.
pub(super) fn section(st: &Store, e: S, uses: &[EUse; 2]) -> R<Sec> {
    let ed = st.e[e.i()];
    let p0 = eval::curve_pt(&st.g, ed.c, ed.t[0]);
    let (n1, i1) = frame_at(st, &uses[0], e, ed.t[0])?;
    let (n2_, i2) = frame_at(st, &uses[1], e, ed.t[0])?;
    let unsup = Error::new(Code::Unsupported, e.0, 0.0);
    // the section's origin and axes, the edge's own direction or axis, and its radius
    let (origin, a, b, along, radius) = match st.g.curves[ed.c as usize] {
        Curve::Line { d, .. } => (p0, i1, cross(d, i1), d, None),
        Curve::Conic { f, a: ra, b: rb } if abs(ra - rb) < 1e-12 * ra => (f.o, toward(&f.o, &p0).ok_or(unsup)?, f.z, f.z, Some(ra)),
        _ => return Err(unsup),
    };
    let dir2 = |x: V3| [dot(x, a), dot(x, b)];
    let to2 = |x: V3| dir2(sub(x, origin));
    let at = if radius.is_some() { to2(p0) } else { [0.0; 2] };
    let into = [i1, i2].map(|x| u2(dir2(x)));
    let parallel = |z: V3| abs(abs(dot(z, along)) - 1.0) < 1e-9;
    let mut tr = [T2::L(at, [1.0, 0.0]); 2];
    for k in 0..2 {
        let line = T2::L(at, into[k]);
        let surface = st.g.surfs[st.f[uses[k].f.i()].s as usize];
        tr[k] = if let Some(ra) = radius {
            let coaxial = |f: &Frame| cross_len(&sub(f.o, origin), &along) < 1e-9 * (1.0 + ra);
            match surface {
                Surf::Plane { f } if parallel(f.z) => line,
                Surf::Cyl { f, .. } | Surf::Cone { f, .. } if parallel(f.z) && coaxial(&f) => line,
                Surf::Sphere { f, r } if coaxial(&f) => T2::C(to2(f.o), r),
                Surf::Torus { f, big, r } if parallel(f.z) && coaxial(&f) => T2::C([big, to2(f.o)[1]], r),
                _ => return Err(unsup),
            }
        } else {
            match surface {
                Surf::Plane { .. } => line,
                Surf::Cyl { f, r } if parallel(f.z) => T2::C(to2(f.o), r),
                _ => return Err(unsup),
            }
        };
    }
    Ok(Sec { origin, a, b, revolved: radius.is_some(), e: at, tr, nout: [n1, n2_].map(|x| u2(dir2(x))), into, convex: dot(i1, n2_) < 0.0, free: false })
}

/// Offset a trace by `d` along the outward normal `n` at the edge point e.
pub(super) fn offset(t: T2, e: V2, n: V2, d: f64) -> T2 {
    match t {
        T2::L(p, dir) => T2::L(v2(p, n, d), dir),
        T2::C(c, r) => {
            let away = dt2(n, d2v(e, c)) > 0.0;
            T2::C(c, r + if away { d } else { -d })
        }
    }
}

/// Intersections of two traces.
pub(super) fn meet(a: T2, b: T2) -> Vec<V2> {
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
pub(super) fn foot(t: T2, p: V2) -> V2 {
    match t {
        T2::L(q, d) => v2(q, d, dt2(d2v(p, q), d)),
        T2::C(c, r) => v2(c, u2(d2v(p, c)), r),
    }
}

/// Point at arc length s from e along a trace, in direction `into`.
/// The point of the trace at straight distance s from e (OCCT's chamfer distances: the
/// chord, not the arc, on a face curved across the edge).
pub(super) fn along(t: T2, e: V2, into: V2, s: f64) -> V2 {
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
pub(super) fn mid_on(t: T2, e: V2, p: V2) -> V2 {
    match t {
        T2::L(..) => [0.5 * (e[0] + p[0]), 0.5 * (e[1] + p[1])],
        T2::C(c, r) => v2(c, u2([e[0] + p[0] - 2.0 * c[0], e[1] + p[1] - 2.0 * c[1]]), r),
    }
}

/// Centre of the circle through three points.
pub(super) fn circle(a: V2, b: V2, c: V2) -> V2 {
    let (p, q) = (d2v(b, a), d2v(c, a));
    let (l, m) = (0.5 * dt2(p, p), 0.5 * dt2(q, q));
    let det = p[0] * q[1] - p[1] * q[0];
    [a[0] + (l * q[1] - m * p[1]) / det, a[1] + (m * p[0] - l * q[0]) / det]
}

/// The tool's 2D boundary: closed list of (point, midpoint of the arc to the next point
/// or None for a straight segment).
pub(super) fn profile(sec: &Sec, b: Blend, e: S) -> R<Profile> {
    let bad = |x: f64| Error::new(Code::Geometry, e.0, x);
    let sg = if sec.convex { -1.0 } else { 1.0 };
    let at_distance = |side: usize, d: f64| along(sec.tr[side], sec.e, sec.into[side], d);
    let (p1, p2, mid) = match b {
        Blend::Fillet(r) => {
            if !(r > 0.0) {
                return fail(Code::InvalidArg, e.0, r);
            }
            let o1 = offset(sec.tr[0], sec.e, sec.nout[0], sg * r);
            let o2 = offset(sec.tr[1], sec.e, sec.nout[1], sg * r);
            // the centre nearest the bisector guess
            let guess = v2(v2(sec.e, sec.nout[0], sg * r), sec.nout[1], sg * r);
            let off = |c: V2| n2(d2v(c, guess));
            let c = meet(o1, o2).into_iter().reduce(|a, b| if off(b) < off(a) { b } else { a }).ok_or(bad(0.0))?;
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
            (at_distance(0, d1), at_distance(1, d2), None)
        }
        Blend::ChamferAngle(d, ang) => {
            if !(d > 0.0 && ang > 0.0 && ang < HALF_PI) {
                return fail(Code::InvalidArg, e.0, ang);
            }
            let p1 = at_distance(0, d);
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
    let (p1, p2) = if mid.is_none() { first_crossing(sec, p1, p2) } else { (p1, p2) };
    // contact points must lie on the faces' side of the edge
    for (k, p) in [p1, p2].iter().enumerate() {
        if dt2(d2v(*p, sec.e), sec.into[k]) <= 0.0 {
            return Err(bad(k as f64 + 1.0));
        }
    }
    Ok(alloc::vec![(sec.e, Some(mid_on(sec.tr[0], sec.e, p1))), (p1, mid), (p2, Some(mid_on(sec.tr[1], p2, sec.e)))])
}

/// A chamfer's line ends where it first meets each face: a round face may come between, and the
/// outline past there would cross itself.
fn first_crossing(sec: &Sec, p1: V2, p2: V2) -> (V2, V2) {
    let mut ends = [p1, p2];
    for k in 0..2 {
        let (near, far) = (ends[1 - k], ends[k]);
        let (length, dir) = (n2(d2v(far, near)), u2(d2v(far, near)));
        if matches!(sec.tr[k], T2::L(..)) {
            continue;
        }
        for q in meet(T2::L(near, dir), sec.tr[k]) {
            let on_the_way = dt2(d2v(q, near), dir);
            // (on the piece of the face between the edge and the contact)
            let between = n2(d2v(q, sec.e)) < n2(d2v(far, sec.e)) && dt2(d2v(q, sec.e), sec.into[k]) > 0.0;
            if between && on_the_way > 1e-9 * length && on_the_way < (1.0 - 1e-9) * length {
                ends[k] = q;
            }
        }
    }
    (ends[0], ends[1])
}

/// A revolved section (edge point, contacts; first coordinate the distance from the axis)
/// of which one contact lies past the axis, cut off there.
pub(super) fn at_axis(prof: &[ProfilePoint], lines: [bool; 3]) -> (Profile, [bool; 4]) {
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

/// Planar face from a 2D profile mapped into 3D by `map`.
pub(super) fn profile_face(st: &mut Store, prof: &[ProfilePoint], lines: &[bool], map: &dyn Fn(V2) -> V3) -> R<S> {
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
    build::flat_face(st, &es)
}

/// The farthest a blend section's points lie from its edge point.
pub(super) fn reach_all(prof: &[ProfilePoint], sec: &Sec) -> f64 {
    prof.iter().fold(0.0f64, |far, (p, _)| far.max(n2(d2v(*p, sec.e))))
}
