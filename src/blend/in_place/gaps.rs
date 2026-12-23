//! Distances and overlaps between edges, for telling whether a blend has room.

use super::*;

/// Distance in its plane from the edge `x` (a line or a circle arc, in the plane of the
/// circle of centre c, axis z, radius r) to that circle; None for other curves.
pub(super) fn edge_to_circle(st: &Store, x: S, c: V3, z: V3, r: f64) -> Option<f64> {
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

/// The point nearest two lines (and the gap between them there); None when parallel.
pub(super) fn meet3(o1: V3, d1: V3, o2: V3, d2: V3) -> Option<(V3, f64)> {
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

/// Distance between two edges lying in one plane, each a line or a circular arc: 0 where
/// they cross; None for other curves.
pub(super) fn curve_gap(st: &Store, z: S, e: S, tol: f64) -> Option<f64> {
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
pub(super) fn in_strip(st: &Store, z: S, o: V3, d: V3, l: [f64; 2], w: V3, reach: f64, m: f64) -> Option<bool> {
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

/// The range of an edge's box along direction z, from o.
pub(super) fn span_along(st: &Store, x: S, o: V3, z: V3) -> [f64; 2] {
    let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
    mass::edge_box(st, x, &mut b);
    let mut span = [f64::INFINITY, -f64::INFINITY];
    for c in 0..8 {
        let p = [b[if c & 1 == 0 { 0 } else { 3 }], b[if c & 2 == 0 { 1 } else { 4 }], b[if c & 4 == 0 { 2 } else { 5 }]];
        let h = dot(sub(p, o), z);
        span = [min(span[0], h), max(span[1], h)];
    }
    span
}
