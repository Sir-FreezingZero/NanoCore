//! Planar contour tools (sketch operations):
//! - `offset2d`: a planar wire or face offset in its own plane (BRepOffsetAPI_MakeOffset),
//!   with arc or sharp (intersection) joins; an open wire gives the closed outline around
//!   it at that distance, with round ends.
//! - `fillet2d` / `chamfer2d`: corners of a planar wire or face rounded or bevelled
//!   (BRepFilletAPI_MakeFillet2d).
//!
//! Offsets: every edge is offset exactly (lines, circles) or by a fitted B-spline (other
//! curves); corners are joined (gap) or trimmed (overlap); then the raw contour is split
//! where it crosses itself (or another contour) and only pieces at least |d| from the
//! original, on the offset side, are kept and chained into loops.

use crate::err::{fail, Code, Error, R, NONE};
use crate::eval::{self, CD};
use crate::fit;
use crate::geom::{Curve, Geo, Surf};
use crate::isect;
use crate::math::*;
use crate::offset::Join;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

/// An oriented piece of a planar contour: curve c over t, run forward or reversed.
#[derive(Clone, Copy, Debug)]
struct Seg {
    c: u32,
    t: [f64; 2],
    rev: bool,
}

impl Seg {
    /// Curve parameter at travel fraction u (0 = start, 1 = end).
    fn par(&self, u: f64) -> f64 {
        if self.rev { self.t[1] - u * (self.t[1] - self.t[0]) } else { self.t[0] + u * (self.t[1] - self.t[0]) }
    }
    /// Point and travel tangent at travel fraction u.
    fn at(&self, g: &Geo, u: f64) -> (V3, V3) {
        let e: CD = eval::curve(g, self.c, self.par(u));
        (e.p, if self.rev { scale(e.d1, -1.0) } else { e.d1 })
    }
    fn p0(&self, g: &Geo) -> V3 {
        self.at(g, 0.0).0
    }
    fn p1(&self, g: &Geo) -> V3 {
        self.at(g, 1.0).0
    }
    /// Travel fraction of curve parameter t.
    fn frac(&self, t: f64) -> f64 {
        let u = (t - self.t[0]) / (self.t[1] - self.t[0]);
        if self.rev { 1.0 - u } else { u }
    }
    /// The piece from travel fraction a to b (a < b).
    fn sub(&self, a: f64, b: f64) -> Seg {
        let (x, y) = (self.par(a), self.par(b));
        Seg { c: self.c, t: [min(x, y), max(x, y)], rev: self.rev }
    }
    fn len(&self, g: &Geo) -> f64 {
        let mut l = 0.0;
        let mut q = self.p0(g);
        for i in 1..32 + 1 {
            let p = self.at(g, i as f64 / 32.0).0;
            l += dist(p, q);
            q = p;
        }
        l
    }
}

/// A planar contour: its pieces in order, closed or not.
struct Contour {
    segs: Vec<Seg>,
    closed: bool,
}

/// The oriented pieces of wire w as used (a reversed use runs its edges backwards;
/// degenerate edges skipped).
fn contour(st: &Store, w: S) -> Contour {
    let mut segs = Vec::new();
    for e in st.kids(w.fwd()) {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        segs.push(Seg { c: ed.c, t: ed.t, rev: e.rev() != w.rev() });
    }
    if w.rev() {
        segs.reverse();
    }
    Contour { segs, closed: st.wire_closed(w.fwd()) }
}

/// Sample points of a contour (for planes, extents and windings).
fn samples(g: &Geo, c: &Contour, per: usize) -> Vec<V3> {
    let mut out = Vec::new();
    for s in &c.segs {
        for i in 0..per {
            out.push(s.at(g, i as f64 / per as f64).0);
        }
    }
    if !c.closed {
        if let Some(s) = c.segs.last() {
            out.push(s.p1(g));
        }
    }
    out
}

fn newell(p: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    for i in 0..p.len() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        n[0] += (a[1] - b[1]) * (a[2] + b[2]);
        n[1] += (a[2] - b[2]) * (a[0] + b[0]);
        n[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
    n
}

/// The plane of a shape's contours: (normal, a point, extent, contours oriented as the
/// shape uses them). A face gives its own normal; a closed wire the one it runs
/// counter-clockwise about; an open wire needs `normal` unless its points span a plane.
fn setup(st: &Store, s: S, normal: Option<V3>) -> R<(V3, V3, f64, Vec<Contour>, bool)> {
    let (ws, is_face): (Vec<S>, bool) = match s.kind() {
        Kind::Face => (st.kids(s).to_vec(), true),
        Kind::Wire => (alloc::vec![s], false),
        _ => return fail(Code::WrongKind, s.0, 0.0),
    };
    let cs: Vec<Contour> = ws.iter().map(|w| contour(st, *w)).collect();
    if cs.iter().any(|c| c.segs.is_empty()) {
        return fail(Code::InvalidArg, s.0, 0.0);
    }
    let pts: Vec<V3> = cs.iter().flat_map(|c| samples(&st.g, c, 16)).collect();
    let ext = pts.iter().map(|p| dist(*p, pts[0])).fold(0.0, max);
    let n0 = if is_face {
        match st.g.surfs[st.f[s.i()].s as usize] {
            Surf::Plane { f } => scale(f.z, if s.rev() { -1.0 } else { 1.0 }),
            _ => return fail(Code::Geometry, s.0, 1.0),
        }
    } else if let Some(n) = normal {
        n
    } else {
        newell(&samples(&st.g, &cs[0], 16))
    };
    let mut n = unit(n0, 1e-24 * (ext * ext + 1e-300)).ok_or(Error::new(Code::Degenerate, s.0, 0.0))?;
    // the outer contour runs counter-clockwise about n (a face's material on its left)
    if cs[0].closed && dot(newell(&samples(&st.g, &cs[0], 16)), n) < 0.0 {
        if is_face || normal.is_none() {
            n = scale(n, -1.0);
        }
    }
    let tol = st.tol.lin.max(1e-9 * ext);
    for p in &pts {
        if abs(dot(sub(*p, pts[0]), n)) > 1e3 * tol {
            return fail(Code::Geometry, s.0, dot(sub(*p, pts[0]), n));
        }
    }
    Ok((n, pts[0], ext, cs, is_face))
}

// ------------------------------------------------------------------ offset pieces

/// Seg offset by d to its right (cross(travel, n)); None where it vanishes (a circle
/// whose radius goes through zero). Lines and circles exactly, others fitted.
fn offset_seg(g: &mut Geo, s: Seg, n: V3, d: f64, tol: f64) -> R<Option<Seg>> {
    match g.curves[s.c as usize] {
        Curve::Line { o, d: dir } => {
            let t = if s.rev { scale(dir, -1.0) } else { dir };
            let m = cross(t, n);
            let c = g.line(madd(o, m, d), dir)?;
            Ok(Some(Seg { c, ..s }))
        }
        Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a && len(cross(f.z, n)) < 1e-9 => {
            let (p, t) = s.at(g, 0.5);
            let k = dot(cross(unit(t, 1e-300).unwrap_or(t), n), unit(sub(p, f.o), 1e-300).unwrap_or(f.x));
            let r = a + d * k;
            if r <= tol {
                return Ok(None);
            }
            let c = g.conic(f, r, r)?;
            Ok(Some(Seg { c, ..s }))
        }
        _ => {
            // sampled offset points along the travel, fitted (densified until within tol)
            let mut k = (isect::nsamples(g, s.c, s.t[0], s.t[1]) * 4).max(48);
            loop {
                let pts: Vec<V3> = (0..=k).map(|i| { let (p, t) = s.at(g, i as f64 / k as f64); madd(p, unit(cross(t, n), 1e-300).unwrap_or([0.0; 3]), d) }).collect();
                let (c, e) = fit::approx_curve(g, &pts, 3, tol)?;
                if e <= 10.0 * tol || k >= 4096 {
                    return Ok(Some(Seg { c, t: eval::curve_domain(g, c), rev: false }));
                }
                k *= 2;
            }
        }
    }
}

/// Crossings of two pieces: (travel fraction on a, on b).
fn crossings(g: &Geo, a: &Seg, b: &Seg, tol: f64) -> Vec<(f64, f64)> {
    let xs = match isect::coplanar(g, a.c, a.t, b.c, b.t, tol) {
        Some(x) => x,
        None => {
            let fa = |t: f64| { let e = eval::curve(g, a.c, t); (e.p, e.d1) };
            let fb = |t: f64| { let e = eval::curve(g, b.c, t); (e.p, e.d1) };
            isect::curve_curve(&fa, a.t, &fb, b.t, tol)
        }
    };
    xs.into_iter().map(|(ta, tb, _)| (a.frac(ta), b.frac(tb))).collect()
}

/// Arc about centre o (radius |p - o|) from p to q, turning about z (the short way).
fn arc(g: &mut Geo, o: V3, p: V3, q: V3, z: V3) -> R<Option<Seg>> {
    let r = dist(p, o);
    let Some(f) = Frame::new(o, z, Some(sub(p, o))) else { return Ok(None) };
    let lq = f.to_local(q);
    let mut a = atan2(lq[1], lq[0]);
    if a <= 0.0 {
        a += TAU;
    }
    if !(r > 0.0) || a < 1e-12 {
        return Ok(None);
    }
    let c = g.conic(f, r, r)?;
    Ok(Some(Seg { c, t: [0.0, a], rev: false }))
}

/// Same piece over a longer stretch (lines and circles: past both ends), for sharp joins.
fn extended(g: &Geo, s: &Seg, by: f64) -> Seg {
    match g.curves[s.c as usize] {
        Curve::Line { .. } => Seg { t: [s.t[0] - by, s.t[1] + by], ..*s },
        Curve::Conic { .. } => { let m = 0.5 * (s.t[0] + s.t[1]); Seg { t: [m - PI, m + PI], ..*s } }
        _ => *s,
    }
}

/// The raw offset of one contour: offset pieces, joined at corners (arc or extension where
/// a gap opens, trimmed where they overlap). Open contours run there and back, with
/// half-turn arcs at their ends.
fn raw(g: &mut Geo, c: &Contour, n: V3, d: f64, join: Join, tol: f64) -> R<Vec<Seg>> {
    let mut segs = c.segs.clone();
    let mut closed = c.closed;
    if !closed {
        let back: Vec<Seg> = segs.iter().rev().map(|s| Seg { rev: !s.rev, ..*s }).collect();
        segs.extend(back);
        closed = true;
    }
    let _ = closed;
    // offset pieces with the original corner (vertex) at their end
    let mut off: Vec<(Seg, V3, V3, V3)> = Vec::new(); // (piece, corner, end tangent, next start tangent)
    let m = segs.len();
    for i in 0..m {
        let s = segs[i];
        let nx = segs[(i + 1) % m];
        let v = s.p1(g);
        let (t_end, t_next) = (s.at(g, 1.0).1, nx.at(g, 0.0).1);
        if let Some(o) = offset_seg(g, s, n, d, tol)? {
            off.push((o, v, t_end, t_next));
        } else if let Some(last) = off.last_mut() {
            // a vanished piece: the previous one's corner moves to this one's end
            last.1 = v;
            last.3 = t_next;
        }
    }
    let k = off.len();
    let mut out: Vec<Seg> = Vec::new();
    let mut pieces: Vec<Seg> = off.iter().map(|x| x.0).collect();
    let mut joins: Vec<Option<Seg>> = alloc::vec![None; k];
    for i in 0..k {
        let j = (i + 1) % k;
        let (a, b) = (pieces[i], pieces[j]);
        let (v, ta, tb) = (off[i].1, off[i].2, off[i].3);
        let (pa, pb) = (a.p1(g), b.p0(g));
        if dist(pa, pb) <= tol {
            continue;
        }
        let turn = dot(cross(ta, tb), n);
        // a left turn opens a gap on the right (d > 0) side, and the reverse
        let gap = turn * d > 0.0 || (abs(turn) <= 1e-12 * len(ta) * len(tb) && dot(ta, tb) < 0.0);
        if gap {
            if join == Join::Intersection && dot(ta, tb) > -0.999 {
                let by = 4.0 * abs(d) / max(1e-3, len(cross(unit(ta, 1e-300).unwrap_or(ta), unit(tb, 1e-300).unwrap_or(tb))));
                let (ea, eb) = (extended(g, &a, by), extended(g, &b, by));
                let best = crossings(g, &ea, &eb, tol).into_iter().map(|(u, w)| (dist(ea.at(g, u).0, v), u, w)).fold(None, |m: Option<(f64, f64, f64)>, x| if m.map_or(true, |m| x.0 < m.0) { Some(x) } else { m });
                if let Some((_, u, w)) = best {
                    // a ends, b starts, at the crossing of their extensions
                    let (xa, xb) = (ea.par(u), eb.par(w));
                    pieces[i] = Seg { t: if a.rev { [xa, a.t[1]] } else { [a.t[0], xa] }, ..a };
                    pieces[j] = Seg { t: if b.rev { [b.t[0], xb] } else { [xb, b.t[1]] }, ..b };
                    continue;
                }
            }
            joins[i] = arc(g, v, pa, pb, if turn > 0.0 || (turn == 0.0 && d > 0.0) { n } else { scale(n, -1.0) })?;
        } else {
            // overlap: trim both at their crossing nearest the corner
            let best = crossings(g, &a, &b, tol).into_iter().map(|(u, w)| (dist(a.at(g, u).0, v), u, w)).fold(None, |m: Option<(f64, f64, f64)>, x| if m.map_or(true, |m| x.0 < m.0) { Some(x) } else { m });
            match best {
                Some((_, u, w)) if u > 1e-12 && w < 1.0 - 1e-12 => {
                    pieces[i] = a.sub(0.0, u);
                    pieces[j] = b.sub(w, 1.0);
                }
                _ => {
                    // no local crossing (a piece shorter than the overlap): an arc keeps the
                    // contour closed; the trim below removes it with what it loops over
                    joins[i] = arc(g, v, pa, pb, if turn > 0.0 { n } else { scale(n, -1.0) })?;
                }
            }
        }
    }
    for i in 0..k {
        out.push(pieces[i]);
        if let Some(a) = joins[i] {
            out.push(a);
        }
    }
    Ok(out)
}

/// Winding number of point p about the closed contours (sampled), seen along n.
fn winding(g: &Geo, cs: &[Contour], n: V3, p: V3) -> f64 {
    let mut w = 0.0;
    for c in cs.iter().filter(|c| c.closed) {
        let pts = samples(g, c, 64);
        for i in 0..pts.len() {
            let (a, b) = (sub(pts[i], p), sub(pts[(i + 1) % pts.len()], p));
            w += atan2(dot(cross(a, b), n), dot(a, b));
        }
    }
    w / TAU
}

/// Distance from p to the contours.
fn to_contours(g: &Geo, cs: &[Contour], p: V3) -> f64 {
    let mut m = f64::INFINITY;
    for c in cs {
        for s in &c.segs {
            m = min(m, eval::project_curve(g, s.c, s.t[0], s.t[1], p).1);
        }
    }
    m
}

/// Offset of a planar wire or face by d in its plane: outward (d > 0) or inward. A wire
/// gives a wire (or a compound of wires where the result falls apart), a face a face (or
/// a compound of faces). An open wire gives the closed outline at distance |d| around it;
/// `normal` sets its plane when its points do not.
pub fn offset2d(st: &mut Store, s: S, d: f64, join: Join, normal: Option<V3>) -> R<S> {
    st.chk(s, None)?;
    if !(d.is_finite() && d != 0.0) {
        return fail(Code::InvalidArg, NONE, d);
    }
    let (n, _, ext, cs, is_face) = setup(st, s, normal)?;
    let open = !cs[0].closed;
    if is_face && cs.iter().any(|c| !c.closed) {
        return fail(Code::NotClosed, s.0, 0.0);
    }
    let d = if open { abs(d) } else { d };
    let tol = st.tol.lin.max(1e-10 * ext);
    st.closed_op(|st| {
        // raw offset contours
        let mut raws: Vec<Vec<Seg>> = Vec::new();
        for c in &cs {
            let r = raw(&mut st.g, c, n, d, join, tol)?;
            if !r.is_empty() {
                raws.push(r);
            }
        }
        // split every piece where any piece crosses it
        let all: Vec<(usize, usize)> = raws.iter().enumerate().flat_map(|(i, r)| (0..r.len()).map(move |j| (i, j))).collect();
        let mut cuts: Vec<Vec<f64>> = all.iter().map(|_| alloc::vec![0.0, 1.0]).collect();
        for x in 0..all.len() {
            for y in x + 1..all.len() {
                let (a, b) = (raws[all[x].0][all[x].1], raws[all[y].0][all[y].1]);
                for (u, w) in crossings(&st.g, &a, &b, tol) {
                    // neighbours meet at their shared end: not a crossing
                    let pa = a.at(&st.g, u).0;
                    let shared = [a.p0(&st.g), a.p1(&st.g)].iter().any(|q| dist(*q, pa) <= 10.0 * tol) && [b.p0(&st.g), b.p1(&st.g)].iter().any(|q| dist(*q, pa) <= 10.0 * tol);
                    if !shared {
                        cuts[x].push(u);
                        cuts[y].push(w);
                    }
                }
            }
        }
        // pieces at least |d| from the original, on the offset side, are kept
        let eps = (1e-6 * abs(d)).max(1e3 * tol);
        let mut kept: Vec<Seg> = Vec::new();
        for (x, &(i, j)) in all.iter().enumerate() {
            let s = raws[i][j];
            let mut u = core::mem::take(&mut cuts[x]);
            crate::math::sort_by(&mut u, |a, b| a < b);
            u.dedup_by(|a, b| (*a - *b) * s.len(&st.g) <= tol);
            for w in u.windows(2) {
                let p = s.sub(w[0], w[1]);
                let mid = p.at(&st.g, 0.5).0;
                if to_contours(&st.g, &cs, mid) < abs(d) - eps {
                    continue;
                }
                if !open {
                    // outward: outside every contour; inward: inside the region
                    let inside = winding(&st.g, &cs, n, mid) > 0.5;
                    if inside == (d > 0.0) {
                        continue;
                    }
                }
                kept.push(p);
            }
        }
        // chain the kept pieces into closed loops
        let mut used = alloc::vec![false; kept.len()];
        let mut loops: Vec<Vec<Seg>> = Vec::new();
        for i0 in 0..kept.len() {
            if used[i0] {
                continue;
            }
            used[i0] = true;
            let start = kept[i0].p0(&st.g);
            let mut lp = alloc::vec![kept[i0]];
            loop {
                let end = lp.last().unwrap().p1(&st.g);
                if dist(end, start) <= 100.0 * tol && lp.len() > 0 {
                    break;
                }
                let nx = (0..kept.len()).filter(|&k| !used[k]).map(|k| (dist(kept[k].p0(&st.g), end), k)).fold(None, |m: Option<(f64, usize)>, x| if m.map_or(true, |m| x.0 < m.0) { Some(x) } else { m });
                match nx {
                    Some((dd, k)) if dd <= 100.0 * tol => {
                        used[k] = true;
                        lp.push(kept[k]);
                    }
                    _ => return fail(Code::Topology, s.0, dd_or(nx)),
                }
            }
            loops.push(lp);
        }
        if loops.is_empty() {
            return fail(Code::Degenerate, s.0, d);
        }
        let mut wires: Vec<S> = Vec::new();
        for l in &loops {
            wires.push(make_wire(st, l, tol)?);
        }
        if !is_face {
            return if wires.len() == 1 { Ok(wires[0]) } else { st.compound(&wires) };
        }
        // faces: every counter-clockwise loop bounds one, with the clockwise loops inside it
        let area = |st: &Store, l: &Vec<Seg>| dot(newell(&samples(&st.g, &Contour { segs: l.clone(), closed: true }, 16)), n);
        let ar: Vec<f64> = loops.iter().map(|l| area(st, l)).collect();
        let mut faces = Vec::new();
        for (i, l) in loops.iter().enumerate() {
            if ar[i] <= 0.0 {
                continue;
            }
            let mut ws = alloc::vec![wires[i]];
            for (j, h) in loops.iter().enumerate() {
                if ar[j] >= 0.0 {
                    continue;
                }
                let p = h[0].at(&st.g, 0.5).0;
                // the smallest outer loop around the hole holds it
                let around = |k: usize| winding(&st.g, &[Contour { segs: loops[k].clone(), closed: true }], n, p) > 0.5;
                if around(i) && !(0..loops.len()).any(|k| k != i && ar[k] > 0.0 && ar[k] < ar[i] && around(k)) {
                    ws.push(wires[j]);
                }
            }
            let _ = l;
            faces.push(crate::build::planar_face(st, &ws)?);
        }
        if faces.is_empty() {
            return fail(Code::Degenerate, s.0, d);
        }
        if faces.len() == 1 { Ok(faces[0]) } else { st.compound(&faces) }
    })
}

fn dd_or(x: Option<(f64, usize)>) -> f64 {
    x.map_or(-1.0, |x| x.0)
}

/// Wire through pieces that meet end to start (and close).
fn make_wire(st: &mut Store, l: &[Seg], tol: f64) -> R<S> {
    let mut vs: Vec<S> = Vec::new();
    for s in l {
        vs.push(st.vertex(s.p0(&st.g), tol)?);
    }
    let k = l.len();
    let mut es = Vec::new();
    for i in 0..k {
        let (va, vb) = (vs[i], vs[(i + 1) % k]);
        let s = l[i];
        let e = if s.rev { st.edge(s.c, s.t[0], s.t[1], vb, va, tol)?.flip() } else { st.edge(s.c, s.t[0], s.t[1], va, vb, tol)? };
        es.push(e);
    }
    st.wire(&es)
}

/// Open wire through pieces that meet end to start.
fn make_chain(st: &mut Store, l: &[Seg], closed: bool, tol: f64) -> R<S> {
    if closed {
        return make_wire(st, l, tol);
    }
    let mut vs: Vec<S> = Vec::new();
    for s in l {
        vs.push(st.vertex(s.p0(&st.g), tol)?);
    }
    vs.push(st.vertex(l[l.len() - 1].p1(&st.g), tol)?);
    let mut es = Vec::new();
    for (i, s) in l.iter().enumerate() {
        let (va, vb) = (vs[i], vs[i + 1]);
        es.push(if s.rev { st.edge(s.c, s.t[0], s.t[1], vb, va, tol)?.flip() } else { st.edge(s.c, s.t[0], s.t[1], va, vb, tol)? });
    }
    st.wire(&es)
}

// ------------------------------------------------------------------ corners

/// Corner treatment: fillet of radius r, or chamfer of lengths (d1 back along the
/// incoming edge, d2 along the outgoing one).
#[derive(Clone, Copy)]
pub enum Corner {
    Fillet(f64),
    Chamfer(f64, f64),
}

/// Travel fraction on s at arc length l from its start (from its end when `back`).
fn at_length(g: &Geo, s: &Seg, l: f64, back: bool) -> Option<f64> {
    let total = s.len(g);
    if !(l > 0.0) || l >= total {
        return None;
    }
    if let Curve::Line { .. } | Curve::Conic { .. } = g.curves[s.c as usize] {
        if !matches!(g.curves[s.c as usize], Curve::Conic { a, b, .. } if abs(a - b) > 1e-12 * a) {
            // uniform speed
            let u = l / total;
            return Some(if back { 1.0 - u } else { u });
        }
    }
    // cumulative length on a fine sampling, interpolated
    let k = 512;
    let mut acc = alloc::vec![0.0; k + 1];
    let mut q = s.p0(g);
    for i in 1..k + 1 {
        let p = s.at(g, i as f64 / k as f64).0;
        acc[i] = acc[i - 1] + dist(p, q);
        q = p;
    }
    let target = if back { acc[k] - l } else { l };
    let i = acc.iter().position(|x| *x >= target).unwrap_or(k).max(1);
    let f = (target - acc[i - 1]) / (acc[i] - acc[i - 1]).max(1e-300);
    Some((i as f64 - 1.0 + f) / k as f64)
}

/// Corners of a planar wire or face at the given vertices rounded (fillet) or bevelled
/// (chamfer). Returns the same kind of shape.
pub fn corners2d(st: &mut Store, s: S, verts: &[S], how: Corner) -> R<S> {
    st.chk(s, None)?;
    match how {
        Corner::Fillet(r) if !(r > 0.0 && r.is_finite()) => return fail(Code::InvalidArg, NONE, r),
        Corner::Chamfer(a, b) if !(a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite()) => return fail(Code::InvalidArg, NONE, a),
        _ => {}
    }
    let (n, _, ext, cs, is_face) = setup(st, s, None)?;
    let tol = st.tol.lin.max(1e-10 * ext);
    let pts: Vec<V3> = verts.iter().map(|v| st.v[v.i()].p).collect();
    for v in verts {
        st.chk(*v, Some(Kind::Vertex))?;
    }
    st.closed_op(|st| {
        let mut found = 0usize;
        let mut wires = Vec::new();
        for c in &cs {
            let m = c.segs.len();
            // per piece: travel fractions kept [from, to], and what follows it
            let mut keep: Vec<[f64; 2]> = alloc::vec![[0.0, 1.0]; m];
            let mut after: Vec<Option<Seg>> = alloc::vec![None; m];
            let corners = if c.closed { m } else { m - 1 };
            for i in 0..corners {
                let j = (i + 1) % m;
                let (a, b) = (c.segs[i], c.segs[j]);
                let v = a.p1(&st.g);
                if !pts.iter().any(|p| dist(*p, v) <= 1e3 * tol) {
                    continue;
                }
                found += 1;
                let (ta, tb) = (a.at(&st.g, 1.0).1, b.at(&st.g, 0.0).1);
                let turn = dot(cross(ta, tb), n);
                if abs(turn) <= 1e-9 * len(ta) * len(tb) {
                    return fail(Code::InvalidArg, NONE, 0.0); // smooth: no corner here
                }
                let (ua, ub, join) = match how {
                    Corner::Fillet(r) => {
                        // the centre: both pieces offset by r into the corner, crossing
                        let d = if turn > 0.0 { -r } else { r };
                        let oa = offset_seg(&mut st.g, a, n, d, tol)?.ok_or(Error::new(Code::InvalidArg, i as u32, r))?;
                        let ob = offset_seg(&mut st.g, b, n, d, tol)?.ok_or(Error::new(Code::InvalidArg, j as u32, r))?;
                        let ctr = crossings(&st.g, &oa, &ob, tol).into_iter().map(|(u, _)| oa.at(&st.g, u).0).fold(None, |m: Option<V3>, x| if m.map_or(true, |m| dist(x, v) < dist(m, v)) { Some(x) } else { m }).ok_or(Error::new(Code::InvalidArg, i as u32, r))?;
                        let (pa, pb) = (eval::project_curve(&st.g, a.c, a.t[0], a.t[1], ctr).0, eval::project_curve(&st.g, b.c, b.t[0], b.t[1], ctr).0);
                        let (ua, ub) = (a.frac(pa), b.frac(pb));
                        let (qa, qb) = (eval::curve_pt(&st.g, a.c, pa), eval::curve_pt(&st.g, b.c, pb));
                        let arc_ = arc(&mut st.g, ctr, qa, qb, if turn > 0.0 { n } else { scale(n, -1.0) })?.ok_or(Error::new(Code::Degenerate, i as u32, r))?;
                        (ua, ub, arc_)
                    }
                    Corner::Chamfer(d1, d2) => {
                        let ua = at_length(&st.g, &a, d1, true).ok_or(Error::new(Code::InvalidArg, i as u32, d1))?;
                        let ub = at_length(&st.g, &b, d2, false).ok_or(Error::new(Code::InvalidArg, j as u32, d2))?;
                        let (qa, qb) = (a.at(&st.g, ua).0, b.at(&st.g, ub).0);
                        let l = dist(qa, qb);
                        let ln = st.g.line(qa, scale(sub(qb, qa), 1.0 / l.max(1e-300)))?;
                        (ua, ub, Seg { c: ln, t: [0.0, l], rev: false })
                    }
                };
                keep[i][1] = ua;
                keep[j][0] = ub;
                after[i] = Some(join);
            }
            let mut segs = Vec::new();
            for i in 0..m {
                if keep[i][0] >= keep[i][1] - 1e-12 {
                    // the corners' trims meet or cross on this piece: too large
                    return fail(Code::InvalidArg, i as u32, keep[i][1] - keep[i][0]);
                }
                segs.push(c.segs[i].sub(keep[i][0], keep[i][1]));
                if let Some(x) = after[i] {
                    segs.push(x);
                }
            }
            wires.push(make_chain(st, &segs, c.closed, tol)?);
        }
        if found == 0 {
            return fail(Code::InvalidArg, s.0, 0.0);
        }
        if is_face { crate::build::planar_face(st, &wires) } else { Ok(wires[0]) }
    })
}
