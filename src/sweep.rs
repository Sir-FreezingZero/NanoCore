//! Lofts and sweeps, both by skinning: a sequence of compatible section curves (one
//! degree, one knot vector per profile edge, see `fit::compat`) is interpolated along v
//! in homogeneous coordinates, which gives a NURBS surface whose v-iso curves at the
//! section parameters are the sections exactly.
//!
//! * Loft (ThruSections): the user's sections; ruled = degree 1 between neighbours (one
//!   face per span), smooth = one cubic interpolation through all sections. Sections are
//!   aligned (start vertex and direction) and a single closed conic is split to match a
//!   section with several edges (circle to square). Other closed sections with different
//!   numbers of edges are divided at each other's vertices, by length round the loop.
//! * Sweep (pipe): sections are exact images of the profile under the moving frame of the
//!   spine (fixed orientation, Frenet, or guided by a curve with scaling), placed at
//!   stations that are doubled until the interpolated control net is within the
//!   approximation tolerance of the exact sweep at every mid-station. One face per
//!   (profile edge, spine edge). A straight spine (fixed or Frenet) is an exact
//!   extrusion and a circular one (Frenet) an exact revolution. A flat spine's frame keeps
//!   the plane's normal, so it does not turn over where the curve changes its sense. At a
//!   corner a face is swept up to it and on from it, and the gap on the outside is filled
//!   by the outer half of the section, turned about the corner (round corners).

use crate::boolean::{boolean, Op};
use crate::build::{self, bytes, oriented_shell, planar_face};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::fit::{self, Hc};
use crate::geom::{Curve, Surf};
use crate::isect;
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::topo::{backwards, Kind, Store, S};
use crate::xform::Tr;
use alloc::vec::Vec;

/// A wire's edges in the order and sense it runs through them.
fn walked(st: &Store, w: S) -> Vec<S> {
    if w.rev() { backwards(st.kids(w)) } else { st.kids(w).to_vec() }
}

/// Curves of a wire's edges in traversal order, with the edges' tags.
fn wire_hcs(st: &Store, w: S) -> R<(Vec<Hc>, Vec<u32>)> {
    let (mut o, mut tags) = (Vec::new(), Vec::new());
    for e in walked(st, w) {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        let (a, b) = if e.rev() { (ed.t[1], ed.t[0]) } else { (ed.t[0], ed.t[1]) };
        o.push(fit::to_hc(&st.g, ed.c, a, b)?);
        tags.push(ed.tag);
    }
    if o.is_empty() {
        return fail(Code::Degenerate, w.0, 0.0);
    }
    Ok((o, tags))
}

fn closed(hs: &[Hc], tol: f64) -> bool {
    dist(hs[0].point(0.0), hs[hs.len() - 1].point(1.0)) <= tol
}

/// Result of skinning one loop of sections.
struct Skin {
    faces: Vec<S>,
    first: Vec<S>,
    last: Vec<S>,
}

/// Faces through sections secs[k][j] (k along v at parameters v[k], j along the loop).
/// Faces end at the section indices in `breaks` (first 0, last m-1); within a group the
/// sections are interpolated with degree min(dv, count-1).
fn skin(st: &mut Store, secs: &mut [Vec<Hc>], v: &[f64], breaks: &[usize], joints: &[usize], dv: usize, cl: bool) -> R<Skin> {
    let ne = secs[0].len();
    for j in 0..ne {
        let mut col: Vec<Hc> = secs.iter().map(|s| s[j].clone()).collect();
        fit::compat(&mut col)?;
        for (k, c) in col.into_iter().enumerate() {
            secs[k][j] = c;
        }
    }
    let nv = if cl { ne } else { ne + 1 };
    let tol = st.tol.lin;
    // vertices and section edges at the breaks
    let mut ev: Vec<Vec<S>> = Vec::new();
    for &b in breaks {
        let mut vs = Vec::new();
        for j in 0..nv {
            let p = if j < ne { secs[b][j].point(0.0) } else { secs[b][ne - 1].point(1.0) };
            vs.push(st.vertex(p, 0.0)?);
        }
        let mut es = Vec::new();
        for j in 0..ne {
            // a straight section edge is a line (exact: a degree-1 two-point spline is
            // linear in its parameter)
            let h = &secs[b][j];
            let (c, l) = if h.p == 1 && h.n() == 2 && abs(h.cw[3] - 1.0) < 1e-15 && abs(h.cw[7] - 1.0) < 1e-15 && h.kn[1] == 0.0 && h.kn[2] == 1.0 {
                let (a, z) = (h.point(0.0), h.point(1.0));
                (st.g.line(a, sub(z, a))?, dist(a, z))
            } else {
                (h.to_geo(&mut st.g)?, 1.0)
            };
            let e = st.edge(c, 0.0, l, vs[j], vs[(j + 1) % nv], 0.0)?;
            es.push(e);
        }
        ev.push(es);
    }
    let mut faces = Vec::new();
    for g in 0..breaks.len() - 1 {
        let (b0, b1) = (breaks[g], breaks[g + 1]);
        let (v0, v1) = (v[b0], v[b1]);
        // pieces between C0 joints are interpolated separately and joined (knot
        // multiplicity q at a joint)
        let mut cuts = alloc::vec![b0];
        cuts.extend(joints.iter().copied().filter(|&j| j > b0 && j < b1));
        cuts.push(b1);
        let q = cuts.windows(2).map(|w| w[1] - w[0]).min().unwrap().min(dv).max(1);
        let mut surf = Vec::new();
        // side edges per loop vertex: from the surface of edge j (u = 0), or of the last
        // edge (u = 1) for the end of an open loop
        let mut side: Vec<S> = Vec::new();
        for j in 0..ne {
            let n = secs[b0][j].n();
            let (mut kv, mut rows) = (Vec::new(), Vec::new());
            for (pi, w) in cuts.windows(2).enumerate() {
                let mut pts: Vec<f64> = Vec::new();
                for sec in &secs[w[0]..=w[1]] {
                    pts.extend_from_slice(&sec[j].cw);
                }
                let (k, r) = fit::interpolate(&v[w[0]..=w[1]], &pts, 4 * n, q)?;
                if pi == 0 {
                    (kv, rows) = (k, r);
                } else {
                    kv.pop();
                    kv.extend_from_slice(&k[q + 1..]);
                    rows.extend_from_slice(&r[4 * n..]);
                }
            }
            let m = rows.len() / (4 * n);
            let mut cps = alloc::vec![[0.0; 3]; n * m];
            let mut w = alloc::vec![0.0; n * m];
            for r in 0..m {
                for i in 0..n {
                    let h = &rows[(r * n + i) * 4..(r * n + i) * 4 + 4];
                    cps[i * m + r] = [h[0] / h[3], h[1] / h[3], h[2] / h[3]];
                    w[i * m + r] = h[3];
                }
            }
            let rat = w.iter().any(|x| abs(x - w[0]) > 1e-15 * w[0]);
            let hc = &secs[b0][j];
            // a ruled strip between two straight edges in one plane is that plane (a
            // B-spline there would make every later operation treat it as free-form)
            let flat = (hc.p == 1 && n == 2 && m == 2 && !rat)
                .then(|| {
                    let (a, b, c, d) = (cps[0], cps[m], cps[1], cps[m + 1]);
                    let z = unit(cross(sub(b, a), sub(c, a)), 1e-300)?;
                    let size = dist(a, b).max(dist(a, c)).max(dist(a, d));
                    (abs(dot(sub(d, a), z)) <= 1e-12 * size + 0.01 * tol).then(|| Frame::new(a, z, Some(sub(b, a)))).flatten()
                })
                .flatten();
            let s = match flat {
                Some(f) => st.g.plane(f)?,
                None => st.g.nurbs_surf([hc.p as u32, (kv.len() - m - 1) as u32], [n as u32, m as u32], &cps, if rat { Some(&w) } else { None }, &hc.kn, &kv)?,
            };
            let col = |st: &mut Store, i: usize| -> R<u32> {
                if m == 2 && !rat && kv.len() == 4 {
                    // straight side: a line, by length from the bottom
                    let (a, z) = (cps[i * m], cps[i * m + 1]);
                    return st.g.line(a, sub(z, a));
                }
                let ps: Vec<V3> = (0..m).map(|r| cps[i * m + r]).collect();
                let ws: Vec<f64> = (0..m).map(|r| w[i * m + r]).collect();
                st.g.nurbs_curve((kv.len() - m - 1) as u32, &ps, if rat { Some(&ws) } else { None }, &kv)
            };
            // the side edge in control column i, at end `end` of the section edges
            let side_edge = |st: &mut Store, i: usize, end: usize| -> R<S> {
                let c = col(st, i)?;
                // (a line runs by length from the bottom; a spline column by v)
                let r = if matches!(st.g.curves[c as usize], Curve::Line { .. }) { [0.0, dist(cps[i * m], cps[i * m + 1])] } else { [v0, v1] };
                st.edge(c, r[0], r[1], ev[g][j].pick(st, end), ev[g + 1][j].pick(st, end), 0.0)
            };
            side.push(side_edge(st, 0, 0)?);
            if j == ne - 1 && !cl {
                side.push(side_edge(st, n - 1, 1)?);
            }
            surf.push(s);
        }
        for j in 0..ne {
            let s = surf[j];
            let (l0, l1) = (side[j], side[(j + 1) % nv]);
            let (e0, e1) = (ev[g][j], ev[g + 1][j]);
            // pcurves uv = from + x (to - from) over the edge's range: a straight line
            // edge's parameter is its length, a spline edge's the surface's own
            let pc = |st: &mut Store, e: S, from: V2, to: V2| -> R<u32> {
                let ed = st.e[e.i()];
                if matches!(st.g.curves[ed.c as usize], Curve::Line { .. }) {
                    st.g.nurbs_curve2(1, &[from, to], None, &[ed.t[0], ed.t[0], ed.t[1], ed.t[1]])
                } else {
                    let d = [(to[0] - from[0]) / (ed.t[1] - ed.t[0]), (to[1] - from[1]) / (ed.t[1] - ed.t[0])];
                    st.g.line2([from[0] - d[0] * ed.t[0], from[1] - d[1] * ed.t[0]], d)
                }
            };
            if matches!(st.g.surfs[s as usize], Surf::Plane { .. }) {
                let w = st.wire(&[e0, l1, e1.flip(), l0.flip()])?;
                for e in [e0, l1, e1, l0] {
                    crate::build::pcurve_plane(st, e, s)?;
                }
                faces.push(st.face(s, &[w], 0.0)?);
                continue;
            }
            let pb = pc(st, e0, [0.0, v0], [1.0, v0])?;
            let pt = pc(st, e1, [0.0, v1], [1.0, v1])?;
            let pl = pc(st, l0, [0.0, v0], [0.0, v1])?;
            let pr = pc(st, l1, [1.0, v0], [1.0, v1])?;
            st.add_pcurve(e0, s, [pb, NONE])?;
            st.add_pcurve(e1, s, [pt, NONE])?;
            if l0 == l1 {
                st.add_pcurve(l0, s, [pr, pl])?;
            } else {
                st.add_pcurve(l0, s, [pl, NONE])?;
                st.add_pcurve(l1, s, [pr, NONE])?;
            }
            let w = st.wire(&[e0, l1, e1.flip(), l0.flip()])?;
            faces.push(st.face(s, &[w], 0.0)?);
        }
    }
    let first = ev[0].clone();
    let last = ev[ev.len() - 1].clone();
    Ok(Skin { faces, first, last })
}

trait Pick {
    fn pick(&self, st: &Store, k: usize) -> S;
}
impl Pick for S {
    /// Start (k = 0) or end vertex of a forward edge.
    fn pick(&self, st: &Store, k: usize) -> S {
        S::new(Kind::Vertex, st.e[self.i()].v[k])
    }
}

/// Close skinned loops into a solid with planar caps (or a shell when `caps` is false).
fn finish(st: &mut Store, op: u32, mut faces: Vec<S>, caps: &[Vec<Vec<S>>; 2], cap_tags: [u32; 2], want_caps: bool) -> R<S> {
    if want_caps {
        for k in 0..2 {
            let mut ws = Vec::new();
            for es in &caps[k] {
                ws.push(st.wire(es)?);
            }
            let f = planar_face(st, &ws).map_err(|e| Error::new(Code::Unsupported, e.entity(), 7.0))?;
            if cap_tags[k] != NONE {
                let t = st.f[f.i()].tag;
                st.op_rec(op, H::Generated, cap_tags[k], t)?;
            }
            faces.push(f);
        }
        let sh = oriented_shell(st, &mut faces, false)?;
        let so = st.solid(&[sh])?;
        st.op_end(op, so);
        return Ok(so);
    }
    build::orient_faces(st, &mut faces);
    let sh = st.shell(&faces)?;
    st.op_end(op, sh);
    Ok(sh)
}

fn rollback<T>(st: &mut Store, mark: crate::topo::Mark, r: R<T>) -> R<T> {
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}

// ------------------------------------------------------------------ loft

/// Where the curves start.
fn starts(hs: &[Hc]) -> Vec<V3> {
    let mut out = Vec::new();
    for h in hs {
        out.push(h.point(0.0));
    }
    out
}

fn centroid(hs: &[Hc]) -> V3 {
    let mut c = [0.0; 3];
    for h in hs {
        for i in 0..8 {
            c = add(c, h.point(i as f64 / 8.0));
        }
    }
    scale(c, 1.0 / (8 * hs.len()) as f64)
}

/// Loft (ThruSections) through wires. `ruled`: straight between neighbouring sections;
/// `solid`: close with planar caps (the end sections must be closed and planar).
pub fn loft(st: &mut Store, wires: &[S], ruled: bool, solid: bool) -> R<S> {
    if wires.len() < 2 {
        return fail(Code::InvalidArg, NONE, wires.len() as f64);
    }
    for &w in wires {
        st.chk(w, Some(Kind::Wire))?;
    }
    let mark = st.mark();
    let r = loft_run(st, wires, ruled, solid);
    rollback(st, mark, r)
}

/// The curve of a wire that is one whole circle or ellipse, in however many arcs.
fn circle_of(st: &Store, w: S) -> Option<u32> {
    let curve = |e: &S| st.e[e.i()].c;
    let c = curve(st.kids(w).first()?);
    let Curve::Conic { f, a, b } = *st.g.curves.get(c as usize)? else { return None };
    let near = 1e-9 * a;
    let same = |e: &S| {
        matches!(st.g.curves.get(curve(e) as usize), Some(Curve::Conic { f: g, a: p, b: q })
            if dist(f.o, g.o) <= near && abs(p - a) <= near && abs(q - b) <= near && cross_len(&f.z, &g.z) <= 1e-9
                && (abs(a - b) <= near || cross_len(&f.x, &g.x) <= 1e-9))
    };
    st.kids(w).iter().all(same).then_some(c)
}

/// Closed sections with different numbers of edges get the same: each is divided where the
/// others have vertices, as far round the loop. They are taken from the vertex, and in the
/// direction, that lies most like the start of the section with the most edges.
fn divide_alike(secs: &mut [Vec<Hc>], tags: &mut [Vec<u32>]) -> R<()> {
    let model = (0..secs.len()).fold(0, |m, i| if secs[i].len() > secs[m].len() { i } else { m });
    // directions from the middle at a few places round the loop, by length
    let lengths = |s: &[Hc]| {
        let of = |h: &Hc| (0..16).map(|i| dist(h.point(i as f64 / 16.0), h.point((i + 1) as f64 / 16.0))).sum::<f64>();
        let l: Vec<f64> = s.iter().map(of).collect();
        let total: f64 = l.iter().sum();
        let mut at = 0.0;
        // where every edge ends, 0..1
        l.iter().map(|x| { at += x / total; at }).collect::<Vec<f64>>()
    };
    let around = |s: &[Hc]| {
        let (ends, c) = (lengths(s), centroid(s));
        (0..24).map(|i| {
            let x = i as f64 / 24.0;
            let j = ends.iter().position(|e| *e > x).unwrap_or(s.len() - 1);
            let from = if j == 0 { 0.0 } else { ends[j - 1] };
            unit(sub(s[j].point((x - from) / (ends[j] - from)), c), 1e-300).unwrap_or([0.0; 3])
        }).collect::<Vec<V3>>()
    };
    let want = around(&secs[model]);
    for i in (0..secs.len()).filter(|&i| i != model) {
        let mut best = (f64::MAX, secs[i].clone(), tags[i].clone());
        for back in [false, true] {
            let (mut s, mut t) = (secs[i].clone(), tags[i].clone());
            if back {
                s = s.iter().rev().map(|h| h.rev()).collect();
                t.reverse();
            }
            for _ in 0..s.len() {
                let off: f64 = around(&s).iter().zip(&want).map(|(a, b)| dist(*a, *b)).sum();
                if off < best.0 - 1e-9 {
                    best = (off, s.clone(), t.clone());
                }
                s.rotate_left(1);
                t.rotate_left(1);
            }
        }
        (secs[i], tags[i]) = (best.1, best.2);
    }
    let own: Vec<Vec<f64>> = secs.iter().map(|s| lengths(s)).collect();
    let mut cuts: Vec<f64> = own.iter().flatten().copied().collect();
    crate::math::sort_by(&mut cuts, |a, b| a < b);
    cuts.dedup_by(|a, b| abs(*a - *b) < 1e-6);
    for (i, ends) in own.iter().enumerate() {
        let (mut s, mut t) = (Vec::new(), Vec::new());
        let mut from = 0.0;
        for (j, &end) in ends.iter().enumerate() {
            let mut at = 0.0;
            let inside = cuts.iter().filter(|c| **c > from + 1e-6 && **c < end - 1e-6).map(|c| (c - from) / (end - from));
            for x in inside.chain([1.0]) {
                s.push(secs[i][j].trim(at, x)?);
                t.push(tags[i][j]);
                at = x;
            }
            from = end;
        }
        (secs[i], tags[i]) = (s, t);
    }
    Ok(())
}

fn loft_run(st: &mut Store, wires: &[S], ruled: bool, solid: bool) -> R<S> {
    let tol = st.tol.lin * 10.0;
    let mut secs = Vec::new();
    let mut tags = Vec::new();
    for &w in wires {
        let (h, t) = wire_hcs(st, w)?;
        secs.push(h);
        tags.push(t);
    }
    let k = secs.iter().map(|s| s.len()).max().unwrap();
    let cl = closed(&secs[0], tol);
    if secs.iter().any(|s| closed(s, tol) != cl) {
        return fail(Code::InvalidArg, NONE, 1.0);
    }
    if cl && secs.iter().enumerate().any(|(i, s)| s.len() < k && !matches!(circle_of(st, wires[i]), Some(_))) {
        divide_alike(&mut secs, &mut tags)?;
    }
    let k = secs.iter().map(|s| s.len()).max().unwrap();
    // split closed conics (in however many arcs) to the edge count of a reference section
    let ri = secs.iter().position(|s| s.len() == k).unwrap();
    let rv = starts(&secs[ri]);
    let rc = centroid(&secs[ri]);
    for (i, &w) in wires.iter().enumerate() {
        if secs[i].len() == k {
            continue;
        }
        let Some(c) = circle_of(st, w).filter(|_| cl) else { return fail(Code::Unsupported, w.0, 3.0) };
        let Curve::Conic { f, a, b } = st.g.curves[c as usize] else { return fail(Code::Unsupported, w.0, 2.0) };
        let tag = tags[i][0];
        let y = f.y();
        let mut th: Vec<f64> = rv.iter().map(|p| { let d = sub(*p, rc); atan2(dot(d, y) / b, dot(d, f.x) / a) }).collect();
        let mut tot = 0.0;
        for j in 0..k {
            let mut d = th[(j + 1) % k] - th[j];
            d -= TAU * round(d / TAU);
            tot += d;
        }
        let sg = if tot > 0.0 { 1.0 } else { -1.0 };
        for j in 1..k {
            while (th[j] - th[j - 1]) * sg <= 0.0 {
                th[j] += sg * TAU;
            }
        }
        th.push(th[0] + sg * TAU);
        secs[i].clear();
        for j in 0..k {
            secs[i].push(fit::to_hc(&st.g, c, th[j], th[j + 1])?);
        }
        tags[i] = alloc::vec![tag; k];
    }
    if secs.iter().any(|s| s.len() != k) {
        return fail(Code::Unsupported, NONE, 4.0);
    }
    // align closed sections with their predecessor: start edge and direction
    if cl {
        for i in 1..secs.len() {
            let (c0, c1) = (centroid(&secs[i - 1]), centroid(&secs[i]));
            let p0 = starts(&secs[i - 1]);
            let mut best = (f64::MAX, 0usize, false);
            // the section run the other way: curves in reverse order, each reversed
            let back = |v: &[Hc]| {
                let mut out: Vec<Hc> = Vec::new();
                for h in v.iter().rev() {
                    out.push(h.rev());
                }
                out
            };
            for rev in [false, true] {
                let cand = if rev { back(&secs[i]) } else { secs[i].clone() };
                let p1 = starts(&cand);
                for r in 0..k {
                    let mut d = 0.0;
                    for j in 0..k {
                        d += dist(sub(p0[j], c0), sub(p1[(j + r) % k], c1));
                    }
                    if d < best.0 - 1e-12 {
                        best = (d, r, rev);
                    }
                }
            }
            let (_, r, rev) = best;
            if rev {
                secs[i] = back(&secs[i]);
                tags[i].reverse();
            }
            secs[i].rotate_left(r);
            tags[i].rotate_left(r);
        }
    }
    // v by chord length between section centroids
    let mut v = alloc::vec![0.0];
    for i in 1..secs.len() {
        let d = dist(centroid(&secs[i - 1]), centroid(&secs[i])).max(1e-9);
        v.push(v[i - 1] + d);
    }
    let l = v[v.len() - 1];
    v.iter_mut().for_each(|x| *x /= l);
    let m = secs.len();
    let breaks: Vec<usize> = if ruled { (0..m).collect() } else { alloc::vec![0, m - 1] };
    let mut prm = alloc::vec![ruled as u8 as f64, solid as u8 as f64];
    for w in wires {
        prm.push(w.0 as f64);
    }
    let op = st.op_begin(3, &bytes(&prm), wires);
    let sk = skin(st, &mut secs, &v, &breaks, &[], if ruled { 1 } else { 3 }, cl)?;
    // lineage: each face from its first section's edge; section edges from their edges
    for (i, f) in sk.faces.iter().enumerate() {
        let b = st.tag(*f);
        st.op_rec(op, H::Generated, tags[0][i % k], b)?;
    }
    for (es, ts) in [(&sk.first, &tags[0]), (&sk.last, &tags[m - 1])] {
        for (j, e) in es.iter().enumerate() {
            let b = st.tag(*e);
            st.op_rec(op, H::Generated, ts[j], b)?;
        }
    }
    finish(st, op, sk.faces, &[alloc::vec![sk.first], alloc::vec![sk.last]], [NONE, NONE], solid && cl)
}

// ------------------------------------------------------------------ sweep

/// Orientation of the profile along the spine.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode {
    /// The profile keeps its orientation (translated only).
    Fixed,
    /// The profile follows the spine's Frenet frame (continued unchanged along straight
    /// edges, matched at the start of every curved edge so the frame stays continuous).
    Frenet,
    /// The profile's normal follows the spine tangent and a profile direction points at
    /// the guide curve; the profile is scaled with the distance to the guide.
    Guide(S),
}

struct Spine {
    /// curve, parameter at x = 0 and x = 1
    es: Vec<(u32, f64, f64)>,
}

impl Spine {
    fn eval(&self, st: &Store, e: usize, x: f64) -> (V3, V3, V3) {
        let (c, a, b) = self.es[e];
        let d = eval::curve(&st.g, c, a + (b - a) * x);
        (d.p, scale(d.d1, b - a), scale(d.d2, (b - a) * (b - a)))
    }
    fn line(&self, st: &Store, e: usize) -> bool {
        matches!(st.g.curves[self.es[e].0 as usize], Curve::Line { .. })
    }
}

/// Moving frame: rows T, N, B and a scale factor.
type Fr = ([V3; 3], f64);

struct Framer {
    mode: Mode,
    /// per spine edge: Frenet twist correction (cos, sin) or the carried normal for lines
    corr: Vec<(f64, f64, V3)>,
    guide: Vec<(u32, f64, f64)>,
    gprev: (usize, f64),
    r0: f64,
    /// normal of the plane the spine lies in
    flat: Option<V3>,
}

/// Normal of the plane a spine lies in, if it is flat and not straight.
fn plane_of(st: &Store, sp: &Spine) -> Option<V3> {
    let p0 = sp.eval(st, 0, 0.0).0;
    let at: Vec<(V3, V3)> = (0..sp.es.len()).flat_map(|e| crate::math::spread(0.0, 1.0, 16).into_iter().map(move |x| (e, x))).map(|(e, x)| sp.eval(st, e, x)).map(|q| (sub(q.0, p0), q.1)).collect();
    let far = at.iter().fold(0.0, |m, q| max(m, len(q.0)));
    let t0 = unit(at[0].1, 1e-300)?;
    let mut n = [0.0; 3];
    for q in &at {
        let c = cross(t0, unit(q.1, 1e-300)?);
        n = if len(c) > len(n) { c } else { n };
    }
    let n = unit(n, 1e-6)?;
    at.iter().all(|q| abs(dot(q.0, n)) <= 1e-9 * far && abs(dot(q.1, n)) <= 1e-9 * len(q.1)).then_some(n)
}

fn frenet(p1: V3, p2: V3) -> Option<[V3; 3]> {
    let t = unit(p1, 1e-300)?;
    let b = unit(cross(p1, p2), 1e-9 * dot(p1, p1))?;
    Some([t, cross(b, t), b])
}

impl Framer {
    fn new(st: &Store, sp: &Spine, mode: Mode) -> R<Framer> {
        let mut fr = Framer { mode, corr: Vec::new(), guide: Vec::new(), gprev: (0, f64::NAN), r0: 0.0, flat: None };
        match mode {
            Mode::Frenet if plane_of(st, sp).is_some() => fr.flat = plane_of(st, sp),
            Mode::Frenet => {
                // initial normal: Frenet normal of the first curved edge (carried back over
                // leading straight edges), else any perpendicular
                let n = sp.es.len();
                let mut nrm = None;
                for e in 0..n {
                    if !sp.line(st, e) {
                        let (_, p1, p2) = sp.eval(st, e, 0.0);
                        nrm = Some(frenet(p1, p2).ok_or(Error::new(Code::Degenerate, NONE, 20.0))?[1]);
                        break;
                    }
                }
                let t0 = unit(sp.eval(st, 0, 0.0).1, 1e-300).ok_or(Error::new(Code::Degenerate, NONE, 21.0))?;
                let mut carried = nrm.unwrap_or(perp(t0));
                for e in 0..n {
                    let (_, p1, p2) = sp.eval(st, e, 0.0);
                    let t = unit(p1, 1e-300).ok_or(Error::new(Code::Degenerate, NONE, 22.0))?;
                    let cn = square_part(&carried, &t, 1e-9).ok_or(Error::new(Code::Degenerate, NONE, 23.0))?;
                    if sp.line(st, e) {
                        fr.corr.push((1.0, 0.0, cn));
                    } else {
                        let f = frenet(p1, p2).ok_or(Error::new(Code::Degenerate, NONE, 24.0))?;
                        fr.corr.push((dot(cn, f[1]), dot(cn, f[2]), cn));
                    }
                    let end = fr.frame(st, sp, e, 1.0)?;
                    carried = end.0[1];
                }
            }
            Mode::Guide(g) => {
                for &e in &st.explore(g, Kind::Edge) {
                    let ed = st.e[e.i()];
                    fr.guide.push((ed.c, ed.t[0], ed.t[1]));
                }
                if fr.guide.is_empty() {
                    return fail(Code::InvalidArg, g.0, 0.0);
                }
                let f0 = fr.frame(st, sp, 0, 0.0)?;
                fr.r0 = f0.1;
            }
            Mode::Fixed => {}
        }
        Ok(fr)
    }
    /// Frame at (edge, x); for guides, the stations must be visited in order.
    fn frame(&mut self, st: &Store, sp: &Spine, e: usize, x: f64) -> R<Fr> {
        let (p, p1, p2) = sp.eval(st, e, x);
        let t = unit(p1, 1e-300).ok_or(Error::new(Code::Degenerate, NONE, 25.0))?;
        match self.mode {
            Mode::Fixed => Ok(([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], 1.0)),
            Mode::Frenet if self.flat.is_some() => {
                let b = self.flat.unwrap();
                Ok(([t, cross(b, t), b], 1.0))
            }
            Mode::Frenet => {
                let (c, s, cn) = self.corr[e];
                if sp.line(st, e) {
                    return Ok(([t, cn, cross(t, cn)], 1.0));
                }
                let f = frenet(p1, p2).ok_or(Error::new(Code::Degenerate, NONE, 26.0))?;
                let n = add(scale(f[1], c), scale(f[2], s));
                Ok(([t, n, cross(t, n)], 1.0))
            }
            Mode::Guide(_) => {
                // guide point in the normal plane, nearest (in parameter) to the last one
                let mut best: Option<(f64, usize, f64, V3)> = None;
                for (gi, &(c, a, b)) in self.guide.iter().enumerate() {
                    let mut h = |u: f64| dot(sub(eval::curve_pt(&st.g, c, u), p), t);
                    for (u, _) in isect::roots(&mut h, a, b, 64, 1e-12) {
                        let q = eval::curve_pt(&st.g, c, u);
                        let key = if self.gprev.1.is_nan() { dist(q, p) } else { abs(u - self.gprev.1) + if gi == self.gprev.0 { 0.0 } else { 1e9 } };
                        if best.map_or(true, |b| key < b.0) {
                            best = Some((key, gi, u, q));
                        }
                    }
                }
                let (_, gi, u, q) = best.ok_or(Error::new(Code::Geometry, NONE, 27.0))?;
                self.gprev = (gi, u);
                let r = sub(q, p);
                let n = unit(r, 1e-12).ok_or(Error::new(Code::Degenerate, NONE, 28.0))?;
                let k = if self.r0 > 0.0 { len(r) / self.r0 } else { len(r) };
                Ok(([t, n, cross(t, n)], k))
            }
        }
    }
}

/// Section transform: x -> P + k R (x - P0), R = F F0^T.
fn section_map(f0: &Fr, p0: V3, f: &Fr, p: V3) -> impl Fn(V3) -> V3 {
    let (a, b) = (f0.0, f.0);
    let k = f.1 / f0.1;
    move |x: V3| {
        let d = sub(x, p0);
        let l = [dot(d, a[0]), dot(d, a[1]), dot(d, a[2])];
        add(p, scale(add(add(scale(b[0], l[0]), scale(b[1], l[1])), scale(b[2], l[2])), k))
    }
}

/// Sweep a profile (planar face -> solid; wire -> shell) along a spine wire.
pub fn sweep(st: &mut Store, prof: S, spine: S, mode: Mode) -> R<S> {
    st.chk(prof, None)?;
    st.chk(spine, None)?;
    if let Mode::Guide(g) = mode {
        st.chk(g, None)?;
    }
    if !matches!(prof.kind(), Kind::Face | Kind::Wire) || !matches!(spine.kind(), Kind::Wire | Kind::Edge) {
        return fail(Code::WrongKind, prof.0, 0.0);
    }
    let mark = st.mark();
    let r = sweep_run(st, prof, spine, mode);
    rollback(st, mark, r)
}

fn sweep_run(st: &mut Store, prof: S, spine: S, mode: Mode) -> R<S> {
    let uses = if spine.kind() == Kind::Edge { alloc::vec![spine] } else { walked(st, spine) };
    let mut sp = Spine { es: Vec::new() };
    for e in uses {
        let ed = st.e[e.i()];
        if ed.c != NONE {
            sp.es.push((ed.c, ed.t[e.rev() as usize], ed.t[!e.rev() as usize]));
        }
    }
    if sp.es.is_empty() {
        return fail(Code::Degenerate, spine.0, 0.0);
    }
    if prof.kind() == Kind::Face && mode == Mode::Frenet {
        let turns = |i: &usize| {
            let (a, b) = (unit(sp.eval(st, i - 1, 1.0).1, 1e-300), unit(sp.eval(st, *i, 0.0).1, 1e-300));
            matches!((a, b), (Some(a), Some(b)) if dist(a, b) > SMOOTH)
        };
        let corners: Vec<usize> = (1..sp.es.len()).filter(turns).collect();
        if !corners.is_empty() {
            return round_corners(st, prof, sp, &corners);
        }
    }
    sweep_smooth(st, prof, spine, sp, mode)
}

/// Directions of neighbouring spine edges this far apart (radians) still go on smoothly.
const SMOOTH: f64 = 0.01;

/// A face along a spine that has corners (at the starts of these edges).
fn round_corners(st: &mut Store, prof: S, sp: Spine, corners: &[usize]) -> R<S> {
    let op = st.op_begin(4, &bytes(&[prof.0 as f64, 3.0]), &[prof]);
    let mut parts: Vec<S> = Vec::new();
    let (mut face, mut from) = (prof, 0);
    for &to in corners.iter().chain([&sp.es.len()]) {
        let run = Spine { es: sp.es[from..to].to_vec() };
        let last = run.es.len() - 1;
        let mut fr = Framer::new(st, &run, Mode::Frenet)?;
        let (a, b) = (fr.frame(st, &run, 0, 0.0)?, fr.frame(st, &run, last, 1.0)?);
        let (pa, pb) = (run.eval(st, 0, 0.0).0, run.eval(st, last, 1.0).0);
        parts.push(sweep_smooth(st, face, NO_SPINE, run, Mode::Frenet)?);
        if to < sp.es.len() {
            // the section at the corner, square to the spine there, and square to it after
            let end = crate::xform::shape(st, face, &Tr::between(&a.0, pa, &b.0, pb))?;
            let (t1, t2) = (b.0[0], unit(sp.eval(st, to, 0.0).1, 1e-300).unwrap_or(b.0[0]));
            let ax = unit(cross(t1, t2), 1e-9).ok_or(Error::new(Code::Degenerate, prof.0, 30.0))?;
            let ang = atan2(dot(cross(t1, t2), ax), dot(t1, t2));
            // its half on the outside: away from where the spine turns to
            let bx = mass::bbox(st, end)?;
            let size = 2.0 * (dist([bx[0], bx[1], bx[2]], [bx[3], bx[4], bx[5]]) + dist(pb, [bx[0], bx[1], bx[2]]));
            let out = cross(t1, ax);
            let o = madd(madd(pb, ax, -size), t1, size);
            let half = build::make_box(st, Frame { o, x: ax, z: out }, 2.0 * size, 2.0 * size, size)?;
            // (cut from a slab under the section: its faces in the section's plane)
            let slab = build::extrude(st, end, scale(t1, -0.1 * size))?;
            let outer = boolean(st, Op::Common, &[slab, half], 0.0)?;
            for f in st.explore(outer, Kind::Face) {
                if matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: p } if cross_len(&p.z, &t1) < 1e-9 && abs(dot(sub(p.o, pb), t1)) < 10.0 * st.tol.lin) {
                    parts.push(build::revolve(st, f, pb, ax, ang)?);
                }
            }
            face = crate::xform::shape(st, end, &Tr::rotate(pb, ax, ang))?;
        }
        from = to;
    }
    let mut all = parts[0];
    for p in &parts[1..] {
        all = boolean(st, Op::Fuse, &[all, *p], 0.0)?;
    }
    let all = crate::heal::unify(st, all)?;
    st.op_end(op, all);
    Ok(all)
}

/// Stands for the spine where only a stretch of it is swept.
const NO_SPINE: S = S(NONE);

fn sweep_smooth(st: &mut Store, prof: S, spine: S, sp: Spine, mode: Mode) -> R<S> {
    // exact fast paths for a face swept along one line (fixed/Frenet) or arc (Frenet)
    if prof.kind() == Kind::Face && sp.es.len() == 1 {
        let (c, a, b) = sp.es[0];
        match (st.g.curves[c as usize], mode) {
            (Curve::Line { d, .. }, Mode::Fixed | Mode::Frenet) => return build::extrude(st, prof, scale(d, b - a)),
            (Curve::Conic { f, a: ra, b: rb }, Mode::Frenet) if ra == rb && abs(b - a) <= TAU => {
                let m = st.mark();
                let ax = if b > a { f.z } else { scale(f.z, -1.0) };
                match build::revolve(st, prof, f.o, ax, abs(b - a)) {
                    Ok(s) => return Ok(s),
                    Err(_) => {
                        let _ = st.rollback(m);
                    }
                }
            }
            _ => {}
        }
    }
    let wires: Vec<S> = if prof.kind() == Kind::Face { st.kids(prof).to_vec() } else { alloc::vec![prof] };
    let mut loops = Vec::new();
    let mut all_tags = Vec::new();
    for &w in &wires {
        let (h, t) = wire_hcs(st, w)?;
        loops.push(h);
        all_tags.push(t);
    }
    let tol = st.tol.approx * 0.5;
    let mut fr = Framer::new(st, &sp, mode)?;
    let p0 = sp.eval(st, 0, 0.0).0;
    let f0 = fr.frame(st, &sp, 0, 0.0)?;
    fr.gprev = (0, f64::NAN);
    let _ = fr.frame(st, &sp, 0, 0.0)?;
    // stations per spine edge, doubled until mid-stations agree with the exact sweep
    let mut ncp = 0;
    for l in &loops {
        l.iter().for_each(|h| ncp += h.n());
    }
    let mut xs_all: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    for e in 0..sp.es.len() {
        // base partition at the spine curve's knots (its frame is only piecewise smooth)
        let (c, a, b) = sp.es[e];
        let mut mid = Vec::new();
        if let Curve::Nurbs(h) = st.g.curves[c as usize] {
            let (o, k) = h.knots_u();
            for &kv in &st.g.reals[o..o + k] {
                let x = (kv - a) / (b - a);
                if x > 1e-9 && x < 1.0 - 1e-9 && mid.iter().all(|y: &f64| abs(y - x) > 1e-9) {
                    mid.push(x);
                }
            }
        }
        if b < a {
            mid.reverse();
        }
        let mut base = alloc::vec![0.0];
        base.extend(mid);
        base.push(1.0);
        // each base interval is fitted on its own (C0 joints at the knots) and refined
        // until its mid-stations agree with the exact sweep
        let mut xs_e = alloc::vec![0.0];
        let mut jx = Vec::new();
        for (wi, w) in base.windows(2).enumerate() {
            let mut n = if sp.line(st, e) && !matches!(mode, Mode::Guide(_)) { 1 } else if base.len() > 2 { 3 } else { 4 };
            loop {
                let xs: Vec<f64> = crate::math::spread(w[0], w[1], 2 * n);
                let gsave = fr.gprev;
                let mut pts = Vec::new(); // stations (even) and mid-stations (odd)
                for &x in &xs {
                    let f = fr.frame(st, &sp, e, x)?;
                    let p = sp.eval(st, e, x).0;
                    let map = section_map(&f0, p0, &f, p);
                    let mut q = Vec::with_capacity(3 * ncp);
                    for l in &loops {
                        for h in l {
                            for i in 0..h.n() {
                                q.extend_from_slice(&map(h.cp(i).0));
                            }
                        }
                    }
                    pts.push(q);
                }
                let (mut st_t, mut st_p): (Vec<f64>, Vec<f64>) = Default::default();
                for i in (0..xs.len()).step_by(2) {
                    st_t.push(xs[i]);
                    st_p.extend_from_slice(&pts[i]);
                }
                let (kn, c) = fit::interpolate(&st_t, &st_p, 3 * ncp, 3)?;
                let pd = kn.len() - c.len() / (3 * ncp) - 1;
                let mut err: f64 = 0.0;
                let mut buf = alloc::vec![0.0; 3 * ncp];
                for i in (1..xs.len()).step_by(2) {
                    fit::value(&kn, pd, &c, 3 * ncp, xs[i], &mut buf);
                    for j in 0..ncp {
                        err = err.max(dist([buf[3 * j], buf[3 * j + 1], buf[3 * j + 2]], [pts[i][3 * j], pts[i][3 * j + 1], pts[i][3 * j + 2]]));
                    }
                }
                if err <= tol || n >= 256 {
                    if err > tol * 100.0 {
                        return fail(Code::Geometry, NONE, err);
                    }
                    if wi > 0 {
                        jx.push(w[0]);
                    }
                    xs_e.extend_from_slice(&st_t[1..]);
                    break;
                }
                fr.gprev = gsave;
                n *= 2;
            }
        }
        xs_all.push((xs_e, jx));
    }
    // sections (shared at spine-edge joints), v = edge index + x
    let mut fr = Framer::new(st, &sp, mode)?;
    let _ = fr.frame(st, &sp, 0, 0.0)?;
    let mut v = Vec::new();
    let mut maps_at: Vec<(usize, f64)> = Vec::new();
    let mut breaks = alloc::vec![0usize];
    let mut joints = Vec::new();
    for (e, (xs, jx)) in xs_all.iter().enumerate() {
        for (i, &x) in xs.iter().enumerate() {
            if e > 0 && i == 0 {
                continue;
            }
            if jx.iter().any(|j| *j == x) {
                joints.push(v.len());
            }
            v.push(e as f64 + x);
            maps_at.push((e, x));
        }
        breaks.push(v.len() - 1);
    }
    let mut prm = alloc::vec![match mode { Mode::Fixed => 0.0, Mode::Frenet => 1.0, Mode::Guide(g) => 2.0 + g.0 as f64 }];
    prm.push(prof.0 as f64);
    prm.push(spine.0 as f64);
    let op = if spine == NO_SPINE { st.op_begin(4, &bytes(&prm), &[prof]) } else { st.op_begin(4, &bytes(&prm), &[prof, spine]) };
    let mut faces = Vec::new();
    let mut caps: [Vec<Vec<S>>; 2] = [Vec::new(), Vec::new()];
    let mut secs_per_loop: Vec<Vec<Vec<Hc>>> = alloc::vec![Vec::new(); loops.len()];
    for &(e, x) in &maps_at {
        let f = fr.frame(st, &sp, e, x)?;
        let p = sp.eval(st, e, x).0;
        let map = section_map(&f0, p0, &f, p);
        for (li, l) in loops.iter().enumerate() {
            secs_per_loop[li].push(l.iter().map(|h| h.map(&map)).collect());
        }
    }
    let ctol = st.tol.lin * 10.0;
    for (li, mut secs) in secs_per_loop.into_iter().enumerate() {
        let cl = closed(&loops[li], ctol);
        let sk = skin(st, &mut secs, &v, &breaks, &joints, 3, cl)?;
        let k = loops[li].len();
        for (i, f) in sk.faces.iter().enumerate() {
            let (a, b) = (all_tags[li][i % k], st.f[f.i()].tag);
            st.op_rec(op, H::Generated, a, b)?;
        }
        faces.extend(sk.faces);
        caps[0].push(sk.first);
        caps[1].push(sk.last);
    }
    let want = prof.kind() == Kind::Face;
    let pt = if want { st.f[prof.i()].tag } else { NONE };
    finish(st, op, faces, &caps, [pt, pt], want)
}
