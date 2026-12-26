//! Shape healing: sewing (BRepBuilderAPI_Sewing) and wire gap fixing (ShapeFix_Wire).
//! Orientation fixing is `build::orient_faces` / `build::oriented_shell`.
//!
//! Sewing: vertices of all faces within the tolerance merge (the kept vertex's tolerance
//! grows to cover them); edges with the same merged end vertices whose midpoints agree
//! within the tolerance merge into one; faces are rebuilt on the merged edges (pcurves of
//! a merged edge are computed on each face's surface and lifted onto the original's);
//! faces connected by edges with exactly two uses form shells, closed shells become
//! outward solids. An edge another ends inside (a T-junction) is split there first.
//!
//! Gap fixing: loose edges are chained greedily (reversed where needed); a gap up to the
//! tolerance is closed by moving the next edge onto the previous edge's vertex (raising
//! its tolerance), a gap up to `max_gap` is bridged by a line edge, larger gaps fail.

use crate::build;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::Curve;
use crate::mass;
use crate::math::*;
use crate::topo::{backwards, used_pcurve, Edge, IdMap, Kind, Store, S};
use alloc::vec::Vec;

mod edges;
mod sew;
pub use edges::join_edges;
use sew::sew_faces;

fn raise(st: &mut Store, v: u32, d: f64) {
    crate::pcurve::raise_vtol(st, S::new(Kind::Vertex, v), d);
}

/// Sew the faces of `shapes` (faces, shells, solids or compounds) within `tol`.
pub fn sew(st: &mut Store, shapes: &[S], tol: f64) -> R<S> {
    if shapes.is_empty() || !(tol > 0.0) {
        return fail(Code::InvalidArg, NONE, tol);
    }
    let mut faces: Vec<S> = Vec::new();
    for &s in shapes {
        st.chk(s, None)?;
        if s.kind() == Kind::Face {
            faces.push(s);
        } else {
            faces.extend(mass::face_uses(st, s));
        }
    }
    if faces.is_empty() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    let mark = st.mark();
    let r = sew_faces(st, &faces, tol);
    if r.is_err() {
        let _ = st.rollback(mark);
    }
    r
}

/// Whether s is good solids and nothing else.
pub(crate) fn sound(st: &Store, s: S) -> bool {
    let mut n = 0;
    for &x in &st.explore(s, Kind::Solid) {
        if !crate::valid::check(st, x).ok() {
            return false;
        }
        n += st.explore(x, Kind::Face).len();
    }
    n > 0 && n == st.explore(s, Kind::Face).len()
}

/// An import with its faces joined where they meet: loose faces that close become solids, and
/// solids with gaps between their faces are closed. Nothing is made up: faces that do not
/// close stay as they were read, and so does everything else.
pub fn joined(st: &mut Store, s: S) -> R<S> {
    let solids = st.explore(s, Kind::Solid);
    let mut theirs = IdMap::new(64);
    let mut out = Vec::new();
    let mut changed = false;
    for &x in &solids {
        let faces = mass::face_uses(st, x);
        for f in &faces {
            theirs.insert(f.idx(), 0);
        }
        let closed = if st.check(x).free_edges == 0 { None } else { join(st, &faces)? };
        match closed {
            Some((new, rest)) if rest.is_empty() => {
                out.extend(new);
                changed = true;
            }
            _ => out.push(x),
        }
    }
    let loose: Vec<S> = mass::face_uses(st, s).into_iter().filter(|f| theirs.get(f.idx()).is_none()).collect();
    if !loose.is_empty() {
        match join(st, &loose)? {
            Some((new, rest)) => {
                out.extend(new);
                out.extend(rest);
                changed = true;
            }
            None => out.extend(loose),
        }
    }
    match (changed, out.len()) {
        (false, _) => Ok(s),
        (_, 1) => Ok(out[0]),
        _ => st.compound(&out),
    }
}

/// Faces sewn with growing tolerance until they close: the solids and the faces left over, at
/// the tolerance that leaves the fewest; None if no solid comes of them.
fn join(st: &mut Store, faces: &[S]) -> R<Option<(Vec<S>, Vec<S>)>> {
    let whole = faces.iter().try_fold(NO_BOX, |b, f| mass::bbox(st, *f).map(|c| core::array::from_fn(|k| if k < 3 { min(b[k], c[k]) } else { max(b[k], c[k]) })))?;
    // (a gap that is large for the part is no gap but a missing face)
    let most = min(0.05, diagonal(&whole) / 2000.0);
    let start = st.mark();
    let mut fewest = faces.len();
    let mut best = 0.0;
    let mut t = 1e-5;
    // which tolerance is best, then that one again: a sewing leaves widened tolerances behind
    while t <= most && fewest > 0 {
        if let Ok(r) = sew(st, faces, t) {
            let left = solids_and_rest(st, r).1.len();
            if left < fewest {
                (fewest, best) = (left, t);
            }
        }
        st.rollback(start)?;
        t *= 10.0;
    }
    if best == 0.0 {
        return Ok(None);
    }
    let r = sew(st, faces, best)?;
    let (solids, rest) = solids_and_rest(st, r);
    Ok(Some((hollowed(st, solids)?, rest)))
}

/// Solids made of loose faces, those that lie in the material of another as its hollows: two
/// parts cannot be in one place.
fn hollowed(st: &mut Store, solids: Vec<S>) -> R<Vec<S>> {
    let mut by_size = Vec::new();
    for x in solids {
        by_size.push((diagonal(&mass::bbox(st, x)?), x));
    }
    sort_by(&mut by_size, |a, b| a.0 > b.0);
    let mut out: Vec<S> = Vec::new();
    for (_, x) in by_size {
        let mut host = None;
        if let Some(v) = st.explore(x, Kind::Vertex).first() {
            let p = st.v[v.i()].p;
            for (i, o) in out.iter().enumerate() {
                if crate::boolean::classify(st, *o, p, st.tol.lin)? == 1 {
                    host = Some(i);
                }
            }
        }
        match host {
            Some(i) => {
                let mut shells = st.kids(out[i]).to_vec();
                shells.extend(crate::topo::flipped(st.kids(x)));
                out[i] = st.solid(&shells)?;
            }
            None => out.push(x),
        }
    }
    Ok(out)
}

/// The good solids of a shape, and its faces that are in none of them.
fn solids_and_rest(st: &Store, s: S) -> (Vec<S>, Vec<S>) {
    let solids: Vec<S> = st.explore(s, Kind::Solid).into_iter().filter(|x| st.check(*x).free_edges == 0).collect();
    let mut theirs = IdMap::new(64);
    for x in &solids {
        for f in st.explore(*x, Kind::Face) {
            theirs.insert(f.idx(), 0);
        }
    }
    let rest = mass::face_uses(st, s).into_iter().filter(|f| theirs.get(f.idx()).is_none()).collect();
    (solids, rest)
}

/// A damaged import made into solids (ShapeFix + sewing): its faces sewn, with growing
/// tolerance up to `tol`, until they close; flat openings that no sewing closes are capped.
/// The shape itself when it is sound; the best sewn state when nothing closes it.
pub fn repair(st: &mut Store, s: S, tol: f64) -> R<S> {
    st.chk(s, None)?;
    if sound(st, s) {
        return Ok(s);
    }
    // sewn at each tolerance first, and only then capped: an opening that a wider
    // tolerance closes is no missing face
    // (sewing widens the tolerances of the faces' own edges and vertices: capping starts
    // from what they were)
    // (of the vertices, then of the edges; there may be more of both when they are put back)
    let tols = |st: &Store| {
        let (mut v, mut e) = (Vec::new(), Vec::new());
        st.v.iter().for_each(|x| v.push(x.tol));
        st.e.iter().for_each(|x| e.push(x.tol));
        (v, e)
    };
    let reset = |st: &mut Store, (v, e): &(Vec<f64>, Vec<f64>)| {
        for i in 0..v.len().min(st.v.len()) {
            st.v[i].tol = v[i];
        }
        for i in 0..e.len().min(st.e.len()) {
            st.e[i].tol = e[i];
        }
    };
    let was = tols(st);
    let mut sewn = was.clone();
    let mut last = fail(Code::NotClosed, s.0, 0.0);
    for capped in [false, true] {
        if capped {
            sewn = tols(st);
        }
        let mut t = min(tol, 1e-4);
        loop {
            let mark = st.mark();
            if capped {
                reset(st, &was);
            }
            let r = sew(st, &[s], t).and_then(|r| if capped { cap(st, r, t) } else { Ok(r) });
            match r {
                Ok(r) if sound(st, r) => return Ok(r),
                Ok(r) if !capped => last = Ok(r),
                r => {
                    st.rollback(mark)?;
                    if last.is_err() && r.is_err() {
                        last = r;
                    }
                }
            }
            if t >= tol {
                break;
            }
            t = min(tol, 10.0 * t);
        }
    }
    reset(st, &sewn);
    last
}

/// The openings of sewn faces closed, by the surface each most likely lost:
/// * a circle and another run on the cylinder through it: that cylinder (a branch);
/// * two circles round one axis (likelier the ends of one face than two missing caps, which
///   would plug a hole): the arc between them tangent to both neighbours turned about the
///   axis (a fillet), else the straight line (a hole's wall, a chamfer);
/// * a circle ending a fillet: the sphere tangent to it there;
/// * a run in a plane: a flat face;
/// * a run on a cylinder, sphere, cone or torus: that surface;
/// * the one opening left: the least-bending face, tangent all round where the faces about
///   it meet smoothly.
fn cap(st: &mut Store, s: S, tol: f64) -> R<S> {
    let mut faces = mass::face_uses(st, s);
    let mut uses: Vec<u32> = Vec::new();
    for f in &faces {
        st.each_use(*f, &mut |e| {
            if st.e[e.i()].c != NONE {
                uses.push(e.idx());
            }
        });
    }
    sort_by(&mut uses, |a, b| a < b);
    let once = which(uses.len(), &mut |i| (i == 0 || uses[i - 1] != uses[i]) && uses.get(i + 1) != Some(&uses[i]));
    let free: Vec<S> = once.into_iter().map(|i| S::new(Kind::Edge, uses[i])).collect();
    let n = faces.len();
    // each open edge's face, and the edge as that face uses it
    let mut near: Vec<(S, S)> = Vec::new();
    for f in &faces {
        for w in st.kids(f.fwd()) {
            for e in st.kids(*w) {
                if free.contains(&e.fwd()) {
                    near.push((*e, *f));
                }
            }
        }
    }
    let runs = build::runs_of(st, free)?;
    let mut round: Vec<Ring> = Vec::new();
    for (i, w) in runs.iter().enumerate() {
        let es = st.kids(*w);
        let ed = st.e[es[0].i()];
        if let (1, Curve::Conic { f, a, b }) = (es.len(), st.g.curves[ed.c as usize]) {
            if ed.v[0] == ed.v[1] && abs(a - b) <= tol {
                let Some(&(e, face)) = near.iter().find(|x| x.0.idx() == es[0].idx()) else { continue };
                let p = st.v[ed.v[0] as usize].p;
                // the way on from the face over the edge, as (outwards, along the axis)
                let on = crate::fill::normal_at(st, face, e, ed.t[0]).map_or([0.0; 2], |nm| {
                    let d = eval::curve(&st.g, ed.c, ed.t[0]).d1;
                    let t = cross(scale(d, if e.rev() { -1.0 / a } else { 1.0 / a }), nm);
                    [dot(t, sub(p, f.o)) / a, dot(t, f.z)]
                });
                round.push(Ring { run: i, f, a, p, on, face });
            }
        }
    }
    let mut done = alloc::vec![false; runs.len()];
    for r in &round {
        for j in 0..runs.len() {
            if done[r.run] || done[j] || round.iter().any(|q| q.run == j) {
                continue;
            }
            let mark = st.mark();
            match branch(st, r, runs[j], tol) {
                Ok(f) => {
                    faces.push(f);
                    done[r.run] = true;
                    done[j] = true;
                }
                Err(_) => st.rollback(mark)?,
            }
        }
    }
    for i in 0..round.len() {
        // the nearest circle on the same axis
        let r = &round[i];
        let mut best: Option<(f64, usize)> = None;
        for (j, q) in round.iter().enumerate() {
            let d = sub(q.f.o, r.f.o);
            let h = dot(d, r.f.z);
            if j != i && !done[r.run] && !done[q.run] && abs(h) > tol && cross_len(&d, &r.f.z) <= 2.0 * tol && abs(dot(r.f.z, q.f.z)) > 1.0 - 1e-6 && best.map_or(true, |b| abs(h) < b.0) {
                best = Some((abs(h), j));
            }
        }
        let x = toward(&r.f.o, &r.p).unwrap_or(r.f.x);
        let z = r.f.z;
        let on = |r: &Ring, k: f64| add(scale(x, r.on[0]), scale(z, k * r.on[1]));
        let t = on(r, 1.0);
        let arc = |st: &mut Store, m: V3, e: V3| {
            let vs = st.vertices(&[r.p, e])?;
            build::arc3(st, vs[0], m, vs[1])
        };
        let l = if let Some((_, j)) = best {
            let q = &round[j];
            let e = madd(q.f.o, x, q.a);
            let c = toward(&r.p, &e).unwrap_or(x);
            let ct = dot(c, t);
            // the arc that leaves along t, arriving against the other face's way on
            let arr = madd(scale(t, -1.0), c, 2.0 * ct);
            done[r.run] = true;
            done[q.run] = true;
            if abs(r.a - q.a) > tol && len(add(arr, on(q, dot(z, q.f.z)))) < 1e-3 && ct > 0.1 && ct < 1.0 - 1e-6 {
                // (its height over the chord: half the chord times tan of a quarter turn)
                let side = unit(madd(t, c, -ct), 1e-300).unwrap_or(x);
                let h = 0.5 * dist(r.p, e) * sqrt((1.0 - ct) / (1.0 + ct));
                arc(st, madd(scale(add(r.p, e), 0.5), side, h), e)?
            } else {
                let l = build::polygon(st, &[r.p, e], false)?;
                st.kids(l)[0]
            }
        } else if !done[r.run] && matches!(st.g.surfs[st.f[r.face.i()].s as usize], crate::geom::Surf::Torus { .. }) && abs(r.on[1]) > 1e-6 {
            // centre on the axis and on the normal at p
            let c = madd(r.f.o, z, r.a * r.on[0] / r.on[1]);
            let d = sub(r.p, c);
            let rr = len(d);
            let (sa, ca) = (dot(d, x) / rr, dot(d, z) / rr);
            let a = atan2(sa, ca);
            let end = if r.on[0] * ca - r.on[1] * sa > 0.0 { PI } else { 0.0 };
            let (sm, cm) = sincos(0.5 * (a + end));
            done[r.run] = true;
            arc(st, madd(madd(c, x, rr * sm), z, rr * cm), madd(c, z, rr * (1.0 - 2.0 * end / PI)))?
        } else {
            continue;
        };
        faces.push(build::revolve(st, l, r.f.o, z, TAU)?);
    }
    let open = done.iter().filter(|d| !**d).count();
    for (i, w) in runs.into_iter().enumerate() {
        if done[i] {
            continue;
        }
        let by: Vec<Option<S>> = st.kids(w).iter().map(|e| near.iter().find(|x| x.0.idx() == e.idx()).map(|x| x.1)).collect();
        let mark = st.mark();
        let r = match build::planar_face(st, &[w]) {
            Ok(f) => Ok(f),
            Err(_) => {
                st.rollback(mark)?;
                let smooth = crate::fill::smooth_round(st, w, &by);
                crate::fill::fill_by(st, w, &by, smooth, &[], tol, open == 1)
            }
        };
        // (one of several openings filled flush with the one face about it: that would
        // plug the end of a branch or hole whose wall is what is missing)
        let flush = |f: S| {
            let e = st.kids(w)[0];
            let t = st.e[e.i()].t[0];
            let nm = |f: S| crate::fill::normal_at(st, f, e, t).unwrap_or([0.0; 3]);
            open > 1 && by.iter().all(|b| *b == by[0]) && by[0].map_or(false, |b| cross_len(&nm(f), &nm(b)) < 1e-3)
        };
        match r {
            Ok(f) if !flush(f) => faces.push(f),
            _ => st.rollback(mark)?,
        }
    }
    if faces.len() == n {
        return fail(Code::NotClosed, s.0, 0.0);
    }
    sew(st, &faces, tol)
}

/// An open circle: its run, frame and radius, its vertex, the way on over it from its face
/// (outwards, along the axis), that face.
struct Ring {
    run: usize,
    f: Frame,
    a: f64,
    p: V3,
    on: [f64; 2],
    face: S,
}

/// The cylinder through circle r as far as the closed run w, which lies on it and goes
/// once round. Its circle starts below a vertex of w (sewing splits the open one there).
fn branch(st: &mut Store, r: &Ring, w: S, tol: f64) -> R<S> {
    let mut turn = 0.0;
    let mut last: Option<V3> = None;
    let mut pts = build::wire_samples(st, w, 16);
    pts.push(pts[0]);
    for p in pts {
        let l = r.f.to_local(p);
        if abs(sqrt(l[0] * l[0] + l[1] * l[1]) - r.a) > tol {
            return fail(Code::Geometry, w.0, 0.0);
        }
        if let Some(q) = last {
            turn += atan2(q[0] * l[1] - q[1] * l[0], q[0] * l[0] + q[1] * l[1]);
        }
        last = Some(l);
    }
    if abs(turn) < PI {
        return fail(Code::Geometry, w.0, 1.0);
    }
    let es = st.kids(w).to_vec();
    let v = S::new(Kind::Vertex, st.ends(es[0])[0]);
    let q = st.v[v.i()].p;
    let h = dot(sub(q, r.f.o), r.f.z);
    let p = madd(q, r.f.z, -h);
    let f = Frame { x: toward(&r.f.o, &p).unwrap_or(r.f.x), ..r.f };
    let c = st.g.conic(f, r.a, r.a)?;
    let b = st.vertex(p, 0.0)?;
    let ring = st.edge(c, 0.0, TAU, b, b, 0.0)?;
    let c = st.g.line(p, scale(f.z, if h < 0.0 { -1.0 } else { 1.0 }))?;
    let up = st.edge(c, 0.0, abs(h), b, v, 0.0)?;
    let mut lp = alloc::vec![if turn > 0.0 { ring.flip() } else { ring }, up];
    lp.extend(es);
    lp.push(up.flip());
    let lp = st.wire(&lp)?;
    let s = st.g.cylinder(f, r.a)?;
    crate::fill::trimmed(st, s, lp)
}

/// The pcurve `l` of original edge `o` (on surface s) carried over to the merged edge
/// `ne` that replaces it: each point of ne mapped to o's own parameter (by projection
/// onto o's curve, within its range), l taken there, the result interpolated and refined
/// to tolerance. The face keeps its own boundary in (u, v), on its own periodic branch.
/// `same`: ne runs the way o does; `tol`: the sewing tolerance. None when ne does not
/// follow o.
fn carry(st: &mut Store, ne: S, s: u32, l: u32, o: S, same: bool, tol: f64) -> R<Option<u32>> {
    let (nd, od) = (st.e[ne.i()], st.e[o.i()]);
    if nd.c == NONE || od.c == NONE {
        return Ok(None);
    }
    // the same curve over the same range: the pcurve itself
    if nd.c == od.c && nd.t == od.t && same {
        return Ok(Some(l));
    }
    let etol = st.tol.eff(nd.tol).max(st.tol.eff(od.tol)).max(1e-7);
    let (start, stop) = if same { (od.t[0], od.t[1]) } else { (od.t[1], od.t[0]) };
    let mut n = 16usize;
    let mut best = crate::pcurve::Best(None);
    loop {
        let g = &st.g;
        let (mut ts, mut uv) = (Vec::with_capacity(n + 1), Vec::with_capacity(2 * n + 2));
        let (mut gap, mut at) = (0.0f64, start);
        for i in 0..n + 1 {
            let t = nd.t[0] + (nd.t[1] - nd.t[0]) * i as f64 / n as f64;
            let p = eval::curve_pt(g, nd.c, t);
            // (o's parameter: Newton from the last sample's, a search of o's whole range
            // only where that lands farther off than the edges' tolerances)
            at = if i == 0 {
                start
            } else if i == n {
                stop
            } else {
                let (x, d) = eval::newton_curve(g, od.c, od.t[0], od.t[1], p, at, false);
                if d <= 2.0 * etol { x } else { eval::project_curve(g, od.c, od.t[0], od.t[1], p).0 }
            };
            let w = eval::curve2_pt(g, l, at);
            gap = gap.max(dist(eval::point(g, s, w[0], w[1]), p));
            ts.push(t);
            uv.extend_from_slice(&w);
        }
        // (the two curves were merged within the sewing tolerance)
        if !(gap <= 10.0 * etol.max(tol) + 1e-9) {
            break;
        }
        let (c, off) = crate::pcurve::through(&mut st.g, s, nd.c, &ts, &uv, 3)?;
        let off = off.max(gap);
        best.offer(&mut st.g, c, off);
        if off <= etol.max(1.5 * gap) || n >= 512 {
            break;
        }
        n *= 2;
    }
    Ok(best.0.map(|b| b.0))
}

/// Copy of edge e (same curve and range, pcurves) on vertices a, b.
fn copy_edge(st: &mut Store, e: S, a: u32, b: u32) -> R<S> {
    let ed = st.e[e.i()];
    let x = st.edge(ed.c, ed.t[0], ed.t[1], S::new(Kind::Vertex, a), S::new(Kind::Vertex, b), ed.tol)?;
    st.copy_pcurves(e, x)?;
    Ok(x)
}

/// Chain loose `edges` into a closed wire: reorder and reverse as needed, close gaps up
/// to `tol` by merging vertices and bridge gaps up to `max_gap` with line edges.
pub fn fix_wire(st: &mut Store, edges: &[S], tol: f64, max_gap: f64) -> R<S> {
    if edges.is_empty() || !(tol > 0.0) {
        return fail(Code::InvalidArg, NONE, tol);
    }
    for &e in edges {
        st.chk(e, Some(Kind::Edge))?;
    }
    let mark = st.mark();
    let r = fix(st, edges, tol, max_gap.max(tol));
    if r.is_err() {
        let _ = st.rollback(mark);
    }
    r
}

fn fix(st: &mut Store, edges: &[S], tol: f64, max_gap: f64) -> R<S> {
    let pt = |st: &Store, v: u32| st.v[v as usize].p;
    // greedy chaining from the first edge
    let mut rest: Vec<S> = edges[1..].to_vec();
    let mut chain = alloc::vec![edges[0]];
    while !rest.is_empty() {
        let end = pt(st, st.ends(*chain.last().unwrap())[1]);
        let (mut bi, mut bd, mut brev) = (0usize, f64::MAX, false);
        for (k, &e) in rest.iter().enumerate() {
            let [a, b] = st.ends(e);
            for (rv, v) in [(false, a), (true, b)] {
                let d = dist(pt(st, v), end);
                if d < bd {
                    (bi, bd, brev) = (k, d, rv);
                }
            }
        }
        let e = rest.remove(bi);
        chain.push(if brev { e.flip() } else { e });
    }
    // close the gaps (including last -> first)
    let n = chain.len();
    let mut out: Vec<S> = Vec::new();
    let mut cur = chain[0];
    for k in 0..n {
        let next_idx = (k + 1) % n;
        let [_, ve] = st.ends(cur);
        let nx = if next_idx == 0 { out.first().copied().unwrap_or(chain[0]) } else { chain[next_idx] };
        let [vs, _] = st.ends(nx);
        let d = dist(pt(st, ve), pt(st, vs));
        if ve == vs {
            out.push(cur);
            cur = nx;
            continue;
        }
        if d <= tol {
            // move the next edge's start onto this edge's end
            raise(st, ve, d * 1.01 + st.v[vs as usize].tol);
            if next_idx == 0 {
                // the first edge's start moves: rebuild it and swap it in
                let first = out[0];
                let nf = reattach(st, first, ve)?;
                out[0] = nf;
                out.push(cur);
            } else {
                out.push(cur);
                cur = reattach(st, nx, ve)?;
            }
        } else if d <= max_gap {
            out.push(cur);
            out.push(build::line_edge(st, S::new(Kind::Vertex, ve), S::new(Kind::Vertex, vs))?);
            cur = nx;
        } else {
            return fail(Code::NotClosed, cur.0, d);
        }
    }
    st.wire(&out)
}

/// Edge e (oriented) with its start vertex replaced.
fn reattach(st: &mut Store, e: S, start: u32) -> R<S> {
    let mut v = st.e[e.i()].v;
    v[e.rev() as usize] = start;
    let x = copy_edge(st, e.fwd(), v[0], v[1])?;
    Ok(x.xor(e.rev()))
}

// ------------------------------------------------------------------ unify same domain

/// Merge faces that lie on one surface (the same surface entity, or equal planes) and
/// meet along edges into single faces (ShapeUpgrade_UnifySameDomain for faces). Booleans
/// leave such splits; offsets need them merged. Edges stay as they are.
pub fn unify(st: &mut Store, shape: S) -> R<S> {
    Ok(unify_map(st, shape)?.0)
}

/// `unify`, also returning (old face idx, new face) for every merged face.
pub fn unify_map(st: &mut Store, shape: S) -> R<(S, Vec<(u32, S)>)> {
    unify_sel(st, shape, None)
}

/// `unify_map` merging only pairs in which one face lies on a surface of `only`.
/// Edge e runs along a seam of surface s (an iso-line at a periodic parameter's period
/// boundary): two faces of one periodic surface meeting there cannot become one face.
fn on_seam(st: &Store, e: u32, s: u32) -> bool {
    let ed = st.e[e as usize];
    if ed.c == NONE {
        return false;
    }
    let per = eval::periods(&st.g, s);
    let tol = st.tol.lin + ed.tol;
    // within the edge's tolerance of the period boundary, in space (the parameter
    // distance times the surface's speed across it)
    let mut on = [per[0] > 0.0, per[1] > 0.0];
    for &t in &spread(ed.t[0], ed.t[1], 4) {
        if on == [false; 2] {
            break;
        }
        let q = eval::curve_pt(&st.g, ed.c, t);
        let ([u, v], _) = st.g.nearest(s, q, None);
        let sd = eval::surf(&st.g, s, u, v);
        for (k, x, d) in [(0, u, sd.su), (1, v, sd.sv)] {
            let r = x - per[k] * floor(x / per[k]);
            on[k] &= r.min(per[k] - r) * len(d) <= tol;
        }
    }
    on[0] || on[1]
}

/// Two analytic curved surfaces that are the same point set (cylinder, sphere, torus or
/// cone in different frames: an origin moved along the axis, another x direction).
pub(crate) fn same_domain(x: &crate::geom::Surf, y: &crate::geom::Surf, tol: f64) -> bool {
    use crate::geom::Surf::*;
    let axis = |p: &Frame, q: &Frame| cross_len(&p.z, &q.z) < 1e-12 && cross_len(&sub(q.o, p.o), &p.z) <= tol;
    match (x, y) {
        (Cyl { f: p, r: a }, Cyl { f: q, r: b }) => abs(a - b) <= tol && axis(p, q),
        (Sphere { f: p, r: a }, Sphere { f: q, r: b }) => abs(a - b) <= tol && dist(p.o, q.o) <= tol,
        (Torus { f: p, big: a, r: c }, Torus { f: q, big: b, r: d }) => abs(a - b) <= tol && abs(c - d) <= tol && dist(p.o, q.o) <= tol && cross_len(&p.z, &q.z) < 1e-12,
        (Cone { f: p, r: a, a: c }, Cone { f: q, r: b, a: d }) => {
            // apex and opening (same axis sense)
            let apex = |f: &Frame, r: f64, ang: f64| madd(f.o, f.z, -r * cos(ang) / sin(ang));
            abs(c - d) <= 1e-12 && dot(p.z, q.z) > 0.0 && cross_len(&p.z, &q.z) < 1e-12 && sin(*c) != 0.0 && dist(apex(p, *a, *c), apex(q, *b, *d)) <= tol
        }
        _ => false,
    }
}

pub fn unify_sel(st: &mut Store, shape: S, only: Option<&[u32]>) -> R<(S, Vec<(u32, S)>)> {
    st.chk(shape, None)?;
    let faces = mass::face_uses(st, shape);
    let n = faces.len();
    // (edge, number of a face using it)
    let mut keys: Vec<u64> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        st.each_use(*f, &mut |e| keys.push((e.idx() as u64) << 32 | i as u64));
    }
    sort_dedup_u64(&mut keys);
    // groups of faces to merge; `wide`: those that meet across a seam as well
    let mut par: Vec<usize> = (0..n).collect();
    let mut wide = par.clone();
    let same = |st: &Store, a: S, b: S| -> bool {
        let (sa, sb) = (st.f[a.i()].s, st.f[b.i()].s);
        if sa == sb {
            return a.rev() == b.rev();
        }
        match (st.g.surfs[sa as usize], st.g.surfs[sb as usize]) {
            (crate::geom::Surf::Plane { f: p }, crate::geom::Surf::Plane { f: q }) => {
                let (np, nq) = (if a.rev() { scale(p.z, -1.0) } else { p.z }, if b.rev() { scale(q.z, -1.0) } else { q.z });
                cross_len(&np, &nq) < 1e-12 && dot(np, nq) > 0.0 && abs(dot(sub(q.o, p.o), p.z)) <= st.tol.lin
            }
            // the same cylinder, sphere, torus or cone in other frames (their natural
            // normals all point out of the solid they bound, so the faces' senses agree
            // when their use flags do)
            (x, y) if a.rev() == b.rev() => same_domain(&x, &y, st.tol.lin),
            _ => false,
        }
    };
    let mut i = 0;
    while i < keys.len() {
        let mut j = i;
        while j < keys.len() && keys[j] >> 32 == keys[i] >> 32 {
            j += 1;
        }
        if j - i == 2 {
            let (a, b) = ((keys[i] & 0xffff_ffff) as usize, (keys[i + 1] & 0xffff_ffff) as usize);
            let [sa, sb] = [a, b].map(|k| st.f[faces[k].i()].s);
            let pick = only.map_or(true, |o| o.contains(&sa) || o.contains(&sb));
            // not across a seam (two pcurves on the one surface): the merged loop would
            // jump a period in the parameter plane. Two faces that meet along a second edge
            // as well close round the surface together: there one seam is what is needed
            let ev = (keys[i] >> 32) as u32;
            let round = || keys.windows(2).filter(|w| w[0] >> 32 == w[1] >> 32 && w[0] as u32 == a as u32 && w[1] as u32 == b as u32).count() > 1;
            let seam = if sa == sb { st.pcurve(S::new(Kind::Edge, ev), sa).is_some_and(|pc| pc[1] != NONE) } else {
                let on = [on_seam(st, ev, sa), on_seam(st, ev, sb)];
                on == [true; 2] || (on != [false; 2] && !round())
            };
            if pick && same(st, faces[a], faces[b]) {
                let (ra, rb) = (root(&mut wide, a), root(&mut wide, b));
                wide[ra] = rb;
                if !seam {
                    let (ra, rb) = (root(&mut par, a), root(&mut par, b));
                    par[ra] = rb;
                }
            }
        }
        i = j;
    }
    let replace = |take: &[usize], nf: S, newf: &mut Vec<Option<S>>, map: &mut Vec<(u32, S)>| {
        for &k in take {
            newf[k] = (k == take[0]).then(|| nf.xor(faces[k].rev()));
            map.push((faces[k].idx(), nf.xor(faces[take[0]].rev())));
        }
    };
    // (None: a face merged into another)
    let mut newf: Vec<Option<S>> = faces.iter().map(|f| Some(*f)).collect();
    let mut map = Vec::new();
    for r in 0..n {
        // faces that go round across the seam but not all the way: one face, on the
        // surface with its seam turned to where they are not
        let grp = which(n, &mut |k| root(&mut wide, k) == r);
        if grp.iter().any(|&k| root(&mut par, k) != root(&mut par, grp[0])) {
            let mark = st.mark();
            let one = match seam_aside(st, &faces, &grp)? {
                Some(s) => merge(st, &faces, &keys, &grp, Some(s)).unwrap_or(None),
                None => None,
            };
            if let Some(nf) = one {
                replace(&grp, nf, &mut newf, &mut map);
                // (done: each on its own below)
                grp.iter().for_each(|&k| par[k] = k);
            } else {
                st.rollback(mark)?;
            }
        }
    }
    for r in 0..n {
        let mut grp = which(n, &mut |k| root(&mut par, k) == r);
        // all of them in one face; where they do not go into one (two halves of a bore
        // with their seams on opposite sides), as many as do, one after the other
        while grp.len() > 1 {
            let mut take = grp.clone();
            let mut one = merge(st, &faces, &keys, &grp, None).unwrap_or(None);
            if one.is_none() && (3..9).contains(&grp.len()) {
                take.truncate(1);
                for &k in &grp[1..] {
                    let mut t = take.clone();
                    t.push(k);
                    let touch = keys.windows(2).any(|w| w[0] >> 32 == w[1] >> 32 && {
                        let (a, b) = ((w[0] & 0xffff_ffff) as usize, (w[1] & 0xffff_ffff) as usize);
                        (a == k && take.contains(&b)) || (b == k && take.contains(&a))
                    });
                    if touch {
                        if let Ok(Some(f)) = merge(st, &faces, &keys, &t, None) {
                            one = Some(f);
                            take = t;
                        }
                    }
                }
            }
            if let Some(nf) = one {
                replace(&take, nf, &mut newf, &mut map);
            }
            grp.retain(|k| !take.contains(k));
        }
    }
    if map.is_empty() {
        return Ok((shape, Vec::new()));
    }
    let new = st.over_faces(shape, &mut newf.into_iter())?;
    Ok((new.ok_or(Error::new(Code::Topology, shape.0, 0.0))?, map))
}

/// The surface of revolution the faces `grp` lie on, turned about its axis so that its seam
/// runs where none of them is; None where they go all the way round, or to a pole.
fn seam_aside(st: &mut Store, faces: &[S], grp: &[usize]) -> R<Option<u32>> {
    use crate::geom::Surf::*;
    let s = st.f[faces[grp[0]].i()].s;
    let (o, z) = match st.g.surfs[s as usize] {
        Cyl { f, .. } | Cone { f, .. } | Sphere { f, .. } | Torus { f, .. } => (f.o, f.z),
        Revolution { o, a, .. } => (o, a),
        _ => return Ok(None),
    };
    // the angles the edges cover (start, end), once round and once more. The faces have no
    // gap in them that their edges do not go across
    let turn = 2.0 * PI;
    let mut on: Vec<[f64; 2]> = Vec::new();
    for &k in grp {
        let mut uses: Vec<S> = Vec::new();
        st.each_use(faces[k], &mut |e| uses.push(e));
        for e in uses {
            let ed = st.e[e.i()];
            if ed.c == NONE {
                return Ok(None);
            }
            let mut prev: Option<f64> = None;
            for &t in &spread(ed.t[0], ed.t[1], 16) {
                let q = eval::curve_pt(&st.g, ed.c, t);
                // (no angle on the axis: a pole)
                if len(cross(sub(q, o), z)) <= 10.0 * st.tol.lin {
                    prev = None;
                    continue;
                }
                let u = st.g.nearest(s, q, None).0[0];
                let p = prev.unwrap_or(u);
                let d = u - p - turn * floor((u - p) / turn + 0.5);
                let a = min(p, p + d);
                let a = a - turn * floor(a / turn);
                on.push([a, a + abs(d)]);
                on.push([a + turn, a + turn + abs(d)]);
                prev = Some(u);
            }
        }
    }
    sort_by(&mut on, |a, b| a[0] < b[0]);
    let (mut reach, mut gap) = (0.0, [0.0; 2]);
    for x in &on {
        if x[0] >= turn && x[0] - reach > gap[1] - gap[0] {
            gap = [reach, x[0]];
        }
        reach = max(reach, x[1]);
    }
    if gap[1] - gap[0] < 1e-3 {
        return Ok(None);
    }
    let by = crate::xform::Tr::rotate(o, z, 0.5 * (gap[0] + gap[1]));
    Ok(Some(crate::xform::surf(&mut st.g, s, &by)?))
}

/// The faces `grp` (indices into `faces`, all on one surface) as one face on surface `on`,
/// the first one's unless given; None where they do not make one. `keys`: (edge, face index) of every use.
fn merge(st: &mut Store, faces: &[S], keys: &[u64], grp: &[usize], on: Option<u32>) -> R<Option<S>> {
    let r0 = grp[0];
    let rf = faces[r0];
    let s = on.unwrap_or(st.f[rf.i()].s);
    // boundary half-edges as traversed counter-clockwise about the reference face
    let mut hs: Vec<S> = Vec::new();
    for &k in grp {
        let f = faces[k];
        let flip = st.f[f.i()].s != s && match (st.g.surfs[s as usize], st.g.surfs[st.f[f.i()].s as usize]) {
            (crate::geom::Surf::Plane { f: p }, crate::geom::Surf::Plane { f: q }) => dot(p.z, q.z) < 0.0,
            _ => false,
        };
        let mut uses: Vec<S> = Vec::new();
        st.each_use(f, &mut |e| uses.push(e));
        for e in &uses {
            let inner = keys.iter().filter(|k| (**k >> 32) as u32 == e.idx()).all(|k| grp.contains(&((k & 0xffff_ffff) as usize)));
            let twice = uses.iter().filter(|x| x.idx() == e.idx()).count() > 1;
            // (an edge between two of the faces along the merged surface's seam stays:
            // the merged face runs up it on one side of the period and down the other)
            if !inner || twice || on_seam(st, e.idx(), s) {
                hs.push(e.xor(flip));
            }
        }
    }
    let per = eval::periods(&st.g, s);
    for &e in &hs {
        if hs.contains(&e.xor(true)) {
            second_image(st, e, s, per, grp.iter().map(|&k| faces[k]))?;
        }
    }
    let mut used = alloc::vec![false; hs.len()];
    let mut loops: Vec<Vec<S>> = Vec::new();
    for st0 in 0..hs.len() {
        if used[st0] {
            continue;
        }
        let mut lp = alloc::vec![hs[st0]];
        used[st0] = true;
        let start = st.ends(hs[st0])[0];
        loop {
            let end = st.ends(*lp.last().unwrap())[1];
            if end == start {
                break;
            }
            // (not back along the edge just taken, where another leaves the vertex: a
            // seam split at a vertex goes on up the next piece, not down the same one)
            let last = lp.last().unwrap().idx();
            let k = (0..hs.len())
                .find(|&k| !used[k] && st.ends(hs[k])[0] == end && hs[k].idx() != last)
                .or_else(|| (0..hs.len()).find(|&k| !used[k] && st.ends(hs[k])[0] == end))
                .ok_or(Error::new(Code::Topology, rf.0, 1.0))?;
            used[k] = true;
            lp.push(hs[k]);
        }
        loops.push(lp);
    }
    // pcurves on the reference surface; outer loop = largest signed uv area
    let mut ws: Vec<(f64, S)> = Vec::new();
    for lp in &loops {
        lift_missing(st, lp, s, per)?;
    }
    meet_ends(st, &mut loops, s, per)?;
    let loops = join_uv(st, loops, s, per);
    // (a chain that still goes round the period without coming back bounds nothing)
    let eps = 1e-6 * per[0].max(per[1]).max(1.0);
    if loops.iter().any(|l| matches!(winding(st, l, s), Some(w) if abs(w[0]) > eps || abs(w[1]) > eps)) {
        return Ok(None);
    }
    for lp in loops {
        let mut a = 0.0;
        let mut prev: Option<V2> = None;
        let mut first: Option<V2> = None;
        for &e in &lp {
            let ed = st.e[e.i()];
            let Some(pc) = st.pcurve(e, s) else { continue };
            let c2 = used_pcurve(pc, e.rev());
            for k in 0..8 {
                let x = k as f64 / 8.0;
                let t = if e.rev() { ed.t[1] + (ed.t[0] - ed.t[1]) * x } else { ed.t[0] + (ed.t[1] - ed.t[0]) * x };
                let q = eval::curve2_pt(&st.g, c2, t);
                if let Some(p) = prev {
                    a += p[0] * q[1] - q[0] * p[1];
                } else {
                    first = Some(q);
                }
                prev = Some(q);
            }
        }
        if let (Some(p), Some(q)) = (prev, first) {
            a += p[0] * q[1] - q[0] * p[1];
        }
        ws.push((a, st.wire(&lp)?));
    }
    // one outer loop (counter-clockwise), the rest holes: a boundary that pinches at a
    // vertex traces as two outer loops, which no face can carry
    if ws.iter().filter(|x| x.0 > 0.0).count() != 1 {
        return Ok(None);
    }
    let oi = (0..ws.len()).fold(0, |b, k| if ws[k].0 > ws[b].0 { k } else { b });
    ws.swap(0, oi);
    let wl: Vec<S> = ws.iter().map(|x| x.1).collect();
    // a merge the surface cannot carry in one piece (pcurves of another surface's
    // faces wrapping its period) leaves the faces as they are
    Ok(match st.face(s, &wl, st.f[rf.i()].tol) {
        // (and only if it covers what its pieces did: a merged boundary that went
        // wrong in (u, v) would still pass the topological check)
        Ok(nf) if st.check(nf).ok() && {
            // its area, and the centre of it (times the area)
            let of = |f: S| mass::props(st, f.fwd()).map_or([f64::NAN; 4], |m| [m.area, m.area * m.area_center[0], m.area * m.area_center[1], m.area * m.area_center[2]]);
            let (a, b) = (of(nf), grp.iter().map(|&k| of(faces[k])).fold([0.0; 4], |s, x| core::array::from_fn(|i| s[i] + x[i])));
            let far = max(max(abs(b[1]), abs(b[2])), max(abs(b[3]), b[0]));
            abs(a[0] - b[0]) <= 1e-7 * b[0] && (1..4).all(|i| abs(a[i] - b[i]) <= 1e-6 * far)
        } => Some(nf),
        _ => None,
    })
}

/// Edge e becomes the seam of a face put together on surface s from `faces`: the face goes
/// up one side of it and down the other, a period apart in (u, v). Only the face that was on
/// s before has given it an image there; the other use gets one across that face.
fn second_image(st: &mut Store, e: S, s: u32, per: [f64; 2], faces: impl Iterator<Item = S>) -> R<()> {
    let Some([c, NONE]) = st.pcurve(e, s) else { return Ok(()) };
    let mid = |st: &Store, x: S, c: u32| {
        let t = st.e[x.i()].t;
        eval::curve2_pt(&st.g, c, 0.5 * (t[0] + t[1]))
    };
    let mut on: Vec<(S, Vec<S>)> = Vec::new();
    for f in faces.filter(|f| st.f[f.i()].s == s) {
        let mut uses: Vec<S> = Vec::new();
        st.each_use(f, &mut |x| uses.push(x));
        if let Some(&own) = uses.iter().find(|x| x.idx() == e.idx()) {
            on.push((own, uses));
        }
    }
    // (where both faces were on s the one image serves them both, side by side)
    if let [(own, uses)] = &on[..] {
        // the face's middle, seen from the edge
        let (q, mut m, mut n) = (mid(st, e, c), [0.0; 2], 0.0);
        for x in uses.iter().filter(|x| x.idx() != e.idx()) {
            if let Some(pc) = st.pcurve(*x, s) {
                let p = mid(st, *x, used_pcurve(pc, x.rev()));
                m = [m[0] + p[0] - q[0], m[1] + p[1] - q[1]];
                n += 1.0;
            }
        }
        // across the period whose boundary the edge runs along
        let k = (per[0] == 0.0 || (per[1] > 0.0 && abs(m[1]) / per[1] > abs(m[0]) / per[0])) as usize;
        if n == 0.0 || per[k] == 0.0 {
            return Ok(());
        }
        let mut by = [0.0; 2];
        by[k] = if m[k] > 0.0 { per[k] } else { -per[k] };
        let c2 = crate::pcurve::shifted(&mut st.g, c, by)?;
        st.set_pcurve(e, s, if own.rev() { [c2, c] } else { [c, c2] });
    }
    Ok(())
}

/// The (u, v) where a loop's use of an edge ends (or starts), on its pcurve on surface s as the
/// loop takes it.
fn uv_end(st: &Store, e: S, s: u32, end: bool) -> Option<V2> {
    let c2 = used_pcurve(st.pcurve(e, s)?, e.rev());
    Some(eval::curve2_pt(&st.g, c2, st.e[e.i()].t[(end != e.rev()) as usize]))
}

/// How far apart in (u, v) a chain of edges ends and starts.
fn winding(st: &Store, l: &[S], s: u32) -> Option<V2> {
    let (a, b) = (uv_end(st, l[0], s, false)?, uv_end(st, *l.last()?, s, true)?);
    Some([b[0] - a[0], b[1] - a[1]])
}

/// Chains that go once round a period (a rim, and the other rim with the seam up to it) can
/// only be joined where one ends and the other starts: a rim that starts at another of its
/// vertices is made to start at the one where the seam ends, there in (u, v).
fn meet_ends(st: &mut Store, loops: &mut [Vec<S>], s: u32, per: [f64; 2]) -> R<()> {
    let eps = 1e-6 * per[0].max(per[1]).max(1.0);
    let open = |st: &Store, l: &[S]| winding(st, l, s).filter(|w| abs(w[0]) > eps || abs(w[1]) > eps);
    for i in 0..loops.len() {
        if open(st, &loops[i]).is_none() {
            continue;
        }
        let last = *loops[i].last().unwrap();
        let (v, Some(end)) = (st.ends(last)[1], uv_end(st, last, s, true)) else { continue };
        for j in 0..loops.len() {
            let Some(w) = open(st, &loops[j]) else { continue };
            // (a seam's two images belong to its two sides)
            let single = loops[j].iter().all(|e| matches!(st.pcurve(*e, s), Some([_, NONE])));
            let Some(k) = loops[j].iter().position(|e| st.ends(*e)[0] == v) else { continue };
            if i == j || k == 0 || !single {
                continue;
            }
            // what came before the vertex now comes last, once round further on
            let Some(from) = uv_end(st, loops[j][k], s, false) else { continue };
            let to = whole_periods(per, from, end);
            for (n, &e) in loops[j].iter().enumerate() {
                let by = if n < k { [to[0] + w[0], to[1] + w[1]] } else { to };
                if by != [0.0, 0.0] {
                    let c = st.pcurve(e, s).unwrap()[0];
                    let c = crate::pcurve::shifted(&mut st.g, c, by)?;
                    st.set_pcurve(e, s, [c, NONE]);
                }
            }
            loops[j].rotate_left(k);
        }
    }
    Ok(())
}

/// Loops chained by vertex that are open in (u, v) (on a periodic surface a chain closes
/// on its vertex after going once round a period: a seam circle, or the edges along one
/// side of the domain) joined end to start into the loops the face has in (u, v).
/// Where a chain jumps in (u, v) at a vertex it passes twice it is taken apart there first.
fn join_uv(st: &Store, loops: Vec<Vec<S>>, s: u32, per: [f64; 2]) -> Vec<Vec<S>> {
    let at = |e: S, end: bool| uv_end(st, e, s, end);
    let eps = 1e-6 * per[0].max(per[1]).max(1.0);
    let same = |p: Option<V2>, q: Option<V2>| matches!((p, q), (Some(p), Some(q)) if abs(p[0] - q[0]) < eps && abs(p[1] - q[1]) < eps);
    let apart = |p: Option<V2>, q: Option<V2>| p.is_some() && q.is_some() && !same(p, q);
    let given = loops;
    let mut loops: Vec<Vec<S>> = Vec::new();
    for l in &given {
        let jump = |k: usize| apart(at(l[k], true), at(l[(k + 1) % l.len()], false));
        // from after one jump to the next
        match (0..l.len() - 1).find(|&k| jump(k)) {
            None => loops.push(l.clone()),
            Some(k0) => {
                let mut c = Vec::new();
                for i in 1..l.len() + 1 {
                    let k = (k0 + i) % l.len();
                    c.push(l[k]);
                    if jump(k) {
                        loops.push(core::mem::take(&mut c));
                    }
                }
            }
        }
    }
    let ends: Vec<(Option<V2>, Option<V2>)> = loops.iter().map(|l| (at(l[0], false), at(*l.last().unwrap(), true))).collect();
    let open: Vec<bool> = ends.iter().map(|&(a, b)| apart(a, b)).collect();
    if open.iter().filter(|&&x| x).count() < 2 {
        return given;
    }
    let mut used = alloc::vec![false; loops.len()];
    let mut out = Vec::new();
    for i in 0..loops.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut lp = loops[i].clone();
        if open[i] {
            let start = ends[i].0;
            let mut end = ends[i].1;
            while !same(end, start) {
                let Some(j) = (0..loops.len()).find(|&j| !used[j] && open[j] && same(ends[j].0, end)) else { break };
                used[j] = true;
                lp.extend_from_slice(&loops[j]);
                end = ends[j].1;
            }
            if !same(end, start) && loops.len() != given.len() {
                return given;
            }
        }
        out.push(lp);
    }
    out
}

/// pcurves on surface s for the edges of loop lp that have none, each lifted so that it
/// starts where the use before it ends (a curve computed on a periodic surface lands at
/// the principal lift, which need not be the face's: an edge taken into a merged face
/// from a face on another surface of the same domain). The walk starts after a use
/// whose pcurve was there; an edge met twice (a seam) gets its second lift as the pair.
pub(crate) fn lift_missing(st: &mut Store, lp: &[S], s: u32, per: [f64; 2]) -> R<()> {
    let n = lp.len();
    let fresh: Vec<bool> = lp.iter().map(|&e| st.pcurve(e, s).is_none() && st.e[e.i()].c != NONE).collect();
    if !fresh.iter().any(|&x| x) {
        return Ok(());
    }
    let start = (0..n).find(|&k| !fresh[k]).unwrap_or(n - 1);
    for j in 1..n + 1 {
        let k = (start + j) % n;
        if !fresh[k] {
            continue;
        }
        let e = lp[k];
        let prev_end = uv_end(st, lp[(k + n - 1) % n], s, true);
        let c = crate::pcurve::compute(st, e.fwd(), s)?;
        let ed = st.e[e.i()];
        let q = eval::curve2_pt(&st.g, c, if e.rev() { ed.t[1] } else { ed.t[0] });
        let sh = match prev_end {
            Some(p) => whole_periods(per, q, p),
            None => [0.0, 0.0],
        };
        let c = if sh != [0.0, 0.0] { crate::pcurve::shifted(&mut st.g, c, sh)? } else { c };
        match st.pcurve(e, s) {
            None => st.add_pcurve(e.fwd(), s, [c, NONE])?,
            Some(pc) if pc[1] == NONE => {
                // the edge's other use in this loop took the first lift; this use needs
                // another one only if that lift does not continue the loop here
                if let (Some(p), Some(q0)) = (prev_end, uv_end(st, e, s, false)) {
                    if (0..2).all(|i| abs(p[i] - q0[i]) < 1e-6 * per[i].max(1.0)) {
                        continue;
                    }
                }
                let pair = if e.rev() { [pc[0], c] } else { [c, pc[0]] };
                st.set_pcurve(e, s, pair);
            }
            Some(_) => {}
        }
    }
    Ok(())
}
