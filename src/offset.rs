//! Offsets, hollow solids, thickening and draft: one engine, `resurface`.
//!
//! `resurface` gives some faces of a shape new surfaces and rebuilds the topology around them.
//!
//! Built on it:
//! * offset (MakeOffsetShape): every face offset by d (exact offset surfaces for the
//!   analytic types, offset surfaces otherwise); "arc" joins are the fillets of radius |d|
//!   of the edges where the offset faces separate (convex edges outward, concave inward),
//!   which is exactly the rolling-ball offset; "intersection" joins extend the faces.
//! * shell / hollow (MakeThickSolid): the solid minus its inner offset, with the removed
//!   faces pushed outward so the cavity opens through them.
//! * thicken: a face or smooth open shell, its offset and the ruled side walls.
//! * draft (DraftAngle): planes turned about their neutral line, cylinders become cones.

use crate::blend::{self, Blend};
use crate::boolean::{self, Op};
use crate::build::{bytes, flat_face, oriented_shell, planar_face, M};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::fit;
use crate::geom::{Curve, Surf};
use crate::mass;
use crate::math::*;
use crate::pcurve;
use crate::topo::{backwards, flipped, holds, only, Kind, Store, S};
use alloc::vec::Vec;

mod resurface;
pub use resurface::*;

/// The surface at signed distance d along the natural normal (su x sv), with the same
/// (u, v) parameterisation.
pub fn offset_surf(st: &mut Store, s: u32, d: f64) -> R<u32> {
    if d == 0.0 {
        return Ok(s);
    }
    let g = &mut st.g;
    let bad = |x: f64| -> R<u32> { fail(Code::Degenerate, s, x) };
    match g.surfs[s as usize] {
        Surf::Plane { f } => g.plane(f.raised(d)),
        Surf::Cyl { f, r } => if r + d > 0.0 { g.cylinder(f, r + d) } else { bad(r + d) },
        Surf::Cone { f, r, a } => {
            let (sa, ca) = sincos(a);
            if r + d * ca < 0.0 {
                return bad(r + d * ca);
            }
            g.cone(f.raised(-d * sa), r + d * ca, a)
        }
        Surf::Sphere { f, r } => if r + d > 0.0 { g.sphere(f, r + d) } else { bad(r + d) },
        Surf::Torus { f, big, r } => if r + d > 0.0 { g.torus(f, big, r + d) } else { bad(r + d) },
        Surf::Offset { s: b, d: d0 } => if d0 + d == 0.0 { Ok(b) } else { g.offset(b, d0 + d) },
        _ => g.offset(s, d),
    }
}

fn rollback<T>(st: &mut Store, mark: crate::topo::Mark, r: R<T>) -> R<T> {
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}

fn valid_or(st: &Store, s: S) -> R<S> {
    let r = crate::valid::check(st, s);
    if r.ok() { Ok(s) } else { fail(Code::SelfIntersect, s.0, 0.0) }
}

/// How offset faces are joined where they separate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Join {
    /// rolling ball (OCCT GeomAbs_Arc): fillets of radius |d|
    Arc,
    /// faces extended to their intersection (GeomAbs_Intersection)
    Intersection,
}

/// Per-face outward distances; returns the rebuilt shape and the edges to round.
fn offset_faces(st: &mut Store, shape: S, dist_of: &dyn Fn(u32) -> f64, op: u32, join: Join) -> R<(S, Vec<S>)> {
    let faces = mass::face_uses(st, shape);
    let mut news = Vec::new();
    for f in &faces {
        if news.iter().any(|x: &(u32, New)| x.0 == f.idx()) {
            continue;
        }
        let d = dist_of(f.idx());
        if d == 0.0 {
            continue;
        }
        let s = st.f[f.i()].s;
        let ns = offset_surf(st, s, if f.rev() { -d } else { d })?;
        news.push((f.idx(), New { s: ns, d }));
    }
    // edges where the offset faces separate: convex edges of faces moving outward,
    // concave edges of faces moving inward (both faces moving the same way)
    let adj = adjacency(st, &faces);
    let mut gap: Vec<u32> = Vec::new();
    if join == Join::Arc {
        for (e, us) in &adj.e {
            let es = S::new(Kind::Edge, *e);
            if us.len() != 2 || us[0].f == us[1].f {
                continue;
            }
            let (da, db) = (dist_of(us[0].f), dist_of(us[1].f));
            if da != db || da == 0.0 {
                continue;
            }
            let k = edge_kind(st, es, us);
            if (k == 1 && da > 0.0) || (k == 2 && da < 0.0) {
                gap.push(*e);
            }
        }
    }
    let rb = resurface(st, shape, &news, op)?;
    let mut edges = Vec::new();
    for e in gap {
        edges.extend(rb.emap.get(e).map(S));
    }
    Ok((rb.shape, edges))
}

/// Offset of a solid or shell by d (positive outward).
pub fn offset(st: &mut Store, shape: S, d: f64, join: Join) -> R<S> {
    st.chk(shape, None)?;
    if !d.is_finite() || d == 0.0 {
        return fail(Code::InvalidArg, NONE, d);
    }
    let mark = st.mark();
    let r = (|| {
        let u = crate::heal::unify(st, shape)?;
        let op = st.op_begin(50, &bytes(&[d, (join == Join::Arc) as u8 as f64]), &[shape]);
        let (s, gap) = offset_faces(st, u, &|_| d, op, join)?;
        st.op_end(op, s);
        let s = valid_or(st, s)?;
        if gap.is_empty() {
            return Ok(s);
        }
        let r = gap_fill(st, s, &gap, abs(d))?;
        crate::heal::unify(st, r)
    })();
    rollback(st, mark, r)
}

/// Hollow solid (MakeThickSolid): walls of thickness t inside the solid (t > 0) or
/// outside it (t < 0), open at the `removed` faces.
/// The inner body of the last hollow (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LAST_INNER: u32 = 0;

pub fn hollow(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    st.closed_op(|st| hollow_raw(st, solid, removed, t, join))
}

fn hollow_raw(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    st.chk(solid, Some(Kind::Solid))?;
    if !t.is_finite() || t == 0.0 {
        return fail(Code::InvalidArg, NONE, t);
    }
    for f in removed {
        st.chk(*f, Some(Kind::Face))?;
    }
    let mark = st.mark();
    let first = hollow_resurfaced(st, solid, removed, t, join);
    if first.is_ok() {
        return first;
    }
    // the offset changes the topology: a face, or a whole thin feature, vanishes from the
    // other body
    st.rollback(mark)?;
    let (solid, um) = crate::heal::unify_map(st, solid)?;
    let rm = after_merge(removed, &um);
    let start = st.mark();
    // the same wall from the solid without its small roundings, else from its definition
    for (simpler, by_slabs) in [(true, false), (true, true), (false, true)] {
        if by_slabs && (t < 0.0 || join != Join::Arc) {
            continue;
        }
        let r = (|| {
            let (base, open) = if simpler { without_vanishing(st, solid, &rm, t)? } else { (solid, rm.clone()) };
            let other = if by_slabs { cavity_by_slabs(st, base, &open, t)? } else { other_side(st, base, &open, t, join)? };
            let args = if t > 0.0 { [solid, other] } else { [other, solid] };
            let r = boolean::boolean(st, Op::Cut, &args, 0.0)?;
            valid_or(st, r)
        })();
        if r.is_ok() {
            return r;
        }
        st.rollback(start)?;
    }
    st.rollback(mark)?;
    first
}

/// The solid without the roundings that an offset by t makes vanish: faces curved about the
/// side it moves to, no wider than t. A solid with its edges rounded by r is what a ball of
/// radius r reaches inside the sharp one, so moved in by r or more both leave the same body
/// (and the same with inside and outside exchanged). Also the opened faces' numbers there.
fn without_vanishing(st: &mut Store, solid: S, open: &[u32], t: f64) -> R<(S, Vec<u32>)> {
    let faces = mass::face_uses(st, solid);
    let mark = st.mark();
    let mut gone: Vec<S> = Vec::new();
    for f in &faces {
        let d = if f.rev() { t } else { -t };
        if !open.contains(&f.idx()) && matches!(offset_surf(st, st.f[f.i()].s, d), Err(e) if e.code() == Code::Degenerate) {
            gone.push(*f);
        }
    }
    st.rollback(mark)?;
    if gone.is_empty() {
        return fail(Code::Unsupported, solid.0, t);
    }
    // a point inside every opened face finds the face again
    let tol = st.tol.lin;
    let mut at: Vec<(V3, S)> = Vec::new();
    for &o in open {
        let Some(&f) = faces.iter().find(|f| f.idx() == o) else { continue };
        let fi = boolean::finfo(st, f, 0, tol)?;
        let q = boolean::inner_point(&fi).ok_or(Error::new(Code::Geometry, o, 0.0))?;
        at.push((eval::point(&st.g, fi.s, q[0], q[1]), f));
    }
    let base = crate::defeature::remove_faces(st, solid, &gone)?;
    let mut now: Vec<u32> = Vec::new();
    for f in mass::face_uses(st, base) {
        let fi = boolean::finfo(st, f, 0, tol)?;
        for (p, _) in &at {
            let (q, d) = st.g.nearest(fi.s, *p, None);
            if d <= 10.0 * tol && boolean::in_face(st, &fi, q, *p, tol) != 0 {
                now.push(f.idx());
            }
        }
    }
    if now.len() != at.len() { fail(Code::Topology, base.0, now.len() as f64) } else { Ok((base, now)) }
}

/// The faces' numbers after `unify_map`, which gave the pairs (old, new).
fn after_merge(faces: &[S], merged: &[(u32, S)]) -> Vec<u32> {
    faces.iter().map(|f| merged.iter().find(|x| x.0 == f.idx()).map_or(f.idx(), |x| x.1.idx())).collect()
}

/// The other side of a wall of thickness t: faces moved by -t; removed faces stay, so the two
/// bodies meet there (coplanar faces, which the Boolean opens; moving them can turn short
/// edges inside out, and would move the rim). Same topology as the solid.
fn other_side(st: &mut Store, solid: S, rm: &[u32], t: f64, join: Join) -> R<S> {
    let mut prm = alloc::vec![t, (join == Join::Arc) as u8 as f64];
    for f in rm {
        prm.push(*f as f64);
    }
    let op = st.op_begin(51, &bytes(&prm), &[solid]);
    let dist_of = |f: u32| if rm.contains(&f) { 0.0 } else { -t };
    let (other, gap) = offset_faces(st, solid, &dist_of, op, join)?;
    st.op_end(op, other);
    #[cfg(feature = "debug")]
    unsafe {
        LAST_INNER = other.0;
    }
    let other = valid_or(st, other)?;
    let other = if gap.is_empty() { other } else { gap_fill(st, other, &gap, abs(t))? };
    #[cfg(feature = "debug")]
    unsafe {
        LAST_INNER = other.0;
    }
    Ok(other)
}

/// Hollow by offsetting the faces (same topology).
fn hollow_resurfaced(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    let (solid, um) = crate::heal::unify_map(st, solid)?;
    let rm = after_merge(removed, &um);
    let other = other_side(st, solid, &rm, t, join)?;
    if t > 0.0 {
        if let Some(r) = hollow_direct(st, solid, other, &rm)? {
            return Ok(r);
        }
        boolean::boolean(st, Op::Cut, &[solid, other], 0.0)
    } else {
        // outward walls: the grown body minus the original, opened at the removed faces
        boolean::boolean(st, Op::Cut, &[other, solid], 0.0)
    }
}

/// Inward walls put together without a Boolean, when the inner body (every face moved
/// in by t but the removed ones, which keep their surfaces) lies inside the solid touching
/// it only on the removed faces: the solid's faces but the removed ones, the inner body's
/// faces turned inside out but the removed ones' images, and at each opening the rims
/// between each of its loops and the matching loop of its image (an opening and its image
/// on one surface, the image within it). Removed faces must not meet each other (their
/// images would then share stretches of their boundaries). None where it is not so: the
/// Boolean decides then.
fn hollow_direct(st: &mut Store, solid: S, inner: S, removed: &[u32]) -> R<Option<S>> {
    let outer_sh: Vec<S> = st.kids(solid.fwd()).to_vec();
    let inner_sh: Vec<S> = st.kids(inner.fwd()).to_vec();
    if outer_sh.len() != 1 || inner_sh.len() != 1 {
        return Ok(None);
    }
    let (osh, ish) = (outer_sh[0].xor(solid.rev()), inner_sh[0].xor(inner.rev()));
    let (ofs, ifs) = (mass::face_uses(st, osh), mass::face_uses(st, ish));
    // openings and their images (one face of the inner body on the same surface, as many
    // loops), not meeting one another
    let mut pairs: Vec<(S, S)> = Vec::new();
    let mut removed = removed.to_vec();
    sort_dedup(&mut removed);
    for &r in &removed {
        let Some(&rf) = ofs.iter().find(|f| f.idx() == r) else { return Ok(None) };
        let s = st.f[rf.i()].s;
        let im = only(&ifs, &|f| st.f[f.i()].s == s);
        if im.len() != 1 || im[0].rev() != rf.rev() || st.kids(im[0].fwd()).len() != st.kids(rf.fwd()).len() {
            return Ok(None);
        }
        // every edge of the opening convex (its neighbours move in away from it, so the
        // image lies within it)
        let adj = adjacency(st, &ofs);
        for &e in &st.explore(rf, Kind::Edge) {
            let Some(us) = adj.e.iter().find(|x| x.0 == e.idx()).map(|x| &x.1) else { return Ok(None) };
            if us.len() != 2 || edge_kind(st, e, us) != 1 {
                return Ok(None);
            }
        }
        pairs.push((rf, im[0]));
    }
    for (i, a) in pairs.iter().enumerate() {
        let ea = st.explore(a.0, Kind::Edge);
        for b in &pairs[i + 1..] {
            if st.explore(b.0, Kind::Edge).iter().any(|x| holds(&ea, *x)) {
                return Ok(None);
            }
        }
    }
    let mut faces = only(&ofs, &|f| !removed.contains(&f.idx()));
    let mut rims: Vec<(S, S, S)> = Vec::new();
    for &(rf, im) in &pairs {
        let s = st.f[rf.i()].s;
        let tol = max(st.f[rf.i()].tol, st.f[im.i()].tol);
        let (wr, wi): (Vec<S>, Vec<S>) = (st.kids(rf.fwd()).to_vec(), st.kids(im.fwd()).to_vec());
        for (a, b) in wr.iter().zip(wi.iter()) {
            let la: Vec<S> = st.kids(a.fwd()).to_vec();
            let lb: Vec<S> = st.kids(b.fwd()).to_vec();
            // (the image's loop the other way round: its edges reversed, in reverse order)
            let na = st.wire(&la)?.xor(a.rev());
            let nb = st.wire(&backwards(&lb))?.xor(b.rev());
            let rim = st.face(s, &[na, nb], tol)?;
            faces.push(rim.xor(rf.rev()));
            rims.push((rf, im, rim));
        }
    }
        faces.extend(flipped(&only(&ifs, &|f| !pairs.iter().any(|p| p.1.idx() == f.idx()))));
    let shells = if pairs.is_empty() {
        // closed: the inner body's shell turned inside out is a void
        let a = st.shell(&ofs)?;
        let b = st.shell(&flipped(&ifs))?;
        alloc::vec![a, b]
    } else {
        alloc::vec![st.shell(&faces)?]
    };
    let out = st.solid(&shells)?;
    // the solid's faces were valid and the inner body has just been checked in full: what
    // is new is the assembly (topology) and the rims (an outer loop going round
    // counter-clockwise in the surface's (u, v), the image's loop clockwise inside it)
    let area = |l: &Vec<V2>| crate::valid::area2(l);
    for &(_, _, rim) in &rims {
        let ls = mass::uv_loops(st, rim, 4)?;
        if ls.len() != 2 || !(area(&ls[0]) > 0.0) || !(area(&ls[1]) < 0.0) || ls[1].iter().any(|q| mass::winding_uv(&ls[..1], *q) == 0) {
            return Ok(None);
        }
    }
    if !st.check(out).ok() {
        return Ok(None);
    }
    // history as the Boolean's: each opening and its image went into its rims
    let op = st.op_begin(20 + Op::Cut as u16, &0.0f64.to_le_bytes(), &[solid, inner]);
    for &(rf, im, rim) in &rims {
        let (a, b, c) = (st.f[rf.i()].tag, st.f[im.i()].tag, st.f[rim.i()].tag);
        st.op_rec(op, crate::lineage::H::Modified, a, c)?;
        st.op_rec(op, crate::lineage::H::Modified, b, c)?;
    }
    st.op_end(op, out);
    Ok(Some(out))
}

/// The cavity (t > 0, rounded joins) from its definition: the wall is the solid's points
/// within t of its faces other than the removed ones, so the cavity is the solid less, for
/// every such face, its inward slab (the face thickened by t: points whose nearest point
/// is inside the face), and, for every concave edge between two such faces, the tube of
/// radius t about it with balls at its ends (points whose nearest point is on the edge:
/// the rounded joins). Any topology: thin features, faces that vanish.
///
/// A slab ends square to its face, so beside a leaning wall (one that makes an obtuse angle
/// with the opening) it would stop short of the opening. There the wall is run on through
/// it: a flat one or a cone by a `skirt`, any other by taking the walls from the solid grown by t at
/// the opened faces, which is not possible where a face leaves the opening smoothly.
fn cavity_by_slabs(st: &mut Store, solid: S, removed: &[u32], t: f64) -> R<S> {
    let faces = mass::face_uses(st, solid);
    let adj = adjacency(st, &faces);
    let mark = st.mark();
    let mut leaning = Vec::new();
    let first = (|| {
        let mut skirts = Vec::new();
        for (e, us) in &adj.e {
            let e = S::new(Kind::Edge, *e);
            let [a, b] = us[..] else { continue };
            if removed.contains(&a.f) != removed.contains(&b.f) && obtuse(st, e, us) {
                leaning.push(e);
                skirts.push(if removed.contains(&a.f) { skirt(st, &adj, e, &b, &a, t)? } else { skirt(st, &adj, e, &a, &b, t)? });
            }
        }
        slabs(st, solid, removed, t, (solid, removed), &leaning, skirts)
    })();
    if first.is_ok() || leaning.is_empty() {
        return first;
    }
    st.rollback(mark)?;
    let r = grown_slabs(st, solid, removed, t, &leaning);
    if r.is_ok() { r } else { first }
}

/// The slab of thickness t of what the face `wall` would be past its edge e with the flat
/// opening, as far as the slab reaches into the solid there: of a flat wall with a straight
/// edge, or a cone cut square to its axis. A flat one follows at its ends the face's own
/// next edges, continued.
fn skirt(st: &mut Store, adj: &Adj, e: S, wall: &EUse, opening: &EUse, t: f64) -> R<S> {
    let ed = st.e[e.i()];
    let of = |f: u32| st.g.surfs[st.f[f as usize].s as usize];
    let (Some((n, into)), Some((m, _))) = (side(st, e, wall, ed.t[0]), side(st, e, opening, ed.t[0])) else {
        return fail(Code::Unsupported, e.0, t);
    };
    let up = scale(into, -1.0);
    let high = t * dot(n, m) / cross_len(&n, &m);
    match (st.g.curves[ed.c as usize], of(wall.f), of(opening.f)) {
        (Curve::Line { .. }, Surf::Plane { .. }, Surf::Plane { .. }) => {}
        (Curve::Conic { f, a, b }, Surf::Cone { f: cone, .. }, Surf::Plane { .. }) if abs(a - b) <= 1e-12 * a && cross_len(&f.z, &cone.z) < 1e-9 => {
            // its profile at the edge's start, turned about the axis
            let p = eval::curve_pt(&st.g, ed.c, ed.t[0]);
            let q = madd(p, up, high);
            let pts = [p, q, madd(q, n, -t), madd(p, n, -t)];
            let rad = toward(&f.o, &p).ok_or(Error::new(Code::Degenerate, e.0, a))?;
            if pts.iter().any(|x| dot(sub(*x, f.o), rad) < st.tol.lin) {
                return fail(Code::Unsupported, e.0, a);
            }
            let outline = crate::build::polygon(st, &pts, true)?;
            let face = planar_face(st, &[outline])?;
            return crate::build::revolve(st, face, f.o, f.z, ed.t[1] - ed.t[0]);
        }
        _ => return fail(Code::Unsupported, e.0, t),
    }
    let end = ed.v.map(|v| st.v[v as usize].p);
    // how far each end moves along the edge for every step up
    let along = unit(sub(end[1], end[0]), 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 0.0))?;
    let lean = [0, 1].map(|k| {
        let next = adj.e.iter().find(|(x, us)| {
            *x != e.idx() && us.iter().any(|u| u.f == wall.f) && us.iter().all(|u| u.f != opening.f) && st.e[*x as usize].v.contains(&ed.v[k])
        });
        let Some((x, _)) = next else { return 0.0 };
        let x = st.e[*x as usize];
        let at_end = x.v[1] == ed.v[k];
        let d = eval::curve(&st.g, x.c, x.t[at_end as usize]).d1;
        let d = scale(d, if at_end { 1.0 } else { -1.0 });
        let rise = dot(d, up);
        if rise > 0.1 * len(d) { dot(d, along) / rise } else { 0.0 }
    });
    // (the ends may meet on the way up)
    let wide = dist(end[0], end[1]);
    let top = wide + high * (lean[1] - lean[0]);
    let mut pts = alloc::vec![end[0], end[1]];
    if top > 1e-3 * wide {
        pts.push(add(end[1], add(scale(up, high), scale(along, high * lean[1]))));
        pts.push(add(end[0], add(scale(up, high), scale(along, high * lean[0]))));
    } else {
        let h = wide / (lean[0] - lean[1]);
        pts.push(add(end[0], add(scale(up, h), scale(along, h * lean[0]))));
    }
    let outline = crate::build::polygon(st, &pts, true)?;
    let face = planar_face(st, &[outline])?;
    crate::build::extrude(st, face, scale(n, -t))
}

/// `slabs` from the solid grown by t at its opened faces.
fn grown_slabs(st: &mut Store, solid: S, removed: &[u32], t: f64, leaning: &[S]) -> R<S> {
    let op = st.op_begin(51, &bytes(&[t]), &[solid]);
    let (g, _) = offset_faces(st, solid, &|f| if removed.contains(&f) { t } else { 0.0 }, op, Join::Intersection)?;
    st.op_end(op, g);
    let g = valid_or(st, g)?;
    // (the same faces in the same order)
    let (a, b) = (mass::face_uses(st, solid), mass::face_uses(st, g));
    let open: Vec<u32> = a.iter().zip(&b).filter(|x| removed.contains(&x.0.idx())).map(|x| x.1.idx()).collect();
    slabs(st, g, &open, t, (solid, removed), leaning, Vec::new())
}

/// The cutting of `cavity_by_slabs`; `own` is the solid itself, and its opened
/// faces, where `solid` is it grown, `leaning` as for `carve`; `cutters`: what else to cut away.
fn slabs(st: &mut Store, solid: S, removed: &[u32], t: f64, own: (S, &[u32]), leaning: &[S], mut cutters: Vec<S>) -> R<S> {
    let faces = mass::face_uses(st, solid);
    for f in &faces {
        if removed.contains(&f.idx()) {
            continue;
        }
        cutters.push(match st.g.surfs[st.f[f.i()].s as usize] {
            Surf::Plane { f: p } => crate::build::extrude(st, f.fwd(), scale(p.z, if f.rev() { t } else { -t }))?,
            _ => thicken_raw(st, *f, -t)?,
        });
    }
    let adj = adjacency(st, &faces);
    let mut concave: Vec<(S, &Vec<EUse>)> = Vec::new();
    // the concave edges at every vertex, by their direction away from it
    let mut ends: Vec<(u32, V3)> = Vec::new();
    for (e, us) in &adj.e {
        if us.len() != 2 || us.iter().any(|u| removed.contains(&u.f)) {
            continue;
        }
        let es = S::new(Kind::Edge, *e);
        if edge_kind(st, es, us) != 2 {
            continue;
        }
        let ed = st.e[*e as usize];
        concave.push((es, us));
        for k in 0..2 {
            let d = eval::curve(&st.g, ed.c, ed.t[k]).d1;
            ends.push((ed.v[k], unit(if k == 0 { d } else { scale(d, -1.0) }, 1e-300).unwrap_or([0.0; 3])));
        }
    }
    // a ball where concave edges meet at an angle: past the end of a single one, or where
    // two go on in each other, no point has the vertex as its nearest
    let (mut needed, mut others): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
    for &(v, d) in &ends {
        let mut rest = ends.iter().filter(|x| x.0 == v && x.1 != d);
        let bent = rest.clone().count() > 1 || rest.any(|x| dot(x.1, d) > -1.0 + 1e-9);
        let list = if bent { &mut needed } else { &mut others };
        if !list.contains(&v) {
            list.push(v);
        }
    }
    let ball = |st: &mut Store, v: u32| crate::build::sphere(st, Frame { o: st.v[v as usize].p, ..Frame::WORLD }, t);
    if own.0 == solid {
        needed.append(&mut others);
    }
    // What is left depends neither on the order of the cuts nor on how much of a tube the
    // slabs beside it take away already, but on the way there two cutters can only just
    // touch: then the other way round. Last with the vertices passed over, in case one was
    // needed.
    let mark = st.mark();
    let mut first = None;
    for (whole, backwards, all) in [(false, false, false), (true, true, false), (false, true, false), (true, false, true), (false, false, true)] {
        let r = (|| {
            let mut order: Vec<S> = Vec::new();
            for &v in others.iter().filter(|_| all) {
                order.push(ball(st, v)?);
            }
            order.extend_from_slice(&cutters);
            for &(e, us) in &concave {
                let ed = st.e[e.i()];
                let wedge = if whole { None } else { slice(st, e, us, t) };
                order.push(wedge.unwrap_or_else(|| tube(st, ed.c, ed.t[0], ed.t[1], t))?);
            }
            for &v in &needed {
                order.push(ball(st, v)?);
            }
            if backwards {
                order.reverse();
            }
            carve(st, solid, &order, own, t, leaning)
        })();
        if r.is_ok() {
            return r;
        }
        first = first.or(Some(r));
        st.rollback(mark)?;
    }
    first.unwrap_or(fail(Code::Geometry, solid.0, t))
}

/// What the cutters, one after the other, leave of the solid. Its faces inside `own` must
/// lie t away from the walls there, but for those about the rim of an opening: there the
/// wall may end square or round, but at the `leaning` edges not nearer than t.
fn carve(st: &mut Store, solid: S, cutters: &[S], (own, removed): (S, &[u32]), t: f64, leaning: &[S]) -> R<S> {
    let mut cav = solid;
    for &c in cutters {
        cav = boolean::boolean(st, Op::Cut, &[cav, c], 0.0)?;
    }
    let cav = valid_or(st, cav)?;
    let walls = only(&mass::face_uses(st, own), &|f| !removed.contains(&f.idx()));
    let wall = st.shell(&walls)?;
    let open = only(&mass::face_uses(st, own), &|f| removed.contains(&f.idx()));
    let faces = mass::face_uses(st, cav);
    if faces.is_empty() {
        return fail(Code::Geometry, solid.0, 0.0);
    }
    for f in faces {
        let fi = boolean::finfo(st, f, 0, st.tol.lin)?;
        let Some(q) = boolean::inner_point(&fi) else { continue };
        let p = eval::point(&st.g, fi.s, q[0], q[1]);
        let near = crate::query::closest(st, wall, p)?;
        // (outside, the solid's surface only shows where the cavity breaks through a wall)
        let out = boolean::classify_all(st, own, &[p], st.tol.lin)?[0] != 1;
        if abs(near.d - t) <= 1e-3 * t || out && near.d > 10.0 * st.tol.lin {
            continue;
        }
        let mut on = |all: &[S]| -> R<bool> {
            for &o in all {
                if crate::query::closest(st, o, near.pa)?.d <= 10.0 * st.tol.lin {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        if !on(&open)? || (near.d < t && on(leaning)?) {
            return fail(Code::Geometry, f.0, near.d);
        }
    }
    Ok(cav)
}

/// What the slabs of the two faces at concave edge e leave out: the slice of the tube of
/// radius r about it between them. None where the faces do not keep their angles along the
/// edge (or it is no line or circle), or the slice would reach past the circle's axis.
fn slice(st: &mut Store, e: S, us: &[EUse], r: f64) -> Option<R<S>> {
    let ed = st.e[e.i()];
    // the directions into the solid at the start, and the frame they are given in, which
    // goes along the edge
    let (mut dirs, mut frame) = ([[0.0; 3]; 2], [[0.0; 3]; 2]);
    let mut first = [[0.0; 2]; 2];
    for (k, x) in [0.0, 0.31, 0.67, 1.0].into_iter().enumerate() {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * x;
        let p = eval::curve_pt(&st.g, ed.c, t);
        let (rad, ax) = match st.g.curves[ed.c as usize] {
            Curve::Line { d, .. } => {
                let f = Frame::new(p, d, None)?;
                (f.x, cross(f.z, f.x))
            }
            Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a => (toward(&f.o, &p)?, f.z),
            _ => return None,
        };
        for i in 0..2 {
            let n = side(st, e, &us[i], t)?.0;
            let q = [-dot(n, rad), -dot(n, ax)];
            if k == 0 {
                first[i] = q;
                dirs[i] = add(scale(rad, q[0]), scale(ax, q[1]));
                frame = [rad, ax];
            } else if abs(q[0] - first[i][0]) + abs(q[1] - first[i][1]) > 1e-9 {
                return None;
            }
        }
    }
    let mid = unit(add(dirs[0], dirs[1]), 1e-6)?;
    if let Curve::Conic { a, .. } = st.g.curves[ed.c as usize] {
        if [dirs[0], dirs[1], mid].iter().any(|d| a + r * dot(*d, frame[0]) < -1e-12 * a) {
            return None;
        }
    }
    let make = |st: &mut Store| {
        let p0 = eval::curve_pt(&st.g, ed.c, ed.t[0]);
        let v = [p0, madd(p0, dirs[0], r), madd(p0, dirs[1], r)].map(|p| st.vertex(p, 0.0));
        let (o, a, b) = (v[0]?, v[1]?, v[2]?);
        let w = [crate::build::line_edge(st, o, a)?, crate::build::arc3(st, a, madd(p0, mid, r), b)?, crate::build::line_edge(st, b, o)?];
        let w = st.wire(&w)?;
        let face = planar_face(st, &[w])?;
        match st.g.curves[ed.c as usize] {
            Curve::Conic { f, .. } => crate::build::revolve(st, face, f.o, f.z, ed.t[1] - ed.t[0]),
            _ => crate::build::extrude(st, face, sub(eval::curve_pt(&st.g, ed.c, ed.t[1]), p0)),
        }
    };
    Some(make(st))
}

/// The solid tube of radius r about curve c over [t0, t1] (no end caps): a cylinder for
/// a line, a torus sector for a circular arc, a swept disk otherwise.
fn tube(st: &mut Store, c: u32, t0: f64, t1: f64, r: f64) -> R<S> {
    let p0 = eval::curve(&st.g, c, t0);
    let degenerate = |info: f64| Error::new(Code::Degenerate, c, info);
    let along = unit(p0.d1, 1e-300).ok_or(degenerate(0.0));
    match st.g.curves[c as usize] {
        Curve::Line { .. } => {
            let p1 = eval::curve_pt(&st.g, c, t1);
            let d = sub(p1, p0.p);
            let l = len(d);
            let f = Frame::new(p0.p, d, None).ok_or(degenerate(l))?;
            crate::build::cylinder(st, f, r, l)
        }
        Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a => {
            // a disk about the arc's start, in the plane of the circle's axis, revolved
            let rad = toward(&f.o, &p0.p).ok_or(degenerate(0.0))?;
            let df = Frame::new(p0.p, along?, Some(rad)).ok_or(degenerate(0.0))?;
            // (a tube wider than its arc goes as far as the axis: beyond it no point has the
            // arc nearest)
            let disk = if r < a {
                crate::build::disk(st, df, r, madd(p0.p, rad, r))?
            } else {
                let h = sqrt(r * r - a * a);
                let ends = [-h, h].map(|h| st.vertex(madd(f.o, f.z, h), 0.0));
                let (lo, hi) = (ends[0]?, ends[1]?);
                let round = crate::build::arc3(st, lo, madd(p0.p, rad, r), hi)?;
                let axis = crate::build::line_edge(st, hi, lo)?;
                let w = st.wire(&[round, axis])?;
                planar_face(st, &[w])?
            };
            crate::build::revolve(st, disk, f.o, f.z, t1 - t0)
        }
        _ => {
            let df = Frame::new(p0.p, along?, None).ok_or(degenerate(0.0))?;
            let disk = crate::build::disk(st, df, r, madd(p0.p, df.x, r))?;
            let va = st.vertex(p0.p, 0.0)?;
            let vb = st.vertex(eval::curve_pt(&st.g, c, t1), 0.0)?;
            let path = st.edge(c, t0, t1, va, vb, 0.0)?;
            let pw = st.wire(&[path])?;
            crate::sweep::sweep(st, disk, pw, crate::sweep::Mode::Frenet)
        }
    }
}

/// Thicken a face or an open shell (smooth across its internal edges) by t along its
/// normals (t < 0: the other side) into a solid.
pub fn thicken(st: &mut Store, shape: S, t: f64) -> R<S> {
    st.closed_op(|st| thicken_raw(st, shape, t))
}

fn thicken_raw(st: &mut Store, shape: S, t: f64) -> R<S> {
    st.chk(shape, None)?;
    if !t.is_finite() || t == 0.0 || !matches!(shape.kind(), Kind::Face | Kind::Shell) {
        return fail(Code::InvalidArg, NONE, t);
    }
    let mark = st.mark();
    let r = (|| {
        let sh = if shape.kind() == Kind::Face { st.shell(&[shape])? } else { shape };
        let op = st.op_begin(52, &bytes(&[t]), &[shape]);
        let faces = mass::face_uses(st, sh);
        let adj = adjacency(st, &faces);
        let mut news = Vec::new();
        for f in &faces {
            let s = st.f[f.i()].s;
            let ns = offset_surf(st, s, if f.rev() { -t } else { t })?;
            news.push((f.idx(), New { s: ns, d: t }));
        }
        let rb = resurface(st, sh, &news, op)?;
        // free edges get ruled side walls between the edge and its image
        let mut all = flipped(&faces);
        all.extend(mass::face_uses(st, rb.shape));
        let mut sides = M::default();
        for (e, us) in &adj.e {
            if us.len() != 1 || st.e[*e as usize].c == NONE {
                continue;
            }
            let es = S::new(Kind::Edge, *e);
            let ne = S(rb.emap.get(*e).ok_or(Error::new(Code::Internal, *e, 0.0))?);
            let mut sv = [S(0); 2];
            for k in 0..2 {
                let (va, vb) = (st.e[es.i()].v[k], st.e[ne.i()].v[k]);
                sv[k] = match sides.get(va) {
                    Some(x) => S(x),
                    None => {
                        let x = crate::build::line_edge(st, S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb))?;
                        sides.set(va, x.0);
                        x
                    }
                };
            }
            all.push(wall(st, es, ne, sv[0], sv[1])?);
        }
        let sh2 = oriented_shell(st, &mut all, false)?;
        let so = st.solid(&[sh2])?;
        st.op_end(op, so);
        valid_or(st, so)
    })();
    rollback(st, mark, r)
}

/// Side wall between edge a and its offset image b (same direction): planar when the
/// four boundary edges are coplanar (for a closed edge and its image, a flat ring
/// bounded by both: the seam s0 = s1 is no boundary of a plane), otherwise a ruled
/// B-spline surface.
fn wall(st: &mut Store, a: S, b: S, s0: S, s1: S) -> R<S> {
    let (ea, eb) = (st.e[a.i()], st.e[b.i()]);
    let loop_ = [a, s1, b.flip(), s0.flip()];
    let m = st.mark();
    let flat = if s0 != s1 {
        flat_face(st, &loop_)
    } else {
        // the ring's boundary is a and b reversed; the larger one goes first (the outer
        // boundary sets the plane's normal, as the ruled wall's loop would orient it)
        let (wa, wb) = (st.wire(&[a])?, st.wire(&[b.flip()])?);
        let area = |st: &Store, w: S| len(crate::build::newell(&crate::build::wire_samples(st, w, 16)));
        let ws = if area(st, wa) >= area(st, wb) { [wa, wb] } else { [wb, wa] };
        planar_face(st, &ws)
    };
    if let Ok(f) = flat {
        return Ok(f);
    }
    let _ = st.rollback(m);
    let mut hs = Vec::new();
    for e in [ea, eb] {
        hs.push(fit::to_hc(&st.g, e.c, e.t[0], e.t[1])?);
    }
    fit::compat(&mut hs)?;
    let n = hs[0].n();
    let mut cps = Vec::new();
    let mut ws = Vec::new();
    for i in 0..n {
        for h in &hs {
            let (p, w) = h.cp(i);
            cps.push(p);
            ws.push(w);
        }
    }
    let rat = ws.iter().any(|x| abs(x - ws[0]) > 1e-15);
    let s = st.g.nurbs_surf([hs[0].p as u32, 1], [n as u32, 2], &cps, if rat { Some(&ws) } else { None }, &hs[0].kn, &[0.0, 0.0, 1.0, 1.0])?;
    for e in [a, b, s0, s1] {
        if st.pcurve(e, s).is_none() {
            let c = pcurve::compute(st, e, s)?;
            let c2 = if e == s0 && s0 == s1 {
                // seam: forward use at u = 1, reversed use at u = 0
                let u = eval::curve2_pt(&st.g, c, st.e[e.i()].t[0])[0];
                if u < 0.5 { [pcurve::shifted(&mut st.g, c, [1.0, 0.0])?, c] } else { [c, pcurve::shifted(&mut st.g, c, [-1.0, 0.0])?] }
            } else {
                [c, NONE]
            };
            st.add_pcurve(e, s, c2)?;
        }
    }
    let w = st.wire(&loop_)?;
    st.face(s, &[w], 0.0)
}

/// Draft: faces turned by `ang` about their intersection with the neutral plane
/// (point o, normal = pull direction `dir`), so they taper along `dir` (planes turn,
/// cylinders coaxial with `dir` become cones).
pub fn draft(st: &mut Store, solid: S, faces: &[S], dir: V3, o: V3, ang: f64) -> R<S> {
    st.chk(solid, None)?;
    let dz = unit(dir, 1e-300).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
    if !(abs(ang) < HALF_PI - 1e-6) {
        return fail(Code::InvalidArg, NONE, ang);
    }
    let mark = st.mark();
    let r = (|| {
        let uses = mass::face_uses(st, solid);
        let mut news = Vec::new();
        for f in faces {
            st.chk(*f, Some(Kind::Face))?;
            let fu = *uses.iter().find(|u| u.idx() == f.idx()).ok_or(Error::new(Code::InvalidArg, f.0, 0.0))?;
            let sg = if fu.rev() { -1.0 } else { 1.0 };
            let s = st.f[f.i()].s;
            let ns = match st.g.surfs[s as usize] {
                Surf::Plane { f: pf } => {
                    // outward normal n (perpendicular to dir) turns towards dir by ang
                    let n = scale(pf.z, sg);
                    let h = square_part(&n, &dz, 1e-9).ok_or(Error::new(Code::Degenerate, f.0, 1.0))?;
                    // a point of the hinge (the plane's line in the neutral plane): move
                    // from the plane's origin within the plane along dir's projection
                    let w = sub(dz, scale(n, dot(n, dz)));
                    let hinge_pt = madd(pf.o, w, -dot(sub(pf.o, o), dz) / dot(w, dz));
                    let (sa, ca) = sincos(ang);
                    let n2 = add(scale(h, ca), scale(dz, sa));
                    let z = scale(n2, sg);
                    st.g.plane(Frame { o: hinge_pt, x: perp(z), z })?
                }
                Surf::Cyl { f: cf, r } if cross_len(&cf.z, &dz) < 1e-12 => {
                    // the circle in the neutral plane stays; radius shrinks along dir
                    let h = dot(sub(o, cf.o), cf.z);
                    let a = if dot(cf.z, dz) > 0.0 { -ang } else { ang };
                    let a = if sg < 0.0 { -a } else { a };
                    st.g.cone(cf.raised(h), r, a)?
                }
                _ => return fail(Code::Unsupported, f.0, 2.0),
            };
            news.push((f.idx(), New { s: ns, d: 0.0 }));
        }
        let mut prm = alloc::vec![ang];
        prm.extend_from_slice(&dz);
        prm.extend_from_slice(&o);
        for f in faces {
            prm.push(f.idx() as f64);
        }
        let op = st.op_begin(53, &bytes(&prm), &[solid]);
        let rb = resurface(st, solid, &news, op)?;
        st.op_end(op, rb.shape);
        valid_or(st, rb.shape)
    })();
    rollback(st, mark, r)
}

/// Arc-join gap fills: fillets without the concave-corner rules (those corners are rounded
/// differently by an arc join; refused there rather than built another way).
fn gap_fill(st: &mut Store, s: S, gap: &[S], r: f64) -> R<S> {
    blend::blend(st, s, gap, Blend::Fillet(r), &[])
}
