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
use crate::topo::{Edge, Kind, Store, S};
use crate::xform::Tr;
use alloc::vec::Vec;

/// The invalid result of the last failed blend (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LAST: u32 = 0;

mod corners;
mod edge_tool;
mod edges;
mod ends;
mod in_place;
mod reach;
mod section;
mod tools;
mod variable;

use corners::*;
use edge_tool::*;
use edges::*;
use ends::*;
use in_place::direct;
use reach::Reach;
use section::*;
use tools::*;
pub use corners::polyhedron;
pub use edges::faces_of_edge;
pub(crate) use edges::{frame_at, EUse};
pub use variable::{fillet_var, Law};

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
            crate::rollball::blend_chain(st, cur, &comp, b, uses, size)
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
