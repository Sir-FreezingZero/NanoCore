//! Blends made in place: the blend faces built directly and the faces beside them trimmed,
//! without a Boolean. Two kinds are covered:
//!
//!  * closed circular rims standing alone (`rim`);
//!  * networks of lines and arcs between planes, cylinders and cones, with their corners:
//!    `net` recognises the edges, `corner` plans what happens at each vertex, `room` checks
//!    that nothing is in the way, and `rebuild` makes the new faces.
//!
//! Everything else is declined (`decline`), and the tools and Booleans of `tools` do it.

use super::*;
use crate::err::{decline, or_decline};
use gaps::*;
use loops::*;
use net::*;

mod corner;
mod gaps;
mod loops;
mod net;
mod rebuild;
mod rim;
mod room;

/// What a blend made in place gives.
struct Done {
    solid: S,
    /// (old face, new face)
    faces: Vec<(S, S)>,
    /// (blended edge, its blend's face)
    blends: Vec<(S, S)>,
}

/// History (by tags) over the steps of one blend.
#[derive(Default)]
struct Changes {
    /// (face of the given solid, face it became)
    faces: Vec<(u32, u32)>,
    /// (edge, blend face)
    blends: Vec<(u32, u32)>,
}

impl Changes {
    /// Faces replaced by others: also for every original face merged into one of them.
    fn replaced(&mut self, st: &Store, faces: &[(S, S)]) {
        for (old, new) in faces {
            let (old, new) = (st.f[old.i()].tag, st.f[new.i()].tag);
            let mut known = false;
            for x in self.faces.iter_mut().filter(|x| x.1 == old) {
                x.1 = new;
                known = true;
            }
            if !known {
                self.faces.push((old, new));
            }
        }
    }

    /// Takes in one step; returns its solid.
    fn step(&mut self, st: &Store, done: Done) -> S {
        self.replaced(st, &done.faces);
        self.blends.extend(done.blends.iter().map(|(e, f)| (st.e[e.i()].tag, st.f[f.i()].tag)));
        done.solid
    }
}

/// Blends `edges`, grown along their tangent chains, if all of it can be done in place.
/// History as `tools::run` records it. (`from`: see `tangent_chains_from`.)
pub(super) fn direct(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], from: u32) -> Option<S> {
    let mark = st.mark();
    let out = all_in_place(st, solid, edges, b, refs, from);
    if out.is_err() {
        let _ = st.rollback(mark);
    }
    out.ok()
}

fn all_in_place(st: &mut Store, solid: S, given: &[S], b: Blend, refs: &[S], from: u32) -> R<S> {
    let edges = tangent_chains_from(st, solid, given, from)?;
    // (references go with the edges given, in their order)
    if edges.len() != given.len() && !refs.is_empty() {
        return decline();
    }
    let (mut rims, mut network): (Vec<(S, Option<S>)>, Vec<(S, Option<S>)>) = Default::default();
    for (i, &e) in edges.iter().enumerate() {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            return decline();
        }
        let one = (e.fwd(), refs.get(i).copied().filter(|r| *r != S::NONE));
        match st.g.curves[ed.c as usize] {
            Curve::Conic { .. } if ed.v[0] == ed.v[1] => {
                // its vertex is its own
                if edges.iter().filter(|x| st.e[x.i()].v.contains(&ed.v[0])).count() != 1 {
                    return decline();
                }
                rims.push(one)
            }
            Curve::Line { .. } | Curve::Conic { .. } => network.push(one),
            _ => return decline(),
        }
    }
    let tags: Vec<u32> = mass::face_uses(st, solid).iter().map(|f| st.f[f.i()].tag).collect();
    let mut changes = Changes::default();
    // the blended edges' faces split from a neighbour on the same surface (the seams a
    // Boolean leaves) are merged with it first: a blend's strip may cross where a seam was
    let mut surfaces: Vec<u32> = Vec::new();
    for e in &edges {
        surfaces.extend(edge_faces(st, solid, *e)?.iter().map(|x| st.f[x.f.i()].s));
    }
    let (mut now, merged) = crate::heal::unify_sel(st, solid, Some(&surfaces))?;
    changes.replaced(st, &merged.iter().map(|&(old, new)| (S::new(Kind::Face, old), new)).collect::<Vec<_>>());
    if !network.is_empty() {
        let done = rebuild::network(st, now, &network, b)?;
        now = changes.step(st, done);
    }
    for (e, reference) in rims {
        let done = rim::rim(st, now, e, b, reference)?;
        now = changes.step(st, done);
    }
    let mut records: Vec<(H, u32, u32)> = Vec::new();
    for t in tags {
        records.extend(changes.faces.iter().find(|x| x.0 == t).map(|x| (H::Modified, t, x.1)));
    }
    records.extend(changes.blends.iter().map(|&(e, f)| (H::Generated, e, f)));
    records.extend(changes.blends.iter().map(|&(e, _)| (H::Deleted, e, 0)));
    record_blend(st, solid, given, b, &records, now)?;
    Ok(now)
}

/// The two faces of a blended edge, the one the first distance is measured on (if named)
/// first.
fn by_reference(mut faces: [EUse; 2], reference: Option<S>) -> R<[EUse; 2]> {
    if let Some(r) = reference {
        if faces[1].f.idx() == r.idx() {
            faces.swap(0, 1);
        } else if faces[0].f.idx() != r.idx() {
            return decline();
        }
    }
    Ok(faces)
}

/// The solid with faces replaced and `added` put into the one shell they are in, checked.
fn with_faces(st: &mut Store, solid: S, replaced: &[(S, S)], added: &[S]) -> R<S> {
    let mut shells = Vec::new();
    let mut placed = false;
    for sh in st.kids(solid).to_vec() {
        let mut faces: Vec<S> = Vec::new();
        let mut hit = false;
        for f in st.kids(sh.fwd()) {
            match replaced.iter().find(|r| r.0.idx() == f.idx()) {
                Some((_, new)) => {
                    // (once for faces merged into one)
                    if !faces.iter().any(|x| x.idx() == new.idx()) {
                        faces.push(new.xor(f.rev()));
                    }
                    hit = true;
                }
                None => faces.push(*f),
            }
        }
        if hit {
            if placed {
                return decline();
            }
            faces.extend(added.iter().map(|a| a.xor(sh.rev())));
            placed = true;
        }
        shells.push(st.shell(&faces)?.xor(sh.rev()));
    }
    let out = st.solid(&shells)?.xor(solid.rev());
    if placed && st.check(out).ok() { Ok(out) } else { decline() }
}

/// A plane face's plane: its normal away from the material, and its height along that.
fn plane_of(st: &Store, f: S) -> Option<(V3, f64)> {
    let Surf::Plane { f: p } = st.g.surfs[st.f[f.i()].s as usize] else { return None };
    let n = if f.rev() { scale(p.z, -1.0) } else { p.z };
    Some((n, dot(n, p.o)))
}

fn is_plane(st: &Store, f: S) -> bool {
    matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { .. })
}
