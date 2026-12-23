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
            for x in self.faces.iter_mut() {
                if x.1 == old {
                    x.1 = new;
                    known = true;
                }
            }
            if !known {
                self.faces.push((old, new));
            }
        }
    }

    /// Takes in one step; returns its solid.
    fn step(&mut self, st: &Store, done: Done) -> S {
        self.replaced(st, &done.faces);
        for (e, f) in &done.blends {
            self.blends.push((st.tag(*e), st.tag(*f)));
        }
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
                if st.edges_at(&edges, ed.v[0]).len() != 1 {
                    return decline();
                }
                rims.push(one)
            }
            Curve::Line { .. } | Curve::Conic { .. } => network.push(one),
            _ => return decline(),
        }
    }
    let tags = st.tags(&mass::face_uses(st, solid));
    let mut changes = Changes::default();
    // the blended edges' faces split from a neighbour on the same surface (the seams a
    // Boolean leaves) are merged with it first: a blend's strip may cross where a seam was
    let mut surfaces: Vec<u32> = Vec::new();
    for e in &edges {
        surfaces.extend(st.surfaces(&edge_faces(st, solid, *e)?.map(|x| x.f)));
    }
    let (mut now, merged) = crate::heal::unify_sel(st, solid, Some(&surfaces))?;
    let merged: Vec<(S, S)> = merged.iter().map(|&(old, new)| (S::new(Kind::Face, old), new)).collect();
    changes.replaced(st, &merged);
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
        if let Some(x) = changes.faces.iter().find(|x| x.0 == t) {
            records.push((H::Modified, t, x.1));
        }
    }
    for &(e, f) in &changes.blends {
        records.push((H::Generated, e, f));
    }
    for &(e, _) in &changes.blends {
        records.push((H::Deleted, e, 0));
    }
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
    for &sh in &st.kids(solid).to_vec() {
        let mut faces: Vec<S> = Vec::new();
        let mut hit = false;
        for f in st.kids(sh.fwd()) {
            match replaced.iter().find(|r| r.0.idx() == f.idx()) {
                Some((_, new)) => {
                    // (once for faces merged into one)
                    if !holds(&faces, *new) {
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
            for a in added {
                faces.push(a.xor(sh.rev()));
            }
            placed = true;
        }
        shells.push(st.shell(&faces)?.xor(sh.rev()));
    }
    let out = st.solid(&shells)?.xor(solid.rev());
    if placed && st.check(out).ok() { Ok(out) } else { decline() }
}

fn is_plane(st: &Store, f: S) -> bool {
    matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { .. })
}
