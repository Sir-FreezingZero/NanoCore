//! What a tool that meets more of the solid than the faces at its edge's ends really does
//! there.

use super::*;

/// An edge with its tool, and the solid.
pub(super) struct Reach<'a> {
    pub solid: S,
    pub edge: S,
    pub faces: &'a [EUse; 2],
    pub convex: bool,
    /// the tool may end in a plane face square to the edge that ends the solid there
    pub flush: bool,
    /// the middle of the blend at places along the edge (none if its section changes)
    pub middles: &'a [V3],
}

/// The part of the solid the tool takes (or for a fill, of the tool outside the solid), at the
/// edge.
struct Part {
    solid: S,
    /// there are no others
    alone: bool,
}

/// What the faces of that part show.
struct Findings {
    /// what stands on the edge's faces inside the blend, carried on through it
    carried: Vec<S>,
    /// something that cannot be carried on, or the tool's end inside the material (the air,
    /// for a fill): it stopped short
    bad: bool,
}

impl Reach<'_> {
    /// The part of an edge's tool that belongs to it. A hole or a pocket in the blend's way
    /// notches it, a face narrower than the blend is used up. What the tool finds across a gap
    /// (another wall, past the one the edge is on) is left alone: only the piece at the edge
    /// counts. Where something stands on one of the two faces inside the blend (a boss over the
    /// contact line; for a concave edge a hole in the floor), the blend ends at its walls,
    /// carried on down (up) into the blend: that needs a plane with walls square to it,
    /// anything else is not supported.
    pub fn of(&self, st: &mut Store, tool: S) -> R<S> {
        self.blend_is_there(st)?;
        let ends = self.end_planes(st, tool);
        let part = self.part_at_edge(st, tool)?;
        let found = self.look(st, part.solid, &ends)?;
        if found.carried.is_empty() {
            return self.whole(st, tool, part, found);
        }
        // (carved, it can be in several pieces)
        let args = [&[tool], &found.carried[..]].concat();
        let carved = boolean(st, Op::Cut, &args, 0.0)?;
        let pieces = st.explore(carved, Kind::Solid);
        let tool = self.at_edge(st, &pieces)?;
        let part = self.part_at_edge(st, tool)?;
        let found = self.look(st, part.solid, &ends)?;
        if found.carried.is_empty() { self.whole(st, tool, part, found) } else { self.no() }
    }

    fn no<T>(&self) -> R<T> {
        fail(Code::Unsupported, self.edge.0, 7.0)
    }

    /// The tool, or only the part of it at the edge, if all of the edge gets its blend.
    fn whole(&self, st: &Store, tool: S, part: Part, found: Findings) -> R<S> {
        let ed = st.e[self.edge.i()];
        for k in 0..9 {
            let p = eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * (0.02 + 0.12 * k as f64));
            if found.bad || classify(st, part.solid, p, 10.0 * st.tol.lin)? != 2 {
                return self.no();
            }
        }
        Ok(if part.alone { tool } else { part.solid })
    }

    /// Somewhere away from the edge's ends the blend itself must be there, not only its two
    /// borders on either side of a wall thinner than it.
    fn blend_is_there(&self, st: &Store) -> R<()> {
        let there = if self.convex { 1 } else { 0 };
        if self.middles.is_empty() || classify_all(st, self.solid, self.middles, st.tol.lin)?.contains(&there) { Ok(()) } else { self.no() }
    }

    /// Distance of a point from the surface of one of the edge's faces.
    fn off(&self, st: &Store, u: &EUse, p: V3) -> f64 {
        eval::invert(&st.g, st.f[u.f.i()].s, p, None, [-1e9, 1e9, -1e9, 1e9]).2
    }

    /// The planes the tool ends in past the edge's ends (`flush`: or in a face that ends the
    /// solid there): each has a corner on both faces.
    fn end_planes(&self, st: &Store, tool: S) -> Vec<Frame> {
        let ed = st.e[self.edge.i()];
        let near = 10.0 * st.tol.lin;
        let past = [0, 1].map(|k| self.flush && square_end(st, self.solid, ed.v[k], leaving(st, self.edge, ed.t[k])));
        let ends = ed.t.map(|t| eval::curve_pt(&st.g, ed.c, t));
        let mut out: Vec<Frame> = Vec::new();
        for f in mass::face_uses(st, tool) {
            let Surf::Plane { f: plane } = st.g.surfs[st.f[f.i()].s as usize] else { continue };
            let corners: Vec<V3> = st.explore(f, Kind::Vertex).iter().map(|w| st.v[w.i()].p).collect();
            let crosses = |p: &V3| (0..2).all(|k| past[k] || dist(ends[k], *p) > 100.0 * st.tol.lin) && self.faces.iter().all(|u| self.off(st, u, *p) <= near);
            let lies_in_one = || self.faces.iter().any(|u| corners.iter().all(|p| self.off(st, u, *p) <= near));
            if corners.iter().any(crosses) && !lies_in_one() {
                out.push(plane);
            }
        }
        out
    }

    /// Of several solids the one the middle of the edge is on.
    fn at_edge(&self, st: &Store, solids: &[S]) -> R<S> {
        let ed = st.e[self.edge.i()];
        let middle = eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
        solids.iter().copied().find(|s| matches!(classify(st, *s, middle, 10.0 * st.tol.lin), Ok(2))).map_or_else(|| self.no(), Ok)
    }

    fn part_at_edge(&self, st: &mut Store, tool: S) -> R<Part> {
        let taken = if self.convex { boolean(st, Op::Common, &[self.solid, tool], 0.0)? } else { boolean(st, Op::Cut, &[tool, self.solid], 0.0)? };
        let all = st.explore(taken, Kind::Solid);
        Ok(Part { solid: self.at_edge(st, &all)?, alone: all.len() == 1 })
    }

    /// Looks at the faces of the part at the edge: on the edge's own faces' surfaces, a face
    /// off the solid's boundary is where something stands on that face.
    fn look(&self, st: &mut Store, part: S, ends: &[Frame]) -> R<Findings> {
        let tol = st.tol.lin;
        let box_ = mass::bbox(st, part)?;
        let size = dist([box_[0], box_[1], box_[2]], [box_[3], box_[4], box_[5]]);
        let mut found = Findings { carried: Vec::new(), bad: false };
        for f in mass::face_uses(st, part) {
            let info = finfo(st, f, 0, tol)?;
            let Some(&(_, uv)) = interior_uvs(&info, false).first() else { continue };
            let p = eval::point(&st.g, info.s, uv[0], uv[1]);
            let of = self.faces.iter().find(|u| self.off(st, u, p) <= tol);
            if of.is_none() && !ends.iter().any(|c| abs(dot(sub(p, c.o), c.z)) <= tol) || classify(st, self.solid, p, tol)? == 2 {
                continue;
            }
            let plane = of.map(|u| (u, st.g.surfs[st.f[u.f.i()].s as usize]));
            let Some((u, Surf::Plane { f: plane })) = plane else {
                // (what shows on a curved face may go with a plane's)
                found.bad = true;
                continue;
            };
            // from the face into the blend
            let into = if u.f.rev() == self.convex { plane.z } else { scale(plane.z, -1.0) };
            if !self.stands_square(st, f, into, size)? {
                return self.no();
            }
            found.carried.push(build::extrude(st, f, scale(into, size))?);
        }
        Ok(found)
    }

    /// Whether what meets a face in the outline f has walls square to it: a little way out
    /// along the normal each of the outline's edges is still on the solid's boundary.
    fn stands_square(&self, st: &Store, f: S, into: V3, size: f64) -> R<bool> {
        let tol = st.tol.lin;
        for x in st.explore(f, Kind::Edge) {
            let xd = st.e[x.i()];
            if xd.c != NONE {
                let p = eval::curve_pt(&st.g, xd.c, 0.5 * (xd.t[0] + xd.t[1]));
                if classify(st, self.solid, p, tol)? == 2 && classify(st, self.solid, madd(p, into, -1e-3 * size), tol)? != 2 {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}
