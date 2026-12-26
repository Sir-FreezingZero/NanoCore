//! Stages 2 and 3: edges and section curves cut into pieces, coincident pieces merged.

use super::*;

/// Pieces between the same two vertices, whichever way.
fn key(v: [u32; 2]) -> u64 {
    ((v[0].min(v[1]) as u64) << 32) | v[0].max(v[1]) as u64
}

/// Cuts sorted along their edge, one for each vertex where the same comes several times running.
fn in_order(cuts: &mut Vec<(f64, u32)>) {
    sort_places(cuts);
    cuts.dedup_by(|a, b| a.1 == b.1);
}

impl Pipeline<'_> {
    /// Registers a new piece: edge e between its vertices v, cut from the edge src.
    fn new_piece(&mut self, e: S, v: [u32; 2], src: u32) -> u32 {
        let id = self.pieces.len() as u32;
        self.pieces.push(Piece { e, v, src });
        let key = key(v);
        self.pkeys.insert(self.pkeys.partition_point(|x| x.0 < key), (key, id));
        id
    }

    /// The registered piece with ends v and midpoint m, if there is one, and whether it runs
    /// the way of the direction dm there. One of argument `own` only where it is the very same
    /// place: two edges of one argument are two, however thin the face between them.
    pub(super) fn piece_lookup(&self, v: [u32; 2], m: V3, dm: V3, own: u32) -> Option<(u32, bool)> {
        let key = key(v);
        let mut i = self.pkeys.partition_point(|x| x.0 < key);
        while i < self.pkeys.len() && self.pkeys[i].0 == key {
            let pid = self.pkeys[i].1;
            i += 1;
            let src = self.eslot.get(self.pieces[pid as usize].src);
            let twin = own != NONE && src.is_some_and(|x| self.edges[x as usize].1 == own);
            let ed = self.st.e[self.pieces[pid as usize].e.i()];
            let reach = if twin { self.st.tol.lin } else { 10.0 * self.tol + ed.tol };
            if ed.c != NONE && eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], m).1 <= reach {
                return Some((pid, self.same_dir(pid, v, m, dm)));
            }
        }
        None
    }

    /// Whether a piece from v[0] to v[1] through m (direction dm there) runs the way the
    /// registered piece pid does: by its end vertices, or for a closed piece (both ends
    /// one vertex, where they cannot tell) by the two curves' directions at m.
    fn same_dir(&self, pid: u32, v: [u32; 2], m: V3, dm: V3) -> bool {
        let pc = &self.pieces[pid as usize];
        if v[0] != v[1] {
            return pc.v == v;
        }
        let pe = pc.e;
        let ed = self.st.e[pe.i()];
        let t = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], m).0;
        let d = eval::curve(&self.st.g, ed.c, t).d1;
        dot(if pe.rev() { scale(d, -1.0) } else { d }, dm) >= 0.0
    }

    /// The arguments' own vertices (the first `own` of the pool) take the place of vertices
    /// found beside them, nearer than the two are known to: with loose edges a crossing next to
    /// a corner is the corner, and a piece from one to the other would be no edge at all.
    fn settle(&mut self, own: usize) {
        let mut moved = IdMap::new(16);
        for k in own..self.pool.len() {
            let (p, v) = self.pool[k];
            let near = |x: &&(V3, u32)| dist(p, x.0) <= self.st.v[v as usize].tol + self.st.v[x.1 as usize].tol;
            let nearest = self.pool[..own].iter().filter(near).fold(None, |b: Option<(f64, u32)>, x| {
                let d = dist(p, x.0);
                if b.is_some_and(|b| b.0 <= d) { b } else { Some((d, x.1)) }
            });
            if let Some((d, w)) = nearest {
                crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, w), d * 1.01);
                moved.insert(v, w);
            }
        }
        let now = |v: &mut u32| if let Some(w) = moved.get(*v) { *v = w };
        self.pool.retain(|x| moved.get(x.1).is_none());
        self.splits.iter_mut().flatten().for_each(|x| now(&mut x.1));
        self.hits.iter_mut().for_each(|x| now(&mut x.2));
        self.pending.iter_mut().flat_map(|x| &mut x.crossings).for_each(|x| now(&mut x.1));
    }

    pub(super) fn cut_edges(&mut self) -> R<()> {
        self.settle(self.own);
        self.epieces = Tab((0..self.edges.len()).map(|_| Vec::new()).collect());
        for slot in 0..self.edges.len() {
            let (e, own) = self.edges[slot];
            let ed = self.st.e[e.i()];
            let (v0, v1) = (self.cv(ed.v[0]), self.cv(ed.v[1]));
            if ed.c == NONE {
                // degenerate edges stay local to their face; a merged pole vertex gives a
                // copy on the merged vertex (same 2D curves)
                let x = if v0 == ed.v[0] {
                    e
                } else {
                    let vs = S::new(Kind::Vertex, v0);
                    let x = self.st.edge(NONE, ed.t[0], ed.t[1], vs, vs, ed.tol)?;
                    self.st.copy_pcurves(e, x)?;
                    x
                };
                let id = self.pieces.len() as u32;
                self.pieces.push(Piece { e: x, v: [v0, v1], src: e.idx() });
                self.epieces[slot].push((id, true, ed.t[0], ed.t[1]));
                continue;
            }
            // a split at the edge's own end vertex is no split (tangential contacts give
            // only approximate parameters there)
            let mut sp = self.splits[slot].clone();
            sp.retain(|&(_, v)| v != v0 && v != v1);
            // a contact where the edge only touches gives its parameter to the root of the
            // tolerance: there the vertex says where on the edge it is
            for x in sp.iter_mut() {
                let p = self.st.v[x.1 as usize].p;
                let q = eval::curve_pt(&self.st.g, ed.c, x.0);
                if dist(p, q) > self.tol {
                    let (t, d) = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], p);
                    if d < 0.1 * dist(p, q) && abs(t - x.0) < 1e-2 * (ed.t[1] - ed.t[0]) {
                        x.0 = t;
                    }
                }
            }
            sp.retain(|&(t, _)| t > ed.t[0] && t < ed.t[1]);
            in_order(&mut sp);
            let mut ts = alloc::vec![(ed.t[0], v0)];
            ts.extend(sp);
            ts.push((ed.t[1], v1));
            let unchanged = ts.len() == 2 && v0 == ed.v[0] && v1 == ed.v[1];
            for k in 0..ts.len() - 1 {
                let (ta, va) = ts[k];
                let (tb, vb) = ts[k + 1];
                if tb - ta <= 1e-12 * (1.0 + abs(ta)) {
                    continue;
                }
                let m = eval::curve_pt(&self.st.g, ed.c, 0.5 * (ta + tb));
                let (pid, same) = match self.piece_lookup([va, vb], m, eval::curve(&self.st.g, ed.c, 0.5 * (ta + tb)).d1, own) {
                    Some(known) => known,
                    None if unchanged => (self.new_piece(e, [va, vb], e.idx()), true),
                    None => {
                        let ends = [va, vb].map(|v| S::new(Kind::Vertex, v));
                        let x = self.st.edge(ed.c, ta, tb, ends[0], ends[1], ed.tol)?;
                        for v in ends {
                            crate::pcurve::raise_vtol(self.st, v, ed.tol);
                        }
                        // pcurves: same parameter, so the original 2D curves serve
                        self.st.copy_pcurves(e, x)?;
                        (self.new_piece(x, [va, vb], e.idx()), true)
                    }
                };
                self.epieces[slot].push((pid, same, ta, tb));
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------- sections

    /// Cuts the branches found by `face_face` into pieces (after the edges are cut, so a
    /// piece along an edge is that edge's piece).
    pub(super) fn cut_sections(&mut self) -> R<()> {
        self.join_hits();
        for section in core::mem::take(&mut self.pending) {
            let mut branch = section.branch;
            let mut cuts = self.vertices_on(&section);
            if !branch.closed {
                self.end_vertices(&section, &mut cuts)?;
            } else if !cuts.is_empty() {
                self.restart(&section, &mut branch, &mut cuts)?;
            }
            for (t, v) in self.runs(&branch, cuts)? {
                self.section_piece(section.faces, &branch, t, v)?;
            }
        }
        Ok(())
    }

    /// Puts every vertex where an edge of one face of a section passes the other face on
    /// the section's branches: it is where they enter or leave the face. The edge runs off
    /// its own faces by up to its tolerance, and where it or the two faces meet at a small
    /// angle the branches run by at a multiple of that (`band_surf_surf`, `band_curve_surf`):
    /// a vertex on none of them belongs to the nearest within it, and covers the gap from
    /// then on.
    fn join_hits(&mut self) {
        let mut pending = core::mem::take(&mut self.pending);
        // (the branches of two faces follow one another)
        for group in pending.chunk_by_mut(|x, y| x.faces == y.faces) {
            let [a, b] = group[0].faces;
            for (slot, v) in self.hits_between(a, b) {
                let (p, reach) = (self.st.v[v as usize].p, 10.0 * self.tol + self.st.v[v as usize].tol);
                let g = &self.st.g;
                let places: Vec<(f64, f64)> = group.iter().map(|x| eval::project_curve(g, x.branch.c, x.branch.t[0], x.branch.t[1], p)).collect();
                let nearest = places.iter().fold(f64::INFINITY, |m, x| m.min(x.1));
                let mut within = reach;
                if nearest > reach {
                    let on = [a, b].map(|x| { let s = self.faces[x].s; let (uv, d) = g.nearest(s, p, None); ((s, uv), d) });
                    let off = on[0].1 + on[1].1;
                    let e = self.st.e[self.edges[slot as usize].0.i()];
                    let t = eval::project_curve(g, e.c, e.t[0], e.t[1], p).0;
                    // (of the two faces, the edge passes the one it is less along)
                    let through = on.iter().map(|x| isect::band_curve_surf(g, e.c, t, x.0 .0, x.0 .1, off)).fold(f64::INFINITY, f64::min);
                    let by = isect::band_surf_surf(g, on[0].0, on[1].0, off) + through;
                    // (only for an edge really off its faces: on exact ones the branches pass
                    // through it. Beyond a hundred times that the faces run along each other,
                    // and the point says nothing)
                    if off <= self.tol || nearest > reach + 2.0 * by.min(50.0 * off) {
                        continue;
                    }
                    within = nearest;
                    crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), nearest * 1.01);
                }
                for (section, (t, d)) in group.iter_mut().zip(places) {
                    if d <= within {
                        section.crossings.push((t, v));
                    }
                }
            }
        }
        self.pending = pending;
    }

    /// Where an edge of either face passes the other: (edge slot, vertex), each vertex once.
    pub(super) fn hits_between(&self, a: usize, b: usize) -> Vec<(u32, u32)> {
        let [ea, eb] = [a, b].map(|x| self.st.explore(self.faces[x].f, Kind::Edge));
        let mut out = Vec::new();
        for &(slot, face, v) in &self.hits {
            let e = self.edges[slot as usize].0;
            let edges = if face as usize == b { &ea } else if face as usize == a { &eb } else { continue };
            if holds(edges, e) && !out.iter().any(|x: &(u32, u32)| x.1 == v) {
                out.push((slot, v));
            }
        }
        out
    }

    /// The vertices a branch passes: (parameter, vertex).
    fn vertices_on(&self, section: &Section) -> Vec<(f64, u32)> {
        let ([a, b], br) = (section.faces, &section.branch);
        let mut out = section.crossings.clone();
        // only points in both faces' boxes can be on the branch's pieces (which lie in both
        // faces): the projections (the costly part) are spared the rest
        let (ba, bb) = (&self.faces[a].b3, &self.faces[b].b3);
        let reach = |v: u32| 10.0 * self.tol + self.st.v[v as usize].tol;
        let near = |p: V3, m: f64| (0..3).all(|k| p[k] >= ba[k].max(bb[k]) - m && p[k] <= ba[k + 3].min(bb[k + 3]) + m);
        // (so are points away from a spline: outside the boxes of its pieces' control points)
        let boxes = isect::piece_boxes(&self.st.g, br.c, br.t);
        let on_branch = |p: V3, v: u32| {
            if !near(p, reach(v)) || !boxes.as_ref().is_none_or(|b| b.iter().any(|b| box_dist(b, p) <= reach(v))) {
                return None;
            }
            let (t, d) = eval::project_curve(&self.st.g, br.c, br.t[0], br.t[1], p);
            (d <= reach(v)).then_some((t, v))
        };
        // any other vertex on the branch inside both faces (crossings of imprinted edges,
        // tangential contacts) cuts it too
        for &(p, v) in &self.pool {
            if !out.iter().any(|x| x.1 == v) {
                out.extend(on_branch(p, v).filter(|_| self.point_in(a, p, reach(v)) != 0 && self.point_in(b, p, reach(v)) != 0));
            }
        }
        out
    }

    /// An open branch ending at a tangential contact (where arms of the curve cross, e.g. a
    /// lobe through the contact and back to it): the end is a vertex, at each end it meets,
    /// even when the projection found the vertex at the other end only.
    fn end_vertices(&mut self, section: &Section, cuts: &mut Vec<(f64, u32)>) -> R<()> {
        let br = &section.branch;
        for end in br.t {
            let p = eval::curve_pt(&self.st.g, br.c, end);
            let within = |q: V3, v: u32| dist(q, p) <= 10.0 * self.tol + self.st.v[v as usize].tol;
            let here = |x: &&(f64, u32)| within(self.st.v[x.1 as usize].p, x.1);
            // the same point again only if the curve goes away in between
            let away = |x: &(f64, u32)| !within(eval::curve_pt(&self.st.g, br.c, 0.5 * (x.0 + end)), x.1);
            if cuts.iter().filter(here).any(|x| !away(x)) {
                continue;
            }
            let v = match cuts.iter().find(here) {
                Some(x) => x.1,
                None if section.faces.iter().all(|&x| self.point_in(x, p, 10.0 * self.tol) == 1) => self.vtx(p)?,
                None => continue,
            };
            cuts.push((end, v));
        }
        Ok(())
    }

    /// A traced closed branch is a B-spline over one period, not periodic: fitted again to
    /// start at its first vertex, so no piece runs past its end.
    fn restart(&mut self, section: &Section, br: &mut isect::Branch, cuts: &mut [(f64, u32)]) -> R<()> {
        let period = br.t[1] - br.t[0];
        let (t, v) = cuts.iter().fold(cuts[0], |a, &b| if b.0 < a.0 { b } else { a });
        if !matches!(self.st.g.curves[br.c as usize], Curve::Nurbs(_)) || t - br.t[0] <= 1e-9 * period || br.t[1] - t <= 1e-9 * period {
            return Ok(());
        }
        let [sa, sb] = section.faces.map(|x| self.faces[x].s);
        *br = isect::restart_closed(&mut self.st.g, br, t, sa, sb, self.tol)?;
        for x in cuts {
            x.0 = if x.1 == v { br.t[0] } else { eval::project_curve(&self.st.g, br.c, br.t[0], br.t[1], self.st.v[x.1 as usize].p).0 };
        }
        Ok(())
    }

    /// The runs of a branch between its vertices: (range, vertices), or the whole of
    /// a closed one that passes none (no vertices).
    fn runs(&mut self, br: &isect::Branch, mut cuts: Vec<(f64, u32)>) -> R<Vec<([f64; 2], [u32; 2])>> {
        in_order(&mut cuts);
        let between = |a: (f64, u32), b: (f64, u32)| ([a.0, b.0], [a.1, b.1]);
        let mut out = Vec::new();
        for w in cuts.windows(2) {
            out.push(between(w[0], w[1]));
        }
        if !br.closed {
            return Ok(out);
        }
        let period = br.t[1] - br.t[0];
        let (Some(&first), Some(&last)) = (cuts.first(), cuts.last()) else {
            return Ok(alloc::vec![(br.t, [NONE; 2])]);
        };
        // (the same vertex at both ends of the period closes it already)
        if cuts.len() == 1 || first.1 != last.1 {
            out.push(between(last, (first.0 + period, first.1)));
        } else if let Some(x) = out.last_mut() {
            x.0[1] = first.0 + period;
        }
        // a B-spline is not periodic: a run past its end is split there (at a new vertex)
        // instead of extrapolated
        if matches!(self.st.g.curves[br.c as usize], Curve::Nurbs(_)) {
            let e = 1e-9 * period;
            let mut within = Vec::new();
            for ([a, b], [va, vb]) in out {
                if b <= br.t[1] + e {
                    within.push(([a, b], [va, vb]));
                } else if a >= br.t[1] - e {
                    within.push(([a - period, b - period], [va, vb]));
                } else if b - period <= br.t[0] + e {
                    within.push(([a, br.t[1]], [va, vb]));
                } else {
                    let w = self.vtx(eval::curve_pt(&self.st.g, br.c, br.t[0]))?;
                    within.push(([a, br.t[1]], [va, w]));
                    within.push(([br.t[0], b - period], [w, vb]));
                }
            }
            out = within;
        }
        Ok(out)
    }

    /// One run of a section as a piece in both faces, if it lies in them.
    fn section_piece(&mut self, faces: [usize; 2], br: &isect::Branch, t: [f64; 2], mut v: [u32; 2]) -> R<()> {
        if t[1] - t[0] <= 1e-12 * (1.0 + abs(t[0])) {
            return Ok(());
        }
        let middle = eval::curve(&self.st.g, br.c, 0.5 * (t[0] + t[1]));
        if faces.iter().any(|&x| self.point_in(x, middle.p, 10.0 * self.tol) == 0) {
            return Ok(());
        }
        if v[0] == NONE {
            v = [self.vtx(eval::curve_pt(&self.st.g, br.c, t[0]))?; 2];
        }
        let id = match self.piece_lookup(v, middle.p, middle.d1, NONE) {
            Some((id, _)) => id,
            None => {
                let [sa, sb] = faces.map(|x| self.faces[x].s);
                let tol = if matches!(self.st.g.curves[br.c as usize], Curve::Nurbs(_)) { isect::deviation(&self.st.g, br.c, t, sa, sb) * 1.5 } else { 0.0 };
                let ends = v.map(|v| S::new(Kind::Vertex, v));
                let e = self.st.edge(br.c, t[0], t[1], ends[0], ends[1], tol)?;
                for k in 0..2 {
                    // (a vertex that was there already can be a little off the branch)
                    let off = dist(eval::curve_pt(&self.st.g, br.c, t[k]), self.st.v[v[k] as usize].p);
                    crate::pcurve::raise_vtol(self.st, ends[k], max(tol, off * 1.01));
                }
                let id = self.new_piece(e, v, NONE);
                if self.op != NONE {
                    for x in faces {
                        let (from, to) = (self.st.f[self.faces[x].f.i()].tag, self.st.e[e.i()].tag);
                        self.st.op_rec(self.op, H::Generated, from, to)?;
                    }
                }
                self.sections.push(id);
                let normals = faces.map(|x| self.st.g.normal_near(self.faces[x].s, middle.p).unwrap_or([0.0; 3]));
                if len(cross(normals[0], normals[1])) > 0.01 {
                    self.crossings.push(e.idx());
                }
                id
            }
        };
        for x in faces {
            if !self.inner[x].contains(&id) {
                self.inner[x].push(id);
            }
        }
        Ok(())
    }

    /// Pieces of edges lying in another face's surface that fall inside that face.
    pub(super) fn imprints(&mut self) -> R<()> {
        for k in 0..self.on.len() {
            let (slot, fidx) = self.on[k];
            for &(pid, ..) in &self.epieces[slot as usize].clone() {
                let pe = self.pieces[pid as usize].e;
                let ed = self.st.e[pe.i()];
                let m = self.st.middle_of(&ed);
                if self.point_in(fidx as usize, m, 10.0 * self.tol) != 0 && !self.inner[fidx as usize].contains(&pid) {
                    self.inner[fidx as usize].push(pid);
                }
            }
        }
        Ok(())
    }
}
