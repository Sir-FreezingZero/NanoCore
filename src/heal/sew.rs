//! Faces sewn along edges that coincide within a tolerance.

use super::*;

struct Sewing<'a> {
    st: &'a mut Store,
    faces: &'a [S],
    tol: f64,
    /// the vertices left, with their points; `canon` maps every vertex to one of them
    pool: Vec<(V3, u32)>,
    canon: IdMap,
    /// edges other edges end inside: where (parameter, vertex)
    junctions: Vec<(u32, Vec<(f64, u32)>)>,
    /// the pieces those edges are split into, in order
    pieces: Vec<(u32, Vec<S>)>,
    /// the edges left: (end vertices, edge, middle point); `merged` maps every edge to its
    /// use of one of them
    edges: Vec<(u64, S, V3)>,
    merged: IdMap,
}

pub(super) fn sew_faces(st: &mut Store, faces: &[S], tol: f64) -> R<S> {
    let mut s = Sewing { st, faces, tol, pool: Vec::new(), canon: IdMap::new(64), junctions: Vec::new(), pieces: Vec::new(), edges: Vec::new(), merged: IdMap::new(64) };
    s.merge_vertices();
    s.find_junctions()?;
    s.merge_edges()?;
    let mut sewn = Vec::new();
    for f in faces {
        sewn.extend(s.new_face(*f)?);
    }
    for f in &sewn {
        cover(st, *f);
    }
    shells(st, &sewn)
}

impl Sewing<'_> {
    /// The vertex a vertex became.
    fn vertex(&self, v: u32) -> u32 {
        self.canon.get(v).unwrap_or(v)
    }

    fn merge_vertices(&mut self) {
        for f in self.faces {
            for v in self.st.explore(*f, Kind::Vertex) {
                if self.canon.get(v.idx()).is_some() {
                    continue;
                }
                let vd = self.st.v[v.i()];
                let near = self.pool.iter().find(|(q, w)| dist(*q, vd.p) <= self.tol + vd.tol + self.st.v[*w as usize].tol).map(|x| x.1);
                if let Some(w) = near {
                    let d = dist(self.st.v[w as usize].p, vd.p) + vd.tol;
                    raise(self.st, w, d * 1.01);
                } else {
                    self.pool.push((vd.p, v.idx()));
                }
                self.canon.insert(v.idx(), near.unwrap_or(v.idx()));
            }
        }
    }

    /// A vertex inside an edge (another face's edge ends there: a T-junction) splits it, so
    /// the coincident pieces of the two sides end at the same vertices and pair.
    fn find_junctions(&mut self) -> R<()> {
        let mut seen = IdMap::new(64);
        for f in self.faces {
            for e in self.st.explore(*f, Kind::Edge) {
                let ed = self.st.e[e.i()];
                if !seen.insert(e.idx(), 1) || ed.c == NONE {
                    continue;
                }
                // (a B-spline's control hull bounds it, cheaply)
                let bounds = match eval::curve_hull(&self.st.g, ed.c, ed.t[0], ed.t[1]) {
                    Some(b) => b,
                    None => mass::bbox(self.st, e)?,
                };
                let ends = ed.v.map(|v| self.vertex(v));
                let mut on: Vec<(f64, u32)> = Vec::new();
                for &(p, w) in &self.pool {
                    let r = self.tol + ed.tol + self.st.v[w as usize].tol;
                    if ends.contains(&w) || (0..3).any(|k| p[k] < bounds[k] - r || p[k] > bounds[k + 3] + r) {
                        continue;
                    }
                    let (t, d) = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], p);
                    if d <= r && t > ed.t[0] && t < ed.t[1] && ends.iter().all(|v| dist(p, self.st.v[*v as usize].p) > r) {
                        on.push((t, w));
                    }
                }
                if !on.is_empty() {
                    crate::math::sort_by(&mut on, |x, y| x.0 < y.0);
                    self.junctions.push((e.idx(), on));
                }
            }
        }
        Ok(())
    }

    fn merge_edges(&mut self) -> R<()> {
        for f in self.faces {
            for e in self.st.explore(*f, Kind::Edge) {
                if self.merged.get(e.idx()).is_some() || self.pieces.iter().any(|x| x.0 == e.idx()) {
                    continue;
                }
                let ed = self.st.e[e.i()];
                let [a, b] = ed.v.map(|v| self.vertex(v));
                if ed.c == NONE {
                    // degenerate: local to its face, moved onto the merged vertex
                    let new = if a == ed.v[0] { e.fwd() } else { copy_edge(self.st, e.fwd(), a, b)? };
                    self.merged.insert(e.idx(), new.0);
                    continue;
                }
                let Some((_, on)) = self.junctions.iter().find(|x| x.0 == e.idx()) else {
                    self.merge_edge(e)?;
                    continue;
                };
                // pieces on the same curve and parameters (the pcurves serve as they are),
                // each merged like an edge of its own
                let mut cuts = alloc::vec![(ed.t[0], a)];
                cuts.extend_from_slice(on);
                cuts.push((ed.t[1], b));
                let mut pieces = Vec::new();
                for w in cuts.windows(2) {
                    let piece = self.st.edge(ed.c, w[0].0, w[1].0, S::new(Kind::Vertex, w[0].1), S::new(Kind::Vertex, w[1].1), ed.tol)?;
                    self.st.copy_pcurves(e, piece)?;
                    self.merge_edge(piece)?;
                    pieces.push(piece);
                }
                self.pieces.push((e.idx(), pieces));
            }
        }
        Ok(())
    }

    /// An edge to one between the same vertices by way of the same middle point, or itself.
    fn merge_edge(&mut self, e: S) -> R<()> {
        let ed = self.st.e[e.i()];
        let [a, b] = ed.v.map(|v| self.vertex(v));
        let key = (a.min(b) as u64) << 32 | a.max(b) as u64;
        let middle = |st: &Store, ed: &Edge| eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
        let m = middle(self.st, &ed);
        let known = self.edges.iter().find(|r| r.0 == key && dist(r.2, m) <= self.tol + ed.tol + self.st.e[r.1.i()].tol).map(|r| r.1);
        let new = match known {
            Some(c) => {
                let cd = self.st.e[c.i()];
                let d = dist(middle(self.st, &cd), m);
                if d > cd.tol {
                    self.st.set_tol(c, d * 1.01);
                }
                // the way it runs: by its ends, or for a closed one by the directions there
                let start = |ed: &Edge| eval::curve(&self.st.g, ed.c, ed.t[0]).d1;
                let same = cd.v[0] == a && (a != b || dot(start(&cd), start(&ed)) >= 0.0);
                c.xor(!same)
            }
            None => {
                let c = if [a, b] == ed.v { e.fwd() } else { copy_edge(self.st, e.fwd(), a, b)? };
                self.edges.push((key, c, m));
                c
            }
        };
        self.merged.insert(e.idx(), new.0);
        Ok(())
    }

    // ------------------------------------------------------------------------ faces

    /// A face on the merged edges (None if nothing is left of it).
    fn new_face(&mut self, f: S) -> R<Option<S>> {
        let fd = self.st.f[f.i()];
        let mut wires = Vec::new();
        let mut changed = false;
        for w in self.st.kids(f.fwd()).to_vec() {
            // split edges as their own pieces, in the use's direction
            let mut uses: Vec<S> = Vec::new();
            for e in self.st.kids(w) {
                let Some((_, pieces)) = self.pieces.iter().find(|x| x.0 == e.idx()) else {
                    uses.push(*e);
                    continue;
                };
                changed = true;
                if e.rev() { uses.extend(pieces.iter().rev().map(|p| p.flip())) } else { uses.extend(pieces) }
            }
            let mut edges = Vec::new();
            for e in uses {
                if self.shrunk(e) {
                    changed = true;
                    continue;
                }
                let new = S(self.merged.get(e.idx()).ok_or(Error::new(Code::Internal, e.0, 0.0))?).xor(e.rev());
                if new.idx() != e.idx() {
                    changed = true;
                    self.carry_pcurves(e, new, fd.s)?;
                }
                edges.push(new.xor(w.rev()));
            }
            if !edges.is_empty() {
                wires.push(self.st.wire(&edges)?);
            }
        }
        if !changed {
            return Ok(Some(f));
        }
        if wires.is_empty() { Ok(None) } else { self.st.face(fd.s, &wires, fd.tol).map(|x| Some(x.xor(f.rev()))) }
    }

    /// Whether the merging of its ends shrank an edge to a point.
    fn shrunk(&self, e: S) -> bool {
        let ed = self.st.e[e.i()];
        let [a, b] = ed.v.map(|v| self.vertex(v));
        ed.c != NONE && ed.v[0] != ed.v[1] && a == b && dist(eval::curve_pt(&self.st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])), self.st.v[a as usize].p) <= self.tol
    }

    /// Gives the edge `new` that takes the place of `old` its pcurves on that one's surface s.
    fn carry_pcurves(&mut self, old: S, new: S, s: u32) -> R<()> {
        let same = new.rev() == old.rev();
        let (od, nd) = (self.st.e[old.i()], self.st.e[new.i()]);
        let given = self.st.pcurve(old, s);
        let period = eval::periods(&self.st.g, s);
        let Some(have) = self.st.pcurve(new, s) else {
            let given = given.ok_or(Error::new(Code::Geometry, old.0, s as f64))?;
            // the new edge's start is the old one's start (same direction) or end; its forward
            // use takes the old one's matching lift
            let lifts = if same || given[1] == NONE { given } else { [given[1], given[0]] };
            // the old pcurves followed at the new edge's parameter: the face keeps its own
            // boundary, on its own periodic branch; else the new edge projected, moved onto
            // the old one's
            let mut pair = [NONE; 2];
            let mut projected = NONE;
            for k in (0..2).filter(|&k| lifts[k] != NONE) {
                pair[k] = match carry(self.st, new.fwd(), s, lifts[k], old, same, self.tol)? {
                    Some(c) => c,
                    None => {
                        if projected == NONE {
                            projected = crate::pcurve::compute(self.st, new.fwd(), s)?;
                        }
                        let want = eval::curve2_pt(&self.st.g, lifts[k], od.t[!same as usize]);
                        let is = eval::curve2_pt(&self.st.g, projected, nd.t[0]);
                        let by = [0, 1].map(|j| if period[j] > 0.0 { period[j] * round((want[j] - is[j]) / period[j]) } else { 0.0 });
                        crate::pcurve::shifted(&mut self.st.g, projected, by)?
                    }
                };
            }
            return self.st.add_pcurve(new.fwd(), s, pair);
        };
        // it has one on this face already, from another use: when this use lies on another
        // periodic branch, or on the other side of a surface closed only to tolerance (the two
        // sides of a closed surface's seam, given as two edges), it is a seam, each direction
        // of use with its own pcurve
        let (Some(given), NONE) = (given, have[1]) else { return Ok(()) };
        let lift = if old.rev() && given[1] != NONE { given[1] } else { given[0] };
        if let Some(c) = carry(self.st, new.fwd(), s, lift, old, same, self.tol)? {
            let (a, b) = (eval::curve2_pt(&self.st.g, c, nd.t[0]), eval::curve2_pt(&self.st.g, have[0], nd.t[0]));
            if (0..2).any(|k| abs(a[k] - b[k]) > if period[k] > 0.0 { 0.5 * period[k] } else { 1e-6 * (1.0 + abs(a[k]) + abs(b[k])) }) {
                self.st.set_pcurve(new, s, if new.rev() { [have[0], c] } else { [c, have[0]] });
            }
        }
        Ok(())
    }
}

/// Raises a face's tolerances: an edge covers its pcurves, a vertex covers its edges.
fn cover(st: &mut Store, f: S) {
    let s = st.f[f.i()].s;
    for e in st.explore(f, Kind::Edge) {
        let ed = st.e[e.i()];
        let mut off: f64 = 0.0;
        for c in st.pcurve(e, s).into_iter().flatten().filter(|c| *c != NONE) {
            for k in 0..17 {
                let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 16.0;
                let q = eval::curve2_pt(&st.g, c, t);
                // (a degenerate edge stays at its vertex)
                let p = if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve_pt(&st.g, ed.c, t) };
                off = off.max(dist(eval::point(&st.g, s, q[0], q[1]), p));
            }
        }
        if off > st.tol.eff(ed.tol) {
            st.set_tol(e, off * 1.05);
        }
        for v in ed.v {
            raise(st, v, st.e[e.i()].tol * 1.01);
        }
    }
}

/// Faces joined by edges with exactly two uses, as solids where they close and shells where
/// not.
fn shells(st: &mut Store, faces: &[S]) -> R<S> {
    // (edge << 32 | face: sorted as numbers)
    let mut uses: Vec<u64> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        for w in st.kids(f.fwd()) {
            uses.extend(st.kids(*w).iter().filter(|e| st.e[e.i()].c != NONE).map(|e| (e.idx() as u64) << 32 | i as u64));
        }
    }
    sort_u64(&mut uses);
    let mut up: Vec<usize> = (0..faces.len()).collect();
    let mut open = alloc::vec![false; faces.len()];
    for of_edge in uses.chunk_by(|a, b| a >> 32 == b >> 32) {
        // (a seam counts twice for one face)
        match of_edge {
            [a] => open[*a as u32 as usize] = true,
            [a, b] => {
                let (a, b) = (root(&mut up, *a as u32 as usize), root(&mut up, *b as u32 as usize));
                up[a] = b;
            }
            _ => {}
        }
    }
    let mut parts: Vec<(usize, Vec<S>, bool)> = Vec::new();
    for k in 0..faces.len() {
        let r = root(&mut up, k);
        match parts.iter_mut().find(|p| p.0 == r) {
            Some(p) => {
                p.1.push(faces[k]);
                p.2 |= open[k];
            }
            None => parts.push((r, alloc::vec![faces[k]], open[k])),
        }
    }
    let mut out = Vec::new();
    for (_, mut faces, open) in parts {
        out.push(if open {
            build::orient_faces(st, &mut faces);
            st.shell(&faces)?
        } else {
            let shell = build::oriented_shell(st, &mut faces, false)?;
            st.solid(&[shell])?
        });
    }
    if out.len() == 1 { Ok(out[0]) } else { st.compound(&out) }
}
