//! Stages 1 and 3: where the arguments meet, edges against faces and faces against faces.

use super::*;
use alloc::collections::BTreeMap;

fn boxes_near(a: &Box3, b: &Box3, by: f64) -> bool {
    (0..3).all(|k| a[k] <= b[k + 3] + by && b[k] <= a[k + 3] + by)
}

/// Where two lines (origin, direction, range) that are not parallel pass within `tol`:
/// their closest points, exactly.
fn lines_meet((o1, d1, r1): (V3, V3, [f64; 2]), (o2, d2, r2): (V3, V3, [f64; 2]), tol: f64) -> Vec<(f64, f64, f64)> {
    let w = sub(o1, o2);
    let (b, d, e) = (dot(d1, d2), dot(d1, w), dot(d2, w));
    let den = 1.0 - b * b;
    let (t1, t2) = ((b * e - d) / den, (e - b * d) / den);
    let off = dist(madd(o1, d1, t1), madd(o2, d2, t2));
    let within = |t: f64, r: [f64; 2]| t >= r[0] - tol && t <= r[1] + tol;
    if off <= tol && within(t1, r1) && within(t2, r2) { alloc::vec![(t1.clamp(r1[0], r1[1]), t2.clamp(r2[0], r2[1]), off)] } else { Vec::new() }
}

fn parallel(d1: V3, d2: V3) -> bool {
    1.0 - dot(d1, d2) * dot(d1, d2) <= 1e-12
}

/// Where two curves pass within `tol`, by the general search.
fn curves_meet(g: &Geo, c1: u32, r1: [f64; 2], c2: u32, r2: [f64; 2], tol: f64) -> Vec<(f64, f64, f64)> {
    let at = |c: u32| move |t: f64| { let d = eval::curve(g, c, t); (d.p, d.d1) };
    isect::curve_curve(&at(c1), r1, &at(c2), r2, tol)
}

impl Pipeline<'_> {
    // ---------------------------------------------------------- 1. edge / face

    pub(super) fn edge_face(&mut self) -> R<()> {
        // boxes of the faces' boundary edges (for the crossings of edges lying in a face)
        let mut boxes: BTreeMap<u32, Box3> = BTreeMap::new();
        for slot in 0..self.edges.len() {
            let (e, owner) = self.edges[slot];
            let ed = self.st.e[e.i()];
            if ed.c == NONE {
                continue;
            }
            let own = edge_box(self.st, e);
            for face in 0..self.faces.len() {
                if self.faces[face].owner == owner || !boxes_meet(&own, &self.faces[face].b3) {
                    continue;
                }
                if let Some(hits) = isect::curve_surf(&self.st.g, ed.c, ed.t[0], ed.t[1], self.faces[face].s, self.tol + ed.tol) {
                    self.edge_through(slot, face, hits)?;
                    continue;
                }
                // the edge lies in the surface: its crossings with the face's boundary
                self.on.push((slot as u32, face as u32));
                for &other in &self.st.explore(self.faces[face].f, Kind::Edge) {
                    let od = self.st.e[other.i()];
                    if od.c != NONE && boxes_near(boxes.entry(other.idx()).or_insert_with(|| edge_box(self.st, other)), &own, self.tol + ed.tol + od.tol) {
                        self.edges_meet(slot, other)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Splits an edge and a boundary edge of a face it lies in where they cross.
    fn edges_meet(&mut self, slot: usize, other: S) -> R<()> {
        let g = &self.st.g;
        let (a, b) = (self.st.e[self.edges[slot].0.i()], self.st.e[other.i()]);
        let m = self.tol + a.tol + b.tol;
        let meetings = match (g.curves[a.c as usize], g.curves[b.c as usize]) {
            // (parallel lines overlap or miss; the general search handles those)
            (Curve::Line { o: o1, d: d1 }, Curve::Line { o: o2, d: d2 }) if !parallel(d1, d2) => lines_meet((o1, d1, a.t), (o2, d2, b.t), m),
            _ => isect::coplanar(g, a.c, a.t, b.c, b.t, m).unwrap_or_else(|| curves_meet(g, a.c, a.t, b.c, b.t, m)),
        };
        for (mut ta, mut tb, _) in meetings {
            // the meeting is known to within its contact band along the curves: an existing
            // vertex there on both curves is it (the splits then go at that vertex's own
            // parameters)
            let band = isect::band_curve_curve(&self.st.g, a.c, ta, b.c, tb, m);
            let on = |st: &Store, q: V3| [eval::project_curve(&st.g, a.c, a.t[0], a.t[1], q), eval::project_curve(&st.g, b.c, b.t[0], b.t[1], q)];
            let (ra, rb) = (self.tol + a.tol, self.tol + b.tol);
            let off = |st: &Store, q: V3, vt: f64| -> Option<f64> {
                let [(_, x), (_, y)] = on(st, q);
                (x <= ra + vt && y <= rb + vt).then(|| x.max(y))
            };
            let p = eval::curve_pt(&self.st.g, a.c, ta);
            let (v, known) = self.vtx_meet(p, if band.is_finite() { band } else { m }, &off)?;
            crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), max(a.tol, b.tol));
            if known {
                [(ta, _), (tb, _)] = on(self.st, self.st.v[v as usize].p);
            }
            self.add_split(slot as u32, ta, v);
            let there = self.slot(other);
            if there != NONE {
                self.add_split(there, tb, v);
            }
        }
        Ok(())
    }

    /// Splits an edge where it passes a face (`hits`: the face's whole surface).
    fn edge_through(&mut self, slot: usize, face: usize, mut hits: Vec<isect::Hit>) -> R<()> {
        let ed = self.st.e[self.edges[slot].0.i()];
        let s = self.faces[face].s;
        let tol = self.tol;
        let reach = tol + ed.tol;
        // end points on the surface (within tolerance) count as hits
        for k in 0..2 {
            let (t, vd) = (ed.t[k], self.st.v[ed.v[k] as usize]);
            let mut hint = None;
            if abs(isect::fval(&self.st.g, s, vd.p, &mut hint).0) <= reach + vd.tol && !hits.iter().any(|x| abs(x.t - t) < 1e-9 * (1.0 + abs(t))) {
                hits.push(isect::Hit { t, p: vd.p, uv: self.st.g.nearest(s, vd.p, hint).0, tangent: false });
            }
        }
        for h in hits {
            let place = in_face(self.st, &self.faces[face], h.uv, h.p, reach);
            // (a spline surface is followed a little past its sides: a crossing out there is
            // none, unless it is no farther off than the face's own edges are)
            let off = dist(eval::point(&self.st.g, s, h.uv[0], h.uv[1]), h.p);
            if place == 0 || (off > 10.0 * reach && off > 2.0 * self.st.explore(self.faces[face].f, Kind::Edge).iter().fold(0.0, |m, e| max(m, self.st.e[e.i()].tol))) {
                continue;
            }
            // the hit is known to within its contact band (a tangential contact's is about
            // sqrt(2 e / dk)): an existing vertex there on the edge and the surface is it,
            // split at its own parameter
            let band = isect::band_curve_surf(&self.st.g, ed.c, h.t, s, h.uv, reach);
            let on_edge = |st: &Store, q: V3| eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], q);
            let off = |st: &Store, q: V3, vt: f64| -> Option<f64> {
                let (a, b) = (on_edge(st, q).1, st.g.nearest(s, q, None).1);
                (a <= reach + vt && b <= tol + vt).then(|| a.max(b))
            };
            let (v, known) = self.vtx_meet(h.p, if band.is_finite() { band } else { reach }, &off)?;
            // (known no better than the edge it is on: another crossing found that near is it)
            crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), ed.tol);
            let t = if known { on_edge(self.st, self.st.v[v as usize].p).0 } else { h.t };
            self.add_split(slot as u32, t, v);
            self.hits.push((slot as u32, face as u32, v));
            if place != 2 {
                continue;
            }
            // on the face's boundary: that edge is split too
            for &other in &self.st.explore(self.faces[face].f, Kind::Edge) {
                let (od, there) = (self.st.e[other.i()], self.slot(other));
                if od.c == NONE || there == NONE {
                    continue;
                }
                let (t, d) = eval::project_curve(&self.st.g, od.c, od.t[0], od.t[1], h.p);
                if d <= reach + od.tol {
                    self.add_split(there, t, v);
                }
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------- 3. face / face

    pub(super) fn face_face(&mut self) -> R<()> {
        for a in 0..self.faces.len() {
            for b in a + 1..self.faces.len() {
                let (oa, ob) = (self.faces[a].owner as usize, self.faces[b].owner as usize);
                if oa != ob && boxes_meet(&self.faces[a].b3, &self.faces[b].b3) && !self.skip.contains(&(oa, ob)) && !self.skip.contains(&(ob, oa)) {
                    self.faces_meet(a, b)?;
                }
            }
        }
        if self.args.len() > 2 {
            self.triple_points()?;
        }
        Ok(())
    }

    fn faces_meet(&mut self, a: usize, b: usize) -> R<()> {
        let (fa, fb) = (&self.faces[a], &self.faces[b]);
        let mut bounds = [0.0; 6];
        for k in 0..3 {
            bounds[k] = max(fa.b3[k], fb.b3[k]) - self.tol;
            bounds[k + 3] = min(fa.b3[k + 3], fb.b3[k + 3]) + self.tol;
        }
        // where either face's edges cross the other face: on both surfaces, seeds for tracing
        // (a section too small for the seed grid passes through them)
        let known: Vec<V3> = self.hits_between(a, b).iter().map(|&(_, v)| self.st.v[v as usize].p).collect();
        // (they can be a little outside: a vertex already there stands for the crossing)
        for p in &known {
            for k in 0..3 {
                bounds[k] = min(bounds[k], p[k] - self.tol);
                bounds[k + 3] = max(bounds[k + 3], p[k] + self.tol);
            }
        }
        let (sa, sb) = (fa.s, fb.s);
        let (ba, bb) = (search_box(&self.st.g, fa), search_box(&self.st.g, fb));
        let Ss::Curves(branches) = isect::surf_surf_at(&mut self.st.g, sa, ba, sb, bb, &bounds, self.tol, &known)? else { return Ok(()) };
        // branches crossing each other (e.g. the two ellipses of equal cylinders)
        let mut crossings: Vec<Vec<(f64, u32)>> = branches.iter().map(|_| Vec::new()).collect();
        for i in 0..branches.len() {
            for j in i + 1..branches.len() {
                for (ti, tj, _) in self.branches_meet(&branches[i], &branches[j]) {
                    let v = self.vtx(eval::curve_pt(&self.st.g, branches[i].c, ti))?;
                    self.split_on_edges(&[a, b], v);
                    crossings[i].push((ti, v));
                    crossings[j].push((tj, v));
                }
            }
        }
        for (branch, crossings) in branches.into_iter().zip(crossings) {
            self.pending.push(Section { faces: [a, b], branch, crossings, bounds });
        }
        Ok(())
    }

    fn branches_meet(&self, a: &isect::Branch, b: &isect::Branch) -> Vec<(f64, f64, f64)> {
        let g = &self.st.g;
        // (two lines exactly: the general search is approximate where they meet at their ends,
        // as at a cone's apex)
        if let (Curve::Line { o: o1, d: d1 }, Curve::Line { o: o2, d: d2 }) = (g.curves[a.c as usize], g.curves[b.c as usize]) {
            return if parallel(d1, d2) { Vec::new() } else { lines_meet((o1, d1, a.t), (o2, d2, b.t), self.tol) };
        }
        let hull = |x: &isect::Branch| eval::curve_hull(g, x.c, x.t[0], x.t[1]);
        if let (Some(x), Some(y)) = (hull(a), hull(b)) {
            if !boxes_near(&x, &y, self.tol) {
                return Vec::new();
            }
        }
        curves_meet(g, a.c, a.t, b.c, b.t, self.tol)
    }

    /// With three or more arguments, a branch of faces a, b can cross a face c of a third
    /// inside all three faces: no edge passes there, so the point is made a vertex here,
    /// before any branch is cut, so every branch through it (a-b, a-c, b-c) is split there.
    fn triple_points(&mut self) -> R<()> {
        for i in 0..self.pending.len() {
            let ([a, b], br, bounds) = (self.pending[i].faces, self.pending[i].branch, self.pending[i].bounds);
            for c in 0..self.faces.len() {
                let fc = &self.faces[c];
                if fc.owner == self.faces[a].owner || fc.owner == self.faces[b].owner || !boxes_meet(&bounds, &fc.b3) {
                    continue;
                }
                let Some(hits) = isect::curve_surf(&self.st.g, br.c, br.t[0], br.t[1], fc.s, self.tol) else { continue };
                for h in hits {
                    // strictly inside: on a boundary the edge/face hits already did it
                    if [c, a, b].iter().all(|&x| self.point_in(x, h.p, 10.0 * self.tol) == 1) {
                        let v = self.vtx(h.p)?;
                        self.split_on_edges(&[a, b, c], v);
                    }
                }
            }
        }
        Ok(())
    }

    /// Where a point near a face lies: 0 out, 1 in, 2 on the boundary.
    pub(super) fn point_in(&self, face: usize, p: V3, tol: f64) -> u8 {
        let f = &self.faces[face];
        in_face(self.st, f, self.st.g.nearest(f.s, p, None).0, p, tol)
    }

    /// A vertex made where sections cross lies on an edge of one of `fs` when the
    /// crossing is on that face's boundary (sections running along the edge): the edge
    /// is split there too, so its pieces and the sections' pieces end at the same
    /// vertices and are one piece each.
    pub(super) fn split_on_edges(&mut self, fs: &[usize], v: u32) {
        let p = self.st.v[v as usize].p;
        let r = self.tol + self.st.v[v as usize].tol;
        for &x in fs {
            for &e in &self.st.explore(self.faces[x].f, Kind::Edge) {
                let slot = self.slot(e);
                let ed = self.st.e[e.i()];
                if slot == NONE || ed.c == NONE || ed.v.contains(&v) {
                    continue;
                }
                let (t, d) = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], p);
                if d <= r + ed.tol {
                    self.add_split(slot, t, v);
                }
            }
        }
    }
}

/// The parameter box a face's sections are looked for in: its own, a little larger.
fn search_box(g: &Geo, f: &FInfo) -> [f64; 4] {
    let mut r = f.uvb;
    for k in 0..2 {
        let (lo, hi) = (f.uvb[2 * k], f.uvb[2 * k + 1]);
        let m = 0.02 * (hi - lo) + 1e-9;
        (r[2 * k], r[2 * k + 1]) = (lo - m, hi + m);
        if f.per[k] > 0.0 && r[2 * k + 1] - r[2 * k] > f.per[k] {
            r[2 * k + 1] = r[2 * k] + f.per[k];
        }
        // a NURBS is not extrapolated past its domain (the extension is not the surface, and
        // its distance function clamps there)
        if let Surf::Nurbs(h) = &g.surfs[f.s as usize] {
            if h.closed & (1 << k) == 0 {
                let d = g.domain(h, k);
                (r[2 * k], r[2 * k + 1]) = (r[2 * k].max(d[0]), r[2 * k + 1].min(d[1]));
            }
        }
    }
    r
}
