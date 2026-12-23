//! Whether the blends of a network have room: everything declined here would have a blend
//! run into other geometry, which takes a Boolean.

use super::*;

/// The edges to be cut back: (edge, its new range, its new end points where it has any).
pub(super) type Shortened = Vec<(u32, [f64; 2], [Option<V3>; 2])>;

impl Net {
    pub fn check_room(&self, st: &Store, plan: &Plan) -> R<()> {
        for (i, n) in self.edges.iter().enumerate() {
            for side in 0..2 {
                self.contact_runs_forward(st, plan, n, side)?;
                self.strip_is_free(st, plan, i, side)?;
            }
        }
        for &(v, f, end) in &plan.inserts {
            self.corner_is_free(st, plan, v, f, end)?;
        }
        for join in &plan.joins {
            for f in join.faces {
                self.corner_is_free(st, plan, plan.ends[join.end].vertex, f.idx(), join.end)?;
            }
        }
        Ok(())
    }

    /// Each contact curve goes the edge's way between its corners.
    fn contact_runs_forward(&self, st: &Store, plan: &Plan, n: &NetEdge, side: usize) -> R<()> {
        let ends = n.ends(st);
        let [a, b] = ends.map(|v| plan.corner(v, n.faces[side].f));
        let (a, b) = (or_decline(a)?, or_decline(b)?);
        let least = 10.0 * self.tol;
        let ok = match &n.shape {
            Shape::Line(l) => dot(sub(b, a), l.dir) > least,
            Shape::Arc(arc) => arc.contact[side][0] * (arc.range[1] - arc.range[0]) > least && dist(a, n.contact_at(st, ends[0], side)) <= self.tol && dist(b, n.contact_at(st, ends[1], side)) <= self.tol,
        };
        if ok { Ok(()) } else { decline() }
    }

    /// No other edge of a blended edge's face within the blend's reach of it (nor of another
    /// blend's on that face).
    fn strip_is_free(&self, st: &Store, plan: &Plan, i: usize, side: usize) -> R<()> {
        let n = &self.edges[i];
        let f = n.faces[side].f;
        let ends = n.ends(st);
        for x in st.explore(f, Kind::Edge) {
            let xd = st.e[x.i()];
            if x.idx() == n.edge.idx() || xd.c == NONE || xd.v.iter().any(|v| ends.contains(v)) {
                continue;
            }
            let other = self.blended(x);
            // another blend joined to this one through a third (a rounded corner's arc between
            // two sides): their strips meet only through that one's
            let joined = |w: &NetEdge| {
                let at = w.ends(st);
                w.edge.idx() != n.edge.idx() && w.edge.idx() != x.idx() && at.iter().any(|v| ends.contains(v)) && at.iter().any(|v| xd.v.contains(v))
            };
            if other.is_some() && self.edges.iter().any(joined) {
                continue;
            }
            let others = other.and_then(|j| self.edges[j].side_of(f).map(|k| self.edges[j].reach[k])).unwrap_or(0.0);
            let room = n.reach[side] + others + 100.0 * self.tol;
            let clear = match (&n.shape, is_plane(st, f)) {
                (Shape::Line(l), true) if others == 0.0 => self.clear_of_strip(st, plan, x, n, l, side),
                (_, true) => curve_gap(st, x, n.edge, self.tol).is_some_and(|gap| gap > room),
                (Shape::Line(_), false) => false,
                (Shape::Arc(a), false) => {
                    self.ruling_outside(st, x, a) || {
                        let [lo, hi] = span_along(st, x, a.circle.o, a.circle.z).map(|h| h - a.edge[1]);
                        lo > room || hi < -room
                    }
                }
            };
            if !clear {
                return decline();
            }
        }
        Ok(())
    }

    /// Whether an edge stays out of what a straight blend takes from a plane face: as far
    /// along as the contact runs (past the edge's end where it meets another at a corner).
    fn clear_of_strip(&self, st: &Store, plan: &Plan, x: S, n: &NetEdge, l: &Line, side: usize) -> bool {
        let along = |p: V3| dot(sub(p, l.start), l.dir);
        let Some(across) = unit(sub(l.contact[side], madd(l.start, l.dir, along(l.contact[side]))), 1e-300) else { return false };
        let [a, b] = n.ends(st).map(|v| plan.corner(v, n.faces[side].f));
        let span = [min(0.0, a.map_or(0.0, along)), max(l.length, b.map_or(l.length, along))];
        in_strip(st, x, l.start, l.dir, span, across, n.reach[side], 100.0 * self.tol) == Some(false)
    }

    /// Whether an edge is a line along the arc's axis (a seam, a ruling) at an angle outside
    /// the arc's.
    fn ruling_outside(&self, st: &Store, x: S, arc: &Arc) -> bool {
        let xd = st.e[x.i()];
        if !matches!(st.g.curves[xd.c as usize], Curve::Line { d, .. } if len(cross(d, arc.circle.z)) < 1e-12) {
            return false;
        }
        let l = arc.circle.to_local(st.v[xd.v[0] as usize].p);
        let past = eval::rem(atan2(l[1], l[0]) - arc.range[0], TAU);
        let span = arc.range[1] - arc.range[0];
        past >= span && sqrt(l[0] * l[0] + l[1] * l[1]) * min(past, TAU - past).min(abs(past - span)) > self.tol
    }

    /// Nothing else of a face a blend ends on near its corner (a blend's own faces are looked
    /// at along their strips).
    fn corner_is_free(&self, st: &Store, plan: &Plan, v: u32, f: u32, end: usize) -> R<()> {
        let face = S::new(Kind::Face, f);
        if self.edges.iter().any(|n| n.ends(st).contains(&v) && n.side_of(face).is_some()) {
            return Ok(());
        }
        let p = st.v[v as usize].p;
        let end = &plan.ends[end];
        let [a, b] = self.edges[end.blend].reach;
        let mut reach = max(max(a, b), max(dist(p, end.from), dist(p, end.to)));
        if let EndCurve::Arc(middle) | EndCurve::Across(_, _, middle) = end.curve {
            reach = max(reach, dist(p, middle));
        }
        for x in st.explore(face, Kind::Edge) {
            let xd = st.e[x.i()];
            if xd.c != NONE && !xd.v.contains(&v) && eval::project_curve(&st.g, xd.c, xd.t[0], xd.t[1], p).1 <= reach + 100.0 * self.tol {
                return decline();
            }
        }
        Ok(())
    }

    /// The new range of every edge that is cut back.
    pub fn shortened(&self, st: &Store, plan: &Plan) -> R<Shortened> {
        let mut edges: Vec<u32> = plan.cuts.iter().map(|c| c.0 .0).collect();
        crate::math::sort_by(&mut edges, |a, b| a < b);
        edges.dedup();
        let mut out = Vec::new();
        for x in edges {
            let xd = st.e[x as usize];
            let (mut range, mut ends) = (xd.t, [None; 2]);
            for k in 0..2 {
                if let Some(&(_, p)) = plan.cuts.iter().find(|c| c.0 == (x, xd.v[k])) {
                    let (t, off) = eval::project_curve(&st.g, xd.c, xd.t[0], xd.t[1], p);
                    if off > 10.0 * self.tol {
                        return decline();
                    }
                    (range[k], ends[k]) = (t, Some(p));
                }
            }
            if range[1] - range[0] <= 10.0 * self.tol {
                return decline();
            }
            out.push((x, range, ends));
        }
        Ok(out)
    }
}
