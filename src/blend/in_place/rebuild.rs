//! The new faces of a network: each face around the blends gets its loops again, a blended
//! edge replaced by its contact curve and an edge ending at a changed corner cut back to it;
//! each blend its face (cylinder, torus, plane or cone) between its contact curves and its end
//! curves; each corner of three blends its patch.

use super::*;

/// The loops of a face: uses in the wire's own direction, and the wire's sense.
type Loops = Vec<(Vec<S>, bool)>;

pub(super) fn network(st: &mut Store, solid: S, edges: &[(S, Option<S>)], b: Blend) -> R<Done> {
    let net = Net::new(st, solid, edges, b)?;
    let mut plan = corner::plan(st, &net)?;
    let runs = net.runs(&mut plan);
    net.check_room(st, &plan)?;
    let shortened = net.shortened(st, &plan)?;

    let mut new = Rebuild { net: &net, plan: &plan, runs, vertices: Vec::new(), contacts: Vec::new(), shortened: Vec::new(), ends: Vec::new() };
    new.contact_edges(st)?;
    new.shortened_edges(st, &shortened)?;
    new.end_edges(st)?;
    let faces = new.trimmed_faces(st)?;
    let mut added = Vec::new();
    let mut blends = Vec::new();
    for i in 0..net.edges.len() {
        // (a run is one face, made with the edge it is named by)
        if new.runs[i] == i {
            let face = new.blend_face(st, i)?;
            blends.extend((0..net.edges.len()).filter(|&k| new.runs[k] == i).map(|k| (net.edges[k].edge, face)));
            added.push(face);
        }
    }
    for patch in &plan.patches {
        added.push(new.patch_face(st, patch)?);
    }
    Ok(Done { solid: with_faces(st, solid, &faces, &added)?, faces, blends })
}

impl Net {
    /// The run of edges with one blend surface each blend belongs to, by the number of one of
    /// them. Open runs only: a closed one keeps its pieces (and its joints are dropped).
    fn runs(&self, plan: &mut Plan) -> Vec<usize> {
        let mut run: Vec<usize> = (0..self.edges.len()).collect();
        for &(_, i, j) in &plan.joints {
            let (a, b) = (run[i], run[j]);
            run.iter_mut().filter(|r| **r == b).for_each(|r| *r = a);
        }
        for i in 0..run.len() {
            let r = run[i];
            let members: Vec<usize> = (0..run.len()).filter(|&k| run[k] == r).collect();
            let joints = plan.joints.iter().filter(|x| run[x.1] == r).count();
            if members.len() > 1 && joints + 1 != members.len() {
                members.into_iter().for_each(|k| run[k] = k);
            }
        }
        plan.joints.retain(|x| run[x.1] == run[x.2]);
        run
    }
}

struct Rebuild<'a> {
    net: &'a Net,
    plan: &'a Plan,
    runs: Vec<usize>,
    /// new vertices by their points
    vertices: Vec<(V3, S)>,
    /// per blend: the contact curves on its two faces
    contacts: Vec<[S; 2]>,
    /// (edge, the same cut back)
    shortened: Vec<(u32, S)>,
    /// per end of the plan: its curve (none inside a run)
    ends: Vec<Option<S>>,
}

impl Rebuild<'_> {
    fn vertex(&mut self, st: &mut Store, p: V3) -> R<S> {
        if let Some(x) = self.vertices.iter().find(|x| x.0 == p) {
            return Ok(x.1);
        }
        let v = st.vertex(p, 0.0)?;
        self.vertices.push((p, v));
        Ok(v)
    }

    // ------------------------------------------------------------------------- edges

    fn contact_edges(&mut self, st: &mut Store) -> R<()> {
        for n in &self.net.edges {
            let mut both = [S::NONE; 2];
            for side in 0..2 {
                let [a, b] = n.ends(st).map(|v| self.plan.corner(v, n.faces[side].f));
                let (a, b) = (self.vertex(st, or_decline(a)?)?, self.vertex(st, or_decline(b)?)?);
                both[side] = match &n.shape {
                    Shape::Line(_) => build::line_edge(st, a, b)?,
                    Shape::Arc(arc) => {
                        let ([r, h], f) = (arc.contact[side], arc.circle);
                        let circle = st.g.conic(Frame { o: add(f.o, scale(f.z, h)), x: f.x, z: f.z }, r, r)?;
                        st.edge(circle, arc.range[0], arc.range[1], a, b, 0.0)?
                    }
                };
            }
            self.contacts.push(both);
        }
        Ok(())
    }

    fn shortened_edges(&mut self, st: &mut Store, edges: &room::Shortened) -> R<()> {
        for &(x, range, ends) in edges {
            let xd = st.e[x as usize];
            let mut v = xd.v.map(|v| S::new(Kind::Vertex, v));
            for k in 0..2 {
                if let Some(p) = ends[k] {
                    v[k] = self.vertex(st, p)?;
                }
            }
            let new = st.edge(xd.c, range[0], range[1], v[0], v[1], xd.tol)?;
            // on curved faces it keeps its pcurves (a part of the same curve)
            let old = S::new(Kind::Edge, x);
            let mut surfaces: Vec<u32> = self.net.uses_of(old).iter().filter(|u| !is_plane(st, u.f)).map(|u| st.f[u.f.i()].s).collect();
            crate::math::sort_by(&mut surfaces, |a, b| a < b);
            surfaces.dedup();
            for s in surfaces {
                if let Some(pc) = st.pcurve(old, s) {
                    st.add_pcurve(new, s, pc)?;
                }
            }
            self.shortened.push((x, new));
        }
        Ok(())
    }

    fn end_edges(&mut self, st: &mut Store) -> R<()> {
        for (i, end) in self.plan.ends.iter().enumerate() {
            let inside_run = end.shared && self.plan.joints.iter().any(|x| x.0 == end.vertex);
            let twin = (0..i).find(|&k| end.shared && self.plan.ends[k].shared && self.plan.ends[k].vertex == end.vertex);
            let edge = match twin {
                _ if inside_run => None,
                Some(k) => self.ends[k],
                None => Some(self.end_edge(st, end)?),
            };
            self.ends.push(edge);
        }
        Ok(())
    }

    fn end_edge(&mut self, st: &mut Store, end: &End) -> R<S> {
        let (from, to) = (end.from, end.to);
        let (a, b) = (self.vertex(st, from)?, self.vertex(st, to)?);
        match end.curve {
            EndCurve::Line => build::line_edge(st, a, b),
            EndCurve::Arc(through) => build::arc3(st, a, through, b),
            EndCurve::Quarter(centre) => {
                let swapped = dist(from, centre) <= dist(to, centre);
                let (p, q, a, b) = if swapped { (to, from, b, a) } else { (from, to, a, b) };
                let (major, minor) = (sub(p, centre), sub(q, centre));
                let frame = or_decline(Frame::new(centre, cross(major, minor), Some(major)))?;
                let c = st.g.conic(frame, len(major), len(minor))?;
                st.edge(c, 0.0, HALF_PI, a, b, 0.0)
            }
            EndCurve::Ellipse(frame, major, minor) => {
                let (ta, tb) = (corner::ellipse_angle(&frame, major, minor, from), corner::ellipse_angle(&frame, major, minor, to));
                if ta < tb { self.ellipse_edge(st, frame, [major, minor], [ta, tb], [a, b]) } else { self.ellipse_edge(st, frame, [major, minor], [tb, ta], [b, a]) }
            }
            EndCurve::Across(normal, centre, through) => {
                // half axes: the radius normal to the cylinder's axis, r / cos along the
                // axis's slope in the plane
                let line = self.net.edges[end.blend].line()?;
                let r = or_decline(self.net.radius)?;
                let slope = dot(line.dir, normal);
                // (the axis square to the plane: a circle, any axes)
                let x = or_decline(unit(sub(line.dir, scale(normal, slope)), 1e-9).or(unit(sub(from, centre), 1e-300)))?;
                let half = [r / abs(slope), r];
                // about the normal or against it: the way that passes the middle
                for z in [normal, scale(normal, -1.0)] {
                    let frame = or_decline(Frame::new(centre, z, Some(x)))?;
                    let angle = |p: V3| corner::ellipse_angle(&frame, half[0], half[1], p);
                    let start = angle(from);
                    let [middle, stop] = [through, to].map(|p| start + eval::rem(angle(p) - start, TAU));
                    if middle <= stop {
                        return self.ellipse_edge(st, frame, half, [start, stop], [a, b]);
                    }
                }
                decline()
            }
        }
    }

    /// An arc of an ellipse, checked to run between its vertices.
    fn ellipse_edge(&self, st: &mut Store, frame: Frame, half: [f64; 2], range: [f64; 2], ends: [S; 2]) -> R<S> {
        let c = st.g.conic(frame, half[0], half[1])?;
        for k in 0..2 {
            if dist(eval::curve_pt(&st.g, c, range[k]), st.v[ends[k].i()].p) > self.net.tol {
                return decline();
            }
        }
        st.edge(c, range[0], range[1], ends[0], ends[1], 0.0)
    }

    // --------------------------------------------------------- the faces around the blends

    /// Every face that changes, with what it becomes.
    fn trimmed_faces(&self, st: &mut Store) -> R<Vec<(S, S)>> {
        let mut loops: Vec<(S, Loops)> = Vec::new();
        for &f in &self.net.faces {
            let changes = |x: &S| self.net.blended(*x).is_some() || self.shortened.iter().any(|c| c.0 == x.idx());
            if st.explore(f, Kind::Edge).iter().any(changes) || self.plan.inserts.iter().any(|x| x.1 == f.idx()) {
                loops.push((f, self.trimmed_loops(st, f)?));
            }
        }
        let groups = self.joined_faces();
        for group in &groups {
            self.join_loops(st, group, &mut loops)?;
        }
        let mut out = Vec::new();
        for (f, loops) in loops.into_iter().filter(|x| !x.1.is_empty()) {
            let fd = st.f[f.i()];
            let mut wires = Vec::new();
            for (uses, reversed) in loops {
                wires.push(st.wire(&uses)?.xor(reversed));
            }
            let new = if is_plane(st, f) { build::face_auto(st, fd.s, &wires, fd.tol)? } else { st.face(fd.s, &wires, fd.tol)? };
            out.push((f, new));
            for group in groups.iter().filter(|g| g.contains(&f.idx())) {
                out.extend(self.net.faces.iter().filter(|g| g.idx() != f.idx() && group.contains(&g.idx())).map(|g| (*g, new)));
            }
        }
        Ok(out)
    }

    fn trimmed_loops(&self, st: &mut Store, f: S) -> R<Loops> {
        let mut out = Vec::new();
        for w in st.kids(f.fwd()).to_vec() {
            let mut uses: Vec<S> = Vec::new();
            for &x in st.kids(w.fwd()) {
                let new = if let Some(i) = self.net.blended(x) {
                    self.contacts[i][or_decline(self.net.edges[i].side_of(f))?]
                } else {
                    self.shortened.iter().find(|c| c.0 == x.idx()).map_or(x.fwd(), |c| c.1)
                };
                let new = new.xor(x.rev());
                uses.push(new);
                let v = head(st, x);
                if let Some(insert) = self.plan.inserts.iter().find(|y| y.0 == v && y.1 == f.idx()) {
                    uses.push(from(st, or_decline(self.ends[insert.2])?, head(st, new)));
                }
            }
            if !is_plane(st, f) {
                loop_pcurves(st, st.f[f.i()].s, &uses, w.rev())?;
            }
            out.push((uses, w.rev()));
        }
        Ok(out)
    }

    /// The groups of faces that fills join into one.
    fn joined_faces(&self) -> Vec<Vec<u32>> {
        let mut groups: Vec<Vec<u32>> = Vec::new();
        for join in &self.plan.joins {
            let pair = join.faces.map(|f| f.idx());
            let (touched, rest): (Vec<_>, Vec<_>) = groups.into_iter().partition(|g| pair.iter().any(|f| g.contains(f)));
            let mut one: Vec<u32> = touched.concat();
            for f in pair {
                if !one.contains(&f) {
                    one.push(f);
                }
            }
            groups = rest;
            groups.push(one);
        }
        groups
    }

    /// The loops of a group of faces as one face's (given to the first, the others' left
    /// empty): every use but those of edges they share, and the fills' end curves, chained
    /// again.
    fn join_loops(&self, st: &Store, group: &[u32], loops: &mut [(S, Loops)]) -> R<()> {
        let mut uses: Vec<S> = Vec::new();
        let mut first = None;
        for (i, (f, own)) in loops.iter_mut().enumerate() {
            if group.contains(&f.idx()) {
                first.get_or_insert(i);
                for (l, reversed) in core::mem::take(own) {
                    if reversed { uses.extend(l.iter().rev().map(|x| x.flip())) } else { uses.extend(l) }
                }
            }
        }
        let first = or_decline(first)?;
        let all = uses.clone();
        uses.retain(|u| !all.iter().any(|w| w.idx() == u.idx() && w.rev() != u.rev()));
        for join in self.plan.joins.iter().filter(|j| group.contains(&j.faces[0].idx())) {
            // from where the loops leave off to where they go on
            let end = or_decline(self.ends[join.end])?;
            let surplus = |v: u32| uses.iter().map(|u| (head(st, *u) == v) as i32 - (tail(st, *u) == v) as i32).sum::<i32>().signum();
            let [a, b] = st.e[end.i()].v.map(surplus);
            match (a, b) {
                (1, -1) => uses.push(end),
                (-1, 1) => uses.push(end.flip()),
                _ => return decline(),
            }
        }
        let mut joined = loops_of(st, uses)?;
        // the outer loop first: the one counter-clockwise about the surface's normal
        let Surf::Plane { f: plane } = st.g.surfs[st.f[loops[first].0.i()].s as usize] else { return decline() };
        let outer: Vec<usize> = (0..joined.len()).filter(|&k| dot(loop_area(st, &joined[k]), plane.z) > 0.0).collect();
        let [outer] = outer[..] else { return decline() };
        joined.swap(0, outer);
        loops[first].1 = joined.into_iter().map(|l| (l, false)).collect();
        Ok(())
    }

    // ----------------------------------------------------------------------- new faces

    /// The face of a run of blends, named by blend i.
    fn blend_face(&self, st: &mut Store, i: usize) -> R<S> {
        let n = &self.net.edges[i];
        let mut around: Vec<S> = Vec::new();
        for k in (0..self.runs.len()).filter(|&k| self.runs[k] == i) {
            around.extend(self.contacts[k]);
            // (a second end curve after the first ones)
            for second in [false, true] {
                around.extend((0..self.ends.len()).filter(|&e| self.plan.ends[e].blend == k && self.is_second(e) == second).filter_map(|e| self.ends[e]));
            }
        }
        let first = around.remove(0);
        let around = chained(st, first, around)?;
        // the blend's middle point, and one on the edge
        let (middle, edge) = match &n.shape {
            Shape::Line(l) => (madd(l.middle, l.dir, 0.5 * l.length), madd(l.start, l.dir, 0.5 * l.length)),
            Shape::Arc(a) => {
                let place = |q: V2| add(madd(a.circle.o, a.mid_radial(), q[0]), scale(a.circle.z, q[1]));
                (place(a.middle), place(a.edge))
            }
        };
        let (surface, plane) = self.blend_surface(st, n, middle)?;
        new_face(st, surface, around, middle, if n.convex { sub(edge, middle) } else { sub(middle, edge) }, plane)
    }

    /// Whether an end is a blend's second one at its vertex (`uneven_mitre`).
    fn is_second(&self, e: usize) -> bool {
        let end = &self.plan.ends[e];
        self.plan.ends[..e].iter().any(|x| x.blend == end.blend && x.vertex == end.vertex)
    }

    /// The surface of a blend, and whether it is a plane.
    fn blend_surface(&self, st: &mut Store, n: &NetEdge, middle: V3) -> R<(u32, bool)> {
        match (&n.shape, self.net.radius) {
            (Shape::Line(l), Some(r)) => {
                let out = or_decline(unit(sub(middle, madd(l.axis, l.dir, 0.5 * l.length)), 1e-300))?;
                let frame = or_decline(Frame::new(l.axis, l.dir, Some(out)))?;
                Ok((st.g.cylinder(frame, r)?, false))
            }
            (Shape::Line(l), None) => {
                let z = or_decline(unit(cross(sub(l.contact[1], l.contact[0]), l.dir), 1e-300))?;
                let frame = or_decline(Frame::new(l.contact[0], z, Some(l.dir)))?;
                Ok((st.g.plane(frame)?, true))
            }
            // (the seams half a turn from the arc's middle)
            (Shape::Arc(a), Some(r)) => {
                // a ring or horn torus (no spindle), the patch clear of the inner equator
                // (where a horn torus pinches)
                let (to_middle, to_contact) = (u2(d2v(a.middle, a.centre)), u2(d2v(a.contact[0], a.centre)));
                let major = a.centre[0];
                if !(major >= r * (1.0 - 1e-12)) || (major <= r + 10.0 * self.net.tol && -to_middle[0] >= dt2(to_contact, to_middle) - 1e-9) {
                    return decline();
                }
                let frame = Frame { o: add(a.circle.o, scale(a.circle.z, a.centre[1])), x: a.mid_radial(), z: a.circle.z };
                Ok((st.g.torus(frame, major, r)?, false))
            }
            (Shape::Arc(a), None) => {
                // the cone through both contact circles, its axis the way the section climbs
                let [[r0, h0], [r1, h1]] = a.contact;
                let (wider, higher) = (r1 - r0, h1 - h0);
                let angle = atan(wider / abs(higher));
                if abs(higher) <= 1e-12 * (abs(wider) + abs(higher)) || abs(angle) <= 1e-9 {
                    return decline();
                }
                let z = if higher > 0.0 { a.circle.z } else { scale(a.circle.z, -1.0) };
                let frame = Frame { o: add(a.circle.o, scale(a.circle.z, h0)), x: a.mid_radial(), z };
                Ok((st.g.cone(frame, r0, angle)?, false))
            }
        }
    }

    /// The face at a corner of three blends, between their end curves.
    fn patch_face(&mut self, st: &mut Store, patch: &Patch) -> R<S> {
        let (centre, points) = (patch.centre, patch.points);
        let mut arcs: Vec<S> = (0..self.ends.len()).filter(|&e| self.plan.ends[e].vertex == patch.vertex).filter_map(|e| self.ends[e]).collect();
        // from the first corner point (a fillet's pole)
        let pole = self.vertex(st, points[0])?;
        let k = or_decline(arcs.iter().position(|a| st.e[a.i()].v.contains(&pole.idx())))?;
        let first = from(st, arcs.remove(k), pole.idx());
        let mut around = chained(st, first, arcs)?;
        let mean = scale(add(add(points[0], points[1]), points[2]), 1.0 / 3.0);
        let (middle, surface) = match self.net.radius {
            Some(r) => (madd(centre, unit(sub(mean, centre), 1e-300).unwrap_or([0.0; 3]), r), ball(st, centre, r, points, pole, &mut around)?),
            None => {
                let z = or_decline(unit(cross(sub(points[1], points[0]), sub(points[2], points[0])), 1e-300))?;
                let frame = or_decline(Frame::new(points[0], z, None))?;
                (mean, st.g.plane(frame)?)
            }
        };
        let p = st.v[patch.vertex as usize].p;
        new_face(st, surface, around, middle, if patch.concave { sub(middle, p) } else { sub(p, middle) }, self.net.radius.is_none())
    }
}

/// The sphere of a corner patch, its pole at the first corner point and its seam through none:
/// the arcs from the pole are meridians, and at a square corner the third is the equator
/// (exact iso-parametric pcurves). The pole closes the loop `around` in (u, v): a degenerate
/// edge from the arriving meridian to the leaving one.
fn ball(st: &mut Store, centre: V3, r: f64, points: [V3; 3], pole: S, around: &mut Vec<S>) -> R<u32> {
    let z = or_decline(unit(sub(points[0], centre), 1e-300))?;
    let x = or_decline(unit(sub(add(points[1], points[2]), scale(centre, 2.0)), 1e-300))?;
    let frame = or_decline(Frame::new(centre, z, Some(x)))?;
    let sphere = st.g.sphere(frame, r)?;
    let meridian = |v: u32| {
        let l = frame.to_local(st.v[v as usize].p);
        atan2(l[1], l[0])
    };
    let (arrives, leaves) = (meridian(tail(st, around[around.len() - 1])), meridian(head(st, around[0])));
    let edge = st.edge(NONE, min(arrives, leaves), max(arrives, leaves), pole, pole, 0.0)?;
    let top = st.g.line2([0.0, HALF_PI], [1.0, 0.0])?;
    st.add_pcurve(edge, sphere, [top, NONE])?;
    around.push(if arrives < leaves { edge } else { edge.flip() });
    Ok(sphere)
}

/// A face on a new surface within the loop `around` (either way round), its normal at the
/// point `middle` of it the way `out` points (away from the material).
fn new_face(st: &mut Store, surface: u32, mut around: Vec<S>, middle: V3, out: V3, plane: bool) -> R<S> {
    let (u, v, _) = eval::invert(&st.g, surface, middle, None, [-1e9, 1e9, -1e9, 1e9]);
    let normal = or_decline(unit(eval::normal(&eval::surf(&st.g, surface, u, v)), 1e-300))?;
    if dot(loop_area(st, &around), normal) < 0.0 {
        around = around.iter().rev().map(|x| x.flip()).collect();
    }
    let wire = st.wire(&around)?;
    let face = if plane {
        build::face_auto(st, surface, &[wire], 0.0)?
    } else {
        loop_pcurves(st, surface, &around, false)?;
        st.face(surface, &[wire], 0.0)?
    };
    Ok(if dot(normal, out) < 0.0 { face.flip() } else { face })
}
