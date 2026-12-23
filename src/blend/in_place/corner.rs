//! What happens at each vertex of a network. By what meets there:
//!
//!  * two blended edges going on tangentially (any other edge between faces tangent to each
//!    other): the shared section (`tangent_pair`);
//!  * a fill's end on a plane made of several faces: it joins them (`end_on_split_plane`);
//!  * a corner of three planes with one blended line: the section in the third face, or an
//!    ellipse if that slants (`end_on_face`);
//!  * with two: the mitre in which the two blends meet (`mitre`);
//!  * with three, all convex or all concave: the ball's patch, for chamfers the triangle
//!    through the faces' corner points (`ball_corner`), as the corner tools make them.

use super::*;

/// Two blends meeting at a corner whose third edge stays sharp.
struct Meeting {
    blend: [usize; 2],
    /// the face both lie on, and which of each one's faces that is
    shared: S,
    side: [usize; 2],
    /// the other face of each, with the sharp edge between them
    wall: [S; 2],
    sharp: S,
    /// where the contacts on the shared face meet
    top: V3,
    /// where each contact on a wall meets the sharp edge
    foot: [V3; 2],
}

/// The plan at every vertex of the network.
pub(super) fn plan(st: &Store, net: &Net) -> R<Plan> {
    let mut plan = Plan::default();
    let all = st.explore(net.solid, Kind::Edge);
    let mut vertices: Vec<u32> = net.edges.iter().flat_map(|n| n.ends(st)).collect();
    crate::math::sort_by(&mut vertices, |a, b| a < b);
    vertices.dedup();
    for v in vertices {
        let edges: Vec<S> = all.iter().copied().filter(|x| st.e[x.i()].v.contains(&v)).collect();
        net.at_vertex(st, v, edges, &mut plan)?;
    }
    Ok(plan)
}

fn has(faces: &[S], f: S) -> bool {
    faces.iter().any(|g| g.idx() == f.idx())
}

/// The angle of a point about an ellipse's frame.
pub(super) fn ellipse_angle(f: &Frame, a: f64, b: f64, p: V3) -> f64 {
    let l = f.to_local(p);
    atan2(l[1] / b, l[0] / a)
}

/// The point of line (p, d) on the plane through o normal to n.
fn on_plane(p: V3, d: V3, o: V3, n: V3) -> R<V3> {
    let slope = dot(d, n);
    if abs(slope) < 1e-9 { decline() } else { Ok(madd(p, d, dot(sub(o, p), n) / slope)) }
}

impl Net {
    fn at_vertex(&self, st: &Store, v: u32, edges: Vec<S>, plan: &mut Plan) -> R<()> {
        let blends: Vec<usize> = edges.iter().filter_map(|x| self.blended(*x)).collect();
        if let [i, j] = blends[..] {
            if abs(dot(self.edges[i].tangent(st, v), self.edges[j].tangent(st, v))) > 1.0 - 1e-12 {
                return self.tangent_pair(st, v, &edges, [i, j], plan);
            }
        }
        // edges between coplanar faces (a fuse leaves them apart) are no corner's
        let (splits, edges): (Vec<S>, Vec<S>) = edges.into_iter().partition(|x| self.splits_plane(st, *x));
        if !splits.is_empty() {
            let [i] = blends[..] else { return decline() };
            return self.end_on_split_plane(st, v, &edges, &splits, i, plan);
        }
        if edges.len() != 3 {
            return decline();
        }
        let faces = self.three_planes(st, &edges)?;
        for &i in &blends {
            self.edges[i].line()?;
        }
        match blends[..] {
            [i] => self.end_on_face(st, v, &edges, &faces, i, plan),
            [i, j] => self.mitre(st, v, &edges, [i, j], plan),
            [_, _, _] => self.ball_corner(st, v, &faces, &blends, plan),
            _ => decline(),
        }
    }

    /// Whether an edge that is not blended lies between two faces on one plane.
    fn splits_plane(&self, st: &Store, x: S) -> bool {
        self.blended(x).is_none() && self.sides(x).is_some_and(|[f, g]| self.one_plane(plane_of(st, f), plane_of(st, g)))
    }

    fn one_plane(&self, a: Option<(V3, f64)>, b: Option<(V3, f64)>) -> bool {
        matches!((a, b), (Some(a), Some(b)) if dot(a.0, b.0) > 1.0 - 1e-10 && abs(a.1 - b.1) <= self.tol)
    }

    /// The edge besides `not` that borders face f.
    fn other_edge(&self, edges: &[S], not: S, f: S) -> R<S> {
        or_decline(edges.iter().copied().find(|x| x.idx() != not.idx() && self.uses_of(*x).iter().any(|u| u.f.idx() == f.idx())))
    }

    /// The curve through three points an end has: an arc, for a chamfer a line.
    fn arc(&self, through: V3) -> EndCurve {
        if self.radius.is_some() { EndCurve::Arc(through) } else { EndCurve::Line }
    }

    // --------------------------------------------------------------- one blend going on

    /// Two blended edges going on tangentially: one section at the vertex. Each side's
    /// contact point is shared; where a side's faces differ (tangent there: a fuse's coplanar
    /// pieces, or a plane going on in a cylinder) the edge between them is cut back to it. No
    /// other edge meets the vertex.
    fn tangent_pair(&self, st: &Store, v: u32, edges: &[S], pair: [usize; 2], plan: &mut Plan) -> R<()> {
        let [n, m] = pair.map(|i| &self.edges[i]);
        let q = [n.contact_at(st, v, 0), n.contact_at(st, v, 1)];
        let middle = n.middle_at(st, v);
        // which side of m goes on from side 0 of n
        let first = or_decline((0..2).find(|&k| dist(m.contact_at(st, v, k), q[0]) <= self.tol))?;
        let of_m = [first, 1 - first];
        if n.convex != m.convex || dist(m.contact_at(st, v, of_m[1]), q[1]) > self.tol || dist(m.middle_at(st, v), middle) > self.tol {
            return decline();
        }
        let mut between = 0;
        for k in 0..2 {
            let (f, g) = (n.faces[k].f, m.faces[of_m[k]].f);
            let borders = |x: &S, sides: [S; 2]| self.blended(*x).is_none() && matches!(self.uses_of(*x)[..], [a, b] if has(&sides, a.f) && has(&sides, b.f) && has(&[a.f, b.f], f) && has(&[a.f, b.f], g));
            let edge = edges.iter().copied().find(|x| borders(x, [f, g]));
            plan.move_corner(v, f, q[k]);
            if f.idx() != g.idx() {
                plan.move_corner(v, g, q[k]);
                let normals = (face_normal(st, f, q[k]), face_normal(st, g, q[k]));
                if edge.is_none() || !matches!(normals, (Some(a), Some(b)) if dot(a, b) > 1.0 - 1e-9) {
                    return decline();
                }
            }
            // (for one face on both: its own seam there, a hole's wall)
            if let Some(x) = edge {
                plan.cut_back(x, v, q[k]);
                between += 1;
            }
        }
        if edges.len() != 2 + between {
            return decline();
        }
        // the same blend going on along one line: one face (arcs of one circle keep a face
        // each, as the seam of the face they leave splits them)
        if let (Shape::Line(a), Shape::Line(b)) = (&n.shape, &m.shape) {
            if len(cross(a.dir, b.dir)) <= 1e-12 && (0..2).all(|k| len(cross(sub(b.contact[of_m[k]], a.contact[k]), a.dir)) <= self.tol) {
                plan.joints.push((v, pair[0], pair[1]));
            }
        }
        plan.end(End { blend: pair[0], vertex: v, from: q[0], to: q[1], curve: self.arc(middle), shared: true });
        plan.end(End { blend: pair[1], vertex: v, from: q[of_m[0]], to: q[of_m[1]], curve: self.arc(middle), shared: true });
        Ok(())
    }

    // --------------------------------------------------------------- one blend ending

    /// A concave line ending on a plane normal to it that is made of coplanar faces (a fused
    /// bracket's front): the fill joins the two faces it meets into one, with itself (as the
    /// Boolean construction merges the fill's end cap with the faces it lies on).
    fn end_on_split_plane(&self, st: &Store, v: u32, edges: &[S], splits: &[S], i: usize, plan: &mut Plan) -> R<()> {
        let n = &self.edges[i];
        let line = n.line()?;
        let mut faces = [S::NONE; 2];
        let q = [n.contact_at(st, v, 0), n.contact_at(st, v, 1)];
        for k in 0..2 {
            let f = n.faces[k].f;
            let x = self.other_edge(edges, n.edge, f)?;
            faces[k] = or_decline(self.uses_of(x).iter().map(|u| u.f).find(|g| g.idx() != f.idx()))?;
            let (normal, _) = or_decline(plane_of(st, faces[k]))?;
            if n.convex || 1.0 - abs(dot(normal, line.dir)) > 1e-12 || line_of(st, x).is_none() {
                return decline();
            }
            plan.move_corner(v, f, q[k]);
            plan.cut_back(x, v, q[k]);
        }
        // one plane, faces used alike, the splits in it
        let there = plane_of(st, faces[0]);
        if faces[0].idx() == faces[1].idx() || faces[0].rev() != faces[1].rev() || !self.one_plane(there, plane_of(st, faces[1])) {
            return decline();
        }
        if splits.iter().any(|x| self.uses_of(*x).iter().any(|u| !self.one_plane(there, plane_of(st, u.f)))) {
            return decline();
        }
        let end = plan.end(End { blend: i, vertex: v, from: q[0], to: q[1], curve: self.arc(n.middle_at(st, v)), shared: false });
        plan.joins.push(Join { faces, end });
        Ok(())
    }

    /// The three plane faces of a corner of three lines.
    fn three_planes(&self, st: &Store, edges: &[S]) -> R<Vec<S>> {
        let mut faces: Vec<S> = Vec::new();
        for &x in edges {
            let sides = or_decline(self.sides(x))?;
            let ([Some(a), Some(b)], Some(_)) = (sides.map(|f| plane_of(st, f)), line_of(st, x)) else { return decline() };
            if dot(a.0, b.0) > 1.0 - 1e-10 {
                return decline();
            }
            for f in sides {
                if !has(&faces, f) {
                    faces.push(f);
                }
            }
        }
        if faces.len() == 3 { Ok(faces) } else { decline() }
    }

    /// One blended line ending on the corner's third face: with its section if that is normal
    /// to the edge, else going on to the face's plane and ending on that (in an ellipse of
    /// the cylinder, a line of the chamfer).
    fn end_on_face(&self, st: &Store, v: u32, edges: &[S], faces: &[S], i: usize, plan: &mut Plan) -> R<()> {
        let n = &self.edges[i];
        let line = n.line()?;
        let face = or_decline(faces.iter().copied().find(|f| n.side_of(*f).is_none()))?;
        let (normal, height) = or_decline(plane_of(st, face))?;
        let slope = dot(normal, line.dir);
        let square = 1.0 - abs(slope) <= 1e-12;
        if !square && abs(slope) < 0.2 {
            return decline();
        }
        let onto = |p: V3| madd(p, line.dir, (height - dot(normal, p)) / slope);
        let q = if square { [n.contact_at(st, v, 0), n.contact_at(st, v, 1)] } else { line.contact.map(onto) };
        for k in 0..2 {
            plan.move_corner(v, n.faces[k].f, q[k]);
            plan.cut_back(self.other_edge(edges, n.edge, n.faces[k].f)?, v, q[k]);
        }
        let curve = if square {
            self.arc(n.middle_at(st, v))
        } else if self.radius.is_some() {
            EndCurve::Across(normal, onto(line.axis), onto(line.middle))
        } else {
            EndCurve::Line
        };
        let end = plan.end(End { blend: i, vertex: v, from: q[0], to: q[1], curve, shared: false });
        plan.inserts.push((v, face.idx(), end));
        Ok(())
    }

    // --------------------------------------------------------------- two blends meeting

    /// Two blended lines, both convex or both concave (the third edge either way): the
    /// blends, carried on past the corner, meet where their surfaces cross.
    fn mitre(&self, st: &Store, v: u32, edges: &[S], blend: [usize; 2], plan: &mut Plan) -> R<()> {
        let ends = blend.map(|i| &self.edges[i]);
        let [n, m] = ends;
        let (a, b) = (n.line()?, m.line()?);
        if n.convex != m.convex || len(cross(a.dir, b.dir)) < 1e-6 {
            return decline();
        }
        let sharp = or_decline(edges.iter().copied().find(|x| self.blended(*x).is_none()))?;
        let shared = or_decline(n.faces.iter().map(|u| u.f).find(|f| m.side_of(*f).is_some()))?;
        let (Some(sn), Some(sm)) = (n.side_of(shared), m.side_of(shared)) else { return decline() };
        let wall = [n.faces[1 - sn].f, m.faces[1 - sm].f];
        let beside = self.uses_of(sharp).iter().map(|u| u.f).collect::<Vec<_>>();
        if !wall.iter().all(|f| has(&beside, *f)) {
            return decline();
        }
        let (o, d, _) = or_decline(line_of(st, sharp))?;
        let (top, g1) = or_decline(meet3(a.contact[sn], a.dir, b.contact[sm], b.dir))?;
        let (foot_n, g2) = or_decline(meet3(a.contact[1 - sn], a.dir, o, d))?;
        let (foot_m, g3) = or_decline(meet3(b.contact[1 - sm], b.dir, o, d))?;
        if g1 > self.tol || g2 > self.tol || g3 > self.tol {
            return decline();
        }
        let meeting = Meeting { blend, shared, side: [sn, sm], wall, sharp, top, foot: [foot_n, foot_m] };
        if dist(foot_n, foot_m) > self.tol { self.uneven_mitre(st, v, &meeting, plan) } else { self.even_mitre(v, &meeting, plan) }
    }

    /// The ends of both blends in one mitre, from the top to a point.
    fn mitre_ends(&self, v: u32, m: &Meeting, to: V3, curve: EndCurve, plan: &mut Plan) {
        for k in 0..2 {
            let (from, to) = if m.side[k] == 0 { (m.top, to) } else { (to, m.top) };
            plan.end(End { blend: m.blend[k], vertex: v, from, to, curve, shared: true });
        }
    }

    /// Both contacts on the walls reach the sharp edge in one point: the mitre runs from
    /// there to the top.
    fn even_mitre(&self, v: u32, m: &Meeting, plan: &mut Plan) -> R<()> {
        let foot = m.foot[0];
        let curve = match self.radius {
            Some(r) => {
                // the axes meet: the cylinders (of one radius) cross in two ellipses about that
                // point; the one through the corner points has the foot on the axes' plane
                // (major axis) and the top off it (minor, the radius)
                let [a, b] = m.blend.map(|i| self.edges[i].line());
                let (a, b) = (a?, b?);
                let (centre, gap) = or_decline(meet3(a.axis, a.dir, b.axis, b.dir))?;
                let (major, minor) = (sub(foot, centre), sub(m.top, centre));
                let on_blend = |l: &Line| abs(len(cross(sub(foot, l.axis), l.dir)) - r) <= self.tol;
                if gap > self.tol || abs(len(minor) - r) > self.tol || abs(dot(major, minor)) > self.tol * r || !on_blend(a) || !on_blend(b) || len(major) < r - self.tol {
                    return decline();
                }
                EndCurve::Quarter(centre)
            }
            None => EndCurve::Line,
        };
        plan.move_corner(v, m.shared, m.top);
        plan.move_corner(v, m.wall[0], foot);
        plan.move_corner(v, m.wall[1], foot);
        plan.cut_back(m.sharp, v, foot);
        self.mitre_ends(v, m, foot, curve, plan);
        Ok(())
    }

    /// The walls slant apart: the contacts reach the sharp edge at two heights. The blend
    /// whose contact is the farther from the shared face (`far`) runs on to the sharp edge;
    /// the other's (`near`) contact goes on past it in its wall's plane to the mitre (in
    /// `corner`), and from there the far blend crosses that plane back to its own contact on
    /// the sharp edge (as when the far blend's tool is trimmed by the near one's wall).
    fn uneven_mitre(&self, st: &Store, v: u32, m: &Meeting, plan: &mut Plan) -> R<()> {
        let (normal, height) = or_decline(plane_of(st, m.shared))?;
        let away = m.foot.map(|q| abs(dot(normal, q) - height));
        let i = if away[0] > away[1] { 0 } else { 1 };
        let j = 1 - i;
        let (far, near) = (&self.edges[m.blend[i]], &self.edges[m.blend[j]]);
        let (fl, nl) = (far.line()?, near.line()?);
        let (wall, wall_height) = or_decline(plane_of(st, m.wall[j]))?;
        let from_corner = |n: &NetEdge| {
            let [a, b] = n.ends(st);
            or_decline(unit(sub(st.v[if a == v { b } else { a } as usize].p, st.v[v as usize].p), 1e-300))
        };
        let (along_far, along_near) = (from_corner(far)?, from_corner(near)?);
        let contact = nl.contact[1 - m.side[j]];
        let (corner, curve) = match self.radius {
            Some(r) => {
                let (centre, gap) = or_decline(meet3(fl.axis, fl.dir, nl.axis, nl.dir))?;
                if gap > self.tol || abs(dist(m.top, centre) - r) > self.tol {
                    return decline();
                }
                // the mitre's plane: through the axes' crossing, spanned by the direction to
                // the top (minor axis) and the corner's diagonal (major axis)
                let up = or_decline(unit(sub(m.top, centre), 1e-300))?;
                let sum = add(along_far, along_near);
                let diagonal = or_decline(unit(sub(sum, scale(up, dot(sum, up))), 1e-300))?;
                let corner = on_plane(contact, nl.dir, centre, cross(diagonal, up))?;
                let major = if dot(sub(corner, centre), diagonal) < 0.0 { scale(diagonal, -1.0) } else { diagonal };
                let frame = or_decline(Frame::new(centre, cross(major, up), Some(major)))?;
                (corner, EndCurve::Ellipse(frame, r / len(cross(major, fl.dir)), r))
            }
            None => {
                let across = or_decline(unit(cross(sub(fl.contact[1], fl.contact[0]), fl.dir), 1e-300))?;
                (on_plane(contact, nl.dir, fl.contact[0], across)?, EndCurve::Line)
            }
        };
        let foot = m.foot[i];
        // past the near contact on the sharp edge (going toward the corner), off both contacts
        // there, in the near wall's plane
        if dot(sub(corner, m.foot[j]), along_near) > self.tol || m.foot.iter().any(|q| dist(corner, *q) <= self.tol) || abs(dot(wall, corner) - wall_height) > self.tol {
            return decline();
        }
        plan.move_corner(v, m.shared, m.top);
        plan.move_corner(v, m.wall[i], foot);
        plan.move_corner(v, m.wall[j], corner);
        plan.cut_back(m.sharp, v, foot);
        self.mitre_ends(v, m, corner, curve, plan);
        // the far blend's second end curve: its surface across the near wall's plane
        let curve = match self.radius {
            Some(r) => {
                let slope = dot(wall, fl.dir);
                let centre = madd(fl.axis, fl.dir, (wall_height - dot(wall, fl.axis)) / slope);
                // (the axis square to the wall: a circle, any axes)
                let major = or_decline(unit(sub(fl.dir, scale(wall, slope)), 1e-9).or(unit(sub(corner, centre), 1e-300)))?;
                let frame = or_decline(Frame::new(centre, wall, Some(major)))?;
                let a = r / abs(slope);
                let (t0, t1) = (ellipse_angle(&frame, a, r, corner), ellipse_angle(&frame, a, r, foot));
                let t = t0 + 0.5 * (eval::rem(t1 - t0 + PI, TAU) - PI);
                EndCurve::Across(wall, centre, frame.to_world([a * cos(t), r * sin(t), 0.0]))
            }
            None => EndCurve::Line,
        };
        let (from, to) = if far.side_of(m.wall[i]) == Some(1) { (corner, foot) } else { (foot, corner) };
        let end = plan.end(End { blend: m.blend[i], vertex: v, from, to, curve, shared: false });
        plan.inserts.push((v, m.wall[j].idx(), end));
        Ok(())
    }

    // --------------------------------------------------------------- three blends meeting

    /// Three blended lines, all convex or (for fillets) all concave: each face's corner is
    /// where the two contacts on it meet; between them lies the ball that touches all three.
    fn ball_corner(&self, st: &Store, v: u32, faces: &[S], blends: &[usize], plan: &mut Plan) -> R<()> {
        let convex = self.edges[blends[0]].convex;
        if blends.iter().any(|&i| self.edges[i].convex != convex) || (self.radius.is_none() && !convex) {
            return decline();
        }
        let mut points = [[0.0; 3]; 3];
        for (point, &f) in points.iter_mut().zip(faces) {
            let mut on = Vec::new();
            for &i in blends {
                if let Some(side) = self.edges[i].side_of(f) {
                    let l = self.edges[i].line()?;
                    on.push((l.contact[side], l.dir));
                }
            }
            let [(p, d), (q, e)] = on[..] else { return decline() };
            let (meet, gap) = or_decline(meet3(p, d, q, e))?;
            if gap > self.tol {
                return decline();
            }
            *point = meet;
            plan.move_corner(v, f, meet);
        }
        let centre = match self.radius {
            Some(r) => self.ball_centre(st, faces, if convex { -r } else { r }, &points)?,
            None => [0.0; 3],
        };
        for &i in blends {
            let corner = |u: EUse| or_decline(faces.iter().position(|f| f.idx() == u.f.idx())).map(|k| points[k]);
            let [a, b] = self.edges[i].faces;
            let (from, to) = (corner(a)?, corner(b)?);
            let curve = match self.radius {
                Some(r) => EndCurve::Arc(madd(centre, unit(sub(add(from, to), scale(centre, 2.0)), 1e-300).unwrap_or([0.0; 3]), r)),
                None => EndCurve::Line,
            };
            plan.end(End { blend: i, vertex: v, from, to, curve, shared: false });
        }
        plan.patches.push(Patch { vertex: v, centre, points, concave: !convex });
        Ok(())
    }

    /// Centre of the ball touching three plane faces, `offset` along their outward normals
    /// from them, checked to touch them in the points given.
    fn ball_centre(&self, st: &Store, faces: &[S], offset: f64, points: &[V3; 3]) -> R<V3> {
        let mut planes = Vec::new();
        for f in faces {
            let (n, h) = or_decline(plane_of(st, *f))?;
            planes.push((n, h + offset));
        }
        let [(n0, h0), (n1, h1), (n2, h2)] = planes[..] else { return decline() };
        let det = dot(n0, cross(n1, n2));
        if abs(det) < 1e-12 {
            return decline();
        }
        let sum = add(add(scale(cross(n1, n2), h0), scale(cross(n2, n0), h1)), scale(cross(n0, n1), h2));
        let centre = scale(sum, 1.0 / det);
        if points.iter().any(|p| abs(dist(*p, centre) - abs(offset)) > self.tol) { decline() } else { Ok(centre) }
    }
}
