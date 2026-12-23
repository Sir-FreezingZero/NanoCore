//! A closed circular edge between faces of revolution about its axis (a plane normal to it, a
//! cylinder, a cone or a sphere: a hole's rim, a shaft's end, a counterbore's step), standing
//! alone. The section revolved about the axis gives the blend face and the two contact
//! circles; a plane's loop gets its contact circle, a curved face's its contact circle and
//! its seam cut back to it.

use super::*;

struct Rim {
    edge: S,
    vertex: u32,
    /// the circle: centre, axis (the section's), radius
    centre: V3,
    axis: V3,
    radius: f64,
    faces: [EUse; 2],
    sec: Sec,
    profile: Profile,
    /// the edge's point and the contact points in the section through the rim's vertex
    start: V3,
    contact: [V3; 2],
    /// the curved faces' seams that end at the rim, and the parameter each is cut back to
    seam: [Option<(S, f64)>; 2],
}

pub(super) fn rim(st: &mut Store, solid: S, e: S, b: Blend, reference: Option<S>) -> R<Done> {
    let rim = Rim::new(st, solid, e, b, reference)?;
    for side in 0..2 {
        rim.room(st, side)?;
    }
    let (blend, circles) = rim.blend_face(st, b)?;
    let mut faces = Vec::new();
    for side in 0..2 {
        let f = rim.faces[side].f;
        let new = match rim.seam[side] {
            None => rim.plane_face(st, f, circles[side])?,
            Some(seam) => rim.curved_face(st, f, seam, circles[side])?,
        };
        faces.push((f, new));
    }
    Ok(Done { solid: with_faces(st, solid, &faces, &[blend])?, faces, blends: alloc::vec![(e, blend)] })
}

impl Rim {
    fn new(st: &Store, solid: S, e: S, b: Blend, reference: Option<S>) -> R<Rim> {
        let ed = st.e[e.i()];
        let Curve::Conic { f: circle, a: radius, .. } = st.g.curves[ed.c as usize] else { return decline() };
        if abs(ed.t[1] - ed.t[0] - TAU) > 1e-9 {
            return decline();
        }
        let faces = by_reference(edge_faces(st, solid, e)?, reference)?;
        if faces.iter().any(|u| !matches!(st.g.surfs[st.f[u.f.i()].s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. })) {
            return decline();
        }
        let sec = section(st, e, &faces)?;
        let profile = profile(&sec, b, e)?;
        if !sec.revolved || profile.len() != 3 {
            return decline();
        }
        let place = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
        let mut rim = Rim {
            edge: e,
            vertex: ed.v[0],
            centre: circle.o,
            axis: sec.b,
            radius,
            faces,
            start: place(sec.e),
            contact: [place(profile[1].0), place(profile[2].0)],
            sec,
            profile,
            seam: [None; 2],
        };
        // at its vertex: only the seams of the curved faces
        let others: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|x| x.idx() != e.idx() && st.e[x.i()].v.contains(&rim.vertex)).collect();
        for side in 0..2 {
            rim.seam[side] = rim.seam_of(st, side, &others)?;
        }
        if others.len() != rim.seam.iter().flatten().count() {
            return decline();
        }
        Ok(rim)
    }

    /// The seam of a side's face that ends at the rim (None for a plane, in which the rim must
    /// be a loop of its own), with the parameter where the contact circle crosses it.
    fn seam_of(&self, st: &Store, side: usize, at_vertex: &[S]) -> R<Option<(S, f64)>> {
        let f = self.faces[side].f;
        let wires = st.kids(f.fwd());
        let uses = |x: S| wires.iter().map(|w| st.kids(w.fwd()).iter().filter(|y| y.idx() == x.idx()).count()).sum::<usize>();
        if uses(self.edge) != 1 {
            return decline();
        }
        if is_plane(st, f) {
            return if wires.iter().any(|w| self.is_wire(st, *w)) { Ok(None) } else { decline() };
        }
        // (a line on a cylinder or cone, a meridian arc on a sphere)
        let seam = or_decline(at_vertex.iter().copied().find(|x| uses(*x) == 2))?;
        let sd = st.e[seam.i()];
        if sd.c == NONE || !matches!(st.g.curves[sd.c as usize], Curve::Line { .. } | Curve::Conic { .. }) || sd.v[0] == sd.v[1] {
            return decline();
        }
        let tol = 10.0 * st.tol.lin;
        let (t, off) = eval::project_curve(&st.g, sd.c, sd.t[0], sd.t[1], self.contact[side]);
        if off > tol || sd.t.iter().any(|end| abs(t - end) <= tol) {
            return decline();
        }
        Ok(Some((seam, t)))
    }

    /// Whether a wire is the rim and nothing else.
    fn is_wire(&self, st: &Store, w: S) -> bool {
        matches!(st.kids(w.fwd()), [x] if x.idx() == self.edge.idx())
    }

    /// The other edges of a side's face lie beyond the blend's reach: across a plane from the
    /// rim's circle, along a curved face's axis from the contact circle.
    fn room(&self, st: &Store, side: usize) -> R<()> {
        let f = self.faces[side].f;
        let gap = 100.0 * st.tol.lin;
        let start = dot(sub(self.start, self.centre), self.axis);
        let contact = dot(sub(self.contact[side], self.start), self.axis);
        for x in st.explore(f, Kind::Edge) {
            if x.idx() == self.edge.idx() || self.seam[side].is_some_and(|s| s.0.idx() == x.idx()) || st.e[x.i()].c == NONE {
                continue;
            }
            let clear = if is_plane(st, f) {
                edge_to_circle(st, x, self.centre, self.axis, self.radius).is_some_and(|m| m > dist(self.contact[side], self.start) + gap)
            } else {
                // (wholly on one side of the strip between the rim and the contact circle)
                let [lo, hi] = span_along(st, x, self.centre, self.axis).map(|h| h - start);
                if contact >= 0.0 { lo > contact + gap || hi < -gap } else { hi < contact - gap || lo > gap }
            };
            if !clear {
                return decline();
            }
        }
        Ok(())
    }

    /// The blend face (its normal away from the material) and the contact circles: taken from
    /// the section revolved about the axis.
    fn blend_face(&self, st: &mut Store, b: Blend) -> R<(S, [S; 2])> {
        let sec = &self.sec;
        let place = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
        let section = profile_face(st, &self.profile, &sec.lines(b), &place)?;
        let ring = build::revolve(st, section, sec.origin, self.axis, TAU)?;
        let (vertices, edges) = (st.explore(ring, Kind::Vertex), st.explore(ring, Kind::Edge));
        let circle = |p: V3| -> R<S> {
            let v = or_decline(vertices.iter().find(|x| dist(st.v[x.i()].p, p) <= 1e3 * st.tol.lin))?.idx();
            or_decline(edges.iter().copied().find(|x| {
                let xd = st.e[x.i()];
                xd.v == [v, v] && xd.c != NONE && matches!(st.g.curves[xd.c as usize], Curve::Conic { .. })
            }))
        };
        let circles = [circle(self.contact[0])?, circle(self.contact[1])?];
        let between = |f: &S| {
            let around = st.explore(*f, Kind::Edge);
            circles.iter().all(|c| around.iter().any(|x| x.idx() == c.idx()))
        };
        let face = or_decline(mass::face_uses(st, ring).into_iter().find(between))?;
        Ok((if sec.convex { face.flip() } else { face }, circles))
    }

    /// A circle about the axis used so that it turns the way `like` does.
    fn turned(&self, st: &Store, circle: S, like: S) -> S {
        let turns = |x: S| {
            let xd = st.e[x.i()];
            let q = eval::curve(&st.g, xd.c, xd.t[0]);
            dot(cross(sub(q.p, self.centre), if x.rev() { scale(q.d1, -1.0) } else { q.d1 }), self.axis) > 0.0
        };
        if turns(circle) == turns(like) { circle } else { circle.flip() }
    }

    fn plane_face(&self, st: &mut Store, f: S, circle: S) -> R<S> {
        let fd = st.f[f.i()];
        let mut wires = st.kids(f.fwd()).to_vec();
        for w in wires.iter_mut().filter(|w| self.is_wire(st, **w)).collect::<Vec<_>>() {
            let turned = self.turned(st, circle, st.kids(w.fwd())[0]);
            *w = st.wire(&[turned])?.xor(w.rev());
        }
        build::face_auto(st, fd.s, &wires, fd.tol)
    }

    /// A curved face with its seam cut back to the contact circle.
    fn curved_face(&self, st: &mut Store, f: S, (seam, cut): (S, f64), circle: S) -> R<S> {
        let fd = st.f[f.i()];
        let sd = st.e[seam.i()];
        let at_cut = S::new(Kind::Vertex, st.e[circle.i()].v[0]);
        let vertex = |k: usize| S::new(Kind::Vertex, sd.v[k]);
        let shorter = if sd.v[0] == self.vertex { st.edge(sd.c, cut, sd.t[1], at_cut, vertex(1), sd.tol)? } else { st.edge(sd.c, sd.t[0], cut, vertex(0), at_cut, sd.tol)? };
        let kept = or_decline(st.pcurve(seam, fd.s))?;
        st.add_pcurve(shorter, fd.s, kept)?;
        self.circle_pcurve(st, circle, fd.s)?;
        let mut wires = Vec::new();
        for w in st.kids(f.fwd()).to_vec() {
            let uses: Vec<S> = st.kids(w.fwd()).iter().map(|&x| if x.idx() == self.edge.idx() { self.turned(st, circle, x) } else if x.idx() == seam.idx() { shorter.xor(x.rev()) } else { x }).collect();
            wires.push(st.wire(&uses)?.xor(w.rev()));
        }
        st.face(fd.s, &wires, fd.tol)
    }

    /// The contact circle's pcurve, in the same turn of the surface's period as the rim's.
    fn circle_pcurve(&self, st: &mut Store, circle: S, s: u32) -> R<()> {
        let rims = or_decline(st.pcurve(self.edge, s))?[0];
        let mut pc = crate::pcurve::compute(st, circle, s)?;
        let low = |c: u32, t: [f64; 2]| {
            let (a, b) = (eval::curve2_pt(&st.g, c, t[0]), eval::curve2_pt(&st.g, c, t[1]));
            [min(a[0], b[0]), min(a[1], b[1])]
        };
        let (want, have) = (low(rims, st.e[self.edge.i()].t), low(pc, st.e[circle.i()].t));
        let period = eval::periods(&st.g, s);
        let shift = [0, 1].map(|j| if period[j] > 0.0 { period[j] * round((want[j] - have[j]) / period[j]) } else { 0.0 });
        if shift != [0.0, 0.0] {
            pc = crate::pcurve::shifted(&mut st.g, pc, shift)?;
        }
        st.add_pcurve(circle, s, [pc, NONE])
    }
}
