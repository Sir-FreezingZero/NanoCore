//! The tool of one edge: the region between the edge and its blend, made long enough at both
//! ends. Straight edges have their section extruded, arcs revolved, edges whose section
//! changes are marched along (`rollball::tool`).

use super::*;

/// How a tool gets past what stands at the edge's ends.
#[derive(Clone, Copy, PartialEq)]
enum Plan {
    /// On through it, so many times as far as its slant asks for; `Reach` then carries the
    /// wall on through the blend.
    Through(f64),
    /// Trimmed by the surfaces of all the walls the blend runs into there.
    Trimmed,
    /// The same, but not past the middle of a round one: beside it the tool may find what is
    /// behind.
    Halfway,
    /// Ended exactly in a plane face square to the edge that ends the solid there.
    Flush,
}

impl Plan {
    fn at_walls(self) -> bool {
        matches!(self, Plan::Trimmed | Plan::Halfway)
    }
}

/// The plans for a convex edge whose tool, made by the usual ones, stops inside something else:
/// that is gone through (a wall flush with one of the faces), or not gone into at all.
///
/// (Why more than one length: a tool must end in the air, or in material across a gap from the
/// edge, which does not count. Which of the two material at its end is depends on all the
/// tool passes, so only the Boolean in `Reach` tells. A length worked out from the faces at the
/// end, or by looking for the first place where the section is in the air, was tried on 4,000
/// blends: it runs into other material or stops short where one of these is right.)
const LAST_RESORTS: [Plan; 3] = [Plan::Through(2.0), Plan::Through(4.0), Plan::Flush];

/// The tool of treated edge number `index`. Corner tools its shape depends on go to `tools`.
pub(super) fn edge_tool(st: &mut Store, job: &Job, index: usize, tools: &mut Tools) -> R<S> {
    let t = EdgeTool::new(st, job, index)?;
    let (tool, at_wall) = t.make(st, Plan::Through(1.0), tools);
    let check = at_wall || tool.is_ok() && (t.contacts_leave_faces(st)? || t.meets_other_faces(st, tool?)?);
    let why = match if check { t.checked(st, tool, false) } else { tool } {
        Err(why) => why,
        done => return done,
    };
    // (walls there may be though none was met: that is looked at in one point past each end,
    // where there can be a hole)
    let (walls, clear) = t.look_at_walls(st);
    let mut plans = Vec::new();
    if at_wall && walls && clear {
        plans.push(Plan::Trimmed);
    }
    if t.sec.convex && !t.sec.free {
        plans.extend(LAST_RESORTS);
    }
    // (where the blend can go on past some of several walls, or one it grazes, it should: so
    // this is last)
    if walls {
        if !plans.contains(&Plan::Trimmed) {
            plans.push(Plan::Trimmed);
        }
        plans.push(Plan::Halfway);
    }
    for plan in plans {
        let flush = plan == Plan::Flush;
        if flush && !(0..2).any(|end| square_end(st, job.solid, t.ed.v[end], t.leaving(st, end))) {
            continue;
        }
        let (tool, _) = t.make(st, plan, tools);
        if let Ok(x) = t.checked(st, tool, flush) {
            return Ok(x);
        }
    }
    Err(why)
}

/// One edge at work.
struct EdgeTool<'a> {
    job: &'a Job<'a>,
    index: usize,
    edge: S,
    ed: Edge,
    faces: &'a [EUse; 2],
    sec: &'a Sec,
    profile: Profile,
    lines: [bool; 3],
    /// ends where another treated edge goes on with the same tangent: the tools meet
    /// exactly there, on the plane normal to the tangent
    joined: [bool; 2],
}

/// What is to be done at the ends of a straight tool.
#[derive(Default)]
struct StraightEnds {
    /// how far it goes on past each end
    beyond: [f64; 2],
    /// corners where it is cut by the region on the far side of another edge's blend:
    /// (vertex, that treated edge, how far past the vertex the two overlap)
    overlaps: Vec<(u32, usize, f64)>,
    /// planes that end it: (point, normal towards the edge)
    planes: Vec<(V3, V3)>,
    /// curved walls that end it, with their end
    walls: Vec<(S, usize)>,
}

impl<'a> EdgeTool<'a> {
    fn new(st: &Store, job: &'a Job<'a>, index: usize) -> R<Self> {
        let Treated { edge, faces, sec } = &job.treated[index];
        let ed = st.e[edge.i()];
        let joined = [0, 1].map(|end| {
            let away = leaving(st, *edge, ed.t[end]);
            job.treated.iter().filter(|o| o.edge.idx() != edge.idx()).any(|o| {
                let od = st.e[o.edge.i()];
                (0..2).any(|k| od.v[k] == ed.v[end] && dot(away, leaving(st, o.edge, od.t[k])) <= 1e-9 - 1.0)
            })
        });
        Ok(EdgeTool { job, index, edge: *edge, ed, faces, sec, profile: profile(sec, job.blend, *edge)?, lines: sec.lines(job.blend), joined })
    }

    /// The tool by a plan (made as if nothing but the walls at its ends were there), and
    /// whether an end runs into a wall.
    fn make(&self, st: &mut Store, plan: Plan, tools: &mut Tools) -> (R<S>, bool) {
        let mut at_wall = false;
        let tool = if self.sec.free {
            self.free(st, plan, &mut at_wall)
        } else if self.sec.revolved {
            self.revolved(st, plan, &mut at_wall)
        } else {
            self.straight(st, plan, tools, &mut at_wall)
        };
        (tool, at_wall)
    }

    /// The part of the tool that belongs to the edge (`Reach`).
    fn checked(&self, st: &mut Store, tool: R<S>, flush: bool) -> R<S> {
        let middles = self.middles(st);
        Reach { solid: self.job.solid, edge: self.edge, faces: self.faces, convex: self.sec.convex, radius: self.job.radius, flush, middles: &middles }.of(st, tool?)
    }

    /// Direction in which the edge leaves one of its ends.
    fn leaving(&self, st: &Store, end: usize) -> V3 {
        leaving(st, self.edge, self.ed.t[end])
    }

    /// The faces standing at an end: not the edge's own, nor any that merely continue them.
    fn walls(&self, st: &Store, end: usize) -> Vec<S> {
        walls_at(st, self.job.solid, self.faces, self.ed.v[end])
    }

    /// Whether another blend ends at the same wall: a hole in a blended outline. The two would
    /// meet beside it.
    fn shared_wall(&self, st: &Store, wall: S) -> bool {
        let corners = st.explore(wall, Kind::Vertex);
        self.job.treated.iter().enumerate().any(|(i, t)| {
            let ends = st.e[t.edge.i()].v;
            i != self.index && corners.iter().any(|v| ends.contains(&v.idx()) && !self.ed.v.contains(&v.idx()))
        })
    }

    /// The walls that a blend is trimmed by at an end, and how far past the end its tool is to
    /// go for that (`None`: no walls there).
    fn stop_at_walls(&self, st: &Store, end: usize, plan: Plan) -> R<Option<(Vec<S>, f64)>> {
        let v = self.ed.v[end];
        let walls = one_per_surface(st, &self.walls(st, end));
        if walls.is_empty() {
            return Ok(None);
        }
        let away = scale(self.leaving(st, end), -1.0);
        let mut far = self.through(st, end, &walls, away, 2.0)?;
        for (i, w) in walls.iter().enumerate() {
            // (a corner of two walls standing out towards the edge: the blend goes on round it)
            if walls[..i].iter().any(|x| stands_out(st, self.job.solid, v, [*w, *x]) == Some(self.sec.convex)) {
                return fail(Code::Unsupported, v, 2.0);
            }
            if let Some(middle) = to_middle_of(st, *w, st.v[v as usize].p, away).filter(|_| plan == Plan::Halfway || self.shared_wall(st, *w)) {
                far = min(far, middle);
            }
        }
        Ok(Some((walls, far)))
    }

    /// Whether walls stand at the ends, and whether each end has one at most and runs into it
    /// at a clear angle.
    fn look_at_walls(&self, st: &Store) -> (bool, bool) {
        let (mut any, mut clear) = (false, true);
        for end in (0..2).filter(|&end| self.ed.v[0] != self.ed.v[1] && self.alone(end)) {
            let walls = one_per_surface(st, &self.walls(st, end));
            let p = st.v[self.ed.v[end] as usize].p;
            any |= !walls.is_empty();
            clear &= walls.len() <= 1 && walls.iter().all(|w| slant(st, *w, p, self.leaving(st, end)).is_some_and(|c| c >= 0.2));
        }
        (any, clear)
    }

    /// An end no other treated edge has a part in.
    fn alone(&self, end: usize) -> bool {
        !self.joined[end] && self.job.meeting_at(self.ed.v[end]) <= 1
    }

    /// Length of tool past an end that takes its section through the walls there.
    fn through(&self, st: &Store, end: usize, walls: &[S], along: V3, info: f64) -> R<f64> {
        let v = self.ed.v[end];
        past_walls(st, walls, v, along, &self.profile, self.sec, self.job.radius).ok_or(Error::new(Code::Unsupported, v, info))
    }

    /// The middle of the blend's section at places along the edge (none if it changes).
    fn middles(&self, st: &Store) -> Vec<V3> {
        if self.sec.free {
            return Vec::new();
        }
        let (p, q) = (self.profile[1].0, self.profile[2].0);
        let m = self.profile[1].1.unwrap_or([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]);
        let m = add(self.sec.origin, add(scale(self.sec.a, m[0]), scale(self.sec.b, m[1])));
        (1..8)
            .map(|k| {
                let t = (self.ed.t[1] - self.ed.t[0]) * 0.125 * k as f64;
                match st.g.curves[self.ed.c as usize] {
                    Curve::Line { d, .. } => madd(m, d, t),
                    Curve::Conic { f, .. } => Tr::rotate(self.sec.origin, f.z, t).pt(m),
                    _ => m,
                }
            })
            .collect()
    }

    // ------------------------------------------------------- does more than the ends matter?

    /// Whether a straight blend's contact lines leave its faces (or the faces joined to them
    /// across edges that are no edges: seams, coplanar faces a Boolean left apart): a hole in
    /// the way, a face narrower than the blend.
    fn contacts_leave_faces(&self, st: &Store) -> R<bool> {
        if self.sec.revolved {
            return Ok(false);
        }
        let (ed, tol) = (self.ed, st.tol.lin);
        let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
        let length = ed.t[1] - ed.t[0];
        for (side, contact) in [self.profile[1].0, self.profile[2].0].into_iter().enumerate() {
            let from = self.sec.place(contact);
            let line = |t: f64| (madd(from, d, t), d);
            let mut on = false;
            for f in one_surface(st, self.job.solid, self.faces[side].f) {
                let fi = finfo(st, f, 0, tol)?;
                let mid = madd(from, d, 0.5 * length);
                on |= in_face(st, &fi, st.g.nearest(fi.s, mid, None).0, mid, tol) != 0;
                for &border in &st.explore(f, Kind::Edge) {
                    let bd = st.e[border.i()];
                    // (edges at the blended edge's ends: its corners trim the line there)
                    if bd.c == NONE || not_an_edge(st, self.job.solid, border) || border.idx() == self.edge.idx() || bd.v.iter().any(|v| ed.v.contains(v)) {
                        continue;
                    }
                    let curve = |t: f64| { let x = eval::curve(&st.g, bd.c, t); (x.p, x.d1) };
                    if crate::isect::curve_curve(&line, [0.0, length], &curve, bd.t, tol).iter().any(|x| x.0 > tol && x.0 < length - tol) {
                        return Ok(true);
                    }
                }
            }
            if !on {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the tool meets the solid anywhere but on the faces at the edge's two ends (its
    /// own two, and those it passes through there).
    fn meets_other_faces(&self, st: &mut Store, tool: S) -> R<bool> {
        let tol = st.tol.lin;
        let mut near = Vec::new();
        for &f in &mass::face_uses(st, self.job.solid) {
            if st.explore(f, Kind::Vertex).iter().any(|x| self.ed.v.contains(&x.idx())) {
                near.push(finfo(st, f, 0, tol)?);
            }
        }
        let Ok(lines) = boolean(st, Op::Section, &[self.job.solid, tool], 0.0) else { return Ok(false) };
        Ok(st.explore(lines, Kind::Edge).iter().map(|x| st.e[x.i()]).filter(|x| x.c != NONE).any(|x| {
            let mid = st.middle_of(&x);
            !near.iter().any(|fi| {
                let (uv, off) = st.g.nearest(fi.s, mid, None);
                off <= tol + x.tol && in_face(st, fi, uv, mid, tol + x.tol) != 0
            })
        }))
    }

    // ------------------------------------------------------------ a section that changes

    fn free(&self, st: &mut Store, plan: Plan, at_wall: &mut bool) -> R<S> {
        let (ed, sec, size) = (self.ed, self.sec, self.job.size);
        let marched = |st: &mut Store, range: [f64; 2], beyond: [f64; 2]| crate::rollball::tool(st, self.edge, range, self.faces, self.job.blend, sec.convex, beyond, size);
        if ed.v[0] == ed.v[1] {
            // round and closed: in two halves
            let t = 0.5 * (ed.t[0] + ed.t[1]);
            let mut halves = Vec::new();
            for half in [[ed.t[0], t], [t, ed.t[1]]] {
                halves.push(marched(st, half, [0.0; 2])?);
            }
            let ring = merge_chains(st, halves)?;
            return if ring.len() == 1 { Ok(ring[0]) } else { fail(Code::Topology, self.edge.0, 30.0) };
        }
        let mut beyond = [0.0; 2];
        // (wall, end, the share of the edge that end's trimming looks at)
        let mut trims: Vec<(S, usize, f64)> = Vec::new();
        for end in 0..2 {
            if self.joined[end] {
                continue;
            }
            let walls = self.walls(st, end);
            if walls.is_empty() {
                continue;
            }
            beyond[end] = self.through(st, end, &walls, self.leaving(st, end), 2.0)?;
            if self.alone(end) {
                *at_wall = true;
                if let Some((walls, far)) = if plan.at_walls() { self.stop_at_walls(st, end, plan)? } else { None } {
                    beyond[end] = far;
                    let share = 0.5 * min(1.0, beyond[end] / dist(st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p));
                    trims.extend(walls.iter().map(|w| (*w, end, share)));
                }
            }
        }
        let mut tool = marched(st, ed.t, beyond)?;
        // (by the wall's whole surface: an end piece's sections, found anew, would lie next to
        // the tool's and not on them)
        for (wall, end, share) in trims {
            let keep = eval::curve_pt(&st.g, ed.c, ed.t[end] + 0.5 * share * (ed.t[1 - end] - ed.t[end]));
            let Some((side, inside)) = side_of(st, wall, keep, eval::curve_pt(&st.g, ed.c, ed.t[end]), 2.0 * size)? else { return fail(Code::Unsupported, ed.v[end], 4.0) };
            tool = boolean(st, if inside { Op::Common } else { Op::Cut }, &[tool, side], 0.0)?;
        }
        Ok(tool)
    }

    // ------------------------------------------------------------------ straight edges

    fn straight(&self, st: &mut Store, plan: Plan, tools: &mut Tools, at_wall: &mut bool) -> R<S> {
        let (ed, radius) = (self.ed, self.job.radius);
        let Curve::Line { d, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
        let length = ed.t[1] - ed.t[0];
        let ends = if self.sec.convex { self.straight_convex_ends(st, d, plan, at_wall)? } else { self.straight_concave_ends(st, d, plan, tools, at_wall)? };
        let [m0, m1] = ends.beyond;
        let start = |p: V2, along: f64| madd(self.sec.place_from(madd(self.sec.origin, d, -m0), p), d, along);
        let piece = |st: &mut Store, from: f64, l: f64| -> R<S> {
            let face = profile_face(st, &self.profile, &self.lines, &|p| start(p, from))?;
            build::extrude(st, face, scale(d, l))
        };
        let mut tool = piece(st, 0.0, length + m0 + m1)?;
        for (v, other, overlap) in ends.overlaps {
            let front = self.front_of(st, v, &self.job.treated[other], overlap)?;
            tool = boolean(st, Op::Cut, &[tool, front], 0.0)?;
        }
        for (at, n) in ends.planes {
            let Some(half) = half_space(st, at, n, 4.0 * (length + m0 + m1 + 4.0 * radius))? else { return fail(Code::Unsupported, ed.v[0], 2.0) };
            tool = boolean(st, Op::Common, &[tool, half], 0.0)?;
        }
        for (wall, end) in ends.walls {
            // (an end tangent to the wall reaches past it all along)
            let m = ends.beyond[end];
            let zone = if m == 0.0 { length } else { min(0.5 * length, 2.0 * radius + m) };
            let far = if end == 0 { piece(st, 0.0, m0 + zone)? } else { piece(st, m0 + length - zone, zone + m1)? };
            tool = self.trimmed(st, tool, far, wall, end, zone, length + m0 + m1 + 4.0 * radius)?;
        }
        Ok(tool)
    }

    /// The tool less what of its end piece `far` lies past the wall, which is looked at over
    /// `zone` (of the edge's parameter) from that end.
    fn trimmed(&self, st: &mut Store, tool: S, far: S, wall: S, end: usize, zone: f64, size: f64) -> R<S> {
        let t = self.ed.t[end];
        let inner = if end == 0 { t + 0.5 * zone } else { t - 0.5 * zone };
        let (keep, at) = (eval::curve_pt(&st.g, self.ed.c, inner), eval::curve_pt(&st.g, self.ed.c, t));
        trim_end(st, tool, far, wall, keep, at, size)
    }

    /// Convex ends go on through the end face; ends at a corner blend too (the union of the
    /// tools is cut). Where the solid goes on past the edge (the edge stands out of a face
    /// there) the tool would cut into that material: it stops at a wall square to the edge,
    /// and meets any other by the plan.
    fn straight_convex_ends(&self, st: &Store, d: V3, plan: Plan, at_wall: &mut bool) -> R<StraightEnds> {
        let (job, radius) = (self.job, self.job.radius);
        let mut out = StraightEnds::default();
        let stretch = if let Plan::Through(x) = plan { x } else { 1.0 };
        for end in 0..2 {
            if self.joined[end] {
                continue;
            }
            out.beyond[end] = 2.0 * radius * stretch;
            let v = self.ed.v[end];
            let p = st.v[v as usize].p;
            let away = if end == 0 { scale(d, -1.0) } else { d };
            if plan == Plan::Flush && square_end(st, job.solid, v, scale(away, -1.0)) {
                out.beyond[end] = 0.0;
                continue;
            }
            if plan.at_walls() && self.alone(end) {
                if let Some((walls, far)) = self.stop_at_walls(st, end, plan)? {
                    out.beyond[end] = far;
                    out.walls.extend(walls.iter().map(|w| (*w, end)));
                    continue;
                }
            }
            // a little way into the material the tool removes, off the faces' planes: past
            // the end, a point on the continuation of a face is on the boundary, not inside
            let probe = madd(madd(p, away, radius), self.sec.between(-1.0), 0.1 * radius);
            if classify(st, job.solid, probe, st.tol.lin)? != 1 {
                continue;
            }
            // a reflex corner where another treated convex straight edge meets this one (a
            // pocket's rim): the removal lies under both extended blends, as the concave
            // outside corner's material does: this tool goes on past the vertex and is cut
            // by the material side of the other blend
            let mut others = job.treated_at(st, v);
            others.retain(|&i| i != self.index);
            if let [o] = others[..] {
                let other = &job.treated[o];
                if job.degree(st, v) == 3 && other.sec.convex && !other.sec.revolved {
                    out.beyond[end] = self.overlap(st, v, d, other)?;
                    out.overlaps.push((v, o, out.beyond[end]));
                    continue;
                }
            }
            let walls = self.walls(st, end);
            // (none: the edge's own faces go on past the vertex, unselected; the blend ends
            // there, square)
            if walls.is_empty() || walls.iter().any(|f| square_to(st, *f, d)) {
                out.beyond[end] = 0.0;
                continue;
            }
            if others.is_empty() {
                out.beyond[end] = self.through(st, end, &walls, d, 2.0)?;
                *at_wall = true;
                continue;
            }
            // others end here too: at one slanting wall the blend ends on its plane or its
            // curved surface
            let slant = slant(st, walls[0], p, d);
            if walls.len() != 1 || !slant.is_some_and(|c| c >= 0.2) {
                return fail(Code::Unsupported, v, 2.0);
            }
            if let Surf::Plane { f } = st.g.surfs[st.f[walls[0].i()].s as usize] {
                out.planes.push((p, if dot(f.z, away) > 0.0 { scale(f.z, -1.0) } else { f.z }));
            } else {
                out.beyond[end] = through_slant(reach_all(&self.profile, self.sec), slant.unwrap(), radius);
                out.walls.push((walls[0], end));
            }
        }
        Ok(out)
    }

    /// Concave ends stop at the edge's end where the face standing there is square to it;
    /// else the fill goes on through the wall by the plan. Where other treated edges meet it,
    /// see `concave_corner_end`.
    fn straight_concave_ends(&self, st: &mut Store, d: V3, plan: Plan, tools: &mut Tools, at_wall: &mut bool) -> R<StraightEnds> {
        let mut out = StraightEnds::default();
        for end in 0..2 {
            if !self.alone(end) {
                continue;
            }
            let walls = one_per_surface(st, &self.walls(st, end));
            if !walls.iter().all(|f| square_to(st, *f, d)) {
                out.beyond[end] = self.past_concave_end(st, end, &walls, d, plan, at_wall, &mut out.walls)?;
            }
        }
        for end in 0..2 {
            if self.joined[end] || self.alone(end) {
                continue;
            }
            self.concave_corner_end(st, end, d, tools, &mut out)?;
        }
        Ok(out)
    }

    /// How far a fill goes on past an end at a wall that is not square to the edge, which is
    /// noted in `trims` if it is to be trimmed by that wall.
    fn past_concave_end(&self, st: &Store, end: usize, walls: &[S], along: V3, plan: Plan, at_wall: &mut bool, trims: &mut Vec<(S, usize)>) -> R<f64> {
        let v = self.ed.v[end];
        let tangent = tangent_end(st, self.faces, self.edge, self.ed.t[end], walls)?;
        if !plan.at_walls() && !tangent {
            *at_wall = true;
            return self.through(st, end, walls, along, 4.0);
        }
        if !tangent {
            let Some((walls, far)) = self.stop_at_walls(st, end, plan)? else { return self.through(st, end, walls, along, 4.0) };
            trims.extend(walls.iter().map(|w| (*w, end)));
            return Ok(far);
        }
        let [wall] = walls else { return fail(Code::Unsupported, v, 4.0) };
        let far = if tangent {
            0.0
        } else {
            let slant = slant(st, *wall, st.v[v as usize].p, along).unwrap_or(0.0);
            through_slant(reach_all(&self.profile, self.sec), slant, self.job.radius)
        };
        if !far.is_finite() {
            return fail(Code::Unsupported, v, 4.0);
        }
        trims.push((*wall, end));
        Ok(far)
    }

    /// A concave end where other treated concave straight edges meet this one (a vertex of
    /// three edges). Two of them: at an inside corner (material on past the end) the two
    /// fills overlap, their union is the corner; at an outside corner (a boss's) each fill
    /// goes on past the end and the corner is the common part of the two extensions (mitre).
    /// All three (a pocket's inside corner): the corner cell less the ball touching all three
    /// faces, and each fill starts on the plane through the ball's centre normal to its edge.
    fn concave_corner_end(&self, st: &mut Store, end: usize, d: V3, tools: &mut Tools, out: &mut StraightEnds) -> R<()> {
        let (job, radius) = (self.job, self.job.radius);
        let v = self.ed.v[end];
        let mut here = job.treated_at(st, v);
        let three_edges = job.degree(st, v) == 3;
        let straight_concave = |i: &usize| !job.treated[*i].sec.convex && !job.treated[*i].sec.revolved;
        if job.meeting_at(v) == 3 && three_edges && matches!(job.blend, Blend::Fillet(_)) {
            if here.len() != 3 || !here.iter().all(straight_concave) {
                return fail(Code::Unsupported, v, 1.0);
            }
            let at: Vec<&Treated> = here.iter().map(|&i| &job.treated[i]).collect();
            if !tools.corners_done.contains(&v) {
                let cell = concave_corner(st, v, &at, radius)?;
                tools.fuse.push(cell);
                tools.corners_done.push(v);
            }
            let (_, centre) = concave_planes(st, v, &at, radius)?;
            let along = dot(sub(centre, self.sec.origin), d);
            out.beyond[end] = if end == 0 { -along } else { along - (self.ed.t[1] - self.ed.t[0]) };
            return Ok(());
        }
        here.retain(|&i| i != self.index);
        let other = match here[..] {
            [o] if job.meeting_at(v) == 2 && three_edges && straight_concave(&o) => o,
            _ => return fail(Code::Unsupported, v, 1.0),
        };
        let away = if end == 0 { scale(d, -1.0) } else { d };
        let probe = madd(madd(st.v[v as usize].p, away, 0.5 * radius), self.sec.between(1.0), 0.3 * radius);
        match classify(st, job.solid, probe, st.tol.lin)? {
            1 => Ok(()),
            0 => {
                out.beyond[end] = self.overlap(st, v, d, &job.treated[other])?;
                out.overlaps.push((v, other, out.beyond[end]));
                Ok(())
            }
            _ => fail(Code::Unsupported, v, 1.0),
        }
    }

    /// How far past vertex v, along this edge, the part under both its blend and another
    /// straight edge's reaches: reach (1 + |cos phi|) / sin phi (phi: the angle between the
    /// edges), and some.
    fn overlap(&self, st: &Store, v: u32, d: V3, other: &Treated) -> R<f64> {
        let Curve::Line { d: od, .. } = st.g.curves[st.e[other.edge.i()].c as usize] else { return fail(Code::Unsupported, v, 1.0) };
        let c = abs(dot(d, od));
        let l = reach_all(&self.profile, self.sec) * (1.0 + c) / sqrt(1.0 - c * c) + self.job.radius;
        if l.is_finite() { Ok(l) } else { fail(Code::Unsupported, v, 1.0) }
    }

    /// Past an outside corner the material lies under both (extended) blends: what lies in
    /// front of the other edge's faces and over its blend, near the corner, is to be taken off
    /// this tool (which also trims it where a drafted wall leans away from it).
    fn front_of(&self, st: &mut Store, v: u32, other: &Treated, overlap: f64) -> R<S> {
        let (sec, radius) = (&other.sec, self.job.radius);
        let prof = profile(sec, self.job.blend, other.edge)?;
        let (T2::L(..), T2::L(..), Curve::Line { d, .. }) = (sec.tr[0], sec.tr[1], st.g.curves[st.e[other.edge.i()].c as usize]) else { return fail(Code::Unsupported, v, 5.0) };
        let (corner, q1, q2) = (sec.e, prof[1].0, prof[2].0);
        let span = |p: V2| n2(d2v(p, corner));
        let reach = reach_all(&prof, sec);
        // the frame along the two faces, from the edge
        let along = |q: V2| [(q[0] - corner[0]) / span(q), (q[1] - corner[1]) / span(q)];
        let (a1, a2) = (along(q1), along(q2));
        let far = 2.0 * overlap + reach + radius;
        let at = |u: f64, w: f64| [corner[0] + u * a1[0] + w * a2[0], corner[1] + u * a1[1] + w * a2[1]];
        let outline = [(q1, prof[1].1), (q2, None), (at(0.0, far), None), (at(far, far), None), (at(far, 0.0), None)];
        let half = overlap + reach + radius;
        let from = madd(sec.origin, d, dot(sub(st.v[v as usize].p, sec.origin), d) - half);
        let face = profile_face(st, &outline, &[!matches!(self.job.blend, Blend::Fillet(_))], &|p| sec.place_from(from, p))?;
        build::extrude(st, face, scale(d, 2.0 * half))
    }

    // ------------------------------------------------------------------------- arcs

    fn revolved(&self, st: &mut Store, plan: Plan, at_wall: &mut bool) -> R<S> {
        let (ed, sec, radius) = (self.ed, self.sec, self.job.radius);
        let Curve::Conic { f, .. } = st.g.curves[ed.c as usize] else { unreachable!() };
        let span = ed.t[1] - ed.t[0];
        let closed = ed.v[0] == ed.v[1] && span >= TAU - 1e-9;
        let rho = sec.e[0].max(1e-9);
        // walls that trim an end; how far (in angle) the tool goes on past each
        let mut trims: Vec<(S, usize)> = Vec::new();
        let mut beyond = [0.0; 2];
        for end in 0..2 {
            if closed || self.joined[end] {
                continue;
            }
            beyond[end] = if sec.convex { self.past_convex_arc(st, end, f, rho, plan, at_wall, &mut trims)? } else { self.past_concave_arc(st, end, f, rho, plan, at_wall, &mut trims)? };
        }
        // a corner tighter than the blend: its section ends at the axis (past it the blends of
        // the edges beside it go on, and meet)
        let (prof, lines) = if closed { (self.profile.clone(), [self.lines[0], self.lines[1], self.lines[2], true]) } else { at_axis(&self.profile, self.lines) };
        let piece = |st: &mut Store, from: f64, angle: f64| -> R<S> {
            let turn = Tr::rotate(sec.origin, f.z, from);
            let face = profile_face(st, &prof, &lines[..prof.len()], &|p| turn.pt(self.sec.place(p)))?;
            build::revolve(st, face, sec.origin, f.z, angle)
        };
        let mut tool = piece(st, -beyond[0], if closed { TAU } else { span + beyond[0] + beyond[1] })?;
        for (wall, end) in trims {
            let past = beyond[end];
            let zone = if past == 0.0 { span } else { min(0.5 * span, past + 2.0 * radius / rho) };
            let far = piece(st, if end == 0 { -past } else { span - zone }, zone + past)?;
            tool = self.trimmed(st, tool, far, wall, end, zone, 2.0 * (rho + radius) + reach_all(&self.profile, sec))?;
        }
        Ok(tool)
    }

    /// The most (in angle) an arc's tool goes on past an end: a quarter of the rest of
    /// the circle, and not quite half way to the next blended arc on it, so that the two tools
    /// that end in that gap do not overlap. (An end where the next arc starts is not asked for.)
    fn most(&self, st: &Store, end: usize) -> f64 {
        let circle = |ed: &Edge| match st.g.curves[ed.c as usize] {
            Curve::Conic { f, a, .. } => Some((f, a)),
            _ => None,
        };
        let Some((f, a)) = circle(&self.ed) else { return 0.0 };
        let mut most = 0.25 * (TAU - (self.ed.t[1] - self.ed.t[0]));
        for (i, t) in self.job.treated.iter().enumerate() {
            let ed = st.e[t.edge.i()];
            let Some((g, b)) = circle(&ed).filter(|_| i != self.index) else { continue };
            if dist(f.o, g.o) > st.tol.lin || abs(a - b) > st.tol.lin || cross_len(&f.z, &g.z) > 1e-9 {
                continue;
            }
            for v in ed.v {
                let l = f.to_local(st.v[v as usize].p);
                let past = if end == 0 { self.ed.t[0] - atan2(l[1], l[0]) } else { atan2(l[1], l[0]) - self.ed.t[1] };
                most = min(most, 0.45 * eval::rem(past, TAU));
            }
        }
        most
    }

    /// A concave arc's fill ends at the edge's end where the face there is a plane through the
    /// axis; else as a straight one.
    fn past_concave_arc(&self, st: &Store, end: usize, f: Frame, rho: f64, plan: Plan, at_wall: &mut bool, trims: &mut Vec<(S, usize)>) -> R<f64> {
        if !self.alone(end) {
            return Ok(0.0);
        }
        let walls = one_per_surface(st, &self.walls(st, end));
        let radial = |g: &S| matches!(st.g.surfs[st.f[g.i()].s as usize], Surf::Plane { f: pf } if abs(dot(pf.z, f.z)) <= 1e-9 && abs(dot(pf.z, sub(f.o, pf.o))) <= st.tol.lin);
        if walls.iter().all(radial) {
            return Ok(0.0);
        }
        let far = self.past_concave_end(st, end, &walls, self.leaving(st, end), plan, at_wall, trims)?;
        Ok(min(far / rho, self.most(st, end)))
    }

    /// A convex arc's tool goes on past the end like a straight one's.
    fn past_convex_arc(&self, st: &Store, end: usize, f: Frame, rho: f64, plan: Plan, at_wall: &mut bool, trims: &mut Vec<(S, usize)>) -> R<f64> {
        let (sec, radius, most) = (self.sec, self.job.radius, self.most(st, end));
        let stretch = if let Plan::Through(x) = plan { x } else { 1.0 };
        let far = min(2.0 * radius * stretch / rho, most);
        if !self.alone(end) {
            return Ok(far);
        }
        let along = self.leaving(st, end);
        if plan == Plan::Flush && square_end(st, self.job.solid, self.ed.v[end], along) {
            return Ok(0.0);
        }
        if plan.at_walls() {
            if let Some((walls, far)) = self.stop_at_walls(st, end, plan)? {
                trims.extend(walls.iter().map(|w| (*w, end)));
                return Ok(min(far / rho, most));
            }
        }
        let turn = if end == 0 { -0.5 * far } else { self.ed.t[1] - self.ed.t[0] + 0.5 * far };
        let probe = Tr::rotate(sec.origin, f.z, turn).pt(madd(self.sec.place(sec.e), sec.between(-1.0), 0.1 * radius));
        if classify(st, self.job.solid, probe, st.tol.lin)? != 1 {
            return Ok(far);
        }
        // the solid goes on: square to a wall there (or with none, the edge's own faces going
        // on), else by the plan
        let walls = self.walls(st, end);
        if walls.is_empty() || walls.iter().any(|g| square_to(st, *g, along)) {
            return Ok(0.0);
        }
        *at_wall = true;
        Ok(min(self.through(st, end, &walls, along, 2.0)? / rho, most))
    }
}
