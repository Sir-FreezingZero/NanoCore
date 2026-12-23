//! Blends made by Booleans: a tool solid per edge (`edge_tool`), one cut with all the convex
//! ones and one fuse with all the concave ones, and the history of the whole.

use super::*;

/// An edge to blend: its faces (the one the first distance is measured on first) and the
/// section across it.
pub(super) struct Treated {
    pub(super) edge: S,
    pub(super) faces: [EUse; 2],
    pub(super) sec: Sec,
}

/// What every step of one blend needs to know.
pub(super) struct Job<'a> {
    pub(super) solid: S,
    pub(super) blend: Blend,
    /// how far the blend reaches from its edge (a fillet's radius, the longer distance)
    pub(super) radius: f64,
    /// diagonal of the solid's box
    pub(super) size: f64,
    pub(super) treated: &'a [Treated],
    /// (vertex, number of treated edges there)
    meeting: Vec<(u32, u32)>,
    /// the solid's edges between faces that meet at an angle
    real_edges: Vec<S>,
}

impl Job<'_> {
    /// How many treated edges end at vertex v.
    pub(super) fn meeting_at(&self, v: u32) -> u32 {
        self.meeting.iter().find(|x| x.0 == v).map_or(0, |x| x.1)
    }

    /// How many edges of the solid end at vertex v, without seams and edges between coplanar
    /// faces a Boolean left apart.
    pub(super) fn degree(&self, st: &Store, v: u32) -> u32 {
        self.real_edges.iter().filter(|e| st.e[e.i()].v.contains(&v)).count() as u32
    }

    /// The treated edges that end at vertex v.
    pub(super) fn treated_at(&self, st: &Store, v: u32) -> Vec<usize> {
        (0..self.treated.len()).filter(|&i| st.e[self.treated[i].edge.i()].v.contains(&v)).collect()
    }
}

/// The tools of a blend so far.
#[derive(Default)]
pub(super) struct Tools {
    pub(super) cut: Vec<S>,
    pub(super) fuse: Vec<S>,
    /// the tool of each treated edge, in their order
    of_edge: Vec<OfEdge>,
    /// vertices that have their corner tool
    pub(super) corners_done: Vec<u32>,
}

/// Where the tool of an edge is: number `at` of the cutting or the fusing ones.
struct OfEdge {
    tag: u32,
    concave: bool,
    at: usize,
}

impl Tools {
    fn add(&mut self, tag: u32, concave: bool, tool: S) {
        let list = if concave { &mut self.fuse } else { &mut self.cut };
        list.push(tool);
        self.of_edge.push(OfEdge { tag, concave, at: list.len() - 1 });
    }

    fn of(&self, x: &OfEdge) -> S {
        if x.concave { self.fuse[x.at] } else { self.cut[x.at] }
    }
}

/// Blend `edges` of `solid` (and what continues them tangentially) with tools and Booleans.
/// `from`: see `tangent_chains_from`.
pub(super) fn run(st: &mut Store, solid: S, edges: &[S], b: Blend, refs: &[S], radius: f64, from: u32) -> R<S> {
    let bb = mass::bbox(st, solid)?;
    let size = dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]);
    let edges = in_walk_order(st, tangent_chains_from(st, solid, edges, from)?);
    let treated = sections(st, solid, &edges, refs)?;
    let job = Job {
        solid,
        blend: b,
        radius,
        size,
        treated: &treated,
        meeting: count_ends(st, &edges),
        real_edges: st.explore(solid, Kind::Edge).into_iter().filter(|e| !not_an_edge(st, solid, *e)).collect(),
    };
    let mut tools = Tools::default();
    for i in 0..treated.len() {
        let tool = edge_tool(st, &job, i, &mut tools)?;
        let ed = st.e[treated[i].edge.i()];
        tools.add(ed.tag, !treated[i].sec.convex, tool);
        for v in ed.v {
            convex_corner(st, &job, v, &mut tools)?;
        }
    }
    mitre_tight_corners(st, &job, &mut tools)?;
    // History per edge goes by the surfaces of its own tool's faces.
    let surfaces: Vec<(&OfEdge, Vec<u32>)> = tools.of_edge.iter().map(|x| (x, mass::face_uses(st, tools.of(x)).iter().map(|f| st.f[f.i()].s).collect())).collect();
    // The tools of a tangent chain as one solid each: consecutive tools meet on a shared
    // end cap and their curved faces are tangent along its edge; as separate Boolean
    // arguments they would be intersected there, a singular (tangential) problem.
    let cut = merge_chains(st, tools.cut.clone())?;
    let fuse = merge_chains(st, tools.fuse.clone())?;
    let made = apply(st, solid, &cut, &fuse)?;
    record(st, &job, &edges, &made, &surfaces, &cut, &fuse)?;
    Ok(made.solid)
}

/// The edges in walk order along their chains (each next edge sharing a vertex with the last
/// when one does): the tools' Boolean is then built up along the outline.
fn in_walk_order(st: &Store, mut left: Vec<S>) -> Vec<S> {
    let mut walk: Vec<S> = Vec::new();
    while !left.is_empty() {
        let next = walk.last().and_then(|last| {
            let ends = st.e[last.i()].v;
            left.iter().position(|e| st.e[e.i()].v.iter().any(|v| ends.contains(v)))
        });
        walk.push(left.remove(next.unwrap_or(0)));
    }
    walk
}

fn sections(st: &Store, solid: S, edges: &[S], refs: &[S]) -> R<Vec<Treated>> {
    let mut out = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        st.chk(e, Some(Kind::Edge))?;
        if st.e[e.i()].c == NONE {
            return fail(Code::Degenerate, e.0, 0.0);
        }
        let mut faces = edge_faces(st, solid, e)?;
        if let Some(first) = refs.get(i) {
            if faces[1].f.idx() == first.idx() {
                faces.swap(0, 1);
            } else if faces[0].f.idx() != first.idx() && *first != S::NONE {
                return fail(Code::InvalidArg, first.0, i as f64);
            }
        }
        let sec = section(st, e.fwd(), &faces).or_else(|_| free_section(st, e.fwd(), &faces))?;
        out.push(Treated { edge: e.fwd(), faces, sec });
    }
    Ok(out)
}

/// (vertex, number of the edges' ends there)
fn count_ends(st: &Store, edges: &[S]) -> Vec<(u32, u32)> {
    let mut out: Vec<(u32, u32)> = Vec::new();
    for v in edges.iter().flat_map(|e| st.e[e.i()].v) {
        match out.iter_mut().find(|x| x.0 == v) {
            Some(x) => x.1 += 1,
            None => out.push((v, 1)),
        }
    }
    out
}

/// The corner tool at v, if it has none yet and three convex edges between planes, all
/// treated, meet there.
fn convex_corner(st: &mut Store, job: &Job, v: u32, tools: &mut Tools) -> R<()> {
    if tools.corners_done.contains(&v) || job.meeting_at(v) != 3 || job.degree(st, v) != 3 {
        return Ok(());
    }
    tools.corners_done.push(v);
    let at: Vec<&Treated> = job.treated_at(st, v).into_iter().map(|i| &job.treated[i]).collect();
    if at.iter().any(|t| !t.sec.convex || t.sec.revolved) {
        return fail(Code::Unsupported, v, 2.0);
    }
    let tool = corner(st, v, &at, job.blend)?;
    tools.cut.push(tool);
    Ok(())
}

/// Beside a corner tighter than the blend the two neighbours' tools overlap past the
/// corner's axis: each ends at the plane half way round, where the other begins.
fn mitre_tight_corners(st: &mut Store, job: &Job, tools: &mut Tools) -> R<()> {
    for t in job.treated {
        let (ed, sec) = (st.e[t.edge.i()], &t.sec);
        let prof = profile(sec, job.blend, t.edge)?;
        let Curve::Conic { f, .. } = st.g.curves[ed.c as usize] else { continue };
        if sec.free || !sec.revolved || ed.v[0] == ed.v[1] || at_axis(&prof, sec.lines(job.blend)).0.len() == prof.len() {
            continue;
        }
        let half_way = unit(eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).d1, 1e-300).unwrap_or(f.x);
        for o in job.treated.iter().filter(|o| o.edge.idx() != t.edge.idx()) {
            let od = st.e[o.edge.i()];
            let Some(end) = (0..2).find(|&k| od.v.contains(&ed.v[k])) else { continue };
            let Some(x) = tools.of_edge.iter().find(|x| x.tag == od.tag) else { continue };
            let (concave, at) = (x.concave, x.at);
            let side = if end == 0 { scale(half_way, -1.0) } else { half_way };
            let Some(half) = half_space(st, sec.origin, side, 4.0 * job.size)? else { continue };
            let list = if concave { &mut tools.fuse } else { &mut tools.cut };
            list[at] = boolean(st, Op::Common, &[list[at], half], 0.0)?;
        }
    }
    Ok(())
}

/// A blended solid and how its faces came about.
struct Made {
    solid: S,
    /// the Booleans' numbers in the store's history
    ops: Vec<u32>,
    /// faces merged after the last Boolean: (tag before, tag of the merged face)
    merged: Vec<(u32, u32)>,
}

/// One cut with every convex tool, one fuse with every concave one. A cutting tool that ends
/// flush on a face the edge stands out of leaves its end cap in that face's plane, a fill's
/// end faces lie in the solid's own: each is made one face, as the solid had (after the
/// last Boolean only, as history starts from the faces before a merge).
fn apply(st: &mut Store, solid: S, cut: &[S], fuse: &[S]) -> R<Made> {
    let mut made = Made { solid, ops: Vec::new(), merged: Vec::new() };
    let mut last: &[S] = &[];
    for (op, tools) in [(Op::Cut, cut), (Op::Fuse, fuse)] {
        if tools.is_empty() {
            continue;
        }
        let mut args = alloc::vec![made.solid];
        args.extend_from_slice(tools);
        made.solid = boolean(st, op, &args, 0.0)?;
        made.ops.push(st.ops.len() as u32 - 1);
        last = tools;
    }
    let on: Vec<u32> = last.iter().flat_map(|t| mass::face_uses(st, *t)).map(|f| st.f[f.i()].s).collect();
    let (one, merged) = crate::heal::unify_sel(st, made.solid, Some(&on))?;
    made.merged = merged.iter().map(|(old, new)| (st.f[*old as usize].tag, st.f[new.i()].tag)).collect();
    made.solid = one;
    if !st.check(one).ok() || st.counts(one)[Kind::Solid as usize] == 0 {
        #[cfg(feature = "debug")]
        unsafe {
            LAST = one.0;
        }
        return fail(Code::Topology, one.0, 0.0);
    }
    Ok(made)
}

/// The history of the whole blend as one operation: faces trimmed or gone, the blend faces
/// from their edges, the edges gone.
fn record(st: &mut Store, job: &Job, edges: &[S], made: &Made, surfaces: &[(&OfEdge, Vec<u32>)], cut: &[S], fuse: &[S]) -> R<()> {
    let there: Vec<u32> = st.explore(made.solid, Kind::Face).iter().map(|f| st.f[f.i()].tag).collect();
    // what became of a face through the Booleans (Modified records, or unchanged)
    let images = |st: &Store, tag: u32| -> Vec<u32> {
        let mut now = alloc::vec![tag];
        for op in &made.ops {
            let mut next = Vec::new();
            for t in &now {
                let m = st.modified(*op, *t);
                if m.is_empty() {
                    if !st.deleted(*op, *t) {
                        next.push(*t);
                    }
                } else {
                    next.extend(m);
                }
            }
            now = next;
        }
        let mut out: Vec<u32> = Vec::new();
        for t in now {
            let t = made.merged.iter().find(|m| m.0 == t).map_or(t, |m| m.1);
            if there.contains(&t) && !out.contains(&t) {
                out.push(t);
            }
        }
        out
    };
    let mut records: Vec<(H, u32, u32)> = Vec::new();
    for f in mass::face_uses(st, job.solid) {
        let t = st.f[f.i()].tag;
        let im = images(st, t);
        if im.is_empty() {
            records.push((H::Deleted, t, 0));
        } else if im != [t] {
            records.extend(im.into_iter().map(|x| (H::Modified, t, x)));
        }
    }
    for (of, on) in surfaces {
        // the faces (of the tool, merged or not) on this edge's own tool's surfaces
        for &tool in if of.concave { fuse } else { cut } {
            for f in mass::face_uses(st, tool) {
                if on.contains(&st.f[f.i()].s) {
                    records.extend(images(st, st.f[f.i()].tag).into_iter().map(|x| (H::Generated, of.tag, x)));
                }
            }
        }
    }
    let present: Vec<u32> = st.explore(made.solid, Kind::Edge).iter().map(|e| st.e[e.i()].tag).collect();
    records.extend(edges.iter().map(|e| st.e[e.i()].tag).filter(|t| !present.contains(t)).map(|t| (H::Deleted, t, 0)));
    record_blend(st, job.solid, edges, job.blend, &records, made.solid)
}

/// One blend's operation in the history: (what happened, tag before, tag after).
pub(super) fn record_blend(st: &mut Store, solid: S, edges: &[S], b: Blend, records: &[(H, u32, u32)], out: S) -> R<()> {
    let (kind, x, y) = match b {
        Blend::Fillet(r) => (30, r, 0.0),
        Blend::Chamfer(a, c) | Blend::ChamferAngle(a, c) => (31, a, c),
    };
    let inputs = [&[solid], edges].concat();
    let op = st.op_begin(kind, &[x.to_le_bytes(), y.to_le_bytes()].concat(), &inputs);
    for &(how, from, to) in records {
        st.op_rec(op, how, from, to)?;
    }
    st.op_end(op, out);
    Ok(())
}

/// Tools sharing an end cap (the same planar face, opposite sides: consecutive tools of a
/// tangent chain) joined into one solid: both caps dropped, the other faces sewn.
pub(super) fn merge_chains(st: &mut Store, mut tools: Vec<S>) -> R<Vec<S>> {
    let tol = st.tol.lin;
    // a planar face's plane (outward), centroid and area
    let key = |st: &Store, f: S| -> Option<(V3, V3, f64)> {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[f.i()].s as usize] else { return None };
        let m = mass::props(st, f).ok()?;
        let n = if f.rev() { scale(pf.z, -1.0) } else { pf.z };
        Some((n, m.area_center, m.area))
    };
    // (each face's key worked out once: the search starts over after every merge)
    let mut keys: Vec<(u32, Option<(V3, V3, f64)>)> = Vec::new();
    let mut key_of = |st: &Store, f: S| -> Option<(V3, V3, f64)> {
        if let Some(k) = keys.iter().find(|k| k.0 == f.0) {
            return k.1;
        }
        let k = key(st, f);
        keys.push((f.0, k));
        k
    };
    'outer: loop {
        for i in 0..tools.len() {
            for j in i + 1..tools.len() {
                let (fi, fj) = (mass::face_uses(st, tools[i]), mass::face_uses(st, tools[j]));
                // every cap the two share (a chain closing into a ring shares two)
                let mut caps: Vec<u32> = Vec::new();
                for &a in &fi {
                    let Some((na, ca, aa)) = key_of(st, a) else { continue };
                    for &b in &fj {
                        let Some((nb, cb, ab)) = key_of(st, b) else { continue };
                        if dot(na, nb) < -1.0 + 1e-10 && dist(ca, cb) <= 10.0 * tol && abs(aa - ab) <= 1e-6 * aa.max(1.0) {
                            caps.push(a.idx());
                            caps.push(b.idx());
                        }
                    }
                }
                if caps.is_empty() {
                    continue;
                }
                let rest: Vec<S> = fi.iter().chain(fj.iter()).copied().filter(|f| !caps.contains(&f.idx())).collect();
                let m = crate::heal::sew(st, &rest, 10.0 * tol)?;
                if m.kind() != Kind::Solid || !st.check(m).ok() {
                    return fail(Code::Topology, m.0, 30.0);
                }
                tools[i] = m;
                tools.remove(j);
                continue 'outer;
            }
        }
        break;
    }
    Ok(tools)
}
