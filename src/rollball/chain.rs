//! A chain of edges between the same two faces, blended in place: closed, or open with both
//! ends at pinches (vertices where the two faces are tangent: the strip narrows to the vertex
//! there, as between two equal holes crossing). The two faces are trimmed back to the contact
//! curves (their loops take the contact edges in place of the chain) and the blend's faces
//! inserted: no Boolean, so the tangential contacts never need intersecting.

use super::*;

/// The edges in order, as one parameter s: edge i covers [start[i], start[i + 1]].
struct Chain {
    /// (edge, whether the chain runs along it forward)
    edges: Vec<(S, bool)>,
    open: bool,
    start: Vec<f64>,
}

impl Chain {
    fn ordered(st: &Store, given: &[S]) -> R<Chain> {
        let n = given.len();
        let ends_of = |e: S| st.e[e.i()].v;
        // an open chain starts at one of its ends (a vertex of one chain edge), if it can
        // where its edge runs forward: the sides, and with them the blend's orientation,
        // follow the edges' own direction, as on a closed chain
        let uses = |v: u32| given.iter().flat_map(|c| ends_of(*c)).filter(|x| *x == v).count();
        let ends: Vec<(usize, bool)> = (0..n).flat_map(|k| [(k, true), (k, false)]).filter(|&(k, forward)| uses(ends_of(given[k])[!forward as usize]) == 1).collect();
        let open = !ends.is_empty();
        if open && ends.len() != 2 {
            return fail(Code::Unsupported, given[0].0, 10.0);
        }
        let (first, forward) = if open { ends.iter().copied().find(|e| e.1).unwrap_or(ends[0]) } else { (0, true) };
        let mut edges = alloc::vec![(given[first].fwd(), forward)];
        let mut left: Vec<S> = given.to_vec();
        left.remove(first);
        let mut at = ends_of(given[first])[forward as usize];
        while !left.is_empty() {
            let k = left.iter().position(|e| ends_of(*e).contains(&at)).ok_or(unsupported(at, 10.0))?;
            let e = left.remove(k).fwd();
            let forward = ends_of(e)[0] == at;
            edges.push((e, forward));
            at = ends_of(e)[forward as usize];
        }
        if !open && at != ends_of(edges[0].0)[0] {
            return fail(Code::Unsupported, given[0].0, 10.0);
        }
        let mut start = alloc::vec![0.0];
        for &(e, _) in &edges {
            let t = st.e[e.i()].t;
            start.push(start[start.len() - 1] + abs(t[1] - t[0]));
        }
        Ok(Chain { edges, open, start })
    }

    fn total(&self) -> f64 {
        self.start[self.edges.len()]
    }

    /// The number of the vertex edge i leads to.
    fn next(&self, i: usize) -> usize {
        if self.open { i + 1 } else { (i + 1) % self.edges.len() }
    }

    fn holds(&self, x: S) -> bool {
        self.edges.iter().any(|e| e.0.idx() == x.idx())
    }

    /// Vertex i: itself, and its place on an edge.
    fn vertex(&self, st: &Store, i: usize) -> (u32, S, f64) {
        let n = self.edges.len();
        let (e, start) = if i < n { self.edges[i] } else { (self.edges[n - 1].0, !self.edges[n - 1].1) };
        let ed = st.e[e.i()];
        let k = !start as usize;
        (ed.v[k], e, ed.t[k])
    }

    /// The edge and its parameter at s.
    fn at(&self, st: &Store, s: f64) -> (S, f64) {
        // a closed chain wraps into [0, total]
        let total = self.total();
        let x = if self.open { s.clamp(0.0, total) } else { s - crate::math::floor(s / total) * total };
        let i = (0..self.edges.len()).find(|&i| x <= self.start[i + 1]).unwrap_or(self.edges.len() - 1);
        let (e, forward) = self.edges[i];
        let t = st.e[e.i()].t;
        (e, if forward { t[0] + (x - self.start[i]) } else { t[1] - (x - self.start[i]) })
    }
}

/// What a vertex of the chain is like.
#[derive(Clone, Copy)]
enum Vertex {
    Plain,
    /// a seam (of the face on that side) ends there
    Seam(usize, S),
    /// the end of an open chain, the faces tangent to each other
    Pinch,
}

/// A vertex of the chain, with the section there: strips meet in it.
struct Corner {
    vertex: u32,
    kind: Vertex,
    sec: Section,
    /// where along the chain the section lies (one held on a seam is not the one in the
    /// vertex's normal plane)
    at: f64,
}

/// One chain edge's stations along the chain, with their sections.
struct Strip {
    s: Vec<f64>,
    secs: Vec<Section>,
}

struct ChainBlend {
    roll: Rolling,
    faces: [EUse; 2],
    chain: Chain,
    tol: f64,
}

/// The edges and faces of the blend.
struct Band {
    /// per vertex of the chain: the contacts there
    ends: Vec<[S; 2]>,
    /// per edge of the chain: the contact curves on the two faces, in the chain's direction
    contacts: Vec<[S; 2]>,
    patches: Vec<S>,
}

fn unsupported(entity: u32, info: f64) -> Error {
    Error::new(Code::Unsupported, entity, info)
}

/// Blends a chain of edges between two faces of `solid` (a single shell). `size`: the
/// diagonal of the solid's box before the blend (the scale of tolerances; the box of a solid
/// already carrying other chains' blend faces costs much more to find and is no better a
/// scale).
pub(crate) fn blend_chain(st: &mut Store, solid: S, edges: &[S], b: Blend, faces: [EUse; 2], size: f64) -> R<S> {
    let chain = Chain::ordered(st, edges)?;
    let first = chain.edges[0].0;
    let middle = 0.5 * (st.e[first.i()].t[0] + st.e[first.i()].t[1]);
    let (n1, _) = crate::blend::frame_at(st, &faces[0], first, middle)?;
    let (_, i2) = crate::blend::frame_at(st, &faces[1], first, middle)?;
    let roll = Rolling::new(st, &faces, b, dot(n1, i2) < 0.0, 1.0 + size);
    let on = ChainBlend { roll, faces, chain, tol: 1e-7 * roll.size };

    let corners = on.corners(st, solid)?;
    let strips = (0..edges.len()).map(|i| on.strip(st, i, &corners)).collect::<R<Vec<Strip>>>()?;
    let band = on.band(st, &corners, &strips)?;
    let trimmed = [on.trimmed(st, 0, &corners, &band)?, on.trimmed(st, 1, &corners, &band)?];

    let mut shell: Vec<S> = mass::face_uses(st, solid);
    for f in shell.iter_mut() {
        if let Some(k) = (0..2).find(|&k| faces[k].f.idx() == f.idx()) {
            *f = trimmed[k];
        }
    }
    shell.extend_from_slice(&band.patches);
    let sh = st.shell(&shell)?;
    let out = st.solid(&[sh])?;
    let report = st.check(out);
    if !report.ok() {
        return Err(report.first.unwrap_or(unsupported(out.0, 19.0)));
    }
    for k in 0..2 {
        on.right_side_kept(st, k, trimmed[k], &strips, out)?;
    }
    Ok(out)
}

impl ChainBlend {
    /// The parameters on both faces at a point of an edge.
    fn params(&self, st: &Store, (e, t): (S, f64)) -> R<Params> {
        params_on(st, &self.faces, e, t).ok_or(unsupported(e.0, 13.0))
    }

    fn spot(&self, st: &Store, (e, t): (S, f64)) -> Option<Spot> {
        let c = eval::curve(&st.g, st.e[e.i()].c, t);
        Some(Spot { x: params_on(st, &self.faces, e, t)?, p: c.p, d: unit(c.d1, 1e-300)? })
    }

    /// The plane normal to an edge.
    fn normal_plane(&self, st: &Store, (e, t): (S, f64)) -> (V3, V3) {
        let c = eval::curve(&st.g, st.e[e.i()].c, t);
        (c.p, unit(c.d1, 1e-300).unwrap_or([0.0, 0.0, 1.0]))
    }

    // ----------------------------------------------------------------------- vertices

    fn corners(&self, st: &Store, solid: S) -> R<Vec<Corner>> {
        let all = st.explore(solid, Kind::Edge);
        let mut out = Vec::new();
        for i in 0..self.chain.edges.len() + self.chain.open as usize {
            let (vertex, e, t) = self.chain.vertex(st, i);
            let kind = self.kind(st, i, &all)?;
            let x = self.params(st, (e, t))?;
            let (sec, at) = match (kind, self.roll.b) {
                (Vertex::Pinch, Blend::Fillet(r)) => {
                    // the strip's width is nil: both contacts at the vertex, the centre r inside
                    let p = st.v[vertex as usize].p;
                    let (_, n) = self.roll.sides[0].point_normal(st, x[0]).ok_or(unsupported(e.0, 13.0))?;
                    let sec = Section { x, c: madd(p, n, -self.roll.s * r), q: [p, p] };
                    (sec, self.place_of(st, &sec, i, vertex)?)
                }
                (_, Blend::Fillet(r)) => {
                    let guess = self.spot(st, (e, t)).and_then(|a| self.roll.guess(st, r, &a)).ok_or(unsupported(e.0, 14.0))?;
                    let cond = match self.seam_line(st, kind, x)? {
                        Some((k, o, m)) => Cond::Seam(k, o, m),
                        None => { let (p, d) = self.normal_plane(st, (e, t)); Cond::Plane(p, d) }
                    };
                    let sec = self.roll.ball(st, r, cond, guess).ok_or(unsupported(e.0, 15.0))?;
                    (sec, self.place_of(st, &sec, i, vertex)?)
                }
                _ => self.crossing(st, i, self.seam_line(st, kind, x)?).ok_or(unsupported(e.0, 15.0))?,
            };
            out.push(Corner { vertex, kind, sec: Section { x: self.roll.near(sec.x, x), ..sec }, at });
        }
        Ok(out)
    }

    fn kind(&self, st: &Store, i: usize, all: &[S]) -> R<Vertex> {
        let (v, e, t) = self.chain.vertex(st, i);
        if self.chain.open && (i == 0 || i == self.chain.edges.len()) {
            let (na, _) = crate::blend::frame_at(st, &self.faces[0], e, t)?;
            let (nb, _) = crate::blend::frame_at(st, &self.faces[1], e, t)?;
            return if self.roll.is_fillet() && dot(na, nb) >= 1.0 - 1e-9 { Ok(Vertex::Pinch) } else { Err(unsupported(v, 24.0)) };
        }
        // nothing else ends there but one face's seam
        let mut kind = Vertex::Plain;
        for x in all.iter().filter(|x| st.e[x.i()].v.contains(&v) && !self.chain.holds(**x)) {
            let side = (0..2).find(|&k| st.pcurve(*x, self.roll.sides[k].s).is_some_and(|p| p[1] != NONE));
            kind = match (side, kind) {
                (Some(k), Vertex::Plain) if st.e[x.i()].c != NONE => Vertex::Seam(k, *x),
                _ => return Err(unsupported(v, 11.0)),
            };
        }
        Ok(kind)
    }

    /// The line a corner's seam is in its surface's parameters, next to x: side, point,
    /// direction.
    fn seam_line(&self, st: &Store, kind: Vertex, x: Params) -> R<Option<(usize, V2, V2)>> {
        let Vertex::Seam(k, seam) = kind else { return Ok(None) };
        let pc = st.pcurve(seam, self.roll.sides[k].s).ok_or(unsupported(seam.0, 12.0))?;
        let q = eval::curve2(&st.g, pc[0], st.e[seam.i()].t[0]);
        Ok(Some((k, self.roll.sides[k].near(q[0], x[k]), q[1])))
    }

    /// Where along the chain the section of vertex i lies: its centre in the normal plane.
    fn place_of(&self, st: &Store, sec: &Section, i: usize, vertex: u32) -> R<f64> {
        let total = self.chain.total();
        let off = |s: f64| {
            let (p, d) = self.normal_plane(st, self.chain.at(st, s));
            dot(sub(sec.c, p), d)
        };
        let mut s = self.chain.start[i];
        for _ in 0..30 {
            let h = 1e-7 * total;
            let (f, slope) = (off(s), (off(s + h) - off(s - h)) / (2.0 * h));
            if abs(slope) < 1e-300 {
                break;
            }
            let step = (-f / slope).clamp(-0.25 * total, 0.25 * total);
            s += step;
            if abs(step) < 1e-13 * total {
                break;
            }
        }
        if abs(off(s)) > 1e-7 * self.roll.size { Err(unsupported(vertex, 22.0)) } else { Ok(s) }
    }

    /// A chamfer's section at vertex i, on a seam where its contact crosses that (by
    /// secants), and where along the chain it lies.
    fn crossing(&self, st: &Store, i: usize, seam: Option<(usize, V2, V2)>) -> Option<(Section, f64)> {
        let total = self.chain.total();
        let look = |s: f64| -> Option<(f64, f64, Section)> {
            let sec = self.chamfer(st, s)?;
            let off = seam.map_or(0.0, |(k, o, m)| {
                // (parameters next to the seam's, across it)
                let mut side = self.roll.sides[k];
                side.per = [0, 1].map(|j| if m[1 - j] != 0.0 { side.per[j] } else { 0.0 });
                off_line(side.near(sec.x[k], o), o, m)
            });
            Some((s, off, sec))
        };
        let start = self.chain.start[i];
        let mut best = look(start)?;
        if best.1 != 0.0 {
            let mut other = look(start + 1e-3 * total)?;
            for _ in 0..40 {
                if abs(other.1) < abs(best.1) {
                    core::mem::swap(&mut best, &mut other);
                }
                if abs(best.1) <= 1e-13 || other.1 == best.1 {
                    break;
                }
                let step = best.1 * (other.0 - best.0) / (other.1 - best.1);
                other = look(best.0 - step.clamp(-0.1 * total, 0.1 * total))?;
            }
        }
        (abs(best.1) <= 1e-9).then_some((best.2, best.0))
    }

    // ------------------------------------------------------------------------- strips

    fn chamfer(&self, st: &Store, s: f64) -> Option<Section> {
        self.roll.at(st, &self.spot(st, self.chain.at(st, s))?)
    }

    /// The section at s, found from one next to it.
    fn station(&self, st: &Store, s: f64, before: &Section) -> R<Section> {
        let place = self.chain.at(st, s);
        let x = self.params(st, place)?;
        let sec = if let Blend::Fillet(r) = self.roll.b {
            let (p, d) = self.normal_plane(st, place);
            let from = |x: Params| self.roll.ball(st, r, Cond::Plane(p, d), x);
            from(self.roll.near(before.x, x)).or_else(|| from(self.roll.guess(st, r, &self.spot(st, place)?)?))
        } else {
            self.chamfer(st, s)
        };
        sec.ok_or(unsupported(place.0 .0, 16.0))
    }

    /// The section at s half way between two others (found from between them, not from one: a
    /// pinch's nil section is a singular start).
    fn midway(&self, st: &Store, s: f64, a: &Section, b: &Section) -> Option<Section> {
        let y = self.roll.near(b.x, a.x);
        let x = [0, 1].map(|k| [0, 1].map(|j| 0.5 * (a.x[k][j] + y[k][j])));
        if let Blend::Fillet(r) = self.roll.b {
            let (p, d) = self.normal_plane(st, self.chain.at(st, s));
            return self.roll.ball(st, r, Cond::Plane(p, d), x);
        }
        self.chamfer(st, s).map(|c| Section { x: self.roll.near(c.x, x), ..c })
    }

    /// Edge i's strip: stations between its two corners' sections, doubled until the skin
    /// through them meets the sections midway.
    fn strip(&self, st: &mut Store, i: usize, corners: &[Corner]) -> R<Strip> {
        let (a, b) = (&corners[i], &corners[self.chain.next(i)]);
        let end = if i + 1 == self.chain.edges.len() && !self.chain.open { b.at + self.chain.total() } else { b.at };
        if !(end > a.at) {
            return Err(unsupported(a.vertex, 23.0));
        }
        let mut n = 16usize;
        // sections the last round found: its stations and those midway between them
        let mut known: Vec<Option<Section>> = Vec::new();
        loop {
            let s: Vec<f64> = (0..n + 1).map(|k| a.at + (end - a.at) * k as f64 / n as f64).collect();
            let mut secs = alloc::vec![a.sec];
            for k in 1..n + 1 {
                let before = secs[k - 1];
                let sec = if k == n {
                    b.sec
                } else if let Some(Some(sec)) = known.get(k) {
                    *sec
                } else {
                    self.station(st, s[k], &before)?
                };
                secs.push(Section { x: self.roll.near(sec.x, before.x), ..sec });
            }
            let mark = st.g.surfs.len();
            let skin = skin(&mut st.g, self.roll.is_fillet(), &crate::math::spread(0.0, 1.0, n), &secs)?;
            let (mut off, mut angle) = (0.0f64, 0.0f64);
            let mut mids = Vec::new();
            for k in 0..n {
                let Some(sec) = self.midway(st, 0.5 * (s[k] + s[k + 1]), &secs[k], &secs[k + 1]) else {
                    off = f64::INFINITY;
                    mids.clear();
                    break;
                };
                let u = (k as f64 + 0.5) / n as f64;
                let here = self.roll.misfit(st, skin, u, &sec);
                (off, angle) = (off.max(here.0), angle.max(here.1));
                if let Blend::Fillet(r) = self.roll.b {
                    off = off.max(abs(dist(eval::point(&st.g, skin, u, 0.5), sec.c) - r));
                }
                mids.push(sec);
            }
            st.g.surfs.truncate(mark);
            if (off <= 10.0 * self.tol && angle <= ANG) || n >= 512 {
                return if off > 1e-4 * self.roll.size { Err(unsupported(self.chain.edges[i].0 .0, 17.0)) } else { Ok(Strip { s, secs }) };
            }
            known = (0..2 * n + 1).map(|k| if k % 2 == 0 { Some(secs[k / 2]) } else { mids.get(k / 2).copied() }).collect();
            n *= 2;
        }
    }

    // --------------------------------------------------------------------- new topology

    fn band(&self, st: &mut Store, corners: &[Corner], strips: &[Strip]) -> R<Band> {
        let mut ends = Vec::new();
        for c in corners {
            ends.push(match c.kind {
                // the vertex itself, kept (the other faces meeting there still use it)
                Vertex::Pinch => [S::new(Kind::Vertex, c.vertex); 2],
                _ => [st.vertex(c.sec.q[0], self.tol)?, st.vertex(c.sec.q[1], self.tol)?],
            });
        }
        // the sections at the vertices, from side 0 to side 1; at a pinch a degenerate edge
        let mut across_ = Vec::new();
        for (c, [a, b]) in corners.iter().zip(&ends) {
            let curve = if let Vertex::Pinch = c.kind {
                // (the vertex holds its degenerate edge's tolerance)
                crate::pcurve::raise_vtol(st, *a, self.tol);
                NONE
            } else {
                across(&mut st.g, self.roll.is_fillet(), &c.sec).filter(|_| dist(c.sec.q[0], c.sec.q[1]) > self.tol).ok_or(unsupported(c.vertex, 18.0))?
            };
            across_.push(st.edge(curve, 0.0, 1.0, *a, *b, self.tol)?);
        }
        let mut band = Band { ends, contacts: Vec::new(), patches: Vec::new() };
        for (i, strip) in strips.iter().enumerate() {
            self.patch(st, strip, [i, self.chain.next(i)], &across_, &mut band)?;
        }
        Ok(band)
    }

    /// The face of a strip between two vertices of the chain, with its contact curves.
    fn patch(&self, st: &mut Store, strip: &Strip, between: [usize; 2], across: &[S], band: &mut Band) -> R<()> {
        let n = strip.secs.len() - 1;
        let tau: Vec<f64> = crate::math::spread(0.0, 1.0, n);
        let surface = skin(&mut st.g, self.roll.is_fillet(), &tau, &strip.secs)?;
        let mut contact = [S::NONE; 2];
        for k in 0..2 {
            let points: Vec<f64> = strip.secs.iter().flat_map(|x| x.q[k]).collect();
            let params: Vec<f64> = strip.secs.iter().flat_map(|x| x.x[k]).collect();
            let c3 = curve(&mut st.g, &tau, &points, 3)?;
            let c2 = curve(&mut st.g, &tau, &params, 2)?;
            // tolerance: the curve against the face's surface along its pcurve
            let mut off: f64 = 0.0;
            for j in 0..4 * n {
                let u = (j as f64 + 0.5) / (4 * n) as f64;
                let q = eval::curve2_pt(&st.g, c2, u);
                off = off.max(dist(eval::point(&st.g, self.roll.sides[k].s, q[0], q[1]), eval::curve_pt(&st.g, c3, u)));
            }
            let v = between.map(|i| band.ends[i][k]);
            contact[k] = st.edge(c3, 0.0, 1.0, v[0], v[1], (1.5 * off).max(self.tol))?;
            for v in v {
                crate::pcurve::raise_vtol(st, v, 1.5 * off);
            }
            st.add_pcurve(contact[k], self.roll.sides[k].s, [c2, NONE])?;
            let border = st.g.line2([0.0, k as f64], [1.0, 0.0])?;
            st.add_pcurve(contact[k], surface, [border, NONE])?;
        }
        // the end sections' pcurves: u = 0 at the start vertex, u = 1 at the end
        let ends = between.map(|i| across[i]);
        for (k, u) in [0.0, 1.0].into_iter().enumerate() {
            let line = st.g.line2([u, 0.0], [0.0, 1.0])?;
            match st.pcurve(ends[k], surface) {
                None => st.add_pcurve(ends[k], surface, [line, NONE])?,
                // a single closed edge: the section is the patch's seam (u = 1 first)
                Some([first, _]) => st.set_pcurve(ends[k], surface, [line, first]),
            }
        }
        let wire = st.wire(&[contact[0], ends[1], contact[1].flip(), ends[0].flip()])?;
        let face = st.face(surface, &[wire], self.tol)?;
        // outward: away from the ball's centre for a convex edge, toward it for a concave
        let e = eval::surf(&st.g, surface, tau[n / 2], 0.5);
        let out = scale(sub(e.p, strip.secs[n / 2].c), self.roll.s);
        band.patches.push(if dot(eval::normal(&e), out) < 0.0 { face.flip() } else { face });
        band.contacts.push(contact);
        Ok(())
    }

    /// The face on side k trimmed back: chain edges replaced by the contact edges, seams
    /// ending at a chain vertex cut back to the contact there.
    fn trimmed(&self, st: &mut Store, k: usize, corners: &[Corner], band: &Band) -> R<S> {
        let side = self.roll.sides[k];
        let mut seams: Vec<(u32, S)> = Vec::new();
        for (i, c) in corners.iter().enumerate() {
            let Vertex::Seam(of, seam) = c.kind else { continue };
            if of != k {
                continue;
            }
            let ed = st.e[seam.i()];
            let (t, _) = eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], c.sec.q[k]);
            let (mut range, mut v) = (ed.t, ed.v.map(|v| S::new(Kind::Vertex, v)));
            let end = (ed.v[0] != c.vertex) as usize;
            (range[end], v[end]) = (t, band.ends[i][k]);
            let shorter = st.edge(ed.c, range[0], range[1], v[0], v[1], ed.tol)?;
            let pc = st.pcurve(seam, side.s).ok_or(unsupported(seam.0, 12.0))?;
            st.add_pcurve(shorter, side.s, pc)?;
            seams.push((seam.idx(), shorter));
        }
        let mut wires: Vec<S> = Vec::new();
        for w in st.kids(side.f.fwd()).to_vec() {
            let replaced = |x: &S| {
                if let Some(i) = self.chain.edges.iter().position(|e| e.0.idx() == x.idx()) {
                    band.contacts[i][k].xor(x.rev() ^ !self.chain.edges[i].1)
                } else {
                    seams.iter().find(|s| s.0 == x.idx()).map_or(*x, |s| s.1.xor(x.rev()))
                }
            };
            let edges: Vec<S> = st.kids(w).iter().map(replaced).collect();
            wires.push(st.wire(&edges)?.xor(w.rev()));
        }
        Ok(st.face(side.s, &wires, st.f[side.f.i()].tol)?.xor(side.f.rev()))
    }

    /// The face trimmed back keeps the far side of its contact curve, not the strip: in
    /// (u, v), at the middle of each strip, the point half way from the edge to the contact is
    /// out of it and the point a tenth of that past the contact is in (a strip trimmed to the
    /// wrong side would not; one crossing other edges fails the solid's check).
    fn right_side_kept(&self, st: &Store, k: usize, face: S, strips: &[Strip], out: S) -> R<()> {
        // (one point a span: the probes lie a tenth of the strip's width or more from the
        // boundary, far beyond a span's chord error)
        let loops = mass::uv_loops(st, face, 1)?;
        for strip in strips {
            let j = strip.s.len() / 2;
            let x = self.params(st, self.chain.at(st, strip.s[j]))?;
            let (edge, contact) = (x[k], self.roll.near(strip.secs[j].x, x)[k]);
            let half = [0.5 * (edge[0] + contact[0]), 0.5 * (edge[1] + contact[1])];
            let past = [contact[0] + 0.1 * (contact[0] - edge[0]), contact[1] + 0.1 * (contact[1] - edge[1])];
            if mass::winding_uv(&loops, half) != 0 || mass::winding_uv(&loops, past) == 0 {
                return Err(unsupported(out.0, 20.0));
            }
        }
        Ok(())
    }
}
