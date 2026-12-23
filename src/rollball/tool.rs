//! The tool of one edge whose section changes along it (two surfaces crossing in a free
//! curve): the solid between the two faces and the blend, going on past the edge's ends.

use super::*;

struct Marching {
    roll: Rolling,
    edge: S,
    /// the edge's curve and range; its pcurves as the faces use it
    curve: u32,
    range: [f64; 2],
    pcurves: [u32; 2],
    /// the edge's two ends, and how far the tool goes on past each
    ends: [Spot; 2],
    beyond: [f64; 2],
    tol: f64,
}

/// Sections along the edge, and the skin through them.
struct Skin {
    spots: Vec<Spot>,
    secs: Vec<Section>,
    surface: u32,
}

/// One end of the tool, in the plane of its last section.
struct End {
    plane: Frame,
    /// the point of the edge's line in that plane
    tip: S,
    /// from the edge's end to the tip (none if that is the end)
    line: Vec<Spot>,
    /// the parameter where the tool ends on the edge itself, if it does
    t: f64,
    /// from the tip across each face to the contact
    cuts: [S; 2],
    /// the section itself
    arc: S,
}

/// The tool of the part `range` of edge e between `faces`, going on past its ends by `beyond`.
pub(crate) fn tool(st: &mut Store, e: S, range: [f64; 2], faces: &[EUse; 2], b: Blend, convex: bool, beyond: [f64; 2], size: f64) -> R<S> {
    let m = Marching::new(st, e, range, faces, b, convex, beyond, size)?;
    let skin = m.skin(st)?;
    let last = skin.secs.len() - 1;
    let sides = m.roll.sides.map(|s| s.s);

    let mut contacts = [S::NONE; 2];
    let mut corners = [[S::NONE; 2]; 2];
    for k in 0..2 {
        corners[k] = [st.vertex(skin.secs[0].q[k], m.tol)?, st.vertex(skin.secs[last].q[k], m.tol)?];
        let along: Vec<(Params, V3)> = skin.secs.iter().map(|x| (x.x, x.q[k])).collect();
        contacts[k] = m.edge_through(st, &along, &[k], corners[k])?;
        let border = st.g.line2([0.0, k as f64], [1.0, 0.0])?;
        st.add_pcurve(contacts[k], skin.surface, [border, NONE])?;
    }
    let ends = [m.end(st, 0, &skin, corners.map(|c| c[0]))?, m.end(st, 1, &skin, corners.map(|c| c[1]))?];
    let edge = m.edge_line(st, &ends)?;

    let mut faces = Vec::new();
    for k in 0..2 {
        let around = [&edge[..], &[ends[1].cuts[k], contacts[k].flip(), ends[0].cuts[k].flip()]].concat();
        faces.push(patch(st, sides[k], &around, m.tol)?);
    }
    faces.push(patch(st, skin.surface, &[contacts[0], ends[1].arc, contacts[1].flip(), ends[0].arc.flip()], m.tol)?);
    for end in &ends {
        let around = [end.cuts[0], end.arc, end.cuts[1].flip()];
        let plane = st.g.plane(end.plane)?;
        for x in around {
            let pc = crate::pcurve::compute(st, x.fwd(), plane)?;
            st.add_pcurve(x.fwd(), plane, [pc, NONE])?;
        }
        faces.push(patch(st, plane, &around, m.tol)?);
    }
    crate::build::orient_faces(st, &mut faces);
    let mut shell = st.shell(&faces)?;
    if mass::volume(st, shell)? < 0.0 {
        let turned: Vec<S> = faces.iter().map(|f| f.flip()).collect();
        shell = st.shell(&turned)?;
    }
    let out = st.solid(&[shell])?;
    let report = st.check(out);
    if report.ok() { Ok(out) } else { Err(report.first.unwrap_or(m.no(19.0))) }
}

impl Marching {
    fn new(st: &Store, edge: S, range: [f64; 2], faces: &[EUse; 2], b: Blend, convex: bool, beyond: [f64; 2], size: f64) -> R<Marching> {
        let no = |i: f64| Error::new(Code::Unsupported, edge.0, i);
        let mut roll = Rolling::new(st, faces, b, convex, 1.0 + size);
        let curve = st.e[edge.i()].c;
        let mut pcurves = [NONE; 2];
        for k in 0..2 {
            pcurves[k] = used_pcurve(&faces[k], st.pcurve(edge, roll.sides[k].s).ok_or(no(13.0))?);
        }
        let mut ends = [Spot { x: [[0.0; 2]; 2], p: [0.0; 3], d: [0.0; 3] }; 2];
        for k in 0..2 {
            let c = eval::curve(&st.g, curve, range[k]);
            let d = unit(c.d1, 1e-300).ok_or(no(13.0))?;
            let x = pcurves.map(|pc| eval::curve2_pt(&st.g, pc, range[k]));
            let spot = roll.spot(st, c.p, d, x).ok_or(no(24.0))?;
            if k == 0 && dot(spot.d, d) < 0.0 {
                roll.dir = -1.0;
            }
            ends[k] = Spot { d, ..spot };
        }
        Ok(Marching { roll, edge, curve, range, pcurves, ends, beyond, tol: st.tol.lin })
    }

    fn no(&self, info: f64) -> Error {
        Error::new(Code::Unsupported, self.edge.0, info)
    }

    /// The edge's length.
    fn length(&self, st: &Store) -> f64 {
        let span = self.range[1] - self.range[0];
        (0..256).map(|k| len(eval::curve(&st.g, self.curve, self.range[0] + span * (k as f64 + 0.5) / 256.0).d1) * span / 256.0).sum()
    }

    /// Sections at n + 1 stations h apart, and those midway between them.
    fn sections(&self, st: &Store, n: usize, h: f64) -> Option<(Vec<Spot>, Vec<Section>, Vec<Section>)> {
        let mut a = self.roll.walk(st, self.ends[0], -self.beyond[0], if self.beyond[0] > 0.0 { 8 } else { 0 })?;
        let mut spots = alloc::vec![a];
        let mut mids = Vec::new();
        for _ in 0..n {
            mids.push(self.roll.at(st, &self.roll.on(st, a, 0.5 * h)?)?);
            a = self.roll.on(st, a, h)?;
            spots.push(a);
        }
        if self.beyond[1] == 0.0 {
            // (exactly the end: the next tool of a chain starts there)
            spots[n] = Spot { x: self.roll.near(self.ends[1].x, spots[n].x), ..self.ends[1] };
        }
        let secs = spots.iter().map(|a| self.roll.at(st, a)).collect::<Option<Vec<Section>>>()?;
        Some((spots, secs, mids))
    }

    /// The skin, its stations doubled until the sections midway are met.
    fn skin(&self, st: &mut Store) -> R<Skin> {
        let total = self.length(st) + self.beyond[0] + self.beyond[1];
        let mut n = 8usize;
        loop {
            let (spots, secs, mids) = self.sections(st, n, total / n as f64).ok_or(self.no(16.0))?;
            let mark = st.g.surfs.len();
            let surface = skin(&mut st.g, self.roll.is_fillet(), &crate::math::spread(0.0, 1.0, n), &secs)?;
            let (mut off, mut angle) = (0.0f64, 0.0f64);
            for (k, sec) in mids.iter().enumerate() {
                let here = self.roll.misfit(st, surface, (k as f64 + 0.5) / n as f64, sec);
                (off, angle) = (off.max(here.0), angle.max(here.1));
            }
            if off <= self.tol && angle <= ANG || n >= 256 {
                return if off > 1e-5 * self.roll.size { Err(self.no(17.0)) } else { Ok(Skin { spots, secs, surface }) };
            }
            st.g.surfs.truncate(mark);
            n *= 2;
        }
    }

    /// An edge through points, with pcurves on the given sides.
    fn edge_through(&self, st: &mut Store, along: &[(Params, V3)], sides: &[usize], v: [S; 2]) -> R<S> {
        let n = along.len() - 1;
        let tau: Vec<f64> = crate::math::spread(0.0, 1.0, n);
        let points: Vec<f64> = along.iter().flat_map(|a| a.1).collect();
        let c3 = curve(&mut st.g, &tau, &points, 3)?;
        let mut tol = self.tol;
        let mut pcurves = [NONE; 2];
        for &k in sides {
            let params: Vec<f64> = along.iter().flat_map(|a| a.0[k]).collect();
            pcurves[k] = curve(&mut st.g, &tau, &params, 2)?;
            for j in 0..4 * n {
                let u = (j as f64 + 0.5) / (4 * n) as f64;
                let q = eval::curve2_pt(&st.g, pcurves[k], u);
                tol = tol.max(1.5 * dist(eval::point(&st.g, self.roll.sides[k].s, q[0], q[1]), eval::curve_pt(&st.g, c3, u)));
            }
        }
        let e = held(st, c3, [0.0, 1.0], v, tol)?;
        for v in v {
            crate::pcurve::raise_vtol(st, v, tol);
        }
        for &k in sides {
            st.add_pcurve(e, self.roll.sides[k].s, [pcurves[k], NONE])?;
        }
        Ok(e)
    }

    /// End i of the tool, in the plane of its last section: `contacts` are its corners there.
    fn end(&self, st: &mut Store, i: usize, skin: &Skin, contacts: [S; 2]) -> R<End> {
        let no = self.no(18.0);
        let at = if i == 0 { 0 } else { skin.secs.len() - 1 };
        let (spot, sec) = (skin.spots[at], skin.secs[at]);
        let n = unit(cross(sub(sec.q[0], sec.c), sub(sec.q[1], sec.c)), 1e-300).ok_or(no)?;
        let n = if dot(n, spot.d) < 0.0 { scale(n, -1.0) } else { n };
        let end = self.roll.spot(st, sec.q[0], n, spot.x).ok_or(no)?;
        let tip = st.vertex(end.p, self.tol)?;
        // how far past the edge's end (along it)
        let out = if i == 0 { -1.0 } else { 1.0 };
        let mut far = self.beyond[i];
        for _ in 0..8 {
            let w = self.roll.walk(st, self.ends[i], out * far, 8).ok_or(no)?;
            let c = dot(w.d, n);
            if abs(c) < 0.05 {
                return Err(no);
            }
            far += out * dot(sub(end.p, w.p), n) / c;
        }
        let mut line = Vec::new();
        let mut t = self.range[i];
        if far > 10.0 * self.tol {
            line.push(self.ends[i]);
            for k in 0..16 {
                line.push(self.roll.on(st, line[k], out * far / 16.0).ok_or(no)?);
            }
            line[16] = Spot { x: self.roll.near(end.x, line[16].x), ..end };
        } else {
            t = eval::project_curve(&st.g, self.curve, self.range[0], self.range[1], end.p).0;
        }
        let mut cuts = [S::NONE; 2];
        for k in 0..2 {
            let points = self.cut(st, k, end.x[k], sec.x[k], sec.q[0], n).ok_or(no)?;
            cuts[k] = self.edge_through(st, &points, &[k], [tip, contacts[k]])?;
        }
        let c = across(&mut st.g, self.roll.is_fillet(), &sec).ok_or(no)?;
        let arc = held(st, c, [0.0, 1.0], contacts, self.tol)?;
        let border = st.g.line2([i as f64, 0.0], [0.0, 1.0])?;
        st.add_pcurve(arc, skin.surface, [border, NONE])?;
        let plane = Frame::new(sec.q[0], n, Some(sub(sec.q[1], sec.q[0]))).ok_or(no)?;
        Ok(End { plane, tip, line, t, cuts, arc })
    }

    /// Points of side k's surface in the plane through o normal to n, between two of them
    /// given by their parameters.
    fn cut(&self, st: &Store, k: usize, from: V2, to: V2, o: V3, n: V3) -> Option<Vec<(Params, V3)>> {
        let s = self.roll.sides[k].s;
        let mut out = Vec::new();
        for j in 0..13 {
            let f = j as f64 / 12.0;
            let mut u = [from[0] + (to[0] - from[0]) * f, from[1] + (to[1] - from[1]) * f];
            for _ in 0..if j % 12 == 0 { 0 } else { 20 } {
                let q = eval::surf(&st.g, s, u[0], u[1]);
                // the shortest way back into the plane along the surface
                let m = unit(cross(q.su, q.sv), 1e-300).unwrap_or(n);
                let w = unit(sub(n, scale(m, dot(n, m))), 1e-12)?;
                let (e, f, g) = (dot(q.su, q.su), dot(q.su, q.sv), dot(q.sv, q.sv));
                let (c, d) = (dot(q.su, w), dot(q.sv, w));
                let det = e * g - f * f;
                let du = [(g * c - f * d) / det, (e * d - f * c) / det];
                let l = -dot(sub(q.p, o), n) / (dot(q.su, n) * du[0] + dot(q.sv, n) * du[1]);
                u = [u[0] + l * du[0], u[1] + l * du[1]];
            }
            let mut x = [[0.0; 2]; 2];
            x[k] = u;
            out.push((x, eval::point(&st.g, s, u[0], u[1])));
        }
        Some(out)
    }

    /// The edge itself between its ends' continuations, from tip to tip.
    fn edge_line(&self, st: &mut Store, ends: &[End; 2]) -> R<Vec<S>> {
        if !(ends[1].t > ends[0].t) {
            return Err(self.no(18.0));
        }
        let mut v = [S::NONE; 2];
        for i in 0..2 {
            v[i] = if ends[i].line.is_empty() { ends[i].tip } else { st.vertex(self.ends[i].p, self.tol)? };
        }
        let past = |st: &mut Store, i: usize| -> R<Option<S>> {
            let line: Vec<(Params, V3)> = ends[i].line.iter().map(|x| (x.x, x.p)).collect();
            if line.is_empty() { Ok(None) } else { self.edge_through(st, &line, &[0, 1], [v[i], ends[i].tip]).map(Some) }
        };
        let before = past(st, 0)?;
        let own = held(st, self.curve, [ends[0].t, ends[1].t], v, st.e[self.edge.i()].tol.max(self.tol))?;
        for k in 0..2 {
            st.add_pcurve(own, self.roll.sides[k].s, [self.pcurves[k], NONE])?;
        }
        let after = past(st, 1)?;
        Ok(before.map(|x| x.flip()).into_iter().chain([own]).chain(after).collect())
    }
}

/// An edge whose vertices' tolerances take in how far its curve ends from them.
fn held(st: &mut Store, c: u32, t: [f64; 2], v: [S; 2], tol: f64) -> R<S> {
    for k in 0..2 {
        let d = dist(eval::curve_pt(&st.g, c, t[k]), st.v[v[k].i()].p);
        crate::pcurve::raise_vtol(st, v[k], tol.max(1.01 * d));
    }
    st.edge(c, t[0], t[1], v[0], v[1], tol)
}

/// A face of one loop, whichever way round it is given.
fn patch(st: &mut Store, s: u32, es: &[S], tol: f64) -> R<S> {
    let w = st.wire(es)?;
    let f = st.face(s, &[w], tol)?;
    let l = mass::uv_loops(st, f, 2)?;
    if crate::valid::area2(&l[0]) > 0.0 {
        return Ok(f);
    }
    let r: Vec<S> = es.iter().rev().map(|e| e.flip()).collect();
    let w = st.wire(&r)?;
    st.face(s, &[w], tol)
}
