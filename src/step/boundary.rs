//! A face's boundary laid out on its surface: its loops placed in (u, v), closed there, and
//! made into wires with pcurves. A file gives only edges in 3D; on a surface that is periodic
//! or collapses at a pole the rest has to be found:
//!
//!  * every edge's pcurve is moved by whole periods to follow on from the one before;
//!  * where the boundary passes a pole, a degenerate edge runs along it;
//!  * a loop that runs round the surface is closed with a seam: to a second such loop (a
//!    band), or to the pole and back, with a degenerate edge there (a cap);
//!  * loops that run the wrong way (dirty data) are turned round.

use super::read::{on_axis, surf_box, Reader};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Geo, Surf};
use crate::math::*;
use crate::topo::{IdMap, Kind, Store, S};
use crate::xform::{self, Tr};
use alloc::vec::Vec;

/// Parameters closer than this are one point.
const SAME: f64 = 1e-7;
/// Points of an edge looked at when its loop is taken as a polygon.
const FINE: usize = 64;

/// A use of an edge in a loop.
#[derive(Clone, Copy)]
struct Use {
    e: S,
    /// the edge's pcurve on this face's surface
    c2: u32,
    /// the whole periods this use is moved by
    shift: V2,
}

/// A loop that runs round the surface.
#[derive(Clone, Copy)]
struct Wrap {
    of: usize,
    /// round in u (0) or v (1), so many times (negative: against the parameter)
    dir: usize,
    turns: f64,
}

pub(super) struct Boundary<'r, 'a, 'b> {
    rd: &'r mut Reader<'a, 'b>,
    s: u32,
    period: V2,
    loops: Vec<Vec<Use>>,
    wraps: Vec<Wrap>,
    outer: Option<usize>,
    /// the vertices the file names as poles
    poles: &'r [S],
}

impl<'r, 'a, 'b> Boundary<'r, 'a, 'b> {
    fn new(rd: &'r mut Reader<'a, 'b>, s: u32, poles: &'r [S], outer: Option<usize>) -> Self {
        let period = eval::periods(&rd.st.g, s);
        Boundary { rd, s, period, loops: Vec::new(), wraps: Vec::new(), outer, poles }
    }

    /// The wires of a face on surface s with these loops of edges (`outer`: the one the file
    /// calls the outer one), the outer first.
    pub fn wires(rd: &'r mut Reader<'a, 'b>, s: u32, loops: &[Vec<S>], poles: &'r [S], outer: Option<usize>) -> R<Vec<S>> {
        let mut b = Boundary::new(rd, s, poles, outer);
        let loops = b.without_slits(loops);
        if loops.is_empty() {
            return b.whole_sphere(0.0);
        }
        b.place(loops)?;
        for i in 0..b.loops.len() {
            b.close(i)?;
        }
        b.turn_wrong_loops();
        match b.wraps[..] {
            [] => {}
            [x, y] if x.dir == y.dir => b.close_band(x, y)?,
            [x] if x.dir == 0 => b.close_cap(x)?,
            _ => return fail(Code::Unsupported, NONE, 22.0 + b.wraps.len() as f64),
        }
        let seam = b.sphere_with_holes();
        if seam.is_none() {
            b.move_holes_into_outer();
        }
        b.attach_pcurves()?;
        let mut wires = match seam {
            Some(u) => b.whole_sphere(u)?,
            None => Vec::new(),
        };
        wires.extend(b.loops_as_wires(seam.is_none())?);
        Ok(wires)
    }

    /// The loops but for slits, whose every edge they also run back along: these bound
    /// nothing, the face is the surface around them (a ball given as a sphere with two
    /// meridian slits, in the suspension's ball joints). A sphere left with no loop is the
    /// whole sphere.
    fn without_slits(&mut self, loops: &[Vec<S>]) -> Vec<Vec<S>> {
        let kept: Vec<bool> = loops.iter().map(|l| l.is_empty() || l.iter().any(|x| !l.contains(&x.flip()))).collect();
        if !kept.contains(&true) && !self.on_sphere() {
            return loops.to_vec();
        }
        self.outer = self.outer.filter(|o| kept[*o]).map(|o| kept[..o].iter().filter(|k| **k).count());
        loops.iter().zip(&kept).filter(|x| *x.1).map(|x| x.0.clone()).collect()
    }

    fn on_sphere(&self) -> bool {
        matches!(self.rd.st.g.surfs[self.s as usize], Surf::Sphere { .. })
    }

    fn point(&self, uv: V2) -> V3 {
        eval::point(&self.rd.st.g, self.s, uv[0], uv[1])
    }

    fn collapsed(&self, uv: V2) -> Option<usize> {
        collapsed(&self.rd.st.g, self.s, uv)
    }

    /// (u, v) at the start and end of a use.
    fn ends(&self, u: &Use) -> [V2; 2] {
        let t = self.rd.st.e[u.e.i()].t;
        let [a, b] = t.map(|t| self.at(u, t));
        if u.e.rev() { [b, a] } else { [a, b] }
    }

    fn at(&self, u: &Use, t: f64) -> V2 {
        let q = eval::curve2_pt(&self.rd.st.g, u.c2, t);
        [q[0] + u.shift[0], q[1] + u.shift[1]]
    }

    fn start_vertex(&self, u: &Use) -> S {
        S::new(Kind::Vertex, self.rd.st.ends(u.e)[0])
    }

    fn end_vertex(&self, u: &Use) -> S {
        S::new(Kind::Vertex, self.rd.st.ends(u.e)[1])
    }

    /// A placed loop as a polyline of n points an edge.
    fn polyline(&self, l: &[Use], n: usize) -> Vec<V2> {
        let mut out = Vec::with_capacity(l.len() * n);
        for u in l {
            let [t0, t1] = self.rd.st.e[u.e.i()].t;
            let (from, to) = if u.e.rev() { (t1, t0) } else { (t0, t1) };
            out.extend((0..n).map(|k| self.at(u, from + (to - from) * (k as f64 / n as f64))));
        }
        out
    }

    fn polylines(&self, n: usize) -> Vec<Vec<V2>> {
        self.loops.iter().map(|l| self.polyline(l, n)).collect()
    }

    // ------------------------------------------------------------------ placing and closing

    /// Places every loop's edges one after the other, the first of each loop near the first
    /// of all.
    fn place(&mut self, loops: Vec<Vec<S>>) -> R<()> {
        // (an edge's pcurve is worked out once a face)
        let mut pcurves = IdMap::new(16);
        let mut anchor: Option<V2> = None;
        for mut edges in loops {
            // from a vertex where the surface is regular, so that branch choices at poles are
            // made between placed neighbours
            if let Some(k) = (0..edges.len()).find(|&i| !self.vertex_at_pole(self.rd.st.ends(edges[i])[0])) {
                edges.rotate_left(k);
            }
            let mut out: Vec<Use> = Vec::new();
            for e in edges {
                let c2 = match pcurves.get(e.idx()) {
                    Some(c) => c,
                    None => {
                        let c = self.rd.pcurve(e, self.s)?;
                        pcurves.insert(e.idx(), c);
                        c
                    }
                };
                let mut u = Use { e, c2, shift: [0.0; 2] };
                let before = out.last().copied();
                if let Some(near) = before.map(|b| self.ends(&b)[1]).or(anchor) {
                    u.shift = self.periods_to(self.ends(&u)[0], near);
                }
                if let Some(before) = before {
                    out.extend(self.past_pole(&before, &mut u)?);
                }
                out.push(u);
            }
            anchor = anchor.or(out.first().map(|u| self.ends(u)[0]));
            self.loops.push(out);
        }
        Ok(())
    }

    /// The whole periods that bring a point next to another.
    fn periods_to(&self, q: V2, near: V2) -> V2 {
        [0, 1].map(|k| if self.period[k] > 0.0 { self.period[k] * round((near[k] - q[k]) / self.period[k]) } else { 0.0 })
    }

    fn vertex_at_pole(&self, v: u32) -> bool {
        let g = &self.rd.st.g;
        let p = self.rd.st.v[v as usize].p;
        let (u, v, d) = eval::invert(g, self.s, p, None, surf_box(g, self.s));
        d < 1e-6 * (1.0 + len(p)) && self.collapsed([u, v]).is_some()
    }

    /// Where the boundary passes a pole between two uses: the parameter along the collapsed
    /// direction k is free there, so the second is moved to have the material on the left of
    /// the way between them. Returns the degenerate edge for that way, if there is one.
    fn past_pole(&mut self, before: &Use, u: &mut Use) -> R<Option<Use>> {
        let from = self.ends(before)[1];
        let Some(k) = self.collapsed(from) else { return Ok(None) };
        let p = self.period[k];
        if p > 0.0 {
            let [start, far] = self.ends(u);
            // material on the +v side of the pole (k = 0) is on the left going +u
            let side = far[1 - k] - from[1 - k];
            let forward = if k == 0 { side > 0.0 } else { side < 0.0 };
            let way = if forward { 1.0 } else { -1.0 };
            // how far to go that way: 0 up to a period; an edge run back along itself goes
            // all the way round
            let back = before.e.idx() == u.e.idx();
            let mut d = way * (start[k] - from[k]);
            while d < -1e-9 {
                d += p;
                u.shift[k] += way * p;
            }
            while d >= p - 1e-9 && !(back && abs(d - p) < 1e-9) {
                d -= p;
                u.shift[k] -= way * p;
            }
            if back && abs(d) < 1e-9 {
                u.shift[k] += way * p;
            }
        }
        let to = self.ends(u)[0];
        let v = self.end_vertex(before);
        if apart(from, to) > SAME && self.passes_vertex(from, to, v) { self.degenerate(v, from, to).map(Some) } else { Ok(None) }
    }

    /// Whether the middle of the way between two parameter points is still at vertex v.
    fn passes_vertex(&self, from: V2, to: V2, v: S) -> bool {
        let vd = &self.rd.st.v[v.i()];
        let middle = self.point([0.5 * (from[0] + to[0]), 0.5 * (from[1] + to[1])]);
        dist(middle, vd.p) <= 1e-6 * (1.0 + len(vd.p)) + self.rd.st.tol.eff(vd.tol)
    }

    /// A degenerate edge at vertex v, along a pole from one parameter point to another.
    fn degenerate(&mut self, v: S, from: V2, to: V2) -> R<Use> {
        let l = apart(from, to);
        let e = self.rd.st.edge(NONE, 0.0, l, v, v, 0.0)?;
        let c2 = self.rd.st.g.line2(from, [(to[0] - from[0]) / l, (to[1] - from[1]) / l])?;
        Ok(Use { e, c2, shift: [0.0; 2] })
    }

    /// Closes a placed loop whose end is not at its start in (u, v): at a pole by a
    /// degenerate edge, within the vertex's tolerance by raising that; a loop that runs round
    /// the surface goes to `wraps`.
    fn close(&mut self, i: usize) -> R<()> {
        let l = &self.loops[i];
        let (first, last) = (l[0], l[l.len() - 1]);
        let (from, to) = (self.ends(&last)[1], self.ends(&first)[0]);
        let gap = [to[0] - from[0], to[1] - from[1]];
        if apart(from, to) <= SAME {
            return Ok(());
        }
        let v = self.end_vertex(&last);
        let pole = self.collapsed(from);
        if pole.is_some_and(|k| abs(gap[1 - k]) < SAME) {
            let e = self.degenerate(v, from, to)?;
            self.loops[i].push(e);
            return Ok(());
        }
        // (parameter tolerance: from the vertex's and the surface's metric)
        // (the two edges' as well: their 2D curves end where the edges are, not the vertex)
        let st = &self.rd.st;
        let vtol = 2.0 * (st.tol.eff(st.v[v.i()].tol) + max(st.e[first.e.i()].tol, st.e[last.e.i()].tol));
        let e = eval::surf(&self.rd.st.g, self.s, from[0], from[1]);
        let tol = [e.su, e.sv].map(|d| 1e-6f64.max((vtol + 1e-9) / len(d).max(1e-300)));
        let known = self.wraps.len();
        for k in 0..2 {
            let p = self.period[k];
            if p > 0.0 && abs(gap[1 - k]) < tol[1 - k] {
                let n = round(gap[k] / p);
                if n != 0.0 && abs(gap[k] - n * p) < tol[k] {
                    self.wraps.push(Wrap { of: i, dir: k, turns: -n });
                }
            }
        }
        if self.wraps.len() > known {
            return Ok(());
        }
        if pole.is_none() {
            let p = self.point(from);
            let d = dist(p, self.point(to));
            if d <= vtol * 1.01 + 1e-6 * (1.0 + len(p)) {
                self.rd.raise_vtol(v, d);
                return Ok(());
            }
        } else if self.passes_vertex(from, to, v) {
            let e = self.degenerate(v, from, to)?;
            self.loops[i].push(e);
            return Ok(());
        }
        fail(Code::NotClosed, NONE, apart(from, to))
    }

    // ------------------------------------------------------------------- the right way round

    /// Loops that run the wrong way round their face are turned round (files with wrong loop,
    /// edge or face flags). Two loops round a band run opposite ways, the lower one forward;
    /// without a loop round, the largest encloses the face and runs counter-clockwise, those
    /// inside it clockwise. On a surface closed both ways (a torus) and for a patch of a
    /// sphere either way round bounds a face: left alone, and `turned` says whether the
    /// others of the shell had to be.
    fn turn_wrong_loops(&mut self) {
        self.rd.turned = None;
        if self.period[0] > 0.0 && self.period[1] > 0.0 {
            return;
        }
        match self.wraps[..] {
            [] => {
                // a coarse look settles a good face; one that seems to need turning is
                // looked at closely first
                let mut wrong = self.wrong_loops(8);
                if wrong.contains(&true) {
                    wrong = self.wrong_loops(FINE);
                }
                for i in (0..wrong.len()).filter(|&i| wrong[i]) {
                    turn(&mut self.loops[i]);
                }
            }
            [a, b] if a.dir == b.dir && abs(a.turns) == 1.0 && abs(b.turns) == 1.0 => {
                let lines = self.polylines(16);
                let height = |w: Wrap| lines[w.of].iter().map(|q| q[1 - w.dir]).sum::<f64>() / lines[w.of].len() as f64;
                // round +u the lower loop has the face on its left; round +v the higher
                let forward = if (height(a) < height(b)) == (a.dir == 0) { 0 } else { 1 };
                let wrong = [0, 1].map(|i| (self.wraps[i].turns > 0.0) != (i == forward));
                self.rd.turned = Some(wrong == [true; 2]);
                for i in 0..2 {
                    if wrong[i] {
                        turn(&mut self.loops[self.wraps[i].of]);
                        self.wraps[i].turns *= -1.0;
                    }
                }
                // (the others are holes in the band)
                for (i, l) in self.loops.iter_mut().enumerate() {
                    if i != a.of && i != b.of && area(&lines[i]) > 0.0 {
                        turn(l);
                    }
                }
            }
            _ => {}
        }
    }

    /// Which loops (none running round a period) run the wrong way, judged from n points of
    /// each edge.
    fn wrong_loops(&mut self, n: usize) -> Vec<bool> {
        let mut out = alloc::vec![false; self.loops.len()];
        self.rd.turned = None;
        if self.on_sphere() || self.loops.is_empty() {
            return out;
        }
        let lines = self.polylines(n);
        let areas: Vec<f64> = lines.iter().map(|l| area(l)).collect();
        let big = (0..areas.len()).fold(0, |b, i| if abs(areas[i]) > abs(areas[b]) { i } else { b });
        if abs(areas[big]) < 1e-12 || self.outer.is_some_and(|o| o != big) {
            return out;
        }
        self.rd.turned = Some(areas[big] < 0.0);
        out[big] = areas[big] < 0.0;
        // (a loop's period is not settled yet; only a loop running forward can be wrong inside
        // another)
        for i in (0..lines.len()).filter(|&i| i != big && areas[i] > 0.0) {
            out[i] = self.whole_periods(2).into_iter().any(|by| 2 * points_within(&lines[i], by, &lines[big]) > lines[i].len());
        }
        // one that lies beside the largest, neither within the other, is the outline of a
        // piece of its own
        for i in (0..lines.len()).filter(|&i| areas[i] < 0.0 && i != big) {
            out[i] = self.whole_periods(2).into_iter().all(|by| points_within(&lines[i], by, &lines[big]) == 0);
        }
        out
    }

    /// Moves by up to so many whole periods either way.
    fn whole_periods(&self, most: i32) -> Vec<V2> {
        let of = |k: usize| if self.period[k] > 0.0 { most } else { 0 };
        (-of(0)..=of(0)).flat_map(|a| (-of(1)..=of(1)).map(move |b| (a, b))).map(|(a, b)| [a as f64 * self.period[0], b as f64 * self.period[1]]).collect()
    }

    // ------------------------------------------------------------------------ seams

    /// A loop started at its use `first` instead, still running on round the surface.
    fn started_at(&self, w: Wrap, first: usize) -> Vec<Use> {
        let mut l = self.loops[w.of].clone();
        for u in &mut l[..first] {
            u.shift[w.dir] += w.turns * self.period[w.dir];
        }
        l.rotate_left(first);
        l
    }

    /// Whether the iso line at `at` in direction k crosses none of the loops between two
    /// values of the other parameter.
    fn iso_is_clear(&self, lines: &[Vec<V2>], k: usize, at: f64, from: f64, to: f64) -> bool {
        let (lo, hi) = (min(from, to), max(from, to));
        let e = 1e-6 * (hi - lo).max(1e-12);
        lines.iter().all(|l| !self.iso_crossings(l, k, at).iter().any(|&x| x > lo + e && x < hi - e))
    }

    /// Values of the other parameter where a loop crosses the iso line at `at` in direction k
    /// (in any period).
    fn iso_crossings(&self, line: &[V2], k: usize, at: f64) -> Vec<f64> {
        let o = 1 - k;
        let mut out = Vec::new();
        for j in -2..3 {
            let at = at + j as f64 * self.period[k];
            for i in 0..line.len() {
                let (a, b) = (line[i], line[(i + 1) % line.len()]);
                if (a[k] - at) * (b[k] - at) < 0.0 || (a[k] == at && b[k] != at) {
                    out.push(a[o] + (b[o] - a[o]) * (at - a[k]) / (b[k] - a[k]));
                }
            }
        }
        out
    }

    /// Asks for the loops' edges to be split where they pass `at` in direction k (they are
    /// other faces' too, which are then read again with them), so that a seam can start there.
    fn ask_for_vertices(&mut self, loops: &[usize], k: usize, at: f64, info: f64) -> R<()> {
        let p = self.period[k];
        let mut splits = Vec::new();
        for &l in loops {
            let there = |u: &Use| abs(eval::rem(self.ends(u)[0][k] - at + 0.5 * p, p) - 0.5 * p) <= 1e-5 * p;
            if !self.loops[l].iter().any(there) {
                splits.extend(self.passes_at(&self.loops[l], k, at).map(|(e, t)| (e, t, self.rd.st.e[e.i()].tol)));
            }
        }
        if splits.is_empty() {
            return Ok(());
        }
        self.rd.want_split = splits;
        fail(Code::Topology, NONE, info)
    }

    /// An edge of a loop, and its parameter, where the loop passes `at` in direction k.
    fn passes_at(&self, l: &[Use], k: usize, at: f64) -> Option<(S, f64)> {
        let p = self.period[k];
        for u in l {
            let ed = self.rd.st.e[u.e.i()];
            if ed.c == NONE {
                continue;
            }
            let off = |t: f64| eval::rem(self.at(u, t)[k] - at + 0.5 * p, p) - 0.5 * p;
            let span = ed.t[1] - ed.t[0];
            let inside = |t: f64| t - ed.t[0] > 1e-9 * span && ed.t[1] - t > 1e-9 * span;
            let mut before = (ed.t[0], off(ed.t[0]));
            for i in 1..FINE + 1 {
                let t = ed.t[0] + span * i as f64 / FINE as f64;
                let x = off(t);
                if x == 0.0 && inside(t) {
                    return Some((u.e.fwd(), t));
                }
                if before.1 * x < 0.0 && abs(before.1 - x) < 0.25 * p {
                    let (mut a, mut b) = (before.0, t);
                    for _ in 0..60 {
                        let m = 0.5 * (a + b);
                        if off(m) * before.1 > 0.0 { a = m } else { b = m }
                    }
                    let t = 0.5 * (a + b);
                    if inside(t) {
                        return Some((u.e.fwd(), t));
                    }
                }
                before = (t, x);
            }
        }
        None
    }

    /// A seam straight in (u, v) between two vertices: a curve fitted to the surface, used by
    /// this face only. Returns it with its direction (its parameter is the length in (u, v)).
    fn slanted_seam(&mut self, from: V2, to: V2, a: S, b: S) -> R<(S, V2)> {
        let l = apart(from, to);
        let d = [(to[0] - from[0]) / l, (to[1] - from[1]) / l];
        let n = 32;
        let ts: Vec<f64> = crate::math::spread(0.0, l, n);
        let on = |rd: &Reader, t: f64| eval::point(&rd.st.g, self.s, from[0] + d[0] * t, from[1] + d[1] * t);
        let points: Vec<f64> = ts.iter().flat_map(|t| on(self.rd, *t)).collect();
        let (knots, points) = crate::fit::interpolate(&ts, &points, 3, 3)?;
        let points: Vec<V3> = points.chunks(3).map(|q| [q[0], q[1], q[2]]).collect();
        let c = self.rd.st.g.nurbs_curve(3, &points, None, &knots)?;
        let e = self.rd.st.edge(c, 0.0, l, a, b, 0.0)?;
        let off = ts.windows(2).map(|t| 0.5 * (t[0] + t[1])).map(|t| dist(eval::curve_pt(&self.rd.st.g, c, t), on(self.rd, t))).fold(0.0, max);
        if off > self.rd.st.tol.lin {
            self.rd.st.e[e.i()].tol = off * 1.05;
            self.rd.raise_vtol(a, off * 1.06);
            self.rd.raise_vtol(b, off * 1.06);
        }
        Ok((e, d))
    }

    /// A seam along the iso curve at `at` in direction k, from value `from` of the other
    /// parameter at vertex a to `to` at vertex b (either way). Returns its use from a to b,
    /// and what its parameter is less than the surface's by.
    fn iso_seam(&mut self, k: usize, at: f64, (from, a): (f64, S), (to, b): (f64, S)) -> R<(S, f64)> {
        let ((lo, v0), (hi, v1), up) = if from < to { ((from, a), (to, b), true) } else { ((to, b), (from, a), false) };
        let mut at = at;
        // (a closed B-spline's iso curve is taken inside its domain)
        if let Surf::Nurbs(h) = &self.rd.st.g.surfs[self.s as usize] {
            let [d0, d1] = self.rd.st.g.domain(h, k);
            if h.closed & (1 << k) != 0 {
                at = d0 + eval::rem(at - d0, d1 - d0);
                if abs(at - d1) < 1e-12 * (1.0 + abs(d1)) {
                    at = d0;
                }
            }
        }
        let c = iso_curve(&mut self.rd.st.g, self.s, k, at)?;
        let p0 = self.rd.st.v[v0.i()].p;
        let mut t0 = lo;
        if dist(eval::curve_pt(&self.rd.st.g, c, t0), p0) > 1e-6 * (1.0 + len(p0)) {
            // a conic is periodic: on its branch that starts at the vertex (a whole number of
            // periods; a vertex off the surface only widens its tolerance)
            let p = self.rd.period(c);
            if p > 0.0 {
                t0 = lo + p * round((self.rd.param(c, p0) - lo) / p);
            }
        }
        let t1 = t0 + (hi - lo);
        self.rd.raise_vtol(v0, dist(eval::curve_pt(&self.rd.st.g, c, t0), p0));
        let e = self.rd.st.edge(c, t0, t1, v0, v1, 0.0)?;
        self.rd.raise_vtol(v1, dist(eval::curve_pt(&self.rd.st.g, c, t1), self.rd.st.v[v1.i()].p));
        Ok((if up { e } else { e.flip() }, lo - t0))
    }

    /// The use of an iso seam at `at` in direction k.
    fn iso_use(&mut self, (e, less): (S, f64), k: usize, at: f64) -> R<Use> {
        let (o, d) = if k == 0 { ([at, less], [0.0, 1.0]) } else { ([less, at], [1.0, 0.0]) };
        Ok(Use { e, c2: self.rd.st.g.line2(o, d)?, shift: [0.0; 2] })
    }

    // ------------------------------------------------------------------- a band: two loops

    /// Two loops round the same way joined by a seam: along an iso curve through a vertex of
    /// each if there is a clear one; else with vertices put on the loops for one; else
    /// straight in (u, v) between two vertices.
    fn close_band(&mut self, a: Wrap, b: Wrap) -> R<()> {
        // (an iso seam must cross none of the loops between its ends, which need not be
        // monotone in the periodic parameter)
        let lines = self.polylines(FINE);
        if self.band_iso_seam(a, b, &lines)? {
            return Ok(());
        }
        if self.rd.split_ok {
            if let Some(at) = self.clear_iso(a, b, &lines) {
                self.ask_for_vertices(&[a.of, b.of], a.dir, at, 40.0)?;
            }
        }
        self.band_slanted_seam(a, b)
    }

    /// Loops a and b started at the given uses, with b moved next to a's end: both, where the
    /// seam starts (a's end) and where it ends (b's start).
    fn lined_up(&self, a: Wrap, first_a: usize, b: Wrap, first_b: usize) -> (Vec<Use>, Vec<Use>, V2, V2) {
        let (k, p) = (a.dir, self.period[a.dir]);
        let la = self.started_at(a, first_a);
        let mut lb = self.started_at(b, first_b);
        let mut from = self.ends(&la[0])[0];
        from[k] += a.turns * p;
        // (a whole number of periods: vertices agree only to tolerance)
        let by = p * round((from[k] - self.ends(&lb[0])[0][k]) / p);
        for u in &mut lb {
            u.shift[k] += by;
        }
        let to = self.ends(&lb[0])[0];
        (la, lb, from, to)
    }

    /// The band's loop: a, the seam, b and the seam back. (b's loop is left empty.)
    fn join_band(&mut self, a: Wrap, b: Wrap, la: Vec<Use>, there: Use, lb: Vec<Use>, back: Use) {
        self.loops[a.of] = [la, alloc::vec![there], lb, alloc::vec![back]].concat();
        self.loops[b.of] = Vec::new();
    }

    fn band_iso_seam(&mut self, a: Wrap, b: Wrap, lines: &[Vec<V2>]) -> R<bool> {
        let (k, o) = (a.dir, 1 - a.dir);
        let p = self.period[k];
        let starts = |w: Wrap| self.loops[w.of].iter().map(|u| self.ends(u)[0]).collect::<Vec<V2>>();
        let (sa, sb) = (starts(a), starts(b));
        let usable = |i: usize, j: usize| {
            let off = sa[i][k] - sb[j][k];
            // (vertices of dirty data agree to their tolerance, not to 1e-7)
            abs(off - p * round(off / p)) <= 1e-5 * p && self.iso_is_clear(lines, k, sa[i][k], sa[i][o], sb[j][o])
        };
        let Some((i, j)) = (0..sa.len()).flat_map(|i| (0..sb.len()).map(move |j| (i, j))).find(|&(i, j)| usable(i, j)) else { return Ok(false) };
        let (la, mut lb, from, mut to) = self.lined_up(a, i, b, j);
        // on a surface periodic both ways (a torus) b may lie either side of a: the band is the
        // one on a's left (material side)
        let q = self.period[o];
        if q > 0.0 {
            let way = if k == 0 { a.turns.signum() } else { -a.turns.signum() };
            let mut by = 0.0;
            while (to[o] + by - from[o]) * way <= 0.0 && abs(by) < 3.0 * q {
                by += way * q;
            }
            while (to[o] + by - from[o]) * way > q && abs(by) < 3.0 * q {
                by -= way * q;
            }
            to[o] += by;
            for u in &mut lb {
                u.shift[o] += by;
            }
        }
        let start = sa[i][k];
        let (va, vb) = (self.start_vertex(&la[0]), self.start_vertex(&lb[0]));
        let seam = self.iso_seam(k, start, (from[o], va), (to[o], vb))?;
        let there = self.iso_use(seam, k, from[k])?;
        let back = self.iso_use((seam.0.flip(), seam.1), k, start)?;
        self.join_band(a, b, la, there, lb, back);
        Ok(true)
    }

    /// A parameter where an iso line between the closest crossings of a and b is clear: of a's
    /// vertices if possible, else of a sweep of the period.
    fn clear_iso(&self, a: Wrap, b: Wrap, lines: &[Vec<V2>]) -> Option<f64> {
        let k = a.dir;
        let base = self.ends(&self.loops[a.of][0])[0][k];
        let own = self.loops[a.of].iter().map(|u| self.ends(u)[0][k]);
        let sweep = (0..96).map(|j| base + self.period[k] * (j as f64 + 0.5) / 96.0);
        own.chain(sweep).find(|&at| {
            let (ca, cb) = (self.iso_crossings(&lines[a.of], k, at), self.iso_crossings(&lines[b.of], k, at));
            let mut best = (f64::INFINITY, 0.0, 0.0);
            for &x in &ca {
                for &y in &cb {
                    if abs(x - y) < best.0 {
                        best = (abs(x - y), x, y);
                    }
                }
            }
            best.0.is_finite() && self.iso_is_clear(lines, k, at, best.1, best.2)
        })
    }

    /// Of all pairs of vertices, the shortest seam that crosses neither loop; without one,
    /// from a's first vertex to the nearest of b.
    fn band_slanted_seam(&mut self, a: Wrap, b: Wrap) -> R<()> {
        let k = a.dir;
        let round_ = a.turns * self.period[k];
        let mut best: Option<(f64, usize, usize)> = None;
        for i in 0..self.loops[a.of].len() {
            for j in 0..self.loops[b.of].len() {
                let (la, lb, from, to) = self.lined_up(a, i, b, j);
                let l = apart(from, to);
                if l <= 0.0 || best.is_some_and(|b| l >= b.0) {
                    continue;
                }
                let crossed = [la, lb].iter().any(|l| {
                    let mut line = self.polyline(l, FINE);
                    line.push(self.ends(&l[l.len() - 1])[1]);
                    [0.0, -round_, round_].iter().any(|by| {
                        let moved: Vec<V2> = line.iter().map(|q| { let mut q = *q; q[k] += by; q }).collect();
                        moved.windows(2).any(|s| cross_over(from, to, s[0], s[1]))
                    })
                });
                if !crossed {
                    best = Some((l, i, j));
                }
            }
        }
        let (i, j) = best.map_or_else(|| (0, self.nearest_start(self.ends(&self.loops[a.of][0])[0][k], b)), |b| (b.1, b.2));
        let (la, lb, from, to) = self.lined_up(a, i, b, j);
        let (va, vb) = (self.start_vertex(&la[0]), self.start_vertex(&lb[0]));
        let (e, d) = self.slanted_seam(from, to, va, vb)?;
        let mut start = from;
        start[k] -= round_;
        let there = Use { e, c2: self.rd.st.g.line2(from, d)?, shift: [0.0; 2] };
        let back = Use { e: e.flip(), c2: self.rd.st.g.line2(start, d)?, shift: [0.0; 2] };
        self.join_band(a, b, la, there, lb, back);
        Ok(())
    }

    /// The use of a loop that starts nearest a parameter value in the direction it runs round.
    fn nearest_start(&self, at: f64, w: Wrap) -> usize {
        let p = self.period[w.dir];
        let off = |u: &Use| abs(eval::rem(self.ends(u)[0][w.dir] - at + 0.5 * p, p) - 0.5 * p);
        let l = &self.loops[w.of];
        (0..l.len()).fold(0, |b, i| if off(&l[i]) < off(&l[b]) { i } else { b })
    }

    // ----------------------------------------------------------------- a cap: loop and pole

    /// One loop running round in u: the face reaches a pole in v. The seam goes from a vertex
    /// of the loop to the pole and back: along an iso line that crosses nothing; else with a
    /// vertex put on the loop for one; else slanting (its u at the pole is free).
    fn close_cap(&mut self, w: Wrap) -> R<()> {
        let round_ = w.turns * self.period[0];
        // (going +u the material is above, towards the greatest v)
        let v = self.ends(&self.loops[w.of][0])[0][1];
        let pole = pole_row(&self.rd.st.g, self.s, v, w.turns > 0.0).ok_or(Error::new(Code::Unsupported, NONE, 21.0))?;
        let mut holes = self.polylines(FINE);
        holes.remove(w.of);
        holes.retain(|h| !h.is_empty());
        let count = self.loops[w.of].len();
        let mut first = (0..count).find(|&i| {
            let l = self.started_at(w, i);
            let start = self.ends(&l[0])[0];
            self.iso_is_clear(&[self.polyline(&l, FINE)], 0, start[0], start[1], pole) && self.iso_is_clear(&holes, 0, start[0], start[1], pole)
        });
        let mut slanted = None;
        if first.is_none() {
            if !holes.is_empty() && self.rd.split_ok {
                self.ask_for_cap_vertex(w, pole, &holes)?;
            }
            slanted = self.clear_slant(w, pole, &holes);
            first = slanted.map(|x| x.0);
        }
        let mut l = self.started_at(w, first.unwrap_or(0));
        let start = self.ends(&l[0])[0];
        let end = [start[0] + round_, start[1]];
        let v = self.start_vertex(&l[0]);
        // where on the pole the seam arrives
        let u = slanted.map_or(start[0], |x| x.1);
        let pole_vertex = self.pole_vertex([u, pole])?;
        let (there, back) = if slanted.is_some() {
            let (e, d) = self.slanted_seam(start, [u, pole], v, pole_vertex)?;
            let there = Use { e, c2: self.rd.st.g.line2(end, d)?, shift: [0.0; 2] };
            (there, Use { e: e.flip(), c2: self.rd.st.g.line2(start, d)?, shift: [0.0; 2] })
        } else {
            let seam = self.iso_seam(0, start[0], (start[1], v), (pole, pole_vertex))?;
            (self.iso_use(seam, 0, end[0])?, self.iso_use((seam.0.flip(), seam.1), 0, start[0])?)
        };
        let along = self.degenerate(pole_vertex, [u + round_, pole], [u, pole])?;
        l.extend([there, along, back]);
        self.loops[w.of] = l;
        Ok(())
    }

    /// The vertex at a pole: one the file names, or a new one.
    fn pole_vertex(&mut self, uv: V2) -> R<S> {
        let p = self.point(uv);
        let known = self.poles.iter().copied().find(|v| dist(self.rd.st.v[v.i()].p, p) < 1e-6 * (1.0 + len(p)));
        if let Some(v) = known {
            self.rd.raise_vtol(v, dist(self.rd.st.v[v.i()].p, p));
            return Ok(v);
        }
        self.rd.st.vertex(p, 0.0)
    }

    fn ask_for_cap_vertex(&mut self, w: Wrap, pole: f64, holes: &[Vec<V2>]) -> R<()> {
        let line = [self.polyline(&self.loops[w.of], FINE)];
        let us = || line[0].iter().map(|q| q[0]);
        let (lo, hi) = (us().fold(f64::INFINITY, min), us().fold(-f64::INFINITY, max));
        let clear = (0..64).map(|j| lo + (hi - lo) * (j as f64 + 0.5) / 64.0).find(|&u| {
            self.iso_crossings(&line[0], 0, u).first().is_some_and(|&v| self.iso_is_clear(&line, 0, u, v, pole) && self.iso_is_clear(holes, 0, u, v, pole))
        });
        match clear {
            Some(u) => self.ask_for_vertices(&[w.of], 0, u, 41.0),
            None => Ok(()),
        }
    }

    /// The shortest slanting seam to the pole that crosses nothing: the use it starts from and
    /// its u at the pole.
    fn clear_slant(&self, w: Wrap, pole: f64, holes: &[Vec<V2>]) -> Option<(usize, f64)> {
        let p = self.period[0];
        let mut best: Option<(f64, usize, f64)> = None;
        for i in 0..self.loops[w.of].len() {
            let l = self.started_at(w, i);
            let line = self.polyline(&l, FINE);
            let start = self.ends(&l[0])[0];
            for j in 0..49 {
                let end = [start[0] + p * (j as f64 / 48.0 - 0.5), pole];
                let length = apart(start, end);
                if best.is_some_and(|b| length >= b.0) {
                    continue;
                }
                let crossed = |by: f64, c: V2, d: V2| cross_over([start[0] + by, start[1]], [end[0] + by, end[1]], c, d);
                let own = [0.0, w.turns * p, -w.turns * p].iter().any(|by| line[1..].windows(2).any(|s| crossed(*by, s[0], s[1])));
                let hole = || holes.iter().any(|h| (-2..3).any(|n| (0..h.len()).any(|i| crossed(n as f64 * p, h[i], h[(i + 1) % h.len()]))));
                if !own && !hole() {
                    best = Some((length, i, end[0]));
                }
            }
        }
        best.map(|b| (b.1, b.2))
    }

    // ------------------------------------------------------------------------ no loop round

    /// The natural boundary of a whole sphere, with its seam at u.
    fn whole_sphere(&mut self, u: f64) -> R<Vec<S>> {
        if !self.on_sphere() {
            return fail(Code::Unsupported, self.s, 30.0);
        }
        let (top, bottom) = (self.pole_vertex([0.0, HALF_PI])?, self.pole_vertex([0.0, -HALF_PI])?);
        let (seam, less) = self.iso_seam(0, u, (-HALF_PI, bottom), (HALF_PI, top))?;
        let st = &mut *self.rd.st;
        let (along_top, along_bottom) = (st.edge(NONE, 0.0, TAU, top, top, 0.0)?, st.edge(NONE, 0.0, TAU, bottom, bottom, 0.0)?);
        let start = st.g.line2([u, less], [0.0, 1.0])?;
        let end = st.g.line2([u + TAU, less], [0.0, 1.0])?;
        st.add_pcurve(seam, self.s, [end, start])?;
        let a = st.g.line2([u, -HALF_PI], [1.0, 0.0])?;
        let b = st.g.line2([u + TAU, HALF_PI], [-1.0, 0.0])?;
        st.add_pcurve(along_bottom, self.s, [a, NONE])?;
        st.add_pcurve(along_top, self.s, [b, NONE])?;
        Ok(alloc::vec![st.wire(&[along_bottom, seam, along_top, seam.flip()])?])
    }

    /// A sphere's face bounded only by holes (every loop clockwise, none round it, none at a
    /// pole): the sphere's natural boundary is its outer loop. Returns where its seam goes, in
    /// the widest gap between the holes, with every hole moved into the period from there.
    fn sphere_with_holes(&mut self) -> Option<f64> {
        if !self.on_sphere() || !self.wraps.is_empty() {
            return None;
        }
        let lines = self.polylines(FINE);
        if !lines.iter().all(|l| l.len() > 2 && area(l) < 0.0 && l.iter().all(|q| abs(q[1]) < HALF_PI - 1e-9)) {
            return None;
        }
        // the holes' ranges in u, near the first one: (from, to, moved by)
        let near = lines[0][0][0];
        let ranges: Vec<(f64, f64, f64)> = lines.iter().map(|l| {
            let mean = l.iter().map(|q| q[0]).sum::<f64>() / l.len() as f64;
            let by = TAU * round((near - mean) / TAU);
            (l.iter().map(|q| q[0]).fold(f64::INFINITY, min) + by, l.iter().map(|q| q[0]).fold(-f64::INFINITY, max) + by, by)
        }).collect();
        let mut sorted: Vec<(f64, f64)> = ranges.iter().map(|x| (x.0, x.1)).collect();
        crate::math::sort_by(&mut sorted, |a, b| a.0 < b.0);
        let mut covered: Vec<(f64, f64)> = Vec::new();
        for (lo, hi) in sorted {
            match covered.last_mut() {
                Some(m) if lo <= m.1 => m.1 = m.1.max(hi),
                _ => covered.push((lo, hi)),
            }
        }
        let mut best = (1e-9, None);
        for i in 0..covered.len() {
            let next = if i + 1 < covered.len() { covered[i + 1].0 } else { covered[0].0 + TAU };
            if next - covered[i].1 > best.0 {
                best = (next - covered[i].1, Some(0.5 * (covered[i].1 + next)));
            }
        }
        let seam = best.1?;
        for (l, (lo, _, by)) in self.loops.iter_mut().zip(ranges) {
            for u in l {
                u.shift[0] += by - TAU * floor((lo - seam) / TAU);
            }
        }
        Some(seam)
    }

    /// Each loop's period was chosen at its first use, by the first loop's: a hole of a face
    /// crossing the seam can land a period away from the outer loop (a ring of a closed
    /// B-spline with windows in it). Holes go where the outer loop holds them.
    fn move_holes_into_outer(&mut self) {
        if self.loops.len() < 2 || self.period == [0.0; 2] {
            return;
        }
        let lines = self.polylines(FINE);
        let outer = self.outer.unwrap_or_else(|| (0..lines.len()).fold(0, |b, i| if area(&lines[i]) > area(&lines[b]) { i } else { b }));
        for i in 0..lines.len() {
            if i == outer || lines[i].is_empty() || self.wraps.iter().any(|w| w.of == i) {
                continue;
            }
            let held = |by: V2| points_within(&lines[i], by, &lines[outer]);
            let mut best = ([0.0; 2], held([0.0; 2]));
            for by in self.whole_periods(2) {
                let n = held(by);
                if n > best.1 {
                    best = (by, n);
                }
            }
            for u in &mut self.loops[i] {
                u.shift = [u.shift[0] + best.0[0], u.shift[1] + best.0[1]];
            }
        }
    }

    // ------------------------------------------------------------------------------ wires

    /// Gives the edges their pcurves (a seam one for each way it is used).
    fn attach_pcurves(&mut self) -> R<()> {
        let mut uses: Vec<(S, u32)> = Vec::new();
        for u in self.loops.iter().flatten() {
            uses.push((u.e, crate::pcurve::shifted(&mut self.rd.st.g, u.c2, u.shift)?));
        }
        let mut done = IdMap::new(uses.len());
        for (i, &(e, c)) in uses.iter().enumerate() {
            if !done.insert(e.idx(), 0) || self.rd.st.pcurve(e, self.s).is_some() {
                continue;
            }
            let pair = match uses[i + 1..].iter().find(|x| x.0 == e.flip()) {
                Some(&(_, back)) => if e.rev() { [back, c] } else { [c, back] },
                None => [c, NONE],
            };
            self.rd.st.add_pcurve(e.fwd(), self.s, pair)?;
        }
        Ok(())
    }

    /// The loops as wires, the outer first: the one the file calls so, else (`any_outer`) the
    /// one with the largest area.
    fn loops_as_wires(&mut self, any_outer: bool) -> R<Vec<S>> {
        let mut order: Vec<usize> = (0..self.loops.len()).filter(|&i| !self.loops[i].is_empty()).collect();
        if let Some(k) = self.outer.and_then(|o| order.iter().position(|i| *i == o)) {
            order[..k + 1].rotate_right(1);
        }
        let mut wires = Vec::new();
        for i in order {
            let edges: Vec<S> = self.loops[i].iter().map(|u| u.e).collect();
            wires.push(self.rd.st.wire(&edges)?);
        }
        if self.outer.is_none() && any_outer && wires.len() > 1 {
            let areas: Vec<f64> = wires.iter().map(|w| wire_area(self.rd.st, self.s, *w, 8)).collect();
            wires.swap(0, (0..areas.len()).fold(0, |b, i| if areas[i] > areas[b] { i } else { b }));
        }
        Ok(wires)
    }

    /// Wires for a face whose loops cannot be laid out but which has no width (a zero-height
    /// band): pcurves placed by continuity only. None if the face is not such a sliver.
    pub fn sliver(rd: &'r mut Reader<'a, 'b>, s: u32, loops: &[Vec<S>]) -> Option<Vec<S>> {
        let b = Boundary::new(rd, s, &[], None);
        let mut wires = Vec::new();
        let (mut lo, mut hi, mut metric) = ([f64::MAX; 2], [f64::MIN; 2], [0.0f64; 2]);
        for l in loops {
            let mut before: Option<V2> = None;
            for &e in l {
                let mut u = Use { e, c2: b.rd.pcurve(e, s).ok()?, shift: [0.0; 2] };
                if let Some(q) = before {
                    u.shift = b.periods_to(b.ends(&u)[0], q);
                }
                before = Some(b.ends(&u)[1]);
                let c = crate::pcurve::shifted(&mut b.rd.st.g, u.c2, u.shift).ok()?;
                if b.rd.st.pcurve(e, s).is_none() {
                    b.rd.st.add_pcurve(e, s, [c, NONE]).ok()?;
                }
                let (c, t) = (b.rd.st.pcurve(e, s)?[0], b.rd.st.e[e.i()].t);
                for k in 0..9 {
                    let q = eval::curve2_pt(&b.rd.st.g, c, t[0] + (t[1] - t[0]) * k as f64 / 8.0);
                    let d = eval::surf(&b.rd.st.g, s, q[0], q[1]);
                    for j in 0..2 {
                        (lo[j], hi[j]) = (min(lo[j], q[j]), max(hi[j], q[j]));
                        metric[j] = max(metric[j], len([d.su, d.sv][j]));
                    }
                }
            }
            wires.push(b.rd.st.wire(l).ok()?);
        }
        let width = min((hi[0] - lo[0]) * metric[0], (hi[1] - lo[1]) * metric[1]);
        (width <= 10.0 * b.rd.st.tol.lin).then_some(wires)
    }
}

// ---------------------------------------------------------------------------- in the plane

fn apart(a: V2, b: V2) -> f64 {
    let d = [b[0] - a[0], b[1] - a[1]];
    sqrt(d[0] * d[0] + d[1] * d[1])
}

/// Signed area of a closed polyline.
fn area(l: &[V2]) -> f64 {
    let mut a = 0.0;
    for i in 0..l.len() {
        let (p, q) = (l[i], l[(i + 1) % l.len()]);
        a += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * a
}

/// How many of a polyline's points, moved, lie within a closed one.
fn points_within(l: &[V2], by: V2, ring: &Vec<V2>) -> usize {
    l.iter().filter(|q| crate::mass::winding_uv(core::slice::from_ref(ring), [q[0] + by[0], q[1] + by[1]]) != 0).count()
}

/// Whether segments ab and cd cross, each clearly past the other's line.
fn cross_over(a: V2, b: V2, c: V2, d: V2) -> bool {
    let side = |a: V2, b: V2, c: V2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let l = apart(a, b);
    let e = 1e-12 * (1.0 + l * l);
    side(a, b, c) * side(a, b, d) < -e && side(c, d, a) * side(c, d, b) < -e
}

fn turn(l: &mut [Use]) {
    l.reverse();
    for u in l {
        u.e = u.e.flip();
    }
}

/// Signed area of a wire in (u, v), from n points of each edge.
pub(super) fn wire_area(st: &Store, s: u32, w: S, n: usize) -> f64 {
    let mut origin: Option<V2> = None;
    let mut a = 0.0;
    for &e in st.kids(w) {
        let Some(pc) = st.pcurve(e, s) else { continue };
        let c = if e.rev() && pc[1] != NONE { pc[1] } else { pc[0] };
        let t = st.e[e.i()].t;
        let at = |k: usize| eval::curve2_pt(&st.g, c, t[0] + (t[1] - t[0]) * k as f64 / n as f64);
        for k in 0..n {
            let (p, q) = (at(k), at(k + 1));
            // about a point of the loop: far from it, a small gap at a corner counts for more
            // than a sliver's area
            let o = *origin.get_or_insert(p);
            let d = 0.5 * ((p[0] - o[0]) * (q[1] - o[1]) - (q[0] - o[0]) * (p[1] - o[1]));
            a += if e.rev() { -d } else { d };
        }
    }
    a
}

// -------------------------------------------------------------------------- on the surface

/// The direction in which a surface collapses at (u, v), as at a pole, if any.
pub(super) fn collapsed(g: &Geo, s: u32, uv: V2) -> Option<usize> {
    let e = eval::surf(g, s, uv[0], uv[1]);
    let least = 1e-9 * (1.0 + len(e.p));
    if len(e.su) < least {
        Some(0)
    } else if len(e.sv) < least {
        Some(1)
    } else {
        None
    }
}

/// The v of a surface's pole above (`up`) or below v, if it has one there.
pub(super) fn pole_row(g: &Geo, s: u32, v: f64, up: bool) -> Option<f64> {
    let rows: Vec<f64> = match &g.surfs[s as usize] {
        Surf::Sphere { .. } => alloc::vec![-HALF_PI, HALF_PI],
        Surf::Cone { r, a, .. } => alloc::vec![-r / sin(*a)],
        Surf::Nurbs(h) => g.domain(h, 1).to_vec(),
        Surf::Revolution { c, o, a } => on_axis(g, *c, *o, *a),
        _ => Vec::new(),
    };
    rows.into_iter().filter(|&row| if up { row > v } else { row < v }).find(|&row| {
        let [a, b, c] = [0.0, 2.0, 4.0].map(|u| eval::point(g, s, u, row));
        dist(a, b) + dist(a, c) < 1e-7 * (1.0 + len(a))
    })
}

/// 3D iso-parametric curve of surface s at parameter `at` in direction k (k = 0:
/// u fixed, curve in v; k = 1: v fixed, curve in u). Its parameter equals the free
/// surface parameter.
fn iso_curve(g: &mut Geo, s: u32, k: usize, at: f64) -> R<u32> {
    let sf = g.surfs[s as usize];
    match (sf, k) {
        (Surf::Cyl { f, r }, 0) => {
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            g.line(madd(f.o, rad, r), f.z)
        }
        (Surf::Cone { f, r, a }, 0) => {
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            let (sa, ca) = sincos(a);
            g.line(madd(f.o, rad, r), add(scale(rad, sa), scale(f.z, ca)))
        }
        (Surf::Sphere { f, r }, 0) | (Surf::Torus { f, r, .. }, 0) => {
            let big = if let Surf::Torus { big, .. } = sf { big } else { 0.0 };
            let (sn, cs) = sincos(at);
            let rad = add(scale(f.x, cs), scale(f.y(), sn));
            let fr = Frame { o: madd(f.o, rad, big), x: rad, z: cross(rad, f.z) };
            g.conic(fr, r, r)
        }
        (Surf::Torus { f, big, r }, 1) => {
            let (sn, cs) = sincos(at);
            g.conic(Frame { o: madd(f.o, f.z, r * sn), x: f.x, z: f.z }, big + r * cs, big + r * cs)
        }
        (Surf::Revolution { c, o, a }, 0) => xform::curve(g, c, &Tr::rotate(o, a, at)),
        (Surf::Extrusion { c, d }, 0) => {
            let q = eval::curve_pt(g, c, at);
            g.line(q, d)
        }
        (Surf::Nurbs(h), _) => {
            // exact iso-curve: combine control rows with the basis at `at`
            let (dirk, other) = (k, 1 - k);
            let (ko, nk) = if dirk == 0 { h.knots_u() } else { h.knots_v() };
            let kn: Vec<f64> = g.reals[ko..ko + nk].to_vec();
            let p = h.deg[dirk] as usize;
            let nn = h.n[dirk] as usize;
            let i = eval::span(&kn, nn, p, at);
            let mut b = [[0.0; eval::MAXP]; 3];
            eval::basis(&kn, i, p, at, 0, &mut b);
            let m = h.n[other] as usize;
            let nv = h.n[1] as usize;
            let cp = h.cps();
            let wo = h.weights();
            let mut pts = Vec::with_capacity(m);
            let mut ws = Vec::with_capacity(m);
            for j in 0..m {
                let mut acc = [0.0; 4];
                for r in 0..p + 1 {
                    let ii = i - p + r;
                    let idx = if dirk == 0 { ii * nv + j } else { j * nv + ii };
                    let w = if h.rational { g.reals[wo + idx] } else { 1.0 };
                    for c in 0..3 {
                        acc[c] += b[0][r] * w * g.reals[cp + 3 * idx + c];
                    }
                    acc[3] += b[0][r] * w;
                }
                pts.push([acc[0] / acc[3], acc[1] / acc[3], acc[2] / acc[3]]);
                ws.push(acc[3]);
            }
            let (ko2, nk2) = if other == 0 { h.knots_u() } else { h.knots_v() };
            let kn2: Vec<f64> = g.reals[ko2..ko2 + nk2].to_vec();
            g.nurbs_curve(h.deg[other] as u32, &pts, if h.rational { Some(&ws) } else { None }, &kn2)
        }
        _ => fail(Code::Unsupported, s, 10.0 + k as f64),
    }
}
