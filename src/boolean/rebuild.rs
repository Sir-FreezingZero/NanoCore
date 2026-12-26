//! Stage 4: a face with new edges made again, as the faces its loops bound.

use super::*;

/// One oriented use of an edge in a face's (u, v) plane.
#[derive(Clone, Copy)]
struct Half {
    e: S,
    c2: u32,
    t: [f64; 2],
    a: V2,
    b: V2,
    va: u32,
    vb: u32,
}

impl Pipeline<'_> {
    /// pcurve of piece edge pe on surface s, computed and attached if missing. On
    /// periodic surfaces it is lifted so that its point at parameter t lands on one of
    /// the `anchors` (t, uv), preferring the lift whose midpoint lies inside the face.
    fn pc_on(&mut self, pe: S, s: u32, anchors: &[(f64, V2)], fi: usize) -> R<u32> {
        if let Some(pc) = self.st.pcurve(pe, s) {
            return Ok(pc[0]);
        }
        let mut c2 = crate::pcurve::compute(self.st, pe, s)?;
        let per = self.faces[fi].per;
        if per[0] > 0.0 || per[1] > 0.0 {
            let ed = self.st.e[pe.i()];
            let g = &self.st.g;
            let mid = eval::curve2_pt(g, c2, 0.5 * (ed.t[0] + ed.t[1]));
            let fi_ = &self.faces[fi];
            let inside = |sh: V2| {
                let m = [mid[0] + sh[0], mid[1] + sh[1]];
                m[0] >= fi_.uvb[0] - 1e-9 && m[0] <= fi_.uvb[1] + 1e-9 && m[1] >= fi_.uvb[2] - 1e-9 && m[1] <= fi_.uvb[3] + 1e-9 && mass::inside_uv(&fi_.loops, m)
            };
            let mut cands: Vec<V2> = anchors.iter().map(|&(t, at)| whole_periods(per, eval::curve2_pt(g, c2, t), at)).collect();
            let b = fi_.uvb;
            cands.push(whole_periods(per, mid, [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])]));
            let sh = cands.iter().copied().find(|&sh| inside(sh)).unwrap_or(cands[0]);
            c2 = crate::pcurve::shifted(&mut self.st.g, c2, sh)?;
        }
        self.st.add_pcurve(pe, s, [c2, NONE])?;
        Ok(c2)
    }

    /// pcurve of edge pe on surface s for one use (reversed or not) whose point at
    /// parameter t must be at uv `at`. A second use at another lift (a seam) gets the
    /// edge's second pcurve.
    fn pc_lift(&mut self, pe: S, s: u32, t: f64, at: V2, reversed: bool, fi: usize) -> R<u32> {
        let per = self.faces[fi].per;
        // the lift this use takes: the one starting where the use starts. Lifts differ by
        // whole periods, so it is the one within half a period of `at` in each periodic
        // parameter (in the others it is the same curve)
        let same_lift = |g: &crate::geom::Geo, c: u32| {
            let q = eval::curve2_pt(g, c, t);
            (0..2).all(|k| !(per[k] > 0.0) || abs(q[k] - at[k]) < 0.5 * per[k])
        };
        let lifted = |st: &mut Store, c: u32| {
            let by = whole_periods(per, eval::curve2_pt(&st.g, c, t), at);
            crate::pcurve::shifted(&mut st.g, c, by)
        };
        if let Some(pc) = self.st.pcurve(pe, s) {
            for c in pc {
                if c != NONE && same_lift(&self.st.g, c) {
                    return Ok(c);
                }
            }
            // a second lift makes the pair; where both are taken and neither starts here, this
            // is a third
            let c2 = lifted(self.st, pc[0])?;
            if pc[1] == NONE {
                self.st.set_pcurve(pe, s, if reversed { [pc[0], c2] } else { [c2, pc[0]] });
            }
            return Ok(c2);
        }
        // the first lift: the one starting where this use starts (a boundary use's start
        // is known; no inside test, which is ambiguous for a piece along the old face's
        // own seam boundary)
        let c = crate::pcurve::compute(self.st, pe, s)?;
        let c = lifted(self.st, c)?;
        self.st.add_pcurve(pe, s, [c, NONE])?;
        Ok(c)
    }

    /// When piece edge pe (pcurve c2 on face fi's surface) runs along a seam iso-line of
    /// a periodic parameter k and the face spans that whole period: (k, the iso value at
    /// the face's lower end of the period, at its upper end).
    fn on_seam_iso(&self, fi: usize, pe: S, c2: u32) -> Option<(usize, f64, f64)> {
        let fi_ = &self.faces[fi];
        let ed = self.st.e[pe.i()];
        let g = &self.st.g;
        for k in 0..2 {
            let p = fi_.per[k];
            let (lo, hi) = if k == 0 { (fi_.uvb[0], fi_.uvb[1]) } else { (fi_.uvb[2], fi_.uvb[3]) };
            if !(p > 0.0) || hi - lo < p * (1.0 - 1e-12) {
                continue;
            }
            // within the edge's tolerance in space of the iso-line at every sample
            let near = |q: V2, iso: f64| {
                let sd = eval::surf(g, fi_.s, q[0], q[1]);
                abs(q[k] - iso) * len(if k == 0 { sd.su } else { sd.sv }) <= self.tol + ed.tol
            };
            let qm = eval::curve2_pt(g, c2, 0.5 * (ed.t[0] + ed.t[1]));
            if !(0..=8).all(|i| near(eval::curve2_pt(g, c2, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0), qm[k])) {
                return None;
            }
            // at the seam (the face's period boundary), within the tolerance in space
            // (measured at the middle: an end may be a pole, where every u is the point)
            let l = lo + p * round((qm[k] - lo) / p);
            if !near(qm, l) {
                return None;
            }
            // the seam's two lifts bounding the face's period
            let (a, b) = if (l - lo).abs() <= (l - hi).abs() { (l, l + p) } else { (l - p, l) };
            if (a - lo).abs() * 1e9 > p || (b - hi).abs() * 1e9 > p {
                return None;
            }
            return Some((k, a, b));
        }
        None
    }

    fn half(&self, e: S, c2: u32, t: [f64; 2], va: u32, vb: u32) -> Half {
        let a = eval::curve2_pt(&self.st.g, c2, t[0]);
        let b = eval::curve2_pt(&self.st.g, c2, t[1]);
        Half { e, c2, t, a, b, va, vb }
    }

    /// The rebuilt faces of face `fi` (or the face itself if nothing changed).
    pub(super) fn rebuild(&mut self, fi: usize) -> R<Vec<S>> {
        let f = self.faces[fi].f;
        let s = self.faces[fi].s;
        let uses = mass::uses(self.st, f)?;
        let mut hs: Vec<Half> = Vec::new();
        let mut changed = false;
        let mut bnd: Vec<u32> = Vec::new(); // piece edges on the boundary
        for u in &uses {
            let r = u.e.rev();
            let slot = self.slot(u.e);
            if slot == NONE {
                return fail(Code::Internal, u.e.0, 0.0);
            }
            let mut ps = self.epieces[slot as usize].clone();
            if ps.len() != 1 || self.pieces[ps[0].0 as usize].e.idx() != u.e.idx() {
                changed = true;
            }
            if r {
                ps.reverse();
            }
            for (pid, same, ota, otb) in ps {
                let pc = self.pieces[pid as usize];
                let ped = self.st.e[pc.e.i()];
                // direction of travel along the piece edge
                let fwd = same != r;
                let (va, vb) = if fwd { (ped.v[0], ped.v[1]) } else { (ped.v[1], ped.v[0]) };
                let tt = if fwd { ped.t } else { [ped.t[1], ped.t[0]] };
                let c2 = if pc.src == u.e.idx() {
                    // same parameter as the original: the original's 2D curve
                    u.c2
                } else {
                    // a merged edge: its own pcurve, lifted so that it starts where the
                    // original's use starts (the original's parameter at that end)
                    // (matched at the piece's middle: an end may be a pole, where u is
                    // arbitrary; the old edge's parameter there by projection)
                    let tm = 0.5 * (tt[0] + tt[1]);
                    let pm = eval::curve_pt(&self.st.g, ped.c, tm);
                    let oc = self.st.e[u.e.i()].c;
                    let (lo, hi) = (min(ota, otb), max(ota, otb));
                    let to = if oc != NONE { eval::project_curve(&self.st.g, oc, lo, hi, pm).0 } else { 0.5 * (ota + otb) };
                    let at = eval::curve2_pt(&self.st.g, u.c2, to);
                    self.pc_lift(pc.e, s, tm, at, !fwd, fi)?
                };
                bnd.push(pc.e.idx());
                hs.push(self.half(if fwd { pc.e } else { pc.e.flip() }, c2, tt, va, vb));
            }
        }
        let mut inner = self.inner[fi].clone();
        inner.retain(|p| !bnd.contains(&self.pieces[*p as usize].e.idx()));
        if !changed && inner.is_empty() {
            return Ok(alloc::vec![f]);
        }
        let nb = hs.len();
        for pid in inner {
            let pc = self.pieces[pid as usize];
            let ed = self.st.e[pc.e.i()];
            // anchor at a boundary node of the start vertex, if any
            let mut anchors: Vec<(f64, V2)> = Vec::new();
            for h in &hs[..nb] {
                if let Some(end) = (0..2).find(|&end| h.va == ed.v[end]) {
                    anchors.push((ed.t[end], h.a));
                }
            }
            let c2 = self.pc_on(pc.e, s, &anchors, fi)?;
            // a piece along a seam of a face that wraps the whole period is a seam for it:
            // the face lies on both sides, one half-edge at each lift, each with the face
            // on its left (going +v at the upper u lift, -v at the lower; for a seam in v,
            // -u at the upper v lift, +u at the lower)
            let (mut forth, mut back) = (c2, c2);
            if let Some((k, lo, hi)) = self.on_seam_iso(fi, pc.e, c2) {
                let (a, b) = (eval::curve2_pt(&self.st.g, c2, ed.t[0]), eval::curve2_pt(&self.st.g, c2, ed.t[1]));
                let x = eval::curve2_pt(&self.st.g, c2, 0.5 * (ed.t[0] + ed.t[1]))[k];
                let shift = |to: f64| if k == 0 { [to - x, 0.0] } else { [0.0, to - x] };
                // the forward half's run along the seam
                let up = if k == 0 { b[1] > a[1] } else { b[0] < a[0] };
                let (cf, cb) = if up { (hi, lo) } else { (lo, hi) };
                forth = crate::pcurve::shifted(&mut self.st.g, c2, shift(cf))?;
                back = crate::pcurve::shifted(&mut self.st.g, c2, shift(cb))?;
            }
            hs.push(self.half(pc.e, forth, ed.t, ed.v[0], ed.v[1]));
            hs.push(self.half(pc.e.flip(), back, [ed.t[1], ed.t[0]], ed.v[1], ed.v[0]));
        }
        self.split_poles(&mut hs, nb, s)?;
        self.loops(fi, hs)
    }

    /// Internal half-edges ending on a pole (inside a degenerate boundary edge's 2D
    /// span) split that degenerate edge there.
    fn split_poles(&mut self, hs: &mut Vec<Half>, mut nb: usize, s: u32) -> R<()> {
        let mut ends: Vec<(u32, V2)> = Vec::new();
        for h in &hs[nb..] {
            ends.push((h.va, h.a));
            ends.push((h.vb, h.b));
        }
        for (v, p) in ends {
            if hs[..nb].iter().any(|h| h.va == v && d2(h.a, p) < 1e-14) {
                continue;
            }
            let Some(k) = (0..nb).find(|&k| {
                let h = hs[k];
                self.st.e[h.e.i()].c == NONE && h.va == v && {
                    // p on the straight 2D segment a-b
                    let (ab, ap) = ([h.b[0] - h.a[0], h.b[1] - h.a[1]], [p[0] - h.a[0], p[1] - h.a[1]]);
                    let l2 = ab[0] * ab[0] + ab[1] * ab[1];
                    let x = (ab[0] * ap[0] + ab[1] * ap[1]) / l2.max(1e-300);
                    x > 1e-9 && x < 1.0 - 1e-9 && abs(ab[0] * ap[1] - ab[1] * ap[0]) / sqrt(l2.max(1e-300)) < 1e-7
                }
            }) else { continue };
            let h = hs[k];
            // 2D parameter on the degenerate edge's pcurve at p
            let x = {
                let (ab, ap) = ([h.b[0] - h.a[0], h.b[1] - h.a[1]], [p[0] - h.a[0], p[1] - h.a[1]]);
                (ab[0] * ap[0] + ab[1] * ap[1]) / (ab[0] * ab[0] + ab[1] * ab[1])
            };
            let tm = h.t[0] + (h.t[1] - h.t[0]) * x;
            let vs = S::new(Kind::Vertex, v);
            let (lo, hi) = (min(h.t[0], tm), max(h.t[0], tm));
            let (lo2, hi2) = (min(tm, h.t[1]), max(tm, h.t[1]));
            let e1 = self.st.edge(NONE, lo, hi, vs, vs, 0.0)?;
            let e2 = self.st.edge(NONE, lo2, hi2, vs, vs, 0.0)?;
            self.st.add_pcurve(e1, s, [h.c2, NONE])?;
            self.st.add_pcurve(e2, s, [h.c2, NONE])?;
            let r = h.t[0] > h.t[1];
            hs[k] = self.half(e1.xor(r), h.c2, [h.t[0], tm], v, v);
            hs.insert(k + 1, self.half(e2.xor(r), h.c2, [tm, h.t[1]], v, v));
            nb += 1;
        }
        Ok(())
    }

    /// The faces bounded by the loops of a face's half-edges.
    fn loops(&mut self, fi: usize, halves: Vec<Half>) -> R<Vec<S>> {
        let (f, b) = (self.faces[fi].f, self.faces[fi].uvb);
        let (halves, slits) = without_slits(halves, b);
        // the outline two solids cut out of each other is closed: where a crossing ends inside
        // a face, a part of it may not have been found
        self.torn |= slits.iter().any(|e| self.crossings.contains(e));
        let graph = Graph::new(self.st, &self.faces[fi], &halves, self.tol);
        let loops = graph.loops();
        let lines: Vec<Vec<V2>> = loops.iter().map(|l| graph.polygon(l)).collect();
        let fd = self.st.f[f.i()];
        let mut out = Vec::new();
        for face in nested(&lines, 1e-12 * ((b[1] - b[0]) * (b[3] - b[2])).max(1e-300)) {
            let mut wires = Vec::new();
            for l in face {
                let edges: Vec<S> = loops[l].iter().map(|&k| halves[k].e).collect();
                wires.push(self.st.wire(&edges)?);
            }
            out.push(self.st.face(fd.s, &wires, fd.tol)?.xor(f.rev()));
        }
        if out.is_empty() { fail(Code::Topology, f.0, (halves.len() * 1000 + loops.len()) as f64) } else { Ok(out) }
    }
}

/// Half-edges less dangling slits: an edge lying in the face in both directions along the same
/// 2D path (a tangent contact line that ends inside the face) bounds nothing here; pruned from
/// its free end, repeatedly. (A seam has its two uses at different u.) Also the edges pruned.
fn without_slits(mut halves: Vec<Half>, b: [f64; 4]) -> (Vec<Half>, Vec<u32>) {
    let mut pruned = Vec::new();
    let cap = [1e-6 * (b[1] - b[0]).max(1e-9), 1e-6 * (b[3] - b[2]).max(1e-9)];
    let near = |x: V2, y: V2| abs(x[0] - y[0]) <= cap[0] && abs(x[1] - y[1]) <= cap[1];
    // how many half-edges end at each vertex
    let mut ends = IdMap::new(halves.len());
    for v in halves.iter().flat_map(|h| [h.va, h.vb]) {
        ends.set(v, ends.get(v).unwrap_or(0) + 1);
    }
    loop {
        let before = halves.len();
        let mut i = 0;
        while i < halves.len() {
            let x = &halves[i];
            let free = [x.va, x.vb].iter().any(|v| ends.get(*v) == Some(2));
            let back = |y: &Half| x.e.idx() == y.e.idx() && x.va == y.vb && x.vb == y.va && near(x.a, y.b) && near(x.b, y.a);
            let twin = if free && x.va != x.vb { (i + 1..halves.len()).find(|&j| back(&halves[j])) } else { None };
            let Some(j) = twin else {
                i += 1;
                continue;
            };
            for v in [x.va, x.vb] {
                ends.set(v, ends.get(v).unwrap_or(2) - 2);
            }
            pruned.push(halves.remove(j).e.idx());
            halves.remove(i);
        }
        if halves.len() == before {
            return (halves, pruned);
        }
    }
}

/// The half-edges around a face, meeting in nodes: the same vertex at the same place in (u, v).
struct Graph<'a> {
    st: &'a Store,
    halves: &'a [Half],
    tol: f64,
    /// per half: the tolerance of its start vertex mapped to (u, v)
    reach: Vec<V2>,
}

impl<'a> Graph<'a> {
    fn new(st: &'a Store, face: &FInfo, halves: &'a [Half], tol: f64) -> Graph<'a> {
        let b = face.uvb;
        // (never so far that two sides of the face, at one vertex of a seam, are one place)
        let cap = [0.05 * (b[1] - b[0]).max(1e-9), 0.05 * (b[3] - b[2]).max(1e-9)];
        let reach = halves.iter().map(|h| {
            let e = eval::surf(&st.g, face.s, h.a[0], h.a[1]);
            let vtol = st.v[h.va as usize].tol.max(tol);
            let of = |speed: f64, cap: f64| if speed > 1e-9 { min(vtol / speed, cap) } else { 1e-9 };
            [of(len(e.su), cap[0]), of(len(e.sv), cap[1])]
        });
        Graph { st, halves, tol, reach: reach.collect() }
    }

    /// Whether half c starts at the node half h ends in.
    fn follows(&self, h: &Half, c: usize) -> bool {
        let x = &self.halves[c];
        let near = |k: usize| abs(x.a[k] - h.b[k]) <= self.reach[c][k] * 2.0 + 1e-12 * (1.0 + abs(x.a[k]));
        x.va == h.vb && near(0) && near(1)
    }

    /// The closed loops, each taking the smallest clockwise turn at every node.
    fn loops(&self) -> Vec<Vec<usize>> {
        let mut used = alloc::vec![false; self.halves.len()];
        let mut out = Vec::new();
        for first in 0..self.halves.len() {
            if used[first] {
                continue;
            }
            used[first] = true;
            let mut one = alloc::vec![first];
            while let Some(next) = self.next(one[one.len() - 1]) {
                if next == first {
                    out.push(one);
                    break;
                }
                if used[next] {
                    break;
                }
                used[next] = true;
                one.push(next);
            }
        }
        out
    }

    /// The half to go on with after another.
    fn next(&self, at: usize) -> Option<usize> {
        let h = &self.halves[at];
        let twin = |x: &Half| x.e == h.e.flip() && x.c2 == h.c2 && self.halves.len() > 1;
        let ways = which(self.halves.len(), &mut |c| self.follows(h, c) && !twin(&self.halves[c]));
        if ways.len() < 2 {
            return ways.first().copied();
        }
        // The turn from the arrival to each departure, clockwise, ordered where the curves are
        // told apart: they (and the arrival) are compared where they leave a disc around the
        // node grown until every two exits are more than their tolerances apart (curves
        // meeting tangentially, or fitted ones that run within their tolerance of each other
        // near the node, part further out); curves that never part are the same within
        // tolerance.
        let mut unit_ = [1e-300f64; 2];
        let mut etol = self.st.e[h.e.i()].tol;
        for &c in &ways {
            unit_ = [unit_[0].max(self.reach[c][0]), unit_[1].max(self.reach[c][1])];
            etol = etol.max(self.st.e[self.halves[c].e.i()].tol);
        }
        let disc = Disc { g: &self.st.g, centre: h.b, unit: unit_ };
        // (its unit is the vertex's tolerance; the curves' own tolerances in it)
        let apart = 2.0 * (1.0 + etol / self.st.v[h.vb as usize].tol.max(self.tol)) + 2.0;
        let mut radius = apart;
        let exits = loop {
            let mut exits = alloc::vec![disc.exit(h.c2, [h.t[1], h.t[0]], radius)];
            for &c in &ways {
                exits.push(disc.exit(self.halves[c].c2, self.halves[c].t, radius));
            }
            let together = |i: usize, j: usize| disc.distance(exits[i].0, exits[j].0) <= apart && !(exits[i].1 && exits[j].1);
            if radius > 1e300 || !(0..exits.len()).any(|i| (i + 1..exits.len()).any(|j| together(i, j))) {
                break exits;
            }
            radius *= 2.0;
        };
        let back = disc.angle(exits[0].0);
        let turn = |k: usize| {
            let t = eval::rem(back - disc.angle(exits[k + 1].0), TAU);
            if t <= 0.0 { TAU } else { t }
        };
        let least = (0..ways.len()).fold(0, |b, k| if turn(k) < turn(b) { k } else { b });
        Some(ways[least])
    }

    /// A loop as a polygon fine enough to tell nested loops apart: arcs by angle (a whole
    /// circle in 8 chords is an octagon whose sides cut 8% of its radius away).
    fn polygon(&self, l: &[usize]) -> Vec<V2> {
        let mut out = Vec::new();
        for &k in l {
            let h = &self.halves[k];
            let n = match &self.st.g.curves2[h.c2 as usize] {
                Curve2::Line { .. } => 1,
                Curve2::Conic { .. } => (ceil(abs(h.t[1] - h.t[0]) / (TAU / 128.0)) as usize).clamp(8, 256),
                Curve2::Nurbs(_) => 32,
            };
            for i in 0..n {
                out.push(eval::curve2_pt(&self.st.g, h.c2, h.t[0] + (h.t[1] - h.t[0]) * i as f64 / n as f64));
            }
        }
        out
    }
}

/// Discs around a node, their radius in units of its tolerance in each parameter direction.
struct Disc<'a> {
    g: &'a Geo,
    centre: V2,
    unit: V2,
}

impl Disc<'_> {
    fn distance(&self, p: V2, q: V2) -> f64 {
        let (x, y) = ((p[0] - q[0]) / self.unit[0], (p[1] - q[1]) / self.unit[1]);
        sqrt(x * x + y * y)
    }

    fn angle(&self, p: V2) -> f64 {
        atan2((p[1] - self.centre[1]) / self.unit[1], (p[0] - self.centre[0]) / self.unit[0])
    }

    /// Where a curve starting at the node (over t[0] to t[1]) leaves the disc, and whether it
    /// ends inside it.
    fn exit(&self, c2: u32, t: [f64; 2], radius: f64) -> (V2, bool) {
        let at = |t: f64| eval::curve2_pt(self.g, c2, t);
        let out = |t: f64| self.distance(at(t), self.centre) - radius;
        // outward in doubling steps from the node, starting a few halvings inside where the
        // curve's speed there says it leaves the disc, and further in while that is outside
        let place = |halvings: usize| t[0] + (t[1] - t[0]) * f64::from_bits((1023 - halvings as u64) << 52);
        let d = eval::curve2(self.g, c2, t[0])[1];
        let speed = self.distance(d, [0.0; 2]) * abs(t[1] - t[0]);
        let mut halvings = 52usize;
        if speed > 0.0 && speed.is_finite() {
            halvings = (0..52).find(|&k| f64::from_bits((1023 - k as u64) << 52) <= radius / speed / 8.0).unwrap_or(52);
        }
        let mut inside = (t[0], out(t[0]));
        while halvings < 52 {
            let x = (place(halvings), out(place(halvings)));
            if x.1 < 0.0 {
                inside = x;
                break;
            }
            halvings += 1;
        }
        for k in (0..if halvings < 52 { halvings } else { 53 }).rev() {
            let x = (place(k), out(place(k)));
            if x.1 >= 0.0 {
                return (at(crossing(&out, inside, x, 1e-15 * abs(t[1] - t[0]))), false);
            }
            inside = x;
        }
        (at(t[1]), true)
    }
}

/// The root of f between a place where it is negative and one where it is not, on the latter's
/// side: by regula falsi (Illinois: the end kept twice has its value halved), the bracket kept.
fn crossing(f: &dyn Fn(f64) -> f64, mut lo: (f64, f64), mut hi: (f64, f64), least: f64) -> f64 {
    let mut kept = 0i8;
    for _ in 0..100 {
        let middle = 0.5 * (lo.0 + hi.0);
        let m = if lo.1 < 0.0 && hi.1 > 0.0 { (lo.0 * hi.1 - hi.0 * lo.1) / (hi.1 - lo.1) } else { middle };
        let m = if m > lo.0.min(hi.0) && m < lo.0.max(hi.0) { m } else { middle };
        if m == lo.0 || m == hi.0 {
            break;
        }
        let x = f(m);
        if x >= 0.0 {
            hi = (m, x);
            if kept == 1 {
                lo.1 *= 0.5;
            }
            kept = 1;
        } else {
            lo = (m, x);
            if kept == -1 {
                hi.1 *= 0.5;
            }
            kept = -1;
        }
        if hi.1 == 0.0 || abs(hi.0 - lo.0) <= least {
            break;
        }
    }
    hi.0
}

/// Loops grouped into faces: each counter-clockwise one with the clockwise ones it holds and
/// no smaller one does.
pub(crate) fn nested(lines: &[Vec<V2>], tiny: f64) -> Vec<Vec<usize>> {
    let areas: Vec<f64> = lines.iter().map(|l| crate::valid::area2(l)).collect();
    let mut faces: Vec<Vec<usize>> = which(lines.len(), &mut |i| areas[i] > tiny).into_iter().map(|i| alloc::vec![i]).collect();
    for i in 0..lines.len() {
        if !(areas[i] < -tiny) {
            continue;
        }
        // a point just on the material side (left) of the hole's longest segment, measured in
        // the hole's own extents (u and v can be an angle and a length)
        let l = &lines[i];
        let size = [0, 1].map(|k| {
            let (lo, hi) = l.iter().fold((INF, -INF), |r, p| (min(r.0, p[k]), max(r.1, p[k])));
            hi - lo
        });
        let across = |k: usize| {
            let (p, q) = (l[k], l[(k + 1) % l.len()]);
            [(q[0] - p[0]) / size[0], (q[1] - p[1]) / size[1]]
        };
        let long = |k: usize| d2(across(k), [0.0; 2]);
        let k = (0..l.len()).fold(0, |b, k| if long(k) >= long(b) { k } else { b });
        let (p, q, d) = (l[k], l[(k + 1) % l.len()], across(k));
        let probe = [0.5 * (p[0] + q[0]) - d[1] * 1e-4 * size[0], 0.5 * (p[1] + q[1]) + d[0] * 1e-4 * size[1]];
        let holds = |o: usize| mass::inside_uv(core::slice::from_ref(&lines[o]), probe);
        let mut best: Option<usize> = None;
        for (n, face) in faces.iter().enumerate() {
            if holds(face[0]) && best.map_or(true, |b| areas[face[0]] < areas[faces[b][0]]) {
                best = Some(n);
            }
        }
        if let Some(n) = best {
            faces[n].push(i);
        }
    }
    faces
}
