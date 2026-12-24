//! Stages 5 and 6: each face kept or dropped by where it lies in the other arguments, and
//! those kept sewn into solids.

use super::*;

/// A face after stage 4, and the number of the face it was.
pub(super) type Rebuilt = (S, usize);

/// Where a face lies in another argument: in its material or not, or on its boundary with the
/// same or the opposite normal.
#[derive(Clone, Copy, PartialEq)]
enum Place {
    Out,
    In,
    Same,
    Opposite,
    /// not worked out: the face is dropped whatever it is
    Any,
}
use Place::*;

/// What a face must be to be kept, against every other argument (argument 0 the object, the
/// rest tools). Of coincident faces with the same normal one is kept, the one of the lower
/// argument; those with opposite normals are inside the result and dropped.
#[derive(Clone, Copy, PartialEq)]
enum Rule {
    /// outside all others
    Fuse,
    /// inside all others
    Common,
    /// the object outside the tools, and the tools inside it (turned round)
    Cut,
    /// the object inside all tools, and the tools inside it
    Inside,
}

impl Rule {
    /// Whether a face of argument `own` may lie so in argument `k`.
    fn allows(self, own: usize, k: usize, place: Place) -> bool {
        let first_of_two = place == Same && k > own;
        match self {
            Rule::Common => place == In || first_of_two,
            Rule::Cut if own == 0 => place == Out || place == Opposite,
            Rule::Cut if k == 0 => place == In,
            Rule::Fuse | Rule::Cut => place == Out || first_of_two,
            Rule::Inside if own == 0 => place == In || place == Same,
            Rule::Inside => k != 0 || place == In,
        }
    }
}

/// An argument: its faces (they are stored argument by argument) and their box.
struct Arg {
    faces: core::ops::Range<usize>,
    bounds: [f64; 6],
}

impl Pipeline<'_> {
    pub(super) fn rebuilt_faces(&mut self, op: Op) -> R<Vec<Rebuilt>> {
        let mut out = Vec::new();
        for i in 0..self.faces.len() {
            if op != Op::Imprint || self.faces[i].owner == 0 {
                out.extend(self.rebuild(i)?.into_iter().map(|f| (f, i)));
            }
        }
        Ok(out)
    }

    fn owner(&self, face: &Rebuilt) -> usize {
        self.faces[face.1].owner as usize
    }

    /// The result of an operation from the rebuilt faces.
    pub(super) fn selected(&mut self, op: Op, faces: &[Rebuilt]) -> R<S> {
        let one = match op {
            Op::Fuse => Rule::Fuse,
            Op::Common => Rule::Common,
            Op::Cut => Rule::Cut,
            Op::Cells => return self.cells(faces),
            Op::Imprint => {
                let faces: Vec<S> = faces.iter().map(|x| x.0).collect();
                return match faces[..] {
                    _ if !self.st.explore(self.args[0], Kind::Solid).is_empty() => self.sew(faces),
                    [f] => Ok(f),
                    _ => self.st.shell(&faces),
                };
            }
            _ => return self.divided(op, faces),
        };
        let rows = self.places(faces, Some(one), self.args.len())?;
        let kept = self.kept(faces, &rows, one);
        self.sew(kept)
    }

    /// The faces a rule keeps.
    fn kept(&self, faces: &[Rebuilt], rows: &[Vec<Place>], rule: Rule) -> Vec<S> {
        let mut out = Vec::new();
        for (f, row) in faces.iter().zip(rows) {
            let own = self.owner(f);
            if (0..row.len()).all(|k| k == own || rule.allows(own, k, row[k])) {
                out.push(f.0.xor(rule == Rule::Cut && own != 0));
            }
        }
        out
    }

    /// Split and general fuse: the object's pieces inside and outside the tools; a general
    /// fuse adds the tools' pieces outside the object.
    fn divided(&mut self, op: Op, faces: &[Rebuilt]) -> R<S> {
        let rows = self.places(faces, None, self.args.len())?;
        let mut parts = alloc::vec![self.kept(faces, &rows, Rule::Inside), self.kept(faces, &rows, Rule::Cut)];
        if op == Op::General {
            let mut rest = Vec::new();
            for (f, row) in faces.iter().zip(&rows) {
                let of_object = self.owner(f) == 0;
                if if of_object { row[1..].contains(&In) } else { matches!(row[0], Out | Opposite) } {
                    rest.push(f.0.xor(of_object));
                }
            }
            parts.push(rest);
        }
        let mut out = Vec::new();
        for part in parts {
            let shape = self.sew(part)?;
            if shape.kind() == Kind::Compound { out.extend_from_slice(self.st.kids(shape)) } else { out.push(shape) }
        }
        self.st.compound(&out)
    }

    /// The object's pieces, and the tools' pieces inside it, dropping (until none is left) a
    /// tool piece with an edge no other piece uses: what remains bounds closed regions, each
    /// tool piece between two of them.
    fn cells(&mut self, faces: &[Rebuilt]) -> R<S> {
        let rows = self.places(faces, None, 1)?;
        // (piece, whether it is a tool's)
        let mut kept: Vec<(S, bool)> = Vec::new();
        for (f, row) in faces.iter().zip(&rows) {
            let tool = self.owner(f) != 0;
            if !tool || row[0] == In {
                kept.push((f.0, tool));
            }
        }
        loop {
            let faces: Vec<S> = kept.iter().map(|x| x.0).collect();
            let mut lone = alloc::vec![false; kept.len()];
            for uses in self.edge_uses(&faces).chunk_by(|a, b| a.edge == b.edge) {
                if let [u] = uses {
                    lone[u.face] = kept[u.face].1;
                }
            }
            if !lone.contains(&true) {
                break;
            }
            let mut lone = lone.into_iter();
            kept.retain(|_| lone.next() == Some(false));
        }
        let mut both = Vec::new();
        for (f, tool) in kept {
            both.push(f);
            if tool {
                both.push(f.flip());
            }
        }
        self.sew(both)
    }

    // ---------------------------------------------------------- where faces lie

    /// Where every face lies in each of the first `count` arguments (its own: Out). With a
    /// rule, a row is left off where one entry decides that the face is dropped.
    fn places(&mut self, faces: &[Rebuilt], rule: Option<Rule>, count: usize) -> R<Vec<Vec<Place>>> {
        let args = self.arguments();
        let mut regions = self.regions(faces);
        let mut out: Vec<Vec<Place>> = Vec::with_capacity(faces.len());
        for i in 0..faces.len() {
            let first = root(&mut regions, i);
            // (a region is named by its first face)
            if first == i {
                out.push(self.places_of(&faces[i], &args[..count], rule)?);
                continue;
            }
            let row = out[first].clone();
            // with a gap in the outline, faces on both its sides can hang together: a region
            // is looked at face by face then, and one that lies on both sides is not handed on
            if self.torn {
                let own = self.places_of(&faces[i], &args[..count], rule)?;
                if row.iter().zip(&own).any(|x| matches!(x, (In, Out) | (Out, In))) {
                    return fail(Code::NotClosed, faces[i].0 .0, 0.0);
                }
            }
            out.push(row);
        }
        Ok(out)
    }

    fn arguments(&self) -> Vec<Arg> {
        let mut out: Vec<Arg> = self.args.iter().map(|_| Arg { faces: usize::MAX..0, bounds: NO_BOX }).collect();
        for (i, f) in self.faces.iter().enumerate() {
            let a = &mut out[f.owner as usize];
            a.faces = a.faces.start.min(i)..i + 1;
            a.bounds = with_box(&a.bounds, &f.b3);
        }
        out
    }

    /// Faces meeting along an edge that touches no other argument (not a section, imprint or
    /// edge lying on another argument's surface) lie on the same side of every other argument:
    /// one classification serves each such region. (A face on another argument's surface has
    /// only touching edges: it stays alone.) Union-find links, each region's root its first
    /// face.
    fn regions(&self, faces: &[Rebuilt]) -> Vec<usize> {
        let mut touching = self.sections.clone();
        for inner in self.inner.iter() {
            touching.extend_from_slice(inner);
        }
        for &(slot, _) in &self.on {
            touching.extend(self.epieces[slot as usize].iter().map(|x| x.0));
        }
        for x in touching.iter_mut() {
            *x = self.pieces[*x as usize].e.idx();
        }
        crate::math::sort_by(&mut touching, |a, b| a < b);
        let shapes: Vec<S> = faces.iter().map(|x| x.0).collect();
        let mut up: Vec<usize> = (0..faces.len()).collect();
        for w in self.edge_uses(&shapes).windows(2) {
            let (a, b) = (&w[0], &w[1]);
            if a.edge == b.edge && self.owner(&faces[a.face]) == self.owner(&faces[b.face]) && touching.binary_search(&a.edge).is_err() {
                let (a, b) = (root(&mut up, a.face), root(&mut up, b.face));
                up[a.max(b)] = a.min(b);
            }
        }
        up
    }

    fn places_of(&self, face: &Rebuilt, args: &[Arg], rule: Option<Rule>) -> R<Vec<Place>> {
        let own = self.owner(face);
        let mut row = alloc::vec![Out; args.len()];
        // a face the operation left as it was has its information already
        let fresh;
        let info: &FInfo = if face.0 == self.faces[face.1].f {
            &self.faces[face.1]
        } else {
            fresh = finfo(self.st, face.0, 0, self.tol)?;
            &fresh
        };
        // the others whose box the face comes near: it lies outside the rest (farther than the
        // classification's reach: points within 10 tol of a boundary are on it)
        let reach = 10.0 * self.tol;
        let near = |k: usize| (0..3).all(|j| info.b3[j] <= args[k].bounds[j + 3] + reach && args[k].bounds[j] <= info.b3[j + 3] + reach);
        let (near, far): (Vec<usize>, Vec<usize>) = (0..args.len()).filter(|&k| k != own).partition(|&k| near(k));
        let drops = |k: usize, place: Place| rule.is_some_and(|r| !r.allows(own, k, place));
        if near.is_empty() || far.iter().any(|&k| drops(k, Out)) {
            return Ok(row);
        }
        let sample = Sample::new(self.st, info)?;
        for (n, &k) in near.iter().enumerate() {
            row[k] = self.place_in(&sample, &self.faces[args[k].faces.clone()]);
            if drops(k, row[k]) {
                for &later in &near[n + 1..] {
                    row[later] = Any;
                }
                break;
            }
        }
        Ok(row)
    }

    /// Where a sampled face lies in the argument with these faces.
    fn place_in(&self, sample: &Sample, others: &[FInfo]) -> Place {
        let (st, tol) = (&*self.st, self.tol * 10.0);
        let (place, on) = classify_in(st, others, sample.p, tol);
        // on the other's boundary: a face only touching it (along a line through the sample
        // point) is told apart from a coincident one by other interior points
        let place = if place == 2 { sample.elsewhere(st).into_iter().map(|q| classify_in(st, others, q, tol).0).find(|c| *c != 2).unwrap_or(2) } else { place };
        match place {
            0 => Out,
            1 => In,
            _ => {
                let f = &others[on];
                if dot(outward(st, f, st.g.nearest(f.s, sample.p, None).0), sample.n) > 0.0 { Same } else { Opposite }
            }
        }
    }

    // ---------------------------------------------------------- history

    /// What became of the arguments' faces in the result.
    pub(super) fn record_faces(&mut self, faces: &[Rebuilt], result: S) -> R<()> {
        if self.op == NONE {
            return Ok(());
        }
        let mut present = IdMap::new(64);
        for &f in &self.st.explore(result, Kind::Face) {
            present.insert(f.idx(), 1);
        }
        let there = |f: S| present.get(f.idx()).is_some();
        for i in 0..self.faces.len() {
            let f = self.faces[i].f;
            if there(f) {
                continue;
            }
            let tag = self.st.f[f.i()].tag;
            let mut deleted = true;
            for x in faces {
                if x.1 == i && there(x.0) {
                    deleted = false;
                    self.st.op_rec(self.op, H::Modified, tag, self.st.f[x.0.i()].tag)?;
                }
            }
            if deleted {
                self.st.op_rec(self.op, H::Deleted, tag, 0)?;
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------- 6. sewing

    /// Every use of an edge by a face, by edge and face.
    fn edge_uses(&self, faces: &[S]) -> Vec<EdgeUse> {
        // (edge << 32 | face << 1 | direction: sorted as numbers)
        let mut out: Vec<u64> = Vec::new();
        for (i, f) in faces.iter().enumerate() {
            self.st.each_use(*f, &mut |e| {
                if self.st.e[e.i()].c != NONE {
                    out.push((e.idx() as u64) << 32 | (i as u64) << 1 | (e.rev() ^ f.rev()) as u64);
                }
            });
        }
        sort_u64(&mut out);
        out.into_iter().map(|x| EdgeUse { edge: (x >> 32) as u32, face: (x as u32 >> 1) as usize, rev: x & 1 == 1 }).collect()
    }

    /// Sew faces into shells (pairing faces radially at edges used more than twice) and
    /// shells into solids. One solid, or a compound of solids.
    pub(super) fn sew(&mut self, faces: Vec<S>) -> R<S> {
        if faces.is_empty() {
            return self.nothing();
        }
        let mut up: Vec<usize> = (0..faces.len()).collect();
        for uses in self.edge_uses(&faces).chunk_by(|a, b| a.edge == b.edge) {
            let pairs = if uses.len() == 2 { alloc::vec![(0, 1)] } else { self.radial(uses, &faces) };
            for (a, b) in pairs {
                let (a, b) = (root(&mut up, uses[a].face), root(&mut up, uses[b].face));
                up[a] = b;
            }
        }
        let mut comps: Vec<(usize, Vec<S>)> = Vec::new();
        for k in 0..faces.len() {
            let r = root(&mut up, k);
            match comps.iter_mut().find(|c| c.0 == r) {
                Some(c) => c.1.push(faces[k]),
                None => comps.push((r, alloc::vec![faces[k]])),
            }
        }
        let mut outers: Vec<(S, f64)> = Vec::new();
        let mut voids: Vec<S> = Vec::new();
        for (_, fs) in comps {
            let sh = self.st.shell(&fs)?;
            let v = mass::volume_sign(self.st, sh, true)?;
            if v >= 0.0 {
                outers.push((sh, v));
            } else {
                voids.push(sh);
            }
        }
        let mut solids: Vec<Vec<S>> = outers.iter().map(|o| alloc::vec![o.0]).collect();
        for vd in voids {
            let p = {
                let f = self.st.kids(vd)[0];
                let v = self.st.explore(f, Kind::Vertex)[0];
                self.st.v[v.i()].p
            };
            // smallest outer shell containing the void
            let mut best: Option<(usize, f64)> = None;
            for (k, &(o, vol)) in outers.iter().enumerate() {
                let so = self.st.solid(&[o])?;
                if classify(self.st, so, p, self.tol)? != 0 && best.map_or(true, |b| vol < b.1) {
                    best = Some((k, vol));
                }
            }
            match best {
                Some((k, _)) => solids[k].push(vd),
                None => solids.push(alloc::vec![vd]),
            }
        }
        let mut out = Vec::new();
        for shs in solids {
            out.push(self.st.solid(&shs)?);
        }
        if out.len() == 1 { Ok(out[0]) } else { self.st.compound(&out) }
    }

    /// Pair the faces around an edge used more than twice: sort them by angle about the
    /// edge and join each face to its neighbour on its material side.
    fn radial(&self, uses: &[EdgeUse], faces: &[S]) -> Vec<(usize, usize)> {
        let e = uses[0].edge;
        let ed = self.st.e[e as usize];
        let tm = 0.5 * (ed.t[0] + ed.t[1]);
        let cd = eval::curve(&self.st.g, ed.c, tm);
        let t = unit(cd.d1, 1e-300).unwrap_or([0.0, 0.0, 1.0]);
        let x = perp(t);
        let y = cross(t, x);
        // (angle, material ahead (counter-clockwise about t), index). The direction
        // into each face is taken to a point a short way inside it (not the tangent),
        // so faces tangent along the edge are still ordered by their curvature.
        let elen = dist(eval::curve_pt(&self.st.g, ed.c, ed.t[0]), cd.p) + dist(eval::curve_pt(&self.st.g, ed.c, ed.t[1]), cd.p);
        let delta = 1e-3 * elen.max(1e-6);
        let mut a: Vec<(f64, bool, usize)> = Vec::new();
        for (k, u) in uses.iter().enumerate() {
            let f = faces[u.face];
            let s = self.st.f[f.i()].s;
            let Some(pc) = self.st.pcurve(S::new(Kind::Edge, e), s) else { continue };
            let intrinsic_rev = u.rev != f.rev();
            let c2 = used_pcurve(pc, intrinsic_rev);
            let q = eval::curve2(&self.st.g, c2, tm);
            let se = eval::surf(&self.st.g, s, q[0][0], q[0][1]);
            let mut n = unit(eval::normal(&se), 1e-300).unwrap_or(x);
            if f.rev() {
                n = scale(n, -1.0);
            }
            // material side in (u, v): left of the intrinsic traversal direction
            let d2_ = if intrinsic_rev { [-q[1][0], -q[1][1]] } else { q[1] };
            let left = [-d2_[1], d2_[0]];
            let l3 = len(add(scale(se.su, left[0]), scale(se.sv, left[1]))).max(1e-300);
            let qq = [q[0][0] + left[0] * delta / l3, q[0][1] + left[1] * delta / l3];
            let w = sub(eval::point(&self.st.g, s, qq[0], qq[1]), cd.p);
            let into = sub(w, scale(t, dot(w, t)));
            let ang = atan2(dot(into, y), dot(into, x));
            // material of the solid lies opposite to n; ahead if rotating from `into`
            // toward -n is counter-clockwise about t
            let ahead = dot(cross(into, scale(n, -1.0)), t) > 0.0;
            a.push((ang, ahead, k));
        }
        // (at one angle, as the two sides of one face: the side with the material behind
        // first, so the face before pairs with it and the side ahead with the next)
        crate::math::sort_by(&mut a, |p, q| p.0 < q.0 || (p.0 == q.0 && !p.1 && q.1));
        let m = a.len();
        let mut out = Vec::new();
        for i in 0..m {
            if a[i].1 {
                out.push((a[i].2, a[(i + 1) % m].2));
            }
        }
        out
    }
}

/// One use of an edge by a face in a list.
#[derive(Clone, Copy)]
struct EdgeUse {
    edge: u32,
    face: usize,
    /// against the edge's direction, seen with the material on the left
    rev: bool,
}


/// A face's normal, away from the material.
pub(crate) fn outward(st: &Store, f: &FInfo, uv: V2) -> V3 {
    let n = unit(eval::normal(&eval::surf(&st.g, f.s, uv[0], uv[1])), 1e-300).unwrap_or([0.0; 3]);
    scale(n, if f.f.rev() { -1.0 } else { 1.0 })
}

/// A point inside a face to classify it by, with its normal.
struct Sample<'a> {
    face: &'a FInfo,
    uv: V2,
    p: V3,
    n: V3,
}

impl<'a> Sample<'a> {
    fn new(st: &Store, face: &'a FInfo) -> R<Sample<'a>> {
        let uv = inner_point(face).ok_or(Error::new(Code::Topology, face.f.0, 0.0))?;
        Ok(Sample { face, uv, p: eval::point(&st.g, face.s, uv[0], uv[1]), n: outward(st, face, uv) })
    }

    /// Other interior points, well away from the first.
    fn elsewhere(&self, st: &Store) -> Vec<V3> {
        let all = interior_uvs(self.face);
        let apart = 0.25 * all[0].0;
        // six points off the middles, then two middles
        let mut some = which(all.len(), &mut |i| all[i].0 < 0.0);
        some.truncate(6);
        let mut middles = which(all.len(), &mut |i| i > 0 && all[i].0 > 0.0);
        middles.truncate(2);
        some.extend(middles);
        let mut out = Vec::new();
        for i in some {
            let (depth, uv) = all[i];
            if d2(uv, self.uv) > apart * apart && abs(depth) > 0.05 * all[0].0 {
                out.push(eval::point(&st.g, self.face.s, uv[0], uv[1]));
            }
        }
        out
    }
}
