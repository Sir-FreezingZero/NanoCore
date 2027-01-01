//! Topology data model and the kernel store.
//!
//! Entities live in append-only arenas and are immutable once created, so a result
//! body can share every unchanged entity with its inputs (structural sharing) and
//! inputs are never mutated (non-destructive operations). Shapes are referenced by
//! `S`, a packed u32: kind (3 bits) | reversed (1 bit) | index (28 bits).
//! Orientation lives in the reference, as in OCCT: the same face can be used forward
//! in one shell and reversed in another. Child lists are ranges in one packed `refs`
//! array.
//!
//! Hierarchy: Compound > Solid > Shell > Face > Wire > Edge > Vertex.
//! A face's first wire is its outer boundary. A pcurve (2D curve of an edge on a
//! surface) is stored per (edge, surface) in a small linked table, like OCCT's
//! curve-on-surface representations; seam edges carry two pcurves.

use crate::err::{fail, Code, Error, R, NONE};
use crate::geom::Geo;
use crate::lineage::{HRec, OpRec};
use crate::math::V3;
use crate::tol::Tol;
use alloc::vec::Vec;

#[repr(u8)]
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Vertex = 0,
    Edge = 1,
    Wire = 2,
    Face = 3,
    Shell = 4,
    Solid = 5,
    Compound = 6,
}
pub const KINDS: [Kind; 7] = [Kind::Vertex, Kind::Edge, Kind::Wire, Kind::Face, Kind::Shell, Kind::Solid, Kind::Compound];

const REV: u32 = 0x1000_0000;
const IDX: u32 = 0x0fff_ffff;
pub const MAX_ENTITIES: usize = IDX as usize;

/// Oriented shape reference.
#[derive(Clone, Copy, PartialEq, Eq, Debug, PartialOrd, Ord)]
pub struct S(pub u32);

impl S {
    pub const NONE: S = S(u32::MAX);
    #[inline]
    pub fn new(k: Kind, i: u32) -> S {
        S(((k as u32) << 29) | (i & IDX))
    }
    #[inline]
    pub fn kind_raw(self) -> u32 {
        self.0 >> 29
    }
    #[inline]
    pub fn kind(self) -> Kind {
        KINDS[(self.0 >> 29) as usize % 7]
    }
    #[inline]
    pub fn idx(self) -> u32 {
        self.0 & IDX
    }
    #[inline]
    pub fn i(self) -> usize {
        (self.0 & IDX) as usize
    }
    #[inline]
    pub fn rev(self) -> bool {
        self.0 & REV != 0
    }
    #[inline]
    pub fn flip(self) -> S {
        S(self.0 ^ REV)
    }
    #[inline]
    pub fn fwd(self) -> S {
        S(self.0 & !REV)
    }
    /// Compose orientation: self as seen through a parent with orientation `r`.
    #[inline]
    pub fn xor(self, r: bool) -> S {
        if r { self.flip() } else { self }
    }
}

/// Whether a list has x in it, whichever way used.
pub fn holds(list: &[S], x: S) -> bool {
    list.iter().any(|y| y.idx() == x.idx())
}

/// The numbers of the shapes in a list.
pub fn ids(list: &[S]) -> Vec<u32> {
    list.iter().map(|x| x.idx()).collect()
}

/// Those of a list that pass a test.
pub fn only(list: &[S], keep: &dyn Fn(S) -> bool) -> Vec<S> {
    let mut out = Vec::new();
    for x in list {
        if keep(*x) {
            out.push(*x);
        }
    }
    out
}

/// The shapes of a list turned over.
pub fn flipped(list: &[S]) -> Vec<S> {
    list.iter().map(|x| x.flip()).collect()
}

/// A run of edge uses gone through the other way.
pub fn backwards(run: &[S]) -> Vec<S> {
    let mut out = flipped(run);
    out.reverse();
    out
}

/// The pcurve of an edge for a use of it that goes (or not) against its direction in the face:
/// a seam has two.
pub fn used_pcurve(pc: [u32; 2], back: bool) -> u32 {
    if back && pc[1] != NONE { pc[1] } else { pc[0] }
}

#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct Rng {
    pub off: u32,
    pub n: u32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Vertex {
    pub p: V3,
    pub tol: f64,
    pub tag: u32,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    /// 3D curve index, NONE for a degenerate edge (e.g. at a sphere pole)
    pub c: u32,
    /// parameter range on the curve, t[0] < t[1]
    pub t: [f64; 2],
    /// start and end vertex indices (equal for a closed edge)
    pub v: [u32; 2],
    pub tol: f64,
    pub tag: u32,
    /// head of this edge's pcurve list in `Store::pc`, NONE if empty
    pub pc: u32,
}
/// pcurve of an edge on surface `s`; c[1] is the second pcurve of a seam edge (else NONE).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pc {
    pub s: u32,
    pub c: [u32; 2],
    pub next: u32,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Face {
    pub s: u32,
    pub k: Rng,
    pub tol: f64,
    pub tag: u32,
}

#[derive(Clone, Debug, Default)]
pub struct Store {
    pub tol: Tol,
    pub g: Geo,
    pub v: Tab<Vertex>,
    pub e: Tab<Edge>,
    pub pc: Tab<Pc>,
    /// wires, shells, solids, compounds: child ranges in `refs`
    pub w: Tab<Rng>,
    pub f: Tab<Face>,
    pub sh: Vec<Rng>,
    pub so: Vec<Rng>,
    pub co: Vec<Rng>,
    pub refs: Tab<S>,
    pub next_tag: u32,
    pub hist: Vec<HRec>,
    pub ops: Vec<OpRec>,
    pub bytes: Vec<u8>,
    /// states undone by `undo`, newest last (cleared by the next operation)
    pub redo: Vec<Tail>,
    /// names and colours of shapes (latest entry wins)
    pub attrs: Vec<Attr>,
    /// tolerances changed: (edge or vertex, what it was), and how many vertices and edges
    /// there were at the latest mark
    pub tlog: Vec<(S, f64)>,
    pub marked: core::cell::Cell<[u32; 2]>,
    /// boxes and integrals worked out so far (see `mass`)
    pub known: core::cell::RefCell<Known>,
}

/// What was worked out about edges and faces, by number, None where not known yet. It is of the
/// exact geometry, which never changes once made, so it holds until the edge or face is taken
/// away. (An operation leaves most of a body's faces as they are.)
#[derive(Clone, Debug, Default)]
pub struct Known {
    pub edge_boxes: Vec<Option<crate::math::Box3>>,
    pub face_boxes: Vec<Option<crate::math::Box3>>,
    /// the integrals over a face, and the point they were taken about
    pub sums: Vec<Option<(V3, crate::mass::Acc)>>,
    /// the shape last asked about, and the point its integrals are taken about
    pub about: Option<(S, V3)>,
}

impl Known {
    /// Notes x as number i of a list for things of which there are n.
    pub fn note<T: Clone>(list: &mut Vec<Option<T>>, n: usize, i: usize, x: T) {
        if list.len() <= i {
            list.resize(n, None);
        }
        list[i] = Some(x);
    }
}

/// Everything an `undo` removed, so `redo` can put it back exactly.
#[derive(Clone, Debug, Default)]
pub struct Tail {
    at: [u32; NM],
    attrs: Vec<Attr>,
    v: Vec<Vertex>,
    e: Vec<Edge>,
    pc: Vec<Pc>,
    w: Vec<Rng>,
    f: Vec<Face>,
    sh: Vec<Rng>,
    so: Vec<Rng>,
    co: Vec<Rng>,
    refs: Vec<S>,
    curves: Vec<crate::geom::Curve>,
    curves2: Vec<crate::geom::Curve2>,
    surfs: Vec<crate::geom::Surf>,
    reals: Vec<f64>,
    hist: Vec<HRec>,
    ops: Vec<OpRec>,
    bytes: Vec<u8>,
    /// tolerances of older edges and vertices before the undo
    tols: Vec<(S, f64)>,
    /// pcurve list heads of older edges before the undo
    heads: Vec<(u32, u32)>,
}

impl Default for Tol {
    fn default() -> Tol {
        Tol::DEFAULT
    }
}

/// Snapshot of arena lengths; `rollback` returns the store to it (kernel undo).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Mark([u32; NM]);
const NM: usize = 18;

/// A user attribute of a shape: a name (bytes in `Store::bytes`) or an RGBA colour.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Attr {
    /// forward shape reference
    pub s: u32,
    /// 0 name, 1 colour
    pub kind: u8,
    pub name: Rng,
    pub rgba: [f32; 4],
}

/// Result of a topological check.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Report {
    pub free_edges: u32,
    pub nonmanifold_edges: u32,
    pub bad_orientation: u32,
    pub open_wires: u32,
    pub bad_tolerance: u32,
    pub bad_refs: u32,
    /// vertices off their edge's curve ends, beyond tolerance
    pub bad_vertices: u32,
    /// pcurves missing or not matching the 3D curve within tolerance
    pub bad_pcurves: u32,
    /// face loops with the wrong orientation in (u,v)
    pub bad_loops: u32,
    /// wires crossing themselves or each other in a face's (u,v) plane
    pub self_intersections: u32,
    /// edges shorter than their tolerance (not degenerate by construction)
    pub small_edges: u32,
    /// closed solids whose shells enclose a negative volume (inside out)
    pub inside_out: u32,
    /// first problem found (code Ok when none)
    pub first: Option<Error>,
}
impl Report {
    pub fn ok(&self) -> bool {
        self.first.is_none()
    }
    pub fn note(&mut self, c: Code, ent: u32, info: f64) {
        if self.first.is_none() {
            self.first = Some(Error::new(c, ent, info));
        }
    }
}

/// Euler-Poincare data: V - E + F - (L - F) = 2 (S - G). Degenerate edges excluded.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Euler {
    pub v: i64,
    pub e: i64,
    pub f: i64,
    pub l: i64,
    pub s: i64,
    /// genus, if the formula yields an integer
    pub genus: Option<i64>,
}

impl Store {
    pub fn new() -> Store {
        Store::default()
    }

    pub fn count(&self, k: Kind) -> usize {
        match k {
            Kind::Vertex => self.v.len(),
            Kind::Edge => self.e.len(),
            Kind::Wire => self.w.len(),
            Kind::Face => self.f.len(),
            Kind::Shell => self.sh.len(),
            Kind::Solid => self.so.len(),
            Kind::Compound => self.co.len(),
        }
    }

    /// Valid live reference (of kind `k` when given).
    pub fn chk(&self, s: S, k: Option<Kind>) -> R<()> {
        if s.kind_raw() > 6 || s.i() >= self.count(s.kind()) {
            return fail(Code::InvalidHandle, s.0, 0.0);
        }
        if let Some(k) = k {
            if s.kind() != k {
                return fail(Code::WrongKind, s.0, k as u32 as f64);
            }
        }
        Ok(())
    }

    /// Child references of a container shape (empty for vertices and edges).
    pub fn kids(&self, s: S) -> &[S] {
        let r = match s.kind() {
            Kind::Wire => self.w[s.i()],
            Kind::Face => self.f[s.i()].k,
            Kind::Shell => self.sh[s.i()],
            Kind::Solid => self.so[s.i()],
            Kind::Compound => self.co[s.i()],
            _ => Rng::default(),
        };
        &self.refs[r.off as usize..(r.off + r.n) as usize]
    }

    fn push_refs(&mut self, kids: &[S]) -> Rng {
        let off = self.refs.len() as u32;
        self.refs.extend_from_slice(kids);
        Rng { off, n: kids.len() as u32 }
    }

    pub fn new_tag(&mut self) -> u32 {
        self.next_tag += 1;
        self.next_tag
    }

    fn room(&self, k: Kind) -> R<()> {
        if self.count(k) >= MAX_ENTITIES {
            return fail(Code::Limit, NONE, k as u32 as f64);
        }
        Ok(())
    }

    // ------------------------------------------------------------ builders

    /// A vertex at each point (tolerance 0).
    pub fn vertices(&mut self, ps: &[V3]) -> R<Vec<S>> {
        let mut out = Vec::with_capacity(ps.len());
        for &p in ps {
            out.push(self.vertex(p, 0.0)?);
        }
        Ok(out)
    }

    pub fn vertex(&mut self, p: V3, tol: f64) -> R<S> {
        if !(p[0].is_finite() && p[1].is_finite() && p[2].is_finite()) || !(tol >= 0.0) || !tol.is_finite() {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        self.room(Kind::Vertex)?;
        let tag = self.new_tag();
        self.v.push(Vertex { p, tol, tag });
        Ok(S::new(Kind::Vertex, self.v.len() as u32 - 1))
    }

    /// Edge on 3D curve `c` (NONE = degenerate) over [t0, t1] from v0 to v1.
    pub fn edge(&mut self, c: u32, t0: f64, t1: f64, v0: S, v1: S, tol: f64) -> R<S> {
        self.chk(v0, Some(Kind::Vertex))?;
        self.chk(v1, Some(Kind::Vertex))?;
        if c != NONE {
            self.g.chk_curve(c)?;
        } else if v0.idx() != v1.idx() {
            return fail(Code::Topology, v1.0, 0.0);
        }
        if !(t1 - t0 > self.tol.par) || !t0.is_finite() || !t1.is_finite() {
            return fail(Code::InvalidArg, NONE, t1 - t0);
        }
        if !(tol >= 0.0) || !tol.is_finite() {
            return fail(Code::InvalidArg, NONE, tol);
        }
        self.room(Kind::Edge)?;
        let tag = self.new_tag();
        self.e.push(Edge { c, t: [t0, t1], v: [v0.idx(), v1.idx()], tol, tag, pc: NONE });
        Ok(S::new(Kind::Edge, self.e.len() as u32 - 1))
    }

    /// Attach the pcurve(s) of edge `e` on surface `s`. `c2[1]` = second pcurve for a seam.
    /// Adding a representation does not change the edge's 3D meaning, so this is the one
    /// permitted append to an existing entity.
    pub fn add_pcurve(&mut self, e: S, s: u32, c2: [u32; 2]) -> R<()> {
        self.chk(e, Some(Kind::Edge))?;
        self.g.chk_surf(s)?;
        self.g.chk_curve2(c2[0])?;
        if c2[1] != NONE {
            self.g.chk_curve2(c2[1])?;
        }
        if self.pcurve(e, s).is_some() {
            return fail(Code::InvalidArg, e.0, s as f64);
        }
        let next = self.e[e.i()].pc;
        self.pc.push(Pc { s, c: c2, next });
        self.e[e.i()].pc = self.pc.len() as u32 - 1;
        Ok(())
    }

    pub fn pcurve(&self, e: S, s: u32) -> Option<[u32; 2]> {
        let mut i = self.e[e.i()].pc;
        while i != NONE {
            let p = &self.pc[i as usize];
            if p.s == s {
                return Some(p.c);
            }
            i = p.next;
        }
        None
    }

    /// Give edge e the pcurve pair c2 on s in place of the one it has there. The new entry
    /// goes before the old one, which stays: a rollback brings it back.
    pub fn set_pcurve(&mut self, e: S, s: u32, c2: [u32; 2]) {
        let next = self.e[e.i()].pc;
        self.pc.push(Pc { s, c: c2, next });
        self.e[e.i()].pc = self.pc.len() as u32 - 1;
    }

    /// The pcurves of edge e, latest first, one for each surface.
    pub fn pcurves(&self, e: S) -> Vec<Pc> {
        let mut v: Vec<Pc> = Vec::new();
        let mut i = self.e[e.i()].pc;
        while i != NONE {
            let p = self.pc[i as usize];
            if !v.iter().any(|q| q.s == p.s) {
                v.push(p);
            }
            i = p.next;
        }
        v
    }

    /// Give the new edge `to` (same parameter) the pcurves of `from`.
    pub fn copy_pcurves(&mut self, from: S, to: S) -> R<()> {
        for p in self.pcurves(from) {
            self.add_pcurve(to, p.s, p.c)?;
        }
        Ok(())
    }

    fn tol_of(&self, s: S) -> f64 {
        if s.kind() == Kind::Edge { self.e[s.i()].tol } else { self.v[s.i()].tol }
    }
    /// Change the tolerance of an edge or vertex; a rollback past here brings the old one
    /// back (noted only for what is older than the latest mark).
    pub fn set_tol(&mut self, s: S, t: f64) {
        let k = (s.kind() == Kind::Edge) as usize;
        if s.idx() < self.marked.get()[k] {
            let old = self.tol_of(s);
            self.tlog.push((s.fwd(), old));
        }
        if k == 1 {
            self.e[s.i()].tol = t;
        } else {
            self.v[s.i()].tol = t;
        }
    }
    /// The tolerances as they were when the log had n entries.
    fn untol(&mut self, n: usize) {
        while self.tlog.len() > n {
            if let Some((s, t)) = self.tlog.pop() {
                if s.kind() == Kind::Edge {
                    self.e[s.i()].tol = t;
                } else {
                    self.v[s.i()].tol = t;
                }
            }
        }
    }

    /// First and last vertex of an oriented edge.
    #[inline]
    pub fn ends(&self, e: S) -> [u32; 2] {
        let v = self.e[e.i()].v;
        if e.rev() { [v[1], v[0]] } else { v }
    }

    /// Wire from oriented edges; consecutive edges must share a vertex.
    pub fn wire(&mut self, edges: &[S]) -> R<S> {
        if edges.is_empty() {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        for (i, &e) in edges.iter().enumerate() {
            self.chk(e, Some(Kind::Edge))?;
            if i > 0 && self.ends(edges[i - 1])[1] != self.ends(e)[0] {
                return fail(Code::Topology, e.0, i as f64);
            }
        }
        self.room(Kind::Wire)?;
        let r = self.push_refs(edges);
        self.w.push(r);
        Ok(S::new(Kind::Wire, self.w.len() as u32 - 1))
    }

    pub fn wire_closed(&self, w: S) -> bool {
        let k = self.kids(w);
        !k.is_empty() && self.ends(k[0])[0] == self.ends(k[k.len() - 1])[1]
    }

    /// Face on surface `s` bounded by closed wires (first = outer). Zero wires means the
    /// natural bounds of a closed surface (sphere, torus).
    pub fn face(&mut self, s: u32, wires: &[S], tol: f64) -> R<S> {
        self.g.chk_surf(s)?;
        for &w in wires {
            self.chk(w, Some(Kind::Wire))?;
            if !self.wire_closed(w) {
                return fail(Code::NotClosed, w.0, 0.0);
            }
        }
        if wires.is_empty() && !matches!(self.g.surfs[s as usize], crate::geom::Surf::Sphere { .. } | crate::geom::Surf::Torus { .. }) {
            return fail(Code::NotClosed, NONE, s as f64);
        }
        if !(tol >= 0.0) || !tol.is_finite() {
            return fail(Code::InvalidArg, NONE, tol);
        }
        // a reversed wire is laid out anew in the order it runs, so that a face's loops
        // are always walked edge after edge as stored
        let mut ws = wires.to_vec();
        for w in ws.iter_mut().filter(|w| w.rev()) {
            let mut es: Vec<S> = self.kids(*w).iter().map(|e| e.flip()).collect();
            es.reverse();
            *w = self.wire(&es)?;
        }
        self.room(Kind::Face)?;
        let k = self.push_refs(&ws);
        let tag = self.new_tag();
        self.f.push(Face { s, k, tol, tag });
        Ok(S::new(Kind::Face, self.f.len() as u32 - 1))
    }

    fn container(&mut self, k: Kind, kids: &[S], child: Option<Kind>) -> R<S> {
        for &c in kids {
            self.chk(c, child)?;
        }
        self.room(k)?;
        let r = self.push_refs(kids);
        let v = match k {
            Kind::Shell => &mut self.sh,
            Kind::Solid => &mut self.so,
            _ => &mut self.co,
        };
        v.push(r);
        Ok(S::new(k, v.len() as u32 - 1))
    }
    pub fn shell(&mut self, faces: &[S]) -> R<S> {
        if faces.is_empty() {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        self.container(Kind::Shell, faces, Some(Kind::Face))
    }
    /// Solid from shells; first = outer shell, others = voids.
    pub fn solid(&mut self, shells: &[S]) -> R<S> {
        if shells.is_empty() {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        self.container(Kind::Solid, shells, Some(Kind::Shell))
    }
    pub fn compound(&mut self, kids: &[S]) -> R<S> {
        self.container(Kind::Compound, kids, None)
    }

    // ------------------------------------------------------------ traversal

    /// Depth-first walk below `root` (inclusive), composing orientation. Visits shared
    /// sub-shapes once per use. Edges also visit their vertices (as forward refs).
    pub fn walk(&self, root: S, f: &mut dyn FnMut(S, &[S])) {
        let mut path: Vec<S> = Vec::new();
        self.walk_rec(root, &mut path, f);
    }
    fn walk_rec(&self, s: S, path: &mut Vec<S>, f: &mut dyn FnMut(S, &[S])) {
        f(s, path);
        path.push(s);
        if s.kind() == Kind::Edge {
            let e = &self.e[s.i()];
            for vi in e.v {
                let vs = S::new(Kind::Vertex, vi);
                f(vs, path);
            }
        } else {
            for &k in self.kids(s) {
                self.walk_rec(k.xor(s.rev()), path, f);
            }
        }
        path.pop();
    }

    /// Every use of an edge in face f's loops, in the sense the face itself (not its use in a
    /// shell) goes through it.
    pub fn each_use(&self, f: S, visit: &mut dyn FnMut(S)) {
        for w in self.kids(f.fwd()) {
            for x in self.kids(*w) {
                visit(x.xor(w.rev()));
            }
        }
    }

    /// Unique sub-shapes of kind `k` (forward refs) in first-visit order.
    pub fn explore(&self, root: S, k: Kind) -> Vec<S> {
        let mut seen = IdMap::new(64);
        let mut out = Vec::new();
        self.walk(root, &mut |s, _| {
            if s.kind() == k && seen.insert(s.idx(), 0) {
                out.push(s.fwd());
            }
        });
        out
    }

    /// Whether x is a part of `root`, whichever way used.
    pub fn touches(&self, root: S, x: S) -> bool {
        holds(&self.explore(root, x.kind()), x)
    }

    /// Those of the edges that end at vertex v.
    pub fn edges_at(&self, edges: &[S], v: u32) -> Vec<S> {
        only(edges, &|e| self.e[e.i()].v.contains(&v))
    }

    /// The numbers of the vertices at both ends of every edge, edge by edge.
    pub fn ends_of(&self, edges: &[S]) -> Vec<u32> {
        let mut out = Vec::with_capacity(2 * edges.len());
        for e in edges {
            out.extend_from_slice(&self.e[e.i()].v);
        }
        out
    }

    /// The tags of vertices, edges or faces.
    pub fn tags(&self, list: &[S]) -> Vec<u32> {
        list.iter().map(|x| self.tag(*x)).collect()
    }

    /// The points of vertices.
    pub fn points(&self, vertices: &[S]) -> Vec<V3> {
        vertices.iter().map(|v| self.v[v.i()].p).collect()
    }

    /// The faces' surfaces.
    pub fn surfaces(&self, faces: &[S]) -> Vec<u32> {
        faces.iter().map(|f| self.f[f.i()].s).collect()
    }

    /// The point a share x of the way along an edge (which has a curve).
    pub fn point_along(&self, e: &Edge, x: f64) -> V3 {
        crate::eval::curve_pt(&self.g, e.c, e.t[0] + (e.t[1] - e.t[0]) * x)
    }

    /// The point half way along an edge (which has a curve).
    pub fn middle_of(&self, e: &Edge) -> V3 {
        crate::eval::curve_pt(&self.g, e.c, 0.5 * (e.t[0] + e.t[1]))
    }

    /// The containers from `s` down again, over other faces, given in the order of their uses
    /// (None: a face that is gone; a container with nothing left is gone too).
    pub fn over_faces(&mut self, s: S, faces: &mut dyn Iterator<Item = Option<S>>) -> R<Option<S>> {
        match s.kind() {
            Kind::Face => return faces.next().ok_or(Error::new(Code::Internal, s.0, 0.0)),
            Kind::Shell | Kind::Solid | Kind::Compound => {}
            _ => return fail(Code::WrongKind, s.0, 0.0),
        }
        let mut kids = Vec::new();
        for k in self.kids(s.fwd()).to_vec() {
            if let Some(x) = self.over_faces(k.xor(s.rev()), faces)? {
                kids.push(x.xor(s.rev()));
            }
        }
        if kids.is_empty() {
            return Ok(None);
        }
        let new = match s.kind() {
            Kind::Shell => self.shell(&kids)?,
            Kind::Solid => self.solid(&kids)?,
            _ => self.compound(&kids)?,
        };
        Ok(Some(new.xor(s.rev())))
    }

    /// Unique entity counts per kind under `root`.
    pub fn counts(&self, root: S) -> [u32; 7] {
        let mut c = [0u32; 7];
        for k in KINDS {
            c[k as usize] = self.explore(root, k).len() as u32;
        }
        c
    }

    pub fn is_degenerate(&self, e: S) -> bool {
        self.e[e.i()].c == NONE
    }

    /// Euler-Poincare characteristic of a solid, shell or compound.
    pub fn euler(&self, root: S) -> Euler {
        let c = self.counts(root);
        let e = self.explore(root, Kind::Edge).iter().filter(|e| !self.is_degenerate(**e)).count() as i64;
        let faces = self.explore(root, Kind::Face);
        let l: i64 = faces.iter().map(|f| self.kids(*f).len() as i64).sum();
        let (v, f, s) = (c[0] as i64, c[3] as i64, c[4] as i64);
        let chi = v - e + f - (l - f);
        let g2 = 2 * s - chi;
        Euler { v, e, f, l, s, genus: if g2 % 2 == 0 { Some(g2 / 2) } else { None } }
    }

    /// Topological check: references, closed wires, edge use counts per shell
    /// (free / non-manifold / orientation), and the tolerance ordering rule
    /// tol(vertex) >= tol(edge) >= tol(face).
    pub fn check(&self, root: S) -> Report {
        let mut r = Report::default();
        if self.chk(root, None).is_err() {
            r.bad_refs += 1;
            r.note(Code::InvalidHandle, root.0, 0.0);
            return r;
        }
        if !self.refs_ok(root, &mut r, 0) {
            return r;
        }
        // shells of solids must be closed; free edges of standalone shells are boundary
        let mut closed_req = IdMap::new(16);
        for so in self.explore(root, Kind::Solid) {
            for sh in self.kids(so) {
                closed_req.insert(sh.idx(), 0);
            }
        }
        for sh in self.explore(root, Kind::Shell) {
            let before = r.free_edges;
            let first = r.first;
            self.check_shell(sh, &mut r);
            if closed_req.get(sh.idx()).is_none() && r.free_edges > before {
                r.free_edges = before;
                if first.is_none() && r.first.map(|e| e.code()) == Some(Code::NotClosed) {
                    r.first = None;
                }
            }
        }
        // faces not inside any shell still get wire and tolerance checks
        for f in self.explore(root, Kind::Face) {
            let ft = self.f[f.i()].tol;
            for &w in self.kids(f) {
                if !self.wire_closed(w) {
                    r.open_wires += 1;
                    r.note(Code::NotClosed, w.0, 0.0);
                }
                for &e in self.kids(w) {
                    let ed = &self.e[e.i()];
                    if self.tol.eff(ed.tol) < self.tol.eff(ft) {
                        r.bad_tolerance += 1;
                        r.note(Code::Tolerance, e.0, ft);
                    }
                }
            }
        }
        for e in self.explore(root, Kind::Edge) {
            let ed = &self.e[e.i()];
            for vi in ed.v {
                if self.tol.eff(self.v[vi as usize].tol) < self.tol.eff(ed.tol) {
                    r.bad_tolerance += 1;
                    r.note(Code::Tolerance, S::new(Kind::Vertex, vi).0, ed.tol);
                }
            }
        }
        r
    }

    /// Every reference below s points to a live entity of an allowed child kind,
    /// within a bounded depth (guards against corrupted or cyclic data).
    fn refs_ok(&self, s: S, r: &mut Report, depth: u32) -> bool {
        if depth > 64 {
            r.bad_refs += 1;
            r.note(Code::Limit, s.0, depth as f64);
            return false;
        }
        let want = match s.kind() {
            Kind::Wire => Some(Kind::Edge),
            Kind::Face => Some(Kind::Wire),
            Kind::Shell => Some(Kind::Face),
            Kind::Solid => Some(Kind::Shell),
            _ => None,
        };
        if s.kind() == Kind::Edge {
            let e = &self.e[s.i()];
            if e.v.iter().any(|v| *v as usize >= self.v.len()) {
                r.bad_refs += 1;
                r.note(Code::InvalidHandle, s.0, 0.0);
                return false;
            }
            return true;
        }
        for &k in self.kids(s) {
            if self.chk(k, want).is_err() || (s.kind() == Kind::Compound && k.kind() == Kind::Compound && k.idx() >= s.idx()) {
                r.bad_refs += 1;
                r.note(Code::InvalidHandle, k.0, 0.0);
                return false;
            }
            if !self.refs_ok(k, r, depth + 1) {
                return false;
            }
        }
        true
    }

    /// The edges of a shape's shells that `check` counts as free, non-manifold or used the
    /// same way twice.
    pub fn wrong_edges(&self, root: S) -> Vec<u32> {
        let mut out = Vec::new();
        for sh in self.explore(root, Kind::Shell) {
            self.edge_faults(sh, &mut |e, _| out.push(e.idx()));
        }
        out
    }

    fn check_shell(&self, sh: S, r: &mut Report) {
        self.edge_faults(sh, &mut |e, uses| {
            let code = match uses {
                1 => { r.free_edges += 1; Code::NotClosed }
                2 => { r.bad_orientation += 1; Code::Orientation }
                _ => { r.nonmanifold_edges += 1; Code::NotManifold }
            };
            r.note(code, e.0, if uses > 2 { uses as f64 } else { 0.0 });
        });
    }

    /// Every edge of a shell not used once each way, and how many uses it has.
    fn edge_faults(&self, sh: S, found: &mut dyn FnMut(S, u32)) {
        // per edge: [forward uses, reverse uses]
        let edges = self.explore(sh, Kind::Edge);
        let mut slot = IdMap::new(edges.len());
        for (i, e) in edges.iter().enumerate() {
            slot.insert(e.idx(), i as u32);
        }
        let mut uses = alloc::vec![[0u32; 2]; edges.len()];
        self.walk(sh, &mut |s, path| {
            // count edge uses whose path goes through a wire (not edge->vertex visits)
            if s.kind() == Kind::Edge && path.last().map(|p| p.kind()) == Some(Kind::Wire) {
                uses[slot.get(s.idx()).unwrap() as usize][s.rev() as usize] += 1;
            }
        });
        for (i, e) in edges.iter().enumerate() {
            if self.is_degenerate(*e) {
                continue;
            }
            let [a, b] = uses[i];
            // (two uses each way are a pinch: two sides of the solid touching along the edge,
            // as a hole tangent to a wall makes; closed and oriented, and OCCT keeps the same)
            if a != b || a > 2 {
                found(*e, a + b);
            }
        }
    }

    /// A solid (or every solid in a compound) is closed, manifold and consistently
    /// oriented.
    pub fn watertight(&self, root: S) -> bool {
        let r = self.check(root);
        r.ok() && !self.explore(root, Kind::Shell).is_empty()
    }

    // ------------------------------------------------------------ state

    /// Runs a shape-making operation and hands its result out only if its shells are
    /// closed (no free, non-manifold or misoriented edges); otherwise the store is rolled
    /// back and the operation fails with the first defect found.
    pub fn closed_op(&mut self, f: impl FnOnce(&mut Store) -> R<S>) -> R<S> {
        let m = self.mark();
        let r = f(self).and_then(|r| {
            let rep = self.check(r);
            if !cfg!(feature = "debug") && (rep.free_edges > 0 || rep.nonmanifold_edges > 0 || rep.bad_orientation > 0) {
                return Err(rep.first.unwrap_or(Error::new(Code::NotClosed, r.0, 0.0)));
            }
            Ok(r)
        });
        if r.is_err() && !cfg!(feature = "debug") {
            let _ = self.rollback(m);
        }
        r
    }

    pub fn mark(&self) -> Mark {
        let l = [
            self.v.len(),
            self.e.len(),
            self.pc.len(),
            self.w.len(),
            self.f.len(),
            self.sh.len(),
            self.so.len(),
            self.co.len(),
            self.refs.len(),
            self.g.curves.len(),
            self.g.curves2.len(),
            self.g.surfs.len(),
            self.g.reals.len(),
            self.hist.len(),
            self.ops.len(),
            self.bytes.len(),
            self.attrs.len(),
            self.tlog.len(),
        ];
        self.marked.set([self.v.len() as u32, self.e.len() as u32]);
        let mut m = [0u32; NM];
        for i in 0..NM {
            m[i] = l[i] as u32;
        }
        Mark(m)
    }

    /// Return to a previous mark, discarding everything created since. Pcurve links
    /// added to older edges after the mark are unlinked too. Tags keep increasing so a
    /// tag is never reused.
    pub fn rollback(&mut self, m: Mark) -> R<()> {
        let now = self.mark();
        if (0..NM).any(|i| m.0[i] > now.0[i]) {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        let n = m.0[2];
        for e in self.e.iter_mut().take(m.0[1] as usize) {
            while e.pc != NONE && e.pc >= n {
                e.pc = self.pc[e.pc as usize].next;
            }
        }
        let t = |i: usize| m.0[i] as usize;
        self.untol(t(17));
        self.forget(t(1), t(4));
        self.v.truncate(t(0));
        self.e.truncate(t(1));
        self.pc.truncate(t(2));
        self.w.truncate(t(3));
        self.f.truncate(t(4));
        self.sh.truncate(t(5));
        self.so.truncate(t(6));
        self.co.truncate(t(7));
        self.refs.truncate(t(8));
        self.g.curves.truncate(t(9));
        self.g.curves2.truncate(t(10));
        self.g.surfs.truncate(t(11));
        self.g.reals.truncate(t(12));
        self.hist.truncate(t(13));
        self.ops.truncate(t(14));
        self.bytes.truncate(t(15));
        self.attrs.truncate(t(16));
        Ok(())
    }

    /// Forget what is known of all edges and faces from these numbers on.
    pub fn forget(&mut self, edges: usize, faces: usize) {
        let known = self.known.get_mut();
        known.edge_boxes.truncate(edges);
        known.face_boxes.truncate(faces);
        known.sums.truncate(faces);
        known.about = None;
    }

    /// Give shape s a name.
    pub fn set_name(&mut self, s: S, name: &[u8]) -> R<()> {
        self.chk(s, None)?;
        let r = Rng { off: self.bytes.len() as u32, n: name.len() as u32 };
        self.bytes.extend_from_slice(name);
        self.attrs.push(Attr { s: s.fwd().0, kind: 0, name: r, rgba: [0.0; 4] });
        Ok(())
    }
    /// Give shape s a colour (RGBA in [0, 1]), or all NaN: none any more.
    pub fn set_color(&mut self, s: S, rgba: [f32; 4]) -> R<()> {
        self.chk(s, None)?;
        if rgba.iter().any(|x| !(*x >= 0.0 && *x <= 1.0)) && !rgba.iter().all(|x| x.is_nan()) {
            return fail(Code::InvalidArg, s.0, 0.0);
        }
        self.attrs.push(Attr { s: s.fwd().0, kind: 1, name: Rng::default(), rgba });
        Ok(())
    }
    fn attr(&self, s: S, kind: u8) -> Option<&Attr> {
        self.attrs.iter().rev().find(|a| a.kind == kind && a.s == s.fwd().0)
    }
    pub fn name(&self, s: S) -> Option<&[u8]> {
        self.attr(s, 0).map(|a| &self.bytes[a.name.off as usize..(a.name.off + a.name.n) as usize])
    }
    pub fn color(&self, s: S) -> Option<[f32; 4]> {
        self.attr(s, 1).map(|a| a.rgba).filter(|c| !c[0].is_nan())
    }

    /// Undo back to mark m, keeping what it removes so `redo` can restore it.
    pub fn undo(&mut self, m: Mark) -> R<()> {
        let now = self.mark();
        if (0..NM).any(|i| m.0[i] > now.0[i]) {
            return fail(Code::InvalidArg, NONE, 0.0);
        }
        let heads: Vec<(u32, u32)> = self.e.iter().take(m.0[1] as usize).enumerate().filter(|(_, e)| e.pc != NONE && e.pc >= m.0[2]).map(|(i, e)| (i as u32, e.pc)).collect();
        let t = |i: usize| m.0[i] as usize;
        let tols = self.tlog[t(17)..].iter().map(|x| (x.0, self.tol_of(x.0))).collect();
        self.untol(t(17));
        self.forget(t(1), t(4));
        let tail = Tail {
            at: m.0,
            v: self.v.split_off(t(0)),
            e: self.e.split_off(t(1)),
            pc: self.pc.split_off(t(2)),
            w: self.w.split_off(t(3)),
            f: self.f.split_off(t(4)),
            sh: self.sh.split_off(t(5)),
            so: self.so.split_off(t(6)),
            co: self.co.split_off(t(7)),
            refs: self.refs.split_off(t(8)),
            curves: self.g.curves.split_off(t(9)),
            curves2: self.g.curves2.split_off(t(10)),
            surfs: self.g.surfs.split_off(t(11)),
            reals: self.g.reals.split_off(t(12)),
            hist: self.hist.split_off(t(13)),
            ops: self.ops.split_off(t(14)),
            bytes: self.bytes.split_off(t(15)),
            attrs: self.attrs.split_off(t(16)),
            tols,
            heads,
        };
        // unlink pcurves added to older edges after the mark
        let n = m.0[2];
        for e in self.e.iter_mut() {
            while e.pc != NONE && e.pc >= n {
                e.pc = tail.pc[(e.pc - n) as usize].next;
            }
        }
        self.redo.push(tail);
        Ok(())
    }

    /// Redo the most recent undo, if nothing has changed since.
    pub fn redo(&mut self) -> R<()> {
        let Some(t) = self.redo.pop() else { return fail(Code::InvalidArg, NONE, 0.0) };
        if self.mark().0 != t.at {
            self.redo.clear();
            return fail(Code::InvalidArg, NONE, 1.0);
        }
        for (x, tol) in t.tols {
            self.set_tol(x, tol);
        }
        self.v.extend(t.v);
        self.e.extend(t.e);
        self.pc.extend(t.pc);
        self.w.extend(t.w);
        self.f.extend(t.f);
        self.sh.extend(t.sh);
        self.so.extend(t.so);
        self.co.extend(t.co);
        self.refs.extend(t.refs);
        self.g.curves.extend(t.curves);
        self.g.curves2.extend(t.curves2);
        self.g.surfs.extend(t.surfs);
        self.g.reals.extend(t.reals);
        self.hist.extend(t.hist);
        self.ops.extend(t.ops);
        self.bytes.extend(t.bytes);
        self.attrs.extend(t.attrs);
        for (e, h) in t.heads {
            self.e[e as usize].pc = h;
        }
        Ok(())
    }

    /// FNV-1a 64-bit hash of the complete store state (determinism checks).
    pub fn hash(&self) -> u64 {
        let mut h = Fnv(0xcbf2_9ce4_8422_2325);
        for a in &self.attrs {
            h.u(a.s);
            h.u(a.kind as u32 | a.name.off << 1);
            a.rgba.iter().for_each(|x| h.f(*x as f64));
        }
        for v in self.v.iter() {
            h.v3(v.p);
            h.f(v.tol);
            h.u(v.tag);
        }
        for e in self.e.iter() {
            h.u(e.c);
            h.f(e.t[0]);
            h.f(e.t[1]);
            h.u(e.v[0]);
            h.u(e.v[1]);
            h.f(e.tol);
            h.u(e.tag);
            h.u(e.pc);
        }
        for p in self.pc.iter() {
            h.u(p.s);
            h.u(p.c[0]);
            h.u(p.c[1]);
            h.u(p.next);
        }
        for f in self.f.iter() {
            h.u(f.s);
            h.u(f.k.off);
            h.u(f.k.n);
            h.f(f.tol);
            h.u(f.tag);
        }
        for r in self.w.iter().chain(&self.sh).chain(&self.so).chain(&self.co) {
            h.u(r.off);
            h.u(r.n);
        }
        for s in self.refs.iter() {
            h.u(s.0);
        }
        for x in self.g.reals.iter() {
            h.f(*x);
        }
        {
            let mut put = |x: f64| h.f(x);
            for c in self.g.curves.iter() {
                c.emit(&mut put);
            }
            for c in self.g.curves2.iter() {
                c.emit(&mut put);
            }
            for s in self.g.surfs.iter() {
                s.emit(&mut put);
            }
        }
        for x in &self.hist {
            h.u(x.op);
            h.u(x.k as u32);
            h.u(x.from);
            h.u(x.to);
        }
        for b in &self.bytes {
            h.u(*b as u32);
        }
        h.0
    }
}

/// Deterministic open-addressing map u32 -> u32 (no random state), sized to the data
/// it holds rather than to the whole store.
pub struct IdMap {
    keys: Vec<u32>,
    vals: Vec<u32>,
    n: usize,
}
impl IdMap {
    pub fn new(cap: usize) -> IdMap {
        let c = (cap * 2).next_power_of_two().max(16);
        IdMap { keys: alloc::vec![NONE; c], vals: alloc::vec![0; c], n: 0 }
    }
    #[inline]
    fn slot(&self, k: u32) -> usize {
        let m = self.keys.len() - 1;
        let mut i = (k.wrapping_mul(0x9E37_79B1) as usize) & m;
        while self.keys[i] != NONE && self.keys[i] != k {
            i = (i + 1) & m;
        }
        i
    }
    pub fn get(&self, k: u32) -> Option<u32> {
        let i = self.slot(k);
        if self.keys[i] == k { Some(self.vals[i]) } else { None }
    }
    /// Insert, or overwrite the value of k.
    pub fn set(&mut self, k: u32, v: u32) {
        if !self.insert(k, v) {
            let i = self.slot(k);
            self.vals[i] = v;
        }
    }
    /// Insert if absent; returns true if newly inserted.
    pub fn insert(&mut self, k: u32, v: u32) -> bool {
        if 2 * (self.n + 1) > self.keys.len() {
            let old_k = core::mem::take(&mut self.keys);
            let old_v = core::mem::take(&mut self.vals);
            self.keys = alloc::vec![NONE; old_k.len() * 2];
            self.vals = alloc::vec![0; old_k.len() * 2];
            self.n = 0;
            for (a, b) in old_k.into_iter().zip(old_v) {
                if a != NONE {
                    self.insert(a, b);
                }
            }
        }
        let i = self.slot(k);
        if self.keys[i] == k {
            return false;
        }
        self.keys[i] = k;
        self.vals[i] = v;
        self.n += 1;
        true
    }
}

struct Fnv(u64);
impl Fnv {
    fn u(&mut self, x: u32) {
        for b in x.to_le_bytes() {
            self.0 = (self.0 ^ b as u64).wrapping_mul(0x100_0000_01b3);
        }
    }
    fn f(&mut self, x: f64) {
        let b = x.to_bits();
        self.u(b as u32);
        self.u((b >> 32) as u32);
    }
    fn v3(&mut self, p: V3) {
        self.f(p[0]);
        self.f(p[1]);
        self.f(p[2]);
    }
}

/// A growable table whose indexing is one shared function rather than a bounds check and
/// address sum at every use (they are many: it is worth several KB).
#[derive(Clone, Debug)]
pub struct Tab<T>(pub Vec<T>);
impl<T> Default for Tab<T> {
    fn default() -> Self {
        Tab(Vec::new())
    }
}
impl<T> core::ops::Deref for Tab<T> {
    type Target = Vec<T>;
    #[inline]
    fn deref(&self) -> &Vec<T> {
        &self.0
    }
}
impl<T> core::ops::DerefMut for Tab<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut Vec<T> {
        &mut self.0
    }
}
impl<T> core::ops::Index<usize> for Tab<T> {
    type Output = T;
    #[inline(never)]
    fn index(&self, i: usize) -> &T {
        &self.0[i]
    }
}
impl<T> core::ops::IndexMut<usize> for Tab<T> {
    #[inline(never)]
    fn index_mut(&mut self, i: usize) -> &mut T {
        &mut self.0[i]
    }
}
macro_rules! by_range {
    ($($r:ty),*) => {$(
        impl<T> core::ops::Index<$r> for Tab<T> {
            type Output = [T];
            #[inline]
            fn index(&self, r: $r) -> &[T] {
                &self.0[r]
            }
        }
        impl<T> core::ops::IndexMut<$r> for Tab<T> {
            #[inline]
            fn index_mut(&mut self, r: $r) -> &mut [T] {
                &mut self.0[r]
            }
        }
    )*};
}
by_range!(core::ops::Range<usize>, core::ops::RangeFrom<usize>);
