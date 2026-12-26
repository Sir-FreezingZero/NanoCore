//! Booleans (fuse, common, cut), section, split and general fuse, plus point-in-solid.
//!
//! One pipeline (in the spirit of OCCT's General Fuse) serves every operation:
//!  1. edge/face interference: each edge of one argument against each face of the
//!     others (curve/surface intersection). Hits inside a face become vertices that
//!     split the edge; hits on a face's boundary also split that boundary edge. An edge
//!     lying in the other face's surface is intersected with that face's boundary edges
//!     (curve/curve) and its pieces inside the face are imprinted on it (coplanar faces).
//!  2. edges are cut into pieces at those vertices. A registry of pieces keyed by their
//!     end vertices and midpoint merges coincident edges of different arguments, so a
//!     shared boundary is one edge.
//!  3. face/face: surface/surface intersection of every overlapping face pair; branches
//!     are cut at the edge/face vertices that lie on them, and pieces inside both faces
//!     become section edges (reusing an existing edge when they coincide with one).
//!  4. every face with new edges is rebuilt: a half-edge graph in its (u, v) plane,
//!     loops traced with the smallest clockwise turn, outer loops (counter-clockwise)
//!     and holes assembled into faces on the same surface.
//!  5. each face is classified against the other arguments (IN / OUT / ON with the same
//!     or opposite normal) by point-in-solid, and selected per operation.
//!  6. selected faces are sewn into shells by their shared edges (edges with more than
//!     two faces are paired by the angular order of the faces around them), shells are
//!     made outward / voids and grouped into solids.
//! History: split faces are Modified, faces without image Deleted, section edges
//! Generated from both faces.

use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Curve2, Geo, Surf};
use crate::isect::{self, Ss};
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::topo::{holds, used_pcurve, IdMap, Kind, Store, Tab, S};
use alloc::vec::Vec;

mod cut;
mod face;
mod meet;
mod rebuild;
mod select;
pub use face::*;
pub(crate) use rebuild::nested;
pub(crate) use select::outward;

const INF: f64 = f64::INFINITY;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Op {
    Fuse,
    Common,
    Cut,
    Section,
    Split,
    General,
    /// the cells into which faces (the tools, any faces) divide a solid (the object):
    /// each closed region bounded by the object's pieces and the tools' pieces inside it,
    /// a tool piece left dangling dropped (in the spirit of OCCT's MakerVolume)
    Cells,
    /// the object (a solid, shell or face) with its faces divided where the tools cross
    /// them, nothing removed and no tool kept (BRepFeat_SplitShape)
    Imprint,
}

/// A piece of an edge, or a section edge.
#[derive(Clone, Copy)]
struct Piece {
    e: S,
    v: [u32; 2],
    /// original edge it was cut from (pcurves copied), NONE for section edges
    src: u32,
}

/// An intersection curve of two faces, not cut yet.
struct Section {
    faces: [usize; 2],
    branch: isect::Branch,
    /// where other branches cross it: (parameter, vertex)
    crossings: Vec<(f64, u32)>,
    /// where both faces can be
    bounds: [f64; 6],
}

/// The most curves faces may divide each other along for `Op::Cells`. Extended surfaces nearly all
/// cross each other, and the cells they make grow with the cube of their number: the side of a
/// gear, a plate full of holes. (Of the faces of a hundred real parts those that could be removed
/// needed up to 1000; past 3000 none could, after minutes.)
const MOST_CELL_CURVES: usize = 2500;

struct Pipeline<'a> {
    st: &'a mut Store,
    tol: f64,
    args: Vec<S>,
    faces: Tab<FInfo>,
    /// vertex pool: (point, vertex index); `canon` maps original vertices
    pool: Vec<(V3, u32)>,
    /// how many of those are the arguments' own (they come first)
    own: usize,
    canon: IdMap,
    /// edge index -> slot in `edges`, `splits` and `epieces`
    eslot: IdMap,
    /// (edge, owner)
    edges: Tab<(S, u32)>,
    /// where each edge is to be cut: (parameter, vertex)
    splits: Tab<Vec<(f64, u32)>>,
    /// edge slot -> its pieces (piece id, same direction, range on the original edge)
    epieces: Tab<Vec<(u32, bool, f64, f64)>>,
    pieces: Tab<Piece>,
    /// pieces by their end vertices (`cut::key`), sorted
    pkeys: Vec<(u64, u32)>,
    /// (edge slot, face index, vertex) edge/face hits
    hits: Vec<(u32, u32, u32)>,
    /// (edge slot, face index) edges lying in a face's surface
    on: Vec<(u32, u32)>,
    pending: Vec<Section>,
    /// face index -> internal (section / imprint) pieces
    inner: Tab<Vec<u32>>,
    /// the section edges' pieces
    sections: Vec<u32>,
    /// the edges of those where the two faces cross at an angle (not merely touch)
    crossings: Vec<u32>,
    /// one of those ended inside a face
    torn: bool,
    op: u32,
    /// argument pairs whose faces are not intersected surface with surface (they meet
    /// only along edges they share, where they are tangent: those edges are their
    /// intersection, imprinted by the edge/face stage)
    skip: Vec<(usize, usize)>,
    /// more face/face curves than this are refused (`MOST_CELL_CURVES`)
    most: usize,
}

impl Pipeline<'_> {
    fn run(&mut self, op: Op) -> R<S> {
        self.init()?;
        self.edge_face()?;
        self.face_face()?;
        self.cut_edges()?;
        self.cut_sections()?;
        self.imprints()?;
        if op == Op::Section {
            let edges: Vec<S> = self.sections.iter().map(|x| self.pieces[*x as usize].e).collect();
            return if edges.is_empty() { self.nothing() } else { self.st.compound(&edges) };
        }
        let faces = self.rebuilt_faces(op)?;
        let out = self.selected(op, &faces)?;
        self.record_faces(&faces, out)?;
        Ok(out)
    }

    /// The empty result.
    fn nothing(&mut self) -> R<S> {
        self.st.compound(&[]).or_else(|_| fail(Code::NoIntersection, NONE, 0.0))
    }

    pub(super) fn init(&mut self) -> R<()> {
        for (k, &a) in self.args.clone().iter().enumerate() {
            // (an argument's vertices are looked for among those of the arguments before it:
            // two of its own are two, or a short edge would vanish and leave its faces open;
            // but at one point, as where the side of a surface shrinks to nothing, they are one)
            let others = self.pool.len();
            let mut taken: Vec<u32> = Vec::new();
            self.faces.extend(finfos(self.st, a, k as u32, self.tol)?);
            for &v in &self.st.explore(a, Kind::Vertex) {
                let p = self.st.v[v.i()].p;
                let c = {
                    let mut found = NONE;
                    let mut nearest = f64::INFINITY;
                    for (i, &(q, w)) in self.pool.iter().enumerate() {
                        let d = dist(p, q);
                        let reach = if i >= others || taken.contains(&w) { self.st.tol.lin } else { self.tol + self.st.v[w as usize].tol + self.st.v[v.i()].tol };
                        if d < nearest && d <= reach {
                            (found, nearest) = (w, d);
                        }
                    }
                    if found == NONE {
                        self.pool.push((p, v.idx()));
                        v.idx()
                    } else {
                        taken.push(found);
                        let d = dist(p, self.st.v[found as usize].p) + self.st.v[v.i()].tol;
                        crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, found), d * 1.01);
                        found
                    }
                };
                self.canon.insert(v.idx(), c);
            }
            for &e in &self.st.explore(a, Kind::Edge) {
                if self.eslot.get(e.idx()).is_none() {
                    self.eslot.insert(e.idx(), self.edges.len() as u32);
                    self.edges.push((e.fwd(), k as u32));
                    self.splits.push(Vec::new());
                }
            }
        }
        self.own = self.pool.len();
        self.inner = Tab((0..self.faces.len()).map(|_| Vec::new()).collect());
        Ok(())
    }

    // ---------------------------------------------------------- vertices

    /// The pool's vertex for an original one.
    pub(super) fn cv(&self, v: u32) -> u32 {
        self.canon.get(v).unwrap_or(v)
    }

    pub(super) fn vtx(&mut self, p: V3) -> R<u32> {
        self.vtx_r(p, self.tol)
    }

    /// Pool vertex within `r` (plus its tolerance) of p, or a new one.
    pub(super) fn vtx_r(&mut self, p: V3, r: f64) -> R<u32> {
        for &(q, v) in &self.pool {
            let d = dist(p, q);
            if d <= r + self.st.v[v as usize].tol {
                // the merged vertex must cover the point
                crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), d * 1.01);
                return Ok(v);
            }
        }
        let v = self.st.vertex(p, self.tol * 0.5)?.idx();
        self.pool.push((p, v));
        Ok(v)
    }

    /// The vertex of a meeting at p known to within r along the meeting: the nearest pool
    /// vertex within r that also lies on both meeting entities within their tolerances
    /// (`off` gives its distance from them, None when beyond), or a new vertex at p.
    /// Returns the vertex and whether it was an existing one.
    pub(super) fn vtx_meet(&mut self, p: V3, r: f64, off: &dyn Fn(&Store, V3, f64) -> Option<f64>) -> R<(u32, bool)> {
        let mut best: Option<(f64, u32, f64)> = None;
        for &(q, v) in &self.pool {
            let vt = self.st.v[v as usize].tol;
            let d = dist(p, q);
            if d <= r + vt && best.map_or(true, |b| d < b.0) {
                if let Some(o) = off(self.st, q, vt) {
                    best = Some((d, v, o));
                }
            }
        }
        if let Some((_, v, o)) = best {
            crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), o * 1.01);
            return Ok((v, true));
        }
        Ok((self.vtx_r(p, 0.0)?, false))
    }

    pub(super) fn slot(&self, e: S) -> u32 {
        self.eslot.get(e.idx()).unwrap_or(NONE)
    }

    pub(super) fn add_split(&mut self, slot: u32, t: f64, v: u32) {
        let s = &mut self.splits[slot as usize];
        if !s.iter().any(|x| x.1 == v) {
            s.push((t, v));
        }
    }
}

/// Run a Boolean-family operation on `args` (argument 0 = object, the rest = tools).
/// `fuzzy` widens the tolerance for this operation only.
pub fn boolean(st: &mut Store, op: Op, args: &[S], fuzzy: f64) -> R<S> {
    boolean_skip(st, op, args, fuzzy, &[])
}

/// `boolean` of an object with tools, at the store's tolerance.
pub fn boolean_on(st: &mut Store, op: Op, object: S, tools: &[S]) -> R<S> {
    boolean(st, op, &[&[object], tools].concat(), 0.0)
}

/// `boolean`, the faces of the argument pairs in `skip` not intersected surface with
/// surface (see `Pipeline::skip`).
pub fn boolean_skip(st: &mut Store, op: Op, args: &[S], fuzzy: f64, skip: &[(usize, usize)]) -> R<S> {
    if args.len() < 2 {
        return fail(Code::InvalidArg, NONE, args.len() as f64);
    }
    for &a in args {
        st.chk(a, None)?;
    }
    let record = st.op_begin(20 + op as u16, &fuzzy.to_le_bytes(), args);
    let mark = st.mark();
    let mut pipeline = Pipeline {
        tol: max(st.tol.lin, fuzzy).max(1e-7),
        st,
        args: args.to_vec(),
        faces: Tab::default(),
        pool: Vec::new(),
        own: 0,
        canon: IdMap::new(64),
        eslot: IdMap::new(64),
        edges: Tab::default(),
        splits: Tab::default(),
        epieces: Tab::default(),
        pieces: Tab::default(),
        pkeys: Vec::new(),
        hits: Vec::new(),
        on: Vec::new(),
        pending: Vec::new(),
        inner: Tab::default(),
        sections: Vec::new(),
        crossings: Vec::new(),
        torn: false,
        op: record,
        skip: skip.to_vec(),
        most: if op == Op::Cells { MOST_CELL_CURVES } else { usize::MAX },
    };
    match pipeline.run(op).and_then(|r| closed(st, op, args, r)) {
        Ok(r) => {
            st.op_end(record, r);
            Ok(r)
        }
        Err(e) => {
            if !cfg!(feature = "debug") {
                let _ = st.rollback(mark);
            }
            Err(e)
        }
    }
}

/// A result whose shells are not closed (free, non-manifold or misoriented edges) is never
/// handed out: the operation fails cleanly instead. Of cells (they share their faces) each is
/// taken on its own, and those that are not good are left out: one that touches itself along
/// an edge is no reason to lose the others. (A fault that an argument came with, as files
/// have, is not the operation's: an edge just as wrong there does not count.)
fn closed(st: &mut Store, op: Op, args: &[S], result: S) -> R<S> {
    let open = op == Op::Imprint && st.explore(args[0], Kind::Solid).is_empty();
    let fault = |st: &Store, x: S| {
        let report = st.check(x);
        let bad = !cfg!(feature = "debug") && ((report.free_edges > 0 && !open) || report.nonmanifold_edges > 0 || report.bad_orientation > 0);
        if !bad {
            return None;
        }
        let known: Vec<u32> = args.iter().flat_map(|a| st.wrong_edges(*a)).collect();
        let new = st.wrong_edges(x).into_iter().find(|e| !known.contains(e))?;
        Some(report.first.filter(|e| e.entity() == new).unwrap_or(Error::new(Code::NotClosed, S::new(Kind::Edge, new).0, 0.0)))
    };
    if op != Op::Cells {
        return fault(st, result).map_or(Ok(result), Err);
    }
    let cells = st.explore(result, Kind::Solid);
    let good: Vec<S> = cells.iter().filter(|x| fault(st, **x).is_none()).copied().collect();
    match (good.len() == cells.len(), good.is_empty()) {
        (true, _) => Ok(result),
        (_, true) => Err(fault(st, cells[0]).unwrap()),
        _ => st.compound(&good),
    }
}
