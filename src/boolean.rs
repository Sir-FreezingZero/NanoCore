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
use crate::isect::{self, Ss};
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::topo::{Tab, IdMap, Kind, Store, S};
use alloc::vec::Vec;

const INF: f64 = f64::INFINITY;

/// Half-edges (edge, start vertex, end vertex, start uv, end uv, range) of the last face
/// whose rebuild failed (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut DEBUG: Vec<(u32, u32, u32, V2, V2, [f64; 2])> = Vec::new();
/// Split points per edge after edge/face interference (edge, owner, points).
#[cfg(feature = "debug")]
pub static mut VSRC: Vec<(u32, u32)> = Vec::new();
#[cfg(feature = "debug")]
pub static mut SRC: u32 = 0;
#[cfg(feature = "debug")]
pub static mut SPLITS: Vec<(u32, u32, Vec<V3>)> = Vec::new();

// ------------------------------------------------------------------ face geometry

/// A face with its sampled (u, v) boundary and boxes.
pub struct FInfo {
    pub f: S,
    pub owner: u32,
    pub s: u32,
    pub loops: Vec<Vec<V2>>,
    pub uvb: [f64; 4],
    pub b3: [f64; 6],
    pub per: [f64; 2],
    /// each boundary edge and its box (widened by the tolerances)
    pub eb: Vec<(S, [f64; 6])>,
}

pub fn finfo(st: &Store, f: S, owner: u32, tol: f64) -> R<FInfo> {
    let s = st.f[f.i()].s;
    let loops = mass::uv_loops(st, f, 4)?;
    let mut uvb = [INF, -INF, INF, -INF];
    for l in &loops {
        for p in l {
            uvb = [min(uvb[0], p[0]), max(uvb[1], p[0]), min(uvb[2], p[1]), max(uvb[3], p[1])];
        }
    }
    let mut b3 = mass::bbox(st, f)?;
    let pad = tol + st.f[f.i()].tol;
    for k in 0..3 {
        b3[k] -= pad;
        b3[k + 3] += pad;
    }
    let eb = st
        .explore(f, Kind::Edge)
        .into_iter()
        .map(|e| {
            let mut b = [INF, INF, INF, -INF, -INF, -INF];
            mass::edge_box(st, e, &mut b);
            let w = tol + st.e[e.i()].tol;
            for k in 0..3 {
                b[k] -= w;
                b[k + 3] += w;
            }
            (e, b)
        })
        .collect();
    Ok(FInfo { f, owner, s, loops, uvb, b3, per: eval::periods(&st.g, s), eb })
}

/// Distance from p to a box (0 inside).
fn box_dist(b: &[f64; 6], p: V3) -> f64 {
    let mut s = 0.0;
    for k in 0..3 {
        let e = max(max(b[k] - p[k], p[k] - b[k + 3]), 0.0);
        s += e * e;
    }
    sqrt(s)
}

fn boxes_meet(a: &[f64; 6], b: &[f64; 6]) -> bool {
    (0..3).all(|k| a[k] <= b[k + 3] && b[k] <= a[k + 3])
}

/// Distance from p to the boundary edges of face f.
/// Distance from p to the face's boundary where under `cap` (else some value >= cap):
/// edges whose box is farther are not measured.
fn boundary_dist(st: &Store, fi: &FInfo, p: V3, cap: f64) -> f64 {
    let mut d = INF;
    for &(e, b) in &fi.eb {
        if box_dist(&b, p) >= min(d, cap) {
            continue;
        }
        let ed = &st.e[e.i()];
        if ed.c == NONE {
            d = min(d, dist(st.v[ed.v[0] as usize].p, p));
        } else {
            d = min(d, eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], p).1);
        }
    }
    d
}

/// Side of the face's nearest boundary use that (u, v) lies on (material is left of a
/// use's traversal), or None where that is not decided by one use: nearest at a corner,
/// or on a seam (both sides of it are the face).
fn exact_side(st: &Store, fi: &FInfo, uv: V2, p: V3) -> Option<bool> {
    let us = mass::uses(st, fi.f).ok()?;
    let mut best: Option<(f64, usize, f64)> = None;
    for (k, u) in us.iter().enumerate() {
        let ed = &st.e[u.e.i()];
        if ed.c == NONE {
            continue;
        }
        // (an edge whose box is farther than the nearest use so far is not it)
        if let (Some(b), Some((bd, ..))) = (fi.eb.iter().find(|x| x.0.idx() == u.e.idx()), best) {
            if box_dist(&b.1, p) > bd {
                continue;
            }
        }
        let (t, d) = eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], p);
        if best.map_or(true, |b| d < b.0) {
            best = Some((d, k, t));
        }
    }
    let (_, k, t) = best?;
    let u = us[k];
    if us.iter().filter(|x| x.e.idx() == u.e.idx()).count() > 1 {
        return None;
    }
    let span = abs(u.t1 - u.t0);
    if abs(t - u.t0) <= 1e-6 * span || abs(t - u.t1) <= 1e-6 * span {
        return None;
    }
    let [q, d1, _] = eval::curve2(&st.g, u.c2, t);
    let sg = if u.t1 >= u.t0 { 1.0 } else { -1.0 };
    let mut w = [uv[0] - q[0], uv[1] - q[1]];
    for k in 0..2 {
        if fi.per[k] > 0.0 {
            w[k] -= fi.per[k] * round(w[k] / fi.per[k]);
        }
    }
    let side = sg * (d1[0] * w[1] - d1[1] * w[0]);
    if side == 0.0 {
        return None;
    }
    // which side the material is on: the sampled loops, probed well clear of their
    // chord error on both sides of the curve (no assumption on loop orientation)
    let l = [-sg * d1[1], sg * d1[0]];
    let e = eval::surf(&st.g, fi.s, q[0], q[1]);
    let l3 = len(add(scale(e.su, l[0]), scale(e.sv, l[1])));
    if !(l3 > 1e-300) {
        return None;
    }
    let diag = dist([fi.b3[0], fi.b3[1], fi.b3[2]], [fi.b3[3], fi.b3[4], fi.b3[5]]);
    let probe = |k: f64| {
        let x = [q[0] + k * l[0], q[1] + k * l[1]];
        (-1i32..=1).any(|a| (-1i32..=1).any(|b| {
            if (a != 0 && fi.per[0] == 0.0) || (b != 0 && fi.per[1] == 0.0) {
                return false;
            }
            mass::inside_uv(&fi.loops, [x[0] + a as f64 * fi.per[0], x[1] + b as f64 * fi.per[1]])
        }))
    };
    // (nearer where both probes fall on one side: by a corner they can leave the face)
    for r in [1e-2, 3e-3, 1e-3] {
        let k = r * diag / l3;
        let pl = probe(k);
        if pl != probe(-k) {
            return Some((side > 0.0) == pl);
        }
    }
    None
}

/// 0 outside, 1 inside, 2 on the boundary (within tol) for a point p on the face's
/// surface with parameters uv (any period).
pub fn in_face(st: &Store, fi: &FInfo, uv: V2, p: V3, tol: f64) -> u8 {
    let diag = dist([fi.b3[0], fi.b3[1], fi.b3[2]], [fi.b3[3], fi.b3[4], fi.b3[5]]);
    let d = boundary_dist(st, fi, p, max(tol * 1.0001, 2e-3 * diag));
    if d <= tol {
        return 2;
    }
    // close to a curved boundary the sampled loops cut chords off it: the side of the
    // nearest boundary use, on the true 2D curve, decides there
    if d < 2e-3 * diag {
        if let Some(inside) = exact_side(st, fi, uv, p) {
            return inside as u8;
        }
    }
    in_poly(fi, uv) as u8
}

/// uv inside the face's sampled loops (any period). On a surface periodic in one
/// parameter a loop may wind round the period (a face holding a pole, or one whose hole
/// crosses the seam away from any seam edge: its pcurves jump a period there), so no
/// closed polygon in the plane describes it: the loops are unwrapped (consecutive samples
/// less than half a period apart) and a ray along the other parameter counts their
/// crossings, each segment taken at the period that lines it up with the point.
fn in_poly(fi: &FInfo, uv: V2) -> bool {
    let k = match (fi.per[0] > 0.0, fi.per[1] > 0.0) {
        (true, false) => 0,
        (false, true) => 1,
        _ => {
            for ku in -2i32..2 + 1 {
                for kv in -2i32..2 + 1 {
                    if (ku != 0 && fi.per[0] == 0.0) || (kv != 0 && fi.per[1] == 0.0) {
                        continue;
                    }
                    let q = [uv[0] + ku as f64 * fi.per[0], uv[1] + kv as f64 * fi.per[1]];
                    if q[0] < fi.uvb[0] - 1e-9 || q[0] > fi.uvb[1] + 1e-9 || q[1] < fi.uvb[2] - 1e-9 || q[1] > fi.uvb[3] + 1e-9 {
                        continue;
                    }
                    if mass::inside_uv(&fi.loops, q) {
                        return true;
                    }
                }
            }
            return false;
        }
    };
    // k: the periodic parameter; j: the other (the ray runs along +j)
    let (j, per) = (1 - k, fi.per[k]);
    let mut n = 0u32;
    for l in &fi.loops {
        let mut prev = l[l.len() - 1];
        // the loop's last point, unwrapped onto the first's period as the walk goes
        let mut acc = l[0][k];
        let mut a = [0.0; 2];
        a[k] = acc;
        a[j] = l[0][j];
        let mut first = true;
        for i in 0..(l.len()) + 1 {
            let c = l[i % l.len()];
            if first {
                first = false;
                prev = c;
                continue;
            }
            let mut du = c[k] - prev[k];
            du -= per * round(du / per);
            acc += du;
            let mut b = [0.0; 2];
            b[k] = acc;
            b[j] = c[j];
            prev = c;
            let (lo, hi) = if a[k] < b[k] { (a[k], b[k]) } else { (b[k], a[k]) };
            if hi > lo {
                // the copy of the point within [lo, hi)
                let m = ceil((lo - uv[k]) / per);
                let x = uv[k] + m * per;
                if x >= lo && x < hi {
                    let y = a[j] + (b[j] - a[j]) * (x - a[k]) / (b[k] - a[k]);
                    if y > uv[j] {
                        n += 1;
                    }
                }
            }
            a = b;
        }
    }
    n % 2 == 1
}

/// The first of `interior_uvs` (the deepest centre) alone, with the same scanlines,
/// crossings and order. A centre's winding number comes from its scanline's crossings to
/// its right (+1 for a segment going up, -1 down: `mass::winding_uv`'s rule), and an
/// interval whose half width cannot beat the deepest centre so far is not measured (ties
/// keep the earlier point, as the stable sort would).
fn deepest_centre(fi: &FInfo, segdist: &dyn Fn(V2) -> f64) -> Option<(f64, V2)> {
    let mut best: Option<(f64, V2)> = None;
    let mut xs: Vec<(f64, i32)> = Vec::new();
    for k in 1..16 {
        let x = k as f64 * 0.618_033_988_749_894_8;
        let frac = x - floor(x);
        let v = fi.uvb[2] + (fi.uvb[3] - fi.uvb[2]) * frac;
        xs.clear();
        for l in &fi.loops {
            for i in 0..l.len() {
                let (a, b) = (l[i], l[(i + 1) % l.len()]);
                if (a[1] <= v) != (b[1] <= v) {
                    xs.push((a[0] + (v - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), if a[1] <= v { 1 } else { -1 }));
                }
            }
        }
        crate::math::sort_by(&mut xs, |a, b| a.0 < b.0);
        // winding of a point just left of crossing i: the directions from i on
        let mut wind = alloc::vec![0i32; xs.len() + 1];
        for i in (0..xs.len()).rev() {
            wind[i] = wind[i + 1] + xs[i].1;
        }
        for i in 0..xs.len().saturating_sub(1) {
            let (w0, w1) = (xs[i].0, xs[i + 1].0);
            if 0.5 * (w1 - w0) <= best.map_or(-1.0, |b| b.0) {
                continue;
            }
            if w1 - w0 <= 0.0 || wind[i + 1] == 0 {
                continue;
            }
            let m = [0.5 * (w0 + w1), v];
            let dm = segdist(m);
            if best.map_or(true, |b| dm > b.0) {
                best = Some((dm, m));
            }
        }
    }
    best
}

/// A point well inside the face: candidates at the middle of the inside intervals of
/// several scanlines through its uv loops; the one farthest from the boundary wins.
/// Interior points of a face (uv), deepest first: (distance to the boundary, uv).
/// With `off` false only the centres are listed (the first entry is the same either way):
/// the off-centre points are wanted only when the first point lies on another boundary.
pub(crate) fn interior_uvs(fi: &FInfo, off: bool) -> Vec<(f64, V2)> {
    let mut all: Vec<(f64, V2)> = Vec::new();
    let segdist = |p: V2| -> f64 {
        let mut d = INF;
        for l in &fi.loops {
            for i in 0..l.len() {
                let (a, b) = (l[i], l[(i + 1) % l.len()]);
                let ab = [b[0] - a[0], b[1] - a[1]];
                let l2 = ab[0] * ab[0] + ab[1] * ab[1];
                let t = if l2 > 0.0 { clamp(((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / l2, 0.0, 1.0) } else { 0.0 };
                d = min(d, d2(p, [a[0] + ab[0] * t, a[1] + ab[1] * t]));
            }
        }
        sqrt(d)
    };
    if !off {
        return deepest_centre(fi, &segdist).into_iter().collect();
    }
    let best = -1.0;
    for k in 1..16 {
        // fractions spread over (0, 1) without hitting simple ratios
        let x = k as f64 * 0.618_033_988_749_894_8;
        let frac = x - floor(x);
        let v = fi.uvb[2] + (fi.uvb[3] - fi.uvb[2]) * frac;
        let mut xs: Vec<f64> = Vec::new();
        for l in &fi.loops {
            for i in 0..l.len() {
                let (a, b) = (l[i], l[(i + 1) % l.len()]);
                if (a[1] <= v) != (b[1] <= v) {
                    xs.push(a[0] + (v - a[1]) / (b[1] - a[1]) * (b[0] - a[0]));
                }
            }
        }
        crate::math::sort_by(&mut xs, |a, b| a < b);
        for w in xs.windows(2) {
            let m = [0.5 * (w[0] + w[1]), v];
            if !off && 0.5 * (w[1] - w[0]) <= best {
                continue;
            }
            if w[1] - w[0] <= 0.0 || !mass::inside_uv(&fi.loops, m) {
                continue;
            }
            let dm = segdist(m);
            all.push((dm, m));
            // off-centre points too (alternatives when the centre line is special)
            for f in [0.3, 0.7] {
                let q = [w[0] + f * (w[1] - w[0]), v];
                if mass::inside_uv(&fi.loops, q) {
                    // marked by a negative depth: never the first choice
                    all.push((-segdist(q), q));
                }
            }
        }
    }
    // centres deepest first, then the off-centre points deepest first
    let k = |x: f64| if x >= 0.0 { (0, -x) } else { (1, x) };
    crate::math::sort_by(&mut all, |a, b| k(a.0) < k(b.0));
    all
}

// ------------------------------------------------------------------ point in solid

/// Classify point p against a solid (or compound of solids, or closed shells):
/// 0 outside, 1 inside, 2 on the boundary. Ray parity over exact line/surface hits; a ray
/// that grazes a face or meets an edge is replaced by another direction.
pub fn classify(st: &Store, shape: S, p: V3, tol: f64) -> R<u8> {
    let faces = mass::face_uses(st, shape);
    let mut infos = Vec::with_capacity(faces.len());
    for &f in &faces {
        infos.push(finfo(st, f, 0, tol)?);
    }
    Ok(classify_in(st, &infos, p, tol).0)
}

/// As `classify`, for several points of one shape (its faces prepared once).
pub fn classify_all(st: &Store, shape: S, ps: &[V3], tol: f64) -> R<Vec<u8>> {
    let faces = mass::face_uses(st, shape);
    let mut infos = Vec::with_capacity(faces.len());
    for &f in &faces {
        infos.push(finfo(st, f, 0, tol)?);
    }
    Ok(ps.iter().map(|p| classify_in(st, &infos, *p, tol).0).collect())
}

/// As `classify`, over prepared faces; also returns the face index for ON.
fn classify_in(st: &Store, faces: &[FInfo], p: V3, tol: f64) -> (u8, usize) {
    let mut bb = [INF, INF, INF, -INF, -INF, -INF];
    for fi in faces {
        for k in 0..3 {
            bb[k] = min(bb[k], fi.b3[k]);
            bb[k + 3] = max(bb[k + 3], fi.b3[k + 3]);
        }
    }
    // on the boundary
    for (i, fi) in faces.iter().enumerate() {
        if (0..3).any(|k| p[k] < fi.b3[k] - tol || p[k] > fi.b3[k + 3] + tol) {
            continue;
        }
        let mut h = None;
        if abs(isect::fval(&st.g, fi.s, p, &mut h).0) <= tol {
            let (u, v, _) = eval::invert(&st.g, fi.s, p, h, [-1e9, 1e9, -1e9, 1e9]);
            // lenient: coincident faces agree only to within their loops' sampling, so
            // the sampled loops count here too
            if in_face(st, fi, [u, v], p, tol) != 0 || in_poly(fi, [u, v]) {
                return (2, i);
            }
        }
    }
    if (0..3).any(|k| p[k] < bb[k] || p[k] > bb[k + 3]) {
        return (0, 0);
    }
    let diag = dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]);
    const DIRS: [V3; 6] = [[0.5773, 0.5774, 0.5775], [-0.7071, 0.2357, 0.6667], [0.267, -0.8018, 0.5345], [0.1, 0.2, -0.9747], [-0.6, -0.64, -0.48], [0.9285, -0.2785, 0.2459]];
    'dirs: for d in DIRS {
        let d = unit(d, 1e-300).unwrap();
        let l = diag * 2.0 + 1.0;
        let mut n = 0u32;
        for fi in faces {
            // ray segment box against face box
            let (mut t0, mut t1) = (0.0, l);
            for k in 0..3 {
                if abs(d[k]) < 1e-300 {
                    if p[k] < fi.b3[k] || p[k] > fi.b3[k + 3] {
                        t1 = -1.0;
                    }
                } else {
                    let (a, b) = ((fi.b3[k] - p[k]) / d[k], (fi.b3[k + 3] - p[k]) / d[k]);
                    t0 = max(t0, min(a, b));
                    t1 = min(t1, max(a, b));
                }
            }
            if t1 < t0 {
                continue;
            }
            for h in isect::line_surf(&st.g, p, d, max(0.0, t0 - tol), t1 + tol, fi.s, tol * 0.1) {
                if h.t <= tol {
                    continue;
                }
                match in_face(st, fi, h.uv, h.p, tol * 10.0) {
                    0 => {}
                    1 if !h.tangent => {
                        // grazing incidence is ambiguous too
                        let e = eval::surf(&st.g, fi.s, h.uv[0], h.uv[1]);
                        let nn = unit(eval::normal(&e), 1e-300).unwrap_or(d);
                        if abs(dot(nn, d)) < 1e-3 {
                            continue 'dirs;
                        }
                        n += 1;
                    }
                    _ => continue 'dirs,
                }
            }
        }
        return ((n & 1) as u8, 0);
    }
    (0, 0)
}

// ------------------------------------------------------------------ the pipeline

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

#[derive(Clone, Copy)]
struct Piece {
    e: S,
    v: [u32; 2],
    /// original edge it was cut from (pcurves copied), NONE for section edges
    src: u32,
}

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

struct B<'a> {
    st: &'a mut Store,
    tol: f64,
    args: Vec<S>,
    faces: Tab<FInfo>,
    /// vertex pool: (point, vertex index); `canon` maps original vertices
    pool: Vec<(V3, u32)>,
    canon: IdMap,
    /// edge index -> slot in `splits`
    eslot: IdMap,
    edges: Tab<(S, u32)>, // (edge, owner)
    splits: Tab<Vec<(f64, u32)>>,
    /// edge slot -> its pieces (piece id, same direction, range on the original edge)
    epieces: Tab<Vec<(u32, bool, f64, f64)>>,
    pieces: Tab<Piece>,
    pending: Vec<(usize, usize, isect::Branch, Vec<(f64, u32)>, [f64; 6])>,
    pkeys: Vec<(u64, u32)>,
    /// (edge slot, face index, vertex) edge/face hits
    hits: Vec<(u32, u32, u32)>,
    /// (edge slot, face index) edges lying in a face's surface
    on: Vec<(u32, u32)>,
    /// face index -> internal (section / imprint) pieces
    inner: Tab<Vec<u32>>,
    /// section pieces with the face pair that generated them
    sections: Vec<(u32, u32, u32)>,
    op: u32,
    /// argument pairs whose faces are not intersected surface with surface (they meet
    /// only along edges they share, where they are tangent: those edges are their
    /// intersection, imprinted by the edge/face stage)
    skip: Vec<(usize, usize)>,
}

impl<'a> B<'a> {
    fn vtx(&mut self, p: V3) -> R<u32> {
        self.vtx_r(p, self.tol)
    }

    /// Pool vertex within `r` (plus its tolerance) of p, or a new one.
    fn vtx_r(&mut self, p: V3, r: f64) -> R<u32> {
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
        #[cfg(feature = "debug")]
        unsafe {
            #[allow(static_mut_refs)]
            VSRC.push((v, SRC));
        }
        Ok(v)
    }

    /// The vertex of a meeting at p known to within r along the meeting: the nearest pool
    /// vertex within r that also lies on both meeting entities within their tolerances
    /// (`off` gives its distance from them, None when beyond), or a new vertex at p.
    /// Returns the vertex and whether it was an existing one.
    fn vtx_meet(&mut self, p: V3, r: f64, off: &dyn Fn(&Store, V3, f64) -> Option<f64>) -> R<(u32, bool)> {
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

    fn slot(&self, e: S) -> u32 {
        self.eslot.get(e.idx()).unwrap_or(NONE)
    }

    fn add_split(&mut self, slot: u32, t: f64, v: u32) {
        let s = &mut self.splits[slot as usize];
        if !s.iter().any(|x| x.1 == v) {
            s.push((t, v));
        }
    }

    /// Register a piece (v0 -> v1 along edge e, whose midpoint is m); an existing piece
    /// with the same ends and midpoint is returned instead (same direction flag).
    fn piece(&mut self, e: S, v: [u32; 2], m: V3, src: u32) -> (u32, bool) {
        let key = pkey(v);
        let lo = self.pkeys.partition_point(|x| x.0 < key);
        let mut i = lo;
        while i < self.pkeys.len() && self.pkeys[i].0 == key {
            let pid = self.pkeys[i].1;
            let pe = self.pieces[pid as usize].e;
            if self.st.e[pe.i()].c != NONE && self.st.e[e.i()].c != NONE {
                let ed = self.st.e[pe.i()];
                let d = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], m).1;
                if d <= 10.0 * self.tol + ed.tol {
                    let ne = self.st.e[e.i()];
                    let dm = eval::curve(&self.st.g, ne.c, 0.5 * (ne.t[0] + ne.t[1])).d1;
                    return (pid, self.same_dir(pid, v, m, if e.rev() { scale(dm, -1.0) } else { dm }));
                }
            }
            i += 1;
        }
        self.pieces.push(Piece { e, v, src });
        let id = self.pieces.len() as u32 - 1;
        self.pkeys.insert(lo, (key, id));
        (id, true)
    }

    fn init(&mut self) -> R<()> {
        for (k, &a) in self.args.clone().iter().enumerate() {
            for f in mass::face_uses(self.st, a) {
                let fi = finfo(self.st, f, k as u32, self.tol)?;
                self.faces.push(fi);
            }
            for v in self.st.explore(a, Kind::Vertex) {
                let p = self.st.v[v.i()].p;
                let c = {
                    let mut found = NONE;
                    for &(q, w) in &self.pool {
                        if dist(p, q) <= self.tol + self.st.v[w as usize].tol + self.st.v[v.i()].tol {
                            found = w;
                            break;
                        }
                    }
                    if found == NONE {
                        self.pool.push((p, v.idx()));
                        v.idx()
                    } else {
                        let d = dist(p, self.st.v[found as usize].p) + self.st.v[v.i()].tol;
                        crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, found), d * 1.01);
                        found
                    }
                };
                self.canon.insert(v.idx(), c);
            }
            for e in self.st.explore(a, Kind::Edge) {
                if self.eslot.get(e.idx()).is_none() {
                    self.eslot.insert(e.idx(), self.edges.len() as u32);
                    self.edges.push((e.fwd(), k as u32));
                    self.splits.push(Vec::new());
                }
            }
        }
        self.inner = Tab((0..self.faces.len()).map(|_| Vec::new()).collect());
        Ok(())
    }

    fn cv(&self, v: u32) -> u32 {
        self.canon.get(v).unwrap_or(v)
    }

    // ---------------------------------------------------------- 1. edge / face

    fn edge_face(&mut self) -> R<()> {
        let tol = self.tol;
        // boxes of the faces' boundary edges (for the crossings of edges lying in a face)
        let mut boxes: alloc::collections::BTreeMap<u32, [f64; 6]> = alloc::collections::BTreeMap::new();
        for slot in 0..self.edges.len() {
            let (e, owner) = self.edges[slot];
            let ed = self.st.e[e.i()];
            if ed.c == NONE {
                continue;
            }
            let mut eb = [INF, INF, INF, -INF, -INF, -INF];
            mass::edge_box(self.st, e, &mut eb);
            for fidx in 0..self.faces.len() {
                if self.faces[fidx].owner == owner || !boxes_meet(&eb, &self.faces[fidx].b3) {
                    continue;
                }
                let s = self.faces[fidx].s;
                let ftol = tol + ed.tol;
                match isect::curve_surf(&self.st.g, ed.c, ed.t[0], ed.t[1], s, ftol) {
                    None => {
                        self.on.push((slot as u32, fidx as u32));
                        // crossings with the face's boundary edges
                        let f = self.faces[fidx].f;
                        for e2 in self.st.explore(f, Kind::Edge) {
                            let ed2 = self.st.e[e2.i()];
                            if ed2.c == NONE {
                                continue;
                            }
                            // edges whose boxes are apart cannot cross
                            let b2 = *boxes.entry(e2.idx()).or_insert_with(|| {
                                let mut b = [INF, INF, INF, -INF, -INF, -INF];
                                mass::edge_box(self.st, e2, &mut b);
                                b
                            });
                            let m = ftol + ed2.tol;
                            if (0..3).any(|k| b2[k] > eb[k + 3] + m || eb[k] > b2[k + 3] + m) {
                                continue;
                            }
                            let g = &self.st.g;
                            let ca = |t: f64| {
                                let d = eval::curve(g, ed.c, t);
                                (d.p, d.d1)
                            };
                            let cb = |t: f64| {
                                let d = eval::curve(g, ed2.c, t);
                                (d.p, d.d1)
                            };
                            let xs = match (g.curves[ed.c as usize], g.curves[ed2.c as usize]) {
                                // two lines: their closest points (parallel ones overlap or
                                // miss; the general search handles those)
                                (crate::geom::Curve::Line { o: o1, d: d1 }, crate::geom::Curve::Line { o: o2, d: d2 }) if 1.0 - dot(d1, d2) * dot(d1, d2) > 1e-12 => {
                                    let w = sub(o1, o2);
                                    let (bb, dd, ee) = (dot(d1, d2), dot(d1, w), dot(d2, w));
                                    let den = 1.0 - bb * bb;
                                    let (s1, s2) = ((bb * ee - dd) / den, (ee - bb * dd) / den);
                                    let inr = |t: f64, r: [f64; 2]| t >= r[0] - m && t <= r[1] + m;
                                    let dd_ = dist(madd(o1, d1, s1), madd(o2, d2, s2));
                                    if dd_ <= m && inr(s1, ed.t) && inr(s2, ed2.t) {
                                        alloc::vec![(s1.clamp(ed.t[0], ed.t[1]), s2.clamp(ed2.t[0], ed2.t[1]), dd_)]
                                    } else {
                                        Vec::new()
                                    }
                                }
                                _ => match isect::coplanar(g, ed.c, ed.t, ed2.c, ed2.t, m) {
                                    Some(v) => v,
                                    None => isect::curve_curve(&ca, ed.t, &cb, ed2.t, m),
                                },
                            };
                            for (ta, tb, _) in xs {
                                let p = eval::curve_pt(&self.st.g, ed.c, ta);
#[cfg(feature = "debug")]
                                unsafe {
                                    SRC = 1;
                                }
                                // the meeting is known to within its contact band along the
                                // curves: an existing vertex there on both curves is it (the
                                // splits then go at that vertex's own parameters)
                                let r = isect::band_curve_curve(&self.st.g, ed.c, ta, ed2.c, tb, m);
                                let (c1, c2, r1, r2, ea_, eb_) = (ed.c, ed2.c, ed.t, ed2.t, ftol, tol + ed2.tol);
                                let off = |st: &Store, q: V3, vt: f64| -> Option<f64> {
                                    let (a, b) = (eval::project_curve(&st.g, c1, r1[0], r1[1], q).1, eval::project_curve(&st.g, c2, r2[0], r2[1], q).1);
                                    (a <= ea_ + vt && b <= eb_ + vt).then(|| a.max(b))
                                };
                                let (v, old) = self.vtx_meet(p, if r.is_finite() { r } else { m }, &off)?;
                                let (ta, tb) = if old {
                                    let q = self.st.v[v as usize].p;
                                    (eval::project_curve(&self.st.g, c1, r1[0], r1[1], q).0, eval::project_curve(&self.st.g, c2, r2[0], r2[1], q).0)
                                } else {
                                    (ta, tb)
                                };
                                self.add_split(slot as u32, ta, v);
                                let s2 = self.slot(e2);
                                if s2 != NONE {
                                    self.add_split(s2, tb, v);
                                }
                            }
                        }
                    }
                    Some(mut hs) => {
                        // end points on the surface (within tolerance) count as hits
                        for (k, t) in [(0usize, ed.t[0]), (1, ed.t[1])] {
                            let p = self.st.v[ed.v[k] as usize].p;
                            let mut h = None;
                            if abs(isect::fval(&self.st.g, s, p, &mut h).0) <= ftol + self.st.v[ed.v[k] as usize].tol && !hs.iter().any(|x| abs(x.t - t) < 1e-9 * (1.0 + abs(t))) {
                                let (u, v, _) = eval::invert(&self.st.g, s, p, h, [-1e9, 1e9, -1e9, 1e9]);
                                hs.push(isect::Hit { t, p, uv: [u, v], tangent: false });
                            }
                        }
                        for h in hs {
                            let w = in_face(self.st, &self.faces[fidx], h.uv, h.p, ftol);
                            if w == 0 {
                                continue;
                            }
                            // the hit is known to within its contact band (a tangential
                            // contact's is about sqrt(2 e / dk)): an existing vertex there on
                            // the edge and the surface is it, split at its own parameter
                            let r = isect::band_curve_surf(&self.st.g, ed.c, h.t, s, h.uv, ftol);
                            let (cc_, rr) = (ed.c, ed.t);
                            let off = |st: &Store, q: V3, vt: f64| -> Option<f64> {
                                let a = eval::project_curve(&st.g, cc_, rr[0], rr[1], q).1;
                                let b = eval::invert(&st.g, s, q, None, [-1e9, 1e9, -1e9, 1e9]).2;
                                (a <= ftol + vt && b <= tol + vt).then(|| a.max(b))
                            };
                            let (v, old) = self.vtx_meet(h.p, if r.is_finite() { r } else { ftol }, &off)?;
                            let mut h = h;
                            if old {
                                h.t = eval::project_curve(&self.st.g, cc_, rr[0], rr[1], self.st.v[v as usize].p).0;
                            }
                            self.add_split(slot as u32, h.t, v);
                            self.hits.push((slot as u32, fidx as u32, v));
                            if w == 2 {
                                // on the face's boundary: split that edge too
                                let f = self.faces[fidx].f;
                                for e2 in self.st.explore(f, Kind::Edge) {
                                    let ed2 = self.st.e[e2.i()];
                                    if ed2.c == NONE {
                                        continue;
                                    }
                                    let (tb, d) = eval::project_curve(&self.st.g, ed2.c, ed2.t[0], ed2.t[1], h.p);
                                    if d <= ftol + ed2.tol {
                                        let s2 = self.slot(e2);
                                        if s2 != NONE {
                                            self.add_split(s2, tb, v);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------- 2. pieces

    fn cut_edges(&mut self) -> R<()> {
        self.epieces = Tab((0..self.edges.len()).map(|_| Vec::new()).collect());
        for slot in 0..self.edges.len() {
            let (e, _) = self.edges[slot];
            let ed = self.st.e[e.i()];
            let (v0, v1) = (self.cv(ed.v[0]), self.cv(ed.v[1]));
            if ed.c == NONE {
                // degenerate edges stay local to their face; a merged pole vertex gives a
                // copy on the merged vertex (same 2D curves)
                let x = if v0 == ed.v[0] {
                    e
                } else {
                    let vs = S::new(Kind::Vertex, v0);
                    let x = self.st.edge(NONE, ed.t[0], ed.t[1], vs, vs, ed.tol)?;
                    let mut i = ed.pc;
                    while i != NONE {
                        let pc = self.st.pc[i as usize];
                        self.st.add_pcurve(x, pc.s, pc.c)?;
                        i = pc.next;
                    }
                    x
                };
                let id = self.pieces.len() as u32;
                self.pieces.push(Piece { e: x, v: [v0, v1], src: e.idx() });
                self.epieces[slot].push((id, true, ed.t[0], ed.t[1]));
                continue;
            }
            // a split at the edge's own end vertex is no split (tangential contacts give
            // only approximate parameters there)
            let mut sp: Vec<(f64, u32)> = self.splits[slot].iter().copied().filter(|&(_, v)| v != v0 && v != v1).collect();
            sp.retain(|&(t, _)| t > ed.t[0] && t < ed.t[1]);
            crate::math::sort_by(&mut sp, |a, b| a.0 < b.0);
            sp.dedup_by(|a, b| a.1 == b.1);
            let mut ts = alloc::vec![(ed.t[0], v0)];
            ts.extend(sp);
            ts.push((ed.t[1], v1));
            let unchanged = ts.len() == 2 && v0 == ed.v[0] && v1 == ed.v[1];
            for k in 0..ts.len() - 1 {
                let (ta, va) = ts[k];
                let (tb, vb) = ts[k + 1];
                if tb - ta <= 1e-12 * (1.0 + abs(ta)) {
                    continue;
                }
                let m = eval::curve_pt(&self.st.g, ed.c, 0.5 * (ta + tb));
                let ne = if unchanged {
                    e
                } else {
                    // a candidate; only created if no existing piece matches
                    S::NONE
                };
                let (pid, same) = if ne != S::NONE {
                    self.piece(ne, [va, vb], m, e.idx())
                } else {
                    // look up first with a probe edge = the original (same curve)
                    let probe = self.piece_lookup([va, vb], m, scale(eval::curve(&self.st.g, ed.c, 0.5 * (ta + tb)).d1, if tb >= ta { 1.0 } else { -1.0 }));
                    match probe {
                        Some(r) => r,
                        None => {
                            let x = self.st.edge(ed.c, ta, tb, S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb), ed.tol)?;
                            for v in [va, vb] {
                                crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), ed.tol);
                            }
                            // pcurves: same parameter, so the original 2D curves serve
                            let mut i = ed.pc;
                            while i != NONE {
                                let pc = self.st.pc[i as usize];
                                self.st.add_pcurve(x, pc.s, pc.c)?;
                                i = pc.next;
                            }
                            self.piece(x, [va, vb], m, e.idx())
                        }
                    }
                };
                self.epieces[slot].push((pid, same, ta, tb));
            }
        }
        Ok(())
    }

    fn piece_lookup(&self, v: [u32; 2], m: V3, dm: V3) -> Option<(u32, bool)> {
        let key = pkey(v);
        let mut i = self.pkeys.partition_point(|x| x.0 < key);
        while i < self.pkeys.len() && self.pkeys[i].0 == key {
            let pid = self.pkeys[i].1;
            let ed = self.st.e[self.pieces[pid as usize].e.i()];
            if ed.c != NONE && eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], m).1 <= 10.0 * self.tol + ed.tol {
                return Some((pid, self.same_dir(pid, v, m, dm)));
            }
            i += 1;
        }
        None
    }

    /// Whether a piece from v[0] to v[1] through m (direction dm there) runs the way the
    /// registered piece pid does: by its end vertices, or for a closed piece (both ends
    /// one vertex, where they cannot tell) by the two curves' directions at m.
    fn same_dir(&self, pid: u32, v: [u32; 2], m: V3, dm: V3) -> bool {
        let pc = &self.pieces[pid as usize];
        if v[0] != v[1] {
            return pc.v == v;
        }
        let pe = pc.e;
        let ed = self.st.e[pe.i()];
        let t = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], m).0;
        let d = eval::curve(&self.st.g, ed.c, t).d1;
        dot(if pe.rev() { scale(d, -1.0) } else { d }, dm) >= 0.0
    }

    // ---------------------------------------------------------- 3. face / face

    fn sections(&mut self) -> R<()> {
        let tol = self.tol;
        let n = self.faces.len();
        let mut pending: Vec<(usize, usize, isect::Branch, Vec<(f64, u32)>, [f64; 6])> = Vec::new();
        for a in 0..n {
            for b in a + 1..n {
                if self.faces[a].owner == self.faces[b].owner || !boxes_meet(&self.faces[a].b3, &self.faces[b].b3) {
                    continue;
                }
                let (oa, ob) = (self.faces[a].owner as usize, self.faces[b].owner as usize);
                if self.skip.iter().any(|&(x, y)| (x, y) == (oa, ob) || (y, x) == (oa, ob)) {
                    continue;
                }
                let (fa, fb) = (&self.faces[a], &self.faces[b]);
                let mut bx = [0.0; 6];
                for k in 0..3 {
                    bx[k] = max(fa.b3[k], fb.b3[k]) - tol;
                    bx[k + 3] = min(fa.b3[k + 3], fb.b3[k + 3]) + tol;
                }
                let grow = |b: [f64; 4], per: [f64; 2]| -> [f64; 4] {
                    let (du, dv) = (0.02 * (b[1] - b[0]) + 1e-9, 0.02 * (b[3] - b[2]) + 1e-9);
                    let mut r = [b[0] - du, b[1] + du, b[2] - dv, b[3] + dv];
                    if per[0] > 0.0 && r[1] - r[0] > per[0] {
                        r[1] = r[0] + per[0];
                    }
                    if per[1] > 0.0 && r[3] - r[2] > per[1] {
                        r[3] = r[2] + per[1];
                    }
                    r
                };
                // a NURBS is not extrapolated past its domain (the extension is not the
                // surface, and its distance function clamps there)
                let clampd = |st: &Store, s: u32, mut r: [f64; 4]| -> [f64; 4] {
                    if let crate::geom::Surf::Nurbs(h) = &st.g.surfs[s as usize] {
                        for d in 0..2 {
                            if h.closed & (1 << d) == 0 {
                                let dm = st.g.domain(h, d);
                                r[2 * d] = r[2 * d].max(dm[0]);
                                r[2 * d + 1] = r[2 * d + 1].min(dm[1]);
                            }
                        }
                    }
                    r
                };
                let (ba, bb) = (clampd(self.st, fa.s, grow(fa.uvb, fa.per)), clampd(self.st, fb.s, grow(fb.uvb, fb.per)));
                let (sa, sb) = (fa.s, fb.s);
                // where either face's edges cross the other face: on both surfaces, seeds
                // for tracing (a section too small for the seed grid passes through them)
                let at: Vec<V3> = {
                    let ea: Vec<u32> = self.st.explore(fa.f, Kind::Edge).iter().map(|e| e.idx()).collect();
                    let eb: Vec<u32> = self.st.explore(fb.f, Kind::Edge).iter().map(|e| e.idx()).collect();
                    let mut at = Vec::new();
                    for h in &self.hits {
                        let ei = self.edges[h.0 as usize].0.idx();
                        if (h.1 as usize == b && ea.contains(&ei)) || (h.1 as usize == a && eb.contains(&ei)) {
                            at.push(self.st.v[h.2 as usize].p);
                        }
                    }
                    at
                };
                let res = isect::surf_surf_at(&mut self.st.g, sa, ba, sb, bb, &bx, tol, &at)?;
                let Ss::Curves(brs) = res else { continue };
                // branches crossing each other (e.g. the two ellipses of equal cylinders)
                let mut extra: Vec<Vec<(f64, u32)>> = brs.iter().map(|_| Vec::new()).collect();
                for i in 0..brs.len() {
                    for j in i + 1..brs.len() {
                        let g = &self.st.g;
                        let (ci, cj) = (brs[i].c, brs[j].c);
                        let fa_ = |t: f64| { let d = eval::curve(g, ci, t); (d.p, d.d1) };
                        let fb_ = |t: f64| { let d = eval::curve(g, cj, t); (d.p, d.d1) };
                        // two lines: their closest points, exactly (the general search
                        // is approximate where they meet at their ends, as at a cone's apex)
                        let xs = match (g.curves[ci as usize], g.curves[cj as usize]) {
                            (crate::geom::Curve::Line { o: o1, d: d1 }, crate::geom::Curve::Line { o: o2, d: d2 }) => {
                                let w = sub(o1, o2);
                                let (bb, dd, ee) = (dot(d1, d2), dot(d1, w), dot(d2, w));
                                let den = 1.0 - bb * bb;
                                let mut v = Vec::new();
                                if den > 1e-12 {
                                    let (s1, s2) = ((bb * ee - dd) / den, (ee - bb * dd) / den);
                                    let inr = |t: f64, r: [f64; 2]| t >= r[0] - tol && t <= r[1] + tol;
                                    if dist(madd(o1, d1, s1), madd(o2, d2, s2)) <= tol && inr(s1, brs[i].t) && inr(s2, brs[j].t) {
                                        v.push((s1.clamp(brs[i].t[0], brs[i].t[1]), s2.clamp(brs[j].t[0], brs[j].t[1]), 0.0));
                                    }
                                }
                                v
                            }
                            // boxes apart by more than tol: no crossing
                            _ if match (eval::curve_hull(g, ci, brs[i].t[0], brs[i].t[1]), eval::curve_hull(g, cj, brs[j].t[0], brs[j].t[1])) {
                                (Some(x), Some(y)) => (0..3).any(|k| x[k] > y[k + 3] + tol || y[k] > x[k + 3] + tol),
                                _ => false,
                            } => Vec::new(),
                            _ => isect::curve_curve(&fa_, brs[i].t, &fb_, brs[j].t, tol),
                        };
                        for (ti, tj, _) in xs {
                            let p = eval::curve_pt(&self.st.g, ci, ti);
#[cfg(feature = "debug")]
                            unsafe {
                                SRC = 3;
                            }
                            let v = self.vtx(p)?;
                            self.split_on_edges(&[a, b], v);
                            extra[i].push((ti, v));
                            extra[j].push((tj, v));
                        }
                    }
                }
                for (br, ex) in brs.into_iter().zip(extra) {
                    pending.push((a, b, br, ex, bx));
                }
            }
        }
        // with three or more arguments, a branch of faces a, b can cross a face c of a
        // third argument inside all three faces: no edge passes there, so the point is
        // made a vertex here, before any branch is cut, so every branch through it
        // (a-b, a-c, b-c) is split there
        if self.args.len() > 2 {
            for (a, b, br, _, bx) in &pending {
                let (oa, ob) = (self.faces[*a].owner, self.faces[*b].owner);
                for c in 0..n {
                    let fc = &self.faces[c];
                    if fc.owner == oa || fc.owner == ob || !boxes_meet(bx, &fc.b3) {
                        continue;
                    }
                    let Some(hs) = isect::curve_surf(&self.st.g, br.c, br.t[0], br.t[1], fc.s, tol) else { continue };
                    for h in hs {
                        let inside = |x: usize, st: &Store, faces: &[FInfo]| -> bool {
                            let (u, v, _) = eval::invert(&st.g, faces[x].s, h.p, None, [-1e9, 1e9, -1e9, 1e9]);
                            in_face(st, &faces[x], [u, v], h.p, 10.0 * tol) == 1
                        };
                        // strictly inside: on a boundary the edge/face hits already did it
                        if inside(c, self.st, &self.faces) && inside(*a, self.st, &self.faces) && inside(*b, self.st, &self.faces) {
                            let v = self.vtx(h.p)?;
                            self.split_on_edges(&[*a, *b, c], v);
                        }
                    }
                }
            }
        }
        self.pending = pending;
        Ok(())
    }

    /// Cut the branches found by `sections` into pieces (after the edges are cut, so a
    /// piece along an edge is that edge's piece).
    fn branches(&mut self) -> R<()> {
        for (a, b, br, ex, _) in core::mem::take(&mut self.pending) {
            self.branch(a, b, br, ex)?;
        }
        Ok(())
    }

    /// A vertex made where sections cross lies on an edge of one of `fs` when the
    /// crossing is on that face's boundary (sections running along the edge): the edge
    /// is split there too, so its pieces and the sections' pieces end at the same
    /// vertices and are one piece each.
    fn split_on_edges(&mut self, fs: &[usize], v: u32) {
        let p = self.st.v[v as usize].p;
        let r = self.tol + self.st.v[v as usize].tol;
        for &x in fs {
            for e in self.st.explore(self.faces[x].f, Kind::Edge) {
                let slot = self.slot(e);
                let ed = self.st.e[e.i()];
                if slot == NONE || ed.c == NONE || ed.v.contains(&v) {
                    continue;
                }
                let (t, d) = eval::project_curve(&self.st.g, ed.c, ed.t[0], ed.t[1], p);
                if d <= r + ed.tol {
                    self.add_split(slot, t, v);
                }
            }
        }
    }

    /// Cut one intersection branch of faces a, b into section edges.
    fn branch(&mut self, a: usize, b: usize, br: isect::Branch, extra: Vec<(f64, u32)>) -> R<()> {
        let tol = self.tol;
        let g = &self.st.g;
        // vertices on this branch: edge/face hits of a's edges on b and b's edges on a,
        // plus crossings with other branches
        let mut ps: Vec<(f64, u32)> = extra;
        // only points in both faces' boxes can be on the branch's pieces (which lie in
        // both faces): the projections (the costly part) are spared the rest
        let (ba, bb) = (self.faces[a].b3, self.faces[b].b3);
        let near = |p: V3, m: f64| (0..3).all(|k| p[k] >= ba[k].max(bb[k]) - m && p[k] <= ba[k + 3].min(bb[k + 3]) + m);
        let ea: Vec<u32> = self.st.explore(self.faces[a].f, Kind::Edge).iter().map(|x| x.idx()).collect();
        let eb: Vec<u32> = self.st.explore(self.faces[b].f, Kind::Edge).iter().map(|x| x.idx()).collect();
        for &(slot, fidx, v) in &self.hits {
            let owner_face = |x: usize| self.faces[x].owner;
            let (fe, ff) = (self.edges[slot as usize].1, fidx as usize);
            let rel = (ff == b && fe == owner_face(a)) || (ff == a && fe == owner_face(b));
            if !rel {
                continue;
            }
            // the edge must belong to the other face of the pair
            let e = self.edges[slot as usize].0;
            if !(if ff == b { &ea } else { &eb }).contains(&e.idx()) {
                continue;
            }
            let p = self.st.v[v as usize].p;
            if !near(p, 10.0 * tol + self.st.v[v as usize].tol) {
                continue;
            }
            let (t, d) = eval::project_curve(g, br.c, br.t[0], br.t[1], p);
            if d <= 10.0 * tol + self.st.v[v as usize].tol {
                ps.push((t, v));
            }
        }
        // any other vertex on the branch inside both faces (crossings of imprinted
        // edges, tangential contacts) cuts it too
        for k in 0..self.pool.len() {
            let (p, v) = self.pool[k];
            if ps.iter().any(|x| x.1 == v) {
                continue;
            }
            let vt = self.st.v[v as usize].tol;
            if !near(p, 10.0 * tol + vt) {
                continue;
            }
            let (t, d) = eval::project_curve(&self.st.g, br.c, br.t[0], br.t[1], p);
            if d > 10.0 * tol + vt {
                continue;
            }
            let inside = |x: usize| {
                let fi = &self.faces[x];
                let (u, w, _) = eval::invert(&self.st.g, fi.s, p, None, [-1e9, 1e9, -1e9, 1e9]);
                in_face(self.st, fi, [u, w], p, 10.0 * tol + vt) != 0
            };
            if inside(a) && inside(b) {
                ps.push((t, v));
            }
        }
        // an open branch ending at a tangential contact (where arms of the curve cross,
        // e.g. a lobe through the contact and back to it): the end is a vertex, at each
        // end it meets, even when the projection found the vertex at the other end only
        if !br.closed {
            for te in br.t {
                let pe = eval::curve_pt(&self.st.g, br.c, te);
                let g = &self.st.g;
                // the same point again only if the curve goes away in between
                let near = |x: &(f64, u32)| dist(self.st.v[x.1 as usize].p, pe) <= 10.0 * tol + self.st.v[x.1 as usize].tol;
                let away = |x: &(f64, u32)| dist(eval::curve_pt(g, br.c, 0.5 * (x.0 + te)), pe) > 10.0 * tol + self.st.v[x.1 as usize].tol;
                if ps.iter().any(|x| near(x) && !away(x)) {
                    continue;
                }
                if let Some(&(_, v)) = ps.iter().find(|x| near(x) && away(x)) {
                    ps.push((te, v));
                    continue;
                }
                let inside = |x: usize| {
                    let fi = &self.faces[x];
                    let (u, w, _) = eval::invert(&self.st.g, fi.s, pe, None, [-1e9, 1e9, -1e9, 1e9]);
                    in_face(self.st, fi, [u, w], pe, 10.0 * tol) == 1
                };
                if inside(a) && inside(b) {
                    let v = self.vtx(pe)?;
                    ps.push((te, v));
                }
            }
        }
        // a traced closed branch is a B-spline over one period, not periodic: fitted again
        // to start at its first vertex, so no piece runs past its end
        let mut br = br;
        if br.closed && !ps.is_empty() && matches!(self.st.g.curves[br.c as usize], crate::geom::Curve::Nurbs(_)) {
            let per = br.t[1] - br.t[0];
            let (t0, v0) = ps.iter().fold(ps[0], |a, &b| if b.0 < a.0 { b } else { a });
            if t0 - br.t[0] > 1e-9 * per && br.t[1] - t0 > 1e-9 * per {
                let (sa, sb) = (self.faces[a].s, self.faces[b].s);
                br = isect::restart_closed(&mut self.st.g, &br, t0, sa, sb, tol)?;
                let g = &self.st.g;
                for x in ps.iter_mut() {
                    x.0 = if x.1 == v0 { br.t[0] } else { eval::project_curve(g, br.c, br.t[0], br.t[1], self.st.v[x.1 as usize].p).0 };
                }
            }
        }
        crate::math::sort_by(&mut ps, |x, y| x.0 < y.0);
        ps.dedup_by(|x, y| x.1 == y.1);
        let g = &self.st.g;
        let per = if br.closed { br.t[1] - br.t[0] } else { 0.0 };
        if br.closed && ps.len() > 1 {
            // same vertex at both ends of the period
            if ps[0].1 == ps[ps.len() - 1].1 {
                ps.pop();
            }
        }
        // pieces
        let mut segs: Vec<(f64, f64, u32, u32)> = Vec::new();
        if br.closed {
            if ps.is_empty() {
                let p = eval::curve_pt(g, br.c, br.t[0]);
                segs.push((br.t[0], br.t[1], NONE, NONE));
                let _ = p;
            } else {
                for k in 0..ps.len() {
                    let (ta, va) = ps[k];
                    let (mut tb, vb) = ps[(k + 1) % ps.len()];
                    if k + 1 == ps.len() {
                        tb += per;
                    }
                    segs.push((ta, tb, va, vb));
                }
            }
        } else {
            for k in 0..ps.len().saturating_sub(1) {
                segs.push((ps[k].0, ps[k + 1].0, ps[k].1, ps[k + 1].1));
            }
        }
        // a traced closed branch is a B-spline over one period, not periodic: a piece
        // running past its end is split there (at a new vertex) instead of extrapolated
        if br.closed && !ps.is_empty() && matches!(g.curves[br.c as usize], crate::geom::Curve::Nurbs(_)) {
            let eps = 1e-9 * per;
            let mut s2 = Vec::new();
            for (ta, tb, va, vb) in segs {
                if tb <= br.t[1] + eps {
                    s2.push((ta, tb, va, vb));
                } else if ta >= br.t[1] - eps {
                    s2.push((ta - per, tb - per, va, vb));
                } else if tb - per <= br.t[0] + eps {
                    s2.push((ta, br.t[1], va, vb));
                } else {
                    let w = self.vtx(eval::curve_pt(&self.st.g, br.c, br.t[0]))?;
                    s2.push((ta, br.t[1], va, w));
                    s2.push((br.t[0], tb - per, w, vb));
                }
            }
            segs = s2;
        }
        for (ta, tb, va, vb) in segs {
            if tb - ta <= 1e-12 * (1.0 + abs(ta)) {
                continue;
            }
            let m = eval::curve_pt(&self.st.g, br.c, 0.5 * (ta + tb));
            let ok = |x: usize, st: &Store, faces: &[FInfo]| -> bool {
                let (u, v, _) = eval::invert(&st.g, faces[x].s, m, None, [-1e9, 1e9, -1e9, 1e9]);
                in_face(st, &faces[x], [u, v], m, 10.0 * tol) != 0
            };
            if !ok(a, self.st, &self.faces) || !ok(b, self.st, &self.faces) {
                continue;
            }
#[cfg(feature = "debug")]
            unsafe {
                SRC = 4;
            }
            let (va, vb) = if va == NONE {
                let v = self.vtx(eval::curve_pt(&self.st.g, br.c, ta))?;
                (v, v)
            } else {
                (va, vb)
            };
            let pid = match self.piece_lookup([va, vb], m, scale(eval::curve(&self.st.g, br.c, 0.5 * (ta + tb)).d1, if tb >= ta { 1.0 } else { -1.0 })) {
                Some((p, _)) => p,
                None => {
                    let etol = if matches!(self.st.g.curves[br.c as usize], crate::geom::Curve::Nurbs(_)) {
                        isect::deviation(&self.st.g, br.c, [ta, tb], self.faces[a].s, self.faces[b].s) * 1.5
                    } else {
                        0.0
                    };
                    let x = self.st.edge(br.c, ta, tb, S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb), etol)?;
                    for v in [va, vb] {
                        crate::pcurve::raise_vtol(self.st, S::new(Kind::Vertex, v), etol);
                    }
                    let (pid, _) = self.piece(x, [va, vb], m, NONE);
                    let (ta_, tb_) = (self.st.f[self.faces[a].f.i()].tag, self.st.f[self.faces[b].f.i()].tag);
                    let et = self.st.e[x.i()].tag;
                    if self.op != NONE {
                        self.st.op_rec(self.op, H::Generated, ta_, et)?;
                        self.st.op_rec(self.op, H::Generated, tb_, et)?;
                    }
                    self.sections.push((pid, a as u32, b as u32));
                    pid
                }
            };
            for x in [a, b] {
                if !self.inner[x].contains(&pid) {
                    self.inner[x].push(pid);
                }
            }
        }
        Ok(())
    }

    /// Pieces of edges lying in another face's surface that fall inside that face.
    fn imprints(&mut self) -> R<()> {
        for k in 0..self.on.len() {
            let (slot, fidx) = self.on[k];
            for &(pid, ..) in &self.epieces[slot as usize].clone() {
                let pe = self.pieces[pid as usize].e;
                let ed = self.st.e[pe.i()];
                let m = eval::curve_pt(&self.st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
                let fi = &self.faces[fidx as usize];
                let (u, v, _) = eval::invert(&self.st.g, fi.s, m, None, [-1e9, 1e9, -1e9, 1e9]);
                if in_face(self.st, fi, [u, v], m, 10.0 * self.tol) != 0 && !self.inner[fidx as usize].contains(&pid) {
                    self.inner[fidx as usize].push(pid);
                }
            }
        }
        Ok(())
    }

    // ---------------------------------------------------------- 4. faces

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
            let lift = |q: V2, at: V2| -> V2 {
                [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }]
            };
            let fi_ = &self.faces[fi];
            let inside = |sh: V2| {
                let m = [mid[0] + sh[0], mid[1] + sh[1]];
                m[0] >= fi_.uvb[0] - 1e-9 && m[0] <= fi_.uvb[1] + 1e-9 && m[1] >= fi_.uvb[2] - 1e-9 && m[1] <= fi_.uvb[3] + 1e-9 && mass::inside_uv(&fi_.loops, m)
            };
            let mut cands: Vec<V2> = anchors.iter().map(|&(t, at)| lift(eval::curve2_pt(g, c2, t), at)).collect();
            let b = fi_.uvb;
            cands.push(lift(mid, [0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])]));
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
        if let Some(pc) = self.st.pcurve(pe, s) {
            for c in pc {
                if c != NONE && same_lift(&self.st.g, c) {
                    return Ok(c);
                }
            }
            if pc[1] != NONE {
                // both lifts taken and neither starts here: a third lift
                let q = eval::curve2_pt(&self.st.g, pc[0], t);
                let sh = [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }];
                return crate::pcurve::shifted(&mut self.st.g, pc[0], sh);
            }
            // a second lift: make the pair
            let q = eval::curve2_pt(&self.st.g, pc[0], t);
            let sh = [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }];
            let c2 = crate::pcurve::shifted(&mut self.st.g, pc[0], sh)?;
            let pair = if reversed { [pc[0], c2] } else { [c2, pc[0]] };
            let mut i = self.st.e[pe.i()].pc;
            while i != NONE {
                if self.st.pc[i as usize].s == s {
                    self.st.pc[i as usize].c = pair;
                    break;
                }
                i = self.st.pc[i as usize].next;
            }
            return Ok(c2);
        }
        // the first lift: the one starting where this use starts (a boundary use's start
        // is known; no inside test, which is ambiguous for a piece along the old face's
        // own seam boundary)
        let c = crate::pcurve::compute(self.st, pe, s)?;
        let q = eval::curve2_pt(&self.st.g, c, t);
        let sh = [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }];
        let c = crate::pcurve::shifted(&mut self.st.g, c, sh)?;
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
            let xm = eval::curve2_pt(g, c2, 0.5 * (ed.t[0] + ed.t[1]))[k];
            let on = (0..=8).all(|i| {
                let q = eval::curve2_pt(g, c2, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0);
                let sd = eval::surf(g, fi_.s, q[0], q[1]);
                abs(q[k] - xm) * len(if k == 0 { sd.su } else { sd.sv }) <= self.tol + ed.tol
            });
            if !on {
                return None;
            }
            // at the seam (the face's period boundary), within the tolerance in space
            // (measured at the middle: an end may be a pole, where every u is the point)
            let qm = eval::curve2_pt(g, c2, 0.5 * (ed.t[0] + ed.t[1]));
            let l = lo + p * round((qm[k] - lo) / p);
            let sdm = eval::surf(g, fi_.s, qm[0], qm[1]);
            if abs(qm[k] - l) * len(if k == 0 { sdm.su } else { sdm.sv }) > self.tol + ed.tol {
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
    fn rebuild(&mut self, fi: usize) -> R<Vec<S>> {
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
        let inner: Vec<u32> = self.inner[fi].iter().copied().filter(|p| !bnd.contains(&self.pieces[*p as usize].e.idx())).collect();
        if !changed && inner.is_empty() {
            return Ok(alloc::vec![f]);
        }
        let nb = hs.len();
        for pid in inner {
            let pc = self.pieces[pid as usize];
            let ed = self.st.e[pc.e.i()];
            // anchor at a boundary node of the start vertex, if any
            let anchors: Vec<(f64, V2)> = hs[..nb].iter().filter(|h| h.va == ed.v[0] || h.va == ed.v[1]).map(|h| (if h.va == ed.v[0] { ed.t[0] } else { ed.t[1] }, h.a)).collect();
            let c2 = self.pc_on(pc.e, s, &anchors, fi)?;
            // a piece along a seam of a face that wraps the whole period is a seam for it:
            // the face lies on both sides, one half-edge at each lift, each with the face
            // on its left (going +v at the upper u lift, -v at the lower; for a seam in v,
            // -u at the upper v lift, +u at the lower)
            if let Some((k, lo, hi)) = self.on_seam_iso(fi, pc.e, c2) {
                let (a, b) = (eval::curve2_pt(&self.st.g, c2, ed.t[0]), eval::curve2_pt(&self.st.g, c2, ed.t[1]));
                let x = eval::curve2_pt(&self.st.g, c2, 0.5 * (ed.t[0] + ed.t[1]))[k];
                let shift = |to: f64| if k == 0 { [to - x, 0.0] } else { [0.0, to - x] };
                // the forward half's run along the seam
                let up = if k == 0 { b[1] > a[1] } else { b[0] < a[0] };
                let (cf, cb) = if up { (hi, lo) } else { (lo, hi) };
                let fc = crate::pcurve::shifted(&mut self.st.g, c2, shift(cf))?;
                let bc = crate::pcurve::shifted(&mut self.st.g, c2, shift(cb))?;
                hs.push(self.half(pc.e, fc, ed.t, ed.v[0], ed.v[1]));
                hs.push(self.half(pc.e.flip(), bc, [ed.t[1], ed.t[0]], ed.v[1], ed.v[0]));
                continue;
            }
            hs.push(self.half(pc.e, c2, ed.t, ed.v[0], ed.v[1]));
            hs.push(self.half(pc.e.flip(), c2, [ed.t[1], ed.t[0]], ed.v[1], ed.v[0]));
        }
        self.split_poles(&mut hs, nb, s)?;
        self.loops(fi, hs)
    }

    /// Internal half-edges ending on a pole (inside a degenerate boundary edge's 2D
    /// span) split that degenerate edge there.
    fn split_poles(&mut self, hs: &mut Vec<Half>, mut nb: usize, s: u32) -> R<()> {
        let ends: Vec<(u32, V2)> = hs[nb..].iter().flat_map(|h| [(h.va, h.a), (h.vb, h.b)]).collect();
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

    /// Trace loops of the half-edge graph and assemble faces.
    fn loops(&mut self, fi: usize, hs: Vec<Half>) -> R<Vec<S>> {
        let f = self.faces[fi].f;
        let s = self.faces[fi].s;
        // dangling slits: an edge lying in the face in both directions along the same 2D
        // path (a tangent contact line that ends inside the face) bounds nothing here;
        // pruned from its free end, repeatedly (a seam has its two uses at different u)
        let mut hs = hs;
        {
            let b = self.faces[fi].uvb;
            let cap = [1e-6 * (b[1] - b[0]).max(1e-9), 1e-6 * (b[3] - b[2]).max(1e-9)];
            let near = |x: V2, y: V2| abs(x[0] - y[0]) <= cap[0] && abs(x[1] - y[1]) <= cap[1];
            loop {
                let deg = |v: u32, hs: &[Half]| hs.iter().filter(|h| h.va == v).count() + hs.iter().filter(|h| h.vb == v).count();
                let mut cut = None;
                'find: for i in 0..hs.len() {
                    if hs[i].va == hs[i].vb {
                        continue;
                    }
                    for j in i + 1..hs.len() {
                        let (x, y) = (&hs[i], &hs[j]);
                        if x.e.i() == y.e.i() && x.va == y.vb && x.vb == y.va && near(x.a, y.b) && near(x.b, y.a) && (deg(x.va, &hs) == 2 || deg(x.vb, &hs) == 2) {
                            cut = Some((i, j));
                            break 'find;
                        }
                    }
                }
                let Some((i, j)) = cut else { break };
                hs.remove(j);
                hs.remove(i);
            }
        }
        let n = hs.len();
        let g = &self.st.g;
        // where a half leaves the disc of radius rho (in units of the node's tolerance,
        // per parameter direction) around p, walking from its start (or from its end):
        // the point and whether the half ended inside the disc
        let exit = |h: &Half, from_end: bool, p: V2, un: V2, rho: f64| -> (V2, bool) {
            let (t0, t1) = if from_end { (h.t[1], h.t[0]) } else { (h.t[0], h.t[1]) };
            let at = |t: f64| eval::curve2_pt(g, h.c2, t);
            let f = |q: V2| { let (x, y) = ((q[0] - p[0]) / un[0], (q[1] - p[1]) / un[1]); sqrt(x * x + y * y) };
            // outward in halving steps from the node, then to the crossing by regula falsi
            // (Illinois: the end kept twice has its value halved), the bracket kept
            // (starting a few halvings inside where the curve's speed at the node says it
            // leaves the disc, and further in while that is still outside)
            let tk = |k: usize| t0 + (t1 - t0) * f64::from_bits((1023 - k as u64) << 52);
            let d0 = eval::curve2(g, h.c2, t0)[1];
            let sp = sqrt((d0[0] / un[0]) * (d0[0] / un[0]) + (d0[1] / un[1]) * (d0[1] / un[1])) * abs(t1 - t0);
            let mut ks = 52usize;
            if sp > 0.0 && sp.is_finite() {
                let (mut x, q) = (1.0f64, rho / sp / 8.0);
                ks = 0;
                while x > q && ks < 52 {
                    x *= 0.5;
                    ks += 1;
                }
            }
            let mut lo = t0;
            let mut glo = f(at(t0)) - rho;
            while ks < 52 {
                let g_ = f(at(tk(ks))) - rho;
                if g_ < 0.0 {
                    lo = tk(ks);
                    glo = g_;
                    break;
                }
                ks += 1;
            }
            let top = if ks < 52 { ks } else { 53 };
            for k in (0..top).rev() {
                let t = tk(k);
                let gt = f(at(t)) - rho;
                if gt >= 0.0 {
                    let (mut hi, mut ghi) = (t, gt);
                    let mut side = 0i8;
                    for _ in 0..100 {
                        let m = if glo < 0.0 && ghi > 0.0 { (lo * ghi - hi * glo) / (ghi - glo) } else { 0.5 * (lo + hi) };
                        let m = if m > lo.min(hi) && m < lo.max(hi) { m } else { 0.5 * (lo + hi) };
                        if m == lo || m == hi {
                            break;
                        }
                        let gm = f(at(m)) - rho;
                        if gm >= 0.0 {
                            hi = m;
                            ghi = gm;
                            if side == 1 {
                                glo *= 0.5;
                            }
                            side = 1;
                        } else {
                            lo = m;
                            glo = gm;
                            if side == -1 {
                                ghi *= 0.5;
                            }
                            side = -1;
                        }
                        if ghi == 0.0 || abs(hi - lo) <= 1e-15 * abs(t1 - t0) {
                            break;
                        }
                    }
                    return (at(hi), false);
                }
                lo = t;
                glo = gt;
            }
            (at(t1), true)
        };
        // nodes: same vertex and within the vertex's tolerance mapped to (u, v)
        let b = self.faces[fi].uvb;
        let cap = [1e-4 * (b[1] - b[0]).max(1e-9), 1e-4 * (b[3] - b[2]).max(1e-9)];
        let tuv: Vec<V2> = hs.iter().map(|h| {
            let e = eval::surf(g, s, h.a[0], h.a[1]);
            let vt = self.st.v[h.va as usize].tol.max(self.tol);
            let (lu, lv) = (len(e.su), len(e.sv));
            [if lu > 1e-9 { min(vt / lu, cap[0]) } else { 1e-9 }, if lv > 1e-9 { min(vt / lv, cap[1]) } else { 1e-9 }]
        }).collect();
        let same_node = |a: V2, b: V2, k: usize| abs(a[0] - b[0]) <= tuv[k][0] * 2.0 + 1e-12 * (1.0 + abs(a[0])) && abs(a[1] - b[1]) <= tuv[k][1] * 2.0 + 1e-12 * (1.0 + abs(a[1]));
        let mut used = alloc::vec![false; n];
        let mut loops: Vec<Vec<usize>> = Vec::new();
        for st in 0..n {
            if used[st] {
                continue;
            }
            let mut lp = alloc::vec![st];
            used[st] = true;
            let mut cur = st;
            let mut ok = false;
            for _ in 0..n {
                let h = hs[cur];
                // candidates leaving the end node
                let cs: Vec<usize> = (0..n).filter(|&c| {
                    let x = hs[c];
                    let twin = x.e.idx() == h.e.idx() && x.e.rev() != h.e.rev() && x.c2 == h.c2;
                    x.va == h.vb && same_node(x.a, h.b, c) && !(twin && n > 1)
                }).collect();
                if cs.is_empty() {
                    break;
                }
                // one way on: nothing to order
                let nx = if cs.len() == 1 { cs[0] } else {
                // the turn from the arrival to each departure, clockwise, ordered where the
                // curves are told apart: they (and the arrival) are compared where they
                // leave a disc around the node grown until every two exits are more than
                // their tolerances apart (curves meeting tangentially, or fitted ones that
                // run within their tolerance of each other near the node, part further
                // out); curves that never part are the same within tolerance
                let p = h.b;
                let mut un = [1e-300f64; 2];
                let mut et = self.st.e[h.e.i()].tol;
                for &c in &cs {
                    un = [un[0].max(tuv[c][0]), un[1].max(tuv[c][1])];
                    et = et.max(self.st.e[hs[c].e.i()].tol);
                }
                let vt = self.st.v[h.vb as usize].tol.max(self.tol);
                // node units are the vertex tolerance; the curves' own tolerances in them
                let sep = 2.0 * (1.0 + et / vt) + 2.0;
                let mut rho = sep;
                let mut ex: Vec<(V2, bool)>;
                loop {
                    ex = alloc::vec![exit(&h, true, p, un, rho)];
                    for &c in &cs {
                        ex.push(exit(&hs[c], false, p, un, rho));
                    }
                    let d = |a: V2, b: V2| { let (x, y) = ((a[0] - b[0]) / un[0], (a[1] - b[1]) / un[1]); sqrt(x * x + y * y) };
                    let open = (0..ex.len()).any(|i| (i + 1..ex.len()).any(|j| d(ex[i].0, ex[j].0) <= sep && !(ex[i].1 && ex[j].1)));
                    if !open || rho > 1e300 {
                        break;
                    }
                    rho *= 2.0;
                }
                let ang = |q: V2| atan2((q[1] - p[1]) / un[1], (q[0] - p[0]) / un[0]);
                let back = ang(ex[0].0);
                let mut best: Option<(f64, usize)> = None;
                for (k, &c) in cs.iter().enumerate() {
                    let mut cw = rem(back - ang(ex[k + 1].0), TAU);
                    if cw <= 0.0 {
                        cw = TAU;
                    }
                    if best.map_or(true, |b| cw < b.0) {
                        best = Some((cw, c));
                    }
                }
                let Some((_, nx)) = best else { break };
                nx
                };
                if nx == st {
                    ok = true;
                    break;
                }
                if used[nx] {
                    break;
                }
                used[nx] = true;
                lp.push(nx);
                cur = nx;
            }
            if ok {
                loops.push(lp);
            }
        }
        // signed areas (sampled) -> outer loops and holes
        // loop polygons fine enough to tell nested loops apart: arcs by angle (a whole
        // circle in 8 chords is an octagon whose sides cut 8% of its radius away)
        let poly = |lp: &Vec<usize>| -> Vec<V2> {
            let mut out = Vec::new();
            for &k in lp {
                let h = hs[k];
                let ns = match &g.curves2[h.c2 as usize] {
                    crate::geom::Curve2::Line { .. } => 1,
                    crate::geom::Curve2::Conic { .. } => (ceil(abs(h.t[1] - h.t[0]) / (TAU / 128.0)) as usize).clamp(8, 256),
                    crate::geom::Curve2::Nurbs(_) => 32,
                };
                for i in 0..ns {
                    out.push(eval::curve2_pt(g, h.c2, h.t[0] + (h.t[1] - h.t[0]) * i as f64 / ns as f64));
                }
            }
            out
        };
        let area = |p: &Vec<V2>| -> f64 {
            let mut a = 0.0;
            for i in 0..p.len() {
                let (x, y) = (p[i], p[(i + 1) % p.len()]);
                a += x[0] * y[1] - y[0] * x[1];
            }
            0.5 * a
        };
        let polys: Vec<Vec<V2>> = loops.iter().map(poly).collect();
        let areas: Vec<f64> = polys.iter().map(area).collect();
        let scale_ = (self.faces[fi].uvb[1] - self.faces[fi].uvb[0]) * (self.faces[fi].uvb[3] - self.faces[fi].uvb[2]);
        let tiny = 1e-12 * scale_.max(1e-300);
        let outer: Vec<usize> = (0..loops.len()).filter(|&i| areas[i] > tiny).collect();
        let mut holes_of: Vec<Vec<usize>> = (0..loops.len()).map(|_| Vec::new()).collect();
        for i in 0..loops.len() {
            if areas[i] >= -tiny {
                continue;
            }
            // a point just on the material side (left) of the hole's longest segment
            let pl = &polys[i];
            let k = (0..pl.len()).max_by(|&x, &y| d2(pl[x], pl[(x + 1) % pl.len()]).partial_cmp(&d2(pl[y], pl[(y + 1) % pl.len()])).unwrap_or(core::cmp::Ordering::Equal)).unwrap_or(0);
            let (p0, p1) = (pl[k], pl[(k + 1) % pl.len()]);
            let dd = [p1[0] - p0[0], p1[1] - p0[1]];
            let probe = [0.5 * (p0[0] + p1[0]) - dd[1] * 1e-4, 0.5 * (p0[1] + p1[1]) + dd[0] * 1e-4];
            let mut best: Option<usize> = None;
            for &o in &outer {
                if mass::inside_uv(&polys[o..o + 1], probe) && best.map_or(true, |b| areas[o] < areas[b]) {
                    best = Some(o);
                }
            }
            if let Some(o) = best {
                holes_of[o].push(i);
            }
        }
        let tol = self.st.f[f.i()].tol;
        let mut out = Vec::new();
        for &o in &outer {
            let mut wires = Vec::new();
            for &l in core::iter::once(&o).chain(holes_of[o].iter()) {
                let es: Vec<S> = loops[l].iter().map(|&k| hs[k].e).collect();
                wires.push(self.st.wire(&es)?);
            }
            let nf = self.st.face(s, &wires, tol)?;
            out.push(nf.xor(f.rev()));
        }
        if out.is_empty() {
            #[cfg(feature = "debug")]
            unsafe {
                DEBUG = hs.iter().map(|h| (h.e.0, h.va, h.vb, h.a, h.b, h.t)).collect();
            }
            return fail(Code::Topology, f.0, (hs.len() * 1000 + loops.len()) as f64);
        }
        Ok(out)
    }

    // ---------------------------------------------------------- 5-6. select, sew

    fn run(&mut self, op: Op) -> R<S> {
        self.init()?;
        self.edge_face()?;
        #[cfg(feature = "debug")]
        unsafe {
            SPLITS = self.edges.iter().zip(self.splits.iter()).map(|((e, o), sp)| (e.idx(), *o, sp.iter().map(|x| self.st.v[x.1 as usize].p).collect())).collect();
        }
        self.sections()?;
        self.cut_edges()?;
        self.branches()?;
        self.imprints()?;
        if op == Op::Section {
            let mut es: Vec<S> = self.sections.iter().map(|x| self.pieces[x.0 as usize].e).collect();
            es.dedup();
            if es.is_empty() {
                return self.st.compound(&[]).or_else(|_| fail(Code::NoIntersection, NONE, 0.0));
            }
            return self.st.compound(&es);
        }
        // rebuilt faces with their origin and state against every other argument
        let mut rf: Vec<(S, usize)> = Vec::new();
        for fi in 0..self.faces.len() {
            if op == Op::Imprint && self.faces[fi].owner != 0 {
                continue;
            }
            for nf in self.rebuild(fi)? {
                rf.push((nf, fi));
            }
        }
        // classification: per rebuilt face, per argument: 0 out, 1 in, 2 on same, 3 on opposite
        let nargs = self.args.len();
        let mut state: Vec<Vec<u8>> = Vec::with_capacity(rf.len());
        // faces are stored argument by argument: contiguous ranges
        let mut rng: Vec<(usize, usize)> = alloc::vec![(usize::MAX, 0); nargs];
        for (i, fi) in self.faces.iter().enumerate() {
            let r = &mut rng[fi.owner as usize];
            r.0 = r.0.min(i);
            r.1 = i + 1;
        }
        // each argument's box (its faces' padded boxes)
        let mut abox: Vec<[f64; 6]> = alloc::vec![[INF, INF, INF, -INF, -INF, -INF]; nargs];
        for fi in self.faces.iter() {
            let b = &mut abox[fi.owner as usize];
            for k in 0..3 {
                b[k] = min(b[k], fi.b3[k]);
                b[k + 3] = max(b[k + 3], fi.b3[k + 3]);
            }
        }
        // the classification's own reach (points within 10 tol of a boundary are on it)
        let reach = 10.0 * self.tol;
        // Faces meeting along an edge that touches no other argument (not a section,
        // imprint or edge lying on another argument's surface) lie on the same side of
        // every other argument: one classification serves each such region. (A face on
        // another argument's surface has only touching edges: it stays alone.)
        let mut touch: Vec<u32> = self.sections.iter().map(|x| self.pieces[x.0 as usize].e.idx()).collect();
        for l in self.inner.iter() {
            touch.extend(l.iter().map(|&p| self.pieces[p as usize].e.idx()));
        }
        for &(slot, _) in &self.on {
            touch.extend(self.epieces[slot as usize].iter().map(|x| self.pieces[x.0 as usize].e.idx()));
        }
        crate::math::sort_by(&mut touch, |a, b| a < b);
        touch.dedup();
        let mut ef: Vec<(u32, usize)> = Vec::new();
        for (i, &(nf, _)) in rf.iter().enumerate() {
            for e in self.st.explore(nf, Kind::Edge) {
                if touch.binary_search(&e.idx()).is_err() {
                    ef.push((e.idx(), i));
                }
            }
        }
        crate::math::sort_by(&mut ef, |a, b| a < b);
        let mut region: Vec<usize> = (0..rf.len()).collect();
        fn root(r: &mut [usize], mut i: usize) -> usize {
            while r[i] != i {
                r[i] = r[r[i]];
                i = r[i];
            }
            i
        }
        for w in ef.windows(2) {
            if w[0].0 == w[1].0 && self.faces[rf[w[0].1].1].owner == self.faces[rf[w[1].1].1].owner {
                let (a, b) = (root(&mut region, w[0].1), root(&mut region, w[1].1));
                if a != b {
                    region[a.max(b)] = a.min(b);
                }
            }
        }
        let mut done: Vec<Option<usize>> = alloc::vec![None; rf.len()];
        for (ri, &(nf, fi)) in rf.iter().enumerate() {
            let r = root(&mut region, ri);
            if let Some(j) = done[r] {
                let row = state[j].clone();
                state.push(row);
                continue;
            }
            done[r] = Some(ri);
            // a face the operation left as it was has its information already
            let fresh;
            let info: &FInfo = if nf == self.faces[fi].f {
                &self.faces[fi]
            } else {
                fresh = finfo(self.st, nf, 0, self.tol)?;
                &fresh
            };
            // arguments whose box the face comes near: against the others it lies
            // outside (wholly outside their box, farther than the classification's reach)
            let own = self.faces[fi].owner as usize;
            // (cells: only the tools' pieces are classified, and only against the object)
            let near: Vec<usize> = (0..nargs).filter(|&k| k != own && op != Op::Imprint && (op != Op::Cells || k == 0) && rng[k].0 != usize::MAX && (0..3).all(|j| info.b3[j] <= abox[k][j + 3] + reach && abox[k][j] <= info.b3[j + 3] + reach)).collect();
            if near.is_empty() {
                state.push(alloc::vec![0u8; nargs]);
                continue;
            }
            // an entry that decides the face is dropped under the operation's rule (as in
            // `pick` below): the rest of its row cannot matter and is left unknown (4,
            // which every rule reads as dropping). Split and general fuse keep both
            // sides: their rows are worked out in full.
            let drops = |k: usize, c: u8| -> bool {
                match op {
                    Op::Fuse => !(c == 0 || (c == 2 && k > own)),
                    Op::Common => !(c == 1 || (c == 2 && k > own)),
                    Op::Cut if own == 0 => c == 1 || c == 2,
                    Op::Cut if k == 0 => c != 1,
                    Op::Cut => !(c == 0 || (c == 2 && k > own)),
                    _ => false,
                }
            };
            // (the far arguments' entries are 0 already)
            if (0..nargs).any(|k| k != own && !near.contains(&k) && drops(k, 0)) {
                state.push(alloc::vec![0u8; nargs]);
                continue;
            }
            let mut cands = interior_uvs(info, false);
            let mut full = false;
            let uv = cands.first().ok_or(Error::new(Code::Topology, nf.0, 0.0))?.1;
            let e = eval::surf(&self.st.g, info.s, uv[0], uv[1]);
            let nn = scale(unit(eval::normal(&e), 1e-300).unwrap_or([0.0; 3]), if nf.rev() { -1.0 } else { 1.0 });
            let mut row = alloc::vec![0u8; nargs];
            for (ki, &k) in near.iter().enumerate() {
                let owned = &self.faces[rng[k].0..rng[k].1];
                let (mut c, mut idx) = classify_in(self.st, owned, e.p, self.tol * 10.0);
                // on the other argument's boundary: a face only touching it (along a line
                // through the sample point) is told apart from a coincident one by other
                // interior points, well away from the first
                if c == 2 {
                    if !full {
                        cands = interior_uvs(info, true);
                        full = true;
                    }
                    let sep = 0.25 * cands[0].0;
                    let alt = cands.iter().filter(|x| x.0 < 0.0).take(6).chain(cands.iter().skip(1).filter(|x| x.0 > 0.0).take(2));
                    for &(_, w) in alt.filter(|x| d2(x.1, uv) > sep * sep && abs(x.0) > 0.05 * cands[0].0) {
                        let q = eval::point(&self.st.g, info.s, w[0], w[1]);
                        let (c2, i2) = classify_in(self.st, owned, q, self.tol * 10.0);
                        if c2 != 2 {
                            (c, idx) = (c2, i2);
                            break;
                        }
                    }
                }
                row[k] = if c == 2 {
                    let of = &owned[idx];
                    let (u, v, _) = eval::invert(&self.st.g, of.s, e.p, None, [-1e9, 1e9, -1e9, 1e9]);
                    let oe = eval::surf(&self.st.g, of.s, u, v);
                    let on = scale(unit(eval::normal(&oe), 1e-300).unwrap_or([0.0; 3]), if of.f.rev() { -1.0 } else { 1.0 });
                    if dot(on, nn) > 0.0 { 2 } else { 3 }
                } else {
                    c
                };
                if drops(k, row[k]) {
                    for &k2 in &near[ki + 1..] {
                        row[k2] = 4;
                    }
                    break;
                }
            }
            state.push(row);
        }
        let owners: Vec<usize> = rf.iter().map(|x| self.faces[x.1].owner as usize).collect();
        let pick = |sel: &dyn Fn(usize, &[u8]) -> Option<bool>| -> Vec<S> {
            let mut out = Vec::new();
            for (i, &(nf, _)) in rf.iter().enumerate() {
                let owner = owners[i];
                if let Some(flip) = sel(owner, &state[i]) {
                    out.push(nf.xor(flip));
                }
            }
            out
        };
        // object = argument 0, tool(s) = the rest
        let others = |row: &[u8], own: usize, f: &dyn Fn(u8) -> bool| (0..nargs).filter(|&k| k != own).all(|k| f(row[k]));
        // n-ary rules: a face of argument `own` against every other argument k. A face
        // coincident with another argument's face in the same direction is kept once
        // (by the lower index); opposite coincident faces are internal and dropped.
        let fuse = |own: usize, row: &[u8]| -> Option<bool> {
            if (0..nargs).filter(|&k| k != own).all(|k| row[k] == 0 || (row[k] == 2 && k > own)) { Some(false) } else { None }
        };
        let common = |own: usize, row: &[u8]| -> Option<bool> {
            if (0..nargs).filter(|&k| k != own).all(|k| row[k] == 1 || (row[k] == 2 && k > own)) { Some(false) } else { None }
        };
        // cut: object minus the union of the tools
        let cut = |own: usize, row: &[u8]| -> Option<bool> {
            if own == 0 {
                if others(row, own, &|c| c == 0 || c == 3) { Some(false) } else { None }
            } else if row[0] == 1 && (1..nargs).filter(|&k| k != own).all(|k| row[k] == 0 || (row[k] == 2 && k > own)) {
                Some(true)
            } else {
                None
            }
        };
        let result = match op {
            Op::Fuse => {
                let fs = pick(&fuse);
                self.sew(fs)?
            }
            Op::Common => {
                let fs = pick(&common);
                self.sew(fs)?
            }
            Op::Cut => {
                let fs = pick(&cut);
                self.sew(fs)?
            }
            Op::Cells => {
                // the object's pieces, and the tools' pieces inside it, dropping (until none
                // is left) a tool piece with an edge no other piece uses: what remains
                // bounds closed regions, each tool piece between two of them
                let mut fs: Vec<(S, bool)> = Vec::new();
                for (i, &(nf, _)) in rf.iter().enumerate() {
                    if owners[i] == 0 {
                        fs.push((nf, false));
                    } else if state[i][0] == 1 {
                        fs.push((nf, true));
                    }
                }
                loop {
                    let mut uses: Vec<u64> = Vec::new();
                    for (i, &(f, _)) in fs.iter().enumerate() {
                        for w in self.st.kids(f.fwd()) {
                            for e in self.st.kids(*w) {
                                if self.st.e[e.i()].c != NONE {
                                    uses.push(((e.idx() as u64) << 32) | i as u64);
                                }
                            }
                        }
                    }
                    sort_u64(&mut uses);
                    let mut lone = alloc::vec![false; fs.len()];
                    let mut i = 0;
                    while i < uses.len() {
                        let mut j = i + 1;
                        while j < uses.len() && uses[j] >> 32 == uses[i] >> 32 {
                            j += 1;
                        }
                        if j - i == 1 {
                            lone[uses[i] as u32 as usize] = true;
                        }
                        i = j;
                    }
                    let before = fs.len();
                    let mut k = 0;
                    fs.retain(|x| {
                        k += 1;
                        !(x.1 && lone[k - 1])
                    });
                    if fs.len() == before {
                        break;
                    }
                }
                let mut all: Vec<S> = Vec::new();
                for &(f, tool) in &fs {
                    all.push(f);
                    if tool {
                        all.push(f.xor(true));
                    }
                }
                self.sew(all)?
            }
            Op::Split | Op::General => {
                // object pieces inside and outside the tools (split); general fuse adds
                // the tools' pieces outside the object
                let inside = |own: usize, row: &[u8]| -> Option<bool> {
                    if own == 0 {
                        if others(row, own, &|c| c == 1 || c == 2) { Some(false) } else { None }
                    } else if row[0] == 1 {
                        Some(false)
                    } else {
                        None
                    }
                };
                let (f1, f2) = (pick(&inside), pick(&cut));
                let mut parts = alloc::vec![self.sew(f1)?, self.sew(f2)?];
                if op == Op::General {
                    let rest = |own: usize, row: &[u8]| -> Option<bool> {
                        if own != 0 {
                            if row[0] == 0 || row[0] == 3 { Some(false) } else { None }
                        } else if row.iter().enumerate().any(|(k, &c)| k != 0 && c == 1) {
                            Some(true)
                        } else {
                            None
                        }
                    };
                    let f3 = pick(&rest);
                    parts.push(self.sew(f3)?);
                }
                let mut kids = Vec::new();
                for p in parts {
                    if p.kind() == Kind::Compound {
                        kids.extend_from_slice(&self.st.kids(p).to_vec());
                    } else {
                        kids.push(p);
                    }
                }
                self.st.compound(&kids)?
            }
            Op::Imprint => {
                let fs: Vec<S> = rf.iter().map(|x| x.0).collect();
                match (self.st.explore(self.args[0], Kind::Solid).is_empty(), fs.as_slice()) {
                    (false, _) => self.sew(fs)?,
                    (_, [f]) => *f,
                    _ => self.st.shell(&fs)?,
                }
            }
            Op::Section => unreachable!(),
        };
        // history: faces
        if self.op != NONE {
            let out_faces = self.st.explore(result, Kind::Face);
            let mut present = IdMap::new(64);
            for f in &out_faces {
                present.insert(f.idx(), 1);
            }
            for fi in 0..self.faces.len() {
                let f = self.faces[fi].f;
                let tag = self.st.f[f.i()].tag;
                if present.get(f.idx()).is_some() {
                    continue;
                }
                let imgs: Vec<u32> = rf.iter().filter(|x| x.1 == fi && present.get(x.0.idx()).is_some()).map(|x| self.st.f[x.0.i()].tag).collect();
                if imgs.is_empty() {
                    self.st.op_rec(self.op, H::Deleted, tag, 0)?;
                } else {
                    for t in imgs {
                        self.st.op_rec(self.op, H::Modified, tag, t)?;
                    }
                }
            }
        }
        Ok(result)
    }

    /// Sew faces into shells (pairing faces radially at edges used more than twice) and
    /// shells into solids. One solid, or a compound of solids.
    fn sew(&mut self, faces: Vec<S>) -> R<S> {
        if faces.is_empty() {
            return self.st.compound(&[]).or_else(|_| fail(Code::NoIntersection, NONE, 0.0));
        }
        let n = faces.len();
        // edge uses: (edge idx << 32 | face slot << 1 | direction)
        let mut uses: Vec<u64> = Vec::new();
        for (i, f) in faces.iter().enumerate() {
            for w in self.st.kids(f.fwd()) {
                for e in self.st.kids(*w) {
                    if self.st.e[e.i()].c != NONE {
                        uses.push(((e.idx() as u64) << 32) | ((i as u64) << 1) | (e.rev() ^ w.rev() ^ f.rev()) as u64);
                    }
                }
            }
        }
        sort_u64(&mut uses);
        let mut parent: Vec<u32> = (0..n as u32).collect();
        fn root(p: &mut [u32], mut i: u32) -> u32 {
            while p[i as usize] != i {
                p[i as usize] = p[p[i as usize] as usize];
                i = p[i as usize];
            }
            i
        }
        let mut i = 0;
        while i < uses.len() {
            let e = (uses[i] >> 32) as u32;
            let mut j = i;
            while j < uses.len() && (uses[j] >> 32) as u32 == e {
                j += 1;
            }
            let grp: Vec<u64> = uses[i..j].to_vec();
            let pairs = if grp.len() == 2 { alloc::vec![(0usize, 1usize)] } else { self.radial(e, &grp, &faces) };
            for (a, b) in pairs {
                let (fa, fb) = (((grp[a] as u32) >> 1), ((grp[b] as u32) >> 1));
                let (ra, rb) = (root(&mut parent, fa), root(&mut parent, fb));
                if ra != rb {
                    parent[ra as usize] = rb;
                }
            }
            i = j;
        }
        let mut comps: Vec<(u32, Vec<S>)> = Vec::new();
        for k in 0..n {
            let r = root(&mut parent, k as u32);
            match comps.iter_mut().find(|c| c.0 == r) {
                Some(c) => c.1.push(faces[k]),
                None => comps.push((r, alloc::vec![faces[k]])),
            }
        }
        let mut outers: Vec<(S, f64)> = Vec::new();
        let mut voids: Vec<S> = Vec::new();
        for (_, fs) in comps {
            let sh = self.st.shell(&fs)?;
            let v = mass::volume_sign(self.st, sh)?;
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
    fn radial(&self, e: u32, grp: &[u64], faces: &[S]) -> Vec<(usize, usize)> {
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
        for (k, &u) in grp.iter().enumerate() {
            let f = faces[((u as u32) >> 1) as usize];
            let s = self.st.f[f.i()].s;
            let Some(pc) = self.st.pcurve(S::new(Kind::Edge, e), s) else { continue };
            let dir_rev = u & 1 == 1;
            let intrinsic_rev = dir_rev != f.rev();
            let c2 = if intrinsic_rev && pc[1] != NONE { pc[1] } else { pc[0] };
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

fn pkey(v: [u32; 2]) -> u64 {
    ((v[0].min(v[1]) as u64) << 32) | v[0].max(v[1]) as u64
}

fn d2(a: V2, b: V2) -> f64 {
    (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1])
}

fn rem(x: f64, p: f64) -> f64 {
    eval::rem(x, p)
}

/// Run a Boolean-family operation on `args` (argument 0 = object, the rest = tools).
/// `fuzzy` widens the tolerance for this operation only.
pub fn boolean(st: &mut Store, op: Op, args: &[S], fuzzy: f64) -> R<S> {
    boolean_skip(st, op, args, fuzzy, &[])
}

/// `boolean`, the faces of the argument pairs in `skip` not intersected surface with
/// surface (see B::skip).
pub fn boolean_skip(st: &mut Store, op: Op, args: &[S], fuzzy: f64, skip: &[(usize, usize)]) -> R<S> {
    if args.len() < 2 {
        return fail(Code::InvalidArg, NONE, args.len() as f64);
    }
    for &a in args {
        st.chk(a, None)?;
    }
    let tol = max(st.tol.lin, fuzzy).max(1e-7);
    let kind = 20 + op as u16;
    let mut params = Vec::new();
    params.extend_from_slice(&fuzzy.to_le_bytes());
    let opn = st.op_begin(kind, &params, args);
    let mark = st.mark();
    let mut b = B {
        st,
        tol,
        args: args.to_vec(),
        faces: Tab::default(),
        pool: Vec::new(),
        canon: IdMap::new(64),
        eslot: IdMap::new(64),
        edges: Tab::default(),
        splits: Tab::default(),
        epieces: Tab::default(),
        pieces: Tab::default(),
        pending: Vec::new(),
        pkeys: Vec::new(),
        hits: Vec::new(),
        on: Vec::new(),
        inner: Tab::default(),
        sections: Vec::new(),
        op: opn,
        skip: skip.to_vec(),
    };
    // a result whose shells are not closed (free, non-manifold or misoriented edges) is
    // never handed out: the operation fails cleanly instead
    // (cells share their faces: each is checked on its own)
    let res = b.run(op).and_then(|r| {
        let parts = if op == Op::Cells { st.explore(r, Kind::Solid) } else { alloc::vec![r] };
        for x in parts {
            let rep = st.check(x);
            // (an open face or shell imprinted keeps its own border)
            let free = rep.free_edges > 0 && !(op == Op::Imprint && st.explore(args[0], Kind::Solid).is_empty());
            if !cfg!(feature = "debug") && (free || rep.nonmanifold_edges > 0 || rep.bad_orientation > 0) {
                return Err(rep.first.unwrap_or(Error::new(Code::NotClosed, x.0, 0.0)));
            }
        }
        Ok(r)
    });
    match res {
        Ok(r) => {
            st.op_end(opn, r);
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
