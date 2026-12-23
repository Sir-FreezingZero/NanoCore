//! Offsets, hollow solids, thickening and draft: one engine, `resurface`.
//!
//! `resurface` gives some faces of a shape new surfaces and rebuilds the topology around them.
//!
//! Built on it:
//! * offset (MakeOffsetShape): every face offset by d (exact offset surfaces for the
//!   analytic types, offset surfaces otherwise); "arc" joins are the fillets of radius |d|
//!   of the edges where the offset faces separate (convex edges outward, concave inward),
//!   which is exactly the rolling-ball offset; "intersection" joins extend the faces.
//! * shell / hollow (MakeThickSolid): the solid minus its inner offset, with the removed
//!   faces pushed outward so the cavity opens through them.
//! * thicken: a face or smooth open shell, its offset and the ruled side walls.
//! * draft (DraftAngle): planes turned about their neutral line, cylinders become cones.

use crate::blend::{self, Blend};
use crate::boolean::{self, Op};
use crate::build::{oriented_shell, planar_face, M};
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::fit;
use crate::geom::{Curve, Surf};
use crate::mass;
use crate::math::*;
use crate::pcurve;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

mod resurface;
pub use resurface::*;

fn bytes(v: &[f64]) -> Vec<u8> {
    v.iter().flat_map(|x| x.to_le_bytes()).collect()
}

/// The surface at signed distance d along the natural normal (su x sv), with the same
/// (u, v) parameterisation.
pub fn offset_surf(st: &mut Store, s: u32, d: f64) -> R<u32> {
    if d == 0.0 {
        return Ok(s);
    }
    let g = &mut st.g;
    let bad = |x: f64| -> R<u32> { fail(Code::Degenerate, s, x) };
    match g.surfs[s as usize] {
        Surf::Plane { f } => g.plane(Frame { o: madd(f.o, f.z, d), ..f }),
        Surf::Cyl { f, r } => if r + d > 0.0 { g.cylinder(f, r + d) } else { bad(r + d) },
        Surf::Cone { f, r, a } => {
            let (sa, ca) = sincos(a);
            if r + d * ca < 0.0 {
                return bad(r + d * ca);
            }
            g.cone(Frame { o: madd(f.o, f.z, -d * sa), ..f }, r + d * ca, a)
        }
        Surf::Sphere { f, r } => if r + d > 0.0 { g.sphere(f, r + d) } else { bad(r + d) },
        Surf::Torus { f, big, r } => if r + d > 0.0 { g.torus(f, big, r + d) } else { bad(r + d) },
        Surf::Offset { s: b, d: d0 } => if d0 + d == 0.0 { Ok(b) } else { g.offset(b, d0 + d) },
        _ => g.offset(s, d),
    }
}

fn rollback<T>(st: &mut Store, mark: crate::topo::Mark, r: R<T>) -> R<T> {
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}

fn valid_or(st: &Store, s: S) -> R<S> {
    let r = crate::valid::check(st, s);
    if r.ok() { Ok(s) } else { fail(Code::SelfIntersect, s.0, 0.0) }
}

/// How offset faces are joined where they separate.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Join {
    /// rolling ball (OCCT GeomAbs_Arc): fillets of radius |d|
    Arc,
    /// faces extended to their intersection (GeomAbs_Intersection)
    Intersection,
}

/// Per-face outward distances; returns the rebuilt shape and the edges to round.
fn offset_faces(st: &mut Store, shape: S, dist_of: &dyn Fn(u32) -> f64, op: u32, join: Join) -> R<(S, Vec<S>)> {
    let faces = mass::face_uses(st, shape);
    let mut news = Vec::new();
    for f in &faces {
        if news.iter().any(|x: &(u32, New)| x.0 == f.idx()) {
            continue;
        }
        let d = dist_of(f.idx());
        if d == 0.0 {
            continue;
        }
        let s = st.f[f.i()].s;
        let ns = offset_surf(st, s, if f.rev() { -d } else { d })?;
        news.push((f.idx(), New { s: ns, d }));
    }
    // edges where the offset faces separate: convex edges of faces moving outward,
    // concave edges of faces moving inward (both faces moving the same way)
    let adj = adjacency(st, &faces);
    let mut gap = Vec::new();
    if join == Join::Arc {
        for (e, us) in &adj.e {
            let es = S::new(Kind::Edge, *e);
            if us.len() != 2 || us[0].f == us[1].f {
                continue;
            }
            let (da, db) = (dist_of(us[0].f), dist_of(us[1].f));
            if da != db || da == 0.0 {
                continue;
            }
            let k = edge_kind(st, es, us);
            if (k == 1 && da > 0.0) || (k == 2 && da < 0.0) {
                gap.push((*e, abs(da)));
            }
        }
    }
    let rb = resurface(st, shape, &news, op)?;
    let edges = gap.iter().filter_map(|(e, _)| rb.emap.get(*e).map(S)).collect();
    Ok((rb.shape, edges))
}

/// Offset of a solid or shell by d (positive outward).
pub fn offset(st: &mut Store, shape: S, d: f64, join: Join) -> R<S> {
    st.chk(shape, None)?;
    if !d.is_finite() || d == 0.0 {
        return fail(Code::InvalidArg, NONE, d);
    }
    let mark = st.mark();
    let r = (|| {
        let u = crate::heal::unify(st, shape)?;
        let op = st.op_begin(50, &bytes(&[d, (join == Join::Arc) as u8 as f64]), &[shape]);
        let (s, gap) = offset_faces(st, u, &|_| d, op, join)?;
        st.op_end(op, s);
        let s = valid_or(st, s)?;
        if gap.is_empty() {
            return Ok(s);
        }
        let r = gap_fill(st, s, &gap, abs(d))?;
        crate::heal::unify(st, r)
    })();
    rollback(st, mark, r)
}

/// Hollow solid (MakeThickSolid): walls of thickness t inside the solid (t > 0) or
/// outside it (t < 0), open at the `removed` faces.
/// The inner body of the last hollow (diagnostics, feature "debug" only).
#[cfg(feature = "debug")]
pub static mut LAST_INNER: u32 = 0;

pub fn hollow(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    st.closed_op(|st| hollow_raw(st, solid, removed, t, join))
}

fn hollow_raw(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    st.chk(solid, Some(Kind::Solid))?;
    if !t.is_finite() || t == 0.0 {
        return fail(Code::InvalidArg, NONE, t);
    }
    for f in removed {
        st.chk(*f, Some(Kind::Face))?;
    }
    let mark = st.mark();
    let r = hollow_resurfaced(st, solid, removed, t, join);
    if r.is_err() && t > 0.0 && join == Join::Arc && !cfg!(feature = "debug") {
        // the offset changes the topology (a face, or a whole thin feature, vanishes from
        // the inner body): the same wall from its definition
        let _ = st.rollback(mark);
        let r2 = (|| {
            let (solid, um) = crate::heal::unify_map(st, solid)?;
            let rm: Vec<u32> = removed.iter().map(|f| um.iter().find(|x| x.0 == f.idx()).map_or(f.idx(), |x| x.1.idx())).collect();
            hollow_slabs(st, solid, &rm, t)
        })();
        if r2.is_ok() {
            return r2;
        }
        let _ = st.rollback(mark);
        return r;
    }
    rollback(st, mark, r)
}

/// Hollow by offsetting the faces (same topology).
fn hollow_resurfaced(st: &mut Store, solid: S, removed: &[S], t: f64, join: Join) -> R<S> {
    {
        let (solid, um) = crate::heal::unify_map(st, solid)?;
        let rm: Vec<u32> = removed.iter().map(|f| um.iter().find(|x| x.0 == f.idx()).map_or(f.idx(), |x| x.1.idx())).collect();
        let mut prm = alloc::vec![t, (join == Join::Arc) as u8 as f64];
        prm.extend(rm.iter().map(|x| *x as f64));
        let op = st.op_begin(51, &bytes(&prm), &[solid]);
        // the other side of the wall: faces moved by -t; removed faces stay (t > 0), so the
        // cavity meets the solid there (coplanar faces, which the Boolean opens; moving
        // them by +t can turn short edges inside out); for outward walls (t < 0) they move
        // by t so the outer body passes through them
        let dist_of = |f: u32| if rm.contains(&f) { if t > 0.0 { 0.0 } else { t } } else { -t };
        let (other, gap) = offset_faces(st, solid, &dist_of, op, join)?;
        st.op_end(op, other);
        #[cfg(feature = "debug")]
        unsafe {
            LAST_INNER = other.0;
        }
        let other = valid_or(st, other)?;
        let other = if gap.is_empty() { other } else { gap_fill(st, other, &gap, abs(t))? };
        #[cfg(feature = "debug")]
        unsafe {
            LAST_INNER = other.0;
        }
        if t > 0.0 {
            if let Some(r) = hollow_direct(st, solid, other, &rm)? {
                return Ok(r);
            }
            boolean::boolean(st, Op::Cut, &[solid, other], 0.0)
        } else {
            // outward walls: the grown body minus the original, opened at the removed faces
            let grown_cut = boolean::boolean(st, Op::Cut, &[other, solid], 0.0)?;
            Ok(grown_cut)
        }
    }
}

/// Inward walls put together without a Boolean, when the inner body (every face moved
/// in by t but the removed ones, which keep their surfaces) lies inside the solid touching
/// it only on the removed faces: the solid's faces but the removed ones, the inner body's
/// faces turned inside out but the removed ones' images, and at each opening the rims
/// between each of its loops and the matching loop of its image (an opening and its image
/// on one surface, the image within it). Removed faces must not meet each other (their
/// images would then share stretches of their boundaries). None where it is not so: the
/// Boolean decides then.
fn hollow_direct(st: &mut Store, solid: S, inner: S, removed: &[u32]) -> R<Option<S>> {
    let outer_sh: Vec<S> = st.kids(solid.fwd()).to_vec();
    let inner_sh: Vec<S> = st.kids(inner.fwd()).to_vec();
    if outer_sh.len() != 1 || inner_sh.len() != 1 {
        return Ok(None);
    }
    let (osh, ish) = (outer_sh[0].xor(solid.rev()), inner_sh[0].xor(inner.rev()));
    let ofs: Vec<S> = st.kids(osh.fwd()).iter().map(|f| f.xor(osh.rev())).collect();
    let ifs: Vec<S> = st.kids(ish.fwd()).iter().map(|f| f.xor(ish.rev())).collect();
    // openings and their images (one face of the inner body on the same surface, as many
    // loops), not meeting one another
    let mut pairs: Vec<(S, S)> = Vec::new();
    let mut removed = removed.to_vec();
    crate::math::sort_by(&mut removed, |a, b| a < b);
    removed.dedup();
    for &r in &removed {
        let Some(&rf) = ofs.iter().find(|f| f.idx() == r) else { return Ok(None) };
        let s = st.f[rf.i()].s;
        let im: Vec<S> = ifs.iter().copied().filter(|f| st.f[f.i()].s == s).collect();
        if im.len() != 1 || im[0].rev() != rf.rev() || st.kids(im[0].fwd()).len() != st.kids(rf.fwd()).len() {
            return Ok(None);
        }
        // every edge of the opening convex (its neighbours move in away from it, so the
        // image lies within it)
        let adj = adjacency(st, &ofs);
        for e in st.explore(rf, Kind::Edge) {
            let Some(us) = adj.e.iter().find(|x| x.0 == e.idx()).map(|x| &x.1) else { return Ok(None) };
            if us.len() != 2 || edge_kind(st, e, us) != 1 {
                return Ok(None);
            }
        }
        pairs.push((rf, im[0]));
    }
    for (i, a) in pairs.iter().enumerate() {
        let ea = st.explore(a.0, Kind::Edge);
        for b in &pairs[i + 1..] {
            if st.explore(b.0, Kind::Edge).iter().any(|x| ea.iter().any(|y| y.idx() == x.idx())) {
                return Ok(None);
            }
        }
    }
    let mut faces: Vec<S> = ofs.iter().copied().filter(|f| !removed.contains(&f.idx())).collect();
    let mut rims: Vec<(S, S, S)> = Vec::new();
    for &(rf, im) in &pairs {
        let s = st.f[rf.i()].s;
        let tol = max(st.f[rf.i()].tol, st.f[im.i()].tol);
        let (wr, wi): (Vec<S>, Vec<S>) = (st.kids(rf.fwd()).to_vec(), st.kids(im.fwd()).to_vec());
        for (a, b) in wr.iter().zip(wi.iter()) {
            let la: Vec<S> = st.kids(a.fwd()).to_vec();
            let lb: Vec<S> = st.kids(b.fwd()).to_vec();
            // (the image's loop the other way round: its edges reversed, in reverse order)
            let na = st.wire(&la)?.xor(a.rev());
            let lb: Vec<S> = lb.iter().rev().map(|x| x.flip()).collect();
            let nb = st.wire(&lb)?.xor(b.rev());
            let rim = st.face(s, &[na, nb], tol)?;
            faces.push(rim.xor(rf.rev()));
            rims.push((rf, im, rim));
        }
    }
    let im_ids: Vec<u32> = pairs.iter().map(|p| p.1.idx()).collect();
    faces.extend(ifs.iter().filter(|f| !im_ids.contains(&f.idx())).map(|f| f.flip()));
    let shells = if pairs.is_empty() {
        // closed: the inner body's shell turned inside out is a void
        let a = st.shell(&ofs)?;
        let b = st.shell(&ifs.iter().map(|f| f.flip()).collect::<Vec<_>>())?;
        alloc::vec![a, b]
    } else {
        alloc::vec![st.shell(&faces)?]
    };
    let out = st.solid(&shells)?;
    // the solid's faces were valid and the inner body has just been checked in full: what
    // is new is the assembly (topology) and the rims (an outer loop going round
    // counter-clockwise in the surface's (u, v), the image's loop clockwise inside it)
    let area = |l: &Vec<V2>| {
        let mut a = 0.0;
        for i in 0..l.len() {
            let (p, q) = (l[i], l[(i + 1) % l.len()]);
            a += p[0] * q[1] - p[1] * q[0];
        }
        0.5 * a
    };
    for &(_, _, rim) in &rims {
        let ls = mass::uv_loops(st, rim, 4)?;
        if ls.len() != 2 || !(area(&ls[0]) > 0.0) || !(area(&ls[1]) < 0.0) || ls[1].iter().any(|q| mass::winding_uv(&ls[..1], *q) == 0) {
            return Ok(None);
        }
    }
    if !st.check(out).ok() {
        return Ok(None);
    }
    // history as the Boolean's: each opening and its image went into its rims
    let op = st.op_begin(20 + Op::Cut as u16, &0.0f64.to_le_bytes(), &[solid, inner]);
    for &(rf, im, rim) in &rims {
        let (a, b, c) = (st.f[rf.i()].tag, st.f[im.i()].tag, st.f[rim.i()].tag);
        st.op_rec(op, crate::lineage::H::Modified, a, c)?;
        st.op_rec(op, crate::lineage::H::Modified, b, c)?;
    }
    st.op_end(op, out);
    Ok(Some(out))
}

/// Hollow (t > 0, rounded joins) from its definition: the wall is the solid's points
/// within t of its faces other than the removed ones. The cavity is the solid less, for
/// every such face, its inward slab (the face thickened by t: points whose nearest point
/// is inside the face), and, for every concave edge between two such faces, the tube of
/// radius t about it with balls at its ends (points whose nearest point is on the edge:
/// the rounded joins). Any topology: thin features, faces that vanish.
fn hollow_slabs(st: &mut Store, solid: S, removed: &[u32], t: f64) -> R<S> {
    let faces = mass::face_uses(st, solid);
    let mut cutters: Vec<S> = Vec::new();
    for f in &faces {
        if removed.contains(&f.idx()) {
            continue;
        }
        cutters.push(thicken_raw(st, *f, -t)?);
    }
    let adj = adjacency(st, &faces);
    let mut balls: Vec<u32> = Vec::new();
    for (e, us) in &adj.e {
        if us.len() != 2 || us.iter().any(|u| removed.contains(&u.f)) {
            continue;
        }
        let es = S::new(Kind::Edge, *e);
        if edge_kind(st, es, us) != 2 {
            continue;
        }
        let ed = st.e[*e as usize];
        cutters.push(tube(st, ed.c, ed.t[0], ed.t[1], t)?);
        for v in ed.v {
            if !balls.contains(&v) {
                balls.push(v);
            }
        }
    }
    for v in balls {
        let p = st.v[v as usize].p;
        let f = crate::math::Frame::new(p, [0.0, 0.0, 1.0], None).ok_or(Error::new(Code::Internal, v, 0.0))?;
        cutters.push(crate::build::sphere(st, f, t)?);
    }
    // (the cavity does not depend on the order of the cuts, but an order can pass through
    // a shape where two cutters only just touch: then the other way round)
    let mark = st.mark();
    let first = carve(st, solid, &cutters);
    if first.is_ok() {
        return first;
    }
    st.rollback(mark)?;
    cutters.reverse();
    carve(st, solid, &cutters).or(first)
}

/// The solid less what is left of it after the cutters, one after the other.
fn carve(st: &mut Store, solid: S, cutters: &[S]) -> R<S> {
    let mut cav = solid;
    for c in cutters {
        cav = boolean::boolean(st, Op::Cut, &[cav, *c], 0.0)?;
    }
    boolean::boolean(st, Op::Cut, &[solid, cav], 0.0)
}

/// The solid tube of radius r about curve c over [t0, t1] (no end caps): a cylinder for
/// a line, a torus sector for a circular arc, a swept disk otherwise.
fn tube(st: &mut Store, c: u32, t0: f64, t1: f64, r: f64) -> R<S> {
    let p0 = eval::curve(&st.g, c, t0);
    match st.g.curves[c as usize] {
        Curve::Line { .. } => {
            let p1 = eval::curve_pt(&st.g, c, t1);
            let d = sub(p1, p0.p);
            let l = len(d);
            let f = crate::math::Frame::new(p0.p, d, None).ok_or(Error::new(Code::Degenerate, c, l))?;
            crate::build::cylinder(st, f, r, l)
        }
        Curve::Conic { f, a, b } if abs(a - b) <= 1e-12 * a => {
            // a disk about the arc's start, in the plane of the circle's axis, revolved
            let rad = unit(sub(p0.p, f.o), 1e-300).ok_or(Error::new(Code::Degenerate, c, 0.0))?;
            let df = crate::math::Frame::new(p0.p, unit(p0.d1, 1e-300).ok_or(Error::new(Code::Degenerate, c, 0.0))?, Some(rad)).ok_or(Error::new(Code::Degenerate, c, 0.0))?;
            let v = st.vertex(madd(p0.p, rad, r), 0.0)?;
            let ce = crate::build::arc_edge(st, df, r, 0.0, 2.0 * core::f64::consts::PI, v, v)?;
            let w = st.wire(&[ce])?;
            let disk = planar_face(st, &[w])?;
            crate::build::revolve(st, disk, f.o, f.z, t1 - t0)
        }
        _ => {
            let df = crate::math::Frame::new(p0.p, unit(p0.d1, 1e-300).ok_or(Error::new(Code::Degenerate, c, 0.0))?, None).ok_or(Error::new(Code::Degenerate, c, 0.0))?;
            let v = st.vertex(madd(p0.p, df.x, r), 0.0)?;
            let ce = crate::build::arc_edge(st, df, r, 0.0, 2.0 * core::f64::consts::PI, v, v)?;
            let w = st.wire(&[ce])?;
            let disk = planar_face(st, &[w])?;
            let va = st.vertex(p0.p, 0.0)?;
            let vb = st.vertex(eval::curve_pt(&st.g, c, t1), 0.0)?;
            let path = st.edge(c, t0, t1, va, vb, 0.0)?;
            let pw = st.wire(&[path])?;
            crate::sweep::sweep(st, disk, pw, crate::sweep::Mode::Frenet)
        }
    }
}

/// Thicken a face or an open shell (smooth across its internal edges) by t along its
/// normals (t < 0: the other side) into a solid.
pub fn thicken(st: &mut Store, shape: S, t: f64) -> R<S> {
    st.closed_op(|st| thicken_raw(st, shape, t))
}

fn thicken_raw(st: &mut Store, shape: S, t: f64) -> R<S> {
    st.chk(shape, None)?;
    if !t.is_finite() || t == 0.0 || !matches!(shape.kind(), Kind::Face | Kind::Shell) {
        return fail(Code::InvalidArg, NONE, t);
    }
    let mark = st.mark();
    let r = (|| {
        let sh = if shape.kind() == Kind::Face { st.shell(&[shape])? } else { shape };
        let op = st.op_begin(52, &bytes(&[t]), &[shape]);
        let faces = mass::face_uses(st, sh);
        let adj = adjacency(st, &faces);
        let mut news = Vec::new();
        for f in &faces {
            let s = st.f[f.i()].s;
            let ns = offset_surf(st, s, if f.rev() { -t } else { t })?;
            news.push((f.idx(), New { s: ns, d: t }));
        }
        let rb = resurface(st, sh, &news, op)?;
        // free edges get ruled side walls between the edge and its image
        let mut all: Vec<S> = faces.iter().map(|f| f.flip()).collect();
        all.extend(mass::face_uses(st, rb.shape));
        let mut sides = M::default();
        for (e, us) in &adj.e {
            if us.len() != 1 || st.e[*e as usize].c == NONE {
                continue;
            }
            let es = S::new(Kind::Edge, *e);
            let ne = S(rb.emap.get(*e).ok_or(Error::new(Code::Internal, *e, 0.0))?);
            let mut sv = [S(0); 2];
            for k in 0..2 {
                let (va, vb) = (st.e[es.i()].v[k], st.e[ne.i()].v[k]);
                sv[k] = match sides.get(va) {
                    Some(x) => S(x),
                    None => {
                        let x = crate::build::line_edge(st, S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb))?;
                        sides.set(va, x.0);
                        x
                    }
                };
            }
            all.push(wall(st, es, ne, sv[0], sv[1])?);
        }
        let sh2 = oriented_shell(st, &mut all, false)?;
        let so = st.solid(&[sh2])?;
        st.op_end(op, so);
        valid_or(st, so)
    })();
    rollback(st, mark, r)
}

/// Side wall between edge a and its offset image b (same direction): planar when the
/// four boundary edges are coplanar (for a closed edge and its image, a flat ring
/// bounded by both: the seam s0 = s1 is no boundary of a plane), otherwise a ruled
/// B-spline surface.
fn wall(st: &mut Store, a: S, b: S, s0: S, s1: S) -> R<S> {
    let (ea, eb) = (st.e[a.i()], st.e[b.i()]);
    let loop_ = [a, s1, b.flip(), s0.flip()];
    let m = st.mark();
    let flat = if s0 != s1 {
        let w = st.wire(&loop_)?;
        planar_face(st, &[w])
    } else {
        // the ring's boundary is a and b reversed; the larger one goes first (the outer
        // boundary sets the plane's normal, as the ruled wall's loop would orient it)
        let (wa, wb) = (st.wire(&[a])?, st.wire(&[b.flip()])?);
        let area = |st: &Store, w: S| len(crate::build::newell(&crate::build::wire_samples(st, w, 16)));
        let ws = if area(st, wa) >= area(st, wb) { [wa, wb] } else { [wb, wa] };
        planar_face(st, &ws)
    };
    if let Ok(f) = flat {
        return Ok(f);
    }
    let _ = st.rollback(m);
    let mut hs = [fit::to_hc(&st.g, ea.c, ea.t[0], ea.t[1])?, fit::to_hc(&st.g, eb.c, eb.t[0], eb.t[1])?];
    fit::compat(&mut hs)?;
    let n = hs[0].n();
    let mut cps = Vec::new();
    let mut ws = Vec::new();
    for i in 0..n {
        for h in &hs {
            let (p, w) = h.cp(i);
            cps.push(p);
            ws.push(w);
        }
    }
    let rat = ws.iter().any(|x| abs(x - ws[0]) > 1e-15);
    let s = st.g.nurbs_surf([hs[0].p as u32, 1], [n as u32, 2], &cps, if rat { Some(&ws) } else { None }, &hs[0].kn, &[0.0, 0.0, 1.0, 1.0])?;
    for e in [a, b, s0, s1] {
        if st.pcurve(e, s).is_none() {
            let c = pcurve::compute(st, e, s)?;
            let c2 = if e == s0 && s0 == s1 {
                // seam: forward use at u = 1, reversed use at u = 0
                let u = eval::curve2_pt(&st.g, c, st.e[e.i()].t[0])[0];
                if u < 0.5 { [pcurve::shifted(&mut st.g, c, [1.0, 0.0])?, c] } else { [c, pcurve::shifted(&mut st.g, c, [-1.0, 0.0])?] }
            } else {
                [c, NONE]
            };
            st.add_pcurve(e, s, c2)?;
        }
    }
    let w = st.wire(&loop_)?;
    st.face(s, &[w], 0.0)
}

/// Draft: faces turned by `ang` about their intersection with the neutral plane
/// (point o, normal = pull direction `dir`), so they taper along `dir` (planes turn,
/// cylinders coaxial with `dir` become cones).
pub fn draft(st: &mut Store, solid: S, faces: &[S], dir: V3, o: V3, ang: f64) -> R<S> {
    st.chk(solid, None)?;
    let dz = unit(dir, 1e-300).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
    if !(abs(ang) < HALF_PI - 1e-6) {
        return fail(Code::InvalidArg, NONE, ang);
    }
    let mark = st.mark();
    let r = (|| {
        let uses = mass::face_uses(st, solid);
        let mut news = Vec::new();
        for f in faces {
            st.chk(*f, Some(Kind::Face))?;
            let fu = *uses.iter().find(|u| u.idx() == f.idx()).ok_or(Error::new(Code::InvalidArg, f.0, 0.0))?;
            let sg = if fu.rev() { -1.0 } else { 1.0 };
            let s = st.f[f.i()].s;
            let ns = match st.g.surfs[s as usize] {
                Surf::Plane { f: pf } => {
                    // outward normal n (perpendicular to dir) turns towards dir by ang
                    let n = scale(pf.z, sg);
                    let h = unit(sub(n, scale(dz, dot(n, dz))), 1e-9).ok_or(Error::new(Code::Degenerate, f.0, 1.0))?;
                    // a point of the hinge (the plane's line in the neutral plane): move
                    // from the plane's origin within the plane along dir's projection
                    let w = sub(dz, scale(n, dot(n, dz)));
                    let hinge_pt = madd(pf.o, w, -dot(sub(pf.o, o), dz) / dot(w, dz));
                    let (sa, ca) = sincos(ang);
                    let n2 = add(scale(h, ca), scale(dz, sa));
                    let z = scale(n2, sg);
                    st.g.plane(Frame { o: hinge_pt, x: perp(z), z })?
                }
                Surf::Cyl { f: cf, r } if len(cross(cf.z, dz)) < 1e-12 => {
                    // the circle in the neutral plane stays; radius shrinks along dir
                    let h = dot(sub(o, cf.o), cf.z);
                    let a = if dot(cf.z, dz) > 0.0 { -ang } else { ang };
                    let a = if sg < 0.0 { -a } else { a };
                    st.g.cone(Frame { o: madd(cf.o, cf.z, h), ..cf }, r, a)?
                }
                _ => return fail(Code::Unsupported, f.0, 2.0),
            };
            news.push((f.idx(), New { s: ns, d: 0.0 }));
        }
        let mut prm = alloc::vec![ang];
        prm.extend_from_slice(&dz);
        prm.extend_from_slice(&o);
        prm.extend(faces.iter().map(|f| f.idx() as f64));
        let op = st.op_begin(53, &bytes(&prm), &[solid]);
        let rb = resurface(st, solid, &news, op)?;
        st.op_end(op, rb.shape);
        valid_or(st, rb.shape)
    })();
    rollback(st, mark, r)
}

/// Arc-join gap fills: fillets without the concave-corner rules (those corners are rounded
/// differently by an arc join; refused there rather than built another way).
fn gap_fill(st: &mut Store, s: S, gap: &[S], r: f64) -> R<S> {
    blend::blend(st, s, gap, Blend::Fillet(r), &[])
}
