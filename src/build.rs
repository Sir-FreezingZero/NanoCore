//! Shape construction: edges, planar faces, extrude (prism), revolve, and the
//! primitives built on them (box and cylinder by extrusion; cone, sphere and torus by
//! revolution), so one sweep code path produces every primitive.
//!
//! Sweeps recognise exact analytic surfaces (plane, cylinder, cone, sphere, torus) and
//! otherwise use surfaces of extrusion / revolution. Every face gets pcurves for all its
//! edges and loops that run counter-clockwise in (u,v) (material on the left); shell
//! orientation is then made consistent by propagation across shared edges and outward
//! by the sign of the enclosed volume.

use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::{Curve, Surf};
use crate::mass;
use crate::math::*;
use crate::topo::{flipped, Kind, Store, S};
use crate::xform::{self, Tr};
use alloc::vec::Vec;

mod along;

/// Small sorted map u32 -> u32 (no hashing: deterministic and compact).
#[derive(Default)]
pub struct M(Vec<(u32, u32)>);
impl M {
    pub fn get(&self, k: u32) -> Option<u32> {
        self.0.binary_search_by_key(&k, |e| e.0).ok().map(|i| self.0[i].1)
    }
    pub fn set(&mut self, k: u32, v: u32) {
        match self.0.binary_search_by_key(&k, |e| e.0) {
            Ok(i) => self.0[i].1 = v,
            Err(i) => self.0.insert(i, (k, v)),
        }
    }
}

fn deg(info: f64) -> Error {
    Error::new(Code::Degenerate, NONE, info)
}

// ------------------------------------------------------------------ edges

pub fn line_edge(st: &mut Store, a: S, b: S) -> R<S> {
    let (pa, pb) = (st.v[a.i()].p, st.v[b.i()].p);
    let l = dist(pa, pb);
    if l <= st.tol.lin {
        return fail(Code::Degenerate, b.0, l);
    }
    let c = st.g.line(pa, sub(pb, pa))?;
    st.edge(c, 0.0, l, a, b, 0.0)
}

/// Circular arc in frame f (centre f.o) from angle t0 to t1 between vertices a and b.
pub fn arc_edge(st: &mut Store, f: Frame, r: f64, t0: f64, t1: f64, a: S, b: S) -> R<S> {
    let c = st.g.conic(f, r, r)?;
    st.edge(c, t0, t1, a, b, 0.0)
}

/// Arc from vertex a through point m to vertex b.
pub fn arc3(st: &mut Store, a: S, m: V3, b: S) -> R<S> {
    let (p, q) = (st.v[a.i()].p, st.v[b.i()].p);
    let (u, v) = (sub(m, p), sub(q, p));
    let n = cross(u, v);
    let nn = dot(n, n);
    if nn <= 1e-24 * dot(u, u) * dot(v, v) {
        return fail(Code::Degenerate, b.0, 0.0);
    }
    // circumcentre of p, m, q
    let c = add(p, scale(add(scale(cross(v, n), dot(u, u)), scale(cross(n, u), dot(v, v))), 0.5 / nn));
    let r = dist(c, p);
    let f = Frame::new(c, n, Some(sub(p, c))).ok_or(deg(0.0))?;
    let lq = f.to_local(q);
    let mut t1 = atan2(lq[1], lq[0]);
    if t1 <= 0.0 {
        t1 += TAU;
    }
    arc_edge(st, f, r, 0.0, t1, a, b)
}

/// Closed polygon or polyline wire through points.
pub fn polygon(st: &mut Store, pts: &[V3], closed: bool) -> R<S> {
    if pts.len() < 2 {
        return fail(Code::InvalidArg, NONE, pts.len() as f64);
    }
    let vs = st.vertices(pts)?;
    let n = if closed { vs.len() } else { vs.len() - 1 };
    let mut es = Vec::with_capacity(n);
    for i in 0..n {
        es.push(line_edge(st, vs[i], vs[(i + 1) % vs.len()])?);
    }
    st.wire(&es)
}

// ------------------------------------------------------------------ planar faces

/// Points along an oriented wire (vertices and interior curve samples), in order.
pub(crate) fn wire_samples(st: &Store, w: S, per: usize) -> Vec<V3> {
    let mut out = Vec::new();
    for &e in st.kids(w) {
        let e = e.xor(w.rev());
        let ed = &st.e[e.i()];
        for k in 0..per {
            let f = k as f64 / per as f64;
            let f = if e.rev() { 1.0 - f } else { f };
            let t = ed.t[0] + (ed.t[1] - ed.t[0]) * f;
            out.push(if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve_pt(&st.g, ed.c, t) });
        }
    }
    out
}

pub(crate) fn newell(p: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    let c = p[0];
    for i in 0..p.len() {
        let (a, b) = (sub(p[i], c), sub(p[(i + 1) % p.len()], c));
        n = add(n, cross(a, b));
    }
    n
}

/// pcurve of edge e on plane surface s (exact for lines, conics and NURBS in the plane).
pub fn pcurve_plane(st: &mut Store, e: S, s: u32) -> R<()> {
    if st.pcurve(e, s).is_some() {
        return Ok(());
    }
    let c2 = plane_c2(st, e, s)?;
    st.add_pcurve(e, s, [c2, NONE])
}

/// The 2D curve of edge e's 3D curve in the parameter plane of plane surface s.
pub fn plane_c2(st: &mut Store, e: S, s: u32) -> R<u32> {
    let Surf::Plane { f } = st.g.surfs[s as usize] else { return fail(Code::WrongKind, s, 0.0) };
    let c = st.e[e.i()].c;
    if c == NONE {
        return fail(Code::Degenerate, e.0, 0.0);
    }
    let y = f.y();
    let l2 = |p: V3| {
        let q = f.to_local(p);
        [q[0], q[1]]
    };
    let tol = st.tol.lin.max(1e-9);
    let c2 = match st.g.curves[c as usize] {
        Curve::Line { o, d } => {
            if abs(dot(d, f.z)) > 1e-9 || abs(f.to_local(o)[2]) > tol {
                return fail(Code::Geometry, e.0, dot(d, f.z));
            }
            st.g.line2(l2(o), [dot(d, f.x), dot(d, y)])?
        }
        Curve::Conic { f: cf, a, b } => {
            if abs(abs(dot(cf.z, f.z)) - 1.0) > 1e-9 || abs(f.to_local(cf.o)[2]) > tol {
                return fail(Code::Geometry, e.0, 1.0);
            }
            st.g.conic2(l2(cf.o), [dot(cf.x, f.x), dot(cf.x, y)], a, b, dot(cf.z, f.z) > 0.0)?
        }
        Curve::Nurbs(h) => {
            let cp = h.cps();
            let n = h.n[0] as usize;
            let mut q = Vec::with_capacity(n);
            for i in 0..n {
                let p = [st.g.reals[cp + 3 * i], st.g.reals[cp + 3 * i + 1], st.g.reals[cp + 3 * i + 2]];
                if abs(f.to_local(p)[2]) > tol {
                    return fail(Code::Geometry, e.0, f.to_local(p)[2]);
                }
                q.push(l2(p));
            }
            let (ko, nk) = h.knots_u();
            let k: Vec<f64> = st.g.reals[ko..ko + nk].to_vec();
            let w: Option<Vec<f64>> = if h.rational { Some(st.g.reals[h.weights()..h.weights() + n].to_vec()) } else { None };
            st.g.nurbs(1, [h.deg[0] as u32, 0], [n as u32, 1], q.as_flattened(), w.as_deref(), &k, &[])?
        }
    };
    Ok(c2)
}

/// Face on surface s; planar surfaces get their missing pcurves computed (exact).
pub fn face_auto(st: &mut Store, s: u32, wires: &[S], tol: f64) -> R<S> {
    let f = st.face(s, wires, tol)?;
    if matches!(st.g.surfs[s as usize], Surf::Plane { .. }) {
        for &w in wires {
            for &e in &st.kids(w).to_vec() {
                pcurve_plane(st, e, s)?;
            }
        }
    }
    Ok(f)
}

/// Planar face within one loop of edges.
pub fn flat_face(st: &mut Store, edges: &[S]) -> R<S> {
    let w = st.wire(edges)?;
    planar_face(st, &[w])
}

/// Planar face from closed wires (first = outer). The plane normal is chosen so the
/// outer wire runs counter-clockwise; inner wires are reversed if needed.
pub fn planar_face(st: &mut Store, wires: &[S]) -> R<S> {
    if wires.is_empty() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    for &w in wires {
        st.chk(w, Some(Kind::Wire))?;
        if !st.wire_closed(w) {
            return fail(Code::NotClosed, w.0, 0.0);
        }
    }
    let outer = wire_samples(st, wires[0], 8);
    let n = newell(&outer);
    let ext = outer.iter().fold(0.0, |far, p| max(far, dist(*p, outer[0])));
    let z = unit(n, 1e-24 * ext * ext).ok_or(deg(0.0))?;
    // x along the first edge's start direction for readable parameters
    let e0 = st.kids(wires[0])[0];
    let ed = st.e[e0.i()];
    let x = if ed.c != NONE { eval::curve(&st.g, ed.c, ed.t[0]).d1 } else { perp(z) };
    let f = Frame::new(outer[0], z, Some(x)).or_else(|| Frame::new(outer[0], z, None)).ok_or(deg(1.0))?;
    let tol = st.tol.lin.max(ext * 1e-12);
    let mut ws = Vec::with_capacity(wires.len());
    for (i, &w) in wires.iter().enumerate() {
        let smp = wire_samples(st, w, 8);
        if let Some(bad) = smp.iter().find(|p| abs(f.to_local(**p)[2]) > tol) {
            return fail(Code::Geometry, w.0, f.to_local(*bad)[2]);
        }
        let wn = newell(&smp);
        ws.push(if i > 0 && dot(wn, z) > 0.0 { w.flip() } else { w });
    }
    let s = st.g.plane(f)?;
    for &w in &ws {
        for &e in &st.kids(w).to_vec() {
            pcurve_plane(st, e, s)?;
        }
    }
    st.face(s, &ws, 0.0)
}

// ------------------------------------------------------------------ orientation

/// Make face orientations consistent across shared edges (each manifold edge used once
/// in each direction). Faces are flipped in place; components are handled separately.
pub fn orient_faces(st: &Store, faces: &mut [S]) {
    // (edge index << 32 | face slot << 1 | effective direction) for every edge use
    let mut uses: Vec<u64> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        st.each_use(*f, &mut |e| {
            if st.e[e.i()].c != NONE {
                uses.push(((e.idx() as u64) << 32) | ((i as u64) << 1) | e.rev() as u64);
            }
        });
    }
    sort_u64(&mut uses);
    let face_of = |u: u64| (u as u32) >> 1;
    let dir_of = |u: u64| u & 1 == 1;
    let mut flip: Vec<i8> = alloc::vec![-1; faces.len()];
    let mut stack: Vec<u32> = Vec::new();
    for start in 0..faces.len() {
        if flip[start] >= 0 {
            continue;
        }
        flip[start] = 0;
        stack.push(start as u32);
        while let Some(i) = stack.pop() {
            let fi = flip[i as usize] == 1;
            // every edge of face i
            st.each_use(faces[i as usize], &mut |e| {
                let k = (e.idx() as u64) << 32;
                let lo = lower_bound(&uses, k);
                let hi = lower_bound(&uses, k + (1 << 32));
                if hi - lo != 2 || face_of(uses[lo]) == face_of(uses[lo + 1]) {
                    return;
                }
                let (a, b) = if face_of(uses[lo]) == i { (uses[lo], uses[lo + 1]) } else { (uses[lo + 1], uses[lo]) };
                let j = face_of(b) as usize;
                // want (a.dir ^ fi) != (b.dir ^ fj)
                let fj = !(dir_of(a) ^ fi ^ dir_of(b));
                if flip[j] < 0 {
                    flip[j] = fj as i8;
                    stack.push(j as u32);
                }
            });
        }
    }
    for (i, f) in faces.iter_mut().enumerate() {
        *f = f.fwd().xor(flip[i] == 1);
    }
}

/// Shell from faces with consistent orientation; outward (positive volume) unless
/// `void`, in which case the enclosed volume is negative.
pub fn oriented_shell(st: &mut Store, faces: &mut [S], void: bool) -> R<S> {
    orient_faces(st, faces);
    let sh = st.shell(faces)?;
    let v = mass::volume_sign(st, sh, false)?;
    if (v < 0.0) != void {
        for f in faces.iter_mut() {
            *f = f.flip();
        }
        return st.shell(faces);
    }
    Ok(sh)
}

/// Closed shell from faces consistently oriented already, turned if it is inside out.
pub(crate) fn outward_shell(st: &mut Store, faces: &[S]) -> R<S> {
    let shell = st.shell(faces)?;
    if mass::volume(st, shell)? < 0.0 {
        return st.shell(&flipped(faces));
    }
    Ok(shell)
}

// ------------------------------------------------------------------ extrude

/// Numbers as an operation's stored parameters.
pub(crate) fn bytes(v: &[f64]) -> Vec<u8> {
    let mut out = Vec::with_capacity(8 * v.len());
    for x in v {
        out.extend_from_slice(&x.to_le_bytes());
    }
    out
}

/// What a swept profile gives: a planar face its solid; a wire or an edge the sheet of
/// its side faces (a shell, or the one face), consistently oriented.
fn sheet(st: &mut Store, faces: &mut [S]) -> R<S> {
    orient_faces(st, faces);
    match faces {
        [] => fail(Code::Degenerate, NONE, 0.0),
        [f] => Ok(*f),
        _ => st.shell(faces),
    }
}

/// A profile to sweep: a face, a wire or an edge.
fn profile(st: &Store, prof: S) -> R<bool> {
    st.chk(prof, None)?;
    match prof.kind() {
        Kind::Face => Ok(true),
        Kind::Wire | Kind::Edge => Ok(false),
        _ => fail(Code::WrongKind, prof.0, Kind::Face as u32 as f64),
    }
}

/// A swept profile's far end: edge `e` moved by tr, on the far vertices `vs`.
fn far_edge(st: &mut Store, op: u32, e: S, tr: &Tr, vs: &M) -> R<S> {
    let ed = st.e[e.i()];
    let c = xform::curve(&mut st.g, ed.c, tr)?;
    let v = |k: usize| S::new(Kind::Vertex, vs.get(ed.v[k]).unwrap());
    let ne = st.edge(c, ed.t[0], ed.t[1], v(0), v(1), ed.tol)?;
    st.op_gen(op, e, ne)?;
    Ok(ne)
}

/// The far cap: planar face `prof` moved by tr, on the far edges `es`.
fn far_cap(st: &mut Store, op: u32, prof: S, tr: &Tr, edges: &[S], es: &M) -> R<S> {
    let ps = st.f[prof.i()].s;
    let s = xform::surf(&mut st.g, ps, tr)?;
    let far = |e: S| S::new(Kind::Edge, es.get(e.idx()).unwrap());
    for &e in edges {
        let pc = st.pcurve(e, ps).ok_or(Error::new(Code::Geometry, e.0, 0.0))?;
        st.add_pcurve(far(e), s, pc)?;
    }
    let mut ws = Vec::new();
    for &w in &st.kids(prof).to_vec() {
        let l: Vec<S> = st.kids(w).iter().map(|e| far(*e).xor(e.rev())).collect();
        ws.push(st.wire(&l)?.xor(w.rev()));
    }
    let cap = st.face(s, &ws, st.f[prof.i()].tol)?;
    st.op_gen(op, prof, cap)?;
    Ok(cap)
}

/// Prism of a face, wire or edge along vector `vec` (see `sheet`). Lineage: the profile face is the
/// bottom cap (shared); top cap, top edges and vertices are Generated from their
/// profile counterparts; side faces from profile edges; vertical edges from vertices.
pub fn extrude(st: &mut Store, prof: S, vec: V3) -> R<S> {
    extrude_from(st, prof, vec, None)
}

/// `extrude` of a face of a body: a wall that runs along the face beside it is made on that
/// face's surface (see `along`).
pub fn extrude_from(st: &mut Store, prof: S, vec: V3, body: Option<S>) -> R<S> {
    if let Some(b) = body {
        st.chk(b, None)?;
    }
    let solid = profile(st, prof)?;
    let l = len(vec);
    if !(l > st.tol.lin) || !l.is_finite() {
        return fail(Code::Degenerate, NONE, l);
    }
    let d = scale(vec, 1.0 / l);
    if solid {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[prof.i()].s as usize] else { return fail(Code::Unsupported, prof.0, 1.0) };
        if abs(dot(pf.z, d)) < 1e-9 {
            return fail(Code::Degenerate, prof.0, dot(pf.z, d));
        }
    }
    let op = st.op_begin(1, &bytes(&vec), &[prof]);
    let tr = Tr::translate(vec);
    let verts = st.explore(prof, Kind::Vertex);
    let edges = st.explore(prof, Kind::Edge);
    let (mut tv, mut ve, mut te) = (M::default(), M::default(), M::default());
    // (loose profiles: the edges end a little off their vertices, and so do the walls beside
    // the edges across)
    let mut off: Vec<(u32, f64)> = Vec::new();
    for &e in &edges {
        let ed = st.e[e.i()];
        for k in 0..2 {
            off.push((ed.v[k], dist(eval::curve_pt(&st.g, ed.c, ed.t[k]), st.v[ed.v[k] as usize].p)));
        }
    }
    for &v in &verts {
        let loose = off.iter().filter(|x| x.0 == v.idx()).fold(0.0, |m, x| max(m, x.1));
        let loose = if loose > st.tol.lin { loose * 1.01 } else { 0.0 };
        let p = st.v[v.i()].p;
        let nv = st.vertex(add(p, vec), st.v[v.i()].tol)?;
        let c = st.g.line(p, d)?;
        let e = st.edge(c, 0.0, l, v, nv, loose)?;
        tv.set(v.idx(), nv.idx());
        ve.set(v.idx(), e.idx());
        st.op_gen(op, v, nv)?;
        st.op_gen(op, v, e)?;
    }
    for &e in &edges {
        let ne = far_edge(st, op, e, &tr, &tv)?;
        te.set(e.idx(), ne.idx());
    }
    // (an edge the profile uses both ways is a slit in it: the solid goes on across it, with no
    // walls there)
    let mut slits: Vec<u32> = Vec::new();
    if solid {
        let mut seen: Vec<u32> = Vec::new();
        st.each_use(prof, &mut |e| if seen.contains(&e.idx()) { slits.push(e.idx()) } else { seen.push(e.idx()) });
    }
    let beside = body.map_or(M::default(), |b| along::beside(st, b, prof));
    let mut faces = Vec::new();
    if solid {
        faces.push(prof);
        faces.push(far_cap(st, op, prof, &tr, &edges, &te)?);
    }
    for &e in edges.iter().filter(|e| !slits.contains(&e.idx())) {
        let ed = st.e[e.i()];
        let tes = S::new(Kind::Edge, te.get(e.idx()).unwrap());
        let vv = |k: usize| S::new(Kind::Edge, ve.get(ed.v[k]).unwrap());
        if let Some(f) = beside.get(e.idx()) {
            let sides = along::Sides { near: e.fwd(), far: tes, across: [vv(0), vv(1)] };
            if let Some(wall) = along::wall(st, S::new(Kind::Face, f), &sides, vec)? {
                st.op_gen(op, e, wall)?;
                faces.push(wall);
                continue;
            }
        }
        // surface, sign of u along t, where u starts on the top edge, the frame of a plane
        let (s, sg, top, frame) = match st.g.curves[ed.c as usize] {
            Curve::Line { o, d: ld } => {
                let z = unit(cross(ld, d), 1e-12).ok_or(deg(2.0))?;
                let f = Frame { o, x: ld, z };
                let s = st.g.plane(f)?;
                let y = f.y();
                (s, 1.0, [dot(vec, ld), dot(vec, y)], Some(f))
            }
            Curve::Conic { f, a, b } if a == b && abs(abs(dot(f.z, d)) - 1.0) < 1e-12 => {
                let sg = if dot(f.z, d) > 0.0 { 1.0 } else { -1.0 };
                let s = st.g.cylinder(Frame { o: f.o, x: f.x, z: d }, a)?;
                (s, sg, [0.0, l], None)
            }
            _ => {
                let s = st.g.extrusion(ed.c, d)?;
                (s, 1.0, [0.0, l], None)
            }
        };
        let (pb, pt) = (st.g.line2([0.0, 0.0], [sg, 0.0])?, st.g.line2(top, [sg, 0.0])?);
        // pcurve of the vertical edge at the vertex with curve parameter t
        let vert_pc = |st: &mut Store, t: f64, k: usize| -> R<u32> {
            match frame {
                Some(f) => {
                    let q = f.to_local(st.v[ed.v[k] as usize].p);
                    st.g.line2([q[0], q[1]], [dot(d, f.x), dot(d, f.y())])
                }
                None => st.g.line2([sg * t, 0.0], [0.0, 1.0]),
            }
        };
        let (p0, p1) = (vert_pc(st, ed.t[0], 0)?, vert_pc(st, ed.t[1], 1)?);
        st.add_pcurve(e, s, [pb, NONE])?;
        st.add_pcurve(tes, s, [pt, NONE])?;
        // the vertical edges in the order the loop takes them (one, used twice, on a closed edge)
        let (first, second) = if sg > 0.0 { ((vv(1), p1), (vv(0), p0)) } else { ((vv(0), p0), (vv(1), p1)) };
        if first.0 == second.0 {
            st.add_pcurve(first.0, s, [first.1, second.1])?;
        } else {
            st.add_pcurve(first.0, s, [first.1, NONE])?;
            st.add_pcurve(second.0, s, [second.1, NONE])?;
        }
        let lp = [e.xor(sg < 0.0), first.0, tes.xor(sg > 0.0), second.0.flip()];
        let w = st.wire(&lp)?;
        let sf = st.face(s, &[w], 0.0)?;
        st.op_gen(op, e, sf)?;
        faces.push(sf);
    }
    let so = if solid {
        let sh = oriented_shell(st, &mut faces, false)?;
        st.solid(&[sh])?
    } else {
        sheet(st, &mut faces)?
    };
    st.op_end(op, so);
    Ok(so)
}

// ------------------------------------------------------------------ revolve

/// Revolve a planar face, wire or edge about the axis (o, a) by `ang` (0 < ang <= 2 pi).
/// The axis must lie in the profile's plane and the profile on one side of it.
pub fn revolve(st: &mut Store, prof: S, ao: V3, axis: V3, ang: f64) -> R<S> {
    let solid = profile(st, prof)?;
    let a = unit(axis, 1e-300).ok_or(deg(0.0))?;
    if !(ang > 1e-9) || ang > TAU + 1e-9 {
        return fail(Code::InvalidArg, NONE, ang);
    }
    let full = ang >= TAU - 1e-9;
    let th = if full { TAU } else { ang };
    let tol = st.tol.lin;
    let pwires = match prof.kind() {
        Kind::Face => st.kids(prof).to_vec(),
        Kind::Wire => alloc::vec![prof],
        _ => alloc::vec![st.wire(&[prof])?],
    };
    let mut smp = Vec::new();
    for &w in &pwires {
        smp.extend(wire_samples(st, w, 8));
    }
    // radial direction: towards the profile
    let mut x = if solid {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[prof.i()].s as usize] else { return fail(Code::Unsupported, prof.0, 1.0) };
        if abs(dot(pf.z, a)) > 1e-9 || abs(dot(sub(ao, pf.o), pf.z)) > tol.max(1e-9) {
            return fail(Code::Unsupported, prof.0, 2.0);
        }
        cross(a, pf.z)
    } else {
        // the plane through the axis and the profile's farthest point holds all of it
        let mut far = [0.0; 3];
        for p in &smp {
            let q = sub(*p, ao);
            let q = madd(q, a, -dot(q, a));
            if len(q) > len(far) {
                far = q;
            }
        }
        let x = unit(far, tol).ok_or(deg(1.0))?;
        let n = cross(a, x);
        if smp.iter().any(|p| abs(dot(sub(*p, ao), n)) > tol.max(1e-9)) {
            return fail(Code::Unsupported, prof.0, 2.0);
        }
        x
    };
    let far = smp.iter().map(|p| dot(sub(*p, ao), x)).fold(0.0, |m: f64, r| if abs(r) > abs(m) { r } else { m });
    if far < 0.0 {
        x = scale(x, -1.0);
    }
    if let Some(bad) = smp.iter().find(|p| dot(sub(**p, ao), x) < -tol.max(1e-9)) {
        return fail(Code::SelfIntersect, prof.0, dot(sub(*bad, ao), x));
    }
    let rho = |p: V3| dot(sub(p, ao), x);
    let hgt = |p: V3| dot(sub(p, ao), a);
    let on_axis = |p: V3| rho(p) <= tol;
    let mut prm = alloc::vec![ang];
    prm.extend_from_slice(&ao);
    prm.extend_from_slice(&a);
    let op = st.op_begin(2, &bytes(&prm), &[prof]);
    let rot = Tr::rotate(ao, a, th);
    let verts = st.explore(prof, Kind::Vertex);
    let edges = st.explore(prof, Kind::Edge);
    let (mut rv, mut arc, mut re) = (M::default(), M::default(), M::default());
    for &v in &verts {
        let p = st.v[v.i()].p;
        if on_axis(p) {
            rv.set(v.idx(), v.idx());
            continue;
        }
        let nv = if full { v } else { st.vertex(rot.pt(p), st.v[v.i()].tol)? };
        rv.set(v.idx(), nv.idx());
        let cf = Frame { o: madd(ao, a, hgt(p)), x, z: a };
        let e = arc_edge(st, cf, rho(p), 0.0, th, v, nv)?;
        arc.set(v.idx(), e.idx());
        st.op_gen(op, v, e)?;
        if !full {
            st.op_gen(op, v, nv)?;
        }
    }
    let is_axis_edge = |st: &Store, e: S| {
        let ed = &st.e[e.i()];
        on_axis(st.v[ed.v[0] as usize].p) && on_axis(st.v[ed.v[1] as usize].p) && matches!(st.g.curves[ed.c as usize], Curve::Line { .. })
    };
    for &e in &edges {
        let ne = if full || is_axis_edge(st, e) { e } else { far_edge(st, op, e, &rot, &rv)? };
        re.set(e.idx(), ne.idx());
    }
    let mut dgn = M::default(); // degenerate edges at on-axis vertices, created on demand
    let mut groups: Vec<Vec<S>> = Vec::new();
    for (wi, w) in pwires.iter().enumerate() {
        groups.push(Vec::new());
        let wedges: Vec<S> = st.kids(*w).iter().map(|e| e.fwd()).collect();
        for e in wedges {
            if is_axis_edge(st, e) {
                continue;
            }
            let ed = st.e[e.i()];
            let res = S::new(Kind::Edge, re.get(e.idx()).unwrap());
            let f = side_face(st, e, res, &ed, ao, a, x, th, full, &arc, &mut dgn, &rho, &hgt)?;
            st.op_gen(op, e, f)?;
            groups[if full { wi } else { 0 }].push(f);
        }
    }
    if !solid {
        let so = sheet(st, &mut groups[0])?;
        st.op_end(op, so);
        return Ok(so);
    }
    if !full {
        // caps: profile (shared) and its rotated copy
        let cap = far_cap(st, op, prof, &rot, &edges, &re)?;
        groups[0].push(prof);
        groups[0].push(cap);
        groups.truncate(1);
    }
    let mut shells = Vec::new();
    for (i, g) in groups.iter_mut().enumerate() {
        if g.is_empty() {
            continue;
        }
        shells.push(oriented_shell(st, g, i > 0)?);
    }
    if shells.is_empty() {
        return fail(Code::Degenerate, prof.0, 0.0);
    }
    let so = st.solid(&shells)?;
    st.op_end(op, so);
    Ok(so)
}

/// The face swept by one profile edge.
#[allow(clippy::too_many_arguments)]
fn side_face(
    st: &mut Store,
    e: S,
    res: S,
    ed: &crate::topo::Edge,
    ao: V3,
    a: V3,
    x: V3,
    th: f64,
    full: bool,
    arc: &M,
    dgn: &mut M,
    rho: &dyn Fn(V3) -> f64,
    hgt: &dyn Fn(V3) -> f64,
) -> R<S> {
    let fr = |h: f64| Frame { o: madd(ao, a, h), x, z: a };
    let p0 = st.v[ed.v[0] as usize].p;
    let p1 = st.v[ed.v[1] as usize].p;
    // ---- planar annulus / sector: line perpendicular to the axis
    if let Curve::Line { o, d } = st.g.curves[ed.c as usize] {
        if abs(dot(d, a)) < 1e-12 {
            let s = st.g.plane(fr(hgt(o)))?;
            let (vin, vout) = if rho(p0) <= rho(p1) { (0, 1) } else { (1, 0) };
            let arc_of = |k: usize| arc.get(ed.v[k]).map(|i| S::new(Kind::Edge, i));
            for k in [0, 1] {
                if let Some(ae) = arc_of(k) {
                    let r = rho([p0, p1][k]);
                    let c2 = st.g.conic2([0.0, 0.0], [1.0, 0.0], r, r, true)?;
                    st.add_pcurve(ae, s, [c2, NONE])?;
                }
            }
            let outer = arc_of(vout).ok_or(deg(3.0))?;
            if full {
                let w = st.wire(&[outer])?;
                let mut ws = alloc::vec![w];
                if let Some(inn) = arc_of(vin) {
                    ws.push(st.wire(&[inn.flip()])?);
                }
                return st.face(s, &ws, 0.0);
            }
            let (rl, dr) = (rho(o), dot(d, x));
            let (sn, cs) = sincos(th);
            let c0 = st.g.line2([rl, 0.0], [dr, 0.0])?;
            let c1 = st.g.line2([rl * cs, rl * sn], [dr * cs, dr * sn])?;
            st.add_pcurve(e, s, [c0, NONE])?;
            st.add_pcurve(res, s, [c1, NONE])?;
            let eo = e.xor(vin == 1);
            let mut lp = alloc::vec![eo, outer, res.xor(vin == 1).flip()];
            if let Some(inn) = arc_of(vin) {
                lp.push(inn.flip());
            }
            let w = st.wire(&lp)?;
            return st.face(s, &[w], 0.0);
        }
    }
    // ---- curved: u = rotation angle, v = vo + sv * t
    let (s, vo, sv) = match st.g.curves[ed.c as usize] {
        Curve::Line { o, d } => {
            let (dr, dh) = (dot(d, x), dot(d, a));
            if abs(dr) < 1e-12 {
                (st.g.cylinder(fr(0.0), rho(o))?, hgt(o), if dh > 0.0 { 1.0 } else { -1.0 })
            } else {
                let sg = if dh > 0.0 { 1.0 } else { -1.0 };
                let q = madd(o, d, ed.t[0]);
                let ang = atan2(sg * dr, sg * dh);
                (st.g.cone(fr(hgt(q)), rho(q).max(0.0), ang)?, -sg * ed.t[0], sg)
            }
        }
        // (an arc about a centre past the axis: no torus has it with its tube the right way)
        Curve::Conic { f, a: ra, b: rb } if ra == rb && rho(f.o) >= -st.tol.lin => {
            let (rc, hc) = (rho(f.o), hgt(f.o));
            let al = atan2(dot(f.x, a), dot(f.x, x));
            let (sa, ca) = sincos(al);
            let sg = if dot(f.y(), add(scale(x, -sa), scale(a, ca))) > 0.0 { 1.0 } else { -1.0 };
            let vm = al + sg * 0.5 * (ed.t[0] + ed.t[1]);
            let al = al - TAU * round(vm / TAU);
            let s = if abs(rc) <= st.tol.lin { st.g.sphere(fr(hc), ra)? } else { st.g.torus(fr(hc), rc, ra)? };
            (s, al, sg)
        }
        _ => (st.g.revolution(ed.c, ao, a)?, 0.0, 1.0),
    };
    let v_at = |t: f64| vo + sv * t;
    let (v0, v1) = (v_at(ed.t[0]), v_at(ed.t[1]));
    // boundary edge (arc or degenerate) at vertex k
    let mut ring = |st: &mut Store, k: usize| -> R<S> {
        let vi = ed.v[k];
        if let Some(i) = arc.get(vi) {
            return Ok(S::new(Kind::Edge, i));
        }
        if let Some(i) = dgn.get(vi) {
            return Ok(S::new(Kind::Edge, i));
        }
        let vs = S::new(Kind::Vertex, vi);
        let de = st.edge(NONE, 0.0, th, vs, vs, 0.0)?;
        dgn.set(vi, de.idx());
        Ok(de)
    };
    let (r0, r1) = (ring(st, 0)?, ring(st, 1)?);
    let a0 = st.g.line2([0.0, v0], [1.0, 0.0])?;
    let a1 = st.g.line2([0.0, v1], [1.0, 0.0])?;
    let e0 = st.g.line2([0.0, vo], [0.0, sv])?;
    let e1 = st.g.line2([th, vo], [0.0, sv])?;
    let up = sv > 0.0;
    // rings: the lower one is used forward
    if r0 == r1 {
        let pc = if up { [a0, a1] } else { [a1, a0] };
        st.add_pcurve(r0, s, pc)?;
    } else {
        st.add_pcurve(r0, s, [a0, NONE])?;
        st.add_pcurve(r1, s, [a1, NONE])?;
    }
    if full {
        st.add_pcurve(e, s, if up { [e1, e0] } else { [e0, e1] })?;
    } else {
        st.add_pcurve(e, s, [e0, NONE])?;
        st.add_pcurve(res, s, [e1, NONE])?;
    }
    let lp = if up { [r0, res, r1.flip(), e.flip()] } else { [r1, res.flip(), r0.flip(), e] };
    let w = st.wire(&lp)?;
    st.face(s, &[w], 0.0)
}

// ------------------------------------------------------------------ projection

/// Loose edges joined by their shared vertices into wires, closed ones where they close.
pub fn runs_of(st: &mut Store, mut left: Vec<S>) -> R<Vec<S>> {
    let mut runs = Vec::new();
    while !left.is_empty() {
        // from a free end if there is one, else anywhere on a closed run
        let ends = |st: &Store, e: S| st.e[e.i()].v;
        let mut first = (0, false);
        for i in 0..2 * left.len() {
            let v = ends(st, left[i / 2])[i % 2];
            let mut n = 0;
            for &e in &left {
                let w = ends(st, e);
                n += (w[0] == v) as u32 + (w[1] == v) as u32;
            }
            if n == 1 {
                first = (i / 2, i % 2 == 1);
                break;
            }
        }
        let e = left.swap_remove(first.0).xor(first.1);
        let mut run = alloc::vec![e];
        let mut at = ends(st, e)[if first.1 { 0 } else { 1 }];
        while let Some(i) = left.iter().position(|&e| ends(st, e).contains(&at)) {
            let e = left.swap_remove(i);
            let v = ends(st, e);
            run.push(e.xor(v[0] != at));
            at = if v[0] == at { v[1] } else { v[0] };
        }
        runs.push(st.wire(&run)?);
    }
    Ok(runs)
}

/// Edge or wire `prof` projected onto `target` along `dir`: a compound of wires, one per
/// connected run of the image, in order along `dir` (BRepProj_Projection: the profile's
/// sheet through the target, sectioned with it). Empty when nothing is met.
pub fn project(st: &mut Store, target: S, prof: S, dir: V3) -> R<S> {
    if profile(st, prof)? {
        return fail(Code::WrongKind, prof.0, Kind::Wire as u32 as f64);
    }
    let d = unit(dir, 1e-300).ok_or(deg(0.0))?;
    // extents along dir
    let ext = |st: &Store, s: S| -> R<(f64, f64)> {
        let b = mass::bbox(st, s)?;
        let (mut lo, mut hi) = (0.0, 0.0);
        for k in 0..3 {
            lo += min(b[k] * d[k], b[k + 3] * d[k]);
            hi += max(b[k] * d[k], b[k + 3] * d[k]);
        }
        Ok((lo, hi))
    };
    let ((t0, t1), (p0, p1)) = (ext(st, target)?, ext(st, prof)?);
    let l = (t1 - t0) + (p1 - p0);
    let m = 0.01 * l + 100.0 * st.tol.lin;
    let start = xform::shape(st, prof, &Tr::translate(scale(d, t0 - p1 - m)))?;
    let sh = extrude(st, start, scale(d, l + 2.0 * m))?;
    let r = crate::boolean::boolean(st, crate::boolean::Op::Section, &[target, sh], 0.0)?;
    let left: Vec<S> = st.explore(r, Kind::Edge).iter().map(|e| e.fwd()).collect();
    let mut runs: Vec<(f64, S)> = Vec::new();
    for w in runs_of(st, left)? {
        let pts = wire_samples(st, w, 4);
        runs.push((pts.iter().map(|p| dot(*p, d)).sum::<f64>() / pts.len() as f64, w));
    }
    crate::math::sort_by(&mut runs, |a, b| a.0 < b.0);
    let ws: Vec<S> = runs.iter().map(|r| r.1).collect();
    st.compound(&ws)
}

// ------------------------------------------------------------------ primitives

fn pos(x: f64) -> bool {
    x.is_finite() && x > 0.0
}

/// Box with one corner at f.o spanning dx, dy, dz along the frame axes.
pub fn make_box(st: &mut Store, f: Frame, dx: f64, dy: f64, dz: f64) -> R<S> {
    if !(pos(dx) && pos(dy) && pos(dz)) {
        return fail(Code::Degenerate, NONE, dx.min(dy).min(dz));
    }
    let p = [f.o, f.to_world([dx, 0.0, 0.0]), f.to_world([dx, dy, 0.0]), f.to_world([0.0, dy, 0.0])];
    let w = polygon(st, &p, true)?;
    let face = planar_face(st, &[w])?;
    extrude(st, face, scale(f.z, dz))
}

pub fn cylinder(st: &mut Store, f: Frame, r: f64, h: f64) -> R<S> {
    if !(pos(r) && pos(h)) {
        return fail(Code::Degenerate, NONE, r.min(h));
    }
    let face = disk(st, f, r, f.to_world([r, 0.0, 0.0]))?;
    extrude(st, face, scale(f.z, h))
}

/// Disk of radius r about a frame's origin, its one vertex at `start` (on the x axis).
pub fn disk(st: &mut Store, f: Frame, r: f64, start: V3) -> R<S> {
    let v = st.vertex(start, 0.0)?;
    let circle = arc_edge(st, f, r, 0.0, TAU, v, v)?;
    flat_face(st, &[circle])
}

/// Profile in the frame's (x, z) half-plane, revolved a full turn about f.z.
fn revolve_profile(st: &mut Store, f: Frame, w: S) -> R<S> {
    let face = planar_face(st, &[w])?;
    revolve(st, face, f.o, f.z, TAU)
}

/// Cone (or truncated cone) with base radius r1 at f.o, top radius r2 at height h.
pub fn cone(st: &mut Store, f: Frame, r1: f64, r2: f64, h: f64) -> R<S> {
    if !pos(h) || !(r1 >= 0.0) || !(r2 >= 0.0) || !(r1.max(r2) > 0.0) || !r1.is_finite() || !r2.is_finite() {
        return fail(Code::Degenerate, NONE, r1.max(r2));
    }
    let pt = |r: f64, z: f64| f.to_world([r, 0.0, z]);
    let mut pts = alloc::vec![pt(0.0, 0.0)];
    if r1 > 0.0 {
        pts.push(pt(r1, 0.0));
    }
    if r2 > 0.0 {
        pts.push(pt(r2, h));
    }
    pts.push(pt(0.0, h));
    let w = polygon(st, &pts, true)?;
    revolve_profile(st, f, w)
}

pub fn sphere(st: &mut Store, f: Frame, r: f64) -> R<S> {
    if !pos(r) {
        return fail(Code::Degenerate, NONE, r);
    }
    let s = st.vertex(f.to_world([0.0, 0.0, -r]), 0.0)?;
    let n = st.vertex(f.to_world([0.0, 0.0, r]), 0.0)?;
    let arc = arc3(st, s, f.to_world([r, 0.0, 0.0]), n)?;
    let ax = line_edge(st, n, s)?;
    let w = st.wire(&[arc, ax])?;
    revolve_profile(st, f, w)
}

pub fn torus(st: &mut Store, f: Frame, big: f64, r: f64) -> R<S> {
    if !(pos(big) && pos(r)) || r >= big {
        return fail(Code::Degenerate, NONE, big - r);
    }
    let tube = Frame { o: f.to_world([big, 0.0, 0.0]), x: f.x, z: scale(f.y(), -1.0) };
    let face = disk(st, tube, r, f.to_world([big + r, 0.0, 0.0]))?;
    revolve(st, face, f.o, f.z, TAU)
}
