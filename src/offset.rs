//! Offsets, hollow solids, thickening and draft: one engine, `resurface`.
//!
//! `resurface` gives some faces of a shape new surfaces and rebuilds the topology with
//! the same structure: every vertex touching a changed face moves to the common point of
//! its faces' new surfaces (Gauss-Newton on the signed distance functions of the
//! intersection engine, minimum-norm steps), every edge between two changed or
//! differently changed faces becomes the branch of their new intersection through its new
//! vertices, and an edge whose faces move together (a seam, a free boundary, or a tangent
//! junction offset by the same distance) becomes the image of its pcurve on the new
//! surface (exact lines/circles where the image is one, otherwise a fitted curve with the
//! same parameter), so its pcurves carry over unchanged.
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
use crate::geom::{Curve, Curve2, Surf};
use crate::isect;
use crate::lineage::H;
use crate::mass;
use crate::math::*;
use crate::pcurve;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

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

/// A face's new surface and the distance it moved along its outward normal (0 when the
/// surface is replaced otherwise, e.g. by draft).
#[derive(Clone, Copy)]
pub struct New {
    pub s: u32,
    pub d: f64,
}

/// Natural normal (su x sv direction) at uv; at singular points (poles) of analytic
/// surfaces the gradient of the distance function, which has the same sense.
fn natural_normal(st: &Store, s: u32, uv: V2) -> V3 {
    let e = eval::surf(&st.g, s, uv[0], uv[1]);
    let n = cross(e.su, e.sv);
    if len(n) > 1e-12 * (1.0 + dot(e.su, e.su) + dot(e.sv, e.sv)) {
        return unit(n, 1e-300).unwrap();
    }
    isect::implicit(&st.g, s, e.p).map_or([0.0, 0.0, 1.0], |x| x.1)
}

/// uv of point p on face surface s (near `hint`).
fn uv_on(st: &Store, s: u32, p: V3, hint: Option<V2>) -> V2 {
    let (u, v, _) = eval::invert(&st.g, s, p, hint, [-1e9, 1e9, -1e9, 1e9]);
    [u, v]
}

/// Point nearest x on all surfaces (signed distance functions; Gauss-Newton with
/// minimum-norm steps, so a vertex on fewer than three independent surfaces moves
/// perpendicularly to them).
fn solve_point(st: &Store, ss: &[u32], x0: V3, tol: f64) -> R<V3> {
    let mut x = x0;
    let k = ss.len();
    let mut hints: Vec<Option<V2>> = alloc::vec![None; k];
    for _ in 0..200 {
        let mut f = [0.0f64; 8];
        let mut j = [[0.0f64; 3]; 8];
        let mut res: f64 = 0.0;
        for i in 0..k.min(8) {
            let (v, gr) = isect::fval(&st.g, ss[i], x, &mut hints[i]);
            f[i] = v;
            j[i] = gr;
            res = res.max(abs(v));
        }
        if res <= tol * 1e-3 {
            return Ok(x);
        }
        // (J J^T + l I) y = f; dx = -J^T y
        let n = k.min(8);
        let mut a = [[0.0f64; 9]; 8];
        for r in 0..n {
            for c in 0..n {
                a[r][c] = dot(j[r], j[c]) + if r == c { 1e-14 } else { 0.0 };
            }
            a[r][8] = f[r];
        }
        for c in 0..n {
            let mut p = c;
            for r in c + 1..n {
                if abs(a[r][c]) > abs(a[p][c]) {
                    p = r;
                }
            }
            a.swap(c, p);
            let pv = a[c][c];
            if abs(pv) < 1e-300 {
                break;
            }
            for r in 0..n {
                if r != c {
                    let m = a[r][c] / pv;
                    for cc in c..9 {
                        a[r][cc] -= m * a[c][cc];
                    }
                }
            }
        }
        let mut dx = [0.0; 3];
        for r in 0..n {
            let y = if abs(a[r][r]) > 1e-300 { a[r][8] / a[r][r] } else { 0.0 };
            dx = madd(dx, j[r], -y);
        }
        x = add(x, dx);
        if len(dx) < 1e-16 * (1.0 + len(x)) {
            break;
        }
    }
    let mut res: f64 = 0.0;
    for (i, &s) in ss.iter().enumerate() {
        res = res.max(abs(isect::fval(&st.g, s, x, &mut hints[i]).0));
    }
    if res <= tol {
        Ok(x)
    } else {
        fail(Code::Geometry, NONE, res)
    }
}

/// Curve t -> S(pc(t)) over [t0, t1]: a line or circle with the same parameter when the
/// image is one, otherwise an interpolating cubic with the same parameter.
fn image_curve(st: &mut Store, s: u32, pc: u32, t0: f64, t1: f64) -> R<u32> {
    let g = &st.g;
    let at = |t: f64| -> (V3, V3, V3) {
        let [q, d1, d2] = eval::curve2(g, pc, t);
        let e = eval::surf(g, s, q[0], q[1]);
        let c1 = madd(scale(e.su, d1[0]), e.sv, d1[1]);
        let mut c2 = add(scale(e.suu, d1[0] * d1[0]), add(scale(e.suv, 2.0 * d1[0] * d1[1]), scale(e.svv, d1[1] * d1[1])));
        c2 = add(c2, madd(scale(e.su, d2[0]), e.sv, d2[1]));
        (e.p, c1, c2)
    };
    let (p, c1, c2) = at(t0);
    let sz = 1.0 + len(p);
    let probe: Vec<(f64, V3)> = crate::math::spread(t0, t1, 8).iter().map(|&t| (t, at(t).0)).collect();
    // line: constant unit velocity
    if len(c2) < 1e-12 * sz && abs(len(c1) - 1.0) < 1e-12 {
        let o = madd(p, c1, -t0);
        if probe.iter().all(|(t, q)| dist(madd(o, c1, *t), *q) < 1e-11 * sz) {
            return st.g.line(o, c1);
        }
    }
    // circle traversed at unit angular speed: C'' = -(C - centre), |C'| = r
    let r = len(c1);
    if r > 1e-12 && abs(len(c2) - r) < 1e-10 * sz {
        let ctr = add(p, c2);
        let x = scale(sub(p, ctr), 1.0 / r);
        let y = scale(c1, 1.0 / r);
        let (sn, cs) = sincos(t0);
        let fx = sub(scale(x, cs), scale(y, sn));
        let fy = add(scale(x, sn), scale(y, cs));
        let z = cross(fx, fy);
        let f = Frame { o: ctr, x: fx, z };
        if probe.iter().all(|(t, q)| { let (s1, c1_) = sincos(*t); dist(madd(madd(ctr, fx, r * c1_), fy, r * s1), *q) < 1e-11 * sz }) {
            return st.g.conic(f, r, r);
        }
    }
    // interpolation at the edge's own parameters, refined to the approximation tolerance
    let tol = st.tol.approx * 0.1;
    let mut n = 16;
    loop {
        let ts: Vec<f64> = crate::math::spread(t0, t1, n);
        let pts: Vec<f64> = ts.iter().flat_map(|&t| at(t).0).collect();
        let (kn, cp) = fit::interpolate(&ts, &pts, 3, 3)?;
        let mut q = [0.0; 3];
        let mut err: f64 = 0.0;
        for i in 0..n {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            fit::value(&kn, 3, &cp, 3, t, &mut q);
            err = err.max(dist(q, at(t).0));
        }
        if err <= tol || n >= 1024 {
            let cps: Vec<V3> = cp.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            return st.g.nurbs_curve(3, &cps, None, &kn);
        }
        n *= 2;
    }
}

/// Closed spline curve c (one period over [r0, r0 + per]) as a new spline over [ta, tb],
/// tb past r0 + per: interpolated through its points at t wrapped into the period,
/// refined to a tenth of the approximation tolerance (as image_curve).
fn rewrap(st: &mut Store, c: u32, r0: f64, per: f64, ta: f64, tb: f64) -> R<u32> {
    let g = &st.g;
    let at = |t: f64| eval::curve_pt(g, c, r0 + eval::rem(t - r0, per));
    let tol = st.tol.approx * 0.1;
    let mut n = match &g.curves[c as usize] {
        Curve::Nurbs(h) => h.n[0] as usize,
        _ => 16,
    };
    loop {
        let ts: Vec<f64> = crate::math::spread(ta, tb, n);
        let pts: Vec<f64> = ts.iter().flat_map(|&t| at(t)).collect();
        let (kn, cp) = fit::interpolate(&ts, &pts, 3, 3)?;
        let mut q = [0.0; 3];
        let mut err: f64 = 0.0;
        for i in 0..n {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            fit::value(&kn, 3, &cp, 3, t, &mut q);
            err = err.max(dist(q, at(t)));
        }
        if err <= tol || n >= 4096 {
            let cps: Vec<V3> = cp.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
            return st.g.nurbs_curve(3, &cps, None, &kn);
        }
        n *= 2;
    }
}

/// The same curve run backwards: (curve, new range).
fn reversed(st: &mut Store, c: u32, t0: f64, t1: f64) -> R<(u32, f64, f64)> {
    Ok(match st.g.curves[c as usize] {
        Curve::Line { o, d } => (st.g.line(o, scale(d, -1.0))?, -t1, -t0),
        Curve::Conic { f, a, b } => (st.g.conic(Frame { o: f.o, x: f.x, z: scale(f.z, -1.0) }, a, b)?, -t1, -t0),
        Curve::Nurbs(_) => {
            let h = fit::to_hc(&st.g, c, t1, t0)?;
            (h.to_geo(&mut st.g)?, 0.0, 1.0)
        }
    })
}

/// One face use of an edge.
#[derive(Clone, Copy)]
struct EUse {
    f: u32,
    /// edge traversed backwards by the face entity's loop
    back: bool,
    /// face used reversed in the shape (outward = -natural normal)
    frev: bool,
}

struct Adj {
    /// (edge idx, uses)
    e: Vec<(u32, Vec<EUse>)>,
}

fn adjacency(st: &Store, faces: &[S]) -> Adj {
    let mut e: Vec<(u32, Vec<EUse>)> = Vec::new();
    for &f in faces {
        for &w in st.kids(f.fwd()) {
            for &eu in st.kids(w) {
                let u = EUse { f: f.idx(), back: eu.rev() ^ w.rev(), frev: f.rev() };
                match e.binary_search_by_key(&eu.idx(), |x| x.0) {
                    Ok(i) => e[i].1.push(u),
                    Err(i) => e.insert(i, (eu.idx(), alloc::vec![u])),
                }
            }
        }
    }
    Adj { e }
}

/// Outward normal of face use u at the edge's parameter t, and the direction from the
/// edge into the face.
fn side(st: &Store, e: S, u: &EUse, t: f64) -> Option<(V3, V3)> {
    let ed = st.e[e.i()];
    let s = st.f[u.f as usize].s;
    let pc = st.pcurve(e, s)?;
    let c2 = if u.back && pc[1] != NONE { pc[1] } else { pc[0] };
    let q = eval::curve2_pt(&st.g, c2, t);
    let nn = natural_normal(st, s, q);
    let mut tg = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300)?;
    if u.back {
        tg = scale(tg, -1.0);
    }
    let into = cross(nn, tg);
    Some((if u.frev { scale(nn, -1.0) } else { nn }, into))
}

/// Edge kind between its two face uses: 0 tangent (smooth), 1 convex, 2 concave.
fn edge_kind(st: &Store, e: S, uses: &[EUse]) -> u8 {
    let ed = st.e[e.i()];
    if uses.len() < 2 || uses[0].f == uses[1].f || ed.c == NONE {
        return 0;
    }
    let mut kind = 0;
    for i in 0..3 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * (0.25 + 0.25 * i as f64);
        let (Some((n1, _)), Some((n2, i2))) = (side(st, e, &uses[0], t), side(st, e, &uses[1], t)) else { return 0 };
        if len(cross(n1, n2)) < 1e-7 && dot(n1, n2) > 0.0 {
            continue;
        }
        kind = if dot(i2, n1) < 0.0 { 1 } else { 2 };
    }
    kind
}

/// Largest angle (as |n1 x n2|) between the two faces' normals along edge e, None where
/// they face apart (a fold) or cannot be evaluated.
fn kink(st: &Store, e: S, uses: &[EUse]) -> Option<f64> {
    let ed = st.e[e.i()];
    if uses.len() < 2 || uses[0].f == uses[1].f || ed.c == NONE {
        return Some(0.0);
    }
    let mut m: f64 = 0.0;
    for i in 0..5 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * (0.1 + 0.2 * i as f64);
        let ((n1, _), (n2, _)) = (side(st, e, &uses[0], t)?, side(st, e, &uses[1], t)?);
        if dot(n1, n2) <= 0.0 {
            return None;
        }
        m = m.max(len(cross(n1, n2)));
    }
    Some(m)
}

/// The rebuilt shape and the images of the old edges (edge idx -> new edge ref).
pub struct Rebuilt {
    pub shape: S,
    pub emap: M,
}

/// Rebuild `shape` (solid or shell) with new surfaces for the faces in `news`
/// (face idx -> New).
pub fn resurface(st: &mut Store, shape: S, news: &[(u32, New)], op: u32) -> R<Rebuilt> {
    let faces = mass::face_uses(st, shape);
    let new_of = |f: u32| news.iter().find(|x| x.0 == f).map(|x| x.1);
    let adj = adjacency(st, &faces);
    let tol = st.tol.lin;
    let ltol = st.tol.approx.max(tol * 10.0);
    // ---- vertices
    let mut vfaces: Vec<(u32, Vec<u32>)> = Vec::new();
    for (e, us) in &adj.e {
        let ed = st.e[*e as usize];
        for v in ed.v {
            let i = match vfaces.binary_search_by_key(&v, |x| x.0) {
                Ok(i) => i,
                Err(i) => {
                    vfaces.insert(i, (v, Vec::new()));
                    i
                }
            };
            for u in us {
                if !vfaces[i].1.contains(&u.f) {
                    vfaces[i].1.push(u.f);
                }
            }
        }
    }
    let mut vmap = M::default();
    for (v, fs) in &vfaces {
        if fs.iter().all(|f| new_of(*f).is_none()) {
            continue;
        }
        let p = st.v[*v as usize].p;
        // outward normals of the faces at the vertex
        let mut ns = Vec::new();
        let mut ss = Vec::new();
        let mut ds = Vec::new();
        for &f in fs {
            let s = st.f[f as usize].s;
            let uv = uv_on(st, s, p, None);
            let rev = faces.iter().find(|x| x.idx() == f).map_or(false, |x| x.rev());
            let n = natural_normal(st, s, uv);
            ns.push(if rev { scale(n, -1.0) } else { n });
            let nw = new_of(f);
            ss.push(nw.map_or(s, |x| x.s));
            ds.push(nw.map_or(0.0, |x| x.d));
        }
        // smooth: the faces share a normal there (to 1e-9, or nearly enough, as at a
        // rolling-ball blend's fitted tangency, that offsetting along it strays from the
        // new surfaces' meeting point less (d times the angle) than solving for that
        // point, where they are all but tangent, can be trusted to: as for edges)
        // (a face that collapses to this vertex, a blend narrowing to a pinch, has no
        // normal of its own there: its limit is its neighbours', so it does not count)
        let pole: Vec<bool> = fs.iter().map(|&f| {
            adj.e.iter().any(|(e, us)| { let ed = st.e[*e as usize]; ed.c == NONE && ed.v[0] == *v && us.iter().any(|u| u.f == f) })
        }).collect();
        let n0 = (0..ns.len()).find(|&i| !pole[i]).map_or(ns[0], |i| ns[i]);
        let ang = ns.iter().zip(&pole).filter(|x| !*x.1).map(|(n, _)| if dot(*n, n0) > 0.0 { len(cross(*n, n0)) } else { f64::INFINITY }).fold(0.0, max);
        let smooth = (ang < 1e-9 || ang * ang * abs(ds[0]).max(tol) <= ltol) && ds.iter().all(|d| *d == ds[0]);
        let q = if smooth && fs.iter().all(|f| new_of(*f).is_some()) {
            madd(p, n0, ds[0])
        } else {
            let mut u: Vec<u32> = Vec::new();
            for s in ss {
                if !u.contains(&s) {
                    u.push(s);
                }
            }
            solve_point(st, &u, madd(p, ns[0], ds[0] * 0.0), ltol).map_err(|e| Error::new(e.code(), S::new(Kind::Vertex, *v).0, e.info()))?
        };
        // (offset along a shared normal that is only nearly shared: the new surfaces meet
        // within d times the angle of it)
        let vt = if smooth && ang >= 1e-9 { st.v[*v as usize].tol.max(1.1 * abs(ds[0]) * ang) } else { st.v[*v as usize].tol };
        let nv = st.vertex(q, vt)?;
        vmap.set(*v, nv.idx());
        let (a, b) = (st.v[*v as usize].tag, st.v[nv.i()].tag);
        st.op_rec(op, H::Modified, a, b)?;
    }
    // ---- collapses: a face narrower than the offset vanishes. An edge whose ends the
    // offset carries past each other (new chord against the old) shrinks to a point: its
    // ends merge. A face with such an edge left with two distinct vertices or fewer
    // vanishes (a corner patch to a point, a strip to an edge between its long sides'
    // neighbours); a merged vertex is where the remaining faces' new surfaces meet.
    let mut adj = adj;
    let mut gone_e: Vec<u32> = Vec::new();
    let mut gone_f: Vec<u32> = Vec::new();
    // (strip's second long edge, the edge it merges into, same direction)
    let mut joined: Vec<(u32, u32, bool)> = Vec::new();
    let mut forced: Vec<u32> = Vec::new();
    {
        let mut par: Vec<(u32, u32)> = Vec::new();
        fn find(par: &[(u32, u32)], v: u32) -> u32 {
            let mut x = v;
            while let Some(&(_, p)) = par.iter().find(|q| q.0 == x) {
                if p == x {
                    break;
                }
                x = p;
            }
            x
        }
        for (e, us) in &adj.e {
            let ed = st.e[*e as usize];
            if ed.c == NONE || ed.v[0] == ed.v[1] || !us.iter().any(|u| new_of(u.f).is_some()) {
                continue;
            }
            let (a0, a1) = (st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
            let (b0, b1) = (st.v[vmap.get(ed.v[0]).unwrap_or(ed.v[0]) as usize].p, st.v[vmap.get(ed.v[1]).unwrap_or(ed.v[1]) as usize].p);
            let (oc, nc) = (sub(a1, a0), sub(b1, b0));
            if dot(oc, nc) < 0.0 || len(nc) <= ltol {
                gone_e.push(*e);
                let (r0, r1) = (find(&par, ed.v[0]), find(&par, ed.v[1]));
                if r0 != r1 {
                    par.push((r1, r0));
                }
            }
        }
        if !gone_e.is_empty() {
            let root = |v: u32| find(&par, v);
            // faces that vanish
            for &f in &faces {
                if gone_f.contains(&f.idx()) {
                    continue;
                }
                let es: Vec<u32> = st.explore(f, Kind::Edge).iter().map(|e| e.idx()).collect();
                if !es.iter().any(|e| gone_e.contains(e)) {
                    continue;
                }
                let mut vs: Vec<u32> = Vec::new();
                for e in &es {
                    for v in st.e[*e as usize].v {
                        let r = root(v);
                        if !vs.contains(&r) {
                            vs.push(r);
                        }
                    }
                }
                if vs.len() <= 2 {
                    gone_f.push(f.idx());
                }
            }
            // merged vertices: on the new surfaces of the faces still there around them
            let mut groups: Vec<(u32, Vec<u32>)> = Vec::new();
            for &(v, _) in &par {
                for x in [v, root(v)] {
                    let r = root(x);
                    match groups.iter_mut().find(|g| g.0 == r) {
                        Some(g) => {
                            if !g.1.contains(&x) {
                                g.1.push(x)
                            }
                        }
                        None => groups.push((r, alloc::vec![x])),
                    }
                }
            }
            for (_, mem) in &groups {
                let mut ss: Vec<u32> = Vec::new();
                let mut c = [0.0; 3];
                for &v in mem {
                    c = add(c, st.v[vmap.get(v).unwrap_or(v) as usize].p);
                    if let Ok(i) = vfaces.binary_search_by_key(&v, |x| x.0) {
                        for &f in &vfaces[i].1 {
                            if gone_f.contains(&f) {
                                continue;
                            }
                            let s = new_of(f).map_or(st.f[f as usize].s, |x| x.s);
                            if !ss.contains(&s) {
                                ss.push(s);
                            }
                        }
                    }
                }
                let c = scale(c, 1.0 / mem.len() as f64);
                let q = solve_point(st, &ss, c, ltol)?;
                let tv = mem.iter().map(|v| st.v[*v as usize].tol).fold(0.0, max);
                let nv = st.vertex(q, tv)?;
                for &v in mem {
                    vmap.set(v, nv.idx());
                }
            }
            // a vanishing strip: its two long edges become one, between their other faces
            for &f in &gone_f {
                let mut longs: Vec<(u32, EUse)> = Vec::new();
                for (e, us) in &adj.e {
                    if gone_e.contains(e) || !us.iter().any(|u| u.f == f) {
                        continue;
                    }
                    if let Some(o) = us.iter().find(|u| u.f != f) {
                        longs.push((*e, *o));
                    }
                }
                if longs.len() != 2 {
                    if !longs.is_empty() {
                        return fail(Code::Unsupported, S::new(Kind::Face, f).0, 6.0);
                    }
                    continue;
                }
                let ((ea, ua), (eb, ub)) = (longs[0], longs[1]);
                let (va, vb) = (st.e[ea as usize].v, st.e[eb as usize].v);
                let same = root(va[0]) == root(vb[0]);
                let ubb = EUse { f: ub.f, back: if same { ub.back } else { !ub.back }, frev: ub.frev };
                if let Ok(i) = adj.e.binary_search_by_key(&ea, |x| x.0) {
                    adj.e[i].1 = alloc::vec![ua, ubb];
                }
                joined.push((eb, ea, same));
                forced.push(ea);
            }
        }
    }
    let nvx = |v: u32| vmap.get(v).unwrap_or(v);
    // ---- edges
    let mut emap = M::default(); // edge idx -> new edge ref bits (S)
    for (e, us) in &adj.e {
        if gone_e.contains(e) || joined.iter().any(|j| j.0 == *e) {
            continue;
        }
        let es = S::new(Kind::Edge, *e);
        let ed = st.e[*e as usize];
        let changed: Vec<bool> = us.iter().map(|u| new_of(u.f).is_some()).collect();
        let moved = ed.v.iter().any(|v| vmap.get(*v).is_some());
        if !changed.iter().any(|c| *c) && !moved {
            continue;
        }
        let (v0, v1) = (nvx(ed.v[0]), nvx(ed.v[1]));
        let (p0, p1) = (st.v[v0 as usize].p, st.v[v1 as usize].p);
        let (sv0, sv1) = (S::new(Kind::Vertex, v0), S::new(Kind::Vertex, v1));
        if ed.c == NONE {
            // degenerate (pole) edge: recreated at the moved vertex, pcurve at its new v
            let ne = st.edge(NONE, ed.t[0], ed.t[1], sv0, sv1, ed.tol)?;
            for u in us {
                let so = st.f[u.f as usize].s;
                let sn = new_of(u.f).map_or(so, |x| x.s);
                let pc = st.pcurve(es, so).ok_or(Error::new(Code::Geometry, *e, 0.0))?;
                let c2 = if let Curve2::Line { o, d } = st.g.curves2[pc[0] as usize] {
                    let uv = uv_on(st, sn, p0, Some(o));
                    let lo = if abs(d[0]) > abs(d[1]) { [o[0], uv[1]] } else { [uv[0], o[1]] };
                    st.g.line2(lo, d)?
                } else {
                    return fail(Code::Unsupported, *e, 3.0);
                };
                st.add_pcurve(ne, sn, [c2, NONE])?;
            }
            emap.set(*e, ne.0);
            continue;
        }
        let distinct = us.len() >= 2 && us[0].f != us[1].f;
        let kind = edge_kind(st, es, us);
        let same_d = !distinct || {
            let (a, b) = (new_of(us[0].f), new_of(us[1].f));
            match (a, b) {
                (Some(a), Some(b)) => a.d == b.d && a.d != 0.0 || (a.s == b.s),
                (None, None) => true,
                _ => false,
            }
        };
        // carried as the image of one face's pcurve where the faces are smooth across it:
        // exactly (kind 0), or so nearly (a rolling-ball blend's fitted tangency) that the
        // image strays less from the other new surface (about d times the angle) than an
        // intersection of the two, nearly tangent there, could be trusted to (tol / angle)
        // (the image strays from the other new surface by up to d times the angle: the
        // new edge's tolerance covers that)
        let mut stray = 0.0;
        let nearly = kind != 0 && same_d && {
            let d = [us[0].f, us[1].f].iter().filter_map(|f| new_of(*f)).map(|x| abs(x.d)).fold(0.0, max);
            kink(st, es, us).map_or(false, |a| {
                stray = 1.1 * d * a;
                a * a * d.max(tol) <= ltol
            })
        };
        let carry = (!distinct || kind == 0 || nearly) && same_d && !forced.contains(e);
        let (c, t0, t1, flip, keep_pc) = if !changed.iter().any(|c| *c) || carry {
            // same pcurves: the curve is the image of the first use's pcurve
            let u0 = us[0];
            let so = st.f[u0.f as usize].s;
            let c = if changed[0] {
                let pc = st.pcurve(es, so).ok_or(Error::new(Code::Geometry, *e, 1.0))?;
                image_curve(st, new_of(u0.f).unwrap().s, pc[0], ed.t[0], ed.t[1])?
            } else {
                ed.c
            };
            // parameters of the moved ends on the (same-parameter) curve
            let span = ed.t[1] - ed.t[0];
            // near the old parameters (a closed curve has other copies a period away)
            // (within a quarter of the span: a closed edge's two ends are one point, and
            // the far end's parameter would run the edge past its curve)
            let w = if matches!(st.g.curves[c as usize], Curve::Line { .. }) { 1e12 } else { min(1.0, 0.25 * abs(span)) };
            let pr = |st: &Store, t: f64, q: V3| eval::project_curve(&st.g, c, t - w, t + w, q).0;
            let ta = if vmap.get(ed.v[0]).is_some() { pr(st, ed.t[0], p0) } else { ed.t[0] };
            let mut tb = if vmap.get(ed.v[1]).is_some() { pr(st, ed.t[1], p1) } else { ed.t[1] };
            if v0 == v1 {
                tb = ta + span;
            }
            (c, ta, tb, false, true)
        } else {
            // intersection of the two new surfaces through the new vertices
            let (fa, fb) = (us[0].f, us[1].f);
            let sa = new_of(fa).map_or(st.f[fa as usize].s, |x| x.s);
            let sb = new_of(fb).map_or(st.f[fb as usize].s, |x| x.s);
            let om = eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
            let pm = solve_point(st, &[sa, sb], om, ltol)?;
            let mut bb = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN];
            mass::edge_box(st, es, &mut bb);
            // the new curve's extent: points of the old edge carried onto both new surfaces
            // (an offset curve can be larger than the old one: a hole's grows with it)
            let mut qs = alloc::vec![p0, p1, pm];
            for i in 1..8 {
                if i == 4 {
                    continue;
                }
                let o = eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0);
                if let Ok(q) = solve_point(st, &[sa, sb], o, ltol) {
                    qs.push(q);
                }
            }
            for q in &qs {
                for k in 0..3 {
                    bb[k] = bb[k].min(q[k]);
                    bb[k + 3] = bb[k + 3].max(q[k]);
                }
            }
            let m = 0.05 * dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]) + 10.0 * ltol;
            for k in 0..3 {
                bb[k] -= m;
                bb[k + 3] += m;
            }
            let ba = isect::param_box(&st.g, sa, &bb);
            let bbx = isect::param_box(&st.g, sb, &bb);
            let isect::Ss::Curves(brs) = isect::surf_surf(&mut st.g, sa, ba, sb, bbx, &bb, ltol)? else { return fail(Code::Geometry, *e, 2.0) };
            let mut best: Option<(f64, isect::Branch)> = None;
            for br in brs {
                let dd = qs.iter().map(|q| eval::project_curve(&st.g, br.c, br.t[0], br.t[1], *q).1).fold(0.0, max);
                if best.map_or(true, |b| dd < b.0) {
                    best = Some((dd, br));
                }
            }
            let (dd, br) = best.ok_or(Error::new(Code::Geometry, *e, 3.0))?;
            if dd > 100.0 * ltol {
                return fail(Code::Geometry, *e, dd);
            }
            let (mut c, mut r0, mut r1) = (br.c, br.t[0], br.t[1]);
            let per = r1 - r0;
            let told = eval::curve(&st.g, ed.c, ed.t[0]).d1;
            let mut ta = eval::project_curve(&st.g, c, r0, r1, p0).0;
            if dot(eval::curve(&st.g, c, ta).d1, told) < 0.0 {
                (c, r0, r1) = reversed(st, c, r0, r1)?;
                ta = eval::project_curve(&st.g, c, r0, r1, p0).0;
            }
            let mut tb = eval::project_curve(&st.g, c, r0, r1, p1).0;
            if br.closed {
                if v0 == v1 {
                    tb = ta + per;
                } else {
                    while tb <= ta + 1e-12 {
                        tb += per;
                    }
                }
                // a closed spline is not periodic in its parameter: past r1 it would be
                // extrapolated, so the run from ta is refitted on [ta, tb]
                if tb > r1 + 1e-12 * per.max(1.0) && matches!(st.g.curves[c as usize], Curve::Nurbs(_)) {
                    c = rewrap(st, c, r0, per, ta, tb)?;
                }
            } else if tb <= ta {
                // ends crossed over: as above, a change of topology
                return fail(Code::Unsupported, *e, 4.0);
            }
            (c, ta, tb, false, false)
        };
        let _ = flip;
        let dev = if keep_pc { 0.0 } else { isect::deviation(&st.g, c, [t0, t1], new_of(us[0].f).map_or(st.f[us[0].f as usize].s, |x| x.s), new_of(us[us.len() - 1].f).map_or(st.f[us[us.len() - 1].f as usize].s, |x| x.s)) };
        let etol = if dev > tol { dev * 1.05 } else { ed.tol };
        let etol = if nearly { etol.max(stray) } else { etol };
        // an edge the offset turns inside out (shorter than the distance, its ends cross):
        // the offset changes the topology there, which this rebuild does not do
        if !(t1 - t0 > st.tol.par) {
            return fail(Code::Unsupported, *e, t1 - t0);
        }
        let ne = st.edge(c, t0, t1, sv0, sv1, etol)?;
        if dev > tol {
            pcurve::raise_vtol(st, sv0, dev * 1.06);
            pcurve::raise_vtol(st, sv1, dev * 1.06);
        }
        let mut done: Vec<u32> = Vec::new();
        for u in us {
            if done.contains(&u.f) {
                continue;
            }
            done.push(u.f);
            let so = st.f[u.f as usize].s;
            let sn = new_of(u.f).map_or(so, |x| x.s);
            let pc = if keep_pc {
                st.pcurve(es, so).ok_or(Error::new(Code::Geometry, *e, 5.0))?
            } else {
                let mut c2 = pcurve::compute(st, ne, sn)?;
                // on a periodic surface, in the period the old pcurve was in (an offset
                // surface keeps its parameters): next to a seam the face's loop needs it
                let per = eval::periods(&st.g, sn);
                if per != [0.0, 0.0] {
                    if let Some(old) = st.pcurve(es, so) {
                        let qo = eval::curve2_pt(&st.g, old[0], 0.5 * (ed.t[0] + ed.t[1]));
                        let qn = eval::curve2_pt(&st.g, c2, 0.5 * (t0 + t1));
                        let k = |i: usize| if per[i] > 0.0 { per[i] * round((qo[i] - qn[i]) / per[i]) } else { 0.0 };
                        c2 = pcurve::shifted(&mut st.g, c2, [k(0), k(1)])?;
                    }
                }
                [c2, NONE]
            };
            st.add_pcurve(ne, sn, pc)?;
        }
        emap.set(*e, ne.0);
        let (a, b) = (ed.tag, st.e[ne.i()].tag);
        st.op_rec(op, H::Modified, a, b)?;
    }
    for &(eb, ea, same) in &joined {
        let n = emap.get(ea).ok_or(Error::new(Code::Internal, eb, 0.0))?;
        emap.set(eb, if same { n } else { S(n).flip().0 });
    }
    // ---- faces
    let mut fmap = M::default();
    let mut out_faces: Vec<Option<S>> = Vec::new();
    for &f in &faces {
        if gone_f.contains(&f.idx()) {
            out_faces.push(None);
            continue;
        }
        if let Some(nf) = fmap.get(f.idx()) {
            out_faces.push(Some(S::new(Kind::Face, nf).xor(f.rev())));
            continue;
        }
        let nw = new_of(f.idx());
        let wires = st.kids(f.fwd()).to_vec();
        let touched = nw.is_some() || wires.iter().any(|w| st.kids(*w).iter().any(|e| emap.get(e.idx()).is_some() || gone_e.contains(&e.idx())));
        if !touched {
            out_faces.push(Some(f));
            continue;
        }
        let mut ws = Vec::new();
        for w in wires {
            let es: Vec<S> = st.kids(w).iter().filter(|e| !gone_e.contains(&e.idx())).map(|e| emap.get(e.idx()).map_or(*e, |n| S(n).xor(e.rev()))).collect();
            ws.push(st.wire(&es)?.xor(w.rev()));
        }
        let fd = st.f[f.i()];
        let nf = st.face(nw.map_or(fd.s, |x| x.s), &ws, fd.tol)?;
        fmap.set(f.idx(), nf.idx());
        let (a, b) = (fd.tag, st.f[nf.i()].tag);
        st.op_rec(op, H::Modified, a, b)?;
        out_faces.push(Some(nf.xor(f.rev())));
    }
    // ---- containers (same structure)
    let shape = rebuild(st, shape, &mut out_faces.into_iter())?;
    Ok(Rebuilt { shape, emap })
}

/// The containers again over the new faces (None: a face that vanished).
fn rebuild(st: &mut Store, s: S, faces: &mut dyn Iterator<Item = Option<S>>) -> R<S> {
    Ok(rebuild_o(st, s, faces)?.ok_or(Error::new(Code::Degenerate, s.0, 0.0))?)
}

fn rebuild_o(st: &mut Store, s: S, faces: &mut dyn Iterator<Item = Option<S>>) -> R<Option<S>> {
    match s.kind() {
        Kind::Face => faces.next().ok_or(Error::new(Code::Internal, s.0, 0.0)),
        Kind::Shell | Kind::Solid | Kind::Compound => {
            let kids = st.kids(s.fwd()).to_vec();
            let mut nk = Vec::new();
            for k in kids {
                if let Some(x) = rebuild_o(st, k.xor(s.rev()), faces)? {
                    nk.push(x.xor(s.rev()));
                }
            }
            if nk.is_empty() {
                return Ok(None);
            }
            let r = match s.kind() {
                Kind::Shell => st.shell(&nk)?,
                Kind::Solid => st.solid(&nk)?,
                _ => st.compound(&nk)?,
            };
            Ok(Some(r.xor(s.rev())))
        }
        _ => fail(Code::WrongKind, s.0, 0.0),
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
        { #[cfg(feature = "debug")] unsafe { crate::blend::WHY = 301; } return Ok(None); }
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
            { #[cfg(feature = "debug")] unsafe { crate::blend::WHY = 302; } return Ok(None); }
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
                { #[cfg(feature = "debug")] unsafe { crate::blend::WHY = 303; } return Ok(None); }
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
            { #[cfg(feature = "debug")] unsafe { crate::blend::WHY = 305; } return Ok(None); }
        }
    }
    if !st.check(out).ok() {
        { #[cfg(feature = "debug")] unsafe { crate::blend::WHY = 304; } return Ok(None); }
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
