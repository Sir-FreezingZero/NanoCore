//! Edges and their faces: directions, convexity, tangent chains, and finding edges again
//! in a result.

use super::*;

/// One use of an edge by a face of the solid.
#[derive(Clone, Copy)]
pub(crate) struct EUse {
    pub(crate) f: S,
    /// intrinsic traversal direction of the edge in the face's loop
    pub(crate) rev: bool,
}

/// The two faces of each edge in `solid` (oriented as in the solid).
pub(super) fn edge_faces(st: &Store, solid: S, e: S) -> R<[EUse; 2]> {
    let mut out: Vec<EUse> = Vec::new();
    for f in mass::face_uses(st, solid) {
        for w in st.kids(f.fwd()) {
            for x in st.kids(*w) {
                if x.idx() == e.idx() {
                    out.push(EUse { f, rev: x.rev() ^ w.rev() });
                }
            }
        }
    }
    if out.len() != 2 || out[0].f.idx() == out[1].f.idx() {
        return fail(Code::NotManifold, e.0, out.len() as f64);
    }
    Ok([out[0], out[1]])
}

/// Outward normal and unit direction into the face (perpendicular to the edge, in the
/// face's tangent plane) at parameter t of the edge.
pub(crate) fn frame_at(st: &Store, u: &EUse, e: S, t: f64) -> R<(V3, V3)> {
    let s = st.f[u.f.i()].s;
    let pc = st.pcurve(e, s).ok_or(Error::new(Code::Geometry, e.0, s as f64))?;
    let c2 = if u.rev && pc[1] != NONE { pc[1] } else { pc[0] };
    let q = eval::curve2(&st.g, c2, t);
    let se = eval::surf(&st.g, s, q[0][0], q[0][1]);
    let mut n = unit(eval::normal(&se), 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 0.0))?;
    if u.f.rev() {
        n = scale(n, -1.0);
    }
    let d = if u.rev { [-q[1][0], -q[1][1]] } else { q[1] };
    let left = [-d[1], d[0]];
    let w = add(scale(se.su, left[0]), scale(se.sv, left[1]));
    let tg = unit(eval::curve(&st.g, st.e[e.i()].c, t).d1, 1e-300).unwrap_or([0.0, 0.0, 1.0]);
    let into = unit(sub(w, scale(tg, dot(w, tg))), 1e-300).ok_or(Error::new(Code::Degenerate, e.0, 1.0))?;
    Ok((n, into))
}

/// Whether edge e of solid is convex (its faces' material angle under 180 degrees),
/// taken half way along it.
pub(super) fn convex_mid(st: &Store, solid: S, e: S) -> R<bool> {
    let u = edge_faces(st, solid, e)?;
    let ed = st.e[e.i()];
    let t = 0.5 * (ed.t[0] + ed.t[1]);
    let ((n1, _), (_, i2)) = (frame_at(st, &u[0], e, t)?, frame_at(st, &u[1], e, t)?);
    Ok(dot(n1, i2) < 0.0)
}

/// Unit direction in which edge e leaves its end at parameter t (one of its two).
pub(super) fn leaving(st: &Store, e: S, t: f64) -> V3 {
    let ed = st.e[e.i()];
    let d = unit(eval::curve(&st.g, ed.c, t).d1, 1e-300).unwrap_or([0.0; 3]);
    if t == ed.t[0] { d } else { scale(d, -1.0) }
}

/// Unit normal of a face's surface at the point nearest p.
pub(super) fn normal_near(st: &Store, f: S, p: V3) -> Option<V3> {
    let s = st.f[f.i()].s;
    let (u, w, _) = eval::invert(&st.g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
    unit(eval::normal(&eval::surf(&st.g, s, u, w)), 1e-300)
}

/// The outward normal of face use f at its point nearest p.
pub(super) fn face_normal(st: &Store, f: S, p: V3) -> Option<V3> {
    let s = st.f[f.i()].s;
    let (u, v, _) = eval::invert(&st.g, s, p, None, [-1e9, 1e9, -1e9, 1e9]);
    let n = unit(eval::normal(&eval::surf(&st.g, s, u, v)), 1e-300)?;
    Some(if f.rev() { scale(n, -1.0) } else { n })
}

/// Face f lies on the surface of one of the faces `own` (coplanar with the same sense, or
/// the same curved surface): it continues that face past a vertex.
pub(super) fn continues(st: &Store, f: S, own: &[u32]) -> bool {
    let tol = st.tol.lin.max(st.f[f.i()].tol);
    let sf = &st.g.surfs[st.f[f.i()].s as usize];
    own.iter().any(|&o| {
        let so = &st.g.surfs[st.f[o as usize].s as usize];
        match (sf, so) {
            (Surf::Plane { f: a }, Surf::Plane { f: b }) => len(cross(a.z, b.z)) <= 1e-9 && abs(dot(sub(b.o, a.o), a.z)) <= tol,
            _ => crate::heal::same_domain(sf, so, tol),
        }
    })
}

/// The faces one goes to from f without crossing an edge (`not_an_edge`), f first.
pub(super) fn one_surface(st: &Store, solid: S, f: S) -> Vec<S> {
    let mut out: Vec<S> = alloc::vec![f];
    let mut i = 0;
    while i < out.len() {
        for border in st.explore(out[i], Kind::Edge) {
            if not_an_edge(st, solid, border) {
                for g in mass::face_uses(st, solid) {
                    if !out.iter().any(|x| x.idx() == g.idx()) && st.explore(g, Kind::Edge).iter().any(|x| x.idx() == border.idx()) {
                        out.push(g);
                    }
                }
            }
        }
        i += 1;
    }
    out
}

/// Not an edge between two faces to round: a seam (between a face and itself), a
/// degenerate edge (a pole), or an edge between faces tangent along it (coplanar faces a
/// Boolean left apart, a fillet's own edges).
pub(super) fn not_an_edge(st: &Store, solid: S, e: S) -> bool {
    if st.e[e.i()].c == NONE {
        return true;
    }
    // the faces using it (one walk over the faces' wires, as edge_faces)
    let mut us: Vec<EUse> = Vec::new();
    for f in mass::face_uses(st, solid) {
        for w in st.kids(f.fwd()) {
            for x in st.kids(*w) {
                if x.idx() == e.idx() {
                    us.push(EUse { f, rev: x.rev() ^ w.rev() });
                }
            }
        }
    }
    if us.len() == 1 || (us.len() == 2 && us[0].f.idx() == us[1].f.idx()) {
        return true;
    }
    if us.len() != 2 {
        return false;
    }
    let u = [us[0], us[1]];
    let ed = st.e[e.i()];
    [0.25, 0.5, 0.75].iter().all(|k| {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k;
        match (frame_at(st, &u[0], e, t), frame_at(st, &u[1], e, t)) {
            (Ok(a), Ok(b)) => dot(a.0, b.0) > 1.0 - 1e-10,
            _ => false,
        }
    })
}

/// The selection grown along tangent chains (as OCCT does): an edge that continues a
/// selected edge with the same tangent at a shared vertex and borders one of its faces
/// (or a face on the same surface) is filleted too, so a blend never stops abruptly inside a smooth outline.
pub(super) fn tangent_chains(st: &Store, solid: S, edges: &[S]) -> R<Vec<S>> {
    tangent_chains_from(st, solid, edges, 0)
}

/// `tangent_chains` growing only into edges on curves made since index `from` (a second
/// stage's selection goes on along the first stage's new arcs, not into edges the input
/// solid had, which were not tangent to the selection there).
pub(super) fn tangent_chains_from(st: &Store, solid: S, edges: &[S], from: u32) -> R<Vec<S>> {
    let all: Vec<S> = st.explore(solid, Kind::Edge).into_iter().filter(|e| st.e[e.i()].c != NONE).collect();
    let mut sel: Vec<S> = edges.iter().map(|e| e.fwd()).collect();
    let mut k = 0;
    while k < sel.len() {
        let e = sel[k];
        k += 1;
        let ed = st.e[e.i()];
        let fe: Vec<u32> = edge_faces(st, solid, e)?.iter().map(|u| u.f.idx()).collect();
        for (end, t) in [(ed.v[0], ed.t[0]), (ed.v[1], ed.t[1])] {
            let d = leaving(st, e, t);
            for &o in &all {
                let od = st.e[o.i()];
                if sel.iter().any(|x| x.idx() == o.idx()) || !od.v.contains(&end) || od.c < from || not_an_edge(st, solid, o) {
                    continue;
                }
                // (going on, not back: at a cusp two edges leave the vertex the same way)
                if !(0..2).any(|k| od.v[k] == end && dot(d, leaving(st, o, od.t[k])) <= 1e-9 - 1.0) {
                    continue;
                }
                // (or a face continuing one of them: a fuse leaves coplanar faces apart),
                // and of the same kind: a concave edge running tangentially into a convex
                // one (a base fillet's outline reaching a face's front edge) is no smooth
                // continuation, the ball cannot roll on from one to the other
                let fo = edge_faces(st, solid, o)?;
                if fo.iter().any(|u| fe.contains(&u.f.idx()) || continues(st, u.f, &fe)) && convex_mid(st, solid, o)? == convex_mid(st, solid, e)? {
                    sel.push(o.fwd());
                }
            }
        }
    }
    Ok(sel)
}

/// The curves (with ranges) of edges, to find them again after another operation.
pub(super) fn curves_of(st: &Store, es: &[S]) -> Vec<(u32, [f64; 2])> {
    es.iter().map(|e| (st.e[e.i()].c, st.e[e.i()].t)).collect()
}

/// The edges of `solid` lying along one of the curves `geo` (within its range): what is
/// left of those edges after another blend trimmed or split them.
pub(super) fn refind(st: &Store, solid: S, geo: &[(u32, [f64; 2])], rad: f64) -> Vec<S> {
    let tol = 1e-7 * (1.0 + rad);
    let mut next: Vec<S> = Vec::new();
    for e in st.explore(solid, Kind::Edge) {
        let ed = st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        let ps = [0.2, 0.5, 0.8].map(|k| eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * k));
        let on = geo.iter().any(|(c, t)| ps.iter().all(|p| {
            let (u, d) = eval::project_curve(&st.g, *c, t[0], t[1], *p);
            d <= tol && u >= min(t[0], t[1]) - 1e-9 && u <= max(t[0], t[1]) + 1e-9
        }));
        if on {
            next.push(e);
        }
    }
    next
}

/// Faces of a solid that use edge e (for the API: pick the reference face).
pub fn faces_of_edge(st: &Store, solid: S, e: S) -> R<[S; 2]> {
    let u = edge_faces(st, solid, e)?;
    Ok([u[0].f, u[1].f])
}
