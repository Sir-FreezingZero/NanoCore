//! Tools for corners where three blended edges meet.

use super::*;

/// Convex polyhedron {x : n_i . x <= h_i} as a solid (None if empty or unbounded).
pub fn polyhedron(st: &mut Store, planes: &[(V3, f64)]) -> R<S> {
    let n = planes.len();
    let scale_ = planes.iter().map(|p| abs(p.1)).fold(1.0, max);
    let eps = 1e-9 * scale_;
    let mut pts: Vec<V3> = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                let (a, b, c) = (planes[i].0, planes[j].0, planes[k].0);
                let det = dot(a, cross(b, c));
                if abs(det) < 1e-12 {
                    continue;
                }
                let p = scale(add(add(scale(cross(b, c), planes[i].1), scale(cross(c, a), planes[j].1)), scale(cross(a, b), planes[k].1)), 1.0 / det);
                if planes.iter().all(|q| dot(q.0, p) <= q.1 + eps) && !pts.iter().any(|x| dist(*x, p) <= eps) {
                    pts.push(p);
                }
            }
        }
    }
    if pts.len() < 4 {
        return fail(Code::Degenerate, NONE, pts.len() as f64);
    }
    let vs = st.vertices(&pts)?;
    let mut edges: Vec<((usize, usize), S)> = Vec::new();
    let mut faces = Vec::new();
    for (nrm, h) in planes {
        let on: Vec<usize> = (0..pts.len()).filter(|&k| abs(dot(*nrm, pts[k]) - h) <= eps).collect();
        if on.len() < 3 {
            continue;
        }
        let cen = scale(on.iter().fold([0.0; 3], |a, &k| add(a, pts[k])), 1.0 / on.len() as f64);
        let f = Frame::new(cen, *nrm, None).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
        let mut ord: Vec<(f64, usize)> = on.iter().map(|&k| {
            let l = f.to_local(pts[k]);
            (atan2(l[1], l[0]), k)
        }).collect();
        crate::math::sort_by(&mut ord, |a, b| a.0 < b.0);
        let mut es = Vec::new();
        for m in 0..ord.len() {
            let (a, b) = (ord[m].1, ord[(m + 1) % ord.len()].1);
            let key = (a.min(b), a.max(b));
            let e = match edges.iter().find(|x| x.0 == key) {
                Some(x) => x.1,
                None => {
                    let e = build::line_edge(st, vs[key.0], vs[key.1])?;
                    edges.push((key, e));
                    e
                }
            };
            es.push(if a == key.0 { e } else { e.flip() });
        }
        let w = st.wire(&es)?;
        let s = st.g.plane(f)?;
        faces.push(build::face_auto(st, s, &[w], 0.0)?);
    }
    let sh = st.shell(&faces)?;
    let sh = if mass::volume(st, sh)? < 0.0 {
        let fl: Vec<S> = faces.iter().map(|f| f.flip()).collect();
        st.shell(&fl)?
    } else {
        sh
    };
    st.solid(&[sh])
}

/// Planes of the three faces at a pocket corner (normals into the pocket) and the centre
/// of the ball touching all three.
pub(super) fn concave_planes(st: &Store, v: u32, at: &[&Treated], r: f64) -> R<(Vec<(V3, f64)>, V3)> {
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for Treated { edge: e, faces: uses, .. } in at {
        for u in uses.iter() {
            let Surf::Plane { f } = st.g.surfs[st.f[u.f.i()].s as usize] else { return fail(Code::Unsupported, e.0, 3.0) };
            let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
            if !planes.iter().any(|p| dot(p.0, n) > 1.0 - 1e-12 && abs(p.1 - dot(n, f.o)) < 1e-9 * (1.0 + abs(p.1))) {
                planes.push((n, dot(n, f.o)));
            }
        }
    }
    if planes.len() != 3 {
        return fail(Code::Unsupported, v, planes.len() as f64);
    }
    let (a, b_, c3) = (planes[0].0, planes[1].0, planes[2].0);
    let det = dot(a, cross(b_, c3));
    if det == 0.0 {
        return fail(Code::Degenerate, v, 0.0);
    }
    let dc: Vec<f64> = planes.iter().map(|p| p.1 + r).collect();
    let c = scale(add(add(scale(cross(b_, c3), dc[0]), scale(cross(c3, a), dc[1])), scale(cross(a, b_), dc[2])), 1.0 / det);
    Ok((planes, c))
}

/// Pocket corner of three concave fillets. Ball centres lie in C = {n_i.p >= d_i + r}
/// (apex c); a filled point's nearest centre is c, or on an edge ray of C (the edge
/// tools, which start on the plane through c normal to their edge), or on a face of C
/// (then the point is swept). Points whose nearest centre is c fill the cone through c
/// bounded by the three planes spanned by two face normals each: the corner piece is that
/// cone within the pocket, less the ball at c. Exact for any angles; with square faces it
/// is the cell [d, d + r]^3 less the ball.
pub(super) fn concave_corner(st: &mut Store, v: u32, at: &[&Treated], r: f64) -> R<S> {
    let (planes, c) = concave_planes(st, v, at, r)?;
    let mut hs: Vec<(V3, f64)> = planes.iter().map(|p| (scale(p.0, -1.0), -p.1)).collect();
    for i in 0..3 {
        let (p, q, k) = (planes[(i + 1) % 3].0, planes[(i + 2) % 3].0, planes[i].0);
        let mut m = unit(cross(p, q), 1e-300).ok_or(Error::new(Code::Degenerate, v, 0.0))?;
        if dot(m, k) < 0.0 {
            m = scale(m, -1.0);
        }
        hs.push((m, dot(m, c)));
    }
    let poly = polyhedron(st, &hs)?;
    let ball = build::sphere(st, Frame::new(c, [0.0, 0.0, 1.0], None).unwrap(), r)?;
    boolean(st, Op::Cut, &[poly, ball], 0.0)
}

/// Corner tool at vertex v where three treated convex edges between planar faces meet.
pub(super) fn corner(st: &mut Store, v: u32, at: &[&Treated], b: Blend) -> R<S> {
    let vp = st.v[v as usize].p;
    // the three faces (planes) around the corner, outward
    let mut planes: Vec<(V3, f64)> = Vec::new();
    for Treated { edge: e, faces: uses, .. } in at {
        for u in uses.iter() {
            let s = st.f[u.f.i()].s;
            let Surf::Plane { f } = st.g.surfs[s as usize] else { return fail(Code::Unsupported, e.0, 3.0) };
            let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
            if !planes.iter().any(|p| dot(p.0, n) > 1.0 - 1e-12 && abs(p.1 - dot(n, f.o)) < 1e-9 * (1.0 + abs(p.1))) {
                planes.push((n, dot(n, f.o)));
            }
        }
    }
    if planes.len() != 3 {
        return fail(Code::Unsupported, v, planes.len() as f64);
    }
    let solve3 = |p: &[(V3, f64)]| -> Option<V3> {
        let (a, b_, c) = (p[0].0, p[1].0, p[2].0);
        let det = dot(a, cross(b_, c));
        if abs(det) < 1e-12 {
            return None;
        }
        Some(scale(add(add(scale(cross(b_, c), p[0].1), scale(cross(c, a), p[1].1)), scale(cross(a, b_), p[2].1)), 1.0 / det))
    };
    let deg = Error::new(Code::Degenerate, v, 0.0);
    match b {
        Blend::Fillet(r) => {
            // ball centre: on all three planes offset inward by r
            let off: Vec<(V3, f64)> = planes.iter().map(|p| (p.0, p.1 - r)).collect();
            let c = solve3(&off).ok_or(deg)?;
            // corner region: inside the faces, beyond the end planes (normal to each edge
            // through the centre, toward the vertex)
            let mut hs = planes.clone();
            for Treated { edge: e, .. } in at {
                let ed = st.e[e.i()];
                let other = if ed.v[0] == v { ed.v[1] } else { ed.v[0] };
                let w = unit(sub(st.v[other as usize].p, vp), 1e-300).ok_or(deg)?;
                hs.push((w, dot(w, c)));
            }
            let poly = polyhedron(st, &hs)?;
            let ball = build::sphere(st, Frame::new(c, [0.0, 0.0, 1.0], None).unwrap(), r)?;
            boolean(st, Op::Cut, &[poly, ball], 0.0)
        }
        _ => {
            // the chamfer corners on each face: face plane and the two chamfer planes of
            // the face's edges at v
            let mut cham: Vec<(V3, f64)> = Vec::new();
            for Treated { edge: e, sec, .. } in at {
                let prof = profile(sec, b, *e)?;
                let map = |p: V2| add(add(sec.origin, scale(sec.a, p[0])), scale(sec.b, p[1]));
                let (p1, p2) = (map(prof[1].0), map(prof[2].0));
                let Curve::Line { d, .. } = st.g.curves[st.e[e.i()].c as usize] else { return fail(Code::Unsupported, e.0, 4.0) };
                let mut n = unit(cross(sub(p2, p1), d), 1e-300).ok_or(deg)?;
                // oriented away from the solid's material (toward the edge)
                if dot(n, sub(st.v[st.e[e.i()].v[0] as usize].p, p1)) < 0.0 {
                    n = scale(n, -1.0);
                }
                cham.push((n, dot(n, p1)));
            }
            let mut q: Vec<V3> = Vec::new();
            for pl in &planes {
                // the two chamfer planes whose edges lie on this face
                let mut sel = alloc::vec![*pl];
                for (j, Treated { faces: uses, .. }) in at.iter().enumerate() {
                    if uses.iter().any(|u| {
                        let Surf::Plane { f } = st.g.surfs[st.f[u.f.i()].s as usize] else { return false };
                        let n = if u.f.rev() { scale(f.z, -1.0) } else { f.z };
                        dot(n, pl.0) > 1.0 - 1e-12
                    }) {
                        sel.push(cham[j]);
                    }
                }
                if sel.len() != 3 {
                    return fail(Code::Unsupported, v, 5.0);
                }
                q.push(solve3(&sel).ok_or(deg)?);
            }
            let mut n = unit(cross(sub(q[1], q[0]), sub(q[2], q[0])), 1e-300).ok_or(deg)?;
            if dot(n, sub(vp, q[0])) < 0.0 {
                n = scale(n, -1.0);
            }
            // tetrahedron: inside the three faces, beyond the corner plane
            let mut hs = planes.clone();
            hs.push((scale(n, -1.0), -dot(n, q[0])));
            polyhedron(st, &hs)
        }
    }
}
