//! Where an edge ends at a wall, or something stands in its blend's way: how far the tool
//! goes, and what of it counts.

use super::*;

/// The faces of `solid` standing at vertex v: not the edge's own (`faces`), nor any that
/// merely continue them (on the same surface, the edge going on past the vertex).
pub(super) fn walls_at(st: &Store, solid: S, faces: &[EUse; 2], v: u32) -> Vec<S> {
    let own = faces.map(|u| u.f.idx());
    only(&mass::face_uses(st, solid), &|f| !own.contains(&f.idx()) && st.touches(f, S::new(Kind::Vertex, v)) && !continues(st, f, &own))
}

/// One face of each surface (a fuse leaves coplanar faces apart).
pub(super) fn one_per_surface(st: &Store, faces: &[S]) -> Vec<S> {
    let mut out: Vec<S> = Vec::new();
    for f in faces {
        if !out.iter().any(|w| continues(st, *f, &[w.idx()])) {
            out.push(*f);
        }
    }
    out
}

/// Whether a face is a plane normal to d.
pub(super) fn square_to(st: &Store, f: S, d: V3) -> bool {
    matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f } if cross_len(&f.z, &d) <= 1e-9)
}

/// How squarely direction d runs into a wall at p: the cosine between d and its normal.
pub(super) fn slant(st: &Store, wall: S, p: V3, d: V3) -> Option<f64> {
    Some(abs(dot(st.g.normal_near(st.f[wall.i()].s, p)?, d)))
}

/// Length that takes a section reaching `reach` from its edge through a wall of that slant,
/// and as much again.
pub(super) fn through_slant(reach: f64, slant: f64, radius: f64) -> f64 {
    2.0 * (reach * sqrt(max(0.0, 1.0 - slant * slant)) / slant + radius)
}

/// The half space from the plane through p on the side of n, as a box of side l (None for a
/// nil n).
pub(super) fn half_space(st: &mut Store, p: V3, n: V3, l: f64) -> R<Option<S>> {
    let Some(f) = Frame::new(p, n, None) else { return Ok(None) };
    let o = add(add(p, scale(f.x, -0.5 * l)), scale(f.y(), -0.5 * l));
    build::make_box(st, Frame { o, ..f }, l, l, l).map(Some)
}

/// A concave edge's end on a wall (normal n there) tangent to one of the edge's own faces
/// (a rounded corner's cylinder running into a flat face): the hollow the fill fills ends
/// there, nothing to fill past it; the wall trims the fill's section where it reaches
/// past.
pub(super) fn tangent_end(st: &Store, uses: &[EUse; 2], e: S, t: f64, walls: &[S]) -> R<bool> {
    let p = eval::curve_pt(&st.g, st.e[e.i()].c, t);
    for u in uses {
        let (no, _) = frame_at(st, u, e, t)?;
        if walls.iter().any(|w| st.g.normal_near(st.f[w.i()].s, p).map_or(false, |n| abs(dot(no, n)) > 1.0 - 1e-9)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the solid ends at vertex v in a plane face square to the edge, which leaves v
/// along d.
pub(super) fn square_end(st: &Store, solid: S, v: u32, d: V3) -> bool {
    mass::face_uses(st, solid).iter().any(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: pf } if dot(pf.z, d) * (if f.rev() { -1.0 } else { 1.0 }) <= 1e-12 - 1.0) && st.touches(*f, S::new(Kind::Vertex, v)))
}

/// How far a tool has to go on past vertex v (along d) to be through the walls there, as far
/// as its section reaches across their slant.
pub(super) fn past_walls(st: &Store, walls: &[S], v: u32, d: V3, prof: &[ProfilePoint], sec: &Sec, radius: f64) -> Option<f64> {
    let reach = reach_all(prof, sec);
    let mut l = 2.0 * radius;
    for w in walls {
        // (no farther for one nearly along the edge: `Reach` sees whether it was enough)
        l = l.max(through_slant(reach, slant(st, *w, st.v[v as usize].p, d)?.max(0.1), radius));
    }
    Some(l)
}

/// How far from p along d the middle of a round wall is (the plane through its axis square to
/// d's part across that), if it lies ahead.
pub(super) fn to_middle_of(st: &Store, wall: S, p: V3, d: V3) -> Option<f64> {
    let (f, across) = match st.g.surfs[st.f[wall.i()].s as usize] {
        Surf::Cyl { f, .. } | Surf::Cone { f, .. } => (f, sub(d, scale(f.z, dot(d, f.z)))),
        Surf::Sphere { f, .. } => (f, d),
        _ => return None,
    };
    let l = dot(sub(f.o, p), across) / dot(across, across);
    (l.is_finite() && l > 10.0 * st.tol.lin).then_some(l)
}

/// Whether two faces meeting in an edge at vertex v form a corner of material (None if they
/// do not meet there).
pub(super) fn stands_out(st: &Store, solid: S, v: u32, walls: [S; 2]) -> Option<bool> {
    let between = |e: S| edge_faces(st, solid, e).ok().filter(|u| u.iter().all(|x| holds(&walls, x.f)));
    let ends = st.edges_at(&st.explore(walls[0], Kind::Edge), v);
    let (e, u) = ends.iter().find_map(|e| Some((*e, between(*e)?)))?;
    let ed = st.e[e.i()];
    let t = ed.t[(ed.v[0] != v) as usize];
    let ((_, into), (normal, _)) = (frame_at(st, &u[0], e, t).ok()?, frame_at(st, &u[1], e, t).ok()?);
    Some(dot(into, normal) < 0.0)
}

/// A tool less what of its `end` piece lies past the wall there (the wall's surface goes on
/// and can meet the tool again elsewhere: only the end is trimmed).
pub(super) fn trim_end(st: &mut Store, t: S, end: S, wall: S, keep: V3, at: V3, size: f64) -> R<S> {
    let Some((sd, inside)) = side_of(st, wall, keep, at, size)? else { return fail(Code::Unsupported, wall.0, 4.0) };
    let far = boolean(st, if inside { Op::Cut } else { Op::Common }, &[end, sd], 0.0)?;
    if st.counts(far)[Kind::Solid as usize] == 0 { Ok(t) } else { boolean(st, Op::Cut, &[t, far], 0.0) }
}

/// The side of a face's surface that holds `keep`, as a solid around `at` (reaching
/// `size` from it): a half-space box for a plane, the primitive the surface bounds for a
/// cylinder, cone, sphere or torus, with whether `keep` is inside it (else the tool keeps
/// the outside). None for other surfaces.
pub(super) fn side_of(st: &mut Store, face: S, keep: V3, at: V3, size: f64) -> R<Option<(S, bool)>> {
    let srf = st.g.surfs[st.f[face.i()].s as usize];
    let along = |f: &Frame| dot(sub(at, f.o), f.z);
    let solid = match srf {
        Surf::Plane { f } => {
            let n = if dot(f.z, sub(keep, f.o)) >= 0.0 { f.z } else { scale(f.z, -1.0) };
            let pv = sub(at, scale(f.z, dot(sub(at, f.o), f.z)));
            return Ok(half_space(st, pv, n, 4.0 * size)?.map(|half| (half, true)));
        }
        Surf::Cyl { f, r } => {
            let h0 = along(&f) - 2.0 * size;
            build::cylinder(st, f.raised(h0), r, 4.0 * size)?
        }
        Surf::Sphere { f, r } => build::sphere(st, f, r)?,
        Surf::Torus { f, big, r } => build::torus(st, f, big, r)?,
        Surf::Cone { f, r, a } => {
            // axial height h has radius r + h tan(a); as far as the apex
            let (sa, ca) = sincos(a);
            let (mut h0, mut h1) = (along(&f) - 2.0 * size, along(&f) + 2.0 * size);
            let apex = -r * ca / sa;
            if sa > 0.0 { h0 = max(h0, apex) } else { h1 = min(h1, apex) }
            let rad = |h: f64| if h == apex { 0.0 } else { max(0.0, r + h * sa / ca) };
            if !(h1 > h0) {
                return Ok(None);
            }
            build::cone(st, f.raised(h0), rad(h0), rad(h1), h1 - h0)?
        }
        _ => return Ok(None),
    };
    let inside = crate::boolean::classify(st, solid, keep, st.tol.lin)? == 1;
    Ok(Some((solid, inside)))
}
