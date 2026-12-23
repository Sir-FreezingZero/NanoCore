//! Where an edge ends at a wall, or something stands in its blend's way: how far the tool
//! goes, and what of it counts.

use super::*;

/// The faces of `solid` standing at vertex v: not the edge's own (`faces`), nor any that
/// merely continue them (on the same surface, the edge going on past the vertex).
pub(super) fn walls_at(st: &Store, solid: S, faces: &[EUse; 2], v: u32) -> Vec<S> {
    let own: Vec<u32> = faces.iter().map(|u| u.f.idx()).collect();
    let stands = |f: &S| !own.contains(&f.idx()) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v) && !continues(st, *f, &own);
    mass::face_uses(st, solid).into_iter().filter(stands).collect()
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
    matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f } if len(cross(f.z, d)) <= 1e-9)
}

/// How squarely direction d runs into a wall at p: the cosine between d and its normal.
pub(super) fn slant(st: &Store, wall: S, p: V3, d: V3) -> Option<f64> {
    Some(abs(dot(normal_near(st, wall, p)?, d)))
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
        if walls.iter().any(|w| normal_near(st, *w, p).map_or(false, |n| abs(dot(no, n)) > 1.0 - 1e-9)) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the solid ends at vertex v in a plane face square to the edge, which leaves v
/// along d.
pub(super) fn square_end(st: &Store, solid: S, v: u32, d: V3) -> bool {
    mass::face_uses(st, solid).iter().any(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { f: pf } if dot(pf.z, d) * (if f.rev() { -1.0 } else { 1.0 }) <= 1e-12 - 1.0) && st.explore(*f, Kind::Vertex).iter().any(|x| x.idx() == v))
}

/// How far a tool has to go on past vertex v (along d) to be through the walls there, as far
/// as its section reaches across their slant.
pub(super) fn past_walls(st: &Store, walls: &[S], v: u32, d: V3, prof: &[ProfilePoint], sec: &Sec, radius: f64) -> Option<f64> {
    let reach = reach_all(prof, sec);
    let mut l = 2.0 * radius;
    for w in walls {
        // (no farther for one nearly along the edge: `reached` sees whether it was enough)
        l = l.max(through_slant(reach, slant(st, *w, st.v[v as usize].p, d)?.max(0.1), radius));
    }
    Some(l)
}

/// The part of an edge's tool that belongs to it, where the tool meets more than the faces
/// at the edge's ends. A hole or a pocket in the blend's way notches it, a face narrower
/// than the blend is used up. What the tool finds across a gap (another wall, past the one
/// the edge is on) is left alone: only the piece at the edge counts. Where something stands
/// on one of the two faces inside the blend (a boss over the contact line; for a concave
/// edge a hole in the floor), the blend ends at its walls, carried on down (up) into the
/// blend: that needs a plane with walls square to it, anything else is not supported.
pub(super) fn reached(st: &mut Store, solid: S, e: S, uses: &[EUse; 2], convex: bool, flush: bool, core: &[V3], tool: S) -> R<S> {
    let tol = st.tol.lin;
    let ed = st.e[e.i()];
    let mid = eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
    let no = || fail(Code::Unsupported, e.0, 7.0);
    let off = |st: &Store, u: &EUse, q: V3| eval::invert(&st.g, st.f[u.f.i()].s, q, None, [-1e9, 1e9, -1e9, 1e9]).2;
    // (`core`: middles of the blend along the edge) somewhere away from its ends the blend
    // itself must be there, not only its two borders on either side of a wall thinner than it
    if !core.is_empty() {
        let c = classify_all(st, solid, core, tol)?;
        if !c.contains(&(if convex { 1 } else { 0 })) {
            return no();
        }
    }
    // the planes the tool ends in past the edge's ends (`flush`: or in a face that ends the
    // solid there): each has a corner on both faces
    let ends = ed.t.map(|t| eval::curve_pt(&st.g, ed.c, t));
    let mut caps: Vec<Frame> = Vec::new();
    for f in mass::face_uses(st, tool) {
        let Surf::Plane { f: pf } = st.g.surfs[st.f[f.i()].s as usize] else { continue };
        let vs = st.explore(f, Kind::Vertex);
        let corner = |w: &S| { let p = st.v[w.i()].p; (0..2).all(|k| dist(ends[k], p) > 100.0 * tol || flush && square_end(st, solid, ed.v[k], leaving(st, e, ed.t[k]))) && uses.iter().all(|u| off(st, u, p) <= 10.0 * tol) };
        if vs.iter().any(corner) && !uses.iter().any(|u| vs.iter().all(|w| off(st, u, st.v[w.i()].p) <= 10.0 * tol)) {
            caps.push(pf);
        }
    }
    let mut tool = tool;
    for round in 0..2 {
        let what = if convex { boolean(st, Op::Common, &[solid, tool], 0.0)? } else { boolean(st, Op::Cut, &[tool, solid], 0.0)? };
        let all = st.explore(what, Kind::Solid);
        // the solid the middle of the edge is on
        let at_edge = |st: &Store, of: &[S]| of.iter().copied().find(|p| matches!(classify(st, *p, mid, 10.0 * tol), Ok(2)));
        let Some(own) = at_edge(st, &all) else { return no() };
        let bb = mass::bbox(st, own)?;
        let size = dist([bb[0], bb[1], bb[2]], [bb[3], bb[4], bb[5]]);
        let mut args = alloc::vec![tool];
        let (mut bare, mut blunt) = (false, false);
        for f in mass::face_uses(st, own) {
            let fi = finfo(st, f, 0, tol)?;
            let Some(&(_, uv)) = interior_uvs(&fi, false).first() else { continue };
            let q = eval::surf(&st.g, fi.s, uv[0], uv[1]).p;
            let Some(u) = uses.iter().find(|u| off(st, u, q) <= tol) else {
                // the tool's end inside the material (the air, for a fill): it stopped short
                blunt |= caps.iter().any(|c| abs(dot(sub(q, c.o), c.z)) <= tol) && classify(st, solid, q, tol)? != 2;
                continue;
            };
            if classify(st, solid, q, tol)? == 2 {
                continue;
            }
            // (what shows on a curved face may go with a plane's)
            let Surf::Plane { f: pf } = st.g.surfs[st.f[u.f.i()].s as usize] else { bare = true; continue };
            // from the face into the blend
            let into = if u.f.rev() == convex { pf.z } else { scale(pf.z, -1.0) };
            for x in st.explore(f, Kind::Edge) {
                let xd = st.e[x.i()];
                if xd.c != NONE {
                    let m = eval::curve_pt(&st.g, xd.c, 0.5 * (xd.t[0] + xd.t[1]));
                    if classify(st, solid, m, tol)? == 2 && classify(st, solid, madd(m, into, -1e-3 * size), tol)? != 2 {
                        return no();
                    }
                }
            }
            args.push(build::extrude(st, f, scale(into, size))?);
        }
        if args.len() == 1 {
            // all of the edge is to be blended
            for k in 0..9 {
                let p = eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * (0.02 + 0.12 * k as f64));
                if bare || blunt || classify(st, own, p, 10.0 * tol)? != 2 {
                    return no();
                }
            }
            return Ok(if all.len() == 1 { tool } else { own });
        }
        if round == 0 {
            // (carved, it can be in several pieces)
            let t = boolean(st, Op::Cut, &args, 0.0)?;
            let ts = st.explore(t, Kind::Solid);
            let Some(t) = at_edge(st, &ts) else { return no() };
            tool = t;
        }
    }
    no()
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
            build::cylinder(st, Frame { o: madd(f.o, f.z, h0), x: f.x, z: f.z }, r, 4.0 * size)?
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
            build::cone(st, Frame { o: madd(f.o, f.z, h0), x: f.x, z: f.z }, rad(h0), rad(h1), h1 - h0)?
        }
        _ => return Ok(None),
    };
    let inside = crate::boolean::classify(st, solid, keep, st.tol.lin)? == 1;
    Ok(Some((solid, inside)))
}
