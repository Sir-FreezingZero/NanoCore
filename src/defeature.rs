//! Removing faces from a solid (defeaturing), the gap healed by the faces around it: a
//! hole or pocket filled, a boss removed, a fillet or chamfer taken back to the sharp
//! edge. In the spirit of OCCT's BRepAlgoAPI_Defeaturing:
//!  1. the faces to remove fall into features (sets connected through their edges);
//!  2. each feature's neighbours (faces sharing an edge with it) are extended: planes to
//!     big rectangles, cylinders, cones, spheres and tori to whole primitives' faces on the
//!     same geometry (other surfaces as they are);
//!  3. a box around the feature is divided into cells by the feature's faces and the
//!     extended neighbours (Boolean `Cells`); the cells closed by those faces alone (none
//!     of the box) that a feature face bounds are the feature's volume;
//!  4. each such cell inside the solid (a boss, a concave fillet's material) is cut away,
//!     each outside it (a hole, a pocket, the corner a convex fillet rounded off) is added;
//!  5. faces left on one surface are merged (unify).
//! A feature whose neighbours do not close around it fails with `Unsupported`, one with so many
//! that dividing the box between them all would take minutes with `Limit`.

use crate::boolean::{self, Op};
use crate::build;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::Surf;
use crate::mass;
use crate::math::*;
use crate::topo::{holds, ids, Kind, Store, S};
use alloc::vec::Vec;

/// The most surfaces a feature and its neighbours may have: the faces of a hundred real parts that
/// could be removed had up to 130 round them (see `boolean::MOST_CELL_CURVES`).
const MOST_SURFACES: usize = 200;

/// The most free-form neighbours that are grown to heal a gap.
const MOST_GROWN: usize = 64;

/// Solid `s` without `faces`, healed by its remaining faces.
pub fn remove_faces(st: &mut Store, s: S, faces: &[S]) -> R<S> {
    st.chk(s, None)?;
    let tol = st.tol.lin.max(1e-7);
    let all = mass::face_uses(st, s);
    let id = |f: S| f.idx();
    let mut rm: Vec<S> = Vec::new();
    for &f in faces {
        st.chk(f, Some(Kind::Face))?;
        match all.iter().find(|x| id(**x) == id(f)) {
            Some(&u) => {
                if !holds(&rm, u) {
                    rm.push(u);
                }
            }
            None => return fail(Code::InvalidArg, f.0, 0.0),
        }
    }
    if rm.is_empty() {
        return Ok(s);
    }
    // edges of each face (as indices)
    let fe: Vec<Vec<u32>> = all.iter().map(|&f| ids(&st.explore(f, Kind::Edge))).collect();
    let at = |f: S| all.iter().position(|x| id(*x) == id(f)).unwrap();
    // features: removed faces connected through shared edges
    let mut group: Vec<usize> = (0..rm.len()).collect();
    for i in 0..rm.len() {
        for j in 0..i {
            if fe[at(rm[i])].iter().any(|e| fe[at(rm[j])].contains(e)) {
                let (a, b) = (group[i], group[j]);
                for g in group.iter_mut() {
                    if *g == a {
                        *g = b;
                    }
                }
            }
        }
    }
    let size = diagonal(&mass::bbox(st, s)?);
    let (mut adds, mut cuts): (Vec<S>, Vec<S>) = (Vec::new(), Vec::new());
    let mut r = s;
    let mut gs: Vec<usize> = Vec::new();
    for &g in &group {
        if !gs.contains(&g) {
            gs.push(g);
        }
    }
    for g in gs {
        let mut feat: Vec<S> = Vec::new();
        let mut fedges: Vec<u32> = Vec::new();
        for i in 0..rm.len() {
            if group[i] == g {
                feat.push(rm[i]);
                fedges.extend_from_slice(&fe[at(rm[i])]);
            }
        }
        let mut nbrs: Vec<S> = Vec::new();
        for (i, f) in all.iter().enumerate() {
            if !holds(&feat, *f) && fe[i].iter().any(|e| fedges.contains(e)) {
                nbrs.push(*f);
            }
        }
        if nbrs.is_empty() {
            return fail(Code::Unsupported, feat[0].0, 0.0);
        }
        // grown a little first (curved neighbours a quarter turn across the gap), then,
        // if that closes no cell, all the way round; free-form neighbours as they are, and
        // only if neither will do, grown as well
        // (a guess, that: for the few round a feature, not for the hundreds of a gear's teeth)
        let free_form = (1..=MOST_GROWN).contains(&nbrs.iter().filter(|f| !analytic(st, **f)).count());
        let mut partly_round = false;
        for &f in &nbrs {
            partly_round |= analytic(st, f) && !matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { .. }) && !all_round(st, f)?;
        }
        let mut found = fail(Code::Unsupported, feat[0].0, 0.0);
        for (limited, free) in [(true, false), (false, false), (true, true), (false, true)] {
            if (limited && !partly_round) || (free && !free_form) {
                continue; // nothing to limit, or to grow: the same as another try
            }
            let mark = st.mark();
            found = feature(st, s, &feat, &nbrs, &fedges, tol, size, limited, free);
            if found.is_err() {
                st.rollback(mark)?; // (nothing of it is needed, and it can be much)
            }
            if found.as_ref().map_or_else(|e| e.code() == Code::Limit, |_| true) {
                break; // (the tries after one that is too big are bigger)
            }
        }
        let (a, c) = found?;
        let mark = st.mark();
        match swap(st, r, &feat, &a, &c, &fedges, tol, size) {
            Ok(x) => {
                r = x;
                continue;
            }
            Err(_) => st.rollback(mark)?,
        }
        adds.extend(a);
        cuts.extend(c);
    }
    if !adds.is_empty() {
        r = boolean::boolean_on(st, Op::Fuse, r, &adds)?;
    }
    if !cuts.is_empty() {
        r = boolean::boolean_on(st, Op::Cut, r, &cuts)?;
    }
    let r = crate::heal::unify(st, r)?;
    // the removed faces are gone: no face of the result lies on a removed face's surface
    // (pieces keep their face's surface through the Booleans). A heal that left a face,
    // or a strip of it, in place and added cells beside it is no heal.
    // (a surface the kept faces also lie on is no sign: a bore split in two by a keyway,
    // one piece removed, is healed by the other piece's surface)
    let same = |st: &Store, a: u32, b: u32| a == b || st.g.surfs[a as usize] == st.g.surfs[b as usize];
    let mut gone: Vec<u32> = Vec::new();
    for f in &rm {
        let x = st.f[f.i()].s;
        if !all.iter().any(|g| !holds(&rm, *g) && same(st, st.f[g.i()].s, x)) {
            gone.push(x);
        }
    }
    for &g in &st.explore(r, Kind::Face) {
        if gone.iter().any(|x| same(st, *x, st.f[g.i()].s)) {
            return fail(Code::Unsupported, g.0, 2.0);
        }
    }
    Ok(r)
}

/// Solid r with the feature's faces exchanged for the other faces of its cells: what adding
/// and cutting them comes to where the cells border on the solid along the feature alone
/// (a fillet, a chamfer). No surfaces are intersected: the Boolean would lay each cell's
/// side on the feature's own face, tangent to all around it. Fails unless the volume comes
/// out as the cells say.
#[allow(clippy::too_many_arguments)]
fn swap(st: &mut Store, r: S, feat: &[S], adds: &[S], cuts: &[S], fedges: &[u32], tol: f64, size: f64) -> R<S> {
    let fsurf = st.surfaces(feat);
    let mut faces: Vec<S> = mass::face_uses(st, r);
    faces.retain(|f| !holds(feat, *f));
    let mut fedges = fedges.to_vec();
    // a whole face of the solid that is a cell's side too (the other half of a fillet
    // split in two) goes with the feature
    let mut gone: Vec<u32> = Vec::new();
    for c in adds.iter().chain(cuts) {
        for &f in &mass::face_uses(st, *c) {
            let same = |st: &Store, g: S| -> R<bool> {
                if st.f[g.i()].s != st.f[f.i()].s {
                    return Ok(false);
                }
                let (a, b) = (mass::props(st, f)?, mass::props(st, g)?);
                Ok(abs(a.area - b.area) <= 1e-6 * b.area && dist(a.area_center, b.area_center) <= 10.0 * tol)
            };
            for k in 0..faces.len() {
                if same(st, faces[k])? {
                    fedges.extend(ids(&st.explore(faces[k], Kind::Edge)));
                    faces.remove(k);
                    gone.push(f.idx());
                    break;
                }
            }
        }
    }
    let n = faces.len();
    let mut want = mass::volume(st, r)?;
    for (k, c) in adds.iter().chain(cuts).enumerate() {
        // nothing else of the solid in the cell or on its sides: no face's inside, no edge
        // but the feature's (a bore through a boss, a step's rim: those take the Boolean)
        let cb = mass::bbox(st, *c)?;
        let mut ps: Vec<V3> = Vec::new();
        for f in &faces[..n] {
            let b = mass::bbox(st, *f)?;
            if (0..3).any(|j| b[j] > cb[j + 3] + 10.0 * tol || cb[j] > b[j + 3] + 10.0 * tol) {
                continue;
            }
            let fi = boolean::finfo(st, *f, 0, tol)?;
            ps.extend(boolean::inner_point(&fi).map(|x| eval::point(&st.g, fi.s, x[0], x[1])));
            for &e in &st.explore(*f, Kind::Edge) {
                let ed = st.e[e.i()];
                if ed.c != NONE && !fedges.contains(&e.idx()) {
                    ps.extend(spread(ed.t[0], ed.t[1], 6)[1..6].iter().map(|t| eval::curve_pt(&st.g, ed.c, *t)));
                }
            }
        }
        ps.retain(|p| (0..3).all(|j| p[j] >= cb[j] - 10.0 * tol && p[j] <= cb[j + 3] + 10.0 * tol));
        if boolean::classify_all(st, *c, &ps, tol)?.iter().any(|x| *x != 0) {
            return fail(Code::Unsupported, c.0, 3.0);
        }
        want += mass::volume(st, *c)? * if k < adds.len() { 1.0 } else { -1.0 };
        for &f in &mass::face_uses(st, *c) {
            if fsurf.contains(&st.f[f.i()].s) || gone.contains(&f.idx()) {
                continue;
            }
            // (a side two of the cells share is inside what they make)
            if let Some(j) = (n..faces.len()).find(|&j| faces[j].idx() == f.idx()) {
                faces.remove(j);
                continue;
            }
            faces.push(f);
        }
    }
    let x = crate::heal::sew(st, &faces, min(1e-4, 1e-5 * size))?;
    let v = mass::volume(st, x)?;
    if !crate::heal::sound(st, x) || abs(v - want) > 1e-6 * abs(want) {
        return fail(Code::NotClosed, x.0, v - want);
    }
    Ok(x)
}

/// The cells of one feature to add and to cut (curved neighbours grown a little across
/// the gap when `limited`, else all the way round; free-form ones only if `free`); Unsupported when none closes.
#[allow(clippy::too_many_arguments)]
fn feature(st: &mut Store, s: S, feat: &[S], nbrs: &[S], fedges: &[u32], tol: f64, size: f64, limited: bool, free: bool) -> R<(Vec<S>, Vec<S>)> {
    let (mut adds, mut cuts): (Vec<S>, Vec<S>) = (Vec::new(), Vec::new());
    // the box around the feature: its own box widened by its size (the corner a
    // fillet rounded off, a hole's plug, lie within its box)
    let mut b = NO_BOX;
    for &f in feat {
        b = with_box(&b, &mass::bbox(st, f)?);
    }
    let w = diagonal(&b).max(1e-3 * size) + 100.0 * tol;
    let lo = [b[0] - w, b[1] - w, b[2] - w];
    let dx = [b[3] - b[0] + 2.0 * w, b[4] - b[1] + 2.0 * w, b[5] - b[2] + 2.0 * w];
    let bx = build::make_box(st, Frame { o: lo, ..Frame::WORLD }, dx[0], dx[1], dx[2])?;
    let center = [lo[0] + 0.5 * dx[0], lo[1] + 0.5 * dx[1], lo[2] + 0.5 * dx[2]];
    let reach = len(dx);
    let mut tools: Vec<S> = feat.to_vec();
    // neighbours on one surface (a rim a notch splits in two) are extended once: two
    // extensions would lie on each other across the gap
    let mut at_tool: Vec<usize> = Vec::new();
    for (k, &a) in nbrs.iter().enumerate() {
        if let Some(j) = (0..k).find(|&j| one_surface(st, nbrs[j], a, tol)) {
            at_tool.push(at_tool[j]);
            continue;
        }
        at_tool.push(1 + tools.len());
        tools.push(match (analytic(st, a), free) {
            (true, _) => extended(st, a, center, reach, fedges, limited)?,
            (_, true) => free_patch(st, a, reach).unwrap_or(a),
            _ => a,
        });
    }
    if tools.len() > MOST_SURFACES {
        return fail(Code::Limit, feat[0].0, tools.len() as f64);
    }
    let args = [&[bx], &tools[..]].concat();
    // a feature face tangent to a neighbour all along the edges they share (a fillet's
    // border) meets its extension there only: that pair is not traced surface with
    // surface (tangential contact is where tracing is slowest and least sure)
    let mut skip: Vec<(usize, usize)> = Vec::new();
    for (i, &f) in feat.iter().enumerate() {
        for (k, &a) in nbrs.iter().enumerate() {
            if tangent_along(st, f, a)? && !skip.contains(&(1 + i, at_tool[k])) {
                skip.push((1 + i, at_tool[k]));
            }
        }
    }
    // (nor two neighbours tangent to each other, unless their meeting has a formula)
    let nedges: Vec<Vec<u32>> = nbrs.iter().map(|&a| ids(&st.explore(a, Kind::Edge))).collect();
    for i in 0..nbrs.len() {
        for j in 0..i {
            let pair = (at_tool[j].min(at_tool[i]), at_tool[j].max(at_tool[i]));
            let traced = !analytic(st, nbrs[i]) || !analytic(st, nbrs[j]);
            if traced && pair.0 != pair.1 && nedges[i].iter().any(|e| nedges[j].contains(e)) && !skip.contains(&pair) && tangent_along(st, nbrs[i], nbrs[j])? {
                skip.push(pair);
            }
        }
    }
    let cells = boolean::boolean_skip(st, Op::Cells, &args, 0.0, &skip)?;
    // the box's and the feature's surfaces tell the cells apart
    let bsurf = st.surfaces(&st.explore(bx, Kind::Face));
    let fsurf = st.surfaces(feat);
    // the neighbours as they are, to tell their own pieces from their extensions
    let mut ninfo: Vec<boolean::FInfo> = Vec::new();
    for &a in nbrs {
        ninfo.push(boolean::finfo(st, a, 0, tol)?);
    }
    let mut found = false;
    // (cell, added, its pieces on neighbours' surfaces: (face, whether it continues the neighbour, whether it is an extension))
    let mut cand: Vec<(S, bool, Vec<(u32, bool, bool)>)> = Vec::new();
    for &c in &st.explore(cells, Kind::Solid) {
        let uses = mass::face_uses(st, c);
        if uses.iter().any(|f| bsurf.contains(&st.f[f.i()].s)) {
            continue;
        }
        let Some(&ff) = uses.iter().find(|f| fsurf.contains(&st.f[f.i()].s)) else { continue };
        // a point just inside the cell, off a feature face: in the solid or not
        let fi = boolean::finfo(st, ff, 0, tol)?;
        let uv = boolean::inner_point(&fi).ok_or(Error::new(Code::Topology, ff.0, 0.0))?;
        let e = eval::surf(&st.g, fi.s, uv[0], uv[1]);
        let n = scale(unit(eval::normal(&e), 1e-300).unwrap_or([0.0, 0.0, 1.0]), if ff.rev() { -1.0 } else { 1.0 });
        let mut side = 2;
        let mut eps = 1e-5 * w;
        for _ in 0..4 {
            side = boolean::classify(st, s, madd(e.p, n, -eps), tol)?;
            if side != 2 {
                break;
            }
            eps *= 10.0;
        }
        if side == 2 {
            return fail(Code::Unsupported, ff.0, 1.0);
        }
        let add = side == 0;
        // the healed boundary continues each neighbour outwards as it was. On each of
        // the cell's pieces on a neighbour's surface, the cell's outward normal agrees
        // with the neighbour's where the piece becomes boundary (an extension of a cell
        // added, a piece of the face itself of a cell cut away) and is opposite where
        // it is shared and vanishes. A cell that breaks this (a cylinder's extension
        // wrapping back through the solid) is not the feature's; the feature's volume
        // also reaches past the neighbours as they are (some piece is an extension),
        // where the inside of a part whose every edge is rounded does not.
        let mut ext_any = false;
        let mut pieces: Vec<(u32, bool, bool)> = Vec::new();
        for &f in &uses {
            if fsurf.contains(&st.f[f.i()].s) {
                continue;
            }
            let pi = boolean::finfo(st, f, 0, tol)?;
            let Some(uv) = boolean::inner_point(&pi) else { continue };
            let (p, np) = (eval::point(&st.g, pi.s, uv[0], uv[1]), boolean::outward(st, &pi, uv));
            let mut on: Option<(bool, f64)> = None;
            for ni in &ninfo {
                let (uv, off) = st.g.nearest(ni.s, p, None);
                if off > 10.0 * tol {
                    continue;
                }
                let own = boolean::in_face(st, ni, uv, p, tol) == 1;
                if on.is_none() || own {
                    on = Some((!own, dot(np, boolean::outward(st, ni, uv))));
                }
            }
            let Some((ext, c)) = on else { continue };
            ext_any |= ext;
            pieces.push((f.idx(), (c > 0.0) == (add == ext), ext));
        }
        if ext_any {
            cand.push((c, add, pieces));
        }
    }
    // The cells are judged together: a piece two kept cells share, both added or both
    // cut, lies inside what they make and need not continue its neighbour (an extension
    // wrapping past a neighbour's axis splits the feature's volume in three, and only
    // the three together are the feature's). Cells that still break the rule go, until
    // the rest agree.
    let mut keep = alloc::vec![true; cand.len()];
    loop {
        let mut changed = false;
        for i in 0..cand.len() {
            if keep[i] && !cand[i].2.iter().all(|&(fx, ok, _)| ok || (0..cand.len()).any(|j| j != i && keep[j] && cand[j].1 == cand[i].1 && cand[j].2.iter().any(|q| q.0 == fx))) {
                keep[i] = false;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    // The only cell the gap closes is the feature's whatever way its sides face (a
    // counterbore's plug closes the hole under it by the step's plane, seen from below),
    // if some neighbour does go on across the gap. None does round a flange's rim: that
    // cell is the flange, and taking the rim away has no healing.
    if !limited && cand.len() == 1 && cand[0].2.iter().any(|q| q.1 && q.2) {
        keep[0] = true;
    }
    for (i, (c, add, _)) in cand.into_iter().enumerate() {
        if keep[i] {
            found = true;
            if add {
                adds.push(c);
            } else {
                cuts.push(c);
            }
        }
    }
    if !found {
        return fail(Code::Unsupported, feat[0].0, 0.0);
    }
    Ok((adds, cuts))
}

/// Whether a face lies on a plane, cylinder, cone, sphere or torus.
fn analytic(st: &Store, f: S) -> bool {
    matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. })
}

/// Whether faces a and b lie on one surface: the same surface, planes through each other facing
/// the same way, or one cylinder, cone, sphere or torus in two frames.
fn one_surface(st: &Store, a: S, b: S, tol: f64) -> bool {
    let (sa, sb) = (st.f[a.i()].s, st.f[b.i()].s);
    match (&st.g.surfs[sa as usize], &st.g.surfs[sb as usize]) {
        (Surf::Plane { f: p }, Surf::Plane { f: q }) => dot(p.z, q.z) > 1.0 - 1e-12 && abs(dot(sub(q.o, p.o), p.z)) <= tol,
        (p, q) => sa == sb || st.g.same_surf(sa, sb) || crate::heal::same_domain(p, q, tol),
    }
}

/// Face a's surface over enough of it to reach `reach` around `c`: a square on a plane,
/// the side of a cylinder or cone, a whole sphere or torus; any other surface as the face.
fn extended(st: &mut Store, a: S, c: V3, reach: f64, fedges: &[u32], limited: bool) -> R<S> {
    let s = st.f[a.i()].s;
    let sv = st.g.surfs[s as usize].clone();
    let out = match sv {
        Surf::Plane { f } => {
            let o = madd(c, f.z, -dot(sub(c, f.o), f.z));
            let (x, y) = (f.x, f.y());
            let q = |i: f64, j: f64| add(o, add(scale(x, i * reach), scale(y, j * reach)));
            let w = build::polygon(st, &[q(-1.0, -1.0), q(1.0, -1.0), q(1.0, 1.0), q(-1.0, 1.0)], true)?;
            Some(build::face_auto(st, s, &[w], 0.0)?)
        }
        // a curved face not (nearly) all the way round grows a quarter turn each way and
        // along its length, not round the whole surface: a full turn would come back
        // through the solid, and meet equal round faces nearby in singular curves
        Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } if limited && !all_round(st, a)? => {
            let fi = boolean::finfo(st, a, 0, 0.0)?;
            let per = eval::periods(&st.g, s);
            let mut b = fi.uvb;
            // the sides of its (u, v) box the gap's edges run along: it grows across those
            // only (a corner patch tangent to the faces on its other sides would wrap over
            // them); a gap edge along no side lets it grow every way
            let mut grow = [false; 4];
            let ap = [0.1, 0.3, 0.5, 0.7, 0.9];
            for &e in &st.explore(a, Kind::Edge) {
                if !fedges.contains(&e.idx()) || st.e[e.i()].c == NONE {
                    continue;
                }
                let ed = st.e[e.i()];
                let mut on = [true; 4];
                for x in ap.iter() {
                    let p = st.point_along(&ed, *x);
                    let (u, v, _) = eval::invert(&st.g, s, p, Some([0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])]), b);
                    let q = [u, v];
                    for k in 0..4 {
                        let d = k / 2;
                        let mut w = q[d] - b[k];
                        if per[d] > 0.0 {
                            w -= per[d] * round(w / per[d]);
                        }
                        on[k] &= abs(w) <= 1e-6 * (1.0 + b[2 * d + 1] - b[2 * d]);
                    }
                }
                if on.iter().any(|&x| x) {
                    for k in 0..4 {
                        grow[k] |= on[k];
                    }
                } else {
                    grow = [true; 4];
                }
            }
            for k in 0..4 {
                if grow[k] {
                    let d = k / 2;
                    let g = if per[d] > 0.0 { 0.25 * TAU } else { reach };
                    b[k] += if k % 2 == 0 { -g } else { g };
                }
            }
            match sv {
                Surf::Sphere { .. } => {
                    b[2] = b[2].max(-0.5 * PI);
                    b[3] = b[3].min(0.5 * PI);
                }
                Surf::Cone { r, a: ang, .. } => up_to_apex(&mut b, r, ang, fi.uvb[2]),
                _ => {}
            }
            Some(patch_about(st, a, b, c, fedges)?)
        }
        // all the way round (u a whole period), along the length within reach of c (a
        // cone up to its apex); a whole sphere or torus
        // (a whole sphere as the primitive's one face: a patch from pole to pole would hang
        // two degenerate edges and a seam on it)
        Surf::Sphere { f, r } => {
            let b = build::sphere(st, f, r)?;
            st.explore(b, Kind::Face).first().copied()
        }
        Surf::Cyl { f, .. } | Surf::Cone { f, .. } | Surf::Torus { f, .. } => {
            let fi = boolean::finfo(st, a, 0, 0.0)?;
            let z = dot(sub(c, f.o), f.z);
            let mut b = [fi.uvb[0], fi.uvb[0] + TAU, z - reach, z + reach];
            match sv {
                Surf::Cone { r, a: ang, .. } => {
                    b[2] /= cos(ang);
                    b[3] /= cos(ang);
                    up_to_apex(&mut b, r, ang, fi.uvb[2]);
                }
                Surf::Torus { .. } => (b[2], b[3]) = (fi.uvb[2], fi.uvb[2] + TAU),
                _ => {}
            }
            Some(patch_about(st, a, b, c, fedges)?)
        }
        _ => None,
    };
    Ok(out.unwrap_or(a))
}

/// `patch` of the round face a's surface over b, about c. The edges of the gap know where they
/// are on that surface: one of them perhaps on the seam of b, or a turn on from it (the
/// surface's u = 0 runs through the gap). Then it is on the same surface turned, its seam on the
/// far side of c, where they have no place yet.
fn patch_about(st: &mut Store, a: S, b: [f64; 4], c: V3, fedges: &[u32]) -> R<S> {
    let s = st.f[a.i()].s;
    let within = |e: S| {
        let ed = st.e[e.i()];
        st.e[e.i()].c == NONE || st.pcurve(e, s).map_or(true, |pc| {
            pc.iter().filter(|c2| **c2 != NONE).any(|c2| {
                let u = eval::curve2_pt(&st.g, *c2, 0.5 * (ed.t[0] + ed.t[1]))[0];
                u > b[0] + 1e-9 && u < b[1] - 1e-9
            })
        })
    };
    if fedges.iter().map(|e| S::new(Kind::Edge, *e)).all(within) {
        return patch(st, s, b);
    }
    let mut sv = st.g.surfs[s as usize];
    let (Surf::Cyl { f, .. } | Surf::Cone { f, .. } | Surf::Sphere { f, .. } | Surf::Torus { f, .. }) = &mut sv else { return patch(st, s, b) };
    let (x, y) = (dot(sub(c, f.o), f.x), dot(sub(c, f.o), f.y()));
    if x * x + y * y < 1e-6 * dist(c, f.o) * dist(c, f.o) {
        return patch(st, s, b); // (c on the axis: no side is far)
    }
    let by = atan2(y, x) - PI;
    f.x = add(scale(f.x, cos(by)), scale(f.y(), sin(by)));
    let turned = st.g.surf(sv)?;
    // (a whole turn from the new seam, or as much as it was about c)
    let half = 0.5 * (b[1] - b[0]).min(TAU);
    patch(st, turned, [PI - half, PI + half, b[2], b[3]])
}

/// Face a's surface, a free-form one, up to `reach` on from the face on every side, as far as
/// the surface goes (a face cut from a larger surface: what a groove took out is still there).
fn free_patch(st: &mut Store, a: S, reach: f64) -> R<S> {
    let s = st.f[a.i()].s;
    let fi = boolean::finfo(st, a, 0, 0.0)?;
    let (mut whole, per) = (eval::surf_range(&st.g, s), eval::periods(&st.g, s));
    // (what its curve is limited to)
    match st.g.surfs[s as usize] {
        Surf::Extrusion { c, .. } => [whole[0], whole[1]] = eval::curve_domain(&st.g, c),
        Surf::Revolution { c, .. } => [whole[2], whole[3]] = eval::curve_domain(&st.g, c),
        _ => {}
    }
    let mut b = fi.uvb;
    let e = eval::surf(&st.g, s, 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3]));
    for (d, speed) in [len(e.su), len(e.sv)].into_iter().enumerate() {
        let (lo, hi) = (b[2 * d], b[2 * d + 1]);
        let mut by = reach / speed.max(1e-9);
        if per[d] > 0.0 {
            // (not all the way round: its two ends would lie on each other)
            by = by.min(0.5 * (0.95 * per[d] - (hi - lo))).max(0.0);
            (b[2 * d], b[2 * d + 1]) = (lo - by, hi + by);
        } else {
            (b[2 * d], b[2 * d + 1]) = ((lo - by).max(whole[2 * d]).min(lo), (hi + by).min(whole[2 * d + 1]).max(hi));
        }
    }
    let mut v = [S::NONE; 4];
    for (k, (x, y)) in [(b[0], b[2]), (b[1], b[2]), (b[1], b[3]), (b[0], b[3])].into_iter().enumerate() {
        let p = eval::point(&st.g, s, x, y);
        v[k] = st.vertex(p, 0.0)?;
    }
    // its sides, each on the surface's own curve there: (direction fixed, at, from, to, ends)
    let mut es = Vec::new();
    for (k, at, t, ends, back) in [(1, b[2], [b[0], b[1]], [v[0], v[1]], false), (0, b[1], [b[2], b[3]], [v[1], v[2]], false), (1, b[3], [b[0], b[1]], [v[3], v[2]], true), (0, b[0], [b[2], b[3]], [v[0], v[3]], true)] {
        let c = crate::xform::iso_curve(&mut st.g, s, k, at)?;
        let e = st.edge(c, t[0], t[1], ends[0], ends[1], 0.0)?;
        let c2 = if k == 1 { st.g.line2([0.0, at], [1.0, 0.0])? } else { st.g.line2([at, 0.0], [0.0, 1.0])? };
        st.add_pcurve(e, s, [c2, NONE])?;
        es.push(if back { e.flip() } else { e });
    }
    let w = st.wire(&es)?;
    st.face(s, &[w], 0.0)
}

/// The (u, v) box b on a cone (radius r at v = 0, half angle ang) ended at the apex, on the side
/// of it that the face starting at v0 is on.
fn up_to_apex(b: &mut [f64; 4], r: f64, ang: f64, v0: f64) {
    let apex = -r / sin(ang);
    if apex <= v0 {
        b[2] = b[2].max(apex);
    } else {
        b[3] = b[3].min(apex);
    }
}

/// Face a goes (nearly) all the way round its surface: its (u, v) box spans more than
/// three quarters of a period in a periodic direction.
fn all_round(st: &Store, a: S) -> R<bool> {
    let s = st.f[a.i()].s;
    let per = eval::periods(&st.g, s);
    let b = boolean::finfo(st, a, 0, 0.0)?.uvb;
    Ok((0..2).any(|k| per[k] > 0.0 && b[2 * k + 1] - b[2 * k] > 0.75 * per[k]))
}

/// A face on analytic surface s over the parameter rectangle b (u0, u1, v0, v1): its
/// sides exact iso-curves (circles and lines), a side that collapses (a pole, an apex)
/// left out.
fn patch(st: &mut Store, s: u32, b: [f64; 4]) -> R<S> {
    let sv = st.g.surfs[s as usize].clone();
    let tol = st.tol.lin;
    let pt = |st: &Store, u: f64, v: f64| eval::point(&st.g, s, u, v);
    // corners, one vertex where two coincide
    let mut vs: Vec<(V3, S)> = Vec::new();
    let mut corner = |st: &mut Store, u: f64, v: f64| -> R<S> {
        let p = pt(st, u, v);
        if let Some(x) = vs.iter().find(|x| dist(x.0, p) <= tol) {
            return Ok(x.1);
        }
        let x = st.vertex(p, 0.0)?;
        vs.push((p, x));
        Ok(x)
    };
    let mut c = [S::NONE; 4];
    for (k, (u, v)) in [(b[0], b[2]), (b[1], b[2]), (b[1], b[3]), (b[0], b[3])].into_iter().enumerate() {
        c[k] = corner(st, u, v)?;
    }
    // the circle of v = const (u from u0 to u1), at a pole or apex a degenerate edge, its pcurve
    // closing the loop in (u, v)
    let along_u = |st: &mut Store, v: f64, va: S, vb: S| -> R<S> {
        let (f, h, rad) = match sv {
            Surf::Cyl { f, r } => (f, v, r),
            Surf::Cone { f, r, a } => (f, v * cos(a), r + v * sin(a)),
            Surf::Sphere { f, r } => (f, r * sin(v), r * cos(v)),
            Surf::Torus { f, big, r } => (f, r * sin(v), big + r * cos(v)),
            _ => return fail(Code::Unsupported, s, 0.0),
        };
        if rad <= tol { st.edge(NONE, b[0], b[1], va, vb, 0.0) } else { build::arc_edge(st, f.raised(h), rad, b[0], b[1], va, vb) }
    };
    // the line or circle of u = const
    let along_v = |st: &mut Store, u: f64, va: S, vb: S| -> R<Option<S>> {
        // ends at one vertex: a side of no length, except a torus's meridian all the way
        // round (a closed circle, the seam of a patch that is whole in v)
        if va == vb && !(matches!(sv, Surf::Torus { .. }) && b[3] - b[2] >= TAU * (1.0 - 1e-12)) {
            return Ok(None);
        }
        let out = |f: &Frame| add(scale(f.x, cos(u)), scale(f.y(), sin(u)));
        let (f, o, rad) = match sv {
            Surf::Cyl { .. } | Surf::Cone { .. } => return build::line_edge(st, va, vb).map(Some),
            Surf::Sphere { f, r } => (f, f.o, r),
            Surf::Torus { f, big, r } => (f, madd(f.o, out(&f), big), r),
            _ => return fail(Code::Unsupported, s, 0.0),
        };
        // a circle in the plane of the way out and the axis, its angle v measured from the
        // former
        let x = out(&f);
        build::arc_edge(st, Frame { o, x, z: cross(x, f.z) }, rad, b[2], b[3], va, vb).map(Some)
    };
    // each side with its exact pcurve, on the rectangle's own branch: a side along u at
    // v runs over the arc's angle u; one along v at u over v (the arc's angle, or the
    // line's length from v0). A direction spanning a whole period closes on a seam: its two
    // sides are one edge, used both ways, with a pcurve for each side
    let straight = matches!(sv, Surf::Cyl { .. } | Surf::Cone { .. });
    let add_side = |st: &mut Store, e: S, along_u: bool, at: f64, other: Option<f64>| -> R<()> {
        let start = if straight { b[2] - st.e[e.i()].t[0] } else { 0.0 };
        let mut line = |at: f64| if along_u { st.g.line2([0.0, at], [1.0, 0.0]) } else { st.g.line2([at, start], [0.0, 1.0]) };
        let pair = [line(at)?, other.map_or(Ok(NONE), line)?];
        st.add_pcurve(e, s, pair)
    };
    let per = eval::periods(&st.g, s);
    let whole = |k: usize| per[k] > 0.0 && b[2 * k + 1] - b[2 * k] >= per[k] * (1.0 - 1e-12);
    let mut es: Vec<S> = Vec::new();
    let e0 = along_u(st, b[2], c[0], c[1])?;
    add_side(st, e0, true, b[2], whole(1).then_some(b[3]))?;
    es.push(e0);
    let e1 = along_v(st, b[1], c[1], c[2])?;
    if let Some(e) = e1 {
        add_side(st, e, false, b[1], whole(0).then_some(b[0]))?;
        es.push(e);
    }
    if whole(1) {
        es.push(e0.flip());
    } else {
        let e = along_u(st, b[3], c[3], c[2])?;
        add_side(st, e, true, b[3], None)?;
        es.push(e.flip());
    }
    if whole(0) {
        es.extend(e1.map(|e| e.flip()));
    } else if let Some(e) = along_v(st, b[0], c[0], c[3])? {
        add_side(st, e, false, b[0], None)?;
        es.push(e.flip());
    }
    let w = st.wire(&es)?;
    st.face(s, &[w], 0.0)
}

/// Faces f and a share at least one edge, and their surfaces are tangent all along the
/// edges they share (normals parallel at sample points).
fn tangent_along(st: &Store, f: S, a: S) -> R<bool> {
    let ea = st.explore(a, Kind::Edge);
    let (sf, sa) = (st.f[f.i()].s, st.f[a.i()].s);
    let mut any = false;
    for &e in &st.explore(f, Kind::Edge) {
        if !holds(&ea, e) || st.e[e.i()].c == NONE {
            continue;
        }
        any = true;
        let ed = st.e[e.i()];
        for x in [0.2, 0.5, 0.8] {
            let p = st.point_along(&ed, x);
            match (st.g.normal_near(sf, p), st.g.normal_near(sa, p)) {
                // (to 1e-4 rad: fillets read from files are B-spline approximations,
                // tangent only to about 1e-5)
                (Some(x), Some(y)) if cross_len(&x, &y) <= 1e-4 => {}
                _ => return Ok(false),
            }
        }
    }
    Ok(any)
}

