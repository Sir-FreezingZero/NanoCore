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
//! A feature whose neighbours do not close around it fails with `Unsupported`.

use crate::boolean::{self, Op};
use crate::build;
use crate::err::{fail, Code, R};
use crate::eval;
use crate::geom::Surf;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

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
                if !rm.iter().any(|x| id(*x) == id(u)) {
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
    let edges = |st: &Store, f: S| -> Vec<u32> { st.explore(f, Kind::Edge).iter().map(|e| e.idx()).collect() };
    let fe: Vec<Vec<u32>> = all.iter().map(|&f| edges(st, f)).collect();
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
    let size = {
        let b = mass::bbox(st, s)?;
        dist([b[0], b[1], b[2]], [b[3], b[4], b[5]])
    };
    let (mut adds, mut cuts): (Vec<S>, Vec<S>) = (Vec::new(), Vec::new());
    let mut gs: Vec<usize> = Vec::new();
    for &g in &group {
        if !gs.contains(&g) {
            gs.push(g);
        }
    }
    for g in gs {
        let feat: Vec<S> = (0..rm.len()).filter(|&i| group[i] == g).map(|i| rm[i]).collect();
        let fedges: Vec<u32> = feat.iter().flat_map(|&f| fe[at(f)].clone()).collect();
        let nbrs: Vec<S> = all.iter().enumerate().filter(|(i, f)| !feat.iter().any(|x| id(*x) == id(**f)) && fe[*i].iter().any(|e| fedges.contains(e))).map(|(_, f)| *f).collect();
        if nbrs.is_empty() {
            return fail(Code::Unsupported, feat[0].0, 0.0);
        }
        // the box around the feature: its own box widened by its size (the corner a
        // fillet rounded off, a hole's plug, lie within its box)
        let mut b = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
        for &f in &feat {
            let fb = mass::bbox(st, f)?;
            for k in 0..3 {
                b[k] = b[k].min(fb[k]);
                b[k + 3] = b[k + 3].max(fb[k + 3]);
            }
        }
        let w = dist([b[0], b[1], b[2]], [b[3], b[4], b[5]]).max(1e-3 * size) + 100.0 * tol;
        let lo = [b[0] - w, b[1] - w, b[2] - w];
        let dx = [b[3] - b[0] + 2.0 * w, b[4] - b[1] + 2.0 * w, b[5] - b[2] + 2.0 * w];
        let fr = Frame::new(lo, [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
        let bx = build::make_box(st, fr, dx[0], dx[1], dx[2])?;
        let center = [lo[0] + 0.5 * dx[0], lo[1] + 0.5 * dx[1], lo[2] + 0.5 * dx[2]];
        let reach = len(dx);
        let mut tools: Vec<S> = feat.clone();
        for &a in &nbrs {
            tools.push(extended(st, a, center, reach)?);
        }
        let mut args = alloc::vec![bx];
        args.extend_from_slice(&tools);
        let cells = boolean::boolean(st, Op::Cells, &args, 0.0)?;
        // the box's and the feature's surfaces tell the cells apart
        let bsurf: Vec<u32> = st.explore(bx, Kind::Face).iter().map(|f| st.f[f.i()].s).collect();
        let fsurf: Vec<u32> = feat.iter().map(|f| st.f[f.i()].s).collect();
        // the neighbours as they are, to tell their own pieces from their extensions
        let ninfo: Vec<boolean::FInfo> = nbrs.iter().map(|&a| boolean::finfo(st, a, 0, tol)).collect::<R<_>>()?;
        let mut found = false;
        for c in st.explore(cells, Kind::Solid) {
            let uses = mass::face_uses(st, c);
            if uses.iter().any(|f| bsurf.contains(&st.f[f.i()].s)) {
                continue;
            }
            let Some(&ff) = uses.iter().find(|f| fsurf.contains(&st.f[f.i()].s)) else { continue };
            // a point just inside the cell, off a feature face: in the solid or not
            let fi = boolean::finfo(st, ff, 0, tol)?;
            let uv = boolean::interior_uvs(&fi, false).first().map(|x| x.1).ok_or(crate::err::Error::new(Code::Topology, ff.0, 0.0))?;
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
            let mut fits = true;
            for &f in &uses {
                if fsurf.contains(&st.f[f.i()].s) {
                    continue;
                }
                let pi = boolean::finfo(st, f, 0, tol)?;
                let Some(&(_, uv)) = boolean::interior_uvs(&pi, false).first() else { continue };
                let pe = eval::surf(&st.g, pi.s, uv[0], uv[1]);
                let np = scale(unit(eval::normal(&pe), 1e-300).unwrap_or([0.0; 3]), if f.rev() { -1.0 } else { 1.0 });
                let mut on: Option<(bool, f64)> = None;
                for ni in &ninfo {
                    let (u, v, d) = eval::invert(&st.g, ni.s, pe.p, None, [-1e9, 1e9, -1e9, 1e9]);
                    if d > 10.0 * tol {
                        continue;
                    }
                    let ne = eval::surf(&st.g, ni.s, u, v);
                    let na = scale(unit(eval::normal(&ne), 1e-300).unwrap_or([0.0; 3]), if ni.f.rev() { -1.0 } else { 1.0 });
                    let own = boolean::in_face(st, ni, [u, v], pe.p, tol) == 1;
                    if on.is_none() || own {
                        on = Some((!own, dot(np, na)));
                    }
                }
                let Some((ext, c)) = on else { continue };
                ext_any |= ext;
                if (c > 0.0) != (add == ext) {
                    fits = false;
                }
            }
            if !ext_any || !fits {
                continue;
            }
            found = true;
            if add {
                adds.push(c);
            } else {
                cuts.push(c);
            }
        }
        if !found {
            return fail(Code::Unsupported, feat[0].0, 0.0);
        }
    }
    let mut r = s;
    if !adds.is_empty() {
        let mut a = alloc::vec![r];
        a.extend_from_slice(&adds);
        r = boolean::boolean(st, Op::Fuse, &a, 0.0)?;
    }
    if !cuts.is_empty() {
        let mut a = alloc::vec![r];
        a.extend_from_slice(&cuts);
        r = boolean::boolean(st, Op::Cut, &a, 0.0)?;
    }
    crate::heal::unify(st, r)
}

/// Face a's surface over enough of it to reach `reach` around `c`: a square on a plane,
/// the side of a cylinder or cone, a whole sphere or torus; any other surface as the face.
fn extended(st: &mut Store, a: S, c: V3, reach: f64) -> R<S> {
    let s = st.f[a.i()].s;
    let lateral = |st: &mut Store, solid: S, want: fn(&Surf) -> bool| -> Option<S> {
        st.explore(solid, Kind::Face).into_iter().find(|f| want(&st.g.surfs[st.f[f.i()].s as usize]))
    };
    // the axial range a frame's axis covers within reach of c
    let span = |f: &Frame| -> (f64, f64) {
        let z = dot(sub(c, f.o), f.z);
        (z - reach, z + reach)
    };
    let sv = st.g.surfs[s as usize].clone();
    let out = match sv {
        Surf::Plane { f } => {
            let o = madd(c, f.z, -dot(sub(c, f.o), f.z));
            let (x, y) = (f.x, f.y());
            let q = |i: f64, j: f64| add(o, add(scale(x, i * reach), scale(y, j * reach)));
            let w = build::polygon(st, &[q(-1.0, -1.0), q(1.0, -1.0), q(1.0, 1.0), q(-1.0, 1.0)], true)?;
            Some(build::face_auto(st, s, &[w], 0.0)?)
        }
        Surf::Cyl { f, r } => {
            let (z0, z1) = span(&f);
            let fr = Frame::new(madd(f.o, f.z, z0), f.z, Some(f.x)).unwrap();
            let b = build::cylinder(st, fr, r, z1 - z0)?;
            lateral(st, b, |x| matches!(x, Surf::Cyl { .. }))
        }
        Surf::Cone { f, r, a: ang } => {
            // radius r + z tan a at height z; up to (not past) the apex, on the face's side
            let (mut z0, mut z1) = span(&f);
            let t = tan(ang);
            if abs(t) > 1e-12 {
                let apex = -r / t;
                let gap = 1e-6 * reach;
                if t > 0.0 {
                    z0 = z0.max(apex + gap);
                } else {
                    z1 = z1.min(apex - gap);
                }
            }
            let fr = Frame::new(madd(f.o, f.z, z0), f.z, Some(f.x)).unwrap();
            let b = build::cone(st, fr, r + z0 * t, r + z1 * t, z1 - z0)?;
            lateral(st, b, |x| matches!(x, Surf::Cone { .. }))
        }
        Surf::Sphere { f, r } => {
            let b = build::sphere(st, f, r)?;
            lateral(st, b, |x| matches!(x, Surf::Sphere { .. }))
        }
        Surf::Torus { f, big, r } => {
            let b = build::torus(st, f, big, r)?;
            lateral(st, b, |x| matches!(x, Surf::Torus { .. }))
        }
        _ => None,
    };
    Ok(out.unwrap_or(a))
}
