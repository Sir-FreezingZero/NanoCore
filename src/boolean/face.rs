//! A trimmed face as the Boolean sees it (`FInfo`), points in faces and points in solids.

use super::*;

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

pub(super) fn boxes_meet(a: &[f64; 6], b: &[f64; 6]) -> bool {
    (0..3).all(|k| a[k] <= b[k + 3] && b[k] <= a[k + 3])
}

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
pub(super) fn classify_in(st: &Store, faces: &[FInfo], p: V3, tol: f64) -> (u8, usize) {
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

/// Distance squared between two parameter points.
pub(super) fn d2(a: V2, b: V2) -> f64 {
    (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1])
}
