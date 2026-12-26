//! A trimmed face as the Boolean sees it (`FInfo`), points in faces and points in solids.

use super::*;
use crate::isect::patches::Patches;
use core::cell::OnceCell;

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
    /// the surface as a net for lines against it, made when first asked for
    patches: OnceCell<Patches>,
}

impl FInfo {
    /// Where the line o + t d (d of unit length), t in [t0, t1], meets the face's surface
    /// (within the face or not).
    pub fn line(&self, st: &Store, o: V3, d: V3, t0: f64, t1: f64, tol: f64) -> Vec<isect::Hit> {
        if isect::implicit(&st.g, self.s, o).is_some() {
            return isect::line_surf(&st.g, o, d, t0, t1, self.s, tol);
        }
        self.net(&st.g).line(&st.g, o, d, t0, t1, tol)
    }

    fn net(&self, g: &Geo) -> &Patches {
        self.patches.get_or_init(|| Patches::new(g, self.s, &self.uvb))
    }

    /// The parameter box the face's sections within a 3D box are looked for in: its own, a
    /// little larger, and of a surface that curves both ways only what can come into the 3D
    /// box. None if nothing of the face does.
    pub(super) fn search_box(&self, g: &Geo, bounds: &Box3) -> Option<[f64; 4]> {
        let mut r = self.uvb;
        for k in 0..2 {
            let (lo, hi) = (self.uvb[2 * k], self.uvb[2 * k + 1]);
            let m = 0.02 * (hi - lo) + 1e-9;
            (r[2 * k], r[2 * k + 1]) = (lo - m, hi + m);
            if self.per[k] > 0.0 && r[2 * k + 1] - r[2 * k] > self.per[k] {
                r[2 * k + 1] = r[2 * k] + self.per[k];
            }
            // a NURBS is not extrapolated past its domain (the extension is not the surface, and
            // its distance function clamps there)
            if let Surf::Nurbs(h) = &g.surfs[self.s as usize] {
                if h.closed & (1 << k) == 0 {
                    let d = g.domain(h, k);
                    (r[2 * k], r[2 * k + 1]) = (r[2 * k].max(d[0]), r[2 * k + 1].min(d[1]));
                }
            }
        }
        if matches!(g.surfs[self.s as usize], Surf::Nurbs(_) | Surf::Revolution { .. } | Surf::Offset { .. }) {
            let near = self.net(g).within(bounds)?;
            for k in 0..2 {
                (r[2 * k], r[2 * k + 1]) = (max(r[2 * k], near[2 * k]), min(r[2 * k + 1], near[2 * k + 1]));
            }
        }
        Some(r)
    }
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
    let edges = st.explore(f, Kind::Edge);
    // (the box is that of the edges, and the surface runs up to their tolerance beside them)
    let loose = edges.iter().fold(st.f[f.i()].tol, |t, e| max(t, st.e[e.i()].tol));
    let b3 = widened(&mass::bbox(st, f)?, tol + loose);
    let eb = edges.into_iter().map(|e| (e, widened(&edge_box(st, e), tol + st.e[e.i()].tol))).collect();
    Ok(FInfo { f, owner, s, loops, uvb, b3, per: eval::periods(&st.g, s), eb, patches: OnceCell::new() })
}

/// `finfo` of every face of a shape.
pub(crate) fn finfos(st: &Store, shape: S, owner: u32, tol: f64) -> R<Vec<FInfo>> {
    let mut out = Vec::new();
    for &f in &mass::face_uses(st, shape) {
        out.push(finfo(st, f, owner, tol)?);
    }
    Ok(out)
}

pub(super) fn edge_box(st: &Store, e: S) -> Box3 {
    let mut b = NO_BOX;
    mass::edge_box(st, e, &mut b);
    b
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
    let diag = diagonal(&fi.b3);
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
    // (and on a small face never so far that a step leaves it across the other side)
    let most = (0..2).map(|k| 0.25 * (fi.uvb[2 * k + 1] - fi.uvb[2 * k]) / abs(l[k]).max(1e-300)).fold(f64::INFINITY, f64::min);
    for r in [1.0, 0.3, 0.1] {
        let k = r * most.min(1e-2 * diag / l3);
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
    let diag = diagonal(&fi.b3);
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
        // (a, b: a segment's ends, unwrapped as the walk goes round from the first point)
        let mut a = l[0];
        for i in 0..l.len() {
            let mut b = l[(i + 1) % l.len()];
            let mut du = b[k] - l[i][k];
            du -= per * round(du / per);
            b[k] = a[k] + du;
            // (the last one ends exactly where the first began, whole turns away: rounding must
            // leave no gap for a point to fall through)
            if i + 1 == l.len() {
                b[k] = l[0][k] + per * round((b[k] - l[0][k]) / per);
            }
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

/// One of the 15 lines (k from 1) laid across the face in u to look for points inside it: its
/// v, and where the loops cross it, in order (u, 1 for a segment going up and -1 down).
fn scanline(fi: &FInfo, k: usize) -> (f64, Vec<(f64, i32)>) {
    // fractions spread over (0, 1) without hitting simple ratios
    let x = k as f64 * 0.618_033_988_749_894_8;
    let frac = x - floor(x);
    let v = fi.uvb[2] + (fi.uvb[3] - fi.uvb[2]) * frac;
    let mut xs: Vec<(f64, i32)> = Vec::new();
    for l in &fi.loops {
        for i in 0..l.len() {
            let (a, b) = (l[i], l[(i + 1) % l.len()]);
            if (a[1] <= v) != (b[1] <= v) {
                xs.push((a[0] + (v - a[1]) / (b[1] - a[1]) * (b[0] - a[0]), if a[1] <= v { 1 } else { -1 }));
            }
        }
    }
    crate::math::sort_by(&mut xs, |a, b| a.0 < b.0);
    (v, xs)
}

/// Distance in (u, v) from p to the face's sampled loops.
fn loop_dist(fi: &FInfo, p: V2) -> f64 {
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
}

/// A point well inside the face: of the middles of the inside intervals of several lines
/// through its loops the one farthest from the boundary, the first of `interior_uvs`.
/// A middle's winding number comes from its line's crossings to its right (+1 for a segment
/// going up, -1 down: `mass::winding_uv`'s rule), and an interval whose half width cannot beat
/// the deepest point so far is not measured (ties keep the earlier point, as the stable sort
/// would).
pub(crate) fn inner_point(fi: &FInfo) -> Option<V2> {
    let mut best: Option<(f64, V2)> = None;
    for k in 1..16 {
        let (v, xs) = scanline(fi, k);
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
            let dm = loop_dist(fi, m);
            if best.map_or(true, |b| dm > b.0) {
                best = Some((dm, m));
            }
        }
    }
    best.map(|b| b.1)
}

/// Interior points of a face: (distance to the boundary, uv), the middles of the inside
/// intervals deepest first, then points off the middle, deepest first, their distance negative
/// (alternatives when the first point lies on another boundary).
pub(super) fn interior_uvs(fi: &FInfo) -> Vec<(f64, V2)> {
    let mut all: Vec<(f64, V2)> = Vec::new();
    for k in 1..16 {
        let (v, xs) = scanline(fi, k);
        for w in xs.windows(2) {
            let (w0, w1) = (w[0].0, w[1].0);
            let m = [0.5 * (w0 + w1), v];
            if w1 - w0 <= 0.0 || !mass::inside_uv(&fi.loops, m) {
                continue;
            }
            all.push((loop_dist(fi, m), m));
            for f in [0.3, 0.7] {
                let q = [w0 + f * (w1 - w0), v];
                if mass::inside_uv(&fi.loops, q) {
                    all.push((-loop_dist(fi, q), q));
                }
            }
        }
    }
    let k = |x: f64| if x >= 0.0 { (0, -x) } else { (1, x) };
    crate::math::sort_by(&mut all, |a, b| k(a.0) < k(b.0));
    all
}

// ------------------------------------------------------------------ point in solid

/// Classify point p against a solid (or compound of solids, or closed shells):
/// 0 outside, 1 inside, 2 on the boundary. Ray parity over exact line/surface hits; a ray
/// that grazes a face or meets an edge is replaced by another direction.
pub fn classify(st: &Store, shape: S, p: V3, tol: f64) -> R<u8> {
    Ok(classify_in(st, &finfos(st, shape, 0, tol)?, p, tol).0)
}

/// As `classify`, for several points of one shape (its faces prepared once).
pub fn classify_all(st: &Store, shape: S, ps: &[V3], tol: f64) -> R<Vec<u8>> {
    let infos = finfos(st, shape, 0, tol)?;
    Ok(ps.iter().map(|p| classify_in(st, &infos, *p, tol).0).collect())
}

/// As `classify`, over prepared faces; also returns the face index for ON.
pub(super) fn classify_in(st: &Store, faces: &[FInfo], p: V3, tol: f64) -> (u8, usize) {
    let bb = faces.iter().fold(NO_BOX, |b, fi| with_box(&b, &fi.b3));
    // on the boundary
    for (i, fi) in faces.iter().enumerate() {
        if (0..3).any(|k| p[k] < fi.b3[k] - tol || p[k] > fi.b3[k + 3] + tol) {
            continue;
        }
        let mut h = None;
        if abs(isect::fval(&st.g, fi.s, p, &mut h).0) <= tol {
            let (uv, _) = st.g.nearest(fi.s, p, h);
            // lenient: coincident faces agree only to within their loops' sampling, so
            // the sampled loops count here too
            if in_face(st, fi, uv, p, tol) != 0 || in_poly(fi, uv) {
                return (2, i);
            }
        }
    }
    if (0..3).any(|k| p[k] < bb[k] || p[k] > bb[k + 3]) {
        return (0, 0);
    }
    let diag = diagonal(&bb);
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
            for h in fi.line(st, p, d, max(0.0, t0 - tol), t1 + tol, tol * 0.1) {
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
