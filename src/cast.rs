//! Parallel rays against a shape: every place each ray o + t r meets a face of the
//! shape, exactly. Set up once per shape and direction (a coarse mesh of the faces,
//! seen along the rays, with each corner's surface parameters), each ray is solved by
//! damped Newton on (u, v, t) from the triangles near it; a ray that only passes a
//! surface ends at its closest approach, which shows that no crossing is near. Used by
//! many-ray queries: visibility, projection, picking in a parallel view.

use crate::boolean::{self, FInfo};
use crate::err::R;
use crate::eval;
use crate::isect;
use crate::math::*;
use crate::topo::{Store, S};
use alloc::vec::Vec;

const INF: f64 = f64::INFINITY;

/// A hit: parameter along the ray, face (as used by the shape, outward), its (u, v), and
/// whether the ray touches the surface there (square to its normal within 1e-6).
#[derive(Clone, Copy)]
pub struct Hit {
    pub t: f64,
    pub f: S,
    pub uv: V2,
    pub tangent: bool,
}

pub struct Caster {
    faces: Vec<S>,
    fis: Vec<FInfo>,
    /// view-plane box (x0, x1, y0, y1) and nearest depth of each face
    pb: Vec<[f64; 5]>,
    /// the view direction (against the rays) and the view plane's axes
    d: V3,
    x: V3,
    y: V3,
    tol: f64,
    eps: f64,
    /// how far either side of a near-tangent hit the sides are compared: a touching
    /// (double) root is placed only to about sqrt(2 R tol)
    touch: f64,
    /// the coarse mesh in view coordinates: triangles (x, y, depth at each corner), their
    /// face, their corners' surface parameters, a grid over the view (origin, cell, cells
    /// a side, triangles per cell), its margin, and the faces it lacks (searched instead)
    tris: Vec<[f64; 9]>,
    tface: Vec<usize>,
    tuv: Vec<[f64; 6]>,
    grid: (V2, f64, usize, Vec<Vec<u32>>),
    margin: f64,
    bare: Vec<usize>,
}

impl Caster {
    /// Set up for rays along `r` against shape `s`. Valid until the store changes.
    pub fn new(st: &Store, s: S, r: V3) -> R<Caster> {
        st.chk(s, None)?;
        let bad = || crate::err::Error::new(crate::err::Code::Degenerate, s.0, 0.0);
        let d = unit(scale(r, -1.0), 1e-300).ok_or_else(bad)?;
        let x = unit(cross(if abs(d[2]) < 0.9 { [0.0, 0.0, 1.0] } else { [1.0, 0.0, 0.0] }, d), 1e-300).ok_or_else(bad)?;
        let y = cross(d, x);
    let tol = st.tol.lin;
    // faces with their orientation in the shape (outward normals), each once
    let mut faces: Vec<S> = Vec::new();
    for f in crate::mass::face_uses(st, s) {
        if !faces.iter().any(|x| x.idx() == f.idx()) {
            faces.push(f);
        }
    }
    let mut fis = Vec::with_capacity(faces.len());
    let mut pb = Vec::with_capacity(faces.len());
    let mut size: f64 = 0.0;
    for &f in &faces {
        let fi = boolean::finfo(st, f, 0, tol)?;
        let mut b = [INF, -INF, INF, -INF, INF];
        for k in 0..8 {
            let c = [fi.b3[if k & 1 == 0 { 0 } else { 3 }], fi.b3[if k & 2 == 0 { 1 } else { 4 }], fi.b3[if k & 4 == 0 { 2 } else { 5 }]];
            let (u, v, z) = (dot(c, x), dot(c, y), dot(c, d));
            b = [b[0].min(u), b[1].max(u), b[2].min(v), b[3].max(v), b[4].min(z)];
        }
        size = size.max(dist([fi.b3[0], fi.b3[1], fi.b3[2]], [fi.b3[3], fi.b3[4], fi.b3[5]]));
        fis.push(fi);
        pb.push(b);
    }
    // the coarse mesh in view coordinates (x, y, depth), bucketed on a 64 x 64 grid
    let md = 1e-3 * size;
    let margin = 2.0 * md + 1e-6 * size;
    let (mut tris, mut tface, mut tuv): (Vec<[f64; 9]>, Vec<usize>, Vec<[f64; 6]>) = (Vec::new(), Vec::new(), Vec::new());
    let bare: Vec<usize>;
    match crate::mesh::tessellate(st, s, md, 0.5) {
        Ok(me) => {
            let mut has = alloc::vec![false; faces.len()];
            for fr in &me.faces {
                let Some(k) = faces.iter().position(|f| f.idx() == S(fr[0]).idx()) else { continue };
                has[k] = true;
                // corner parameters, each vertex inverted once
                let mut vuv: Vec<(u32, V2)> = Vec::new();
                let mut hint = None;
                for ti in fr[1]..fr[1] + fr[2] {
                    let (mut t, mut w) = ([0.0; 9], [0.0; 6]);
                    for c in 0..3 {
                        let vi = me.tri[3 * ti as usize + c] as usize;
                        let p = [me.pos[3 * vi] as f64, me.pos[3 * vi + 1] as f64, me.pos[3 * vi + 2] as f64];
                        t[3 * c] = dot(p, x);
                        t[3 * c + 1] = dot(p, y);
                        t[3 * c + 2] = dot(p, d);
                        {
                            let uv = match vuv.iter().find(|e| e.0 == vi as u32) {
                                Some(e) => e.1,
                                None => {
                                    let s = fis[k].s;
                                    // from the last vertex's parameters, or (when that
                                    // settles off the vertex) from none
                                    let at = |h| {
                                        let (u, v, _) = eval::invert(&st.g, s, p, h, fis[k].uvb);
                                        let (u, v) = eval::newton_uv(&st.g, s, [u, v], p);
                                        (u, v, dist(eval::point(&st.g, s, u, v), p))
                                    };
                                    let (mut u, mut v, dd) = at(hint);
                                    if dd > md && hint.is_some() {
                                        (u, v, _) = at(None);
                                    }
                                    hint = Some([u, v]);
                                    vuv.push((vi as u32, [u, v]));
                                    [u, v]
                                }
                            };
                            w[2 * c] = uv[0];
                            w[2 * c + 1] = uv[1];
                        }
                    }
                    // corners across a periodic seam: onto the first corner's side
                    for j in 0..2 {
                        let pr = fis[k].per[j];
                        if pr > 0.0 {
                            for c in 1..3 {
                                w[2 * c + j] -= pr * round((w[2 * c + j] - w[j]) / pr);
                            }
                        }
                    }
                    tris.push(t);
                    tface.push(k);
                    tuv.push(w);
                }
            }
            bare = (0..faces.len()).filter(|&k| !has[k]).collect();
        }
        Err(_) => bare = (0..faces.len()).collect(),
    }
    let mut lo = [INF, INF];
    let mut hi = [-INF, -INF];
    for t in &tris {
        for c in 0..3 {
            lo = [lo[0].min(t[3 * c]), lo[1].min(t[3 * c + 1])];
            hi = [hi[0].max(t[3 * c]), hi[1].max(t[3 * c + 1])];
        }
    }
    const NG: usize = 64;
    let cell = ((hi[0] - lo[0]).max(hi[1] - lo[1]) + 2.0 * margin) / NG as f64 + 1e-300;
    let o = [lo[0] - margin, lo[1] - margin];
    // (triangles into every cell their box, widened by the margin, touches)
    let bucket = |pts: &[V2], i: usize, cs: &mut Vec<Vec<u32>>| {
        let (mut a, mut b) = ([INF, INF], [-INF, -INF]);
        for p in pts {
            a = [a[0].min(p[0]), a[1].min(p[1])];
            b = [b[0].max(p[0]), b[1].max(p[1])];
        }
        let r = |v: f64, o: f64| (((v - o) / cell) as isize).clamp(0, NG as isize - 1) as usize;
        for ci in r(a[0] - margin, o[0])..=r(b[0] + margin, o[0]) {
            for cj in r(a[1] - margin, o[1])..=r(b[1] + margin, o[1]) {
                cs[ci * NG + cj].push(i as u32);
            }
        }
    };
    let mut cells: Vec<Vec<u32>> = alloc::vec![Vec::new(); NG * NG];
    for (i, t) in tris.iter().enumerate() {
        bucket(&[[t[0], t[1]], [t[3], t[4]], [t[6], t[7]]], i, &mut cells);
    }
    Ok(Caster {
        faces,
        fis,
        pb,
        d,
        x,
        y,
        tol,
        eps: (100.0 * tol).max(1e-9 * size),
        touch: 2.0 * sqrt(size * tol).max(100.0 * tol),
        tris,
        tface,
        tuv,
        grid: (o, cell, NG, cells),
        margin,
        bare,
    })
    }

    /// Where (u, v) lies on face f of the shape (0 out, 1 in, 2 on its boundary); None
    /// for a face not of the shape.
    pub fn in_face(&self, st: &Store, f: S, uv: V2) -> Option<u8> {
        let k = self.faces.iter().position(|x| x.idx() == f.idx())?;
        let fi = &self.fis[k];
        Some(boolean::in_face(st, fi, uv, eval::point(&st.g, fi.s, uv[0], uv[1]), self.tol))
    }

    fn proj(&self, p: V3) -> V2 {
        [dot(p, self.x), dot(p, self.y)]
    }

    /// Every hit of the ray from p with tmin <= t <= tmax, in order of t.
    pub fn cast(&self, st: &Store, p: V3, tmin: f64, tmax: f64) -> Vec<Hit> {
        let (q, z) = (self.proj(p), dot(p, self.d));
        let back = scale(self.d, -1.0);
        let m = self.margin;
        let g = &st.g;
        // the mesh's triangles within the margin of q and not behind p, each a seed for
        // where its face crosses the ray: (face, u, v, t at q, and the depths its corners
        // leave the surface, and which way the triangle faces in the view)
        let mut seeds: Vec<(usize, [f64; 6])> = Vec::new();
        let (o, cell, n, cells) = &self.grid;
        let (ci, cj) = (((q[0] - o[0]) / cell) as isize, ((q[1] - o[1]) / cell) as isize);
        if ci >= 0 && cj >= 0 && (ci as usize) < *n && (cj as usize) < *n {
            for &ti in &cells[ci as usize * n + cj as usize] {
                let t = &self.tris[ti as usize];
                let c = [[t[0], t[1]], [t[3], t[4]], [t[6], t[7]]];
                let area = (c[1][0] - c[0][0]) * (c[2][1] - c[0][1]) - (c[2][0] - c[0][0]) * (c[1][1] - c[0][1]);
                // q's distance into the triangle (negative outside), and its barycentric
                // coordinates clamped into it
                let (mut dmin, mut w) = (INF, [0.0; 3]);
                for i in 0..3 {
                    let (a, b) = (c[(i + 1) % 3], c[(i + 2) % 3]);
                    let cr = (b[0] - a[0]) * (q[1] - a[1]) - (b[1] - a[1]) * (q[0] - a[0]);
                    let l = dist2(a, b);
                    dmin = dmin.min(if l > 0.0 { cr * area.signum() / l } else { -dist2(q, a) });
                    w[i] = if area != 0.0 { (cr / area).max(0.0) } else { 1.0 };
                }
                let (lo, hi) = (t[2].min(t[5]).min(t[8]) - m, t[2].max(t[5]).max(t[8]) + m);
                if dmin < -m || lo > z - tmin || z - hi > tmax {
                    continue;
                }
                let sw = w[0] + w[1] + w[2];
                let uv = &self.tuv[ti as usize];
                let at = |o: usize| (w[0] * uv[o] + w[1] * uv[o + 2] + w[2] * uv[o + 4]) / sw;
                let dep = (w[0] * t[2] + w[1] * t[5] + w[2] * t[8]) / sw;
                seeds.push((self.tface[ti as usize], [at(0), at(1), z - dep, z - hi, z - lo, area.signum()]));
            }
        }
        let mut out: Vec<Hit> = Vec::new();
        let mut faces: Vec<usize> = self.bare.clone();
        for &(k, _) in &seeds {
            if !faces.contains(&k) {
                faces.push(k);
            }
        }
        for k in faces {
            let (fi, b) = (&self.fis[k], &self.pb[k]);
            if q[0] < b[0] || q[0] > b[1] || q[1] < b[2] || q[1] > b[3] || b[4] > z - tmin {
                continue;
            }
            // the ray over the face's box (from tmin), searched where no seed settles
            let search = |w0: f64, w1: f64, ns: usize| {
                let (mut t0, mut t1) = (tmin.max(w0), (z - b[4] + self.eps).min(w1).min(tmax));
                for k in 0..3 {
                    if abs(back[k]) > 1e-300 {
                        let (a, c) = ((fi.b3[k] - p[k]) / back[k], (fi.b3[k + 3] - p[k]) / back[k]);
                        t0 = t0.max(a.min(c));
                        t1 = t1.min(a.max(c));
                    }
                }
                if t1 < t0 { Vec::new() } else { isect::line_surf_n(g, p, back, t0, t1, fi.s, self.tol, ns) }
            };
            let mut hits: Vec<isect::Hit> = Vec::new();
            if self.bare.contains(&k) {
                hits = search(-INF, INF, 48);
            } else {
                // a seed facing the same way as one already settled, at a depth within the
                // margin of it, leads to the same crossing or closest approach (two
                // crossings that near each other, at a fold, face opposite ways)
                let (mut done, mut lost): (Vec<[f64; 2]>, [f64; 2]) = (Vec::new(), [INF, -INF]);
                for (_, sd) in seeds.iter().filter(|s| s.0 == k) {
                    if done.iter().any(|x| x[1] == sd[5] && abs(x[0] - sd[2]) < m) {
                        continue;
                    }
                    match ray_meet(g, fi.s, p, back, [sd[0], sd[1]], sd[2], self.tol) {
                        Ok(h) => {
                            done.push([sd[2], sd[5]]);
                            if let Some(h) = h {
                                hits.push(h);
                            }
                        }
                        Err(()) => lost = [lost[0].min(sd[3]), lost[1].max(sd[4])],
                    }
                }
                if hits.is_empty() && lost[0] <= lost[1] {
                    hits = search(lost[0], lost[1], 12);
                }
            }
            for h in hits {
                if h.t < tmin || h.t > tmax {
                    continue;
                }
                if boolean::in_face(st, fi, h.uv, h.p, self.tol) != 0 {
                    // near-tangent: a touch when the ray stays on one side of the surface
                    // either side of the hit (signed distances, from the hit's (u, v))
                    let e = eval::surf1(g, fi.s, h.uv[0], h.uv[1]);
                    let c = abs(dot(unit(eval::normal(&e), 1e-300).unwrap_or(self.d), self.d));
                    let side = |t: f64| {
                        let q = madd(p, back, t);
                        let (u, v) = eval::newton_uv(g, fi.s, h.uv, q);
                        let e = eval::surf1(g, fi.s, u, v);
                        dot(sub(q, e.p), eval::normal(&e))
                    };
                    let tangent = c < 1e-6 || (c < 1e-3 && side(h.t - self.touch) * side(h.t + self.touch) > 0.0);
                    // (seeds converging on one hit report it once)
                    let same = |x: &Hit| x.f == self.faces[k] && abs(x.t - h.t) <= if tangent || x.tangent { self.touch } else { 10.0 * self.tol };
                    if !out.iter().any(same) {
                        out.push(Hit { t: h.t, f: self.faces[k], uv: h.uv, tangent });
                    }
                }
            }
        }
        // in order of t (insertion: hits are few)
        for i in 1..out.len() {
            let mut j = i;
            while j > 0 && out[j - 1].t > out[j].t {
                out.swap(j - 1, j);
                j -= 1;
            }
        }
        out
    }

}

/// Where the ray o + t d meets surface s near a seed (u, v, t): Levenberg-Marquardt on
/// |S(u, v) - o - t d|^2, which converges to a crossing or to the ray's closest approach
/// to the surface there. Ok(Some) a crossing; Ok(None) the closest approach is farther
/// than tol (no crossing near the seed); Err no convergence.
fn ray_meet(g: &crate::geom::Geo, s: u32, o: V3, d: V3, mut uv: V2, mut t: f64, tol: f64) -> Result<Option<isect::Hit>, ()> {
    // a B-spline's parameters stay in its domain: wrapped where it is closed (periodic
    // only geometrically), held at its sides elsewhere (a closest approach there is
    // where no step descends)
    let per = eval::periods(g, s);
    let wrap = |mut uv: V2| {
        if let Some(h) = eval::param_nurbs(g, s) {
            for k in 0..2 {
                let [a, b] = g.domain(h, k);
                uv[k] = if per[k] > 0.0 { a + eval::rem(uv[k] - a, per[k]) } else { uv[k].clamp(a, b) };
            }
        }
        uv
    };
    uv = wrap(uv);
    let mut e = eval::surf1(g, s, uv[0], uv[1]);
    let mut f = sub(e.p, madd(o, d, t));
    let mut lam = 0.0;
    let mut prev = INF;
    for _ in 0..60 {
        let fl = len(f);
        if fl <= 1e-3 * tol {
            break;
        }
        let c = [e.su, e.sv, scale(d, -1.0)];
        // normal equations (J^T J + lam diag) x = -J^T f
        let mut a = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for i in 0..3 {
            for k in 0..3 {
                a[i][k] = dot(c[i], c[k]);
            }
            b[i] = -dot(c[i], f);
        }
        // a parameter at a side of the domain that descent would take past it is held
        if let Some(h) = eval::param_nurbs(g, s) {
            for k in 0..2 {
                let [lo, hi] = g.domain(h, k);
                if per[k] <= 0.0 && ((uv[k] <= lo && b[k] < 0.0) || (uv[k] >= hi && b[k] > 0.0)) {
                    for i in 0..3 {
                        a[k][i] = 0.0;
                        a[i][k] = 0.0;
                    }
                    a[k][k] = 1.0;
                    b[k] = 0.0;
                }
            }
        }
        // a closest approach: the residual square to the surface and the ray
        let gn = sqrt(b[0] * b[0] / a[0][0].max(1e-300) + b[1] * b[1] / a[1][1].max(1e-300) + b[2] * b[2] / a[2][2].max(1e-300));
        if gn <= 1e-4 * fl {
            return Ok((fl <= tol).then(|| isect::Hit { t, uv, p: madd(o, d, t), tangent: true }));
        }
        loop {
            // (damping floored by the trace: a surface collapsed to a point along a side
            // has a zero derivative there)
            let mut m = a;
            let tr = a[0][0] + a[1][1] + a[2][2];
            for i in 0..3 {
                m[i][i] += lam * a[i][i].max(1e-9 * tr);
            }
            let det = dot(cross(m[0], m[1]), m[2]);
            if !(abs(det) > 1e-30 * tr * tr * tr) {
                lam = (lam * 8.0).max(1e-4);
                if lam > 1e12 {
                    return Err(());
                }
                continue;
            }
            // Cramer on the symmetric system
            let x = [dot(cross(m[1], m[2]), b) / det, dot(cross(m[2], m[0]), b) / det, dot(cross(m[0], m[1]), b) / det];
            let at = |k: f64| {
                let (uv2, t2) = (wrap([uv[0] + k * x[0], uv[1] + k * x[1]]), t + k * x[2]);
                let e2 = eval::surf1(g, s, uv2[0], uv2[1]);
                let f2 = sub(e2.p, madd(o, d, t2));
                (uv2, t2, f2, e2)
            };
            // converging only linearly (the residual falling by less than 10 a step): a
            // double root, as where the ray touches the surface; the doubled step
            // (Schroeder's, for multiplicity 2) is quadratic again
            let mut r = at(1.0);
            if lam == 0.0 && fl > 0.1 * prev {
                let r2 = at(2.0);
                if len(r2.2) < len(r.2) {
                    r = r2;
                }
            }
            if len(r.2) < fl {
                prev = fl;
                (uv, t, f, e) = r;
                lam = if lam < 1e-6 { 0.0 } else { lam / 10.0 };
                break;
            }
            lam = (lam * 8.0).max(1e-4);
            if lam > 1e12 {
                // no descent left: a closest approach
                return Ok((fl <= tol).then(|| isect::Hit { t, uv, p: madd(o, d, t), tangent: true }));
            }
        }
    }
    if len(f) <= tol {
        Ok(Some(isect::Hit { t, uv, p: madd(o, d, t), tangent: false }))
    } else {
        Err(())
    }
}


fn dist2(a: V2, b: V2) -> f64 {
    sqrt((a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]))
}
