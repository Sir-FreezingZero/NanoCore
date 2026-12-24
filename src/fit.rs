//! B-spline fitting and re-representation (any dimension), shared by pcurves, lofts,
//! sweeps, offsets and the public interpolation / approximation API.
//!
//! * `collocate`: the spline with given knots through points at given parameters. The
//!   collocation matrix is banded and totally positive, so elimination without pivoting
//!   in band storage is stable: O(n p^2).
//! * `interpolate`: knots by averaging, then `collocate` (GeomAPI_Interpolate).
//! * `lsq` / `approximate`: least squares with fixed end points and knots placed so that
//!   every span holds data, refined until within tolerance (GeomAPI_PointsToBSpline).
//! * `Hc`: a curve as a homogeneous (x w, y w, z w, w) polynomial B-spline on [0, 1].
//!   Lines and conics convert exactly (conics as rational quadratic arcs); `respace`
//!   re-represents a curve exactly in any richer spline space (degree elevation, knot
//!   insertion, trimming) by collocation at Greville points, so making curves
//!   compatible for lofting and sweeping needs no special-purpose algorithms.

use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::geom::{Curve, Geo};
use crate::math::*;
use alloc::vec::Vec;

/// Clamped knots by averaging (de Boor) for parameters `t`, degree p.
pub fn avg_knots(t: &[f64], p: usize) -> Vec<f64> {
    let n = t.len();
    let mut kn = Vec::with_capacity(n + p + 1);
    kn.resize(p + 1, t[0]);
    for j in 1..n - p {
        let s: f64 = t[j..j + p].iter().sum();
        kn.push(s / p as f64);
    }
    kn.resize(n + p + 1, t[n - 1]);
    kn
}

/// Interpolate `pts` (flat, `dim` numbers per point) at strictly increasing parameters
/// `t` with degree `p`. Returns (knots, control points flat).
pub fn interpolate(t: &[f64], pts: &[f64], dim: usize, p: usize) -> R<(Vec<f64>, Vec<f64>)> {
    let n = t.len();
    if n < 2 || pts.len() != n * dim || t.windows(2).any(|w| !(w[1] > w[0])) {
        return fail(Code::InvalidArg, NONE, n as f64);
    }
    let p = p.min(n - 1).max(1);
    let kn = avg_knots(t, p);
    let c = collocate(&kn, p, t, pts, dim)?;
    Ok((kn, c))
}

/// Control points of the spline with knots `kn` (degree p, n = t.len() functions) that
/// takes the values `pts` at the parameters `t` (Schoenberg-Whitney sites).
pub fn collocate(kn: &[f64], p: usize, t: &[f64], pts: &[f64], dim: usize) -> R<Vec<f64>> {
    let n = t.len();
    if kn.len() != n + p + 1 || pts.len() != n * dim {
        return fail(Code::InvalidArg, NONE, n as f64);
    }
    // band storage: row i holds columns i-p ..= i+p at offsets 0 ..= 2p
    let w = 2 * p + 1;
    let mut a = alloc::vec![0.0f64; n * w];
    let mut b: Vec<f64> = pts.to_vec();
    let mut bs = [[0.0; eval::MAXP]; 3];
    for i in 0..n {
        let s = eval::span(kn, n, p, t[i]);
        eval::basis(kn, s, p, t[i], 0, &mut bs);
        for r in 0..p + 1 {
            let off = (s - p + r) as isize - i as isize + p as isize;
            if off < 0 || off >= w as isize {
                if bs[0][r].abs() > 1e-14 {
                    return fail(Code::Internal, NONE, 31.0);
                }
                continue;
            }
            a[i * w + off as usize] = bs[0][r];
        }
    }
    for k in 0..n {
        let piv = a[k * w + p];
        if piv.abs() < 1e-300 {
            return fail(Code::Degenerate, NONE, k as f64);
        }
        for i in k + 1..(k + p + 1).min(n) {
            let f = a[i * w + (k + p - i)] / piv;
            if f == 0.0 {
                continue;
            }
            for j in k..(k + p + 1).min(n) {
                a[i * w + (j + p - i)] -= f * a[k * w + (j + p - k)];
            }
            for d in 0..dim {
                b[i * dim + d] -= f * b[k * dim + d];
            }
        }
    }
    for k in (0..n).rev() {
        for j in k + 1..(k + p + 1).min(n) {
            let c = a[k * w + (j + p - k)];
            for d in 0..dim {
                b[k * dim + d] -= c * b[j * dim + d];
            }
        }
        let piv = a[k * w + p];
        for d in 0..dim {
            b[k * dim + d] /= piv;
        }
    }
    Ok(b)
}

/// Value of the spline (kn, p, cps flat, dim) at t.
pub fn value(kn: &[f64], p: usize, c: &[f64], dim: usize, t: f64, out: &mut [f64]) {
    let n = c.len() / dim;
    let s = eval::span(kn, n, p, t);
    let mut bs = [[0.0; eval::MAXP]; 3];
    eval::basis(kn, s, p, t, 0, &mut bs);
    out[..dim].fill(0.0);
    for r in 0..p + 1 {
        for d in 0..dim {
            out[d] += bs[0][r] * c[(s - p + r) * dim + d];
        }
    }
}

/// Normalised chord-length parameters of points (dim each), strictly increasing.
pub fn chord_params(pts: &[f64], dim: usize) -> R<Vec<f64>> {
    let n = pts.len() / dim;
    if n < 2 {
        return fail(Code::InvalidArg, NONE, n as f64);
    }
    let mut t = alloc::vec![0.0; n];
    for i in 1..n {
        let d2: f64 = (0..dim).map(|d| pts[i * dim + d] - pts[(i - 1) * dim + d]).map(|x| x * x).sum();
        t[i] = t[i - 1] + sqrt(d2);
    }
    let l = t[n - 1];
    if !(l > 0.0) || t.windows(2).any(|w| !(w[1] > w[0])) {
        return fail(Code::Degenerate, NONE, l);
    }
    t.iter_mut().for_each(|x| *x /= l);
    Ok(t)
}

/// Least-squares spline with `n` control points and degree p through the end points,
/// knots placed so every span holds parameters (NURBS book 9.68).
pub fn lsq(t: &[f64], pts: &[f64], dim: usize, p: usize, n: usize) -> R<(Vec<f64>, Vec<f64>)> {
    let m = t.len();
    if n >= m {
        return interpolate(t, pts, dim, p);
    }
    let p = p.min(n - 1).max(1);
    let mut kn = alloc::vec![t[0]; p + 1];
    let dd = m as f64 / (n - p) as f64;
    for j in 1..n - p {
        let x = j as f64 * dd;
        let i = x as usize;
        let al = x - i as f64;
        kn.push((1.0 - al) * t[i - 1] + al * t[i.min(m - 1)]);
    }
    kn.resize(n + p + 1, t[m - 1]);
    // unknowns 1 .. n-2; normal equations in band storage (lower, width p+1)
    let nu = n - 2;
    let mut c = alloc::vec![0.0; n * dim];
    c[..dim].copy_from_slice(&pts[..dim]);
    c[(n - 1) * dim..].copy_from_slice(&pts[(m - 1) * dim..]);
    if nu > 0 {
        let w = p + 1;
        let mut a = alloc::vec![0.0f64; nu * w];
        let mut rhs = alloc::vec![0.0f64; nu * dim];
        let mut bs = [[0.0; eval::MAXP]; 3];
        for k in 1..m - 1 {
            let s = eval::span(&kn, n, p, t[k]);
            eval::basis(&kn, s, p, t[k], 0, &mut bs);
            let mut r = [0.0f64; 4];
            for d in 0..dim {
                r[d] = pts[k * dim + d];
            }
            for q in 0..p + 1 {
                let j = s - p + q;
                if j == 0 || j == n - 1 {
                    for d in 0..dim {
                        r[d] -= bs[0][q] * c[j * dim + d];
                    }
                }
            }
            for q in 0..p + 1 {
                let j = s - p + q;
                if j == 0 || j == n - 1 {
                    continue;
                }
                for d in 0..dim {
                    rhs[(j - 1) * dim + d] += bs[0][q] * r[d];
                }
                for q2 in 0..q + 1 {
                    let j2 = s - p + q2;
                    if j2 == 0 {
                        continue;
                    }
                    a[(j - 1) * w + (j - j2)] += bs[0][q] * bs[0][q2];
                }
            }
        }
        // banded Cholesky: a[i*w + k] = L(i, i-k)
        for i in 0..nu {
            for k in (0..w.min(i + 1)).rev() {
                let j = i - k;
                let mut s = a[i * w + k];
                for l in 1..w {
                    if k + l < w && l <= j {
                        s -= a[i * w + k + l] * a[j * w + l];
                    }
                }
                if k == 0 {
                    if !(s > 1e-300) {
                        return fail(Code::Degenerate, NONE, i as f64);
                    }
                    a[i * w] = sqrt(s);
                } else {
                    a[i * w + k] = s / a[j * w];
                }
            }
        }
        for d in 0..dim {
            for i in 0..nu {
                let mut s = rhs[i * dim + d];
                for k in 1..w.min(i + 1) {
                    s -= a[i * w + k] * rhs[(i - k) * dim + d];
                }
                rhs[i * dim + d] = s / a[i * w];
            }
            for i in (0..nu).rev() {
                let mut s = rhs[i * dim + d];
                for k in 1..w {
                    if i + k < nu {
                        s -= a[(i + k) * w + k] * rhs[(i + k) * dim + d];
                    }
                }
                rhs[i * dim + d] = s / a[i * w];
            }
        }
        c[dim..(n - 1) * dim].copy_from_slice(&rhs);
    }
    Ok((kn, c))
}

/// Largest distance between the spline and the points at their parameters.
pub fn max_err(kn: &[f64], p: usize, c: &[f64], dim: usize, t: &[f64], pts: &[f64]) -> f64 {
    let mut q = [0.0; 4];
    let mut e: f64 = 0.0;
    for (i, &s) in t.iter().enumerate() {
        value(kn, p, c, dim, s, &mut q);
        let d2: f64 = (0..dim).map(|d| q[d] - pts[i * dim + d]).map(|x| x * x).sum();
        e = e.max(sqrt(d2));
    }
    e
}

/// Smallest least-squares spline within `tol` of the points (control points grow by
/// half until the error is met; at worst the interpolant). Returns (knots, cps, error).
/// Between the points, where nothing holds it and it can swing out unseen, it must stay with
/// the interpolant.
pub fn approximate(t: &[f64], pts: &[f64], dim: usize, p: usize, tol: f64) -> R<(Vec<f64>, Vec<f64>, f64)> {
    let m = t.len();
    let mut n = (p + 1).min(m);
    let mut between: Option<(Vec<f64>, Vec<f64>)> = None;
    loop {
        let (kn, c) = lsq(t, pts, dim, p, n)?;
        let q = p.min(n - 1).max(1);
        let e = max_err(&kn, q, &c, dim, t, pts);
        if n >= m {
            return Ok((kn, c, e));
        }
        if e <= tol {
            if between.is_none() {
                let (ki, ci) = interpolate(t, pts, dim, p)?;
                let at: Vec<f64> = t.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
                let mut on = alloc::vec![0.0; at.len() * dim];
                for (x, o) in at.iter().zip(on.chunks_mut(dim)) {
                    value(&ki, p.min(m - 1).max(1), &ci, dim, *x, o);
                }
                between = Some((at, on));
            }
            if between.as_ref().is_some_and(|(at, on)| max_err(&kn, q, &c, dim, at, on) <= 4.0 * tol) {
                return Ok((kn, c, e));
            }
        }
        n = (n + (n / 2).max(1)).min(m);
    }
}

// ------------------------------------------------------------------ public curve/surface API

fn flat3(p: &[V3]) -> Vec<f64> {
    p.as_flattened().to_vec()
}

/// Interpolating B-spline curve through `pts` (chord-length parameters on [0, 1]).
pub fn interp_curve(g: &mut Geo, pts: &[V3], p: usize) -> R<u32> {
    let f = flat3(pts);
    let t = chord_params(&f, 3)?;
    let (kn, c) = interpolate(&t, &f, 3, p)?;
    g.nurbs(0, [(kn.len() - c.len() / 3 - 1) as u32, 0], [(c.len() / 3) as u32, 1], &c, None, &kn, &[])
}

/// Approximating B-spline curve within `tol` of `pts`. Returns (curve, max error).
pub fn approx_curve(g: &mut Geo, pts: &[V3], p: usize, tol: f64) -> R<(u32, f64)> {
    let f = flat3(pts);
    let t = chord_params(&f, 3)?;
    let (kn, c, e) = approximate(&t, &f, 3, p, tol)?;
    let id = g.nurbs(0, [(kn.len() - c.len() / 3 - 1) as u32, 0], [(c.len() / 3) as u32, 1], &c, None, &kn, &[])?;
    Ok((id, e))
}

/// Averaged chord-length parameters of a grid along its rows (dir 0: along i).
fn grid_params(pts: &[V3], nu: usize, nv: usize, dir: usize) -> R<Vec<f64>> {
    let (na, nb) = if dir == 0 { (nu, nv) } else { (nv, nu) };
    let mut t = alloc::vec![0.0; na];
    for b in 0..nb {
        let row: Vec<f64> = (0..na).flat_map(|a| { let (i, j) = if dir == 0 { (a, b) } else { (b, a) }; pts[i * nv + j] }).collect();
        let r = chord_params(&row, 3)?;
        t.iter_mut().zip(r).for_each(|(x, y)| *x += y / nb as f64);
    }
    Ok(t)
}

/// Grid fit, two passes (rows along v, then columns along u). `nfit` = control counts
/// (None: interpolation). Returns the surface and the largest error at the grid points.
pub fn fit_surf(g: &mut Geo, pts: &[V3], nu: usize, nv: usize, p: usize, nfit: Option<[usize; 2]>) -> R<(u32, f64)> {
    if nu < 2 || nv < 2 || pts.len() != nu * nv {
        return fail(Code::InvalidArg, NONE, pts.len() as f64);
    }
    let tu = grid_params(pts, nu, nv, 0)?;
    let tv = grid_params(pts, nu, nv, 1)?;
    let [cu, cv] = nfit.unwrap_or([nu, nv]);
    let pass = |t: &[f64], rows: &[Vec<f64>], n: usize| -> R<(Vec<f64>, Vec<Vec<f64>>)> {
        let mut kn = Vec::new();
        let mut out = Vec::new();
        for r in rows {
            let (k, c) = lsq(t, r, 3, p, n)?;
            kn = k;
            out.push(c);
        }
        Ok((kn, out))
    };
    let rows: Vec<Vec<f64>> = (0..nu).map(|i| flat3(&pts[i * nv..(i + 1) * nv])).collect();
    let (kv, r1) = pass(&tv, &rows, cv)?;
    let mv = r1[0].len() / 3;
    let cols: Vec<Vec<f64>> = (0..mv).map(|j| (0..nu).flat_map(|i| r1[i][3 * j..3 * j + 3].to_vec()).collect()).collect();
    let (ku, r2) = pass(&tu, &cols, cu)?;
    let mu = r2[0].len() / 3;
    let mut cps = alloc::vec![0.0; mu * mv * 3];
    for j in 0..mv {
        for i in 0..mu {
            cps[(i * mv + j) * 3..(i * mv + j) * 3 + 3].copy_from_slice(&r2[j][3 * i..3 * i + 3]);
        }
    }
    let du = ku.len() - mu - 1;
    let dv = kv.len() - mv - 1;
    let s = g.nurbs(2, [du as u32, dv as u32], [mu as u32, mv as u32], &cps, None, &ku, &kv)?;
    let mut e: f64 = 0.0;
    for i in 0..nu {
        for j in 0..nv {
            e = e.max(dist(eval::point(g, s, tu[i], tv[j]), pts[i * nv + j]));
        }
    }
    Ok((s, e))
}

/// Interpolating surface through a grid (row-major i*nv + j).
pub fn interp_surf(g: &mut Geo, pts: &[V3], nu: usize, nv: usize, p: usize) -> R<u32> {
    Ok(fit_surf(g, pts, nu, nv, p, None)?.0)
}

/// Approximating surface within `tol` of a grid. Returns (surface, max error).
pub fn approx_surf(g: &mut Geo, pts: &[V3], nu: usize, nv: usize, p: usize, tol: f64) -> R<(u32, f64)> {
    let mut n = [(p + 1).min(nu), (p + 1).min(nv)];
    loop {
        let r = fit_surf(g, pts, nu, nv, p, Some(n))?;
        if r.1 <= tol || (n[0] >= nu && n[1] >= nv) {
            return Ok(r);
        }
        n = [(n[0] + (n[0] / 2).max(1)).min(nu), (n[1] + (n[1] / 2).max(1)).min(nv)];
    }
}

// ------------------------------------------------------------------ homogeneous curves

/// Curve on [0, 1] as a polynomial B-spline in homogeneous coordinates (x w, y w, z w, w).
#[derive(Clone, Debug, PartialEq)]
pub struct Hc {
    pub p: usize,
    pub kn: Vec<f64>,
    pub cw: Vec<f64>,
}

impl Hc {
    pub fn n(&self) -> usize {
        self.cw.len() / 4
    }
    pub fn hval(&self, t: f64) -> [f64; 4] {
        let mut q = [0.0; 4];
        value(&self.kn, self.p, &self.cw, 4, t, &mut q);
        q
    }
    pub fn point(&self, t: f64) -> V3 {
        let q = self.hval(t);
        [q[0] / q[3], q[1] / q[3], q[2] / q[3]]
    }
    /// Control point i (Cartesian) and weight.
    pub fn cp(&self, i: usize) -> (V3, f64) {
        let q = &self.cw[4 * i..4 * i + 4];
        ([q[0] / q[3], q[1] / q[3], q[2] / q[3]], q[3])
    }
    /// Image under an affine map (exact for NURBS).
    pub fn map(&self, f: &dyn Fn(V3) -> V3) -> Hc {
        let mut o = self.clone();
        for i in 0..self.n() {
            let (p, w) = self.cp(i);
            let q = f(p);
            o.cw[4 * i..4 * i + 4].copy_from_slice(&[q[0] * w, q[1] * w, q[2] * w, w]);
        }
        o
    }
    /// Split into Cartesian control points and weights (None when all equal).
    pub fn parts(&self) -> (Vec<V3>, Option<Vec<f64>>) {
        let (mut ps, mut ws) = (Vec::new(), Vec::new());
        for i in 0..self.n() {
            let (p, w) = self.cp(i);
            ps.push(p);
            ws.push(w);
        }
        let rat = ws.iter().any(|w| (w - ws[0]).abs() > 1e-15 * ws[0]);
        (ps, if rat { Some(ws) } else { None })
    }
    /// The same curve run backwards.
    pub fn rev(&self) -> Hc {
        let n = self.n();
        let cw = (0..n).rev().flat_map(|i| self.cw[4 * i..4 * i + 4].to_vec()).collect();
        Hc { p: self.p, kn: self.kn.iter().rev().map(|k| 1.0 - k).collect(), cw }
    }
    /// The piece between parameters s0 and s1 (s1 < s0 reverses), on [0, 1].
    pub fn trim(&self, s0: f64, s1: f64) -> R<Hc> {
        if abs(s0) < 1e-14 && abs(s1 - 1.0) < 1e-14 {
            return Ok(self.clone());
        }
        let p = self.p;
        let mut tk = alloc::vec![0.0; p + 1];
        // (interior knots in the trimmed parameter; one within 1e-9 of an end is dropped:
        // its span would be too short to tell its sites apart, and the piece it bounds is
        // the neighbour's polynomial to far below any tolerance)
        for &k in &self.kn {
            let x = if s1 > s0 { (k - s0) / (s1 - s0) } else { (s0 - k) / (s0 - s1) };
            if x > 1e-9 && x < 1.0 - 1e-9 {
                tk.push(x);
            }
        }
        if s1 < s0 {
            tk[p + 1..].reverse();
        }
        tk.resize(tk.len() + p + 1, 1.0);
        respace(self, s0, s1 - s0, p, &tk)
    }
    pub fn to_geo(&self, g: &mut Geo) -> R<u32> {
        let (ps, w) = self.parts();
        g.nurbs_curve(self.p as u32, &ps, w.as_deref(), &self.kn)
    }
}

/// Exact homogeneous form of curve `c` over [t0, t1], reparameterised to [0, 1].
pub fn to_hc(g: &Geo, c: u32, t0: f64, t1: f64) -> R<Hc> {
    let hp = |p: V3, w: f64| [p[0] * w, p[1] * w, p[2] * w, w];
    match g.curves[c as usize] {
        Curve::Line { o, d } => Ok(Hc { p: 1, kn: alloc::vec![0.0, 0.0, 1.0, 1.0], cw: [hp(madd(o, d, t0), 1.0), hp(madd(o, d, t1), 1.0)].concat() }),
        Curve::Conic { f, a, b } => {
            let k = (ceil(abs(t1 - t0) / HALF_PI - 1e-9) as usize).max(1);
            let dl = (t1 - t0) / k as f64;
            let y = f.y();
            let at = |th: f64, s: f64| { let (sn, cs) = sincos(th); madd(madd(f.o, f.x, a * cs * s), y, b * sn * s) };
            let wm = cos(0.5 * dl);
            let mut cw = Vec::new();
            let mut kn = alloc::vec![0.0; 3];
            cw.extend(hp(at(t0, 1.0), 1.0));
            for i in 0..k {
                let th = t0 + i as f64 * dl;
                cw.extend(hp(at(th + 0.5 * dl, 1.0 / wm), wm));
                cw.extend(hp(at(th + dl, 1.0), 1.0));
                let kv = (i + 1) as f64 / k as f64;
                kn.extend([kv, kv]);
            }
            kn.push(1.0);
            Ok(Hc { p: 2, kn, cw })
        }
        Curve::Nurbs(h) => {
            let p = h.deg[0] as usize;
            let n = h.n[0] as usize;
            let (ko, nk) = h.knots_u();
            let kn = g.reals[ko..ko + nk].to_vec();
            let mut cw = Vec::with_capacity(4 * n);
            for i in 0..n {
                let w = if h.rational { g.reals[h.weights() + i] } else { 1.0 };
                let q = &g.reals[h.cps() + 3 * i..h.cps() + 3 * i + 3];
                cw.extend(hp([q[0], q[1], q[2]], w));
            }
            let (a, b) = (kn[p], kn[n]);
            let full = Hc { p, kn: kn.iter().map(|k| (k - a) / (b - a)).collect(), cw };
            full.trim((t0 - a) / (b - a), (t1 - a) / (b - a))
        }
    }
}

/// Exact re-representation of `src(a + b s)` in the spline space (degree p, knots kn on
/// [0, 1]); the caller guarantees the curve lies in that space.
pub fn respace(src: &Hc, a: f64, b: f64, p: usize, kn: &[f64]) -> R<Hc> {
    let n = kn.len() - p - 1;
    let mut t = Vec::with_capacity(n);
    let mut q = Vec::with_capacity(4 * n);
    for i in 0..n {
        let x: f64 = kn[i + 1..i + p + 1].iter().sum::<f64>() / p as f64;
        t.push(x);
        q.extend(src.hval(a + b * x));
    }
    let cw = collocate(kn, p, &t, &q, 4)?;
    Ok(Hc { p, kn: kn.to_vec(), cw })
}

/// Distinct knot values with multiplicities.
fn mults(kn: &[f64]) -> Vec<(f64, usize)> {
    let mut o: Vec<(f64, usize)> = Vec::new();
    for &k in kn {
        match o.last_mut() {
            Some(l) if abs(l.0 - k) <= 1e-12 => l.1 += 1,
            _ => o.push((k, 1)),
        }
    }
    o
}

/// Bring curves to one degree and one knot vector (exactly), for skinning.
pub fn compat(cs: &mut [Hc]) -> R<()> {
    let p = cs.iter().map(|c| c.p).max().unwrap_or(1);
    let mut all: Vec<(f64, usize)> = Vec::new();
    for c in cs.iter() {
        for (k, m) in mults(&c.kn) {
            let m = m + p - c.p;
            match all.iter().position(|e| abs(e.0 - k) <= 1e-12) {
                Some(i) => all[i].1 = all[i].1.max(m),
                None => {
                    let i = all.iter().position(|e| e.0 > k).unwrap_or(all.len());
                    all.insert(i, (k, m));
                }
            }
        }
    }
    let kn: Vec<f64> = all.iter().flat_map(|&(k, m)| core::iter::repeat(k).take(m)).collect();
    for c in cs.iter_mut() {
        if c.p != p || c.kn != kn {
            *c = respace(c, 0.0, 1.0, p, &kn)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Geo;
    #[test]
    fn interpolates_through_points() {
        // samples of a circle in 2D at non-uniform parameters
        let t: Vec<f64> = (0..40).map(|i| { let x = i as f64 / 39.0; x * x * 3.0 + x }).collect();
        let pts: Vec<f64> = t.iter().flat_map(|&s| [crate::math::cos(s), crate::math::sin(s)]).collect();
        let (k, c) = interpolate(&t, &pts, 2, 3).unwrap();
        let mut g = Geo::default();
        let cps: Vec<[f64; 2]> = c.chunks(2).map(|q| [q[0], q[1]]).collect();
        let id = g.nurbs_curve2(3, &cps, None, &k).unwrap();
        let mut worst: f64 = 0.0;
        for (i, &s) in t.iter().enumerate() {
            let q = eval::curve2_pt(&g, id, s);
            worst = worst.max((q[0] - pts[2 * i]).abs() + (q[1] - pts[2 * i + 1]).abs());
        }
        assert!(worst < 1e-12, "{}", worst);
        // between samples the circle is approximated closely
        let mid = 0.5 * (t[20] + t[21]);
        let q = eval::curve2_pt(&g, id, mid);
        assert!(((q[0] * q[0] + q[1] * q[1]).sqrt() - 1.0).abs() < 1e-4);
        assert!(interpolate(&[0.0, 0.0], &[0.0, 0.0], 1, 1).is_err());
    }
}

#[cfg(test)]
mod fit_tests {
    use super::*;
    use crate::geom::Geo;
    #[test]
    fn trim_ending_next_to_a_knot() {
        // a cubic with a knot at 0.5, trimmed to end 1e-11 past it (an edge ending just
        // after a joint): the knot is dropped, not kept as a span no site can tell apart
        let cw: Vec<f64> = [[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [2.0, -1.0, 1.0], [3.0, 1.0, 0.0], [4.0, 0.0, 2.0]].iter().flat_map(|p| [p[0], p[1], p[2], 1.0]).collect();
        let h = Hc { p: 3, kn: alloc::vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0], cw };
        for (a, b) in [(0.1, 0.5 + 1e-11), (0.5 + 1e-11, 0.1), (0.5 - 1e-11, 0.9)] {
            let t = h.trim(a, b).unwrap();
            for k in 0..10 + 1 {
                let s = k as f64 / 10.0;
                assert!(dist(t.point(s), h.point(a + (b - a) * s)) < 1e-9);
            }
        }
    }
    fn cubic(t: f64) -> V3 {
        [1.0 + 2.0 * t - t * t * t, 3.0 * t * t, 0.5 - t + 2.0 * t * t * t]
    }
    #[test]
    fn hc_conversion_respace_compat() {
        let mut g = Geo::default();
        // conic -> exact rational arcs; respaced (elevated + extra knots) stays exact
        let f = Frame { o: [1.0, 2.0, 3.0], x: [1.0, 0.0, 0.0], z: [0.0, 0.6, 0.8] };
        let c = g.conic(f, 3.0, 2.0).unwrap();
        let h = to_hc(&g, c, 0.3, 4.9).unwrap();
        let mut worst: f64 = 0.0;
        for i in 0..200 + 1 {
            let p = h.point(i as f64 / 200.0);
            let q = f.to_local(p);
            worst = worst.max(abs((q[0] - 0.0) * (q[0]) / 9.0 + q[1] * q[1] / 4.0 - 1.0)).max(abs(q[2]));
        }
        assert!(worst < 1e-14, "ellipse {}", worst);
        assert!(dist(h.point(0.0), eval::curve_pt(&g, c, 0.3)) < 1e-14 && dist(h.point(1.0), eval::curve_pt(&g, c, 4.9)) < 1e-14);
        let l = g.line([0.0; 3], [1.0, 1.0, 0.0]).unwrap();
        let mut cs = alloc::vec![h.clone(), to_hc(&g, l, -1.0, 2.0).unwrap()];
        let poly = interp_curve(&mut g, &(0..9).map(|i| cubic(i as f64 / 8.0)).collect::<Vec<_>>(), 3).unwrap();
        cs.push(to_hc(&g, poly, 0.2, 0.7).unwrap());
        let before: Vec<Hc> = cs.clone();
        compat(&mut cs).unwrap();
        assert!(cs.iter().all(|c| c.p == 3 && c.kn == cs[0].kn));
        let mut w2: f64 = 0.0;
        for (a, b) in before.iter().zip(&cs) {
            for i in 0..100 + 1 {
                let t = i as f64 / 100.0;
                w2 = w2.max(dist(a.point(t), b.point(t)));
            }
        }
        assert!(w2 < 1e-12, "compat {}", w2);
        // trimmed NURBS matches the original on the sub-range
        let tr = &before[2];
        let mut w3: f64 = 0.0;
        for i in 0..50 + 1 {
            let t = i as f64 / 50.0;
            w3 = w3.max(dist(tr.point(t), eval::curve_pt(&g, poly, 0.2 + 0.5 * t)));
        }
        assert!(w3 < 1e-12, "trim {}", w3);
        std::println!("hc: ellipse {:.1e}, compat {:.1e}, trim {:.1e}", worst, w2, w3);
    }
    #[test]
    fn interpolation_and_approximation() {
        let mut g = Geo::default();
        // interpolation reproduces a cubic exactly when its own parameters are used
        let t: Vec<f64> = (0..12).map(|i| (i as f64 / 11.0).powf(1.3)).collect();
        let pts: Vec<f64> = t.iter().flat_map(|&s| cubic(s)).collect();
        let (kn, c) = interpolate(&t, &pts, 3, 3).unwrap();
        let mut e: f64 = 0.0;
        let mut q = [0.0; 3];
        for i in 0..300 + 1 {
            let s = i as f64 / 300.0;
            value(&kn, 3, &c, 3, s, &mut q);
            e = e.max(dist(q, cubic(s)));
        }
        assert!(e < 1e-12, "cubic reproduction {}", e);
        // public API: chord-length interpolation passes through every point
        let helix: Vec<V3> = (0..60).map(|i| { let a = i as f64 * 0.2; [2.0 * cos(a), 2.0 * sin(a), 0.3 * a] }).collect();
        let hc = interp_curve(&mut g, &helix, 3).unwrap();
        let f = helix.as_flattened();
        let tp = chord_params(f, 3).unwrap();
        let pe = (0..60).map(|i| dist(eval::curve_pt(&g, hc, tp[i]), helix[i])).fold(0.0, f64::max);
        assert!(pe < 1e-12, "{}", pe);
        // approximation: 400 noisy-free samples of a helix within 1e-4 with far fewer poles
        let dense: Vec<V3> = (0..400).map(|i| { let a = i as f64 * 0.03; [2.0 * cos(a), 2.0 * sin(a), 0.3 * a] }).collect();
        for tol in [1e-2, 1e-4, 1e-6] {
            let (ac, err) = approx_curve(&mut g, &dense, 3, tol).unwrap();
            let crate::geom::Curve::Nurbs(h) = g.curves[ac as usize] else { panic!() };
            // independent check of the reported error
            let td = chord_params(dense.as_flattened(), 3).unwrap();
            let me = (0..400).map(|i| dist(eval::curve_pt(&g, ac, td[i]), dense[i])).fold(0.0, f64::max);
            assert!(me <= tol && (me - err).abs() < 1e-12, "tol {} err {} {}", tol, me, err);
            assert!(h.n[0] < 400);
            std::println!("approx helix tol {:.0e}: {} poles, max error {:.2e}", tol, h.n[0], me);
        }
        // surfaces: interpolation reproduces a bicubic polynomial patch; approximation of a
        // wavy sheet meets its tolerance
        let sf = |u: f64, v: f64| [u, v, u * u * v - 0.5 * v * v * v + u * v];
        let (nu, nv) = (7, 9);
        let grid: Vec<V3> = (0..nu).flat_map(|i| (0..nv).map(move |j| sf(i as f64 / 6.0, j as f64 / 8.0))).collect();
        let s = interp_surf(&mut g, &grid, nu, nv, 3).unwrap();
        let mut se: f64 = 0.0;
        for i in 0..nu {
            for j in 0..nv {
                let tu = grid_params(&grid, nu, nv, 0).unwrap();
                let tv = grid_params(&grid, nu, nv, 1).unwrap();
                se = se.max(dist(eval::point(&g, s, tu[i], tv[j]), grid[i * nv + j]));
            }
        }
        assert!(se < 1e-12, "surf interp {}", se);
        let wave = |u: f64, v: f64| [u, v, 0.2 * sin(3.0 * u) * cos(2.0 * v)];
        let (mu, mv) = (40, 30);
        let wg: Vec<V3> = (0..mu).flat_map(|i| (0..mv).map(move |j| wave(i as f64 * 0.1, j as f64 * 0.1))).collect();
        for tol in [1e-3, 1e-5] {
            let (ws, err) = approx_surf(&mut g, &wg, mu, mv, 3, tol).unwrap();
            let crate::geom::Surf::Nurbs(h) = g.surfs[ws as usize] else { panic!() };
            assert!(err <= tol, "{} {}", tol, err);
            std::println!("approx surface tol {:.0e}: {}x{} poles for 40x30 points, max error {:.2e}", tol, h.n[0], h.n[1], err);
        }
    }
}
