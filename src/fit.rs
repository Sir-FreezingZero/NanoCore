//! B-spline interpolation through points at given parameters (any dimension).
//! Used for pcurves of imported edges on curved faces (same parameterisation as the 3D
//! curve) and, later, the public curve interpolation API.
//!
//! Knots by averaging (clamped); the collocation matrix is banded and totally positive,
//! so Gaussian elimination without pivoting in band storage is stable: O(n p^2).

use crate::err::{fail, Code, R, NONE};
use crate::eval;
use alloc::vec::Vec;

/// Interpolate `pts` (flat, `dim` numbers per point) at strictly increasing parameters
/// `t` with degree `p`. Returns (knots, control points flat).
pub fn interpolate(t: &[f64], pts: &[f64], dim: usize, p: usize) -> R<(Vec<f64>, Vec<f64>)> {
    let n = t.len();
    if n < 2 || pts.len() != n * dim || t.windows(2).any(|w| !(w[1] > w[0])) {
        return fail(Code::InvalidArg, NONE, n as f64);
    }
    let p = p.min(n - 1).max(1);
    let mut kn = Vec::with_capacity(n + p + 1);
    kn.resize(p + 1, t[0]);
    for j in 1..n - p {
        let s: f64 = t[j..j + p].iter().sum();
        kn.push(s / p as f64);
    }
    kn.resize(n + p + 1, t[n - 1]);
    // band storage: row i holds columns i-p ..= i+p at offsets 0 ..= 2p
    let w = 2 * p + 1;
    let mut a = alloc::vec![0.0f64; n * w];
    let mut b: Vec<f64> = pts.to_vec();
    let mut bs = [[0.0; eval::MAXP]; 3];
    for i in 0..n {
        let s = eval::span(&kn, n, p, t[i]);
        eval::basis(&kn, s, p, t[i], 0, &mut bs);
        for r in 0..=p {
            let col = s - p + r;
            let off = col as isize - i as isize + p as isize;
            if off < 0 || off >= w as isize {
                if bs[0][r] != 0.0 {
                    return fail(Code::Internal, NONE, 31.0);
                }
                continue;
            }
            a[i * w + off as usize] = bs[0][r];
        }
    }
    // elimination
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
    Ok((kn, b))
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
            let q = eval::curve2(&g, id, s)[0];
            worst = worst.max((q[0] - pts[2 * i]).abs() + (q[1] - pts[2 * i + 1]).abs());
        }
        assert!(worst < 1e-12, "{}", worst);
        // between samples the circle is approximated closely
        let mid = 0.5 * (t[20] + t[21]);
        let q = eval::curve2(&g, id, mid)[0];
        assert!(((q[0] * q[0] + q[1] * q[1]).sqrt() - 1.0).abs() < 1e-4);
        assert!(interpolate(&[0.0, 0.0], &[0.0, 0.0], 1, 1).is_err());
    }
}
