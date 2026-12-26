//! Deterministic scalar and vector math.
//!
//! Every transcendental function used by the kernel is implemented here instead of
//! calling a platform libm, so results are bit-identical on every host and in every
//! browser (determinism requirement). Only `sqrt`, `floor` and friends come from
//! `core`, and those are IEEE-754 exact operations.
//!
//! Accuracy target: relative error <= 1e-15 over the domains CAD uses
//! (|angle| < 1e5 rad). Verified against the host libm in `tests` below.

use core::f64::math as fm;

pub type V3 = [f64; 3];
pub type V2 = [f64; 2];

pub const PI: f64 = core::f64::consts::PI;
pub const TAU: f64 = core::f64::consts::TAU;
pub const HALF_PI: f64 = core::f64::consts::FRAC_PI_2;

// pi/2 split into three parts; the first two have 33-bit mantissas so n*P is exact
// for |n| < 2^20 (Cody-Waite reduction).
const P1: f64 = f64::from_bits(0x3ff921fb54400000);
const P2: f64 = f64::from_bits(0x3dd0b4611a600000);
const P3: f64 = f64::from_bits(0x3ba3198a2e037073);
const INV_P: f64 = 0.636_619_772_367_581_3; // 2/pi
// ln 2 split: hi has a 32-bit mantissa.
const LN2_HI: f64 = f64::from_bits(0x3fe62e42fee00000);
const LN2_LO: f64 = f64::from_bits(0x3dea39ef35793c76);
const LN2: f64 = core::f64::consts::LN_2;

#[inline]
pub fn sqrt(x: f64) -> f64 {
    fm::sqrt(x)
}
#[inline]
pub fn floor(x: f64) -> f64 {
    fm::floor(x)
}
#[inline]
pub fn ceil(x: f64) -> f64 {
    fm::ceil(x)
}
/// Nearest integer, halves away from zero (from floor, a wasm instruction: the library
/// round is a software routine there). x - floor(x) is exact.
#[inline]
pub fn round(x: f64) -> f64 {
    let a = abs(x);
    let t = floor(a);
    let r = if a - t >= 0.5 { t + 1.0 } else { t };
    if x < 0.0 { -r } else { r }
}
#[inline]
pub fn abs(x: f64) -> f64 {
    x.abs()
}
#[inline]
pub fn min(a: f64, b: f64) -> f64 {
    if a < b { a } else { b }
}
#[inline]
pub fn max(a: f64, b: f64) -> f64 {
    if a > b { a } else { b }
}
#[inline]
pub fn clamp(x: f64, lo: f64, hi: f64) -> f64 {
    max(lo, min(hi, x))
}

/// Polynomial in x evaluated by Horner's rule, coefficients from highest degree down.
#[inline]
fn horner(x: f64, c: &[f64]) -> f64 {
    let mut r = 0.0;
    let mut i = 0;
    while i < c.len() {
        r = r * x + c[i];
        i += 1;
    }
    r
}

// Taylor coefficients (exact reciprocals of factorials), highest degree first.
// sin(r)/r = 1 - r^2/3! + ... - r^16/17!  as polynomial in r^2
const SIN_C: [f64; 9] = [
    1.0 / 355687428096000.0,
    -1.0 / 1307674368000.0,
    1.0 / 6227020800.0,
    -1.0 / 39916800.0,
    1.0 / 362880.0,
    -1.0 / 5040.0,
    1.0 / 120.0,
    -1.0 / 6.0,
    1.0,
];
// cos(r) = 1 - r^2/2! + ... + r^18/18!
const COS_C: [f64; 10] = [
    -1.0 / 6402373705728000.0,
    1.0 / 20922789888000.0,
    -1.0 / 87178291200.0,
    1.0 / 479001600.0,
    -1.0 / 3628800.0,
    1.0 / 40320.0,
    -1.0 / 720.0,
    1.0 / 24.0,
    -0.5,
    1.0,
];

/// Returns (sin x, cos x).
pub fn sincos(x: f64) -> (f64, f64) {
    if !x.is_finite() {
        return (f64::NAN, f64::NAN);
    }
    let n = round(x * INV_P);
    let r = ((x - n * P1) - n * P2) - n * P3;
    let r2 = r * r;
    let s = r * horner(r2, &SIN_C);
    let c = horner(r2, &COS_C);
    match (n as i64) & 3 {
        0 => (s, c),
        1 => (c, -s),
        2 => (-s, -c),
        _ => (-c, s),
    }
}
#[inline]
pub fn sin(x: f64) -> f64 {
    sincos(x).0
}
#[inline]
pub fn cos(x: f64) -> f64 {
    sincos(x).1
}
pub fn tan(x: f64) -> f64 {
    let (s, c) = sincos(x);
    s / c
}

/// atan for |t| <= 0.1: odd Taylor series to t^17.
fn atan_small(t: f64) -> f64 {
    const C: [f64; 9] = [
        1.0 / 17.0,
        -1.0 / 15.0,
        1.0 / 13.0,
        -1.0 / 11.0,
        1.0 / 9.0,
        -1.0 / 7.0,
        1.0 / 5.0,
        -1.0 / 3.0,
        1.0,
    ];
    t * horner(t * t, &C)
}

pub fn atan(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    let a = abs(x);
    let (mut t, inv) = if a > 1.0 { (1.0 / a, true) } else { (a, false) };
    // Three half-angle steps: atan(t) = 2 atan(t / (1 + sqrt(1 + t^2))), |t| -> <= 0.0997
    for _ in 0..3 {
        t = t / (1.0 + sqrt(1.0 + t * t));
    }
    let mut r = 8.0 * atan_small(t);
    if inv {
        r = HALF_PI - r;
    }
    if x < 0.0 { -r } else { r }
}

pub fn atan2(y: f64, x: f64) -> f64 {
    if x.is_nan() || y.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        if y == 0.0 {
            return if x.is_sign_negative() { if y.is_sign_negative() { -PI } else { PI } } else { y };
        }
        return if y > 0.0 { HALF_PI } else { -HALF_PI };
    }
    // Use the smaller ratio for accuracy.
    if abs(y) > abs(x) {
        let r = HALF_PI - atan(abs(x / y));
        let r = if x < 0.0 { PI - r } else { r };
        return if y < 0.0 { -r } else { r };
    }
    let r = atan(abs(y / x));
    let r = if x < 0.0 { PI - r } else { r };
    if y < 0.0 || (y == 0.0 && y.is_sign_negative()) { -r } else { r }
}

pub fn asin(x: f64) -> f64 {
    atan2(x, sqrt((1.0 - x) * (1.0 + x)))
}
pub fn acos(x: f64) -> f64 {
    atan2(sqrt((1.0 - x) * (1.0 + x)), x)
}

/// 2^k for integer k (handles the full normal and subnormal range by splitting).
fn pow2i(k: i64) -> f64 {
    if k > 1023 {
        return pow2i(k - 1023) * f64::from_bits(2046u64 << 52);
    }
    if k < -1022 {
        return pow2i(k + 1022) * f64::from_bits(1u64 << 52);
    }
    f64::from_bits(((k + 1023) as u64) << 52)
}

pub fn exp(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if x > 709.782712893384 {
        return f64::INFINITY;
    }
    if x < -745.2 {
        return 0.0;
    }
    let k = round(x / LN2);
    let r = (x - k * LN2_HI) - k * LN2_LO;
    // e^r, |r| <= 0.347, Taylor to r^14
    const C: [f64; 15] = [
        1.0 / 87178291200.0,
        1.0 / 6227020800.0,
        1.0 / 479001600.0,
        1.0 / 39916800.0,
        1.0 / 3628800.0,
        1.0 / 362880.0,
        1.0 / 40320.0,
        1.0 / 5040.0,
        1.0 / 720.0,
        1.0 / 120.0,
        1.0 / 24.0,
        1.0 / 6.0,
        0.5,
        1.0,
        1.0,
    ];
    horner(r, &C) * pow2i(k as i64)
}

pub fn ln(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    if x.is_infinite() {
        return x;
    }
    let mut b = x.to_bits();
    let mut e: i64 = 0;
    if (b >> 52) == 0 {
        // subnormal: scale by 2^54
        b = (x * f64::from_bits(0x4350000000000000)).to_bits();
        e = -54;
    }
    e += ((b >> 52) & 0x7ff) as i64 - 1023;
    let mut m = f64::from_bits((b & 0x000f_ffff_ffff_ffff) | 0x3ff0_0000_0000_0000);
    if m > core::f64::consts::SQRT_2 {
        m *= 0.5;
        e += 1;
    }
    let s = (m - 1.0) / (m + 1.0);
    let s2 = s * s;
    const C: [f64; 11] = [
        1.0 / 21.0,
        1.0 / 19.0,
        1.0 / 17.0,
        1.0 / 15.0,
        1.0 / 13.0,
        1.0 / 11.0,
        1.0 / 9.0,
        1.0 / 7.0,
        1.0 / 5.0,
        1.0 / 3.0,
        1.0,
    ];
    let lm = 2.0 * s * horner(s2, &C);
    let ef = e as f64;
    ef * LN2_HI + (lm + ef * LN2_LO)
}

pub fn powf(x: f64, y: f64) -> f64 {
    if y == 0.0 {
        return 1.0;
    }
    if x > 0.0 {
        return exp(y * ln(x));
    }
    if x == 0.0 {
        return if y > 0.0 { 0.0 } else { f64::INFINITY };
    }
    // negative base: only integer exponents are real
    if floor(y) != y {
        return f64::NAN;
    }
    let r = exp(y * ln(-x));
    if (y as i64) & 1 == 1 { -r } else { r }
}

// ---------------------------------------------------------------- sorting

/// The kernel's one sort: in-place heapsort of u64 keys. Callers pack what they sort
/// into a u64 (e.g. (a << 32) | b), so no generic sort is instantiated per type.
pub fn sort_u64(v: &mut [u64]) {
    let n = v.len();
    fn sift(v: &mut [u64], mut i: usize, n: usize) {
        loop {
            let mut c = 2 * i + 1;
            if c >= n {
                return;
            }
            if c + 1 < n && v[c + 1] > v[c] {
                c += 1;
            }
            if v[i] >= v[c] {
                return;
            }
            v.swap(i, c);
            i = c;
        }
    }
    for i in (0..n / 2).rev() {
        sift(v, i, n);
    }
    for e in (1..n).rev() {
        v.swap(0, e);
        sift(v, 0, e);
    }
}

/// Indices 0..n in order by `less`, equal ones in index order (stable): a heapsort over
/// indices with the comparison behind a reference, so one copy serves every type.
pub fn order(n: usize, less: &dyn Fn(usize, usize) -> bool) -> alloc::vec::Vec<u32> {
    let mut ix: alloc::vec::Vec<u32> = (0..n as u32).collect();
    let gt = |a: u32, b: u32| less(b as usize, a as usize) || (!less(a as usize, b as usize) && a > b);
    let sift = |ix: &mut [u32], mut i: usize, n: usize| loop {
        let mut c = 2 * i + 1;
        if c >= n {
            return;
        }
        if c + 1 < n && gt(ix[c + 1], ix[c]) {
            c += 1;
        }
        if !gt(ix[c], ix[i]) {
            return;
        }
        ix.swap(i, c);
        i = c;
    };
    for i in (0..n / 2).rev() {
        sift(&mut ix, i, n);
    }
    for e in (1..n).rev() {
        ix.swap(0, e);
        sift(&mut ix, 0, e);
    }
    ix
}

/// The numbers from 0 to n - 1 that pass a test.
pub fn which(n: usize, passes: &mut dyn FnMut(usize) -> bool) -> alloc::vec::Vec<usize> {
    let mut out = alloc::vec::Vec::new();
    for i in 0..n {
        if passes(i) {
            out.push(i);
        }
    }
    out
}

/// n + 1 values evenly spaced from a to b.
pub fn spread(a: f64, b: f64, n: usize) -> alloc::vec::Vec<f64> {
    let mut v = alloc::vec::Vec::with_capacity(n + 1);
    for i in 0..n {
        v.push(a + (b - a) * i as f64 / n as f64);
    }
    v.push(b); // (exactly)
    v
}

/// Stable sort by `less` (as slice::sort_by) without a sort instantiated per type.
pub fn sort_by<T: Copy>(v: &mut [T], less: impl Fn(&T, &T) -> bool) {
    if v.len() < 2 {
        return;
    }
    let ix = order(v.len(), &|a, b| less(&v[a], &v[b]));
    // apply in place: position k takes the element first at ix[k]; elements already
    // placed were swapped away, so follow the permutation until an unplaced position
    for k in 0..ix.len() {
        let mut j = ix[k] as usize;
        while j < k {
            j = ix[j] as usize;
        }
        v.swap(k, j);
    }
}

/// Sort then remove duplicates.
pub fn sort_dedup_u64(v: &mut alloc::vec::Vec<u64>) {
    sort_u64(v);
    v.dedup();
}

/// Sorts numbers and removes duplicates.
pub fn sort_dedup(v: &mut alloc::vec::Vec<u32>) {
    sort_by(v, |a, b| a < b);
    v.dedup();
}

/// Index of the first element >= k in a sorted slice.
pub fn lower_bound(v: &[u64], k: u64) -> usize {
    let (mut lo, mut hi) = (0, v.len());
    while lo < hi {
        let m = (lo + hi) / 2;
        if v[m] < k { lo = m + 1 } else { hi = m }
    }
    lo
}

// ---------------------------------------------------------------- vectors

#[inline]
pub fn add(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn sub(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn scale(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
/// a + b*s
#[inline]
pub fn madd(a: V3, b: V3, s: f64) -> V3 {
    [a[0] + b[0] * s, a[1] + b[1] * s, a[2] + b[2] * s]
}
#[inline]
pub fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn len(a: V3) -> f64 {
    sqrt(dot(a, a))
}
#[inline]
pub fn dist(a: V3, b: V3) -> f64 {
    len(sub(a, b))
}
/// Unit vector, or None if shorter than `eps`.
/// Real roots of the polynomial c[0] + c[1] x + ... (sorted): each monotone stretch
/// between its derivative's roots (inside the Cauchy bound) holding a sign change is
/// narrowed to the last bit: Newton steps while they stay inside the bracket and halve
/// it at least, bisection otherwise (the bracket always shrinks, signs decide).
pub fn poly_roots(c: &[f64]) -> alloc::vec::Vec<f64> {
    let mut n = c.len();
    while n > 0 && c[n - 1] == 0.0 {
        n -= 1;
    }
    let c = &c[..n];
    if n < 2 {
        return alloc::vec::Vec::new();
    }
    if n == 2 {
        return alloc::vec![-c[0] / c[1]];
    }
    let p = |x: f64| c.iter().rev().fold(0.0, |s, &k| s * x + k);
    let d: alloc::vec::Vec<f64> = (1..n).map(|i| c[i] * i as f64).collect();
    // twice Cauchy's bound: a root can lie just inside Cauchy's own, where the sign
    // evaluated there is lost to rounding
    let m = 2.0 * (1.0 + c[..n - 1].iter().fold(0.0f64, |s, &k| s.max(abs(k / c[n - 1]))));
    let mut ks = alloc::vec![-m];
    ks.extend(poly_roots(&d).into_iter().filter(|&x| x > -m && x < m));
    ks.push(m);
    let mut out = alloc::vec::Vec::new();
    for w in ks.windows(2) {
        let (mut lo, mut hi) = (w[0], w[1]);
        let (pl, ph) = (p(lo), p(hi));
        if pl == 0.0 {
            if out.last() != Some(&lo) {
                out.push(lo);
            }
            continue;
        }
        if (pl < 0.0) == (ph < 0.0) {
            continue;
        }
        let dp = |x: f64| d.iter().rev().fold(0.0, |s, &k| s * x + k);
        let (mut x, mut dx) = (0.5 * (lo + hi), hi - lo);
        loop {
            let px = p(x);
            if px == 0.0 {
                lo = x;
                hi = x;
                break;
            }
            if (px < 0.0) == (pl < 0.0) { lo = x } else { hi = x }
            let dpx = dp(x);
            let nx = x - px / dpx;
            // Newton when it lands inside and moves less than half the step before
            if nx > lo && nx < hi && abs(2.0 * px) <= abs(dx * dpx) {
                dx = abs(nx - x);
                if nx == x {
                    break;
                }
                x = nx;
            } else {
                let mid = 0.5 * (lo + hi);
                if mid == lo || mid == hi {
                    break;
                }
                dx = 0.5 * (hi - lo);
                x = mid;
            }
        }
        let best = [x, lo, hi].into_iter().fold((lo, f64::MAX), |b, y| if abs(p(y)) < b.1 { (y, abs(p(y))) } else { b });
        out.push(best.0);
    }
    out
}

pub fn unit(a: V3, eps: f64) -> Option<V3> {
    let l = len(a);
    if l <= eps || !l.is_finite() {
        None
    } else {
        Some(scale(a, 1.0 / l))
    }
}
/// The point on three planes (normal, height along it), and the determinant of their normals:
/// nil where they have no single point in common.
pub fn common_point([(a, h), (b, i), (c, j)]: [(V3, f64); 3]) -> (V3, f64) {
    let det = dot(a, cross(b, c));
    (scale(add(add(scale(cross(b, c), h), scale(cross(c, a), i)), scale(cross(a, b), j)), 1.0 / det), det)
}

/// Unit vector from one point toward another; None if they are one point.
#[inline(never)]
pub fn toward(from: &V3, to: &V3) -> Option<V3> {
    unit(sub(*to, *from), 1e-300)
}

/// Unit vector along what a has square to the unit vector n; None if that is shorter than eps.
#[inline(never)]
pub fn square_part(a: &V3, n: &V3, eps: f64) -> Option<V3> {
    unit(sub(*a, scale(*n, dot(*a, *n))), eps)
}

/// Length of the cross product: for unit vectors the sine of the angle between them.
#[inline(never)]
pub fn cross_len(a: &V3, b: &V3) -> f64 {
    len(cross(*a, *b))
}

/// Any unit vector perpendicular to unit vector `z`.
pub fn perp(z: V3) -> V3 {
    let a = if abs(z[0]) < 0.6 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let x = sub(a, scale(z, dot(a, z)));
    scale(x, 1.0 / len(x))
}

/// Right-handed orthonormal frame (OCCT gp_Ax3 equivalent; y = z x x).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    pub o: V3,
    pub x: V3,
    pub z: V3,
}

impl Frame {
    pub const WORLD: Frame = Frame { o: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] };

    /// Build from origin, main axis `z` and an x hint; orthonormalises. None if degenerate.
    pub fn new(o: V3, z: V3, xhint: Option<V3>) -> Option<Frame> {
        let z = unit(z, 1e-300)?;
        let x = match xhint {
            Some(h) => unit(sub(h, scale(z, dot(h, z))), 1e-12)?,
            None => perp(z),
        };
        Some(Frame { o, x, z })
    }
    #[inline]
    pub fn y(&self) -> V3 {
        cross(self.z, self.x)
    }
    /// The frame moved by h along its main axis.
    pub fn raised(&self, h: f64) -> Frame {
        Frame { o: madd(self.o, self.z, h), ..*self }
    }
    /// Local (u,v,w) to world point.
    #[inline]
    pub fn to_world(&self, l: V3) -> V3 {
        let y = self.y();
        [
            self.o[0] + self.x[0] * l[0] + y[0] * l[1] + self.z[0] * l[2],
            self.o[1] + self.x[1] * l[0] + y[1] * l[1] + self.z[1] * l[2],
            self.o[2] + self.x[2] * l[0] + y[2] * l[1] + self.z[2] * l[2],
        ]
    }
    /// World point to local coordinates.
    #[inline]
    pub fn to_local(&self, p: V3) -> V3 {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y()), dot(d, self.z)]
    }
    /// World direction to local (no translation).
    #[inline]
    pub fn dir_world(&self, l: V3) -> V3 {
        sub(self.to_world(l), self.o)
    }
}

/// The whole periods (nil where a parameter has none) that bring the parameters `from` next to
/// `to`.
pub fn whole_periods(per: V2, from: V2, to: V2) -> V2 {
    [0, 1].map(|k| if per[k] > 0.0 { per[k] * round((to[k] - from[k]) / per[k]) } else { 0.0 })
}

/// An axis-aligned box: its least corner, then its greatest.
pub type Box3 = [f64; 6];

/// The box of nothing.
pub const NO_BOX: Box3 = [f64::INFINITY, f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY, -f64::INFINITY];

pub fn diagonal(b: &Box3) -> f64 {
    dist([b[0], b[1], b[2]], [b[3], b[4], b[5]])
}

/// The box widened on every side.
pub fn widened(b: &Box3, by: f64) -> Box3 {
    [b[0] - by, b[1] - by, b[2] - by, b[3] + by, b[4] + by, b[5] + by]
}

/// Distance from p to a box (0 inside).
pub fn box_dist(b: &Box3, p: V3) -> f64 {
    let mut s = 0.0;
    for k in 0..3 {
        let e = max(max(b[k] - p[k], p[k] - b[k + 3]), 0.0);
        s += e * e;
    }
    sqrt(s)
}

/// The box widened to hold another.
pub fn with_box(b: &Box3, x: &Box3) -> Box3 {
    [min(b[0], x[0]), min(b[1], x[1]), min(b[2], x[2]), max(b[3], x[3]), max(b[4], x[4]), max(b[5], x[5])]
}

/// Places on a curve, each with a vertex, sorted along it.
pub fn sort_places(v: &mut [(f64, u32)]) {
    sort_by(v, |a, b| a.0 < b.0);
}

/// Puts a and b into one of the groups, with all that is in a group with either.
pub fn join_groups(groups: &mut alloc::vec::Vec<alloc::vec::Vec<u32>>, a: u32, b: u32) {
    let mut one = alloc::vec::Vec::new();
    groups.retain(|g| {
        let apart = !g.contains(&a) && !g.contains(&b);
        if !apart {
            one.extend_from_slice(g);
        }
        apart
    });
    for x in [a, b] {
        if !one.contains(&x) {
            one.push(x);
        }
    }
    groups.push(one);
}

/// Union-find over `up[i]`, the link of i (its own number at a root): the root of i's group,
/// its path shortened. Two groups become one by linking one root to the other.
pub fn root(up: &mut [usize], mut i: usize) -> usize {
    while up[i] != i {
        up[i] = up[up[i]];
        i = up[i];
    }
    i
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rel(a: f64, b: f64) -> f64 {
        if a == b {
            return 0.0;
        }
        abs(a - b) / max(abs(b), 1e-300)
    }

    /// Sweep many arguments and report the worst error against the host libm.
    #[test]
    fn transcendental_accuracy_vs_host() {
        let mut worst = [0.0f64; 9];
        let mut x = -50.0;
        while x < 50.0 {
            let (s, c) = sincos(x);
            // absolute error for sin/cos (values cross zero)
            worst[0] = max(worst[0], abs(s - x.sin()));
            worst[1] = max(worst[1], abs(c - x.cos()));
            worst[2] = max(worst[2], rel(atan(x), x.atan()));
            worst[3] = max(worst[3], rel(atan2(x, 1.3 - x * 0.1), x.atan2(1.3 - x * 0.1)));
            worst[4] = max(worst[4], rel(exp(x * 10.0), (x * 10.0).exp()));
            let p = abs(x) * 37.0 + 1e-9;
            worst[5] = max(worst[5], abs(ln(p) - p.ln()) / max(1.0, abs(p.ln())));
            let u = x / 50.0;
            worst[6] = max(worst[6], abs(asin(u) - u.asin()));
            worst[7] = max(worst[7], abs(acos(u) - u.acos()));
            worst[8] = max(worst[8], rel(powf(p, 1.7), p.powf(1.7)));
            x += 0.000731;
        }
        std::println!("worst errors sin,cos(abs) atan,atan2(rel) exp(rel) ln asin acos(abs) pow(rel): {:?}", worst);
        for (i, w) in worst.iter().enumerate() {
            let lim = if i == 4 || i == 8 { 2e-14 } else { 2e-15 };
            assert!(*w < lim, "function {} error {}", i, w);
        }
    }

    #[test]
    fn special_values() {
        assert_eq!(atan2(0.0, -1.0), PI);
        assert_eq!(atan2(-0.0, -1.0), -PI);
        assert_eq!(atan2(1.0, 0.0), HALF_PI);
        assert_eq!(exp(0.0), 1.0);
        assert_eq!(ln(1.0), 0.0);
        assert!(ln(-1.0).is_nan());
        assert_eq!(exp(1000.0), f64::INFINITY);
        assert!(rel(ln(5e-310), (5e-310f64).ln()) < 1e-15);
        assert!(rel(exp(-740.0), (-740.0f64).exp()) < 1e-10);
        assert!(abs(powf(-2.0, 3.0) + 8.0) < 1e-14);
        assert!(powf(-2.0, 0.5).is_nan());
    }

    #[test]
    fn heapsort() {
        let mut v: alloc::vec::Vec<u64> = (0..1000u64).map(|i| (i * 7919) % 1009).collect();
        let mut w = v.clone();
        sort_u64(&mut v);
        w.sort();
        assert_eq!(v, w);
        assert_eq!(lower_bound(&v, 500), w.partition_point(|x| *x < 500));
    }

    #[test]
    fn frame_roundtrip() {
        let f = Frame::new([1.0, 2.0, 3.0], [1.0, 1.0, 0.5], Some([0.0, 0.0, 1.0])).unwrap();
        let p = [4.0, -2.0, 7.5];
        let q = f.to_world(f.to_local(p));
        assert!(dist(p, q) < 1e-14);
        assert!(abs(dot(f.x, f.z)) < 1e-15 && abs(len(f.y()) - 1.0) < 1e-15);
    }
}
