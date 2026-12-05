//! Tolerance model. Full description: docs/DESIGN.md, section "Tolerance model".
//!
//! Three layers:
//! 1. Global defaults (`Tol`), mirroring OCCT's `Precision` values so results compare
//!    directly with OCCT output.
//! 2. Per-entity tolerances on vertices, edges and faces (like BRep_TVertex etc.).
//!    The effective tolerance of an entity is max(entity tol, global lin).
//!    Validity requires tol(vertex) >= tol(edge) >= tol(face) for incident entities.
//! 3. Per-operation "fuzzy" tolerance passed with an operation's parameters. It widens
//!    coincidence tests for that operation only and is recorded with the operation, so
//!    a rebuild reproduces the same result.

use crate::math::{abs, dist, V3};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tol {
    /// Linear confusion distance (model units). OCCT Precision::Confusion = 1e-7.
    pub lin: f64,
    /// Angular confusion (radians). OCCT Precision::Angular = 1e-12.
    pub ang: f64,
    /// Parametric confusion. OCCT Precision::PConfusion = 1e-9.
    pub par: f64,
    /// Default approximation tolerance for fitted geometry. OCCT Precision::Approximation = 1e-6.
    pub approx: f64,
}

impl Tol {
    pub const DEFAULT: Tol = Tol { lin: 1e-7, ang: 1e-12, par: 1e-9, approx: 1e-6 };

    /// Accepts only finite, positive, ordered values (par <= lin <= approx).
    pub fn valid(&self) -> bool {
        let ok = |v: f64| v.is_finite() && v > 0.0;
        ok(self.lin) && ok(self.ang) && ok(self.par) && ok(self.approx) && self.par <= self.lin && self.lin <= self.approx
    }
    /// Effective tolerance of an entity whose stored tolerance is `t` (0 = use global).
    #[inline]
    pub fn eff(&self, t: f64) -> f64 {
        if t > self.lin { t } else { self.lin }
    }
    /// Two points coincide within the sum of their effective tolerances.
    #[inline]
    pub fn same_pt(&self, a: V3, ta: f64, b: V3, tb: f64) -> bool {
        dist(a, b) <= self.eff(ta) + self.eff(tb)
    }
    #[inline]
    pub fn zero(&self, x: f64) -> bool {
        abs(x) <= self.lin
    }
    #[inline]
    pub fn zero_ang(&self, x: f64) -> bool {
        abs(x) <= self.ang
    }
    /// Tolerance for one operation: the global model widened by the op's fuzzy value.
    pub fn with_fuzzy(&self, fuzzy: f64) -> Tol {
        if fuzzy > self.lin && fuzzy.is_finite() {
            let k = fuzzy / self.lin;
            Tol { lin: fuzzy, ang: self.ang * k, par: self.par * k, approx: if self.approx > fuzzy { self.approx } else { fuzzy } }
        } else {
            *self
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn model() {
        let t = Tol::DEFAULT;
        assert!(t.valid());
        assert_eq!(t.eff(0.0), 1e-7);
        assert_eq!(t.eff(1e-3), 1e-3);
        assert!(t.same_pt([0.0; 3], 0.0, [1.5e-7, 0.0, 0.0], 0.0));
        assert!(!t.same_pt([0.0; 3], 0.0, [2.5e-7, 0.0, 0.0], 0.0));
        assert!(t.same_pt([0.0; 3], 1e-3, [1e-3, 0.0, 0.0], 0.0));
        let f = t.with_fuzzy(1e-4);
        assert_eq!(f.lin, 1e-4);
        assert!(f.valid());
        assert!(!Tol { lin: -1.0, ..t }.valid());
    }
}
