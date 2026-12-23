//! Blends whose section changes along the edge: fillets by a rolling ball and chamfers
//! between any two faces (a branch pipe's junction, a boss on a curved face, a hole through a
//! curved wall), convex or concave, constant in radius or distances.
//!
//! The ball (radius r) touches both faces: centre c = q1 - s r n1(q1) = q2 - s r n2(q2)
//! with n the faces' outward normals and s = +1 for a convex edge (the ball inside the
//! material), -1 for a concave one. Each section is solved by Newton on the two surfaces'
//! parameters with one more condition: c in the plane normal to the edge, or, at a
//! vertex on a face's seam, the contact point on that seam (so the seam can be cut back).
//! The blend surface interpolates the sections (rational quadratic arcs, exact at the
//! stations) along each edge; stations are doubled until the midway sections are met to
//! within the tolerance (`surface`).
//!
//! A closed chain between two faces is blended in place (`chain`); any other edge gets a tool
//! for a Boolean (`tool`).

use crate::blend::{Blend, EUse};
use crate::err::*;
use crate::eval;
use crate::fit;
use crate::geom::*;
use crate::mass;
use crate::math::*;
use crate::topo::*;
use alloc::vec::Vec;

mod chain;
mod surface;
mod tool;
pub(crate) use chain::blend_chain;
pub(crate) use tool::tool;
use surface::*;

/// Tests: take this path for every fillet whose edges form closed chains between two
/// faces (to check it on edges with exact answers).
pub static FORCE: core::sync::atomic::AtomicBool = core::sync::atomic::AtomicBool::new(false);

const ANYWHERE: [f64; 4] = [-1e9, 1e9, -1e9, 1e9];

/// One side of the edge: the face use and its surface.
#[derive(Clone, Copy)]
struct Side {
    f: S,
    s: u32,
    per: [f64; 2],
}

impl Side {
    /// The surface's point, and the normal away from the material.
    fn point_normal(&self, st: &Store, uv: V2) -> Option<(V3, V3)> {
        let e = eval::surf(&st.g, self.s, uv[0], uv[1]);
        let n = unit(eval::normal(&e), 1e-300)?;
        Some((e.p, if self.f.rev() { scale(n, -1.0) } else { n }))
    }

    /// Parameters moved by whole periods next to a reference.
    fn near(&self, mut uv: V2, reference: V2) -> V2 {
        for j in 0..2 {
            if self.per[j] > 0.0 {
                uv[j] += round((reference[j] - uv[j]) / self.per[j]) * self.per[j];
            }
        }
        uv
    }
}

/// The parameters of a point on each of the two surfaces.
type Params = [V2; 2];

/// Extra condition of a section: c in the plane (p, d), or the contact point of side k on
/// the line through uv0 along m (a seam, in the surface's parameters).
#[derive(Clone, Copy)]
enum Cond {
    Plane(V3, V3),
    Seam(usize, V2, V2),
}

/// How far parameters lie off a line through o along m.
fn off_line(x: V2, o: V2, m: V2) -> f64 {
    (x[0] - o[0]) * m[1] - (x[1] - o[1]) * m[0]
}

#[derive(Clone, Copy)]
struct Section {
    /// the contacts' parameters and points on each side
    x: Params,
    q: [V3; 2],
    /// the ball's centre; for a chamfer the edge's point mirrored in the chord's middle
    c: V3,
}

/// A point of the edge (or of its continuation, where the two surfaces still meet), with the
/// edge's direction there.
#[derive(Clone, Copy)]
struct Spot {
    x: Params,
    p: V3,
    d: V3,
}

/// A blend between two surfaces.
#[derive(Clone, Copy)]
struct Rolling {
    sides: [Side; 2],
    b: Blend,
    /// 1 convex, -1 concave
    s: f64,
    /// makes n1 x n2 run along the edge
    dir: f64,
    /// the scale of tolerances
    size: f64,
}

/// Contacts tried: how far they are from being a section's, the ball's centre, the points.
struct Trial {
    off: [f64; 4],
    c: V3,
    q: [V3; 2],
}

impl Trial {
    fn error(&self) -> f64 {
        sqrt(self.off.iter().map(|v| v * v).sum::<f64>())
    }
}

impl Rolling {
    fn new(st: &Store, faces: &[EUse; 2], b: Blend, convex: bool, size: f64) -> Rolling {
        let sides = faces.map(|u| {
            let s = st.f[u.f.i()].s;
            Side { f: u.f, s, per: eval::periods(&st.g, s) }
        });
        Rolling { sides, b, s: if convex { 1.0 } else { -1.0 }, dir: 1.0, size }
    }

    fn is_fillet(&self) -> bool {
        matches!(self.b, Blend::Fillet(_))
    }

    /// Parameters moved by whole periods next to a reference.
    fn near(&self, x: Params, reference: Params) -> Params {
        [0, 1].map(|k| self.sides[k].near(x[k], reference[k]))
    }

    fn normals(&self, st: &Store, x: Params) -> Option<[V3; 2]> {
        Some([self.sides[0].point_normal(st, x[0])?.1, self.sides[1].point_normal(st, x[1])?.1])
    }

    // -------------------------------------------------------------------- the ball

    fn trial(&self, st: &Store, r: f64, cond: Cond, x: &Params) -> Option<Trial> {
        let (q1, n1) = self.sides[0].point_normal(st, x[0])?;
        let (q2, n2) = self.sides[1].point_normal(st, x[1])?;
        let c1 = madd(q1, n1, -self.s * r);
        let c2 = madd(q2, n2, -self.s * r);
        let g = match cond {
            Cond::Plane(p, d) => dot(sub(c1, p), d),
            Cond::Seam(k, o, m) => off_line(x[k], o, m),
        };
        let d = sub(c1, c2);
        Some(Trial { off: [d[0], d[1], d[2], g], c: scale(add(c1, c2), 0.5), q: [q1, q2] })
    }

    /// The section of a ball of radius r, by damped Newton steps from x.
    fn ball(&self, st: &Store, r: f64, cond: Cond, mut x: Params) -> Option<Section> {
        let mut now = self.trial(st, r, cond, &x)?;
        for _ in 0..60 {
            if now.error() <= 1e-12 * self.size {
                break;
            }
            let mut j = [[0.0; 4]; 4];
            for k in 0..4 {
                let h = 1e-7 * (1.0 + abs(x[k / 2][k % 2]));
                let moved = |by: f64| {
                    let mut y = x;
                    y[k / 2][k % 2] += by;
                    self.trial(st, r, cond, &y)
                };
                let (fp, fm) = (moved(h)?.off, moved(-h)?.off);
                for i in 0..4 {
                    j[i][k] = (fp[i] - fm[i]) / (2.0 * h);
                }
            }
            let step = solve4(&mut j, &mut now.off.map(|v| -v))?;
            let better = |halvings: i32| {
                let lam = 1.0 / (1u32 << halvings) as f64;
                let y = [[x[0][0] + lam * step[0], x[0][1] + lam * step[1]], [x[1][0] + lam * step[2], x[1][1] + lam * step[3]]];
                self.trial(st, r, cond, &y).filter(|t| t.error() < now.error()).map(|t| (y, t))
            };
            let Some(next) = (0..12).find_map(better) else { break };
            (x, now) = next;
        }
        (now.error() <= 1e-9 * self.size).then_some(Section { x, c: now.c, q: now.q })
    }

    /// A first guess of a ball's section at a point of the edge, from the tangent planes
    /// there.
    fn guess(&self, st: &Store, r: f64, a: &Spot) -> Option<Params> {
        let n = self.normals(st, a.x)?;
        let row = |v: V3| [v[0], v[1], v[2], 0.0];
        let w = solve4(&mut [row(n[0]), row(n[1]), row(a.d), [0.0, 0.0, 0.0, 1.0]], &mut [-self.s * r, -self.s * r, 0.0, 0.0])?;
        let c = add(a.p, [w[0], w[1], w[2]]);
        let foot = |k: usize| {
            let (u, v, _) = eval::invert(&st.g, self.sides[k].s, madd(c, n[k], self.s * r), Some(a.x[k]), ANYWHERE);
            [u, v]
        };
        Some(self.near([foot(0), foot(1)], a.x))
    }

    // ------------------------------------------------------------------ along the edge

    /// The two surfaces' common point in the plane through p normal to d.
    fn spot(&self, st: &Store, p: V3, d: V3, x: Params) -> Option<Spot> {
        let q = Rolling { s: 1.0, ..*self }.ball(st, 0.0, Cond::Plane(p, d), x)?;
        let [n1, n2] = self.normals(st, q.x)?;
        Some(Spot { x: self.near(q.x, x), p: q.c, d: scale(unit(cross(n1, n2), 1e-6)?, self.dir) })
    }

    /// On along the edge by h (one Runge-Kutta step, set back on both surfaces).
    fn on(&self, st: &Store, a: Spot, h: f64) -> Option<Spot> {
        let b = self.spot(st, madd(a.p, a.d, 0.5 * h), a.d, a.x)?;
        let c = self.spot(st, madd(a.p, b.d, 0.5 * h), b.d, b.x)?;
        let e = self.spot(st, madd(a.p, c.d, h), c.d, c.x)?;
        let k = add(add(a.d, scale(add(b.d, c.d), 2.0)), e.d);
        self.spot(st, madd(a.p, k, h / 6.0), e.d, e.x)
    }

    fn walk(&self, st: &Store, mut a: Spot, l: f64, n: usize) -> Option<Spot> {
        for _ in 0..n {
            a = self.on(st, a, l / n as f64)?;
        }
        Some(a)
    }

    /// The point of side k in the normal plane at a for which g is nil, from q0.
    fn foot(&self, st: &Store, k: usize, a: &Spot, q0: V3, g: &dyn Fn(V3) -> f64) -> Option<(V2, V3)> {
        let sf = self.sides[k].s;
        let (u, v, _) = eval::invert(&st.g, sf, q0, Some(a.x[k]), ANYWHERE);
        let mut x = [u, v];
        for _ in 0..40 {
            let e = eval::surf(&st.g, sf, x[0], x[1]);
            let f = [dot(sub(e.p, a.p), a.d), g(e.p)];
            let h = 1e-6 * self.size;
            let gr = [0, 1, 2].map(|i| {
                let mut w = [0.0; 3];
                w[i] = h;
                (g(add(e.p, w)) - g(sub(e.p, w))) / (2.0 * h)
            });
            let (a11, a12, a21, a22) = (dot(e.su, a.d), dot(e.sv, a.d), dot(e.su, gr), dot(e.sv, gr));
            let det = a11 * a22 - a12 * a21;
            if abs(det) < 1e-300 {
                return None;
            }
            let dx = [-(a22 * f[0] - a12 * f[1]) / det, -(a11 * f[1] - a21 * f[0]) / det];
            x = [x[0] + dx[0], x[1] + dx[1]];
            if len(madd(scale(e.su, dx[0]), e.sv, dx[1])) <= 1e-13 * self.size {
                let q = eval::point(&st.g, sf, x[0], x[1]);
                return (abs(g(q)) <= 1e-9 * self.size).then_some((x, q));
            }
        }
        None
    }

    /// The blend's section at a point of the edge.
    fn at(&self, st: &Store, a: &Spot) -> Option<Section> {
        let far = match self.b {
            Blend::Fillet(r) => {
                let q = self.ball(st, r, Cond::Plane(a.p, a.d), self.guess(st, r, a)?)?;
                return Some(Section { x: self.near(q.x, a.x), ..q });
            }
            Blend::Chamfer(d1, d2) => [d1, d2],
            Blend::ChamferAngle(d, _) => [d, d],
        };
        // the directions into the two faces
        let n = self.normals(st, a.x)?;
        let into = |k: usize| {
            let w = scale(n[1 - k], -self.s);
            unit(sub(w, scale(n[k], dot(w, n[k]))), 1e-300)
        };
        let (i1, i2) = (into(0)?, into(1)?);
        let (y1, q1) = self.foot(st, 0, a, madd(a.p, i1, far[0]), &|q| dist(q, a.p) - far[0])?;
        let (y2, q2) = if let Blend::ChamferAngle(d, t) = self.b {
            // on the line from the first contact at the angle to the first face
            let back = unit(sub(a.p, q1), 1e-300)?;
            let up = unit(sub(scale(n[0], -self.s), scale(back, -self.s * dot(n[0], back))), 1e-300)?;
            let m = sub(scale(up, cos(t)), scale(back, sin(t)));
            let l = d * sin(t) / sin(PI - t - acos(dot(i1, i2).clamp(-1.0, 1.0)));
            self.foot(st, 1, a, madd(a.p, i2, l), &|q| dot(sub(q, q1), m))?
        } else {
            self.foot(st, 1, a, madd(a.p, i2, far[1]), &|q| dist(q, a.p) - far[1])?
        };
        Some(Section { x: self.near([y1, y2], a.x), c: sub(add(q1, q2), a.p), q: [q1, q2] })
    }
}

/// Solves four linear equations (by elimination, the rows changed on the way).
fn solve4(a: &mut [[f64; 4]; 4], b: &mut [f64; 4]) -> Option<[f64; 4]> {
    for i in 0..4 {
        let p = (i..4).max_by(|&x, &y| abs(a[x][i]).partial_cmp(&abs(a[y][i])).unwrap_or(core::cmp::Ordering::Equal))?;
        if abs(a[p][i]) < 1e-300 {
            return None;
        }
        a.swap(i, p);
        b.swap(i, p);
        for j in i + 1..4 {
            let f = a[j][i] / a[i][i];
            for k in i..4 {
                a[j][k] -= f * a[i][k];
            }
            b[j] -= f * b[i];
        }
    }
    let mut x = [0.0; 4];
    for i in (0..4).rev() {
        let mut v = b[i];
        for k in i + 1..4 {
            v -= a[i][k] * x[k];
        }
        x[i] = v / a[i][i];
    }
    Some(x)
}

/// The parameters of an edge's point on both faces.
fn params_on(st: &Store, faces: &[EUse; 2], e: S, t: f64) -> Option<Params> {
    let of = |u: &EUse| {
        let pc = st.pcurve(e, st.f[u.f.i()].s)?;
        Some(eval::curve2_pt(&st.g, used_pcurve(u, pc), t))
    };
    Some([of(&faces[0])?, of(&faces[1])?])
}

/// The pcurve an edge has as a face uses it (a seam has two).
fn used_pcurve(u: &EUse, pc: [u32; 2]) -> u32 {
    if u.rev && pc[1] != NONE { pc[1] } else { pc[0] }
}
