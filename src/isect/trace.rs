//! Surfaces' intersections followed point by point: the contour G(u, v) = F_q(S_p(u, v)) = 0
//! over a parameter box of p, F_q the signed distance from q. Seeds come from sign changes on
//! a grid and from points known to lie on both; from each, the contour is walked both ways
//! (predictor and corrector), and a curve fitted through its points.

use super::*;
use core::cell::Cell;

struct Tracer<'g> {
    g: &'g Geo,
    p: u32,
    q: u32,
    /// the parameter box, and p's periods
    b: [f64; 4],
    per: V2,
    /// the seed grid: how many cells each way, and their size
    cells: [usize; 2],
    cell: V2,
    tol: f64,
    /// the 3D box, and the longest step in it
    b3: Box3,
    longest: f64,
    /// parameters on q of the last point looked at (projections start from there)
    hint: Cell<Option<V2>>,
}

/// G at a point, its gradient, and p's surface there.
struct Local {
    f: f64,
    grad: V2,
    e: eval::SD,
}

impl Local {
    /// The contour's direction in 3D and in (u, v), with the gradient on its right
    /// (`way` 1) or left (-1).
    fn along(&self, way: f64) -> Option<(V3, V2)> {
        let l = sqrt(self.grad[0] * self.grad[0] + self.grad[1] * self.grad[1]);
        if l < 1e-300 {
            return None;
        }
        let uv = [-self.grad[1] / l * way, self.grad[0] / l * way];
        Some((add(scale(self.e.su, uv[0]), scale(self.e.sv, uv[1])), uv))
    }
}

/// Where a contour starts: how near (in cells) a branch must pass to have come through it.
struct Seed {
    x: V2,
    reach: f64,
}

/// The intersection of p over box b with q, within the 3D box b3. `known`: points on both.
pub(super) fn trace(g: &mut Geo, p: u32, b: [f64; 4], q: u32, b3: &[f64; 6], tol: f64, known: &[V3]) -> R<Ss> {
    let Some(b) = clipped(g, p, b, b3) else { return Ok(Ss::Curves(Vec::new())) };
    let mut out: Vec<Branch> = Vec::new();
    for (points, closed) in Tracer::new(g, p, b, q, b3, tol).contours(known, b3) {
        let points: Vec<V3> = distinct(points.iter().map(|x| eval::point(g, p, x[0], x[1])));
        if points.len() < 2 || misses_box(&points, b3, known, tol) {
            continue;
        }
        let (c, t) = fit_refined(g, p, q, points, tol)?;
        let new = Branch { c, t, closed, tangent: false };
        // the same curve traced again (from a seed the first trace's chords passed too far
        // from to claim): a branch lying on one already kept is dropped, and one that the new
        // branch covers is replaced by it
        let lies_on = |a: &Branch, b: &Branch| {
            (1..8).all(|k| {
                let x = eval::curve_pt(g, a.c, a.t[0] + (a.t[1] - a.t[0]) * k as f64 / 8.0);
                eval::project_curve(g, b.c, b.t[0], b.t[1], x).1 <= 10.0 * tol
            })
        };
        if !out.iter().any(|o| lies_on(&new, o)) {
            out.retain(|o| !lies_on(o, &new));
            out.push(new);
        }
    }
    Ok(Ss::Curves(out))
}

/// The part of p's parameter box that maps into the 3D box, where only q can meet it: the
/// non-periodic directions clipped, for surfaces whose parameter box is a true bound. With a
/// margin, as the callers' boxes have: a branch must not end right at a face boundary, where
/// the edge hits put vertices of their own. None if nothing is left.
fn clipped(g: &Geo, p: u32, mut b: [f64; 4], b3: &[f64; 6]) -> Option<[f64; 4]> {
    if !matches!(g.surfs[p as usize], Surf::Plane { .. } | Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Extrusion { .. }) {
        return Some(b);
    }
    let per = eval::periods(g, p);
    let m = 0.02 * dist([b3[0], b3[1], b3[2]], [b3[3], b3[4], b3[5]]) + 1e-9;
    let there = param_box(g, p, &[b3[0] - m, b3[1] - m, b3[2] - m, b3[3] + m, b3[4] + m, b3[5] + m]);
    for k in (0..2).filter(|&k| per[k] == 0.0) {
        let m = 1e-9 * (1.0 + abs(there[2 * k]) + abs(there[2 * k + 1]));
        b[2 * k] = max(b[2 * k], there[2 * k] - m);
        b[2 * k + 1] = min(b[2 * k + 1], there[2 * k + 1] + m);
        if b[2 * k + 1] < b[2 * k] {
            return None;
        }
    }
    Some(b)
}

/// Points less those that repeat the one before.
fn distinct(points: impl Iterator<Item = V3>) -> Vec<V3> {
    let mut out: Vec<V3> = Vec::new();
    for x in points {
        if out.last().map_or(true, |l| dist(x, *l) > 1e-9 * (1.0 + len(x))) {
            out.push(x);
        }
    }
    out
}

/// Whether a contour lies outside the box: no point in it, and no pair of known points (edge
/// crossings of these faces) on its chords, as long steps can pass a corner of the box between
/// points. (In and out: two distinct known points; one alone may be a mere touch.)
fn misses_box(points: &[V3], b3: &[f64; 6], known: &[V3], tol: f64) -> bool {
    let inside = |x: &V3| (0..3).all(|k| x[k] >= b3[k] - tol && x[k] <= b3[k + 3] + tol);
    if points.iter().any(inside) {
        return false;
    }
    let on_chord = |x: V3| {
        points.windows(2).any(|w| {
            let d = sub(w[1], w[0]);
            dist(madd(w[0], d, foot(x, w[0], w[1])), x) <= 10.0 * tol + 0.01 * len(d)
        })
    };
    let on: Vec<V3> = known.iter().copied().filter(|x| on_chord(*x)).collect();
    !on.iter().any(|x| on.iter().any(|y| dist(*x, *y) > 100.0 * tol))
}

/// How far along segment ab (0 to 1) the point nearest x is.
fn foot(x: V3, a: V3, b: V3) -> f64 {
    let d = sub(b, a);
    let l2 = dot(d, d);
    if l2 > 1e-300 { (dot(sub(x, a), d) / l2).clamp(0.0, 1.0) } else { 0.0 }
}

impl<'g> Tracer<'g> {
    fn new(g: &'g Geo, p: u32, b: [f64; 4], q: u32, b3: &[f64; 6], tol: f64) -> Self {
        let longest = (0.25 * dist([b3[0], b3[1], b3[2]], [b3[3], b3[4], b3[5]])).max(1e-9);
        let steps = crate::mass::steps(g, p);
        let size = [b[1] - b[0], b[3] - b[2]];
        let cells = [0, 1].map(|k| (ceil(size[k] / (0.5 * steps[k])) as usize).clamp(8, 64));
        let cell = [0, 1].map(|k| size[k] / cells[k] as f64);
        Tracer { g, p, q, b, per: eval::periods(g, p), cells, cell, tol, b3: *b3, longest, hint: Cell::new(None) }
    }

    /// The longest step from a point: in the 3D box a quarter of its size (a nearly straight
    /// curve must still leave points inside a box it crosses), away from it never so long that
    /// the box could be passed over.
    fn reach(&self, x: V3) -> f64 {
        self.longest + 0.5 * box_dist(&self.b3, x)
    }

    fn at(&self, x: V2) -> Local {
        let e = eval::surf(self.g, self.p, x[0], x[1]);
        let (f, n) = self.from_q(e.p);
        Local { f, grad: [dot(n, e.su), dot(n, e.sv)], e }
    }

    /// Distance of a point from q, and its gradient.
    fn from_q(&self, x: V3) -> (f64, V3) {
        let mut hint = self.hint.get();
        let out = fval(self.g, self.q, x, &mut hint);
        self.hint.set(hint);
        out
    }

    fn point(&self, x: V2) -> V3 {
        eval::point(self.g, self.p, x[0], x[1])
    }

    fn in_box(&self, x: V2) -> bool {
        (0..2).all(|k| self.per[k] > 0.0 || (x[k] >= self.b[2 * k] - 1e-12 && x[k] <= self.b[2 * k + 1] + 1e-12))
    }

    /// Distance between two parameter points in grid cells, across periods.
    fn cells_apart(&self, a: V2, b: V2) -> f64 {
        let d = [0, 1].map(|k| {
            let d = a[k] - b[k];
            (if self.per[k] > 0.0 { d - self.per[k] * round(d / self.per[k]) } else { d }) / self.cell[k]
        });
        sqrt(d[0] * d[0] + d[1] * d[1])
    }

    /// Distance of a parameter point from a segment in grid cells, across periods.
    fn cells_from(&self, x: V2, a: V2, b: V2) -> f64 {
        let shift = |k: usize| if self.per[k] > 0.0 { self.per[k] * round((x[k] - a[k]) / self.per[k]) } else { 0.0 };
        let shift = [shift(0), shift(1)];
        let flat = |y: V2, by: V2| [(y[0] + by[0]) / self.cell[0], (y[1] + by[1]) / self.cell[1], 0.0];
        let (x, a, b) = (flat(x, [0.0; 2]), flat(a, shift), flat(b, shift));
        dist(madd(a, sub(b, a), foot(x, a, b)), x)
    }

    // ------------------------------------------------------------------------- seeds

    fn seeds(&self, known: &[V3], b3: &[f64; 6]) -> Vec<Seed> {
        // known points only start a branch the grid's seeds did not reach (a known point can
        // be a special one, e.g. on a tangency), and count as reached only by a branch that
        // passes through them (they may start one next to it, smaller than a grid cell)
        let known: Vec<V2> = known.iter().filter_map(|x| self.crossing_at(*x)).collect();
        let size = [0, 1].map(|k| self.b[2 * k + 1] - self.b[2 * k]);
        let mut seeds = self.on_grid(self.cells);
        // a closed contour can be as small as q's own size (a radial hole of radius r cuts a
        // loop about 2r across): a second, finer grid (cells of at most half that size in 3D)
        // adds seeds for contours the first one misses; seeds on curves already traced from
        // the first grid's seeds are used up by those branches, so its results stand
        let smallest = feature(self.g, self.q, b3);
        if smallest < f64::INFINITY {
            let mut speed = [0.0f64; 2];
            for i in 0..9 {
                let e = eval::surf(self.g, self.p, self.b[0] + 0.5 * size[0] * (i / 3) as f64, self.b[2] + 0.5 * size[1] * (i % 3) as f64);
                speed = [speed[0].max(len(e.su)), speed[1].max(len(e.sv))];
            }
            let fine = [0, 1].map(|k| self.cells[k].max((ceil(size[k] * speed[k] / (0.5 * smallest)) as usize).min(256)));
            if fine != self.cells {
                seeds.extend(self.on_grid(fine));
            }
        }
        let of = |reach: f64| move |x: V2| Seed { x, reach };
        seeds.into_iter().map(of(0.75)).chain(known.into_iter().map(of(0.05))).collect()
    }

    /// The parameters of a point on both surfaces, if they cross there (a tangential contact
    /// is no place to start from).
    fn crossing_at(&self, x: V3) -> Option<V2> {
        let (u, v, d) = eval::invert(self.g, self.p, x, None, self.b);
        if d > 100.0 * self.tol {
            return None;
        }
        let e = eval::surf(self.g, self.p, u, v);
        let n = unit(cross(e.su, e.sv), 1e-300)?;
        let m = unit(self.from_q(e.p).1, 1e-300)?;
        (len(cross(n, m)) > 1e-4).then_some([u, v])
    }

    /// Sign changes along the lines of a grid, refined by bisection.
    fn on_grid(&self, n: [usize; 2]) -> Vec<V2> {
        let h = [(self.b[1] - self.b[0]) / n[0] as f64, (self.b[3] - self.b[2]) / n[1] as f64];
        let place = |i: f64, j: f64| [self.b[0] + h[0] * i, self.b[2] + h[1] * j];
        let mut grid: Vec<f64> = Vec::with_capacity((n[0] + 1) * (n[1] + 1));
        for i in 0..n[0] + 1 {
            for j in 0..n[1] + 1 {
                grid.push(self.at(place(i as f64, j as f64)).f);
            }
        }
        let mut out: Vec<V2> = Vec::new();
        // (within the tolerance everywhere: one surface, no curve)
        if grid.iter().all(|f| abs(*f) <= self.tol) {
            return out;
        }
        let nothing = |f: f64| abs(f) <= 1e-2 * self.tol;
        for i in 0..n[0] + 1 {
            for j in 0..n[1] + 1 {
                for (di, dj) in [(1, 0), (0, 1)] {
                    if i + di > n[0] || j + dj > n[1] {
                        continue;
                    }
                    let f = grid[i * (n[1] + 1) + j];
                    let next = grid[(i + di) * (n[1] + 1) + j + dj];
                    if f * next >= 0.0 {
                        continue;
                    }
                    // both next to nothing, and beside them as well: the surfaces run together
                    // here, and which side p is on is a matter of rounding
                    let beside = |k: usize, l: usize| [(k + dj, l + di), (k.wrapping_sub(dj), l.wrapping_sub(di))].iter().any(|&(k, l)| k <= n[0] && l <= n[1] && nothing(grid[k * (n[1] + 1) + l]));
                    if nothing(f) && nothing(next) && (beside(i, j) || beside(i + di, j + dj)) {
                        continue;
                    }
                    let on = |t: f64| place(i as f64 + di as f64 * t, j as f64 + dj as f64 * t);
                    let (mut a, mut b) = (0.0, 1.0);
                    for _ in 0..50 {
                        let m = 0.5 * (a + b);
                        if self.at(on(m)).f * f > 0.0 { a = m } else { b = m }
                    }
                    let x = on(0.5 * (a + b));
                    if abs(self.at(x).f) <= 1e3 * self.tol {
                        out.push(x);
                    }
                }
            }
        }
        out
    }

    // ----------------------------------------------------------------------- walking

    /// Every contour as parameter points, with whether it is closed.
    fn contours(&self, known: &[V3], b3: &[f64; 6]) -> Vec<(Vec<V2>, bool)> {
        let seeds = self.seeds(known, b3);
        let mut used = alloc::vec![false; seeds.len()];
        let mut out = Vec::new();
        for i in 0..seeds.len() {
            if used[i] {
                continue;
            }
            used[i] = true;
            let (mut points, mut closed) = self.walk(seeds[i].x, 1.0);
            if !closed {
                // (one way can end at a tangential contact and the other come all the way round)
                let (mut back, round) = self.walk(seeds[i].x, -1.0);
                if !round {
                    back.reverse();
                    back.extend(&points[1..]);
                }
                (points, closed) = (back, round);
            }
            // the seeds this contour passes (by its segments: steps grow to many cells)
            for (k, s) in seeds.iter().enumerate() {
                used[k] = used[k] || points.iter().any(|x| self.cells_apart(*x, s.x) < s.reach) || points.windows(2).any(|w| self.cells_from(s.x, w[0], w[1]) < s.reach);
            }
            if points.len() >= 2 {
                out.push((points, closed));
            }
        }
        out
    }

    /// The contour from a seed one way: to the box's border, to a tangential contact, or back
    /// to the seed (closed).
    fn walk(&self, seed: V2, mut way: f64) -> (Vec<V2>, bool) {
        let start = eval::surf(self.g, self.p, seed[0], seed[1]);
        let mut step = 0.25 * (self.cell[0] * len(start.su)).max(self.cell[1] * len(start.sv)).max(1e-9);
        let mut points = alloc::vec![seed];
        let mut before: Option<V3> = None;
        let mut first = [0.0; 3];
        let mut x = seed;
        for i in 0..20000 {
            // a step far below the tolerance no longer follows a curve (points that close are
            // one point): the surfaces only touch here, and the walk ends
            if step < 1e-3 * self.tol {
                break;
            }
            let here = self.at(x);
            let Some((mut t, _)) = here.along(way) else { break };
            if before.is_some_and(|b| dot(b, t) < 0.0) {
                way = -way;
                t = scale(t, -1.0);
            }
            let Some(y) = self.next(x, &here, way, &mut step) else { break };
            before = Some(t);
            if i == 0 {
                first = t;
            }
            let (px, py) = (here.e.p, self.point(y));
            // a tangential contact on the way (the two surfaces' normals parallel, G and its
            // gradient both zero there: arms of the curve cross): the walk ends exactly on
            // it, as the arms through it are contours of their own
            if let Some(c) = self.touch_near(y) {
                let pc = self.point(c);
                if dot(sub(pc, px), t) > 0.0 && dist(pc, py) <= 2.0 * step && self.in_box(c) {
                    points.push(c);
                    break;
                }
            }
            if !self.in_box(y) {
                points.push(self.at_border(x, y));
                break;
            }
            // back at the seed, going on as at the start. The step, not only its end, is
            // tested: steps grow up to a quarter of the box, and one can pass the seed with
            // neither end near it. (A seed behind the step is one being left, not passed.)
            let f = foot(start.p, px, py);
            if i > 3 && f > 0.0 && dot(t, first) > 0.0 {
                let passing = [x[0] + (y[0] - x[0]) * f, x[1] + (y[1] - x[1]) * f];
                if self.cells_apart(passing, seed) < 0.5 && dist(madd(px, sub(py, px), f), start.p) < 1.5 * step {
                    points.push([0, 1].map(|k| if self.per[k] > 0.0 { seed[k] + self.per[k] * round((y[k] - seed[k]) / self.per[k]) } else { seed[k] }));
                    return (points, true);
                }
            }
            // runaway in a periodic direction beyond one extra period
            if (0..2).any(|k| self.per[k] > 0.0 && abs(y[k] - seed[k]) > 2.0 * self.per[k]) {
                break;
            }
            points.push(y);
            x = y;
        }
        (points, false)
    }

    /// The next point of the contour from x: a step along the tangent, set back on it; halved
    /// until the turn is small, and longer the next time if it was very small.
    fn next(&self, x: V2, here: &Local, way: f64, step: &mut f64) -> Option<V2> {
        let (t, uv) = here.along(way)?;
        let speed = len(t);
        if speed < 1e-300 {
            return None;
        }
        for _ in 0..30 {
            let s = *step / speed;
            let mut y = [x[0] + uv[0] * s, x[1] + uv[1] * s];
            for _ in 0..12 {
                let l = self.at(y);
                let n2 = l.grad[0] * l.grad[0] + l.grad[1] * l.grad[1];
                if n2 < 1e-300 {
                    break;
                }
                y = [y[0] - l.f * l.grad[0] / n2, y[1] - l.f * l.grad[1] / n2];
                if abs(l.f) < 1e-14 * (1.0 + len(here.e.p)) {
                    break;
                }
            }
            let there = self.at(y);
            let turn = there.along(way).map_or(f64::NAN, |(u, _)| dot(unit(t, 1e-300).unwrap_or(t), unit(u, 1e-300).unwrap_or(u)));
            if turn > 0.99985 && dist(there.e.p, here.e.p) < 2.0 * *step {
                *step = min(if turn > 0.999_99 { *step * 1.5 } else { *step }, self.reach(there.e.p));
                return Some(y);
            }
            *step *= 0.5;
        }
        None
    }

    /// The tangential contact next to a point where the normals are within about 11 degrees:
    /// Newton on grad G = 0, if it converges onto the contour (G = 0 there).
    fn touch_near(&self, x: V2) -> Option<V2> {
        let mut now = self.at(x);
        let n = unit(cross(now.e.su, now.e.sv), 1e-300)?;
        let (_, m) = self.from_q(now.e.p);
        if len(cross(n, m)) > 0.2 * len(m) {
            return None;
        }
        let k = [1e-6 * self.cell[0], 1e-6 * self.cell[1]];
        let mut y = x;
        for _ in 0..30 {
            let slope = |a: V2, b: V2, k: f64| {
                let (a, b) = (self.at(a).grad, self.at(b).grad);
                [(a[0] - b[0]) / (2.0 * k), (a[1] - b[1]) / (2.0 * k)]
            };
            let hu = slope([y[0] + k[0], y[1]], [y[0] - k[0], y[1]], k[0]);
            let hv = slope([y[0], y[1] + k[1]], [y[0], y[1] - k[1]], k[1]);
            let det = hu[0] * hv[1] - hv[0] * hu[1];
            if abs(det) < 1e-300 {
                return None;
            }
            // solve [hu hv] s = -grad
            let g = now.grad;
            let s = [-(g[0] * hv[1] - g[1] * hv[0]) / det, -(hu[0] * g[1] - hu[1] * g[0]) / det];
            y = [y[0] + s[0], y[1] + s[1]];
            if (0..2).any(|k| abs(s[k]) > 4.0 * self.cell[k]) {
                return None;
            }
            now = self.at(y);
            if (0..2).all(|k| abs(s[k]) <= 1e-13 * (1.0 + abs(y[k]))) {
                return (abs(now.f) <= 10.0 * self.tol).then_some(y);
            }
        }
        None
    }

    /// Where a step from x, inside the box, to y, outside it, passes the border: exactly on
    /// the contour there if that can be found.
    fn at_border(&self, x: V2, y: V2) -> V2 {
        let (mut a, mut c) = (x, y);
        for _ in 0..40 {
            let m = [0.5 * (a[0] + c[0]), 0.5 * (a[1] + c[1])];
            if self.in_box(m) { a = m } else { c = m }
        }
        let side = (0..2).filter(|&k| self.per[k] == 0.0).find_map(|k| {
            let (lo, hi) = (self.b[2 * k], self.b[2 * k + 1]);
            if c[k] < lo { Some((k, lo)) } else if c[k] > hi { Some((k, hi)) } else { None }
        });
        let Some((k, border)) = side else { return a };
        let mut z = a;
        z[k] = border;
        // (as near as the numbers allow: the steps never quite vanish, so what counts is
        // whether the point ends up on the contour)
        for _ in 0..30 {
            let l = self.at(z);
            let slope = l.grad[1 - k];
            if abs(slope) < 1e-300 {
                break;
            }
            let step = l.f / slope;
            z[1 - k] -= step;
            if abs(step) <= 1e-15 * (1.0 + abs(z[1 - k])) {
                break;
            }
        }
        if abs(self.at(z).f) <= 1e-3 * self.tol && self.in_box(z) && self.cells_apart(z, a) < 0.5 { z } else { a }
    }
}
