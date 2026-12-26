//! The integrals over one face (`Acc`): area, volume, first and second moments.
//!
//! By Green's theorem the integral over the face's (u, v) region is one along its boundary, of
//! an inner integral from a reference line to the boundary point (`strip`). The inner integral
//! has a closed form on surfaces of revolution (`Turn`), and is a Gauss sum elsewhere. A whole
//! B-spline patch needs no boundary: its knot cells are summed (`Patch`).

use super::*;

struct Region<'a> {
    g: &'a Geo,
    s: u32,
    /// the face's sense
    sign: f64,
    /// the point moments are taken about
    origin: V3,
    sum: &'a mut Acc,
    /// one coarse Gauss rule per boundary use (enough for the sign of a volume)
    fast: bool,
    /// the 4-point rule will do
    low: bool,
    steps: [f64; 2],
    knots: [Vec<f64>; 2],
    /// the inner integral runs along u (0) or v (1), from this value
    along: usize,
    from: f64,
    turn: Option<Turn>,
}

/// Accumulate one face (with its orientation) into `sum`. `fast` uses one coarse
/// Gauss rule per boundary use (enough for the sign of a volume).
pub fn face(st: &Store, f: S, origin: V3, sum: &mut Acc, fast: bool) -> R<()> {
    let (g, s) = (&st.g, st.f[f.i()].s);
    let uses = uses(st, f)?;
    let sign = if f.rev() { -1.0 } else { 1.0 };
    let surface = &g.surfs[s as usize];
    if !fast && st.kids(f.fwd()).len() == 1 {
        if let Some(patch) = Patch::whole(g, s, &uses, sign, origin) {
            patch.sum(sum);
            return Ok(());
        }
    }
    let knots = match surface {
        Surf::Nurbs(h) => [knots_of(g, h, 0), knots_of(g, h, 1)],
        _ => [Vec::new(), Vec::new()],
    };
    // along u, or on a B-spline v where v has fewer knot spans (by Green's theorem either way;
    // each boundary point then costs the short direction's spans, not the long one's)
    let spans = |k: &[f64]| k.windows(2).filter(|x| x[1] > x[0]).count();
    let along = (!fast && spans(&knots[1]) < spans(&knots[0])) as usize;
    // (a face of a closed B-spline can lie a turn off its domain, and its joints with it)
    let period = eval::periods(g, s);
    let knots = [0, 1].map(|k| {
        let turns: &[f64] = if period[k] > 0.0 { &[-1.0, 0.0, 1.0] } else { &[0.0] };
        turns.iter().flat_map(|n| knots[k].iter().map(move |x| x + n * period[k])).collect::<Vec<f64>>()
    });
    let turn = matches!(surface, Surf::Cyl { .. } | Surf::Cone { .. } | Surf::Sphere { .. } | Surf::Torus { .. } | Surf::Revolution { .. });
    let first = uses.first().map_or(0.0, |u| eval::curve2_pt(g, u.c2, u.t0)[along]);
    // integrands on a plane are polynomials of degree <= 4 per direction: along a line pcurve
    // the 4-point rule is exact (a conic's are trigonometric: not)
    let low = fast || matches!(surface, Surf::Plane { .. });
    let mut r = Region { g, s, sign, origin, sum, fast, low, steps: steps(g, s), knots, along, from: first, turn: turn.then(|| Turn::new(first)) };
    for (i, u) in uses.iter().enumerate() {
        r.boundary(u);
        if !fast {
            let next = uses[i + 1..].iter().chain(&uses).find(|x| x.wire == u.wire).unwrap_or(u);
            r.gap(u, next);
        }
    }
    Ok(())
}

fn knots_of(g: &Geo, h: &crate::geom::Nurbs, k: usize) -> Vec<f64> {
    let (o, n) = if k == 0 { h.knots_u() } else { h.knots_v() };
    g.reals[o..o + n].to_vec()
}

impl Region<'_> {
    // -------------------------------------------------------------------- the boundary

    /// The boundary along one use of an edge.
    fn boundary(&mut self, u: &Use) {
        let n = if self.fast { nseg(self.g, u, self.steps).min(2) } else { nseg(self.g, u, self.steps) };
        let whole = u.t1 - u.t0;
        let low = (self.low && matches!(self.g.curves2[u.c2 as usize], Curve2::Line { .. })) || (self.along == 0 && self.finely_split(u));
        for b in self.breaks(u).windows(2) {
            let piece = b[1] - b[0];
            if abs(piece) <= 1e-15 * (1.0 + abs(whole)) {
                continue;
            }
            let parts = (ceil(n as f64 * piece / whole) as usize).max(1);
            let dt = piece / parts as f64;
            for k in 0..parts {
                let a = b[0] + dt * k as f64;
                gauss_n(a, a + dt, low, &mut |t, w| {
                    let [p, d, _] = eval::curve2(self.g, u.c2, t);
                    self.strip(p, d, w);
                });
            }
        }
    }

    /// Whether a fitted pcurve has many spans (four or more per the step the surface needs):
    /// they resolve its curve to the fit's accuracy, and the integrand over one is a smooth
    /// function that 4 Gauss points take to rounding, as 8 would. (Not along v: the inner
    /// integral spans the face across, and the outer integrand is not such a function.)
    fn finely_split(&self, u: &Use) -> bool {
        let Curve2::Nurbs(h) = &self.g.curves2[u.c2 as usize] else { return false };
        let whole = abs(u.t1 - u.t0);
        let d = self.g.domain(h, 0);
        whole / (d[1] - d[0]) * (h.n[0] - h.deg[0] as u32) as f64 >= 4.0 * (whole / SEG).max(1.0)
    }

    /// Where the boundary is cut, so that no Gauss segment straddles a joint of lower
    /// continuity: the pcurve's knots, and where it crosses the surface's.
    fn breaks(&self, u: &Use) -> Vec<f64> {
        let mut out = alloc::vec![u.t0, u.t1];
        let (lo, hi) = (u.t0.min(u.t1), u.t0.max(u.t1));
        if !self.fast {
            let samples = match &self.g.curves2[u.c2 as usize] {
                Curve2::Line { o, d } => {
                    for k in (0..2).filter(|&k| d[k] != 0.0) {
                        out.extend(self.knots[k].iter().map(|x| (x - o[k]) / d[k]));
                    }
                    0
                }
                Curve2::Nurbs(h) => {
                    let (o, n) = h.knots_u();
                    out.extend_from_slice(&self.g.reals[o..o + n]);
                    4 * h.n[0] as usize
                }
                _ => 32,
            };
            if samples > 0 {
                for k in (0..2).filter(|&k| self.knots[k].len() > 2) {
                    self.knot_crossings(u.c2, k, [lo, hi], samples.max(16), &mut out);
                }
            }
        }
        out.retain(|t| *t >= lo && *t <= hi);
        sort_f(&mut out);
        if u.t1 < u.t0 {
            out.reverse();
        }
        out
    }

    /// Where a curved pcurve crosses the surface's inner knots in direction k: found between
    /// samples and bisected.
    fn knot_crossings(&self, c2: u32, k: usize, range: [f64; 2], samples: usize, out: &mut Vec<f64>) {
        let inner = &self.knots[k][1..self.knots[k].len() - 1];
        let at = |t: f64| eval::curve2_pt(self.g, c2, t)[k];
        let mut before = (range[0], at(range[0]));
        for i in 1..samples + 1 {
            let t = range[0] + (range[1] - range[0]) * i as f64 / samples as f64;
            let x = at(t);
            for &knot in inner.iter().filter(|q| **q > before.1.min(x) && **q < before.1.max(x)) {
                let (mut a, mut b) = (before.0, t);
                for _ in 0..50 {
                    let m = 0.5 * (a + b);
                    if (at(m) < knot) == (x > before.1) { a = m } else { b = m }
                }
                out.push(0.5 * (a + b));
            }
            before = (t, x);
        }
    }

    /// A gap to the next use of the loop (loose data: trims meeting within their tolerance,
    /// not exactly in (u, v)) is closed by the straight (u, v) segment, so the loop bounds a
    /// region and the result does not depend on the direction or the reference line of the
    /// inner integrals. A whole period is a seam, not a gap.
    fn gap(&mut self, u: &Use, next: &Use) {
        let (a, b) = (eval::curve2_pt(self.g, u.c2, u.t1), eval::curve2_pt(self.g, next.c2, next.t0));
        let d = [b[0] - a[0], b[1] - a[1]];
        let period = eval::periods(self.g, self.s);
        let seam = (0..2).any(|k| period[k] > 0.0 && abs(d[k]) > 0.5 * period[k]);
        if d != [0.0; 2] && !seam {
            gauss_n(0.0, 1.0, false, &mut |t, w| self.strip([a[0] + d[0] * t, a[1] + d[1] * t], d, w));
        }
    }

    // -------------------------------------------------------------------- inner integrals

    /// One boundary point p with tangent d and weight w: the inner integral to it.
    fn strip(&mut self, p: V2, d: V2, w: f64) {
        let k = self.along;
        let w = if k == 0 { w * d[1] } else { -w * d[0] };
        if w == 0.0 {
            return;
        }
        if let Some(turn) = &self.turn {
            let weights = turn.weights(p[0]);
            for k in 0..9 {
                integrand(&eval::surf1(self.g, self.s, turn.angles[k], p[1]), self.sign, self.origin, w * weights[k], self.sum);
            }
            return;
        }
        // from the reference line to p at a fixed other parameter, cut at the knots
        let (lo, hi) = (self.from.min(p[k]), self.from.max(p[k]));
        let mut cuts = alloc::vec![self.from, p[k]];
        if !self.fast {
            cuts.extend(self.knots[k].iter().filter(|x| **x > lo && **x < hi));
        }
        sort_f(&mut cuts);
        let w = if p[k] < self.from { -w } else { w };
        let row = eval::Row::new(self.g, self.s, k, p[1 - k], [lo, hi]);
        let at = |x: f64| match &row {
            Some(row) => row.at(x),
            None if k == 0 => eval::surf1(self.g, self.s, x, p[1]),
            None => eval::surf1(self.g, self.s, p[0], x),
        };
        for c in cuts.windows(2).filter(|c| c[1] > c[0]) {
            let parts = (ceil((c[1] - c[0]) / self.steps[k]) as usize).clamp(1, if self.fast { 2 } else { 1024 });
            let h = (c[1] - c[0]) / parts as f64;
            for j in 0..parts {
                let a = c[0] + h * j as f64;
                gauss_n(a, a + h, self.low, &mut |x, wx| {
                    integrand(&at(x), self.sign, self.origin, wx * w, self.sum);
                });
            }
        }
    }
}

/// Inner integrals on a surface of revolution about its frame (u the angle): every integrand
/// is a trigonometric polynomial of degree <= 4 in u (points and normals linear in cos u and
/// sin u, |n| free of u), so nine samples round the circle give it exactly, and its integral
/// over any range of u is a weighted sum of them.
struct Turn {
    angles: [f64; 9],
    /// sine and cosine of 1 to 4 times each angle
    table: [[(f64, f64); 4]; 9],
    /// where the integrals start, and sine and cosine of 1 to 4 times it
    from: f64,
    start: [(f64, f64); 4],
}

impl Turn {
    fn new(from: f64) -> Turn {
        let angles = [0, 1, 2, 3, 4, 5, 6, 7, 8].map(|k| 2.0 * PI * k as f64 / 9.0);
        Turn { angles, table: angles.map(multiples), from, start: multiples(from) }
    }

    /// The samples' weights for the integral up to angle u: the interpolating polynomial's
    /// Fourier terms, integrated one by one.
    fn weights(&self, u: f64) -> [f64; 9] {
        let end = multiples(u);
        let mut out = [(u - self.from) / 9.0; 9];
        for k in 0..9 {
            for m in 0..4 {
                let (sn, cs) = self.table[k][m];
                out[k] += (2.0 / 9.0) * (cs * (end[m].0 - self.start[m].0) - sn * (end[m].1 - self.start[m].1)) / (m + 1) as f64;
            }
        }
        out
    }
}

/// Sine and cosine of 1 to 4 times x.
fn multiples(x: f64) -> [(f64, f64); 4] {
    let (s1, c1) = sincos(x);
    let mut r = [(s1, c1); 4];
    for m in 1..4 {
        let (s, c) = r[m - 1];
        r[m] = (s * c1 + c * s1, c * c1 - s * s1);
    }
    r
}

/// An untrimmed B-spline face (its boundary the four iso lines of its domain, as made by lofts
/// and sweeps), or an offset of one (the same domain, and the base's knots): tensor Gauss over
/// the knot cells, no nested line integrals.
struct Patch<'a> {
    g: &'a Geo,
    s: u32,
    h: crate::geom::Nurbs,
    offset: bool,
    sign: f64,
    weight: f64,
    origin: V3,
    /// the knot cells' cuts each way, and whether the 4-point rule will do in them
    cells: [Vec<f64>; 2],
    low: [bool; 2],
}

impl<'a> Patch<'a> {
    /// The patch if the face's only loop is its whole boundary.
    fn whole(g: &'a Geo, s: u32, uses: &[Use], sign: f64, origin: V3) -> Option<Patch<'a>> {
        let base = if let Surf::Offset { s: b, .. } = &g.surfs[s as usize] { *b } else { s };
        let Surf::Nurbs(h) = g.surfs[base as usize] else { return None };
        let domain = [g.domain(&h, 0), g.domain(&h, 1)];
        let mut area = 0.0;
        for u in uses {
            let Curve2::Line { o, d } = g.curves2[u.c2 as usize] else { return None };
            let on_side = |k: usize| d[k] == 0.0 && domain[k].iter().any(|x| abs(o[k] - x) < 1e-12);
            if !on_side(0) && !on_side(1) {
                return None;
            }
            let [a, b] = [u.t0, u.t1].map(|t| [o[0] + d[0] * t, o[1] + d[1] * t]);
            area += a[0] * b[1] - b[0] * a[1];
        }
        let full = 2.0 * (domain[0][1] - domain[0][0]) * (domain[1][1] - domain[1][0]);
        if abs(abs(area) - full) > 1e-9 * full {
            return None;
        }
        // rational directions (weights varying along them) are split to about half an average
        // span; polynomial ones keep one segment per knot cell, with the 4-point rule when the
        // cells are many and small
        let (nu, nv) = (h.n[0] as usize, h.n[1] as usize);
        let weight = |i: usize, j: usize| if h.rational { g.reals[h.weights() + i * nv + j] } else { 1.0 };
        let varies = |k: usize| {
            (0..nu * nv).any(|x| {
                let (i, j) = (x / nv, x % nv);
                let first = if k == 0 { weight(0, j) } else { weight(i, 0) };
                abs(weight(i, j) - first) > 1e-12 * abs(first)
            })
        };
        let rational = [varies(0), varies(1)];
        let steps = steps(g, s);
        let cells = [0, 1].map(|k| {
            let mut knots = knots_of(g, &h, k);
            knots.dedup();
            let mut out = alloc::vec![knots[0]];
            for x in knots.windows(2).filter(|x| x[1] > x[0]) {
                let parts = if rational[k] { ceil((x[1] - x[0]) / steps[k] - 1e-9).max(1.0) as usize } else { (h.deg[k] as usize + 3) / 4 };
                out.extend((1..parts + 1).map(|i| x[0] + (x[1] - x[0]) * i as f64 / parts as f64));
            }
            out
        });
        let low = [0, 1].map(|k| !rational[k] && h.deg[k] <= 3 && cells[k].len() > 17);
        Some(Patch { g, s, h, offset: base != s, sign, weight: if area > 0.0 { 1.0 } else { -1.0 }, origin, cells, low })
    }

    /// Gauss points over a cell (`low`: the 4-point rule, each way).
    fn cell(&self, u: [f64; 2], v: [f64; 2], low: [bool; 2], sum: &mut Acc) {
        gauss_n(u[0], u[1], low[0], &mut |x, wx| {
            gauss_n(v[0], v[1], low[1], &mut |y, wy| {
                integrand(&eval::surf1(self.g, self.s, x, y), self.sign, self.origin, self.weight * wx * wy, sum);
            });
        });
    }

    /// The knot cells within a rectangle, one by one.
    fn by_cells(&self, u: &[f64], v: &[f64], sum: &mut Acc) {
        for a in u.windows(2) {
            for b in v.windows(2) {
                self.cell([a[0], a[1]], [b[0], b[1]], self.low, sum);
            }
        }
    }

    fn sum(&self, sum: &mut Acc) {
        // runs of knot cells over which a fit is smooth (not on an offset: its integrand takes
        // the base's second derivatives, two orders less smooth at the knots)
        let runs = [0, 1].map(|k| if self.offset { None } else { fine_cuts(self.g, &self.h, k) });
        if runs == [None, None] {
            return self.by_cells(&self.cells[0], &self.cells[1], sum);
        }
        let [ru, rv] = [0, 1].map(|k| runs[k].as_ref().unwrap_or(&self.cells[k]));
        // (one run found not smooth enough: the fit's parameter is not, and the rest of the
        // face goes by knot cells without trying)
        let mut smooth = true;
        for a in ru.windows(2) {
            for b in rv.windows(2) {
                let (u, v) = ([a[0], a[1]], [b[0], b[1]]);
                let (cu, cv) = (within(&self.cells[0], u), within(&self.cells[1], v));
                smooth = smooth && self.as_one(&cu, &cv, sum);
                if !smooth {
                    self.by_cells(&cu, &cv, sum);
                }
            }
        }
    }

    /// Adds a run of cells as one, by 8x8 Gauss points over each of its two halves (at the
    /// middle knot of its longer side), if the same over the whole agrees: the surface is
    /// smooth across the knots inside (a fit's knots are smooth joints only where its
    /// parameter is).
    fn as_one(&self, cu: &[f64], cv: &[f64], sum: &mut Acc) -> bool {
        let (u, v) = ([cu[0], cu[cu.len() - 1]], [cv[0], cv[cv.len() - 1]]);
        let of = |cells: &[([f64; 2], [f64; 2])]| {
            let mut out = [0.0f64; 14];
            for (a, b) in cells {
                self.cell(*a, *b, [false; 2], &mut out);
            }
            out
        };
        let whole = of(&[(u, v)]);
        let halves = if cu.len() >= cv.len() && cu.len() > 2 {
            let m = cu[cu.len() / 2];
            of(&[([u[0], m], v), ([m, u[1]], v)])
        } else if cv.len() > 2 {
            let m = cv[cv.len() / 2];
            of(&[(u, [v[0], m]), (u, [m, v[1]])])
        } else {
            whole
        };
        let far = dist(eval::point(self.g, self.s, 0.5 * (u[0] + u[1]), 0.5 * (v[0] + v[1])), self.origin) + 1.0;
        let agree = abs(halves[0] - whole[0]) <= 1e-10 * abs(halves[0]) && abs(halves[1] - whole[1]) <= 1e-10 * (abs(halves[1]) + abs(halves[0]) * far);
        if agree {
            for j in 0..14 {
                sum[j] += halves[j];
            }
        }
        agree
    }
}

/// A range's ends and the cuts strictly inside it.
fn within(cuts: &[f64], range: [f64; 2]) -> Vec<f64> {
    let mut out = alloc::vec![range[0]];
    out.extend(cuts.iter().filter(|x| **x > range[0] && **x < range[1]));
    out.push(range[1]);
    out
}
