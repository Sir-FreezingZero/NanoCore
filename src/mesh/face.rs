//! One face's triangles: its boundary samples, a grid of points inside, the triangulation of
//! both in (u, v), and points added where that lies too far off the surface.

use super::untangle::{Boundary, Move};
use super::*;

/// The points of a face.
struct Points {
    uv: Vec<V2>,
    gid: Vec<u32>,
    p: Vec<V3>,
    /// the boundary's segments, by point
    segments: Vec<[u32; 2]>,
    /// lengths of the surface's derivatives at its middle: (u, v) times these is about in
    /// space
    metric: V2,
}

impl Points {
    fn push(&mut self, uv: V2, gid: u32, p: V3) {
        self.uv.push(uv);
        self.gid.push(gid);
        self.p.push(p);
    }

    fn truncate(&mut self, n: usize) {
        self.uv.truncate(n);
        self.gid.truncate(n);
        self.p.truncate(n);
    }

    fn scaled(&self) -> Vec<V2> {
        self.uv.iter().map(|q| [q[0] * self.metric[0], q[1] * self.metric[1]]).collect()
    }

    /// Whether a triangle collapses to a line at a pole.
    fn collapsed(&self, t: &[u32; 3]) -> bool {
        let [a, b, c] = t.map(|i| self.gid[i as usize]);
        a == b || b == c || a == c
    }
}

/// The rectangle of points inside: its corner, step and count each way.
struct Grid {
    from: V2,
    step: V2,
    count: [usize; 2],
}

impl Mesher<'_> {
    pub(super) fn face(&mut self, f: S, boundary: &Boundary) -> R<()> {
        let (g, s) = (&self.st.g, self.st.f[f.i()].s);
        let mut range = [INF, -INF, INF, -INF];
        for q in boundary.uv.iter().flatten() {
            range = [min(range[0], q[0]), max(range[1], q[0]), min(range[2], q[1]), max(range[3], q[1])];
        }
        let steps = face_steps(self.st, s, range, self.fine.defl, self.fine.ang);
        let middle = eval::surf(g, s, 0.5 * (range[0] + range[1]), 0.5 * (range[2] + range[3]));
        let metric = [len(middle.su).max(1e-12), len(middle.sv).max(1e-12)];
        let (mut points, moved) = self.boundary_points(boundary, steps, metric);
        // a boundary this fine (a deflection tiny against the part) is refused before the
        // interior grid, whose clearance test runs over every boundary segment
        if points.segments.len() > MAX_FACE_BOUNDARY {
            return fail(Code::Limit, f.0, points.segments.len() as f64);
        }
        self.fill(s, &Grid::new(range, steps, metric), &mut points);
        if points.uv.len() > MAX_FACE_POINTS {
            return fail(Code::Limit, f.0, points.uv.len() as f64);
        }
        let mut triangles = triangulated(&mut points, &moved)?;
        self.refine(s, &mut points, &mut triangles)?;
        self.emit(f, &points, &triangles);
        Ok(())
    }

    /// The boundary's points and segments, and the untangling moves by point.
    fn boundary_points(&self, b: &Boundary, steps: [f64; 2], metric: V2) -> (Points, Vec<(usize, V2)>) {
        let mut out = Points { uv: Vec::new(), gid: Vec::new(), p: Vec::new(), segments: Vec::new(), metric };
        let mut moved = Vec::new();
        let mut start = 0;
        for (i, u) in b.uses.iter().enumerate() {
            let line = &self.lines[self.slots.get(u.e.idx()).unwrap() as usize];
            if self.st.e[u.e.i()].c == NONE {
                // degenerate: sampled in (u, v) with the face's steps, all at the vertex
                let (from, to) = (b.uv[i][0], b.uv[i][1]);
                let n = (abs(to[0] - from[0]) / steps[0]).max(abs(to[1] - from[1]) / steps[1]);
                let n = if n.is_finite() { (ceil(n) as usize).clamp(1, 10_000) } else { 1 };
                for j in 0..n {
                    out.push(eval::curve2_pt(&self.st.g, u.c2, u.t0 + (u.t1 - u.t0) * j as f64 / n as f64), line.gid[0], line.p[0]);
                }
            } else {
                // (all but the last, which the next use starts with)
                let n = line.t.len();
                for j in 0..n - 1 {
                    let k = if u.t0 > u.t1 { n - 1 - j } else { j };
                    let mine = |m: &&Move| m.0 as usize == i && m.1 as usize == k;
                    moved.extend(b.moves.iter().filter(mine).map(|m| (out.uv.len(), m.2)));
                    out.push(b.uv[i][k], line.gid[k], line.p[k]);
                }
            }
            if b.uses.get(i + 1).map_or(true, |x| x.wire != u.wire) {
                let n = out.uv.len();
                out.segments.extend((start..n).map(|j| [j as u32, if j + 1 == n { start } else { j + 1 } as u32]));
                start = n;
            }
        }
        (out, moved)
    }

    /// Adds the grid's points that lie inside, away from the boundary to avoid slivers. Row by
    /// row: the boundary's crossings of the row (winding number as mass::inside_uv counts it:
    /// the signed crossings right of the point) and its segments near the row, instead of
    /// every segment for every point.
    fn fill(&mut self, s: u32, grid: &Grid, points: &mut Points) {
        let [nu, nv] = grid.count;
        if nu < 2 || nv < 2 {
            return;
        }
        let [mu, mv] = points.metric;
        let clear = 0.3 * min(grid.step[0] * mu, grid.step[1] * mv);
        let segments: Vec<(V2, V2)> = points.segments.iter().map(|x| (points.uv[x[0] as usize], points.uv[x[1] as usize])).collect();
        let mut near: Vec<Vec<u32>> = alloc::vec![Vec::new(); nv];
        for (k, (a, b)) in segments.iter().enumerate() {
            let row = |v: f64| (v - grid.from[1]) / grid.step[1];
            let first = max(1.0, ceil(row(min(a[1], b[1]) - clear / mv))) as usize;
            let last = min(nv as f64 - 1.0, floor(row(max(a[1], b[1]) + clear / mv)));
            if last >= 1.0 {
                for j in first..last as usize + 1 {
                    near[j].push(k as u32);
                }
            }
        }
        let mut crossings: Vec<(f64, i32)> = Vec::new();
        for j in 1..nv {
            let v = grid.from[1] + grid.step[1] * j as f64;
            crossings.clear();
            for (a, b) in &segments {
                if (a[1] <= v) != (b[1] <= v) {
                    crossings.push((a[0] + (b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]), if a[1] <= v { 1 } else { -1 }));
                }
            }
            crate::math::sort_by(&mut crossings, |x, y| x.0 < y.0);
            let mut winding: i32 = crossings.iter().map(|c| c.1).sum();
            let mut passed = 0;
            for i in 1..nu {
                let q = [grid.from[0] + grid.step[0] * i as f64, v];
                while passed < crossings.len() && crossings[passed].0 <= q[0] {
                    winding -= crossings[passed].1;
                    passed += 1;
                }
                let too_near = |k: &u32| {
                    let (a, b) = segments[*k as usize];
                    from_segment([(q[0] - a[0]) * mu, (q[1] - a[1]) * mv], [(b[0] - a[0]) * mu, (b[1] - a[1]) * mv]) < clear
                };
                if winding != 0 && !near[j].iter().any(too_near) {
                    points.push(q, self.next, eval::point(&self.st.g, s, q[0], q[1]));
                    self.next += 1;
                }
            }
        }
    }

    /// A triangle whose middle is more than 1.5x the deflection off the surface, along the
    /// normal (large triangles next to the boundary, where the grid keeps its distance) gets a
    /// point there; a few rounds, each kept only if it lowers the worst deviation.
    fn refine(&mut self, s: u32, points: &mut Points, triangles: &mut Vec<[u32; 3]>) -> R<()> {
        let (mut worst, mut far) = self.deviation(s, points, triangles);
        for _ in 0..3 {
            if far.is_empty() || points.uv.len() + far.len() > MAX_FACE_POINTS {
                break;
            }
            let before = points.uv.len();
            for (k, q) in far.iter().enumerate() {
                points.push(*q, self.next + k as u32, eval::point(&self.st.g, s, q[0], q[1]));
            }
            let finer = cdt(&points.scaled(), &points.segments)?;
            let (now, more) = self.deviation(s, points, &finer);
            if now >= worst {
                points.truncate(before);
                break;
            }
            self.next += far.len() as u32;
            (*triangles, worst, far) = (finer, now, more);
        }
        Ok(())
    }

    /// The farthest a triangle's middle is off the surface, and the middles that are too far.
    fn deviation(&self, s: u32, points: &Points, triangles: &[[u32; 3]]) -> (f64, Vec<V2>) {
        let (mut worst, mut far) = (0.0f64, Vec::new());
        for t in triangles.iter().filter(|t| !points.collapsed(t)) {
            let [a, b, c] = t.map(|i| i as usize);
            let q = [0, 1].map(|k| (points.uv[a][k] + points.uv[b][k] + points.uv[c][k]) / 3.0);
            let middle = scale(add(add(points.p[a], points.p[b]), points.p[c]), 1.0 / 3.0);
            let e = eval::surf(&self.st.g, s, q[0], q[1]);
            let Some(n) = unit(eval::normal(&e), 1e-300) else { continue };
            let d = abs(dot(sub(middle, e.p), n));
            worst = worst.max(d);
            if d > 1.5 * self.fine.defl {
                far.push(q);
            }
        }
        (worst, far)
    }

    /// Writes a face's points, normals and triangles to the mesh.
    fn emit(&mut self, f: S, points: &Points, triangles: &[[u32; 3]]) {
        let (g, s) = (&self.st.g, self.st.f[f.i()].s);
        let out = &mut self.out;
        let first = (out.pos.len() / 3) as u32;
        let n = points.uv.len().max(1) as f64;
        let centre = points.uv.iter().fold([0.0; 2], |c, q| [c[0] + q[0] / n, c[1] + q[1] / n]);
        for (k, q) in points.uv.iter().enumerate() {
            let mut e = eval::surf(g, s, q[0], q[1]);
            let size = len(e.su) + len(e.sv) + 1e-300;
            if len(cross(e.su, e.sv)) <= 1e-9 * size * size {
                // a singular point (pole, apex) takes its normal from a point nudged toward
                // the face's middle (the side of the pole the face lies on)
                let d = [centre[0] - q[0], centre[1] - q[1]];
                let h = 1e-6 * (1.0 + abs(q[0]) + abs(q[1])) / sqrt(d[0] * d[0] + d[1] * d[1]).max(1e-300);
                e = eval::surf(g, s, q[0] + d[0] * h, q[1] + d[1] * h);
            }
            push(&mut out.pos, points.p[k]);
            push(&mut out.nrm, unit(scale(eval::normal(&e), if f.rev() { -1.0 } else { 1.0 }), 0.0).unwrap_or([0.0; 3]));
            out.gid.push(points.gid[k]);
        }
        let start = (out.tri.len() / 3) as u32;
        for t in triangles.iter().filter(|t| !points.collapsed(t)) {
            let [a, b, c] = t.map(|i| first + i);
            out.tri.extend_from_slice(&if f.rev() { [a, c, b] } else { [a, b, c] });
        }
        out.faces.push([f.0, start, (out.tri.len() / 3) as u32 - start]);
    }
}

/// The triangulation; where that leaves boundary segments out, with the untangling moves if
/// they leave out fewer.
fn triangulated(points: &mut Points, moved: &[(usize, V2)]) -> R<Vec<[u32; 3]>> {
    let (triangles, missing) = cdt::cdt_n(&points.scaled(), &points.segments)?;
    if missing == 0 || moved.is_empty() {
        return Ok(triangles);
    }
    let before = points.uv.clone();
    for (k, q) in moved {
        points.uv[*k] = *q;
    }
    let (other, left) = cdt::cdt_n(&points.scaled(), &points.segments)?;
    if left < missing {
        return Ok(other);
    }
    points.uv = before;
    Ok(triangles)
}

impl Grid {
    fn new(range: [f64; 4], mut step: [f64; 2], metric: V2) -> Grid {
        let [mu, mv] = metric;
        // a straight direction still gets rows at most 6x the curved direction's step apart
        // (in space), so no triangle fans across a curved face
        if step[0].is_finite() {
            step[1] = step[1].min(6.0 * step[0] * mu / mv);
        }
        if step[1].is_finite() {
            step[0] = step[0].min(6.0 * step[1] * mv / mu);
        }
        let size = [range[1] - range[0], range[3] - range[2]];
        let mut count = [0, 1].map(|k| {
            let n = ceil(size[k] / step[k]);
            if n.is_finite() { n.max(1.0) } else { 1.0 }
        });
        // over the point budget: thin out the denser direction first (a long straight
        // direction gives way before the curved one loses its resolution)
        while count[0] * count[1] > MAX_FACE_POINTS as f64 {
            let k = (count[0] < count[1]) as usize;
            count[k] = ceil(count[k] * 0.7);
        }
        Grid { from: [range[0], range[2]], step: [size[0] / count[0], size[1] / count[1]], count: count.map(|n| n as usize) }
    }
}

/// Parameter steps (u, v) for chord deflection and normal angle, estimated from the
/// normal curvature sampled over the uv box.
fn face_steps(st: &Store, s: u32, r: [f64; 4], defl: f64, ang: f64) -> [f64; 2] {
    let mut h = [INF, INF];
    const N: usize = 7;
    for i in 0..N {
        for j in 0..N {
            let u = r[0] + (r[1] - r[0]) * (i as f64 + 0.5) / N as f64;
            let v = r[2] + (r[3] - r[2]) * (j as f64 + 0.5) / N as f64;
            let e = eval::surf(&st.g, s, u, v);
            let Some(nh) = unit(eval::normal(&e), 0.0) else { continue };
            for (k, (d1, d2)) in [(e.su, e.suu), (e.sv, e.svv)].iter().enumerate() {
                let kn = abs(dot(*d2, nh));
                if kn < 1e-300 {
                    continue;
                }
                let l = len(*d1);
                // a grid cell split in two has centroid deviation ~ h^2 kn / 4; 0.7 leaves room
                // for the larger triangles that bridge to the boundary
                let hk = (0.7 * sqrt(4.0 * defl / kn)).min(if l > 0.0 { ang * l / kn } else { INF });
                h[k] = min(h[k], hk);
            }
        }
    }
    h
}

/// Distance from q to the segment from the origin to b.
fn from_segment(q: V2, b: V2) -> f64 {
    let l2 = b[0] * b[0] + b[1] * b[1];
    let t = if l2 > 0.0 { clamp((q[0] * b[0] + q[1] * b[1]) / l2, 0.0, 1.0) } else { 0.0 };
    sqrt(dist2(q, [b[0] * t, b[1] * t]))
}
