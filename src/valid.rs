//! Geometric validity checks (BRepCheck_Analyzer equivalent, geometric part):
//! vertices on their edges' curve ends, pcurves present and matching the 3D curve
//! within tolerance (including degenerate edges), face loop orientation in (u,v)
//! (outer loop counter-clockwise, holes clockwise), wires crossing themselves or each
//! other in (u,v) (BRepCheck_SelfIntersectingWire / IntersectingWires), edges shorter
//! than their tolerance, and inside-out closed solids. `check` runs these after the
//! topological checks of `Store::check`.

use crate::err::{Code, NONE};
use crate::eval;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Report, Store, S};
use alloc::vec::Vec;

/// Signed area of a closed uv polyline.
pub(crate) fn area2(l: &[V2]) -> f64 {
    let mut a = 0.0;
    for i in 0..l.len() {
        let (p, q) = (l[i], l[(i + 1) % l.len()]);
        a += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * a
}

pub fn check(st: &Store, root: S) -> Report {
    let mut r = st.check(root);
    if r.bad_refs > 0 {
        return r;
    }
    let g = &st.g;
    for e in st.explore(root, Kind::Edge) {
        let ed = &st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        for k in 0..2 {
            let v = &st.v[ed.v[k] as usize];
            let d = dist(eval::curve_pt(g, ed.c, ed.t[k]), v.p);
            if d > st.tol.eff(v.tol) + st.tol.eff(ed.tol) {
                r.bad_vertices += 1;
                r.note(Code::Geometry, S::new(Kind::Vertex, ed.v[k]).0, d);
            }
        }
    }
    // edges shorter than their tolerance
    for e in st.explore(root, Kind::Edge) {
        let ed = &st.e[e.i()];
        if ed.c == NONE {
            continue;
        }
        let mut l = 0.0;
        let mut prev = eval::curve_pt(g, ed.c, ed.t[0]);
        for i in 1..8 + 1 {
            let p = eval::curve_pt(g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0);
            l += dist(p, prev);
            prev = p;
        }
        if l <= st.tol.eff(ed.tol) {
            r.small_edges += 1;
            r.note(Code::Degenerate, e.0, l);
        }
    }
    // closed solids must enclose a positive volume
    if r.free_edges == 0 && r.bad_orientation == 0 && r.nonmanifold_edges == 0 {
        for so in st.explore(root, Kind::Solid) {
            if let Some(&sh) = st.kids(so).first() {
                if mass::volume_sign(st, sh.xor(so.rev()), false).map_or(false, |v| v < 0.0) {
                    r.inside_out += 1;
                    r.note(Code::Orientation, so.0, -1.0);
                }
            }
        }
    }
    for f in st.explore(root, Kind::Face) {
        let fs = st.f[f.i()].s;
        let us = match mass::uses(st, f) {
            Ok(u) => u,
            Err(e) => {
                r.bad_pcurves += 1;
                r.note(Code::Geometry, e.entity(), 0.0);
                continue;
            }
        };
        for u in &us {
            let ed = &st.e[u.e.i()];
            let mut tol = st.tol.eff(ed.tol) + st.tol.eff(st.f[f.i()].tol);
            if ed.c == NONE {
                // a degenerate edge is its vertex: within the vertex's tolerance
                tol += st.tol.eff(st.v[ed.v[0] as usize].tol);
            }
            for k in 0..4 + 1 {
                let t = u.t0 + (u.t1 - u.t0) * k as f64 / 4.0;
                let uv = eval::curve2_pt(g, u.c2, t);
                let ps = eval::point(g, fs, uv[0], uv[1]);
                let pc = if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve_pt(g, ed.c, t) };
                let d = dist(ps, pc);
                if d > tol {
                    r.bad_pcurves += 1;
                    r.note(Code::Geometry, u.e.fwd().0, d);
                    break;
                }
            }
        }
        let mut crossings = 0u32;
        for d in crossed(st, f, &us).take(9) {
            crossings += 1;
            r.note(Code::SelfIntersect, f.fwd().0, d);
        }
        r.self_intersections += crossings;
        if let Ok(loops) = mass::uv_loops(st, f, 2) {
            for (i, l) in loops.iter().enumerate() {
                let a = area2(l);
                if (i == 0) != (a > 0.0) {
                    r.bad_loops += 1;
                    r.note(Code::Orientation, f.fwd().0, a);
                }
            }
        }
    }
    r
}

/// Crossings of a face's edges beyond what the tolerances explain, each by its distance
/// from the nearest vertex.
pub fn crossed<'a>(st: &'a Store, f: S, us: &[mass::Use]) -> impl Iterator<Item = f64> + 'a {
    face_crossings(st, f, us).into_iter().filter(|(_, v, d, et)| *d > 4.0 * (st.tol.eff(st.v[*v as usize].tol) + et)).map(|x| x.2)
}

/// Points where a face's wires cross in (u, v) away from the uses' end points, each with
/// the nearest vertex of the face, its 3D distance to it and the larger tolerance of the
/// two crossing edges (at most 16 crossings).
pub fn face_crossings(st: &Store, f: S, us: &[mass::Use]) -> Vec<(V3, u32, f64, f64)> {
    crossings_n(st, f, us, 4)
}

/// As `face_crossings`, with `dens` samples per integration segment of each use.
pub fn crossings_n(st: &Store, f: S, us: &[mass::Use], dens: usize) -> Vec<(V3, u32, f64, f64)> {
    let g = &st.g;
    let fs = st.f[f.i()].s;
    let mut segs: Vec<(usize, V2, V2)> = Vec::new();
    let mut spar: Vec<(f64, f64)> = Vec::new();
    let mut ends: Vec<V2> = Vec::new();
    let stp = mass::steps(g, fs);
    for (k, u) in us.iter().enumerate() {
        let n = mass::nseg(g, u, stp) * dens;
        let mut prev = eval::curve2_pt(g, u.c2, u.t0);
        ends.push(prev);
        for i in 1..n + 1 {
            let q = eval::curve2_pt(g, u.c2, u.t0 + (u.t1 - u.t0) * i as f64 / n as f64);
            segs.push((k, prev, q));
            spar.push((u.t0 + (u.t1 - u.t0) * (i - 1) as f64 / n as f64, u.t0 + (u.t1 - u.t0) * i as f64 / n as f64));
            prev = q;
        }
        ends.push(prev);
    }
    let span = segs.iter().fold(0.0f64, |m, s| m.max(abs(s.1[0]) + abs(s.1[1])));
    let near_end = |p: V2| ends.iter().any(|e| (e[0] - p[0]).abs() + (e[1] - p[1]).abs() <= 1e-7 * (1.0 + span));
    let cr = |a: V2, b: V2, c: V2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let mut out = Vec::new();
    // uniform grid over the segments' box: pairs are tested per cell, and a crossing is
    // kept by the cell that contains it (each crossing once)
    let n = segs.len();
    let mut bb = [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
    for sg in &segs {
        for p in [sg.1, sg.2] {
            bb = [bb[0].min(p[0]), bb[1].min(p[1]), bb[2].max(p[0]), bb[3].max(p[1])];
        }
    }
    let m = ((sqrt(n as f64) * 0.5) as usize).clamp(1, 64);
    let (w, h) = ((bb[2] - bb[0]).max(1e-300), (bb[3] - bb[1]).max(1e-300));
    let cell = |x: f64, lo: f64, sz: f64| -> usize { (((x - lo) / sz * m as f64) as usize).min(m - 1) };
    let span_of = |sg: &(usize, V2, V2)| (cell(sg.1[0].min(sg.2[0]), bb[0], w), cell(sg.1[0].max(sg.2[0]), bb[0], w), cell(sg.1[1].min(sg.2[1]), bb[1], h), cell(sg.1[1].max(sg.2[1]), bb[1], h));
    // cell lists in one array (counts, offsets, fill)
    let mut start = alloc::vec![0u32; m * m + 1];
    for sg in &segs {
        let (x0, x1, y0, y1) = span_of(sg);
        for cx in x0..x1 + 1 {
            for cy in y0..y1 + 1 {
                start[cx * m + cy + 1] += 1;
            }
        }
    }
    for i in 0..m * m {
        start[i + 1] += start[i];
    }
    let mut fill = start.clone();
    let mut idx = alloc::vec![0u32; start[m * m] as usize];
    for (i, sg) in segs.iter().enumerate() {
        let (x0, x1, y0, y1) = span_of(sg);
        for cx in x0..x1 + 1 {
            for cy in y0..y1 + 1 {
                let c = cx * m + cy;
                idx[fill[c] as usize] = i as u32;
                fill[c] += 1;
            }
        }
    }
    let cells = (0..m * m).map(|c| &idx[start[c] as usize..start[c + 1] as usize]);
    'outer: for (ci, list) in cells.enumerate() {
        for (pi, &i) in list.iter().enumerate() {
            let (ki, a, b) = segs[i as usize];
            for &j in &list[pi + 1..] {
                let (kj, c, d) = segs[j as usize];
                let (oi, oj) = (i as usize, j as usize);
                let (i, j) = (i.min(j) as usize, i.max(j) as usize);
                if ki == kj && j == i + 1 {
                    continue;
                }
                if a[0].max(b[0]) < c[0].min(d[0]) || c[0].max(d[0]) < a[0].min(b[0]) || a[1].max(b[1]) < c[1].min(d[1]) || c[1].max(d[1]) < a[1].min(b[1]) {
                    continue;
                }
                let (d1, d2, d3, d4) = (cr(c, d, a), cr(c, d, b), cr(a, b, c), cr(a, b, d));
                // half-open sign test: a crossing exactly at a sample point counts once
                if (d1 < 0.0) != (d2 < 0.0) && (d3 < 0.0) != (d4 < 0.0) && d1 != d2 {
                    let t = d1 / (d1 - d2);
                    let x = [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
                    if cell(x[0], bb[0], w) * m + cell(x[1], bb[1], h) != ci || near_end(x) {
                        continue;
                    }
                    // the chords cross; do the curves? Closest approach of the two 2D
                    // curves near there (chords of two arcs that only touch, e.g. a hole
                    // tangent to a rim, cross a little way from the touching point)
                    let et = max(st.tol.eff(st.e[us[ki].e.i()].tol), st.tol.eff(st.e[us[kj].e.i()].tol));
                    let s2 = d3 / (d3 - d4);
                    let (ui, uj) = (&us[ki], &us[kj]);
                    let win = |u: &mass::Use, sp: (f64, f64), t: f64| -> [f64; 3] {
                        let w = abs(sp.1 - sp.0);
                        let (lo, hi) = (min(u.t0, u.t1), max(u.t0, u.t1));
                        [max(lo, t - 2.0 * w), min(hi, t + 2.0 * w), t]
                    };
                    let wi = win(ui, spar[oi], spar[oi].0 + (spar[oi].1 - spar[oi].0) * t);
                    let wj = win(uj, spar[oj], spar[oj].0 + (spar[oj].1 - spar[oj].0) * s2);
                    let (mut si, mut sj) = (wi[2], wj[2]);
                    for _ in 0..40 {
                        let [p, dp, _] = eval::curve2(g, ui.c2, si);
                        let [q, dq, _] = eval::curve2(g, uj.c2, sj);
                        let r = [p[0] - q[0], p[1] - q[1]];
                        // Gauss-Newton on |r|^2 with J = [dp, -dq], damped
                        let (a11, a12, a22) = (dp[0] * dp[0] + dp[1] * dp[1], -(dp[0] * dq[0] + dp[1] * dq[1]), dq[0] * dq[0] + dq[1] * dq[1]);
                        let (g1, g2) = (dp[0] * r[0] + dp[1] * r[1], -(dq[0] * r[0] + dq[1] * r[1]));
                        let lam = 1e-12 * (a11 + a22) + 1e-300;
                        let det = (a11 + lam) * (a22 + lam) - a12 * a12;
                        if abs(det) < 1e-300 {
                            break;
                        }
                        let (x1, x2) = (-((a22 + lam) * g1 - a12 * g2) / det, -((a11 + lam) * g2 - a12 * g1) / det);
                        let (n1, n2) = ((si + x1).clamp(wi[0], wi[1]), (sj + x2).clamp(wj[0], wj[1]));
                        let done = abs(n1 - si) <= 1e-15 * (1.0 + abs(si)) && abs(n2 - sj) <= 1e-15 * (1.0 + abs(sj));
                        si = n1;
                        sj = n2;
                        if done {
                            break;
                        }
                    }
                    let (cp, cq) = (eval::curve2_pt(g, ui.c2, si), eval::curve2_pt(g, uj.c2, sj));
                    let (pp, pq) = (eval::point(g, fs, cp[0], cp[1]), eval::point(g, fs, cq[0], cq[1]));
                    if dist(pp, pq) > 4.0 * et.max(st.tol.lin) {
                        continue;
                    }
                    // within a vertex's tolerance a crossing is only the approximation of
                    // the curves near their common end: report the nearest vertex
                    let px = scale(add(pp, pq), 0.5);
                    let mut best = (NONE, f64::INFINITY);
                    for u in us {
                        for v in st.e[u.e.i()].v {
                            let dv = dist(st.v[v as usize].p, px);
                            if dv < best.1 {
                                best = (v, dv);
                            }
                        }
                    }
                    // two edges leaving a common vertex (a cusp) that stay within their
                    // tolerances of each other up to the crossing coincide there: a
                    // zero-width spike, reported as at the vertex
                    let dd = if coincide(st, &us[ki], si, &us[kj], sj) { 0.0 } else { best.1 };
                    out.push((px, best.0, dd, et));
                    if out.len() >= 16 {
                        break 'outer;
                    }
                }
            }
        }
    }
    out
}

/// Whether uses a and b share an end vertex and, from it up to parameters ta and tb, their
/// 3D curves stay within tolerance of each other.
fn coincide(st: &Store, a: &mass::Use, ta: f64, b: &mass::Use, tb: f64) -> bool {
    let (ea, eb) = (st.e[a.e.i()], st.e[b.e.i()]);
    if ea.c == NONE || eb.c == NONE {
        return false;
    }
    // the shared vertex and the parameter of each edge there (of two shared vertices,
    // a lens's ends, the one nearer the crossing)
    let mut at: Option<(u32, f64, f64)> = None;
    for (ka, va) in ea.v.iter().enumerate() {
        for (kb, vb) in eb.v.iter().enumerate() {
            // (or two vertices at one point, where loops touch)
            let one = va == vb || dist(st.v[*va as usize].p, st.v[*vb as usize].p) <= st.tol.eff(st.v[*va as usize].tol) + st.tol.eff(st.v[*vb as usize].tol);
            if one && at.map_or(true, |x| abs(ea.t[ka] - ta) < abs(x.1 - ta)) {
                at = Some((*va, ea.t[ka], eb.t[kb]));
            }
        }
    }
    let Some((v, a0, b0)) = at else { return false };
    let tol = 4.0 * (st.tol.eff(ea.tol) + st.tol.eff(eb.tol) + st.tol.eff(st.v[v as usize].tol));
    let g = &st.g;
    let (blo, bhi) = (b0.min(tb), b0.max(tb));
    for k in 1..8 + 1 {
        let t = a0 + (ta - a0) * k as f64 / 8.0;
        let p = eval::curve_pt(g, ea.c, t);
        let (_, d) = eval::project_curve(g, eb.c, blo, bhi, p);
        if d > tol {
            return false;
        }
    }
    true
}
