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
fn area2(l: &[V2]) -> f64 {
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
            let d = dist(eval::curve(g, ed.c, ed.t[k]).p, v.p);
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
        let mut prev = eval::curve(g, ed.c, ed.t[0]).p;
        for i in 1..=8 {
            let p = eval::curve(g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 8.0).p;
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
                if mass::volume_sign(st, sh.xor(so.rev())).map_or(false, |v| v < 0.0) {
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
                r.note(Code::Geometry, e.entity, 0.0);
                continue;
            }
        };
        for u in &us {
            let ed = &st.e[u.e.i()];
            let tol = st.tol.eff(ed.tol) + st.tol.eff(st.f[f.i()].tol);
            for k in 0..=4 {
                let t = u.t0 + (u.t1 - u.t0) * k as f64 / 4.0;
                let uv = eval::curve2(g, u.c2, t)[0];
                let ps = eval::surf(g, fs, uv[0], uv[1]).p;
                let pc = if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve(g, ed.c, t).p };
                let d = dist(ps, pc);
                if d > tol {
                    r.bad_pcurves += 1;
                    r.note(Code::Geometry, u.e.fwd().0, d);
                    break;
                }
            }
        }
        // wires crossing in (u, v): segments of different uses (or far apart in one use)
        // that cross away from the uses' end points
        let mut segs: Vec<(usize, V2, V2)> = Vec::new();
        let mut ends: Vec<V2> = Vec::new();
        let stp = mass::steps(g, fs);
        for (k, u) in us.iter().enumerate() {
            let n = mass::nseg(g, u, stp) * 4;
            let mut prev = eval::curve2(g, u.c2, u.t0)[0];
            ends.push(prev);
            for i in 1..=n {
                let q = eval::curve2(g, u.c2, u.t0 + (u.t1 - u.t0) * i as f64 / n as f64)[0];
                segs.push((k, prev, q));
                prev = q;
            }
            ends.push(prev);
        }
        let span = segs.iter().fold(0.0f64, |m, s| m.max(abs(s.1[0]) + abs(s.1[1])));
        let near_end = |p: V2| ends.iter().any(|e| (e[0] - p[0]).abs() + (e[1] - p[1]).abs() <= 1e-7 * (1.0 + span));
        let cr = |a: V2, b: V2, c: V2| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        let mut crossings = 0u32;
        'outer: for i in 0..segs.len() {
            let (ki, a, b) = segs[i];
            for j in i + 1..segs.len() {
                let (kj, c, d) = segs[j];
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
                    // within tolerance of a vertex of the face, a crossing is only the
                    // approximation of the curves near their common end
                    let px = eval::surf(g, fs, x[0], x[1]).p;
                    let tol_v = |k: usize| {
                        let e = &st.e[us[k].e.i()];
                        st.tol.eff(e.tol) + e.v.iter().map(|v| st.tol.eff(st.v[*v as usize].tol)).fold(0.0, max)
                    };
                    let tv = 4.0 * max(tol_v(ki), tol_v(kj));
                    let near_vertex = us.iter().any(|u| st.e[u.e.i()].v.iter().any(|v| dist(st.v[*v as usize].p, px) <= tv));
                    if !near_end(x) && !near_vertex {
                        crossings += 1;
                        r.note(Code::SelfIntersect, f.fwd().0, x[0]);
                        if crossings > 8 {
                            break 'outer;
                        }
                    }
                }
            }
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
