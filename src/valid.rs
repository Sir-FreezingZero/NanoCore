//! Geometric validity checks (BRepCheck_Analyzer equivalent, geometric part):
//! vertices on their edges' curve ends, pcurves present and matching the 3D curve
//! within tolerance (including degenerate edges), and face loop orientation in (u,v)
//! (outer loop counter-clockwise, holes clockwise). `check` runs these after the
//! topological checks of `Store::check`.

use crate::err::{Code, NONE};
use crate::eval;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Report, Store, S};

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
