//! Edges as polylines.

use super::*;

/// Parameters of an edge discretisation.
pub(super) fn edge_params(st: &Store, e: S, defl: f64, ang: f64) -> Vec<f64> {
    let ed = &st.e[e.i()];
    let [t0, t1] = ed.t;
    if ed.c == NONE {
        return alloc::vec![t0, t1];
    }
    let g = &st.g;
    match &g.curves[ed.c as usize] {
        Curve::Line { .. } => alloc::vec![t0, t1],
        Curve::Conic { a, .. } => {
            let step = ang.min(2.0 * acos(max(-1.0, 1.0 - 0.6 * defl / a)));
            let n = (ceil((t1 - t0) / step) as usize).clamp(1, 100_000);
            spread(t0, t1, n)
        }
        Curve::Nurbs(h) => {
            // start from the distinct knots inside the range (a fitted curve's runs of
            // spans instead: its knots follow the fit, not the shape), then refine
            // adaptively
            let ks: Vec<f64> = match crate::mass::fine_cuts3(g, h) {
                Some(r) => r,
                None => {
                    let (ko, nk) = h.knots_u();
                    g.reals[ko..ko + nk].to_vec()
                }
            };
            let mut seeds = alloc::vec![t0];
            // (none on top of another or of an end: two samples at one place leave a face a
            // point its neighbour does not have)
            let apart = 1e-6 * (t1 - t0);
            for &k in &ks {
                if k > *seeds.last().unwrap() + apart && k < t1 - apart {
                    seeds.push(k);
                }
            }
            seeds.push(t1);
            let mut out = alloc::vec![t0];
            for w in seeds.windows(2) {
                refine(g, ed.c, w[0], w[1], defl, ang, 0, &mut out);
            }
            let known = ed.v.iter().fold(ed.tol, |t, v| t.max(st.v[*v as usize].tol));
            thinned(g, ed.c, out, (2.0 * known).clamp(0.02 * defl, 0.25 * defl))
        }
    }
}

/// The samples without those nearer than `apart` to the one before or to the edge's end. What
/// a curve does within its own tolerance (a fitted curve's hook at a corner) is not shape, and
/// sampled it folds the outline of the faces there over itself.
fn thinned(g: &crate::geom::Geo, c: u32, t: Vec<f64>, apart: f64) -> Vec<f64> {
    let (first, last) = (t[0], t[t.len() - 1]);
    let (mut at, end) = (eval::curve_pt(g, c, first), eval::curve_pt(g, c, last));
    let closed = dist(at, end) <= apart;
    let mut out = alloc::vec![first];
    for &x in &t[1..t.len() - 1] {
        let p = eval::curve_pt(g, c, x);
        if dist(p, at) > apart && dist(p, end) > apart {
            out.push(x);
            at = p;
        }
    }
    out.push(last);
    // (a closed curve smaller than that keeps its shape)
    if closed && out.len() < 4 { t } else { out }
}

fn refine(g: &crate::geom::Geo, c: u32, a: f64, b: f64, defl: f64, ang: f64, depth: u32, out: &mut Vec<f64>) {
    let (pa, pb) = (eval::curve(g, c, a), eval::curve(g, c, b));
    let m = 0.5 * (a + b);
    let pm = eval::curve_pt(g, c, m);
    let chord = sub(pb.p, pa.p);
    let l2 = dot(chord, chord);
    let dev = if l2 > 0.0 {
        let t = dot(sub(pm, pa.p), chord) / l2;
        dist(pm, madd(pa.p, chord, t))
    } else {
        dist(pm, pa.p)
    };
    let ta = unit(pa.d1, 0.0);
    let tb = unit(pb.d1, 0.0);
    let turn = match (ta, tb) {
        (Some(x), Some(y)) => acos(clamp(dot(x, y), -1.0, 1.0)),
        _ => 0.0,
    };
    if depth < 12 && (dev > 0.6 * defl || turn > ang || depth < 1) {
        refine(g, c, a, m, defl, ang, depth + 1, out);
        refine(g, c, m, b, defl, ang, depth + 1, out);
    } else {
        out.push(b);
    }
}
