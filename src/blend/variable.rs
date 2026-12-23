//! Fillets whose radius changes along the edge.

use super::*;

/// Radius law of a variable fillet along its edge (t = arc length / edge length).
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Law {
    /// r = r0 + (r1 - r0) t
    Linear,
    /// the evolution OCCT gives BRepFilletAPI_MakeFillet::Add(r1, r2, E):
    /// r = r0 + (r1 - r0) (3t + 12t^2 - 8t^3) / 7
    Occt,
}

/// Variable-radius fillet of a straight convex edge between two planar faces: radius r0
/// at the edge's start, r1 at its end, evolving by `law`. Each plane normal to the edge
/// holds the circle of radius r(s) tangent to both faces; with r a polynomial of degree
/// <= 3 these circles sweep X(s, th) = E(s) + r(s) U(th) (U: an arc of the unit circle
/// centred at the ball-centre offset), an exact rational Bezier patch (quadratic in th,
/// cubic in s). The tool between the edge and that patch is built from its faces and
/// removed by one Boolean cut.
pub fn fillet_var(st: &mut Store, solid: S, e: S, r0: f64, r1: f64, law: Law) -> R<S> {
    st.closed_op(|st| fillet_var_raw(st, solid, e, r0, r1, law))
}

pub(super) fn fillet_var_raw(st: &mut Store, solid: S, e: S, r0: f64, r1: f64, law: Law) -> R<S> {
    st.chk(solid, None)?;
    st.chk(e, Some(Kind::Edge))?;
    if !(r0 > 0.0 && r1 > 0.0) {
        return fail(Code::InvalidArg, e.0, r0.min(r1));
    }
    if abs(r0 - r1) <= 1e-12 * r0 {
        return blend(st, solid, &[e], Blend::Fillet(r0), &[]);
    }
    let ed = st.e[e.i()];
    let Curve::Line { .. } = st.g.curves[ed.c as usize] else { return fail(Code::Unsupported, e.0, 1.0) };
    let uses = edge_faces(st, solid, e)?;
    for u in &uses {
        if !matches!(st.g.surfs[st.f[u.f.i()].s as usize], Surf::Plane { .. }) {
            return fail(Code::Unsupported, u.f.0, 2.0);
        }
    }
    let p0 = eval::curve_pt(&st.g, ed.c, ed.t[0]);
    let p1 = eval::curve_pt(&st.g, ed.c, ed.t[1]);
    let l = dist(p0, p1);
    let t = scale(sub(p1, p0), 1.0 / l);
    let (n1, i1) = frame_at(st, &uses[0], e, ed.t[0])?;
    let (n2, _) = frame_at(st, &uses[1], e, ed.t[0])?;
    if dot(i1, n2) >= 0.0 {
        return fail(Code::Unsupported, e.0, 3.0); // concave
    }
    // ball-centre offset: w . n1 = w . n2 = -1
    let w = scale(add(n1, n2), -1.0 / (1.0 + dot(n1, n2)));
    let dr = r1 - r0;
    let rad = |s: f64| -> f64 {
        let x = s / l;
        r0 + dr * match law { Law::Linear => x, Law::Occt => (3.0 * x + 12.0 * x * x - 8.0 * x * x * x) / 7.0 }
    };
    // overshoot past both ends (a linear law stays clear of its apex)
    let mut m = 0.25 * l;
    if law == Law::Linear {
        let sa = -r0 * l / dr;
        m = m.min(0.5 * sa.abs().min((sa - l).abs()));
    }
    let (s_lo, s_hi) = (-m, l + m);
    if !(rad(s_lo) > 0.0 && rad(s_hi) > 0.0 && rad(0.5 * l) > 0.0) {
        return fail(Code::InvalidArg, e.0, 4.0);
    }
    // the arc of U: from n1 (contact on face 1) to n2, through the edge side
    let z = if dot(cross(n1, n2), t) > 0.0 { t } else { scale(t, -1.0) };
    let y = cross(z, n1);
    let phi = atan2(dot(n2, y), dot(n2, n1));
    let wm = cos(0.5 * phi);
    let us = [add(w, n1), add(w, scale(add(scale(n1, wm), scale(y, sin(0.5 * phi))), 1.0 / wm)), add(w, n2)];
    let ws = [1.0, wm, 1.0];
    // Bezier coefficients in sigma (s = s_lo + sigma (s_hi - s_lo)) of E and r
    let sd = s_hi - s_lo;
    let rv: Vec<f64> = (0..4).map(|k| rad(s_lo + sd * k as f64 / 3.0)).collect();
    let rb = [rv[0], (-5.0 * rv[0] + 18.0 * rv[1] - 9.0 * rv[2] + 2.0 * rv[3]) / 6.0, (2.0 * rv[0] - 9.0 * rv[1] + 18.0 * rv[2] - 5.0 * rv[3]) / 6.0, rv[3]];
    let eb: Vec<V3> = (0..4).map(|k| madd(p0, t, s_lo + sd * k as f64 / 3.0)).collect();
    let mut cps = Vec::with_capacity(12);
    let mut wts = Vec::with_capacity(12);
    for i in 0..3 {
        for j in 0..4 {
            cps.push(madd(eb[j], us[i], rb[j]));
            wts.push(ws[i]);
        }
    }
    let mark = st.mark();
    let r = (|| {
        let sf = st.g.bezier_surf([3, 4], &cps, Some(&wts))?;
        let k3 = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let k4 = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let at = |i: usize, j: usize| cps[i * 4 + j];
        let vx = |st: &mut Store, p: V3| st.vertex(p, 0.0);
        let (va0, vb0, va1, vb1) = (vx(st, at(0, 0))?, vx(st, at(2, 0))?, vx(st, at(0, 3))?, vx(st, at(2, 3))?);
        let (ve0, ve1) = (vx(st, eb[0])?, vx(st, eb[3])?);
        // end arcs (rows j = 0, 3) and contact curves (columns i = 0, 2)
        let mut arc = Vec::new();
        for (j, a, b) in [(0usize, va0, vb0), (3, va1, vb1)] {
            let c = st.g.nurbs_curve(2, &[at(0, j), at(1, j), at(2, j)], Some(&ws), &k3)?;
            let ae = st.edge(c, 0.0, 1.0, a, b, 0.0)?;
            let pc = st.g.line2([0.0, j as f64 / 3.0], [1.0, 0.0])?;
            st.add_pcurve(ae, sf, [pc, NONE])?;
            arc.push(ae);
        }
        let mut side = Vec::new();
        for (i, a, b) in [(0usize, va0, va1), (2, vb0, vb1)] {
            let c = st.g.nurbs_curve(3, &[at(i, 0), at(i, 1), at(i, 2), at(i, 3)], None, &k4)?;
            let se = st.edge(c, 0.0, 1.0, a, b, 0.0)?;
            let pc = st.g.line2([i as f64 / 2.0, 0.0], [0.0, 1.0])?;
            st.add_pcurve(se, sf, [pc, NONE])?;
            side.push(se);
        }
        let wf = st.wire(&[arc[0], side[1], arc[1].flip(), side[0].flip()])?;
        let mut faces = alloc::vec![st.face(sf, &[wf], 0.0)?];
        let le = build::line_edge(st, ve0, ve1)?;
        let mut ends = Vec::new();
        for (k, ve) in [ve0, ve1].into_iter().enumerate() {
            let (a, b) = if k == 0 { (va0, vb0) } else { (va1, vb1) };
            let ea = build::line_edge(st, ve, a)?;
            let eb_ = build::line_edge(st, b, ve)?;
            let w = st.wire(&[ea, arc[k], eb_])?;
            faces.push(build::planar_face(st, &[w])?);
            ends.push((ea, eb_));
        }
        // strips on the two face planes
        let w = st.wire(&[le, ends[1].0, side[0].flip(), ends[0].0.flip()])?;
        faces.push(build::planar_face(st, &[w])?);
        let w = st.wire(&[le, ends[1].1.flip(), side[1].flip(), ends[0].1])?;
        faces.push(build::planar_face(st, &[w])?);
        let sh = build::oriented_shell(st, &mut faces, false)?;
        let tool = st.solid(&[sh])?;
        boolean(st, Op::Cut, &[solid, tool], 0.0)
    })();
    if r.is_err() && !cfg!(feature = "debug") {
        let _ = st.rollback(mark);
    }
    r
}
