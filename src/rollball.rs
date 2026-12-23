//! Rolling-ball fillets along free-form edges: a closed chain of edges between the same
//! two faces (a branch pipe's junction, a boss on a curved face, a hole through a curved
//! wall), convex or concave, constant radius.
//!
//! The ball (radius r) touches both faces: centre c = q1 - s r n1(q1) = q2 - s r n2(q2)
//! with n the faces' outward normals and s = +1 for a convex edge (the ball inside the
//! material), -1 for a concave one. Each section is solved by Newton on the two surfaces'
//! parameters with one more condition: c in the plane normal to the edge, or, at a
//! vertex on a face's seam, the contact point on that seam (so the seam can be cut back).
//! The fillet surface interpolates the sections (rational quadratic arcs, exact at the
//! stations) along each edge; stations are doubled until the midway sections are met to
//! within the tolerance. The two faces are then trimmed back to the contact curves (their
//! loops take the contact edges in place of the chain) and the fillet faces inserted: no
//! Boolean, so the tangential contacts never need intersecting.

use crate::blend::{Blend, EUse};
use crate::err::*;
use crate::eval;
use crate::fit;
use crate::geom::*;
use crate::mass;
use crate::math::*;
use crate::topo::*;
use alloc::vec::Vec;

/// Tests: take this path for every fillet whose edges form closed chains between two
/// faces (to check it on edges with exact answers).
pub static FORCE: core::sync::atomic::AtomicBool = core::sync::atomic::AtomicBool::new(false);

/// One side of the edge: the face use and its surface.
#[derive(Clone, Copy)]
struct Side {
    f: S,
    s: u32,
    per: [f64; 2],
}

fn point_normal(st: &Store, sd: &Side, uv: V2) -> Option<(V3, V3)> {
    let e = eval::surf(&st.g, sd.s, uv[0], uv[1]);
    let mut n = unit(eval::normal(&e), 1e-300)?;
    if sd.f.rev() {
        n = scale(n, -1.0);
    }
    Some((e.p, n))
}

/// Extra condition of a section: c in the plane (p, d), or the contact point of side k on
/// the line through uv0 along m (a seam, in the surface's parameters).
#[derive(Clone, Copy)]
enum Cond {
    Plane(V3, V3),
    Seam(usize, V2, V2),
}

#[derive(Clone, Copy)]
struct Section {
    x: [f64; 4],
    /// the ball's centre; for a chamfer the edge's point mirrored in it
    c: V3,
    q: [V3; 2],
}

fn residual(st: &Store, sides: &[Side; 2], r: f64, s: f64, cond: Cond, x: &[f64; 4]) -> Option<([f64; 4], V3, [V3; 2])> {
    let (q1, n1) = point_normal(st, &sides[0], [x[0], x[1]])?;
    let (q2, n2) = point_normal(st, &sides[1], [x[2], x[3]])?;
    let c1 = madd(q1, n1, -s * r);
    let c2 = madd(q2, n2, -s * r);
    let g = match cond {
        Cond::Plane(p, d) => dot(sub(c1, p), d),
        Cond::Seam(k, o, m) => (x[2 * k] - o[0]) * m[1] - (x[2 * k + 1] - o[1]) * m[0],
    };
    let d = sub(c1, c2);
    Some(([d[0], d[1], d[2], g], scale(add(c1, c2), 0.5), [q1, q2]))
}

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

/// Newton from x0 (damped); `scale` sets the convergence threshold.
fn section(st: &Store, sides: &[Side; 2], r: f64, s: f64, cond: Cond, x0: [f64; 4], size: f64) -> Option<Section> {
    let mut x = x0;
    let norm = |f: &[f64; 4]| sqrt(f.iter().map(|v| v * v).sum::<f64>());
    let (mut f, _, _) = residual(st, sides, r, s, cond, &x)?;
    for _ in 0..60 {
        if norm(&f) <= 1e-12 * size {
            break;
        }
        let mut j = [[0.0; 4]; 4];
        for k in 0..4 {
            let h = 1e-7 * (1.0 + abs(x[k]));
            let mut xp = x;
            xp[k] += h;
            let mut xm = x;
            xm[k] -= h;
            let (fp, _, _) = residual(st, sides, r, s, cond, &xp)?;
            let (fm, _, _) = residual(st, sides, r, s, cond, &xm)?;
            for i in 0..4 {
                j[i][k] = (fp[i] - fm[i]) / (2.0 * h);
            }
        }
        let mut b = [-f[0], -f[1], -f[2], -f[3]];
        let dx = solve4(&mut j, &mut b)?;
        let mut lam = 1.0;
        let mut ok = false;
        for _ in 0..12 {
            let xn = [x[0] + lam * dx[0], x[1] + lam * dx[1], x[2] + lam * dx[2], x[3] + lam * dx[3]];
            if let Some((fnew, _, _)) = residual(st, sides, r, s, cond, &xn) {
                if norm(&fnew) < norm(&f) {
                    x = xn;
                    f = fnew;
                    ok = true;
                    break;
                }
            }
            lam *= 0.5;
        }
        if !ok {
            break;
        }
    }
    if norm(&f) > 1e-9 * size {
        return None;
    }
    let (_, c, q) = residual(st, sides, r, s, cond, &x)?;
    Some(Section { x, c, q })
}

/// A first guess of a ball's section at the edge point p (direction d, parameters x) from
/// the tangent planes there.
fn guess_ball(st: &Store, sides: &[Side; 2], r: f64, s: f64, p: V3, d: V3, x: [f64; 4]) -> Option<[f64; 4]> {
    let (_, na) = point_normal(st, &sides[0], [x[0], x[1]])?;
    let (_, nb) = point_normal(st, &sides[1], [x[2], x[3]])?;
    let mut a = [[na[0], na[1], na[2], 0.0], [nb[0], nb[1], nb[2], 0.0], [d[0], d[1], d[2], 0.0], [0.0, 0.0, 0.0, 1.0]];
    let mut b = [-s * r, -s * r, 0.0, 0.0];
    let w = solve4(&mut a, &mut b)?;
    let c = add(p, [w[0], w[1], w[2]]);
    let (u1, v1, _) = eval::invert(&st.g, sides[0].s, madd(c, na, s * r), Some([x[0], x[1]]), [-1e9, 1e9, -1e9, 1e9]);
    let (u2, v2, _) = eval::invert(&st.g, sides[1].s, madd(c, nb, s * r), Some([x[2], x[3]]), [-1e9, 1e9, -1e9, 1e9]);
    Some(near([u1, v1, u2, v2], sides, x))
}

/// Unwrap periodic parameters next to a reference.
fn near(x: [f64; 4], sides: &[Side; 2], rf: [f64; 4]) -> [f64; 4] {
    let mut y = x;
    for k in 0..4 {
        let p = sides[k / 2].per[k % 2];
        if p > 0.0 {
            y[k] += round((rf[k] - y[k]) / p) * p;
        }
    }
    y
}

/// The rational quadratic arc of a section from q1 to q2 about c: control points and
/// middle weight.
fn arc(sec: &Section) -> Option<([V3; 3], f64)> {
    let (a, b) = (sub(sec.q[0], sec.c), sub(sec.q[1], sec.c));
    let r = 0.5 * (len(a) + len(b));
    // a nil section (at a pinch): the point, as a flat arc
    if len(sub(sec.q[0], sec.q[1])) <= 1e-12 * r {
        return Some(([sec.q[0], sec.q[0], sec.q[1]], 1.0));
    }
    let cosf = (dot(a, b) / (len(a) * len(b))).clamp(-1.0, 1.0);
    let half = 0.5 * acos(cosf);
    if !(half > 1e-9) || half > 0.5 * PI - 1e-6 {
        return None;
    }
    let m = unit(add(a, b), 1e-300)?;
    let p1 = madd(sec.c, m, r / cos(half));
    Some(([sec.q[0], p1, sec.q[1]], cos(half)))
}

/// One chain edge's stations: parameters and sections (first and last: the vertices').
struct Strip {
    t: Vec<f64>,
    secs: Vec<Section>,
}

fn station_cond(st: &Store, e: S, t: f64) -> Cond {
    let ce = eval::curve(&st.g, st.e[e.i()].c, t);
    Cond::Plane(ce.p, unit(ce.d1, 1e-300).unwrap_or([0.0, 0.0, 1.0]))
}

/// Interpolating data along u (parameters `tau`) of `dim` values per station.
/// (Quintic along the edge: the sections are smooth in it, and the blend's tangency to
/// its faces, which a cubic reaches only with hundreds of stations, comes with a few
/// dozen.)
fn interp(tau: &[f64], pts: &[f64], dim: usize) -> R<(Vec<f64>, Vec<f64>)> {
    fit::interpolate(tau, pts, dim, (tau.len() - 1).min(5))
}

/// The fillet surface of a strip (u: tau along the edge, v: arc from side 0 to side 1).
fn surface(g: &mut Geo, tau: &[f64], secs: &[Section]) -> R<u32> {
    let mut rows: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for sec in secs {
        let (p, w) = arc(sec).ok_or(Error::new(Code::Degenerate, NONE, 0.0))?;
        for (j, ww) in [1.0, w, 1.0].iter().enumerate() {
            rows[j].extend_from_slice(&[p[j][0] * ww, p[j][1] * ww, p[j][2] * ww, *ww]);
        }
    }
    let mut kn = Vec::new();
    let mut ctl: [Vec<f64>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for j in 0..3 {
        let (k, c) = interp(tau, &rows[j], 4)?;
        kn = k;
        ctl[j] = c;
    }
    let nu = ctl[0].len() / 4;
    let deg = kn.len() - nu - 1;
    let mut cps = Vec::with_capacity(nu * 9);
    let mut ws = Vec::with_capacity(nu * 3);
    for i in 0..nu {
        for j in 0..3 {
            let q = &ctl[j][4 * i..4 * i + 4];
            if !(q[3] > 1e-9) {
                return fail(Code::Degenerate, NONE, 1.0);
            }
            cps.extend_from_slice(&[q[0] / q[3], q[1] / q[3], q[2] / q[3]]);
            ws.push(q[3]);
        }
    }
    g.nurbs(2, [deg as u32, 2], [nu as u32, 3], &cps, Some(&ws), &kn, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0])
}

/// A curve (3D, dim 3; or 2D, dim 2) interpolating values at tau.
fn curve(g: &mut Geo, tau: &[f64], pts: &[f64], dim: usize) -> R<u32> {
    let (kn, c) = interp(tau, pts, dim)?;
    let n = c.len() / dim;
    g.nurbs(if dim == 3 { 0 } else { 1 }, [(kn.len() - n - 1) as u32, 0], [n as u32, 1], &c, None, &kn, &[])
}

/// Fillet a chain of edges between two faces of `solid` (a single shell): closed, or open
/// with both ends at pinches (vertices where the two faces are tangent: the strip narrows
/// to the vertex there, as between two equal holes crossing).
/// Tangency a blend keeps with its faces (between the normals, sine of the angle).
const ANG: f64 = 1e-6;

/// `size`: the diagonal of the solid's box before the blend (the scale of tolerances; the
/// box of a solid already carrying other chains' blend faces costs much more to find and
/// is no better a scale).
pub(crate) fn fillet_loop(st: &mut Store, solid: S, chain: &[S], b: Blend, faces: [EUse; 2], size: f64) -> R<S> {
    let (r, ball) = if let Blend::Fillet(r) = b { (r, true) } else { (0.0, false) };
    let unsup = |x: u32, i: f64| Error::new(Code::Unsupported, x, i);
    let size = 1.0 + size;
    let tol = 1e-7 * size;
    let sides = [0, 1].map(|k| {
        let f = faces[k].f;
        let s = st.f[f.i()].s;
        Side { f, s, per: eval::periods(&st.g, s) }
    });
    // the chain in order: (edge, forward?) with vertices between; an open chain starts at
    // one of its ends (a vertex of one chain edge)
    let n = chain.len();
    let mut ends: Vec<(usize, bool)> = Vec::new();
    for k in 0..n {
        for f in [true, false] {
            let v = st.e[chain[k].i()].v[if f { 0 } else { 1 }];
            let mut uses = 0;
            for c in chain {
                for &x in &st.e[c.i()].v {
                    uses += (x == v) as usize;
                }
            }
            if uses == 1 {
                ends.push((k, f));
            }
        }
    }
    let open = !ends.is_empty();
    if open && ends.len() != 2 {
        return Err(unsup(chain[0].0, 10.0));
    }
    // (an open chain from the end where its edge runs forward: the sides, and with them
    // the blend's orientation, follow the edges' own direction, as on a closed chain)
    let (k0, f0) = if open { ends.iter().copied().find(|e| e.1).unwrap_or(ends[0]) } else { (0, true) };
    let mut ord: Vec<(S, bool)> = alloc::vec![(chain[k0].fwd(), f0)];
    let mut used = alloc::vec![false; n];
    used[k0] = true;
    while ord.len() < n {
        let (le, lf) = *ord.last().unwrap();
        let ed = st.e[le.i()];
        let end = if lf { ed.v[1] } else { ed.v[0] };
        let k = (0..n).find(|&k| !used[k] && st.e[chain[k].i()].v.contains(&end)).ok_or(unsup(end, 10.0))?;
        used[k] = true;
        ord.push((chain[k].fwd(), st.e[chain[k].i()].v[0] == end));
    }
    let tail = |o: &(S, bool)| st.e[o.0.i()].v[if o.1 { 1 } else { 0 }];
    if !open && tail(&ord[n - 1]) != st.e[ord[0].0.i()].v[if ord[0].1 { 0 } else { 1 }] {
        return Err(unsup(chain[0].0, 10.0));
    }
    // vertex sections: one per vertex, the end's too on an open chain
    let nv = n + open as usize;
    let nxt = |i: usize| if open { i + 1 } else { (i + 1) % n };
    // (edge, parameter) of vertex i
    let vat = |i: usize| -> (S, f64) {
        let (e, f) = if i < n { ord[i] } else { (ord[n - 1].0, !ord[n - 1].1) };
        let ed = st.e[e.i()];
        (e, if f { ed.t[0] } else { ed.t[1] })
    };
    // convex (ball inside, s = 1) or concave
    let e0 = ord[0].0;
    let t0m = 0.5 * (st.e[e0.i()].t[0] + st.e[e0.i()].t[1]);
    let (n1, _) = crate::blend::frame_at(st, &faces[0], e0, t0m)?;
    let (_, i2) = crate::blend::frame_at(st, &faces[1], e0, t0m)?;
    let s = if dot(n1, i2) < 0.0 { 1.0 } else { -1.0 };
    // vertices: the chain's, each with its seam (if a face's seam ends there)
    let all: Vec<S> = st.explore(solid, Kind::Edge);
    let mut vinfo: Vec<(u32, Option<(usize, S)>)> = Vec::new();
    let mut pinch: Vec<bool> = Vec::new();
    for i in 0..nv {
        let (e, t) = vat(i);
        let v = if i < n { if ord[i].1 { st.e[e.i()].v[0] } else { st.e[e.i()].v[1] } } else { tail(&ord[n - 1]) };
        // an open chain's ends: the faces tangent there (their normals agree)
        if open && (i == 0 || i == n) {
            let (na, _) = crate::blend::frame_at(st, &faces[0], e, t)?;
            let (nb, _) = crate::blend::frame_at(st, &faces[1], e, t)?;
            if !ball || dot(na, nb) < 1.0 - 1e-9 {
                return Err(unsup(v, 24.0));
            }
            vinfo.push((v, None));
            pinch.push(true);
            continue;
        }
        pinch.push(false);
        let mut seam = None;
        for x in &all {
            let xe = st.e[x.i()];
            if !xe.v.contains(&v) || chain.iter().any(|c| c.idx() == x.idx()) {
                continue;
            }
            let k = (0..2).find(|&k| st.pcurve(*x, sides[k].s).map_or(false, |p| p[1] != NONE));
            match (k, seam) {
                (Some(k), None) if xe.c != NONE => seam = Some((k, *x)),
                _ => return Err(unsup(v, 11.0)),
            }
        }
        vinfo.push((v, seam));
    }
    // the parameters of an edge's point on both faces (reference for unwrapping)
    let uv_on = |st: &Store, e: S, t: f64| -> Option<[f64; 4]> {
        let mut x = [0.0; 4];
        for k in 0..2 {
            let pc = st.pcurve(e, sides[k].s)?;
            let c2 = if faces[k].rev && pc[1] != NONE { pc[1] } else { pc[0] };
            let q = eval::curve2_pt(&st.g, c2, t);
            x[2 * k] = q[0];
            x[2 * k + 1] = q[1];
        }
        Some(x)
    };
    let guess = |st: &Store, e: S, t: f64| -> Option<[f64; 4]> {
        let ce = eval::curve(&st.g, st.e[e.i()].c, t);
        guess_ball(st, &sides, r, s, ce.p, unit(ce.d1, 1e-300)?, uv_on(st, e, t)?)
    };
    // the chain as one parameter s (chain direction): edge i covers [sb[i], sb[i + 1]]
    let mut sb = alloc::vec![0.0];
    for &(e, _) in &ord {
        let ed = st.e[e.i()];
        sb.push(sb[sb.len() - 1] + abs(ed.t[1] - ed.t[0]));
    }
    let total = sb[n];
    let at = |s_: f64| -> (S, f64) {
        // a closed chain wraps into [0, total]
        let x = if open { s_.clamp(0.0, total) } else { s_ - crate::math::floor(s_ / total) * total };
        let i = (0..n).find(|&i| x <= sb[i + 1]).unwrap_or(n - 1);
        let (e, f) = ord[i];
        let ed = st.e[e.i()];
        (e, if f { ed.t[0] + (x - sb[i]) } else { ed.t[1] - (x - sb[i]) })
    };
    // a chamfer's section there
    let (ats, sbs) = (&at, &sb);
    let flat = |st: &Store, s_: f64| -> Option<Section> {
        let (e, t) = ats(s_);
        let ce = eval::curve(&st.g, st.e[e.i()].c, t);
        let m = March { st, sides, b, s, dir: 1.0, size };
        m.at(&Spot { x: uv_on(st, e, t)?, p: ce.p, d: unit(ce.d1, 1e-300)? })
    };
    // vertex sections, and where along the chain they lie
    let mut sstar: Vec<f64> = Vec::new();
    let mut vsec: Vec<Section> = Vec::new();
    for i in 0..nv {
        let (e, t) = vat(i);
        if pinch[i] {
            // the strip's width is nil: both contacts at the vertex, the centre r inside
            let x = uv_on(st, e, t).ok_or(unsup(e.0, 13.0))?;
            let p = st.v[vinfo[i].0 as usize].p;
            let (_, na) = point_normal(st, &sides[0], [x[0], x[1]]).ok_or(unsup(e.0, 13.0))?;
            vsec.push(Section { x, c: madd(p, na, -s * r), q: [p, p] });
            continue;
        }
        let cond = match vinfo[i].1 {
            None => station_cond(st, e, t),
            Some((k, sm)) => {
                let pc = st.pcurve(sm, sides[k].s).ok_or(unsup(sm.0, 12.0))?;
                let q = eval::curve2(&st.g, pc[0], st.e[sm.i()].t[0]);
                let rf = uv_on(st, e, t).ok_or(unsup(e.0, 13.0))?;
                // the seam line next to the edge point's parameters
                let mut o = q[0];
                let p = sides[k].per;
                for j in 0..2 {
                    if p[j] > 0.0 {
                        o[j] += round((rf[2 * k + j] - o[j]) / p[j]) * p[j];
                    }
                }
                Cond::Seam(k, o, q[1])
            }
        };
        if !ball {
            // on a seam: where the contact crosses it (secants)
            let g = |x: f64| -> Option<(f64, Section)> {
                let c = flat(st, x)?;
                Some((if let Cond::Seam(k, o, m) = cond {
                    // (parameters next to the seam's)
                    let mut y = [c.x[2 * k], c.x[2 * k + 1]];
                    for j in 0..2 {
                        if sides[k].per[j] > 0.0 && m[1 - j] != 0.0 {
                            y[j] += round((o[j] - y[j]) / sides[k].per[j]) * sides[k].per[j];
                        }
                    }
                    (y[0] - o[0]) * m[1] - (y[1] - o[1]) * m[0]
                } else { 0.0 }, c))
            };
            let (mut a, mut c) = (sbs[i], sbs[i] + 1e-3 * total);
            let (mut ga, mut sc) = g(a).ok_or(unsup(e.0, 15.0))?;
            if ga != 0.0 {
                let (mut gc, mut sd) = g(c).ok_or(unsup(e.0, 15.0))?;
                for _ in 0..40 {
                    if abs(gc) < abs(ga) {
                        core::mem::swap(&mut a, &mut c);
                        core::mem::swap(&mut ga, &mut gc);
                        core::mem::swap(&mut sc, &mut sd);
                    }
                    if abs(ga) <= 1e-13 || gc == ga {
                        break;
                    }
                    c = a - (ga * (c - a) / (gc - ga)).clamp(-0.1 * total, 0.1 * total);
                    (gc, sd) = g(c).ok_or(unsup(e.0, 15.0))?;
                }
                if abs(ga) > 1e-9 {
                    return Err(unsup(e.0, 15.0));
                }
            }
            let rf = uv_on(st, e, t).ok_or(unsup(e.0, 13.0))?;
            vsec.push(Section { x: near(sc.x, &sides, rf), ..sc });
            sstar.push(a);
            continue;
        }
        let x0 = guess(st, e, t).ok_or(unsup(e.0, 14.0))?;
        let sec = section(st, &sides, r, s, cond, x0, size).ok_or(unsup(e.0, 15.0))?;
        let rf = uv_on(st, e, t).ok_or(unsup(e.0, 13.0))?;
        vsec.push(Section { x: near(sec.x, &sides, rf), ..sec });
    }
    let cond_at = |st: &Store, s_: f64| {
        let (e, t) = at(s_);
        station_cond(st, e, t)
    };
    // where along the chain each vertex section lies (its centre in the normal plane):
    // a section held on a seam is not the one in the vertex's normal plane
    for (i, sec) in vsec.iter().enumerate().filter(|_| ball) {
        let g = |x: f64| match cond_at(st, x) {
            Cond::Plane(p, d) => dot(sub(sec.c, p), d),
            _ => 0.0,
        };
        let mut x = sb[i];
        for _ in 0..30 {
            let h = 1e-7 * total;
            let (f0, d0) = (g(x), (g(x + h) - g(x - h)) / (2.0 * h));
            if abs(d0) < 1e-300 {
                break;
            }
            let dx = (-f0 / d0).clamp(-0.25 * total, 0.25 * total);
            x += dx;
            if abs(dx) < 1e-13 * total {
                break;
            }
        }
        if abs(g(x)) > 1e-7 * size {
            return Err(unsup(vinfo[i].0, 22.0));
        }
        sstar.push(x);
    }
    // strips: stations between consecutive vertex sections, doubled until the midway
    // sections are within tolerance
    let mut strips: Vec<Strip> = Vec::new();
    for i in 0..n {
        let (sa, sb_) = (vsec[i], vsec[nxt(i)]);
        let s0 = sstar[i];
        let mut s1 = sstar[nxt(i)];
        if i + 1 == n && !open {
            s1 += total;
        }
        if !(s1 > s0) {
            return Err(unsup(vinfo[i].0, 23.0));
        }
        let mut m = 16usize;
        // the last round's stations and midway sections: the next round's even and odd ones
        let mut old: Vec<Section> = Vec::new();
        let mut mids: Vec<Option<Section>> = Vec::new();
        loop {
            let mut t = Vec::with_capacity(m + 1);
            let mut secs: Vec<Section> = Vec::with_capacity(m + 1);
            for k in 0..m + 1 {
                let sk = s0 + (s1 - s0) * k as f64 / m as f64;
                t.push(sk);
                if k == 0 {
                    secs.push(sa);
                } else if k == m {
                    let last = secs[m - 1].x;
                    secs.push(Section { x: near(sb_.x, &sides, last), ..sb_ });
                } else if !old.is_empty() && k % 2 == 0 {
                    let prev = secs[k - 1].x;
                    secs.push(Section { x: near(old[k / 2].x, &sides, prev), ..old[k / 2] });
                } else if let Some(Some(mid)) = mids.get(k / 2).filter(|_| k % 2 == 1) {
                    let prev = secs[k - 1].x;
                    secs.push(Section { x: near(mid.x, &sides, prev), ..*mid });
                } else {
                    let prev: Section = secs[k - 1];
                    let (e, te) = at(sk);
                    let rf = uv_on(st, e, te).ok_or(unsup(e.0, 13.0))?;
                    let cnd = cond_at(st, sk);
                    let sec = if ball {
                        section(st, &sides, r, s, cnd, near(prev.x, &sides, rf), size).or_else(|| guess(st, e, te).and_then(|g| section(st, &sides, r, s, cnd, g, size)))
                    } else {
                        flat(st, sk)
                    };
                    let sec = sec.ok_or(unsup(e.0, 16.0))?;
                    secs.push(Section { x: near(sec.x, &sides, prev.x), ..sec });
                }
            }
            let tau: Vec<f64> = crate::math::spread(0.0, 1.0, m);
            let mark = st.g.surfs.len();
            let sf = skin(&mut st.g, ball, &tau, &secs)?;
            let mut err: f64 = 0.0;
            let mut ang: f64 = 0.0;
            mids = Vec::with_capacity(m);
            for k in 0..m {
                let sm_ = 0.5 * (t[k] + t[k + 1]);
                // from between the neighbours (not from one of them: a pinch's nil section is
                // a singular start)
                let (xa, xb) = (secs[k].x, near(secs[k + 1].x, &sides, secs[k].x));
                let x0 = [0, 1, 2, 3].map(|j| 0.5 * (xa[j] + xb[j]));
                let Some(sec) = (if ball { section(st, &sides, r, s, cond_at(st, sm_), x0, size) } else { flat(st, sm_).map(|c| Section { x: near(c.x, &sides, x0), ..c }) }) else {
                    err = f64::INFINITY;
                    break;
                };
                mids.push(Some(sec));
                let um = (k as f64 + 0.5) / m as f64;
                for (kk, (vv, q)) in [(0.0, sec.q[0]), (1.0, sec.q[1])].into_iter().enumerate() {
                    let e = eval::surf(&st.g, sf, um, vv);
                    err = err.max(dist(e.p, q));
                    // tangency to the face there, as a distance at the radius: a blend is
                    // smooth with its faces (later work, an offset above all, relies on it)
                    if let (true, Some(nf), Some(np)) = (ball, point_normal(st, &sides[kk], [sec.x[2 * kk], sec.x[2 * kk + 1]]), unit(eval::normal(&e), 1e-300)) {
                        ang = ang.max(len(cross(nf.1, np)));
                    }
                }
                if ball {
                    err = err.max(abs(dist(eval::point(&st.g, sf, um, 0.5), sec.c) - r));
                }
            }
            st.g.surfs.truncate(mark);
            if (err <= 10.0 * tol && ang <= ANG) || m >= 512 {
                if err > 1e-4 * size {
                    return Err(unsup(ord[i].0 .0, 17.0));
                }
                strips.push(Strip { t, secs });
                break;
            }
            if mids.len() != m {
                mids.clear();
            }
            old = secs;
            m *= 2;
        }
    }
    // per strip, at its middle: the edge's and the contacts' (u, v) on both faces (for
    // the check of the trimmed faces at the end)
    let mut probes: Vec<([f64; 4], [f64; 4])> = Vec::new();
    for strip in &strips {
        let j = strip.t.len() / 2;
        let (e, te) = at(strip.t[j]);
        let ue = uv_on(st, e, te).ok_or(unsup(e.0, 13.0))?;
        probes.push((ue, near(strip.secs[j].x, &sides, ue)));
    }
    // geometry and topology (all in the chain's direction)
    let mut va: Vec<S> = Vec::new();
    let mut vb: Vec<S> = Vec::new();
    for (i, sec) in vsec.iter().enumerate() {
        if pinch[i] {
            // the vertex itself, kept (the other faces meeting there still use it)
            let v = S::new(Kind::Vertex, vinfo[i].0);
            va.push(v);
            vb.push(v);
            continue;
        }
        va.push(st.vertex(sec.q[0], tol)?);
        vb.push(st.vertex(sec.q[1], tol)?);
    }
    // arcs at the vertices (v: 0 at side 0, 1 at side 1); at a pinch a degenerate edge
    let mut arcs: Vec<S> = Vec::new();
    for (i, sec) in vsec.iter().enumerate() {
        if pinch[i] {
            // (the vertex holds its degenerate edge's tolerance)
            arcs.push(st.edge(NONE, 0.0, 1.0, va[i], vb[i], tol)?);
            crate::pcurve::raise_vtol(st, va[i], tol);
            continue;
        }
        let c = across(&mut st.g, ball, sec).filter(|_| len(sub(sec.q[0], sec.q[1])) > tol).ok_or(unsup(vinfo[i].0, 18.0))?;
        arcs.push(st.edge(c, 0.0, 1.0, va[i], vb[i], tol)?);
    }
    let mut c1s: Vec<S> = Vec::new();
    let mut c2s: Vec<S> = Vec::new();
    let mut patches: Vec<S> = Vec::new();
    for i in 0..n {
        let strip = &strips[i];
        let m = strip.t.len() - 1;
        let tau: Vec<f64> = crate::math::spread(0.0, 1.0, m);
        let sf = skin(&mut st.g, ball, &tau, &strip.secs)?;
        let (ia, ib) = (i, nxt(i));
        let mut cs = [S::NONE; 2];
        for k in 0..2 {
            let pts: Vec<f64> = strip.secs.iter().flat_map(|x| x.q[k]).collect();
            let uvs: Vec<f64> = strip.secs.iter().flat_map(|x| [x.x[2 * k], x.x[2 * k + 1]]).collect();
            let c3 = curve(&mut st.g, &tau, &pts, 3)?;
            let c2 = curve(&mut st.g, &tau, &uvs, 2)?;
            // tolerance: the curve against the face's surface along its pcurve
            let mut et: f64 = 0.0;
            for j in 0..4 * m {
                let u = (j as f64 + 0.5) / (4 * m) as f64;
                let q = eval::curve2_pt(&st.g, c2, u);
                et = et.max(dist(eval::point(&st.g, sides[k].s, q[0], q[1]), eval::curve_pt(&st.g, c3, u)));
            }
            let (v0, v1) = if k == 0 { (va[ia], va[ib]) } else { (vb[ia], vb[ib]) };
            let ce = st.edge(c3, 0.0, 1.0, v0, v1, (1.5 * et).max(tol))?;
            for v in [v0, v1] {
                crate::pcurve::raise_vtol(st, v, 1.5 * et);
            }
            st.add_pcurve(ce, sides[k].s, [c2, NONE])?;
            let lp = st.g.line2([0.0, k as f64], [1.0, 0.0])?;
            st.add_pcurve(ce, sf, [lp, NONE])?;
            cs[k] = ce;
        }
        c1s.push(cs[0]);
        c2s.push(cs[1]);
        // arcs' pcurves on this patch: u = 0 at the start vertex, u = 1 at the end
        for (ix, u) in [(ia, 0.0), (ib, 1.0)] {
            let lp = st.g.line2([u, 0.0], [0.0, 1.0])?;
            let a = arcs[ix];
            match st.pcurve(a, sf) {
                None => st.add_pcurve(a, sf, [lp, NONE])?,
                // a single closed edge: the arc is the patch's seam (u = 1 first)
                Some([first, _]) => st.set_pcurve(a, sf, if u == 1.0 { [lp, first] } else { [first, lp] }),
            }
        }
        let w = st.wire(&[cs[0], arcs[ib], cs[1].flip(), arcs[ia].flip()])?;
        let face = st.face(sf, &[w], tol)?;
        // outward: away from the ball's centre for a convex fillet, toward it for a concave
        let mid = &strip.secs[m / 2];
        let se = eval::surf(&st.g, sf, tau[m / 2], 0.5);
        let out = scale(sub(se.p, mid.c), s);
        patches.push(if dot(eval::normal(&se), out) < 0.0 { face.flip() } else { face });
    }
    // the two faces trimmed back: chain edges replaced by the contact edges, seams ending
    // at a chain vertex cut back to the contact vertex
    let mut newf: [S; 2] = [S::NONE; 2];
    for k in 0..2 {
        let f = sides[k].f;
        let mut wires: Vec<S> = Vec::new();
        let mut seam_new: Vec<(u32, S)> = Vec::new();
        for (i, vi) in vinfo.iter().enumerate().take(n) {
            if let Some((kk, sm)) = vi.1 {
                if kk != k {
                    continue;
                }
                let se = st.e[sm.i()];
                let p = if k == 0 { vsec[i].q[0] } else { vsec[i].q[1] };
                let (tp, _) = eval::project_curve(&st.g, se.c, se.t[0], se.t[1], p);
                let nv = if k == 0 { va[i] } else { vb[i] };
                let ne = if se.v[0] == vi.0 {
                    st.edge(se.c, tp, se.t[1], nv, S::new(Kind::Vertex, se.v[1]), se.tol)?
                } else {
                    st.edge(se.c, se.t[0], tp, S::new(Kind::Vertex, se.v[0]), nv, se.tol)?
                };
                let pc = st.pcurve(sm, sides[k].s).ok_or(unsup(sm.0, 12.0))?;
                st.add_pcurve(ne, sides[k].s, pc)?;
                seam_new.push((sm.idx(), ne));
            }
        }
        let fw: Vec<S> = st.kids(f.fwd()).to_vec();
        for w in fw {
            let es: Vec<S> = st.kids(w).to_vec();
            let mut ne: Vec<S> = Vec::new();
            for x in es {
                let rep = if let Some(i) = ord.iter().position(|o| o.0.idx() == x.idx()) {
                    // the contact edge runs in the chain's direction
                    (if k == 0 { c1s[i] } else { c2s[i] }).xor(x.rev() ^ !ord[i].1)
                } else if let Some(sn) = seam_new.iter().find(|s| s.0 == x.idx()) {
                    sn.1.xor(x.rev())
                } else {
                    x
                };
                ne.push(rep);
            }
            wires.push(st.wire(&ne)?.xor(w.rev()));
        }
        let ftol = st.f[f.i()].tol;
        newf[k] = st.face(sides[k].s, &wires, ftol)?.xor(f.rev());
    }
    // the shell
    let mut fs: Vec<S> = Vec::new();
    for f in mass::face_uses(st, solid) {
        if f.idx() == sides[0].f.idx() {
            fs.push(newf[0]);
        } else if f.idx() == sides[1].f.idx() {
            fs.push(newf[1]);
        } else {
            fs.push(f);
        }
    }
    fs.extend_from_slice(&patches);
    let sh = st.shell(&fs)?;
    let so = st.solid(&[sh])?;
    let rep = st.check(so);
    if !rep.ok() {
        return Err(rep.first.unwrap_or(unsup(so.0, 19.0)));
    }
    // each face trimmed back keeps the far side of its contact curve, not the strip: in
    // (u, v), at the middle of each strip, the point half way from the edge to the contact
    // is out of it and the point a tenth of that past the contact is in (a strip trimmed
    // to the wrong side would not; one crossing other edges fails the check above)
    // (one point a span: the probes lie a tenth of the strip's width or more from the
    // boundary, far beyond a span's chord error)
    for k in 0..2 {
        let loops = mass::uv_loops(st, newf[k], 1)?;
        for &(ue, x) in &probes {
            let (pe, pq) = ([ue[2 * k], ue[2 * k + 1]], [x[2 * k], x[2 * k + 1]]);
            let half = [0.5 * (pe[0] + pq[0]), 0.5 * (pe[1] + pq[1])];
            let past = [pq[0] + 0.1 * (pq[0] - pe[0]), pq[1] + 0.1 * (pq[1] - pe[1])];
            if mass::winding_uv(&loops, half) != 0 || mass::winding_uv(&loops, past) == 0 {
                return Err(unsup(so.0, 20.0));
            }
        }
    }
    Ok(so)
}

// ------------------------------------------------------------------ tools

/// The blend along one edge whose section changes, as a tool.
struct March<'a> {
    st: &'a Store,
    sides: [Side; 2],
    b: Blend,
    /// 1 convex, -1 concave
    s: f64,
    /// makes n1 x n2 run along the edge
    dir: f64,
    size: f64,
}

/// A point of the edge (or of its continuation, where the two surfaces still meet).
#[derive(Clone, Copy)]
struct Spot {
    x: [f64; 4],
    p: V3,
    d: V3,
}

impl March<'_> {
    /// The two surfaces' common point in the plane through p normal to d.
    fn spot(&self, p: V3, d: V3, x: [f64; 4]) -> Option<Spot> {
        let q = section(self.st, &self.sides, 0.0, 1.0, Cond::Plane(p, d), x, self.size)?;
        let (_, n1) = point_normal(self.st, &self.sides[0], [q.x[0], q.x[1]])?;
        let (_, n2) = point_normal(self.st, &self.sides[1], [q.x[2], q.x[3]])?;
        Some(Spot { x: near(q.x, &self.sides, x), p: q.c, d: scale(unit(cross(n1, n2), 1e-6)?, self.dir) })
    }

    /// On along the edge by h (one Runge-Kutta step, set back on both surfaces).
    fn on(&self, a: Spot, h: f64) -> Option<Spot> {
        let b = self.spot(madd(a.p, a.d, 0.5 * h), a.d, a.x)?;
        let c = self.spot(madd(a.p, b.d, 0.5 * h), b.d, b.x)?;
        let e = self.spot(madd(a.p, c.d, h), c.d, c.x)?;
        let k = add(add(a.d, scale(add(b.d, c.d), 2.0)), e.d);
        self.spot(madd(a.p, k, h / 6.0), e.d, e.x)
    }

    fn walk(&self, mut a: Spot, l: f64, n: usize) -> Option<Spot> {
        for _ in 0..n {
            a = self.on(a, l / n as f64)?;
        }
        Some(a)
    }

    /// The point of side k in the normal plane at a for which g is nil, from q0.
    fn foot(&self, k: usize, a: &Spot, q0: V3, g: impl Fn(V3) -> f64) -> Option<(V2, V3)> {
        let rf = [a.x[2 * k], a.x[2 * k + 1]];
        let sf = self.sides[k].s;
        let (u, v, _) = eval::invert(&self.st.g, sf, q0, Some(rf), [-1e9, 1e9, -1e9, 1e9]);
        let mut x = [u, v];
        for _ in 0..40 {
            let e = eval::surf(&self.st.g, sf, x[0], x[1]);
            let f = [dot(sub(e.p, a.p), a.d), g(e.p)];
            let h = 1e-6 * self.size;
            let gr = [0, 1, 2].map(|i| { let mut w = [0.0; 3]; w[i] = h; (g(add(e.p, w)) - g(sub(e.p, w))) / (2.0 * h) });
            let (a11, a12, a21, a22) = (dot(e.su, a.d), dot(e.sv, a.d), dot(e.su, gr), dot(e.sv, gr));
            let det = a11 * a22 - a12 * a21;
            if abs(det) < 1e-300 {
                return None;
            }
            let dx = [-(a22 * f[0] - a12 * f[1]) / det, -(a11 * f[1] - a21 * f[0]) / det];
            x = [x[0] + dx[0], x[1] + dx[1]];
            if len(madd(scale(e.su, dx[0]), e.sv, dx[1])) <= 1e-13 * self.size {
                let q = eval::point(&self.st.g, sf, x[0], x[1]);
                return (abs(g(q)) <= 1e-9 * self.size).then_some((x, q));
            }
        }
        None
    }

    /// The blend's section at a point of the edge.
    fn at(&self, a: &Spot) -> Option<Section> {
        let x = match self.b {
            Blend::Fillet(r) => {
                let x0 = guess_ball(self.st, &self.sides, r, self.s, a.p, a.d, a.x)?;
                let q = section(self.st, &self.sides, r, self.s, Cond::Plane(a.p, a.d), x0, self.size)?;
                return Some(Section { x: near(q.x, &self.sides, a.x), ..q });
            }
            Blend::Chamfer(d1, d2) => [d1, d2],
            Blend::ChamferAngle(d, _) => [d, d],
        };
        // the directions into the two faces
        let (_, n1) = point_normal(self.st, &self.sides[0], [a.x[0], a.x[1]])?;
        let (_, n2) = point_normal(self.st, &self.sides[1], [a.x[2], a.x[3]])?;
        let w = [n2, n1].map(|n| scale(n, -self.s));
        let n = [n1, n2];
        let into = [0, 1].map(|k| unit(sub(w[k], scale(n[k], dot(w[k], n[k]))), 1e-300));
        let (i1, i2) = (into[0]?, into[1]?);
        let (y1, q1) = self.foot(0, a, madd(a.p, i1, x[0]), |q| dist(q, a.p) - x[0])?;
        let (y2, q2) = if let Blend::ChamferAngle(d, t) = self.b {
            // on the line from the first contact at the angle to the first face
            let back = unit(sub(a.p, q1), 1e-300)?;
            let up = unit(sub(scale(n1, -self.s), scale(back, -self.s * dot(n1, back))), 1e-300)?;
            let m = sub(scale(up, cos(t)), scale(back, sin(t)));
            let c = dot(i1, i2);
            let l = d * sin(t) / sin(PI - t - acos(c.clamp(-1.0, 1.0)));
            self.foot(1, a, madd(a.p, i2, l), |q| dot(sub(q, q1), m))?
        } else {
            self.foot(1, a, madd(a.p, i2, x[1]), |q| dist(q, a.p) - x[1])?
        };
        Some(Section { x: near([y1[0], y1[1], y2[0], y2[1]], &self.sides, a.x), c: sub(add(q1, q2), a.p), q: [q1, q2] })
    }
}

/// The surface between the contacts of a chamfer's sections: straight across.
fn ruled(g: &mut Geo, tau: &[f64], secs: &[Section]) -> R<u32> {
    let row = |k: usize| -> Vec<f64> { secs.iter().flat_map(|x| x.q[k]).collect() };
    let (kn, a) = interp(tau, &row(0), 3)?;
    let (_, b) = interp(tau, &row(1), 3)?;
    let n = a.len() / 3;
    let cps: Vec<f64> = a.chunks(3).zip(b.chunks(3)).flat_map(|(a, b)| [a[0], a[1], a[2], b[0], b[1], b[2]]).collect();
    g.nurbs(2, [(kn.len() - n - 1) as u32, 1], [n as u32, 2], &cps, None, &kn, &[0.0, 0.0, 1.0, 1.0])
}

/// The blend through its sections: a fillet's (`ball`) or a chamfer's.
fn skin(g: &mut Geo, ball: bool, tau: &[f64], secs: &[Section]) -> R<u32> {
    if ball { surface(g, tau, secs) } else { ruled(g, tau, secs) }
}

/// One section's own line: the ball's arc or a chamfer's straight one.
fn across(g: &mut Geo, ball: bool, sec: &Section) -> Option<u32> {
    if ball {
        let (p, w) = arc(sec)?;
        g.bezier_curve(&p, Some(&[1.0, w, 1.0])).ok()
    } else {
        g.bezier_curve(&sec.q, None).ok()
    }
}

/// The tool of one edge whose section changes along it (two surfaces crossing in a free
/// curve), or of its part `rng`: the solid between the two faces, going on past the edge's ends by `ext`, and the
/// blend. Its sections are those of `fillet_loop`, or for a chamfer the points at its
/// distances from the edge in the plane normal to it.
pub(crate) fn tool(st: &mut Store, e: S, rng: [f64; 2], faces: &[EUse; 2], b: Blend, convex: bool, ext: [f64; 2], size: f64) -> R<S> {
    let no = |i: f64| Error::new(Code::Unsupported, e.0, i);
    let size = 1.0 + size;
    let tol = st.tol.lin;
    let sides = [0, 1].map(|k| {
        let f = faces[k].f;
        let s = st.f[f.i()].s;
        Side { f, s, per: eval::periods(&st.g, s) }
    });
    let mut ed = st.e[e.i()];
    ed.t = rng;
    let fillet = matches!(b, Blend::Fillet(_));
    // the edge's pcurves, and its parameters on both faces
    let mut pcs = [NONE; 2];
    for k in 0..2 {
        let pc = st.pcurve(e, sides[k].s).ok_or(no(13.0))?;
        pcs[k] = if faces[k].rev && pc[1] != NONE { pc[1] } else { pc[0] };
    }
    let uv = |st: &Store, t: f64| { let (a, b) = (eval::curve2_pt(&st.g, pcs[0], t), eval::curve2_pt(&st.g, pcs[1], t)); [a[0], a[1], b[0], b[1]] };
    let ends = {
        let mut m = March { st, sides, b, s: if convex { 1.0 } else { -1.0 }, dir: 1.0, size };
        let mut out = [Spot { x: [0.0; 4], p: [0.0; 3], d: [0.0; 3] }; 2];
        for k in 0..2 {
            let c = eval::curve(&st.g, ed.c, ed.t[k]);
            let d = unit(c.d1, 1e-300).ok_or(no(13.0))?;
            let x = m.spot(c.p, d, uv(st, ed.t[k])).ok_or(no(24.0))?;
            if k == 0 && dot(x.d, d) < 0.0 {
                m.dir = -1.0;
            }
            out[k] = Spot { d, ..x };
        }
        (out, m.dir)
    };
    let (ends, dir) = ends;
    // (the edge's length)
    let mut l = 0.0;
    for k in 0..256 {
        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * (k as f64 + 0.5) / 256.0;
        l += len(eval::curve(&st.g, ed.c, t).d1) * (ed.t[1] - ed.t[0]) / 256.0;
    }
    let total = l + ext[0] + ext[1];
    fn as_is<F: for<'a> Fn(&'a Store) -> March<'a>>(f: F) -> F {
        f
    }
    let march = as_is(|st| March { st, sides, b, s: if convex { 1.0 } else { -1.0 }, dir, size });
    // stations, doubled until the sections half way between are met
    let mut n = 8usize;
    let (spots, secs, sf) = loop {
        let h = total / n as f64;
        let found = (|| {
            let m = march(st);
            let mut a = m.walk(ends[0], -ext[0], if ext[0] > 0.0 { 8 } else { 0 })?;
            let mut spots = alloc::vec![a];
            let mut mids = Vec::new();
            for _ in 0..n {
                mids.push(m.at(&m.on(a, 0.5 * h)?)?);
                a = m.on(a, h)?;
                spots.push(a);
            }
            if ext[1] == 0.0 {
                // (exactly the end: the next tool of a chain starts there)
                spots[n] = Spot { x: near(ends[1].x, &sides, spots[n].x), ..ends[1] };
            }
            let mut secs: Vec<Section> = Vec::new();
            for a in &spots {
                secs.push(m.at(a)?);
            }
            Some((spots, secs, mids))
        })();
        let (spots, secs, mids) = found.ok_or(no(16.0))?;
        let tau: Vec<f64> = crate::math::spread(0.0, 1.0, n);
        let mark = st.g.surfs.len();
        let sf = skin(&mut st.g, fillet, &tau, &secs)?;
        let (mut err, mut ang) = (0.0f64, 0.0f64);
        for (k, sec) in mids.iter().enumerate() {
            let um = (k as f64 + 0.5) / n as f64;
            for (j, v) in [0.0, 1.0].into_iter().enumerate() {
                let q = eval::surf(&st.g, sf, um, v);
                err = err.max(dist(q.p, sec.q[j]));
                if let (true, Some(nf), Some(np)) = (fillet, point_normal(st, &sides[j], [sec.x[2 * j], sec.x[2 * j + 1]]), unit(eval::normal(&q), 1e-300)) {
                    ang = ang.max(len(cross(nf.1, np)));
                }
            }
        }
        if err <= tol && ang <= ANG || n >= 256 {
            if err > 1e-5 * size {
                return Err(no(17.0));
            }
            break (spots, secs, sf);
        }
        st.g.surfs.truncate(mark);
        n *= 2;
    };
    // an edge through points on side k (and side j)
    let through = |st: &mut Store, x: &[[f64; 4]], p: &[V3], on: &[usize], v: [S; 2]| -> R<S> {
        let m = p.len() - 1;
        let tau: Vec<f64> = crate::math::spread(0.0, 1.0, m);
        let c3 = curve(&mut st.g, &tau, p.as_flattened(), 3)?;
        let mut et = tol;
        let mut c2 = [NONE; 2];
        for &k in on {
            let q: Vec<f64> = x.iter().flat_map(|x| [x[2 * k], x[2 * k + 1]]).collect();
            c2[k] = curve(&mut st.g, &tau, &q, 2)?;
            for j in 0..4 * m {
                let u = (j as f64 + 0.5) / (4 * m) as f64;
                let q = eval::curve2_pt(&st.g, c2[k], u);
                et = et.max(1.5 * dist(eval::point(&st.g, sides[k].s, q[0], q[1]), eval::curve_pt(&st.g, c3, u)));
            }
        }
        let e = held(st, c3, [0.0, 1.0], v, et)?;
        for v in v {
            crate::pcurve::raise_vtol(st, v, et);
        }
        for &k in on {
            st.add_pcurve(e, sides[k].s, [c2[k], NONE])?;
        }
        Ok(e)
    };
    // the contact edges
    let mut qv = [[S::NONE; 2]; 2];
    let mut cs = [S::NONE; 2];
    let xs: Vec<[f64; 4]> = secs.iter().map(|x| x.x).collect();
    for k in 0..2 {
        qv[k] = [st.vertex(secs[0].q[k], tol)?, st.vertex(secs[n].q[k], tol)?];
        let p: Vec<V3> = secs.iter().map(|x| x.q[k]).collect();
        cs[k] = through(st, &xs, &p, &[k], qv[k])?;
        let lp = st.g.line2([0.0, k as f64], [1.0, 0.0])?;
        st.add_pcurve(cs[k], sf, [lp, NONE])?;
    }
    // the two ends: in the plane of the section, each with the point of the edge's line
    // there, a cut across both faces and the section itself
    let mut tip = [S::NONE; 2];
    let mut caps = Vec::new();
    let mut cuts = [[S::NONE; 2]; 2];
    let mut arcs = [S::NONE; 2];
    let mut line: [Vec<Spot>; 2] = [Vec::new(), Vec::new()];
    let mut t = ed.t;
    for i in 0..2 {
        let (a, sec) = if i == 0 { (spots[0], secs[0]) } else { (spots[n], secs[n]) };
        let nz = unit(cross(sub(sec.q[0], sec.c), sub(sec.q[1], sec.c)), 1e-300).ok_or(no(18.0))?;
        let nz = if dot(nz, a.d) < 0.0 { scale(nz, -1.0) } else { nz };
        let end = march(st).spot(sec.q[0], nz, a.x).ok_or(no(18.0))?;
        tip[i] = st.vertex(end.p, tol)?;
        // how far past the edge's end (along it)
        let out = if i == 0 { -1.0 } else { 1.0 };
        let mut far = ext[i];
        for _ in 0..8 {
            let w = march(st).walk(ends[i], out * far, 8).ok_or(no(18.0))?;
            let c = dot(w.d, nz);
            if abs(c) < 0.05 {
                return Err(no(18.0));
            }
            far += out * dot(sub(end.p, w.p), nz) / c;
        }
        if far > 10.0 * tol {
            let mut w = ends[i];
            line[i].push(w);
            for _ in 0..16 {
                w = march(st).on(w, out * far / 16.0).ok_or(no(18.0))?;
                line[i].push(w);
            }
            line[i][16] = Spot { x: near(end.x, &sides, w.x), ..end };
        } else {
            t[i] = eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], end.p).0;
        }
        for k in 0..2 {
            let (x0, x1) = ([end.x[2 * k], end.x[2 * k + 1]], [sec.x[2 * k], sec.x[2 * k + 1]]);
            let mut x = Vec::new();
            let mut p = Vec::new();
            for j in 0..13 {
                let f = j as f64 / 12.0;
                let mut u = [x0[0] + (x1[0] - x0[0]) * f, x0[1] + (x1[1] - x0[1]) * f];
                for _ in 0..if j % 12 == 0 { 0 } else { 20 } {
                    let q = eval::surf(&st.g, sides[k].s, u[0], u[1]);
                    let (g, a, b) = (dot(sub(q.p, sec.q[0]), nz), dot(q.su, nz), dot(q.sv, nz));
                    // (the shortest way back into the plane)
                    let w = unit(sub(nz, scale(unit(cross(q.su, q.sv), 1e-300).unwrap_or(nz), dot(nz, unit(cross(q.su, q.sv), 1e-300).unwrap_or(nz)))), 1e-12).ok_or(no(18.0))?;
                    let (e, f, h) = (dot(q.su, q.su), dot(q.su, q.sv), dot(q.sv, q.sv));
                    let det = e * h - f * f;
                    let (c, d) = (dot(q.su, w), dot(q.sv, w));
                    let du = [(h * c - f * d) / det, (e * d - f * c) / det];
                    let l = -g / (a * du[0] + b * du[1]);
                    u = [u[0] + l * du[0], u[1] + l * du[1]];
                }
                let q = eval::point(&st.g, sides[k].s, u[0], u[1]);
                let mut y = [0.0; 4];
                y[2 * k] = u[0];
                y[2 * k + 1] = u[1];
                x.push(y);
                p.push(q);
            }
            cuts[i][k] = through(st, &x, &p, &[k], [tip[i], qv[k][i]])?;
        }
        let c = across(&mut st.g, fillet, &sec).ok_or(no(18.0))?;
        arcs[i] = held(st, c, [0.0, 1.0], [qv[0][i], qv[1][i]], tol)?;
        let lp = st.g.line2([i as f64, 0.0], [0.0, 1.0])?;
        st.add_pcurve(arcs[i], sf, [lp, NONE])?;
        caps.push(Frame::new(sec.q[0], nz, Some(sub(sec.q[1], sec.q[0]))).ok_or(no(18.0))?);
    }
    // the edge itself between its ends' continuations
    let mut along = Vec::new();
    let v: Vec<S> = (0..2).map(|i| if line[i].is_empty() { Ok(tip[i]) } else { st.vertex(ends[i].p, tol) }).collect::<R<_>>()?;
    if !(t[1] > t[0]) {
        return Err(no(18.0));
    }
    for i in 0..2 {
        if i == 1 {
            let m = held(st, ed.c, t, [v[0], v[1]], ed.tol.max(tol))?;
            for k in 0..2 {
                st.add_pcurve(m, sides[k].s, [pcs[k], NONE])?;
            }
            along.push(m);
        }
        if !line[i].is_empty() {
            let x: Vec<[f64; 4]> = line[i].iter().map(|x| x.x).collect();
            let p: Vec<V3> = line[i].iter().map(|x| x.p).collect();
            let c = through(st, &x, &p, &[0, 1], [v[i], tip[i]])?;
            along.push(if i == 0 { c.flip() } else { c });
        }
    }
    let mut fs = Vec::new();
    for k in 0..2 {
        let mut w = along.clone();
        w.extend_from_slice(&[cuts[1][k], cs[k].flip(), cuts[0][k].flip()]);
        fs.push(patch(st, sides[k].s, &w, tol)?);
    }
    fs.push(patch(st, sf, &[cs[0], arcs[1], cs[1].flip(), arcs[0].flip()], tol)?);
    for i in 0..2 {
        let w = [cuts[i][0], arcs[i], cuts[i][1].flip()];
        let s = st.g.plane(caps[i])?;
        for x in w {
            let c2 = crate::pcurve::compute(st, x.fwd(), s)?;
            st.add_pcurve(x.fwd(), s, [c2, NONE])?;
        }
        fs.push(patch(st, s, &w, tol)?);
    }
    crate::build::orient_faces(st, &mut fs);
    let mut sh = st.shell(&fs)?;
    if mass::volume(st, sh)? < 0.0 {
        let fl: Vec<S> = fs.iter().map(|f| f.flip()).collect();
        sh = st.shell(&fl)?;
    }
    let so = st.solid(&[sh])?;
    let rep = st.check(so);
    if rep.ok() { Ok(so) } else { Err(rep.first.unwrap_or(no(19.0))) }
}

/// An edge whose vertices' tolerances take in how far its curve ends from them.
fn held(st: &mut Store, c: u32, t: [f64; 2], v: [S; 2], tol: f64) -> R<S> {
    for k in 0..2 {
        let d = dist(eval::curve_pt(&st.g, c, t[k]), st.v[v[k].i()].p);
        crate::pcurve::raise_vtol(st, v[k], tol.max(1.01 * d));
    }
    st.edge(c, t[0], t[1], v[0], v[1], tol)
}

/// A face of one loop, whichever way round it is given.
fn patch(st: &mut Store, s: u32, es: &[S], tol: f64) -> R<S> {
    let w = st.wire(es)?;
    let f = st.face(s, &[w], tol)?;
    let l = mass::uv_loops(st, f, 2)?;
    if crate::valid::area2(&l[0]) > 0.0 {
        return Ok(f);
    }
    let r: Vec<S> = es.iter().rev().map(|e| e.flip()).collect();
    let w = st.wire(&r)?;
    st.face(s, &[w], tol)
}
