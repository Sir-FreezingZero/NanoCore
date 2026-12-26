//! Walls of a prism that go on along a face of the body it grows from.
//!
//! Where a face is pushed into its body, the walls run along the faces beside it (a plate's
//! sides, the wall of a hole in it). Such a wall is made on that very surface: the two are then
//! one to the Boolean that follows, where a surface of its own, a rounding error or a file's
//! tolerance away from it, would cross it over and over.

use super::*;
use crate::pcurve;

/// The faces of `body` beside face `prof`: edge -> face.
pub(super) fn beside(st: &Store, body: S, prof: S) -> M {
    let edges = st.explore(prof, Kind::Edge);
    let mut out = M::default();
    for f in mass::face_uses(st, body) {
        if f.idx() != prof.idx() {
            for e in st.explore(f, Kind::Edge).into_iter().filter(|e| edges.iter().any(|x| x.idx() == e.idx())) {
                out.set(e.idx(), f.idx());
            }
        }
    }
    out
}

/// The four edges of a wall: the profile's, the same at the far end, and those from its start
/// and its end vertex across.
pub(super) struct Sides {
    pub near: S,
    pub far: S,
    pub across: [S; 2],
}

/// The wall swept from an edge by `vec`, on the surface of the face f beside it. None if it
/// does not lie on that surface.
pub(super) fn wall(st: &mut Store, f: S, sides: &Sides, vec: V3) -> R<Option<S>> {
    let s = st.f[f.i()].s;
    let ed = st.e[sides.near.i()];
    let Some([near, NONE]) = st.pcurve(sides.near, s) else { return Ok(None) };
    if !holds(st, s, sides.near, vec) {
        return Ok(None);
    }
    let period = eval::periods(&st.g, s);
    let at = |st: &Store, c: u32, t: f64| eval::curve2_pt(&st.g, c, t);
    // the pcurve of an edge, on the turn of the surface where it is at `from` at parameter t
    let lifted = |st: &mut Store, e: S, t: f64, from: V2| -> R<u32> {
        let c = match st.pcurve(e, s) {
            Some(c) => c[0],
            None => pcurve::compute(st, e, s)?,
        };
        let by = whole_periods(period, at(st, c, t), from);
        pcurve::shifted(&mut st.g, c, by)
    };
    let l = len(vec);
    let ends = ed.t.map(|t| at(st, near, t));
    let across = [lifted(st, sides.across[0], 0.0, ends[0])?, lifted(st, sides.across[1], 0.0, ends[1])?];
    let corner = at(st, across[0], l);
    let far = lifted(st, sides.far, ed.t[0], corner)?;
    if whole_periods(period, at(st, far, ed.t[1]), at(st, across[1], l)) != [0.0; 2] {
        return Ok(None);
    }
    // the way round that has the wall on its left
    let mut round: Vec<V2> = Vec::new();
    for k in 0..17 {
        round.push(at(st, near, ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 16.0));
    }
    for k in 0..17 {
        round.push(at(st, far, ed.t[1] + (ed.t[0] - ed.t[1]) * k as f64 / 16.0));
    }
    let area: f64 = (0..round.len()).map(|i| { let (a, b) = (round[i], round[(i + 1) % round.len()]); a[0] * b[1] - a[1] * b[0] }).sum();
    let left = area > 0.0;
    st.add_pcurve(sides.far, s, [far, NONE])?;
    // (an edge across is gone along at the near edge's end if the wall is on the left, else at
    // its start; the other one back)
    let (go, back) = if left { (1, 0) } else { (0, 1) };
    if sides.across[0] == sides.across[1] {
        st.set_pcurve(sides.across[0], s, [across[go], across[back]]);
    } else {
        for k in [go, back] {
            let (e, c) = (sides.across[k], across[k]);
            match st.pcurve(e, s) {
                None => st.add_pcurve(e, s, [c, NONE])?,
                // (the wall next to this one is on the same surface: a turn away, the edge
                // between them is a seam)
                Some([other, NONE]) => {
                    if whole_periods(period, at(st, other, 0.0), at(st, c, 0.0)) != [0.0; 2] {
                        st.set_pcurve(e, s, if k == go { [c, other] } else { [other, c] });
                    }
                }
                Some(_) => return Ok(None),
            }
        }
    }
    let around = [sides.near.xor(!left), sides.across[go], sides.far.xor(left), sides.across[back].flip()];
    let w = st.wire(&around)?;
    Ok(Some(st.face(s, &[w], st.f[f.i()].tol)?))
}

/// Whether an edge swept by `vec` stays on surface s, as nearly as the edge itself lies on it
/// or to ten times the tolerance: files round directions, and a wall that
/// leaves its neighbour by that little would neither lie on it nor cross it. (Its edges take the
/// gap into their tolerances.)
fn holds(st: &Store, s: u32, e: S, vec: V3) -> bool {
    let ed = &st.e[e.i()];
    let reach = 10.0 * st.tol.lin + 2.0 * ed.tol;
    let mut hint = None;
    // (the far end first: there it is off soonest)
    [1.0, 0.5, 0.75, 0.25].iter().all(|x| {
        (0..9).all(|k| {
            let p = madd(eval::curve_pt(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 8.0), vec, *x);
            let (uv, off) = st.g.nearest(s, p, hint);
            hint = Some(uv);
            off <= reach
        })
    })
}
