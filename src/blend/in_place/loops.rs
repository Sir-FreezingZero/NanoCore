//! Loops of edge uses.

use super::*;

/// The vertex an edge use starts from.
pub(super) fn tail(st: &Store, u: S) -> u32 {
    st.e[u.i()].v[u.rev() as usize]
}

/// The vertex an edge use leads to.
pub(super) fn head(st: &Store, u: S) -> u32 {
    st.e[u.i()].v[!u.rev() as usize]
}

/// The edge used so that it starts from vertex v.
pub(super) fn from(st: &Store, x: S, v: u32) -> S {
    if st.e[x.i()].v[0] == v { x } else { x.flip() }
}

/// The closed loop of all these edges, starting with the use `first` and turning the others
/// as they come.
pub(super) fn chained(st: &Store, first: S, mut rest: Vec<S>) -> R<Vec<S>> {
    let (mut out, mut at) = (alloc::vec![first], head(st, first));
    while !rest.is_empty() {
        let k = or_decline(rest.iter().position(|x| st.e[x.i()].v.contains(&at)))?;
        let next = from(st, rest.remove(k), at);
        at = head(st, next);
        out.push(next);
    }
    if at == tail(st, first) { Ok(out) } else { decline() }
}

/// The closed loops these edge uses (each in its own direction) make: one way on at every
/// vertex.
pub(super) fn loops_of(st: &Store, mut uses: Vec<S>) -> R<Vec<Vec<S>>> {
    let mut loops = Vec::new();
    while !uses.is_empty() {
        let mut one = alloc::vec![uses.remove(0)];
        loop {
            let at = head(st, one[one.len() - 1]);
            if at == tail(st, one[0]) {
                break;
            }
            let next: Vec<usize> = (0..uses.len()).filter(|&k| tail(st, uses[k]) == at).collect();
            let [k] = next[..] else { return decline() };
            one.push(uses.remove(k));
        }
        loops.push(one);
    }
    Ok(loops)
}

/// Vector area of a loop of edge uses (sampled): its direction is the loop's normal by the
/// right-hand rule.
pub(super) fn loop_area(st: &Store, lp: &[S]) -> V3 {
    let mut pts: Vec<V3> = Vec::new();
    for u in lp {
        let ed = st.e[u.i()];
        if ed.c == NONE {
            continue;
        }
        for j in 0..8 {
            let k = j as f64 / 8.0;
            let t = if u.rev() { ed.t[1] - (ed.t[1] - ed.t[0]) * k } else { ed.t[0] + (ed.t[1] - ed.t[0]) * k };
            pts.push(eval::curve_pt(&st.g, ed.c, t));
        }
    }
    let mut a = [0.0; 3];
    for i in 0..pts.len() {
        a = add(a, cross(pts[i], pts[(i + 1) % pts.len()]));
    }
    scale(a, 0.5)
}

/// Pcurves on surface s for a loop of edge uses, continuous in (u, v) round the loop:
/// edges that have one keep it (the loop starts from the first of them), new ones are
/// computed and shifted by whole periods to follow on. Declines where a kept one would
/// have to move.
pub(super) fn loop_pcurves(st: &mut Store, s: u32, lp: &[S], wrev: bool) -> R<()> {
    let per = eval::periods(&st.g, s);
    let mut pc: Vec<(u32, bool)> = Vec::new();
    for x in lp {
        match st.pcurve(*x, s) {
            // (a seam's use against its own direction in the face goes by the second)
            Some(c) => pc.push((if x.rev() ^ wrev && c[1] != NONE { c[1] } else { c[0] }, true)),
            None => {
                if lp.iter().filter(|y| y.idx() == x.idx()).count() != 1 {
                    return decline();
                }
                pc.push((crate::pcurve::compute(st, *x, s)?, false))
            }
        }
    }
    let ends = |st: &Store, x: S, c: u32| -> (V2, V2) {
        let ed = st.e[x.i()];
        let (a, b) = (eval::curve2_pt(&st.g, c, ed.t[0]), eval::curve2_pt(&st.g, c, ed.t[1]));
        if x.rev() { (b, a) } else { (a, b) }
    };
    let n = lp.len();
    let k0 = pc.iter().position(|x| x.1).unwrap_or(0);
    for i in 1..n {
        let (j, pj) = ((k0 + i) % n, (k0 + i - 1) % n);
        let prev_end = ends(st, lp[pj], pc[pj].0).1;
        let start = ends(st, lp[j], pc[j].0).0;
        let mut sh = [0.0; 2];
        for k in 0..2 {
            if per[k] > 0.0 {
                sh[k] = per[k] * round((prev_end[k] - start[k]) / per[k]);
            }
        }
        if sh != [0.0, 0.0] {
            if pc[j].1 {
                return decline();
            }
            pc[j].0 = crate::pcurve::shifted(&mut st.g, pc[j].0, sh)?;
        }
    }
    for (x, (c, kept)) in lp.iter().zip(pc) {
        if !kept {
            st.add_pcurve(x.fwd(), s, [c, NONE])?;
        }
    }
    Ok(())
}
