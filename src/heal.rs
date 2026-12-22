//! Shape healing: sewing (BRepBuilderAPI_Sewing) and wire gap fixing (ShapeFix_Wire).
//! Orientation fixing is `build::orient_faces` / `build::oriented_shell`.
//!
//! Sewing: vertices of all faces within the tolerance merge (the kept vertex's tolerance
//! grows to cover them); edges with the same merged end vertices whose midpoints agree
//! within the tolerance merge into one; faces are rebuilt on the merged edges (pcurves of
//! a merged edge are computed on each face's surface and lifted onto the original's);
//! faces connected by edges with exactly two uses form shells, closed shells become
//! outward solids. Partial overlaps (T-junctions) are not split: such edges stay free.
//!
//! Gap fixing: loose edges are chained greedily (reversed where needed); a gap up to the
//! tolerance is closed by moving the next edge onto the previous edge's vertex (raising
//! its tolerance), a gap up to `max_gap` is bridged by a line edge, larger gaps fail.

use crate::build;
use crate::err::{fail, Code, Error, R, NONE};
use crate::eval;
use crate::geom::Curve;
use crate::mass;
use crate::math::*;
use crate::topo::{IdMap, Kind, Store, S};
use alloc::vec::Vec;

fn raise(st: &mut Store, v: u32, d: f64) {
    crate::pcurve::raise_vtol(st, S::new(Kind::Vertex, v), d);
}

/// Sew the faces of `shapes` (faces, shells, solids or compounds) within `tol`.
pub fn sew(st: &mut Store, shapes: &[S], tol: f64) -> R<S> {
    if shapes.is_empty() || !(tol > 0.0) {
        return fail(Code::InvalidArg, NONE, tol);
    }
    let mut faces: Vec<S> = Vec::new();
    for &s in shapes {
        st.chk(s, None)?;
        if s.kind() == Kind::Face {
            faces.push(s);
        } else {
            faces.extend(mass::face_uses(st, s));
        }
    }
    if faces.is_empty() {
        return fail(Code::InvalidArg, NONE, 0.0);
    }
    let mark = st.mark();
    let r = sew_faces(st, &faces, tol);
    if r.is_err() {
        let _ = st.rollback(mark);
    }
    r
}

/// Whether s is good solids and nothing else.
fn sound(st: &Store, s: S) -> bool {
    let mut n = 0;
    for x in st.explore(s, Kind::Solid) {
        if !st.check(x).ok() {
            return false;
        }
        n += st.explore(x, Kind::Face).len();
    }
    n > 0 && n == st.explore(s, Kind::Face).len()
}

/// A damaged import made into solids (ShapeFix + sewing): its faces sewn, with growing
/// tolerance up to `tol`, until they close; flat openings that no sewing closes are capped.
/// The shape itself when it is sound; the best sewn state when nothing closes it.
pub fn repair(st: &mut Store, s: S, tol: f64) -> R<S> {
    st.chk(s, None)?;
    if sound(st, s) {
        return Ok(s);
    }
    let mut last = fail(Code::NotClosed, s.0, 0.0);
    let mut t = min(tol, 1e-4);
    loop {
        let mark = st.mark();
        match sew(st, &[s], t) {
            Ok(r) if sound(st, r) => return Ok(r),
            Ok(r) => {
                match cap(st, r, t) {
                    Ok(c) if sound(st, c) => return Ok(c),
                    _ => {}
                }
                last = Ok(r);
            }
            Err(e) => {
                st.rollback(mark)?;
                if last.is_err() {
                    last = Err(e);
                }
            }
        }
        if t >= tol {
            return last;
        }
        t = min(tol, 10.0 * t);
    }
}

/// The simple openings of sewn faces closed. Two circles round one axis are the ends of one
/// missing cylinder or cone (a hole's wall: likelier than two missing caps, which would plug
/// the hole); any other closed run of edges used once that lies in a plane gets a flat face.
fn cap(st: &mut Store, s: S, tol: f64) -> R<S> {
    let mut faces = mass::face_uses(st, s);
    let mut uses: Vec<u32> = Vec::new();
    for f in &faces {
        for w in st.kids(f.fwd()) {
            uses.extend(st.kids(*w).iter().filter(|e| st.e[e.i()].c != NONE).map(|e| e.idx()));
        }
    }
    sort_by(&mut uses, |a, b| a < b);
    let free: Vec<S> = (0..uses.len()).filter(|&i| (i == 0 || uses[i - 1] != uses[i]) && uses.get(i + 1) != Some(&uses[i])).map(|i| S::new(Kind::Edge, uses[i])).collect();
    let n = faces.len();
    let runs = build::runs_of(st, free)?;
    let mut round: Vec<(usize, Frame, V3)> = Vec::new(); // (run, circle's frame, a point on it)
    for (i, w) in runs.iter().enumerate() {
        let es = st.kids(*w);
        let ed = st.e[es[0].i()];
        if let (1, Curve::Conic { f, a, b }) = (es.len(), st.g.curves[ed.c as usize]) {
            if ed.v[0] == ed.v[1] && abs(a - b) <= tol {
                round.push((i, f, st.v[ed.v[0] as usize].p));
            }
        }
    }
    let mut done = alloc::vec![false; runs.len()];
    for i in 0..round.len() {
        // the nearest circle on the same axis
        let (ri, f, p) = round[i];
        let mut best: Option<(f64, usize)> = None;
        for &(rj, g, _) in &round {
            let d = sub(g.o, f.o);
            let h = dot(d, f.z);
            if rj != ri && !done[ri] && !done[rj] && abs(h) > tol && len(cross(d, f.z)) <= 2.0 * tol && abs(dot(f.z, g.z)) > 1.0 - 1e-6 && best.map_or(true, |b| abs(h) < b.0) {
                best = Some((abs(h), rj));
            }
        }
        let Some((_, rj)) = best else { continue };
        let ed = st.e[st.kids(runs[rj])[0].i()];
        let Curve::Conic { f: g, a, .. } = st.g.curves[ed.c as usize] else { continue };
        let x = unit(sub(p, f.o), 1e-300).unwrap_or(f.x);
        let q = madd(g.o, x, a);
        let l = build::polygon(st, &[p, q], false)?;
        faces.push(build::revolve(st, st.kids(l)[0], f.o, f.z, TAU)?);
        done[ri] = true;
        done[rj] = true;
    }
    for (i, w) in runs.into_iter().enumerate() {
        if done[i] {
            continue;
        }
        let mark = st.mark();
        match build::planar_face(st, &[w]) {
            Ok(f) => faces.push(f),
            Err(_) => st.rollback(mark)?,
        }
    }
    if faces.len() == n {
        return fail(Code::NotClosed, s.0, 0.0);
    }
    sew(st, &faces, tol)
}

fn sew_faces(st: &mut Store, faces: &[S], tol: f64) -> R<S> {
    // 1. vertices
    let mut pool: Vec<(V3, u32)> = Vec::new();
    let mut canon = IdMap::new(64);
    for &f in faces {
        for v in st.explore(f, Kind::Vertex) {
            if canon.get(v.idx()).is_some() {
                continue;
            }
            let p = st.v[v.i()].p;
            let vt = st.v[v.i()].tol;
            let found = pool.iter().find(|(q, w)| dist(*q, p) <= tol + vt + st.v[*w as usize].tol).map(|x| x.1);
            let c = match found {
                Some(w) => {
                    let d = dist(st.v[w as usize].p, p) + vt;
                    raise(st, w, d * 1.01);
                    w
                }
                None => {
                    pool.push((p, v.idx()));
                    v.idx()
                }
            };
            canon.insert(v.idx(), c);
        }
    }
    let cv = |v: u32| canon.get(v).unwrap_or(v);
    // 1b. a vertex inside an edge (another face's edge ends there: a T-junction) splits
    // it, so the coincident pieces of the two sides end at the same vertices and pair
    let mut splits: Vec<(u32, Vec<(f64, u32)>)> = Vec::new();
    {
        let mut seen = IdMap::new(64);
        for &f in faces {
            for e in st.explore(f, Kind::Edge) {
                if seen.get(e.idx()).is_some() {
                    continue;
                }
                seen.insert(e.idx(), 1);
                let ed = st.e[e.i()];
                if ed.c == NONE {
                    continue;
                }
                let (a, b) = (cv(ed.v[0]), cv(ed.v[1]));
                // (a B-spline's control hull bounds it, cheaply)
                let bx = match eval::curve_hull(&st.g, ed.c, ed.t[0], ed.t[1]) {
                    Some(b) => b,
                    None => mass::bbox(st, e)?,
                };
                let mut sp: Vec<(f64, u32)> = Vec::new();
                for &(p, w) in &pool {
                    if w == a || w == b {
                        continue;
                    }
                    let r = tol + ed.tol + st.v[w as usize].tol;
                    if (0..3).any(|k| p[k] < bx[k] - r || p[k] > bx[k + 3] + r) {
                        continue;
                    }
                    let (t, d) = eval::project_curve(&st.g, ed.c, ed.t[0], ed.t[1], p);
                    if d <= r && t > ed.t[0] && t < ed.t[1] && dist(p, st.v[a as usize].p) > r && dist(p, st.v[b as usize].p) > r {
                        sp.push((t, w));
                    }
                }
                if !sp.is_empty() {
                    crate::math::sort_by(&mut sp, |x, y| x.0 < y.0);
                    splits.push((e.idx(), sp));
                }
            }
        }
    }
    // 2. edges: (key, canonical edge, midpoint)
    let mut reg: Vec<(u64, S, V3)> = Vec::new();
    let mut emap = IdMap::new(64); // original edge idx -> canonical edge (S, same direction bit)
    let mut pieces: Vec<(u32, Vec<u32>)> = Vec::new(); // split edges: canonical pieces in order
    for &f in faces {
        for e in st.explore(f, Kind::Edge) {
            if emap.get(e.idx()).is_some() {
                continue;
            }
            let ed = st.e[e.i()];
            let (a, b) = (cv(ed.v[0]), cv(ed.v[1]));
            if ed.c == NONE {
                // degenerate: local to its face, moved onto the merged vertex
                let ne = if a == ed.v[0] { e.fwd() } else { copy_edge(st, e.fwd(), a, b)? };
                emap.insert(e.idx(), ne.0);
                continue;
            }
            if let Some((_, sp)) = splits.iter().find(|x| x.0 == e.idx()) {
                // pieces on the same curve and parameters (the pcurves serve as they are),
                // each registered like an edge of its own
                let mut ts = alloc::vec![(ed.t[0], a)];
                ts.extend(sp.iter().copied());
                ts.push((ed.t[1], b));
                let mut ps: Vec<u32> = Vec::new();
                for k in 0..ts.len() - 1 {
                    let ((ta, va), (tb, vb)) = (ts[k], ts[k + 1]);
                    let x = st.edge(ed.c, ta, tb, S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb), ed.tol)?;
                    let mut i = ed.pc;
                    while i != NONE {
                        let pc = st.pc[i as usize];
                        st.add_pcurve(x, pc.s, pc.c)?;
                        i = pc.next;
                    }
                    let m = eval::curve_pt(&st.g, ed.c, 0.5 * (ta + tb));
                    let key = ((va.min(vb) as u64) << 32) | va.max(vb) as u64;
                    let hit = reg.iter().find(|r| r.0 == key && dist(r.2, m) <= tol + ed.tol + st.e[r.1.i()].tol).map(|r| r.1);
                    let ne = match hit {
                        Some(c) => {
                            let ce = st.e[c.i()];
                            if ce.v[0] == va && (va != vb || dot(eval::curve(&st.g, ce.c, ce.t[0]).d1, eval::curve(&st.g, ed.c, ta).d1) >= 0.0) { c } else { c.flip() }
                        }
                        None => {
                            reg.push((key, x, m));
                            x
                        }
                    };
                    emap.insert(x.idx(), ne.0);
                    ps.push(x.0);
                }
                pieces.push((e.idx(), ps));
                continue;
            }
            let m = eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]));
            let key = ((a.min(b) as u64) << 32) | a.max(b) as u64;
            let hit = reg.iter().find(|r| r.0 == key && dist(r.2, m) <= tol + ed.tol + st.e[r.1.i()].tol).map(|r| r.1);
            let ne = match hit {
                Some(c) => {
                    // same direction if the canonical runs a -> b
                    let ce = st.e[c.i()];
                    let d = dist(eval::curve_pt(&st.g, ce.c, 0.5 * (ce.t[0] + ce.t[1])), m);
                    if d > st.e[c.i()].tol {
                        st.e[c.i()].tol = d * 1.01;
                    }
                    if ce.v[0] == a && (a != b || dot(eval::curve(&st.g, ce.c, ce.t[0]).d1, eval::curve(&st.g, ed.c, ed.t[0]).d1) >= 0.0) { c } else { c.flip() }
                }
                None => {
                    let c = if a == ed.v[0] && b == ed.v[1] { e.fwd() } else { copy_edge(st, e.fwd(), a, b)? };
                    reg.push((key, c, m));
                    c
                }
            };
            emap.insert(e.idx(), ne.0);
        }
    }
    // 3. faces on the merged edges
    let mut out: Vec<S> = Vec::new();
    for &f in faces {
        let fd = st.f[f.i()];
        let s = fd.s;
        let per = eval::periods(&st.g, s);
        let mut ws = Vec::new();
        let mut changed = false;
        for u_w in st.kids(f.fwd()).to_vec() {
            let mut es = Vec::new();
            let mut items: Vec<S> = Vec::new();
            for e in st.kids(u_w).to_vec() {
                match pieces.iter().find(|x| x.0 == e.idx()) {
                    // a split edge: its own pieces, in the use's direction
                    Some((_, ps)) => {
                        let mut seq: Vec<S> = ps.iter().map(|&p| S(p).xor(e.rev())).collect();
                        if e.rev() {
                            seq.reverse();
                        }
                        changed = true;
                        items.extend(seq);
                    }
                    None => items.push(e),
                }
            }
            for e in items {
                let c = S(emap.get(e.idx()).unwrap());
                let ne = c.xor(e.rev());
                if ne.idx() != e.idx() {
                    changed = true;
                    // pcurve of the merged edge on this surface, lifted onto the original
                    if st.pcurve(ne, s).is_none() {
                        let oe = st.e[e.i()];
                        let opc = st.pcurve(e, s).ok_or(Error::new(Code::Geometry, e.0, s as f64))?;
                        let ce = st.e[ne.i()];
                        // the merged edge's start is the original's start (same direction)
                        // or end; its forward use takes the original's matching lift
                        let same = ne.rev() == e.rev();
                        let at_t = if same { oe.t[0] } else { oe.t[1] };
                        let (lf, lr) = if same { (opc[0], opc[1]) } else { (if opc[1] != NONE { opc[1] } else { opc[0] }, if opc[1] != NONE { opc[0] } else { NONE }) };
                        // the original pcurves followed at the merged edge's parameter:
                        // the face keeps its own boundary, on its own periodic branch;
                        // else the merged edge projected, shifted onto the original's
                        let mut pair = [NONE, NONE];
                        let mut base = NONE;
                        for (k, l) in [lf, lr].into_iter().enumerate() {
                            if l == NONE {
                                continue;
                            }
                            if let Some(c) = carry(st, ne.fwd(), s, l, e, same, tol)? {
                                pair[k] = c;
                                continue;
                            }
                            if base == NONE {
                                base = crate::pcurve::compute(st, ne.fwd(), s)?;
                            }
                            let at = eval::curve2_pt(&st.g, l, at_t);
                            let q = eval::curve2_pt(&st.g, base, ce.t[0]);
                            let sh = [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }];
                            pair[k] = crate::pcurve::shifted(&mut st.g, base, sh)?;
                        }
                        st.add_pcurve(ne.fwd(), s, pair)?;
                    } else if let Some(pc) = st.pcurve(ne, s).filter(|pc| pc[1] == NONE) {
                        // the merged edge has a pcurve on this face already, from another
                        // use: when this use lies on another periodic branch (the two sides
                        // of a closed surface's seam, given as two edges), it is a seam,
                        // each direction of use with its own pcurve
                        let oe = st.e[e.i()];
                        if let Some(opc) = st.pcurve(e, s) {
                            let ol = if e.rev() && opc[1] != NONE { opc[1] } else { opc[0] };
                            let same = ne.rev() == e.rev();
                            if let Some(dl) = carry(st, ne.fwd(), s, ol, e, same, tol)? {
                                let ce = st.e[ne.i()];
                                let (a, b) = (eval::curve2_pt(&st.g, dl, ce.t[0]), eval::curve2_pt(&st.g, pc[0], ce.t[0]));
                                let _ = oe;
                                // (another branch of a periodic surface, or the other side of
                                // a surface closed only to tolerance)
                                if (0..2).any(|k| abs(a[k] - b[k]) > if per[k] > 0.0 { 0.5 * per[k] } else { 1e-6 * (1.0 + abs(a[k]) + abs(b[k])) }) {
                                    let slots = if ne.rev() { [pc[0], dl] } else { [dl, pc[0]] };
                                    let mut i = st.e[ne.i()].pc;
                                    while i != NONE {
                                        if st.pc[i as usize].s == s {
                                            st.pc[i as usize].c = slots;
                                            break;
                                        }
                                        i = st.pc[i as usize].next;
                                    }
                                }
                            }
                        }
                    }
                }
                es.push(ne.xor(u_w.rev()));
            }
            ws.push(st.wire(&es)?);
        }
        out.push(if changed { st.face(s, &ws, fd.tol)?.xor(f.rev()) } else { f });
    }
    // tolerances: an edge covers its pcurves on every face, a vertex covers its edges
    for &f in &out {
        let fs = st.f[f.i()].s;
        for e in st.explore(f, Kind::Edge) {
            let ed = st.e[e.i()];
            if let Some(pc) = st.pcurve(e, fs) {
                let mut dev: f64 = 0.0;
                for c in pc {
                    if c == NONE {
                        continue;
                    }
                    for k in 0..16 + 1 {
                        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 16.0;
                        let q = eval::curve2_pt(&st.g, c, t);
                        // a degenerate edge stays at its vertex
                        let p3 = if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve_pt(&st.g, ed.c, t) };
                        dev = dev.max(dist(eval::point(&st.g, fs, q[0], q[1]), p3));
                    }
                }
                if dev > st.tol.eff(ed.tol) {
                    st.e[e.i()].tol = dev * 1.05;
                }
            }
            let et = st.e[e.i()].tol;
            for v in ed.v {
                raise(st, v, et * 1.01);
            }
        }
    }
    // 4. shells: faces joined by edges with exactly two uses
    let n = out.len();
    let mut uses: Vec<u64> = Vec::new();
    for (i, f) in out.iter().enumerate() {
        for w in st.kids(f.fwd()) {
            for e in st.kids(*w) {
                if st.e[e.i()].c != NONE {
                    uses.push(((e.idx() as u64) << 32) | i as u64);
                }
            }
        }
    }
    sort_u64(&mut uses);
    let mut parent: Vec<u32> = (0..n as u32).collect();
    fn root(p: &mut [u32], mut i: u32) -> u32 {
        while p[i as usize] != i {
            p[i as usize] = p[p[i as usize] as usize];
            i = p[i as usize];
        }
        i
    }
    let mut free = alloc::vec![false; n];
    let mut i = 0;
    while i < uses.len() {
        let mut j = i;
        while j < uses.len() && uses[j] >> 32 == uses[i] >> 32 {
            j += 1;
        }
        // a seam counts twice for one face
        let fs: Vec<u32> = uses[i..j].iter().map(|u| *u as u32).collect();
        let distinct: Vec<u32> = { let mut d = fs.clone(); d.dedup(); d };
        if fs.len() == 2 && distinct.len() == 2 {
            let (a, b) = (root(&mut parent, distinct[0]), root(&mut parent, distinct[1]));
            if a != b {
                parent[a as usize] = b;
            }
        } else if fs.len() == 1 {
            free[fs[0] as usize] = true;
        }
        i = j;
    }
    let mut comps: Vec<(u32, Vec<S>, bool)> = Vec::new();
    for k in 0..n {
        let r = root(&mut parent, k as u32);
        match comps.iter_mut().find(|c| c.0 == r) {
            Some(c) => {
                c.1.push(out[k]);
                c.2 |= free[k];
            }
            None => comps.push((r, alloc::vec![out[k]], free[k])),
        }
    }
    let mut res = Vec::new();
    for (_, mut fs, open) in comps {
        if open {
            build::orient_faces(st, &mut fs);
            res.push(st.shell(&fs)?);
        } else {
            let sh = build::oriented_shell(st, &mut fs, false)?;
            res.push(st.solid(&[sh])?);
        }
    }
    if res.len() == 1 { Ok(res[0]) } else { st.compound(&res) }
}

/// The pcurve `l` of original edge `o` (on surface s) carried over to the merged edge
/// `ne` that replaces it: each point of ne mapped to o's own parameter (by projection
/// onto o's curve, within its range), l taken there, the result interpolated and refined
/// to tolerance. The face keeps its own boundary in (u, v), on its own periodic branch.
/// `same`: ne runs the way o does; `tol`: the sewing tolerance. None when ne does not
/// follow o.
fn carry(st: &mut Store, ne: S, s: u32, l: u32, o: S, same: bool, tol: f64) -> R<Option<u32>> {
    let (nd, od) = (st.e[ne.i()], st.e[o.i()]);
    if nd.c == NONE || od.c == NONE {
        return Ok(None);
    }
    // the same curve over the same range: the pcurve itself
    if nd.c == od.c && nd.t == od.t && same {
        return Ok(Some(l));
    }
    let etol = st.tol.eff(nd.tol).max(st.tol.eff(od.tol)).max(1e-7);
    let mut m = 16usize;
    let mut best: Option<(u32, f64)> = None;
    loop {
        let g = &st.g;
        let mut ts = Vec::with_capacity(m + 1);
        let mut uv = Vec::with_capacity(2 * m + 2);
        let mut gap: f64 = 0.0;
        let mut prev = if same { od.t[0] } else { od.t[1] };
        for i in 0..m + 1 {
            let t = nd.t[0] + (nd.t[1] - nd.t[0]) * i as f64 / m as f64;
            let q = eval::curve_pt(g, nd.c, t);
            // (o's parameter: Newton from the last sample's, a search of o's whole range
            // only where that lands farther off than the edges' tolerances)
            let tau = if i == 0 || i == m {
                if (i == 0) == same { od.t[0] } else { od.t[1] }
            } else {
                let (x, d) = eval::newton_curve(g, od.c, od.t[0], od.t[1], q, prev, false);
                if d <= 2.0 * etol { x } else { eval::project_curve(g, od.c, od.t[0], od.t[1], q).0 }
            };
            prev = tau;
            let w = eval::curve2_pt(g, l, tau);
            gap = gap.max(dist(eval::point(g, s, w[0], w[1]), q));
            ts.push(t);
            uv.extend_from_slice(&w);
        }
        // (the two curves were merged within the sewing tolerance)
        if !(gap <= 10.0 * etol.max(tol) + 1e-9) {
            return Ok(best.map(|b| b.0));
        }
        let (kn, cp) = crate::fit::interpolate(&ts, &uv, 2, 3)?;
        let cps: Vec<V2> = cp.chunks(2).map(|q| [q[0], q[1]]).collect();
        let c = st.g.nurbs_curve2(3, &cps, None, &kn)?;
        let g = &st.g;
        let mut err = gap;
        for i in 0..m {
            let t = 0.5 * (ts[i] + ts[i + 1]);
            let w = eval::curve2_pt(g, c, t);
            err = err.max(dist(eval::point(g, s, w[0], w[1]), eval::curve_pt(g, nd.c, t)));
        }
        if best.map_or(true, |b| err < b.1) {
            best = Some((c, err));
        }
        if err <= etol.max(1.5 * gap) || m >= 512 {
            break;
        }
        m *= 2;
    }
    Ok(best.map(|b| b.0))
}

/// Copy of edge e (same curve and range, pcurves) on vertices a, b.
fn copy_edge(st: &mut Store, e: S, a: u32, b: u32) -> R<S> {
    let ed = st.e[e.i()];
    let x = st.edge(ed.c, ed.t[0], ed.t[1], S::new(Kind::Vertex, a), S::new(Kind::Vertex, b), ed.tol)?;
    let mut i = ed.pc;
    while i != NONE {
        let pc = st.pc[i as usize];
        st.add_pcurve(x, pc.s, pc.c)?;
        i = pc.next;
    }
    Ok(x)
}

/// Chain loose `edges` into a closed wire: reorder and reverse as needed, close gaps up
/// to `tol` by merging vertices and bridge gaps up to `max_gap` with line edges.
pub fn fix_wire(st: &mut Store, edges: &[S], tol: f64, max_gap: f64) -> R<S> {
    if edges.is_empty() || !(tol > 0.0) {
        return fail(Code::InvalidArg, NONE, tol);
    }
    for &e in edges {
        st.chk(e, Some(Kind::Edge))?;
    }
    let mark = st.mark();
    let r = fix(st, edges, tol, max_gap.max(tol));
    if r.is_err() {
        let _ = st.rollback(mark);
    }
    r
}

fn fix(st: &mut Store, edges: &[S], tol: f64, max_gap: f64) -> R<S> {
    let ends = |st: &Store, e: S| -> [u32; 2] {
        let v = st.e[e.i()].v;
        if e.rev() { [v[1], v[0]] } else { v }
    };
    let pt = |st: &Store, v: u32| st.v[v as usize].p;
    // greedy chaining from the first edge
    let mut rest: Vec<S> = edges[1..].to_vec();
    let mut chain = alloc::vec![edges[0]];
    while !rest.is_empty() {
        let end = pt(st, ends(st, *chain.last().unwrap())[1]);
        let (mut bi, mut bd, mut brev) = (0usize, f64::MAX, false);
        for (k, &e) in rest.iter().enumerate() {
            let [a, b] = ends(st, e);
            for (rv, v) in [(false, a), (true, b)] {
                let d = dist(pt(st, v), end);
                if d < bd {
                    (bi, bd, brev) = (k, d, rv);
                }
            }
        }
        let e = rest.remove(bi);
        chain.push(if brev { e.flip() } else { e });
    }
    // close the gaps (including last -> first)
    let n = chain.len();
    let mut out: Vec<S> = Vec::new();
    let mut cur = chain[0];
    for k in 0..n {
        let next_idx = (k + 1) % n;
        let [_, ve] = ends(st, cur);
        let nx = if next_idx == 0 { out.first().copied().unwrap_or(chain[0]) } else { chain[next_idx] };
        let [vs, _] = ends(st, nx);
        let d = dist(pt(st, ve), pt(st, vs));
        if ve == vs {
            out.push(cur);
            cur = nx;
            continue;
        }
        if d <= tol {
            // move the next edge's start onto this edge's end
            raise(st, ve, d * 1.01 + st.v[vs as usize].tol);
            if next_idx == 0 {
                // the first edge's start moves: rebuild it and swap it in
                let first = out[0];
                let nf = reattach(st, first, Some(ve), None)?;
                out[0] = nf;
                out.push(cur);
            } else {
                out.push(cur);
                cur = reattach(st, nx, Some(ve), None)?;
            }
        } else if d <= max_gap {
            out.push(cur);
            out.push(build::line_edge(st, S::new(Kind::Vertex, ve), S::new(Kind::Vertex, vs))?);
            cur = nx;
        } else {
            return fail(Code::NotClosed, cur.0, d);
        }
    }
    st.wire(&out)
}

/// Edge e (oriented) with its start and/or end vertex replaced.
fn reattach(st: &mut Store, e: S, start: Option<u32>, end: Option<u32>) -> R<S> {
    let ed = st.e[e.i()];
    let mut v = ed.v;
    let (si, ei) = if e.rev() { (1, 0) } else { (0, 1) };
    if let Some(s) = start {
        v[si] = s;
    }
    if let Some(x) = end {
        v[ei] = x;
    }
    let x = copy_edge(st, e.fwd(), v[0], v[1])?;
    Ok(x.xor(e.rev()))
}

// ------------------------------------------------------------------ unify same domain

/// Merge faces that lie on one surface (the same surface entity, or equal planes) and
/// meet along edges into single faces (ShapeUpgrade_UnifySameDomain for faces). Booleans
/// leave such splits; offsets need them merged. Edges stay as they are.
pub fn unify(st: &mut Store, shape: S) -> R<S> {
    Ok(unify_map(st, shape)?.0)
}

/// `unify`, also returning (old face idx, new face) for every merged face.
pub fn unify_map(st: &mut Store, shape: S) -> R<(S, Vec<(u32, S)>)> {
    unify_sel(st, shape, None)
}

/// `unify_map` merging only pairs in which one face lies on a surface of `only`.
/// Edge e runs along a seam of surface s (an iso-line at a periodic parameter's period
/// boundary): two faces of one periodic surface meeting there cannot become one face.
fn on_seam(st: &Store, e: u32, s: u32) -> bool {
    let ed = st.e[e as usize];
    if ed.c == NONE {
        return false;
    }
    let per = eval::periods(&st.g, s);
    let tol = st.tol.lin + ed.tol;
    // within the edge's tolerance of the period boundary, in space (the parameter
    // distance times the surface's speed across it)
    let mut on = [per[0] > 0.0, per[1] > 0.0];
    for t in spread(ed.t[0], ed.t[1], 4) {
        if on == [false; 2] {
            break;
        }
        let q = eval::curve_pt(&st.g, ed.c, t);
        let (u, v, _) = eval::invert(&st.g, s, q, None, [-1e9, 1e9, -1e9, 1e9]);
        let sd = eval::surf(&st.g, s, u, v);
        for (k, x, d) in [(0, u, sd.su), (1, v, sd.sv)] {
            let r = x - per[k] * floor(x / per[k]);
            on[k] &= r.min(per[k] - r) * len(d) <= tol;
        }
    }
    on[0] || on[1]
}

/// Two analytic curved surfaces that are the same point set (cylinder, sphere, torus or
/// cone in different frames: an origin moved along the axis, another x direction).
pub(crate) fn same_domain(x: &crate::geom::Surf, y: &crate::geom::Surf, tol: f64) -> bool {
    use crate::geom::Surf::*;
    let axis = |p: &Frame, q: &Frame| len(cross(p.z, q.z)) < 1e-12 && len(cross(sub(q.o, p.o), p.z)) <= tol;
    match (x, y) {
        (Cyl { f: p, r: a }, Cyl { f: q, r: b }) => abs(a - b) <= tol && axis(p, q),
        (Sphere { f: p, r: a }, Sphere { f: q, r: b }) => abs(a - b) <= tol && dist(p.o, q.o) <= tol,
        (Torus { f: p, big: a, r: c }, Torus { f: q, big: b, r: d }) => abs(a - b) <= tol && abs(c - d) <= tol && dist(p.o, q.o) <= tol && len(cross(p.z, q.z)) < 1e-12,
        (Cone { f: p, r: a, a: c }, Cone { f: q, r: b, a: d }) => {
            // apex and opening (same axis sense)
            let apex = |f: &Frame, r: f64, ang: f64| madd(f.o, f.z, -r * cos(ang) / sin(ang));
            abs(c - d) <= 1e-12 && dot(p.z, q.z) > 0.0 && len(cross(p.z, q.z)) < 1e-12 && sin(*c) != 0.0 && dist(apex(p, *a, *c), apex(q, *b, *d)) <= tol
        }
        _ => false,
    }
}

pub fn unify_sel(st: &mut Store, shape: S, only: Option<&[u32]>) -> R<(S, Vec<(u32, S)>)> {
    st.chk(shape, None)?;
    let faces = mass::face_uses(st, shape);
    let n = faces.len();
    // edge idx -> face slots using it
    let mut uses: Vec<(u32, usize)> = Vec::new();
    for (i, f) in faces.iter().enumerate() {
        for &w in st.kids(f.fwd()) {
            for &e in st.kids(w) {
                uses.push((e.idx(), i));
            }
        }
    }
    let mut keys: Vec<u64> = uses.iter().map(|(e, i)| ((*e as u64) << 32) | *i as u64).collect();
    sort_dedup_u64(&mut keys);
    let mut par: Vec<usize> = (0..n).collect();
    fn root(p: &mut [usize], mut i: usize) -> usize {
        while p[i] != i {
            p[i] = p[p[i]];
            i = p[i];
        }
        i
    }
    let same = |st: &Store, a: S, b: S| -> bool {
        let (sa, sb) = (st.f[a.i()].s, st.f[b.i()].s);
        if sa == sb {
            return a.rev() == b.rev();
        }
        match (st.g.surfs[sa as usize], st.g.surfs[sb as usize]) {
            (crate::geom::Surf::Plane { f: p }, crate::geom::Surf::Plane { f: q }) => {
                let (np, nq) = (if a.rev() { scale(p.z, -1.0) } else { p.z }, if b.rev() { scale(q.z, -1.0) } else { q.z });
                len(cross(np, nq)) < 1e-12 && dot(np, nq) > 0.0 && abs(dot(sub(q.o, p.o), p.z)) <= st.tol.lin
            }
            // the same cylinder, sphere, torus or cone in other frames (their natural
            // normals all point out of the solid they bound, so the faces' senses agree
            // when their use flags do)
            (x, y) if a.rev() == b.rev() => same_domain(&x, &y, st.tol.lin),
            _ => false,
        }
    };
    let mut i = 0;
    while i < keys.len() {
        let mut j = i;
        while j < keys.len() && keys[j] >> 32 == keys[i] >> 32 {
            j += 1;
        }
        if j - i == 2 {
            let (a, b) = ((keys[i] & 0xffff_ffff) as usize, (keys[i + 1] & 0xffff_ffff) as usize);
            let pick = only.map_or(true, |o| o.contains(&st.f[faces[a].i()].s) || o.contains(&st.f[faces[b].i()].s));
            // not across a seam (two pcurves on the one surface): the merged loop would
            // jump a period in the parameter plane
            let ev = (keys[i] >> 32) as u32;
            let seam = (st.f[faces[a].i()].s == st.f[faces[b].i()].s
                && st.pcurve(S::new(Kind::Edge, ev), st.f[faces[a].i()].s).is_some_and(|pc| pc[1] != NONE))
                || (st.f[faces[a].i()].s != st.f[faces[b].i()].s && (on_seam(st, ev, st.f[faces[a].i()].s) || on_seam(st, ev, st.f[faces[b].i()].s)));
            if pick && !seam && same(st, faces[a], faces[b]) {
                let (ra, rb) = (root(&mut par, a), root(&mut par, b));
                par[ra] = rb;
            }
        }
        i = j;
    }
    let mut newf: Vec<Option<S>> = alloc::vec![None; n];
    let mut merged = false;
    for r in 0..n {
        let grp: Vec<usize> = (0..n).filter(|&k| root(&mut par, k) == r).collect();
        if grp.len() < 2 {
            continue;
        }
        let r0 = grp[0];
        let rf = faces[r0];
        let s = st.f[rf.i()].s;
        // boundary half-edges as traversed counter-clockwise about the reference face
        let mut hs: Vec<S> = Vec::new();
        for &k in &grp {
            let f = faces[k];
            let flip = st.f[f.i()].s != s && match (st.g.surfs[s as usize], st.g.surfs[st.f[f.i()].s as usize]) {
                (crate::geom::Surf::Plane { f: p }, crate::geom::Surf::Plane { f: q }) => dot(p.z, q.z) < 0.0,
                _ => false,
            };
            for &w in st.kids(f.fwd()) {
                for &e in st.kids(w) {
                    let inner = keys.iter().filter(|k| (**k >> 32) as u32 == e.idx()).all(|k| grp.contains(&((k & 0xffff_ffff) as usize)));
                    let twice = st.kids(f.fwd()).iter().flat_map(|w2| st.kids(*w2)).filter(|x| x.idx() == e.idx()).count() > 1;
                    // (an edge between two of the faces along the merged surface's seam stays:
                    // the merged face runs up it on one side of the period and down the other)
                    if inner && !twice && !on_seam(st, e.idx(), s) {
                        continue;
                    }
                    hs.push(e.xor(w.rev() ^ flip));
                }
            }
        }
        let mut used = alloc::vec![false; hs.len()];
        let mut loops: Vec<Vec<S>> = Vec::new();
        for st0 in 0..hs.len() {
            if used[st0] {
                continue;
            }
            let mut lp = alloc::vec![hs[st0]];
            used[st0] = true;
            let start = st.ends(hs[st0])[0];
            loop {
                let end = st.ends(*lp.last().unwrap())[1];
                if end == start {
                    break;
                }
                // (not back along the edge just taken, where another leaves the vertex: a
                // seam split at a vertex goes on up the next piece, not down the same one)
                let last = lp.last().unwrap().idx();
                let k = (0..hs.len())
                    .find(|&k| !used[k] && st.ends(hs[k])[0] == end && hs[k].idx() != last)
                    .or_else(|| (0..hs.len()).find(|&k| !used[k] && st.ends(hs[k])[0] == end))
                    .ok_or(Error::new(Code::Topology, rf.0, 1.0))?;
                used[k] = true;
                lp.push(hs[k]);
            }
            loops.push(lp);
        }
        // pcurves on the reference surface; outer loop = largest signed uv area
        let mut ws: Vec<(f64, S)> = Vec::new();
        let per = eval::periods(&st.g, s);
        for lp in &loops {
            lift_missing(st, lp, s, per)?;
        }
        let loops = join_uv(st, loops, s, per);
        for lp in loops {
            let mut a = 0.0;
            let mut prev: Option<V2> = None;
            let mut first: Option<V2> = None;
            for &e in &lp {
                let ed = st.e[e.i()];
                let Some(pc) = st.pcurve(e, s) else { continue };
                let c2 = if e.rev() && pc[1] != NONE { pc[1] } else { pc[0] };
                for k in 0..8 {
                    let x = k as f64 / 8.0;
                    let t = if e.rev() { ed.t[1] + (ed.t[0] - ed.t[1]) * x } else { ed.t[0] + (ed.t[1] - ed.t[0]) * x };
                    let q = eval::curve2_pt(&st.g, c2, t);
                    if let Some(p) = prev {
                        a += p[0] * q[1] - q[0] * p[1];
                    } else {
                        first = Some(q);
                    }
                    prev = Some(q);
                }
            }
            if let (Some(p), Some(q)) = (prev, first) {
                a += p[0] * q[1] - q[0] * p[1];
            }
            ws.push((a, st.wire(&lp)?));
        }
        // one outer loop (counter-clockwise), the rest holes: a boundary that pinches at a
        // vertex traces as two outer loops, which no face can carry
        if ws.iter().filter(|x| x.0 > 0.0).count() != 1 {
            continue;
        }
        let oi = (0..ws.len()).fold(0, |b, k| if ws[k].0 > ws[b].0 { k } else { b });
        ws.swap(0, oi);
        let wl: Vec<S> = ws.iter().map(|x| x.1).collect();
        // a merge the surface cannot carry in one piece (pcurves of another surface's
        // faces wrapping its period) leaves the faces as they are
        let nf = match st.face(s, &wl, st.f[rf.i()].tol) {
            // (and only if it covers what its pieces did: a merged boundary that went
            // wrong in (u, v) would still pass the topological check)
            Ok(nf) if st.check(nf).ok() && {
                let area = |st: &Store, f: S| mass::props(st, f).map_or(f64::NAN, |m| m.area);
                let (a, b) = (area(st, nf), grp.iter().map(|&k| area(st, faces[k])).sum::<f64>());
                abs(a - b) <= 1e-7 * b
            } => nf,
            _ => continue,
        };
        for &k in &grp {
            newf[k] = Some(if k == r0 { nf.xor(rf.rev()) } else { S(u32::MAX) });
        }
        merged = true;
    }
    if !merged {
        return Ok((shape, Vec::new()));
    }
    let mut map = Vec::new();
    for r in 0..n {
        if let Some(nf) = newf[r] {
            if nf.0 != u32::MAX {
                for k in 0..n {
                    if root(&mut par, k) == root(&mut par, r) {
                        map.push((faces[k].idx(), nf));
                    }
                }
            }
        }
    }
    let mut it = 0usize;
    Ok((rebuild_with(st, shape, &faces, &newf, &mut it)?, map))
}

/// Loops chained by vertex that are open in (u, v) (on a periodic surface a chain closes
/// on its vertex after going once round a period: a seam circle, or the edges along one
/// side of the domain) joined end to start into the loops the face has in (u, v).
fn join_uv(st: &Store, loops: Vec<Vec<S>>, s: u32, per: [f64; 2]) -> Vec<Vec<S>> {
    let at = |e: S, end: bool| -> Option<V2> {
        let pc = st.pcurve(e, s)?;
        let c2 = if e.rev() && pc[1] != NONE { pc[1] } else { pc[0] };
        let ed = st.e[e.i()];
        let t = if end != e.rev() { ed.t[1] } else { ed.t[0] };
        Some(eval::curve2_pt(&st.g, c2, t))
    };
    let eps = 1e-6 * per[0].max(per[1]).max(1.0);
    let same = |p: Option<V2>, q: Option<V2>| matches!((p, q), (Some(p), Some(q)) if abs(p[0] - q[0]) < eps && abs(p[1] - q[1]) < eps);
    let ends: Vec<(Option<V2>, Option<V2>)> = loops.iter().map(|l| (at(l[0], false), at(*l.last().unwrap(), true))).collect();
    let open: Vec<bool> = ends.iter().map(|&(a, b)| a.is_some() && b.is_some() && !same(a, b)).collect();
    if open.iter().filter(|&&x| x).count() < 2 {
        return loops;
    }
    let mut used = alloc::vec![false; loops.len()];
    let mut out = Vec::new();
    for i in 0..loops.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let mut lp = loops[i].clone();
        if open[i] {
            let start = ends[i].0;
            let mut end = ends[i].1;
            while !same(end, start) {
                let Some(j) = (0..loops.len()).find(|&j| !used[j] && open[j] && same(ends[j].0, end)) else { break };
                used[j] = true;
                lp.extend_from_slice(&loops[j]);
                end = ends[j].1;
            }
        }
        out.push(lp);
    }
    out
}

/// pcurves on surface s for the edges of loop lp that have none, each lifted so that it
/// starts where the use before it ends (a curve computed on a periodic surface lands at
/// the principal lift, which need not be the face's: an edge taken into a merged face
/// from a face on another surface of the same domain). The walk starts after a use
/// whose pcurve was there; an edge met twice (a seam) gets its second lift as the pair.
fn lift_missing(st: &mut Store, lp: &[S], s: u32, per: [f64; 2]) -> R<()> {
    let n = lp.len();
    let fresh: Vec<bool> = lp.iter().map(|&e| st.pcurve(e, s).is_none() && st.e[e.i()].c != NONE).collect();
    if !fresh.iter().any(|&x| x) {
        return Ok(());
    }
    // the (u, v) of a use's end (or start) on its pcurve as the loop takes it
    let at = |st: &Store, e: S, end: bool| -> Option<V2> {
        let pc = st.pcurve(e, s)?;
        let c2 = if e.rev() && pc[1] != NONE { pc[1] } else { pc[0] };
        let ed = st.e[e.i()];
        let t = if end != e.rev() { ed.t[1] } else { ed.t[0] };
        Some(eval::curve2_pt(&st.g, c2, t))
    };
    let start = (0..n).find(|&k| !fresh[k]).unwrap_or(n - 1);
    for j in 1..n + 1 {
        let k = (start + j) % n;
        if !fresh[k] {
            continue;
        }
        let e = lp[k];
        let prev_end = at(st, lp[(k + n - 1) % n], true);
        let c = crate::pcurve::compute(st, e.fwd(), s)?;
        let ed = st.e[e.i()];
        let q = eval::curve2_pt(&st.g, c, if e.rev() { ed.t[1] } else { ed.t[0] });
        let sh = match prev_end {
            Some(p) => [if per[0] > 0.0 { per[0] * round((p[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((p[1] - q[1]) / per[1]) } else { 0.0 }],
            None => [0.0, 0.0],
        };
        let c = if sh != [0.0, 0.0] { crate::pcurve::shifted(&mut st.g, c, sh)? } else { c };
        match st.pcurve(e, s) {
            None => st.add_pcurve(e.fwd(), s, [c, NONE])?,
            Some(pc) if pc[1] == NONE => {
                // the edge's other use in this loop took the first lift; this use needs
                // another one only if that lift does not continue the loop here
                if let (Some(p), Some(q0)) = (prev_end, at(st, e, false)) {
                    if (0..2).all(|i| abs(p[i] - q0[i]) < 1e-6 * per[i].max(1.0)) {
                        continue;
                    }
                }
                let pair = if e.rev() { [pc[0], c] } else { [c, pc[0]] };
                let mut i = st.e[e.i()].pc;
                while i != NONE {
                    if st.pc[i as usize].s == s {
                        st.pc[i as usize].c = pair;
                        break;
                    }
                    i = st.pc[i as usize].next;
                }
            }
            Some(_) => {}
        }
    }
    Ok(())
}

fn rebuild_with(st: &mut Store, s: S, faces: &[S], newf: &[Option<S>], it: &mut usize) -> R<S> {
    if s.kind() == Kind::Face {
        let k = *it;
        *it += 1;
        return Ok(newf[k].unwrap_or(faces[k]));
    }
    let kids = st.kids(s.fwd()).to_vec();
    let mut nk = Vec::new();
    for k in kids {
        let r = rebuild_with(st, k.xor(s.rev()), faces, newf, it)?;
        if r.0 != u32::MAX {
            nk.push(r.xor(s.rev()));
        }
    }
    let r = match s.kind() {
        Kind::Shell => st.shell(&nk)?,
        Kind::Solid => st.solid(&nk)?,
        Kind::Compound => st.compound(&nk)?,
        _ => return fail(Code::WrongKind, s.0, 0.0),
    };
    Ok(r.xor(s.rev()))
}
