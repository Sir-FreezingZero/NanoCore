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
    // 2. edges: (key, canonical edge, midpoint)
    let mut reg: Vec<(u64, S, V3)> = Vec::new();
    let mut emap = IdMap::new(64); // original edge idx -> canonical edge (S, same direction bit)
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
            let m = eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).p;
            let key = ((a.min(b) as u64) << 32) | a.max(b) as u64;
            let hit = reg.iter().find(|r| r.0 == key && dist(r.2, m) <= tol + ed.tol + st.e[r.1.i()].tol).map(|r| r.1);
            let ne = match hit {
                Some(c) => {
                    // same direction if the canonical runs a -> b
                    let ce = st.e[c.i()];
                    let d = dist(eval::curve(&st.g, ce.c, 0.5 * (ce.t[0] + ce.t[1])).p, m);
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
            for e in st.kids(u_w).to_vec() {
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
                        let base = crate::pcurve::compute(st, ne.fwd(), s)?;
                        let mut pair = [NONE, NONE];
                        for (k, l) in [lf, lr].into_iter().enumerate() {
                            if l == NONE {
                                continue;
                            }
                            let at = eval::curve2(&st.g, l, at_t)[0];
                            let q = eval::curve2(&st.g, base, ce.t[0])[0];
                            let sh = [if per[0] > 0.0 { per[0] * round((at[0] - q[0]) / per[0]) } else { 0.0 }, if per[1] > 0.0 { per[1] * round((at[1] - q[1]) / per[1]) } else { 0.0 }];
                            pair[k] = crate::pcurve::shifted(&mut st.g, base, sh)?;
                        }
                        st.add_pcurve(ne.fwd(), s, pair)?;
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
                    for k in 0..=16 {
                        let t = ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 16.0;
                        let q = eval::curve2(&st.g, c, t)[0];
                        // a degenerate edge stays at its vertex
                        let p3 = if ed.c == NONE { st.v[ed.v[0] as usize].p } else { eval::curve(&st.g, ed.c, t).p };
                        dev = dev.max(dist(eval::surf(&st.g, fs, q[0], q[1]).p, p3));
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
