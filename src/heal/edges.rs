//! Edges that go on in each other made one: two pieces of one line or circle with nothing
//! else at the vertex between them (the edge half of ShapeUpgrade_UnifySameDomain).
use super::*;

/// `shape` with such edges joined; as it was where a face would not carry the result.
pub fn join_edges(st: &mut Store, shape: S) -> R<S> {
    let mark = st.mark();
    match joined(st, shape) {
        Ok(Some(s)) => Ok(s),
        _ => {
            st.rollback(mark)?;
            Ok(shape)
        }
    }
}

/// Whether edges a and b lie on one line or one circle.
fn one_curve(st: &Store, a: &Edge, b: &Edge) -> bool {
    let tol = st.tol.lin;
    a.c != NONE && b.c != NONE && match (&st.g.curves[a.c as usize], &st.g.curves[b.c as usize]) {
        (Curve::Line { o, d }, Curve::Line { o: p, d: e }) => cross_len(d, e) < 1e-10 * len(*d) * len(*e) && cross_len(&sub(*p, *o), d) <= tol * len(*d),
        (Curve::Conic { f, a: r, b: q }, Curve::Conic { f: g, a: s, b: t }) => r == q && s == t && abs(r - s) <= tol && dist(f.o, g.o) <= tol && cross_len(&f.z, &g.z) < 1e-10,
        _ => false,
    }
}

fn joined(st: &mut Store, shape: S) -> R<Option<S>> {
    let edges = st.explore(shape, Kind::Edge);
    // the edges at every vertex (a closed edge counts twice)
    let mut at: Vec<(u32, S)> = Vec::new();
    for &e in &edges {
        let [a, b] = st.ends(e);
        at.push((a, e));
        at.push((b, e.xor(true)));
    }
    at.sort_unstable_by_key(|x| (x.0, x.1.idx()));
    // through a vertex: the edge leaving it -> the other one leaving it
    let through = |st: &Store, e: S| -> Option<S> {
        let v = st.ends(e)[0];
        let i = at.partition_point(|x| x.0 < v);
        let two: Vec<S> = at[i..].iter().take_while(|x| x.0 == v).map(|x| x.1).collect();
        let &[a, b] = &two[..] else { return None };
        let other = if a.idx() == e.idx() { b } else { a };
        (a.idx() != b.idx() && one_curve(st, &st.e[a.i()], &st.e[b.i()])).then_some(other)
    };
    // (old edge, the edge that takes its place, same sense; None: one of the later pieces)
    let mut gone = IdMap::new(64);
    let mut chains: Vec<(Vec<S>, S)> = Vec::new();
    for &e in &edges {
        if gone.get(e.idx()).is_some() {
            continue;
        }
        // back to where the chain starts (or once round), then along it
        let mut first = e;
        while let Some(p) = through(st, first) {
            first = p.xor(true);
            if first.idx() == e.idx() {
                break;
            }
        }
        let mut chain = alloc::vec![first];
        while let Some(n) = through(st, chain[chain.len() - 1].xor(true)) {
            if n.idx() == first.idx() {
                break;
            }
            chain.push(n);
        }
        if chain.len() < 2 {
            continue;
        }
        for x in &chain {
            gone.insert(x.idx(), chains.len() as u32);
        }
        // on the first piece's curve, as far as all of them go
        let a = st.e[first.i()];
        let (from, to) = (st.ends(first)[0], st.ends(chain[chain.len() - 1])[1]);
        let t0 = a.t[first.rev() as usize];
        let span = match st.g.curves[a.c as usize] {
            Curve::Line { o, d } => dot(sub(st.v[to as usize].p, o), d) / dot(d, d) - t0,
            _ => (if first.rev() { -1.0 } else { 1.0 }) * chain.iter().map(|x| st.e[x.i()].t).map(|t| t[1] - t[0]).sum::<f64>(),
        };
        let tol = chain.iter().map(|x| st.e[x.i()].tol).fold(st.tol.lin, max);
        let (v0, v1) = (S::new(Kind::Vertex, from), S::new(Kind::Vertex, to));
        let new = if first.rev() { st.edge(a.c, t0 + span, t0, v1, v0, tol)?.xor(true) } else { st.edge(a.c, t0, t0 + span, v0, v1, tol)? };
        chains.push((chain, new));
    }
    if chains.is_empty() {
        return Ok(None);
    }
    let faces = mass::face_uses(st, shape);
    let mut done: Vec<(S, S)> = Vec::new();
    for f in &faces {
        if !done.iter().any(|x| x.0 == f.fwd()) {
            let n = with_joined(st, f.fwd(), &gone, &chains)?;
            done.push((f.fwd(), n));
        }
    }
    let new: Vec<Option<S>> = faces.iter().map(|f| done.iter().find(|x| x.0 == f.fwd()).map(|x| x.1.xor(f.rev()))).collect();
    let Some(s) = st.over_faces(shape, &mut new.into_iter())? else { return Ok(None) };
    Ok(st.check(s).ok().then_some(s))
}

/// Face f on the joined edges.
fn with_joined(st: &mut Store, f: S, gone: &IdMap, chains: &[(Vec<S>, S)]) -> R<S> {
    let (s, tol) = (st.f[f.i()].s, st.f[f.i()].tol);
    let per = eval::periods(&st.g, s);
    let (mut wires, mut changed) = (Vec::new(), false);
    for w in st.kids(f).to_vec() {
        let mut uses: Vec<S> = Vec::new();
        for e in st.kids(w).to_vec() {
            let Some(k) = gone.get(e.idx()) else {
                uses.push(e);
                continue;
            };
            changed = true;
            let (chain, new) = &chains[k as usize];
            // the use that starts the chain (seen the way this loop goes) stands for all
            let with = chain.contains(&e);
            let lead = if with { chain[0] } else { chain[chain.len() - 1].xor(true) };
            if lead != e {
                continue;
            }
            let n = new.xor(!with);
            if let Some(q) = uv_end(st, e, s, false) {
                if st.pcurve(n, s).is_none() {
                    let c = crate::pcurve::compute(st, n.fwd(), s)?;
                    let t = st.e[n.i()].t[n.rev() as usize];
                    let p = eval::curve2_pt(&st.g, c, t);
                    let c = crate::pcurve::shifted(&mut st.g, c, whole_periods(per, p, q))?;
                    st.add_pcurve(n.fwd(), s, [c, NONE])?;
                }
            }
            uses.push(n);
        }
        wires.push(st.wire(&uses)?.xor(w.rev()));
    }
    if !changed {
        return Ok(f);
    }
    let n = st.face(s, &wires, tol)?;
    let area = |st: &Store, f: S| mass::props(st, f).map(|m| m.area);
    let (a, b) = (area(st, f)?, area(st, n)?);
    if abs(a - b) <= 1e-7 * b { Ok(n) } else { fail(Code::Topology, f.0, a - b) }
}
