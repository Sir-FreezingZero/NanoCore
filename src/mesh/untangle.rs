//! Edge samples such that no face's boundary polygon crosses itself in (u, v): where two
//! boundary chords cross (two curves of a loop meeting tangentially, sampled at different
//! rates, e.g. a circle touching a larger one from inside), the longer chord is halved in its
//! own edge, so both faces of that edge keep the same samples. A few rounds; what still
//! crosses (curves with equal curvature at a tangency) is left to the parity classification
//! of the triangulation.

use super::*;

/// The last round only takes the samples of the final edges.
const ROUNDS: usize = 12;

/// A sample moved in one face's polygon: use, sample, new (u, v).
pub(super) type Move = (u32, u32, V2);

/// A face's boundary: its uses, the (u, v) of each use's samples in edge order (a degenerate
/// edge: its pcurve's two ends), and moves that take crossings within tolerance out of the
/// polygon, for the triangulation to try where the samples as they are leave constraints it
/// cannot make edges.
pub(super) struct Boundary {
    pub uses: Vec<mass::Use>,
    pub uv: Vec<Vec<V2>>,
    pub moves: Vec<Move>,
}

/// A boundary chord.
struct Chord {
    /// its ends in (u, v); in space (`ends`) on this curve at these parameters, or for a
    /// degenerate edge (NONE) at this vertex
    q: [V2; 2],
    curve: u32,
    t: [f64; 2],
    vertex: u32,
    /// what its ends are known to (edge and vertex tolerances)
    tol: f64,
    /// the edge and sample interval it can be halved in (NONE: a degenerate edge)
    slot: u32,
    k: u32,
    /// the chord is its whole edge and the edge's pcurve is a straight line: two such chords
    /// of a valid face do not cross
    exact: bool,
    /// the face's use it belongs to, and how many samples that has
    of: u32,
    samples: u32,
}

impl Chord {
    fn ends(&self, st: &Store) -> [V3; 2] {
        if self.curve == NONE { [st.v[self.vertex as usize].p; 2] } else { self.t.map(|t| eval::curve_pt(&st.g, self.curve, t)) }
    }
}

/// The boundary of every face, the edges' samples made finer where they cross.
pub(super) fn untangle(st: &Store, faces: &[S], slots: &M, samples: &mut [Vec<f64>]) -> R<Vec<Boundary>> {
    for round in 0..ROUNDS + 1 {
        let mut halve: Vec<u64> = Vec::new();
        let mut out: Vec<Boundary> = Vec::with_capacity(faces.len());
        for f in faces {
            let mut b = boundary(st, *f, slots, samples)?;
            if round < ROUNDS {
                b.moves = crossings(st, &chords(st, &b, slots, samples), &mut halve);
            }
            out.push(b);
        }
        if halve.is_empty() {
            return Ok(out);
        }
        // (edge and interval packed, sorted, unique; from the back, so that the intervals
        // still to come keep their numbers)
        sort_dedup_u64(&mut halve);
        for r in halve.iter().rev() {
            let (t, k) = (&mut samples[(r >> 32) as usize], *r as u32 as usize);
            if t.len() < MAX_FACE_BOUNDARY {
                t.insert(k + 1, 0.5 * (t[k] + t[k + 1]));
            }
        }
    }
    unreachable!()
}

fn boundary(st: &Store, f: S, slots: &M, samples: &[Vec<f64>]) -> R<Boundary> {
    let uses = mass::uses(st, f)?;
    let uv = uses.iter().map(|u| {
        let at = |t: f64| eval::curve2_pt(&st.g, u.c2, t);
        if st.e[u.e.i()].c == NONE { alloc::vec![at(u.t0), at(u.t1)] } else { samples[slots.get(u.e.idx()).unwrap() as usize].iter().map(|t| at(*t)).collect() }
    });
    Ok(Boundary { uv: uv.collect(), uses, moves: Vec::new() })
}

fn chords(st: &Store, b: &Boundary, slots: &M, samples: &[Vec<f64>]) -> Vec<Chord> {
    let mut out = Vec::new();
    let straight = |i: usize| b.uv[i].len() == 2 && matches!(st.g.curves2[b.uses[i].c2 as usize], Curve2::Line { .. });
    let count: usize = b.uv.iter().map(|q| q.len() - 1).sum();
    if count < 4 || (0..b.uses.len()).all(straight) {
        return out;
    }
    for (i, u) in b.uses.iter().enumerate() {
        let ed = &st.e[u.e.i()];
        let ends = ed.v.map(|v| st.v[v as usize]);
        let slot = slots.get(u.e.idx()).unwrap();
        let t = &samples[slot as usize];
        for k in 1..b.uv[i].len() {
            out.push(Chord {
                q: [b.uv[i][k - 1], b.uv[i][k]],
                curve: ed.c,
                t: [t[k - 1], t[k]],
                vertex: ed.v[0],
                tol: ed.tol.max(ends[0].tol).max(ends[1].tol),
                slot: if ed.c == NONE { NONE } else { slot },
                k: k as u32 - 1,
                exact: straight(i),
                of: i as u32,
                samples: t.len() as u32,
            });
        }
    }
    out
}

/// Where chords of one face cross: which to halve goes to `halve` (edge << 32 | interval);
/// returns the moves for those that cross only within tolerance.
fn crossings(st: &Store, chords: &[Chord], halve: &mut Vec<u64>) -> Vec<Move> {
    let mut moves = Vec::new();
    let (mut lo, mut hi) = ([INF; 2], [-INF; 2]);
    for q in chords.iter().flat_map(|c| c.q) {
        lo = [min(lo[0], q[0]), min(lo[1], q[1])];
        hi = [max(hi[0], q[0]), max(hi[1], q[1])];
    }
    // the triangulation's merge distance in (u, v)
    let same = 1e-8 * max(hi[0] - lo[0], hi[1] - lo[1]);
    // sweep along u: chords ordered by their low u, quantised monotonically to 32 bits and
    // packed with the index (the kernel's one sort); the sweep stops on the quantised value,
    // so no candidate is skipped
    let width = (hi[0] - lo[0]).max(1e-300);
    let quantised = |x: f64| (((x - lo[0]) / width).clamp(0.0, 1.0) * 4294967295.0) as u64;
    let range = |c: &Chord, k: usize| (min(c.q[0][k], c.q[1][k]), max(c.q[0][k], c.q[1][k]));
    let mut order: Vec<u64> = chords.iter().enumerate().map(|(i, c)| quantised(range(c, 0).0) << 32 | i as u64).collect();
    sort_u64(&mut order);
    for (n, i) in order.iter().enumerate() {
        let a = &chords[*i as u32 as usize];
        let (u, v) = (range(a, 0), range(a, 1));
        for j in &order[n + 1..] {
            if j >> 32 > quantised(u.1) {
                break;
            }
            let b = &chords[*j as u32 as usize];
            if a.exact && b.exact {
                continue;
            }
            let (bu, bv) = (range(b, 0), range(b, 1));
            if bu.1 < u.0 || bu.0 > u.1 || bv.1 < v.0 || bv.0 > v.1 || !cross(a, b, same) {
                continue;
            }
            // Ends within tolerance of each other, or chords that come within tolerance of
            // each other in space (a flat tangency: a section curve weaving about a line),
            // only cross within the accuracy the topology knows: halving would not part them.
            // The crossing is then taken out of this face's polygon instead: the end of one
            // chord lying across the other is moved back across it, in this face only (its 3D
            // point and the samples shared with the neighbour face stay).
            let (pa, pb, t) = (a.ends(st), b.ends(st), a.tol.max(b.tol));
            if (0..2).any(|i| from_segment(pa[i], pb) <= t || from_segment(pb[i], pa) <= t) {
                moves.extend(back_across(a, b, same));
                continue;
            }
            // the longer chord, of those that can be halved
            let length = |c: &Chord, p: [V3; 2]| if c.slot == NONE { -1.0 } else { dist(p[0], p[1]) };
            let c = if length(a, pa) >= length(b, pb) { a } else { b };
            if c.slot != NONE {
                halve.push((c.slot as u64) << 32 | c.k as u64);
            }
        }
    }
    moves
}

/// Whether two chords cross inside both. Not if they end in one point (`same`: the distance
/// under which two are one): two uses meeting at a vertex end within rounding, or within the
/// vertex's tolerance, of each other; chords from that vertex do not cross beyond what the
/// topology knows.
fn cross(a: &Chord, b: &Chord, same: f64) -> bool {
    let near = |p: V2, q: V2| abs(p[0] - q[0]) <= same && abs(p[1] - q[1]) <= same;
    if a.q.iter().any(|p| b.q.iter().any(|q| near(*p, *q))) {
        return false;
    }
    let turn = cdt::orient;
    turn(a.q[0], a.q[1], b.q[0]) * turn(a.q[0], a.q[1], b.q[1]) < 0.0 && turn(b.q[0], b.q[1], a.q[0]) * turn(b.q[0], b.q[1], a.q[1]) < 0.0
}

/// The move that takes the end of one of two crossing chords that lies least far across the
/// other back to its other end's side.
fn back_across(a: &Chord, b: &Chord, same: f64) -> Option<Move> {
    let mut best: Option<(f64, Move)> = None;
    for (x, y) in [(a, b), (b, a)] {
        let d = [y.q[1][0] - y.q[0][0], y.q[1][1] - y.q[0][1]];
        let l = sqrt(d[0] * d[0] + d[1] * d[1]);
        if x.slot == NONE || !(l > 0.0) {
            continue;
        }
        let n = [-d[1] / l, d[0] / l];
        for i in 0..2 {
            // (an edge's end stays where it is)
            let sample = x.k + i as u32;
            if sample == 0 || sample + 1 >= x.samples {
                continue;
            }
            let p = x.q[i];
            let w = [p[0] - y.q[0][0], p[1] - y.q[0][1]];
            let along = (w[0] * d[0] + w[1] * d[1]) / (l * l);
            let across = w[0] * n[0] + w[1] * n[1];
            if (-1e-9..=1.0 + 1e-9).contains(&along) && best.map_or(true, |b| abs(across) < b.0) {
                // (clear of the triangulation's merge distance)
                let by = across.signum() * (2.0 * abs(across) + 4.0 * same);
                best = Some((abs(across), (x.of, sample, [p[0] - by * n[0], p[1] - by * n[1]])));
            }
        }
    }
    best.map(|b| b.1)
}

/// Distance from p to the segment s.
fn from_segment(p: V3, s: [V3; 2]) -> f64 {
    let d = sub(s[1], s[0]);
    let l2 = dot(d, d);
    let t = if l2 > 0.0 { (dot(sub(p, s[0]), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
    dist(p, madd(s[0], d, t))
}
