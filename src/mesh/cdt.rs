//! Constrained Delaunay triangulation in the plane: points inserted one by one (Lawson),
//! constraints recovered by flips (Sloan), inside and outside told by crossing parity.
//! (Hot code: plain loops, as the size profile leaves core's iterators as calls.)

use super::*;
use alloc::collections::VecDeque;

/// Triangles with their neighbours across the edge opposite each corner.
#[derive(Default)]
struct Tri {
    v: Vec<[u32; 3]>,
    n: Vec<[u32; 3]>,
    /// one triangle incident to each point (for edge lookup by fan walk)
    vt: Vec<u32>,
}

/// Twice the signed area of (a, b, c), evaluated on the points in one canonical
/// (lexicographic) order and signed by the permutation, so the rounded value is exactly
/// antisymmetric: the two triangles sharing an edge never both see a point on it as
/// outside (which left point location without a triangle).
/// (Hot in triangulation: plain code, inlined; the size profile leaves core's iterators
/// as calls.)
#[inline(always)]
pub(super) fn orient(a: V2, b: V2, c: V2) -> f64 {
    #[inline(always)]
    fn lt(p: V2, q: V2) -> bool {
        p[0] < q[0] || (p[0] == q[0] && p[1] < q[1])
    }
    let (mut a, mut b, mut c, mut neg) = (a, b, c, false);
    if lt(b, a) {
        (a, b) = (b, a);
        neg = !neg;
    }
    if lt(c, b) {
        (b, c) = (c, b);
        neg = !neg;
    }
    if lt(b, a) {
        (a, b) = (b, a);
        neg = !neg;
    }
    let r = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    if neg { -r } else { r }
}

#[inline(always)]
fn incircle(a: V2, b: V2, c: V2, d: V2) -> f64 {
    let (adx, ady) = (a[0] - d[0], a[1] - d[1]);
    let (bdx, bdy) = (b[0] - d[0], b[1] - d[1]);
    let (cdx, cdy) = (c[0] - d[0], c[1] - d[1]);
    let ad = adx * adx + ady * ady;
    let bd = bdx * bdx + bdy * bdy;
    let cd = cdx * cdx + cdy * cdy;
    adx * (bdy * cd - bd * cdy) - ady * (bdx * cd - bd * cdx) + ad * (bdx * cdy - bdy * cdx)
}

impl Tri {
    #[inline(always)]
    fn opp(&self, t: u32, a: u32, b: u32) -> usize {
        // the vertex that is neither a nor b
        let v = self.v[t as usize];
        if v[0] != a && v[0] != b {
            0
        } else if v[1] != a && v[1] != b {
            1
        } else if v[2] != a && v[2] != b {
            2
        } else {
            0
        }
    }
    /// set t's neighbour across edge k to u, and u's back link
    fn link(&mut self, t: u32, k: usize, u: u32) {
        self.n[t as usize][k] = u;
        if u != NONE {
            let v = self.v[t as usize];
            let kk = self.opp(u, v[(k + 1) % 3], v[(k + 2) % 3]);
            self.n[u as usize][kk] = t;
        }
    }
    fn rot(&self, t: u32, k: usize) -> ([u32; 3], [u32; 3]) {
        let (v, n) = (self.v[t as usize], self.n[t as usize]);
        ([v[k], v[(k + 1) % 3], v[(k + 2) % 3]], [n[k], n[(k + 1) % 3], n[(k + 2) % 3]])
    }
    /// flip the edge opposite vertex k of t; afterwards t = (a, b, d), u = (a, d, c)
    fn flip(&mut self, t: u32, k: usize) -> u32 {
        let ([a, b, c], [u, n_ca, n_ab]) = self.rot(t, k);
        let j = self.opp(u, b, c);
        let ([d, _, _], [_, n_bd, n_dc]) = self.rot(u, j);
        self.v[t as usize] = [a, b, d];
        self.v[u as usize] = [a, d, c];
        self.n[t as usize] = [n_bd, u, n_ab];
        self.n[u as usize] = [n_dc, n_ca, t];
        self.link(t, 0, n_bd);
        self.link(u, 1, n_ca);
        self.touch(t);
        self.touch(u);
        u
    }
    fn push(&mut self, v: [u32; 3]) -> u32 {
        self.v.push(v);
        self.n.push([NONE; 3]);
        let t = self.v.len() as u32 - 1;
        self.touch(t);
        t
    }
    #[inline(always)]
    fn touch(&mut self, t: u32) {
        let v = self.v[t as usize];
        self.vt[v[0] as usize] = t;
        self.vt[v[1] as usize] = t;
        self.vt[v[2] as usize] = t;
    }
    /// The triangle holding edge (a, b) with the index of its vertex opposite the edge.
    fn find_edge(&self, a: u32, b: u32) -> Option<(u32, usize)> {
        let opp = |t: u32| -> Option<(u32, usize)> {
            let v = self.v[t as usize];
            if v.contains(&a) && v.contains(&b) { (0..3).find(|&k| v[k] != a && v[k] != b).map(|k| (t, k)) } else { None }
        };
        let start = self.vt[a as usize];
        let mut t = start;
        for _ in 0..4096 {
            if let Some(r) = opp(t) {
                return Some(r);
            }
            let v = self.v[t as usize];
            let k = (0..3).find(|&k| v[k] == a)?;
            let nb = self.n[t as usize][(k + 2) % 3];
            if nb == NONE || nb == start {
                break;
            }
            t = nb;
        }
        (0..self.v.len() as u32).find_map(opp)
    }
    /// Is (a, b) an edge? Walk the fan of triangles around a.
    fn has_edge(&self, a: u32, b: u32) -> bool {
        let start = self.vt[a as usize];
        let mut t = start;
        for _ in 0..4096 {
            let v = self.v[t as usize];
            if v.contains(&b) {
                return true;
            }
            // next triangle around a: across the edge (a, v[k+1]) where v[k] == a
            let k = (0..3).find(|&k| v[k] == a).unwrap();
            let nb = self.n[t as usize][(k + 2) % 3];
            if nb == NONE || nb == start {
                break;
            }
            t = nb;
        }
        // open fan (or very high valence): fall back to a scan
        self.v.iter().any(|v| v.contains(&a) && v.contains(&b))
    }
}

/// Constrained Delaunay triangulation. `segs` are constraint edges (point indices);
/// returns triangles inside the constraint loops (crossing parity), CCW.
pub fn cdt(p: &[V2], segs: &[[u32; 2]]) -> R<Vec<[u32; 3]>> {
    Ok(cdt_n(p, segs)?.0)
}

/// cdt, and how many constraints it could not make edges (then the triangles are
/// classified one by one, and the mesh is not closed along those).
pub(super) fn cdt_n(p: &[V2], segs: &[[u32; 2]]) -> R<(Vec<[u32; 3]>, usize)> {
    if p.len() < 3 {
        return Ok((Vec::new(), 0));
    }
    let mut c = Cdt::new(p);
    for i in c.z_order() {
        c.insert(i)?;
    }
    let mut constraints: Vec<u64> = Vec::new();
    for s in segs {
        let (a, b) = (c.alias[s[0] as usize], c.alias[s[1] as usize]);
        if a != b {
            constraints.push(key(a, b));
        }
    }
    sort_dedup_u64(&mut constraints);
    for k in &constraints {
        c.recover((k >> 32) as u32, *k as u32);
    }
    let missing = constraints.iter().filter(|k| !c.t.has_edge((**k >> 32) as u32, **k as u32)).count();
    Ok((if missing > 0 { c.inside_one_by_one(&constraints) } else { c.inside(&constraints) }, missing))
}

/// An edge, whichever way.
fn key(a: u32, b: u32) -> u64 {
    ((a.min(b) as u64) << 32) | a.max(b) as u64
}

struct Cdt {
    /// the points in the unit square (for conditioning), then the three corners of a triangle
    /// far around it
    pts: Vec<V2>,
    n: usize,
    t: Tri,
    /// the point each one is merged with (points within 1e-8 of the whole's size are one: a
    /// sliver segment between them could not be recovered as a constraint)
    alias: Vec<u32>,
    /// where the last point went in: the next is looked for from there
    last: u32,
    /// triangles to look at again, each with a corner's number (kept between insertions)
    stack: Vec<(u32, usize)>,
}

impl Cdt {
    fn new(p: &[V2]) -> Cdt {
        let n = p.len();
        let (mut lo, mut hi) = ([INF; 2], [-INF; 2]);
        for q in p {
            lo = [min(lo[0], q[0]), min(lo[1], q[1])];
            hi = [max(hi[0], q[0]), max(hi[1], q[1])];
        }
        let size = max(hi[0] - lo[0], hi[1] - lo[1]).max(1e-300);
        let mut pts: Vec<V2> = p.iter().map(|q| [(q[0] - lo[0]) / size, (q[1] - lo[1]) / size]).collect();
        pts.extend([[-100.0, -100.0], [100.0, -100.0], [0.5, 100.0]]);
        let mut t = Tri { vt: alloc::vec![0; n + 3], ..Tri::default() };
        t.push([n as u32, n as u32 + 1, n as u32 + 2]);
        Cdt { pts, n, t, alias: (0..n as u32).collect(), last: 0, stack: Vec::new() }
    }

    /// The points along a Z-order curve: each near the last (a short walk), and no long runs
    /// along one boundary curve (inserting a curve's samples in order builds fans that every
    /// later point has to flip apart).
    fn z_order(&self) -> Vec<u32> {
        let spread = |x: f64| -> u64 {
            let mut v = ((x.clamp(0.0, 1.0) * 65535.0) as u64) & 0xffff;
            v = (v | (v << 8)) & 0x00ff_00ff;
            v = (v | (v << 4)) & 0x0f0f_0f0f;
            v = (v | (v << 2)) & 0x3333_3333;
            (v | (v << 1)) & 0x5555_5555
        };
        let mut order: Vec<u64> = (0..self.n).map(|i| ((spread(self.pts[i][0]) | (spread(self.pts[i][1]) << 1)) << 32) | i as u64).collect();
        sort_u64(&mut order);
        order.into_iter().map(|k| k as u32).collect()
    }

    #[inline(always)]
    fn turn(&self, a: u32, b: u32, c: u32) -> f64 {
        orient(self.pts[a as usize], self.pts[b as usize], self.pts[c as usize])
    }

    // ------------------------------------------------------------------- insertion

    /// The triangle that holds point i: by a walk toward it, else by looking at all.
    fn locate(&self, i: u32) -> R<u32> {
        let mut at = self.last;
        'walk: for _ in 0..4 * self.t.v.len() + 16 {
            let v = self.t.v[at as usize];
            let mut k = 0;
            while k < 3 {
                let next = self.t.n[at as usize][k];
                if next != NONE && self.turn(v[if k == 2 { 0 } else { k + 1 }], v[if k == 0 { 2 } else { k - 1 }], i) < 0.0 {
                    at = next;
                    continue 'walk;
                }
                k += 1;
            }
            return Ok(at);
        }
        for (j, v) in self.t.v.iter().enumerate() {
            if (0..3).all(|k| self.turn(v[(k + 1) % 3], v[(k + 2) % 3], i) >= 0.0) {
                return Ok(j as u32);
            }
        }
        fail(Code::Internal, i, 1.0)
    }

    fn insert(&mut self, i: u32) -> R<()> {
        let at = self.locate(i)?;
        self.last = at;
        let v = self.t.v[at as usize];
        for x in v {
            if (x as usize) < self.n && dist2(self.pts[x as usize], self.pts[i as usize]) < 1e-16 {
                self.alias[i as usize] = self.alias[x as usize];
                return Ok(());
            }
        }
        let on = (0..3).find(|&k| abs(self.turn(v[(k + 1) % 3], v[(k + 2) % 3], i)) <= 1e-16);
        match on {
            Some(k) if self.t.n[at as usize][k] != NONE => self.split_edge(at, k, i),
            _ => self.split_face(at, i),
        }
        self.legalise(i);
        Ok(())
    }

    /// Point i on the edge of `at` opposite its corner k: both triangles there split in two.
    /// The four around the point go to the stack, each with the point's corner.
    fn split_edge(&mut self, at: u32, k: usize, i: u32) {
        let t = &mut self.t;
        let ([a, b, c], [u, n_ca, n_ab]) = t.rot(at, k);
        let ([d, _, _], [_, n_bd, n_dc]) = t.rot(u, t.opp(u, b, c));
        let t2 = t.push([a, i, c]);
        let u2 = t.push([d, i, b]);
        t.v[at as usize] = [a, b, i];
        t.v[u as usize] = [d, c, i];
        t.touch(at);
        t.touch(u);
        t.n[at as usize] = [u2, t2, n_ab];
        t.n[t2 as usize] = [u, n_ca, at];
        t.n[u as usize] = [t2, u2, n_dc];
        t.n[u2 as usize] = [at, n_bd, u];
        t.link(t2, 1, n_ca);
        t.link(u2, 1, n_bd);
        t.link(at, 2, n_ab);
        t.link(u, 2, n_dc);
        self.stack.extend_from_slice(&[(at, 2), (t2, 1), (u, 2), (u2, 1)]);
    }

    /// Point i inside `at`: that split in three.
    fn split_face(&mut self, at: u32, i: u32) {
        let t = &mut self.t;
        let ([a, b, c], [n_bc, n_ca, n_ab]) = t.rot(at, 0);
        let t1 = t.push([b, c, i]);
        let t2 = t.push([c, a, i]);
        t.v[at as usize] = [a, b, i];
        t.touch(at);
        t.n[at as usize] = [t1, t2, n_ab];
        t.n[t1 as usize] = [t2, at, n_bc];
        t.n[t2 as usize] = [at, t1, n_ca];
        t.link(t1, 2, n_bc);
        t.link(t2, 2, n_ca);
        t.link(at, 2, n_ab);
        self.stack.extend_from_slice(&[(at, 2), (t1, 2), (t2, 2)]);
    }

    /// Flips edges until all are Delaunay again around the new point i, which is the given
    /// corner of each triangle in the stack.
    fn legalise(&mut self, i: u32) {
        while let Some((x, k)) = self.stack.pop() {
            let u = self.t.n[x as usize][k];
            let v = self.t.v[x as usize];
            if u == NONE || v[k] != i {
                continue;
            }
            let (c, e) = (v[(k + 1) % 3], v[(k + 2) % 3]);
            let d = self.t.v[u as usize][self.t.opp(u, c, e)];
            // a flip must keep every triangle counter-clockwise: the quad (i, c, d, e) has to
            // be strictly convex. Exactly, a Delaunay-illegal edge always is; next to the far
            // corners the incircle sign can be wrong, and flipping a non-convex quad would
            // turn a triangle inside out
            let p = |x: u32| self.pts[x as usize];
            if incircle(p(v[0]), p(v[1]), p(v[2]), p(d)) > 0.0 && self.turn(i, c, d) > 0.0 && self.turn(i, d, e) > 0.0 {
                let u2 = self.t.flip(x, k);
                self.stack.push((x, 0));
                self.stack.push((u2, 0));
            }
        }
    }

    // ----------------------------------------------------------------- constraints

    /// Makes (a, b) an edge. Sloan's recovery: the edges crossing it, queued; one whose quad is
    /// convex is flipped, and its new diagonal, if it still crosses, goes to the back of the
    /// queue (as does an edge not yet flippable), which terminates. A whole pass without a flip
    /// means a point lies on the constraint: it stays missing.
    fn recover(&mut self, a: u32, b: u32) {
        if self.t.has_edge(a, b) {
            return;
        }
        let mut queue: VecDeque<(u32, u32)> = VecDeque::new();
        for v in &self.t.v {
            for k in 0..3 {
                let (c, d) = (v[(k + 1) % 3], v[(k + 2) % 3]);
                if c < d && self.crosses(a, b, c, d) {
                    queue.push_back((c, d));
                }
            }
        }
        let mut idle = 0usize;
        while let Some((c, d)) = queue.pop_front() {
            let Some((x, k)) = self.t.find_edge(c, d) else { continue };
            let u = self.t.n[x as usize][k];
            if u == NONE {
                continue;
            }
            // x = (f, c, d) counter-clockwise; the quad (f, c, e, d) convex?
            let ([f, c, d], _) = self.t.rot(x, k);
            let e = self.t.v[u as usize][self.t.opp(u, c, d)];
            if self.turn(f, c, e) > 0.0 && self.turn(f, e, d) > 0.0 {
                self.t.flip(x, k);
                idle = 0;
                if self.crosses(a, b, f, e) {
                    queue.push_back((f, e));
                }
            } else {
                queue.push_back((c, d));
                idle += 1;
                if idle > queue.len() {
                    break;
                }
            }
        }
    }

    /// Whether edges (a, b) and (c, d) cross inside both.
    fn crosses(&self, a: u32, b: u32, c: u32, d: u32) -> bool {
        c != a && c != b && d != a && d != b && self.turn(a, b, c) * self.turn(a, b, d) < 0.0 && self.turn(c, d, a) * self.turn(c, d, b) < 0.0
    }

    // ----------------------------------------------------------------- inside, outside

    fn is_own(&self, v: &[u32; 3]) -> bool {
        v[0] < self.n as u32 && v[1] < self.n as u32 && v[2] < self.n as u32
    }

    /// The triangles an odd number of constraints away from the outside.
    fn inside(&self, constraints: &[u64]) -> Vec<[u32; 3]> {
        let constrained = |a: u32, b: u32| {
            let k = key(a, b);
            let i = lower_bound(constraints, k);
            i < constraints.len() && constraints[i] == k
        };
        let t = &self.t;
        let mut depth = alloc::vec![-1i32; t.v.len()];
        let mut queue: VecDeque<u32> = VecDeque::new();
        for (x, v) in t.v.iter().enumerate() {
            if !self.is_own(v) {
                depth[x] = 0;
                queue.push_back(x as u32);
            }
        }
        while let Some(x) = queue.pop_front() {
            let v = t.v[x as usize];
            for k in 0..3 {
                let u = t.n[x as usize][k];
                if u == NONE {
                    continue;
                }
                let over = constrained(v[(k + 1) % 3], v[(k + 2) % 3]);
                let d = depth[x as usize] + over as i32;
                if depth[u as usize] < 0 || depth[u as usize] > d {
                    depth[u as usize] = d;
                    if over { queue.push_back(u) } else { queue.push_front(u) }
                }
            }
        }
        t.v.iter().zip(&depth).filter(|(v, d)| **d % 2 == 1 && self.is_own(v)).map(|(v, _)| *v).collect()
    }

    /// A constraint missing would let the parity leak across it: then each triangle is
    /// classified on its own, by the boundary segments a ray from its centroid crosses.
    fn inside_one_by_one(&self, constraints: &[u64]) -> Vec<[u32; 3]> {
        let p = |x: u32| self.pts[x as usize];
        let segments: Vec<(V2, V2)> = constraints.iter().map(|k| (p((k >> 32) as u32), p(*k as u32))).collect();
        let inside = |v: &&[u32; 3]| {
            let c = [0, 1].map(|k| (p(v[0])[k] + p(v[1])[k] + p(v[2])[k]) / 3.0);
            let crossed = |(a, b): &&(V2, V2)| (a[1] > c[1]) != (b[1] > c[1]) && c[0] < a[0] + (c[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
            segments.iter().filter(crossed).count() % 2 == 1
        };
        self.t.v.iter().filter(|v| self.is_own(v)).filter(inside).copied().collect()
    }
}
