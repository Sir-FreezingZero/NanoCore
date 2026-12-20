//! Tessellation of B-rep shapes for display (meshes are output only, never stored).
//!
//! 1. Every edge is discretised once (chord deflection + angle), so faces sharing an
//!    edge share identical points: the mesh is watertight across faces.
//! 2. Each face is triangulated in its (u,v) domain: boundary points come from the
//!    shared edge samples mapped through the pcurves, interior points from a grid whose
//!    steps follow the surface's normal curvature, and a constrained Delaunay
//!    triangulation (incremental Lawson insertion, constraint recovery by flips,
//!    inside/outside by crossing parity) connects them. uv is scaled by the average
//!    metric so triangles are well shaped in 3D.
//! Output: per-face vertex arrays (positions, normals, a global point id for welding),
//! triangles, per-face triangle ranges, and edge polylines.

use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::geom::Curve;
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

#[derive(Default, Debug, Clone)]
pub struct Mesh {
    pub pos: Vec<f32>,
    pub nrm: Vec<f32>,
    /// global point id of each vertex (same id = same 3D point, for welding / checks)
    pub gid: Vec<u32>,
    pub tri: Vec<u32>,
    /// per face: face reference, first triangle, triangle count
    pub faces: Vec<[u32; 3]>,
    /// edge polylines: points (xyz) and per edge [edge ref, first point, count]
    pub edge_pts: Vec<f32>,
    pub edges: Vec<[u32; 3]>,
}

pub const MAX_FACE_POINTS: usize = 200_000;
/// Boundary points of one face, and edge points of one mesh, at most.
pub const MAX_FACE_BOUNDARY: usize = 50_000;
pub const MAX_EDGE_POINTS: usize = 1_000_000;

// ------------------------------------------------------------------ edges

/// Parameters of an edge discretisation.
pub(crate) fn edge_params(st: &Store, e: S, defl: f64, ang: f64) -> Vec<f64> {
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
            (0..=n).map(|i| t0 + (t1 - t0) * i as f64 / n as f64).collect()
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
            for &k in &ks {
                if k > t0 && k < t1 && k > *seeds.last().unwrap() {
                    seeds.push(k);
                }
            }
            seeds.push(t1);
            let mut out = alloc::vec![t0];
            for w in seeds.windows(2) {
                refine(g, ed.c, w[0], w[1], defl, ang, 0, &mut out);
            }
            out
        }
    }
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

// ------------------------------------------------------------------ CDT in the plane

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
fn orient(a: V2, b: V2, c: V2) -> f64 {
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
fn cdt_n(p: &[V2], segs: &[[u32; 2]]) -> R<(Vec<[u32; 3]>, usize)> {
    let n = p.len();
    if n < 3 {
        return Ok((Vec::new(), 0));
    }
    let mut lo = [INF2, INF2];
    let mut hi = [-INF2, -INF2];
    for q in p {
        lo = [min(lo[0], q[0]), min(lo[1], q[1])];
        hi = [max(hi[0], q[0]), max(hi[1], q[1])];
    }
    let sz = max(hi[0] - lo[0], hi[1] - lo[1]).max(1e-300);
    // normalise to the unit square for conditioning; super triangle far outside
    let mut pts: Vec<V2> = p.iter().map(|q| [(q[0] - lo[0]) / sz, (q[1] - lo[1]) / sz]).collect();
    pts.push([-100.0, -100.0]);
    pts.push([100.0, -100.0]);
    pts.push([0.5, 100.0]);
    let (s0, s1, s2) = (n as u32, n as u32 + 1, n as u32 + 2);
    let mut t = Tri { v: Vec::new(), n: Vec::new(), vt: alloc::vec![0; n + 3] };
    t.push([s0, s1, s2]);
    let mut last = 0u32;
    let mut stack: Vec<(u32, usize)> = Vec::new();
    let eps = 1e-14;
    // coincident points are merged onto an existing vertex when inserted
    let mut alias: Vec<u32> = (0..n as u32).collect();
    // inserted along a Z-order curve: each point near the last (a short walk), and no
    // long runs along one boundary curve (inserting a curve's samples in order builds fans
    // that every later point has to flip apart)
    let mut order: Vec<u64> = (0..n).map(|i| {
        let q = pts[i];
        let spread = |x: f64| -> u64 {
            let mut v = ((x.clamp(0.0, 1.0) * 65535.0) as u64) & 0xffff;
            v = (v | (v << 8)) & 0x00ff_00ff;
            v = (v | (v << 4)) & 0x0f0f_0f0f;
            v = (v | (v << 2)) & 0x3333_3333;
            (v | (v << 1)) & 0x5555_5555
        };
        ((spread(q[0]) | (spread(q[1]) << 1)) << 32) | i as u64
    }).collect();
    sort_u64(&mut order);
    for i in order.iter().map(|k| (k & 0xffff_ffff) as u32) {
        let q = pts[i as usize];
        // walk to the containing triangle
        let mut cur = last;
        let mut steps = 0usize;
        let found = loop {
            steps += 1;
            if steps > 4 * t.v.len() + 16 {
                break None;
            }
            let v = t.v[cur as usize];
            let mut moved = false;
            let mut k = 0;
            while k < 3 {
                let (a, b) = (pts[v[if k == 2 { 0 } else { k + 1 }] as usize], pts[v[if k == 0 { 2 } else { k - 1 }] as usize]);
                if orient(a, b, q) < 0.0 {
                    let nb = t.n[cur as usize][k];
                    if nb != NONE {
                        cur = nb;
                        moved = true;
                        break;
                    }
                }
                k += 1;
            }
            if !moved {
                break Some(cur);
            }
        };
        let tt = match found {
            Some(x) => x,
            None => {
                // fallback: linear scan
                let mut r = NONE;
                for (j, v) in t.v.iter().enumerate() {
                    if (0..3).all(|k| orient(pts[v[(k + 1) % 3] as usize], pts[v[(k + 2) % 3] as usize], q) >= 0.0) {
                        r = j as u32;
                        break;
                    }
                }
                if r == NONE {
                    return fail(Code::Internal, i, 1.0);
                }
                r
            }
        };
        let v = t.v[tt as usize];
        // points within 1e-8 of the face's size are one point (a sliver segment between
        // them could not be recovered as a constraint)
        if let Some(&dup) = v.iter().find(|&&x| x < n as u32 && dist2(pts[x as usize], q) < 1e-16) {
            alias[i as usize] = alias[dup as usize];
            continue;
        }
        let o = [
            orient(pts[v[1] as usize], pts[v[2] as usize], q),
            orient(pts[v[2] as usize], pts[v[0] as usize], q),
            orient(pts[v[0] as usize], pts[v[1] as usize], q),
        ];
        let on = (0..3).find(|&k| o[k].abs() <= eps * 1e-2);
        match on {
            Some(k) if t.n[tt as usize][k] != NONE => {
                // on edge opposite k: split both triangles into four
                let ([a, b, c], [u, n_ca, n_ab]) = t.rot(tt, k);
                let j = (0..3).find(|&j| { let x = t.v[u as usize][j]; x != b && x != c }).unwrap();
                let ([d, _, _], [_, n_bd, n_dc]) = t.rot(u, j);
                let t2 = t.push([a, i, c]);
                let u2 = t.push([d, i, b]);
                t.v[tt as usize] = [a, b, i];
                t.v[u as usize] = [d, c, i];
                t.touch(tt);
                t.touch(u);
                t.n[tt as usize] = [u2, t2, n_ab];
                t.n[t2 as usize] = [u, n_ca, tt];
                t.n[u as usize] = [t2, u2, n_dc];
                t.n[u2 as usize] = [tt, n_bd, u];
                t.link(t2, 1, n_ca);
                t.link(u2, 1, n_bd);
                t.link(tt, 2, n_ab);
                t.link(u, 2, n_dc);
                for x in [tt, t2, u, u2] {
                    let kk = (0..3).find(|&m| t.v[x as usize][m] == i).unwrap();
                    stack.push((x, kk));
                }
                last = tt;
            }
            _ => {
                let ([a, b, c], [n_bc, n_ca, n_ab]) = t.rot(tt, 0);
                let t1 = t.push([b, c, i]);
                let t2 = t.push([c, a, i]);
                t.v[tt as usize] = [a, b, i];
                t.touch(tt);
                t.n[tt as usize] = [t1, t2, n_ab];
                t.n[t1 as usize] = [t2, tt, n_bc];
                t.n[t2 as usize] = [tt, t1, n_ca];
                t.link(t1, 2, n_bc);
                t.link(t2, 2, n_ca);
                t.link(tt, 2, n_ab);
                stack.push((tt, 2));
                stack.push((t1, 2));
                stack.push((t2, 2));
                last = tt;
            }
        }
        // Lawson legalisation; the new point sits opposite the tested edge
        while let Some((x, k)) = stack.pop() {
            let u = t.n[x as usize][k];
            if u == NONE {
                continue;
            }
            let v = t.v[x as usize];
            if v[k] != i {
                continue;
            }
            let j = t.opp(u, v[(k + 1) % 3], v[(k + 2) % 3]);
            let d = t.v[u as usize][j];
            // a flip must keep every triangle counter-clockwise: the quad (i, c, d', d)
            // has to be strictly convex. Exactly, a Delaunay-illegal edge always is; next
            // to the far super-triangle corners the incircle sign can be wrong, and
            // flipping a non-convex quad would turn a triangle inside out
            let (pi, pc, pd2, pe) = (pts[v[k] as usize], pts[v[(k + 1) % 3] as usize], pts[d as usize], pts[v[(k + 2) % 3] as usize]);
            if incircle(pts[v[0] as usize], pts[v[1] as usize], pts[v[2] as usize], pts[d as usize]) > 0.0 && orient(pi, pc, pd2) > 0.0 && orient(pi, pd2, pe) > 0.0 {
                let u2 = t.flip(x, k);
                stack.push((x, 0));
                stack.push((u2, 0));
            }
        }
    }
    // constraint recovery
    let key = |a: u32, b: u32| ((a.min(b) as u64) << 32) | a.max(b) as u64;
    let mut cons: Vec<u64> = Vec::new();
    for s in segs {
        let (a, b) = (alias[s[0] as usize], alias[s[1] as usize]);
        if a != b {
            cons.push(key(a, b));
        }
    }
    sort_dedup_u64(&mut cons);
    let has = |t: &Tri, a: u32, b: u32| -> bool { t.has_edge(a, b) };
    let cross_seg = |pa: V2, pb: V2, pc: V2, pd: V2| -> bool {
        let (o1, o2) = (orient(pa, pb, pc), orient(pa, pb, pd));
        let (o3, o4) = (orient(pc, pd, pa), orient(pc, pd, pb));
        o1 * o2 < 0.0 && o3 * o4 < 0.0
    };
    // Sloan's recovery: the edges crossing (a, b), queued; one whose quad is convex is
    // flipped, and its new diagonal, if it still crosses, goes to the back of the queue
    // (as does an edge not yet flippable), which terminates. A whole pass without a flip
    // means a point lies on the constraint: it stays missing (parity fallback below).
    let mut q: alloc::collections::VecDeque<(u32, u32)> = alloc::collections::VecDeque::new();
    for &cb in &cons {
        let (a, b) = ((cb >> 32) as u32, cb as u32);
        if has(&t, a, b) {
            continue;
        }
        let (pa, pb) = (pts[a as usize], pts[b as usize]);
        let crosses = |c: u32, d: u32| c != a && c != b && d != a && d != b && cross_seg(pa, pb, pts[c as usize], pts[d as usize]);
        q.clear();
        for v in &t.v {
            for k in 0..3 {
                let (c, d) = (v[(k + 1) % 3], v[(k + 2) % 3]);
                if c < d && crosses(c, d) {
                    q.push_back((c, d));
                }
            }
        }
        let mut idle = 0usize;
        while let Some((c, d)) = q.pop_front() {
            let Some((x, k)) = t.find_edge(c, d) else { continue };
            // c, d in x's own (counter-clockwise) order
            let v = t.v[x as usize];
            let (c, d) = (v[(k + 1) % 3], v[(k + 2) % 3]);
            let u = t.n[x as usize][k];
            if u == NONE {
                continue;
            }
            let f = t.v[x as usize][k];
            let e = t.v[u as usize][t.opp(u, c, d)];
            let (pf, pc, pe, pd) = (pts[f as usize], pts[c as usize], pts[e as usize], pts[d as usize]);
            // x = (f, c, d) counter-clockwise; the quad (f, c, e, d) convex?
            if orient(pf, pc, pe) > 0.0 && orient(pf, pe, pd) > 0.0 {
                t.flip(x, k);
                idle = 0;
                if crosses(f, e) {
                    q.push_back((f, e));
                }
            } else {
                q.push_back((c, d));
                idle += 1;
                if idle > q.len() {
                    break;
                }
            }
        }
    }
    // a constraint still missing would let the parity below leak across it: then each
    // triangle is classified on its own, by the parity of the boundary segments crossed
    // by a ray from its centroid
    let missing = cons.iter().filter(|&&cb| !t.has_edge((cb >> 32) as u32, cb as u32)).count();
    if missing > 0 {
        let sg: Vec<(V2, V2)> = cons.iter().map(|&cb| (pts[(cb >> 32) as usize], pts[(cb & 0xffff_ffff) as usize])).collect();
        return Ok((t.v.iter().filter(|v| v.iter().all(|&q| q < n as u32)).filter(|v| {
            let c = [(pts[v[0] as usize][0] + pts[v[1] as usize][0] + pts[v[2] as usize][0]) / 3.0, (pts[v[0] as usize][1] + pts[v[1] as usize][1] + pts[v[2] as usize][1]) / 3.0];
            let mut inside = false;
            for &(a, b) in &sg {
                if (a[1] > c[1]) != (b[1] > c[1]) && c[0] < a[0] + (c[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]) {
                    inside = !inside;
                }
            }
            inside
        }).copied().collect(), missing));
    }
    // inside/outside by crossing parity from the super triangle
    let is_con = |a: u32, b: u32| { let k = key(a, b); let i = lower_bound(&cons, k); i < cons.len() && cons[i] == k };
    let nt = t.v.len();
    let mut depth = alloc::vec![-1i32; nt];
    let mut dq: alloc::collections::VecDeque<u32> = alloc::collections::VecDeque::new();
    for x in 0..nt {
        if t.v[x].iter().any(|&q| q >= n as u32) {
            depth[x] = 0;
            dq.push_back(x as u32);
        }
    }
    while let Some(x) = dq.pop_front() {
        let dx = depth[x as usize];
        for k in 0..3 {
            let u = t.n[x as usize][k];
            if u == NONE {
                continue;
            }
            let v = t.v[x as usize];
            let c = is_con(v[(k + 1) % 3], v[(k + 2) % 3]);
            let du = dx + c as i32;
            if depth[u as usize] < 0 || depth[u as usize] > du {
                depth[u as usize] = du;
                if c {
                    dq.push_back(u);
                } else {
                    dq.push_front(u);
                }
            }
        }
    }
    Ok((t.v.iter().zip(depth.iter()).filter(|(v, d)| **d % 2 == 1 && v.iter().all(|&q| q < n as u32)).map(|(v, _)| *v).collect(), 0))
}

const INF2: f64 = f64::INFINITY;
#[inline]
fn dist2(a: V2, b: V2) -> f64 {
    (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1])
}

// ------------------------------------------------------------------ faces

/// Parameter steps (u, v) for chord deflection and normal angle, estimated from the
/// normal curvature sampled over the uv box.
fn face_steps(st: &Store, s: u32, r: [f64; 4], defl: f64, ang: f64) -> [f64; 2] {
    let mut h = [INF2, INF2];
    const N: usize = 7;
    for i in 0..N {
        for j in 0..N {
            let u = r[0] + (r[1] - r[0]) * (i as f64 + 0.5) / N as f64;
            let v = r[2] + (r[3] - r[2]) * (j as f64 + 0.5) / N as f64;
            let e = eval::surf(&st.g, s, u, v);
            let Some(nh) = unit(eval::normal(&e), 0.0) else { continue };
            for (k, (d1, d2)) in [(e.su, e.suu), (e.sv, e.svv)].iter().enumerate() {
                let kn = abs(dot(*d2, nh));
                if kn < 1e-300 {
                    continue;
                }
                let l = len(*d1);
                // a grid cell split in two has centroid deviation ~ h^2 kn / 4; 0.7 leaves room
                // for the larger triangles that bridge to the boundary
                let hk = (0.7 * sqrt(4.0 * defl / kn)).min(if l > 0.0 { ang * l / kn } else { INF2 });
                h[k] = min(h[k], hk);
            }
        }
    }
    h
}

/// Edge samples such that no face's boundary polygon crosses itself in (u, v): where two
/// boundary chords cross (two curves of a loop meeting tangentially, sampled at different
/// rates, e.g. a circle touching a larger one from inside), the longer chord is halved in
/// its own edge, so both faces of that edge keep the same samples. A few rounds; what
/// still crosses (curves with equal curvature at a tangency) is left to the parity
/// classification in cdt.
#[inline]
fn sub2(a: V2, b: V2) -> V2 {
    [a[0] - b[0], a[1] - b[1]]
}

/// Distance from p to the segment s.
fn seg_dist3(p: V3, s: [V3; 2]) -> f64 {
    let d = sub(s[1], s[0]);
    let l2 = dot(d, d);
    let t = if l2 > 0.0 { (dot(sub(p, s[0]), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
    len(sub(p, add(s[0], scale(d, t))))
}

/// A face's uses, the (u, v) of each use's samples, and moves of samples (use, sample,
/// (u, v)) that take crossings within tolerance out of the polygon.
type Bound = (Vec<mass::Use>, Vec<Vec<V2>>, Vec<(u32, u32, V2)>);

/// Returns, per face (in mass::face_uses order), its uses and the (u, v) of each use's
/// samples in edge order (a degenerate edge: its pcurve's two ends), for the
/// triangulation to reuse.
fn untangle(st: &Store, root: S, eslot: &crate::build::M, ets: &mut [Vec<f64>]) -> R<Vec<Bound>> {
    let g = &st.g;
    let faces = mass::face_uses(st, root);
    let mut cache: Vec<Bound> = Vec::with_capacity(faces.len());
    // a boundary chord: (u, v) ends, 3D ends, the tolerance its ends are known to (edge
    // and vertex tolerances), and the edge slot and sample interval it can be halved in
    struct Sg {
        q: [V2; 2],
        tol: f64,
        slot: u32,
        k: u32,
        // 3D curve and parameters of the ends (NONE: a degenerate edge at vertex v)
        c: u32,
        t: [f64; 2],
        v: u32,
        // the chord is its whole edge and the edge's pcurve is a straight line: two such
        // chords of a valid face do not cross
        exact: bool,
        // the face's use it belongs to, and that use's sample count (the chord joins the
        // use's samples k and k + 1)
        ui: u32,
        ns: u32,
    }
    // the last round only records the samples of the final edges
    const ROUNDS: usize = 12;
    for round in 0..ROUNDS + 1 {
        let mut req: Vec<u64> = Vec::new();
        // (face, use, sample, new (u, v)) for crossings within tolerance
        let mut nudge: Vec<(u32, u32, u32, V2)> = Vec::new();
        cache.clear();
        for (fi, f) in faces.iter().enumerate() {
            let us = mass::uses(st, *f)?;
            let mut sg: Vec<Sg> = Vec::new();
            let mut uvs: Vec<Vec<V2>> = Vec::with_capacity(us.len());
            for u in &us {
                let ed = &st.e[u.e.i()];
                let tol = ed.tol.max(st.v[ed.v[0] as usize].tol).max(st.v[ed.v[1] as usize].tol);
                let slot = eslot.get(u.e.idx()).unwrap();
                if ed.c == NONE {
                    let a = eval::curve2_pt(g, u.c2, u.t0);
                    let b = eval::curve2_pt(g, u.c2, u.t1);
                    sg.push(Sg { q: [a, b], tol, slot: NONE, k: 0, c: NONE, t: [0.0; 2], v: ed.v[0], exact: matches!(g.curves2[u.c2 as usize], crate::geom::Curve2::Line { .. }), ui: uvs.len() as u32, ns: 2 });
                    uvs.push(alloc::vec![a, b]);
                    continue;
                }
                let ts = &ets[slot as usize];
                let qs: Vec<V2> = ts.iter().map(|&t| eval::curve2_pt(g, u.c2, t)).collect();
                let exact = ts.len() == 2 && matches!(g.curves2[u.c2 as usize], crate::geom::Curve2::Line { .. });
                for k in 1..ts.len() {
                    sg.push(Sg { q: [qs[k - 1], qs[k]], tol, slot, k: k as u32 - 1, c: ed.c, t: [ts[k - 1], ts[k]], v: NONE, exact, ui: uvs.len() as u32, ns: ts.len() as u32 });
                }
                uvs.push(qs);
            }
            cache.push((us, uvs, Vec::new()));
            if sg.len() < 4 || round == ROUNDS || sg.iter().all(|x| x.exact) {
                continue;
            }
            // ends that are one point: within cdt's merge distance in (u, v) (1e-8 of the
            // face's extent), or within the entities' tolerance in space (two uses meeting
            // at a vertex end within rounding, or within the vertex's tolerance, of each
            // other; chords from that vertex do not cross beyond what the topology knows)
            let (mut bl, mut bh) = ([INF2; 2], [-INF2; 2]);
            for x in &sg {
                for q in x.q {
                    bl = [min(bl[0], q[0]), min(bl[1], q[1])];
                    bh = [max(bh[0], q[0]), max(bh[1], q[1])];
                }
            }
            let tuv = 1e-8 * max(bh[0] - bl[0], bh[1] - bl[1]);
            let p3 = |x: &Sg| -> [V3; 2] {
                if x.c == NONE {
                    let p = st.v[x.v as usize].p;
                    [p, p]
                } else {
                    [eval::curve_pt(g, x.c, x.t[0]), eval::curve_pt(g, x.c, x.t[1])]
                }
            };
            // sweep along u: chords ordered by their low u, quantised monotonically to
            // 32 bits and packed with the index (the kernel's one sort); the sweep stops
            // on the quantised value, so no candidate is skipped
            let w = (bh[0] - bl[0]).max(1e-300);
            let qu = |x: f64| (((x - bl[0]) / w).clamp(0.0, 1.0) * 4294967295.0) as u64;
            let lo = |x: &Sg| qu(min(x.q[0][0], x.q[1][0]));
            let mut ord: Vec<u64> = sg.iter().enumerate().map(|(i, x)| (lo(x) << 32) | i as u64).collect();
            sort_u64(&mut ord);
            for (oi, &ki) in ord.iter().enumerate() {
                let a = &sg[(ki & 0xffff_ffff) as usize];
                let (ax1, ay0, ay1) = (max(a.q[0][0], a.q[1][0]), min(a.q[0][1], a.q[1][1]), max(a.q[0][1], a.q[1][1]));
                let qa1 = qu(ax1);
                for &kj in &ord[oi + 1..] {
                    if kj >> 32 > qa1 {
                        break;
                    }
                    let b = &sg[(kj & 0xffff_ffff) as usize];
                    if max(b.q[0][0], b.q[1][0]) < min(a.q[0][0], a.q[1][0]) || min(b.q[0][0], b.q[1][0]) > ax1 {
                        continue;
                    }
                    if a.exact && b.exact {
                        continue;
                    }
                    if max(b.q[0][1], b.q[1][1]) < ay0 || min(b.q[0][1], b.q[1][1]) > ay1 {
                        continue;
                    }
                    let near = |i: usize, j: usize| abs(a.q[i][0] - b.q[j][0]) <= tuv && abs(a.q[i][1] - b.q[j][1]) <= tuv;
                    if near(0, 0) || near(0, 1) || near(1, 0) || near(1, 1) {
                        continue;
                    }
                    let (o1, o2) = (orient(a.q[0], a.q[1], b.q[0]), orient(a.q[0], a.q[1], b.q[1]));
                    let (o3, o4) = (orient(b.q[0], b.q[1], a.q[0]), orient(b.q[0], b.q[1], a.q[1]));
                    if !(o1 * o2 < 0.0 && o3 * o4 < 0.0) {
                        continue;
                    }
                    let (pa, pb) = (p3(a), p3(b));
                    let t = a.tol.max(b.tol);
                    // ends within tolerance of each other, or chords that come within
                    // tolerance of each other in space (a flat tangency: a section curve
                    // weaving about a line), only cross within the accuracy the topology
                    // knows: halving would not part them. The crossing is then taken out of
                    // this face's (u, v) polygon instead: the end of one chord lying across
                    // the other is moved back across it, in this face only (its 3D point
                    // and the samples shared with the neighbour face stay)
                    if (0..2).any(|i| (0..2).any(|j| len(sub(pa[i], pb[j])) <= t)) || seg_dist3(pa[0], pb) <= t || seg_dist3(pa[1], pb) <= t || seg_dist3(pb[0], pa) <= t || seg_dist3(pb[1], pa) <= t {
                        let mut best: Option<(f64, u32, u32, V2)> = None;
                        for (x, y) in [(a, b), (b, a)] {
                            if x.c == NONE {
                                continue;
                            }
                            let d = sub2(y.q[1], y.q[0]);
                            let l = sqrt(d[0] * d[0] + d[1] * d[1]);
                            if !(l > 0.0) {
                                continue;
                            }
                            let nn = [-d[1] / l, d[0] / l];
                            for i in 0..2 {
                                let idx = x.k + i as u32;
                                if idx == 0 || idx + 1 >= x.ns {
                                    continue;
                                }
                                let p = x.q[i];
                                let w = sub2(p, y.q[0]);
                                let tt = (w[0] * d[0] + w[1] * d[1]) / (l * l);
                                if !(-1e-9..=1.0 + 1e-9).contains(&tt) {
                                    continue;
                                }
                                let h = w[0] * nn[0] + w[1] * nn[1];
                                // over to the side of the chord's other end, clear of cdt's
                                // merge distance
                                let push = 2.0 * abs(h) + 4.0 * tuv;
                                let q = [p[0] - h.signum() * push * nn[0], p[1] - h.signum() * push * nn[1]];
                                if best.map_or(true, |bb| abs(h) < bb.0) {
                                    best = Some((abs(h), x.ui, idx, q));
                                }
                            }
                        }
                        if let Some((_, ui, idx, q)) = best {
                            nudge.push((fi as u32, ui, idx, q));
                        }
                        continue;
                    }
                    // halve the longer chord (one that can be halved)
                    let (la, lb) = (len(sub(pa[1], pa[0])), len(sub(pb[1], pb[0])));
                    let pick = if a.slot == NONE { b } else if b.slot == NONE { a } else if la >= lb { a } else { b };
                    if pick.slot != NONE {
                        req.push(((pick.slot as u64) << 32) | pick.k as u64);
                    }
                }
            }
        }
        if req.is_empty() || round == ROUNDS {
            // the moves are an alternative: the triangulation tries them where the
            // samples as they are leave constraints it cannot make edges
            for (fi, ui, idx, q) in nudge {
                cache[fi as usize].2.push((ui, idx, q));
            }
            break;
        }
        // (slot, interval) packed, sorted, unique; inserted from the back so the
        // intervals still to come keep their indices
        sort_dedup_u64(&mut req);
        for &r in req.iter().rev() {
            let (slot, k) = ((r >> 32) as u32, r as u32);
            let ts = &mut ets[slot as usize];
            if ts.len() >= MAX_FACE_BOUNDARY {
                continue;
            }
            let m = 0.5 * (ts[k as usize] + ts[k as usize + 1]);
            ts.insert(k as usize + 1, m);
        }
    }
    Ok(cache)
}

pub fn tessellate(st: &Store, root: S, defl: f64, ang: f64) -> R<Mesh> {
    st.chk(root, None)?;
    if !(defl > 0.0) || !(ang > 0.0) {
        return fail(Code::InvalidArg, NONE, defl);
    }
    let g = &st.g;
    let mut m = Mesh::default();
    // global points: vertices first, then edge interiors, then face interiors
    let verts = st.explore(root, Kind::Vertex);
    let mut vid = crate::build::M::default();
    for (i, v) in verts.iter().enumerate() {
        vid.set(v.idx(), i as u32);
    }
    let mut next_gid = verts.len() as u32;
    // per edge: params and gids (endpoints are vertex gids)
    let edges = st.explore(root, Kind::Edge);
    let mut eslot = crate::build::M::default();
    let mut ets: Vec<Vec<f64>> = Vec::with_capacity(edges.len());
    for e in &edges {
        eslot.set(e.idx(), ets.len() as u32);
        ets.push(edge_params(st, *e, defl, ang));
    }
    let boundaries = untangle(st, root, &eslot, &mut ets)?;
    let mut eparams: Vec<(Vec<f64>, Vec<u32>, Vec<V3>)> = Vec::with_capacity(edges.len());
    for (e, ts) in edges.iter().zip(ets) {
        let ed = &st.e[e.i()];
        if next_gid as usize + ts.len() > MAX_EDGE_POINTS {
            return fail(Code::Limit, e.0, ts.len() as f64);
        }
        let mut gid = Vec::with_capacity(ts.len());
        let mut ps = Vec::with_capacity(ts.len());
        for (k, &t) in ts.iter().enumerate() {
            if k == 0 || k == ts.len() - 1 {
                let vi = ed.v[if k == 0 { 0 } else { 1 }];
                gid.push(vid.get(vi).unwrap());
                ps.push(st.v[vi as usize].p);
            } else {
                gid.push(next_gid);
                next_gid += 1;
                ps.push(eval::curve_pt(g, ed.c, t));
            }
        }
        let first = (m.edge_pts.len() / 3) as u32;
        if ed.c != NONE {
            for p in &ps {
                m.edge_pts.extend_from_slice(&[p[0] as f32, p[1] as f32, p[2] as f32]);
            }
            m.edges.push([e.0, first, ps.len() as u32]);
        }
        eparams.push((ts, gid, ps));
    }
    for (f, (us, uvs, moves)) in mass::face_uses(st, root).into_iter().zip(boundaries) {
        let s = st.f[f.i()].s;
        // uv box from the boundary samples
        let mut r = [INF2, -INF2, INF2, -INF2];
        for p in uvs.iter().flatten() {
            r = [min(r[0], p[0]), max(r[1], p[0]), min(r[2], p[1]), max(r[3], p[1])];
        }
        let mut h = face_steps(st, s, r, defl, ang);
        // boundary points
        let mut uv: Vec<V2> = Vec::new();
        let mut gids: Vec<u32> = Vec::new();
        let mut p3: Vec<V3> = Vec::new();
        let mut segs: Vec<[u32; 2]> = Vec::new();
        let mut wire = u32::MAX;
        let mut loop_start = 0usize;
        // where each use's samples went in uv (for the moves)
        let mut upos: Vec<Vec<u32>> = alloc::vec![Vec::new(); us.len()];
        for (ui, u) in us.iter().enumerate() {
            if u.wire != wire {
                wire = u.wire;
                loop_start = uv.len();
            }
            let (ts, gs, ps) = &eparams[eslot.get(u.e.idx()).unwrap() as usize];
            let ed = &st.e[u.e.i()];
            let rev = u.t0 > u.t1;
            let cnt = ts.len();
            if ed.c == NONE {
                // degenerate: sample in uv with the face's steps; all map to the vertex
                let a = eval::curve2_pt(g, u.c2, u.t0);
                let b = eval::curve2_pt(g, u.c2, u.t1);
                let k = (abs(b[0] - a[0]) / h[0]).max(abs(b[1] - a[1]) / h[1]);
                let k = if k.is_finite() { (ceil(k) as usize).clamp(1, 10_000) } else { 1 };
                for j in 0..k {
                    let t = u.t0 + (u.t1 - u.t0) * j as f64 / k as f64;
                    uv.push(eval::curve2_pt(g, u.c2, t));
                    gids.push(gs[0]);
                    p3.push(ps[0]);
                }
            } else {
                upos[ui] = alloc::vec![u32::MAX; cnt];
                for j in 0..cnt - 1 {
                    let idx = if rev { cnt - 1 - j } else { j };
                    upos[ui][idx] = uv.len() as u32;
                    uv.push(uvs[ui][idx]);
                    gids.push(gs[idx]);
                    p3.push(ps[idx]);
                }
            }
            let end_of_loop = ui + 1 == us.len() || us[ui + 1].wire != wire;
            let n = uv.len();
            if end_of_loop {
                for j in loop_start..n {
                    segs.push([j as u32, if j + 1 == n { loop_start } else { j + 1 } as u32]);
                }
            }
        }
        // a boundary this fine (a deflection tiny against the part) is refused before the
        // interior grid, whose clearance test runs over every boundary segment
        if segs.len() > MAX_FACE_BOUNDARY {
            return fail(Code::Limit, f.0, segs.len() as f64);
        }
        // interior grid; a straight direction still gets rows at most 6x the curved
        // direction's step apart (metric), so no triangle fans across a curved face
        let mid = eval::surf(g, s, 0.5 * (r[0] + r[1]), 0.5 * (r[2] + r[3]));
        let (mu, mv) = (len(mid.su).max(1e-12), len(mid.sv).max(1e-12));
        if h[0].is_finite() {
            h[1] = h[1].min(6.0 * h[0] * mu / mv);
        }
        if h[1].is_finite() {
            h[0] = h[0].min(6.0 * h[1] * mv / mu);
        }
        let (mut nu, mut nv) = (ceil((r[1] - r[0]) / h[0]), ceil((r[3] - r[2]) / h[1]));
        nu = if nu.is_finite() { nu.max(1.0) } else { 1.0 };
        nv = if nv.is_finite() { nv.max(1.0) } else { 1.0 };
        // over the point budget: thin out the denser direction first (a long straight
        // direction gives way before the curved one loses its resolution)
        while nu * nv > MAX_FACE_POINTS as f64 {
            if nu >= nv {
                nu = ceil(nu * 0.7);
            } else {
                nv = ceil(nv * 0.7);
            }
        }
        h = [(r[1] - r[0]) / nu, (r[3] - r[2]) / nv];
        let loops = {
            let mut ls: Vec<Vec<V2>> = Vec::new();
            let mut cur: Vec<V2> = Vec::new();
            for (k, sg) in segs.iter().enumerate() {
                cur.push(uv[sg[0] as usize]);
                if sg[1] as usize <= sg[0] as usize || k + 1 == segs.len() {
                    ls.push(core::mem::take(&mut cur));
                }
            }
            ls
        };
        let clear = 0.3 * min(h[0] * mu, h[1] * mv);
        // row by row: the loops' crossings of the row (winding number as mass::inside_uv
        // counts it: the signed crossings right of the point) and the boundary segments
        // within the clearance of the row, instead of every segment for every point
        let (nur, nvr) = (nu as usize, nv as usize);
        // (no interior grid point at all: nothing to set up)
        let (nur, nvr) = if nur < 2 || nvr < 2 { (0, 0) } else { (nur, nvr) };
        let mut rows: Vec<Vec<u32>> = alloc::vec![Vec::new(); nvr + 1];
        let cv = clear / mv;
        for (k, sg) in segs.iter().enumerate() {
            let (a, b) = (uv[sg[0] as usize], uv[sg[1] as usize]);
            let (lo, hi) = (min(a[1], b[1]) - cv, max(a[1], b[1]) + cv);
            let j0 = max(1.0, ceil((lo - r[2]) / h[1])) as usize;
            let j1 = min(nvr as f64 - 1.0, floor((hi - r[2]) / h[1]));
            if j1 < 1.0 || nvr == 0 {
                continue;
            }
            for j in j0..(j1 as usize) + 1 {
                rows[j].push(k as u32);
            }
        }
        let mut xs: Vec<(f64, i32)> = Vec::new();
        for j in 1..nvr {
            let v = r[2] + h[1] * j as f64;
            xs.clear();
            for l in &loops {
                for i in 0..l.len() {
                    let (a, b) = (l[i], l[(i + 1) % l.len()]);
                    let up = a[1] <= v && b[1] > v;
                    let down = a[1] > v && b[1] <= v;
                    if up || down {
                        let x = a[0] + (b[0] - a[0]) * (v - a[1]) / (b[1] - a[1]);
                        xs.push((x, if up { 1 } else { -1 }));
                    }
                }
            }
            crate::math::sort_by(&mut xs, |x, y| x.0 < y.0);
            let total: i32 = xs.iter().map(|c| c.1).sum();
            let (mut k, mut left) = (0usize, 0i32);
            for i in 1..nur {
                let q = [r[0] + h[0] * i as f64, v];
                while k < xs.len() && xs[k].0 <= q[0] {
                    left += xs[k].1;
                    k += 1;
                }
                if total - left == 0 {
                    continue;
                }
                // keep away from the boundary to avoid slivers
                let near = rows[j].iter().any(|&sk| {
                    let sg = segs[sk as usize];
                    let (a, b) = (uv[sg[0] as usize], uv[sg[1] as usize]);
                    seg_dist([(q[0] - a[0]) * mu, (q[1] - a[1]) * mv], [(b[0] - a[0]) * mu, (b[1] - a[1]) * mv]) < clear
                });
                if near {
                    continue;
                }
                uv.push(q);
                gids.push(next_gid);
                next_gid += 1;
                p3.push(eval::point(g, s, q[0], q[1]));
            }
        }
        if uv.len() > MAX_FACE_POINTS {
            return fail(Code::Limit, f.0, uv.len() as f64);
        }
        let mut scaled: Vec<V2> = uv.iter().map(|q| [q[0] * mu, q[1] * mv]).collect();
        let (mut tris, miss) = cdt_n(&scaled, &segs)?;
        if miss > 0 && !moves.is_empty() {
            let mut alt = scaled.clone();
            let mut uv2 = uv.clone();
            for &(ui, idx, q) in &moves {
                let k = upos[ui as usize].get(idx as usize).copied().unwrap_or(u32::MAX);
                if k != u32::MAX {
                    alt[k as usize] = [q[0] * mu, q[1] * mv];
                    uv2[k as usize] = q;
                }
            }
            let (t2, m2) = cdt_n(&alt, &segs)?;
            if m2 < miss {
                tris = t2;
                scaled = alt;
                uv = uv2;
            }
        }
        // refinement: a triangle whose middle is more than 1.5x the deflection off the
        // surface, along the normal (large triangles next to the boundary, where the grid
        // keeps its distance) gets a point there; a few rounds, each kept only if it
        // lowers the worst deviation
        let sag = |tris: &[[u32; 3]], uv: &[V2], p3: &[V3], gids: &[u32], out: &mut Vec<V2>| -> f64 {
            let mut worst = 0.0f64;
            for t in tris {
                let (a, b, c) = (t[0] as usize, t[1] as usize, t[2] as usize);
                if gids[a] == gids[b] || gids[b] == gids[c] || gids[a] == gids[c] {
                    continue;
                }
                let q = [(uv[a][0] + uv[b][0] + uv[c][0]) / 3.0, (uv[a][1] + uv[b][1] + uv[c][1]) / 3.0];
                let m3 = scale(add(add(p3[a], p3[b]), p3[c]), 1.0 / 3.0);
                let e = eval::surf(g, s, q[0], q[1]);
                let Some(nn) = unit(eval::normal(&e), 1e-300) else { continue };
                let d = abs(dot(sub(m3, e.p), nn));
                worst = worst.max(d);
                if d > 1.5 * defl {
                    out.push(q);
                }
            }
            worst
        };
        let mut extra: Vec<V2> = Vec::new();
        let mut cur = sag(&tris, &uv, &p3, &gids, &mut extra);
        for _ in 0..3 {
            if extra.is_empty() || uv.len() + extra.len() > MAX_FACE_POINTS {
                break;
            }
            let n0 = uv.len();
            for q in core::mem::take(&mut extra) {
                uv.push(q);
                gids.push(next_gid + (uv.len() - n0 - 1) as u32);
                p3.push(eval::point(g, s, q[0], q[1]));
                scaled.push([q[0] * mu, q[1] * mv]);
            }
            let t2 = cdt(&scaled, &segs)?;
            let mut more = Vec::new();
            let w2 = sag(&t2, &uv, &p3, &gids, &mut more);
            if w2 >= cur {
                uv.truncate(n0);
                gids.truncate(n0);
                p3.truncate(n0);
                scaled.truncate(n0);
                break;
            }
            next_gid += (uv.len() - n0) as u32;
            tris = t2;
            cur = w2;
            extra = more;
        }
        let base = (m.pos.len() / 3) as u32;
        let sgn = if f.rev() { -1.0 } else { 1.0 };
        // centre of the face's uv points: singular points (poles, apexes) take their
        // normal from a point nudged toward it (the side of the pole the face lies on)
        let cen = {
            let mut c = [0.0, 0.0];
            for q in &uv {
                c = [c[0] + q[0], c[1] + q[1]];
            }
            [c[0] / uv.len().max(1) as f64, c[1] / uv.len().max(1) as f64]
        };
        for (k, q) in uv.iter().enumerate() {
            let mut e = eval::surf(g, s, q[0], q[1]);
            let scl = len(e.su) + len(e.sv) + 1e-300;
            if len(cross(e.su, e.sv)) <= 1e-9 * scl * scl {
                let d = [cen[0] - q[0], cen[1] - q[1]];
                let l = sqrt(d[0] * d[0] + d[1] * d[1]).max(1e-300);
                let h = 1e-6 * (1.0 + abs(q[0]) + abs(q[1]));
                e = eval::surf(g, s, q[0] + d[0] / l * h, q[1] + d[1] / l * h);
            }
            let n = unit(scale(eval::normal(&e), sgn), 0.0).unwrap_or([0.0, 0.0, 0.0]);
            let p = p3[k];
            m.pos.extend_from_slice(&[p[0] as f32, p[1] as f32, p[2] as f32]);
            m.nrm.extend_from_slice(&[n[0] as f32, n[1] as f32, n[2] as f32]);
            m.gid.push(gids[k]);
        }
        let t0 = (m.tri.len() / 3) as u32;
        for tr in tris {
            let [a, b, c] = tr;
            let (ga, gb, gc) = (gids[a as usize], gids[b as usize], gids[c as usize]);
            if ga == gb || gb == gc || ga == gc {
                continue; // collapsed at a pole
            }
            if f.rev() {
                m.tri.extend_from_slice(&[base + a, base + c, base + b]);
            } else {
                m.tri.extend_from_slice(&[base + a, base + b, base + c]);
            }
        }
        m.faces.push([f.0, t0, (m.tri.len() / 3) as u32 - t0]);
    }
    Ok(m)
}

fn seg_dist(q: V2, b: V2) -> f64 {
    let l2 = b[0] * b[0] + b[1] * b[1];
    let t = if l2 > 0.0 { clamp((q[0] * b[0] + q[1] * b[1]) / l2, 0.0, 1.0) } else { 0.0 };
    sqrt(dist2(q, [b[0] * t, b[1] * t]))
}

impl Mesh {
    /// Welded check: every mesh edge (by global ids) used exactly twice, in opposite
    /// directions. Returns (edges used once, edges used >2 times or same direction).
    pub fn manifold_errors(&self) -> (usize, usize) {
        // (min << 33 | max << 1 | direction) per triangle edge
        let mut es: Vec<u64> = Vec::new();
        for t in self.tri.chunks(3) {
            for k in 0..3 {
                let (a, b) = (self.gid[t[k] as usize] as u64, self.gid[t[(k + 1) % 3] as usize] as u64);
                es.push((a.min(b) << 33) | (a.max(b) << 1) | (a < b) as u64);
            }
        }
        sort_u64(&mut es);
        let (mut open, mut bad) = (0, 0);
        let mut i = 0;
        while i < es.len() {
            let mut j = i;
            let mut s = 0i32;
            while j < es.len() && es[j] >> 1 == es[i] >> 1 {
                s += if es[j] & 1 == 1 { 1 } else { -1 };
                j += 1;
            }
            match j - i {
                1 => open += 1,
                2 if s == 0 => {}
                _ => bad += 1,
            }
            i = j;
        }
        (open, bad)
    }
    /// Enclosed volume of the triangle mesh (divergence theorem).
    pub fn volume(&self) -> f64 {
        let p = |i: u32| [self.pos[3 * i as usize] as f64, self.pos[3 * i as usize + 1] as f64, self.pos[3 * i as usize + 2] as f64];
        self.tri.chunks(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2]))) / 6.0).sum()
    }
}
