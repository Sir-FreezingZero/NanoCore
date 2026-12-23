//! A shape from triangles: welded, neighbours on one plane merged into faces.

use super::*;
use crate::err::{fail, Code, Error, NONE};
use crate::geom::Curve;

/// Welded triangles.
struct Facets {
    points: Vec<V3>,
    triangles: Vec<[u32; 3]>,
    /// per triangle side: the other triangle across it (only where exactly two share it)
    across: Vec<[u32; 3]>,
    closed: bool,
}

/// Neighbouring triangles that become one plane face.
struct Region {
    /// its plane: a point and the normal of the triangle it grew from
    at: V3,
    normal: V3,
    /// how far its points are from the plane
    off: f64,
}

/// The new shape's vertices and edges.
struct Skeleton {
    /// per point: its vertex (once made) and tolerance
    vertices: Vec<S>,
    tol: Vec<f64>,
    /// by end points, sorted
    edges: Vec<((u32, u32), S)>,
}

/// Shape from an STL file (StlAPI_Reader): identical vertices welded, degenerate
/// triangles dropped, triangles that share an edge sharing it; a solid when every edge
/// has two triangles (turned outward if the file's winding is inward), else a shell.
/// With `merge` > 0, neighbouring triangles whose vertices lie within `merge` of one plane
/// become one planar face (the planar faces of a CAD part come back as faces, not
/// triangles); 0 keeps a face per triangle; < 0 merges within 1e-6 of the model's size.
pub fn stl_read(st: &mut Store, data: &[u8], merge: f64) -> R<S> {
    let triangles = stl_triangles(data)?;
    // (enough for the files' f32 rounding)
    let merge = if merge < 0.0 { 1e-6 * triangles.iter().flatten().flatten().fold(1e-3f64, |m, x| max(m, abs(*x))) } else { merge };
    let facets = Facets::weld(&triangles)?;
    let (of, regions) = facets.regions(merge);
    let mut skeleton = facets.skeleton(&of, &regions);
    // the regions' boundaries: sides without a neighbour in the same region
    let mut sides: Vec<(u32, u32, u32)> = Vec::new();
    for (i, t) in facets.triangles.iter().enumerate() {
        for s in 0..3 {
            let o = facets.across[i][s];
            if o == NONE || of[o as usize] != of[i] {
                sides.push((of[i], t[s], t[(s + 1) % 3]));
            }
        }
    }
    crate::math::sort_by(&mut sides, |a, b| a < b);
    let mut faces = Vec::with_capacity(regions.len());
    for own in sides.chunk_by(|a, b| a.0 == b.0) {
        let r = own[0].0;
        let loops = chained(own)?;
        faces.push(facets.face(st, &regions[r as usize], r, &loops, &mut skeleton)?);
    }
    let shell = st.shell(&faces)?;
    if !facets.closed {
        return Ok(shell);
    }
    let solid = st.solid(&[shell])?;
    // outward: a positive volume (else the file's winding was inward)
    if crate::mass::volume(st, solid)? >= 0.0 {
        return Ok(solid);
    }
    let turned: Vec<S> = faces.iter().map(|f| f.flip()).collect();
    let shell = st.shell(&turned)?;
    st.solid(&[shell])
}

/// A region's sides (region, from, to), sorted, as closed loops. A point left by more than one
/// side would make the chaining ambiguous: such regions are refused.
fn chained(sides: &[(u32, u32, u32)]) -> R<Vec<Vec<(u32, u32)>>> {
    let r = sides[0].0 as f64;
    if sides.windows(2).any(|w| w[0].1 == w[1].1) {
        return fail(Code::Topology, NONE, r);
    }
    let mut used = alloc::vec![false; sides.len()];
    let mut loops = Vec::new();
    for first in 0..sides.len() {
        if used[first] {
            continue;
        }
        let mut one = Vec::new();
        let mut at = first;
        while !used[at] {
            used[at] = true;
            one.push((sides[at].1, sides[at].2));
            let Ok(next) = sides.binary_search_by_key(&sides[at].2, |x| x.1) else { return fail(Code::NotClosed, NONE, r) };
            at = next;
        }
        if at != first {
            return fail(Code::NotClosed, NONE, r);
        }
        loops.push(one);
    }
    Ok(loops)
}

impl Facets {
    /// Equal points as one, degenerate triangles dropped, neighbours found.
    fn weld(triangles: &[[V3; 3]]) -> R<Facets> {
        let key = |p: &V3| p.map(|x| x.to_bits());
        let mut corners: Vec<(V3, u32)> = triangles.iter().flatten().enumerate().map(|(i, p)| (*p, i as u32)).collect();
        crate::math::sort_by(&mut corners, |a, b| key(&a.0) < key(&b.0));
        let mut number = alloc::vec![0u32; corners.len()];
        let mut points: Vec<V3> = Vec::new();
        for (p, corner) in &corners {
            if points.last().map_or(true, |l| key(l) != key(p)) {
                points.push(*p);
            }
            number[*corner as usize] = points.len() as u32 - 1;
        }
        let mut out = Facets { points, triangles: Vec::new(), across: Vec::new(), closed: true };
        for t in number.chunks(3) {
            let t = [t[0], t[1], t[2]];
            if t[0] != t[1] && t[1] != t[2] && t[0] != t[2] && len(out.area(&t)) > 1e-300 {
                out.triangles.push(t);
            }
        }
        if out.triangles.is_empty() {
            return fail(Code::Degenerate, NONE, 0.0);
        }
        out.find_neighbours();
        Ok(out)
    }

    /// Twice a triangle's area, along its normal.
    fn area(&self, t: &[u32; 3]) -> V3 {
        let [a, b, c] = t.map(|i| self.points[i as usize]);
        cross(sub(b, a), sub(c, a))
    }

    fn find_neighbours(&mut self) {
        // (end points, triangle, side)
        let mut sides: Vec<((u32, u32), u32, u32)> = Vec::with_capacity(3 * self.triangles.len());
        for (i, t) in self.triangles.iter().enumerate() {
            for s in 0..3 {
                let (a, b) = (t[s], t[(s + 1) % 3]);
                sides.push(((a.min(b), a.max(b)), i as u32, s as u32));
            }
        }
        crate::math::sort_by(&mut sides, |a, b| a < b);
        self.across = alloc::vec![[NONE; 3]; self.triangles.len()];
        for one in sides.chunk_by(|a, b| a.0 == b.0) {
            if let [a, b] = one {
                self.across[a.1 as usize][a.2 as usize] = b.1;
                self.across[b.1 as usize][b.2 as usize] = a.1;
            } else {
                self.closed = false;
            }
        }
    }

    /// Triangles grown from a seed while every point stays within `merge` of the seed's plane
    /// (0: each alone): each triangle's region, and the regions.
    fn regions(&self, merge: f64) -> (Vec<u32>, Vec<Region>) {
        let normal = |t: usize| unit(self.area(&self.triangles[t]), 1e-300).unwrap_or([0.0; 3]);
        let mut of = alloc::vec![NONE; self.triangles.len()];
        let mut regions: Vec<Region> = Vec::new();
        for seed in 0..self.triangles.len() {
            if of[seed] != NONE {
                continue;
            }
            let mut region = Region { at: self.points[self.triangles[seed][0] as usize], normal: normal(seed), off: 0.0 };
            of[seed] = regions.len() as u32;
            let mut stack = alloc::vec![seed];
            while let Some(t) = stack.pop() {
                let off = |t: usize| self.triangles[t].iter().map(|v| abs(dot(sub(self.points[*v as usize], region.at), region.normal))).fold(0.0, max);
                let farthest = off(t);
                for o in self.across[t] {
                    if merge > 0.0 && o != NONE && of[o as usize] == NONE && dot(normal(o as usize), region.normal) > 0.0 && off(o as usize) <= merge {
                        of[o as usize] = regions.len() as u32;
                        stack.push(o as usize);
                    }
                }
                region.off = max(region.off, farthest);
            }
            regions.push(region);
        }
        (of, regions)
    }

    /// No vertices yet, each with the tolerance that takes in its regions' flatness.
    fn skeleton(&self, of: &[u32], regions: &[Region]) -> Skeleton {
        let mut tol = alloc::vec![0.0f64; self.points.len()];
        for (t, r) in self.triangles.iter().zip(of) {
            for v in t {
                tol[*v as usize] = max(tol[*v as usize], 2.0 * regions[*r as usize].off);
            }
        }
        Skeleton { vertices: alloc::vec![S::NONE; self.points.len()], tol, edges: Vec::new() }
    }

    /// Region number r as a face.
    fn face(&self, st: &mut Store, region: &Region, r: u32, loops: &[Vec<(u32, u32)>], skeleton: &mut Skeleton) -> R<S> {
        let frame = Frame::new(region.at, region.normal, None).ok_or(Error::new(Code::Degenerate, NONE, r as f64))?;
        let plane = st.g.plane(frame)?;
        // the outer loop (counter-clockwise about the normal) first
        let mut wires: Vec<(f64, S)> = Vec::new();
        for l in loops {
            let mut edges = Vec::with_capacity(l.len());
            let mut area = [0.0; 3];
            for &(a, b) in l {
                edges.push(self.edge(st, a, b, skeleton)?);
                area = add(area, cross(self.points[a as usize], self.points[b as usize]));
            }
            wires.push((dot(area, region.normal), st.wire(&edges)?));
        }
        crate::math::sort_by(&mut wires, |a, b| b.0 < a.0);
        if wires.iter().filter(|w| w.0 > 0.0).count() != 1 {
            return fail(Code::Topology, NONE, r as f64);
        }
        let wires: Vec<S> = wires.iter().map(|w| w.1).collect();
        if region.off == 0.0 {
            return crate::build::face_auto(st, plane, &wires, 0.0);
        }
        // (pcurves: the edges projected into the plane, which they lie in to its flatness)
        for w in &wires {
            for e in st.kids(*w).to_vec() {
                let Curve::Line { o, d } = st.g.curves[st.e[e.i()].c as usize] else { return fail(Code::Geometry, e.0, 0.0) };
                let q = frame.to_local(o);
                let c2 = st.g.line2([q[0], q[1]], [dot(d, frame.x), dot(d, frame.y())])?;
                st.add_pcurve(e.fwd(), plane, [c2, NONE])?;
            }
        }
        st.face(plane, &wires, 2.0 * region.off)
    }

    /// The edge from point a to point b.
    fn edge(&self, st: &mut Store, a: u32, b: u32, skeleton: &mut Skeleton) -> R<S> {
        for v in [a, b].map(|v| v as usize) {
            if skeleton.vertices[v] == S::NONE {
                skeleton.vertices[v] = st.vertex(self.points[v], skeleton.tol[v])?;
            }
        }
        let ends = (a.min(b), a.max(b));
        let e = match skeleton.edges.binary_search_by_key(&ends, |x| x.0) {
            Ok(i) => skeleton.edges[i].1,
            Err(i) => {
                let (u, v) = (ends.0 as usize, ends.1 as usize);
                let (p, q) = (self.points[u], self.points[v]);
                let line = st.g.line(p, sub(q, p))?;
                let e = st.edge(line, 0.0, dist(p, q), skeleton.vertices[u], skeleton.vertices[v], min(skeleton.tol[u], skeleton.tol[v]))?;
                skeleton.edges.insert(i, (ends, e));
                e
            }
        };
        Ok(if a == ends.0 { e } else { e.flip() })
    }
}
