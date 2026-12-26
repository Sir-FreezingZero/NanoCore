//! Tessellation of B-rep shapes for display (meshes are output only, never stored).
//!
//! 1. Every edge is discretised once (chord deflection + angle), so faces sharing an
//!    edge share identical points: the mesh is watertight across faces.
//! 2. Each face is triangulated in its (u,v) domain: boundary points come from the
//!    shared edge samples mapped through the pcurves, interior points from a grid whose
//!    steps follow the surface's normal curvature, and a constrained Delaunay
//!    triangulation (incremental Lawson insertion, constraint recovery by flips,
//!    inside/outside by crossing parity) connects them. uv is measured in the grid's
//!    steps, so triangles stretch along a surface's straight direction.
//! Output: per-face vertex arrays (positions, normals, a global point id for welding),
//! triangles, per-face triangle ranges, and edge polylines.

use crate::build::M;
use crate::err::{fail, Code, R, NONE};
use crate::eval;
use crate::geom::{Curve, Curve2};
use crate::mass;
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

mod cdt;
mod edges;
mod face;
mod untangle;
pub use cdt::cdt;

const INF: f64 = f64::INFINITY;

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

/// How fine: the deflection, and the angle between neighbours' normals.
#[derive(Clone, Copy)]
struct Fineness {
    defl: f64,
    ang: f64,
}

/// An edge's samples: parameters, global point ids, points.
struct Line {
    t: Vec<f64>,
    gid: Vec<u32>,
    p: Vec<V3>,
}

struct Mesher<'a> {
    st: &'a Store,
    fine: Fineness,
    out: Mesh,
    /// edge index -> number in `lines`
    slots: M,
    lines: Vec<Line>,
    /// the next global point id
    next: u32,
}

pub fn tessellate(st: &Store, root: S, defl: f64, ang: f64) -> R<Mesh> {
    st.chk(root, None)?;
    if !(defl > 0.0) || !(ang > 0.0) {
        return fail(Code::InvalidArg, NONE, defl);
    }
    let fine = Fineness { defl, ang };
    let edges = st.explore(root, Kind::Edge);
    let mut slots = M::default();
    let mut samples: Vec<Vec<f64>> = Vec::with_capacity(edges.len());
    for e in &edges {
        slots.set(e.idx(), samples.len() as u32);
        samples.push(edges::edge_params(st, *e, defl, ang));
    }
    let faces = mass::face_uses(st, root);
    let boundaries = untangle::untangle(st, &faces, &slots, &mut samples)?;
    let mut m = Mesher { st, fine, out: Mesh::default(), slots, lines: Vec::with_capacity(edges.len()), next: 0 };
    // global points: vertices first, then edge interiors, then face interiors
    let mut vertices = M::default();
    for v in st.explore(root, Kind::Vertex) {
        vertices.set(v.idx(), m.next);
        m.next += 1;
    }
    for (e, t) in edges.iter().zip(samples) {
        m.edge(*e, t, &vertices)?;
    }
    for (f, boundary) in faces.iter().zip(&boundaries) {
        m.face(*f, boundary)?;
    }
    Ok(m.out)
}

fn push(to: &mut Vec<f32>, p: V3) {
    to.extend_from_slice(&[p[0] as f32, p[1] as f32, p[2] as f32]);
}

impl Mesher<'_> {
    fn edge(&mut self, e: S, t: Vec<f64>, vertices: &M) -> R<()> {
        let ed = &self.st.e[e.i()];
        if self.next as usize + t.len() > MAX_EDGE_POINTS {
            return fail(Code::Limit, e.0, t.len() as f64);
        }
        let mut line = Line { gid: Vec::with_capacity(t.len()), p: Vec::with_capacity(t.len()), t };
        for (k, &t) in line.t.iter().enumerate() {
            if k == 0 || k + 1 == line.t.len() {
                let v = ed.v[(k > 0) as usize];
                line.gid.push(vertices.get(v).unwrap());
                line.p.push(self.st.v[v as usize].p);
            } else {
                line.gid.push(self.next);
                self.next += 1;
                line.p.push(eval::curve_pt(&self.st.g, ed.c, t));
            }
        }
        if ed.c != NONE {
            self.out.edges.push([e.0, (self.out.edge_pts.len() / 3) as u32, line.p.len() as u32]);
            for p in &line.p {
                push(&mut self.out.edge_pts, *p);
            }
        }
        self.lines.push(line);
        Ok(())
    }
}

fn dist2(a: V2, b: V2) -> f64 {
    (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1])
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
