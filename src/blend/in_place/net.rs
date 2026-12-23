//! The edges of a network, and the plan of what becomes of the faces and edges around them.

use super::*;

/// One blended edge: a line between two planes, or an arc between a plane normal to its axis
/// and a coaxial cylinder or cone.
pub(super) struct NetEdge {
    pub edge: S,
    pub faces: [EUse; 2],
    pub convex: bool,
    pub shape: Shape,
    /// how far the blend reaches on each face (from the edge to the contact)
    pub reach: [f64; 2],
}

pub(super) enum Shape {
    Line(Line),
    Arc(Arc),
}

/// A blend along a line; the points are those of the section at the line's start.
#[derive(Clone, Copy)]
pub(super) struct Line {
    pub start: V3,
    pub dir: V3,
    pub length: f64,
    /// on each face
    pub contact: [V3; 2],
    /// the middle of the blend
    pub middle: V3,
    /// the centre of the ball
    pub axis: V3,
}

/// A blend along an arc; its section in (radius, height) about the arc's axis.
#[derive(Clone, Copy)]
pub(super) struct Arc {
    pub circle: Frame,
    pub range: [f64; 2],
    pub edge: V2,
    pub contact: [V2; 2],
    pub middle: V2,
    pub centre: V2,
}

impl Arc {
    fn place(&self, angle: f64, q: V2) -> V3 {
        let f = self.circle;
        let (sn, cs) = sincos(angle);
        add(madd(madd(f.o, f.x, q[0] * cs), f.y(), q[0] * sn), scale(f.z, q[1]))
    }

    /// The radial direction half way along.
    pub fn mid_radial(&self) -> V3 {
        let (sn, cs) = sincos(0.5 * (self.range[0] + self.range[1]));
        add(scale(self.circle.x, cs), scale(self.circle.y(), sn))
    }
}

impl NetEdge {
    pub fn ends(&self, st: &Store) -> [u32; 2] {
        st.e[self.edge.i()].v
    }

    /// The blend's line, for corners that are made between lines only.
    pub fn line(&self) -> R<&Line> {
        match &self.shape {
            Shape::Line(l) => Ok(l),
            _ => decline(),
        }
    }

    /// Which of the edge's two faces f is.
    pub fn side_of(&self, f: S) -> Option<usize> {
        self.faces.iter().position(|u| u.f.idx() == f.idx())
    }

    fn at(&self, st: &Store, v: u32, on_line: impl Fn(&Line) -> V3, on_arc: impl Fn(&Arc) -> V2) -> V3 {
        match &self.shape {
            Shape::Line(l) => madd(on_line(l), l.dir, dot(sub(st.v[v as usize].p, l.start), l.dir)),
            Shape::Arc(a) => a.place(a.range[(self.ends(st)[0] != v) as usize], on_arc(a)),
        }
    }

    /// The contact on a side's face, in the section at vertex v (or for a line, in the plane
    /// normal to it there).
    pub fn contact_at(&self, st: &Store, v: u32, side: usize) -> V3 {
        self.at(st, v, |l| l.contact[side], |a| a.contact[side])
    }

    /// The middle of the blend there.
    pub fn middle_at(&self, st: &Store, v: u32) -> V3 {
        self.at(st, v, |l| l.middle, |a| a.middle)
    }

    /// Unit tangent at vertex v, in the edge's own direction.
    pub fn tangent(&self, st: &Store, v: u32) -> V3 {
        match &self.shape {
            Shape::Line(l) => l.dir,
            Shape::Arc(a) => {
                let (sn, cs) = sincos(a.range[(self.ends(st)[0] != v) as usize]);
                add(scale(a.circle.x, -sn), scale(a.circle.y(), cs))
            }
        }
    }
}

/// The curve that ends a blend's face at a vertex, between its two contact curves.
#[derive(Clone, Copy)]
pub(super) enum EndCurve {
    Line,
    /// a circle's arc through a point
    Arc(V3),
    /// a quarter of an ellipse about a centre, which its two ends are the half axes of
    Quarter(V3),
    /// the shorter piece of an ellipse: frame, half axes along x and y
    Ellipse(Frame, f64, f64),
    /// the fillet's cylinder cut by a plane: the plane's normal, the point where the
    /// cylinder's axis meets it, a point of the curve half way
    Across(V3, V3, V3),
}

/// The end of a blend at a vertex.
pub(super) struct End {
    /// the blend, by number
    pub blend: usize,
    pub vertex: u32,
    /// from the contact on the blend's first face to the one on its second
    pub from: V3,
    pub to: V3,
    pub curve: EndCurve,
    /// the other blend at the vertex ends in the same curve
    pub shared: bool,
}

/// A corner where three blends meet: the ball's patch, or for chamfers the triangle.
pub(super) struct Patch {
    pub vertex: u32,
    /// the ball's
    pub centre: V3,
    /// the corner of each of the three faces
    pub points: [V3; 3],
    pub concave: bool,
}

/// Two end faces on one plane that a fill between them joins into one.
pub(super) struct Join {
    pub faces: [S; 2],
    /// the fill's end, by number
    pub end: usize,
}

/// What is to become of the faces and edges around the blends.
#[derive(Default)]
pub(super) struct Plan {
    /// (vertex, face): where the face's corner goes
    corners: Vec<((u32, u32), V3)>,
    /// (edge, vertex): where an edge ending there is cut back to
    pub cuts: Vec<((u32, u32), V3)>,
    pub ends: Vec<End>,
    /// (vertex, face, end by number): the end curve becomes part of the face's loop there
    pub inserts: Vec<(u32, u32, usize)>,
    pub patches: Vec<Patch>,
    /// (vertex, two blends) that go on in each other on one surface
    pub joints: Vec<(u32, usize, usize)>,
    pub joins: Vec<Join>,
}

impl Plan {
    pub fn move_corner(&mut self, v: u32, f: S, to: V3) {
        self.corners.push(((v, f.idx()), to));
    }

    pub fn corner(&self, v: u32, f: S) -> Option<V3> {
        self.corners.iter().find(|x| x.0 == (v, f.idx())).map(|x| x.1)
    }

    /// Where the corners of face `side` of a blended edge go, at the edge's two ends.
    pub fn corners_of(&self, st: &Store, n: &NetEdge, side: usize) -> [Option<V3>; 2] {
        n.ends(st).map(|v| self.corner(v, n.faces[side].f))
    }

    pub fn cut_back(&mut self, x: S, v: u32, to: V3) {
        self.cuts.push(((x.idx(), v), to));
    }

    /// Adds an end; returns its number.
    pub fn end(&mut self, end: End) -> usize {
        self.ends.push(end);
        self.ends.len() - 1
    }
}

pub(super) struct Net {
    pub solid: S,
    /// the ball's radius (None for chamfers)
    pub radius: Option<f64>,
    pub tol: f64,
    pub faces: Vec<S>,
    pub edges: Vec<NetEdge>,
    /// every use of an edge by a face, sorted by edge
    uses: Vec<(u32, EUse)>,
}

impl Net {
    pub fn new(st: &Store, solid: S, given: &[(S, Option<S>)], b: Blend) -> R<Net> {
        let faces = mass::face_uses(st, solid);
        let mut uses: Vec<(u32, EUse)> = Vec::new();
        for &f in &faces {
            st.each_use(f, &mut |x| uses.push((x.idx(), EUse { f, rev: x.rev() })));
        }
        crate::math::sort_by(&mut uses, |a, b| a.0 < b.0);
        let radius = if let Blend::Fillet(r) = b { Some(r) } else { None };
        let mut net = Net { solid, radius, tol: st.tol.lin, faces, edges: Vec::new(), uses };
        for &(e, reference) in given {
            let one = net.recognise(st, e, reference, b)?;
            net.edges.push(one);
        }
        Ok(net)
    }

    /// The faces using an edge.
    pub fn uses_of(&self, x: S) -> Vec<EUse> {
        let i = self.uses.partition_point(|y| y.0 < x.idx());
        let mut out = Vec::new();
        for y in &self.uses[i..] {
            if y.0 != x.idx() {
                break;
            }
            out.push(y.1);
        }
        out
    }

    /// The two different faces an edge lies between.
    pub fn sides(&self, x: S) -> Option<[S; 2]> {
        match self.uses_of(x)[..] {
            [a, b] if a.f.idx() != b.f.idx() => Some([a.f, b.f]),
            _ => None,
        }
    }

    /// The number of the blend an edge gets.
    pub fn blended(&self, x: S) -> Option<usize> {
        self.edges.iter().position(|n| n.edge.idx() == x.idx())
    }

    fn recognise(&self, st: &Store, e: S, reference: Option<S>, b: Blend) -> R<NetEdge> {
        let ed = st.e[e.i()];
        if ed.c == NONE || ed.v[0] == ed.v[1] || self.sides(e).is_none() {
            return decline();
        }
        let uses = self.uses_of(e);
        let faces = by_reference([uses[0], uses[1]], reference)?;
        let sec = section(st, e, &faces)?;
        let profile = profile(&sec, b, e)?;
        if profile.len() != 3 || !matches!(sec.tr, [T2::L(..), T2::L(..)]) {
            return decline();
        }
        let contact = [profile[1].0, profile[2].0];
        let chord = [0.5 * (contact[0][0] + contact[1][0]), 0.5 * (contact[0][1] + contact[1][1])];
        let middle = profile[1].1.filter(|_| self.radius.is_some()).unwrap_or(chord);
        // the ball's centre: r from both contacts, away from the arc's middle
        let centre = self.radius.map_or([0.0; 2], |r| {
            let half = 0.5 * n2(d2v(contact[0], contact[1]));
            v2(chord, u2(d2v(chord, middle)), sqrt((r * r - half * half).max(0.0)))
        });
        let shape = if sec.revolved {
            let Curve::Conic { f, a, b } = st.g.curves[ed.c as usize] else { return decline() };
            // the section's radial axis is the frame's at the arc's start: its coordinates hold
            // at every angle
            let (sn, cs) = sincos(ed.t[0]);
            let same_axes = dot(f.z, sec.b) >= 1.0 - 1e-12 && dot(add(scale(f.x, cs), scale(f.y(), sn)), sec.a) >= 1.0 - 1e-12;
            if abs(a - b) > 1e-12 * a || !same_axes || dist(f.o, sec.origin) > self.tol {
                return decline();
            }
            Shape::Arc(Arc { circle: f, range: ed.t, edge: sec.e, contact, middle, centre })
        } else {
            let (start, dir, length) = or_decline(line_of(st, e))?;
            if faces.iter().any(|u| !is_plane(st, u.f)) || dist(sec.origin, start) > self.tol {
                return decline();
            }
            Shape::Line(Line { start, dir, length, contact: contact.map(|p| sec.place(p)), middle: sec.place(middle), axis: sec.place(centre) })
        };
        Ok(NetEdge { edge: e.fwd(), faces, convex: sec.convex, shape, reach: contact.map(|p| n2(d2v(p, sec.e))) })
    }
}

/// A straight edge's start, direction and length.
pub(super) fn line_of(st: &Store, x: S) -> Option<(V3, V3, f64)> {
    let xd = st.e[x.i()];
    if xd.c == NONE || xd.v[0] == xd.v[1] || !matches!(st.g.curves[xd.c as usize], Curve::Line { .. }) {
        return None;
    }
    let (a, b) = (eval::curve_pt(&st.g, xd.c, xd.t[0]), eval::curve_pt(&st.g, xd.c, xd.t[1]));
    Some((a, toward(&a, &b)?, dist(a, b)))
}
