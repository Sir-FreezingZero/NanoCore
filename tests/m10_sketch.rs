//! Sketch tools: planar offsets (BRepOffsetAPI_MakeOffset) and corner fillets/chamfers
//! (BRepFilletAPI_MakeFillet2d), against closed-form areas.
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::offset::Join;
use nano_kernel::sketch::{corners2d, offset2d, Corner};
use nano_kernel::topo::{Kind, Store, S};

fn sq(st: &mut Store, x: f64, y: f64, w: f64, h: f64) -> S {
    polygon(st, &[[x, y, 0.0], [x + w, y, 0.0], [x + w, y + h, 0.0], [x, y + h, 0.0]], true).unwrap()
}
fn circle(st: &mut Store, c: V3, r: f64) -> S {
    let v = st.vertex([c[0] + r, c[1], c[2]], 0.0).unwrap();
    let e = arc_edge(st, Frame { o: c, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, r, 0.0, TAU, v, v).unwrap();
    st.wire(&[e]).unwrap()
}
/// Total area of a face, a compound of faces, or the face a closed wire bounds.
fn area(st: &mut Store, s: S) -> f64 {
    match s.kind() {
        Kind::Face => mass::props(st, s).unwrap().area,
        Kind::Wire => {
            let f = planar_face(st, &[s]).unwrap();
            mass::props(st, f).unwrap().area
        }
        _ => st.kids(s).to_vec().iter().map(|k| area(st, *k)).sum(),
    }
}
fn ok(st: &Store, s: S) {
    if s.kind() != Kind::Wire {
        assert!(nano_kernel::valid::check(st, s).ok(), "{:?}", nano_kernel::valid::check(st, s));
    }
}

#[test]
fn offsets_of_squares_circles_and_holes() {
    let mut st = Store::new();
    let w = sq(&mut st, 0.0, 0.0, 10.0, 10.0);
    let f = planar_face(&mut st, &[w]).unwrap();
    let cases: [(&str, S, f64, Join, f64); 6] = [
        ("square wire +1, arcs", w, 1.0, Join::Arc, 140.0 + PI),
        ("square wire +1, sharp", w, 1.0, Join::Intersection, 144.0),
        ("square wire -1", w, -1.0, Join::Arc, 64.0),
        ("square face +1, arcs", f, 1.0, Join::Arc, 140.0 + PI),
        ("square face -2, sharp", f, -2.0, Join::Intersection, 36.0),
        ("square face +2.5, sharp", f, 2.5, Join::Intersection, 225.0),
    ];
    for (name, s, d, j, want) in cases {
        let r = offset2d(&mut st, s, d, j, None).unwrap_or_else(|e| panic!("{}: {:?}", name, e));
        ok(&st, r);
        let a = area(&mut st, r);
        assert!(rel(a, want) < 1e-9, "{}: {} vs {}", name, a, want);
    }
    let c = circle(&mut st, [0.0; 3], 5.0);
    for (d, want) in [(1.0, 36.0 * PI), (-1.0, 16.0 * PI)] {
        let r = offset2d(&mut st, c, d, Join::Arc, None).unwrap();
        let a = area(&mut st, r);
        assert!(rel(a, want) < 1e-12, "circle {} {} vs {} kind {:?} edges {}", d, a, want, r.kind(), st.kids(r).len());
    }
    // a face with a round hole: the outline grows, the hole shrinks
    let o = sq(&mut st, -10.0, -10.0, 20.0, 20.0);
    let h = circle(&mut st, [0.0; 3], 3.0);
    let fh = planar_face(&mut st, &[o, h]).unwrap();
    let r = offset2d(&mut st, fh, 1.0, Join::Arc, None).unwrap();
    ok(&st, r);
    assert_eq!(st.kids(r).len(), 2);
    assert!(rel(area(&mut st, r), 480.0 + PI - 4.0 * PI) < 1e-9);
    // grown past its size, the hole closes
    let r = offset2d(&mut st, fh, 3.5, Join::Arc, None).unwrap();
    assert_eq!(st.kids(r).len(), 1);
    assert!(rel(area(&mut st, r), 400.0 + 80.0 * 3.5 + PI * 12.25) < 1e-9);
}

#[test]
fn offset_splits_and_open_wires() {
    let mut st = Store::new();
    // two 10 x 10 squares joined by a 10 x 2 bridge: shrunk by 1.5 the bridge is gone
    let pts = [[0., 0.], [10., 0.], [10., 4.], [20., 4.], [20., 0.], [30., 0.], [30., 10.], [20., 10.], [20., 6.], [10., 6.], [10., 10.], [0., 10.]];
    let w = polygon(&mut st, &pts.map(|p| [p[0], p[1], 0.0]), true).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let r = offset2d(&mut st, f, -1.5, Join::Arc, None).unwrap();
    assert_eq!(r.kind(), Kind::Compound);
    assert_eq!(st.kids(r).len(), 2);
    for k in st.kids(r).to_vec() {
        ok(&st, k);
        // OCCT BRepOffsetAPI_MakeOffset (tools/occt_sketch.py): the arcs about the bridge's
        // inner corners bulge past x = 8.5
        assert!(rel(area(&mut st, k), 49.24007878473943) < 1e-9, "{}", area(&mut st, k));
    }
    // shrunk by 0.5 it stays one face (OCCT: 173.21460183660258)
    let r = offset2d(&mut st, f, -0.5, Join::Arc, None).unwrap();
    assert_eq!(r.kind(), Kind::Face);
    assert!(rel(area(&mut st, r), 173.21460183660258) < 1e-9, "{}", area(&mut st, r));
    // an open segment: the slot around it
    let seg = polygon(&mut st, &[[0.0; 3], [10.0, 0.0, 0.0]], false).unwrap();
    assert!(offset2d(&mut st, seg, 1.0, Join::Arc, None).is_err(), "a straight wire has no plane");
    let r = offset2d(&mut st, seg, 1.0, Join::Arc, Some([0.0, 0.0, 1.0])).unwrap();
    assert!(rel(area(&mut st, r), 20.0 + PI) < 1e-9);
    // an open L: the outline around both legs (OCCT: 42.92699081698723)
    let l = polygon(&mut st, &[[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]], false).unwrap();
    let r = offset2d(&mut st, l, 1.0, Join::Arc, None).unwrap();
    assert!(rel(area(&mut st, r), 42.92699081698723) < 1e-9, "{}", area(&mut st, r));
}

#[test]
fn corner_fillets_and_chamfers() {
    let mut st = Store::new();
    let w = sq(&mut st, 0.0, 0.0, 10.0, 10.0);
    let f = planar_face(&mut st, &[w]).unwrap();
    let vs: Vec<S> = st.kids(w).iter().map(|e| S::new(Kind::Vertex, st.e[e.i()].v[0])).collect();
    let r = corners2d(&mut st, f, &vs, Corner::Fillet(2.0)).unwrap();
    ok(&st, r);
    assert!(rel(area(&mut st, r), 84.0 + 4.0 * PI) < 1e-12);
    let r = corners2d(&mut st, w, &vs[..1], Corner::Fillet(2.0)).unwrap();
    assert!(rel(area(&mut st, r), 100.0 - (4.0 - PI)) < 1e-12);
    let r = corners2d(&mut st, f, &vs, Corner::Chamfer(2.0, 1.0)).unwrap();
    ok(&st, r);
    assert!(rel(area(&mut st, r), 100.0 - 4.0) < 1e-12);
    assert!(corners2d(&mut st, f, &vs, Corner::Fillet(6.0)).is_err(), "radius past half a side");
    // a D shape: a line closed by a half circle, its two corners filleted
    let a = st.vertex([0.0, -5.0, 0.0], 0.0).unwrap();
    let b = st.vertex([0.0, 5.0, 0.0], 0.0).unwrap();
    let ln = line_edge(&mut st, a, b).unwrap();
    let ar = arc_edge(&mut st, Frame { o: [0.0; 3], x: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] }, 5.0, 0.0, PI, b, a).unwrap();
    let dw = st.wire(&[ln, ar]).unwrap();
    let df = planar_face(&mut st, &[dw]).unwrap();
    let r = corners2d(&mut st, df, &[a, b], Corner::Fillet(1.0)).unwrap();
    ok(&st, r);
    // OCCT BRepFilletAPI_MakeFillet2d on the same D (tools/occt_sketch.py)
    assert!(rel(area(&mut st, r), 38.649361719464835) < 1e-9, "{}", area(&mut st, r));
}

#[test]
fn curved_profiles_against_occt() {
    // references: tools/occt_sketch.py (OCCT BRepOffsetAPI_MakeOffset); the ellipse's also
    // equal A + P d + pi d^2 (convex, d below its least radius of curvature)
    let mut st = Store::new();
    let v = st.vertex([6.0, 0.0, 0.0], 0.0).unwrap();
    let c = st.g.conic(Frame { o: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 6.0, 3.0).unwrap();
    let e = st.edge(c, 0.0, TAU, v, v, 0.0).unwrap();
    let w = st.wire(&[e]).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    for (d, want) in [(1.0, 88.75560507984909), (-1.0, 30.624915756563034)] {
        let r = offset2d(&mut st, f, d, Join::Arc, None).unwrap();
        ok(&st, r);
        assert!(rel(area(&mut st, r), want) < 1e-7, "ellipse {}: {} vs {}", d, area(&mut st, r), want);
    }
    // a 20 x 10 plate with a half-circle notch of radius 3 in its top edge
    let p: Vec<S> = [[0., 0.], [20., 0.], [20., 10.], [13., 10.], [7., 10.], [0., 10.]].iter().map(|q| st.vertex([q[0], q[1], 0.0], 0.0).unwrap()).collect();
    let mut es = vec![line_edge(&mut st, p[0], p[1]).unwrap(), line_edge(&mut st, p[1], p[2]).unwrap(), line_edge(&mut st, p[2], p[3]).unwrap()];
    es.push(arc3(&mut st, p[3], [10.0, 7.0, 0.0], p[4]).unwrap());
    es.push(line_edge(&mut st, p[4], p[5]).unwrap());
    es.push(line_edge(&mut st, p[5], p[0]).unwrap());
    let w = st.wire(&es).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    assert!(rel(area(&mut st, f), 185.86283305884592) < 1e-12);
    for (d, j, want) in [(1.0, Join::Intersection, 253.89036878285836), (-1.0, Join::Arc, 126.78312619976226), (1.0, Join::Arc, 252.42920367320508)] {
        let r = offset2d(&mut st, f, d, j, None).unwrap();
        ok(&st, r);
        assert!(rel(area(&mut st, r), want) < 1e-9, "notch {}: {} vs {}", d, area(&mut st, r), want);
    }
    // everything gone: shrunk past its half width
    assert!(offset2d(&mut st, f, -6.0, Join::Arc, None).is_err());
}

fn rel(a: f64, b: f64) -> f64 {
    abs(a - b) / abs(b).max(1e-300)
}
