//! Found when NanoCAD first ran on this kernel beside Open Cascade.
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::heal::{join_edges, unify};
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::offset::{hollow, Join};
use nano_kernel::topo::{Kind, Store, S};
use std::f64::consts::PI;

fn boxed(st: &mut Store) -> S {
    make_box(st, Frame { o: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 50.0, 30.0, 10.0).unwrap()
}

/// Walls outside a box, open at the top, rounded joins: slabs, quarter rounds along the
/// edges and eighths of balls at the lower corners (OCCT: 3258.77 on a mesh).
#[test]
fn outward_walls_reach_the_opening() {
    let mut st = Store::new();
    let b = boxed(&mut st);
    let top = *st.explore(b, Kind::Face).iter().find(|f| mass::props(&st, **f).unwrap().area_center[2] > 9.9).unwrap();
    let r = hollow(&mut st, b, &[top], -1.0, Join::Arc).unwrap();
    let want = 1500.0 + 1600.0 + PI / 4.0 * (4.0 * 10.0 + 160.0) + 4.0 / 3.0 * PI / 2.0;
    let v = mass::volume(&st, r).unwrap();
    assert!((v - want).abs() < 1e-6 * want && st.check(r).ok(), "{v} {want}");
}

/// A hole drawn as two half circles is one round face after unify, as in OCCT.
#[test]
fn halves_of_a_hole_become_one() {
    let mut st = Store::new();
    let b = boxed(&mut st);
    let (p, q) = (st.vertex([30.0, 15.0, 0.0], 1e-7).unwrap(), st.vertex([20.0, 15.0, 0.0], 1e-7).unwrap());
    let arcs = [arc3(&mut st, p, [25.0, 20.0, 0.0], q).unwrap(), arc3(&mut st, q, [25.0, 10.0, 0.0], p).unwrap()];
    let w = st.wire(&arcs).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let tool = extrude(&mut st, f, [0.0, 0.0, 10.0]).unwrap();
    let c = boolean(&mut st, Op::Cut, &[b, tool], 0.0).unwrap();
    let u = unify(&mut st, c).unwrap();
    assert!(st.check(u).ok() && (mass::volume(&st, u).unwrap() - (15000.0 - 250.0 * PI)).abs() < 1e-6);
    assert_eq!(st.explore(u, Kind::Face).len(), 7);
    // and its rims whole circles
    let j = join_edges(&mut st, u).unwrap();
    assert_eq!((st.explore(j, Kind::Face).len(), st.explore(j, Kind::Edge).len()), (7, 15));
    assert!(st.check(j).ok() && (mass::volume(&st, j).unwrap() - (15000.0 - 250.0 * PI)).abs() < 1e-6);
}

/// Two boxes side by side: one box again, 6 faces and 12 edges.
#[test]
fn boxes_side_by_side() {
    let mut st = Store::new();
    let a = boxed(&mut st);
    let b = make_box(&mut st, Frame { o: [50.0, 0.0, 0.0], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 20.0, 30.0, 10.0).unwrap();
    let c = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let c = unify(&mut st, c).unwrap();
    let j = join_edges(&mut st, c).unwrap();
    assert_eq!((st.explore(j, Kind::Face).len(), st.explore(j, Kind::Edge).len(), st.explore(j, Kind::Vertex).len()), (6, 12, 8));
    assert!(st.check(j).ok() && (mass::volume(&st, j).unwrap() - 21000.0).abs() < 1e-6);
}
