//! Found when NanoCAD first ran on this kernel beside Open Cascade.
use nano_kernel::blend::{blend, Blend};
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

/// Walls thicker than the roundings: a block with every edge rounded by 1, open at the top,
/// walls of 1.5. Inside it is the sharp block's cavity.
#[test]
fn walls_thicker_than_the_roundings() {
    let mut st = Store::new();
    let b = boxed(&mut st);
    let low: Vec<S> = st.explore(b, Kind::Edge).into_iter().filter(|e| {
        let ed = st.e[e.i()];
        nano_kernel::eval::curve_pt(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1]))[2] < 9.9
    }).collect();
    let r = blend(&mut st, b, &low, Blend::Fillet(1.0), &[]).unwrap();
    let v0 = mass::volume(&st, r).unwrap();
    let top = *st.explore(r, Kind::Face).iter().find(|f| mass::props(&st, **f).unwrap().area_center[2] > 9.9).unwrap();
    let h = hollow(&mut st, r, &[top], 1.5, Join::Arc).unwrap();
    let v = mass::volume(&st, h).unwrap();
    assert!(st.check(h).ok() && (v0 - v - 47.0 * 27.0 * 8.5).abs() < 1e-5, "{v0} {v}");
}

/// A block with a leaning side beside the opening: the inner side runs parallel to it up to
/// the opening, however the wall is made.
#[test]
fn leaning_side_beside_the_opening() {
    let mut st = Store::new();
    let p: Vec<S> = [[0.0, 0.0, 0.0], [30.0, 0.0, 0.0], [40.0, 0.0, 10.0], [0.0, 0.0, 10.0]].iter().map(|p| st.vertex(*p, 0.0).unwrap()).collect();
    let e: Vec<S> = (0..4).map(|i| line_edge(&mut st, p[i], p[(i + 1) % 4]).unwrap()).collect();
    let w = st.wire(&e).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let s = extrude(&mut st, f, [0.0, 20.0, 0.0]).unwrap();
    let low = *st.explore(s, Kind::Face).iter().find(|f| mass::props(&st, **f).unwrap().area_center[2] < 0.1).unwrap();
    let h = hollow(&mut st, s, &[low], 1.0, Join::Arc).unwrap();
    // the cavity: x from 1 to the side moved in by 1, z from 0 to 9, y from 1 to 19
    let (a, b) = (30.0 - 2f64.sqrt() - 1.0, 39.0 - 2f64.sqrt() - 1.0);
    let want = (30.0 + 40.0) / 2.0 * 10.0 * 20.0 - (a + b) / 2.0 * 9.0 * 18.0;
    let v = mass::volume(&st, h).unwrap().abs();
    assert!((v - want).abs() < 1e-6 * want, "{v} {want}");
}

/// Bevels about the opening, smaller than the wall: the wall keeps its thickness beside them
/// up to the opening. Also with a post standing on the opened face, which becomes a cup of
/// its own (open below).
#[test]
fn bevels_about_the_opening() {
    let (c, t, h) = (0.5, 1.0, 20.0);
    let q = 2f64.sqrt() * t;
    // the cavity's section at height z is the block's outline moved in by m(z)
    let low = h - c - q + t;
    let area = |m: f64| (40.0 - 2.0 * m) * (30.0 - 2.0 * m);
    let (m0, m1) = (t, c + q);
    let cavity = area(m0) * (low - t) + (h - low) / 6.0 * (area(m0) + 4.0 * area((m0 + m1) / 2.0) + area(m1));
    for post in [false, true] {
        let mut st = Store::new();
        let b = make_box(&mut st, Frame::WORLD, 40.0, 30.0, h).unwrap();
        let top: Vec<S> = st.explore(b, Kind::Edge).into_iter().filter(|e| mass::bbox(&st, *e).unwrap()[2] > h - 0.1).collect();
        let s = blend(&mut st, b, &top, Blend::Chamfer(c, c), &[]).unwrap();
        let mut want = mass::volume(&st, s).unwrap() - cavity;
        let s = if post {
            let p = make_box(&mut st, Frame { o: [15.0, 10.0, h], ..Frame::WORLD }, 10.0, 8.0, 6.0).unwrap();
            want += 10.0 * 8.0 * 6.0 - 8.0 * 6.0 * 5.0;
            boolean(&mut st, Op::Fuse, &[s, p], 0.0).unwrap()
        } else {
            s
        };
        let open = *st.explore(s, Kind::Face).iter().find(|f| mass::bbox(&st, **f).unwrap()[2] > h - 0.1 && mass::props(&st, **f).unwrap().area > 500.0).unwrap();
        let r = hollow(&mut st, s, &[open], t, Join::Arc).unwrap();
        let v = mass::volume(&st, r).unwrap();
        assert!((v - want).abs() < 1e-6 * want, "post {post}: {v} {want}");
    }
}

/// Distances to a rounding from where they equal its radius (or twice it): exact. Without the
/// surface's curvature the search stopped up to 0.01 short.
#[test]
fn distance_at_the_radius_of_curvature() {
    let mut st = Store::new();
    let t = torus(&mut st, Frame { o: [0.0; 3], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 15.5, 1.5).unwrap();
    for i in 0..20 {
        for j in 0..20 {
            for r in [3.0f64, 4.5] {
                let (u, v) = (i as f64 * 0.314 + 0.01, j as f64 * 0.314 + 0.02);
                let p = [(15.5 + r * v.cos()) * u.cos(), (15.5 + r * v.cos()) * u.sin(), r * v.sin()];
                let d = nano_kernel::query::closest(&mut st, t, p).unwrap().d;
                assert!((d - (r - 1.5)).abs() < 1e-9, "{d} for {r}");
            }
        }
    }
}

/// A hub of two half cylinders through a plate: each side becomes one face whose outline runs
/// round both rims and along the seam, wherever the plate's own edges start. (The volume of
/// the mesh shows it: the exact one came out right even where the outline was in two parts.)
#[test]
fn hub_through_a_plate_is_drawn_whole() {
    use nano_kernel::mesh::tessellate;
    for (turn, flip) in [(0.0, 1.0), (0.0, -1.0), (0.7, 1.0), (PI, -1.0), (2.5, 1.0)] {
        let mut st = Store::new();
        let mut hub = |st: &mut Store, r: f64, turn: f64, z: f64, h: f64| {
            let p = |a: f64| [r * (turn + a).cos(), r * flip * (turn + a).sin(), z];
            let v = [0.0, PI].map(|a| st.vertex(p(a), 0.0).unwrap());
            let e = [arc3(st, v[0], p(0.5 * PI), v[1]).unwrap(), arc3(st, v[1], p(1.5 * PI), v[0]).unwrap()];
            let w = st.wire(&e).unwrap();
            let f = planar_face(st, &[w]).unwrap();
            extrude(st, f, [0.0, 0.0, h]).unwrap()
        };
        let plate = hub(&mut st, 20.0, 0.0, -2.0, 4.0);
        let long = hub(&mut st, 10.0, 0.0, -5.0, 10.0);
        let again = hub(&mut st, 10.0, turn, -5.0, 10.0);
        let a = boolean(&mut st, Op::Fuse, &[plate, long], 0.0).unwrap();
        let b = boolean(&mut st, Op::Fuse, &[a, again], 0.0).unwrap();
        let u = unify(&mut st, b).unwrap();
        let want = PI * (400.0 * 4.0 + 100.0 * 6.0);
        let m = tessellate(&st, u, 0.001, 0.1).unwrap();
        let p = |i: u32| [0, 1, 2].map(|k| m.pos[i as usize * 3 + k] as f64);
        let drawn: f64 = m.tri.chunks(3).map(|t| dot(p(t[0]), cross(p(t[1]), p(t[2]))) / 6.0).sum();
        let v = mass::volume(&st, u).unwrap();
        assert!((v - want).abs() < 1e-6 * want && (drawn - want).abs() < 1e-3 * want, "{turn} {flip}: {v} {drawn} {want}");
        assert!(turn != 0.0 || st.explore(u, Kind::Face).len() == 7);
    }
}

/// A plane square to a ring's axis (but for the last digit) through its middle: both circles
/// are found, wherever the ring's own outline starts (the outer one was missed at the start).
#[test]
fn ring_cut_through_its_middle() {
    for tilt in [0.0, 1.2e-16, -1.2e-16, 3e-14, -3e-14] {
        for lift in [0.0, 1e-15, -1e-15, 1e-12, 0.5] {
            let mut st = Store::new();
            let z = unit([0.5 * tilt, tilt, 1.0], 0.0).unwrap();
            let ring = torus(&mut st, Frame { o: [0.0, 0.0, lift], x: perp(z), z }, 12.0, 3.0).unwrap();
            let b = make_box(&mut st, Frame { o: [-30.0, -20.0, 0.0], ..Frame::WORLD }, 60.0, 40.0, 20.0).unwrap();
            let c = boolean(&mut st, Op::Common, &[b, ring], 0.0).unwrap();
            // area of the part of a circle above a chord at -lift, times the way round
            let (r, l) = (3.0f64, lift);
            let want = TAU * 12.0 * (r * r * (PI / 2.0 + (l / r).asin()) + l * (r * r - l * l).sqrt());
            let v = mass::volume(&st, c).unwrap();
            assert!((v - want).abs() < 1e-7 * want, "{tilt} {lift}: {v} {want}");
        }
    }
}
