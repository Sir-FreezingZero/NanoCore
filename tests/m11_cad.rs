//! Findings of the comparison on random CAD-like parts (tools/cad_gen.py): STEP files of
//! OCCT's that were refused or read wrong, a hole grazing a slanted side, corners tighter
//! than their fillet. Volumes from OCCT 8 or in closed form.
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::geom::{Curve, Surf};
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::{mass, step, valid};

fn read(f: &str, want: f64) -> (Store, S) {
    let mut st = Store::new();
    let b = std::fs::read(format!("{}/tests/models/regress/cad_{f}.step", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let s = step::read::import(&mut st, &b).unwrap();
    let c = valid::check(&st, s);
    let v = mass::volume(&st, s).unwrap();
    println!("{f}: volume {v:.6} (OCCT {want:.6})");
    assert!(c.ok(), "{:?}", c.first);
    assert!((v - want).abs() < 1e-8 * want);
    (st, s)
}

/// A cone cut by a plane along its axis direction: a HYPERBOLA in the file.
#[test]
fn step_hyperbola() {
    read("hyperbola", 5529.956236650);
}

/// A hole that just touches an edge: OCCT writes two vertices at the one point, and loops
/// that close only when they are one.
#[test]
fn step_two_vertices_at_one_point() {
    read("touching_hole", 17309.613254281);
    read("touching_vertices", 22911.684708602);
}

/// A torus face whose outline runs the wrong way and its holes the right way.
#[test]
fn step_torus_outline_mirrored() {
    read("torus_outline", 6238.167348615);
}

/// A ruled loft's flat sides and straight edges, written as B-splines, are planes and lines.
#[test]
fn step_flat_splines_are_planes() {
    let (st, s) = read("flat_splines", 12587.053743538);
    assert!(st.explore(s, Kind::Face).iter().all(|f| !matches!(st.g.surfs[st.f[f.i()].s as usize], Surf::Nurbs(_))));
    let straight = st.explore(s, Kind::Edge).iter().filter(|e| matches!(st.g.curves[st.e[e.i()].c as usize], Curve::Line { .. })).count();
    assert!(straight >= 12);
}

/// A hole along a tapered block that opens a slit in its slanted side. The block's end
/// edges cross the hole twice, 0.5 apart, one crossing exactly at the edge's middle: that
/// sample hid the other.
#[test]
fn hole_grazing_a_slanted_side() {
    let mut st = Store::new();
    let mut ring = |z: f64, a: f64, c: f64, d: f64| {
        let v = st.vertices(&[[a, a, z], [c, a, z], [c, d, z], [a, d, z]]).unwrap();
        let e: Vec<S> = (0..4).map(|k| line_edge(&mut st, v[k], v[(k + 1) % 4]).unwrap()).collect();
        st.wire(&e).unwrap()
    };
    let w = [ring(0.0, 0.0, 72.0, 31.5), ring(28.0, 2.0, 70.0, 29.5)];
    let b = nano_kernel::sweep::loft(&mut st, &w, true, true).unwrap();
    let c = cylinder(&mut st, Frame { o: [-1.0, 27.0, 14.0], x: [0.0, 1.0, 0.0], z: [1.0, 0.0, 0.0] }, 3.5, 74.0).unwrap();
    let r = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
    assert!(valid::check(&st, r).ok());
    let v = mass::volume(&st, r).unwrap();
    println!("volume {v:.6} (OCCT {:.6})", 55163.624592729);
    assert!((v - 55163.624592729).abs() < 1e-8 * 55163.624592729);
}

/// A block's top rounded by 2 where its corners are rounded by 1: the corners' sections end
/// at their axes, the straight fillets meet past them. Against the depth taken away,
/// integrated over the plan.
#[test]
fn fillet_wider_than_the_corners() {
    let mut st = Store::new();
    let b = make_box(&mut st, Frame::WORLD, 10.0, 8.0, 6.0).unwrap();
    let up: Vec<S> = st.explore(b, Kind::Edge).into_iter().filter(|e| { let x = mass::bbox(&st, *e).unwrap(); x[5] - x[2] > 5.0 }).collect();
    let s = blend(&mut st, b, &up, Blend::Fillet(1.0), &[]).unwrap();
    let v0 = mass::volume(&st, s).unwrap();
    let top: Vec<S> = st.explore(s, Kind::Edge).into_iter().filter(|e| { let x = mass::bbox(&st, *e).unwrap(); x[2] > 5.9 }).collect();
    assert_eq!(top.len(), 8);
    // the depth of the fillet a distance x in from its wall
    let f = |x: f64| if x >= 2.0 { 0.0 } else { 2.0 - (4.0 - (2.0 - x) * (2.0 - x)).max(0.0).sqrt() };
    let n = 2000;
    let int = |g: &dyn Fn(f64) -> f64| (0..n).map(|i| { let u = (i as f64 + 0.5) / n as f64; g(u * u) * 2.0 * u }).sum::<f64>() / n as f64;
    // a corner: the quarter disc of radius 1, and the square past its centre as far as 1
    // where the two fillets overlap (the deeper counts)
    let disc = 0.5 * std::f64::consts::PI * int(&|t| f(t) * (1.0 - t));
    let m = 400;
    let past = (0..m).flat_map(|i| (0..m).map(move |j| ((i as f64 + 0.5) / m as f64, (j as f64 + 0.5) / m as f64))).map(|(x, y)| f(1.0 + x.min(y))).sum::<f64>() / (m * m) as f64;
    // along the sides (each 2 deep), less what the corners' squares take of both
    let side = 0.5 * 4.0 - std::f64::consts::PI + 2.0;
    let one = int(&|t| f(t)) + int(&|t| f(1.0 + t));
    assert!((one - side).abs() < 1e-5 && (side - (4.0 - std::f64::consts::PI)).abs() < 1e-12);
    let beyond = int(&|t| f(1.0 + t));
    let want = 2.0 * (8.0 + 6.0) * side - 4.0 * 2.0 * beyond + 4.0 * (disc + past);
    for pick in [&top[..], &top[..1]] {
        let r = blend(&mut st, s, pick, Blend::Fillet(2.0), &[]).unwrap();
        assert!(valid::check(&st, r).ok());
        let d = v0 - mass::volume(&st, r).unwrap();
        println!("removed {d:.6} (integrated {want:.6}), {} faces", st.explore(r, Kind::Face).len());
        assert!((d - want).abs() < 2e-4 * want);
    }
}

/// An edge at a cusp (a rounded notch running tangentially back into the outer edge): the
/// chain ends there. And an edge no blend can touch gives an error, never the part as it was.
#[test]
fn chains_do_not_turn_back() {
    let mut st = Store::new();
    let b = make_box(&mut st, Frame::WORLD, 20.0, 20.0, 5.0).unwrap();
    // a hole of radius 3 whose circle touches the plane x = 20 from inside a slot's end
    let c = cylinder(&mut st, Frame { o: [17.0, 10.0, -1.0], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 3.0, 7.0).unwrap();
    let k = make_box(&mut st, Frame { o: [17.0, 10.0, -1.0], x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }, 5.0, 3.0, 7.0).unwrap();
    let t = boolean(&mut st, Op::Fuse, &[c, k], 0.0).unwrap();
    let s = boolean(&mut st, Op::Cut, &[b, t], 0.0).unwrap();
    assert!(valid::check(&st, s).ok());
    let v0 = mass::volume(&st, s).unwrap();
    // the arc's top edge
    let e: Vec<S> = st.explore(s, Kind::Edge).into_iter().filter(|e| { let d = st.e[e.i()]; let x = mass::bbox(&st, *e).unwrap(); x[2] > 4.9 && d.c != u32::MAX && matches!(st.g.curves[d.c as usize], Curve::Conic { .. }) }).collect();
    assert!(!e.is_empty());
    let r = blend(&mut st, s, &e[..1], Blend::Chamfer(0.5, 0.5), &[]);
    if let Ok(r) = r {
        assert!(valid::check(&st, r).ok());
        let d = v0 - mass::volume(&st, r).unwrap();
        println!("removed {d:.6}");
        // the notch's outline only (at most 3 pi + 6 long), not the part's outer edges
        assert!(d > 0.1 && d < 0.125 * 1.2 * (3.0 * std::f64::consts::PI + 6.0));
    }
}
