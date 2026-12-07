//! Regression tests for the Boolean, intersection, checker and mesher faults found by the
//! multi-feature and stacked-feature test parts (tests/parts/parts.json). Each case is
//! the smallest one that failed, checked against an exact value (closed form or a
//! high-order quadrature) or against the same result built another way.
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::{mass, mesh, valid};

fn fr(o: V3, z: V3) -> Frame {
    let x = if z[2].abs() < 0.9 { let n = (z[0] * z[0] + z[1] * z[1]).sqrt(); [-z[1] / n, z[0] / n, 0.0] } else { [1.0, 0.0, 0.0] };
    Frame::new(o, z, Some(x)).unwrap()
}
const Z: V3 = [0.0, 0.0, 1.0];
fn vol(st: &Store, s: S) -> f64 {
    mass::props(st, s).unwrap().volume
}
fn ok(st: &Store, s: S) -> bool {
    valid::check(st, s).ok() && st.explore(s, Kind::Solid).len() == 1
}
/// Volume of cylinder (R, axis Z) minus a radial through hole of radius a whose axis
/// crosses it: pi R^2 h - 4 int_{-a}^{a} sqrt(a^2-x^2) sqrt(R^2-x^2) dx (x = a sin t,
/// periodic smooth integrand: the midpoint rule converges geometrically)
fn cross_hole_exact(r: f64, h: f64, a: f64) -> f64 {
    let n = 4000;
    let mut s = 0.0;
    for i in 0..n {
        let t = -PI / 2.0 + (i as f64 + 0.5) * PI / n as f64;
        s += a * a * t.cos().powi(2) * (r * r - a * a * t.sin().powi(2)).sqrt();
    }
    PI * r * r * h - 4.0 * s * PI / n as f64
}

#[test]
fn radial_cross_holes() {
    // intersection loops smaller than the tracer's first grid (a 2 mm hole on a 50 mm
    // tall cylinder) were missed; closed traced branches split at one vertex ran past
    // their B-spline's end
    for (r, h, a, z, ax) in [(6.0, 50.0, 2.0, 40.0, [0.0, 1.0, 0.0]), (6.0, 50.0, 2.0, 40.0, [1.0, 0.0, 0.0]), (10.0, 50.0, 3.0, 25.0, [0.0, 1.0, 0.0])] {
        let mut st = Store::new();
        let c = cylinder(&mut st, fr([0.0; 3], Z), r, h).unwrap();
        let o = [-ax[0] * 2.0 * r, -ax[1] * 2.0 * r, z];
        let hole = cylinder(&mut st, fr(o, ax), a, 4.0 * r).unwrap();
        let res = boolean(&mut st, Op::Cut, &[c, hole], 0.0).unwrap();
        let (v, e) = (vol(&st, res), cross_hole_exact(r, h, a));
        println!("cylinder r {r} minus radial hole r {a} along {ax:?}: valid {}, faces {}, volume {v:.12} exact {e:.12} rel {:.1e}", ok(&st, res), st.explore(res, Kind::Face).len(), (v - e).abs() / e);
        assert!(ok(&st, res) && st.explore(res, Kind::Face).len() == 4 && (v - e).abs() / e < 1e-10);
    }
}

#[test]
fn overlapping_tools_in_one_cut() {
    // tools overlapping each other: their crossing curves meet the object's faces at
    // points no edge passes through (triple points), which must split the branches
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.0; 3], Z), 20.0, 20.0, 20.0).unwrap();
    let t1 = make_box(&mut st, fr([2.0, 2.0, -5.0], Z), 10.0, 10.0, 30.0).unwrap();
    let t2 = make_box(&mut st, fr([8.0, 8.0, -5.0], Z), 10.0, 10.0, 30.0).unwrap();
    let r = boolean(&mut st, Op::Cut, &[b, t1, t2], 0.0).unwrap();
    println!("box minus two overlapping boxes in one cut: valid {}, volume {} (exact 4320)", ok(&st, r), vol(&st, r));
    assert!(ok(&st, r) && (vol(&st, r) - 4320.0).abs() < 1e-9);
    // bore and keyway in one cut = one after the other
    let hub = |st: &mut Store| cylinder(st, fr([0.0; 3], Z), 18.0, 30.0).unwrap();
    let bore = |st: &mut Store| cylinder(st, fr([0.0, 0.0, -5.0], Z), 9.0, 50.0).unwrap();
    let key = |st: &mut Store| make_box(st, fr([7.0, -3.0, -5.0], Z), 5.0, 6.0, 50.0).unwrap();
    let (h, b1, k1) = (hub(&mut st), bore(&mut st), key(&mut st));
    let one = boolean(&mut st, Op::Cut, &[h, b1, k1], 0.0).unwrap();
    let (h, b1, k1) = (hub(&mut st), bore(&mut st), key(&mut st));
    let s1 = boolean(&mut st, Op::Cut, &[h, b1], 0.0).unwrap();
    let two = boolean(&mut st, Op::Cut, &[s1, k1], 0.0).unwrap();
    let (v1, v2) = (vol(&st, one), vol(&st, two));
    println!("hub minus bore and keyway in one cut: valid {}, volume {v1:.9}; one after the other {v2:.9} (OCCT 22331.689458)", ok(&st, one));
    assert!(ok(&st, one) && (v1 - v2).abs() / v2 < 1e-12 && (v1 - 22331.689458324578).abs() / v1 < 1e-11);
}

#[test]
fn hole_tangent_to_two_rims() {
    // a hole touching both the inner and the outer circle of an annulus (a chamfered
    // two-tier cake): loop walking at the tangent vertices compared parameter-fraction
    // chords (equal for any two circles) and the 8-point loop polygons misplaced holes;
    // the checker flagged chord crossings of curves that only touch. Every angle gives
    // the same solid.
    let mut vols = Vec::new();
    for ang in [0.0f64, PI / 4.0, PI / 3.0] {
        let mut st = Store::new();
        let a = cylinder(&mut st, fr([0.0; 3], Z), 40.0, 12.0).unwrap();
        let b = cylinder(&mut st, fr([0.0, 0.0, 12.0], Z), 30.0, 12.0).unwrap();
        let cake = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
        let es: Vec<S> = st.explore(cake, Kind::Edge).into_iter().filter(|&e| { let bb = mass::bbox(&st, e).unwrap(); (bb[2] - 12.0).abs() < 1e-6 && (bb[5] - 12.0).abs() < 1e-6 && bb[3] - bb[0] > 59.0 }).collect();
        let ch = blend(&mut st, cake, &es, Blend::Chamfer(2.0, 2.0), &[]).unwrap();
        let h = cylinder(&mut st, fr([35.0 * ang.cos(), 35.0 * ang.sin(), -5.0], Z), 3.0, 20.0).unwrap();
        let r = boolean(&mut st, Op::Cut, &[ch, h], 0.0).unwrap();
        let h2 = cylinder(&mut st, fr([25.0 * ang.cos(), 25.0 * ang.sin(), -5.0], Z), 2.5, 40.0).unwrap();
        let r2 = boolean(&mut st, Op::Cut, &[r, h2], 0.0).unwrap();
        println!("hole at {:.0} deg: valid {} {}, volumes {:.9} {:.9}", ang.to_degrees(), ok(&st, r), ok(&st, r2), vol(&st, r), vol(&st, r2));
        assert!(ok(&st, r) && ok(&st, r2));
        vols.push((vol(&st, r), vol(&st, r2)));
    }
    for v in &vols[1..] {
        assert!((v.0 - vols[0].0).abs() / vols[0].0 < 1e-12 && (v.1 - vols[0].1).abs() / vols[0].1 < 1e-12);
    }
}

#[test]
fn mesh_of_a_face_with_a_crossing_hole() {
    // a cross-drilled block: the hole wall cut by another hole had a 1e-7 long boundary
    // segment the constrained triangulation could not recover; the inside/outside flood
    // leaked through and the face was meshed as its hole. The closed mesh must enclose
    // the solid's volume (to the chord error of the deflection).
    let mut st = Store::new();
    let mut p = make_box(&mut st, fr([0.0; 3], Z), 60.0, 40.0, 40.0).unwrap();
    for (o, ax, r, h) in [([20.0, 20.0, -5.0], Z, 5.0, 50.0), ([-5.0, 20.0, 20.0], [1.0, 0.0, 0.0], 4.0, 70.0), ([40.0, -5.0, 25.0], [0.0, 1.0, 0.0], 3.0, 50.0), ([45.0, 10.0, 25.0], Z, 3.0, 20.0)] {
        let t = cylinder(&mut st, fr(o, ax), r, h).unwrap();
        p = boolean(&mut st, Op::Cut, &[p, t], 0.0).unwrap();
    }
    let m = mesh::tessellate(&st, p, 0.032, 0.35).unwrap();
    let at = |i: u32| -> V3 { let k = 3 * i as usize; [m.pos[k] as f64, m.pos[k + 1] as f64, m.pos[k + 2] as f64] };
    let mut mv = 0.0;
    for t in m.tri.chunks(3) {
        mv += dot(at(t[0]), cross(at(t[1]), at(t[2]))) / 6.0;
    }
    let v = vol(&st, p);
    println!("cross-drilled block: valid {}, volume {v:.6}, closed mesh encloses {mv:.6} (rel {:.1e}), {} triangles", ok(&st, p), (mv - v).abs() / v, m.tri.len() / 3);
    assert!(ok(&st, p) && (mv - v).abs() / v < 1e-3);
}
