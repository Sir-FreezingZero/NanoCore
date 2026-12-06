//! Milestone 4: intersection engine against analytic answers.
use nano_kernel::eval;
use nano_kernel::geom::{Curve, Geo};
use nano_kernel::isect::{self, Ss};
use nano_kernel::math::*;

const BIG: [f64; 6] = [-100.0, -100.0, -100.0, 100.0, 100.0, 100.0];
const UV: [f64; 4] = [-100.0, 100.0, -100.0, 100.0];
const ANG: [f64; 4] = [0.0, TAU, -100.0, 100.0];

fn fr(o: V3, z: V3) -> Frame {
    Frame::new(o, z, None).unwrap()
}
fn curves(r: Ss) -> Vec<isect::Branch> {
    match r {
        Ss::Curves(c) => c,
        Ss::Coincident => panic!("unexpected coincident"),
    }
}
/// Max distance of sampled branch points from both surfaces.
fn dev(g: &Geo, b: &isect::Branch, s1: u32, s2: u32) -> f64 {
    let mut m: f64 = 0.0;
    for i in 0..=50 {
        let p = eval::curve(g, b.c, b.t[0] + (b.t[1] - b.t[0]) * i as f64 / 50.0).p;
        let (mut h1, mut h2) = (None, None);
        m = m.max(isect::fval(g, s1, p, &mut h1).0.abs()).max(isect::fval(g, s2, p, &mut h2).0.abs());
    }
    m
}

#[test]
fn curve_surface() {
    let mut g = Geo::default();
    // line through a sphere of radius 5: hits at t = -5, 5 (exact)
    let sp = g.sphere(fr([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 5.0).unwrap();
    let l = g.line([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]).unwrap();
    let h = isect::curve_surf(&g, l, -10.0, 10.0, sp, 1e-7).unwrap();
    println!("line/sphere: {:?}", h.iter().map(|x| x.t).collect::<Vec<_>>());
    assert_eq!(h.len(), 2);
    assert!((h[0].t + 5.0).abs() < 1e-12 && (h[1].t - 5.0).abs() < 1e-12);
    // line tangent to a cylinder of radius 3: one tangential hit at x = 0
    let cy = g.cylinder(fr([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 3.0).unwrap();
    let lt = g.line([0.0, 3.0, 1.0], [1.0, 0.0, 0.0]).unwrap();
    let h = isect::curve_surf(&g, lt, -10.0, 10.0, cy, 1e-7).unwrap();
    println!("tangent line/cylinder: {:?}", h.iter().map(|x| (x.t, x.tangent)).collect::<Vec<_>>());
    assert!(h.len() == 1 && h[0].tangent && h[0].t.abs() < 1e-6);
    // circle of radius 4 in z=0 against plane x = 2: t = +-acos(1/2)
    let ci = g.conic(fr([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]), 4.0, 4.0).unwrap();
    let pl = g.plane(fr([2.0, 0.0, 0.0], [1.0, 0.0, 0.0])).unwrap();
    let h = isect::curve_surf(&g, ci, 0.0, TAU, pl, 1e-7).unwrap();
    println!("circle/plane: {:?}", h.iter().map(|x| x.t).collect::<Vec<_>>());
    assert!(h.len() == 2 && (h[0].t - PI / 3.0).abs() < 1e-12 && (h[1].t - 5.0 * PI / 3.0).abs() < 1e-12);
    // a curve lying on the surface is reported as such
    let on = g.conic(fr([0.0, 0.0, 2.0], [0.0, 0.0, 1.0]), 3.0, 3.0).unwrap();
    assert!(isect::curve_surf(&g, on, 0.0, TAU, cy, 1e-7).is_none());
    // NURBS curve against a cylinder: every hit lies on both
    let nc = g.bezier_curve(&[[-6.0, 0.0, 0.0], [0.0, 8.0, 1.0], [6.0, -8.0, 2.0], [6.0, 4.0, 3.0]], None).unwrap();
    let h = isect::curve_surf(&g, nc, 0.0, 1.0, cy, 1e-7).unwrap();
    let worst = h.iter().map(|x| isect::implicit(&g, cy, x.p).unwrap().0.abs()).fold(0.0, f64::max);
    println!("bezier/cylinder: {} hits, worst |F| {:.1e}", h.len(), worst);
    assert!(h.len() >= 2 && worst < 1e-12);
    // NURBS surface (bilinear patch) against a line: by projection
    let ns = g.bezier_surf([2, 2], &[[0.0, 0.0, 0.0], [0.0, 10.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 5.0]], None).unwrap();
    let h = isect::line_surf(&g, [3.0, 4.0, -10.0], [0.0, 0.0, 1.0], 0.0, 30.0, ns, 1e-7);
    let z = 5.0 * 0.3 * 0.4; // z = 5 u v at (u, v) = (0.3, 0.4)
    println!("line/bezier patch: {:?}", h.iter().map(|x| x.p).collect::<Vec<_>>());
    assert!(h.len() == 1 && (h[0].p[2] - z).abs() < 1e-10);
}

#[test]
fn curve_curve() {
    let a = |t: f64| ([t, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let b = |t: f64| ([2.0, t, 0.0], [0.0, 1.0, 0.0]);
    let r = isect::curve_curve(&a, [-5.0, 5.0], &b, [-5.0, 5.0], 1e-9);
    println!("crossing lines: {:?}", r);
    assert!(r.len() == 1 && (r[0].0 - 2.0).abs() < 1e-9 && r[0].1.abs() < 1e-9);
    // circle radius 2 tangent to the line y = 2
    let c = |t: f64| ([2.0 * t.cos(), 2.0 * t.sin(), 0.0], [-2.0 * t.sin(), 2.0 * t.cos(), 0.0]);
    let l = |t: f64| ([t, 2.0, 0.0], [1.0, 0.0, 0.0]);
    let r = isect::curve_curve(&c, [0.0, TAU], &l, [-5.0, 5.0], 1e-7);
    println!("tangent circle/line: {:?}", r);
    assert!(r.len() == 1 && (r[0].0 - PI / 2.0).abs() < 1e-3 && r[0].2 < 1e-7);
    // overlapping collinear segments: the overlap's end points
    let s1 = |t: f64| ([t, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let s2 = |t: f64| ([t + 3.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let r = isect::curve_curve(&s1, [0.0, 10.0], &s2, [0.0, 10.0], 1e-9);
    println!("overlap: {:?}", r);
    assert!(r.len() == 2 && (r[0].0 - 3.0).abs() < 1e-9 && (r[1].0 - 10.0).abs() < 1e-9);
}

#[test]
fn surface_surface_exact() {
    let mut g = Geo::default();
    let z = [0.0, 0.0, 1.0];
    // plane / plane: x = 1 and y = 2 meet in the line (1, 2, t)
    let p1 = g.plane(fr([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])).unwrap();
    let p2 = g.plane(fr([0.0, 2.0, 0.0], [0.0, 1.0, 0.0])).unwrap();
    let b = curves(isect::surf_surf(&mut g, p1, UV, p2, UV, &BIG, 1e-7).unwrap());
    assert_eq!(b.len(), 1);
    let Curve::Line { o, d } = g.curves[b[0].c as usize] else { panic!() };
    println!("plane/plane: o {:?} d {:?} range {:?}", o, d, b[0].t);
    assert!((o[0] - 1.0).abs() < 1e-15 && (o[1] - 2.0).abs() < 1e-15 && d[2].abs() == 1.0);
    // coplanar planes are coincident
    let p3 = g.plane(fr([5.0, 7.0, 0.0], [-1.0, 0.0, 0.0])).unwrap();
    let p4 = g.plane(fr([1.0, 3.0, 9.0], [1.0, 0.0, 0.0])).unwrap();
    assert!(matches!(isect::surf_surf(&mut g, p4, UV, p1, UV, &BIG, 1e-7).unwrap(), Ss::Coincident));
    let _ = p3;
    // plane / sphere: z = 3 cuts r = 5 in a circle of radius 4
    let sp = g.sphere(fr([0.0; 3], z), 5.0).unwrap();
    let pz = g.plane(fr([0.0, 0.0, 3.0], z)).unwrap();
    let b = curves(isect::surf_surf(&mut g, pz, UV, sp, ANG, &BIG, 1e-7).unwrap());
    let Curve::Conic { f, a, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("plane/sphere: centre {:?} radius {}", f.o, a);
    assert!(b.len() == 1 && (a - 4.0).abs() < 1e-14 && (f.o[2] - 3.0).abs() < 1e-14);
    // sphere / sphere: r 10 at 0 and r 10 at x = 12: circle x = 6, radius 8
    let s2 = g.sphere(fr([12.0, 0.0, 0.0], z), 10.0).unwrap();
    let s1 = g.sphere(fr([0.0; 3], z), 10.0).unwrap();
    let b = curves(isect::surf_surf(&mut g, s1, ANG, s2, ANG, &BIG, 1e-7).unwrap());
    let Curve::Conic { f, a, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("sphere/sphere: centre {:?} radius {}", f.o, a);
    assert!(b.len() == 1 && (a - 8.0).abs() < 1e-13 && (f.o[0] - 6.0).abs() < 1e-13);
    // plane / cylinder oblique: ellipse with semi-axes r / cos and r
    let cy = g.cylinder(fr([0.0; 3], z), 2.0).unwrap();
    let ob = g.plane(fr([0.0, 0.0, 1.0], [1.0, 0.0, 1.0])).unwrap();
    let b = curves(isect::surf_surf(&mut g, ob, UV, cy, ANG, &BIG, 1e-7).unwrap());
    let Curve::Conic { a, b: bb, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("plane/cylinder oblique: ellipse {a} x {bb}");
    assert!((a - 2.0 * 2f64.sqrt()).abs() < 1e-13 && (bb - 2.0).abs() < 1e-15 && dev(&g, &b[0], ob, cy) < 1e-13);
    // plane parallel to the axis at distance 1 from it: two lines
    let pp = g.plane(fr([1.0, 0.0, 0.0], [1.0, 0.0, 0.0])).unwrap();
    let b = curves(isect::surf_surf(&mut g, pp, UV, cy, ANG, &BIG, 1e-7).unwrap());
    println!("plane/cylinder parallel: {} lines, dev {:.1e}", b.len(), dev(&g, &b[0], pp, cy).max(dev(&g, &b[1], pp, cy)));
    assert!(b.len() == 2 && dev(&g, &b[0], pp, cy) < 1e-14);
    // parallel cylinders r 5 at distance 10: tangent line
    let c1 = g.cylinder(fr([0.0; 3], z), 5.0).unwrap();
    let c2 = g.cylinder(fr([10.0, 0.0, 0.0], z), 5.0).unwrap();
    let b = curves(isect::surf_surf(&mut g, c1, ANG, c2, ANG, &BIG, 1e-7).unwrap());
    let Curve::Line { o, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("tangent cylinders: line at {:?}, tangent {}", o, b[0].tangent);
    assert!(b.len() == 1 && b[0].tangent && (o[0] - 5.0).abs() < 1e-14);
    // torus (10, 2) and coaxial cylinder r = 8: tangent at the inner equator
    let to = g.torus(fr([0.0; 3], z), 10.0, 2.0).unwrap();
    let c8 = g.cylinder(fr([0.0, 0.0, -5.0], z), 8.0).unwrap();
    let b = curves(isect::surf_surf(&mut g, to, [0.0, TAU, 0.0, TAU], c8, ANG, &BIG, 1e-7).unwrap());
    let Curve::Conic { f, a, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("torus/cylinder: {} circle(s), radius {a}, z {}, tangent {}", b.len(), f.o[2], b[0].tangent);
    assert!(b.len() == 1 && b[0].tangent && (a - 8.0).abs() < 1e-7 && f.o[2].abs() < 1e-6);
    // cone (apex angle 30 deg) and coaxial sphere
    let co = g.cone(fr([0.0; 3], z), 0.0, PI / 6.0).unwrap();
    let s3 = g.sphere(fr([0.0, 0.0, 0.0], z), 4.0).unwrap();
    let b = curves(isect::surf_surf(&mut g, co, ANG, s3, ANG, &BIG, 1e-7).unwrap());
    println!("cone/sphere coaxial: {} circles", b.len());
    for x in &b {
        let Curve::Conic { a, .. } = g.curves[x.c as usize] else { panic!() };
        assert!((a - 2.0).abs() < 1e-12 && dev(&g, x, co, s3) < 1e-12);
    }
    assert_eq!(b.len(), 2);
}

#[test]
fn surface_surface_traced() {
    let mut g = Geo::default();
    let z = [0.0, 0.0, 1.0];
    // two perpendicular cylinders of radius 2 and 3 (closed curves)
    let a = g.cylinder(fr([0.0; 3], z), 3.0).unwrap();
    let b = g.cylinder(fr([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]), 2.0).unwrap();
    let r = curves(isect::surf_surf(&mut g, a, [0.0, TAU, -10.0, 10.0], b, [0.0, TAU, -10.0, 10.0], &BIG, 1e-7).unwrap());
    let worst = r.iter().map(|x| dev(&g, x, a, b)).fold(0.0, f64::max);
    println!("cylinder/cylinder (traced): {} branches, closed {:?}, worst deviation {:.1e}", r.len(), r.iter().map(|x| x.closed).collect::<Vec<_>>(), worst);
    assert!(r.len() == 2 && r.iter().all(|x| x.closed) && worst < 1e-6);
    // plane / torus, oblique (traced): every point on both
    let to = g.torus(fr([0.0; 3], z), 10.0, 2.0).unwrap();
    let pl = g.plane(fr([0.0, 0.0, 0.5], [0.0, 0.3, 1.0])).unwrap();
    let r = curves(isect::surf_surf(&mut g, to, [0.0, TAU, 0.0, TAU], pl, UV, &BIG, 1e-7).unwrap());
    let worst = r.iter().map(|x| dev(&g, x, to, pl)).fold(0.0, f64::max);
    println!("torus/plane (traced): {} branches, worst deviation {:.1e}", r.len(), worst);
    for x in &r {
        let n = 400;
        let mut w = (0.0, 0.0);
        for i in 0..=n {
            let t = x.t[0] + (x.t[1] - x.t[0]) * i as f64 / n as f64;
            let p = eval::curve(&g, x.c, t).p;
            let d = isect::implicit(&g, to, p).unwrap().0.abs().max(isect::implicit(&g, pl, p).unwrap().0.abs());
            if d > w.0 { w = (d, t / x.t[1]); }
        }
        let Curve::Nurbs(h) = g.curves[x.c as usize] else { panic!() };
        println!("  branch closed {} ncp {} worst {:.1e} at fraction {:.4}", x.closed, h.n[0], w.0, w.1);
    }
    assert!(r.len() == 2 && worst < 1e-6);
    // B-spline patch / sphere (projection distance on both sides)
    let ns = g.bezier_surf([3, 3], &[[-6.0, -6.0, 0.0], [-6.0, 0.0, 2.0], [-6.0, 6.0, 0.0], [0.0, -6.0, 2.0], [0.0, 0.0, 4.0], [0.0, 6.0, 2.0], [6.0, -6.0, 0.0], [6.0, 0.0, 2.0], [6.0, 6.0, 0.0]], None).unwrap();
    let sp = g.sphere(fr([0.0, 0.0, 0.0], z), 4.0).unwrap();
    let r = curves(isect::surf_surf(&mut g, ns, [0.0, 1.0, 0.0, 1.0], sp, ANG, &BIG, 1e-7).unwrap());
    let worst = r.iter().map(|x| dev(&g, x, ns, sp)).fold(0.0, f64::max);
    println!("bezier patch/sphere (traced): {} branches, closed {:?}, worst deviation {:.1e}", r.len(), r.iter().map(|x| x.closed).collect::<Vec<_>>(), worst);
    assert!(r.len() == 1 && r[0].closed && worst < 1e-6);
}

#[test]
fn curve_curve_long_lines() {
    let a = |t: f64| ([10.0, -4.0 + t, 28.0], [0.0, 1.0, 0.0]);
    let b = |t: f64| ([10.0, 18.0, -4.0 + t], [0.0, 0.0, 1.0]);
    let r = isect::curve_curve(&a, [0.0, 28.0], &b, [0.0, 38.0], 1e-7);
    println!("long crossing lines: {:?}", r);
    assert!(r.len() == 1 && (r[0].0 - 22.0).abs() < 1e-9 && (r[0].1 - 32.0).abs() < 1e-9);
}

#[test]
fn plane_through_sphere_centre() {
    let mut g = Geo::default();
    let sp = g.sphere(Frame::new([17.0, 3.0, 17.0], [0.0, 0.0, 1.0], None).unwrap(), 3.0).unwrap();
    let pl = g.plane(Frame::new([17.0, 1.5, 17.0], [0.0, 0.0, 1.0], None).unwrap()).unwrap();
    let b = curves(isect::surf_surf(&mut g, pl, UV, sp, ANG, &BIG, 1e-7).unwrap());
    let Curve::Conic { f, a, .. } = g.curves[b[0].c as usize] else { panic!() };
    println!("plane through centre: circle centre {:?} radius {a}", f.o);
    assert!((f.o[2] - 17.0).abs() < 1e-12 && (a - 3.0).abs() < 1e-12);
}
