//! Regression cases found by the differential fuzzer (tools/fuzz_gen.py,
//! tools/fuzz_run.mjs, tools/occt_fuzz.py), each shrunk to the fewest steps that still
//! failed (tools/fuzz_shrink.mjs). Every case must give a valid solid with the reference
//! solid count and volume. References are OCCT's results (adaptive integration), a
//! closed form, or, where OCCT's own Boolean fails, OCCT on an equivalent sequence
//! (inclusion-exclusion) - noted per case.
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};

fn fr(o: V3, z: V3) -> Frame {
    // the same x direction as tests/parts/parts.mjs (seams land where the fuzzer had them)
    let x = if z[2].abs() < 0.9 {
        let n = (z[0] * z[0] + z[1] * z[1]).sqrt();
        [-z[1] / n, z[0] / n, 0.0]
    } else {
        [1.0, 0.0, 0.0]
    };
    Frame::new(o, z, Some(x)).unwrap()
}

#[derive(Clone, Copy)]
enum T {
    Bx(f64, f64, f64, V3),
    Cy(f64, f64, V3, V3),
    Co(f64, f64, f64, V3, V3),
    Sp(f64, V3),
    To(f64, f64, V3, V3),
}

fn mk(st: &mut Store, t: T) -> S {
    match t {
        T::Bx(a, b, c, o) => make_box(st, fr(o, [0., 0., 1.]), a, b, c).unwrap(),
        T::Cy(r, h, o, z) => cylinder(st, fr(o, z), r, h).unwrap(),
        T::Co(r1, r2, h, o, z) => cone(st, fr(o, z), r1, r2, h).unwrap(),
        T::Sp(r, o) => sphere(st, fr(o, [0., 0., 1.]), r).unwrap(),
        T::To(r1, r2, o, z) => torus(st, fr(o, z), r1, r2).unwrap(),
    }
}

struct Case {
    name: &'static str,
    base: T,
    steps: Vec<(Op, T)>,
    solids: usize,
    volume: f64,
    what: &'static str,
}

fn run(c: &Case) -> Result<(usize, f64, String), String> {
    let mut st = Store::new();
    let mut a = mk(&mut st, c.base);
    for &(op, t) in &c.steps {
        let b = mk(&mut st, t);
        a = boolean(&mut st, op, &[a, b], 0.0).map_err(|e| std::format!("{:?}", e))?;
    }
    let chk = nano_kernel::valid::check(&st, a);
    if !chk.ok() {
        return Err(std::format!("invalid: {:?}", chk.first));
    }
    let n = st.explore(a, Kind::Solid).len();
    Ok((n, mass::props(&st, a).unwrap().volume, std::format!("F/E/V {}/{}/{}", st.explore(a, Kind::Face).len(), st.explore(a, Kind::Edge).len(), st.explore(a, Kind::Vertex).len())))
}

#[test]
fn fuzz_regressions() {
    let (x, y, z) = ([1., 0., 0.], [0., 1., 0.], [0., 0., 1.]);
    let cases = vec![
        Case { name: "f3_147 box - cone - oblique cylinder (closed curve start on a face boundary)", base: T::Bx(11.9158, 32.9177, 17.5044, [0.; 3]),
            steps: vec![(Op::Cut, T::Co(3.067, 7.7785, 17.8218, [2.4104, 1.7596, 0.2043], z)), (Op::Cut, T::Cy(7.1367, 31.7756, [4.7536, 2.0908, 1.5733], [0.422527, 0.866289, 0.266484]))],
            solids: 2, volume: 3944.757228, what: "OCCT" },
        Case { name: "f3_65 two oblique cylinders, a cap circle grazing the other (two close crossings)", base: T::Bx(20.5186, 17.132, 31.9805, [0.; 3]),
            steps: vec![(Op::Cut, T::Bx(7.3089, 19.3914, 6.8849, [12.4268, -0.0034, 10.3993])), (Op::Fuse, T::Cy(7.0077, 44.1325, [16.0401, -7.9872, 17.4716], [-0.708979, 0.70411, -0.039724])), (Op::Cut, T::Cy(8.6341, 47.0921, [16.519, 10.011, 17.3761], [-0.822787, -0.079001, 0.562832]))],
            solids: 1, volume: 11278.538609186, what: "OCCT" },
        Case { name: "f3_180 sphere tangent inside a slot's end circle (double point of the section)", base: T::Bx(15., 32.5, 12.5, [0.; 3]),
            steps: vec![(Op::Cut, T::Cy(2.5, 20., [5., 5., 2.5], x)), (Op::Fuse, T::Sp(10., [15., -2.5, 2.5]))],
            solids: 1, volume: 9744.551560710, what: "OCCT" },
        Case { name: "f3_186 sphere poles on box edges (pole split twice)", base: T::Bx(20., 37.5, 25., [0.; 3]),
            steps: vec![(Op::Cut, T::Sp(7.5, [20., 7.5, 7.5]))],
            solids: 1, volume: 18750.0 - 2.0 / 3.0 * PI * 7.5 * 7.5 * 7.5, what: "closed form" },
        Case { name: "f3_192 sphere fused at a box edge", base: T::Bx(12.5, 30., 37.5, [0.; 3]),
            steps: vec![(Op::Fuse, T::Sp(10., [12.5, 7.5, 27.5]))],
            solids: 1, volume: 16246.888641952, what: "OCCT" },
        Case { name: "f2_10 torus tangent to the top along a circle, side plane at distance R (sliver solid)", base: T::Bx(30., 20., 20., [0.; 3]),
            steps: vec![(Op::Cut, T::To(10., 2.5, [10., 17.5, 17.5], z))],
            solids: 2, volume: 11352.772278867, what: "OCCT" },
        Case { name: "f2_118 the same about y", base: T::Bx(15., 25., 30., [0.; 3]),
            steps: vec![(Op::Cut, T::To(5., 2.5, [10., 22.5, 27.5], y))],
            solids: 2, volume: 10893.595917084, what: "OCCT" },
        Case { name: "f2_64 sphere then torus tangent to the floor", base: T::Bx(32.5, 22.5, 12.5, [0.; 3]),
            steps: vec![(Op::Cut, T::Sp(12.5, [12.5, 5., 7.5])), (Op::Cut, T::To(7.5, 2.5, [15., 5., 2.5], z))],
            solids: 1, volume: 4875.945323478, what: "OCCT" },
        Case { name: "f2_115 vertex tolerance below a split edge's", base: T::Bx(35.0779, 26.5366, 37.0518, [0.; 3]),
            steps: vec![(Op::Cut, T::Sp(8.3625, [25.4023, 0.4437, 28.4312])), (Op::Common, T::Bx(28.0623, 23.8829, 44.4622, [3.5078, -2.6537, -3.7052]))],
            solids: 1, volume: 20816.316796407, what: "OCCT" },
        Case { name: "f2_85 the same, sphere and cylinder", base: T::Bx(35.7017, 11.0744, 12.5318, [0.; 3]),
            steps: vec![(Op::Fuse, T::Sp(8.8459, [19.3887, 10.6522, 10.5116])), (Op::Cut, T::Cy(7.4256, 12.183, [33.6515, 9.0277, 4.1911], [-1., 0., 0.]))],
            solids: 1, volume: 5483.029332360, what: "OCCT" },
        Case { name: "f2_107 the same, sphere and box", base: T::Bx(37.3762, 33.9825, 38.9101, [0.; 3]),
            steps: vec![(Op::Cut, T::Sp(12.3985, [16.4087, 33.4167, 27.3008])), (Op::Cut, T::Bx(24.8904, 5.6856, 23.7727, [27.3953, 30.8617, 7.6603]))],
            solids: 1, volume: 44460.292438684, what: "OCCT" },
        Case { name: "f4_1 plane parallel to a cone's axis in a thin box (long traced steps)", base: T::Bx(12.6804, 38.0377, 35.9645, [0.; 3]),
            steps: vec![(Op::Cut, T::Co(9.8292, 5.3097, 24.7867, [5.4658, 6.1363, 10.9732], y)), (Op::Fuse, T::Bx(4.7645, 15.4224, 30.3596, [4.2916, 25.3883, 11.0313]))],
            solids: 1, volume: 14212.268888321, what: "OCCT" },
        Case { name: "f4_101 cylinder 3e-5 inside a box corner edge (near-boundary point in face)", base: T::Bx(25.641, 31.0229, 21.8023, [0.; 3]),
            steps: vec![(Op::Cut, T::Cy(6.3008, 25.1163, [2.9286, 5.5788, 6.7835], z))],
            solids: 1, volume: 15915.477837308, what: "OCCT" },
        Case { name: "f4_138 blind hole touching three box faces (face sampled on its contact line)", base: T::Bx(20., 15., 35., [0.; 3]),
            steps: vec![(Op::Cut, T::Cy(7.5, 37.5, [12.5, 7.5, -5.], z))],
            solids: 1, volume: 10500.0 - PI * 7.5 * 7.5 * 32.5, what: "closed form" },
        Case { name: "f5_142 torus tangent to the floor along a circle that touches two box edges", base: T::Bx(30., 27.5, 15., [0.; 3]),
            steps: vec![(Op::Fuse, T::To(12.5, 2.5, [12.5, 15., 2.5], z))],
            solids: 1, volume: 12575.608684584, what: "box + torus - OCCT common (OCCT's fuse returns the torus alone)" },
        Case { name: "f12_43 oblique torus clipping a box corner over 0.04 (section seeded at the edge crossings)", base: T::Bx(22.2879, 22.2542, 34.4711, [0.; 3]),
            steps: vec![(Op::Fuse, T::To(13.1936, 1.6056, [11.856, 18.1428, 32.7496], [0.454063, 0.768529, 0.450766]))],
            solids: 1, volume: 17685.936356385, what: "OCCT" },
        Case { name: "f5_96 torus tangent to a face along a circle, then common", base: T::Bx(17.5, 15., 27.5, [0.; 3]),
            steps: vec![(Op::Fuse, T::To(10., 2.5, [12.5, 7.5, 0.], [0., -1., 0.])), (Op::Common, T::Bx(15., 12.5, 32.5, [2.5, -2.5, -2.5]))],
            solids: 1, volume: 4151.194806822, what: "OCCT" },
        Case { name: "f6_68 cone apex near a traced section (non-finite refinement points)", base: T::Bx(20., 35., 15., [0.; 3]),
            steps: vec![(Op::Fuse, T::Co(5., 0., 7.5, [17.5, 2.5, 15.], [0., 1., 0.])), (Op::Cut, T::Co(2.5, 5., 32.5, [17.5, 5., 12.5], [1., 0., 0.]))],
            solids: 1, volume: 10546.417865762, what: "OCCT" },
    ];
    let mut bad = Vec::new();
    for c in &cases {
        match run(c) {
            Ok((n, v, topo)) => {
                let rel = (v - c.volume).abs() / c.volume;
                let ok = n == c.solids && rel < 1e-7;
                println!("{} {:80} solids {} (want {}) vol {:.9} (want {:.9}, {}, rel {:.1e}) {}", if ok { "PASS" } else { "FAIL" }, c.name, n, c.solids, v, c.volume, c.what, rel, topo);
                if !ok {
                    bad.push(c.name);
                }
            }
            Err(e) => {
                println!("FAIL {:80} {}", c.name, e);
                bad.push(c.name);
            }
        }
    }
    assert!(bad.is_empty(), "failed: {:?}", bad);
}

fn faces_in(st: &Store, s: S, b: [f64; 6]) -> Vec<S> {
    st.explore(s, Kind::Face).into_iter().filter(|f| {
        let bb = mass::bbox(st, *f).unwrap();
        (0..3).all(|i| bb[i] >= b[i] && bb[i + 3] <= b[i + 3])
    }).collect()
}

/// f11_56 (blend fuzzing): hollow of a box with a sphere bulging out of one face, the cap
/// across the sphere's seam. Merging the two seam halves of the cap gave a loop a period
/// off, and offset pcurves landed in the wrong period: the cavity body was wrong.
#[test]
fn hollow_across_a_seam() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 32.5, 25.).unwrap();
    let sp = sphere(&mut st, fr([17.5, 20., 12.5], [0., 0., 1.]), 5.).unwrap();
    let a = boolean(&mut st, Op::Fuse, &[b, sp], 0.0).unwrap();
    let (u, _) = nano_kernel::heal::unify_map(&mut st, a).unwrap();
    assert!(nano_kernel::valid::check(&st, u).ok(), "unify across a seam: {:?}", nano_kernel::valid::check(&st, u).first);
    let rm = faces_in(&st, a, [-1., -1., -0.01, 21., 33.5, 0.01]);
    let h = nano_kernel::offset::hollow(&mut st, a, &rm, 1.0, nano_kernel::offset::Join::Arc).unwrap();
    let v = mass::props(&st, h).unwrap().volume;
    let want = 3092.172558415; // OCCT BRepOffsetAPI_MakeThickSolid
    println!("hollow across a seam: valid {:?} vol {:.9} (OCCT {:.9}, rel {:.1e})", nano_kernel::valid::check(&st, h).first, v, want, (v - want).abs() / want);
    assert!(nano_kernel::valid::check(&st, h).ok());
    assert!((v - want).abs() / want < 1e-7);
}

/// f11_12: a Boolean that cannot close its result fails cleanly (never an open solid).
#[test]
fn unclosed_results_are_errors() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 27.5, 22.5).unwrap();
    let t = torus(&mut st, fr([7.5, 10., 2.5], [0., 0., 1.]), 7.5, 2.5).unwrap();
    match boolean(&mut st, Op::Cut, &[b, t], 0.0) {
        Ok(r) => assert!(nano_kernel::valid::check(&st, r).ok(), "an invalid result was returned"),
        Err(e) => println!("clean error: {:?}", e),
    }
}

/// f12_3 (blend fuzzing): a fillet on an edge standing out of a face stops at that face
/// (its tool used to run 2r past the end and groove the face). The removed volume is the
/// fillet cross-section times the edge length, as OCCT gives.
#[test]
fn fillet_on_an_edge_standing_out_of_a_face() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 25.0422, 17.4267, 13.4818).unwrap();
    let w = polygon(&mut st, &[[23.0672, 0.8016, 6.1054], [13.2557, 0.8016, 11.9315], [7.903, 0.8016, 2.4827], [20.3708, 0.8016, -1.5976]], true).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let pr = extrude(&mut st, f, [0., 18.9114, 0.]).unwrap();
    let a = boolean(&mut st, Op::Fuse, &[b, pr], 0.0).unwrap();
    let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| {
        let bb = mass::bbox(&st, *e).unwrap();
        (bb[0] - 13.2557).abs() < 1e-6 && (bb[3] - 13.2557).abs() < 1e-6 && bb[1] > 17.0 && (bb[2] - 11.9315).abs() < 1e-6
    }).collect();
    assert_eq!(e.len(), 1);
    let r = nano_kernel::blend::blend(&mut st, a, &e, nano_kernel::blend::Blend::Fillet(0.5), &[]).unwrap();
    let v = mass::props(&st, r).unwrap().volume;
    let want = 6219.615618657; // OCCT BRepFilletAPI_MakeFillet
    println!("fillet on a standing edge: vol {:.9} (OCCT {:.9}, rel {:.1e}), faces {} (OCCT 13)", v, want, (v - want).abs() / want, st.explore(r, Kind::Face).len());
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((v - want).abs() / want < 1e-9);
    assert_eq!(st.explore(r, Kind::Face).len(), 13);
}

/// f6_160: a torus cutting a box and a diamond prism; on the torus face four sections meet
/// at one point, two of them leaving in the same direction (to within 1e-6, fitted curves):
/// the loop walk tells them apart by the longer chords.
#[test]
fn torus_with_two_sections_leaving_together() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 35., 20., 17.5).unwrap();
    let w = polygon(&mut st, &[[22.5, 20., 12.5], [12.5, 20., 22.5], [2.5, 20., 12.5], [12.5, 20., 2.5]], true).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let pr = extrude(&mut st, f, [0., 27.5, 0.]).unwrap();
    let a = boolean(&mut st, Op::Fuse, &[b, pr], 0.0).unwrap();
    let t = torus(&mut st, fr([15., 17.5, 5.], [-1., 0., 0.]), 5., 2.5).unwrap();
    let r = boolean(&mut st, Op::Cut, &[a, t], 0.0).unwrap();
    let v = mass::props(&st, r).unwrap().volume;
    let want = 17291.782846127; // OCCT
    println!("torus, two sections leaving together: vol {:.9} (OCCT {:.9}, rel {:.1e})", v, want, (v - want).abs() / want);
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((v - want).abs() / want < 1e-9);
}

/// f22_54: on an L-shaped step, a fillet or chamfer of the step's edge that runs into the
/// wall standing at its end. The end test probed a point on the continuation of a face
/// (on the solid's boundary, not inside), so the tool went 2r on into the wall.
#[test]
fn blend_ending_against_a_wall() {
    for (k, want) in [(0, 7.5), (1, 15.0 * (1.0 - core::f64::consts::FRAC_PI_4))] {
        let mut st = Store::new();
        let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 17.5, 25., 22.5).unwrap();
        let c = make_box(&mut st, fr([-7.5, 0., 5.], [0., 0., 1.]), 20., 15., 17.5).unwrap();
        let a = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
        let v0 = mass::props(&st, a).unwrap().volume;
        let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| {
            let bb = mass::bbox(&st, *e).unwrap();
            bb[0].abs() < 1e-9 && bb[3].abs() < 1e-9 && (bb[2] - 5.).abs() < 1e-9 && (bb[5] - 5.).abs() < 1e-9
        }).collect();
        assert_eq!(e.len(), 1);
        let kind = if k == 0 { nano_kernel::blend::Blend::Chamfer(1.0, 1.0) } else { nano_kernel::blend::Blend::Fillet(1.0) };
        let r = nano_kernel::blend::blend(&mut st, a, &e, kind, &[]).unwrap();
        let got = v0 - mass::props(&st, r).unwrap().volume;
        println!("blend {} into a wall: removed {:.9} (exact {:.9})", k, got, want);
        assert!(nano_kernel::valid::check(&st, r).ok());
        assert!((got - want).abs() < 1e-6);
    }
}

/// As above with the wall at the end leaning (f22_3, f22_17, f22_83): the extended tool is
/// trimmed by the wall's plane. Two leans (the wall over the step and away from it).
#[test]
fn blend_ending_against_an_oblique_wall() {
    // (top y of the cut prism's leaning side, fillet?, OCCT volume)
    for (ytop, fil, want) in [(20.773502691896258, true, 6847.275758023), (20.773502691896258, false, 6843.029059684), (9.226497308103742, true, 8146.286186879), (9.226497308103742, false, 8141.970940316)] {
        let mut st = Store::new();
        let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 30., 20.).unwrap();
        let w = polygon(&mut st, &[[-5., 0., 5.], [-5., 15., 5.], [-5., ytop, 25.], [-5., 0., 25.]], true).unwrap();
        let f = planar_face(&mut st, &[w]).unwrap();
        let pr = extrude(&mut st, f, [30., 0., 0.]).unwrap();
        let a = boolean(&mut st, Op::Cut, &[b, pr], 0.0).unwrap();
        let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| {
            let bb = mass::bbox(&st, *e).unwrap();
            bb[0].abs() < 1e-9 && bb[3].abs() < 1e-9 && (bb[2] - 5.).abs() < 1e-9 && (bb[5] - 5.).abs() < 1e-9
        }).collect();
        assert_eq!(e.len(), 1);
        let kind = if fil { nano_kernel::blend::Blend::Fillet(1.0) } else { nano_kernel::blend::Blend::Chamfer(1.0, 1.0) };
        let r = nano_kernel::blend::blend(&mut st, a, &e, kind, &[]).unwrap();
        let v = mass::props(&st, r).unwrap().volume;
        println!("blend at an oblique wall: vol {:.9} (OCCT {:.9}, rel {:.1e})", v, want, (v - want).abs() / want);
        assert!(nano_kernel::valid::check(&st, r).ok());
        assert!((v - want).abs() / want < 1e-9);
        assert_eq!(st.explore(r, Kind::Face).len(), 9);
    }
}

/// Fillets of concave edges meeting at a corner (f22_3, f22_83): a rectangular boss's base
/// (outside corners: the fills, extended, meet in a mitre) and a pocket's floor (inside
/// corners: the fills overlap). OCCT: boss 4 edges 8.967555, 2 edges 4.387907; pocket 4
/// edges 8.200592, 2 edges 4.196166 (closed forms: 10(1 - pi/4) per edge, +-(2 - pi/2 - 1/3)
/// per corner).
#[test]
fn concave_fillets_meeting_at_corners() {
    let prism = 10.0 * (1.0 - core::f64::consts::FRAC_PI_4);
    let corner = 2.0 - core::f64::consts::FRAC_PI_2 - 1.0 / 3.0;
    for (boss, z, all4) in [(true, 5.0, true), (true, 5.0, false), (false, 4.0, true), (false, 4.0, false)] {
        let mut st = Store::new();
        let a = if boss {
            let p = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 40., 40., 5.).unwrap();
            let b = make_box(&mut st, fr([15., 15., 5.], [0., 0., 1.]), 10., 10., 10.).unwrap();
            boolean(&mut st, Op::Fuse, &[p, b], 0.0).unwrap()
        } else {
            let p = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 40., 40., 10.).unwrap();
            let b = make_box(&mut st, fr([15., 15., 4.], [0., 0., 1.]), 10., 10., 6.).unwrap();
            boolean(&mut st, Op::Cut, &[p, b], 0.0).unwrap()
        };
        let v0 = mass::props(&st, a).unwrap().volume;
        let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| {
            let bb = mass::bbox(&st, *e).unwrap();
            (bb[2] - z).abs() < 1e-9 && (bb[5] - z).abs() < 1e-9 && bb[0] > 14.9 && bb[3] < 25.1 && bb[1] > 14.9 && bb[4] < 25.1
                && (all4 || (bb[1] - 15.).abs() < 1e-9 && (bb[4] - 15.).abs() < 1e-9 || (bb[0] - 15.).abs() < 1e-9 && (bb[3] - 15.).abs() < 1e-9)
        }).collect();
        assert_eq!(e.len(), if all4 { 4 } else { 2 });
        let r = nano_kernel::blend::blend(&mut st, a, &e, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
        let dv = mass::props(&st, r).unwrap().volume - v0;
        let n = e.len() as f64;
        let corners = if all4 { 4.0 } else { 1.0 };
        let want = n * prism + if boss { corners } else { -corners } * corner;
        println!("{} {} edges: added {:.9} (exact {:.9})", if boss { "boss" } else { "pocket" }, e.len(), dv, want);
        assert!(nano_kernel::valid::check(&st, r).ok());
        assert!((dv - want).abs() < 1e-6);
    }
}

/// A pocket's inside corners with all three concave edges filleted: the corner is the cell
/// less the ball touching the three faces (OCCT: one corner 5.412243466, floor and four
/// verticals 13.064900401; closed form for one corner 23(1 - pi/4) + 1 - pi/6).
#[test]
fn pocket_corner_with_three_fillets() {
    let a_ = 1.0 - core::f64::consts::FRAC_PI_4;
    for (all, want) in [(false, 23.0 * a_ + 1.0 - core::f64::consts::PI / 6.0), (true, 13.064900401)] {
        let mut st = Store::new();
        let p = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 40., 40., 10.).unwrap();
        let b = make_box(&mut st, fr([15., 15., 4.], [0., 0., 1.]), 10., 10., 6.).unwrap();
        let a = boolean(&mut st, Op::Cut, &[p, b], 0.0).unwrap();
        let v0 = mass::props(&st, a).unwrap().volume;
        let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| {
            let bb = mass::bbox(&st, *e).unwrap();
            let floor = (bb[2] - 4.).abs() < 1e-9 && (bb[5] - 4.).abs() < 1e-9;
            let vert = (bb[0] - bb[3]).abs() < 1e-9 && (bb[1] - bb[4]).abs() < 1e-9 && bb[5] - bb[2] > 5.9;
            let inside = bb[0] > 14.9 && bb[3] < 25.1 && bb[1] > 14.9 && bb[4] < 25.1;
            inside && (floor || vert) && (all || bb[0] < 15.1 && bb[1] < 15.1)
        }).collect();
        assert_eq!(e.len(), if all { 8 } else { 3 });
        let r = nano_kernel::blend::blend(&mut st, a, &e, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
        let dv = mass::props(&st, r).unwrap().volume - v0;
        println!("pocket corner(s), {} edges: added {:.9} (want {:.9})", e.len(), dv, want);
        assert!(nano_kernel::valid::check(&st, r).ok());
        assert!((dv - want).abs() < 1e-6);
    }
}

/// Everyday selections that take in edges that are not edges between faces (a
/// cylinder's seam, coplanar faces a fuse left apart): skipped, as OCCT does. And a slot's
/// rim (two lines, two half circles): the line's and the arc's tools meet tangentially on a
/// circle both end on, which is no new section edge. OCCT: 21048.763407822,
/// 9692.057504117, 15883.066383980.
#[test]
fn everyday_selections_and_slot_rim() {
    let all = |st: &Store, s: S, f: &dyn Fn([f64; 6]) -> bool| -> Vec<S> { st.explore(s, Kind::Edge).into_iter().filter(|e| f(mass::bbox(st, *e).unwrap())).collect() };
    // a cylinder, both ends (the selection includes the seam)
    let mut st = Store::new();
    let c = cylinder(&mut st, fr([0.; 3], [0., 0., 1.]), 15., 30.).unwrap();
    let e = all(&st, c, &|_| true);
    let r = nano_kernel::blend::blend(&mut st, c, &e, nano_kernel::blend::Blend::Fillet(2.0), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 21048.763407822).abs() < 1e-6);
    // an L bracket, every edge along y (some between coplanar faces)
    let mut st = Store::new();
    let a = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 40., 30., 5.).unwrap();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 5., 30., 30.).unwrap();
    let l = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let e = all(&st, l, &|bb| (bb[4] - bb[1] - 30.).abs() < 1e-9);
    let r = nano_kernel::blend::blend(&mut st, l, &e, nano_kernel::blend::Blend::Fillet(1.5), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 9692.057504117).abs() < 1e-6);
    // a through slot's top rim
    let mut st = Store::new();
    let mut p = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 60., 30., 10.).unwrap();
    let t = make_box(&mut st, fr([20., 11., -5.], [0., 0., 1.]), 20., 8., 20.).unwrap();
    p = boolean(&mut st, Op::Cut, &[p, t], 0.0).unwrap();
    for x in [20., 40.] {
        let c = cylinder(&mut st, fr([x, 15., -5.], [0., 0., 1.]), 4., 20.).unwrap();
        p = boolean(&mut st, Op::Cut, &[p, c], 0.0).unwrap();
    }
    let e = all(&st, p, &|bb| bb[2] > 9.9 && bb[0] > 15. && bb[3] < 45. && bb[1] > 10. && bb[4] < 20.);
    let r = nano_kernel::blend::blend(&mut st, p, &e, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 15883.066383980).abs() < 1e-6);
}

/// Every edge of a pocket, of a box boss, of a notch filleted: mixed corners (a convex
/// and two concave edges, or the reverse) are rounded in two stages, the odd kind first,
/// so the others follow the rounded outline as the rolling ball does. OCCT: 24029.517324969
/// (31 faces), 18035.615416259 (31 faces), 13913.949851631.
#[test]
fn fillet_every_edge_of_pocket_boss_and_notch() {
    let inb = |bb: [f64; 6], q: [f64; 6]| (0..3).all(|k| bb[k] >= q[k] - 1e-6 && bb[k + 3] <= q[k + 3] + 1e-6);
    let cases: [(fn(&mut Store) -> S, [f64; 6], f64, f64); 3] = [
        (|st| { let a = make_box(st, fr([0.; 3], [0., 0., 1.]), 50., 40., 15.).unwrap(); let b = make_box(st, fr([10., 10., 5.], [0., 0., 1.]), 30., 20., 10.).unwrap(); boolean(st, Op::Cut, &[a, b], 0.0).unwrap() }, [9.9, 9.9, 4.9, 40.1, 30.1, 15.1], 2.0, 24029.517324969),
        (|st| { let a = make_box(st, fr([0.; 3], [0., 0., 1.]), 50., 50., 6.).unwrap(); let b = make_box(st, fr([17., 17., 6.], [0., 0., 1.]), 16., 16., 12.).unwrap(); boolean(st, Op::Fuse, &[a, b], 0.0).unwrap() }, [16.9, 16.9, 5.9, 33.1, 33.1, 18.1], 2.0, 18035.615416259),
        (|st| { let a = make_box(st, fr([0.; 3], [0., 0., 1.]), 50., 30., 10.).unwrap(); let b = make_box(st, fr([19., -5., 4.], [0., 0., 1.]), 12., 20., 20.).unwrap(); boolean(st, Op::Cut, &[a, b], 0.0).unwrap() }, [18.9, -0.1, 3.9, 31.1, 15.1, 10.1], 1.5, 13913.949851631),
    ];
    for (make, q, r, want) in cases {
        let mut st = Store::new();
        let a = make(&mut st);
        let mut e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| inb(mass::bbox(&st, *e).unwrap(), q)).collect();
        if want == 24029.517324969 {
            e.retain(|e| { let bb = mass::bbox(&st, *e).unwrap(); (0..3).map(|k| bb[k + 3] - bb[k]).fold(0.0, f64::max) <= 30.1 });
        }
        let s = nano_kernel::blend::blend(&mut st, a, &e, nano_kernel::blend::Blend::Fillet(r), &[]).unwrap();
        let v = mass::props(&st, s).unwrap().volume;
        println!("every edge: {:.9} (OCCT {:.9})", v, want);
        assert!(nano_kernel::valid::check(&st, s).ok());
        assert!((v - want).abs() / want < 1e-9);
    }
}

/// Rolling-ball fillets along free-form edges (crate::rollball): a tee's saddle junction
/// (concave), checked against the exact ball-centre curve (at 11.5 from the main pipe's
/// axis and 7.5 from the branch's: every fillet point 1.5 from it; OCCT's own B-spline
/// fillet is up to 6e-4 off it), and an angled hole's rim (convex, elliptical) against
/// OCCT within its approximation.
#[test]
fn rolling_ball_fillets_on_free_form_edges() {
    let mut st = Store::new();
    let a = cylinder(&mut st, fr([-30., 0., 0.], [1., 0., 0.]), 10., 60.).unwrap();
    let b = cylinder(&mut st, fr([0., 0., 0.], [0., 0., 1.]), 6., 25.).unwrap();
    let t = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let e: Vec<S> = st.explore(t, Kind::Edge).into_iter().filter(|e| { let bb = mass::bbox(&st, *e).unwrap(); bb[0] > -9. && bb[3] < 9. && bb[5] < 10.1 && bb[2] > 0. }).collect();
    let r = nano_kernel::blend::blend(&mut st, t, &e, nano_kernel::blend::Blend::Fillet(1.5), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let spine: Vec<V3> = (0..=20000).map(|k| { let th = k as f64 / 20000.0 * core::f64::consts::TAU; [7.5 * th.cos(), 7.5 * th.sin(), (11.5f64.powi(2) - (7.5 * th.sin()).powi(2)).sqrt()] }).collect();
    let mut worst: f64 = 0.0;
    for f in st.explore(r, Kind::Face) {
        let s = st.f[f.i()].s;
        if !matches!(st.g.surfs[s as usize], nano_kernel::geom::Surf::Nurbs(_)) { continue; }
        for i in 0..20 { for j in 1..10 {
            let p = nano_kernel::eval::surf(&st.g, s, i as f64 / 20.0, j as f64 / 10.0).p;
            let d = spine.iter().map(|q| dist(*q, p)).fold(f64::INFINITY, f64::min);
            worst = worst.max((d - 1.5).abs());
        } }
    }
    println!("tee fillet: worst distance from the ball's surface {:.1e}", worst);
    assert!(worst < 1e-5);
    // an angled hole's rim: OCCT 15277.084373 (its fillet within ~1e-3 of the true one)
    let mut st = Store::new();
    let p = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 40., 40., 10.).unwrap();
    let h = 0.5f64.sqrt();
    let c1 = cylinder(&mut st, fr([20., 20., 5.], [h, 0., h]), 4., 40.).unwrap();
    let c2 = cylinder(&mut st, fr([20., 20., 5.], [-h, 0., -h]), 4., 40.).unwrap();
    let a = boolean(&mut st, Op::Cut, &[p, c1, c2], 0.0).unwrap();
    let e: Vec<S> = st.explore(a, Kind::Edge).into_iter().filter(|e| { let bb = mass::bbox(&st, *e).unwrap(); bb[2] > 9.9 && bb[0] > 0.1 && bb[3] < 39.9 && bb[1] > 0.1 && bb[4] < 39.9 }).collect();
    let r = nano_kernel::blend::blend(&mut st, a, &e, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    println!("angled hole rim: {:.6}", v);
    assert!((v - 15277.084373167).abs() / v < 2e-5);
}

/// f1_143: a box cut by a blind hole tilted nearly parallel to a face it grazes: the
/// face cuts the cylinder in an ellipse 815 long and 6 wide whose ends the projection
/// (32 samples, then Newton) missed; the face's long thin opening was lost. OCCT
/// 36333.088282326.
#[test]
fn hole_nearly_parallel_to_a_face() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 35.8168, 34.3854, 32.2825).unwrap();
    let v = [-0.00767f64, 0.546281, -0.837567];
    let l = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let c = cylinder(&mut st, fr([29.6186, 14.8243, 23.6821], [v[0] / l, v[1] / l, v[2] / l]), 6.2567, 36.3534).unwrap();
    let r = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 36333.088282326).abs() < 1e-5);
}

/// Planes through a cone's apex (f23_178: a box face through a cone void's axis and apex;
/// f6_68: a cone along a box's edge): the generators in the plane, exactly, ending at the
/// apex (a box-clipped end just past it made a second apex vertex); two lines' crossing
/// solved exactly. OCCT 21494.786561759, 7514.112430705.
#[test]
fn planes_through_a_cone_apex() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 37.5, 27.5, 20.).unwrap();
    let c = cone(&mut st, fr([25., 12.5, 17.5], [0., 0., -1.]), 5., 0., 7.5).unwrap();
    let a = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
    let t = make_box(&mut st, fr([25., 0., -2.5], [0., 0., 1.]), 10., 30., 15.).unwrap();
    let r = boolean(&mut st, Op::Fuse, &[a, t], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 21494.786561759).abs() < 1e-5);
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 35., 15.).unwrap();
    let c = make_box(&mut st, fr([2.5, -2.5, -2.5], [0., 0., 1.]), 15., 32.5, 17.5).unwrap();
    let a = boolean(&mut st, Op::Common, &[b, c], 0.0).unwrap();
    let t = torus(&mut st, fr([20., 10., 0.], [1., 0., 0.]), 5., 2.5).unwrap();
    let a = boolean(&mut st, Op::Fuse, &[a, t], 0.0).unwrap();
    let k = cone(&mut st, fr([17.5, 2.5, 15.], [0., 1., 0.]), 5., 0., 7.5).unwrap();
    let r = boolean(&mut st, Op::Fuse, &[a, k], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 7514.112430705).abs() < 1e-5);
}

/// Chamfer distances on a face curved across the edge are chords (OCCT's convention):
/// a hemisphere's rim, d 1 on both faces: removed 30.8013938 (closed form, chord on the
/// sphere; the arc-length reading gives 30.7882017). OCCT 30.80142.
#[test]
fn chamfer_distance_on_a_sphere_is_a_chord() {
    let mut st = Store::new();
    let s = sphere(&mut st, fr([0.; 3], [0., 0., 1.]), 10.).unwrap();
    let b = make_box(&mut st, fr([-15., -15., 0.], [0., 0., 1.]), 30., 30., 30.).unwrap();
    let h = boolean(&mut st, Op::Common, &[s, b], 0.0).unwrap();
    let v0 = mass::props(&st, h).unwrap().volume;
    let e: Vec<S> = st.explore(h, Kind::Edge).into_iter().filter(|e| { let bb = mass::bbox(&st, *e).unwrap(); bb[5].abs() < 1e-9 && bb[3] - bb[0] > 1.0 }).collect();
    let r = nano_kernel::blend::blend(&mut st, h, &e, nano_kernel::blend::Blend::Chamfer(1.0, 1.0), &[]).unwrap();
    let d = v0 - mass::props(&st, r).unwrap().volume;
    println!("removed {:.9}", d);
    assert!((d - 30.801393799).abs() < 1e-6);
}

/// A part fused with its mirror image across one of its faces: a tilted cone cut through
/// the mirror face meets its own mirror image in two conics, one of them on the mirror
/// plane, along the edge the cone already has there. Where the conics cross, that edge
/// is split too, so the section along it and the edge are the same pieces
/// (before: a slit of section pieces beside the edge, Topology). Volume = 2 x the half.
#[test]
fn fuse_with_mirror_image_through_a_tilted_cone() {
    for (o, z) in [([5.2898, 30.9173, 6.474], [-0.23827396, -0.37304194, -0.89669685]), ([10., 10., 4.], [0.3, -0.2, -0.93])] {
        let mut st = Store::new();
        let b = make_box(&mut st, fr([0., 0., 0.], [0., 0., 1.]), 20., 36., 12.).unwrap();
        let c = cone(&mut st, fr(o, unit(z, 1e-12).unwrap()), 3.5578, 2.0, 14.0).unwrap();
        let a = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
        let va = mass::props(&st, a).unwrap().volume;
        let m = nano_kernel::xform::shape(&mut st, a, &nano_kernel::xform::Tr::mirror([0.; 3], [0., 0., 1.])).unwrap();
        let r = boolean(&mut st, Op::Fuse, &[a, m], 0.0).unwrap();
        assert!(nano_kernel::valid::check(&st, r).ok());
        let v = mass::props(&st, r).unwrap().volume;
        println!("half {:.9} whole {:.9}", va, v);
        assert!((v - 2.0 * va).abs() < 1e-7 * va);
    }
}

/// A face whose seam lies on a section line: a cylinder whose seam (frame x) lies on
/// the mirror plane, fused with its mirror image, so the coincident cut runs along the
/// seam. Pieces on the seam get both lifts, and each piece's pcurve is lifted next to
/// its own midpoint on the original edge (blend seed 22, parts 146 and 148; before:
/// Topology). The whole is twice the half.
#[test]
fn mirror_fuse_along_a_cylinder_seam() {
    let mut st = Store::new();
    let mut a = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 12.5, 17.5, 30.).unwrap();
    let c = cylinder(&mut st, fr([5., 25., 0.], [0., -1., 0.]), 7.5, 40.).unwrap();
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    let m = nano_kernel::xform::shape(&mut st, a, &nano_kernel::xform::Tr::mirror([0.; 3], [0., 0., 1.])).unwrap();
    let r = boolean(&mut st, Op::Fuse, &[a, m], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    // box doubled to z in [-30, 30], plus the cylinder, less their overlap: over y in
    // [0, 17.5] the disc (r 7.5 about x = 5) clipped to x >= 0
    let (rr, d) = (7.5f64, 5.0f64);
    let seg = rr * rr * (d / rr).acos() - d * (rr * rr - d * d).sqrt();
    let disc = core::f64::consts::PI * rr * rr;
    let want = 12.5 * 17.5 * 60. + disc * 40. - 17.5 * (disc - seg);
    println!("volume {:.9} closed form {:.9}", v, want);
    assert!((v - want).abs() < 1e-7 * want);
    // and it meshes: the cylinder's uv boundary, split along the seam, is recovered as
    // constraints (Sloan's queue; picking any flippable crossing edge could flip one
    // diagonal back and forth)
    let m = nano_kernel::mesh::tessellate(&st, r, 0.005, 0.1).unwrap();
    assert_eq!(m.manifold_errors(), (0, 0));
    assert!((m.volume() - want).abs() < 1e-3 * want);
}

/// Plane triangulation predicates. Orientation is evaluated on the points in one
/// canonical order, so two triangles sharing an edge never both see a point on it as
/// outside (blend seed 22 part 46: a planar face failed point location, Internal);
/// Lawson flips only strictly convex quads, so a wrong incircle sign next to the
/// far super-triangle corners cannot turn a triangle inside out (part 146: an inverted
/// sliver left a boundary constraint unrecoverable, open mesh edges).
#[test]
fn meshes_of_mirrored_and_hollowed_parts_close() {
    fn mirror_fuse(st: &mut Store, a: S, n: V3) -> S {
        let m = nano_kernel::xform::shape(st, a, &nano_kernel::xform::Tr::mirror([0.; 3], n)).unwrap();
        boolean(st, Op::Fuse, &[a, m], 0.0).unwrap()
    }
    let check = |st: &Store, r: S, contact: usize| {
        assert!(nano_kernel::valid::check(st, r).ok());
        let v = mass::props(st, r).unwrap().volume;
        let m = nano_kernel::mesh::tessellate(st, r, 0.01, 0.3).unwrap();
        println!("volume {:.6} mesh {:.6} manifold {:?}", v, m.volume(), m.manifold_errors());
        assert_eq!(m.manifold_errors(), (0, contact));
        assert!((m.volume() - v).abs() < 2e-3 * v);
    };
    // part 146
    let mut st = Store::new();
    let mut a = mk(&mut st, T::Bx(20., 12.5, 20., [0.; 3]));
    let c = mk(&mut st, T::Cy(5., 7.5, [15., 0., 20.], [0., 1., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::Bx(15., 10., 25., [2.5, 0., -2.5]));
    a = boolean(&mut st, Op::Common, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::Cy(2.5, 25., [10., 12.5, 5.], [1., 0., 0.]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    a = mirror_fuse(&mut st, a, [1., 0., 0.]);
    let c = mk(&mut st, T::To(7.5, 2.5, [7.5, 5., 5.], [0., -1., 0.]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    a = mirror_fuse(&mut st, a, [0., 0., 1.]);
    let c = mk(&mut st, T::Cy(5., 7.5, [20., 12.5, 0.], [-1., 0., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    a = mirror_fuse(&mut st, a, [1., 0., 0.]);
    check(&st, a, 0);
    // part 46
    let mut st = Store::new();
    let mut a = mk(&mut st, T::Bx(27.5, 12.5, 27.5, [0.; 3]));
    let c = mk(&mut st, T::Bx(22.5, 10., 32.5, [2.5, 0., -2.5]));
    a = boolean(&mut st, Op::Common, &[a, c], 0.0).unwrap();
    let bottom = in_boxes(&st, a, Kind::Face, &[[-1., -1., -0.01, 28.5, 13.5, 0.01]]);
    a = nano_kernel::offset::hollow(&mut st, a, &bottom, 0.5, nano_kernel::offset::Join::Arc).unwrap();
    let c = prism(&mut st, &[[20., 5., 7.5], [15., 5., 12.5], [10., 5., 7.5], [15., 5., 2.5]], [0., 17.5, 0.]);
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::Cy(7.5, 25., [37.5, 2.5, 5.], [-1., 0., 0.]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::Bx(12.5, 15., 10., [20., 5., 7.5]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    // the prism's ridge (x 20, z 7.5) lies on the last box's edge: four faces there
    check(&st, a, 1);
}

/// A face whose boundary has two circles touching from inside: a torus cut by a plane
/// through its axis leaves its tube's circle (r 2.5) inside a larger circle (r 5)
/// touching it (blend seed 11 part 40). Sampled at different rates, the larger circle's
/// chords cut across the smaller one near the tangent point; the boundary polygon
/// crossed itself and the mesh had 38 open edges. Edge samples are now added where
/// chords of a face's boundary cross (mesh::untangle); what is left lies within the
/// tangent vertex's tolerance (the circles end 5e-7 from it).
#[test]
fn mesh_of_circles_touching_from_inside() {
    let mut st = Store::new();
    let mut a = mk(&mut st, T::Bx(32.5, 25., 30., [0.; 3]));
    let c = mk(&mut st, T::To(5., 2.5, [25., 5., 12.5], [0., 1., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let es = in_boxes(&st, a, Kind::Edge, &[[25. - 1e-6, 10. - 1e-6, 5. - 1e-6, 35. + 1e-6, 15. + 1e-6, 30. + 1e-6]]);
    // (the fuzz part's chamfer was optional; its box selects no edge)
    assert!(es.is_empty());
    let c = mk(&mut st, T::Bx(10., 2.5, 25., [27.5, 0., 10.]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::To(12.5, 2.5, [22.5, 22.5, 22.5], [0., 0., 1.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::Cy(5., 20., [5., 5., 20.], [1., 0., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, a).ok());
    let v = mass::props(&st, a).unwrap().volume;
    let m = nano_kernel::mesh::tessellate(&st, a, 0.01, 0.3).unwrap();
    let (open, bad) = m.manifold_errors();
    println!("volume {:.6} (OCCT 22035.287) mesh {:.6} manifold {:?}", v, m.volume(), (open, bad));
    assert!((v - 22035.287).abs() < 1e-3);
    assert!(open + bad <= 5, "{:?}", (open, bad));
    assert!((m.volume() - v).abs() < 2e-4 * v);
}

/// Faces merged by unify (heal::unify_sel) take edges from faces on other surfaces of
/// the same domain: their pcurves on the merged face's surface were computed at the
/// principal lift (a fillet's contact line on a torus whose face spans u 0..2pi, v
/// -2pi..0 landed one period off in both), and loops chained by vertex fell apart where
/// a chain closes on its vertex after a period (the torus face's rectangle became four
/// wires). Missing pcurves are now lifted to continue their loop, and chains open in
/// (u, v) are joined end to start (blend seed 22 part 102: the fillet's volume was 92 off
/// and the result invalid, then the next cut failed with Topology). OCCT 12515.966990715
/// after the fillet, 9723.622152633 at the end.
#[test]
fn unify_lifts_and_joins_loops_on_a_torus() {
    let mut st = Store::new();
    let mut a = mk(&mut st, T::Bx(30., 15., 15., [0.; 3]));
    let c = mk(&mut st, T::Cy(7.5, 42.5, [25., 15., -10.], [0., 0., 1.]));
    a = boolean(&mut st, Op::Fuse, &[a, c], 0.0).unwrap();
    let c = mk(&mut st, T::To(5., 2.5, [20., 7.5, 5.], [-1., 0., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let es = in_boxes(&st, a, Kind::Edge, &[[5. - 1e-6, 5. - 1e-6, -1e-6, 25. + 1e-6, 15. + 1e-6, 10. + 1e-6]]);
    assert_eq!(es.len(), 1);
    a = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Fillet(0.5), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, a).ok());
    let v = mass::props(&st, a).unwrap().volume;
    println!("fillet volume {:.9} (OCCT 12515.966990715)", v);
    assert!((v - 12515.966990715).abs() < 1e-6);
    let c = mk(&mut st, T::Cy(7.5, 30., [27.5, 7.5, 25.], [0., 0., -1.]));
    let r = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert_eq!(st.explore(r, Kind::Solid).len(), 2);
    let v = mass::props(&st, r).unwrap().volume;
    println!("volume {:.9} (OCCT 9723.622152633)", v);
    assert!((v - 9723.622152633).abs() < 1e-6);
}

/// Tracing a closed surface/surface section on a surface with large steps could pass the
/// seed with neither end of a step near it and go round again (57 times: a branch over
/// the same curve, its "crossings" with the real one then cut the section into pieces
/// that matched no existing edge). Closure now tests the step, not its end; a branch
/// lying on one already kept is dropped. A torus touching the faces of a box (CSG seed 2,
/// part 120): intersecting it with the same box twice is the same shape (before: the
/// second time NotClosed). OCCT 6126.312118671, three solids.
#[test]
fn common_with_the_same_box_twice_around_a_torus() {
    let mut st = Store::new();
    let mut a = mk(&mut st, T::Bx(22.5, 30., 15., [0.; 3]));
    let c = mk(&mut st, T::To(7.5, 2.5, [17.5, 2.5, 7.5], [0., -1., 0.]));
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let mut vs = Vec::new();
    for _ in 0..2 {
        let c = mk(&mut st, T::Bx(17.5, 27.5, 17.5, [2.5, -2.5, -2.5]));
        a = boolean(&mut st, Op::Common, &[a, c], 0.0).unwrap();
        assert!(nano_kernel::valid::check(&st, a).ok());
        assert_eq!(st.explore(a, Kind::Solid).len(), 3);
        vs.push(mass::props(&st, a).unwrap().volume);
    }
    println!("volumes {:?} (OCCT 6126.312118671)", vs);
    for v in vs {
        assert!((v - 6126.312118671).abs() < 1e-6);
    }
}

/// Shells whose inner body changes topology: a rib thinner than twice the wall (it
/// becomes solid; its side faces' offsets pass each other) and a boss hanging over the
/// edge of the part. The offset that keeps the topology refuses; the wall is then built
/// from its definition (the solid's points within t of its other faces: the faces'
/// inward slabs and tubes about the concave edges cut from the solid). OCCT for the rib:
/// 2771.598815781 (t 1, its result invalid) and 1438.233037278 (t 0.5); for the boss
/// OCCT returns the solid unshelled (a Monte Carlo check against the definition: no
/// disagreement in 30000 points).
#[test]
fn shells_whose_inner_body_changes_topology() {
    let bottom = |st: &Store, s: S| in_boxes(st, s, Kind::Face, &[[-10., -10., -0.01, 50., 40., 0.01]]);
    for (t, want) in [(1.0, 2771.598815781), (0.5, 1438.233037278)] {
        let mut st = Store::new();
        let a = mk(&mut st, T::Bx(40., 30., 10., [0.; 3]));
        let b = mk(&mut st, T::Bx(30., 2., 6., [5., 14., 10.]));
        let s = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
        let fs = bottom(&st, s);
        let r = nano_kernel::offset::hollow(&mut st, s, &fs, t, nano_kernel::offset::Join::Arc).unwrap();
        assert!(nano_kernel::valid::check(&st, r).ok());
        let v = mass::props(&st, r).unwrap().volume;
        println!("rib t {} volume {:.9} (OCCT {})", t, v, want);
        assert!((v - want).abs() < 1e-6 * want);
    }
    let mut st = Store::new();
    let a = mk(&mut st, T::Bx(40., 30., 10., [0.; 3]));
    let b = mk(&mut st, T::Cy(5., 8., [2., 15., 10.], [0., 0., 1.]));
    let s = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let fs = bottom(&st, s);
    let r = nano_kernel::offset::hollow(&mut st, s, &fs, 1.0, nano_kernel::offset::Join::Arc).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    println!("overhanging boss volume {:.9}", v);
    assert!((v - 2679.7154).abs() < 1e-3);
}

/// A face narrower than the wall vanishes from the inner body: a box clipped by a sphere
/// whose corner patch is 0.18 deep, shelled 0.5 (blend seed 22 part 2; before:
/// SelfIntersect). The patch's edges are carried past each other: their ends merge where
/// the remaining faces' offsets meet and the patch is dropped. OCCT 923.259154114.
#[test]
fn shell_where_a_corner_patch_vanishes() {
    let mut st = Store::new();
    let a = mk(&mut st, T::Bx(25., 17.5, 17.5, [0.; 3]));
    let b = mk(&mut st, T::Sp(17.5, [12.5, 10., 10.]));
    let s = boolean(&mut st, Op::Common, &[a, b], 0.0).unwrap();
    let fs = in_boxes(&st, s, Kind::Face, &[[-1., -1., -0.01, 26., 18.5, 0.01]]);
    let r = nano_kernel::offset::hollow(&mut st, s, &fs, 0.5, nano_kernel::offset::Join::Arc).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    println!("volume {:.9} (OCCT 923.259154114)", v);
    assert!((v - 923.259154114).abs() < 1e-5);
}

/// Curves leaving a loop node are ordered where they part by more than their
/// tolerances (exits from a disc around the node grown until they do), not by angle
/// windows: a sphere fused over a box corner already cut by a torus and a cylinder, then
/// drilled (CSG seed 1, part 114; before: NotClosed). OCCT 37449.67.
#[test]
fn loop_walk_orders_curves_where_they_part() {
    let mut st = Store::new();
    let mut a = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 35., 32.5, 32.5).unwrap();
    let t = torus(&mut st, fr([32.5, 20., 22.5], [-1., 0., 0.]), 5., 2.5).unwrap();
    a = boolean(&mut st, Op::Cut, &[a, t], 0.0).unwrap();
    let c = cylinder(&mut st, fr([35., 25., -12.5], [0., 0., 1.]), 5., 50.).unwrap();
    a = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    let s = sphere(&mut st, fr([15., 5., 32.5], [0., 0., 1.]), 10.).unwrap();
    a = boolean(&mut st, Op::Fuse, &[a, s], 0.0).unwrap();
    let c = cylinder(&mut st, fr([12.5, 15., 25.], [0., -1., 0.]), 2.5, 35.).unwrap();
    let r = boolean(&mut st, Op::Cut, &[a, c], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    println!("volume {:.9}", v);
    assert!((v - 37449.674745796).abs() < 1e-5);
}

/// Point-to-conic projection is exact (roots of the foot-point quartic), however thin
/// the ellipse: checked against a dense search refined by golden section, on whole
/// ellipses and arcs, points inside, outside, near the ends and off the plane.
#[test]
fn ellipse_projection_is_exact() {
    use nano_kernel::geom::Geo;
    let mut g = Geo::default();
    let mut seed = 12345u64;
    let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); (seed >> 11) as f64 / (1u64 << 53) as f64 };
    for &(a, b) in &[(5.0, 5.0), (10.0, 3.0), (100.0, 0.5), (2000.0, 1.0), (700.0, 0.01)] {
        let c = g.conic(fr([1., 2., 3.], unit([0.3, -0.4, 1.0], 1e-12).unwrap()), a, b).unwrap();
        for k in 0..40 {
            let (t0, t1) = if k % 2 == 0 { (0.0, TAU) } else { let s = rnd() * TAU; (s, s + 0.2 + rnd() * 5.0) };
            let ang = rnd() * TAU;
            let rr = [0.0, 0.5, 0.99, 1.0, 1.5, 3.0][k % 6];
            let e = nano_kernel::eval::curve(&g, c, ang);
            let o = nano_kernel::eval::curve(&g, c, ang + PI);
            let q = add(madd(o.p, sub(e.p, o.p), 0.5 + 0.5 * rr), [rnd() - 0.5, rnd() - 0.5, rnd() - 0.5]);
            let (t, d) = nano_kernel::eval::project_curve(&g, c, t0, t1, q);
            assert!(t >= t0 - 1e-12 && t <= t1 + 1e-12);
            let f = |t: f64| dist(nano_kernel::eval::curve(&g, c, t).p, q);
            // dense samples; every sampled local minimum refined by golden section
            let n = 100_000;
            let h = (t1 - t0) / n as f64;
            let ds: Vec<f64> = (0..=n).map(|i| f(t0 + h * i as f64)).collect();
            let mut best = ds[0].min(ds[n]);
            for i in 1..n {
                if ds[i] <= ds[i - 1] && ds[i] <= ds[i + 1] {
                    let (mut lo, mut hi) = (t0 + h * (i - 1) as f64, t0 + h * (i + 1) as f64);
                    for _ in 0..100 {
                        let (m1, m2) = (lo + 0.382 * (hi - lo), hi - 0.382 * (hi - lo));
                        if f(m1) < f(m2) { hi = m2 } else { lo = m1 }
                    }
                    best = best.min(f(0.5 * (lo + hi)));
                }
            }
            assert!((d - f(t)).abs() < 1e-12 * a.max(b));
            assert!(d <= best + 1e-9 * a.max(b), "a {a} b {b} k {k}: {d} vs {best}");
        }
    }
}

fn prism(st: &mut Store, pts: &[V3], v: V3) -> S {
    let w = polygon(st, pts, true).unwrap();
    let f = planar_face(st, &[w]).unwrap();
    extrude(st, f, v).unwrap()
}

fn in_boxes(st: &Store, s: S, kind: Kind, bxs: &[[f64; 6]]) -> Vec<S> {
    st.explore(s, kind).into_iter().filter(|x| { let b = mass::bbox(st, *x).unwrap(); bxs.iter().any(|bx| (0..3).all(|k| b[k] >= bx[k] && b[k + 3] <= bx[k + 3])) }).collect()
}

fn vol_area(st: &Store, r: S, v: f64, a: f64) {
    assert!(nano_kernel::valid::check(st, r).ok());
    let m = mass::props(st, r).unwrap();
    println!("volume {:.9} area {:.6}", m.volume, m.area);
    assert!((m.volume - v).abs() < 1e-7 * v, "volume {} want {}", m.volume, v);
    assert!((m.area - a).abs() < 1e-6 * a, "area {} want {}", m.area, a);
}

/// Concave fillets meeting at oblique pocket corners (walls slanted against the floor,
/// acute and obtuse angles): the corner piece is the cone of points whose nearest ball
/// centre is the corner ball's, within the pocket, less that ball; the edge fills start on
/// the planes through its centre normal to each edge; slanted fills that reach the top
/// face end on its plane. Volumes and areas are OCCT's (corner battery k2, k5).
#[test]
fn oblique_pocket_corners() {
    let q = [[8., 8.], [20., 8.], [23., 20.], [11., 20.]];
    let t = [[6., 6.], [24., 9.], [10., 22.]];
    let cases: [(&[[f64; 2]], f64, V3, Vec<[f64; 6]>, f64, f64, f64); 2] = [
        (&q, 10.0, [2., 1.5, 15.], { let mut b = vec![[6., 6., 9.9, 24., 21., 10.1]]; b.extend(q.iter().map(|p| [p[0] - 0.5, p[1] - 0.5, 9.9, p[0] + 2.0, p[1] + 1.6, 20.1])); b }, 1.0, 16579.799098546, 4649.257155),
        (&t, 8.0, [1.5, -1., 18.], { let mut b = vec![[5., 5., 7.9, 25., 23., 8.1]]; b.extend(t.iter().map(|p| [p[0] - 0.4, p[1] - 1.07, 7.9, p[0] + 1.4, p[1] + 0.4, 20.1])); b }, 1.0, 16379.874563041, 4774.756989),
    ];
    for (pts, z, v, bxs, r, vol, area) in cases {
        let mut st = Store::new();
        let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 30., 30., 20.).unwrap();
        let p3: Vec<V3> = pts.iter().map(|p| [p[0], p[1], z]).collect();
        let pk = prism(&mut st, &p3, v);
        let a = boolean(&mut st, Op::Cut, &[b, pk], 0.0).unwrap();
        let es = in_boxes(&st, a, Kind::Edge, &bxs);
        let res = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Fillet(r), &[]).unwrap();
        vol_area(&st, res, vol, area);
    }
}

/// Concave fillets at the base of oblique and drafted bosses: past an outside corner the
/// material lies under both extended fillets (each fill is extended and cut by the region
/// in front of the other edge's faces over its fillet), at inside corners under either.
/// Volumes and areas are OCCT's (corner battery k6, k7, k8).
#[test]
fn oblique_and_drafted_boss_bases() {
    let cases: [(Vec<[f64; 2]>, V3, f64, f64, f64); 3] = [
        (vec![[8., 8.], [20., 8.], [23., 20.], [11., 20.]], [0., 0., 8.], 1.5, 5676.867732701, 2759.844422),
        (vec![[7., 6.], [22., 9.], [19., 21.], [9., 17.]], [1.0, 0.8, 8.], 1.0, 5675.309756550, 2777.725005),
        (vec![[6., 6.], [24., 6.], [24., 12.], [13., 14.], [12., 24.], [6., 24.]], [0., 0., 8.], 1.0, 6099.239091793, 2924.692281),
    ];
    for (pts, v, r, vol, area) in cases {
        let mut st = Store::new();
        let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 30., 30., 5.).unwrap();
        let p3: Vec<V3> = pts.iter().map(|p| [p[0], p[1], 5.0]).collect();
        let bs = prism(&mut st, &p3, v);
        let a = boolean(&mut st, Op::Fuse, &[b, bs], 0.0).unwrap();
        let es = in_boxes(&st, a, Kind::Edge, &[[5., 5., 4.9, 25., 25., 5.1]]);
        let res = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Fillet(r), &[]).unwrap();
        vol_area(&st, res, vol, area);
    }
}

/// Hollow of a block with an oblique pocket in its floor: the arc joins at the pocket's
/// corners are the concave corner pieces (OCCT 3507.535213390; corner battery k4).
#[test]
fn hollow_with_oblique_pocket_corners() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 30., 30., 20.).unwrap();
    let pk = prism(&mut st, &[[8., 8., -1.], [20., 8., -1.], [23., 20., -1.], [11., 20., -1.]], [0., 0., 9.]);
    let a = boolean(&mut st, Op::Cut, &[b, pk], 0.0).unwrap();
    let top = in_boxes(&st, a, Kind::Face, &[[-1., -1., 19.9, 31., 31., 20.1]]);
    let r = nano_kernel::offset::hollow(&mut st, a, &top, 1.0, nano_kernel::offset::Join::Arc).unwrap();
    vol_area(&st, r, 3507.535213390, 7134.023229);
}

/// A fillet wider than one of its faces (a strip) uses the strip up: the fillet's surface
/// runs out through the strip's far side (OCCT builds it too, rolling the ball on over the
/// strip's edge there, which takes a little less away). Closed form: the part of the fillet's
/// section within the strip's width, along the edge.
#[test]
fn fillet_overflowing_a_narrow_face() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 20., 20.).unwrap();
    let s = make_box(&mut st, fr([5., 4., 8.], [0., 0., 1.]), 20., 15.5, 5.).unwrap();
    let a = boolean(&mut st, Op::Cut, &[b, s], 0.0).unwrap();
    let v0 = mass::props(&st, a).unwrap().volume;
    // the slot's vertical rim edge 0.5 from the block's side
    let es = in_boxes(&st, a, Kind::Edge, &[[19.9, 19.4, 7.9, 20.1, 19.6, 13.1]]);
    assert_eq!(es.len(), 1);
    let area = |r: f64, w: f64| {
        let d = r - w;
        // int over x in [0, w] of r - sqrt(r^2 - (r - x)^2)
        let f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * (u / r).asin());
        r * w - (f(r) - f(d))
    };
    for (r, w) in [(1.5, 0.5), (0.4, 0.4)] {
        let x = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Fillet(r), &[]).unwrap();
        assert!(nano_kernel::valid::check(&st, x).ok());
        let v = mass::props(&st, x).unwrap().volume;
        println!("r {r}: removed {:.9} (closed form {:.9})", v0 - v, 5.0 * area(r, w));
        assert!((v0 - v - 5.0 * area(r, w)).abs() < 1e-9 * v0);
    }
}

/// A blend that reaches other geometry is refused: a radius-2 fillet on the outer
/// corner of a 0.5-thick wall would cut through the wall into the cavity (its tool's
/// section with the solid lies on the wall's inner faces). Before: built, a meaningless
/// solid (OCCT gives another). Within the wall's thickness it is built.
#[test]
fn blend_reaching_other_geometry_is_refused() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 20., 20., 10.).unwrap();
    let top = in_boxes(&st, b, Kind::Face, &[[-1., -1., 9.9, 21., 21., 10.1]]);
    let h = nano_kernel::offset::hollow(&mut st, b, &top, 0.5, nano_kernel::offset::Join::Intersection).unwrap();
    let e = in_boxes(&st, h, Kind::Edge, &[[-0.1, -0.1, -0.1, 0.1, 0.1, 10.1]]);
    assert_eq!(e.len(), 1);
    let err = nano_kernel::blend::blend(&mut st, h, &e, nano_kernel::blend::Blend::Fillet(2.0), &[]).unwrap_err();
    assert_eq!(err.code(), nano_kernel::err::Code::Unsupported);
    let r = nano_kernel::blend::blend(&mut st, h, &e, nano_kernel::blend::Blend::Fillet(0.3), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
}

/// Convex fillets and chamfers on a pocket's rim meet at its (reflex) corners along the
/// intersection of the extended surfaces: each tool goes on past the corner and is cut by
/// the material side of the other edge's blend. Square pocket, r 1: OCCT 16491.032445
/// (= 30x30x20 - 10x10x15 - (1 - pi/4) 40 - 4 (2 (5/6 - pi/4))). Drafted parallelogram
/// pocket, chamfer 0.8: the closed form (the frustum of the chamfer planes' hole sides
/// cut from the top) 16543.785110485; OCCT 16543.774947 is off by 6e-7.
#[test]
fn pocket_rim_blends_meet_at_reflex_corners() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 30., 30., 20.).unwrap();
    let p = make_box(&mut st, fr([10., 10., 5.], [0., 0., 1.]), 10., 10., 30.).unwrap();
    let a = boolean(&mut st, Op::Cut, &[b, p], 0.0).unwrap();
    let es = in_boxes(&st, a, Kind::Edge, &[[9., 9., 19.9, 21., 21., 20.1]]);
    let r = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
    let want = 18000.0 - 1500.0 - (1.0 - PI / 4.0) * 40.0 - 8.0 * (5.0 / 6.0 - PI / 4.0);
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - want).abs() < 1e-9 * want);

    let mut st = Store::new();
    let q = [[8., 8., 10.], [20., 8., 10.], [23., 20., 10.], [11., 20., 10.]];
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 30., 30., 20.).unwrap();
    let pk = prism(&mut st, &q, [2., 1.5, 15.]);
    let a = boolean(&mut st, Op::Cut, &[b, pk], 0.0).unwrap();
    let es = in_boxes(&st, a, Kind::Edge, &[[7., 7., 19.9, 26., 23., 20.1]]);
    let r = nano_kernel::blend::blend(&mut st, a, &es, nano_kernel::blend::Blend::Chamfer(0.8, 0.8), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    assert!((mass::props(&st, r).unwrap().volume - 16543.785110485).abs() < 1e-8);
}

/// A closed edge shared by two arguments (a full circle: both ends one vertex) is the
/// same piece in either direction; its direction relative to the registered piece comes
/// from the two curves' tangents (the ends and the midpoint cannot tell). A part fused
/// with its mirror image across a plane through a cylinder's axis: the caps' circles
/// coincide, run opposite ways (a mirror reverses them), and the mirrored cap's loop
/// came out wound backwards (before: Topology). Blend seed 24 part 84; OCCT 5611.037423.
#[test]
fn closed_shared_edges_keep_their_direction() {
    let mut st = Store::new();
    let b = make_box(&mut st, fr([0.; 3], [0., 0., 1.]), 27.5, 22.5, 12.5).unwrap();
    let c = cylinder(&mut st, fr([20., 0., 25.], [0., 0., -1.]), 2.5, 27.5).unwrap();
    let a = boolean(&mut st, Op::Fuse, &[b, c], 0.0).unwrap();
    let va = mass::props(&st, a).unwrap().volume;
    let m = nano_kernel::xform::shape(&mut st, a, &nano_kernel::xform::Tr::mirror([0.; 3], [0., 1., 0.])).unwrap();
    let r = boolean(&mut st, Op::Fuse, &[a, m], 0.0).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    // both bodies hold the whole cylinder (the boxes only touch at y = 0): the union is
    // both less the cylinder once
    let v = mass::props(&st, r).unwrap().volume;
    let want = 2.0 * va - PI * 2.5 * 2.5 * 27.5;
    println!("volume {:.9} want {:.9}", v, want);
    assert!((v - want).abs() < 1e-7 * want);
}

/// Debug: load NK (default /tmp/kr/t.nk), print each face that fails to mesh with its
/// surface and its boundary uses in uv.
#[test]
#[ignore]
fn debug_mesh_faces() {
    let path = std::env::var("NK").unwrap_or("/tmp/kr/t.nk".into());
    let bytes = std::fs::read(path).unwrap();
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &bytes).unwrap();
    for f in st.explore(s, nano_kernel::topo::Kind::Face) {
        if let Err(e) = nano_kernel::mesh::tessellate(&st, f, 0.005, 0.1) {
            println!("face {} {:?} surf {:?}", f.idx(), e, st.g.surfs[st.f[f.i()].s as usize]);
            for u in mass::uses(&st, f).unwrap() {
                let ed = st.e[u.e.i()];
                let n = 6;
                let pts: Vec<[f64; 2]> = (0..=n).map(|i| {
                    let t = u.t0 + (u.t1 - u.t0) * i as f64 / n as f64;
                    let q = nano_kernel::eval::curve2(&st.g, u.c2, t)[0];
                    [(q[0] * 1e4).round() / 1e4, (q[1] * 1e4).round() / 1e4]
                }).collect();
                println!("  w{} e{}{} v {:?} {:?}", u.wire, u.e.idx(), if u.e.rev() { "-" } else { "+" }, ed.v, pts);
            }
        }
    }
}

/// Debug: open mesh edges of a part (NK), with their faces and 3D ends.
#[test]
#[ignore]
fn debug_open_mesh_edges() {
    let bytes = std::fs::read(std::env::var("NK").unwrap_or("/tmp/kr/t.nk".into())).unwrap();
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &bytes).unwrap();
    let m = nano_kernel::mesh::tessellate(&st, s, std::env::var("DEFL").map(|x| x.parse().unwrap()).unwrap_or(0.005), std::env::var("ANG").map(|x| x.parse().unwrap()).unwrap_or(0.1)).unwrap();
    let mut es: std::collections::HashMap<(u32, u32), Vec<(usize, bool)>> = Default::default();
    let face_of = |t: usize| m.faces.iter().position(|f| t >= f[1] as usize && t < (f[1] + f[2]) as usize).unwrap();
    for (ti, t) in m.tri.chunks(3).enumerate() {
        for k in 0..3 {
            let (a, b) = (m.gid[t[k] as usize], m.gid[t[(k + 1) % 3] as usize]);
            es.entry((a.min(b), a.max(b))).or_default().push((face_of(ti), a < b));
        }
    }
    let p = |g: u32| { let i = m.gid.iter().position(|&x| x == g).unwrap(); [m.pos[3 * i], m.pos[3 * i + 1], m.pos[3 * i + 2]] };
    if let Ok(fi) = std::env::var("FACE") {
        let f = nano_kernel::topo::S(m.faces[fi.parse::<usize>().unwrap()][0]);
        println!("face {} surf {:?}", f.idx(), st.g.surfs[st.f[f.i()].s as usize]);
        for u in mass::uses(&st, f).unwrap() {
            let ed = st.e[u.e.i()];
            let pts: Vec<[f64; 2]> = (0..=4).map(|i| { let t = u.t0 + (u.t1 - u.t0) * i as f64 / 4.0; let q = nano_kernel::eval::curve2(&st.g, u.c2, t)[0]; [(q[0] * 1e4).round() / 1e4, (q[1] * 1e4).round() / 1e4] }).collect();
            println!("  w{} e{}{} c {} v {:?} {:?}", u.wire, u.e.idx(), if u.e.rev() { "-" } else { "+" }, ed.c, ed.v, pts);
        }
    }
    for (k, v) in &es {
        if v.len() != 2 || v[0].1 == v[1].1 {
            println!("{:?} {:?} {:?} -> {:?}", k, v, p(k.0), p(k.1));
        }
    }
}

/// Timing: the benchmark's model A (an extruded 998-point star) tessellated at 0.1.
#[test]
#[ignore]
fn time_mesh_model_a() {
    let mut st = Store::new();
    let pts: Vec<V3> = (0..998).map(|i| { let a = 2.0 * core::f64::consts::PI * i as f64 / 998.0; let r = if i % 2 == 1 { 30.0 } else { 50.0 }; [r * a.cos(), r * a.sin(), 0.0] }).collect();
    let s = prism(&mut st, &pts, [0., 0., 10.]);
    let mut t = Vec::new();
    for _ in 0..15 {
        let a = std::time::Instant::now();
        let m = nano_kernel::mesh::tessellate(&st, s, 0.1, 0.5).unwrap();
        t.push(a.elapsed().as_secs_f64() * 1e3);
        assert!(m.tri.len() > 0);
    }
    t.sort_by(|a, b| a.partial_cmp(b).unwrap());
    println!("model A tessellate median {:.3} ms", t[7]);
}

/// Debug: a Boolean between two saved shapes (A, B: .nk files; OP cut/fuse/common), with
/// the failed face's surface and half-edges (feature "debug").
#[cfg(feature = "debug")]
#[test]
#[ignore]
fn debug_boolean_files() {
    let mut st = Store::new();
    let a = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("A").unwrap_or("/tmp/kr/a.nk".into())).unwrap()).unwrap();
    let b = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("B").unwrap_or("/tmp/kr/b.nk".into())).unwrap()).unwrap();
    let op = match std::env::var("OP").unwrap_or("cut".into()).as_str() { "fuse" => Op::Fuse, "common" => Op::Common, _ => Op::Cut };
    let res = boolean(&mut st, op, &[a, b], 0.0);
    match res {
        Ok(r) => {
            println!("ok valid {} volume {:.9}", nano_kernel::valid::check(&st, r).ok(), mass::props(&st, r).unwrap().volume);
            println!("report {:?}", nano_kernel::valid::check(&st, r));
            #[allow(static_mut_refs)]
            for &(v, src) in unsafe { nano_kernel::boolean::VSRC.iter() } {
                println!("  vsrc v{} src {} p {:?}", v, src, st.v[v as usize].p);
            }
            let mut uses: std::collections::HashMap<u32, Vec<(u32, bool)>> = Default::default();
            for f in mass::face_uses(&st, r) {
                for u in mass::uses(&st, f).unwrap() {
                    uses.entry(u.e.idx()).or_default().push((f.idx(), u.e.rev() ^ f.rev()));
                }
            }
            for (e, us) in &uses {
                if us.len() != 2 || us[0].1 == us[1].1 {
                    let ed = st.e[*e as usize];
                    println!("  edge {} uses {:?} curve {:?} t {:?} {:?} -> {:?}", e, us, st.g.curves.get(ed.c as usize).map(|c| format!("{:?}", c).chars().take(60).collect::<String>()), ed.t, st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
                    for &(fi, _) in us {
                        let f = S::new(Kind::Face, fi);
                        println!("     face {} {:?}", fi, st.g.surfs[st.f[f.i()].s as usize]);
                    }
                }
            }
        }
        Err(e) => {
            println!("error {:?}", e);
            let f = S(e.entity());
            if f.kind() == Kind::Face {
                println!("face {} surf {:?}", f.idx(), st.g.surfs[st.f[f.i()].s as usize]);
            }
            #[allow(static_mut_refs)]
            for h in unsafe { nano_kernel::boolean::DEBUG.iter() } {
                println!("  half e{}{} v{}->v{} uv {:?} -> {:?} t {:?}", h.0 & 0x0fffffff, if h.0 & 0x10000000 != 0 { "-" } else { "+" }, h.1, h.2, h.3, h.4, h.5);
            }
        }
    }
}

/// Debug: faces of a saved shape (NK) whose loops jump in (u, v) between consecutive uses.
#[test]
#[ignore]
fn debug_uv_loop_jumps() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap_or("/tmp/kr/a.nk".into())).unwrap()).unwrap();
    for f in mass::face_uses(&st, s) {
        let us = mass::uses(&st, f).unwrap();
        for (i, u) in us.iter().enumerate() {
            let nx = us.iter().skip(i + 1).find(|x| x.wire == u.wire).or_else(|| us.iter().find(|x| x.wire == u.wire)).unwrap();
            let a = nano_kernel::eval::curve2(&st.g, u.c2, u.t1)[0];
            let b = nano_kernel::eval::curve2(&st.g, nx.c2, nx.t0)[0];
            let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
            if d > 1e-6 {
                println!("face {} {:?}: e{} end {:?} -> e{} start {:?} jump {:.4}", f.idx(), st.g.surfs[st.f[f.i()].s as usize], u.e.idx(), a, nx.e.idx(), b, d);
            }
        }
    }
}

/// Debug: fillet (R) the edges of a saved shape (NK) inside a box (BOX x0,y0,z0,x1,y1,z1),
/// then report uv jumps in the result's loops.
#[test]
#[ignore]
fn debug_fillet_file() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap_or("/tmp/kr/a.nk".into())).unwrap()).unwrap();
    let b: Vec<f64> = std::env::var("BOX").unwrap().split(',').map(|x| x.parse().unwrap()).collect();
    let r: f64 = std::env::var("R").unwrap().parse().unwrap();
    let mut es = in_boxes(&st, s, Kind::Edge, &[[b[0] - 1e-6, b[1] - 1e-6, b[2] - 1e-6, b[3] + 1e-6, b[4] + 1e-6, b[5] + 1e-6]]);
    // EDGES: edge indices instead of the box
    if let Ok(list) = std::env::var("EDGES") {
        let want: Vec<u32> = list.split(',').map(|x| x.parse().unwrap()).collect();
        es = st.explore(s, Kind::Edge).into_iter().filter(|e| want.contains(&e.idx())).collect();
    }
    println!("edges {}", es.len());
    let out = nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(r), &[]).unwrap();
    println!("valid {} volume {:.9}", nano_kernel::valid::check(&st, out).ok(), mass::props(&st, out).unwrap().volume);
    println!("report {:?}", nano_kernel::valid::check(&st, out));
    for f in mass::face_uses(&st, out) {
        let us = mass::uses(&st, f).unwrap();
        for (i, u) in us.iter().enumerate() {
            let nx = us.iter().skip(i + 1).find(|x| x.wire == u.wire).or_else(|| us.iter().find(|x| x.wire == u.wire)).unwrap();
            let a = nano_kernel::eval::curve2(&st.g, u.c2, u.t1)[0];
            let c = nano_kernel::eval::curve2(&st.g, nx.c2, nx.t0)[0];
            let d = ((a[0] - c[0]).powi(2) + (a[1] - c[1]).powi(2)).sqrt();
            if d > 1e-6 {
                println!("face {} {:?}: e{} end {:?} -> e{} start {:?} jump {:.4}", f.idx(), st.g.surfs[st.f[f.i()].s as usize], u.e.idx(), a, nx.e.idx(), c, d);
            }
        }
    }
}

/// Debug: the loops of face FACE (entity index) of a saved shape (NK) in (u, v).
#[test]
#[ignore]
fn debug_face_loops() {
    let mut st = Store::new();
    let sh = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    let kind = std::env::var("SURF").unwrap_or("Torus".into());
    for f in mass::face_uses(&st, sh) {
    let sd = format!("{:?}", st.g.surfs[st.f[f.i()].s as usize]);
    if !sd.starts_with(&kind) { continue; }
    println!("face {} {} check {:?}", f.idx(), sd, nano_kernel::valid::check(&st, f).first);
    for u in mass::uses(&st, f).unwrap() {
        let a = nano_kernel::eval::curve2(&st.g, u.c2, u.t0)[0];
        let b = nano_kernel::eval::curve2(&st.g, u.c2, u.t1)[0];
        let m = nano_kernel::eval::curve2(&st.g, u.c2, 0.5 * (u.t0 + u.t1))[0];
        println!("  w{} e{}{} {:?} -> {:?} mid {:?}", u.wire, u.e.idx(), if u.e.rev() { "-" } else { "+" }, a, b, m);
    }
    }
}

/// Debug: hollow a saved shape (NK), opening the faces inside BOX, thickness T.
#[test]
#[ignore]
fn debug_hollow_file() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    // BOX: one or more boxes x0,y0,z0,x1,y1,z1 separated by ';'
    let boxes: Vec<[f64; 6]> = std::env::var("BOX").unwrap().split(';').map(|bx| {
        let b: Vec<f64> = bx.split(',').map(|x| x.parse().unwrap()).collect();
        [b[0] - 1e-6, b[1] - 1e-6, b[2] - 1e-6, b[3] + 1e-6, b[4] + 1e-6, b[5] + 1e-6]
    }).collect();
    let t: f64 = std::env::var("T").unwrap().parse().unwrap();
    let fs = in_boxes(&st, s, Kind::Face, &boxes);
    println!("faces {} valid in {}", fs.len(), nano_kernel::valid::check(&st, s).ok());
    let join = if std::env::var("JOIN").map_or(false, |x| x == "int") { nano_kernel::offset::Join::Intersection } else { nano_kernel::offset::Join::Arc };
    let res = nano_kernel::offset::hollow(&mut st, s, &fs, t, join);
    #[cfg(feature = "debug")]
    {
        let inner = S(unsafe { nano_kernel::offset::LAST_INNER });
        if inner.0 != 0 {
            println!("inner valid {} {:?}", nano_kernel::valid::check(&st, inner).ok(), nano_kernel::valid::check(&st, inner));
            for f in mass::face_uses(&st, inner) {
                let fs = st.f[f.i()].s;
                for u in mass::uses(&st, f).unwrap_or_default() {
                    let ed = st.e[u.e.i()];
                    if ed.c == u32::MAX { continue; }
                    let mut m: f64 = 0.0;
                    for k in 0..=8 { let t = u.t0 + (u.t1 - u.t0) * k as f64 / 8.0; let q = nano_kernel::eval::curve2(&st.g, u.c2, t)[0]; m = m.max(nano_kernel::math::dist(nano_kernel::eval::surf(&st.g, fs, q[0], q[1]).p, nano_kernel::eval::curve(&st.g, ed.c, t).p)); }
                    if m > 1e-4 { println!("  bad pc e{} on f{} {:.3e} surf {} curve {} t {:?}", u.e.idx(), f.idx(), m, format!("{:?}", st.g.surfs[fs as usize]).chars().take(40).collect::<String>(), format!("{:?}", st.g.curves[ed.c as usize]).chars().take(40).collect::<String>(), ed.t); }
                }
            }
            std::fs::write("/tmp/kr/inner.nk", nano_kernel::serial::write(&st, inner).unwrap()).ok();
            std::fs::write("/tmp/kr/outer.nk", nano_kernel::serial::write(&st, s).unwrap()).ok();
        }
    }
    match res {
        Ok(r) => println!("ok valid {} volume {:.9}", nano_kernel::valid::check(&st, r).ok(), mass::props(&st, r).unwrap().volume),
        Err(e) => {
            println!("error {:?}", e);
            #[cfg(feature = "debug")]
            #[allow(static_mut_refs)]
            for h in unsafe { nano_kernel::boolean::DEBUG.iter() } {
                println!("  half e{}{} v{}->v{} uv {:?} -> {:?} t {:?}", h.0 & 0x0fffffff, if h.0 & 0x10000000 != 0 { "-" } else { "+" }, h.1, h.2, h.3, h.4, h.5);
            }
        }
    }
}

/// Debug: offset a saved shape (NK) by D; then cut it from the shape (as hollow does).
#[test]
#[ignore]
fn debug_offset_file() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    let d: f64 = std::env::var("D").unwrap().parse().unwrap();
    match nano_kernel::offset::offset(&mut st, s, d, nano_kernel::offset::Join::Arc) {
        Ok(o) => {
            println!("offset valid {} volume {:.9} faces {}", nano_kernel::valid::check(&st, o).ok(), mass::props(&st, o).unwrap().volume, st.explore(o, Kind::Face).len());
            match boolean(&mut st, Op::Cut, &[s, o], 0.0) {
                Ok(r) => println!("cut valid {} volume {:.9}", nano_kernel::valid::check(&st, r).ok(), mass::props(&st, r).unwrap().volume),
                Err(e) => println!("cut error {:?}", e),
            }
        }
        Err(e) => println!("offset error {:?}", e),
    }
}

/// Debug: an edge (EDGE index) of a saved shape (NK): its curve, ends and the faces using it.
#[test]
#[ignore]
fn debug_edge_info() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    let ei: u32 = std::env::var("EDGE").unwrap().parse().unwrap();
    println!("edges in shape: {:?}", st.explore(s, Kind::Edge).iter().map(|e| e.idx()).max());
    let ed = st.e[ei as usize];
    println!("edge {} curve {:?} t {:?} v {:?} {:?} -> {:?}", ei, st.g.curves.get(ed.c as usize), ed.t, ed.v, st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
    for f in mass::face_uses(&st, s) {
        if st.explore(f, Kind::Edge).iter().any(|e| e.idx() == ei) {
            println!("  face {} {:?}", f.idx(), st.g.surfs[st.f[f.i()].s as usize]);
        }
    }
}

/// Debug: ray hits of the classifier for point P against a saved shape (NK).
#[test]
#[ignore]
fn debug_classify_rays() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    let p: Vec<f64> = std::env::var("P").unwrap().split(',').map(|x| x.parse().unwrap()).collect();
    let p = [p[0], p[1], p[2]];
    let tol = st.tol.lin;
    println!("classify {}", nano_kernel::boolean::classify(&st, s, p, tol).unwrap());
    let d = nano_kernel::math::unit([0.5773, 0.5774, 0.5775], 1e-300).unwrap();
    for f in mass::face_uses(&st, s) {
        let fi = nano_kernel::boolean::finfo(&st, f, 0, tol).unwrap();
        if std::env::var("LOOPS").is_ok() && format!("{:?}", st.g.surfs[fi.s as usize]).starts_with("Sphere") {
            println!("face {} uvb {:?} per {:?}", f.idx(), fi.uvb, fi.per);
            let q = [-1.1902254525731646f64, -1.0864500136717037f64];
            for k in -3i32..=3 {
                println!("  copy {} w {}", k, mass::winding_uv(&fi.loops, [q[0] + k as f64 * fi.per[0], q[1]]));
            }
            for l in &fi.loops {
                let a: f64 = (0..l.len()).map(|i| { let (p, q) = (l[i], l[(i + 1) % l.len()]); p[0] * q[1] - q[0] * p[1] }).sum::<f64>() * 0.5;
                let step = (l.len() / 60).max(1);
                let pts: Vec<String> = l.iter().step_by(step).map(|p| format!("({:.2},{:.2})", p[0], p[1])).collect();
                println!("  pts {}", pts.join(" "));
                println!("  loop n {} area {:.4} u [{:.3},{:.3}] v [{:.3},{:.3}] first {:?}", l.len(), a, l.iter().map(|p| p[0]).fold(f64::MAX, f64::min), l.iter().map(|p| p[0]).fold(f64::MIN, f64::max), l.iter().map(|p| p[1]).fold(f64::MAX, f64::min), l.iter().map(|p| p[1]).fold(f64::MIN, f64::max), l[0]);
            }
        }
        for h in nano_kernel::isect::line_surf(&st.g, p, d, 0.0, 200.0, fi.s, tol * 0.1) {
            println!("  face {} {:?} t {:.6} p {:?} uv {:?} tangent {} in_face {}", f.idx(), format!("{:?}", st.g.surfs[fi.s as usize]).chars().take(40).collect::<String>(), h.t, h.p, h.uv, h.tangent, nano_kernel::boolean::in_face(&st, &fi, h.uv, h.p, tol * 10.0));
        }
    }
}

/// Debug: fillet (R) the edges between a sphere face and other faces of a saved shape (NK).
#[test]
#[ignore]
fn debug_fillet_sphere_edges() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    let r: f64 = std::env::var("R").unwrap().parse().unwrap();
    let mut es = Vec::new();
    for f in mass::face_uses(&st, s) {
        if format!("{:?}", st.g.surfs[st.f[f.i()].s as usize]).starts_with("Sphere") {
            for e in st.explore(f, Kind::Edge) {
                if st.e[e.i()].c != u32::MAX && !es.iter().any(|x: &S| x.idx() == e.idx()) {
                    es.push(e.fwd());
                }
            }
        }
    }
    println!("edges {}", es.len());
    if let Ok(o) = std::env::var("ONLY") {
        let i: usize = o.parse().unwrap();
        let e = es[i];
        let ed = st.e[e.i()];
        println!("edge {} {:?} -> {:?} curve {}", e.idx(), st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p, format!("{:?}", st.g.curves[ed.c as usize]).chars().take(50).collect::<String>());
        es = vec![e];
    }
    match nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(r), &[]) {
        Ok(o) => println!("ok valid {} volume {:.6}", nano_kernel::valid::check(&st, o).ok(), mass::props(&st, o).unwrap().volume),
        Err(e) => println!("error {:?}", e),
    }
}

/// Experiment: hollow as the solid's points within t of its other faces (union of the
/// faces' inward slabs, then common with the solid). PART rib | sph.
#[test]
#[ignore]
fn exp_hollow_slabs() {
    let mut st = Store::new();
    let part = std::env::var("PART").unwrap_or("rib".into());
    let t: f64 = std::env::var("T").unwrap_or("1".into()).parse().unwrap();
    let s = if part == "rib" {
        let a = mk(&mut st, T::Bx(40., 30., 10., [0.; 3]));
        let b = mk(&mut st, T::Bx(30., 2., 6., [5., 14., 10.]));
        boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap()
    } else {
        nano_kernel::serial::read(&mut st, &std::fs::read("/tmp/kr/h133.nk").unwrap()).unwrap()
    };
    let t0 = std::time::Instant::now();
    let mut slabs = Vec::new();
    for f in mass::face_uses(&st, s) {
        let b = mass::bbox(&st, f).unwrap();
        if b[5] < 0.01 {
            continue; // the opened bottom
        }
        match nano_kernel::offset::thicken(&mut st, f, -t) {
            Ok(x) => slabs.push(x),
            Err(e) => { println!("thicken error {:?} on {:?}", e, st.g.surfs[st.f[f.i()].s as usize]); return; }
        }
    }
    println!("slabs {}", slabs.len());
    let mut cav = s;
    for (i, sl) in slabs.iter().enumerate() {
        match boolean(&mut st, Op::Cut, &[cav, *sl], 0.0) {
            Ok(c) => cav = c,
            Err(e) => {
                println!("cut {} error {:?}", i, e);
                std::fs::write("/tmp/kr/a.nk", nano_kernel::serial::write(&st, cav).unwrap()).ok();
                std::fs::write("/tmp/kr/b.nk", nano_kernel::serial::write(&st, *sl).unwrap()).ok();
                for f in mass::face_uses(&st, *sl) { println!("  slab face {:?}", format!("{:?}", st.g.surfs[st.f[f.i()].s as usize]).chars().take(70).collect::<String>()); }
                return;
            }
        }
    }
    match boolean(&mut st, Op::Cut, &[s, cav], 0.0) {
        Ok(r) => println!("ok valid {} volume {:.6} ({} ms)", nano_kernel::valid::check(&st, r).ok(), mass::props(&st, r).unwrap().volume, t0.elapsed().as_millis()),
        Err(e) => println!("common error {:?}", e),
    }
}

/// An L bracket (two boxes fused: the front face stays in coplanar pieces) with the
/// inner concave edge and the convex front edges filleted (everyday part e33). The
/// selected front-left edge goes on straight up the upright as another edge whose faces
/// are on the same planes as its own: the tangent chain grows into it (as OCCT's does),
/// and faces continuing an edge's own faces are not walls at its end (before:
/// Unsupported; then 12 more volume than OCCT, the chain stopping at z 5).
/// OCCT 9700.150057 (its corner blends approximated: 1.8e-5).
#[test]
fn fillet_chain_across_coplanar_faces() {
    let mut st = Store::new();
    let a = mk(&mut st, T::Bx(40., 30., 5., [0.; 3]));
    let b = mk(&mut st, T::Bx(5., 30., 30., [0.; 3]));
    let s = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let es = in_boxes(&st, s, Kind::Edge, &[[4.9, -0.1, 4.9, 5.1, 30.1, 5.1], [4.9, -0.1, 4.9, 5.1, 0.1, 30.1], [-0.1, -0.1, -0.1, 40.1, 0.1, 5.1]]);
    let r = nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(1.5), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    println!("volume {:.9} (OCCT 9700.150057)", v);
    assert!((v - 9700.150057).abs() < 2e-5 * v);
}

/// Timing: the realistic battery's knob (a revolved profile, eight grooves, a bore).
#[test]
#[ignore]
fn time_knob() {
    let mut st = Store::new();
    let prof = [[0., 0., 0.], [20., 0., 0.], [20., 0., 6.], [16., 0., 14.], [6., 0., 16.], [6., 0., 26.], [0., 0., 26.]];
    let w = polygon(&mut st, &prof, true).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let k = revolve(&mut st, f, [0.; 3], [0., 0., 1.], 2.0 * core::f64::consts::PI).unwrap();
    let t0 = std::time::Instant::now();
    let mut tools = vec![k];
    for i in 0..8 {
        let a = i as f64 * core::f64::consts::PI / 4.0;
        tools.push(cylinder(&mut st, fr([21. * a.cos(), 21. * a.sin(), -1.], [0., 0., 1.]), 2.5, 10.).unwrap());
    }
    let r = boolean(&mut st, Op::Cut, &tools, 0.0).unwrap();
    let t1 = t0.elapsed().as_secs_f64() * 1e3;
    let c = cylinder(&mut st, fr([0., 0., 16.], [0., 0., 1.]), 3., 12.).unwrap();
    let t2 = std::time::Instant::now();
    let r = boolean(&mut st, Op::Cut, &[r, c], 0.0).unwrap();
    let tb = t2.elapsed().as_secs_f64() * 1e3;
    let tm = std::time::Instant::now();
    let m = nano_kernel::mesh::tessellate(&st, r, 0.1, 0.5).unwrap();
    println!("mesh {:.1} ms, {} triangles", tm.elapsed().as_secs_f64() * 1e3, m.tri.len() / 3);
    let t3 = std::time::Instant::now();
    let v = mass::props(&st, r).unwrap().volume;
    println!("grooves {:.1} ms, bore {:.1} ms, mass {:.1} ms, volume {:.4}", t1, tb, t3.elapsed().as_secs_f64() * 1e3, v);
    for f in mass::face_uses(&st, r) {
        let t = std::time::Instant::now();
        let a = mass::props(&st, f).unwrap().area;
        let ms = t.elapsed().as_secs_f64() * 1e3;
        if ms > 5.0 {
            println!("  face {} {} area {:.4} {:.1} ms", f.idx(), format!("{:?}", st.g.surfs[st.f[f.i()].s as usize]).chars().take(50).collect::<String>(), a, ms);
            for u in mass::uses(&st, f).unwrap() {
                let ed = st.e[u.e.i()];
                let c3 = if ed.c == u32::MAX { String::new() } else { match st.g.curves[ed.c as usize] { nano_kernel::geom::Curve::Nurbs(h) => format!("3D nurbs n {}", h.n[0]), ref c => format!("{:?}", c).chars().take(12).collect() } };
                let c2 = match st.g.curves2[u.c2 as usize] { nano_kernel::geom::Curve2::Nurbs(h) => format!("2D nurbs n {}", h.n[0]), ref c => format!("{:?}", c).chars().take(12).collect() };
                println!("    e{} {} | {}", u.e.idx(), c3, c2);
            }
        }
    }
}


/// Two equal holes crossing: their intersection is two ellipses crossing where the walls
/// are tangent (pinches). The fillets along the four arcs narrow to those points; with a
/// rim of each hole in the selection too (sectioned edges apart from the free-form ones,
/// done after them).
#[test]
fn fillet_equal_cross_holes_with_rims() {
    let mut st = Store::new();
    let b = mk(&mut st, T::Bx(40., 40., 40., [0.; 3]));
    let h1 = mk(&mut st, T::Cy(6., 50., [20., 20., -5.], [0., 0., 1.]));
    let h2 = mk(&mut st, T::Cy(6., 50., [-5., 20., 20.], [1., 0., 0.]));
    let s = boolean(&mut st, Op::Cut, &[b, h1, h2], 0.0).unwrap();
    for (boxes, occt) in [
        (vec![[13., 13., 13., 27., 27., 27.]], 56097.775619687),
        (vec![[13., 13., 13., 27., 27., 27.], [13.9, 13.9, 39.9, 26.1, 26.1, 40.1], [-0.1, 13.9, 13.9, 0.1, 26.1, 26.1]], 56080.992651702),
    ] {
        let es = in_boxes(&st, s, Kind::Edge, &boxes);
        let r = nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(1.0), &[]).unwrap();
        assert!(nano_kernel::valid::check(&st, r).ok());
        let v = mass::props(&st, r).unwrap().volume;
        println!("volume {:.9} (OCCT {occt})", v);
        assert!((v - occt).abs() < 2e-5 * v);
    }
}

/// Chamfer of every edge of a hexagonal prism: at each corner (two edges square to each
/// other, one at 120 degrees) the three chamfers end on the triangle through their rails'
/// meeting points in the three faces, so the solid is the half-spaces' intersection less
/// 12 tetrahedra (closed form). OCCT ends each chamfer square to its edge and closes the
/// corner with a four-sided patch instead (15434.2109: a convention, not an error).
#[test]
fn chamfer_hex_prism_corners() {
    let mut st = Store::new();
    let pts: Vec<V3> = (0..6).map(|i| { let a = i as f64 * core::f64::consts::PI / 3.0; [20. * a.cos(), 20. * a.sin(), 0.] }).collect();
    let w = polygon(&mut st, &pts, true).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let p = extrude(&mut st, f, [0., 0., 15.]).unwrap();
    let es = in_boxes(&st, p, Kind::Edge, &[[-21., -18., -1., 21., 18., 16.]]);
    let r = nano_kernel::blend::blend(&mut st, p, &es, nano_kernel::blend::Blend::Chamfer(1., 1.), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    assert_eq!(st.counts(r)[3], 38);
    println!("volume {:.9} (closed form 15435.259627641)", v);
    assert!((v - 15435.259627641).abs() < 1e-9 * v);
}

/// Every edge of a rib on a plate rounded in one go (OCCT fails): at the rib's ends a
/// convex vertical edge meets the concave base edge (the third edge, the plate's front,
/// untreated). The convex edges go first; the base fillet then follows the rounded corner
/// (a torus quarter) and ends where that corner runs tangentially into the front face,
/// trimmed by it. Reference: OCCT's volume after the convex fillets (15121.140463617)
/// plus the fills in closed form: straight 37 (2.25 - 2.25 pi / 4) per side, and per
/// corner the fill's profile swept about the corner's axis as far as the front plane,
/// int rho asin(1.5 / rho) h(rho) over [1.5, 3] (0.883148053627).
#[test]
fn fillet_every_rib_edge() {
    let mut st = Store::new();
    let a = mk(&mut st, T::Bx(60., 40., 5., [0.; 3]));
    let b = mk(&mut st, T::Bx(4., 40., 20., [28., 0., 5.]));
    let s = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let es = in_boxes(&st, s, Kind::Edge, &[[27.9, -0.1, 4.9, 32.1, 40.1, 25.1]]);
    let r = nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(1.5), &[]).unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    let pi = core::f64::consts::PI;
    let want = 15121.140463617 + 2.0 * (37.0 * (2.25 - 2.25 * pi / 4.0) + 2.0 * 0.883148053627);
    println!("volume {:.9} (reference {:.9})", v, want);
    assert!((v - want).abs() < 1e-9 * v);
}

/// Timing: every edge of a box filleted (blends battery b01).
#[test]
#[ignore]
fn time_box_fillet() {
    let mut st = Store::new();
    let b = mk(&mut st, T::Bx(40., 30., 20., [0.; 3]));
    let es = in_boxes(&st, b, Kind::Edge, &[[-1., -1., -1., 41., 31., 21.]]);
    let t0 = std::time::Instant::now();
    let r = nano_kernel::blend::blend(&mut st, b, &es, nano_kernel::blend::Blend::Fillet(3.0), &[]).unwrap();
    println!("fillet {:.1} ms, volume {:.9}", t0.elapsed().as_secs_f64() * 1e3, mass::props(&st, r).unwrap().volume);
}

#[test]
#[ignore]
fn debug_list_edges() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    for e in st.explore(s, Kind::Edge) {
        let ed = st.e[e.i()];
        if ed.c == u32::MAX { println!("e{} degenerate", e.idx()); continue; }
        let (a, b) = (st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
        println!("e{} v{:?} {:?} -> {:?} {}", e.idx(), ed.v, a, b, format!("{:?}", st.g.curves[ed.c as usize]).chars().take(60).collect::<String>());
    }
}

/// Largest angle between the two faces' normals along each smooth-ish edge (NK file).
#[test]
#[ignore]
fn debug_edge_kinks() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    for f in mass::face_uses(&st, s) {
        for u in mass::uses(&st, f).unwrap() {
            // the other face through this edge
            for g in mass::face_uses(&st, s) {
                if g.idx() <= f.idx() { continue; }
                let Some(u2) = mass::uses(&st, g).unwrap().into_iter().find(|x| x.e.idx() == u.e.idx()) else { continue };
                let mut m: f64 = 0.0;
                for k in 0..=40 {
                    let t = u.t0 + (u.t1 - u.t0) * k as f64 / 40.0;
                    let n = |ff: S, uu: &mass::Use| { let q = nano_kernel::eval::curve2(&st.g, uu.c2, t)[0]; let e = nano_kernel::eval::surf(&st.g, st.f[ff.i()].s, q[0], q[1]); nano_kernel::math::unit(nano_kernel::math::cross(e.su, e.sv), 0.0).unwrap() };
                    let (a, b) = (n(f, &u), n(g, &u2));
                    let c = nano_kernel::math::len(nano_kernel::math::cross(a, b));
                    if c < 0.1 { m = m.max(c); }
                }
                if m > 0.0 { println!("e{} faces {} {} max |n1 x n2| {:.3e}", u.e.idx(), f.idx(), g.idx(), m); }
            }
        }
    }
}

/// A pipe tee: two tubes fused, the joint rounded, then shelled open at its three ends.
/// The offset of the round meets the offsets of the tubes along its (nearly exact)
/// tangency: carried along the normal, not intersected.
#[test]
fn shell_of_a_rounded_pipe_tee() {
    let mut st = Store::new();
    let a = mk(&mut st, T::Cy(10., 80., [0.; 3], [1., 0., 0.]));
    let b = mk(&mut st, T::Cy(8., 30., [40., 0., 0.], [0., 0., 1.]));
    let s = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let es = in_boxes(&st, s, Kind::Edge, &[[29., -11., -1., 51., 11., 12.]]);
    let f = nano_kernel::blend::blend(&mut st, s, &es, nano_kernel::blend::Blend::Fillet(2.0), &[]).unwrap();
    let open = in_boxes(&st, f, Kind::Face, &[[-0.1, -11., -11., 0.1, 11., 11.], [79.9, -11., -11., 80.1, 11., 11.], [31., -9., 29.9, 49., 9., 30.1]]);
    assert_eq!(open.len(), 3);
    let r = nano_kernel::offset::hollow(&mut st, f, &open, 1.5, nano_kernel::offset::Join::Arc);
    #[cfg(feature = "debug")]
    {
        let inner = S(unsafe { nano_kernel::offset::LAST_INNER });
        println!("inner {:?} {:?}", inner.0, nano_kernel::valid::check(&st, inner));
        std::fs::write("/tmp/kr/tee_inner.nk", nano_kernel::serial::write(&st, inner).unwrap()).ok();
        std::fs::write("/tmp/kr/tee_f.nk", nano_kernel::serial::write(&st, f).unwrap()).ok();
        println!("{:?}", r.map(|_| ()));
        return;
    }
    let r = r.unwrap();
    assert!(nano_kernel::valid::check(&st, r).ok());
    let v = mass::props(&st, r).unwrap().volume;
    // OCCT (MakeFillet then MakeThickSolid): 8199.786141827, its blend a B-spline
    // approximation as ours is
    println!("volume {v:.9} (OCCT 8199.786141827)");
    assert!((v - 8199.786141827).abs() < 1e-5 * v);
}

#[test]
#[ignore]
fn debug_face_normals_out() {
    let mut st = Store::new();
    let s = nano_kernel::serial::read(&mut st, &std::fs::read(std::env::var("NK").unwrap()).unwrap()).unwrap();
    for f in mass::face_uses(&st, s) {
        let fs = st.f[f.i()].s;
        let us = mass::uses(&st, f).unwrap();
        // a point inside the face: middle of the first use's pcurve, nudged
        let u = us[0];
        let q = nano_kernel::eval::curve2(&st.g, u.c2, 0.5 * (u.t0 + u.t1))[0];
        let e = nano_kernel::eval::surf(&st.g, fs, q[0], q[1]);
        let mut n = nano_kernel::math::unit(nano_kernel::math::cross(e.su, e.sv), 0.0).unwrap();
        if f.rev() { n = nano_kernel::math::scale(n, -1.0); }
        let out = nano_kernel::boolean::classify(&st, s, nano_kernel::math::madd(e.p, n, 0.01), 1e-7);
        let inn = nano_kernel::boolean::classify(&st, s, nano_kernel::math::madd(e.p, n, -0.01), 1e-7);
        println!("f{} rev {} surf {} out-side {:?} in-side {:?}", f.idx(), f.rev(), format!("{:?}", st.g.surfs[fs as usize]).chars().take(30).collect::<String>(), out, inn);
    }
}

#[test]
#[ignore]
fn debug_step_pcurves() {
    let mut st = Store::new();
    let s = nano_kernel::step::read::import(&mut st, &std::fs::read(std::env::var("STP").unwrap()).unwrap()).unwrap();
    println!("{:?}", nano_kernel::valid::check(&st, s));
    for f in mass::face_uses(&st, s) {
        let fs = st.f[f.i()].s;
        for u in mass::uses(&st, f).unwrap_or_default() {
            let ed = st.e[u.e.i()];
            if ed.c == u32::MAX { continue; }
            let mut m: f64 = 0.0;
            for k in 0..=64 { let t = u.t0 + (u.t1 - u.t0) * k as f64 / 64.0; let q = nano_kernel::eval::curve2(&st.g, u.c2, t)[0]; m = m.max(nano_kernel::math::dist(nano_kernel::eval::surf(&st.g, fs, q[0], q[1]).p, nano_kernel::eval::curve(&st.g, ed.c, t).p)); }
            if m > st.tol.eff(ed.tol) + st.tol.eff(st.f[f.i()].tol) { println!("  e{} on f{} gap {:.3e} edge tol {:.3e} surf {} curve {}", u.e.idx(), f.idx(), m, ed.tol, format!("{:?}", st.g.surfs[fs as usize]).chars().take(40).collect::<String>(), format!("{:?}", st.g.curves[ed.c as usize]).chars().take(40).collect::<String>()); }
        }
    }
}
