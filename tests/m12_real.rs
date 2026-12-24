//! What models from the wild brought to light (tools/real_models.py runs the models
//! themselves), each cause on a small shape of its own.
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::{mass, step, valid};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}

/// A disc of radius r in the plane z = 0, pushed along v.
fn slanted(st: &mut Store, r: f64, v: V3) -> S {
    let c = cylinder(st, at([0.0; 3]), r, 1.0).unwrap();
    let base = st.explore(c, Kind::Face).iter().copied().find(|f| mass::bbox(st, *f).unwrap()[5] < 1e-6).unwrap();
    extrude(st, base, v).unwrap()
}

/// A slanted cylinder's wall is an extrusion whose profile is not square to its direction:
/// cut across at any height, what is left has that share of the volume. (The line across the
/// wall was not found at some heights, and the whole came back as the part.)
#[test]
fn slanted_extrusion_cut() {
    let mut st = Store::new();
    let (r, h) = (15.2, 24.0);
    let s = slanted(&mut st, r, [0.0, h, h]);
    let whole = std::f64::consts::PI * r * r * h;
    assert!((mass::volume(&st, s).unwrap().abs() / whole - 1.0).abs() < 1e-9);
    for k in 1..20 {
        let z = h * k as f64 / 20.0 + 0.0137;
        let below = make_box(&mut st, at([-50.0, -50.0, -10.0]), 200.0, 200.0, z + 10.0).unwrap();
        for (op, share) in [(Op::Common, z / h), (Op::Cut, 1.0 - z / h)] {
            let part = boolean(&mut st, op, &[s, below], 0.0).unwrap();
            let got = mass::volume(&st, part).unwrap().abs() / whole;
            assert!((got - share).abs() < 1e-6, "{op:?} at {z}: {got} instead of {share}");
            assert!(valid::check(&st, part).ok());
        }
    }
}

/// An assembly in metres: its parts' places are in metres as well. (They were read as mm.)
#[test]
fn placements_in_the_files_unit() {
    let path = format!("{}/tests/models/external/pythonocc__as1-oc-214.stp", env!("CARGO_MANIFEST_DIR"));
    let mm = String::from_utf8_lossy(&std::fs::read(path).unwrap()).into_owned();
    let m = mm.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)").replace("SI_UNIT ( .MILLI., .METRE. )", "SI_UNIT($,.METRE.)");
    assert_ne!(mm, m);
    let boxes = |src: &str| {
        let mut st = Store::new();
        let s = step::read::import(&mut st, src.as_bytes()).unwrap();
        st.explore(s, Kind::Solid).iter().map(|x| mass::bbox(&st, *x).unwrap()).collect::<Vec<_>>()
    };
    let (a, b) = (boxes(&mm), boxes(&m));
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(&b) {
        for k in 0..6 {
            assert!((1000.0 * x[k] - y[k]).abs() < 1e-3, "{x:?} {y:?}");
        }
    }
}

/// A full circle touching a plane at the vertex it starts and ends at touches it there, not
/// half way round. (The two ends were taken for one touch, put between them.)
#[test]
fn touch_at_the_start_of_a_circle() {
    let mut st = Store::new();
    let c = st.g.conic(Frame { o: [0.0, 5.0, 0.0], x: [0.0, 1.0, 0.0], z: [0.0, 0.0, 1.0] }, 2.5, 2.5).unwrap();
    let s = st.g.plane(Frame { o: [0.0, 7.5, 0.0], x: [1.0, 0.0, 0.0], z: [0.0, 1.0, 0.0] }).unwrap();
    let hits = nano_kernel::isect::curve_surf(&st.g, c, 0.0, TAU, s, 1e-7).unwrap();
    assert!(!hits.is_empty());
    for h in hits {
        assert!((h.p[1] - 7.5).abs() < 1e-6, "{:?}", h.p);
    }
    // a hair further out it is crossed just before and just after its start: still one touch,
    // at the start itself
    let s = st.g.plane(Frame { o: [0.0, 7.5 - 1e-14, 0.0], x: [1.0, 0.0, 0.0], z: [0.0, 1.0, 0.0] }).unwrap();
    let hits = nano_kernel::isect::curve_surf(&st.g, c, 0.0, TAU, s, 1e-7).unwrap();
    assert!(hits.len() == 1 && hits[0].p[0].abs() < 1e-9, "{:?}", hits);
}

/// A B-spline without knots of its own, spaced as its entity's kind says.
#[test]
fn quasi_uniform_curves() {
    let mut st = Store::new();
    let q = [[0.0, 0.0, 0.0], [2.0, 3.0, 0.0], [5.0, 4.0, 0.0], [8.0, 3.0, 0.0], [9.0, 1.0, 0.0], [10.0, 0.0, 0.0]];
    let c = st.g.nurbs_curve(3, &q, None, &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]).unwrap();
    let (a, b) = (st.vertex(q[0], 0.0).unwrap(), st.vertex(q[5], 0.0).unwrap());
    let top = st.edge(c, 0.0, 3.0, a, b, 0.0).unwrap();
    let l = st.g.line([10.0, 0.0, 0.0], [-1.0, 0.0, 0.0]).unwrap();
    let back = st.edge(l, 0.0, 10.0, b, a, 0.0).unwrap();
    let w = st.wire(&[top, back]).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let s = extrude(&mut st, f, [0.0, 0.0, 4.0]).unwrap();
    let v = mass::volume(&st, s).unwrap();
    let text = String::from_utf8(step::write::export(&mut st, s, step::write::Schema::Ap214).unwrap()).unwrap();
    // the 3D curves' knots taken away
    let mut n = 0;
    let text: Vec<String> = text.lines().map(|line| match line.split_once("=B_SPLINE_CURVE_WITH_KNOTS('',3,") {
        Some((id, rest)) if rest.contains("(4,1,1,4)") => {
            n += 1;
            format!("{id}=QUASI_UNIFORM_CURVE('',3,{},.UNSPECIFIED.,.F.,.F.);", rest.split_once("),").unwrap().0.to_owned() + ")")
        }
        _ => line.to_owned(),
    }).collect();
    assert!(n >= 2, "{n}");
    let mut st = Store::new();
    let r = step::read::import(&mut st, text.join("\n").as_bytes()).unwrap();
    assert!((mass::volume(&st, r).unwrap() / v - 1.0).abs() < 1e-9 && valid::check(&st, r).ok());
}

/// One faulty face does not lose the others: it is left out and counted.
#[test]
fn faulty_face_left_out() {
    let mut st = Store::new();
    let a = make_box(&mut st, at([0.0; 3]), 1.0, 2.0, 3.0).unwrap();
    let text = String::from_utf8(step::write::export(&mut st, a, step::write::Schema::Ap214).unwrap()).unwrap();
    // (a cone of no angle is none)
    let plane = text.lines().find(|l| l.contains("=PLANE(")).unwrap();
    let axis = plane.split("'',").nth(1).unwrap().trim_end_matches(");");
    let broken = text.replace(plane, &format!("{}=CONICAL_SURFACE('',{axis},1.,0.);", plane.split('=').next().unwrap()));
    let mut st = Store::new();
    let (s, left_out) = step::read::import_counted(&mut st, broken.as_bytes()).unwrap();
    assert_eq!((left_out, st.explore(s, Kind::Face).len()), (1, 5));
    assert!(!valid::check(&st, s).ok());
}
