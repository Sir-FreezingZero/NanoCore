//! Milestone 2: primitives, extrude, revolve, mass properties and bounding boxes,
//! compared with OCCT reference values and analytic formulas.
mod common;
use common::*;
use nano_kernel::build::*;
use nano_kernel::lineage::H;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};

fn props(st: &Store, s: S) -> (mass::Mass, [f64; 6]) {
    (mass::props(st, s).unwrap(), mass::bbox(st, s).unwrap())
}

fn valid(st: &Store, s: S) {
    let r = st.check(s);
    assert!(r.ok(), "check failed {:?}", r);
    assert!(st.watertight(s));
}

fn counts_match(st: &Store, s: S, r: &Ref) {
    let c = st.counts(s);
    let want = [r.num("vertices") as u32, r.num("edges") as u32, r.num("faces") as u32];
    assert_eq!([c[0], c[1], c[3]], want, "V E F vs OCCT");
}

#[test]
fn primitives_match_occt() {
    let mut st = Store::new();
    let f = Frame::WORLD;
    let cases: Vec<(&str, S)> = vec![
        ("box", make_box(&mut st, f, 10.0, 20.0, 30.0).unwrap()),
        ("cylinder", cylinder(&mut st, f, 5.0, 12.0).unwrap()),
        ("cone", cone(&mut st, f, 6.0, 2.0, 10.0).unwrap()),
        ("sphere", sphere(&mut st, f, 7.0).unwrap()),
        ("torus", torus(&mut st, f, 10.0, 2.0).unwrap()),
    ];
    let mut worst: f64 = 0.0;
    for (name, s) in cases {
        valid(&st, s);
        let r = Ref::load(&format!("synthetic/{}.step", name));
        counts_match(&st, s, &r);
        let e = st.euler(s);
        assert_eq!(e.genus, Some(if name == "torus" { 1 } else { 0 }), "{} {:?}", name, e);
        let (m, b) = props(&st, s);
        worst = worst.max(compare(name, &m, &b, &r, 1e-9));
    }
    println!("primitives: worst relative difference to OCCT {:.2e}", worst);
    assert!(worst < 1e-9);
}

#[test]
fn analytic_values() {
    let mut st = Store::new();
    let f = Frame::new([3.0, -2.0, 1.0], [1.0, 1.0, 1.0], Some([1.0, -1.0, 0.0])).unwrap();
    // pointed cone (apex on axis -> degenerate edge), r=4 h=9: V = pi r^2 h / 3
    let c = cone(&mut st, f, 4.0, 0.0, 9.0).unwrap();
    valid(&st, c);
    assert_eq!(st.counts(c)[..4], [2, 3, 2, 2]);
    let m = mass::props(&st, c).unwrap();
    let v = PI * 16.0 * 9.0 / 3.0;
    let a = PI * 4.0 * (4.0 + (16.0f64 + 81.0).sqrt()) ;
    println!("pointed cone vol {} ({}) area {} ({})", m.volume, v, m.area, a);
    assert!(rel(m.volume, v) < 1e-12 && rel(m.area, a) < 1e-12);
    // centroid at h/4 along the axis from the base
    assert!(dist(m.center, f.to_world([0.0, 0.0, 9.0 / 4.0])) < 1e-12);
    // inverted cone (r1 = 0)
    let c2 = cone(&mut st, f, 0.0, 4.0, 9.0).unwrap();
    valid(&st, c2);
    assert!(rel(mass::props(&st, c2).unwrap().volume, v) < 1e-12);
    // sphere in a tilted frame: inertia 2/5 m r^2 on the diagonal
    let s = sphere(&mut st, f, 2.5).unwrap();
    let m = mass::props(&st, s).unwrap();
    let vol = 4.0 / 3.0 * PI * 2.5f64.powi(3);
    assert!(rel(m.volume, vol) < 1e-13 && dist(m.center, f.o) < 1e-12);
    for i in 0..3 {
        assert!(rel(m.inertia[i][i], 0.4 * vol * 6.25) < 1e-12);
    }
    let b = mass::bbox(&st, s).unwrap();
    for k in 0..3 {
        assert!((b[k] - (f.o[k] - 2.5)).abs() < 1e-12 && (b[k + 3] - (f.o[k] + 2.5)).abs() < 1e-12, "{:?}", b);
    }
}

#[test]
fn star_extrusion_matches_occt() {
    let mut st = Store::new();
    let pts: Vec<V3> = (0..24).map(|i| {
        let r = if i % 2 == 0 { 10.0 } else { 4.0 };
        let a = i as f64 * PI / 12.0;
        [a.cos() * r, a.sin() * r, 0.0]
    }).collect();
    let w = polygon(&mut st, &pts, true).unwrap();
    let face = planar_face(&mut st, &[w]).unwrap();
    let s = extrude(&mut st, face, [0.0, 0.0, 5.0]).unwrap();
    valid(&st, s);
    let r = Ref::load("synthetic/star_extrude.step");
    counts_match(&st, s, &r);
    let (m, b) = props(&st, s);
    assert!(compare("star_extrude", &m, &b, &r, 1e-9) < 1e-9);
}

#[test]
fn extrude_variants() {
    let mut st = Store::new();
    // slot: two lines + two semicircular arcs, extruded obliquely
    let v: Vec<S> = [[0.0, -1.0, 0.0], [4.0, -1.0, 0.0], [4.0, 1.0, 0.0], [0.0, 1.0, 0.0]].iter().map(|p| st.vertex(*p, 0.0).unwrap()).collect();
    let l1 = line_edge(&mut st, v[0], v[1]).unwrap();
    let a1 = arc3(&mut st, v[1], [5.0, 0.0, 0.0], v[2]).unwrap();
    let l2 = line_edge(&mut st, v[2], v[3]).unwrap();
    let a2 = arc3(&mut st, v[3], [-1.0, 0.0, 0.0], v[0]).unwrap();
    let w = st.wire(&[l1, a1, l2, a2]).unwrap();
    // a square hole inside
    let hole = polygon(&mut st, &[[1.0, -0.5, 0.0], [1.0, 0.5, 0.0], [2.0, 0.5, 0.0], [2.0, -0.5, 0.0]], true).unwrap();
    let face = planar_face(&mut st, &[w, hole]).unwrap();
    let area = 8.0 + PI - 1.0;
    let fm = mass::props(&st, face).unwrap();
    assert!(rel(fm.area, area) < 1e-13, "face area {}", fm.area);
    // perpendicular: arcs become cylinders
    let s = extrude(&mut st, face, [0.0, 0.0, 3.0]).unwrap();
    valid(&st, s);
    let m = mass::props(&st, s).unwrap();
    assert!(rel(m.volume, area * 3.0) < 1e-12, "{}", m.volume);
    assert!(matches!(st.g.surfs[st.f[st.explore(s, Kind::Face)[3].i()].s as usize], nano_kernel::geom::Surf::Cyl { .. }));
    assert_eq!(st.euler(s).genus, Some(1));
    // oblique: arcs become surfaces of extrusion; volume = area * normal height
    let s2 = extrude(&mut st, face, [1.0, 2.0, 3.0]).unwrap();
    valid(&st, s2);
    let m2 = mass::props(&st, s2).unwrap();
    println!("slot with hole: straight vol {} oblique vol {} expected {}", m.volume, m2.volume, area * 3.0);
    assert!(rel(m2.volume, area * 3.0) < 1e-10);
    // downward extrusion is oriented outward too
    let s3 = extrude(&mut st, face, [0.0, 0.0, -2.0]).unwrap();
    valid(&st, s3);
    assert!(rel(mass::props(&st, s3).unwrap().volume, area * 2.0) < 1e-12);
    // profile parallel to the direction is rejected
    assert!(extrude(&mut st, face, [1.0, 0.0, 0.0]).is_err());
}

#[test]
fn revolve_variants() {
    let mut st = Store::new();
    // rectangle 2x3 at distance 5 from the z axis in the xz plane
    let rect = polygon(&mut st, &[[5.0, 0.0, 0.0], [7.0, 0.0, 0.0], [7.0, 0.0, 3.0], [5.0, 0.0, 3.0]], true).unwrap();
    let face = planar_face(&mut st, &[rect]).unwrap();
    // Pappus: V = A * 2 pi R * (angle / 2 pi), R = 6
    for ang in [TAU, PI / 2.0, 3.0, 5.5] {
        let s = revolve(&mut st, face, [0.0; 3], [0.0, 0.0, 1.0], ang).unwrap();
        valid(&st, s);
        let m = mass::props(&st, s).unwrap();
        let want = 6.0 * 6.0 * ang;
        println!("revolved rectangle angle {:.4}: vol {} (Pappus {}) faces {}", ang, m.volume, want, st.counts(s)[3]);
        assert!(rel(m.volume, want) < 1e-12);
        assert_eq!(st.euler(s).genus, Some(if ang == TAU { 1 } else { 0 }));
    }
    // half disk touching the axis, revolved 120 degrees: sphere wedge, poles shared
    let n = st.vertex([0.0, 0.0, 2.0], 0.0).unwrap();
    let so = st.vertex([0.0, 0.0, -2.0], 0.0).unwrap();
    let arc = arc3(&mut st, so, [2.0, 0.0, 0.0], n).unwrap();
    let ax = line_edge(&mut st, n, so).unwrap();
    let w = st.wire(&[arc, ax]).unwrap();
    let hd = planar_face(&mut st, &[w]).unwrap();
    let s = revolve(&mut st, hd, [0.0; 3], [0.0, 0.0, 1.0], TAU / 3.0).unwrap();
    valid(&st, s);
    let m = mass::props(&st, s).unwrap();
    assert!(rel(m.volume, 4.0 / 3.0 * PI * 8.0 / 3.0) < 1e-12, "{}", m.volume);
    // profile with a hole, full turn: a solid with an inner void shell
    let outer = polygon(&mut st, &[[2.0, 0.0, 0.0], [8.0, 0.0, 0.0], [8.0, 0.0, 6.0], [2.0, 0.0, 6.0]], true).unwrap();
    let inner = polygon(&mut st, &[[4.0, 0.0, 2.0], [6.0, 0.0, 2.0], [6.0, 0.0, 4.0], [4.0, 0.0, 4.0]], true).unwrap();
    let hf = planar_face(&mut st, &[outer, inner]).unwrap();
    let s = revolve(&mut st, hf, [0.0; 3], [0.0, 0.0, 1.0], TAU).unwrap();
    valid(&st, s);
    assert_eq!(st.counts(s)[4], 2, "outer shell + void");
    let m = mass::props(&st, s).unwrap();
    let want = 36.0 * TAU * 5.0 - 4.0 * TAU * 5.0;
    assert!(rel(m.volume, want) < 1e-12, "{} {}", m.volume, want);
    // a NURBS profile edge gives a surface of revolution
    let p0 = st.vertex([1.0, 0.0, 0.0], 0.0).unwrap();
    let p1 = st.vertex([1.0, 0.0, 4.0], 0.0).unwrap();
    let c = st.g.bezier_curve(&[[1.0, 0.0, 0.0], [3.0, 0.0, 1.0], [0.5, 0.0, 3.0], [1.0, 0.0, 4.0]], None).unwrap();
    let sp = st.edge(c, 0.0, 1.0, p0, p1, 0.0).unwrap();
    let a0 = st.vertex([0.0, 0.0, 0.0], 0.0).unwrap();
    let a1 = st.vertex([0.0, 0.0, 4.0], 0.0).unwrap();
    let ws = [line_edge(&mut st, a0, p0).unwrap(), sp, line_edge(&mut st, p1, a1).unwrap(), line_edge(&mut st, a1, a0).unwrap()];
    let w = st.wire(&ws).unwrap();
    let pf = planar_face(&mut st, &[w]).unwrap();
    let s = revolve(&mut st, pf, [0.0; 3], [0.0, 0.0, 1.0], TAU).unwrap();
    valid(&st, s);
    // volume of revolution by Pappus on the profile area/centroid computed independently
    let pm = mass::props(&st, pf).unwrap();
    let m = mass::props(&st, s).unwrap();
    let want = pm.area * TAU * pm.area_center[0];
    println!("bezier revolve vol {} pappus {}", m.volume, want);
    assert!(rel(m.volume, want) < 1e-9);
    // axis not in the profile plane / profile crossing the axis are rejected
    assert!(revolve(&mut st, face, [0.0; 3], [0.0, 1.0, 0.0], 1.0).is_err());
    assert!(revolve(&mut st, face, [6.0, 0.0, 0.0], [0.0, 0.0, 1.0], 1.0).is_err());
}

#[test]
fn sweep_lineage_and_sharing() {
    let mut st = Store::new();
    let w = polygon(&mut st, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]], true).unwrap();
    let face = planar_face(&mut st, &[w]).unwrap();
    let before = st.hash();
    let s = extrude(&mut st, face, [0.0, 0.0, 2.0]).unwrap();
    let op = st.ops.len() as u32 - 1;
    // the profile face is the bottom cap (shared entity, same tag)
    assert!(st.explore(s, Kind::Face).iter().any(|f| f.idx() == face.idx()));
    // each profile edge generated exactly one side face and one top edge
    for e in st.explore(face, Kind::Edge) {
        let g = st.generated(op, st.tag(e));
        assert_eq!(g.len(), 2, "edge generates side face + top edge");
    }
    for v in st.explore(face, Kind::Vertex) {
        assert_eq!(st.generated(op, st.tag(v)).len(), 2, "vertex generates top vertex + vertical edge");
    }
    assert_eq!(st.generated(op, st.tag(face)).len(), 1);
    // deterministic: same construction in a fresh store gives the same hash
    let mut st2 = Store::new();
    let w2 = polygon(&mut st2, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]], true).unwrap();
    let f2 = planar_face(&mut st2, &[w2]).unwrap();
    assert_eq!(st2.hash(), before);
    extrude(&mut st2, f2, [0.0, 0.0, 2.0]).unwrap();
    assert_eq!(st2.hash(), st.hash());
    let _ = H::Generated;
}

#[test]
fn geometric_validity() {
    let mut st = Store::new();
    let f = Frame::WORLD;
    let solids = [
        make_box(&mut st, f, 1.0, 2.0, 3.0).unwrap(),
        cylinder(&mut st, f, 1.0, 2.0).unwrap(),
        cone(&mut st, f, 2.0, 0.0, 3.0).unwrap(),
        sphere(&mut st, f, 2.0).unwrap(),
        torus(&mut st, f, 3.0, 1.0).unwrap(),
    ];
    for s in solids {
        let r = nano_kernel::valid::check(&st, s);
        assert!(r.ok(), "{:?}", r);
    }
    // vertex moved off its curve: detected
    let a = st.vertex([0.0; 3], 0.0).unwrap();
    let b = st.vertex([1.0, 0.001, 0.0], 0.0).unwrap();
    let c = st.g.line([0.0; 3], [1.0, 0.0, 0.0]).unwrap();
    let e = st.edge(c, 0.0, 1.0, a, b, 0.0).unwrap();
    let r = nano_kernel::valid::check(&st, e);
    assert_eq!(r.bad_vertices, 1);
    // wrong pcurve: detected
    let w = polygon(&mut st, &[[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]], true).unwrap();
    let pl = st.g.plane(Frame::WORLD).unwrap();
    let mut first = true;
    for e in st.kids(w).to_vec() {
        let c2 = if first { st.g.line2([0.0, 0.5], [1.0, 0.0]).unwrap() } else { 0 };
        first = false;
        if c2 != 0 {
            st.add_pcurve(e, pl, [c2, nano_kernel::err::NONE]).unwrap();
        } else {
            pcurve_plane(&mut st, e, pl).unwrap();
        }
    }
    let fc = st.face(pl, &[w], 0.0).unwrap();
    let r = nano_kernel::valid::check(&st, fc);
    println!("bad pcurve report {:?}", r);
    assert_eq!(r.bad_pcurves, 1);
    // clockwise outer loop: detected
    let w2 = polygon(&mut st, &[[0.0; 3], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]], true).unwrap();
    for e in st.kids(w2).to_vec() {
        pcurve_plane(&mut st, e, pl).unwrap();
    }
    let fc2 = st.face(pl, &[w2], 0.0).unwrap();
    assert_eq!(nano_kernel::valid::check(&st, fc2).bad_loops, 1);
}

#[test]
fn orientation_fixing() {
    // a box whose shell has three faces flipped and is turned inside out overall
    let mut st = Store::new();
    let b = make_box(&mut st, Frame::WORLD, 2.0, 3.0, 4.0).unwrap();
    let sh = st.kids(b)[0];
    let mut faces: Vec<S> = st.kids(sh).iter().map(|f| f.flip()).collect();
    for i in [0, 2, 5] {
        faces[i] = faces[i].flip();
    }
    let bad = st.shell(&faces).unwrap();
    let r = st.check(bad);
    println!("before fixing: {:?}", r);
    assert!(r.bad_orientation > 0);
    let fixed = oriented_shell(&mut st, &mut faces, false).unwrap();
    let so = st.solid(&[fixed]).unwrap();
    valid(&st, so);
    assert!(rel(mass::props(&st, so).unwrap().volume, 24.0) < 1e-13);
    // as a void the same faces give negative volume
    let mut f2 = faces.clone();
    let v = oriented_shell(&mut st, &mut f2, true).unwrap();
    assert!(mass::props(&st, v).unwrap().volume < 0.0);
}
