//! Milestone 3: STEP export round trips. Shapes built by the kernel and models imported
//! from the test set are exported (AP214 and AP203), read back, and compared. The
//! exported files and the kernel's values are left in target/step_out/ for the
//! independent check by OCCT (tools/occt_check_export.py).
mod common;
use common::rel;
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::step::write::{export, Schema};
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::{mass, step, valid};

fn out_dir() -> String {
    let d = format!("{}/target/step_out", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Export, re-import, compare. Returns (volume, area) of the original.
fn round_trip(st: &Store, s: S, name: &str, tol: f64, log: &mut Vec<String>) -> (f64, f64) {
    let m0 = mass::props(st, s).unwrap();
    let c0 = st.counts(s);
    for (schema, tag) in [(Schema::Ap214, "ap214"), (Schema::Ap203, "ap203")] {
        let t = std::time::Instant::now();
        let bytes = export(st, s, schema).unwrap();
        let ms = t.elapsed().as_secs_f64() * 1e3;
        let path = format!("{}/{}_{}.step", out_dir(), name, tag);
        std::fs::write(&path, &bytes).unwrap();
        let mut st2 = Store::new();
        let s2 = step::read::import(&mut st2, &bytes).unwrap_or_else(|e| panic!("{} {}: re-import failed {:?}", name, tag, e));
        let m1 = mass::props(&st2, s2).unwrap();
        let c1 = st2.counts(s2);
        let chk = valid::check(&st2, s2);
        let (ev, ea) = (rel(m1.volume, m0.volume), rel(m1.area, m0.area));
        println!(
            "{:28} {} {:>8} bytes export {:6.2} ms  F {}->{}  valid {}  vol rel {:.1e} area rel {:.1e}",
            name, tag, bytes.len(), ms, c0[3], c1[3], chk.ok(), ev, ea
        );
        assert!(chk.ok(), "{} {} re-imported invalid: {:?}", name, tag, chk);
        assert_eq!(c0[5], c1[5], "{} solids", name);
        assert_eq!(c0[3], c1[3], "{} faces", name);
        assert!(ev < tol && ea < tol, "{} {} vol {} area {}", name, tag, ev, ea);
    }
    log.push(format!("\"{}\": [{:.17e}, {:.17e}]", name, m0.volume, m0.area));
    (m0.volume, m0.area)
}

#[test]
fn kernel_shapes_round_trip() {
    let mut st = Store::new();
    let f = Frame::new([1.0, 2.0, 3.0], [0.2, 0.3, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
    let mut cases: Vec<(&str, S)> = vec![
        ("box", make_box(&mut st, f, 10.0, 20.0, 30.0).unwrap()),
        ("cylinder", cylinder(&mut st, f, 5.0, 12.0).unwrap()),
        ("cone", cone(&mut st, f, 6.0, 2.0, 10.0).unwrap()),
        ("pointed_cone", cone(&mut st, f, 6.0, 0.0, 10.0).unwrap()),
        ("sphere", sphere(&mut st, f, 7.0).unwrap()),
        ("torus", torus(&mut st, f, 10.0, 2.0).unwrap()),
    ];
    // slot with hole extruded obliquely (extrusion surfaces), Bezier revolve (surface of
    // revolution), sphere wedge (poles shared by caps), solid with a void
    let v: Vec<S> = [[0.0, -1.0, 0.0], [4.0, -1.0, 0.0], [4.0, 1.0, 0.0], [0.0, 1.0, 0.0]].iter().map(|p| st.vertex(*p, 0.0).unwrap()).collect();
    let es = [line_edge(&mut st, v[0], v[1]).unwrap(), arc3(&mut st, v[1], [5.0, 0.0, 0.0], v[2]).unwrap(), line_edge(&mut st, v[2], v[3]).unwrap(), arc3(&mut st, v[3], [-1.0, 0.0, 0.0], v[0]).unwrap()];
    let w = st.wire(&es).unwrap();
    let hole = polygon(&mut st, &[[1.0, -0.5, 0.0], [1.0, 0.5, 0.0], [2.0, 0.5, 0.0], [2.0, -0.5, 0.0]], true).unwrap();
    let face = planar_face(&mut st, &[w, hole]).unwrap();
    cases.push(("slot_oblique", extrude(&mut st, face, [1.0, 2.0, 3.0]).unwrap()));
    let p0 = st.vertex([1.0, 0.0, 0.0], 0.0).unwrap();
    let p1 = st.vertex([1.0, 0.0, 4.0], 0.0).unwrap();
    let c = st.g.bezier_curve(&[[1.0, 0.0, 0.0], [3.0, 0.0, 1.0], [0.5, 0.0, 3.0], [1.0, 0.0, 4.0]], Some(&[1.0, 2.0, 0.5, 1.0])).unwrap();
    let sp = st.edge(c, 0.0, 1.0, p0, p1, 0.0).unwrap();
    let a0 = st.vertex([0.0; 3], 0.0).unwrap();
    let a1 = st.vertex([0.0, 0.0, 4.0], 0.0).unwrap();
    let ws = [line_edge(&mut st, a0, p0).unwrap(), sp, line_edge(&mut st, p1, a1).unwrap(), line_edge(&mut st, a1, a0).unwrap()];
    let w = st.wire(&ws).unwrap();
    let pf = planar_face(&mut st, &[w]).unwrap();
    cases.push(("rational_vase", revolve(&mut st, pf, [0.0; 3], [0.0, 0.0, 1.0], TAU).unwrap()));
    cases.push(("vase_wedge", revolve(&mut st, pf, [0.0; 3], [0.0, 0.0, 1.0], 2.0).unwrap()));
    let outer = polygon(&mut st, &[[2.0, 0.0, 0.0], [8.0, 0.0, 0.0], [8.0, 0.0, 6.0], [2.0, 0.0, 6.0]], true).unwrap();
    let inner = polygon(&mut st, &[[4.0, 0.0, 2.0], [6.0, 0.0, 2.0], [6.0, 0.0, 4.0], [4.0, 0.0, 4.0]], true).unwrap();
    let hf = planar_face(&mut st, &[outer, inner]).unwrap();
    cases.push(("ring_with_void", revolve(&mut st, hf, [0.0; 3], [0.0, 0.0, 1.0], TAU).unwrap()));
    let (a, b) = (cases[0].1, cases[4].1);
    cases.push(("compound", st.compound(&[a, b]).unwrap()));
    let mut log = Vec::new();
    for (name, s) in cases {
        assert!(valid::check(&st, s).ok());
        round_trip(&st, s, name, 1e-9, &mut log);
    }
    std::fs::write(format!("{}/kernel_values.json", out_dir()), format!("{{{}}}", log.join(",\n"))).unwrap();
    // deterministic output
    let s = make_box(&mut st, Frame::WORLD, 1.0, 2.0, 3.0).unwrap();
    let a = export(&st, s, Schema::Ap214).unwrap();
    let b = export(&st, s, Schema::Ap214).unwrap();
    assert_eq!(a, b);
    let _ = Kind::Face;
}

#[test]
fn imported_models_round_trip() {
    let mut log = Vec::new();
    for m in ["synthetic/fillet_box.step", "synthetic/loft_square_circle.step", "synthetic/sweep_pipe.step", "synthetic/sphere_minus_box.step", "external/freecad__as1-ac-214.stp", "external/occt__screw.step", "external/trimesh__featuretype.STEP", "external/pythonocc__11752.stp"] {
        let Ok(src) = std::fs::read(format!("{}/tests/models/{}", env!("CARGO_MANIFEST_DIR"), m)) else { continue }; // (not in the public repository)
        let mut st = Store::new();
        let s = step::read::import(&mut st, &src).unwrap();
        let name = m.split('/').last().unwrap().split('.').next().unwrap();
        // geometry is written exactly; re-import recomputes pcurves, so allow the
        // interpolation accuracy of approximated pcurves
        round_trip(&st, s, name, 1e-7, &mut log);
    }
    std::fs::write(format!("{}/imported_values.json", out_dir()), format!("{{{}}}", log.join(",\n"))).unwrap();
}
