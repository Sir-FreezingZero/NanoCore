//! Robustness fixes found on the large real-world models (KR600 robot, RC buggy
//! suspension): single faces or small shells cut out of those files with
//! tools/step_extract.py. Each must import valid; where the exact area is known in
//! closed form it is checked too (OCCT's own values for these faces are off by 3e-6 ..
//! 3.7e-5).
use nano_kernel::{mass, step, topo::*, valid};
use std::f64::consts::PI;

fn import(name: &str) -> (Store, S) {
    let src = std::fs::read(format!("tests/models/regress/{name}")).unwrap();
    let mut st = Store::new();
    let s = step::read::import(&mut st, &src).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    (st, s)
}

/// The faces come from models without a licence and are not in the public repository.
fn here(name: &str) -> bool {
    let is = std::path::Path::new(&format!("tests/models/regress/{name}")).exists();
    if !is {
        println!("{name}: not here, skipped");
    }
    is
}

#[test]
fn regress_faces() {
    // sphere band between two caps: 4 pi R^2 - 2 (2 pi R h)
    let band = { let r: f64 = 3.4; let h = r - 2.48717370882117; 4.0 * PI * r * r - 4.0 * PI * r * h };
    // hemisphere bounded by a great circle through both poles, minus a cap
    let meridian = { let r: f64 = 86.0; let d = (73.130844114702f64.powi(2) + 15.54444077705f64.powi(2)).sqrt(); 2.0 * PI * r * r - 2.0 * PI * r * (r - d) };
    // outer half of a torus tube (R 4.5, r 0.5)
    let torus = 2.0 * PI * 0.5 * PI * 4.5 + 4.0 * PI * 0.25;
    let cases: [(&str, Option<f64>, &str); 11] = [
        ("kr600_sphere_meridian.step", Some(meridian), "edge through a pole split there"),
        ("rc_sphere_holes_only.step", Some(band), "only holes: natural outer boundary"),
        ("rc_sphere_cap_slant_seam.step", None, "cap seam slanted past the loop"),
        ("rc_cylinder_band_holes.step", None, "band seam clear of the holes (loops split)"),
        ("rc_torus_half.step", Some(torus), "band on the material side of a torus"),
        ("kr600_cusp.step", None, "tolerance-coincident cusp is not a crossing"),
        ("rc_thread.step", None, "helical B-spline: projection on the right turn"),
        ("kr600_cone_slit.step", None, "cap seam clear of a slit hole"),
        ("kr600_periodic_bspline_band.step", None, "unclamped closed B-spline seam"),
        ("kr600_band_split.step", None, "band vertices at different parameters"),
        ("rc_shared_seam.step", None, "seam also used by two other faces: private copy"),
    ];
    let mut bad = Vec::new();
    for (name, area, what) in cases {
        if !here(name) {
            continue;
        }
        let (st, s) = import(name);
        let r = valid::check(&st, s);
        let a = mass::props(&st, s).map(|m| m.area).unwrap_or(f64::NAN);
        let rel = area.map(|x| (a - x).abs() / x);
        println!("{name:36} valid {} area {a:.10}{} ({what})", r.ok(), rel.map_or(String::new(), |x| format!(" exact rel {x:.1e}")));
        if !r.ok() || rel.map_or(false, |x| x > 1e-8) {
            bad.push((name, r.first));
        }
    }
    assert!(bad.is_empty(), "{bad:?}");
    if !here("rc_thread.step") || !here("rc_shared_seam.step") {
        return;
    }
    // the thread face: its edges' pcurves stay on the surface (one turn off was 18 mm)
    let (st, s) = import("rc_thread.step");
    let worst = st.explore(s, Kind::Edge).iter().map(|e| st.e[e.i()].tol).fold(0.0, f64::max);
    println!("rc_thread.step worst edge tolerance {worst:.2e}");
    assert!(worst < 1e-2);
    // the shared seam: every edge of the three faces used at most twice
    let (st, s) = import("rc_shared_seam.step");
    let mut uses = std::collections::HashMap::new();
    for f in st.explore(s, Kind::Face) {
        for w in st.kids(f.fwd()) {
            for e in st.kids(*w) {
                *uses.entry(e.idx()).or_insert(0) += 1;
            }
        }
    }
    let most = uses.values().copied().max().unwrap_or(0);
    println!("rc_shared_seam.step most uses of one edge: {most}");
    assert!(most <= 2);
}
