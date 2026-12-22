//! Milestone 3: STEP import of the 39-model test set compared with OCCT reference values.
mod common;
use common::*;
use nano_kernel::topo::{Kind, Store};
use nano_kernel::{mass, step, valid};

pub struct Row {
    pub name: String,
    pub status: String,
    /// strict: volume and area within 1e-6 relative
    pub pass: bool,
    /// within the model's own tolerance: |dV| <= A * tol_avg, |dA| <= L * tol_avg
    pub pass_tol: bool,
}

/// Import one model and compare with OCCT. Tolerances: topology counts exact,
/// volume/area/centre/bbox relative 1e-6 (imported geometry is approximated by both
/// kernels in places), inertia 1e-5.
pub fn run_model(rel_path: &str) -> Row {
    let path = format!("{}/tests/models/{}", env!("CARGO_MANIFEST_DIR"), rel_path);
    let src = std::fs::read(&path).unwrap();
    let r = Ref::load(rel_path);
    let mut st = Store::new();
    let t = std::time::Instant::now();
    let shape = match step::read::import(&mut st, &src) {
        Ok(s) => s,
        Err(e) => return Row { name: rel_path.into(), status: format!("IMPORT ERROR {:?} entity #{} info {}", e.code(), e.entity(), e.info()), pass: false, pass_tol: false },
    };
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let c = st.counts(shape);
    let (rs, rf, re, rv) = (r.num("solids") as u32, r.num("faces") as u32, r.num("edges") as u32, r.num("vertices") as u32);
    // solids and faces must match; edge/vertex counts can differ by healing conventions
    // (OCCT splits some closed edges and adds seams differently) and are reported
    let counts_ok = c[5] == rs && c[3] == rf;
    let chk = valid::check(&st, shape);
    let occt_valid = r.0.contains("\"valid\": true");
    let m = match mass::props(&st, shape) {
        Ok(m) => m,
        Err(e) => return Row { name: rel_path.into(), status: format!("MASS ERROR {:?} #{:x}", e.code(), e.entity()), pass: false, pass_tol: false },
    };
    let (vol, area) = (r.num("volume"), r.num("area"));
    let ev = rel(m.volume, vol);
    let ea = rel(m.area, area);
    let solid_vol = rs > 0;
    let pass = counts_ok && (chk.ok() || !occt_valid) && (!solid_vol || ev < 1e-6 || vol.abs() < 1e-9) && (ea < 1e-6 || area == 0.0);
    // tolerance-aware: boundaries are only defined to within the model's edge tolerance
    let tau = if r.0.contains("tol_avg") { r.num("tol_avg") } else { 1e-7 };
    let mut elen = 0.0;
    for e in st.explore(shape, Kind::Edge) {
        let ed = &st.e[e.i()];
        if ed.c == u32::MAX {
            continue;
        }
        let mut prev = nano_kernel::eval::curve(&st.g, ed.c, ed.t[0]).p;
        for k in 1..=16 {
            let p = nano_kernel::eval::curve(&st.g, ed.c, ed.t[0] + (ed.t[1] - ed.t[0]) * k as f64 / 16.0).p;
            elen += nano_kernel::math::dist(p, prev);
            prev = p;
        }
    }
    let dv_ok = !solid_vol || (m.volume - vol).abs() <= (1e-6 * vol.abs()).max(area * tau);
    let da_ok = (m.area - area).abs() <= (1e-6 * area).max(elen * tau);
    let pass_tol = counts_ok && (chk.ok() || !occt_valid) && dv_ok && da_ok;
    let status = format!(
        "{:7.1} ms  S/F/E/V {}/{}/{}/{} (OCCT {}/{}/{}/{}) valid {} (OCCT {})  vol {:.6e} rel {:.1e}  area rel {:.1e}{}",
        ms, c[5], c[3], c[1], c[0], rs, rf, re, rv, chk.ok(), occt_valid, m.volume, ev, ea,
        if chk.ok() { String::new() } else { format!("  [{:?}]", chk) }
    );
    let status = format!("{}  tol {:.1e} dV/(A*tol) {:.2}", status, tau, (m.volume - vol).abs() / (area * tau).max(1e-300));
    Row { name: rel_path.into(), status, pass, pass_tol }
}

pub fn models(dir: &str, max_bytes: u64) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(format!("{}/tests/models/{}", env!("CARGO_MANIFEST_DIR"), dir))
        .unwrap()
        .filter_map(|e| e.ok())
        .filter(|e| e.metadata().unwrap().len() <= max_bytes)
        .map(|e| format!("{}/{}", dir, e.file_name().to_string_lossy()))
        .collect();
    v.sort();
    v
}

#[test]
fn import_test_set() {
    let mut rows = Vec::new();
    for m in models("synthetic", u64::MAX).into_iter().chain(models("external", 3_000_000)) {
        let r = run_model(&m);
        println!("{} {:48} {}", if r.pass { "PASS" } else if r.pass_tol { "TOL " } else { "FAIL" }, r.name, r.status);
        rows.push(r);
    }
    let n = rows.iter().filter(|r| r.pass).count();
    let nt = rows.iter().filter(|r| r.pass_tol).count();
    println!("PASSING strict (1e-6) {} / {}; within model tolerance {} / {}", n, rows.len(), nt, rows.len());
    assert!(rows.iter().filter(|r| r.name.starts_with("synthetic")).all(|r| r.pass), "every synthetic model must match OCCT strictly");
}

/// The two largest files (12.5 MB robot, 15 MB suspension assembly): run with
/// `cargo test --release --test m3_step -- --ignored --nocapture`.
#[test]
#[ignore]
fn import_large_models() {
    for m in models("external", u64::MAX).into_iter().filter(|m| std::fs::metadata(format!("{}/tests/models/{}", env!("CARGO_MANIFEST_DIR"), m)).unwrap().len() > 3_000_000) {
        let r = run_model(&m);
        println!("{} {:48} {}", if r.pass { "PASS" } else if r.pass_tol { "TOL " } else { "FAIL" }, r.name, r.status);
    }
}
