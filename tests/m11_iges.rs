//! IGES import. Each model of tests/models/iges/<name>_m0.igs (trimmed surfaces, 144) and
//! <name>_m1.igs (B-rep solids, 186) was written by OCCT 8.0.1 from the STEP file of the
//! same name in tests/models/external: its import must give the STEP import's solids,
//! volume and area. Files from other writers are checked against OCCT's reading.
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::{iges, mass, step, valid};

fn dir(d: &str) -> String {
    format!("{}/tests/models/{d}", env!("CARGO_MANIFEST_DIR"))
}

/// (solids, faces, total solid volume, area, all valid)
fn summary(st: &Store, r: S) -> (usize, usize, f64, f64, bool) {
    let sols = st.explore(r, Kind::Solid);
    let vol = sols.iter().map(|s| mass::props(st, *s).unwrap().volume).sum();
    let area = mass::props(st, r).unwrap().area;
    (sols.len(), st.explore(r, Kind::Face).len(), vol, area, sols.iter().all(|s| valid::check(st, *s).ok()))
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-30)
}

#[test]
fn iges_matches_step() {
    let mut n = 0;
    for e in std::fs::read_dir(dir("iges")).unwrap() {
        let name = e.unwrap().file_name().into_string().unwrap();
        let Some(base) = name.strip_suffix("_m0.igs").or_else(|| name.strip_suffix("_m1.igs")) else { continue };
        let stepf = std::fs::read_dir(dir("external")).unwrap().map(|e| e.unwrap().file_name().into_string().unwrap()).find(|f| f.rsplit_once('.').map(|x| x.0) == Some(base)).unwrap();
        let mut st = Store::new();
        let r = step::read::import(&mut st, &std::fs::read(format!("{}/{stepf}", dir("external"))).unwrap()).unwrap();
        let want = summary(&st, r);
        let mut st = Store::new();
        let r = iges::import(&mut st, &std::fs::read(format!("{}/{name}", dir("iges"))).unwrap()).unwrap();
        let got = summary(&st, r);
        println!("{name}: STEP {want:?}  IGES {got:?}");
        assert_eq!((got.0, got.1, got.4), (want.0, want.1, true), "{name}: solids, faces, validity");
        assert!(rel(got.3, want.3) < 1e-8, "{name}: area {} vs {}", got.3, want.3);
        if want.0 > 0 {
            assert!(rel(got.2, want.2) < 1e-8, "{name}: volume {} vs {}", got.2, want.2);
        }
        n += 1;
    }
    assert!(n >= 14, "{n} files");
}

#[test]
fn iges_other_writers() {
    // OCCT's sample hammer (EUCLID-QUANTUM, 144 on 128): one closed solid. OCCT reads
    // 2.0594118e11 (its own solid invalid); Nano follows the file's parameter-space
    // curves, which differ from its model-space ones by up to 4 mm here.
    let mut st = Store::new();
    let r = iges::import(&mut st, &std::fs::read(format!("{}/occt__hammer.iges", dir("iges"))).unwrap()).unwrap();
    let (sols, faces, vol, area, ok) = summary(&st, r);
    println!("hammer: {sols} solids, {faces} faces, volume {vol}, area {area}, valid {ok}");
    assert_eq!((sols, faces, ok), (1, 45, true));
    assert!(rel(vol, 2.05941176835e11) < 1e-5 && rel(area, 3.97760734e8) < 2e-4);
    // legacy parametric spline surfaces (114) in inches, untrimmed: OCCT's area
    let mut st = Store::new();
    let r = iges::import(&mut st, &std::fs::read(format!("{}/pythonocc__surf114.igs", dir("iges"))).unwrap()).unwrap();
    let (_, faces, _, area, ok) = summary(&st, r);
    println!("surf114: {faces} faces, area {area}");
    assert_eq!((faces, ok), (4, true));
    assert!(rel(area, 23771.431987) < 1e-5);
}
