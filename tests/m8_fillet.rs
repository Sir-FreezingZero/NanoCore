//! Milestone 8: variable-radius fillets (linear and OCCT-compatible laws) against the
//! section integral: every plane normal to the edge cuts the fillet in a circle of
//! radius r(s), so the removed volume is (1 - pi/4) * integral of r(s)^2 (90-degree edge).
use nano_kernel::blend::{fillet_var, Law};
use nano_kernel::{build, eval, mass, math::*, topo::*};

fn edge_at(st: &Store, s: S, mid: V3) -> S {
    st.explore(s, Kind::Edge).into_iter().find(|&e| {
        let ed = st.e[e.i()];
        dist(eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).p, mid) < 1e-9
    }).expect("edge")
}

fn law(l: Law, x: f64) -> f64 {
    match l { Law::Linear => x, Law::Occt => (3.0 * x + 12.0 * x * x - 8.0 * x * x * x) / 7.0 }
}

#[test]
fn variable_fillet() {
    let mut out = Vec::new();
    let mut bad = Vec::new();
    let gx = [-0.861136311594053, -0.339981043584856, 0.339981043584856, 0.861136311594053];
    let gw = [0.347854845137454, 0.652145154862546, 0.652145154862546, 0.347854845137454];
    for (name, r0, r1, lw) in [
        ("lin_2_4", 2.0, 4.0, Law::Linear),
        ("lin_4_1", 4.0, 1.0, Law::Linear),
        ("occt_2_4", 2.0, 4.0, Law::Occt),
        ("occt_4_1", 4.0, 1.0, Law::Occt),
        ("occt_1_1.5", 1.0, 1.5, Law::Occt),
    ] {
        let mut st = Store::new();
        let b = build::make_box(&mut st, Frame::WORLD, 20.0, 10.0, 10.0).unwrap();
        let e = edge_at(&st, b, [10.0, 0.0, 10.0]);
        let ed = st.e[e.i()];
        assert!(dist(eval::curve(&st.g, ed.c, ed.t[0]).p, [0.0, 0.0, 10.0]) < 1e-9);
        let t0 = std::time::Instant::now();
        let f = fillet_var(&mut st, b, e, r0, r1, lw).unwrap();
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let m = mass::props(&st, f).unwrap();
        let l = 20.0;
        let int_r2: f64 = (0..4).map(|k| { let s = 0.5 * l * (1.0 + gx[k]); let r = r0 + (r1 - r0) * law(lw, s / l); 0.5 * l * gw[k] * r * r }).sum();
        let want = 2000.0 - (1.0 - PI / 4.0) * int_r2;
        let rel = (m.volume - want).abs() / want;
        let nf = st.explore(f, Kind::Face).len();
        let ok = nano_kernel::valid::check(&st, f).ok();
        println!("{name}: volume {:.12} want {:.12} rel {:.1e} area {:.10} faces {nf} valid {ok} {ms:.1} ms", m.volume, want, rel, m.area);
        if !(rel < 1e-8 && nf == 7 && ok) {
            bad.push(name);
        }
        out.push(format!("\"{name}\": [{:.17e}, {:.17e}, {}]", m.volume, m.area, nf));
    }
    assert!(bad.is_empty(), "failed: {bad:?}");
    let _ = std::fs::create_dir_all("target/fillet_m8");
    std::fs::write("target/fillet_m8/values.json", format!("{{{}}}", out.join(", "))).unwrap();
}

/// Two variable fillets on one box (one linear, one with the OCCT law): exact topology
/// (12 vertices, 18 edges, 8 faces: tangential contacts must not split the edges they
/// touch) and the volume of both section integrals.
#[test]
fn two_variable_fillets() {
    let mut st = Store::new();
    let b = build::make_box(&mut st, Frame::WORLD, 60.0, 30.0, 24.0).unwrap();
    let e1 = edge_at(&st, b, [30.0, 0.0, 24.0]);
    let f1 = fillet_var(&mut st, b, e1, 2.0, 10.0, Law::Linear).unwrap();
    let e2 = edge_at(&st, f1, [30.0, 30.0, 24.0]);
    let (s2, _) = { let ed = st.e[e2.i()]; (eval::curve(&st.g, ed.c, ed.t[0]).p, 0) };
    let f2 = fillet_var(&mut st, f1, e2, 10.0, 2.0, Law::Occt).unwrap();
    let k = st.counts(f2);
    let m = mass::props(&st, f2).unwrap();
    let (gx, gw) = ([-0.960289856497536, -0.796666477413627, -0.525532409916329, -0.183434642495650, 0.183434642495650, 0.525532409916329, 0.796666477413627, 0.960289856497536],
                    [0.101228536290376, 0.222381034453374, 0.313706645877887, 0.362683783378362, 0.362683783378362, 0.313706645877887, 0.222381034453374, 0.101228536290376]);
    let l = 60.0;
    let i1 = l * (4.0 + 20.0 + 100.0) / 3.0;
    let i2: f64 = (0..8).map(|j| { let r = 10.0 - 8.0 * law(Law::Occt, 0.5 * (1.0 + gx[j])); 0.5 * l * gw[j] * r * r }).sum();
    let want = 60.0 * 30.0 * 24.0 - (1.0 - PI / 4.0) * (i1 + i2);
    let rel = (m.volume - want).abs() / want;
    let ok = nano_kernel::valid::check(&st, f2).ok();
    println!("two variable fillets (second edge starts at {:?}): V/E/F {}/{}/{} valid {ok} volume {:.9} want {:.9} rel {rel:.1e}", s2, k[0], k[1], k[3], m.volume, want);
    assert!(ok && k[0] == 12 && k[1] == 18 && k[3] == 8 && rel < 1e-8);
}
