//! Milestone 6: lofts and sweeps against analytic values.
mod common;
use common::*;
use nano_kernel::build::*;
use nano_kernel::fit;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::sweep::{loft, sweep, Mode};
use nano_kernel::topo::{Kind, Store, S};

fn circle(st: &mut Store, c: V3, z: V3, r: f64) -> S {
    let x = perp(z);
    let f = Frame { o: c, x, z };
    let v = st.vertex(f.to_world([r, 0.0, 0.0]), 0.0).unwrap();
    let e = arc_edge(st, f, r, 0.0, TAU, v, v).unwrap();
    st.wire(&[e]).unwrap()
}
fn square(st: &mut Store, c: V3, a: f64) -> S {
    let h = 0.5 * a;
    let p = [[c[0] - h, c[1] - h, c[2]], [c[0] + h, c[1] - h, c[2]], [c[0] + h, c[1] + h, c[2]], [c[0] - h, c[1] + h, c[2]]];
    polygon(st, &p, true).unwrap()
}
fn disk(st: &mut Store, c: V3, z: V3, r: f64) -> S {
    let w = circle(st, c, z, r);
    planar_face(st, &[w]).unwrap()
}
/// Spine/guide edge from a NURBS curve.
fn curve_edge(st: &mut Store, c: u32) -> S {
    let d = nano_kernel::eval::curve_domain(&st.g, c);
    let p0 = nano_kernel::eval::curve(&st.g, c, d[0]).p;
    let p1 = nano_kernel::eval::curve(&st.g, c, d[1]).p;
    let a = st.vertex(p0, 0.0).unwrap();
    let b = st.vertex(p1, 0.0).unwrap();
    st.edge(c, d[0], d[1], a, b, 0.0).unwrap()
}
fn curve_len(st: &Store, c: u32) -> f64 {
    // composite 5-point Gauss on |C'|
    let d = nano_kernel::eval::curve_domain(&st.g, c);
    let (x, w) = ([-0.906179845938664, -0.538469310105683, 0.0, 0.538469310105683, 0.906179845938664], [0.236926885056189, 0.478628670499366, 0.568888888888889, 0.478628670499366, 0.236926885056189]);
    let n = 4000;
    let h = (d[1] - d[0]) / n as f64;
    let mut l = 0.0;
    for i in 0..n {
        let m = d[0] + h * (i as f64 + 0.5);
        for k in 0..5 {
            l += w[k] * 0.5 * h * len(nano_kernel::eval::curve(&st.g, c, m + 0.5 * h * x[k]).d1);
        }
    }
    l
}
fn check(st: &Store, name: &str, s: nano_kernel::err::R<S>, vol: f64, area: Option<f64>, faces: Option<u32>, tol: f64, fails: &mut Vec<String>) -> Option<S> {
    match s {
        Ok(s) => {
            let m = mass::props(st, s).unwrap();
            let chk = nano_kernel::valid::check(st, s);
            let k = st.counts(s);
            let ok = chk.ok() && rel(m.volume, vol) < tol && area.map_or(true, |a| rel(m.area, a) < tol) && faces.map_or(true, |f| f == k[Kind::Face as usize]);
            println!(
                "{} {name:40} F/E/V {}/{}/{} valid {} vol {:.10} (want {:.10}, rel {:.1e}){}",
                if ok { "PASS" } else { "FAIL" },
                k[Kind::Face as usize],
                k[Kind::Edge as usize],
                k[Kind::Vertex as usize],
                chk.ok(),
                m.volume,
                vol,
                rel(m.volume, vol),
                area.map_or(String::new(), |a| format!(" area {:.10} (want {:.10}, rel {:.1e})", m.area, a, rel(m.area, a)))
            );
            if !chk.ok() {
                println!("    {:?}", chk);
            }
            if !ok {
                fails.push(name.into());
            }
            Some(s)
        }
        Err(e) => {
            println!("FAIL {name:40} ERROR {:?}", e);
            fails.push(name.into());
            None
        }
    }
}

#[test]
fn lofts() {
    let mut fails = Vec::new();
    let mut st = Store::new();
    // ruled: square 2x2 -> square 1x1, height 3: pyramid frustum 3/3 (4 + 1 + 2) = 7
    let a = square(&mut st, [0.0; 3], 2.0);
    let b = square(&mut st, [0.0, 0.0, 3.0], 1.0);
    let slant = (9.0f64 + 0.25).sqrt();
    let r = loft(&mut st, &[a, b], true, true);
    check(&st, "ruled square frustum", r, 7.0, Some(4.0 + 1.0 + 4.0 * 0.5 * (2.0 + 1.0) * slant), Some(6), 1e-12, &mut fails);
    // ruled: circle r 2 -> r 1 over 3: cone frustum pi h/3 (r1^2 + r1 r2 + r2^2) = 7 pi
    let a = circle(&mut st, [0.0; 3], [0.0, 0.0, 1.0], 2.0);
    let b = circle(&mut st, [0.0, 0.0, 3.0], [0.0, 0.0, 1.0], 1.0);
    let sl = (9.0f64 + 1.0).sqrt();
    let r = loft(&mut st, &[a, b], true, true);
    check(&st, "ruled circle frustum", r, 7.0 * PI, Some(PI * 5.0 + PI * 3.0 * sl), Some(3), 1e-12, &mut fails);
    // smooth through circles with a quadratic radius: reproduced exactly
    let rz = |z: f64| 1.0 + 0.5 * z - 0.1 * z * z;
    let ws: Vec<S> = (0..4).map(|i| circle(&mut st, [0.0, 0.0, i as f64], [0.0, 0.0, 1.0], rz(i as f64))).collect();
    // pi int_0^3 r^2 dz
    let n = 3000;
    let vq: f64 = (0..n).map(|i| { let z = 3.0 * (i as f64 + 0.5) / n as f64; rz(z) * rz(z) * 3.0 / n as f64 }).sum::<f64>() * PI;
    let exact = PI * {
        // r^2 = 1 + z + 0.05 z^2 ... integrate the polynomial exactly
        let c = [1.0, 1.0, 0.25 - 0.2, -0.1, 0.01]; // (1 + .5z - .1z^2)^2 coefficients
        (0..5).map(|k| c[k] * 3f64.powi(k as i32 + 1) / (k as f64 + 1.0)).sum::<f64>()
    };
    assert!(rel(vq, exact) < 1e-6);
    let r = loft(&mut st, &ws, false, true);
    check(&st, "smooth loft, quadratic radius", r, exact, None, Some(3), 1e-10, &mut fails);
    // smooth through equal circles along a slanted line: an oblique cylinder, pi r^2 h
    let ws: Vec<S> = (0..5).map(|i| circle(&mut st, [0.3 * i as f64, 0.0, i as f64], [0.0, 0.0, 1.0], 1.5)).collect();
    let r = loft(&mut st, &ws, false, true);
    check(&st, "smooth loft, oblique cylinder", r, PI * 2.25 * 4.0, None, Some(3), 1e-12, &mut fails);
    // circle -> square (the circle is split at the square's corner directions)
    let a = square(&mut st, [0.0; 3], 2.0);
    let b = circle(&mut st, [0.0, 0.0, 2.0], [0.0, 0.0, 1.0], 1.0);
    let r = loft(&mut st, &[a, b], true, true);
    // ruled between a side and a quarter arc: volume by slicing (each slice is a ruled mix)
    // exact volume: slice areas are quadratic in t (Simpson exact); each slice's area by
    // Richardson-extrapolated polygons of the ruled mix of square sides and quarter arcs
    let slice = |t: f64, k: usize| -> f64 {
        let pt = |j: usize| -> [f64; 2] {
            let s = (j % k) as f64 / k as f64 * 4.0;
            let q = s.floor();
            let f = s - q;
            let sq = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
            let (p0, p1) = (sq[q as usize % 4], sq[(q as usize + 1) % 4]);
            let ps = [p0[0] + (p1[0] - p0[0]) * f, p0[1] + (p1[1] - p0[1]) * f];
            let a0 = (-0.75 + 0.5 * q) * PI;
            let w = (PI / 4.0).cos();
            let c0 = [a0.cos(), a0.sin()];
            let c2 = [(a0 + PI / 2.0).cos(), (a0 + PI / 2.0).sin()];
            let c1 = [(a0 + PI / 4.0).cos() / w, (a0 + PI / 4.0).sin() / w];
            let b = [(1.0 - f) * (1.0 - f), 2.0 * f * (1.0 - f) * w, f * f];
            let ws = b[0] + b[1] + b[2];
            let pc = [(b[0] * c0[0] + b[1] * c1[0] + b[2] * c2[0]) / ws, (b[0] * c0[1] + b[1] * c1[1] + b[2] * c2[1]) / ws];
            [ps[0] + (pc[0] - ps[0]) * t, ps[1] + (pc[1] - ps[1]) * t]
        };
        let mut ar = 0.0;
        for j in 0..k {
            let (p, q) = (pt(j), pt(j + 1));
            ar += 0.5 * (p[0] * q[1] - q[0] * p[1]);
        }
        ar
    };
    let area_t = |t: f64| (4.0 * slice(t, 8000) - slice(t, 4000)) / 3.0;
    let vs = 2.0 / 6.0 * (area_t(0.0) + 4.0 * area_t(0.5) + area_t(1.0));
    check(&st, "ruled square -> circle", r, vs, None, Some(6), 1e-10, &mut fails);
    // open sections: a ruled sheet (shell) between two lines, a planar rectangle 2 x 3
    let l0 = polygon(&mut st, &[[0.0; 3], [2.0, 0.0, 0.0]], false).unwrap();
    let l1 = polygon(&mut st, &[[0.0, 0.0, 3.0], [2.0, 0.0, 3.0]], false).unwrap();
    match loft(&mut st, &[l0, l1], true, false) {
        Ok(s) => {
            let m = mass::props(&st, s).unwrap();
            let ok = s.kind() == Kind::Shell && rel(m.area, 6.0) < 1e-12;
            println!("{} open ruled sheet: kind {:?} area {:.12}", if ok { "PASS" } else { "FAIL" }, s.kind(), m.area);
            if !ok {
                fails.push("sheet".into());
            }
        }
        Err(e) => {
            println!("FAIL open ruled sheet {:?}", e);
            fails.push("sheet".into());
        }
    }
    // error: one section
    let sq = square(&mut st, [0.0; 3], 1.0);
    let e1 = loft(&mut st, &[sq], true, true).unwrap_err();
    println!("error: single section {:?}", e1.code());
    // determinism
    let mk = || {
        let mut s2 = Store::new();
        let ws: Vec<S> = (0..4).map(|i| circle(&mut s2, [0.0, 0.0, i as f64], [0.0, 0.0, 1.0], rz(i as f64))).collect();
        let r = loft(&mut s2, &ws, false, true).unwrap();
        let _ = r;
        s2.hash()
    };
    assert_eq!(mk(), mk());
    assert!(fails.is_empty(), "{:?}", fails);
}

#[test]
fn sweeps() {
    let mut fails = Vec::new();
    let mut st = Store::new();
    let z = [0.0, 0.0, 1.0];
    // fixed, straight spine: exact extrusion
    let p = disk(&mut st, [0.0; 3], z, 1.0);
    let sp = polygon(&mut st, &[[0.0; 3], [1.0, 2.0, 5.0]], false).unwrap();
    let r = sweep(&mut st, p, sp, Mode::Fixed);
    check(&st, "fixed, line (extrusion)", r, PI * 5.0, None, Some(3), 1e-12, &mut fails);
    // fixed along a quarter arc in the xz plane: translation sweep, volume = A * dz
    let p = disk(&mut st, [0.0; 3], z, 1.0);
    let a0 = st.vertex([0.0; 3], 0.0).unwrap();
    let a1 = st.vertex([5.0, 0.0, 5.0], 0.0).unwrap();
    let arc = arc3(&mut st, a0, [5.0 - 5.0 * FRAC_1_SQRT_2_, 0.0, 5.0 * FRAC_1_SQRT_2_], a1).unwrap();
    let spw = st.wire(&[arc]).unwrap();
    let r = sweep(&mut st, p, spw, Mode::Fixed);
    check(&st, "fixed, quarter arc (translation)", r, PI * 5.0, None, Some(3), 1e-9, &mut fails);
    // Frenet along an arc with the profile normal to it: exact revolution (Pappus)
    let p = disk(&mut st, [0.0; 3], z, 1.0);
    let r = sweep(&mut st, p, spw, Mode::Frenet);
    check(&st, "Frenet, quarter arc (revolution)", r, PI * 5.0 * HALF_PI, None, None, 1e-12, &mut fails);
    // Frenet along line + arc + line (G1): one face per spine edge, Pappus per piece
    let p = disk(&mut st, [0.0; 3], [1.0, 0.0, 0.0], 0.5);
    let v0 = st.vertex([0.0; 3], 0.0).unwrap();
    let v1 = st.vertex([4.0, 0.0, 0.0], 0.0).unwrap();
    let v2 = st.vertex([7.0, 3.0, 0.0], 0.0).unwrap();
    let v3 = st.vertex([7.0, 8.0, 0.0], 0.0).unwrap();
    let e0 = line_edge(&mut st, v0, v1).unwrap();
    let e1 = arc3(&mut st, v1, [4.0 + 3.0 * FRAC_1_SQRT_2_, 3.0 - 3.0 * FRAC_1_SQRT_2_, 0.0], v2).unwrap();
    let e2 = line_edge(&mut st, v2, v3).unwrap();
    let spw = st.wire(&[e0, e1, e2]).unwrap();
    let r = sweep(&mut st, p, spw, Mode::Frenet);
    let l = 4.0 + 3.0 * HALF_PI + 5.0;
    check(&st, "Frenet, line+arc+line pipe", r, PI * 0.25 * l, Some(PI * 2.0 * 0.5 * l + 2.0 * PI * 0.25), Some(5), 1e-7, &mut fails);
    // Frenet along a helix (interpolated spine): tube volume = A * L
    let hp: Vec<V3> = (0..=160).map(|i| { let a = i as f64 * TAU / 40.0; [5.0 * cos(a), 5.0 * sin(a), 4.0 * a / TAU] }).collect();
    let hc = fit::interp_curve(&mut st.g, &hp, 3).unwrap();
    let he = curve_edge(&mut st, hc);
    let hl = curve_len(&st, hc);
    let d0 = nano_kernel::eval::curve(&st.g, hc, 0.0);
    let p = disk(&mut st, d0.p, unit(d0.d1, 0.0).unwrap(), 1.0);
    let t = std::time::Instant::now();
    let r = sweep(&mut st, p, he, Mode::Frenet);
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let s = check(&st, "Frenet, 4-turn helix spring", r, PI * hl, Some(TAU * hl + 2.0 * PI), Some(3), 1e-6, &mut fails);
    if let Some(s) = s {
        let f = st.explore(s, Kind::Face)[0];
        let nano_kernel::geom::Surf::Nurbs(h) = st.g.surfs[st.f[f.i()].s as usize] else { panic!() };
        println!("    helix sweep: {} x {} poles, {:.1} ms", h.n[0], h.n[1], ms);
    }
    // guide: a straight guide tapering a circle along a straight spine: cone frustum
    let p = disk(&mut st, [0.0; 3], z, 2.0);
    let sp = polygon(&mut st, &[[0.0; 3], [0.0, 0.0, 3.0]], false).unwrap();
    let g = polygon(&mut st, &[[2.0, 0.0, 0.0], [1.0, 0.0, 3.0]], false).unwrap();
    let r = sweep(&mut st, p, sp, Mode::Guide(g));
    check(&st, "guide, taper (cone frustum)", r, 7.0 * PI, Some(PI * 5.0 + PI * 3.0 * 10f64.sqrt()), Some(3), 1e-9, &mut fails);
    // guide: a helical guide twisting a square a quarter turn: every slice is the square
    let p = {
        let w = square(&mut st, [0.0; 3], 2.0);
        planar_face(&mut st, &[w]).unwrap()
    };
    let gp: Vec<V3> = (0..=60).map(|i| { let a = PI / 4.0 + i as f64 / 60.0 * HALF_PI; [2f64.sqrt() * cos(a), 2f64.sqrt() * sin(a), 5.0 * i as f64 / 60.0] }).collect();
    let gc = fit::interp_curve(&mut st.g, &gp, 3).unwrap();
    let ge = curve_edge(&mut st, gc);
    let sp = polygon(&mut st, &[[0.0; 3], [0.0, 0.0, 5.0]], false).unwrap();
    let r = sweep(&mut st, p, sp, Mode::Guide(ge));
    check(&st, "guide, twisted square", r, 20.0, None, Some(6), 1e-6, &mut fails);
    // open profile (wire): a shell
    let w = polygon(&mut st, &[[0.0; 3], [1.0, 0.0, 0.0]], false).unwrap();
    let sp = polygon(&mut st, &[[0.0; 3], [0.0, 0.0, 2.0], [0.0, 3.0, 2.0]], false).unwrap();
    match sweep(&mut st, w, sp, Mode::Fixed) {
        Ok(s) => {
            let m = mass::props(&st, s).unwrap();
            let ok = s.kind() == Kind::Shell && rel(m.area, 5.0) < 1e-12 && st.counts(s)[Kind::Face as usize] == 2;
            println!("{} wire profile -> shell: {:?} faces {} area {:.12}", if ok { "PASS" } else { "FAIL" }, s.kind(), st.counts(s)[Kind::Face as usize], m.area);
            if !ok {
                fails.push("wire sweep".into());
            }
        }
        Err(e) => {
            println!("FAIL wire sweep {:?}", e);
            fails.push("wire sweep".into());
        }
    }
    assert!(fails.is_empty(), "{:?}", fails);
}

const FRAC_1_SQRT_2_: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// Results exported to STEP for independent validation by OCCT (tools/occt_check_export.py)
/// and the inputs of the same operations rebuilt in OCCT (tools/occt_m6.py).
#[test]
fn export_results_for_occt() {
    let dir = format!("{}/target/step_out_m6", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut st = Store::new();
    let z = [0.0, 0.0, 1.0];
    let mut out: Vec<(&str, S)> = Vec::new();
    let a = circle(&mut st, [0.0; 3], z, 2.0);
    let b = circle(&mut st, [0.0, 0.0, 3.0], z, 1.0);
    out.push(("loft_ruled_frustum", loft(&mut st, &[a, b], true, true).unwrap()));
    let a = square(&mut st, [0.0; 3], 2.0);
    let b = circle(&mut st, [0.0, 0.0, 2.0], z, 1.0);
    out.push(("loft_square_circle", loft(&mut st, &[a, b], true, true).unwrap()));
    let rz = |z: f64| 1.0 + 0.5 * z - 0.1 * z * z;
    let ws: Vec<S> = (0..4).map(|i| circle(&mut st, [0.0, 0.0, i as f64], z, rz(i as f64))).collect();
    out.push(("loft_smooth_vase", loft(&mut st, &ws, false, true).unwrap()));
    let p = disk(&mut st, [0.0; 3], [1.0, 0.0, 0.0], 0.5);
    let v0 = st.vertex([0.0; 3], 0.0).unwrap();
    let v1 = st.vertex([4.0, 0.0, 0.0], 0.0).unwrap();
    let v2 = st.vertex([7.0, 3.0, 0.0], 0.0).unwrap();
    let v3 = st.vertex([7.0, 8.0, 0.0], 0.0).unwrap();
    let e0 = line_edge(&mut st, v0, v1).unwrap();
    let e1 = arc3(&mut st, v1, [4.0 + 3.0 * FRAC_1_SQRT_2_, 3.0 - 3.0 * FRAC_1_SQRT_2_, 0.0], v2).unwrap();
    let e2 = line_edge(&mut st, v2, v3).unwrap();
    let spw = st.wire(&[e0, e1, e2]).unwrap();
    out.push(("sweep_pipe", sweep(&mut st, p, spw, Mode::Frenet).unwrap()));
    let hp: Vec<V3> = (0..=160).map(|i| { let a = i as f64 * TAU / 40.0; [5.0 * cos(a), 5.0 * sin(a), 4.0 * a / TAU] }).collect();
    let hc = fit::interp_curve(&mut st.g, &hp, 3).unwrap();
    let he = curve_edge(&mut st, hc);
    let d0 = nano_kernel::eval::curve(&st.g, hc, 0.0);
    let p = disk(&mut st, d0.p, unit(d0.d1, 0.0).unwrap(), 1.0);
    out.push(("sweep_helix", sweep(&mut st, p, he, Mode::Frenet).unwrap()));
    // the helix spine itself, for OCCT
    let nano_kernel::geom::Curve::Nurbs(h) = st.g.curves[hc as usize] else { panic!() };
    let (ko, nk) = h.knots_u();
    let kn: Vec<String> = st.g.reals[ko..ko + nk].iter().map(|x| format!("{:.17e}", x)).collect();
    let cp: Vec<String> = st.g.reals[h.cps()..h.cps() + 3 * h.n[0] as usize].iter().map(|x| format!("{:.17e}", x)).collect();
    std::fs::write(format!("{dir}/helix_spine.json"), format!("{{\"knots\": [{}], \"poles\": [{}]}}", kn.join(","), cp.join(","))).unwrap();
    let p = disk(&mut st, [0.0; 3], z, 1.0);
    let a0 = st.vertex([0.0; 3], 0.0).unwrap();
    let a1 = st.vertex([5.0, 0.0, 5.0], 0.0).unwrap();
    let arc = arc3(&mut st, a0, [5.0 - 5.0 * FRAC_1_SQRT_2_, 0.0, 5.0 * FRAC_1_SQRT_2_], a1).unwrap();
    let spw = st.wire(&[arc]).unwrap();
    out.push(("sweep_fixed_arc", sweep(&mut st, p, spw, Mode::Fixed).unwrap()));
    let p = disk(&mut st, [0.0; 3], z, 2.0);
    let sp = polygon(&mut st, &[[0.0; 3], [0.0, 0.0, 3.0]], false).unwrap();
    let g = polygon(&mut st, &[[2.0, 0.0, 0.0], [1.0, 0.0, 3.0]], false).unwrap();
    out.push(("sweep_guide_taper", sweep(&mut st, p, sp, Mode::Guide(g)).unwrap()));
    let mut vals = Vec::new();
    for (name, s) in out {
        let m = mass::props(&st, s).unwrap();
        let bytes = nano_kernel::step::write::export(&st, s, nano_kernel::step::write::Schema::Ap214).unwrap();
        std::fs::write(format!("{dir}/{name}_ap214.step"), &bytes).unwrap();
        vals.push(format!("\"{}\": [{:.17e}, {:.17e}, {}]", name, m.volume, m.area, st.counts(s)[Kind::Face as usize]));
    }
    std::fs::write(format!("{dir}/values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
}


/// A pipe and a bar round a corner: straight up to it and on from it, the outside filled by
/// the section turned about the corner (OCCT: 4505.58 and 3228.41 for the first two).
#[test]
fn round_corners() {
    let path = [[0.0, 0.0, 0.0], [0.0, 0.0, 50.0], [40.0, 0.0, 50.0]];
    let mut st = Store::new();
    let spine = polygon(&mut st, &path, false).unwrap();
    let pipe = disk(&mut st, path[0], [0.0, 0.0, 1.0], 4.0);
    let v = {
        let s = sweep(&mut st, pipe, spine, Mode::Frenet).unwrap();
        assert!(st.check(s).ok());
        mass::volume(&st, s).unwrap()
    };
    // the two cylinders share an elbow (half of two crossing cylinders' common part, less
    // the parts past the corner) and a quarter ball is added on the outside
    assert!((v - 4505.58).abs() < 0.02, "{v}");
    let w = square(&mut st, path[0], 6.0);
    let bar = planar_face(&mut st, &[w]).unwrap();
    let s = sweep(&mut st, bar, spine, Mode::Frenet).unwrap();
    // 6 x 6 bars that share 3 x 3 x 6, and a quarter disk of radius 3
    let want = 36.0 * 90.0 - 54.0 + std::f64::consts::PI * 9.0 / 4.0 * 6.0;
    let v = mass::volume(&st, s).unwrap();
    assert!(st.check(s).ok() && (v - want).abs() < 1e-9 * want, "{v} {want}");
    // corners both ways, one after the other, in space
    let path = [[0.0, 0.0, 0.0], [0.0, 0.0, 50.0], [40.0, 0.0, 50.0], [40.0, 30.0, 50.0], [60.0, 50.0, 30.0]];
    let spine = polygon(&mut st, &path, false).unwrap();
    for f in [pipe, bar] {
        let s = sweep(&mut st, f, spine, Mode::Frenet).unwrap();
        assert!(st.check(s).ok() && st.explore(s, Kind::Solid).len() == 1);
        // the elbow at the last, slanting corner is there: just past it, on the outside
        let out = unit([-1.0, 1.0, 1.0], 0.0).unwrap();
        let c = nano_kernel::boolean::classify(&st, s, madd([40.0, 30.0, 50.0], out, 2.0), 1e-7).unwrap();
        assert_eq!(c, 1);
    }
}

/// A flat spine that turns both ways: the section keeps upright, V = A L.
#[test]
fn flat_spine_with_an_inflection() {
    let mut st = Store::new();
    let pts: Vec<V3> = (0..=24).map(|i| i as f64 / 24.0).map(|t| [15.0 * (t * TAU).sin(), 0.0, 60.0 * t]).collect();
    let c = fit::interp_curve(&mut st.g, &pts, 3).unwrap();
    let e = curve_edge(&mut st, c);
    let d = nano_kernel::eval::curve(&st.g, c, nano_kernel::eval::curve_domain(&st.g, c)[0]).d1;
    let f = disk(&mut st, pts[0], unit(d, 0.0).unwrap(), 2.0);
    let s = sweep(&mut st, f, e, Mode::Frenet).unwrap();
    let (v, want) = (mass::volume(&st, s).unwrap(), std::f64::consts::PI * 4.0 * curve_len(&st, c));
    assert!(st.check(s).ok() && (v - want).abs() < 1e-6 * want, "{v} {want}");
}

/// Sections with different numbers of edges: divided at each other's vertices.
#[test]
fn loft_of_unlike_sections() {
    let mut st = Store::new();
    let six: Vec<V3> = (0..6).map(|i| i as f64 * TAU / 6.0).map(|a| [12.0 * a.cos(), 12.0 * a.sin(), 0.0]).collect();
    let six = polygon(&mut st, &six, true).unwrap();
    let four = square(&mut st, [0.0, 0.0, 30.0], 10.0);
    for ruled in [true, false] {
        let s = loft(&mut st, &[six, four], ruled, true).unwrap();
        let v = mass::volume(&st, s).unwrap();
        // (OCCT, dividing the same way: 6702.0)
        assert!(st.check(s).ok() && (v - 6702.0).abs() < 0.05 * 6702.0, "{v}");
        eprintln!("six to four: {v} faces {}", st.explore(s, Kind::Face).len());
    }
    // a circle in two arcs to a square: as a whole circle
    let v = [[6.0, 0.0, 30.0], [-6.0, 0.0, 30.0]].map(|p| st.vertex(p, 0.0).unwrap());
    let e = [arc3(&mut st, v[0], [0.0, 6.0, 30.0], v[1]).unwrap(), arc3(&mut st, v[1], [0.0, -6.0, 30.0], v[0]).unwrap()];
    let two = st.wire(&e).unwrap();
    let whole = circle(&mut st, [0.0, 0.0, 30.0], [0.0, 0.0, 1.0], 6.0);
    let base = square(&mut st, [0.0; 3], 20.0);
    let v = [two, whole].map(|w| {
        let s = loft(&mut st, &[base, w], false, true).unwrap();
        assert!(st.check(s).ok() && st.explore(s, Kind::Face).len() == 6);
        mass::volume(&st, s).unwrap()
    });
    assert!((v[0] - v[1]).abs() < 1e-9 * v[1], "{v:?}");
}

/// A curve fitted to points stays with them in between, too (it swung out by 8 near the end).
#[test]
fn fitted_curve_between_its_points() {
    let mut st = Store::new();
    let at = |t: f64| [40.0 - 40.0 * t, 10.0 + 6.0 * (6.0 * t).sin(), 0.0];
    for n in 10..60 {
        let pts: Vec<V3> = (0..=n).map(|i| at(i as f64 / n as f64)).collect();
        let (c, e) = fit::approx_curve(&mut st.g, &pts, 3, 1e-3).unwrap();
        let far = (0..=600).map(|i| nano_kernel::eval::curve(&st.g, c, i as f64 / 600.0).p).map(|p| (p[1] - at((40.0 - p[0]) / 40.0)[1]).abs()).fold(0.0, f64::max);
        assert!(e <= 1e-3 && far < if n < 20 { 0.6 } else { 0.01 }, "{n}: {e} {far}");
    }
}
