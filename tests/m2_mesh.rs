//! Milestone 2: tessellation is watertight, consistently oriented and within deflection.
use nano_kernel::build::*;
use nano_kernel::{eval, mass};
use nano_kernel::math::*;
use nano_kernel::mesh::{cdt, tessellate};
use nano_kernel::topo::{Store, S};

fn check_mesh(st: &Store, s: S, name: &str, defl: f64, ang: f64) {
    let t0 = std::time::Instant::now();
    let m = tessellate(st, s, defl, ang).unwrap();
    let ms = t0.elapsed().as_secs_f64() * 1e3;
    let (open, bad) = m.manifold_errors();
    let exact = mass::props(st, s).unwrap().volume;
    let mv = m.volume();
    // deviation: each triangle centroid projected onto its face's exact surface
    let mut worst: f64 = 0.0;
    for fr in &m.faces {
        let f = S(fr[0]);
        let sf = st.f[f.i()].s;
        let loops = mass::uv_loops(st, f, 2).unwrap();
        let mut r = [f64::MAX, f64::MIN, f64::MAX, f64::MIN];
        for p in loops.iter().flatten() {
            r = [r[0].min(p[0]), r[1].max(p[0]), r[2].min(p[1]), r[3].max(p[1])];
        }
        for t in fr[1]..fr[1] + fr[2] {
            let p = |k: usize| { let i = m.tri[3 * t as usize + k] as usize; [m.pos[3 * i] as f64, m.pos[3 * i + 1] as f64, m.pos[3 * i + 2] as f64] };
            let c = scale(add(add(p(0), p(1)), p(2)), 1.0 / 3.0);
            worst = worst.max(eval::project_surf(&st.g, sf, r, c).2);
        }
    }
    println!(
        "{:12} defl {:<6} tris {:>6} verts {:>6} open {} bad {} vol {:.6} exact {:.6} (rel {:.1e}) max centroid dev {:.4} time {:.2} ms",
        name, defl, m.tri.len() / 3, m.pos.len() / 3, open, bad, mv, exact, (mv - exact).abs() / exact, worst, ms
    );
    assert_eq!((open, bad), (0, 0), "{} not watertight", name);
    assert!(mv > 0.0 && (mv - exact).abs() / exact < 0.05, "{} mesh volume", name);
    assert!(worst <= defl, "{} deviation {}", name, worst);
}

#[test]
fn primitives_watertight_within_deflection() {
    let mut st = Store::new();
    let f = Frame::WORLD;
    let b = make_box(&mut st, f, 10.0, 20.0, 30.0).unwrap();
    let c = cylinder(&mut st, f, 5.0, 12.0).unwrap();
    let k = cone(&mut st, f, 6.0, 2.0, 10.0).unwrap();
    let kp = cone(&mut st, f, 6.0, 0.0, 10.0).unwrap();
    let sp = sphere(&mut st, f, 7.0).unwrap();
    let to = torus(&mut st, f, 10.0, 2.0).unwrap();
    for defl in [0.1, 0.01] {
        check_mesh(&st, b, "box", defl, 0.5);
        check_mesh(&st, c, "cylinder", defl, 0.5);
        check_mesh(&st, k, "cone", defl, 0.5);
        check_mesh(&st, kp, "pointed cone", defl, 0.5);
        check_mesh(&st, sp, "sphere", defl, 0.5);
        check_mesh(&st, to, "torus", defl, 0.5);
    }
}

#[test]
fn complex_profiles() {
    let mut st = Store::new();
    // star with a hole, extruded
    let pts: Vec<V3> = (0..24).map(|i| {
        let r = if i % 2 == 0 { 10.0 } else { 4.0 };
        let a = i as f64 * PI / 12.0;
        [a.cos() * r, a.sin() * r, 0.0]
    }).collect();
    let w = polygon(&mut st, &pts, true).unwrap();
    let hv = st.vertex([2.0, 0.0, 0.0], 0.0).unwrap();
    let he = arc_edge(&mut st, Frame::WORLD, 2.0, 0.0, TAU, hv, hv).unwrap();
    let hw = st.wire(&[he]).unwrap();
    let face = planar_face(&mut st, &[w, hw]).unwrap();
    let s = extrude(&mut st, face, [0.0, 0.0, 5.0]).unwrap();
    check_mesh(&st, s, "star+hole", 0.01, 0.3);
    // revolved B-spline profile (surface of revolution) and a partial revolve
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
    check_mesh(&st, s, "vase", 0.01, 0.3);
    let s = revolve(&mut st, pf, [0.0; 3], [0.0, 0.0, 1.0], 2.0).unwrap();
    check_mesh(&st, s, "vase 2 rad", 0.01, 0.3);
    // sphere wedge (poles shared by caps)
    let n = st.vertex([0.0, 0.0, 2.0], 0.0).unwrap();
    let so = st.vertex([0.0, 0.0, -2.0], 0.0).unwrap();
    let arc = arc3(&mut st, so, [2.0, 0.0, 0.0], n).unwrap();
    let ax = line_edge(&mut st, n, so).unwrap();
    let w = st.wire(&[arc, ax]).unwrap();
    let hd = planar_face(&mut st, &[w]).unwrap();
    let s = revolve(&mut st, hd, [0.0; 3], [0.0, 0.0, 1.0], 2.0).unwrap();
    check_mesh(&st, s, "wedge", 0.01, 0.3);
}

#[test]
fn cdt_handles_holes_and_collinear_points() {
    // square with square hole and collinear boundary points
    let mut p: Vec<V2> = Vec::new();
    for i in 0..4 { p.push([i as f64, 0.0]); }
    for i in 0..4 { p.push([4.0, i as f64]); }
    for i in 0..4 { p.push([4.0 - i as f64, 4.0]); }
    for i in 0..4 { p.push([0.0, 4.0 - i as f64]); }
    let n = p.len();
    let mut segs: Vec<[u32; 2]> = (0..n).map(|i| [i as u32, ((i + 1) % n) as u32]).collect();
    let h = [[1.0, 1.0], [1.0, 3.0], [3.0, 3.0], [3.0, 1.0]];
    for (k, q) in h.iter().enumerate() {
        p.push(*q);
        segs.push([(n + k) as u32, (n + (k + 1) % 4) as u32]);
    }
    p.push([0.5, 0.5]);
    p.push([2.0, 2.0]); // inside the hole: must not be used
    let t = cdt(&p, &segs).unwrap();
    let area: f64 = t.iter().map(|v| {
        let (a, b, c) = (p[v[0] as usize], p[v[1] as usize], p[v[2] as usize]);
        0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))
    }).sum();
    println!("cdt triangles {} area {}", t.len(), area);
    assert!((area - 12.0).abs() < 1e-12);
    assert!(t.iter().all(|v| !v.contains(&((p.len() - 1) as u32))));
}
