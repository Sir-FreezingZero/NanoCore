//! Milestone 7: minimum distance, closest point and ray casting against analytic values.
mod common;
use common::*;
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::query::{closest, distance, ray};
use nano_kernel::topo::{Kind, Store, S};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}
fn along_x(o: V3) -> Frame {
    Frame { o, x: [0.0, 1.0, 0.0], z: [1.0, 0.0, 0.0] }
}

/// (name, kernel distance) for tools/occt_m7.py
fn record(out: &mut Vec<String>, name: &str, d: f64) {
    out.push(format!("\"{}\": {:.17e}", name, d));
}

#[test]
fn distances() {
    let mut st = Store::new();
    let mut fails = Vec::new();
    let mut vals = Vec::new();
    let mut chk = |st: &Store, name: &str, a: S, b: S, want: f64, tol: f64, vals: &mut Vec<String>| {
        let t = std::time::Instant::now();
        match distance(st, a, b) {
            Ok(n) => {
                let ms = t.elapsed().as_secs_f64() * 1e3;
                let consistent = (dist(n.pa, n.pb) - n.d).abs() < 1e-12 * (1.0 + n.d);
                let ok = (n.d - want).abs() <= tol * (1.0 + want) && consistent;
                println!("{} {name:44} d {:.12} (want {:.12}, err {:.1e}) {:?}/{:?} {:.1} ms", if ok { "PASS" } else { "FAIL" }, n.d, want, (n.d - want).abs(), n.sa.kind(), n.sb.kind(), ms);
                if !ok {
                    fails.push(name.to_string());
                }
                record(vals, name, n.d);
            }
            Err(e) => {
                println!("FAIL {name:44} {:?}", e);
                fails.push(name.to_string());
            }
        }
    };
    let b1 = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let b2 = make_box(&mut st, at([15.0, 2.0, 3.0]), 10.0, 10.0, 10.0).unwrap();
    chk(&st, "box_box_faces", b1, b2, 5.0, 1e-12, &mut vals);
    let b3 = make_box(&mut st, at([13.0, 14.0, 15.0]), 5.0, 5.0, 5.0).unwrap();
    chk(&st, "box_box_corners", b1, b3, (9.0f64 + 16.0 + 25.0).sqrt(), 1e-12, &mut vals);
    let b4 = make_box(&mut st, at([15.0, 15.0, -3.0]), 5.0, 5.0, 20.0).unwrap();
    chk(&st, "box_box_edges", b1, b4, 50f64.sqrt(), 1e-12, &mut vals);
    let s1 = sphere(&mut st, at([0.0; 3]), 4.0).unwrap();
    let s2 = sphere(&mut st, at([7.0, 8.0, 9.0]), 3.0).unwrap();
    chk(&st, "sphere_sphere", s1, s2, (49.0f64 + 64.0 + 81.0).sqrt() - 7.0, 1e-10, &mut vals);
    let s3 = sphere(&mut st, at([20.0, 5.0, 5.0]), 3.0).unwrap();
    chk(&st, "box_sphere", b1, s3, 7.0, 1e-10, &mut vals);
    let c1 = cylinder(&mut st, at([0.0, 0.0, -10.0]), 2.0, 20.0).unwrap();
    let c2 = cylinder(&mut st, along_x([-10.0, 8.0, 0.0]), 2.0, 20.0).unwrap();
    chk(&st, "skew_cylinders", c1, c2, 4.0, 1e-10, &mut vals);
    let tor = torus(&mut st, at([0.0; 3]), 10.0, 2.0).unwrap();
    let s4 = sphere(&mut st, at([0.0, 0.0, 6.0]), 1.0).unwrap();
    chk(&st, "torus_sphere_on_axis", tor, s4, (100.0f64 + 36.0).sqrt() - 3.0, 1e-10, &mut vals);
    let co = cone(&mut st, at([0.0; 3]), 5.0, 0.0, 10.0).unwrap();
    let s5 = sphere(&mut st, at([10.0, 0.0, 5.0]), 1.0).unwrap();
    // sphere centre to the cone's slant line through (5,0,0) and (0,0,10)
    let sl = { let d = [-5.0, 0.0, 10.0]; let w = [5.0, 0.0, 5.0]; len(cross(d, w)) / len(d) };
    chk(&st, "cone_sphere", co, s5, sl - 1.0, 1e-10, &mut vals);
    // overlapping and nested
    let b5 = make_box(&mut st, at([5.0, 5.0, 5.0]), 10.0, 10.0, 10.0).unwrap();
    chk(&st, "box_box_overlap", b1, b5, 0.0, 1e-12, &mut vals);
    let inner = make_box(&mut st, at([4.0, 4.0, 4.0]), 2.0, 2.0, 2.0).unwrap();
    chk(&st, "box_inside_box", b1, inner, 0.0, 1e-12, &mut vals);
    // edge and vertex shapes
    let e = st.explore(b3, Kind::Edge)[0];
    let v = st.explore(b3, Kind::Vertex)[0];
    let pv = st.v[v.i()].p;
    let dv = ((pv[0] - 10.0).max(0.0).powi(2) + (pv[1] - 10.0).max(0.0).powi(2) + (pv[2] - 10.0).max(0.0).powi(2)).sqrt();
    chk(&st, "vertex_box", v, b1, dv, 1e-12, &mut vals);
    let _ = e;
    let w = polygon(&mut st, &[[-5.0, -5.0, 7.0], [5.0, 5.0, 7.0]], false).unwrap();
    let line = st.kids(w)[0];
    chk(&st, "line_sphere", line, s1, 3.0, 1e-10, &mut vals);
    // closest point
    let n = closest(&mut st, tor, [0.0, 0.0, 5.0]).unwrap();
    let want = (100.0f64 + 25.0).sqrt() - 2.0;
    let ok = (n.d - want).abs() < 1e-10 && (len([n.pa[0], n.pa[1], 0.0]) - (10.0 - 2.0 * 10.0 / 125f64.sqrt())).abs() < 1e-8;
    println!("{} closest point on torus to (0,0,5): d {:.12} (want {:.12}) at {:?}", if ok { "PASS" } else { "FAIL" }, n.d, want, n.pa);
    if !ok {
        fails.push("closest torus".into());
    }
    record(&mut vals, "closest_torus", n.d);
    let n = closest(&mut st, b1, [12.0, 5.0, -2.0]).unwrap();
    let ok = (n.d - 8f64.sqrt()).abs() < 1e-12 && dist(n.pa, [10.0, 5.0, 0.0]) < 1e-9 && n.sa.kind() == Kind::Edge;
    println!("{} closest point on box edge: d {:.12} at {:?} on {:?}", if ok { "PASS" } else { "FAIL" }, n.d, n.pa, n.sa.kind());
    if !ok {
        fails.push("closest box".into());
    }
    // Boolean result: drilled plate, point above the hole
    let plate = make_box(&mut st, at([-10.0, -10.0, 0.0]), 20.0, 20.0, 4.0).unwrap();
    let pin = cylinder(&mut st, at([0.0, 0.0, -1.0]), 3.0, 6.0).unwrap();
    let holed = boolean(&mut st, Op::Cut, &[plate, pin], 0.0).unwrap();
    let n = closest(&mut st, holed, [0.0, 0.0, 2.0]).unwrap();
    let ok = (n.d - 3.0).abs() < 1e-10;
    println!("{} closest point from the hole axis to the hole wall: d {:.12}", if ok { "PASS" } else { "FAIL" }, n.d);
    if !ok {
        fails.push("hole".into());
    }
    let dir = format!("{}/target", env!("CARGO_MANIFEST_DIR"));
    std::fs::write(format!("{dir}/m7_values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
    assert!(fails.is_empty(), "{:?}", fails);
}

#[test]
fn rays() {
    let mut st = Store::new();
    let mut ok = true;
    let mut rep = |name: &str, got: Vec<f64>, want: &[f64]| {
        let good = got.len() == want.len() && got.iter().zip(want).all(|(a, b)| (a - b).abs() < 1e-10);
        println!("{} {name:36} hits {:?} (want {:?})", if good { "PASS" } else { "FAIL" }, got.iter().map(|x| (x * 1e9).round() / 1e9).collect::<Vec<_>>(), want);
        ok &= good;
    };
    let sp = sphere(&mut st, at([0.0; 3]), 5.0).unwrap();
    let h = ray(&st, sp, [-10.0, 1.0, 2.0], [1.0, 0.0, 0.0], 100.0).unwrap();
    rep("sphere chord", h.iter().map(|x| x.t).collect(), &[10.0 - 20f64.sqrt(), 10.0 + 20f64.sqrt()]);
    let h = ray(&st, sp, [-10.0, 0.0, 5.0], [1.0, 0.0, 0.0], 100.0).unwrap();
    let tg = h.len() == 1 && h[0].tangent;
    rep("sphere tangent (one touching hit)", h.iter().map(|x| x.t).collect(), if tg { &[10.0] } else { &[-1.0] });
    let bx = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let h = ray(&st, bx, [-5.0, 3.0, 4.0], [1.0, 0.0, 0.0], 100.0).unwrap();
    rep("box through two faces", h.iter().map(|x| x.t).collect(), &[5.0, 15.0]);
    let h = ray(&st, bx, [-5.0, 3.0, 4.0], [1.0, 0.0, 0.0], 10.0).unwrap();
    rep("box, ray stops inside", h.iter().map(|x| x.t).collect(), &[5.0]);
    let tor = torus(&mut st, at([0.0; 3]), 10.0, 2.0).unwrap();
    let h = ray(&st, tor, [-20.0, 0.0, 0.0], [1.0, 0.0, 0.0], 100.0).unwrap();
    rep("torus, 4 hits", h.iter().map(|x| x.t).collect(), &[8.0, 12.0, 28.0, 32.0]);
    // drilled plate: a ray down the hole misses; a ray beside it hits top and bottom
    let plate = make_box(&mut st, at([-10.0, -10.0, 0.0]), 20.0, 20.0, 4.0).unwrap();
    let pin = cylinder(&mut st, at([0.0, 0.0, -1.0]), 3.0, 6.0).unwrap();
    let holed = boolean(&mut st, Op::Cut, &[plate, pin], 0.0).unwrap();
    let h = ray(&st, holed, [1.0, 1.0, 10.0], [0.0, 0.0, -1.0], 100.0).unwrap();
    rep("down the hole", h.iter().map(|x| x.t).collect(), &[]);
    let h = ray(&st, holed, [5.0, 1.0, 10.0], [0.0, 0.0, -1.0], 100.0).unwrap();
    rep("beside the hole", h.iter().map(|x| x.t).collect(), &[6.0, 10.0]);
    let h = ray(&st, holed, [-10.0, 0.5, 2.0], [1.0, 0.0, 0.0], 100.0).unwrap();
    let x = (9.0f64 - 0.25).sqrt();
    rep("across the hole", h.iter().map(|x| x.t).collect(), &[0.0, 10.0 - x, 10.0 + x, 20.0]);
    assert!(ok);
}

#[test]
fn adjacency() {
    use nano_kernel::query::ancestors;
    let mut st = Store::new();
    let b = make_box(&mut st, at([0.0; 3]), 1.0, 2.0, 3.0).unwrap();
    let e = st.explore(b, Kind::Edge)[0];
    let v = st.explore(b, Kind::Vertex)[0];
    let f = st.explore(b, Kind::Face)[0];
    let fe = ancestors(&st, b, e, Kind::Face).unwrap();
    let ev = ancestors(&st, b, v, Kind::Edge).unwrap();
    let fv = ancestors(&st, b, v, Kind::Face).unwrap();
    let sf = ancestors(&st, b, f, Kind::Solid).unwrap();
    println!("box: faces of an edge {}, edges of a vertex {}, faces of a vertex {}, solids of a face {}", fe.len(), ev.len(), fv.len(), sf.len());
    assert_eq!((fe.len(), ev.len(), fv.len(), sf.len()), (2, 3, 3, 1));
    // a seam edge belongs to one face (used twice); the sphere's pole vertex to 2 edges
    let c = cylinder(&mut st, at([0.0; 3]), 1.0, 2.0).unwrap();
    let seam = st.explore(c, Kind::Edge).into_iter().find(|e| matches!(st.g.curves[st.e[e.i()].c as usize], nano_kernel::geom::Curve::Line { .. })).unwrap();
    assert_eq!(ancestors(&st, c, seam, Kind::Face).unwrap().len(), 1);
}
