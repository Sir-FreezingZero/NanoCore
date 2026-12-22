//! Milestone 4: Booleans against the OCCT-built synthetic models (same inputs).
mod common;
use common::*;
use nano_kernel::boolean::{boolean, classify, Op};
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}
fn bx(st: &mut Store, o: V3, x: f64, y: f64, z: f64) -> S {
    make_box(st, at(o), x, y, z).unwrap()
}

struct Case {
    name: &'static str,
    build: fn(&mut Store) -> nano_kernel::err::R<S>,
}

fn cases() -> Vec<Case> {
    vec![
        Case { name: "box_hole", build: |st| {
            let b = bx(st, [0.0; 3], 40.0, 40.0, 10.0);
            let c = cylinder(st, at([20.0, 20.0, -1.0]), 5.0, 12.0)?;
            boolean(st, Op::Cut, &[b, c], 0.0)
        }},
        Case { name: "coincident_boxes", build: |st| {
            let a = bx(st, [0.0; 3], 10.0, 10.0, 10.0);
            let b = bx(st, [10.0, 0.0, 0.0], 10.0, 10.0, 10.0);
            boolean(st, Op::Fuse, &[a, b], 0.0)
        }},
        Case { name: "partial_coincident", build: |st| {
            let a = bx(st, [0.0; 3], 10.0, 10.0, 10.0);
            let b = bx(st, [5.0, 5.0, 0.0], 10.0, 10.0, 10.0);
            boolean(st, Op::Fuse, &[a, b], 0.0)
        }},
        Case { name: "sphere_minus_box", build: |st| {
            let s = sphere(st, at([0.0; 3]), 10.0)?;
            let b = bx(st, [0.0; 3], 20.0, 20.0, 20.0);
            boolean(st, Op::Cut, &[s, b], 0.0)
        }},
        Case { name: "sphere_lens", build: |st| {
            let a = sphere(st, at([0.0; 3]), 10.0)?;
            let b = sphere(st, at([12.0, 0.0, 0.0]), 10.0)?;
            boolean(st, Op::Common, &[a, b], 0.0)
        }},
        Case { name: "tangent_cylinders", build: |st| {
            let a = cylinder(st, at([0.0; 3]), 5.0, 10.0)?;
            let b = cylinder(st, at([10.0, 0.0, 0.0]), 5.0, 10.0)?;
            boolean(st, Op::Fuse, &[a, b], 0.0)
        }},
        Case { name: "torus_cylinder_tangent", build: |st| {
            let t = torus(st, at([0.0; 3]), 10.0, 2.0)?;
            let c = cylinder(st, at([0.0, 0.0, -5.0]), 8.0, 10.0)?;
            boolean(st, Op::Fuse, &[t, c], 0.0)
        }},
    ]
}

#[test]
fn booleans_match_occt() {
    let mut fails = Vec::new();
    for c in cases() {
        let mut st = Store::new();
        let t0 = std::time::Instant::now();
        let r = (c.build)(&mut st);
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let s = match r {
            Ok(s) => s,
            Err(e) => {
                println!("{:24} ERROR {:?} ({ms:.1} ms)", c.name, e);
                fails.push(c.name);
                continue;
            }
        };
        let rf = Ref::load(&format!("synthetic/{}.step", c.name));
        let k = st.counts(s);
        let m = mass::props(&st, s).unwrap();
        let chk = nano_kernel::valid::check(&st, s);
        let (ev, ea) = (rel(m.volume, rf.num("volume")), rel(m.area, rf.num("area")));
        let counts = [k[Kind::Solid as usize], k[Kind::Face as usize], k[Kind::Edge as usize], k[Kind::Vertex as usize]];
        let occt = [rf.num("solids") as u32, rf.num("faces") as u32, rf.num("edges") as u32, rf.num("vertices") as u32];
        let ok = chk.ok() && ev < 1e-6 && ea < 1e-6;
        println!(
            "{:24} {} S/F/E/V {:?} (OCCT {:?}) valid {} vol {:.9} (OCCT {:.9}) rel {:.1e} area rel {:.1e} {:.1} ms",
            c.name, if ok { "PASS" } else { "FAIL" }, counts, occt, chk.ok(), m.volume, rf.num("volume"), ev, ea, ms
        );
        if !chk.ok() {
            println!("    {:?}", chk);
        }
        if !ok {
            fails.push(c.name);
        }
    }
    assert!(fails.is_empty(), "failed: {:?}", fails);
}

#[test]
fn point_in_solid() {
    let mut st = Store::new();
    let b = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
    let s = sphere(&mut st, at([0.0; 3]), 5.0).unwrap();
    let t = torus(&mut st, at([0.0; 3]), 10.0, 2.0).unwrap();
    let tol = 1e-7;
    let checks: Vec<(&str, S, V3, u8)> = vec![
        ("box centre", b, [5.0, 5.0, 5.0], 1),
        ("box outside", b, [15.0, 5.0, 5.0], 0),
        ("box face", b, [10.0, 5.0, 5.0], 2),
        ("box edge (ray hits edges)", b, [5.0, 5.0, 10.0], 2),
        ("box near corner inside", b, [9.999, 9.999, 9.999], 1),
        ("sphere inside", s, [1.0, 2.0, 3.0], 1),
        ("sphere surface", s, [3.0, 4.0, 0.0], 2),
        ("sphere outside", s, [3.0, 4.0, 0.1], 0),
        ("torus hole (outside)", t, [0.0, 0.0, 0.0], 0),
        ("torus tube", t, [10.0, 0.0, 1.0], 1),
        ("torus inner equator", t, [8.0, 0.0, 0.0], 2),
    ];
    for (name, sh, p, want) in checks {
        let got = classify(&st, sh, p, tol).unwrap();
        println!("{name:28} {:?} -> {got} (want {want})", p);
        assert_eq!(got, want, "{name}");
    }
    let _ = Kind::Face;
}

#[test]
#[ignore]
fn debug_case() {
    let name = std::env::var("CASE").unwrap_or("coincident_boxes".into());
    let c = cases().into_iter().find(|c| c.name == name).unwrap();
    let mut st = Store::new();
    let s = match (c.build)(&mut st) {
        Ok(s) => s,
        Err(e) => {
            println!("error {:?}", e);
            let f = S(e.entity());
            if f.kind() == Kind::Face {
                for u in nano_kernel::mass::uses(&st, f).unwrap() {
                    let ed = st.e[u.e.i()];
                    println!("  use e{} rev {} c {} t {:?} uv {:?} -> {:?} v {:?}", u.e.idx(), u.e.rev(), ed.c, ed.t, nano_kernel::eval::curve2(&st.g, u.c2, u.t0)[0], nano_kernel::eval::curve2(&st.g, u.c2, u.t1)[0], ed.v);
                }
            }
            return;
        }
    };
    for (i, f) in st.explore(s, Kind::Face).iter().enumerate() {
        let fd = st.f[f.i()];
        let mut es = Vec::new();
        st.walk(*f, &mut |x, path| {
            if x.kind() == Kind::Edge && path.last().map(|p| p.kind()) == Some(Kind::Wire) {
                let ed = st.e[x.i()];
                let (a, b) = (st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
                let (a, b) = if x.rev() { (b, a) } else { (a, b) };
                es.push(format!("e{}{} {:?}->{:?}", x.idx(), if x.rev() { "-" } else { "+" }, a.map(|v| (v * 100.0).round() / 100.0), b.map(|v| (v * 100.0).round() / 100.0)));
            }
        });
        println!("face {i} idx {} rev {} surf {} {:?}\n   {}", f.idx(), f.rev(), fd.s, st.g.surfs[fd.s as usize], es.join("\n   "));
    }
    println!("{:?}", nano_kernel::valid::check(&st, s));
}

fn vol(st: &Store, s: S) -> f64 {
    mass::props(st, s).unwrap().volume
}
fn area(st: &Store, s: S) -> f64 {
    mass::props(st, s).unwrap().area
}
fn valid(st: &Store, s: S) -> bool {
    nano_kernel::valid::check(st, s).ok()
}
fn solids(st: &Store, s: S) -> u32 {
    st.counts(s)[Kind::Solid as usize]
}

#[test]
fn analytic_cases() {
    let mut rows: Vec<(String, f64, f64, bool)> = Vec::new();
    let mut st = Store::new();
    let mut run = |name: &str, st: &mut Store, op: Op, a: S, b: S, want_v: f64, want_a: Option<f64>, want_solids: u32, tol: f64| {
        let t0 = std::time::Instant::now();
        let r = boolean(st, op, &[a, b], 0.0);
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        match r {
            Ok(s) => {
                let (v, ar) = (vol(st, s), area(st, s));
                let ok = rel(v, want_v) < tol && want_a.map_or(true, |w| rel(ar, w) < tol) && (want_v == 0.0 || valid(st, s)) && solids(st, s) == want_solids;
                println!("{:34} {} vol {:.10} (exact {:.10}) area {:.10} {} solids {} valid {} {:.1} ms", name, if ok { "PASS" } else { "FAIL" }, v, want_v, ar, want_a.map_or(String::new(), |w| format!("(exact {w:.10})")), solids(st, s), valid(st, s), ms);
                rows.push((name.to_string(), v, want_v, ok));
            }
            Err(e) => {
                println!("{name:34} ERROR {e:?}");
                rows.push((name.to_string(), f64::NAN, want_v, false));
            }
        }
    };
    let z = [0.0, 0.0, 1.0];
    // Steinmetz solid: common of two perpendicular cylinders of radius r (traced curves)
    let r = 2.0;
    let c1 = cylinder(&mut st, Frame { o: [0.0, 0.0, -5.0], x: [1.0, 0.0, 0.0], z }, r, 10.0).unwrap();
    let c2 = cylinder(&mut st, Frame { o: [-5.0, 0.0, 0.0], x: [0.0, 1.0, 0.0], z: [1.0, 0.0, 0.0] }, r, 10.0).unwrap();
    run("steinmetz (common, traced)", &mut st, Op::Common, c1, c2, 16.0 / 3.0 * r * r * r, Some(16.0 * r * r), 1, 1e-6);
    // fuse of the same cylinders: 2 * pi r^2 L - V_steinmetz
    run("cross of cylinders (fuse, traced)", &mut st, Op::Fuse, c1, c2, 2.0 * PI * r * r * 10.0 - 16.0 / 3.0 * r * r * r, None, 1, 1e-6);
    // box minus a sphere centred on its corner: 1/8 sphere removed
    let b = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
    let s = sphere(&mut st, at([0.0; 3]), 4.0).unwrap();
    run("box - corner sphere", &mut st, Op::Cut, b, s, 1000.0 - PI * 64.0 * 4.0 / 3.0 / 8.0, Some(600.0 - 3.0 * 4.0 * 4.0 * PI / 4.0 + 4.0 * PI * 16.0 / 8.0), 1, 1e-9);
    // identical boxes
    let b2 = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
    run("identical boxes fuse", &mut st, Op::Fuse, b, b2, 1000.0, Some(600.0), 1, 1e-12);
    run("identical boxes common", &mut st, Op::Common, b, b2, 1000.0, Some(600.0), 1, 1e-12);
    run("identical boxes cut (empty)", &mut st, Op::Cut, b, b2, 0.0, Some(0.0), 0, 1e-12);
    // disjoint boxes
    let far = bx(&mut st, [20.0, 0.0, 0.0], 5.0, 5.0, 5.0);
    run("disjoint fuse (2 solids)", &mut st, Op::Fuse, b, far, 1125.0, None, 2, 1e-12);
    run("disjoint common (empty)", &mut st, Op::Common, b, far, 0.0, Some(0.0), 0, 1e-12);
    run("disjoint cut (unchanged)", &mut st, Op::Cut, b, far, 1000.0, Some(600.0), 1, 1e-12);
    // touching at a face: cut leaves A, common is empty
    let nb = bx(&mut st, [10.0, 0.0, 0.0], 10.0, 10.0, 10.0);
    run("face-touching cut", &mut st, Op::Cut, b, nb, 1000.0, Some(600.0), 1, 1e-12);
    run("face-touching common (empty)", &mut st, Op::Common, b, nb, 0.0, None, 0, 1e-12);
    // box inside box: cut leaves a void
    let inner = bx(&mut st, [3.0, 3.0, 3.0], 4.0, 4.0, 4.0);
    run("box with internal void (cut)", &mut st, Op::Cut, b, inner, 1000.0 - 64.0, Some(600.0 + 96.0), 1, 1e-12);
    // coaxial cone through a cylinder (circle sections on both)
    let cy = cylinder(&mut st, at([0.0, 0.0, 0.0]), 3.0, 10.0).unwrap();
    let co = cone(&mut st, at([0.0, 0.0, -2.0]), 6.0, 0.0, 12.0).unwrap();
    // common: cone part inside r <= 3 between z = 0 and 10: r(z) = 6 (10 - z) / 12 crosses 3 at z = 4
    let v_common = PI * 9.0 * 4.0 + PI / 3.0 * 6.0 * (9.0 + 0.0 + 0.0);
    run("cylinder & coaxial cone (common)", &mut st, Op::Common, cy, co, v_common, None, 1, 1e-9);
    // sphere through a box face (circle on a plane, cap)
    let s5 = sphere(&mut st, at([5.0, 5.0, 10.0]), 3.0).unwrap();
    run("box + sphere on face (fuse)", &mut st, Op::Fuse, b, s5, 1000.0 + 0.5 * 4.0 / 3.0 * PI * 27.0, Some(600.0 - PI * 9.0 + 2.0 * PI * 9.0), 1, 1e-9);
    let bad: Vec<&String> = rows.iter().filter(|r| !r.3).map(|r| &r.0).collect();
    assert!(bad.is_empty(), "failed: {:?}", bad);
}

#[test]
fn fuzzy_section_split_general_history_determinism() {
    let mut st = Store::new();
    // fuzzy: a 1e-5 gap closes with fuzzy 1e-4 (one solid), stays open without
    let a = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
    let b = bx(&mut st, [10.00001, 0.0, 0.0], 10.0, 10.0, 10.0);
    let r0 = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let r1 = boolean(&mut st, Op::Fuse, &[a, b], 1e-4).unwrap();
    println!("gap 1e-5: fuse solids {} (no fuzzy), {} (fuzzy 1e-4), fuzzy result valid {}", solids(&st, r0), solids(&st, r1), valid(&st, r1));
    assert!(solids(&st, r0) == 2 && solids(&st, r1) == 1 && valid(&st, r1));
    // section of a box and a sphere: four circular arcs of radius 4 at the faces... here
    // the sphere (r 6) centred in the box (10) cuts every face in a circle of radius
    // sqrt(36 - 25) -> total length 6 * 2 pi sqrt(11)
    let s = sphere(&mut st, at([5.0, 5.0, 5.0]), 6.0).unwrap();
    let sec = boolean(&mut st, Op::Section, &[a, s], 0.0).unwrap();
    let mut l = 0.0;
    for e in st.explore(sec, Kind::Edge) {
        let ed = st.e[e.i()];
        for i in 0..40000 {
            let t0 = ed.t[0] + (ed.t[1] - ed.t[0]) * i as f64 / 40000.0;
            let t1 = ed.t[0] + (ed.t[1] - ed.t[0]) * (i + 1) as f64 / 40000.0;
            l += dist(nano_kernel::eval::curve(&st.g, ed.c, t0).p, nano_kernel::eval::curve(&st.g, ed.c, t1).p);
        }
    }
    let want = 6.0 * TAU * 11f64.sqrt();
    println!("section box/sphere: {} edges, length {:.9} (exact {:.9})", st.counts(sec)[Kind::Edge as usize], l, want);
    assert!(rel(l, want) < 1e-6);
    // split: box by an overlapping box -> two solids that share the cut face
    let c = bx(&mut st, [5.0, -1.0, -1.0], 10.0, 12.0, 12.0);
    let sp = boolean(&mut st, Op::Split, &[a, c], 0.0).map_err(|e| {
        println!("split error {:?}", e);
        let f = S(e.entity());
        println!("  surf {:?}", st.g.surfs[st.f[f.i()].s as usize]);
        for l in mass::uv_loops(&st, f, 1).unwrap() {
            println!("  loop {:?}", l.iter().map(|p| [(p[0] * 1000.0).round() / 1000.0, (p[1] * 1000.0).round() / 1000.0]).collect::<Vec<_>>());
        }
        e
    }).unwrap();
    let parts: Vec<f64> = st.kids(sp).iter().map(|p| vol(&st, *p)).collect();
    println!("split box by box: {} solids, volumes {:?}", parts.len(), parts);
    assert!(parts.len() == 2 && parts.iter().any(|v| (v - 500.0).abs() < 1e-9) && (parts.iter().sum::<f64>() - 1000.0).abs() < 1e-9);
    assert!(st.kids(sp).iter().all(|p| valid(&st, *p)));
    // general fuse: three solids (A-B, A&B, B-A)
    let gf = boolean(&mut st, Op::General, &[a, c], 0.0).unwrap();
    let mut parts: Vec<f64> = st.kids(gf).iter().map(|p| vol(&st, *p)).collect();
    parts.sort_by(|x, y| x.partial_cmp(y).unwrap());
    println!("general fuse box/box: {} solids, volumes {:?}", parts.len(), parts);
    assert!(parts.len() == 3 && (parts[0] - 500.0).abs() < 1e-9 && (parts[1] - 500.0).abs() < 1e-9 && (parts[2] - (1440.0 - 500.0)).abs() < 1e-9);
    // history: box_hole cut; the top face is Modified, the cylinder's caps Deleted
    let b = bx(&mut st, [0.0; 3], 40.0, 40.0, 10.0);
    let cy = cylinder(&mut st, at([20.0, 20.0, -1.0]), 5.0, 12.0).unwrap();
    let r = boolean(&mut st, Op::Cut, &[b, cy], 0.0).unwrap();
    let op = st.ops.len() as u32 - 1;
    let top = mass::face_uses(&st, b).into_iter().find(|f| {
        let e = nano_kernel::eval::surf(&st.g, st.f[f.i()].s, 0.0, 0.0);
        (e.p[2] - 10.0).abs() < 1e-12
    }).unwrap();
    let tt = st.f[top.i()].tag;
    let m = st.modified(op, tt);
    let caps: Vec<u32> = mass::face_uses(&st, cy).iter().filter(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], nano_kernel::geom::Surf::Plane { .. })).map(|f| st.f[f.i()].tag).collect();
    let deleted = caps.iter().all(|t| st.deleted(op, *t));
    let out_tags: Vec<u32> = mass::face_uses(&st, r).iter().map(|f| st.f[f.i()].tag).collect();
    println!("history: top face modified into {:?} (in result: {}), cylinder caps deleted: {}", m, m.iter().all(|t| out_tags.contains(t)), deleted);
    assert!(m.len() == 1 && out_tags.contains(&m[0]) && deleted);
    // determinism: the same inputs give the same state hash
    let h = |seed: u32| {
        let mut st = Store::new();
        let a = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
        let s = sphere(&mut st, at([5.0, 5.0, 10.0]), 3.0 + seed as f64 * 0.0).unwrap();
        boolean(&mut st, Op::Fuse, &[a, s], 0.0).unwrap();
        st.hash()
    };
    let (h1, h2) = (h(0), h(0));
    println!("determinism: state hash {h1:016x} == {h2:016x}");
    assert_eq!(h1, h2);
}

#[test]
#[ignore]
fn debug_more() {
    let mut st = Store::new();
    let a = bx(&mut st, [0.0; 3], 10.0, 10.0, 10.0);
    let b = bx(&mut st, [10.00001, 0.0, 0.0], 10.0, 10.0, 10.0);
    println!("gap fuse: {:?}", boolean(&mut st, Op::Fuse, &[a, b], 0.0).map(|s| (solids(&st, s), valid(&st, s))));
    println!("gap fuse fuzzy: {:?}", boolean(&mut st, Op::Fuse, &[a, b], 1e-4).map(|s| (solids(&st, s), valid(&st, s), nano_kernel::valid::check(&st, s))));
    let cy = cylinder(&mut st, at([0.0, 0.0, 0.0]), 3.0, 10.0).unwrap();
    let co = cone(&mut st, at([0.0, 0.0, -2.0]), 6.0, 0.0, 12.0).unwrap();
    let r = boolean(&mut st, Op::Common, &[cy, co], 0.0).unwrap();
    for (i, f) in mass::face_uses(&st, r).iter().enumerate() {
        println!("face {i} rev {} {:?} area {:.6}", f.rev(), st.g.surfs[st.f[f.i()].s as usize], mass::props(&st, *f).unwrap().area);
    }
    println!("{:?}", nano_kernel::valid::check(&st, r));
}

#[test]
#[ignore]
fn debug_cone_classify() {
    let mut st = Store::new();
    let co = cone(&mut st, at([0.0, 0.0, -2.0]), 6.0, 0.0, 12.0).unwrap();
    for p in [[3.0, 0.0, 7.0], [0.0, 3.0, 7.0], [-2.1, 2.1, 7.0], [0.0, 0.0, 7.0], [0.0, 0.0, 11.0], [1.0, 0.0, 0.0], [5.5, 0.0, -1.0]] {
        println!("{:?} -> {}", p, classify(&st, co, p, 1e-7).unwrap());
    }
    for f in mass::face_uses(&st, co) {
        println!("face rev {} {:?} loops {:?}", f.rev(), st.g.surfs[st.f[f.i()].s as usize], mass::uv_loops(&st, f, 1).unwrap().iter().map(|l| l.iter().map(|p| [(p[0] * 100.0).round() / 100.0, (p[1] * 100.0).round() / 100.0]).collect::<Vec<_>>()).collect::<Vec<_>>());
    }
}

/// Every Boolean result of this file written as STEP for independent validation by OCCT
/// (tools/occt_check_export.py target/step_out_m4).
#[test]
fn export_results_for_occt() {
    let dir = format!("{}/target/step_out_m4", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut vals = Vec::new();
    let mut extra: Vec<Case> = cases();
    extra.push(Case { name: "steinmetz", build: |st| {
        let z = [0.0, 0.0, 1.0];
        let c1 = cylinder(st, Frame { o: [0.0, 0.0, -5.0], x: [1.0, 0.0, 0.0], z }, 2.0, 10.0)?;
        let c2 = cylinder(st, Frame { o: [-5.0, 0.0, 0.0], x: [0.0, 1.0, 0.0], z: [1.0, 0.0, 0.0] }, 2.0, 10.0)?;
        boolean(st, Op::Common, &[c1, c2], 0.0)
    }});
    extra.push(Case { name: "cone_common", build: |st| {
        let cy = cylinder(st, at([0.0, 0.0, 0.0]), 3.0, 10.0)?;
        let co = cone(st, at([0.0, 0.0, -2.0]), 6.0, 0.0, 12.0)?;
        boolean(st, Op::Common, &[cy, co], 0.0)
    }});
    extra.push(Case { name: "box_void", build: |st| {
        let b = bx(st, [0.0; 3], 10.0, 10.0, 10.0);
        let i = bx(st, [3.0, 3.0, 3.0], 4.0, 4.0, 4.0);
        boolean(st, Op::Cut, &[b, i], 0.0)
    }});
    extra.push(Case { name: "box_sphere_fuse", build: |st| {
        let b = bx(st, [0.0; 3], 10.0, 10.0, 10.0);
        let s = sphere(st, at([5.0, 5.0, 10.0]), 3.0)?;
        boolean(st, Op::Fuse, &[b, s], 0.0)
    }});
    for c in extra {
        let mut st = Store::new();
        let s = (c.build)(&mut st).unwrap();
        let m = mass::props(&st, s).unwrap();
        let bytes = nano_kernel::step::write::export(&st, s, nano_kernel::step::write::Schema::Ap214).unwrap();
        std::fs::write(format!("{dir}/{}_ap214.step", c.name), &bytes).unwrap();
        vals.push(format!("\"{}\": [{:.17e}, {:.17e}]", c.name, m.volume, m.area));
        println!("{:24} {} bytes", c.name, bytes.len());
    }
    std::fs::write(format!("{dir}/values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
}
