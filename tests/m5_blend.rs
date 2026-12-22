//! Milestone 5: fillets and chamfers against OCCT and analytic values.
mod common;
use common::*;
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::eval;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}
fn mid(st: &Store, e: S) -> V3 {
    let ed = st.e[e.i()];
    eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).p
}
/// Edges whose midpoint satisfies `f`.
fn edges_where(st: &Store, s: S, f: &dyn Fn(V3) -> bool) -> Vec<S> {
    st.explore(s, Kind::Edge).into_iter().filter(|e| st.e[e.i()].c != u32::MAX && f(mid(st, *e))).collect()
}

struct Out {
    name: String,
    ok: bool,
}

fn report(st: &Store, name: &str, r: nano_kernel::err::R<S>, want_v: f64, want_a: Option<f64>, faces: Option<u32>, tol: f64, ms: f64, out: &mut Vec<Out>) -> Option<S> {
    match r {
        Ok(s) => {
            let m = mass::props(st, s).unwrap();
            let chk = nano_kernel::valid::check(st, s);
            let k = st.counts(s);
            let ok = chk.ok() && rel(m.volume, want_v) < tol && want_a.map_or(true, |a| rel(m.area, a) < tol) && faces.map_or(true, |f| f == k[Kind::Face as usize]);
            println!(
                "{} {name:34} F/E/V {}/{}/{}{} valid {} vol {:.9} (want {:.9}, rel {:.1e}) area {:.9}{} {:.1} ms",
                if ok { "PASS" } else { "FAIL" }, k[Kind::Face as usize], k[Kind::Edge as usize], k[Kind::Vertex as usize],
                faces.map_or(String::new(), |f| format!(" (want F {f})")), chk.ok(), m.volume, want_v, rel(m.volume, want_v), m.area,
                want_a.map_or(String::new(), |a| format!(" (want {a:.9}, rel {:.1e})", rel(m.area, a))), ms
            );
            if !chk.ok() {
                println!("    {:?}", chk);
            }
            out.push(Out { name: name.into(), ok });
            Some(s)
        }
        Err(e) => {
            println!("FAIL {name:34} ERROR {:?}", e);
            out.push(Out { name: name.into(), ok: false });
            None
        }
    }
}

fn timed<T>(f: impl FnOnce() -> T) -> (T, f64) {
    let t = std::time::Instant::now();
    let r = f();
    (r, t.elapsed().as_secs_f64() * 1e3)
}

#[test]
fn fillets_and_chamfers() {
    let mut out = Vec::new();
    // OCCT references: all twelve edges of a 20 cube
    for (name, b, file) in [("fillet_box r 3", Blend::Fillet(3.0), "fillet_box"), ("small_fillet r 0.05", Blend::Fillet(0.05), "small_fillet"), ("chamfer_box d 2", Blend::Chamfer(2.0, 2.0), "chamfer_box")] {
        let mut st = Store::new();
        let bx = make_box(&mut st, at([0.0; 3]), 20.0, 20.0, 20.0).unwrap();
        let es = st.explore(bx, Kind::Edge);
        let rf = Ref::load(&format!("synthetic/{file}.step"));
        let (r, ms) = timed(|| blend(&mut st, bx, &es, b, &[]));
        report(&st, &format!("{name} (OCCT)"), r, rf.num("volume"), Some(rf.num("area")), Some(rf.num("faces") as u32), 1e-6, ms, &mut out);
    }
    let r = 2.0;
    let k = 1.0 - PI / 4.0;
    // one edge of a 10 x 20 x 30 box (along z at x = 10, y = 20): removes k r^2 L
    {
        let mut st = Store::new();
        let bx = make_box(&mut st, at([0.0; 3]), 10.0, 20.0, 30.0).unwrap();
        let e = edges_where(&st, bx, &|p| (p[0] - 10.0).abs() < 1e-9 && (p[1] - 20.0).abs() < 1e-9);
        let (res, ms) = timed(|| blend(&mut st, bx, &e, Blend::Fillet(r), &[]));
        let want_a = 2200.0 - 2.0 * r * 30.0 - 2.0 * k * r * r + 2.0 * PI * r / 4.0 * 30.0;
        report(&st, "single box edge fillet", res, 6000.0 - k * r * r * 30.0, Some(want_a), Some(7), 1e-12, ms, &mut out);
        // chamfer the same edge with distances 2 and 3, and with distance 2 at 30 degrees
        let (res, ms) = timed(|| blend(&mut st, bx, &e, Blend::Chamfer(2.0, 3.0), &[]));
        report(&st, "single edge chamfer 2 x 3", res, 6000.0 - 3.0 * 30.0, None, Some(7), 1e-12, ms, &mut out);
        let (res, ms) = timed(|| blend(&mut st, bx, &e, Blend::ChamferAngle(2.0, PI / 6.0), &[]));
        report(&st, "single edge chamfer 2 @ 30 deg", res, 6000.0 - 0.5 * 2.0 * 2.0 * (PI / 6.0).tan() * 30.0, None, Some(7), 1e-12, ms, &mut out);
        // two edges sharing a vertex (the cuts meet in a mitre)
        let e2 = edges_where(&st, bx, &|p| ((p[0] - 10.0).abs() < 1e-9 && (p[1] - 20.0).abs() < 1e-9) || ((p[0] - 10.0).abs() < 1e-9 && (p[2] - 30.0).abs() < 1e-9));
        let (res, ms) = timed(|| blend(&mut st, bx, &e2, Blend::Fillet(r), &[]));
        // both strips minus their overlap at the corner: the overlap is the corner cube
        // region outside both cylinders: r^3 - 2 (pi r^2 / 4) r + (16 - 8 sqrt 2)/... use
        // the exact Steinmetz-type value: overlap = r^3 (1 - pi/2 + 2/3)
        let overlap = r * r * r * (1.0 - PI / 2.0 + 2.0 / 3.0);
        report(&st, "two edges at a vertex (mitre)", res, 6000.0 - k * r * r * 30.0 - k * r * r * 20.0 + overlap, None, None, 1e-9, ms, &mut out);
    }
    // cylinder top rim: torus fillet, volume by Pappus
    {
        let (rr, h) = (5.0, 12.0);
        let mut st = Store::new();
        let cy = cylinder(&mut st, at([0.0; 3]), rr, h).unwrap();
        let e = edges_where(&st, cy, &|p| (p[2] - h).abs() < 1e-9);
        let (res, ms) = timed(|| blend(&mut st, cy, &e, Blend::Fillet(r), &[]));
        // removed corner region in the meridian: square r x r minus quarter disc
        let sq_c = rr - r / 2.0;
        let qd_c = rr - r + 4.0 * r / (3.0 * PI);
        let area = r * r - PI * r * r / 4.0;
        let cen = (r * r * sq_c - PI * r * r / 4.0 * qd_c) / area;
        report(&st, "cylinder rim fillet (torus)", res, PI * rr * rr * h - TAU * cen * area, None, Some(4), 1e-12, ms, &mut out);
        let (res, ms) = timed(|| blend(&mut st, cy, &e, Blend::Chamfer(1.0, 1.0), &[]));
        let tri_c = rr - 1.0 / 3.0;
        report(&st, "cylinder rim chamfer (cone)", res, PI * rr * rr * h - TAU * tri_c * 0.5, None, Some(4), 1e-12, ms, &mut out);
    }
    // concave edge of an L block: the fillet adds k r^2 L
    {
        let mut st = Store::new();
        let a = make_box(&mut st, at([0.0; 3]), 20.0, 10.0, 10.0).unwrap();
        let b = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 20.0).unwrap();
        let l = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
        let v0 = mass::props(&st, l).unwrap().volume;
        let e = edges_where(&st, l, &|p| (p[0] - 10.0).abs() < 1e-9 && (p[2] - 10.0).abs() < 1e-9);
        let (res, ms) = timed(|| blend(&mut st, l, &e, Blend::Fillet(r), &[]));
        report(&st, "concave L-block edge fillet", res, v0 + k * r * r * 10.0, None, None, 1e-12, ms, &mut out);
        let (res, ms) = timed(|| blend(&mut st, l, &e, Blend::Chamfer(r, r), &[]));
        report(&st, "concave L-block edge chamfer", res, v0 + 0.5 * r * r * 10.0, None, None, 1e-12, ms, &mut out);
    }
    // the box with a hole: fillet the hole's top rim (concave? no: convex rim between
    // the top face and the hole wall)
    {
        let mut st = Store::new();
        let b = make_box(&mut st, at([0.0; 3]), 40.0, 40.0, 10.0).unwrap();
        let c = cylinder(&mut st, at([20.0, 20.0, -1.0]), 5.0, 12.0).unwrap();
        let bh = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
        let v0 = mass::props(&st, bh).unwrap().volume;
        let e = edges_where(&st, bh, &|p| (p[2] - 10.0).abs() < 1e-9 && ((p[0] - 20.0).powi(2) + (p[1] - 20.0).powi(2) - 25.0).abs() < 1e-6);
        let (res, ms) = timed(|| blend(&mut st, bh, &e, Blend::Fillet(1.0), &[]));
        // removed meridian region: square minus quarter disc, at radius 5 + ...: centroid
        let (rr, r1) = (5.0, 1.0);
        let area = r1 * r1 * (1.0 - PI / 4.0);
        let cen = (r1 * r1 * (rr + r1 / 2.0) - PI * r1 * r1 / 4.0 * (rr + r1 - 4.0 * r1 / (3.0 * PI))) / area;
        report(&st, "hole rim fillet (after a cut)", res, v0 - TAU * cen * area, None, None, 1e-12, ms, &mut out);
    }
    // tangent-chain propagation: one top edge of a plate with rounded corners selects the
    // whole outline (4 lines, 4 arcs); removed volume: straight runs + Pappus on the arcs
    {
        let mut st = Store::new();
        let p = make_box(&mut st, at([0.0; 3]), 60.0, 40.0, 8.0).unwrap();
        let vert = edges_where(&st, p, &|m| m[2] > 3.9 && m[2] < 4.1);
        let p = blend(&mut st, p, &vert, Blend::Fillet(8.0), &[]).unwrap();
        let v0 = mass::props(&st, p).unwrap().volume;
        let one = edges_where(&st, p, &|m| (m[2] - 8.0).abs() < 1e-9 && (m[1]).abs() < 1e-9);
        let (res, ms) = timed(|| blend(&mut st, p, &one, Blend::Fillet(1.0), &[]));
        let (rr, r1) = (8.0, 1.0);
        let area = r1 * r1 * (1.0 - PI / 4.0);
        let cen = (r1 * r1 * (rr - r1 / 2.0) - PI * r1 * r1 / 4.0 * (rr - r1 + 4.0 * r1 / (3.0 * PI))) / area;
        let straight = 2.0 * (60.0 - 16.0) + 2.0 * (40.0 - 16.0);
        report(&st, "outline fillet (tangent chain)", res, v0 - area * straight - TAU * cen * area, None, Some(18), 1e-12, ms, &mut out);
    }
    // errors: a radius larger than the faces allow, a seam edge
    {
        let mut st = Store::new();
        let bx = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
        let e = edges_where(&st, bx, &|p| (p[0] - 10.0).abs() < 1e-9 && (p[1] - 10.0).abs() < 1e-9);
        let r1 = blend(&mut st, bx, &e, Blend::Fillet(-1.0), &[]);
        let sp = sphere(&mut st, at([0.0; 3]), 5.0).unwrap();
        let seam = st.explore(sp, Kind::Edge).into_iter().find(|e| st.e[e.i()].c != u32::MAX).unwrap();
        let r2 = blend(&mut st, sp, &[seam], Blend::Fillet(1.0), &[]);
        println!("errors: negative radius {:?}, seam edge {:?}", r1.as_ref().err().map(|e| e.code()), r2.as_ref().err().map(|e| e.code()));
        out.push(Out { name: "errors".into(), ok: r1.is_err() && r2.is_err() });
    }
    let bad: Vec<&String> = out.iter().filter(|o| !o.ok).map(|o| &o.name).collect();
    assert!(bad.is_empty(), "failed: {:?}", bad);
}

#[cfg(feature = "debug")]
#[test]
#[ignore]
fn debug_rim() {
    let mut st = Store::new();
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 12.0).unwrap();
    // the tool by hand: profile E (5,12), P1 (3,12), arc centre (3,10), P2 (5,10)
    let v = [[5.0, 0.0, 12.0], [3.0, 0.0, 12.0], [5.0, 0.0, 10.0]].map(|p| st.vertex(p, 0.0).unwrap());
    let e1 = line_edge(&mut st, v[0], v[1]).unwrap();
    let m = [3.0 + 2.0 * (PI / 4.0).cos(), 0.0, 10.0 + 2.0 * (PI / 4.0).sin()];
    let e2 = arc3(&mut st, v[1], m, v[2]).unwrap();
    let e3 = line_edge(&mut st, v[2], v[0]).unwrap();
    let w = st.wire(&[e1, e2, e3]).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let tool = revolve(&mut st, f, [0.0; 3], [0.0, 0.0, 1.0], TAU).unwrap();
    println!("tool valid {:?} vol {}", nano_kernel::valid::check(&st, tool).ok(), mass::props(&st, tool).unwrap().volume);
    for f in mass::face_uses(&st, tool) {
        println!("  tool face {:?}", st.g.surfs[st.f[f.i()].s as usize]);
    }
    for f in mass::face_uses(&st, cy) {
        println!("  cyl face {:?}", st.g.surfs[st.f[f.i()].s as usize]);
    }
    let r = boolean(&mut st, Op::Cut, &[cy, tool], 0.0);
    println!("cut: {:?}", r.map(|s| (nano_kernel::valid::check(&st, s).ok(), mass::props(&st, s).unwrap().volume)));
    #[allow(static_mut_refs)]
    for h in unsafe { nano_kernel::boolean::DEBUG.iter() } {
        println!("  half e{}{} v{}->v{} uv {:?} -> {:?} t {:?}", h.0 & 0x0fffffff, if h.0 & 0x10000000 != 0 { "-" } else { "+" }, h.1, h.2, h.3, h.4, h.5);
    }
}

#[cfg(feature = "debug")]
#[test]
#[ignore]
fn debug_mitre() {
    let mut st = Store::new();
    let cube: f64 = std::env::var("CUBE").ok().and_then(|x| x.parse().ok()).unwrap_or(0.0);
    let dims: Vec<f64> = std::env::var("BOX").unwrap_or("10,20,30".into()).split(',').map(|x| x.parse().unwrap()).collect();
    let org: Vec<f64> = std::env::var("ORG").unwrap_or("0,0,0".into()).split(',').map(|x| x.parse().unwrap()).collect();
    let bx = if cube > 0.0 { make_box(&mut st, at([0.0; 3]), cube, cube, cube).unwrap() } else { make_box(&mut st, at([org[0], org[1], org[2]]), dims[0], dims[1], dims[2]).unwrap() };
    let rr: f64 = std::env::var("R").ok().and_then(|x| x.parse().ok()).unwrap_or(2.0);
    let which = std::env::var("WHICH").unwrap_or("mitre".into());
    let e2 = if which == "mitre" {
        edges_where(&st, bx, &|p| ((p[0] - 10.0).abs() < 1e-9 && (p[1] - 20.0).abs() < 1e-9) || ((p[0] - 10.0).abs() < 1e-9 && (p[2] - 30.0).abs() < 1e-9))
    } else {
        st.explore(bx, Kind::Edge)
    };
    let b = if which == "chamfer" { Blend::Chamfer(rr, rr) } else { Blend::Fillet(rr) };
    let r = blend(&mut st, bx, &e2, b, &[]);
    println!("result {:?}", r);
    #[allow(static_mut_refs)]
    for (v, src) in unsafe { nano_kernel::boolean::VSRC.iter() } {
        if *v == 98 || *v == 160 { println!("  v{v} source {src}"); }
    }
    for v in [92usize, 93, 94, 95, 98] {
        if v < st.v.len() {
            println!("  v{v} {:?} tol {:e}", st.v[v].p, st.v[v].tol);
        }
    }
    #[allow(static_mut_refs)]
    let last = S(unsafe { nano_kernel::blend::LAST });
    if r.is_err() && last.0 != 0 {
        println!("{:?}", nano_kernel::valid::check(&st, last));
        for (i, f) in mass::face_uses(&st, last).iter().enumerate() {
            let mut es = Vec::new();
            st.walk(*f, &mut |x, path| {
                if x.kind() == Kind::Edge && path.last().map(|p| p.kind()) == Some(Kind::Wire) {
                    let ed = st.e[x.i()];
                    let (a, b) = (st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
                    let (a, b) = if x.rev() { (b, a) } else { (a, b) };
                    es.push(format!("e{} {:?}->{:?}", x.idx(), a.map(|v| (v * 100.0).round() / 100.0), b.map(|v| (v * 100.0).round() / 100.0)));
                }
            });
            let sf = st.g.surfs[st.f[f.i()].s as usize];
            let kind = match sf { nano_kernel::geom::Surf::Plane { f } => format!("plane n {:?} o {:?}", f.z, f.o), nano_kernel::geom::Surf::Cyl { f, .. } => format!("cyl axis {:?} at {:?}", f.z, f.o), _ => "other".into() };
            println!("face {i} rev {} {kind}\n   {}", f.rev(), es.join("\n   "));
        }
        let rep = nano_kernel::valid::check(&st, last);
        if let Some(e) = rep.first {
            let ent = S(e.entity());
            if ent.kind() == Kind::Edge {
                let ed = st.e[ent.i()];
                println!("bad edge {:?} {:?}->{:?} c {:?}", ent.idx(), st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p, st.g.curves[ed.c as usize]);
                for f in mass::face_uses(&st, last) {
                    if st.explore(f, Kind::Edge).iter().any(|x| x.idx() == ent.idx()) {
                        println!("  used by face {:?}", st.g.surfs[st.f[f.i()].s as usize]);
                    }
                }
            }
        }
    }
    #[allow(static_mut_refs)]
    for h in unsafe { nano_kernel::boolean::DEBUG.iter() } {
        println!("  half e{}{} v{}->v{} uv {:?} -> {:?} t {:?}", h.0 & 0x0fffffff, if h.0 & 0x10000000 != 0 { "-" } else { "+" }, h.1, h.2, h.3, h.4, h.5);
    }
    #[allow(static_mut_refs)]
    for (e, o, sp) in unsafe { nano_kernel::boolean::SPLITS.iter() } {
        let ed = st.e[*e as usize];
        let (a, b) = (st.v[ed.v[0] as usize].p, st.v[ed.v[1] as usize].p);
        if ed.c != u32::MAX && (a[0] - 10.0).abs() < 1e-9 && (b[0] - 10.0).abs() < 1e-9 {
            println!("  edge {e} owner {o} {:?}->{:?} splits {:?}", a, b, sp);
        }
    }
}

#[test]
#[ignore]
fn debug_11752() {
    let mut st = Store::new();
    let bytes = std::fs::read(format!("{}/tests/models/external/pythonocc__11752.stp", env!("CARGO_MANIFEST_DIR"))).unwrap();
    let s = nano_kernel::step::read::import(&mut st, &bytes).unwrap();
    let rep = nano_kernel::valid::check(&st, s);
    let f = S(rep.first.unwrap().entity());
    println!("face {:?} surf {:?}", f.idx(), st.g.surfs[st.f[f.i()].s as usize]);
    for u in mass::uses(&st, f).unwrap() {
        let ed = st.e[u.e.i()];
        let a = eval::curve2(&st.g, u.c2, u.t0)[0];
        let b = eval::curve2(&st.g, u.c2, u.t1)[0];
        let m = eval::curve2(&st.g, u.c2, 0.5 * (u.t0 + u.t1))[0];
        println!("  e{} wire {} c {:?} {:.4?} -> {:.4?} mid {:.4?} tol {:.1e}", u.e.idx(), u.wire, matches!(st.g.curves2[u.c2 as usize], nano_kernel::geom::Curve2::Line { .. }), a, b, m, ed.tol);
    }
}

/// Fillet / chamfer / transform / sewing results as STEP for independent validation by
/// OCCT (tools/occt_check_export.py target/step_out_m5).
#[test]
fn export_results_for_occt() {
    let dir = format!("{}/target/step_out_m5", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut st = Store::new();
    let mut out: Vec<(&str, S)> = Vec::new();
    let cube = make_box(&mut st, at([0.0; 3]), 20.0, 20.0, 20.0).unwrap();
    let es = st.explore(cube, Kind::Edge);
    out.push(("fillet_box", blend(&mut st, cube, &es, Blend::Fillet(3.0), &[]).unwrap()));
    out.push(("chamfer_box", blend(&mut st, cube, &es, Blend::Chamfer(2.0, 2.0), &[]).unwrap()));
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 12.0).unwrap();
    let rim = edges_where(&st, cy, &|p| (p[2] - 12.0).abs() < 1e-9);
    out.push(("rim_fillet", blend(&mut st, cy, &rim, Blend::Fillet(2.0), &[]).unwrap()));
    let a = make_box(&mut st, at([0.0; 3]), 20.0, 10.0, 10.0).unwrap();
    let b = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 20.0).unwrap();
    let l = boolean(&mut st, Op::Fuse, &[a, b], 0.0).unwrap();
    let e = edges_where(&st, l, &|p| (p[0] - 10.0).abs() < 1e-9 && (p[2] - 10.0).abs() < 1e-9);
    out.push(("concave_fillet", blend(&mut st, l, &e, Blend::Fillet(2.0), &[]).unwrap()));
    let fb = out[0].1;
    out.push(("mirrored_fillet_box", nano_kernel::xform::shape(&mut st, fb, &nano_kernel::xform::Tr::mirror([1.0, 0.0, 0.0], [0.6, 0.8, 0.0])).unwrap()));
    out.push(("scaled_rim_fillet", nano_kernel::xform::shape(&mut st, out[2].1, &nano_kernel::xform::Tr::scale([0.0; 3], 3.0)).unwrap()));
    let mut vals = Vec::new();
    for (name, s) in out {
        let m = mass::props(&st, s).unwrap();
        let bytes = nano_kernel::step::write::export(&st, s, nano_kernel::step::write::Schema::Ap214).unwrap();
        std::fs::write(format!("{dir}/{name}_ap214.step"), &bytes).unwrap();
        vals.push(format!("\"{}\": [{:.17e}, {:.17e}]", name, m.volume, m.area));
    }
    std::fs::write(format!("{dir}/values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
}

/// All edges of a 20 x 30 x 40 box filleted / chamfered at many sizes, against the closed
/// forms: V = abc - k s^2 sum(L - 2s) - 8 c s^3 with k = 1 - pi/4, c = 1 - pi/6 (fillet)
/// or k = 1/2, c = 5/6 (chamfer).
#[test]
fn size_sweep() {
    let (a, b, c) = (20.0, 30.0, 40.0);
    let mut fails = Vec::new();
    for (name, k, cc) in [("fillet", 1.0 - PI / 4.0, 1.0 - PI / 6.0), ("chamfer", 0.5, 5.0 / 6.0)] {
        for s in [0.01, 0.3, 1.0, 1.7, 2.5, 3.3, 4.0, 5.5, 7.25, 9.0] {
            let mut st = Store::new();
            let bx = make_box(&mut st, at([1.0, -2.0, 3.0]), a, b, c).unwrap();
            let es = st.explore(bx, Kind::Edge);
            let bl = if name == "fillet" { Blend::Fillet(s) } else { Blend::Chamfer(s, s) };
            let want = a * b * c - k * s * s * 4.0 * ((a - 2.0 * s) + (b - 2.0 * s) + (c - 2.0 * s)) - 8.0 * cc * s * s * s;
            match blend(&mut st, bx, &es, bl, &[]) {
                Ok(r) => {
                    let v = mass::props(&st, r).unwrap().volume;
                    let ok = nano_kernel::valid::check(&st, r).ok() && rel(v, want) < 1e-9 && st.counts(r)[Kind::Face as usize] == 26;
                    if !ok {
                        fails.push(format!("{name} {s}: vol rel {:.1e} valid {}", rel(v, want), nano_kernel::valid::check(&st, r).ok()));
                    }
                }
                Err(e) => fails.push(format!("{name} {s}: {e:?}")),
            }
        }
    }
    println!("size sweep: {} of 20 failed {:?}", fails.len(), fails);
    assert!(fails.is_empty());
}

#[cfg(feature = "debug")]
#[test]
#[ignore]
fn debug_plate() {
    let mut st = Store::new();
    let p = make_box(&mut st, at([0.0; 3]), 60.0, 40.0, 8.0).unwrap();
    let vert = st.explore(p, Kind::Edge).into_iter().filter(|e| { let a = st.v[st.e[e.i()].v[0] as usize].p; let b = st.v[st.e[e.i()].v[1] as usize].p; (a[2] - b[2]).abs() > 7.0 }).collect::<Vec<_>>();
    let p = blend(&mut st, p, &vert, Blend::Fillet(8.0), &[]).unwrap();
    let only_arcs = std::env::var("ARCS").is_ok();
    let rims: Vec<S> = st.explore(p, Kind::Edge).into_iter().filter(|e| {
        let ed = st.e[e.i()];
        if ed.c == u32::MAX { return false; }
        let m = mid(&st, *e);
        (m[2] - 8.0).abs() < 1e-9 && (!only_arcs || matches!(st.g.curves[ed.c as usize], nano_kernel::geom::Curve::Conic { .. }))
    }).take(1).collect();
    println!("selected {} edge(s)", rims.len());
    let r = blend(&mut st, p, &rims, Blend::Fillet(1.0), &[]);
    println!("result {:?}", r);
    #[allow(static_mut_refs)]
    let last = S(unsafe { nano_kernel::blend::LAST });
    if r.is_err() && last.0 != 0 {
        println!("{:?}", nano_kernel::valid::check(&st, last));
    }
}
