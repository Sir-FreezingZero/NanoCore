//! Milestone 5: healing (sewing, wire gap fixing) and the extended validity checks.
mod common;
use common::*;
use nano_kernel::err::R;
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, boolean_on, Op};
use nano_kernel::build::*;
use nano_kernel::heal::{fix_wire, sew, unify};
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store, S};
use nano_kernel::xform::{shape, Tr};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}
fn valid(st: &Store, s: S) -> bool {
    nano_kernel::valid::check(st, s).ok()
}

/// Each face copied on its own (independent vertices and edges), optionally nudged.
fn explode(st: &mut Store, s: S, nudge: f64) -> Vec<S> {
    let fs = mass::face_uses(st, s);
    fs.iter().enumerate().map(|(i, f)| {
        let k = i as f64 + 1.0;
        let d = [nudge * (k * 0.37).sin(), nudge * (k * 0.71).cos(), nudge * (k * 1.13).sin()];
        shape(st, *f, &Tr::translate(d)).unwrap()
    }).collect()
}

#[test]
fn sewing() {
    let mut st = Store::new();
    let mut cases: Vec<(&str, S)> = vec![
        ("box", make_box(&mut st, at([0.0; 3]), 10.0, 20.0, 30.0).unwrap()),
        ("cylinder", cylinder(&mut st, at([0.0; 3]), 5.0, 12.0).unwrap()),
        ("sphere", sphere(&mut st, at([0.0; 3]), 7.0).unwrap()),
        ("torus", torus(&mut st, at([0.0; 3]), 10.0, 2.0).unwrap()),
    ];
    let b = make_box(&mut st, at([0.0; 3]), 40.0, 40.0, 10.0).unwrap();
    let c = cylinder(&mut st, at([20.0, 20.0, -1.0]), 5.0, 12.0).unwrap();
    cases.push(("box_hole (boolean)", boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap()));
    let bx = make_box(&mut st, at([0.0; 3]), 20.0, 20.0, 20.0).unwrap();
    let es = st.explore(bx, Kind::Edge);
    cases.push(("filleted box (26 faces)", blend(&mut st, bx, &es, Blend::Fillet(3.0), &[]).unwrap()));
    let mut fails = 0;
    for (name, s) in &cases {
        let m0 = mass::props(&st, *s).unwrap();
        for (nudge, tol, vtol) in [(0.0, 1e-7, 1e-12), (1e-5, 1e-4, 1e-4)] {
            let parts = explode(&mut st, *s, nudge);
            let n = parts.len();
            let t0 = std::time::Instant::now();
            let r = sew(&mut st, &parts, tol);
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            match r {
                Ok(x) => {
                    let m = mass::props(&st, x).unwrap();
                    let k = st.counts(x);
                    let ok = x.kind() == Kind::Solid && valid(&st, x) && rel(m.volume, m0.volume) < vtol + 3.0 * nudge * m0.area / m0.volume && k[Kind::Face as usize] as usize == n;
                    if !ok {
                        fails += 1;
                    }
                    println!("{} sew {name:24} {n} loose faces, gap {nudge:.0e}, tol {tol:.0e}: {:?} valid {} faces {} vol rel {:.1e} {ms:.1} ms", if ok { "PASS" } else { "FAIL" }, x.kind(), valid(&st, x), k[Kind::Face as usize], rel(m.volume, m0.volume));
                    if !valid(&st, x) {
                        println!("    {:?}", nano_kernel::valid::check(&st, x));
                    }
                }
                Err(e) => {
                    fails += 1;
                    println!("FAIL sew {name:24} ERROR {e:?}");
                }
            }
        }
    }
    // gaps larger than the tolerance stay open: a shell with free edges, not a solid
    let parts = explode(&mut st, cases[0].1, 1e-3);
    let open = sew(&mut st, &parts, 1e-5).unwrap();
    let k = st.counts(open);
    println!("gaps 1e-3 > tol 1e-5: kind {:?}, shells {}, solids {}", open.kind(), k[Kind::Shell as usize], k[Kind::Solid as usize]);
    assert!(k[Kind::Solid as usize] == 0);
    // an open box (one face missing) sews to one open shell
    let mut parts = explode(&mut st, cases[0].1, 0.0);
    parts.pop();
    let sh = sew(&mut st, &parts, 1e-7).unwrap();
    println!("open box: kind {:?}, faces {}, valid {}", sh.kind(), st.counts(sh)[Kind::Face as usize], valid(&st, sh));
    assert!(sh.kind() == Kind::Shell && st.counts(sh)[Kind::Face as usize] == 5 && valid(&st, sh));
    assert_eq!(fails, 0);
}

#[test]
fn gap_fixing() {
    let mut st = Store::new();
    // a 10 x 10 square from four separate segments, shuffled, two reversed, gaps 1e-5
    let seg = |st: &mut Store, a: V3, b: V3| {
        let va = st.vertex(a, 0.0).unwrap();
        let vb = st.vertex(b, 0.0).unwrap();
        line_edge(st, va, vb).unwrap()
    };
    let g = 1e-5;
    let e1 = seg(&mut st, [0.0, 0.0, 0.0], [10.0, 0.0, 0.0]);
    let e2 = seg(&mut st, [10.0 + g, g, 0.0], [10.0, 10.0, 0.0]);
    let e3 = seg(&mut st, [0.0, 10.0, 0.0], [10.0, 10.0 + g, 0.0]).flip();
    let e4 = seg(&mut st, [0.0, g, 0.0], [g, 10.0, 0.0]);
    let w = fix_wire(&mut st, &[e1, e3, e4, e2], 1e-4, 1e-4).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let a = mass::props(&st, f).unwrap().area;
    println!("gaps 1e-5 merged: {} edges, closed face area {:.9} (square 100), valid {}", st.kids(w).len(), a, valid(&st, f));
    assert!(st.kids(w).len() == 4 && (a - 100.0).abs() < 1e-3 && valid(&st, f));
    // gaps of 0.5 bridged by new edges
    let h = 0.5;
    let p1 = seg(&mut st, [0.0, 0.0, 0.0], [10.0, 0.0, 0.0]);
    let p2 = seg(&mut st, [10.0, h, 0.0], [10.0, 10.0, 0.0]);
    let p3 = seg(&mut st, [10.0 - h, 10.0, 0.0], [0.0, 10.0, 0.0]);
    let p4 = seg(&mut st, [0.0, 10.0 - h, 0.0], [0.0, h, 0.0]);
    let w = fix_wire(&mut st, &[p1, p2, p3, p4], 1e-4, 1.0).unwrap();
    let f = planar_face(&mut st, &[w]).unwrap();
    let a = mass::props(&st, f).unwrap().area;
    // the bridges run along the square's sides
    let want = 100.0;
    println!("gaps 0.5 bridged: {} edges, area {:.9} (expected {:.9}), valid {}", st.kids(w).len(), a, want, valid(&st, f));
    assert!(st.kids(w).len() == 8 && (a - want).abs() < 1e-9 && valid(&st, f));
    // a gap beyond max_gap is reported
    let q1 = seg(&mut st, [0.0, 0.0, 0.0], [10.0, 0.0, 0.0]);
    let q2 = seg(&mut st, [10.0, 3.0, 0.0], [0.0, 3.0, 0.0]);
    let r = fix_wire(&mut st, &[q1, q2], 1e-4, 1.0);
    println!("gap 3 > max 1: {:?}", r.as_ref().err().map(|e| e.code()));
    assert!(r.is_err());
}

#[test]
fn validity_detects_defects() {
    let mut st = Store::new();
    // bow-tie wire on a plane: crossing edges
    let p = [[0.0, 0.0, 0.0], [10.0, 10.0, 0.0], [10.0, 0.0, 0.0], [0.0, 10.0, 0.0]];
    let vs: Vec<S> = p.iter().map(|x| st.vertex(*x, 0.0).unwrap()).collect();
    let es: Vec<S> = (0..4).map(|k| line_edge(&mut st, vs[k], vs[(k + 1) % 4]).unwrap()).collect();
    let w = st.wire(&es).unwrap();
    let s = st.g.plane(Frame::WORLD).unwrap();
    let bow = face_auto(&mut st, s, &[w], 0.0).unwrap();
    let r1 = nano_kernel::valid::check(&st, bow);
    // a hole crossing the outer loop
    let outer = polygon(&mut st, &[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0], [0.0, 10.0, 0.0]], true).unwrap();
    let hole = polygon(&mut st, &[[5.0, 5.0, 0.0], [5.0, 15.0, 0.0], [8.0, 15.0, 0.0], [8.0, 5.0, 0.0]], true).unwrap();
    let s2 = st.g.plane(Frame::WORLD).unwrap();
    let crossing = face_auto(&mut st, s2, &[outer, hole], 0.0).unwrap();
    let r2 = nano_kernel::valid::check(&st, crossing);
    // inside-out solid: every face of a box reversed
    let b = make_box(&mut st, at([0.0; 3]), 5.0, 5.0, 5.0).unwrap();
    let fl: Vec<S> = mass::face_uses(&st, b).iter().map(|f| f.flip()).collect();
    let sh = st.shell(&fl).unwrap();
    let inv = st.solid(&[sh]).unwrap();
    let r3 = nano_kernel::valid::check(&st, inv);
    // a tiny edge
    let a = st.vertex([0.0, 0.0, 0.0], 1e-5).unwrap();
    let bb = st.vertex([1e-6, 0.0, 0.0], 1e-5).unwrap();
    let ln = st.g.line([0.0; 3], [1.0, 0.0, 0.0]).unwrap();
    let tiny = st.edge(ln, 0.0, 1e-6, a, bb, 1e-5).unwrap();
    let r4 = nano_kernel::valid::check(&st, tiny);
    println!("bow-tie: self_intersections {}; hole crossing outer: {}; inside-out solid: {}; tiny edge: small_edges {}", r1.self_intersections, r2.self_intersections, r3.inside_out, r4.small_edges);
    println!("  {:?}", r2);
    assert!(r1.self_intersections > 0 && !r1.ok());
    assert!(r2.self_intersections > 0 && !r2.ok());
    assert!(r3.inside_out == 1 && !r3.ok());
    assert!(r4.small_edges == 1 && !r4.ok());
}

/// Round walls cut open at their side, in two pieces that meet at the seam: one face again,
/// on the surface with its seam turned into the opening.
#[test]
fn unify_across_a_seam() {
    for (name, make) in [
        ("cylinder", (|st: &mut Store| cylinder(st, at([0.0, 0.0, -5.0]), 4.0, 10.0)) as fn(&mut Store) -> R<S>),
        ("cone", |st| cone(st, at([0.0, 0.0, -5.0]), 5.0, 3.0, 10.0)),
        ("ball without its poles", |st| {
            let b = sphere(st, at([0.0; 3]), 4.0)?;
            let mid = make_box(st, at([-5.0, -5.0, -3.0]), 10.0, 10.0, 6.0)?;
            boolean_on(st, Op::Common, b, &[mid])
        }),
    ] {
        let st = &mut Store::new();
        let round = make(st).unwrap();
        // the opening: opposite the seam, a quarter of the way round
        let gap = make_box(st, Frame { o: [0.0, 0.0, -9.0], x: [-core::f64::consts::FRAC_1_SQRT_2, core::f64::consts::FRAC_1_SQRT_2, 0.0], z: [0.0, 0.0, 1.0] }, 9.0, 9.0, 18.0).unwrap();
        // and split along the seam's side by a plane, put back together
        let half = make_box(st, at([-9.0, 0.0, -9.0]), 18.0, 9.0, 18.0).unwrap();
        let open = boolean_on(st, Op::Cut, round, &[gap]).unwrap();
        let a = boolean_on(st, Op::Cut, open, &[half]).unwrap();
        let b = boolean_on(st, Op::Common, open, &[half]).unwrap();
        let whole = boolean_on(st, Op::Fuse, a, &[b]).unwrap();
        let one = unify(st, whole).unwrap();
        assert!(valid(st, one), "{name}");
        let n = |st: &Store, s: S| st.explore(s, Kind::Face).len();
        assert_eq!(n(st, one), 5, "{name}");
        let (v, w) = (mass::props(st, open).unwrap().volume, mass::props(st, one).unwrap().volume);
        assert!((v - w).abs() < 1e-9 * v, "{name}: {v} {w}");
    }
}
