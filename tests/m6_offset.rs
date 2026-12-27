//! Milestone 6: offsets, hollow solids, thickening and draft against analytic values.
mod common;
use common::*;
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::eval;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::offset::{draft, hollow, offset, thicken, Join};
use nano_kernel::topo::{Kind, Store, S};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}
/// Faces whose centre-ish point (surface at the middle of the first edge's pcurve range)
/// satisfies f: we use the face's sample point from the mesh-free test below.
fn faces_where(st: &Store, s: S, f: &dyn Fn(V3, V3) -> bool) -> Vec<S> {
    let mut out = Vec::new();
    for fu in mass::face_uses(st, s) {
        let sf = st.f[fu.i()].s;
        let w = st.kids(fu.fwd())[0];
        // average of the wire's edge midpoints, and the surface normal there
        let mut c = [0.0; 3];
        let mut n = 0.0;
        for e in st.kids(w) {
            let ed = st.e[e.i()];
            if ed.c == u32::MAX {
                continue;
            }
            c = add(c, eval::curve(&st.g, ed.c, 0.5 * (ed.t[0] + ed.t[1])).p);
            n += 1.0;
        }
        let c = scale(c, 1.0 / n);
        let (u, v, _) = eval::invert(&st.g, sf, c, None, [-1e9, 1e9, -1e9, 1e9]);
        let e = eval::surf(&st.g, sf, u, v);
        let mut nn = unit(eval::normal(&e), 1e-300).unwrap();
        if fu.rev() {
            nn = scale(nn, -1.0);
        }
        if f(c, nn) {
            out.push(fu);
        }
    }
    out
}

fn check(st: &Store, name: &str, s: nano_kernel::err::R<S>, vol: f64, faces: Option<u32>, tol: f64, fails: &mut Vec<String>) -> Option<S> {
    match s {
        Ok(s) => {
            let m = mass::props(st, s).unwrap();
            let chk = nano_kernel::valid::check(st, s);
            let k = st.counts(s);
            let ok = chk.ok() && rel(m.volume, vol) < tol && faces.map_or(true, |f| f == k[Kind::Face as usize]);
            println!(
                "{} {name:44} F/E/V {}/{}/{}{} valid {} vol {:.10} (want {:.10}, rel {:.1e})",
                if ok { "PASS" } else { "FAIL" },
                k[Kind::Face as usize],
                k[Kind::Edge as usize],
                k[Kind::Vertex as usize],
                faces.map_or(String::new(), |f| format!(" (want F {f})")),
                chk.ok(),
                m.volume,
                vol,
                rel(m.volume, vol)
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
            println!("FAIL {name:44} ERROR {:?}", e);
            fails.push(name.into());
            None
        }
    }
}

/// Box a x b x c with all edges filleted at s (closed form from tests/m5_blend.rs).
fn fillet_box_vol(a: f64, b: f64, c: f64, s: f64) -> f64 {
    let k = 1.0 - PI / 4.0;
    let cc = 1.0 - PI / 6.0;
    a * b * c - k * s * s * 4.0 * ((a - 2.0 * s) + (b - 2.0 * s) + (c - 2.0 * s)) - 8.0 * cc * s * s * s
}

#[test]
fn offsets() {
    let mut fails = Vec::new();
    let mut st = Store::new();
    let (a, b, c) = (10.0, 20.0, 30.0);
    let bx = make_box(&mut st, at([0.0; 3]), a, b, c).unwrap();
    let r = offset(&mut st, bx, 2.0, Join::Intersection);
    check(&st, "box +2, intersection join", r, 14.0 * 24.0 * 34.0, Some(6), 1e-12, &mut fails);
    let r = offset(&mut st, bx, -2.0, Join::Intersection);
    check(&st, "box -2", r, 6.0 * 16.0 * 26.0, Some(6), 1e-12, &mut fails);
    // Minkowski sum with a ball (Steiner): V + A d + pi d^2 (a + b + c) + 4/3 pi d^3
    let d = 2.0;
    let steiner = a * b * c + 2.0 * (a * b + b * c + c * a) * d + PI * d * d * (a + b + c) + 4.0 / 3.0 * PI * d * d * d;
    let r = offset(&mut st, bx, d, Join::Arc);
    check(&st, "box +2, arc join (rolling ball)", r, steiner, Some(26), 1e-12, &mut fails);
    // cylinder R 5 H 10 offset by 1 with arcs: cylinder R+1 + end slabs + two rim tori
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 10.0).unwrap();
    let (rr, h, d) = (5.0, 10.0, 1.0);
    let want = PI * (rr + d) * (rr + d) * h + 2.0 * PI * rr * rr * d + 2.0 * TAU * (rr + 4.0 * d / (3.0 * PI)) * PI * d * d / 4.0;
    let r = offset(&mut st, cy, d, Join::Arc);
    check(&st, "cylinder +1, arc join", r, want, Some(5), 1e-12, &mut fails);
    let r = offset(&mut st, cy, -1.0, Join::Arc);
    check(&st, "cylinder -1", r, PI * 16.0 * 8.0, Some(3), 1e-12, &mut fails);
    let sp = sphere(&mut st, at([1.0, 2.0, 3.0]), 4.0).unwrap();
    let r = offset(&mut st, sp, 1.5, Join::Arc);
    check(&st, "sphere +1.5", r, 4.0 / 3.0 * PI * 5.5f64.powi(3), Some(1), 1e-12, &mut fails);
    let r = offset(&mut st, sp, -1.5, Join::Arc);
    check(&st, "sphere -1.5", r, 4.0 / 3.0 * PI * 2.5f64.powi(3), Some(1), 1e-12, &mut fails);
    // filleted box offset outward: every edge is a tangent junction; result = the larger
    // box with fillet radius r + d
    let es = st.explore(bx, Kind::Edge);
    let fb = blend(&mut st, bx, &es, Blend::Fillet(2.0), &[]).unwrap();
    let r = offset(&mut st, fb, 1.5, Join::Arc);
    check(&st, "filleted box +1.5 (radius 2 -> 3.5)", r, fillet_box_vol(13.0, 23.0, 33.0, 3.5), Some(26), 1e-12, &mut fails);
    let r = offset(&mut st, fb, -1.0, Join::Arc);
    check(&st, "filleted box -1 (radius 2 -> 1)", r, fillet_box_vol(8.0, 18.0, 28.0, 1.0), Some(26), 1e-12, &mut fails);
    // L-block offset inward with arcs: the reflex edge gets a concave fillet of radius 1
    let l1 = make_box(&mut st, at([0.0; 3]), 20.0, 10.0, 10.0).unwrap();
    let l2 = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 20.0).unwrap();
    let l = boolean(&mut st, Op::Fuse, &[l1, l2], 0.0).unwrap();
    let r = offset(&mut st, l, -1.0, Join::Intersection);
    check(&st, "L-block -1, intersection join", r, 1792.0, Some(8), 1e-12, &mut fails);
    let r = offset(&mut st, l, -1.0, Join::Arc);
    check(&st, "L-block -1, arc join (concave fillet)", r, 1792.0 + 8.0 * (1.0 - PI / 4.0), Some(9), 1e-12, &mut fails);
    let r = offset(&mut st, l, 1.0, Join::Intersection);
    check(&st, "L-block +1, intersection join", r, 22.0 * 12.0 * 12.0 + 12.0 * 12.0 * 10.0, Some(8), 1e-12, &mut fails);
    // errors: a sphere offset through its centre
    let e = offset(&mut st, sp, -5.0, Join::Arc).unwrap_err();
    println!("sphere -5: {:?}", e.code());
    assert!(fails.is_empty(), "{:?}", fails);
}

#[test]
fn hollow_and_thicken() {
    let mut fails = Vec::new();
    let mut st = Store::new();
    let bx = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let top = faces_where(&st, bx, &|c, _| (c[2] - 10.0).abs() < 1e-9);
    let r = hollow(&mut st, bx, &top, 1.0, Join::Arc);
    check(&st, "box hollow t 1, top open", r, 1000.0 - 8.0 * 8.0 * 9.0, Some(11), 1e-12, &mut fails);
    let r = hollow(&mut st, bx, &[], 1.0, Join::Arc);
    check(&st, "box hollow t 1, closed (void)", r, 1000.0 - 512.0, Some(12), 1e-12, &mut fails);
    let two = faces_where(&st, bx, &|c, _| (c[2] - 10.0).abs() < 1e-9 || c[0].abs() < 1e-9);
    let r = hollow(&mut st, bx, &two, 1.0, Join::Arc);
    check(&st, "box hollow t 1, top and side open", r, 1000.0 - 9.0 * 8.0 * 9.0, Some(10), 1e-12, &mut fails);
    let r = hollow(&mut st, bx, &top, -1.0, Join::Intersection);
    check(&st, "box outward walls t 1, top open (the rim level with the opening, as OCCT's)", r, 12.0 * 12.0 * 11.0 - 1000.0, None, 1e-12, &mut fails);
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 10.0).unwrap();
    let top = faces_where(&st, cy, &|c, _| (c[2] - 10.0).abs() < 1e-9);
    let r = hollow(&mut st, cy, &top, 1.0, Join::Arc);
    check(&st, "cylinder cup t 1", r, PI * 25.0 * 10.0 - PI * 16.0 * 9.0, Some(5), 1e-12, &mut fails);
    // thicken: a planar square, a cylinder's side, a spherical cap
    let w = polygon(&mut st, &[[0.0; 3], [4.0, 0.0, 0.0], [4.0, 4.0, 0.0], [0.0, 4.0, 0.0]], true).unwrap();
    let sq = planar_face(&mut st, &[w]).unwrap();
    let r = thicken(&mut st, sq, 2.0);
    check(&st, "thicken square 4x4 by 2", r, 32.0, Some(6), 1e-12, &mut fails);
    let r = thicken(&mut st, sq, -2.0);
    check(&st, "thicken square by -2", r, 32.0, Some(6), 1e-12, &mut fails);
    let side = faces_where(&st, cy, &|c, n| n[2].abs() < 1e-9 && c[2] > -1.0)[0];
    let r = thicken(&mut st, side, 1.0);
    check(&st, "thicken cylinder side by 1 (tube)", r, PI * (36.0 - 25.0) * 10.0, Some(4), 1e-10, &mut fails);
    let r = thicken(&mut st, side, -1.0);
    let tube = check(&st, "thicken cylinder side by -1", r, PI * (25.0 - 16.0) * 10.0, Some(4), 1e-10, &mut fails);
    // the end walls are flat rings: planes, not ruled B-splines (a Boolean against the
    // part's own end plane must see one plane, not two surfaces lying on each other)
    if let Some(t) = tube {
        let kinds: Vec<&str> = mass::face_uses(&st, t).iter().map(|f| match st.g.surfs[st.f[f.i()].s as usize] { nano_kernel::geom::Surf::Plane { .. } => "plane", nano_kernel::geom::Surf::Cyl { .. } => "cyl", _ => "other" }).collect();
        assert_eq!(kinds.iter().filter(|k| **k == "plane").count(), 2, "{:?}", kinds);
        assert!(!kinds.contains(&"other"), "{:?}", kinds);
    }
    let ball = sphere(&mut st, at([0.0; 3]), 5.0).unwrap();
    let cut = make_box(&mut st, at([-10.0, -10.0, 3.0]), 20.0, 20.0, 20.0).unwrap();
    let cap_solid = boolean(&mut st, Op::Common, &[ball, cut], 0.0).unwrap();
    let cap = faces_where(&st, cap_solid, &|_, _| true).into_iter().find(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], nano_kernel::geom::Surf::Sphere { .. })).unwrap();
    let cth = 3.0 / 5.0; // cos of the cap's half angle
    let r = thicken(&mut st, cap, 1.0);
    check(&st, "thicken spherical cap by 1", r, TAU / 3.0 * (1.0 - cth) * (216.0 - 125.0), Some(3), 1e-9, &mut fails);
    assert!(fails.is_empty(), "{:?}", fails);
}

#[test]
fn drafts() {
    let mut fails = Vec::new();
    let mut st = Store::new();
    let z = [0.0, 0.0, 1.0];
    let bx = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let sides = faces_where(&st, bx, &|_, n| n[2].abs() < 1e-9);
    let a = 5f64.to_radians();
    let frustum = |s0: f64, s1: f64, h: f64| h / 3.0 * (s0 * s0 + s1 * s1 + s0 * s1);
    let r = draft(&mut st, bx, &sides, z, [0.0; 3], a);
    check(&st, "box, 4 sides 5 deg, neutral at base", r, frustum(10.0, 10.0 - 20.0 * a.tan(), 10.0), Some(6), 1e-12, &mut fails);
    let r = draft(&mut st, bx, &sides, z, [0.0, 0.0, 5.0], a);
    check(&st, "box, 4 sides 5 deg, neutral at mid height", r, frustum(10.0 + 10.0 * a.tan(), 10.0 - 10.0 * a.tan(), 10.0), Some(6), 1e-12, &mut fails);
    let one = faces_where(&st, bx, &|c, _| c[0] > 9.99);
    let r = draft(&mut st, bx, &one, z, [0.0; 3], a);
    check(&st, "box, one side 5 deg", r, 1000.0 - 0.5 * 10.0 * 10.0 * a.tan() * 10.0, Some(6), 1e-12, &mut fails);
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 10.0).unwrap();
    let side = faces_where(&st, cy, &|_, n| n[2].abs() < 1e-9);
    let b = 10f64.to_radians();
    let r2 = 5.0 - 10.0 * b.tan();
    let r = draft(&mut st, cy, &side, z, [0.0; 3], b);
    check(&st, "cylinder 10 deg -> cone frustum", r, PI * 10.0 / 3.0 * (25.0 + r2 * r2 + 5.0 * r2), Some(3), 1e-12, &mut fails);
    // a hole's wall: the hole widens along the pull direction
    let plate = make_box(&mut st, at([-10.0, -10.0, 0.0]), 20.0, 20.0, 6.0).unwrap();
    let pin = cylinder(&mut st, at([0.0, 0.0, -1.0]), 3.0, 8.0).unwrap();
    let holed = boolean(&mut st, Op::Cut, &[plate, pin], 0.0).unwrap();
    let wall = faces_where(&st, holed, &|_, n| n[2].abs() < 1e-9 && (n[0].abs() + n[1].abs()) > 0.0).into_iter().filter(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], nano_kernel::geom::Surf::Cyl { .. })).collect::<Vec<_>>();
    let r3 = 3.0 + 6.0 * b.tan();
    let r = draft(&mut st, holed, &wall, z, [0.0; 3], b);
    check(&st, "hole wall 10 deg (widens upward)", r, 2400.0 - PI * 6.0 / 3.0 * (9.0 + r3 * r3 + 3.0 * r3), Some(7), 1e-12, &mut fails);
    assert!(fails.is_empty(), "{:?}", fails);
}

/// Walls that meet smoothly lean together: a circle drawn as two halves, and a slot, whose flat
/// sides run into its round ends.
#[test]
fn draft_of_smooth_walls() {
    let (r, h) = (8.0, 20.0);
    for (name, long) in [("circle of two halves", 0.0), ("slot", 30.0)] {
        let mut st = Store::new();
        let points: Vec<[f64; 3]> = if long > 0.0 { vec![[0.0, -r, 0.0], [long, -r, 0.0], [long, r, 0.0], [0.0, r, 0.0]] } else { vec![[r, 0.0, 0.0], [-r, 0.0, 0.0]] };
        let v: Vec<S> = points.iter().map(|p| st.vertex(*p, 0.0).unwrap()).collect();
        let arc = |st: &mut Store, a: S, m: [f64; 3], b: S| nano_kernel::build::arc3(st, a, m, b).unwrap();
        let line = |st: &mut Store, a: S, b: S| nano_kernel::build::line_edge(st, a, b).unwrap();
        let edges = if long > 0.0 {
            [line(&mut st, v[0], v[1]), arc(&mut st, v[1], [long + r, 0.0, 0.0], v[2]), line(&mut st, v[2], v[3]), arc(&mut st, v[3], [-r, 0.0, 0.0], v[0])].to_vec()
        } else {
            [arc(&mut st, v[0], [0.0, r, 0.0], v[1]), arc(&mut st, v[1], [0.0, -r, 0.0], v[0])].to_vec()
        };
        let w = st.wire(&edges).unwrap();
        let f = nano_kernel::build::planar_face(&mut st, &[w]).unwrap();
        let s = nano_kernel::build::extrude(&mut st, f, [0.0, 0.0, h]).unwrap();
        let sides = faces_where(&st, s, &|_, n| n[2].abs() < 1e-9);
        for angle in [12f64, -12.0] {
            let a = angle.to_radians();
            let out = draft(&mut st, s, &sides, [0.0, 0.0, 1.0], [0.0; 3], a).unwrap();
            assert!(st.check(out).ok(), "{name} {angle}");
            // the outline moves in by t = z tan(a): area A - t L + pi t^2
            let (area, length, t) = (2.0 * r * long + PI * r * r, 2.0 * long + 2.0 * PI * r, a.tan());
            let want = area * h - length * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
            let got = mass::volume(&st, out).unwrap();
            assert!((got - want).abs() < 1e-9 * want, "{name} {angle}: {got} {want}");
        }
    }
}

/// Results exported to STEP for OCCT (tools/occt_check_export.py, tools/occt_m6.py).
#[test]
fn export_results_for_occt() {
    let dir = format!("{}/target/step_out_m6", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut st = Store::new();
    let mut out: Vec<(&str, S)> = Vec::new();
    let bx = make_box(&mut st, at([0.0; 3]), 10.0, 20.0, 30.0).unwrap();
    out.push(("offset_box_arc", offset(&mut st, bx, 2.0, Join::Arc).unwrap()));
    out.push(("offset_box_int", offset(&mut st, bx, 2.0, Join::Intersection).unwrap()));
    let cy = cylinder(&mut st, at([0.0; 3]), 5.0, 10.0).unwrap();
    out.push(("offset_cyl_arc", offset(&mut st, cy, 1.0, Join::Arc).unwrap()));
    let es = st.explore(bx, Kind::Edge);
    let fb = blend(&mut st, bx, &es, Blend::Fillet(2.0), &[]).unwrap();
    out.push(("offset_fillet_box", offset(&mut st, fb, 1.5, Join::Arc).unwrap()));
    let l1 = make_box(&mut st, at([0.0; 3]), 20.0, 10.0, 10.0).unwrap();
    let l2 = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 20.0).unwrap();
    let l = boolean(&mut st, Op::Fuse, &[l1, l2], 0.0).unwrap();
    out.push(("offset_lblock_in_arc", offset(&mut st, l, -1.0, Join::Arc).unwrap()));
    let cube = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let top = faces_where(&st, cube, &|c, _| (c[2] - 10.0).abs() < 1e-9);
    out.push(("hollow_box", hollow(&mut st, cube, &top, 1.0, Join::Arc).unwrap()));
    let ctop = faces_where(&st, cy, &|c, _| (c[2] - 10.0).abs() < 1e-9);
    out.push(("hollow_cup", hollow(&mut st, cy, &ctop, 1.0, Join::Arc).unwrap()));
    let sides = faces_where(&st, cube, &|_, n| n[2].abs() < 1e-9);
    out.push(("draft_box", draft(&mut st, cube, &sides, [0.0, 0.0, 1.0], [0.0; 3], 5f64.to_radians()).unwrap()));
    let side = faces_where(&st, cy, &|_, n| n[2].abs() < 1e-9);
    out.push(("draft_cyl", draft(&mut st, cy, &side, [0.0, 0.0, 1.0], [0.0; 3], 10f64.to_radians()).unwrap()));
    let side1 = side[0];
    out.push(("thicken_cyl_side", thicken(&mut st, side1, 1.0).unwrap()));
    let mut vals = Vec::new();
    for (name, s) in out {
        let m = mass::props(&st, s).unwrap();
        let bytes = nano_kernel::step::write::export(&st, s, nano_kernel::step::write::Schema::Ap214).unwrap();
        std::fs::write(format!("{dir}/{name}_ap214.step"), &bytes).unwrap();
        vals.push(format!("\"{}\": [{:.17e}, {:.17e}, {}]", name, m.volume, m.area, st.counts(s)[Kind::Face as usize]));
    }
    std::fs::write(format!("{dir}/kernel_values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
}
