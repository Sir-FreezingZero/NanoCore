//! Milestone 6: linear and circular patterns against analytic values.
mod common;
use common::*;
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store};
use nano_kernel::xform::{circular_pattern, linear_pattern};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}

#[test]
fn patterns() {
    let mut st = Store::new();
    let mut ok = true;
    let mut rep = |name: &str, s: nano_kernel::topo::S, st: &Store, vol: f64, solids: u32, faces: Option<u32>| {
        let m = mass::props(st, s).unwrap();
        let k = st.counts(s);
        let v = nano_kernel::valid::check(st, s).ok();
        let good = v && rel(m.volume, vol) < 1e-12 && k[Kind::Solid as usize] == solids && faces.map_or(true, |f| f == k[Kind::Face as usize]);
        println!("{} {name:44} solids {} F/E/V {}/{}/{} valid {} vol {:.10} (want {:.10}, rel {:.1e})", if good { "PASS" } else { "FAIL" }, k[Kind::Solid as usize], k[Kind::Face as usize], k[Kind::Edge as usize], k[Kind::Vertex as usize], v, m.volume, vol, rel(m.volume, vol));
        ok &= good;
    };
    // overlapping copies fuse into one bar
    let b = make_box(&mut st, at([0.0; 3]), 2.0, 2.0, 2.0).unwrap();
    let r = linear_pattern(&mut st, b, [1.5, 0.0, 0.0], 5).unwrap();
    rep("linear, 5 overlapping cubes -> 8x2x2 bar", r, &st, 32.0, 1, Some(6));
    // separate copies stay separate solids
    let r = linear_pattern(&mut st, b, [3.0, 0.0, 1.0], 4).unwrap();
    rep("linear, 4 separate cubes", r, &st, 32.0, 4, Some(24));
    // bolt circle: 6 holes cut from a disk
    let disk = cylinder(&mut st, at([0.0; 3]), 8.0, 2.0).unwrap();
    let pin = cylinder(&mut st, at([5.0, 0.0, -1.0]), 1.0, 4.0).unwrap();
    let pins = circular_pattern(&mut st, pin, [0.0; 3], [0.0, 0.0, 1.0], TAU / 6.0, 6).unwrap();
    let plate = boolean(&mut st, Op::Cut, &[disk, pins], 0.0).unwrap();
    rep("circular, 6-hole bolt circle cut from a disk", plate, &st, PI * 64.0 * 2.0 - 6.0 * PI * 2.0, 1, Some(9));
    // circular pattern of overlapping boxes about an axis through them: an 8-point star
    let bar = make_box(&mut st, at([-5.0, -1.0, 0.0]), 10.0, 2.0, 1.0).unwrap();
    let star = circular_pattern(&mut st, bar, [0.0; 3], [0.0, 0.0, 1.0], PI / 4.0, 4).unwrap();
    // 4 bars of 10 x 2 at 45 degrees: a 16-gon (tips at the bar corners, reflex vertices
    // where neighbouring bars' edges cross at (1 + sqrt 2, 1)); shoelace gives 8 (9 - sqrt 2)
    let area = 8.0 * (9.0 - 2f64.sqrt());
    rep("circular, 4 bars at 45 deg (star)", star, &st, area * 1.0, 1, Some(26));
    // bosses patterned on a plate then fused: one solid
    let plate = make_box(&mut st, at([0.0; 3]), 20.0, 10.0, 1.0).unwrap();
    let boss = cylinder(&mut st, at([3.0, 5.0, 1.0]), 1.0, 2.0).unwrap();
    let bosses = linear_pattern(&mut st, boss, [3.5, 0.0, 0.0], 5).unwrap();
    let r = boolean(&mut st, Op::Fuse, &[plate, bosses], 0.0).unwrap();
    rep("5 bosses patterned on a plate", r, &st, 200.0 + 5.0 * TAU, 1, None);
    assert!(ok);
}
