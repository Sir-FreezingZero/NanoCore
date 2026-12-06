//! Milestone 5: shape transforms (translate, rotate, uniform scale, mirror).
mod common;
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::topo::{Store, S};
use nano_kernel::xform::{shape, Tr};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}

#[test]
fn transforms_preserve_validity_and_scale_properties() {
    let mut st = Store::new();
    let mut shapes: Vec<(&str, S)> = vec![
        ("box", make_box(&mut st, at([1.0, 2.0, 3.0]), 10.0, 20.0, 30.0).unwrap()),
        ("cylinder", cylinder(&mut st, at([0.0; 3]), 5.0, 12.0).unwrap()),
        ("cone", cone(&mut st, at([0.0; 3]), 6.0, 2.0, 10.0).unwrap()),
        ("sphere", sphere(&mut st, at([0.0; 3]), 7.0).unwrap()),
        ("torus", torus(&mut st, at([0.0; 3]), 10.0, 2.0).unwrap()),
    ];
    let b = make_box(&mut st, at([0.0; 3]), 40.0, 40.0, 10.0).unwrap();
    let c = cylinder(&mut st, at([20.0, 20.0, -1.0]), 5.0, 12.0).unwrap();
    shapes.push(("box_hole (boolean)", boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap()));
    let s1 = sphere(&mut st, at([0.0; 3]), 10.0).unwrap();
    let s2 = sphere(&mut st, at([12.0, 0.0, 0.0]), 10.0).unwrap();
    shapes.push(("lens (boolean)", boolean(&mut st, Op::Common, &[s1, s2], 0.0).unwrap()));
    // an imported B-spline-heavy model
    let bytes = std::fs::read(format!("{}/tests/models/synthetic/revolve_spline.step", env!("CARGO_MANIFEST_DIR"))).unwrap();
    shapes.push(("revolve_spline (STEP)", nano_kernel::step::read::import(&mut st, &bytes).unwrap()));
    let axis = unit([0.3, -0.5, 0.8], 0.0).unwrap();
    let trs: Vec<(&str, Tr, f64)> = vec![
        ("translate", Tr::translate([5.0, -3.0, 7.0]), 1.0),
        ("rotate", Tr::rotate([1.0, 2.0, 3.0], axis, 0.9), 1.0),
        ("scale 2.5", Tr::scale([1.0, -1.0, 2.0], 2.5), 2.5),
        ("scale 0.1", Tr::scale([0.0; 3], 0.1), 0.1),
        ("mirror x", Tr::mirror([3.0, 0.0, 0.0], [1.0, 0.0, 0.0]), 1.0),
        ("mirror oblique", Tr::mirror([1.0, 1.0, 1.0], axis), 1.0),
    ];
    let mut fails = 0;
    for (name, s) in &shapes {
        let m0 = mass::props(&st, *s).unwrap();
        for (tn, tr, k) in &trs {
            let r = shape(&mut st, *s, tr).unwrap();
            let m = mass::props(&st, r).unwrap();
            let chk = nano_kernel::valid::check(&st, r);
            let ev = (m.volume - m0.volume * k * k * k).abs() / m0.volume.abs();
            let ea = (m.area - m0.area * k * k).abs() / m0.area;
            let ec = dist(m.center, tr.pt(m0.center)) / (1.0 + len(m0.center) * k);
            let ok = chk.ok() && ev < 1e-9 && ea < 1e-9 && ec < 1e-9 && m.volume > 0.0;
            if !ok {
                fails += 1;
                println!("FAIL {name:24} {tn:15} valid {} vol rel {ev:.1e} area rel {ea:.1e} centre {ec:.1e} {:?}", chk.ok(), chk);
            } else {
                println!("PASS {name:24} {tn:15} vol rel {ev:.1e} area rel {ea:.1e} centre {ec:.1e}");
            }
        }
    }
    // non-similarity transforms are refused
    let bad = Tr { m: [[2.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] };
    assert!(shape(&mut st, shapes[0].1, &bad).is_err());
    assert_eq!(fails, 0);
}
