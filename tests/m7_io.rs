//! Milestone 7: native serialization round trips, undo/redo, STL export.
use nano_kernel::blend::{blend, Blend};
use nano_kernel::boolean::{boolean, Op};
use nano_kernel::build::*;
use nano_kernel::mass;
use nano_kernel::math::*;
use nano_kernel::serial;
use nano_kernel::topo::{Kind, Store, S};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}

fn shapes(st: &mut Store) -> Vec<(String, S)> {
    let mut out = Vec::new();
    let b = make_box(st, at([0.0; 3]), 10.0, 20.0, 30.0).unwrap();
    out.push(("box".into(), b));
    let es = st.explore(b, Kind::Edge);
    out.push(("fillet box".into(), blend(st, b, &es, Blend::Fillet(3.0), &[]).unwrap()));
    let c = cylinder(st, at([5.0, 10.0, -5.0]), 4.0, 40.0).unwrap();
    out.push(("box minus cylinder".into(), boolean(st, Op::Cut, &[b, c], 0.0).unwrap()));
    let s1 = sphere(st, at([0.0; 3]), 10.0).unwrap();
    let s2 = sphere(st, at([12.0, 0.0, 0.0]), 10.0).unwrap();
    out.push(("lens".into(), boolean(st, Op::Common, &[s1, s2], 0.0).unwrap()));
    out.push(("torus".into(), torus(st, at([0.0; 3]), 10.0, 3.0).unwrap()));
    out.push(("offset box".into(), nano_kernel::offset::offset(st, b, 2.0, nano_kernel::offset::Join::Arc).unwrap()));
    let rz = |z: f64| 1.0 + 0.5 * z - 0.1 * z * z;
    let ws: Vec<S> = (0..4).map(|i| {
        let f = at([0.0, 0.0, i as f64]);
        let v = st.vertex(f.to_world([rz(i as f64), 0.0, 0.0]), 0.0).unwrap();
        let e = arc_edge(st, f, rz(i as f64), 0.0, TAU, v, v).unwrap();
        st.wire(&[e]).unwrap()
    }).collect();
    out.push(("smooth loft".into(), nano_kernel::sweep::loft(st, &ws, false, true).unwrap()));
    for m in ["external/pythonocc__splinecage.stp", "external/occt__screw.step", "synthetic/sweep_pipe.step"] {
        let Ok(txt) = std::fs::read(format!("{}/tests/models/{}", env!("CARGO_MANIFEST_DIR"), m)) else { continue }; // (not in the public repository)
        out.push((m.into(), nano_kernel::step::read::import(st, &txt).unwrap()));
    }
    out
}

fn sig(st: &Store, s: S) -> (Vec<u32>, [u64; 2], bool) {
    let m = mass::props(st, s).unwrap();
    (st.counts(s).to_vec(), [m.volume.to_bits(), m.area.to_bits()], nano_kernel::valid::check(st, s).ok())
}

#[test]
fn serialization_round_trip() {
    let mut st = Store::new();
    let list = shapes(&mut st);
    let mut ok = true;
    for (name, s) in &list {
        let t = std::time::Instant::now();
        let bytes = serial::write(&st, *s).unwrap();
        let wms = t.elapsed().as_secs_f64() * 1e3;
        // into a fresh store: identical numbers, tags kept
        let mut st2 = Store::new();
        let t = std::time::Instant::now();
        let r = serial::read(&mut st2, &bytes).unwrap();
        let rms = t.elapsed().as_secs_f64() * 1e3;
        let (a, b) = (sig(&st, *s), sig(&st2, r));
        let tags = |st: &Store, s: S| -> Vec<u32> { st.explore(s, Kind::Face).iter().map(|f| st.f[f.i()].tag).chain(st.explore(s, Kind::Edge).iter().map(|e| st.e[e.i()].tag)).collect() };
        let same_tags = tags(&st, *s) == tags(&st2, r);
        let again = serial::write(&st2, r).unwrap();
        // into a store that already holds shapes: same shape, tags shifted past its own
        let mut st3 = Store::new();
        let _ = make_box(&mut st3, at([0.0; 3]), 1.0, 1.0, 1.0).unwrap();
        let r3 = serial::read(&mut st3, &bytes).unwrap();
        let c3 = sig(&st3, r3);
        let good = a == b && b.2 && same_tags && again == bytes && c3 == a;
        println!(
            "{} {name:40} {:>8} bytes  F/E/V {}/{}/{}  volume/area bit-identical {}  tags kept {}  rewrite identical {}  non-fresh store {}  write {:.2} ms read {:.2} ms",
            if good { "PASS" } else { "FAIL" }, bytes.len(), a.0[3], a.0[1], a.0[0], a.1 == b.1, same_tags, again == bytes, c3 == a, wms, rms
        );
        ok &= good;
    }
    // malformed input: never a partial shape, always a Parse error, store unchanged
    let bytes = serial::write(&st, list[2].1).unwrap();
    let mut st2 = Store::new();
    let h0 = st2.hash();
    let mut errs = Vec::new();
    for bad in [bytes[..bytes.len() / 2].to_vec(), { let mut b = bytes.clone(); b[0] = b'X'; b }, { let mut b = bytes.clone(); let n = b.len(); b[n - 3] ^= 0x40; b }, { let mut b = bytes.clone(); b[40] ^= 0xff; b }, Vec::new()] {
        let e = serial::read(&mut st2, &bytes_or(&bad)).err();
        errs.push(e.map(|e| format!("{:?}", e.code())).unwrap_or("accepted".into()));
    }
    let clean = st2.hash() == h0;
    println!("malformed inputs -> {:?}; store unchanged {}", errs, clean);
    ok &= clean && errs.iter().all(|e| e != "accepted");
    assert!(ok);
}
fn bytes_or(b: &[u8]) -> Vec<u8> {
    b.to_vec()
}

#[test]
fn undo_redo() {
    let mut st = Store::new();
    let b = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let m0 = st.mark();
    let h0 = st.hash();
    let c = cylinder(&mut st, at([5.0, 5.0, -1.0]), 2.0, 12.0).unwrap();
    let cut = boolean(&mut st, Op::Cut, &[b, c], 0.0).unwrap();
    let es = st.explore(cut, Kind::Edge);
    let top: Vec<S> = es.into_iter().filter(|e| { let bb = { let mut x = [f64::MAX, f64::MAX, f64::MAX, f64::MIN, f64::MIN, f64::MIN]; mass::edge_box(&st, *e, &mut x); x }; bb[2] > 9.99 && bb[5] < 10.01 && bb[3] - bb[0] < 4.5 }).collect();
    let fl = blend(&mut st, cut, &top, Blend::Fillet(1.0), &[]).unwrap();
    let h1 = st.hash();
    let v1 = mass::props(&st, fl).unwrap().volume;
    st.undo(m0).unwrap();
    let undone = st.hash() == h0;
    st.redo().unwrap();
    let redone = st.hash() == h1 && mass::props(&st, fl).unwrap().volume == v1;
    // undo twice in steps, redo twice
    let m1 = st.mark();
    let s = sphere(&mut st, at([20.0, 0.0, 0.0]), 3.0).unwrap();
    let h2 = st.hash();
    st.undo(m1).unwrap();
    st.undo(m0).unwrap();
    let back = st.hash() == h0;
    st.redo().unwrap();
    let mid = st.hash() == h1;
    st.redo().unwrap();
    let top_ok = st.hash() == h2 && nano_kernel::valid::check(&st, s).ok();
    // a new operation after an undo drops the redo stack
    st.undo(m1).unwrap();
    let _ = boolean(&mut st, Op::Fuse, &[fl, b], 0.0).unwrap();
    let blocked = st.redo().is_err();
    println!("undo -> exact earlier state {undone}; redo -> exact later state {redone}; two undos / two redos {back} {mid} {top_ok}; redo refused after a new operation {blocked}");
    assert!(undone && redone && back && mid && top_ok && blocked);
}

#[test]
fn stl_export() {
    let mut st = Store::new();
    let s = sphere(&mut st, at([1.0, 2.0, 3.0]), 10.0).unwrap();
    let b = make_box(&mut st, at([0.0; 3]), 20.0, 20.0, 5.0).unwrap();
    let u = boolean(&mut st, Op::Fuse, &[s, b], 0.0).unwrap();
    let dir = format!("{}/target/stl_out", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut ok = true;
    let mut vals = Vec::new();
    for (name, sh) in [("sphere", s), ("box_sphere_fuse", u)] {
        let bin = nano_kernel::io::stl(&st, sh, 0.01, 0.3, false).unwrap();
        let asc = nano_kernel::io::stl(&st, sh, 0.01, 0.3, true).unwrap();
        // parse the binary back: triangle count and the enclosed volume
        let n = u32::from_le_bytes([bin[80], bin[81], bin[82], bin[83]]) as usize;
        let f = |o: usize| f32::from_le_bytes([bin[o], bin[o + 1], bin[o + 2], bin[o + 3]]) as f64;
        let mut vol = 0.0;
        for t in 0..n {
            let o = 84 + 50 * t + 12;
            let p: Vec<V3> = (0..3).map(|k| [f(o + 12 * k), f(o + 12 * k + 4), f(o + 12 * k + 8)]).collect();
            vol += dot(p[0], cross(p[1], p[2])) / 6.0;
        }
        let exact = mass::props(&st, sh).unwrap().volume;
        let lines = asc.split(|c| *c == b'\n').filter(|l| l.starts_with(b"vertex")).count();
        let good = bin.len() == 84 + 50 * n && lines == 3 * n && (vol - exact).abs() / exact < 5e-3;
        println!("{} {name:16} {} triangles, binary {} bytes, ascii {} bytes, mesh volume {:.4} vs exact {:.4} (rel {:.1e})", if good { "PASS" } else { "FAIL" }, n, bin.len(), asc.len(), vol, exact, (vol - exact).abs() / exact);
        ok &= good;
        std::fs::write(format!("{dir}/{name}.stl"), &bin).unwrap();
        std::fs::write(format!("{dir}/{name}_ascii.stl"), &asc).unwrap();
        vals.push(format!("\"{name}\": [{n}, {vol:.17e}]"));
    }
    std::fs::write(format!("{dir}/values.json"), format!("{{{}}}", vals.join(",\n"))).unwrap();
    assert!(ok);
}
