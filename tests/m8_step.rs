//! Milestone 8: STEP names, colours and assembly structure (XCAF) on import and export,
//! compared with what OCCT's STEPCAFControl reader reports for the same files
//! (tools/occt_m8.py prints OCCT's view of the source files and of our exports).
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::step::{read::import, write::{export, Schema}};
use nano_kernel::topo::{Kind, Store, S};

/// Indented tree: name, kind, own colour, face colour counts.
fn tree(st: &Store, s: S, d: usize, out: &mut Vec<String>) {
    let name = st.name(s).map(|n| String::from_utf8_lossy(n).to_string()).unwrap_or("-".into());
    let mut fc: Vec<(String, usize)> = Vec::new();
    if s.kind() != Kind::Compound {
        for f in st.explore(s, Kind::Face) {
            if let Some(c) = st.color(f) {
                let k = format!("{:.3},{:.3},{:.3}", c[0], c[1], c[2]);
                match fc.iter_mut().find(|x| x.0 == k) {
                    Some(x) => x.1 += 1,
                    None => fc.push((k, 1)),
                }
            }
        }
    }
    fc.sort();
    let col = st.color(s).map(|c| format!("{:.3},{:.3},{:.3}", c[0], c[1], c[2])).unwrap_or("-".into());
    out.push(format!("{}{} [{}] colour {} faces {:?}", "  ".repeat(d), name, if s.kind() == Kind::Compound { st.kids(s).len().to_string() + " kids" } else { format!("{:?}", s.kind()) }, col, fc));
    if s.kind() == Kind::Compound {
        for k in st.kids(s) {
            tree(st, *k, d + 1, out);
        }
    }
}

fn load(f: &str) -> (Store, S) {
    let mut st = Store::new();
    let txt = std::fs::read(format!("{}/tests/models/external/{}", env!("CARGO_MANIFEST_DIR"), f)).unwrap();
    let r = import(&mut st, &txt).unwrap();
    (st, r)
}

#[test]
fn import_names_colours_assemblies() {
    let mut ok = true;
    // expectations from OCCT's XCAF reader on the same files (tools/occt_m8.py)
    let (st, r) = load("freecad__as1-ac-214.stp");
    let mut t = Vec::new();
    tree(&st, r, 0, &mut t);
    let want_top = ["AS1-AC-214 [4 kids]", "  PLATE [Solid] colour 1.000,0.000,0.000", "  L-BRACKET ASSEMBLY [4 kids]", "    L-BRACKET [Solid] colour 1.000,1.000,0.000", "    NUT-BOLT ASSEMBLY [2 kids]", "      BOLT [Solid] colour 0.000,1.000,1.000", "      NUT [Solid] colour 0.000,1.000,0.000"];
    let good = want_top.iter().zip(&t).all(|(w, g)| g.starts_with(w)) && t.len() == 28 && t.iter().filter(|x| x.contains("ROD [Solid] colour 0.000,0.000,1.000")).count() == 1;
    println!("{} as1 (AP214, NAUO tree, pre-defined colours): {} nodes\n    {}", if good { "PASS" } else { "FAIL" }, t.len(), t[..8].join("\n    "));
    ok &= good;
    let (st, r) = load("trimesh__two_color_cube.STEP");
    let mut t = Vec::new();
    tree(&st, r, 0, &mut t);
    let good = t == ["cube [Solid] colour - faces [(\"0.000,0.000,1.000\", 4), (\"1.000,0.000,0.000\", 2)]"];
    println!("{} two-colour cube (face colours): {:?}", if good { "PASS" } else { "FAIL" }, t);
    ok &= good;
    let (st, r) = load("cadquery__red_cube_blue_cylinder.step");
    let mut t = Vec::new();
    tree(&st, r, 0, &mut t);
    let good = t.len() == 3 && t[1].starts_with("  blue_cylinder [Solid] colour - faces [(\"0.231,0.380,0.706\", 3)]") && t[2].starts_with("  red_cube [Solid] colour - faces [(\"0.867,0.322,0.157\", 6)]");
    println!("{} red cube / blue cylinder (CadQuery, face colours): {:?}", if good { "PASS" } else { "FAIL" }, &t[1..]);
    ok &= good;
    let (st, r) = load("trimesh__box_sides.STEP");
    let mut t = Vec::new();
    tree(&st, r, 0, &mut t);
    let names: Vec<&str> = t[1..].iter().map(|x| x.trim().split(' ').next().unwrap()).collect();
    let mut sorted = names.clone();
    sorted.sort();
    let good = t[0].starts_with("box_sides [10 kids]") && sorted == ["box_base", "box_top", "gusset", "gusset", "gusset", "gusset", "side_long", "side_long", "side_short", "side_short_B"] && t[1..].iter().all(|x| x.contains("colour 0.792,0.820,0.933"));
    println!("{} box_sides (10 placed parts, solid colours): {:?}", if good { "PASS" } else { "FAIL" }, names);
    ok &= good;
    assert!(ok);
}

#[test]
fn export_names_colours_assemblies() {
    let dir = format!("{}/target/step_out_m8", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    let mut ok = true;
    let mut expect = Vec::new();
    // re-export of the imported files, re-imported by us; OCCT reads them in occt_m8.py
    for f in ["freecad__as1-ac-214.stp", "trimesh__two_color_cube.STEP", "cadquery__red_cube_blue_cylinder.step", "trimesh__box_sides.STEP"] {
        let (st, r) = load(f);
        let mut t0 = Vec::new();
        tree(&st, r, 0, &mut t0);
        let out = export(&st, r, Schema::Ap214).unwrap();
        let name = f.split('.').next().unwrap();
        std::fs::write(format!("{dir}/{name}_ap214.step"), &out).unwrap();
        let mut st2 = Store::new();
        let r2 = import(&mut st2, &out).unwrap();
        let mut t1 = Vec::new();
        tree(&st2, r2, 0, &mut t1);
        // an unnamed root compound gets the product name "Assembly"
        let same = t0.iter().zip(&t1).all(|(a, b)| a == b || (a.starts_with("- [") && b.starts_with("Assembly ["))) && t0.len() == t1.len();
        println!("{} {f}: export -> import keeps {} nodes with names and colours", if same { "PASS" } else { "FAIL" }, t1.len());
        if !same {
            for (a, b) in t0.iter().zip(&t1) {
                if a != b {
                    println!("    {a}\n    {b}");
                }
            }
        }
        ok &= same;
        let m = nano_kernel::mass::props(&st, r).unwrap();
        expect.push(format!("\"{name}\": [{:.17e}, {:.17e}]", m.volume, m.area));
    }
    // an assembly built here: named parts and sub-assembly, solid and face colours
    let mut st = Store::new();
    let f = |o: V3| Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] };
    let base = make_box(&mut st, f([0.0; 3]), 40.0, 30.0, 5.0).unwrap();
    st.set_name(base, b"Base plate").unwrap();
    st.set_color(base, [0.6, 0.6, 0.65, 1.0]).unwrap();
    let post = cylinder(&mut st, f([10.0, 10.0, 5.0]), 3.0, 20.0).unwrap();
    st.set_name(post, b"Post").unwrap();
    st.set_color(post, [0.9, 0.5, 0.1, 1.0]).unwrap();
    let cap = sphere(&mut st, f([10.0, 10.0, 25.0]), 4.0).unwrap();
    st.set_name(cap, b"Knob 'A'").unwrap();
    let cf = st.explore(cap, Kind::Face)[0];
    st.set_color(cf, [0.1, 0.4, 0.9, 1.0]).unwrap();
    let sub = st.compound(&[post, cap]).unwrap();
    st.set_name(sub, b"Post assembly").unwrap();
    let root = st.compound(&[base, sub]).unwrap();
    st.set_name(root, b"Stand").unwrap();
    let mut t0 = Vec::new();
    tree(&st, root, 0, &mut t0);
    let out = export(&st, root, Schema::Ap214).unwrap();
    std::fs::write(format!("{dir}/stand_ap214.step"), &out).unwrap();
    let mut st2 = Store::new();
    let r2 = import(&mut st2, &out).unwrap();
    let mut t1 = Vec::new();
    tree(&st2, r2, 0, &mut t1);
    let good = t0 == t1;
    println!("{} built assembly 'Stand' round trip:\n    {}", if good { "PASS" } else { "FAIL" }, t1.join("\n    "));
    ok &= good;
    // native files keep names and colours too
    let bytes = nano_kernel::serial::write(&st, root).unwrap();
    let mut st3 = Store::new();
    let r3 = nano_kernel::serial::read(&mut st3, &bytes).unwrap();
    let mut t3 = Vec::new();
    tree(&st3, r3, 0, &mut t3);
    println!("{} native file keeps the tree, names and colours ({} bytes)", if t3 == t0 { "PASS" } else { "FAIL" }, bytes.len());
    ok &= t3 == t0;
    let m = nano_kernel::mass::props(&st, root).unwrap();
    expect.push(format!("\"stand\": [{:.17e}, {:.17e}]", m.volume, m.area));
    std::fs::write(format!("{dir}/values.json"), format!("{{{}}}", expect.join(", "))).unwrap();
    assert!(ok);
}

/// Colours and transparency come back from a file as they were written, and a colour can be taken off.
#[test]
fn colour_and_transparency() {
    let mut st = Store::new();
    let a = make_box(&mut st, Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap(), 1.0, 2.0, 3.0).unwrap();
    st.set_color(a, [1.0, 0.5, 0.0, 0.25]).unwrap();
    let text = export(&st, a, Schema::Ap214).unwrap();
    let b = import(&mut st, &text).unwrap();
    let c = st.color(b).unwrap();
    assert!((c[0] - 1.0).abs() < 1e-6 && (c[1] - 0.5).abs() < 1e-6 && c[2] == 0.0 && (c[3] - 0.25).abs() < 1e-6, "{c:?}");
    st.set_color(b, [f32::NAN; 4]).unwrap();
    assert!(st.color(b).is_none());
    assert!(st.set_color(b, [2.0, 0.0, 0.0, 1.0]).is_err());
}
