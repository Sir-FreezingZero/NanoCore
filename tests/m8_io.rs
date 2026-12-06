//! Milestone 8: glTF and OBJ export with colours and names.
use nano_kernel::build::*;
use nano_kernel::math::*;
use nano_kernel::topo::{Kind, Store};

fn at(o: V3) -> Frame {
    Frame { o, x: [1.0, 0.0, 0.0], z: [0.0, 0.0, 1.0] }
}

#[test]
fn gltf_and_obj() {
    let mut st = Store::new();
    let b = make_box(&mut st, at([0.0; 3]), 10.0, 10.0, 10.0).unwrap();
    let s = sphere(&mut st, at([20.0, 5.0, 5.0]), 5.0).unwrap();
    let c = cylinder(&mut st, at([40.0, 5.0, 0.0]), 4.0, 10.0).unwrap();
    st.set_color(b, [0.8, 0.1, 0.1, 1.0]).unwrap();
    st.set_color(s, [0.1, 0.2, 0.9, 1.0]).unwrap();
    let top = st.explore(c, Kind::Face).into_iter().find(|f| matches!(st.g.surfs[st.f[f.i()].s as usize], nano_kernel::geom::Surf::Plane { f } if f.o[2] > 5.0)).unwrap();
    st.set_color(top, [0.1, 0.8, 0.2, 1.0]).unwrap();
    let root = st.compound(&[b, s, c]).unwrap();
    st.set_name(root, b"three parts").unwrap();
    let glb = nano_kernel::io::glb(&st, root, 0.02, 0.3).unwrap();
    let mesh = nano_kernel::mesh::tessellate(&st, root, 0.02, 0.3).unwrap();
    let ntri = mesh.tri.len() / 3;
    let u = |o: usize| u32::from_le_bytes([glb[o], glb[o + 1], glb[o + 2], glb[o + 3]]) as usize;
    let jl = u(12);
    let json = std::str::from_utf8(&glb[20..20 + jl]).unwrap();
    let bl = u(20 + jl);
    let ok_hdr = &glb[0..4] == b"glTF" && u(4) == 2 && u(8) == glb.len() && &glb[16..20] == b"JSON" && &glb[24 + jl..28 + jl] == b"BIN\0" && 28 + jl + bl == glb.len();
    let prims = json.matches("\"indices\"").count();
    let mats = json.matches("baseColorFactor").count();
    let counted: usize = json.split("\"componentType\":5125,\"count\":").skip(1).map(|x| x.split(',').next().unwrap().parse::<usize>().unwrap()).sum();
    println!("glb: {} bytes, header/chunks ok {}, {} primitives / {} materials (red, blue, green, default), {} indices = 3 x {} triangles, name kept {}", glb.len(), ok_hdr, prims, mats, counted, ntri, json.contains("three parts"));
    assert!(ok_hdr && prims == 4 && mats == 4 && counted == 3 * ntri && json.contains("three parts"));
    let obj = nano_kernel::io::obj(&st, root, 0.02, 0.3, false).unwrap();
    let mtl = nano_kernel::io::obj(&st, root, 0.02, 0.3, true).unwrap();
    let t = std::str::from_utf8(&obj).unwrap();
    let nf = t.lines().filter(|l| l.starts_with("f ")).count();
    let nv = t.lines().filter(|l| l.starts_with("v ")).count();
    let ng = t.lines().filter(|l| l.starts_with("usemtl")).count();
    let mt = std::str::from_utf8(&mtl).unwrap();
    println!("obj: {} vertices, {} faces, {} material groups; mtl {} materials", nv, nf, ng, mt.matches("newmtl").count());
    assert!(nf == ntri && nv == mesh.pos.len() / 3 && ng == 4 && mt.matches("newmtl").count() == 4 && mt.contains("Kd 0.8"));
    let dir = format!("{}/target/mesh_out", env!("CARGO_MANIFEST_DIR"));
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::write(format!("{dir}/parts.glb"), &glb).unwrap();
    std::fs::write(format!("{dir}/parts.obj"), &obj).unwrap();
    std::fs::write(format!("{dir}/nano.mtl"), &mtl).unwrap();
    std::fs::write(format!("{dir}/values.json"), format!("{{\"triangles\": {ntri}}}")).unwrap();
}
