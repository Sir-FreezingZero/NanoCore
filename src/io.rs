//! Mesh exchange from the tessellation: STL (StlAPI_Writer), binary or ASCII;
//! glTF 2.0 binary (.glb) and Wavefront OBJ/MTL, with colours from shape attributes.

use crate::err::R;
use crate::math::*;
use crate::mesh;
use crate::step::p21::fmt_num;
use crate::topo::{Store, S};
use alloc::vec::Vec;

mod facets;
pub use facets::stl_read;

/// STL of `root` tessellated with deflection `defl` and angle `ang`. Binary: 80-byte
/// header, triangle count, then per triangle the facet normal, three vertices (f32) and
/// a zero attribute word. ASCII: `solid` / `facet normal` / `outer loop` records.
pub fn stl(st: &Store, root: S, defl: f64, ang: f64, ascii: bool) -> R<Vec<u8>> {
    let m = mesh::tessellate(st, root, defl, ang)?;
    let n = m.tri.len() / 3;
    let p = |i: u32| [m.pos[3 * i as usize] as f64, m.pos[3 * i as usize + 1] as f64, m.pos[3 * i as usize + 2] as f64];
    let mut o = Vec::with_capacity(if ascii { 256 * n } else { 84 + 50 * n });
    if ascii {
        o.extend_from_slice(b"solid nano\n");
    } else {
        let mut h = [b' '; 80];
        h[..22].copy_from_slice(b"nano kernel binary STL");
        o.extend_from_slice(&h);
        o.extend_from_slice(&(n as u32).to_le_bytes());
    }
    for t in m.tri.chunks(3) {
        let (a, b, c) = (p(t[0]), p(t[1]), p(t[2]));
        let nn = unit(cross(sub(b, a), sub(c, a)), 0.0).unwrap_or([0.0; 3]);
        if ascii {
            let v3 = |tag: &[u8], v: V3, o: &mut Vec<u8>| {
                o.extend_from_slice(tag);
                for x in v {
                    o.push(b' ');
                    fmt_num(x as f32 as f64, o);
                }
                o.push(b'\n');
            };
            v3(b"facet normal", nn, &mut o);
            o.extend_from_slice(b"outer loop\n");
            for v in [a, b, c] {
                v3(b"vertex", v, &mut o);
            }
            o.extend_from_slice(b"endloop\nendfacet\n");
        } else {
            for v in [nn, a, b, c] {
                for x in v {
                    o.extend_from_slice(&(x as f32).to_le_bytes());
                }
            }
            o.extend_from_slice(&[0, 0]);
        }
    }
    if ascii {
        o.extend_from_slice(b"endsolid nano\n");
    }
    Ok(o)
}

/// Colour of each face use (its own, else the nearest coloured ancestor's), per
/// tessellated face entry.
fn face_colors(st: &Store, root: S, m: &mesh::Mesh) -> Vec<Option<[f32; 4]>> {
    let mut map: Vec<(u32, [f32; 4])> = Vec::new();
    st.walk(root, &mut |s, path| {
        if s.kind() == crate::topo::Kind::Face {
            let c = st.color(s).or_else(|| path.iter().rev().find_map(|p| st.color(*p)));
            if let Some(c) = c {
                map.push((s.0, c));
            }
        }
    });
    m.faces.iter().map(|f| map.iter().find(|x| x.0 == f[0]).map(|x| x.1)).collect()
}

/// Shortest round-trip number in JSON syntax (no bare trailing point).
fn jnum(x: f64, o: &mut Vec<u8>) {
    let a = o.len();
    fmt_num(x, o);
    let mut i = a;
    while i < o.len() {
        if o[i] == b'.' && (i + 1 == o.len() || !o[i + 1].is_ascii_digit()) {
            o.insert(i + 1, b'0');
        }
        i += 1;
    }
}

fn put(o: &mut Vec<u8>, s: &str) {
    o.extend_from_slice(s.as_bytes());
}

fn uint(o: &mut Vec<u8>, v: usize) {
    crate::step::p21::fmt_uint(v as u64, o);
}

/// Triangles grouped by colour: (colour, triangle indices into m.tri / 3).
fn groups(st: &Store, root: S, m: &mesh::Mesh) -> Vec<(Option<[f32; 4]>, Vec<usize>)> {
    let cols = face_colors(st, root, m);
    let mut g: Vec<(Option<[f32; 4]>, Vec<usize>)> = Vec::new();
    for (fi, f) in m.faces.iter().enumerate() {
        let c = cols[fi];
        let k = match g.iter().position(|x| x.0 == c) {
            Some(k) => k,
            None => {
                g.push((c, Vec::new()));
                g.len() - 1
            }
        };
        g[k].1.extend(f[1] as usize..(f[1] + f[2]) as usize);
    }
    g
}

/// Binary glTF 2.0 (.glb): one mesh, one primitive per colour (PBR base colour, linear,
/// from the face's or its ancestors' sRGB colour; grey otherwise), positions, normals, u32 indices.
pub fn glb(st: &Store, root: S, defl: f64, ang: f64) -> R<Vec<u8>> {
    let m = mesh::tessellate(st, root, defl, ang)?;
    let gs = groups(st, root, &m);
    let nv = m.pos.len() / 3;
    let mut bin: Vec<u8> = Vec::new();
    for x in m.pos.iter().chain(m.nrm.iter()) {
        bin.extend_from_slice(&x.to_le_bytes());
    }
    let mut lo = [f32::MAX; 3];
    let mut hi = [f32::MIN; 3];
    for v in m.pos.chunks(3) {
        for k in 0..3 {
            lo[k] = lo[k].min(v[k]);
            hi[k] = hi[k].max(v[k]);
        }
    }
    let mut j: Vec<u8> = Vec::new();
    put(&mut j, "{\"asset\":{\"version\":\"2.0\",\"generator\":\"nano kernel\"},\"scene\":0,\"scenes\":[{\"nodes\":[0]}],\"nodes\":[{\"mesh\":0");
    if let Some(n) = st.name(root) {
        put(&mut j, ",\"name\":\"");
        j.extend(n.iter().filter(|c| **c >= 32 && **c != b'"' && **c != b'\\'));
        put(&mut j, "\"");
    }
    put(&mut j, "}],\"meshes\":[{\"primitives\":[");
    let mut views = alloc::vec![(0usize, 12 * nv), (12 * nv, 12 * nv)];
    for (k, (_, tris)) in gs.iter().enumerate() {
        let off = bin.len();
        for &t in tris {
            for q in 0..3 {
                bin.extend_from_slice(&m.tri[3 * t + q].to_le_bytes());
            }
        }
        views.push((off, bin.len() - off));
        if k > 0 {
            put(&mut j, ",");
        }
        put(&mut j, "{\"attributes\":{\"POSITION\":0,\"NORMAL\":1},\"indices\":");
        uint(&mut j, 2 + k);
        put(&mut j, ",\"material\":");
        uint(&mut j, k);
        put(&mut j, "}");
    }
    put(&mut j, "]}],\"materials\":[");
    for (k, (c, _)) in gs.iter().enumerate() {
        if k > 0 {
            put(&mut j, ",");
        }
        let c = c.unwrap_or([0.7, 0.7, 0.72, 1.0]);
        put(&mut j, "{\"pbrMetallicRoughness\":{\"baseColorFactor\":[");
        for (i, x) in c.iter().enumerate() {
            if i > 0 {
                put(&mut j, ",");
            }
            // shape colours are sRGB; glTF base colours are linear
            let x = *x as f64;
            let lin = if i == 3 { x } else if x <= 0.04045 { x / 12.92 } else { powf((x + 0.055) / 1.055, 2.4) };
            jnum(lin, &mut j);
        }
        put(&mut j, "],\"metallicFactor\":0.0,\"roughnessFactor\":0.6},\"doubleSided\":false}");
    }
    put(&mut j, "],\"accessors\":[");
    for k in 0..views.len() {
        if k > 0 {
            put(&mut j, ",");
        }
        put(&mut j, "{\"bufferView\":");
        uint(&mut j, k);
        if k < 2 {
            put(&mut j, ",\"componentType\":5126,\"count\":");
            uint(&mut j, nv);
            put(&mut j, ",\"type\":\"VEC3\"");
            if k == 0 {
                for (tag, v) in [(",\"min\":[", lo), ("],\"max\":[", hi)] {
                    put(&mut j, tag);
                    for (i, x) in v.iter().enumerate() {
                        if i > 0 {
                            put(&mut j, ",");
                        }
                        jnum(*x as f64, &mut j);
                    }
                }
                put(&mut j, "]");
            }
        } else {
            put(&mut j, ",\"componentType\":5125,\"count\":");
            uint(&mut j, views[k].1 / 4);
            put(&mut j, ",\"type\":\"SCALAR\"");
        }
        put(&mut j, "}");
    }
    put(&mut j, "],\"bufferViews\":[");
    for (k, (off, len)) in views.iter().enumerate() {
        if k > 0 {
            put(&mut j, ",");
        }
        put(&mut j, "{\"buffer\":0,\"byteOffset\":");
        uint(&mut j, *off);
        put(&mut j, ",\"byteLength\":");
        uint(&mut j, *len);
        put(&mut j, if k < 2 { ",\"target\":34962}" } else { ",\"target\":34963}" });
    }
    put(&mut j, "],\"buffers\":[{\"byteLength\":");
    uint(&mut j, bin.len());
    put(&mut j, "}]}");
    while j.len() % 4 != 0 {
        j.push(b' ');
    }
    while bin.len() % 4 != 0 {
        bin.push(0);
    }
    let total = 12 + 8 + j.len() + 8 + bin.len();
    let mut o = Vec::with_capacity(total);
    o.extend_from_slice(b"glTF");
    o.extend_from_slice(&2u32.to_le_bytes());
    o.extend_from_slice(&(total as u32).to_le_bytes());
    o.extend_from_slice(&(j.len() as u32).to_le_bytes());
    o.extend_from_slice(b"JSON");
    o.extend_from_slice(&j);
    o.extend_from_slice(&(bin.len() as u32).to_le_bytes());
    o.extend_from_slice(b"BIN\0");
    o.extend_from_slice(&bin);
    Ok(o)
}

/// Wavefront OBJ (`mtl` false) or its MTL material library (`mtl` true): vertices,
/// normals, one `usemtl` group per colour.
pub fn obj(st: &Store, root: S, defl: f64, ang: f64, mtl: bool) -> R<Vec<u8>> {
    let m = mesh::tessellate(st, root, defl, ang)?;
    let gs = groups(st, root, &m);
    let mut o = Vec::new();
    put(&mut o, "# nano kernel\n");
    if mtl {
        for (k, (c, _)) in gs.iter().enumerate() {
            let c = c.unwrap_or([0.7, 0.7, 0.72, 1.0]);
            put(&mut o, "newmtl m");
            uint(&mut o, k);
            put(&mut o, "\nKd");
            for x in &c[..3] {
                o.push(b' ');
                jnum(*x as f64, &mut o);
            }
            put(&mut o, "\nd ");
            jnum(c[3] as f64, &mut o);
            put(&mut o, "\n");
        }
        return Ok(o);
    }
    put(&mut o, "mtllib nano.mtl\n");
    for (tag, a) in [("v", &m.pos), ("vn", &m.nrm)] {
        for v in a.chunks(3) {
            put(&mut o, tag);
            for x in v {
                o.push(b' ');
                jnum(*x as f64, &mut o);
            }
            o.push(b'\n');
        }
    }
    for (k, (_, tris)) in gs.iter().enumerate() {
        put(&mut o, "usemtl m");
        uint(&mut o, k);
        o.push(b'\n');
        for &t in tris {
            put(&mut o, "f");
            for q in 0..3 {
                let i = m.tri[3 * t + q] as usize + 1;
                o.push(b' ');
                uint(&mut o, i);
                put(&mut o, "//");
                uint(&mut o, i);
            }
            o.push(b'\n');
        }
    }
    Ok(o)
}

// ------------------------------------------------------------------ STL import

/// Triangles of an STL file, binary or ASCII (the binary layout when the size matches it).
fn stl_triangles(data: &[u8]) -> R<Vec<[V3; 3]>> {
    use crate::err::{fail, Code, NONE};
    let bin_n = if data.len() >= 84 { u32::from_le_bytes([data[80], data[81], data[82], data[83]]) as usize } else { usize::MAX };
    let mut tris = Vec::new();
    if bin_n != usize::MAX && data.len() == 84 + 50 * bin_n {
        let f = |o: usize| f32::from_le_bytes([data[o], data[o + 1], data[o + 2], data[o + 3]]) as f64;
        for i in 0..bin_n {
            let b = 84 + 50 * i + 12;
            tris.push([[f(b), f(b + 4), f(b + 8)], [f(b + 12), f(b + 16), f(b + 20)], [f(b + 24), f(b + 28), f(b + 32)]]);
        }
        return Ok(tris);
    }
    // ASCII: every `vertex x y z`, three to a facet
    let mut vs: Vec<V3> = Vec::new();
    let mut i = 0;
    while i + 6 <= data.len() {
        if &data[i..i + 6] == b"vertex" && (i == 0 || data[i - 1].is_ascii_whitespace()) {
            i += 6;
            let mut v = [0.0; 3];
            for x in v.iter_mut() {
                while i < data.len() && data[i].is_ascii_whitespace() {
                    i += 1;
                }
                let Some((n, k)) = crate::step::p21::parse_num(&data[i..]) else { return fail(Code::Parse, NONE, i as f64) };
                *x = n;
                i += k;
            }
            vs.push(v);
        } else {
            i += 1;
        }
    }
    if vs.is_empty() || vs.len() % 3 != 0 {
        return fail(Code::Parse, NONE, vs.len() as f64);
    }
    for t in vs.chunks(3) {
        tris.push([t[0], t[1], t[2]]);
    }
    Ok(tris)
}
