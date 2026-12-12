//! Mesh exchange from the tessellation: STL (StlAPI_Writer), binary or ASCII;
//! glTF 2.0 binary (.glb) and Wavefront OBJ/MTL, with colours from shape attributes.

use crate::err::R;
use crate::math::*;
use crate::mesh;
use crate::step::p21::fmt_num;
use crate::topo::{Store, S};
use alloc::vec::Vec;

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

/// Shape from an STL file (StlAPI_Reader): identical vertices welded, degenerate
/// triangles dropped, triangles that share an edge sharing it; a solid when every edge
/// has two triangles (turned outward if the file's winding is inward), else a shell.
/// With `merge` > 0, neighbouring triangles whose vertices lie within `merge` of one plane
/// become one planar face (the planar faces of a CAD part come back as faces, not
/// triangles); 0 keeps a face per triangle; < 0 merges within 1e-6 of the model's size.
pub fn stl_read(st: &mut Store, data: &[u8], merge: f64) -> R<S> {
    use crate::err::{fail, Code, NONE};
    let tris = stl_triangles(data)?;
    // (a negative tolerance: 1e-6 of the model's size, enough for the files' f32 rounding)
    let merge = if merge < 0.0 { 1e-6 * tris.iter().flatten().fold(1e-3f64, |m, p| max(m, max(abs(p[0]), max(abs(p[1]), abs(p[2]))))) } else { merge };
    // weld: equal coordinates are one vertex
    let mut pts: Vec<(V3, u32)> = Vec::with_capacity(3 * tris.len());
    for (i, t) in tris.iter().enumerate() {
        for (k, p) in t.iter().enumerate() {
            pts.push((*p, (3 * i + k) as u32));
        }
    }
    let key = |p: &V3| (p[0].to_bits(), p[1].to_bits(), p[2].to_bits());
    crate::math::sort_by(&mut pts, |a, b| key(&a.0) < key(&b.0));
    let mut vid = alloc::vec![0u32; pts.len()];
    let mut uniq: Vec<V3> = Vec::new();
    for (j, (p, slot)) in pts.iter().enumerate() {
        if j == 0 || key(p) != key(&pts[j - 1].0) {
            uniq.push(*p);
        }
        vid[*slot as usize] = uniq.len() as u32 - 1;
    }
    // triangles (vertex ids), degenerate ones dropped
    let mut tv: Vec<[u32; 3]> = Vec::new();
    for i in 0..tris.len() {
        let t = [vid[3 * i], vid[3 * i + 1], vid[3 * i + 2]];
        if t[0] == t[1] || t[1] == t[2] || t[0] == t[2] {
            continue;
        }
        let (a, b, c) = (uniq[t[0] as usize], uniq[t[1] as usize], uniq[t[2] as usize]);
        if len(cross(sub(b, a), sub(c, a))) <= 1e-300 {
            continue;
        }
        tv.push(t);
    }
    if tv.is_empty() {
        return fail(Code::Degenerate, NONE, 0.0);
    }
    let nt = tv.len();
    // directed half-edges (a, b, triangle): neighbours across each edge
    let mut he: Vec<(u32, u32, u32)> = Vec::with_capacity(3 * nt);
    for (i, t) in tv.iter().enumerate() {
        for k in 0..3 {
            let (a, b) = (t[k], t[(k + 1) % 3]);
            he.push((a.min(b), a.max(b), i as u32));
        }
    }
    crate::math::sort_by(&mut he, |a, b| a < b);
    // per triangle side: the other triangle across it (only where exactly two share it)
    let mut nb = alloc::vec![u32::MAX; 3 * nt];
    let mut closed = true;
    let mut j = 0;
    while j < he.len() {
        let mut k = j;
        while k < he.len() && he[k].0 == he[j].0 && he[k].1 == he[j].1 {
            k += 1;
        }
        if k - j == 2 {
            let (t0, t1) = (he[j].2 as usize, he[j + 1].2 as usize);
            let side = |t: usize| (0..3).find(|&s| { let (a, b) = (tv[t][s], tv[t][(s + 1) % 3]); a.min(b) == he[j].0 && a.max(b) == he[j].1 }).unwrap();
            nb[3 * t0 + side(t0)] = t1 as u32;
            nb[3 * t1 + side(t1)] = t0 as u32;
        } else {
            closed = false;
        }
        j = k;
    }
    // regions: triangles grown from a seed while every vertex stays within `merge` of the
    // seed's plane (merge 0: each triangle alone)
    let normal = |t: &[u32; 3]| { let (a, b, c) = (uniq[t[0] as usize], uniq[t[1] as usize], uniq[t[2] as usize]); unit(cross(sub(b, a), sub(c, a)), 1e-300).unwrap_or([0.0; 3]) };
    let mut reg = alloc::vec![u32::MAX; nt];
    let mut regions: Vec<(V3, V3)> = Vec::new(); // (point, normal)
    let mut stack: Vec<usize> = Vec::new();
    for s0 in 0..nt {
        if reg[s0] != u32::MAX {
            continue;
        }
        let r = regions.len() as u32;
        let n0 = normal(&tv[s0]);
        let p0 = uniq[tv[s0][0] as usize];
        regions.push((p0, n0));
        reg[s0] = r;
        if merge > 0.0 {
            stack.push(s0);
            while let Some(t) = stack.pop() {
                for s in 0..3 {
                    let o = nb[3 * t + s];
                    if o == u32::MAX || reg[o as usize] != u32::MAX {
                        continue;
                    }
                    let ot = tv[o as usize];
                    if dot(normal(&ot), n0) > 0.0 && ot.iter().all(|v| abs(dot(sub(uniq[*v as usize], p0), n0)) <= merge) {
                        reg[o as usize] = r;
                        stack.push(o as usize);
                    }
                }
            }
        }
    }
    // each region's flatness (its vertices' furthest from its plane), and each vertex's
    // tolerance: the largest of its regions'
    let mut rtol = alloc::vec![0.0f64; regions.len()];
    let mut vtol = alloc::vec![0.0f64; uniq.len()];
    for (i, t) in tv.iter().enumerate() {
        let r = reg[i] as usize;
        let (p0, n0) = regions[r];
        for v in t {
            rtol[r] = max(rtol[r], abs(dot(sub(uniq[*v as usize], p0), n0)));
        }
    }
    for (i, t) in tv.iter().enumerate() {
        for v in t {
            vtol[*v as usize] = max(vtol[*v as usize], 2.0 * rtol[reg[i] as usize]);
        }
    }
    // the vertices and the edges between regions (and on open boundaries)
    let mut vs: Vec<S> = alloc::vec![S::NONE; uniq.len()];
    let mut edge_of: Vec<((u32, u32), S)> = Vec::new();
    let mut faces = Vec::with_capacity(regions.len());
    // boundary half-edges per region, in its triangles' winding
    let mut bnd: Vec<(u32, u32, u32)> = Vec::new(); // (region, from, to)
    for (i, t) in tv.iter().enumerate() {
        for s in 0..3 {
            let o = nb[3 * i + s];
            if o != u32::MAX && reg[o as usize] == reg[i] {
                continue;
            }
            bnd.push((reg[i], t[s], t[(s + 1) % 3]));
        }
    }
    crate::math::sort_by(&mut bnd, |a, b| a < b);
    let mut b0 = 0;
    while b0 < bnd.len() {
        let r = bnd[b0].0;
        let mut b1 = b0;
        while b1 < bnd.len() && bnd[b1].0 == r {
            b1 += 1;
        }
        let mut hs: Vec<(u32, u32)> = bnd[b0..b1].iter().map(|x| (x.1, x.2)).collect();
        b0 = b1;
        // chain the region's boundary into loops (a vertex left by more than one boundary
        // edge would make the chaining ambiguous: such regions are not merged)
        let mut loops: Vec<Vec<(u32, u32)>> = Vec::new();
        crate::math::sort_by(&mut hs, |a, b| a < b);
        if hs.windows(2).any(|w| w[0].0 == w[1].0) {
            return fail(Code::Topology, NONE, r as f64);
        }
        let mut used = alloc::vec![false; hs.len()];
        for st0 in 0..hs.len() {
            if used[st0] {
                continue;
            }
            let mut lp = Vec::new();
            let mut cur = st0;
            loop {
                used[cur] = true;
                lp.push(hs[cur]);
                let to = hs[cur].1;
                let Ok(nx) = hs.binary_search_by_key(&to, |x| x.0) else { return fail(Code::NotClosed, NONE, r as f64) };
                if used[nx] {
                    break;
                }
                cur = nx;
            }
            if lp.last().map(|x| x.1) != Some(lp[0].0) {
                return fail(Code::NotClosed, NONE, r as f64);
            }
            loops.push(lp);
        }
        // the region's plane: through its seed, along its seed's normal (a triangle: exact)
        let (p0, n0) = regions[r as usize];
        let fr = Frame::new(p0, n0, None).ok_or(crate::err::Error::new(Code::Degenerate, NONE, r as f64))?;
        let s = st.g.plane(fr)?;
        // wires: the outer loop (counter-clockwise about the normal) first
        let mut ws: Vec<(f64, S)> = Vec::new();
        let ftol = 2.0 * rtol[r as usize];
        for lp in &loops {
            let mut es = Vec::with_capacity(lp.len());
            let mut area = [0.0; 3];
            for &(a, b) in lp {
                for v in [a, b] {
                    if vs[v as usize] == S::NONE {
                        vs[v as usize] = st.vertex(uniq[v as usize], vtol[v as usize])?;
                    }
                }
                let k = (a.min(b), a.max(b));
                let e = match edge_of.binary_search_by_key(&k, |x| x.0) {
                    Ok(i) => edge_of[i].1,
                    Err(i) => {
                        let (pa, pb) = (uniq[k.0 as usize], uniq[k.1 as usize]);
                        let c = st.g.line(pa, sub(pb, pa))?;
                        let e = st.edge(c, 0.0, dist(pa, pb), vs[k.0 as usize], vs[k.1 as usize], min(vtol[k.0 as usize], vtol[k.1 as usize]))?;
                        edge_of.insert(i, (k, e));
                        e
                    }
                };
                es.push(if a == k.0 { e } else { e.flip() });
                area = add(area, cross(uniq[a as usize], uniq[b as usize]));
            }
            ws.push((dot(area, n0), st.wire(&es)?));
        }
        crate::math::sort_by(&mut ws, |a, b| b.0 < a.0);
        if ws.iter().filter(|w| w.0 > 0.0).count() != 1 {
            return fail(Code::Topology, NONE, r as f64);
        }
        let wires: Vec<S> = ws.iter().map(|w| w.1).collect();
        // (pcurves: the edges projected into the plane, which they lie in to its flatness)
        let f = if ftol == 0.0 {
            crate::build::face_auto(st, s, &wires, 0.0)?
        } else {
            let y = fr.y();
            for &w in &wires {
                for e in st.kids(w).to_vec() {
                    let ed = st.e[e.i()];
                    let crate::geom::Curve::Line { o, d } = st.g.curves[ed.c as usize] else { return fail(Code::Geometry, e.0, 0.0) };
                    let q = fr.to_local(o);
                    let c2 = st.g.line2([q[0], q[1]], [dot(d, fr.x), dot(d, y)])?;
                    st.add_pcurve(e.fwd(), s, [c2, crate::err::NONE])?;
                }
            }
            st.face(s, &wires, ftol)?
        };
        faces.push(f);
    }
    let sh = st.shell(&faces)?;
    if !closed {
        return Ok(sh);
    }
    let so = st.solid(&[sh])?;
    // outward: a positive volume (else the file's winding was inward)
    if crate::mass::volume(st, so)? >= 0.0 {
        return Ok(so);
    }
    let flipped: Vec<S> = faces.iter().map(|f| f.flip()).collect();
    let sh = st.shell(&flipped)?;
    st.solid(&[sh])
}
