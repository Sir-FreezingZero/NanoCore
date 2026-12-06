//! Mesh exchange: STL (StlAPI_Writer), binary or ASCII, from the tessellation.
//! (glTF and OBJ join this module in milestone 8.)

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
