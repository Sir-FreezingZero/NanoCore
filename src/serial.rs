//! Native serialization (BRepTools::Write / BinTools): a shape and everything it uses,
//! as one little-endian binary blob, read back through the ordinary constructors (so a
//! file is validated like any input and lands in any store).
//!
//! Layout: "NKB1", version, then sections with counts: 2D curves, 3D curves and
//! surfaces, vertices, edges (with their pcurves on the shape's faces), wires, faces,
//! shells, solids, compounds, the root, names and colours, and an FNV-1a checksum.
//! Geometry references other geometry and topology references children by local index
//! (in the oriented-reference packing). Every number is stored exactly (f64), with
//! tolerances and lineage tags, so a shape survives a round trip bit for bit; tags are
//! kept when read into a fresh store and shifted past the store's tags otherwise. The
//! same shape always writes the same bytes.

use crate::build::M;
use crate::err::{fail, Code, Error, R, NONE};
use crate::geom::{Curve, Curve2, Nurbs, Surf};
use crate::math::*;
use crate::topo::{Kind, Store, S};
use alloc::vec::Vec;

const MAGIC: &[u8; 4] = b"NKB1";
const VERSION: u32 = 2;

struct W(Vec<u8>);
impl W {
    fn u(&mut self, x: u32) {
        self.0.extend_from_slice(&x.to_le_bytes());
    }
    fn f(&mut self, x: f64) {
        self.0.extend_from_slice(&x.to_le_bytes());
    }
    fn fs(&mut self, x: &[f64]) {
        x.iter().for_each(|v| self.f(*v));
    }
    fn fr(&mut self, f: &Frame) {
        self.fs(&f.o);
        self.fs(&f.x);
        self.fs(&f.z);
    }
    fn nurbs(&mut self, g: &crate::geom::Geo, h: &Nurbs) {
        self.u(h.deg[0] as u32);
        self.u(h.deg[1] as u32);
        self.u(h.n[0]);
        self.u(h.n[1]);
        self.u(h.rational as u32);
        self.fs(&g.reals[h.off as usize..h.off as usize + h.len()]);
    }
}

/// Local numbering of one kind of item, in first-use order.
#[derive(Default)]
struct Ids {
    map: M,
    list: Vec<u32>,
}
impl Ids {
    fn id(&mut self, x: u32) -> u32 {
        if let Some(i) = self.map.get(x) {
            return i;
        }
        let i = self.list.len() as u32;
        self.map.set(x, i);
        self.list.push(x);
        i
    }
}

fn kind_ix(k: Kind) -> usize {
    k as usize
}

/// Serialize `root` and everything below it.
pub fn write(st: &Store, root: S) -> R<Vec<u8>> {
    st.chk(root, None)?;
    // topology in traversal order
    let mut topo: [Ids; 7] = Default::default();
    // compounds may contain compounds: number them children first so a reader can build
    // them in file order
    fn post(st: &Store, s: S, ids: &mut Ids) {
        if s.kind() != Kind::Compound || ids.map.get(s.idx()).is_some() {
            return;
        }
        for &k in st.kids(s) {
            post(st, k, ids);
        }
        ids.id(s.idx());
    }
    post(st, root, &mut topo[Kind::Compound as usize]);
    let mut order: Vec<S> = Vec::new();
    st.walk(root, &mut |s, _| {
        let k = kind_ix(s.kind());
        if k != Kind::Compound as usize && topo[k].map.get(s.idx()).is_none() {
            topo[k].id(s.idx());
            order.push(s.fwd());
        }
    });
    let (mut c3, mut c2, mut sf) = (Ids::default(), Ids::default(), Ids::default());
    // surfaces of faces, then curves of edges; dependent geometry gets ids on demand
    let faces: Vec<u32> = topo[Kind::Face as usize].list.clone();
    for &f in &faces {
        sf.id(st.f[f as usize].s);
    }
    // geometry records are written depth-first so references point backwards
    let mut gw = W(Vec::new());
    let mut done_s = M::default();
    let mut done_c = M::default();
    fn put_c(st: &Store, c: u32, c3: &mut Ids, done: &mut M, w: &mut W) {
        if done.get(c).is_some() {
            return;
        }
        done.set(c, 1);
        let g = &st.g;
        w.u(c3.id(c));
        match &g.curves[c as usize] {
            Curve::Line { o, d } => {
                w.u(0);
                w.fs(o);
                w.fs(d);
            }
            Curve::Conic { f, a, b } => {
                w.u(1);
                w.fr(f);
                w.f(*a);
                w.f(*b);
            }
            Curve::Nurbs(h) => {
                w.u(2);
                w.nurbs(g, h);
            }
        }
    }
    fn put_s(st: &Store, s: u32, sf: &mut Ids, c3: &mut Ids, ds: &mut M, dc: &mut M, w: &mut W) {
        if ds.get(s).is_some() {
            return;
        }
        ds.set(s, 1);
        let g = &st.g;
        // dependencies first
        match g.surfs[s as usize] {
            Surf::Extrusion { c, .. } | Surf::Revolution { c, .. } => put_c(st, c, c3, dc, w),
            Surf::Offset { s: b, .. } => put_s(st, b, sf, c3, ds, dc, w),
            _ => {}
        }
        w.u(0x8000_0000 | sf.id(s));
        match &g.surfs[s as usize] {
            Surf::Plane { f } => {
                w.u(0);
                w.fr(f);
            }
            Surf::Cyl { f, r } => {
                w.u(1);
                w.fr(f);
                w.f(*r);
            }
            Surf::Cone { f, r, a } => {
                w.u(2);
                w.fr(f);
                w.f(*r);
                w.f(*a);
            }
            Surf::Sphere { f, r } => {
                w.u(3);
                w.fr(f);
                w.f(*r);
            }
            Surf::Torus { f, big, r } => {
                w.u(4);
                w.fr(f);
                w.f(*big);
                w.f(*r);
            }
            Surf::Nurbs(h) => {
                w.u(5);
                w.nurbs(g, h);
            }
            Surf::Extrusion { c, d } => {
                w.u(6);
                w.u(c3.map.get(*c).unwrap());
                w.fs(d);
            }
            Surf::Revolution { c, o, a } => {
                w.u(7);
                w.u(c3.map.get(*c).unwrap());
                w.fs(o);
                w.fs(a);
            }
            Surf::Offset { s: b, d } => {
                w.u(8);
                w.u(sf.map.get(*b).unwrap());
                w.f(*d);
            }
        }
    }
    for &f in &faces {
        put_s(st, st.f[f as usize].s, &mut sf, &mut c3, &mut done_s, &mut done_c, &mut gw);
    }
    for &e in &topo[Kind::Edge as usize].list.clone() {
        let c = st.e[e as usize].c;
        if c != NONE {
            put_c(st, c, &mut c3, &mut done_c, &mut gw);
        }
    }
    // pcurves on the shape's faces' surfaces
    let mut pw = W(Vec::new());
    for &e in &topo[Kind::Edge as usize].list {
        let mut k = st.e[e as usize].pc;
        let mut recs = Vec::new();
        while k != NONE {
            let p = st.pc[k as usize];
            if let Some(ls) = sf.map.get(p.s) {
                recs.push((ls, p.c));
            }
            k = p.next;
        }
        recs.reverse(); // oldest first, as they were added
        pw.u(recs.len() as u32);
        for (ls, c) in recs {
            pw.u(ls);
            for x in c {
                pw.u(if x == NONE { NONE } else { c2.id(x) });
            }
        }
    }
    let mut w = W(Vec::new());
    w.0.extend_from_slice(MAGIC);
    w.u(VERSION);
    // 2D curves
    w.u(c2.list.len() as u32);
    for &c in &c2.list {
        match &st.g.curves2[c as usize] {
            Curve2::Line { o, d } => {
                w.u(0);
                w.fs(o);
                w.fs(d);
            }
            Curve2::Conic { o, x, a, b, ccw } => {
                w.u(1);
                w.fs(o);
                w.fs(x);
                w.f(*a);
                w.f(*b);
                w.u(*ccw as u32);
            }
            Curve2::Nurbs(h) => {
                w.u(2);
                w.nurbs(&st.g, h);
            }
        }
    }
    // 3D curves and surfaces (interleaved records, references backwards)
    w.u((c3.list.len() + sf.list.len()) as u32);
    w.0.extend_from_slice(&gw.0);
    let local = |s: S, topo: &[Ids; 7]| -> u32 { S::new(s.kind(), topo[kind_ix(s.kind())].map.get(s.idx()).unwrap()).xor(s.rev()).0 };
    for k in [Kind::Vertex, Kind::Edge, Kind::Wire, Kind::Face, Kind::Shell, Kind::Solid, Kind::Compound] {
        let list = &topo[kind_ix(k)].list;
        w.u(list.len() as u32);
        for &i in list {
            match k {
                Kind::Vertex => {
                    let v = st.v[i as usize];
                    w.fs(&v.p);
                    w.f(v.tol);
                    w.u(v.tag);
                }
                Kind::Edge => {
                    let e = st.e[i as usize];
                    w.u(if e.c == NONE { NONE } else { c3.map.get(e.c).unwrap() });
                    w.fs(&e.t);
                    w.u(topo[0].map.get(e.v[0]).unwrap());
                    w.u(topo[0].map.get(e.v[1]).unwrap());
                    w.f(e.tol);
                    w.u(e.tag);
                }
                Kind::Face => {
                    let f = st.f[i as usize];
                    w.u(sf.map.get(f.s).unwrap());
                    w.f(f.tol);
                    w.u(f.tag);
                }
                _ => {}
            }
            if !matches!(k, Kind::Vertex | Kind::Edge) {
                let kids = st.kids(S::new(k, i));
                w.u(kids.len() as u32);
                for &c in kids {
                    w.u(local(c, &topo));
                }
            }
        }
        if k == Kind::Edge {
            w.0.extend_from_slice(&pw.0);
        }
    }
    w.u(local(root, &topo));
    // names and colours of shapes in the file (latest per shape and kind)
    let mut ats: Vec<(u32, &crate::topo::Attr)> = Vec::new();
    for a in st.attrs.iter().rev() {
        let s = S(a.s);
        if let Some(l) = topo[kind_ix(s.kind())].map.get(s.idx()) {
            let ls = S::new(s.kind(), l).0;
            if !ats.iter().any(|x| x.0 == ls && x.1.kind == a.kind) {
                ats.push((ls, a));
            }
        }
    }
    ats.reverse();
    w.u(ats.len() as u32);
    for (ls, a) in ats {
        w.u(ls);
        w.u(a.kind as u32);
        if a.kind == 0 {
            let b = &st.bytes[a.name.off as usize..(a.name.off + a.name.n) as usize];
            w.u(b.len() as u32);
            w.0.extend_from_slice(b);
        } else {
            a.rgba.iter().for_each(|x| w.f(*x as f64));
        }
    }
    let h = fnv(&w.0);
    w.u(h);
    Ok(w.0)
}

/// FNV-1a 32-bit checksum (detects damaged files).
fn fnv(b: &[u8]) -> u32 {
    let mut h: u32 = 0x811c_9dc5;
    for &x in b {
        h = (h ^ x as u32).wrapping_mul(0x0100_0193);
    }
    h
}

struct Rd<'a> {
    b: &'a [u8],
    i: usize,
}
impl Rd<'_> {
    fn u(&mut self) -> R<u32> {
        let s = self.b.get(self.i..self.i + 4).ok_or(Error::new(Code::Parse, NONE, self.i as f64))?;
        self.i += 4;
        Ok(u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
    }
    fn f(&mut self) -> R<f64> {
        let s = self.b.get(self.i..self.i + 8).ok_or(Error::new(Code::Parse, NONE, self.i as f64))?;
        self.i += 8;
        let mut a = [0u8; 8];
        a.copy_from_slice(s);
        Ok(f64::from_le_bytes(a))
    }
    fn fs<const N: usize>(&mut self) -> R<[f64; N]> {
        let mut o = [0.0; N];
        for x in o.iter_mut() {
            *x = self.f()?;
        }
        Ok(o)
    }
    fn fv(&mut self, n: usize) -> R<Vec<f64>> {
        if n > (self.b.len() - self.i) / 8 {
            return fail(Code::Parse, NONE, self.i as f64);
        }
        let mut v = Vec::with_capacity(n);
        for _ in 0..n {
            v.push(self.f()?);
        }
        Ok(v)
    }
    fn frame(&mut self) -> R<Frame> {
        let o = self.fs::<3>()?;
        let x = self.fs::<3>()?;
        let z = self.fs::<3>()?;
        let ok = |v: V3| abs(len(v) - 1.0) < 1e-9;
        if !ok(x) || !ok(z) || abs(dot(x, z)) > 1e-9 {
            return fail(Code::Parse, NONE, 1.0);
        }
        Ok(Frame { o, x, z })
    }
    /// NURBS record -> constructor call (kind 0 curve, 1 2D curve, 2 surface)
    fn nurbs(&mut self, g: &mut crate::geom::Geo, kind: u8) -> R<u32> {
        let (du, dv, nu, nv, rat) = (self.u()?, self.u()?, self.u()?, self.u()?, self.u()? != 0);
        if nu > 1 << 20 || nv > 1 << 20 || du > 30 || dv > 30 {
            return fail(Code::Parse, NONE, 2.0);
        }
        let dim = if kind == 1 { 2 } else { 3 };
        let ku = (nu + du + 1) as usize;
        let kv = if kind == 2 { (nv + dv + 1) as usize } else { 0 };
        let ncp = (nu * nv.max(1)) as usize;
        let d = self.fv(ku + kv + ncp * dim + if rat { ncp } else { 0 })?;
        let (k1, rest) = d.split_at(ku);
        let (k2, rest) = rest.split_at(kv);
        let (cp, wt) = rest.split_at(ncp * dim);
        g.nurbs(kind, [du, dv], [nu, if kind == 2 { nv } else { 1 }], cp, if rat { Some(wt) } else { None }, k1, k2)
    }
}

/// Read a blob written by `write` into the store; returns the root shape.
pub fn read(st: &mut Store, bytes: &[u8]) -> R<S> {
    let mark = st.mark();
    let tag0 = st.next_tag;
    let r = read_in(st, bytes);
    if r.is_err() {
        let _ = st.rollback(mark);
        st.next_tag = tag0;
    }
    r
}

fn read_in(st: &mut Store, bytes: &[u8]) -> R<S> {
    if bytes.len() < 12 || &bytes[0..4] != MAGIC {
        return fail(Code::Parse, NONE, 0.0);
    }
    let n = bytes.len() - 4;
    if fnv(&bytes[..n]) != u32::from_le_bytes([bytes[n], bytes[n + 1], bytes[n + 2], bytes[n + 3]]) {
        return fail(Code::Parse, NONE, -1.0);
    }
    let bytes = &bytes[..n];
    let mut r = Rd { b: bytes, i: 4 };
    if r.u()? != VERSION {
        return fail(Code::Parse, NONE, 1.0);
    }
    let bad = |x: u32| Error::new(Code::Parse, NONE, x as f64);
    let n2 = r.u()?;
    let mut c2 = Vec::new();
    for _ in 0..n2 {
        let g = &mut st.g;
        c2.push(match r.u()? {
            0 => {
                let (o, d) = (r.fs::<2>()?, r.fs::<2>()?);
                g.line2(o, d)?
            }
            1 => {
                let (o, x, a, b, ccw) = (r.fs::<2>()?, r.fs::<2>()?, r.f()?, r.f()?, r.u()? != 0);
                g.conic2(o, x, a, b, ccw)?
            }
            2 => r.nurbs(g, 1)?,
            t => return Err(bad(t)),
        });
    }
    let ng = r.u()?;
    let (mut c3, mut sf): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
    for _ in 0..ng {
        let id = r.u()?;
        let is_s = id & 0x8000_0000 != 0;
        let id = (id & 0x7fff_ffff) as usize;
        if id != if is_s { sf.len() } else { c3.len() } {
            return Err(bad(3));
        }
        let t = r.u()?;
        let g = &mut st.g;
        let x = if !is_s {
            match t {
                0 => {
                    let (o, d) = (r.fs::<3>()?, r.fs::<3>()?);
                    g.line(o, d)?
                }
                1 => {
                    let f = r.frame()?;
                    let (a, b) = (r.f()?, r.f()?);
                    g.conic(f, a, b)?
                }
                2 => r.nurbs(g, 0)?,
                _ => return Err(bad(t)),
            }
        } else {
            match t {
                0..=4 => {
                    let f = r.frame()?;
                    match t {
                        0 => g.plane(f)?,
                        1 => g.cylinder(f, r.f()?)?,
                        2 => {
                            let (rr, a) = (r.f()?, r.f()?);
                            g.cone(f, rr, a)?
                        }
                        3 => g.sphere(f, r.f()?)?,
                        _ => {
                            let (b, rr) = (r.f()?, r.f()?);
                            g.torus(f, b, rr)?
                        }
                    }
                }
                5 => r.nurbs(g, 2)?,
                6 | 7 => {
                    let c = *c3.get(r.u()? as usize).ok_or(bad(4))?;
                    let a = r.fs::<3>()?;
                    if t == 6 { g.extrusion(c, a)? } else { g.revolution(c, a, r.fs::<3>()?)? }
                }
                8 => {
                    let b = *sf.get(r.u()? as usize).ok_or(bad(5))?;
                    g.offset(b, r.f()?)?
                }
                _ => return Err(bad(t)),
            }
        };
        if is_s { sf.push(x) } else { c3.push(x) }
    }
    let fresh = st.next_tag == 0;
    let base = st.next_tag;
    let mut maxtag = 0u32;
    let mut tag = |t: u32| -> u32 {
        let nt = if fresh { t } else { base + t };
        maxtag = maxtag.max(nt);
        nt
    };
    let mut ids: [Vec<u32>; 7] = Default::default();
    let map = |ids: &[Vec<u32>; 7], x: u32| -> R<S> {
        let s = S(x);
        let k = (x >> 29) as usize;
        let i = *ids.get(k).and_then(|v| v.get(s.idx() as usize)).ok_or(Error::new(Code::Parse, NONE, 6.0))?;
        Ok(S::new(s.kind(), i).xor(s.rev()))
    };
    for k in [Kind::Vertex, Kind::Edge, Kind::Wire, Kind::Face, Kind::Shell, Kind::Solid, Kind::Compound] {
        let n = r.u()?;
        if n as usize > bytes.len() {
            return Err(bad(7));
        }
        for _ in 0..n {
            let s = match k {
                Kind::Vertex => {
                    let (p, tol, t) = (r.fs::<3>()?, r.f()?, r.u()?);
                    let v = st.vertex(p, tol)?;
                    st.v[v.i()].tag = tag(t);
                    v
                }
                Kind::Edge => {
                    let c = r.u()?;
                    let c = if c == NONE { NONE } else { *c3.get(c as usize).ok_or(bad(8))? };
                    let t = r.fs::<2>()?;
                    let (a, b) = (r.u()?, r.u()?);
                    let (tol, tg) = (r.f()?, r.u()?);
                    let va = *ids[0].get(a as usize).ok_or(bad(9))?;
                    let vb = *ids[0].get(b as usize).ok_or(bad(9))?;
                    let e = st.edge(c, t[0], t[1], S::new(Kind::Vertex, va), S::new(Kind::Vertex, vb), tol)?;
                    st.e[e.i()].tag = tag(tg);
                    e
                }
                Kind::Face => {
                    let s = *sf.get(r.u()? as usize).ok_or(bad(10))?;
                    let (tol, tg) = (r.f()?, r.u()?);
                    let nk = r.u()?;
                    let mut ws = Vec::new();
                    for _ in 0..nk {
                        let x = r.u()?;
                        ws.push(map(&ids, x)?);
                    }
                    let f = st.face(s, &ws, tol)?;
                    st.f[f.i()].tag = tag(tg);
                    f
                }
                _ => {
                    let nk = r.u()?;
                    let mut ks = Vec::new();
                    for _ in 0..nk {
                        let x = r.u()?;
                        ks.push(map(&ids, x)?);
                    }
                    match k {
                        Kind::Wire => st.wire(&ks)?,
                        Kind::Shell => st.shell(&ks)?,
                        Kind::Solid => st.solid(&ks)?,
                        _ => st.compound(&ks)?,
                    }
                }
            };
            ids[kind_ix(k)].push(s.idx());
        }
        if k == Kind::Edge {
            for i in 0..ids[1].len() {
                let np = r.u()?;
                for _ in 0..np {
                    let s = *sf.get(r.u()? as usize).ok_or(bad(11))?;
                    let (a, b) = (r.u()?, r.u()?);
                    let pa = *c2.get(a as usize).ok_or(bad(12))?;
                    let pb = if b == NONE { NONE } else { *c2.get(b as usize).ok_or(bad(12))? };
                    st.add_pcurve(S::new(Kind::Edge, ids[1][i]), s, [pa, pb])?;
                }
            }
        }
    }
    let root = map(&ids, r.u()?)?;
    let na = r.u()?;
    for _ in 0..na {
        let s = map(&ids, r.u()?)?;
        if r.u()? == 0 {
            let n = r.u()? as usize;
            let b = bytes.get(r.i..r.i + n).ok_or(bad(14))?;
            r.i += n;
            st.set_name(s, b)?;
        } else {
            let c = r.fs::<4>()?;
            st.set_color(s, [c[0] as f32, c[1] as f32, c[2] as f32, c[3] as f32])?;
        }
    }
    if r.i != bytes.len() {
        return Err(bad(13));
    }
    st.next_tag = st.next_tag.max(maxtag);
    Ok(root)
}
