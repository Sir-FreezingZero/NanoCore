//! IGES 5.3 import: trimmed surfaces (144, 143), B-rep solids (186) and the curves and
//! surfaces they are made of. Faces are assembled like STEP faces (same pcurve, seam and
//! pole handling); loose faces are then sewn into shells and solids.
use crate::err::{fail, Code, Error, R, NONE};
use crate::geom::Surf;
use crate::math::*;
use crate::step::p21::{parse_num, P21};
use crate::step::read::Reader;
use crate::topo::{IdMap, Kind, Store, S};
use crate::{eval, fit};
use alloc::vec::Vec;

/// Directory entry: type, form, first parameter line, line count, transform pointer,
/// status (subordinate switch in the hundreds' and thousands' digits).
#[derive(Clone, Copy)]
struct De {
    ty: u32,
    form: i32,
    p0: u32,
    xf: u32,
    status: u32,
}

/// Affine map [R | T] (rows), in model units.
type Xf = [[f64; 4]; 3];
const ID: Xf = [[1.0, 0.0, 0.0, 0.0], [0.0, 1.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0]];

fn mul(a: &Xf, b: &Xf) -> Xf {
    let mut c = [[0.0; 4]; 3];
    for i in 0..3 {
        for j in 0..4 {
            c[i][j] = (0..3).map(|k| a[i][k] * b[k][j]).sum::<f64>() + if j == 3 { a[i][3] } else { 0.0 };
        }
    }
    c
}

/// A curve piece: 3D curve and parameter range.
type Piece = (u32, f64, f64);

struct Ig<'a, 'r, 's> {
    lines: Vec<&'a [u8]>,
    /// first P line index
    pstart: usize,
    d: Vec<De>,
    /// mm per model unit
    unit: f64,
    /// the file's resolution (mm)
    res: f64,
    rd: Reader<'r, 's>,
    /// surface per DE (cached: faces on one surface share it)
    surfs: IdMap,
    /// B-rep: vertices per (vertex list DE, index), edges per (edge list DE, index)
    /// B-rep lists: start of each vertex list (DE) in `vtab`, of each edge list in
    /// `etab` (an edge: first edge index and count of the edges it became, 0 = not yet)
    vbase: IdMap,
    vtab: Vec<u32>,
    ebase: IdMap,
    etab: Vec<(u32, u32)>,
    /// parameters of the vertex and edge lists, parsed once (list DE -> slot)
    lmap: IdMap,
    lists: Vec<Vec<f64>>,
}

/// Parse free-format parameters: numbers (D exponents allowed), Hollerith strings (as
/// NaN), empty fields (0).
fn params(src: &[u8], pd: u8, rd: u8) -> Vec<f64> {
    let mut out = Vec::new();
    let mut i = 0;
    loop {
        while i < src.len() && src[i] == b' ' {
            i += 1;
        }
        // Hollerith string nH...
        let mut j = i;
        while j < src.len() && src[j].is_ascii_digit() {
            j += 1;
        }
        if j > i && j < src.len() && (src[j] == b'H' || src[j] == b'h') {
            let n = parse_num(&src[i..j]).map_or(0, |x| x.0 as usize);
            i = (j + 1 + n).min(src.len());
            out.push(f64::NAN);
        } else {
            let mut k = i;
            while k < src.len() && src[k] != pd && src[k] != rd {
                k += 1;
            }
            let mut tok: Vec<u8> = src[i..k].iter().filter(|c| **c != b' ').map(|c| if *c == b'D' || *c == b'd' { b'E' } else { *c }).collect();
            if tok.last() == Some(&b'.') {
                tok.push(b'0');
            }
            out.push(parse_num(&tok).map_or(0.0, |x| x.0));
            i = k;
        }
        while i < src.len() && src[i] == b' ' {
            i += 1;
        }
        if i >= src.len() || src[i] == rd {
            return out;
        }
        i += 1;
    }
}

impl<'a, 'r, 's> Ig<'a, 'r, 's> {
    fn st(&mut self) -> &mut Store {
        self.rd.st
    }

    fn de(&self, p: f64) -> R<De> {
        let k = p as usize;
        if p < 1.0 || k % 2 == 0 || k / 2 >= self.d.len() {
            return fail(Code::Parse, p as u32, 1.0);
        }
        Ok(self.d[k / 2])
    }

    /// Parameters of entity `p` (a DE number); [0] is its type.
    fn par(&self, p: f64) -> R<Vec<f64>> {
        let e = self.de(p)?;
        let mut buf = Vec::new();
        let mut l = self.pstart + e.p0 as usize - 1;
        let tag = p as u32;
        while l < self.lines.len() {
            let ln = self.lines[l];
            if ln.len() < 73 || ln[72] != b'P' {
                break;
            }
            let back = parse_num(ln[64..72].trim_ascii()).map_or(0, |x| x.0 as u32);
            if back != tag {
                break;
            }
            buf.extend_from_slice(&ln[..64]);
            l += 1;
        }
        Ok(params(&buf, b',', b';'))
    }

    /// Transform of an entity (chain of 124s), identity if none.
    fn xform(&self, ptr: u32) -> R<Xf> {
        if ptr == 0 {
            return Ok(ID);
        }
        let e = self.de(ptr as f64)?;
        let p = self.par(ptr as f64)?;
        if e.ty != 124 || p.len() < 13 {
            return fail(Code::Unsupported, ptr, 124.0);
        }
        let m = [[p[1], p[2], p[3], p[4]], [p[5], p[6], p[7], p[8]], [p[9], p[10], p[11], p[12]]];
        Ok(mul(&self.xform(e.xf)?, &m))
    }

    fn pt(&self, x: &Xf, p: [f64; 3]) -> V3 {
        let q = mul(x, &[[0.0, 0.0, 0.0, p[0]], [0.0, 0.0, 0.0, p[1]], [0.0, 0.0, 0.0, p[2]]]);
        [q[0][3] * self.unit, q[1][3] * self.unit, q[2][3] * self.unit]
    }
    fn dir(x: &Xf, d: [f64; 3]) -> V3 {
        [0, 1, 2].map(|i| x[i][0] * d[0] + x[i][1] * d[1] + x[i][2] * d[2])
    }
    fn p3(p: &[f64], i: usize) -> [f64; 3] {
        [p[i], p[i + 1], p[i + 2]]
    }

    // ------------------------------------------------------------ curves

    /// 3D pieces of a curve entity, in order.
    fn curve(&mut self, ptr: f64, outer: &Xf, out: &mut Vec<Piece>) -> R<()> {
        let e = self.de(ptr)?;
        let x = mul(outer, &self.xform(e.xf)?);
        let p = self.par(ptr)?;
        let id = ptr as u32;
        let bad = || Error::new(Code::Parse, id, e.ty as f64);
        let need = |n: usize| if p.len() < n { Err(bad()) } else { Ok(()) };
        match e.ty {
            110 => {
                need(7)?;
                let (a, b) = (self.pt(&x, Self::p3(&p, 1)), self.pt(&x, Self::p3(&p, 4)));
                let l = dist(a, b);
                if l > 0.0 {
                    let c = self.st().g.line(a, sub(b, a))?;
                    out.push((c, 0.0, l));
                }
            }
            100 => {
                need(8)?;
                let zt = p[1];
                let (c, s, t) = ([p[2], p[3], zt], [p[4], p[5], zt], [p[6], p[7], zt]);
                let (sx, sy) = (s[0] - c[0], s[1] - c[1]);
                let r = sqrt(sx * sx + sy * sy);
                if !(r > 0.0) {
                    return Err(bad());
                }
                let a0 = atan2(sy, sx);
                let mut sw = atan2(t[1] - c[1], t[0] - c[0]) - a0;
                while sw <= 1e-12 {
                    sw += TAU;
                }
                if (t[0] - s[0]).abs() + (t[1] - s[1]).abs() <= 1e-9 * (1.0 + r) {
                    sw = TAU;
                }
                let o = self.pt(&x, c);
                let xa = Self::dir(&x, [sx / r, sy / r, 0.0]);
                let ya = Self::dir(&x, [-sy / r, sx / r, 0.0]);
                let rr = r * self.unit * len(xa);
                let f = Frame::new(o, cross(xa, ya), Some(xa)).ok_or_else(bad)?;
                let cv = self.st().g.conic(f, rr, rr)?;
                out.push((cv, 0.0, sw));
            }
            104 => self.conic(&p, &x, e.form, id, out)?,
            102 => {
                need(2)?;
                let n = p[1] as usize;
                need(2 + n)?;
                for k in 0..n {
                    self.curve(p[2 + k], &x, out)?;
                }
            }
            106 => {
                need(3)?;
                let (ip, n) = (p[1] as usize, p[2] as usize);
                let mut pts: Vec<V3> = Vec::new();
                for k in 0..n {
                    let q = match ip {
                        1 => [*p.get(4 + 2 * k).ok_or_else(bad)?, *p.get(5 + 2 * k).ok_or_else(bad)?, p[3]],
                        2 | 3 => {
                            let i = 3 + k * if ip == 2 { 3 } else { 6 };
                            need(i + 3)?;
                            Self::p3(&p, i)
                        }
                        _ => return Err(bad()),
                    };
                    let q = self.pt(&x, q);
                    if pts.last().map_or(true, |l| dist(*l, q) > 0.0) {
                        pts.push(q);
                    }
                }
                if pts.len() < 2 {
                    return Ok(());
                }
                let m = pts.len();
                let mut kn = alloc::vec![0.0; m + 2];
                for i in 1..m {
                    kn[i + 1] = kn[i] + dist(pts[i], pts[i - 1]);
                }
                kn[m + 1] = kn[m];
                let c = self.st().g.nurbs_curve(1, &pts, None, &kn)?;
                out.push((c, 0.0, kn[m]));
            }
            112 => {
                need(5)?;
                let n = p[4] as usize;
                let t0 = 5;
                let c0 = t0 + n + 1;
                need(c0 + 12 * n)?;
                let mut pts: Vec<V3> = Vec::new();
                let mut kn = alloc::vec![p[t0]; 4];
                for i in 0..n {
                    let h = p[t0 + i + 1] - p[t0 + i];
                    let q = |k: usize| [p[c0 + 12 * i + k], p[c0 + 12 * i + 4 + k], p[c0 + 12 * i + 8 + k]];
                    let (a, b, c, d) = (q(0), q(1), q(2), q(3));
                    let bz = [a, [0, 1, 2].map(|j| a[j] + b[j] * h / 3.0), [0, 1, 2].map(|j| a[j] + 2.0 * b[j] * h / 3.0 + c[j] * h * h / 3.0), [0, 1, 2].map(|j| a[j] + b[j] * h + c[j] * h * h + d[j] * h * h * h)];
                    if i > 0 {
                        pts.pop();
                    }
                    for b in bz {
                        pts.push(self.pt(&x, b));
                    }
                    let k = p[t0 + i + 1];
                    kn.extend(core::iter::repeat(k).take(if i + 1 < n { 3 } else { 4 }));
                }
                let c = self.st().g.nurbs_curve(3, &pts, None, &kn)?;
                out.push((c, p[t0], p[t0 + n]));
            }
            126 => {
                need(7)?;
                let (k, m) = (p[1] as usize, p[2] as usize);
                let poly = p[5] != 0.0;
                let nk = k + m + 2;
                let (kb, wb) = (7, 7 + nk);
                let cb = wb + k + 1;
                need(cb + 3 * (k + 1) + 2)?;
                let kn = &p[kb..kb + nk];
                let pts: Vec<V3> = (0..=k).map(|i| self.pt(&x, Self::p3(&p, cb + 3 * i))).collect();
                let ws = &p[wb..wb + k + 1];
                let c = self.st().g.nurbs_curve(m as u32, &pts, if poly { None } else { Some(ws) }, kn)?;
                let (mut a, mut b) = (p[cb + 3 * (k + 1)], p[cb + 3 * (k + 1) + 1]);
                let d = eval::curve_domain(&self.st().g, c);
                if !(a < b) || a < d[0] - 1e-9 || b > d[1] + 1e-9 {
                    a = d[0];
                    b = d[1];
                }
                out.push((c, a.max(d[0]), b.min(d[1])));
            }
            _ => return fail(Code::Unsupported, id, e.ty as f64),
        }
        Ok(())
    }

    /// Conic arc (104): ellipse exactly as a conic, parabola and hyperbola as a rational
    /// quadratic (the tangents at both ends meet at the middle control point).
    fn conic(&mut self, p: &[f64], x: &Xf, form: i32, id: u32, out: &mut Vec<Piece>) -> R<()> {
        if p.len() < 12 {
            return fail(Code::Parse, id, 104.0);
        }
        let (a, b, c, d, e, f, zt) = (p[1], p[2], p[3], p[4], p[5], p[6], p[7]);
        let (s, t) = ([p[8], p[9]], [p[10], p[11]]);
        let q = |u: f64, v: f64| a * u * u + b * u * v + c * v * v + d * u + e * v + f;
        let grad = |u: f64, v: f64| [2.0 * a * u + b * v + d, b * u + 2.0 * c * v + e];
        if form == 1 || (form == 0 && 4.0 * a * c - b * b > 0.0) {
            // centre where the gradient vanishes; axes from the quadratic part
            let det = 4.0 * a * c - b * b;
            let o = [(b * e - 2.0 * c * d) / det, (b * d - 2.0 * a * e) / det];
            let fc = q(o[0], o[1]);
            let th = 0.5 * atan2(b, a - c);
            let (sn, cs) = sincos(th);
            let l1 = a * cs * cs + b * sn * cs + c * sn * sn;
            let l2 = a * sn * sn - b * sn * cs + c * cs * cs;
            let (r1, r2) = (sqrt(-fc / l1), sqrt(-fc / l2));
            let (mut ax, mut ra, mut rb) = ([cs, sn], r1, r2);
            if r2 > r1 {
                ax = [-sn, cs];
                ra = r2;
                rb = r1;
            }
            if !(ra > 0.0 && rb > 0.0) {
                return fail(Code::Parse, id, 104.0);
            }
            let ay = [-ax[1], ax[0]];
            let ang = |w: [f64; 2]| {
                let (dx, dy) = (w[0] - o[0], w[1] - o[1]);
                atan2((dx * ay[0] + dy * ay[1]) / rb, (dx * ax[0] + dy * ax[1]) / ra)
            };
            let a0 = ang(s);
            let mut sw = ang(t) - a0;
            while sw <= 1e-12 {
                sw += TAU;
            }
            if (t[0] - s[0]).abs() + (t[1] - s[1]).abs() <= 1e-9 * (1.0 + ra) {
                sw = TAU;
            }
            let xa = Self::dir(x, [ax[0], ax[1], 0.0]);
            let ya = Self::dir(x, [ay[0], ay[1], 0.0]);
            let k = self.unit * len(xa);
            let fr = Frame::new(self.pt(x, [o[0], o[1], zt]), cross(xa, ya), Some(xa)).ok_or(Error::new(Code::Parse, id, 104.0))?;
            let cv = self.st().g.conic(fr, ra * k, rb * k)?;
            out.push((cv, a0, a0 + sw));
            return Ok(());
        }
        // middle control point: the end tangents' crossing (homogeneous lines)
        let (g0, g1) = (grad(s[0], s[1]), grad(t[0], t[1]));
        let l0 = [g0[0], g0[1], -(g0[0] * s[0] + g0[1] * s[1])];
        let l1 = [g1[0], g1[1], -(g1[0] * t[0] + g1[1] * t[1])];
        let h = cross(l0, l1);
        if h[2].abs() < 1e-300 {
            return fail(Code::Parse, id, 104.0);
        }
        let m = [h[0] / h[2], h[1] / h[2]];
        // bilinear form of the conic on (s, t) and its value at m fix the weight
        let bf = a * s[0] * t[0] + 0.5 * b * (s[0] * t[1] + s[1] * t[0]) + c * s[1] * t[1] + 0.5 * d * (s[0] + t[0]) + 0.5 * e * (s[1] + t[1]) + f;
        let w2 = -bf / (2.0 * q(m[0], m[1]));
        if !(w2 > 0.0) {
            return fail(Code::Parse, id, 104.0);
        }
        let pts = [s, m, t].map(|u| self.pt(x, [u[0], u[1], zt]));
        let cv = self.st().g.bezier_curve(&pts, Some(&[1.0, sqrt(w2), 1.0]))?;
        out.push((cv, 0.0, 1.0));
        Ok(())
    }

    /// 3D pieces of a curve given only in the parameter space of surface s: points of
    /// the 2D curve mapped onto the surface and interpolated (cubic).
    fn lift(&mut self, ptr: f64, s: u32, out: &mut Vec<Piece>, out2: &mut Vec<Piece>) -> R<()> {
        let mut uv = Vec::new();
        // the 2D curve as a 3D one with z = 0, model units (no unit scale)
        let unit = core::mem::replace(&mut self.unit, 1.0);
        let r = self.curve(ptr, &ID, &mut uv);
        self.unit = unit;
        r?;
        out2.extend_from_slice(&uv);
        for (c, t0, t1) in uv {
            let n = 48;
            let mut ts = Vec::with_capacity(n + 1);
            let mut pts = Vec::with_capacity(3 * n + 3);
            for i in 0..=n {
                let t = t0 + (t1 - t0) * i as f64 / n as f64;
                let w = eval::curve(&self.st().g, c, t).p;
                let q = eval::surf(&self.st().g, s, w[0], w[1]).p;
                ts.push(t);
                pts.extend_from_slice(&q);
            }
            let (kn, cp) = fit::interpolate(&ts, &pts, 3, 3)?;
            let cps: Vec<V3> = cp.chunks(3).map(|q| [q[0], q[1], q[2]]).collect();
            let c3 = self.st().g.nurbs_curve(3, &cps, None, &kn)?;
            out.push((c3, t0, t1));
        }
        Ok(())
    }

    // ------------------------------------------------------------ surfaces

    fn point(&self, ptr: f64, x: &Xf) -> R<V3> {
        let e = self.de(ptr)?;
        let p = self.par(ptr)?;
        if p.len() < 4 {
            return fail(Code::Parse, ptr as u32, 116.0);
        }
        Ok(self.pt(&mul(x, &self.xform(e.xf)?), Self::p3(&p, 1)))
    }
    fn direction(&self, ptr: f64, x: &Xf) -> R<V3> {
        let e = self.de(ptr)?;
        let p = self.par(ptr)?;
        if p.len() < 4 {
            return fail(Code::Parse, ptr as u32, 123.0);
        }
        Ok(Self::dir(&mul(x, &self.xform(e.xf)?), Self::p3(&p, 1)))
    }

    fn surf(&mut self, ptr: f64) -> R<u32> {
        if let Some(s) = self.surfs.get(ptr as u32) {
            return Ok(s);
        }
        let e = self.de(ptr)?;
        let x = self.xform(e.xf)?;
        let p = self.par(ptr)?;
        let id = ptr as u32;
        let bad = Error::new(Code::Parse, id, e.ty as f64);
        let need = |n: usize| if p.len() < n { Err(bad) } else { Ok(()) };
        let u = self.unit;
        let frame = |me: &Self, o: f64, z: f64, r: Option<f64>| -> R<Frame> {
            let o = me.point(o, &x)?;
            let z = me.direction(z, &x)?;
            let xh = match r {
                Some(r) if r > 0.0 => Some(me.direction(r, &x)?),
                _ => None,
            };
            Frame::new(o, z, xh).ok_or(bad)
        };
        let s = match e.ty {
            128 => {
                need(10)?;
                let (k1, k2, m1, m2) = (p[1] as usize, p[2] as usize, p[3] as usize, p[4] as usize);
                let poly = p[7] != 0.0;
                let (n1, n2) = (k1 + m1 + 2, k2 + m2 + 2);
                let (ku, kv) = (10, 10 + n1);
                let wb = kv + n2;
                let nc = (k1 + 1) * (k2 + 1);
                let cb = wb + nc;
                need(cb + 3 * nc)?;
                // IGES runs u fastest; ours is row-major in u
                let mut cps = Vec::with_capacity(nc);
                let mut ws = Vec::with_capacity(nc);
                for i in 0..=k1 {
                    for j in 0..=k2 {
                        let k = j * (k1 + 1) + i;
                        cps.push(self.pt(&x, Self::p3(&p, cb + 3 * k)));
                        ws.push(p[wb + k]);
                    }
                }
                self.st().g.nurbs_surf([m1 as u32, m2 as u32], [k1 as u32 + 1, k2 as u32 + 1], &cps, if poly { None } else { Some(&ws) }, &p[ku..ku + n1], &p[kv..kv + n2])?
            }
            108 => {
                need(5)?;
                let n = Self::dir(&x, Self::p3(&p, 1));
                let o0 = scale(Self::p3(&p, 1), p[4] / dot(Self::p3(&p, 1), Self::p3(&p, 1)));
                let f = Frame::new(self.pt(&x, o0), n, None).ok_or(bad)?;
                self.st().g.plane(f)?
            }
            190 => {
                need(3)?;
                let f = frame(self, p[1], p[2], if e.form == 1 { p.get(3).copied() } else { None })?;
                self.st().g.plane(f)?
            }
            192 => {
                need(4)?;
                let f = frame(self, p[1], p[2], if e.form == 1 { p.get(4).copied() } else { None })?;
                self.st().g.cylinder(f, p[3] * u)?
            }
            194 => {
                need(5)?;
                let f = frame(self, p[1], p[2], if e.form == 1 { p.get(5).copied() } else { None })?;
                self.st().g.cone(f, p[3] * u, p[4].to_radians())?
            }
            196 => {
                need(3)?;
                let f = match (p.get(3), e.form) {
                    (Some(&z), 1) => frame(self, p[1], z, p.get(4).copied())?,
                    _ => Frame { o: self.point(p[1], &x)?, ..Frame::WORLD },
                };
                self.st().g.sphere(f, p[2] * u)?
            }
            198 => {
                need(5)?;
                let f = frame(self, p[1], p[2], if e.form == 1 { p.get(5).copied() } else { None })?;
                self.st().g.torus(f, p[3] * u, p[4] * u)?
            }
            120 => {
                need(5)?;
                let mut ax = Vec::new();
                self.curve(p[1], &x, &mut ax)?;
                let mut gen = Vec::new();
                self.curve(p[2], &x, &mut gen)?;
                let (Some(&(la, _, _)), [(c, t0, _)]) = (ax.first(), &gen[..]) else { return Err(bad) };
                let crate::geom::Curve::Line { o, d } = self.st().g.curves[la as usize] else { return Err(bad) };
                let (c, t0) = (*c, *t0);
                // a revolved circle or line is a sphere, torus, cylinder, cone or plane:
                // the exact surface (no second sheet where the full circle comes back)
                let foot = |q: V3| madd(o, d, dot(sub(q, o), d));
                let g = &mut self.st().g;
                match g.curves[c as usize] {
                    crate::geom::Curve::Conic { f: cf, a, b } if (a - b).abs() <= 1e-12 * a && dot(cf.z, d).abs() <= 1e-9 => {
                        let ft = foot(cf.o);
                        let off = dist(cf.o, ft);
                        if off <= 1e-9 * (1.0 + a) {
                            g.sphere(Frame::new(cf.o, d, None).ok_or(bad)?, a)?
                        } else if off > a * (1.0 + 1e-9) {
                            g.torus(Frame::new(ft, d, Some(sub(cf.o, ft))).ok_or(bad)?, off, a)?
                        } else {
                            g.revolution(c, o, d)?
                        }
                    }
                    crate::geom::Curve::Line { o: lo, d: ld } => {
                        let p0 = madd(lo, ld, t0);
                        let ft = foot(p0);
                        let rv = sub(p0, ft);
                        let rho = len(rv);
                        let ax = dot(ld, d);
                        let rd = if rho > 0.0 { dot(ld, scale(rv, 1.0 / rho)) } else { len(sub(ld, scale(d, ax))) };
                        let z = if ax < 0.0 { scale(d, -1.0) } else { d };
                        let xh = if rho > 0.0 { Some(rv) } else { None };
                        let fr = Frame::new(ft, z, xh).ok_or(bad)?;
                        if ax.abs() <= 1e-12 {
                            g.plane(fr)?
                        } else if rd.abs() <= 1e-12 {
                            g.cylinder(fr, rho)?
                        } else if (rd / ax.abs()).abs() < 1e12 && rho >= 0.0 {
                            g.cone(fr, rho, atan2(rd, ax.abs()))?
                        } else {
                            g.revolution(c, o, d)?
                        }
                    }
                    _ => g.revolution(c, o, d)?,
                }
            }
            122 => {
                need(5)?;
                let mut dc = Vec::new();
                self.curve(p[1], &x, &mut dc)?;
                let [(c, t0, _)] = dc[..] else { return Err(bad) };
                let q0 = eval::curve(&self.st().g, c, t0).p;
                let d = sub(self.pt(&x, Self::p3(&p, 2)), q0);
                self.st().g.extrusion(c, d)?
            }
            118 => {
                // ruled: both rails interpolated at the same parameters, so they share a
                // knot vector, and joined by straight rulings
                need(5)?;
                let (mut r1, mut r2) = (Vec::new(), Vec::new());
                self.curve(p[1], &x, &mut r1)?;
                self.curve(p[2], &x, &mut r2)?;
                let flip = p[3] as i32 == 1;
                let n = 64;
                let at = |me: &Self, r: &[Piece], f: f64| -> V3 {
                    let tot: f64 = r.iter().map(|q| q.2 - q.1).sum();
                    let mut w = f * tot;
                    for q in r {
                        if w <= q.2 - q.1 || core::ptr::eq(q, r.last().unwrap()) {
                            return eval::curve(&me.rd.st.g, q.0, q.1 + w.min(q.2 - q.1)).p;
                        }
                        w -= q.2 - q.1;
                    }
                    [0.0; 3]
                };
                if r1.is_empty() || r2.is_empty() {
                    return Err(bad);
                }
                let ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
                let mut rails = Vec::new();
                for (r, fl) in [(&r1, false), (&r2, flip)] {
                    let pts: Vec<f64> = ts.iter().flat_map(|t| at(self, r, if fl { 1.0 - t } else { *t })).collect();
                    rails.push(fit::interpolate(&ts, &pts, 3, 3)?);
                }
                let m = rails[0].1.len() / 3;
                let mut cps = Vec::with_capacity(2 * m);
                for i in 0..m {
                    for r in &rails {
                        cps.push([r.1[3 * i], r.1[3 * i + 1], r.1[3 * i + 2]]);
                    }
                }
                let kn = rails[0].0.clone();
                self.st().g.nurbs_surf([3, 1], [m as u32, 2], &cps, None, &kn, &[0.0, 0.0, 1.0, 1.0])?
            }
            114 => self.spline_surf(&p, &x, id)?,
            140 => {
                need(6)?;
                let base = self.surf(p[5])?;
                let g = &self.st().g;
                let (du, dv) = match &g.surfs[base as usize] {
                    Surf::Nurbs(h) => (g.domain(h, 0), g.domain(h, 1)),
                    _ => ([0.0, 1.0], [0.0, 1.0]),
                };
                let sd = eval::surf(g, base, 0.5 * (du[0] + du[1]), 0.5 * (dv[0] + dv[1]));
                let sg = if dot(eval::normal(&sd), Self::dir(&x, Self::p3(&p, 1))) < 0.0 { -1.0 } else { 1.0 };
                self.st().g.offset(base, sg * p[4] * u)?
            }
            _ => return fail(Code::Unsupported, id, e.ty as f64),
        };
        self.surfs.insert(ptr as u32, s);
        Ok(s)
    }

    /// Parametric spline surface (114): each bicubic patch converted to Bezier form and
    /// the patches joined as one B-spline (knots of multiplicity 3 at the breaks).
    fn spline_surf(&mut self, p: &[f64], x: &Xf, id: u32) -> R<u32> {
        if p.len() < 5 {
            return fail(Code::Parse, id, 114.0);
        }
        let (m, n) = (p[3] as usize, p[4] as usize);
        let (tu, tv) = (5, 6 + m);
        let c0 = 7 + m + n;
        // patches (i, j), j fastest, each 48 coefficients, plus a dummy patch closing
        // each column and a dummy row
        if p.len() < c0 + 48 * (m + 1) * (n + 1) - 48 * (m + 1) - 48 * n {
            return fail(Code::Parse, id, 114.0);
        }
        let (nu, nv) = (3 * m + 1, 3 * n + 1);
        let mut cps = alloc::vec![[0.0; 3]; nu * nv];
        for i in 0..m {
            for j in 0..n {
                let base = c0 + 48 * (i * (n + 1) + j);
                let (hu, hv) = (p[tu + i + 1] - p[tu + i], p[tv + j + 1] - p[tv + j]);
                // power basis a[r][s] u^r v^s per coordinate -> Bezier points
                for k in 0..3 {
                    let c = &p[base + 16 * k..base + 16 * k + 16];
                    // IGES order: u^r v^s with index r + 4 s
                    let mut a = [[0.0; 4]; 4];
                    for r in 0..4 {
                        for s in 0..4 {
                            a[r][s] = c[r + 4 * s] * powf(hu, r as f64) * powf(hv, s as f64);
                        }
                    }
                    // power -> Bezier in each direction: b_k = sum_{r<=k} C(k,r)/C(3,r) a_r
                    let cb = [[1.0, 0.0, 0.0, 0.0], [1.0, 1.0 / 3.0, 0.0, 0.0], [1.0, 2.0 / 3.0, 1.0 / 3.0, 0.0], [1.0, 1.0, 1.0, 1.0]];
                    let mut t = [[0.0; 4]; 4];
                    for ku in 0..4 {
                        for s in 0..4 {
                            t[ku][s] = (0..4).map(|r| cb[ku][r] * a[r][s]).sum();
                        }
                    }
                    for ku in 0..4 {
                        for kv in 0..4 {
                            let b: f64 = (0..4).map(|s| cb[kv][s] * t[ku][s]).sum();
                            cps[(3 * i + ku) * nv + 3 * j + kv][k] = b;
                        }
                    }
                }
            }
        }
        let cps: Vec<V3> = cps.into_iter().map(|q| self.pt(x, q)).collect();
        let knots = |b: usize, n: usize| {
            let mut k = alloc::vec![p[b]; 4];
            for i in 1..=n {
                k.extend(core::iter::repeat(p[b + i]).take(if i == n { 4 } else { 3 }));
            }
            k
        };
        let (ku, kv) = (knots(tu, m), knots(tv, n));
        self.st().g.nurbs_surf([3, 3], [nu as u32, nv as u32], &cps, None, &ku, &kv)
    }

    // ------------------------------------------------------------ faces

    /// Edges along pieces joined end to end (a closed loop when `close`).
    fn chain(&mut self, ps: Vec<Piece>, close: bool) -> R<Vec<S>> {
        Ok(self.chain_i(ps, close)?.into_iter().map(|x| x.0).collect())
    }

    /// As `chain`, with the index of the piece each edge was made from.
    fn chain_i(&mut self, ps: Vec<Piece>, close: bool) -> R<Vec<(S, usize)>> {
        let g = &self.rd.st.g;
        let ends = |q: &Piece| (eval::curve(g, q.0, q.1).p, eval::curve(g, q.0, q.2).p);
        let (idx, ps): (Vec<usize>, Vec<Piece>) = ps.into_iter().enumerate().filter(|(_, q)| {
            let (a, b) = ends(q);
            q.2 > q.1 && (dist(a, b) > 1e-9 * (1.0 + len(a)) || eval::curve(g, q.0, 0.5 * (q.1 + q.2)).p != a)
        }).unzip();
        if ps.is_empty() {
            return fail(Code::Degenerate, NONE, 0.0);
        }
        let mut e: Vec<(V3, V3)> = ps.iter().map(ends).collect();
        let n = ps.len();
        // orientation of each piece: head to tail with its neighbour
        // (pieces come in order; one is turned round only where that joins clearly
        // better: a closed piece joins either way)
        let jt = self.res + 1e-9 * (1.0 + len(e[0].0));
        let mut fwd = alloc::vec![true; n];
        if n > 1 {
            let (a, b) = e[0];
            let (c, d) = e[1];
            fwd[0] = dist(b, c).min(dist(b, d)) <= dist(a, c).min(dist(a, d)) + jt;
        }
        for i in 1..n {
            let prev = if fwd[i - 1] { e[i - 1].1 } else { e[i - 1].0 };
            fwd[i] = dist(prev, e[i].0) <= dist(prev, e[i].1) + jt;
        }
        for i in 0..n {
            if !fwd[i] {
                e[i] = (e[i].1, e[i].0);
            }
        }
        // vertex i at the start of piece i; the gap to the previous end raises its tolerance
        let mut vs: Vec<S> = Vec::with_capacity(n + 1);
        for i in 0..n {
            let gap = if i > 0 { dist(e[i - 1].1, e[i].0) } else if close { dist(e[n - 1].1, e[0].0) } else { 0.0 };
            // (a point the loop passed before: the same vertex)
            let tol = 1e-7 * (1.0 + len(e[i].0)) + self.res;
            let v = match (0..i).find(|&j| dist(e[j].0, e[i].0) <= tol) {
                Some(j) => vs[j],
                None => self.st().vertex(e[i].0, gap * 1.01)?,
            };
            vs.push(v);
        }
        vs.push(if close { vs[0] } else { self.st().vertex(e[n - 1].1, 0.0)? });
        let mut out: Vec<(S, usize)> = Vec::with_capacity(n);
        let mut mids: Vec<V3> = Vec::with_capacity(n);
        for i in 0..n {
            let (c, t0, t1) = ps[i];
            let mid = eval::curve(&self.rd.st.g, c, 0.5 * (t0 + t1)).p;
            // a piece retracing an earlier one backwards is the same edge used the other
            // way (the seam of a closed surface, given twice)
            let tol = 1e-7 * (1.0 + len(mid)) + self.res;
            let back = (0..i).find(|&j| vs[j] == vs[i + 1] && vs[j + 1] == vs[i] && dist(mids[j], mid) <= tol);
            let ed = match back {
                Some(j) => out[j].0.flip(),
                None if fwd[i] => self.st().edge(c, t0, t1, vs[i], vs[i + 1], 0.0)?,
                None => self.st().edge(c, t0, t1, vs[i + 1], vs[i], 0.0)?.flip(),
            };
            mids.push(mid);
            out.push((ed, idx[i]));
        }
        Ok(out)
    }

    /// The file's 2D piece (c2 on [a2, b2], a 3D curve with z = 0) as the pcurve of the
    /// 3D piece (c, t0, t1) on surface s: reparameterised linearly to the 3D curve's own
    /// parameter, either way round, if the surface along it stays on the 3D curve.
    fn given(&mut self, e: S, p3: Piece, p2: Piece, s: u32) -> R<Option<u32>> {
        let (c, t0, t1) = p3;
        let (c2, a2, b2) = p2;
        let g = &self.rd.st.g;
        let tol = self.res.max(1e-7 * (1.0 + len(eval::curve(g, c, t0).p)));
        let n = match &g.curves[c as usize] {
            crate::geom::Curve::Nurbs(h) => 2 * h.n[0] as usize + 8,
            _ => 16,
        };
        let map = |t: f64, rev: bool| { let f = (t - t0) / (t1 - t0); if rev { b2 - f * (b2 - a2) } else { a2 + f * (b2 - a2) } };
        let gap = |rev: bool| (0..=n).map(|j| {
            let t = t0 + (t1 - t0) * j as f64 / n as f64;
            let w = eval::curve(g, c2, map(t, rev)).p;
            dist(eval::surf(g, s, w[0], w[1]).p, eval::curve(g, c, t).p)
        }).fold(0.0, max);
        let (gf, gr) = (gap(false), gap(true));
        let rev = gr < gf;
        let d = gf.min(gr);
        if !(d <= tol) {
            // not a linear match: the 2D curve as it is, matched point by point
            let st = self.st();
            let c = match &st.g.curves[c2 as usize] {
                crate::geom::Curve::Nurbs(h) => {
                    let h = *h;
                    let m = h.n[0] as usize;
                    let cp = h.cps();
                    let pts: Vec<V2> = (0..m).map(|i| [st.g.reals[cp + 3 * i], st.g.reals[cp + 3 * i + 1]]).collect();
                    let ws: Option<Vec<f64>> = if h.rational { Some(st.g.reals[h.weights()..h.weights() + m].to_vec()) } else { None };
                    let (ko, nk) = h.knots_u();
                    let kn: Vec<f64> = st.g.reals[ko..ko + nk].to_vec();
                    st.g.nurbs_curve2(h.deg[0] as u32, &pts, ws.as_deref(), &kn)?
                }
                crate::geom::Curve::Line { o, d } => st.g.line2([o[0], o[1]], [d[0], d[1]])?,
                _ => return Ok(None),
            };
            return self.rd.fit_c2(e, s, c);
        }
        let k = (t1 - t0) / (b2 - a2);
        let st = self.st();
        let pc = match &st.g.curves[c2 as usize] {
            crate::geom::Curve::Nurbs(h) => {
                let h = *h;
                let m = h.n[0] as usize;
                let cp = h.cps();
                let mut pts: Vec<V2> = (0..m).map(|i| [st.g.reals[cp + 3 * i], st.g.reals[cp + 3 * i + 1]]).collect();
                let mut ws: Option<Vec<f64>> = if h.rational { Some(st.g.reals[h.weights()..h.weights() + m].to_vec()) } else { None };
                let (ko, nk) = h.knots_u();
                let mut kn: Vec<f64> = st.g.reals[ko..ko + nk].iter().map(|x| if rev { t0 + (b2 - x) * k } else { t0 + (x - a2) * k }).collect();
                if rev {
                    pts.reverse();
                    kn.reverse();
                    if let Some(w) = ws.as_mut() {
                        w.reverse();
                    }
                }
                st.g.nurbs_curve2(h.deg[0] as u32, &pts, ws.as_deref(), &kn)?
            }
            crate::geom::Curve::Line { .. } => {
                let (a, b) = (eval::curve(&st.g, c2, map(t0, rev)).p, eval::curve(&st.g, c2, map(t1, rev)).p);
                st.g.nurbs_curve2(1, &[[a[0], a[1]], [b[0], b[1]]], None, &[t0, t0, t1, t1])?
            }
            _ => return Ok(None),
        };
        if d > st.tol.eff(st.e[e.i()].tol) {
            st.e[e.i()].tol = d * 1.05;
            for v in st.e[e.i()].v {
                crate::pcurve::raise_vtol(st, S::new(Kind::Vertex, v), d * 1.06);
            }
        }
        Ok(Some(pc))
    }

    /// A curve on a surface (142) or a boundary (141) as one loop of edges.
    fn bound(&mut self, ptr: f64, s: u32) -> R<Vec<S>> {
        let e = self.de(ptr)?;
        let p = self.par(ptr)?;
        let mut ps = Vec::new();
        match e.ty {
            142 if p.len() >= 6 => {
                if p[4] > 0.0 {
                    self.curve(p[4], &ID, &mut ps)?;
                } else {
                    // (the 3D curve is lifted from the 2D one at its own parameters)
                    let mut q2 = Vec::new();
                    self.lift(p[3], s, &mut ps, &mut q2)?;
                    return self.paired(ps, q2, s);
                }
                // the file's parameter-space curves are those of a B-spline surface
                if p[3] > 0.0 && matches!(self.rd.st.g.surfs[s as usize], Surf::Nurbs(_)) {
                    let mut q2 = Vec::new();
                    let unit = core::mem::replace(&mut self.unit, 1.0);
                    let r = self.curve(p[3], &ID, &mut q2);
                    self.unit = unit;
                    if r.is_ok() && q2.len() == ps.len() {
                        return self.paired(ps, q2, s);
                    }
                }
            }
            141 if p.len() >= 5 => {
                let n = p[4] as usize;
                let mut i = 5;
                for _ in 0..n {
                    let (c, sense, k) = (*p.get(i).unwrap_or(&0.0), *p.get(i + 1).unwrap_or(&1.0), *p.get(i + 2).unwrap_or(&0.0) as usize);
                    let mut q = Vec::new();
                    self.curve(c, &ID, &mut q)?;
                    if sense == 2.0 {
                        q.reverse();
                    }
                    ps.extend(q);
                    i += 3 + k;
                }
            }
            _ => return fail(Code::Unsupported, ptr as u32, e.ty as f64),
        }
        self.chain(ps, true)
    }

    /// A closed loop of 3D pieces with their 2D pieces: each edge takes its 2D piece as
    /// its pcurve on s where that fits.
    fn paired(&mut self, ps: Vec<Piece>, q2: Vec<Piece>, s: u32) -> R<Vec<S>> {
        let es = self.chain_i(ps.clone(), true)?;
        for &(e, i) in &es {
            if q2.len() == ps.len() {
                if let Some(c) = self.given(e, ps[i], q2[i], s)? {
                    self.rd.given.push((e.idx(), c));
                }
            }
        }
        Ok(es.into_iter().map(|x| x.0).collect())
    }

    /// The whole surface (its domain) as a face: iso-curve edges, a side that collapses
    /// to a point dropped (a pole), coinciding sides one seam.
    fn natural(&mut self, s: u32) -> R<S> {
        let g = &self.rd.st.g;
        let (du, dv) = match &g.surfs[s as usize] {
            Surf::Nurbs(h) => (g.domain(h, 0), g.domain(h, 1)),
            Surf::Sphere { .. } => return self.rd.face_of(s, &[], &[]),
            _ => return fail(Code::Unsupported, s, 30.0),
        };
        let corner = |g: &crate::geom::Geo, a: f64, b: f64| eval::surf(g, s, a, b).p;
        let cs = [corner(g, du[0], dv[0]), corner(g, du[1], dv[0]), corner(g, du[1], dv[1]), corner(g, du[0], dv[1])];
        // (corners and sides the file gives to its resolution)
        let tol = self.res.max(1e-7 * (1.0 + cs.iter().map(|p| len(*p)).fold(0.0, max)));
        let per = eval::periods(g, s);
        let mut vs: Vec<S> = Vec::new();
        for i in 0..4 {
            let v = match (0..i).find(|j| dist(cs[*j], cs[i]) <= tol) {
                Some(j) => vs[j],
                None => self.st().vertex(cs[i], tol)?,
            };
            vs.push(v);
        }
        // sides: (direction k, at, from, to, start corner, end corner)
        let sides = [(1, dv[0], du, 0, 1), (0, du[1], dv, 1, 2), (1, dv[1], du, 3, 2), (0, du[0], dv, 0, 3)];
        let mut made: Vec<(S, usize, V3)> = Vec::new();
        let mut lp = Vec::new();
        let mut poles = Vec::new();
        for (i, &(k, at, r, a, b)) in sides.iter().enumerate() {
            let c = self.rd.iso(s, k, at)?;
            let g = &self.rd.st.g;
            let mid = eval::curve(g, c, 0.5 * (r[0] + r[1])).p;
            if dist(mid, cs[a]) <= tol && vs[a] == vs[b] {
                if !poles.contains(&vs[a]) {
                    poles.push(vs[a]);
                }
                continue;
            }
            // the opposite side on the same curve (a closed direction): one seam edge
            // (on a surface closed that way only: else two edges, joined when sewn)
            let twin = made.iter().find(|x| sides[x.1].0 == k && per[1 - k] > 0.0 && dist(x.2, mid) <= tol).map(|x| x.0);
            let ed = match twin {
                Some(e) => e,
                None => self.st().edge(c, r[0], r[1], vs[a], vs[b], 0.0)?,
            };
            made.push((ed, i, mid));
            lp.push(if i >= 2 { ed.flip() } else { ed });
        }
        self.rd.face_of(s, &[lp], &poles)
    }

    /// Face of a trimmed (144) or bounded (143) surface, its loops oriented so that its
    /// area is positive.
    fn trimmed(&mut self, ptr: f64) -> R<S> {
        let e = self.de(ptr)?;
        let p = self.par(ptr)?;
        let (sp, outer, inner): (f64, Option<f64>, Vec<f64>) = match e.ty {
            144 if p.len() >= 5 => {
                let n2 = p[3] as usize;
                (p[1], if p[2] == 0.0 { None } else { Some(p[4]) }, p.get(5..5 + n2).unwrap_or(&[]).to_vec())
            }
            143 if p.len() >= 4 => {
                let n = p[3] as usize;
                let b = p.get(4..4 + n).unwrap_or(&[]).to_vec();
                (p[2], b.first().copied(), b.get(1..).unwrap_or(&[]).to_vec())
            }
            _ => return fail(Code::Parse, ptr as u32, e.ty as f64),
        };
        let s = self.surf(sp)?;
        let Some(o) = outer else { return self.natural(s) };
        let mut loops = alloc::vec![self.bound(o, s)?];
        for b in inner {
            loops.push(self.bound(b, s)?);
        }
        Ok(self.oriented(s, loops)?.0)
    }

    /// Face on s from loops that run with the face on their left in the file's
    /// parameters. Ours can be the other way round (a surface of revolution's are
    /// swapped): the way round that assembles with a positive area. Returns the face and
    /// whether the loops were reversed.
    fn oriented(&mut self, s: u32, mut loops: Vec<Vec<S>>) -> R<(S, bool)> {
        let mark = self.st().mark();
        let first = self.rd.face_of(s, &loops, &[]);
        if let Ok(f) = first {
            let mut acc = [0.0; 14];
            crate::mass::face(self.rd.st, f, [0.0; 3], &mut acc, true)?;
            if acc[0] > 0.0 {
                self.rd.given.clear();
                return Ok((f, false));
            }
        }
        self.st().rollback(mark)?;
        for l in loops.iter_mut() {
            l.reverse();
            for x in l.iter_mut() {
                *x = x.flip();
            }
        }
        let f = self.rd.face_of(s, &loops, &[]);
        self.rd.given.clear();
        match (f, first) {
            (Ok(f), _) => Ok((f, true)),
            (Err(x), _) => Err(x),
        }
    }

    // ------------------------------------------------------------ B-rep (186)

    /// `n` parameters of list `list` from position `at` (the list parsed once).
    fn lpar<const N: usize>(&mut self, list: f64, at: usize) -> R<([f64; N], usize)> {
        let k = match self.lmap.get(list as u32) {
            Some(k) => k as usize,
            None => {
                let p = self.par(list)?;
                self.lmap.insert(list as u32, self.lists.len() as u32);
                self.lists.push(p);
                self.lists.len() - 1
            }
        };
        let p = &self.lists[k];
        let mut out = [0.0; N];
        out.copy_from_slice(p.get(at..at + N).ok_or(Error::new(Code::Parse, list as u32, 0.0))?);
        Ok((out, *p.get(1).unwrap_or(&0.0) as usize))
    }

    /// Slot of entry i (1-based) of list `list` with `n` entries in a table, made on first use.
    fn slot(base: &mut IdMap, len: &mut usize, list: f64, n: usize, i: usize) -> Option<usize> {
        if i == 0 || i > n {
            return None;
        }
        let b = match base.get(list as u32) {
            Some(b) => b as usize,
            None => {
                base.insert(list as u32, *len as u32);
                *len += n;
                *len - n
            }
        };
        Some(b + i - 1)
    }

    fn vertex(&mut self, list: f64, i: usize) -> R<S> {
        // (the list is parsed once a lookup misses: a file's one list holds them all)
        if let Some(b) = self.vbase.get(list as u32) {
            if let Some(&v) = self.vtab.get(b as usize + i.wrapping_sub(1)).filter(|v| **v != NONE) {
                return Ok(S(v));
            }
        }
        let (q, n) = self.lpar::<3>(list, 2 + 3 * i.max(1) - 3)?;
        let mut len = self.vtab.len();
        let k = Self::slot(&mut self.vbase, &mut len, list, n, i).ok_or(Error::new(Code::Parse, list as u32, 502.0))?;
        self.vtab.resize(len, NONE);
        let e = self.de(list)?;
        let x = self.xform(e.xf)?;
        let q = self.pt(&x, q);
        let v = self.st().vertex(q, 0.0)?;
        self.vtab[k] = v.0;
        Ok(v)
    }

    /// Edge `i` (1-based) of edge list `list`, from its start vertex to its end vertex;
    /// a composite curve becomes several edges, cached as the first and its count.
    fn brep_edge(&mut self, list: f64, i: usize) -> R<Vec<S>> {
        if let Some(b) = self.ebase.get(list as u32) {
            if let Some(&(f, c)) = self.etab.get(b as usize + i.wrapping_sub(1)).filter(|x| x.1 > 0) {
                return Ok((0..c).map(|q| S(f + q)).collect());
            }
        }
        let (p, n) = self.lpar::<5>(list, 2 + 5 * i.max(1) - 5)?;
        let mut len = self.etab.len();
        let key = Self::slot(&mut self.ebase, &mut len, list, n, i).ok_or(Error::new(Code::Parse, list as u32, 504.0))?;
        self.etab.resize(len, (0, 0));
        let (v0, v1) = (self.vertex(p[1], p[2] as usize)?, self.vertex(p[3], p[4] as usize)?);
        let mut ps = Vec::new();
        self.curve(p[0], &ID, &mut ps)?;
        let (a, b) = (self.st().v[v0.i()].p, self.st().v[v1.i()].p);
        let g = &self.st().g;
        // the curve may run from the end vertex to the start one
        if let (Some(f), Some(l)) = (ps.first(), ps.last()) {
            let (s0, e0) = (eval::curve(g, f.0, f.1).p, eval::curve(g, l.0, l.2).p);
            if dist(s0, b) + dist(e0, a) < dist(s0, a) + dist(e0, b) {
                ps.reverse();
                let es = self.chain(ps, false)?;
                return self.keep(key, es.iter().rev().map(|x| x.flip()).collect(), v1, v0);
            }
        }
        let es = self.chain(ps, false)?;
        self.keep(key, es, v0, v1)
    }

    /// Edges of an edge-list entry, rebuilt on the list's own end vertices and cached
    /// (consecutive indices).
    fn keep(&mut self, key: usize, es: Vec<S>, v0: S, v1: S) -> R<Vec<S>> {
        let n = es.len();
        let mut out = Vec::with_capacity(n);
        let mut prev = v0;
        for (k, x) in es.iter().enumerate() {
            let ed = self.st().e[x.i()];
            let next = if k + 1 == n { v1 } else { S::new(Kind::Vertex, if x.rev() { ed.v[0] } else { ed.v[1] }) };
            let (a, b) = if x.rev() { (next, prev) } else { (prev, next) };
            for (v, w) in [(a, ed.v[0]), (b, ed.v[1])] {
                let d = dist(self.st().v[v.i()].p, self.st().v[w as usize].p);
                crate::pcurve::raise_vtol(self.st(), v, d * 1.01);
            }
            let ne = self.st().edge(ed.c, ed.t[0], ed.t[1], a, b, 0.0)?;
            out.push(if x.rev() { ne.flip() } else { ne });
            prev = next;
        }
        // (cached when the edges are consecutive, all one way, as made here)
        let f = out[0].0;
        if out.iter().enumerate().all(|(q, x)| x.0 == f + q as u32) {
            self.etab[key] = (f, n as u32);
        }
        Ok(out)
    }

    fn brep_face(&mut self, ptr: f64) -> R<S> {
        let p = self.par(ptr)?;
        if p.len() < 4 {
            return fail(Code::Parse, ptr as u32, 510.0);
        }
        let s = self.surf(p[1])?;
        let n = p[2] as usize;
        let mut loops = Vec::new();
        for k in 0..n {
            let lp = *p.get(4 + k).ok_or(Error::new(Code::Parse, ptr as u32, 510.0))?;
            let q = self.par(lp)?;
            let m = *q.get(1).unwrap_or(&0.0) as usize;
            let mut es = Vec::new();
            let mut i = 2;
            for _ in 0..m {
                if q.len() < i + 5 {
                    return fail(Code::Parse, lp as u32, 508.0);
                }
                let (ty, list, idx, of, kk) = (q[i], q[i + 1], q[i + 2] as usize, q[i + 3], q[i + 4] as usize);
                if ty == 0.0 {
                    let part = self.brep_edge(list, idx)?;
                    // the file's curve of this edge in the face's parameters (a B-spline's
                    // are ours): the pcurve, where it fits
                    if kk > 0 && matches!(self.rd.st.g.surfs[s as usize], Surf::Nurbs(_)) {
                        let mut q2 = Vec::new();
                        let unit = core::mem::replace(&mut self.unit, 1.0);
                        let r = self.curve(q[i + 6], &ID, &mut q2);
                        self.unit = unit;
                        if r.is_ok() && q2.len() == part.len() {
                            for (e, p2) in part.iter().zip(q2) {
                                let ed = self.rd.st.e[e.i()];
                                if let Some(c) = self.given(*e, (ed.c, ed.t[0], ed.t[1]), p2, s)? {
                                    self.rd.given.push((e.idx(), c));
                                }
                            }
                        }
                    }
                    if of != 0.0 {
                        es.extend(part);
                    } else {
                        es.extend(part.iter().rev().map(|x| x.flip()));
                    }
                }
                i += 5 + 2 * kk;
            }
            loops.push(es);
        }
        // (turned back where its loops were: it keeps the file's side)
        let (f, rev) = self.oriented(s, loops)?;
        Ok(f.xor(rev))
    }

    /// Sewn closed shells that lie inside another one are its cavities (a file of loose
    /// faces says nothing of voids): each solid with the shells nested in it, oriented
    /// by depth. Open shells and faces stay as they are.
    fn voids(&mut self, parts: Vec<S>) -> R<Vec<S>> {
        let sols: Vec<S> = parts.iter().copied().filter(|p| p.kind() == Kind::Solid).collect();
        if sols.len() < 2 {
            return Ok(parts);
        }
        let res = self.res;
        let st = &mut *self.rd.st;
        // (walls the file gives twice coincide to its resolution: points on them are on)
        let tol = st.tol.lin.max(2.0 * res);
        let boxes: Vec<[f64; 6]> = sols.iter().map(|p| crate::step::read::rough_box(st, *p)).collect();
        let size = |b: &[f64; 6]| (b[3] - b[0]) * (b[4] - b[1]) * (b[5] - b[2]);
        // container of each: the smallest other solid (by box) holding it, by its probes'
        // vote; each container's faces prepared once for all the probes tried against it
        let mut up = alloc::vec![usize::MAX; sols.len()];
        let mut qs: Vec<Option<Vec<V3>>> = alloc::vec![None; sols.len()];
        for j in 0..sols.len() {
            let cand: Vec<usize> = (0..sols.len()).filter(|&i| i != j && size(&boxes[j]) > size(&boxes[i]) && crate::step::read::boxed(&boxes[i], &boxes[j], tol)).collect();
            if cand.is_empty() {
                continue;
            }
            let mut pts = Vec::new();
            for &i in &cand {
                if qs[i].is_none() {
                    qs[i] = Some(crate::step::read::probes(st, sols[i])?);
                }
                pts.extend_from_slice(qs[i].as_deref().unwrap());
            }
            let cl = crate::boolean::classify_all(st, sols[j], &pts, tol)?;
            let mut k = 0;
            for &i in &cand {
                let n = qs[i].as_ref().unwrap().len();
                let (a, b) = cl[k..k + n].iter().fold((0, 0), |(a, b), c| (a + (*c == 1) as usize, b + (*c == 0) as usize));
                k += n;
                if a > b && (up[i] == usize::MAX || size(&boxes[j]) < size(&boxes[up[i]])) {
                    up[i] = j;
                }
            }
        }
        let mut out: Vec<S> = parts.iter().copied().filter(|p| p.kind() != Kind::Solid).collect();
        for i in 0..sols.len() {
            if up[i] != usize::MAX {
                continue;
            }
            // shells of this solid and of everything inside it, at any depth
            let inside = |k: usize| { let mut x = k; while up[x] != usize::MAX { x = up[x]; if x == i { return true; } } false };
            let mut shells: Vec<S> = self.rd.st.kids(sols[i]).to_vec();
            for k in 0..sols.len() {
                if inside(k) {
                    shells.extend(self.rd.st.kids(sols[k]).to_vec());
                }
            }
            if shells.len() == 1 {
                out.push(sols[i]);
            } else {
                let sh = self.rd.nested(&shells)?;
                out.push(self.rd.st.solid(&sh)?);
            }
        }
        Ok(out)
    }

    fn shell(&mut self, ptr: f64) -> R<S> {
        let p = self.par(ptr)?;
        let n = *p.get(1).unwrap_or(&0.0) as usize;
        let mut fs = Vec::with_capacity(n);
        for k in 0..n {
            let (f, of) = (*p.get(2 + 2 * k).unwrap_or(&0.0), *p.get(3 + 2 * k).unwrap_or(&1.0));
            fs.push(self.brep_face(f)?.xor(of == 0.0));
        }
        self.st().shell(&fs)
    }
}

/// Lines of the file (80-column records, with or without line ends).
fn lines(src: &[u8]) -> Vec<&[u8]> {
    if src.iter().take(400).any(|c| *c == b'\n') {
        src.split(|c| *c == b'\n').map(|l| l.strip_suffix(b"\r").unwrap_or(l)).filter(|l| !l.is_empty()).collect()
    } else {
        src.chunks(80).collect()
    }
}

/// Import an IGES file; returns the root shape (a solid, shell or face, or a compound).
pub fn import(st: &mut Store, src: &[u8]) -> R<S> {
    let ls: Vec<&[u8]> = lines(src).into_iter().filter(|l| l.len() >= 73).collect();
    let sec = |c: u8| ls.iter().position(|l| l[72] == c);
    let (Some(g0), Some(d0), Some(p0)) = (sec(b'G'), sec(b'D'), sec(b'P')) else { return fail(Code::Parse, NONE, 1.0) };
    // global section: delimiters, units, resolution
    let gtxt: Vec<u8> = ls[g0..d0].iter().flat_map(|l| l[..72].iter().copied()).collect();
    let (mut pd, mut rd) = (b',', b';');
    if gtxt.starts_with(b"1H") && gtxt.len() > 2 {
        pd = gtxt[2];
        if gtxt.get(3) == Some(&pd) && gtxt.get(4..6) == Some(b"1H") {
            rd = gtxt[6];
        }
    }
    let gp = params(&gtxt, pd, rd);
    let flag = gp.get(13).copied().unwrap_or(2.0) as i32;
    let unit = match flag {
        1 => 25.4,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1e6,
        8 => 0.0254,
        9 => 0.001,
        10 => 10.0,
        11 => 2.54e-5,
        _ => 1.0,
    };
    let res = gp.get(18).copied().filter(|r| *r > 0.0 && r.is_finite()).unwrap_or(1e-4) * unit;
    // directory: two lines an entity
    let mut d = Vec::new();
    let mut i = d0;
    while i + 1 < ls.len() && ls[i][72] == b'D' {
        let f = |l: &[u8], k: usize| parse_num(l[8 * k..8 * k + 8].trim_ascii()).map_or(0.0, |x| x.0);
        let (a, b) = (ls[i], ls[i + 1]);
        d.push(De { ty: f(a, 0) as u32, p0: f(a, 1) as u32, xf: f(a, 6) as u32, status: f(a, 8) as u32, form: f(b, 4) as i32 });
        i += 2;
    }
    let mini = P21::parse(b"DATA;ENDSEC;")?;
    let mut ig = Ig { lines: ls.clone(), pstart: p0, d, unit, res, rd: Reader::new(&mini, st), surfs: IdMap::new(64), vbase: IdMap::new(16), vtab: Vec::new(), ebase: IdMap::new(16), etab: Vec::new(), lmap: IdMap::new(16), lists: Vec::new() };
    let _ = rd;
    // independent entities (subordinate switch 0): solids, shells, faces
    // groups (402 forms 1, 7, 14, 15): the faces of one group are one body, sewn on
    // their own (an assembly's parts touch; sewn together they would join)
    let mut group = IdMap::new(64);
    for k in 0..ig.d.len() {
        let e = ig.d[k];
        if e.ty == 402 && matches!(e.form, 1 | 7 | 14 | 15) {
            let p = ig.par((2 * k + 1) as f64)?;
            let n = *p.get(1).unwrap_or(&0.0) as usize;
            for m in p.iter().skip(2).take(n) {
                if let Ok(x) = ig.de(*m) {
                    if matches!(x.ty, 144 | 143) && group.get(*m as u32).is_none() {
                        group.insert(*m as u32, k as u32);
                    }
                }
            }
        }
    }
    // members of groups stand on their own, whatever their subordinate switch says
    let mut member = IdMap::new(64);
    for k in 0..ig.d.len() {
        let e = ig.d[k];
        if e.ty == 402 && matches!(e.form, 1 | 7 | 14 | 15) {
            let p = ig.par((2 * k + 1) as f64)?;
            let n = *p.get(1).unwrap_or(&0.0) as usize;
            for m in p.iter().skip(2).take(n) {
                member.insert(*m as u32, 1);
            }
        }
    }
    let mut solids = Vec::new();
    let mut faces: Vec<(u32, S)> = Vec::new();
    for k in 0..ig.d.len() {
        let e = ig.d[k];
        // (physically dependent entities are parts of others; logically dependent ones,
        // members of a group, stand on their own)
        // (a group's curves may be a face's boundary: only bodies stand on their own)
        let body = !matches!(e.ty, 100 | 102 | 104 | 106 | 110 | 112 | 126);
        if (e.status / 10000) % 100 & 1 != 0 && !(body && member.get((2 * k + 1) as u32).is_some()) {
            continue;
        }
        let ptr = (2 * k + 1) as f64;
        match e.ty {
            186 => {
                let p = ig.par(ptr)?;
                let mut shells = alloc::vec![ig.shell(p[1])?.xor(p.get(2) == Some(&0.0))];
                let nv = *p.get(3).unwrap_or(&0.0) as usize;
                for v in 0..nv {
                    let (sp, of) = (*p.get(4 + 2 * v).unwrap_or(&0.0), *p.get(5 + 2 * v).unwrap_or(&1.0));
                    shells.push(ig.shell(sp)?.xor(of == 0.0));
                }
                solids.push(ig.st().solid(&shells)?);
            }
            514 => solids.push(ig.shell(ptr)?),
            // free curves (wireframe): wires, closed where their ends meet
            100 | 102 | 104 | 106 | 110 | 112 | 126 => {
                let mut ps = Vec::new();
                ig.curve(ptr, &ID, &mut ps)?;
                if let (Some(f), Some(l)) = (ps.first(), ps.last()) {
                    let g = &ig.rd.st.g;
                    let close = dist(eval::curve(g, f.0, f.1).p, eval::curve(g, l.0, l.2).p) <= ig.res && (ps.len() > 1 || eval::curve(g, f.0, 0.5 * (f.1 + f.2)).p != eval::curve(g, f.0, f.1).p);
                    if let Ok(es) = ig.chain(ps, close) {
                        let w = ig.st().wire(&es)?;
                        solids.push(w);
                    }
                }
            }
            510 => faces.push((NONE, ig.brep_face(ptr)?)),
            144 | 143 => faces.push((group.get(ptr as u32).unwrap_or(NONE), ig.trimmed(ptr).map_err(|x| if x.entity == NONE { Error::new(x.code, ptr as u32, x.info) } else { x })?)),
            128 | 190 | 192 | 194 | 196 | 198 | 114 => {
                let s = ig.surf(ptr)?;
                faces.push((NONE, ig.natural(s)?));
            }
            _ => {}
        }
    }
    let mut out = solids;
    // faces sewn within the file's resolution, group by group
    crate::math::sort_by(&mut faces, |a, b| a.0 < b.0);
    let mut sewn = Vec::new();
    let mut i = 0;
    while i < faces.len() {
        let mut j = i;
        while j < faces.len() && faces[j].0 == faces[i].0 {
            j += 1;
        }
        let fs: Vec<S> = faces[i..j].iter().map(|x| x.1).collect();
        let r = crate::heal::sew(ig.rd.st, &fs, res)?;
        if r.kind() == Kind::Compound {
            sewn.extend(ig.rd.st.kids(r).to_vec());
        } else {
            sewn.push(r);
        }
        i = j;
    }
    // (a cavity's faces may come as a group of their own)
    out.extend(ig.voids(sewn)?);
    let st = ig.rd.st;
    let root = match out.len() {
        0 => return fail(Code::Parse, NONE, 2.0),
        1 => out[0],
        _ => st.compound(&out)?,
    };
    crate::pcurve::settle_tol(st, root);
    Ok(root)
}


