//! Flat C ABI exported to JavaScript (wrapped by js/nano.js).
//!
//! Conventions: shape handles are `S` values (u32); u32::MAX means failure, and the
//! error is then available from nk_err_*. Variable-length input and output go through
//! one shared scratch buffer obtained with `nk_buf`. Geometry construction is table
//! driven through a single entry point, `nk_geom(type, n)`, to keep the export table
//! and glue small.

use crate::err::{Code, Error, R, NONE};
use crate::math::{Frame, V3};
use crate::topo::{Mark, Store, S};
use alloc::vec::Vec;

static mut K: Option<Store> = None;
static mut BUF: Vec<u64> = Vec::new();
static mut MARKS: Vec<Mark> = Vec::new();
static mut ERR: Error = Error { code: Code::Ok, entity: NONE, info: 0.0 };

#[allow(static_mut_refs)]
fn k() -> &'static mut Store {
    unsafe { K.get_or_insert_with(Store::new) }
}
fn set_err(e: Error) {
    unsafe { ERR = e }
}
fn ret(r: R<S>) -> u32 {
    match r {
        Ok(s) => s.0,
        Err(e) => {
            set_err(e);
            NONE
        }
    }
}
fn ret_u(r: R<u32>) -> u32 {
    match r {
        Ok(s) => s,
        Err(e) => {
            set_err(e);
            NONE
        }
    }
}
/// 0 on success, else the error code (also stored).
fn status(r: R<()>) -> u32 {
    match r {
        Ok(()) => 0,
        Err(e) => {
            let c = e.code as u32;
            set_err(e);
            c
        }
    }
}

#[allow(static_mut_refs)]
fn buf_f64(n: usize) -> Vec<f64> {
    unsafe { BUF.iter().take(n).map(|b| f64::from_bits(*b)).collect() }
}
#[allow(static_mut_refs)]
fn buf_u32(n: usize) -> Vec<u32> {
    unsafe {
        let p = BUF.as_ptr() as *const u32;
        let m = if n > BUF.len() * 2 { BUF.len() * 2 } else { n };
        core::slice::from_raw_parts(p, m).to_vec()
    }
}
fn buf_refs(n: usize) -> Vec<S> {
    buf_u32(n).into_iter().map(S).collect()
}
#[allow(static_mut_refs)]
fn out_u32(v: &[u32]) {
    unsafe {
        let need = (v.len() + 1) / 2;
        if BUF.len() < need {
            BUF.resize(need, 0);
        }
        core::ptr::copy_nonoverlapping(v.as_ptr(), BUF.as_mut_ptr() as *mut u32, v.len());
    }
}

/// Scratch buffer of at least `bytes` bytes (8-aligned). Valid until the next nk_buf.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_buf(bytes: u32) -> *mut u8 {
    unsafe {
        let n = (bytes as usize + 7) / 8;
        if BUF.len() < n {
            BUF.resize(n, 0);
        }
        BUF.as_mut_ptr() as *mut u8
    }
}

#[no_mangle]
pub extern "C" fn nk_version() -> u32 {
    0x00_01_00
}
/// Discard all kernel state.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_reset() {
    unsafe {
        K = None;
        MARKS = Vec::new();
    }
}

#[no_mangle]
pub extern "C" fn nk_err_code() -> u32 {
    unsafe { ERR.code as u32 }
}
#[no_mangle]
pub extern "C" fn nk_err_entity() -> u32 {
    unsafe { ERR.entity }
}
#[no_mangle]
pub extern "C" fn nk_err_info() -> f64 {
    unsafe { ERR.info }
}

/// Set the global tolerance model; 0 on success.
#[no_mangle]
pub extern "C" fn nk_tol_set(lin: f64, ang: f64, par: f64, approx: f64) -> u32 {
    let t = crate::tol::Tol { lin, ang, par, approx };
    if !t.valid() {
        return status(Err(Error::new(Code::InvalidArg, NONE, lin)));
    }
    k().tol = t;
    0
}
/// i: 0 lin, 1 ang, 2 par, 3 approx
#[no_mangle]
pub extern "C" fn nk_tol_get(i: u32) -> f64 {
    let t = k().tol;
    [t.lin, t.ang, t.par, t.approx][i as usize & 3]
}

/// Memory statistics: 0 used, 1 peak, 2 linear-memory footprint, 3 cap. 4 resets peak.
#[no_mangle]
pub extern "C" fn nk_mem(i: u32) -> f64 {
    #[cfg(target_arch = "wasm32")]
    {
        use crate::rt;
        return match i {
            0 => rt::used(),
            1 => rt::peak(),
            2 => rt::footprint(),
            3 => rt::cap(),
            _ => {
                rt::reset_peak();
                rt::peak()
            }
        } as f64;
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        let _ = i;
        0.0
    }
}
#[no_mangle]
pub extern "C" fn nk_mem_cap(bytes: f64) {
    #[cfg(target_arch = "wasm32")]
    crate::rt::set_cap(bytes as usize);
    let _ = bytes;
}

fn v3(a: &[f64], i: usize) -> V3 {
    [a[i], a[i + 1], a[i + 2]]
}
/// Frame from origin, axis, x direction; a zero x direction means "any perpendicular".
fn frame(a: &[f64], i: usize) -> R<Frame> {
    let x = v3(a, i + 6);
    let hint = if x == [0.0; 3] { None } else { Some(x) };
    Frame::new(v3(a, i), v3(a, i + 3), hint).ok_or(Error::new(Code::Degenerate, NONE, 0.0))
}

/// Geometry constructor table. Numbers are read from the scratch buffer (n f64s).
/// Frames are given as origin(3), main axis z(3), x direction(3).
///  0 line: o d                     -> curve
///  1 conic: frame a b              -> curve (circle if a == b)
///  2 nurbs curve: deg n rat cps(3n) [w(n)] knots(n+deg+1)   -> curve
/// 10 plane: frame                  -> surface
/// 11 cylinder: frame r
/// 12 cone: frame r semi_angle
/// 13 sphere: frame r
/// 14 torus: frame R r
/// 15 nurbs surface: du dv nu nv rat cps(3 nu nv) [w] ku kv
/// 16 extrusion: curve d(3)
/// 17 revolution: curve o(3) axis(3)
/// 18 offset: surface d
/// 20 line2: o(2) d(2)              -> pcurve
/// 21 conic2: o(2) x(2) a b ccw
/// 22 nurbs curve 2D: deg n rat cps(2n) [w] knots
#[no_mangle]
pub extern "C" fn nk_geom(t: u32, n: u32) -> u32 {
    let a = buf_f64(n as usize);
    ret_u(geom(t, &a))
}

fn need(a: &[f64], n: usize) -> R<()> {
    if a.len() < n || a.iter().take(n).any(|x| !x.is_finite()) {
        Err(Error::new(Code::InvalidArg, NONE, n as f64))
    } else {
        Ok(())
    }
}

fn geom(t: u32, a: &[f64]) -> R<u32> {
    let g = &mut k().g;
    match t {
        0 => {
            need(a, 6)?;
            g.line(v3(a, 0), v3(a, 3))
        }
        1 => {
            need(a, 11)?;
            g.conic(frame(a, 0)?, a[9], a[10])
        }
        2 | 22 | 15 => {
            // [du dv nu nv] for surfaces, [deg n] for curves; then rat, cps, [w], knots
            let surf = t == 15;
            let h = if surf { 4 } else { 2 };
            need(a, h + 1)?;
            let dim = if t == 22 { 2 } else { 3 };
            let (deg, n) = if surf { ([a[0] as u32, a[1] as u32], [a[2] as u32, a[3] as u32]) } else { ([a[0] as u32, 0], [a[1] as u32, 1]) };
            let ncp = (n[0] * n[1]) as usize;
            let rat = a[h] != 0.0;
            let ku = (n[0] + deg[0] + 1) as usize;
            let kv = if surf { (n[1] + deg[1] + 1) as usize } else { 0 };
            let o = h + 1 + dim * ncp;
            let ow = o + if rat { ncp } else { 0 };
            need(a, ow + ku + kv)?;
            let kind = if surf { 2 } else if dim == 2 { 1 } else { 0 };
            g.nurbs(kind, deg, n, &a[h + 1..o], if rat { Some(&a[o..ow]) } else { None }, &a[ow..ow + ku], &a[ow + ku..ow + ku + kv])
        }
        10..=14 => {
            need(a, 9 + [0, 1, 2, 1, 2][t as usize - 10])?;
            let f = frame(a, 0)?;
            match t {
                10 => g.plane(f),
                11 => g.cylinder(f, a[9]),
                12 => g.cone(f, a[9], a[10]),
                13 => g.sphere(f, a[9]),
                _ => g.torus(f, a[9], a[10]),
            }
        }
        16 => {
            need(a, 4)?;
            g.extrusion(a[0] as u32, v3(a, 1))
        }
        17 => {
            need(a, 7)?;
            g.revolution(a[0] as u32, v3(a, 1), v3(a, 4))
        }
        18 => {
            need(a, 2)?;
            g.offset(a[0] as u32, a[1])
        }
        20 => {
            need(a, 4)?;
            g.line2([a[0], a[1]], [a[2], a[3]])
        }
        21 => {
            need(a, 7)?;
            g.conic2([a[0], a[1]], [a[2], a[3]], a[4], a[5], a[6] != 0.0)
        }
        _ => Err(Error::new(Code::InvalidArg, NONE, t as f64)),
    }
}

#[no_mangle]
pub extern "C" fn nk_vertex(x: f64, y: f64, z: f64, tol: f64) -> u32 {
    ret(k().vertex([x, y, z], tol))
}
#[no_mangle]
pub extern "C" fn nk_edge(c: u32, t0: f64, t1: f64, v0: u32, v1: u32, tol: f64) -> u32 {
    ret(k().edge(c, t0, t1, S(v0), S(v1), tol))
}
#[no_mangle]
pub extern "C" fn nk_pcurve(e: u32, s: u32, c0: u32, c1: u32) -> u32 {
    status(k().add_pcurve(S(e), s, [c0, c1]))
}
/// Container from n refs in the buffer. kind: 2 wire, 4 shell, 5 solid, 6 compound.
#[no_mangle]
pub extern "C" fn nk_make(kind: u32, n: u32) -> u32 {
    let r = buf_refs(n as usize);
    let st = k();
    ret(match kind {
        2 => st.wire(&r),
        4 => st.shell(&r),
        5 => st.solid(&r),
        6 => st.compound(&r),
        _ => Err(Error::new(Code::InvalidArg, NONE, kind as f64)),
    })
}
/// Face on surface s with n wires from the buffer.
#[no_mangle]
pub extern "C" fn nk_face(s: u32, n: u32, tol: f64) -> u32 {
    let r = buf_refs(n as usize);
    ret(k().face(s, &r, tol))
}
/// Reverse an oriented reference (no new entity).
#[no_mangle]
pub extern "C" fn nk_reversed(s: u32) -> u32 {
    S(s).flip().0
}

/// Writes 7 unique counts (V E W F Sh So C) to the buffer. Returns 0 or error code.
#[no_mangle]
pub extern "C" fn nk_counts(root: u32) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(root), None) {
        return status(Err(e));
    }
    out_u32(&st.counts(S(root)));
    0
}
/// Topology check. Buffer: free, nonmanifold, orientation, open wires, tolerance,
/// bad refs, first error code, first entity. Returns 1 if valid.
#[no_mangle]
pub extern "C" fn nk_check(root: u32) -> u32 {
    let r = k().check(S(root));
    let (c, e) = match r.first {
        Some(x) => (x.code as u32, x.entity),
        None => (0, NONE),
    };
    out_u32(&[r.free_edges, r.nonmanifold_edges, r.bad_orientation, r.open_wires, r.bad_tolerance, r.bad_refs, c, e]);
    r.ok() as u32
}
/// Euler data to buffer as i32: V E F L S genus (i32::MIN if not integral).
#[no_mangle]
pub extern "C" fn nk_euler(root: u32) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(root), None) {
        return status(Err(e));
    }
    let x = st.euler(S(root));
    let g = x.genus.map(|g| g as i32).unwrap_or(i32::MIN);
    out_u32(&[x.v as u32, x.e as u32, x.f as u32, x.l as u32, x.s as u32, g as u32]);
    0
}
/// Store hash to buffer as two u32 (low, high).
#[no_mangle]
pub extern "C" fn nk_hash() {
    let h = k().hash();
    out_u32(&[h as u32, (h >> 32) as u32]);
}
#[no_mangle]
pub extern "C" fn nk_tag(s: u32) -> u32 {
    let st = k();
    if st.chk(S(s), None).is_err() {
        return NONE;
    }
    st.tag(S(s))
}
/// Save a kernel state mark; returns its id.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_mark() -> u32 {
    unsafe {
        MARKS.push(k().mark());
        MARKS.len() as u32 - 1
    }
}
/// Roll back to a mark (entities created after it are discarded).
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_rollback(m: u32) -> u32 {
    unsafe {
        match MARKS.get(m as usize).copied() {
            Some(mk) => {
                let r = k().rollback(mk);
                if r.is_ok() {
                    MARKS.truncate(m as usize + 1);
                }
                status(r)
            }
            None => status(Err(Error::new(Code::InvalidHandle, m, 0.0))),
        }
    }
}
/// History query: kind 0 modified, 1 generated -> count, tags in buffer; 2 deleted -> 0/1.
#[no_mangle]
pub extern "C" fn nk_hist(op: u32, kind: u32, tag: u32) -> u32 {
    let st = k();
    match kind {
        0 | 1 => {
            let v = if kind == 0 { st.modified(op, tag) } else { st.generated(op, tag) };
            out_u32(&v);
            v.len() as u32
        }
        _ => st.deleted(op, tag) as u32,
    }
}
