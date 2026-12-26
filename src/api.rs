//! Flat C ABI exported to JavaScript (wrapped by js/nano.js).
//!
//! Conventions: shape handles are `S` values (u32); u32::MAX means failure, and the
//! error is then available from nk_err_*. Variable-length input and output go through
//! one shared scratch buffer obtained with `nk_buf`. Geometry construction is table
//! driven through a single entry point, `nk_geom(type, n)`, to keep the export table
//! and glue small.

use crate::err::{Code, Error, R, NONE};
use crate::math::{unit, Frame, V3};
use crate::topo::{Mark, Store, S};
use alloc::vec::Vec;

static mut K: Option<Store> = None;
static mut BUF: Vec<u64> = Vec::new();
static mut MARKS: Vec<Mark> = Vec::new();
/// the ray caster in use (nk_query 4, 5)
static mut CAST: Option<crate::cast::Caster> = None;
/// the last error: code, entity, detail
static mut ERR: (u32, u32, f64) = (0, NONE, 0.0);

#[allow(static_mut_refs)]
fn k() -> &'static mut Store {
    unsafe { K.get_or_insert_with(Store::new) }
}
fn set_err(e: Error) {
    unsafe { ERR = (e.code() as u32, e.entity(), e.info()) }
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
            let c = e.code() as u32;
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

/// A result of an operation that takes much memory: not begun when little is left.
fn guarded(op: impl FnOnce(&'static mut Store) -> R<S>) -> u32 {
    ret(guard().and_then(|_| op(k())))
}
/// Leaves references in the buffer; their number.
fn out_refs(v: &[S]) -> u32 {
    let u: Vec<u32> = v.iter().map(|s| s.0).collect();
    out_u32(&u);
    u.len() as u32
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
        CAST = None;
    }
}

#[no_mangle]
pub extern "C" fn nk_err_code() -> u32 {
    unsafe { ERR.0 }
}
#[no_mangle]
pub extern "C" fn nk_err_entity() -> u32 {
    unsafe { ERR.1 }
}
#[no_mangle]
pub extern "C" fn nk_err_info() -> f64 {
    unsafe { ERR.2 }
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
/// 30 interpolated curve: deg points(3k)          (chord-length parameters on [0, 1])
/// 31 approximated curve: deg tol points(3k)      (max error left in the buffer)
/// 32 interpolated surface: deg nu nv points(3 nu nv), row-major
/// 33 approximated surface: deg tol nu nv points  (max error left in the buffer)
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
        30..=33 => {
            // fitting: deg [tol] (curves: points; surfaces: nu nv points), approximation
            // error left in the buffer
            let approx = t == 31 || t == 33;
            let h = 1 + approx as usize + if t >= 32 { 2 } else { 0 };
            need(a, h)?;
            let pts: Vec<V3> = a[h..].chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
            if !(a[0] >= 1.0 && a[0] <= 25.0) || (t >= 32 && !(a[h - 2] >= 2.0 && a[h - 1] >= 2.0 && a[h - 2] * a[h - 1] <= pts.len() as f64)) {
                return Err(Error::new(Code::InvalidArg, NONE, a[0]));
            }
            let deg = a[0] as usize;
            let (id, err) = match t {
                30 => (crate::fit::interp_curve(g, &pts, deg)?, 0.0),
                31 => crate::fit::approx_curve(g, &pts, deg, a[1])?,
                32 => (crate::fit::interp_surf(g, &pts, a[1] as usize, a[2] as usize, deg)?, 0.0),
                _ => crate::fit::approx_surf(g, &pts, a[2] as usize, a[3] as usize, deg, a[1])?,
            };
            unsafe { BUF[0] = err.to_bits() };
            Ok(id)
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
    ret(crate::build::face_auto(k(), s, &r, tol))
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
/// Full validity check (topology + geometry). Buffer: free, nonmanifold, orientation,
/// open wires, tolerance, bad refs, bad vertices, bad pcurves, bad loops, first error
/// code, first entity. Returns 1 if valid.
#[no_mangle]
pub extern "C" fn nk_check(root: u32) -> u32 {
    let r = crate::valid::check(k(), S(root));
    let (c, e) = match r.first {
        Some(x) => (x.code() as u32, x.entity()),
        None => (0, NONE),
    };
    out_u32(&[r.free_edges, r.nonmanifold_edges, r.bad_orientation, r.open_wires, r.bad_tolerance, r.bad_refs, r.bad_vertices, r.bad_pcurves, r.bad_loops, c, e, r.self_intersections, r.small_edges, r.inside_out]);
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
/// Roll back to a mark (entities created after it are discarded; `nk_redo` restores
/// them while nothing else has changed).
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_rollback(m: u32) -> u32 {
    unsafe {
        match MARKS.get(m as usize).copied() {
            Some(mk) => {
                let r = k().undo(mk);
                if r.is_ok() {
                    MARKS.truncate(m as usize + 1);
                }
                status(r)
            }
            None => status(Err(Error::new(Code::InvalidHandle, m, 0.0))),
        }
    }
}
/// History query: kind 0 modified, 1 generated -> count, tags in buffer; 2 deleted -> 0/1;
/// 4 descendants over all later operations, 5 direct parents -> count, tags in buffer;
/// 3 the latest operation id.
#[no_mangle]
pub extern "C" fn nk_hist(op: u32, kind: u32, tag: u32) -> u32 {
    let st = k();
    match kind {
        0 | 1 => {
            let v = if kind == 0 { st.modified(op, tag) } else { st.generated(op, tag) };
            out_u32(&v);
            v.len() as u32
        }
        2 => st.deleted(op, tag) as u32,
        4 | 5 => {
            let v = if kind == 4 { st.descendants(tag) } else { st.parents(tag) };
            out_u32(&v);
            v.len() as u32
        }
        // the id of the latest operation
        _ => (st.ops.len() as u32).wrapping_sub(1),
    }
}

// ------------------------------------------------------------------ milestone 2

#[allow(static_mut_refs)]
fn out_f64(v: &[f64]) {
    unsafe {
        if BUF.len() < v.len() {
            BUF.resize(v.len(), 0);
        }
        for (i, x) in v.iter().enumerate() {
            BUF[i] = x.to_bits();
        }
    }
}

/// Refuse heavy work when the heap is near the memory cap: at least 1/8 of the cap must
/// be free, and room for the largest of the store's arrays to double (its growth is one
/// allocation of twice its size; running out inside an operation would stop the module).
fn guard() -> R<()> {
    #[cfg(target_arch = "wasm32")]
    {
        let (u, c) = (crate::rt::used(), crate::rt::cap());
        let st = k();
        let big = [
            st.g.reals.capacity() * 8,
            st.g.curves.capacity() * core::mem::size_of::<crate::geom::Curve>(),
            st.g.curves2.capacity() * core::mem::size_of::<crate::geom::Curve2>(),
            st.g.surfs.capacity() * core::mem::size_of::<crate::geom::Surf>(),
            st.e.capacity() * core::mem::size_of::<crate::topo::Edge>(),
            st.pc.capacity() * core::mem::size_of::<crate::topo::Pc>(),
            st.refs.capacity() * 4,
            st.bytes.capacity(),
        ]
        .into_iter()
        .max()
        .unwrap_or(0);
        if u + max_usize(c / 8, 2 * big) > c {
            return Err(Error::new(Code::OutOfMemory, NONE, u as f64));
        }
    }
    Ok(())
}
#[cfg(target_arch = "wasm32")]
fn max_usize(a: usize, b: usize) -> usize {
    if a > b { a } else { b }
}

/// Primitive solids. Buffer: frame (origin, axis, x dir) then parameters.
/// 0 box dx dy dz | 1 cylinder r h | 2 cone r1 r2 h | 3 sphere r | 4 torus R r
#[no_mangle]
pub extern "C" fn nk_prim(t: u32, n: u32) -> u32 {
    let a = buf_f64(n as usize);
    ret((|| {
        guard()?;
        need(&a, 9 + [3, 2, 3, 1, 2][(t as usize).min(4)])?;
        let f = frame(&a, 0)?;
        let st = k();
        match t {
            0 => crate::build::make_box(st, f, a[9], a[10], a[11]),
            1 => crate::build::cylinder(st, f, a[9], a[10]),
            2 => crate::build::cone(st, f, a[9], a[10], a[11]),
            3 => crate::build::sphere(st, f, a[9]),
            4 => crate::build::torus(st, f, a[9], a[10]),
            _ => Err(Error::new(Code::InvalidArg, NONE, t as f64)),
        }
    })())
}
/// Wire through n points (3n f64 in the buffer); closed if `closed` != 0.
#[no_mangle]
pub extern "C" fn nk_polygon(n: u32, closed: u32) -> u32 {
    let a = buf_f64(3 * n as usize);
    let p: Vec<V3> = a.chunks(3).map(|q| [q[0], q[1], q[2]]).collect();
    ret(crate::build::polygon(k(), &p, closed != 0))
}
#[no_mangle]
pub extern "C" fn nk_line_edge(a: u32, b: u32) -> u32 {
    let st = k();
    ret(st.chk(S(a), Some(crate::topo::Kind::Vertex)).and_then(|_| st.chk(S(b), Some(crate::topo::Kind::Vertex))).and_then(|_| crate::build::line_edge(st, S(a), S(b))))
}
/// Arc from vertex a through point (x, y, z) to vertex b.
#[no_mangle]
pub extern "C" fn nk_arc3(a: u32, x: f64, y: f64, z: f64, b: u32) -> u32 {
    let st = k();
    ret(st.chk(S(a), Some(crate::topo::Kind::Vertex)).and_then(|_| st.chk(S(b), Some(crate::topo::Kind::Vertex))).and_then(|_| crate::build::arc3(st, S(a), [x, y, z], S(b))))
}
/// Planar face from n wires in the buffer (first = outer).
#[no_mangle]
pub extern "C" fn nk_planar_face(n: u32) -> u32 {
    let w = buf_refs(n as usize);
    ret(crate::build::planar_face(k(), &w))
}
#[no_mangle]
pub extern "C" fn nk_extrude(face: u32, x: f64, y: f64, z: f64, body: u32) -> u32 {
    guarded(|st| crate::build::extrude_from(st, S(face), [x, y, z], (body != NONE).then_some(S(body))))
}
/// Edge or wire projected onto a shape along a direction: a compound of wires.
#[no_mangle]
pub extern "C" fn nk_project(target: u32, prof: u32, x: f64, y: f64, z: f64) -> u32 {
    guarded(|st| crate::build::project(st, S(target), S(prof), [x, y, z]))
}
#[no_mangle]
pub extern "C" fn nk_revolve(face: u32, ox: f64, oy: f64, oz: f64, ax: f64, ay: f64, az: f64, ang: f64) -> u32 {
    guarded(|st| crate::build::revolve(st, S(face), [ox, oy, oz], [ax, ay, az], ang))
}
/// Mass properties to buffer: area, volume, centre(3), inertia(9), area centre(3).
#[no_mangle]
pub extern "C" fn nk_mass(root: u32, body: u32) -> u32 {
    match crate::mass::props_in(k(), S(root), S(body)) {
        Ok(m) => {
            let mut v = alloc::vec![m.area, m.volume];
            v.extend_from_slice(&m.center);
            for r in m.inertia {
                v.extend_from_slice(&r);
            }
            v.extend_from_slice(&m.area_center);
            out_f64(&v);
            0
        }
        Err(e) => status(Err(e)),
    }
}
/// Exact bounding box to buffer: xmin ymin zmin xmax ymax zmax.
#[no_mangle]
pub extern "C" fn nk_bbox(root: u32) -> u32 {
    match crate::mass::bbox(k(), S(root)) {
        Ok(b) => {
            out_f64(&b);
            0
        }
        Err(e) => status(Err(e)),
    }
}

static mut MESH: Option<crate::mesh::Mesh> = None;

/// Tessellate; returns the triangle count (NONE on error). Arrays via nk_mesh_ptr/len.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_mesh(root: u32, defl: f64, ang: f64) -> u32 {
    unsafe { MESH = None };
    match guard().and_then(|_| crate::mesh::tessellate(k(), S(root), defl, ang)) {
        Ok(m) => {
            let n = (m.tri.len() / 3) as u32;
            unsafe { MESH = Some(m) };
            n
        }
        Err(e) => {
            set_err(e);
            NONE
        }
    }
}
/// Mesh arrays: 0 pos f32, 1 nrm f32, 2 gid u32, 3 tri u32, 4 faces u32 x3,
/// 5 edge points f32, 6 edges u32 x3. Pointer and element count.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_mesh_ptr(i: u32) -> u32 {
    unsafe {
        match &MESH {
            Some(m) => match i {
                0 => m.pos.as_ptr() as u32,
                1 => m.nrm.as_ptr() as u32,
                2 => m.gid.as_ptr() as u32,
                3 => m.tri.as_ptr() as u32,
                4 => m.faces.as_ptr() as u32,
                5 => m.edge_pts.as_ptr() as u32,
                _ => m.edges.as_ptr() as u32,
            },
            None => 0,
        }
    }
}
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_mesh_len(i: u32) -> u32 {
    unsafe {
        match &MESH {
            Some(m) => (match i {
                0 => m.pos.len(),
                1 => m.nrm.len(),
                2 => m.gid.len(),
                3 => m.tri.len(),
                4 => m.faces.len() * 3,
                5 => m.edge_pts.len(),
                _ => m.edges.len() * 3,
            }) as u32,
            None => 0,
        }
    }
}
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_mesh_free() {
    unsafe { MESH = None };
}

/// Unique sub-shapes of a kind; count returned, refs in the buffer.
#[no_mangle]
pub extern "C" fn nk_explore(root: u32, kind: u32) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(root), None) {
        return status(Err(e));
    }
    out_refs(&st.explore(S(root), crate::topo::KINDS[(kind as usize).min(6)]))
}
/// Direct children (with orientation); count returned, refs in the buffer.
#[no_mangle]
pub extern "C" fn nk_children(s: u32) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(s), None) {
        return status(Err(e));
    }
    let v: Vec<S> = if S(s).kind() == crate::topo::Kind::Edge {
        st.e[S(s).i()].v.iter().map(|v| S::new(crate::topo::Kind::Vertex, *v)).collect()
    } else {
        st.kids(S(s)).iter().map(|c| c.xor(S(s).rev())).collect()
    };
    out_refs(&v)
}
/// Entity data to buffer (f64): vertex: x y z tol | edge: curve t0 t1 tol (curve = -1 if
/// degenerate) | face: surface tol. Returns 0 or error code.
#[no_mangle]
pub extern "C" fn nk_info(s: u32) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(s), None) {
        return status(Err(e));
    }
    let x = S(s);
    let v: Vec<f64> = match x.kind() {
        crate::topo::Kind::Vertex => {
            let v = &st.v[x.i()];
            alloc::vec![v.p[0], v.p[1], v.p[2], v.tol]
        }
        crate::topo::Kind::Edge => {
            let e = &st.e[x.i()];
            // the last value: 0 line, 1 circle, 2 ellipse, 3 spline (JS: CURVES)
            let kind = match st.g.curves.get(e.c as usize) {
                Some(crate::geom::Curve::Line { .. }) => 0.0,
                Some(crate::geom::Curve::Conic { a, b, .. }) => if a == b { 1.0 } else { 2.0 },
                _ => 3.0,
            };
            alloc::vec![if e.c == NONE { -1.0 } else { e.c as f64 }, e.t[0], e.t[1], e.tol, kind]
        }
        crate::topo::Kind::Face => {
            let f = &st.f[x.i()];
            // the last value: 0 plane, 1 cylinder, ... (JS: SURFACES)
            use crate::geom::Surf::*;
            let kind = match st.g.surfs[f.s as usize] {
                Plane { .. } => 0.0, Cyl { .. } => 1.0, Cone { .. } => 2.0, Sphere { .. } => 3.0, Torus { .. } => 4.0,
                Nurbs(_) => 5.0, Extrusion { .. } => 6.0, Revolution { .. } => 7.0, Offset { .. } => 8.0,
            };
            alloc::vec![f.s as f64, f.tol, kind]
        }
        _ => alloc::vec![],
    };
    out_f64(&v);
    0
}
/// Surface evaluation: buffer gets point, Su, Sv, unit normal (12 f64).
#[no_mangle]
pub extern "C" fn nk_surf_eval(s: u32, u: f64, v: f64) -> u32 {
    let st = k();
    if let Err(e) = st.g.chk_surf(s) {
        return status(Err(e));
    }
    let e = crate::eval::surf(&st.g, s, u, v);
    let n = crate::math::unit(crate::eval::normal(&e), 0.0).unwrap_or([0.0; 3]);
    let mut o = Vec::with_capacity(12);
    for x in [e.p, e.su, e.sv, n] {
        o.extend_from_slice(&x);
    }
    out_f64(&o);
    0
}
/// Curve evaluation: buffer gets point, first and second derivative (9 f64).
#[no_mangle]
pub extern "C" fn nk_curve_eval(c: u32, t: f64) -> u32 {
    let st = k();
    if let Err(e) = st.g.chk_curve(c) {
        return status(Err(e));
    }
    let e = crate::eval::curve(&st.g, c, t);
    let mut o = Vec::with_capacity(9);
    for x in [e.p, e.d1, e.d2] {
        o.extend_from_slice(&x);
    }
    out_f64(&o);
    0
}

// ---- byte blobs and STEP ------------------------------------------------------------

static mut BLOB: Vec<u8> = Vec::new();

/// Reserve `n` bytes for input (e.g. a STEP file) and return their address.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_blob(n: u32) -> u32 {
    unsafe {
        BLOB = Vec::new();
        // more than memory allows: an error (0), not a stop inside the allocator
        if n > 0 && BLOB.try_reserve_exact(n as usize).is_err() {
            set_err(Error::new(Code::OutOfMemory, NONE, n as f64));
            return 0;
        }
        BLOB.resize(n as usize, 0);
        BLOB.as_ptr() as u32
    }
}
/// Address and length of the current blob (output of nk_step_write).
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_blob_ptr() -> u32 {
    unsafe { BLOB.as_ptr() as u32 }
}
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_blob_len() -> u32 {
    unsafe { BLOB.len() as u32 }
}
/// A file into the blob: its length, or NONE.
fn out_blob(r: R<Vec<u8>>) -> u32 {
    ret_u(r.map(|v| unsafe {
        BLOB = v;
        nk_blob_len()
    }))
}
/// Import the STEP file held in the blob; returns the root shape.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_step_read() -> u32 {
    let data = unsafe { core::mem::take(&mut BLOB) };
    guarded(|st| {
        let (s, left_out) = crate::step::read::import_counted(st, &data)?;
        unsafe { LEFT_OUT = left_out };
        Ok(s)
    })
}
/// How many faces of the STEP file read last could not be read and are missing.
static mut LEFT_OUT: u32 = 0;
/// Export a shape as STEP (schema 0 = AP214, 1 = AP203) into the blob; returns its length.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_step_write(root: u32, schema: u32) -> u32 {
    let sc = if schema == 1 { crate::step::write::Schema::Ap203 } else { crate::step::write::Schema::Ap214 };
    out_blob(guard().and_then(|_| crate::step::write::export(k(), S(root), sc)))
}

// ------------------------------------------------------------------ milestone 4

/// Boolean family on n argument shapes in the buffer (argument 0 = object, the rest
/// tools): op 0 fuse, 1 common, 2 cut, 3 section, 4 split, 5 general fuse.
#[no_mangle]
pub extern "C" fn nk_bool(op: u32, n: u32, fuzzy: f64) -> u32 {
    use crate::boolean::Op;
    let args = buf_refs(n as usize);
    let op = match op {
        0 => Op::Fuse,
        1 => Op::Common,
        2 => Op::Cut,
        3 => Op::Section,
        4 => Op::Split,
        5 => Op::General,
        6 => Op::Cells,
        7 => Op::Imprint,
        _ => return ret(Err(Error::new(Code::InvalidArg, NONE, op as f64))),
    };
    guarded(|st| crate::boolean::boolean(st, op, &args, fuzzy))
}
/// Point in solid: 0 outside, 1 inside, 2 on the boundary.
#[no_mangle]
pub extern "C" fn nk_classify(root: u32, x: f64, y: f64, z: f64, tol: f64) -> u32 {
    let st = k();
    if let Err(e) = st.chk(S(root), None) {
        return ret_u(Err(e));
    }
    if !(x.is_finite() && y.is_finite() && z.is_finite()) {
        return ret_u(Err(Error::new(Code::InvalidArg, NONE, 0.0)));
    }
    ret_u(crate::boolean::classify(st, S(root), [x, y, z], tol.max(st.tol.lin)).map(|c| c as u32))
}
/// Curve/surface intersection: hits (t, x, y, z, u, v) to the buffer; returns the
/// count, or NONE - 1 when the curve lies on the surface.
#[no_mangle]
pub extern "C" fn nk_isect_cs(c: u32, t0: f64, t1: f64, s: u32) -> u32 {
    let st = k();
    if let Err(e) = st.g.chk_curve(c).and(st.g.chk_surf(s)) {
        return ret_u(Err(e));
    }
    match crate::isect::curve_surf(&st.g, c, t0, t1, s, st.tol.lin) {
        None => NONE - 1,
        Some(h) => {
            let v: Vec<f64> = h.iter().flat_map(|x| [x.t, x.p[0], x.p[1], x.p[2], x.uv[0], x.uv[1]]).collect();
            out_f64(&v);
            h.len() as u32
        }
    }
}
/// Surface/surface intersection within the 3D box in the buffer (6 numbers): branches
/// (curve id, t0, t1, closed, tangent) to the buffer; returns the count, or NONE - 1
/// for coincident surfaces.
#[no_mangle]
pub extern "C" fn nk_isect_ss(s1: u32, s2: u32) -> u32 {
    let b = buf_f64(6);
    let st = k();
    if let Err(e) = st.g.chk_surf(s1).and(st.g.chk_surf(s2)) {
        return ret_u(Err(e));
    }
    let bx = [b[0], b[1], b[2], b[3], b[4], b[5]];
    let (p1, p2) = (crate::isect::param_box(&st.g, s1, &bx), crate::isect::param_box(&st.g, s2, &bx));
    let tol = st.tol.lin;
    match crate::isect::surf_surf(&mut st.g, s1, p1, s2, p2, &bx, tol) {
        Ok(crate::isect::Ss::Coincident) => NONE - 1,
        Ok(crate::isect::Ss::Curves(c)) => {
            let v: Vec<f64> = c.iter().flat_map(|x| [x.c as f64, x.t[0], x.t[1], x.closed as u32 as f64, x.tangent as u32 as f64]).collect();
            out_f64(&v);
            c.len() as u32
        }
        Err(e) => ret_u(Err(e)),
    }
}
/// Curve/curve intersection (3D): (t1, t2, distance) per point to the buffer; count.
#[no_mangle]
pub extern "C" fn nk_isect_cc(c1: u32, a0: f64, a1: f64, c2: u32, b0: f64, b1: f64) -> u32 {
    let st = k();
    if let Err(e) = st.g.chk_curve(c1).and(st.g.chk_curve(c2)) {
        return ret_u(Err(e));
    }
    let g = &st.g;
    let fa = |t: f64| { let d = crate::eval::curve(g, c1, t); (d.p, d.d1) };
    let fb = |t: f64| { let d = crate::eval::curve(g, c2, t); (d.p, d.d1) };
    let r = crate::isect::curve_curve(&fa, [a0, a1], &fb, [b0, b1], st.tol.lin.max(1e-9));
    let v: Vec<f64> = r.iter().flat_map(|x| [x.0, x.1, x.2]).collect();
    out_f64(&v);
    r.len() as u32
}

// ------------------------------------------------------------------ milestone 5

/// Fillet n edges (in the buffer) of a solid with radius r.
#[no_mangle]
pub extern "C" fn nk_fillet(solid: u32, n: u32, r: f64) -> u32 {
    let es = buf_refs(n as usize);
    guarded(|st| crate::blend::blend(st, S(solid), &es, crate::blend::Blend::Fillet(r), &[]))
}
/// Chamfer n edges (in the buffer): mode 0 distances a (on face `rf`, or the edge's
/// first face if rf = NONE) and b; mode 1 distance a and angle b (radians).
#[no_mangle]
pub extern "C" fn nk_chamfer(solid: u32, n: u32, a: f64, b: f64, mode: u32, rf: u32) -> u32 {
    use crate::blend::Blend;
    let es = buf_refs(n as usize);
    let bl = if mode == 1 { Blend::ChamferAngle(a, b) } else { Blend::Chamfer(a, b) };
    let refs: alloc::vec::Vec<S> = if rf == NONE { alloc::vec::Vec::new() } else { es.iter().map(|_| S(rf)).collect() };
    guarded(|st| crate::blend::blend(st, S(solid), &es, bl, &refs))
}
/// Transform a shape (new shape, history recorded): kind 0 translate (dx dy dz),
/// 1 rotate (origin, axis, angle), 2 scale (centre, factor), 3 mirror (point, normal),
/// parameters in the buffer.
#[no_mangle]
pub extern "C" fn nk_xform(s: u32, kind: u32) -> u32 {
    use crate::xform::Tr;
    let p = buf_f64(7);
    let tr = match kind {
        0 => Tr::translate([p[0], p[1], p[2]]),
        1 => match unit([p[3], p[4], p[5]], 1e-300) {
            Some(a) => Tr::rotate([p[0], p[1], p[2]], a, p[6]),
            None => return ret(Err(Error::new(Code::InvalidArg, NONE, 1.0))),
        },
        2 => Tr::scale([p[0], p[1], p[2]], p[3]),
        3 => match unit([p[3], p[4], p[5]], 1e-300) {
            Some(n) => Tr::mirror([p[0], p[1], p[2]], n),
            None => return ret(Err(Error::new(Code::InvalidArg, NONE, 3.0))),
        },
        _ => return ret(Err(Error::new(Code::InvalidArg, NONE, kind as f64))),
    };
    guarded(|st| crate::xform::transform(st, S(s), &tr))
}
/// Sew the faces of n shapes (in the buffer) within tol.
#[no_mangle]
pub extern "C" fn nk_sew(n: u32, tol: f64) -> u32 {
    let ss = buf_refs(n as usize);
    guarded(|st| crate::heal::sew(st, &ss, tol))
}
/// Chain n loose edges (in the buffer) into a closed wire, merging gaps up to tol and
/// bridging gaps up to max_gap.
#[no_mangle]
pub extern "C" fn nk_fix_wire(n: u32, tol: f64, max_gap: f64) -> u32 {
    let es = buf_refs(n as usize);
    guarded(|st| crate::heal::fix_wire(st, &es, tol, max_gap))
}

// ------------------------------------------------------------------ milestone 6

/// Loft through n wires (in the buffer). flags: bit 0 ruled, bit 1 solid (planar caps).
#[no_mangle]
pub extern "C" fn nk_loft(n: u32, flags: u32) -> u32 {
    let ws = buf_refs(n as usize);
    guarded(|st| crate::sweep::loft(st, &ws, flags & 1 != 0, flags & 2 != 0))
}
/// Sweep a profile (face or wire) along a spine (wire or edge). mode 0 fixed, 1 Frenet,
/// 2 guided by the curve shape `guide`.
#[no_mangle]
pub extern "C" fn nk_sweep(prof: u32, spine: u32, mode: u32, guide: u32) -> u32 {
    use crate::sweep::Mode;
    let m = match mode {
        0 => Mode::Fixed,
        1 => Mode::Frenet,
        _ => Mode::Guide(S(guide)),
    };
    guarded(|st| crate::sweep::sweep(st, S(prof), S(spine), m))
}
/// Offset family. kind 0 offset of `s` by d; 1 hollow solid `s`, wall d, open at the n
/// faces in the buffer; 2 thicken face/shell `s` by d; 3 draft of the n faces (in the
/// buffer after six numbers: pull direction, neutral point) by angle d; 4 unify same-domain
/// faces; 5 remove the n faces in the buffer, healing the gap (defeaturing); 6 repair, sewing within d. join: 0 arc,
/// 1 intersection.
#[no_mangle]
pub extern "C" fn nk_offset(kind: u32, s: u32, n: u32, d: f64, join: u32) -> u32 {
    use crate::offset::{self as o, Join};
    let j = if join == 1 { Join::Intersection } else { Join::Arc };
    let st = k();
    ret(guard().and_then(|_| match kind {
        0 => o::offset(st, S(s), d, j),
        1 => o::hollow(st, S(s), &buf_refs(n as usize), d, j),
        2 => o::thicken(st, S(s), d),
        6 => crate::heal::repair(st, S(s), d),
        3 => {
            let p = buf_f64(6);
            let fs: Vec<S> = buf_u32(12 + n as usize)[12..].iter().map(|x| S(*x)).collect();
            o::draft(st, S(s), &fs, [p[0], p[1], p[2]], [p[3], p[4], p[5]], d)
        }
        5 => crate::defeature::remove_faces(st, S(s), &buf_refs(n as usize)),
        _ => crate::heal::unify(st, S(s)).and_then(|u| crate::heal::join_edges(st, u)),
    }))
}
/// Face filling the closed run of n edges (or one wire): the buffer holds np points to pass
/// through, then the n refs, then nf faces to be tangent to.
#[no_mangle]
pub extern "C" fn nk_fill(n: u32, nf: u32, np: u32, tol: f64) -> u32 {
    let (n, np) = (n as usize, np as usize);
    let p: Vec<[f64; 3]> = buf_f64(3 * np).chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    let r: Vec<S> = buf_u32(6 * np + n + nf as usize)[6 * np..].iter().map(|x| S(*x)).collect();
    ret(guard().and_then(|_| k().closed_op(|st| crate::fill::fill(st, &r[..n], &r[n..], &p, tol))))
}
/// Sketch tools on a planar wire or face. kind 0: offset by a in its plane (join 1 sharp,
/// else arcs; n = 1: the plane's normal in the buffer, for an open wire); kind 1: corners
/// at the n vertices in the buffer filleted by radius a; kind 2: chamfered by a (back
/// along the incoming edge) and b (along the outgoing one).
#[no_mangle]
pub extern "C" fn nk_sketch(kind: u32, s: u32, n: u32, a: f64, b: f64, join: u32) -> u32 {
    use crate::sketch::{corners2d, offset2d, Corner};
    let st = k();
    ret(guard().and_then(|_| match kind {
        0 => {
            let nm = if n == 1 { let p = buf_f64(3); Some([p[0], p[1], p[2]]) } else { None };
            offset2d(st, S(s), a, if join == 1 { crate::offset::Join::Intersection } else { crate::offset::Join::Arc }, nm)
        }
        1 => corners2d(st, S(s), &buf_refs(n as usize), Corner::Fillet(a)),
        _ => corners2d(st, S(s), &buf_refs(n as usize), Corner::Chamfer(a, b)),
    }))
}
/// Pattern of `s`, n copies fused: kind 0 linear (step in the buffer), 1 circular
/// (origin, axis, angle step in the buffer).
#[no_mangle]
pub extern "C" fn nk_pattern(s: u32, kind: u32, n: u32) -> u32 {
    let p = buf_f64(7);
    let st = k();
    ret(guard().and_then(|_| if kind == 0 { crate::xform::linear_pattern(st, S(s), [p[0], p[1], p[2]], n as usize) } else { crate::xform::circular_pattern(st, S(s), [p[0], p[1], p[2]], [p[3], p[4], p[5]], p[6], n as usize) }))
}

// ------------------------------------------------------------------ milestone 7

/// Redo the latest rollback (fails if the kernel changed since).
#[no_mangle]
pub extern "C" fn nk_redo() -> u32 {
    status(k().redo())
}
/// Queries. kind 0 distance(a, b); 1 closest point of a to the point in the buffer:
/// both -> status, buffer [d, pa(3), pb(3), sub-shape a, sub-shape b]. kind 2 ray on a
/// (buffer: origin, direction, tmax) -> hit count, buffer 8 numbers per hit [t, p(3),
/// face, u, v, tangent]. kind 3 ancestors of b in a of the kind in the buffer -> count,
/// references in the buffer.
#[no_mangle]
pub extern "C" fn nk_query(kind: u32, a: u32, b: u32) -> u32 {
    use crate::query as q;
    let st = k();
    let near = |r: R<q::Near>| -> u32 {
        status(r.map(|n| out_f64(&[n.d, n.pa[0], n.pa[1], n.pa[2], n.pb[0], n.pb[1], n.pb[2], n.sa.0 as f64, n.sb.0 as f64])))
    };
    match kind {
        0 => near(q::distance(st, S(a), S(b))),
        1 => {
            let p = buf_f64(3);
            near(q::closest(st, S(a), [p[0], p[1], p[2]]))
        }
        2 => {
            let p = buf_f64(7);
            match q::ray(st, S(a), [p[0], p[1], p[2]], [p[3], p[4], p[5]], p[6]) {
                Ok(h) => {
                    let v: Vec<f64> = h.iter().flat_map(|x| [x.t, x.p[0], x.p[1], x.p[2], x.f.0 as f64, x.uv[0], x.uv[1], x.tangent as u8 as f64]).collect();
                    out_f64(&v);
                    h.len() as u32
                }
                Err(e) => {
                    set_err(e);
                    NONE
                }
            }
        }
        // parallel rays: 4 sets up the caster for shape a along buf (r) -> 0; 5 casts
        // buf (n, tmin, tmax, origins) -> f64 count of [hits, (t, face, u, v, tangent)...]
        // per ray
        4 => {
            let p = buf_f64(3);
            status(crate::cast::Caster::new(st, S(a), [p[0], p[1], p[2]]).map(|c| unsafe { CAST = Some(c) }))
        }
        5 => {
            let h = buf_f64(3);
            let p = buf_f64(3 + 3 * h[0] as usize);
            #[allow(static_mut_refs)]
            let Some(c) = (unsafe { CAST.as_ref() }) else {
                return ret_u(Err(Error::new(Code::InvalidArg, NONE, 0.0)));
            };
            let mut v: Vec<f64> = Vec::new();
            for r in p[3..].chunks(3) {
                let hs = c.cast(st, [r[0], r[1], r[2]], h[1], h[2]);
                v.push(hs.len() as f64);
                v.extend(hs.iter().flat_map(|x| [x.t, x.f.0 as f64, x.uv[0], x.uv[1], x.tangent as u8 as f64]));
            }
            out_f64(&v);
            v.len() as u32
        }
        // 9: with the caster, (u, v) in buf on face a of its shape -> 0 out, 1 in, 2 on
        9 => {
            let q = buf_f64(2);
            #[allow(static_mut_refs)]
            match unsafe { CAST.as_ref() }.and_then(|c| c.in_face(st, S(a), [q[0], q[1]])) {
                Some(r) => r as u32,
                None => ret_u(Err(Error::new(Code::InvalidArg, a, 0.0))),
            }
        }
        // face a's parameters: 6 -> [u0, u1, v0, v1 of its boundary, periods (2), the
        // surface's own range (4), knot spans (2; 0 analytic)]; 7 (u, v) in buf -> 0 out,
        // 1 in, 2 on its boundary; 8 point in buf -> [u, v, distance] of its nearest
        // point on the surface
        6..=8 => {
            let r = (|| -> R<u32> {
                st.chk(S(a), Some(crate::topo::Kind::Face))?;
                let fi = crate::boolean::finfo(st, S(a), 0, st.tol.lin)?;
                let g = &st.g;
                Ok(match kind {
                    6 => {
                        let sp = |d: usize| crate::eval::param_nurbs(g, fi.s).map_or(0.0, |h| (h.n[d] - h.deg[d] as u32) as f64);
                        let r = crate::eval::surf_range(g, fi.s);
                        out_f64(&[fi.uvb[0], fi.uvb[1], fi.uvb[2], fi.uvb[3], fi.per[0], fi.per[1], r[0], r[1], r[2], r[3], sp(0), sp(1)]);
                        0
                    }
                    7 => {
                        let q = buf_f64(2);
                        crate::boolean::in_face(st, &fi, [q[0], q[1]], crate::eval::point(g, fi.s, q[0], q[1]), st.tol.lin) as u32
                    }
                    _ => {
                        let p = buf_f64(3);
                        let p = [p[0], p[1], p[2]];
                        let (u, v, _) = crate::eval::invert(g, fi.s, p, None, fi.uvb);
                        let (u, v) = crate::eval::newton_uv(g, fi.s, [u, v], p);
                        out_f64(&[u, v, crate::math::dist(crate::eval::point(g, fi.s, u, v), p)]);
                        0
                    }
                })
            })();
            ret_u(r)
        }
        _ => {
            let kd = buf_u32(1)[0];
            if kd > 6 {
                return ret(Err(Error::new(Code::InvalidArg, NONE, kd as f64)));
            }
            match q::ancestors(st, S(a), S(b), crate::topo::KINDS[kd as usize]) {
                Ok(v) => out_refs(&v),
                Err(e) => ret(Err(e)),
            }
        }
    }
}
/// Files in the blob. kind 0 native write of `root` -> length; 1 native read -> root;
/// 2 binary STL of `root` (deflection a, angle b) -> length; 3 ASCII STL -> length.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_io(kind: u32, root: u32, a: f64, b: f64) -> u32 {
    let st = k();
    if kind == 1 {
        let data = unsafe { core::mem::take(&mut BLOB) };
        return ret(guard().and_then(|_| crate::serial::read(st, &data)));
    }
    if kind == 7 {
        // STL import from the blob; a: merge tolerance (0: a face per triangle)
        let data = unsafe { core::mem::take(&mut BLOB) };
        return ret(guard().and_then(|_| crate::io::stl_read(st, &data, a)));
    }
    out_blob(guard().and_then(|_| match kind {
        0 => crate::serial::write(st, S(root)),
        4 => crate::io::glb(st, S(root), a, b),
        5 | 6 => crate::io::obj(st, S(root), a, b, kind == 6),
        _ => crate::io::stl(st, S(root), a, b, kind == 3),
    }))
}

// ------------------------------------------------------------------ milestone 8

/// Attributes: op 0 sets the name of s from the blob, 1 puts its name in the blob
/// (returns its length, NONE if unnamed), 2 sets its colour from the buffer (r g b a in
/// 0..1), 3 puts its colour in the buffer (returns 0, NONE if none); 4 returns how many faces
/// the STEP file read last had that could not be read.
#[no_mangle]
#[allow(static_mut_refs)]
pub extern "C" fn nk_attr(op: u32, s: u32) -> u32 {
    let st = k();
    match op {
        0 => {
            let data = unsafe { core::mem::take(&mut BLOB) };
            status(guard().and_then(|_| st.set_name(S(s), &data)))
        }
        1 => match st.name(S(s)) {
            Some(n) => unsafe {
                BLOB = n.to_vec();
                BLOB.len() as u32
            },
            None => NONE,
        },
        2 => {
            let c = buf_f64(4);
            status(guard().and_then(|_| st.set_color(S(s), [c[0] as f32, c[1] as f32, c[2] as f32, c[3] as f32])))
        }
        4 => unsafe { LEFT_OUT },
        _ => match st.color(S(s)) {
            Some(c) => {
                out_f64(&[c[0] as f64, c[1] as f64, c[2] as f64, c[3] as f64]);
                0
            }
            None => NONE,
        },
    }
}

/// Variable-radius fillet of one straight edge between planar faces: radius r0 at the
/// edge's start, r1 at its end; law 0 linear, 1 OCCT's evolution for Add(r1, r2, E).
#[no_mangle]
pub extern "C" fn nk_fillet_var(solid: u32, e: u32, r0: f64, r1: f64, law: u32) -> u32 {
    use crate::blend::{fillet_var, Law};
    ret(guard().and_then(|_| fillet_var(k(), S(solid), S(e), r0, r1, if law == 1 { Law::Occt } else { Law::Linear })))
}

/// Diagnostics (feature "debug" only): where the last error was made (line; file, by the
/// length of its path and a letter of it).
#[cfg(feature = "debug")]
#[no_mangle]
pub extern "C" fn nk_dbg(k: u32, _x: u32) -> u32 {
    unsafe { if k == 5 { crate::err::LOC.0 } else { crate::err::LOC.1 } }
}
