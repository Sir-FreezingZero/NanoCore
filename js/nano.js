// Nano Kernel JavaScript API. One small ES module, no dependencies.
//
//   import { init } from './nano.js';
//   const k = await init(fetch('nano.wasm'));   // or bytes / Response / WebAssembly.Module
//
// Handles are plain numbers. Geometry constructors return geometry ids; topology
// constructors return shape references (orientation included). Every failure throws a
// NanoError with a stable numeric `code`, its name, the offending `entity` and an
// `info` number. Full reference: docs/API.md.

const ERRORS = ['Ok', 'InvalidArg', 'InvalidHandle', 'WrongKind', 'Degenerate', 'NotClosed', 'NotManifold',
  'SelfIntersect', 'NoIntersection', 'Tolerance', 'OutOfMemory', 'Unsupported', 'NotConverged', 'Parse',
  'Topology', 'Geometry', 'Orientation', 'Internal', 'Limit'];
const KINDS = ['vertex', 'edge', 'wire', 'face', 'shell', 'solid', 'compound'];
const NONE = 0xffffffff;
const PLURAL = ['vertices', 'edges', 'wires', 'faces', 'shells', 'solids', 'compounds'];

export class NanoError extends Error {
  constructor(code, entity, info) {
    super(`${ERRORS[code] || code} (entity ${entity === NONE ? '-' : entity}, info ${info})`);
    this.name = 'NanoError';
    this.code = code;
    this.codeName = ERRORS[code];
    this.entity = entity === NONE ? null : entity;
    this.info = info;
  }
}

export async function init(source) {
  let src = await source;
  if (src instanceof Response) src = await src.arrayBuffer();
  const { instance } = src instanceof WebAssembly.Module
    ? { instance: await WebAssembly.instantiate(src, {}) }
    : await WebAssembly.instantiate(src, {});
  return new Kernel(instance.exports);
}

const frame = (f = {}) => [...(f.origin || [0, 0, 0]), ...(f.axis || [0, 0, 1]), ...(f.xDir || [0, 0, 0])];

export class Kernel {
  constructor(x) { this.x = x; }

  // ---- low level
  _err() { const x = this.x; return new NanoError(x.nk_err_code(), x.nk_err_entity() >>> 0, x.nk_err_info()); }
  _h(r) { if (r === NONE || r === -1) throw this._err(); return r >>> 0; }
  _st(r) { if (r) throw this._err(); }
  _f64(a) { const p = this.x.nk_buf(a.length * 8); new Float64Array(this.x.memory.buffer, p, a.length).set(a); return a.length; }
  _u32(a) { const p = this.x.nk_buf(a.length * 4); new Uint32Array(this.x.memory.buffer, p, a.length).set(a); return a.length; }
  _out(n, T = Uint32Array) { return Array.from(new T(this.x.memory.buffer, this.x.nk_buf(0), n)); }
  _geom(t, a) { return this._h(this.x.nk_geom(t, this._f64(a.flat(Infinity)))); }

  // ---- kernel state
  get version() { const v = this.x.nk_version(); return `${v >> 16}.${(v >> 8) & 255}.${v & 255}`; }
  reset() { this.x.nk_reset(); }
  get tolerance() { const g = this.x.nk_tol_get; return { lin: g(0), ang: g(1), par: g(2), approx: g(3) }; }
  setTolerance(t) { const c = { ...this.tolerance, ...t }; this._st(this.x.nk_tol_set(c.lin, c.ang, c.par, c.approx)); }
  memory() { const m = this.x.nk_mem; return { used: m(0), peak: m(1), footprint: m(2), cap: m(3) }; }
  resetPeak() { this.x.nk_mem(4); }
  setMemoryCap(bytes) { this.x.nk_mem_cap(bytes); }
  hash() { this.x.nk_hash(); const [lo, hi] = this._out(2); return (BigInt(hi) << 32n) | BigInt(lo); }
  mark() { return this.x.nk_mark(); }
  rollback(m) { this._st(this.x.nk_rollback(m)); }

  // ---- 3D curves
  line(o, d) { return this._geom(0, [o, d]); }
  circle(f, r) { return this._geom(1, [frame(f), r, r]); }
  ellipse(f, a, b) { return this._geom(1, [frame(f), a, b]); }
  nurbsCurve({ degree, points, weights, knots }) {
    return this._geom(2, [degree, points.length, weights ? 1 : 0, points, weights || [], knots]);
  }
  // ---- 2D curves (pcurves)
  line2(o, d) { return this._geom(20, [o, d]); }
  circle2(o, xDir, r, ccw = true) { return this._geom(21, [o, xDir, r, r, ccw ? 1 : 0]); }
  ellipse2(o, xDir, a, b, ccw = true) { return this._geom(21, [o, xDir, a, b, ccw ? 1 : 0]); }
  nurbsCurve2({ degree, points, weights, knots }) {
    return this._geom(22, [degree, points.length, weights ? 1 : 0, points, weights || [], knots]);
  }
  // ---- surfaces
  plane(f) { return this._geom(10, [frame(f)]); }
  cylinder(f, r) { return this._geom(11, [frame(f), r]); }
  cone(f, r, semiAngle) { return this._geom(12, [frame(f), r, semiAngle]); }
  sphere(f, r) { return this._geom(13, [frame(f), r]); }
  torus(f, R, r) { return this._geom(14, [frame(f), R, r]); }
  /** points: rows along u, each row nv points along v */
  nurbsSurface({ degree: [du, dv], points, weights, knotsU, knotsV }) {
    return this._geom(15, [du, dv, points.length, points[0].length, weights ? 1 : 0, points, (weights || []).flat(), knotsU, knotsV]);
  }
  extrusionSurface(curve, dir) { return this._geom(16, [curve, dir]); }
  revolutionSurface(curve, origin, axis) { return this._geom(17, [curve, origin, axis]); }
  offsetSurface(surface, d) { return this._geom(18, [surface, d]); }

  // ---- topology
  vertex(p, tol = 0) { return this._h(this.x.nk_vertex(p[0], p[1], p[2], tol)); }
  edge(curve, t0, t1, v0, v1, tol = 0) { return this._h(this.x.nk_edge(curve ?? NONE, t0, t1, v0, v1, tol)); }
  pcurve(edge, surface, c, cSeam = NONE) { this._st(this.x.nk_pcurve(edge, surface, c, cSeam)); }
  wire(edges) { return this._h(this.x.nk_make(2, this._u32(edges))); }
  face(surface, wires = [], tol = 0) { return this._h(this.x.nk_face(surface, this._u32(wires), tol)); }
  shell(faces) { return this._h(this.x.nk_make(4, this._u32(faces))); }
  solid(shells) { return this._h(this.x.nk_make(5, this._u32(shells))); }
  compound(shapes) { return this._h(this.x.nk_make(6, this._u32(shapes))); }
  reversed(s) { return this.x.nk_reversed(s) >>> 0; }

  // ---- queries
  kind(s) { return KINDS[s >>> 29]; }
  isReversed(s) { return !!(s & 0x10000000); }
  counts(s) {
    this._st(this.x.nk_counts(s));
    const c = this._out(7);
    return Object.fromEntries(PLURAL.map((k, i) => [k, c[i]]));
  }
  check(s) {
    const valid = !!this.x.nk_check(s);
    const [freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, code, entity] = this._out(8);
    return { valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs,
      first: valid ? null : { code, codeName: ERRORS[code], entity } };
  }
  euler(s) {
    this._st(this.x.nk_euler(s));
    const [v, e, f, l, sh, g] = this._out(6, Int32Array);
    return { vertices: v, edges: e, faces: f, loops: l, shells: sh, genus: g === -2147483648 ? null : g };
  }
  tag(s) { const t = this.x.nk_tag(s) >>> 0; if (t === NONE) throw new NanoError(2, s, 0); return t; }
  modified(op, tag) { return this._out(this.x.nk_hist(op, 0, tag)); }
  generated(op, tag) { return this._out(this.x.nk_hist(op, 1, tag)); }
  isDeleted(op, tag) { return !!this.x.nk_hist(op, 2, tag); }
}

export { ERRORS, KINDS, NONE };
