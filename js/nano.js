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
  planeSurface(f) { return this._geom(10, [frame(f)]); }
  cylinderSurface(f, r) { return this._geom(11, [frame(f), r]); }
  coneSurface(f, r, semiAngle) { return this._geom(12, [frame(f), r, semiAngle]); }
  sphereSurface(f, r) { return this._geom(13, [frame(f), r]); }
  torusSurface(f, R, r) { return this._geom(14, [frame(f), R, r]); }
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
    const [freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops, code, entity] = this._out(11);
    return { valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops,
      first: valid ? null : { code, codeName: ERRORS[code], entity } };
  }
  euler(s) {
    this._st(this.x.nk_euler(s));
    const [v, e, f, l, sh, g] = this._out(6, Int32Array);
    return { vertices: v, edges: e, faces: f, loops: l, shells: sh, genus: g === -2147483648 ? null : g };
  }
  explore(s, kind) { const n = this.x.nk_explore(s, KINDS.indexOf(kind)); if (n === NONE || n === -1) throw this._err(); return this._out(n >>> 0); }
  children(s) { const n = this.x.nk_children(s) >>> 0; if (n === NONE) throw this._err(); return this._out(n); }
  _info(s, n) { this._st(this.x.nk_info(s)); return this._out(n, Float64Array); }
  vertexPoint(v) { return this._info(v, 3); }
  edgeInfo(e) { const [c, t0, t1, tol] = this._info(e, 4); return { curve: c < 0 ? null : c, range: [t0, t1], tolerance: tol }; }
  faceSurface(f) { return this._info(f, 1)[0]; }
  surfaceEval(s, u, v) { this._st(this.x.nk_surf_eval(s, u, v)); const o = this._out(12, Float64Array); return { point: o.slice(0, 3), du: o.slice(3, 6), dv: o.slice(6, 9), normal: o.slice(9, 12) }; }
  curveEval(c, t) { this._st(this.x.nk_curve_eval(c, t)); const o = this._out(9, Float64Array); return { point: o.slice(0, 3), d1: o.slice(3, 6), d2: o.slice(6, 9) }; }

  // ---- solids and sweeps (frame optional: {origin, axis, xDir})
  _prim(t, f, p) { return this._h(this.x.nk_prim(t, this._f64([...frame(f), ...p]))); }
  box(dx, dy, dz, f) { return this._prim(0, f, [dx, dy, dz]); }
  cylinder(r, h, f) { return this._prim(1, f, [r, h]); }
  cone(r1, r2, h, f) { return this._prim(2, f, [r1, r2, h]); }
  sphere(r, f) { return this._prim(3, f, [r]); }
  torus(R, r, f) { return this._prim(4, f, [R, r]); }
  polygon(points, closed = true) { return this._h(this.x.nk_polygon(this._f64(points.flat()) / 3, closed ? 1 : 0)); }
  lineEdge(v0, v1) { return this._h(this.x.nk_line_edge(v0, v1)); }
  arc3(v0, mid, v1) { return this._h(this.x.nk_arc3(v0, mid[0], mid[1], mid[2], v1)); }
  planarFace(wires) { return this._h(this.x.nk_planar_face(this._u32(wires))); }
  extrude(face, v) { return this._h(this.x.nk_extrude(face, v[0], v[1], v[2])); }
  revolve(face, origin, axis, angle = 2 * Math.PI) { return this._h(this.x.nk_revolve(face, ...origin, ...axis, angle)); }

  // ---- properties and display
  massProperties(s) {
    this._st(this.x.nk_mass(s));
    const o = this._out(17, Float64Array);
    return { area: o[0], volume: o[1], center: o.slice(2, 5), inertia: [o.slice(5, 8), o.slice(8, 11), o.slice(11, 14)], areaCenter: o.slice(14, 17) };
  }
  boundingBox(s) { this._st(this.x.nk_bbox(s)); const o = this._out(6, Float64Array); return { min: o.slice(0, 3), max: o.slice(3, 6) }; }
  /** Triangle mesh for display; deflection = max chord distance, angle in radians. */
  tessellate(s, { deflection = 0.1, angle = 0.5 } = {}) {
    const x = this.x;
    this._h(x.nk_mesh(s, deflection, angle));
    const arr = (i, T) => new T(x.memory.buffer, x.nk_mesh_ptr(i), x.nk_mesh_len(i)).slice();
    const f = arr(4, Uint32Array), e = arr(6, Uint32Array);
    const m = {
      positions: arr(0, Float32Array), normals: arr(1, Float32Array), ids: arr(2, Uint32Array), indices: arr(3, Uint32Array),
      faces: Array.from({ length: f.length / 3 }, (_, i) => ({ face: f[3 * i], start: f[3 * i + 1], count: f[3 * i + 2] })),
      edgePoints: arr(5, Float32Array),
      edges: Array.from({ length: e.length / 3 }, (_, i) => ({ edge: e[3 * i], start: e[3 * i + 1], count: e[3 * i + 2] })),
    };
    x.nk_mesh_free();
    return m;
  }

  // ---- STEP (AP203 / AP214)
  /** Import a STEP file (string, ArrayBuffer or Uint8Array); returns the root shape. */
  importStep(data) {
    const b = typeof data === 'string' ? new TextEncoder().encode(data) : new Uint8Array(data);
    const p = this.x.nk_blob(b.length);
    new Uint8Array(this.x.memory.buffer, p, b.length).set(b);
    return this._h(this.x.nk_step_read());
  }
  /** Export a shape as STEP text; schema 'AP214' (default) or 'AP203'. */
  exportStep(s, { schema = 'AP214' } = {}) {
    const n = this._h(this.x.nk_step_write(s, schema === 'AP203' ? 1 : 0));
    const b = new Uint8Array(this.x.memory.buffer, this.x.nk_blob_ptr(), n).slice();
    this.x.nk_blob(0);
    return new TextDecoder().decode(b);
  }

  tag(s) { const t = this.x.nk_tag(s) >>> 0; if (t === NONE) throw new NanoError(2, s, 0); return t; }
  modified(op, tag) { return this._out(this.x.nk_hist(op, 0, tag)); }
  generated(op, tag) { return this._out(this.x.nk_hist(op, 1, tag)); }
  isDeleted(op, tag) { return !!this.x.nk_hist(op, 2, tag); }
}

export { ERRORS, KINDS, NONE };
