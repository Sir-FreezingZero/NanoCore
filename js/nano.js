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
const CURVES = ['line', 'circle', 'ellipse', 'spline'];
const SURFACES = ['plane', 'cylinder', 'cone', 'sphere', 'torus', 'spline', 'extrusion', 'revolution', 'offset'];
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
  constructor(raw) {
    // every export behind a guard: a trap (the module stopped inside a call: memory ran
    // out mid-operation, or a kernel bug) leaves its state unknown, so it raises a
    // NanoError and every later call does too, until reset()
    const x = { memory: raw.memory };
    for (const [n, f] of Object.entries(raw)) {
      if (typeof f !== 'function') continue;
      x[n] = (...a) => {
        if (this.stopped && n !== 'nk_reset') throw this._stop();
        try { return f(...a); } catch (e) {
          if (!(e instanceof WebAssembly.RuntimeError)) throw e;
          this.stopped = raw.nk_mem(2) > 0.5 * raw.nk_mem(3) ? 10 : 17;
          throw this._stop();
        }
      };
    }
    this.x = x;
    this.stopped = 0;
    this._caster = 0;
  }
  _stop() { const e = new NanoError(this.stopped, NONE, 0); e.message += ': the kernel stopped inside a call; call reset() (or compact() beforehand to keep memory low)'; return e; }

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
  reset() { this.x.nk_reset(); this.stopped = 0; this._caster++; }
  /** Frees everything except the given shapes, which come back as new handles (same
   * geometry, tolerances, lineage tags, names and colours); keeps the tolerance model. */
  compact(keep) {
    const t = this.tolerance, blobs = keep.map((s) => this.save(s));
    this.reset();
    this.setTolerance(t);
    return blobs.map((b) => this.load(b));
  }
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
    const [freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops, code, entity, selfIntersections, smallEdges, insideOut] = this._out(14);
    return { valid, freeEdges, nonManifoldEdges, badOrientation, openWires, badTolerance, badRefs, badVertices, badPcurves, badLoops, selfIntersections, smallEdges, insideOut,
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
  edgeInfo(e) { const [c, t0, t1, tol, kind] = this._info(e, 5); return { curve: c < 0 ? null : c, range: [t0, t1], tolerance: tol, type: c < 0 ? null : CURVES[kind] }; }
  faceSurface(f) { return this._info(f, 1)[0]; }
  faceType(f) { return SURFACES[this._info(f, 3)[2]]; }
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
  extrude(face, v, body = NONE) { return this._h(this.x.nk_extrude(face, v[0], v[1], v[2], body)); }
  project(shape, profile, dir) { return this._h(this.x.nk_project(shape, profile, ...dir)); }
  revolve(face, origin, axis, angle = 2 * Math.PI) { return this._h(this.x.nk_revolve(face, ...origin, ...axis, angle)); }

  // ---- properties and display
  massProperties(s, body = s) {
    this._st(this.x.nk_mass(s, body));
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

  // ---- Booleans (non-destructive: inputs are untouched, a new shape is returned)
  _bool(op, args, fuzzy = 0) { return this._h(this.x.nk_bool(op, this._u32(args), fuzzy)); }
  /** Union of object and tool(s). */
  fuse(a, b, { fuzzy = 0 } = {}) { return this._bool(0, [a, ...[b].flat()], fuzzy); }
  /** Intersection (common volume). */
  common(a, b, { fuzzy = 0 } = {}) { return this._bool(1, [a, ...[b].flat()], fuzzy); }
  /** Subtract tool(s) from the object. */
  cut(a, b, { fuzzy = 0 } = {}) { return this._bool(2, [a, ...[b].flat()], fuzzy); }
  /** Section edges (compound) where the shapes' boundaries meet. */
  section(a, b, { fuzzy = 0 } = {}) { return this._bool(3, [a, ...[b].flat()], fuzzy); }
  /** Split the object by the tool(s): compound of the pieces (sharing their cut faces). */
  split(a, b, { fuzzy = 0 } = {}) { return this._bool(4, [a, ...[b].flat()], fuzzy); }
  /** General fuse: every piece of every argument, as a compound sharing faces. */
  imprint(a, b, { fuzzy = 0 } = {}) { return this._bool(7, [a, ...[b].flat()], fuzzy); }
  generalFuse(args, { fuzzy = 0 } = {}) { return this._bool(5, args, fuzzy); }
  /** Point in solid: 'in', 'out' or 'on' (within tol of the boundary). */
  classify(s, p, tol = 0) { return ['out', 'in', 'on'][this._h(this.x.nk_classify(s, p[0], p[1], p[2], tol))]; }
  /** id of the latest operation (for history queries). */
  get lastOperation() { return this.x.nk_hist(0, 3, 0) >>> 0; }

  // ---- intersection engine
  /** Curve/surface hits: [{t, point, uv}], or 'on' if the curve lies on the surface. */
  intersectCurveSurface(c, [t0, t1], s) {
    const n = this._h(this.x.nk_isect_cs(c, t0, t1, s));
    if (n === NONE - 1) return 'on';
    const o = this._out(6 * n, Float64Array);
    return Array.from({ length: n }, (_, i) => ({ t: o[6 * i], point: o.slice(6 * i + 1, 6 * i + 4), uv: o.slice(6 * i + 4, 6 * i + 6) }));
  }
  /** Surface/surface branches within a box: [{curve, range, closed, tangent}] or 'coincident'. */
  intersectSurfaces(s1, s2, { min, max }) {
    this._f64([...min, ...max]);
    const n = this._h(this.x.nk_isect_ss(s1, s2));
    if (n === NONE - 1) return 'coincident';
    const o = this._out(5 * n, Float64Array);
    return Array.from({ length: n }, (_, i) => ({ curve: o[5 * i], range: [o[5 * i + 1], o[5 * i + 2]], closed: !!o[5 * i + 3], tangent: !!o[5 * i + 4] }));
  }
  /** Curve/curve closest meetings within tolerance: [{t1, t2, distance}]. */
  intersectCurves(c1, [a0, a1], c2, [b0, b1]) {
    const n = this.x.nk_isect_cc(c1, a0, a1, c2, b0, b1) >>> 0;
    if (n === NONE) throw this._err();
    const o = this._out(3 * n, Float64Array);
    return Array.from({ length: n }, (_, i) => ({ t1: o[3 * i], t2: o[3 * i + 1], distance: o[3 * i + 2] }));
  }

  // ---- fillets, chamfers (new solid; edges are those of the solid)
  /** Constant-radius fillet of `edges` (one edge or an array). */
  fillet(solid, edges, radius) { return this._h(this.x.nk_fillet(solid, this._u32([edges].flat()), radius)); }
  /** Variable-radius fillet of one straight edge between planar faces: r0 at the edge's
   *  start, r1 at its end; law 'linear' or 'occt' (OCCT's evolution for Add(r1, r2, E)). */
  filletVariable(solid, edge, r0, r1, { law = 'linear' } = {}) { return this._h(this.x.nk_fillet_var(solid, edge, r0, r1, law === 'occt' ? 1 : 0)); }
  /** Chamfer with distance d1 (on `face`, default the edge's first face) and d2 (default d1). */
  chamfer(solid, edges, d1, d2 = d1, { face = NONE } = {}) { return this._h(this.x.nk_chamfer(solid, this._u32([edges].flat()), d1, d2, 0, face)); }
  /** Chamfer with distance d on `face` and angle (radians) to it. */
  chamferAngle(solid, edges, d, angle, { face = NONE } = {}) { return this._h(this.x.nk_chamfer(solid, this._u32([edges].flat()), d, angle, 1, face)); }

  // ---- transforms (new shape; history: every sub-shape Modified into its image)
  _xf(s, kind, p) { this._f64(p); return this._h(this.x.nk_xform(s, kind)); }
  translate(s, v) { return this._xf(s, 0, [...v, 0, 0, 0, 0]); }
  rotate(s, origin, axis, angle) { return this._xf(s, 1, [...origin, ...axis, angle]); }
  scale(s, center, factor) { return this._xf(s, 2, [...center, factor, 0, 0, 0]); }
  mirror(s, point, normal) { return this._xf(s, 3, [...point, ...normal, 0]); }

  // ---- healing
  repair(s, { tolerance = 0.02 } = {}) { return this._off(6, s, 0, tolerance, 'arc'); }
  /** A face in a closed wire (or loose edges): flat, or on the cylinder, sphere, cone or torus
   *  the boundary lies on, else the least-bending surface; tangent to the faces `tangentTo`,
   *  through the points `through`. */
  fill(boundary, { tangentTo = [], through = [], tolerance = 1e-4 } = {}) {
    const b = [boundary].flat(), t = [tangentTo].flat(), q = through.flat();
    const p = this.x.nk_buf(8 * q.length + 4 * (b.length + t.length));
    new Float64Array(this.x.memory.buffer, p, q.length).set(q);
    new Uint32Array(this.x.memory.buffer, p + 8 * q.length, b.length + t.length).set([...b, ...t]);
    return this._h(this.x.nk_fill(b.length, t.length, q.length / 3, tolerance));
  }
  /** Sew the faces of `shapes` within `tolerance`: a solid if they close, else shell(s). */
  sew(shapes, { tolerance = 1e-6 } = {}) { return this._h(this.x.nk_sew(this._u32([shapes].flat()), tolerance)); }
  /** Chain loose edges into a closed wire, merging gaps <= tolerance, bridging gaps <= maxGap. */
  fixWire(edges, { tolerance = 1e-6, maxGap = 0 } = {}) { return this._h(this.x.nk_fix_wire(this._u32(edges), tolerance, maxGap)); }

  // ---- fitting (geometry ids; approximation functions also return the max error)
  /** B-spline curve through points (chord-length parameters on [0, 1]). */
  interpolateCurve(points, degree = 3) { return this._geom(30, [degree, points]); }
  /** Smallest least-squares B-spline within tol of the points: {curve, error}. */
  approximateCurve(points, tol, degree = 3) { const curve = this._geom(31, [degree, tol, points]); return { curve, error: this._out(1, Float64Array)[0] }; }
  /** B-spline surface through a grid of nu x nv points (row-major, i along u). */
  interpolateSurface(points, nu, nv, degree = 3) { return this._geom(32, [degree, nu, nv, points]); }
  /** Least-squares surface within tol of the grid: {surface, error}. */
  approximateSurface(points, nu, nv, tol, degree = 3) { const surface = this._geom(33, [degree, tol, nu, nv, points]); return { surface, error: this._out(1, Float64Array)[0] }; }

  // ---- lofts, sweeps, offsets, drafts, patterns (new shapes)
  /** Loft through section wires: {ruled, solid} (solid needs closed planar end sections). */
  loft(wires, { ruled = false, solid = true } = {}) { return this._h(this.x.nk_loft(this._u32(wires), (ruled ? 1 : 0) | (solid ? 2 : 0))); }
  /** Sweep a profile (face -> solid, wire -> shell) along a spine wire or edge.
   *  mode 'frenet' (default), 'fixed', or {guide: curveShape} (scaled and turned to follow it). */
  sweep(profile, spine, { mode = 'frenet' } = {}) {
    const g = typeof mode === 'object' ? mode.guide : NONE;
    return this._h(this.x.nk_sweep(profile, spine, g !== NONE ? 2 : mode === 'fixed' ? 0 : 1, g));
  }
  _off(kind, s, n, d, join) { return this._h(this.x.nk_offset(kind, s, n, d, join === 'intersection' ? 1 : 0)); }
  /** Offset a solid or shell by d (positive outward); join 'arc' (rolling ball) or 'intersection'. */
  offset(s, d, { join = 'arc' } = {}) { return this._off(0, s, 0, d, join); }
  /** Hollow solid with walls of thickness t (inside; negative: outside), open at `openFaces`. */
  hollow(solid, openFaces, t, { join = 'arc' } = {}) { return this._off(1, solid, this._u32([openFaces].flat()), t, join); }
  /** Solid from a face or smooth open shell thickened by t along its normal (negative: other side). */
  thicken(s, t) { return this._off(2, s, 0, t, 'arc'); }
  /** Offset a planar wire or face by d in its own plane (positive outward); an open wire gives the closed outline around it (its plane from `normal` if its points are collinear). */
  offset2d(s, d, { join = 'arc', normal } = {}) { const n = normal ? (this._f64(normal), 1) : 0; return this._h(this.x.nk_sketch(0, s, n, d, 0, join === 'intersection' ? 1 : 0)); }
  /** Round the corners of a planar wire or face at `vertices` with radius r. */
  fillet2d(s, vertices, r) { return this._h(this.x.nk_sketch(1, s, this._u32([vertices].flat()), r, 0, 0)); }
  /** Bevel the corners of a planar wire or face at `vertices`: d1 back along the incoming edge, d2 (default d1) along the outgoing one. */
  chamfer2d(s, vertices, d1, d2 = d1) { return this._h(this.x.nk_sketch(2, s, this._u32([vertices].flat()), d1, d2, 0)); }
  /** Draft `faces` by angle (radians) about the neutral plane through `origin` normal to the pull `direction`. */
  draft(solid, faces, angle, { direction = [0, 0, 1], origin = [0, 0, 0] } = {}) {
    const f = [faces].flat();
    const p = this.x.nk_buf(48 + 4 * f.length);
    new Float64Array(this.x.memory.buffer, p, 6).set([...direction, ...origin]);
    new Uint32Array(this.x.memory.buffer, p + 48, f.length).set(f);
    return this._h(this.x.nk_offset(3, solid, f.length, angle, 0));
  }
  /** Merge faces lying on one surface into single faces. */
  unify(s) { return this._off(4, s, 0, 0, 'arc'); }
  /** Solid `s` without `faces` (a hole, pocket, boss, fillet, chamfer...), the gap healed
   * by extending the faces around it. */
  removeFaces(s, faces) { return this._off(5, s, this._u32([faces].flat()), 0, 'arc'); }
  /** n copies translated by multiples of `step`, fused. */
  linearPattern(s, step, n) { this._f64([...step, 0, 0, 0, 0]); return this._h(this.x.nk_pattern(s, 0, n)); }
  /** n copies rotated by multiples of `angle` about the axis through `origin`, fused. */
  circularPattern(s, origin, axis, angle, n) { this._f64([...origin, ...axis, angle]); return this._h(this.x.nk_pattern(s, 1, n)); }

  // ---- queries
  _near(st) { this._st(st); const o = this._out(9, Float64Array); return { distance: o[0], pointA: o.slice(1, 4), pointB: o.slice(4, 7), shapeA: o[7] >>> 0, shapeB: o[8] >>> 0 }; }
  /** Minimum distance between two shapes: {distance, pointA, pointB, shapeA, shapeB} (sub-shapes where the points lie). */
  distance(a, b) { return this._near(this.x.nk_query(0, a, b)); }
  /** Closest point of a shape to p: {distance, point, shape}. */
  closestPoint(s, p) { this._f64(p); const n = this._near(this.x.nk_query(1, s, 0)); return { distance: n.distance, point: n.pointA, shape: n.shapeA }; }
  /** Faces hit by the ray origin + t dir (0 <= t <= tmax), nearest first: [{t, point, face, uv, tangent}]. */
  ray(s, origin, dir, { tmax = 1e12 } = {}) {
    this._f64([...origin, ...dir, tmax]);
    const n = this._h(this.x.nk_query(2, s, 0));
    const o = this._out(8 * n, Float64Array);
    return Array.from({ length: n }, (_, i) => ({ t: o[8 * i], point: o.slice(8 * i + 1, 8 * i + 4), face: o[8 * i + 4] >>> 0, uv: o.slice(8 * i + 5, 8 * i + 7), tangent: !!o[8 * i + 7] }));
  }
  /** A caster of parallel rays along `dir` against shape `s`, set up once (valid until the
   * shape's store changes; one caster at a time: making another retires this one).
   * cast(origins, {tmin, tmax}): for each origin (Vec3[] or flat Float64Array) the faces
   * its ray meets with tmin <= t <= tmax, in order: [{t, face, uv, tangent}]. castFlat
   * returns the same as one Float64Array: per ray [count, (t, face, u, v, tangent)...]. */
  rayCaster(s, dir) {
    this._f64([...dir]);
    this._st(this.x.nk_query(4, s, 0));
    const id = ++this._caster, k = this;
    const flat = (origins, { tmin = 0, tmax = 1e300 } = {}) => {
      if (k._caster !== id) throw new NanoError(1, NONE, 0); // retired by a newer caster or reset()
      const o = origins instanceof Float64Array ? origins : Float64Array.from(origins.flat());
      const b = new Float64Array(3 + o.length); b.set([o.length / 3, tmin, tmax]); b.set(o, 3);
      k._f64(b);
      const n = k._h(k.x.nk_query(5, id, 0));
      return new Float64Array(k.x.memory.buffer, k.x.nk_buf(0), n).slice();
    };
    return {
      castFlat: flat,
      /** Where (u, v) lies on face f of the shape ('in', 'out', 'on'), from the caster's
       * set-up (much faster than kernel.inFace when asked many times). */
      inFace(f, uv) {
        if (k._caster !== id) throw new NanoError(1, NONE, 0);
        k._f64([uv[0], uv[1]]);
        return ['out', 'in', 'on'][k._h(k.x.nk_query(9, f, 0))];
      },
      cast(origins, opts) {
        const o = flat(origins, opts), out = [];
        for (let i = 0; i < o.length; ) {
          const m = o[i++], hs = [];
          for (let j = 0; j < m; j++, i += 5) hs.push({ t: o[i], face: o[i + 1] >>> 0, uv: o.slice(i + 2, i + 4), tangent: !!o[i + 4] });
          out.push(hs);
        }
        return out;
      },
    };
  }
  /** A face's parameters: uv box of its boundary, periods (0: none), the surface's own
   * range, and knot spans (0 on analytic surfaces). */
  faceDomain(f) {
    this._h(this.x.nk_query(6, f, 0));
    const o = this._out(12, Float64Array);
    return { uv: o.slice(0, 4), periods: o.slice(4, 6), range: o.slice(6, 10), spans: o.slice(10, 12) };
  }
  /** Where (u, v) lies on face f: 'in', 'out' or 'on' its boundary. */
  inFace(f, uv) { this._f64([uv[0], uv[1]]); return ['out', 'in', 'on'][this._h(this.x.nk_query(7, f, 0))]; }
  /** Parameters (u, v) of the point of f's surface nearest p, and its distance. */
  faceParam(f, p) { this._f64([...p]); this._h(this.x.nk_query(8, f, 0)); const o = this._out(3, Float64Array); return { uv: Float64Array.from(o.slice(0, 2)), distance: o[2] }; }
  /** Sub-shapes of `kind` of `root` containing `s` (faces of an edge, edges of a vertex, ...). */
  ancestors(root, s, kind) { this._u32([KINDS.indexOf(kind)]); return this._out(this._h(this.x.nk_query(3, root, s))); }
  /** Tags descending from `tag` through all later operations. */
  descendants(tag) { return this._out(this.x.nk_hist(0, 4, tag)); }
  /** Direct ancestor tags of `tag`. */
  parents(tag) { return this._out(this.x.nk_hist(0, 5, tag)); }
  /** Redo the latest rollback (only while nothing else has changed). */
  redo() { this._st(this.x.nk_redo()); }

  // ---- native files and STL
  _blob(n) { const b = new Uint8Array(this.x.memory.buffer, this.x.nk_blob_ptr(), this._h(n)).slice(); this.x.nk_blob(0); return b; }
  /** Native binary file of a shape (exact geometry, tolerances, lineage tags). */
  save(s) { return this._blob(this.x.nk_io(0, s, 0, 0)); }
  /** Read a native file; returns the root shape. */
  _in(b) { const p = this.x.nk_blob(b.length); if (!p && b.length) throw this._err(); new Uint8Array(this.x.memory.buffer, p, b.length).set(b); }
  load(data) { this._in(new Uint8Array(data)); return this._h(this.x.nk_io(1, 0, 0, 0)); }
  /** Shape from an STL file (binary or ASCII): a solid when the mesh is closed, else a
   *  shell. merge (default true) joins neighbouring triangles lying in one plane (within
   *  tolerance; by default 1e-6 of the model's size) into one face; false keeps a face per
   *  triangle. */
  importStl(data, { merge = true, tolerance } = {}) {
    this._in(typeof data === 'string' ? new TextEncoder().encode(data) : new Uint8Array(data));
    return this._h(this.x.nk_io(7, 0, merge ? (tolerance ?? -1) : 0, 0));
  }
  /** STL of a shape: binary (Uint8Array) or ASCII (string). */
  exportStl(s, { deflection = 0.01, angle = 0.3, ascii = false } = {}) {
    const b = this._blob(this.x.nk_io(ascii ? 3 : 2, s, deflection, angle));
    return ascii ? new TextDecoder().decode(b) : b;
  }

  /** glTF 2.0 binary (.glb) of a shape: one mesh, a material per face colour, the root's name. */
  exportGltf(s, { deflection = 0.01, angle = 0.3 } = {}) { return this._blob(this.x.nk_io(4, s, deflection, angle)); }
  /** Wavefront OBJ text (groups per colour, `mtllib nano.mtl`); {mtl: true} gives that MTL file. */
  exportObj(s, { deflection = 0.01, angle = 0.3, mtl = false } = {}) { return new TextDecoder().decode(this._blob(this.x.nk_io(mtl ? 6 : 5, s, deflection, angle))); }

  // ---- attributes (names and colours; kept by transforms, STEP, native files, glTF/OBJ)
  /** Name a shape (product / part name in STEP). */
  setName(s, name) { this._in(new TextEncoder().encode(name)); this._st(this.x.nk_attr(0, s)); }
  /** A shape's name, or null. */
  name(s) { const n = this.x.nk_attr(1, s) >>> 0; return n === NONE ? null : new TextDecoder().decode(this._blob(n)); }
  /** Colour a shape: [r, g, b] or [r, g, b, a], components in 0..1. */
  setColor(s, rgba) { const [r, g, b, a = 1] = rgba ?? [NaN, NaN, NaN, NaN]; this._f64([r, g, b, a]); this._st(this.x.nk_attr(2, s)); }
  /** A shape's colour [r, g, b, a], or null. */
  color(s) { return (this.x.nk_attr(3, s) >>> 0) === NONE ? null : this._out(4, Float64Array); }

  // ---- STEP (AP203 / AP214)
  /**
   * Import a STEP file (string, ArrayBuffer or Uint8Array); returns the root shape. Faces
   * whose data are faulty are left out: `facesLeftOut` says how many (the solids they belong
   * to are open there, and `check` says so). Faces are joined where they meet (loose faces that
   * close make solids); a missing face is never made up: that is `repair`.
   */
  importStep(data) {
    this._in(typeof data === 'string' ? new TextEncoder().encode(data) : new Uint8Array(data));
    const s = this._h(this.x.nk_step_read());
    this.facesLeftOut = this.x.nk_attr(4, 0);
    return s;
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
