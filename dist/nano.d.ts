// Type declarations for the Nano Kernel JavaScript API (js/nano.js, shipped as dist/nano.js).
// Full reference with semantics: docs/API.md. Getting started: docs/GETTING_STARTED.md.

/** A point or vector [x, y, z]. */
export type Vec3 = [number, number, number] | Float64Array | number[];
/** A 2D point or vector [u, v]. */
export type Vec2 = [number, number] | Float64Array | number[];

/**
 * An oriented shape reference (vertex, edge, wire, face, shell, solid or compound).
 * The top 3 bits are the kind, bit 28 the orientation; use `kind()` and `isReversed()`.
 */
export type Shape = number;
/** A geometry id (3D curve, 2D curve or surface), as returned by the geometry constructors. */
export type GeomId = number;
/** A persistent lineage tag of a shape (`tag()`), stable across operations for history queries. */
export type Tag = number;
/** An operation id (`lastOperation`), for `modified` / `generated` / `isDeleted`. */
export type OpId = number;
/** An undo mark (`mark()`). */
export type Mark = number;

export type Kind = 'vertex' | 'edge' | 'wire' | 'face' | 'shell' | 'solid' | 'compound';

/** A local frame. Every field is optional: origin 0, axis +Z, xDir any perpendicular. */
export interface Frame {
  origin?: Vec3;
  axis?: Vec3;
  xDir?: Vec3;
}

export type ErrorName =
  | 'Ok' | 'InvalidArg' | 'InvalidHandle' | 'WrongKind' | 'Degenerate' | 'NotClosed' | 'NotManifold'
  | 'SelfIntersect' | 'NoIntersection' | 'Tolerance' | 'OutOfMemory' | 'Unsupported' | 'NotConverged'
  | 'Parse' | 'Topology' | 'Geometry' | 'Orientation' | 'Internal' | 'Limit';

/** Every kernel failure. `code` is stable (see ERRORS); `entity` the offending shape or null. */
export class NanoError extends Error {
  readonly name: 'NanoError';
  readonly code: number;
  readonly codeName: ErrorName;
  readonly entity: number | null;
  readonly info: number;
}

export const ERRORS: ErrorName[];
export const KINDS: Kind[];
/** The "no handle" value (0xffffffff). */
export const NONE: number;

/** Load the kernel: wasm bytes, a fetch() Response (or its promise), or a compiled module. */
export function init(source: BufferSource | Response | WebAssembly.Module | Promise<BufferSource | Response | WebAssembly.Module>): Promise<Kernel>;

export interface Tolerance {
  /** linear tolerance (model units) */
  lin: number;
  /** angular tolerance (radians) */
  ang: number;
  /** parametric tolerance */
  par: number;
  /** approximation tolerance for fitted curves and surfaces */
  approx: number;
}

export interface MemoryInfo { used: number; peak: number; footprint: number; cap: number }

export interface CheckReport {
  valid: boolean;
  freeEdges: number;
  nonManifoldEdges: number;
  badOrientation: number;
  openWires: number;
  badTolerance: number;
  badRefs: number;
  badVertices: number;
  badPcurves: number;
  badLoops: number;
  selfIntersections: number;
  smallEdges: number;
  insideOut: number;
  first: { code: number; codeName: ErrorName; entity: number } | null;
}

export interface Counts { vertices: number; edges: number; wires: number; faces: number; shells: number; solids: number; compounds: number }
export interface Euler { vertices: number; edges: number; faces: number; loops: number; shells: number; genus: number | null }

export interface MassProperties {
  area: number;
  volume: number;
  center: Float64Array;
  /** 3x3 inertia about the centre (OCCT convention, unit density) */
  inertia: [Float64Array, Float64Array, Float64Array];
  /** centre of the surface area */
  areaCenter: Float64Array;
}

export interface Box3 { min: Float64Array; max: Float64Array }

export interface Mesh {
  /** xyz per vertex */
  positions: Float32Array;
  /** xyz unit normal per vertex */
  normals: Float32Array;
  /** per vertex: global point id (vertices on shared edges have the same id: weld by it) */
  ids: Uint32Array;
  /** three vertex indices per triangle (counter-clockwise seen from outside) */
  indices: Uint32Array;
  /** triangle range of each face: triangles start .. start + count - 1 */
  faces: { face: Shape; start: number; count: number }[];
  /** polyline points of the edges (xyz), for drawing edges */
  edgePoints: Float32Array;
  /** point range of each edge's polyline in edgePoints (points, not floats) */
  edges: { edge: Shape; start: number; count: number }[];
}

export interface TessellateOptions {
  /** max distance between the mesh and the surface (model units), default 0.1 */
  deflection?: number;
  /** max angle between neighbouring normals (radians), default 0.5 */
  angle?: number;
}

export interface BooleanOptions {
  /** widen the tolerance for this operation only (close small gaps), default 0 */
  fuzzy?: number;
}

export interface SurfacePoint { point: Float64Array; du: Float64Array; dv: Float64Array; normal: Float64Array }
export interface CurvePoint { point: Float64Array; d1: Float64Array; d2: Float64Array }
export interface EdgeInfo {
  curve: GeomId | null; range: [number, number]; tolerance: number;
  /** null for an edge without a curve (the tip of a cone) */
  type: 'line' | 'circle' | 'ellipse' | 'spline' | null;
}
export type SurfaceType = 'plane' | 'cylinder' | 'cone' | 'sphere' | 'torus' | 'spline' | 'extrusion' | 'revolution' | 'offset';

export interface NurbsCurveDef { degree: number; points: Vec3[]; weights?: number[]; knots: number[] }
export interface NurbsCurve2Def { degree: number; points: Vec2[]; weights?: number[]; knots: number[] }
export interface NurbsSurfaceDef {
  degree: [number, number];
  /** rows along u, each with nv points along v */
  points: Vec3[][];
  weights?: number[][];
  knotsU: number[];
  knotsV: number[];
}

export interface CurveSurfaceHit { t: number; point: Float64Array; uv: Float64Array }
export interface SurfaceBranch { curve: GeomId; range: [number, number]; closed: boolean; tangent: boolean }
export interface CurveCurveHit { t1: number; t2: number; distance: number }
export interface Distance { distance: number; pointA: Float64Array; pointB: Float64Array; shapeA: Shape; shapeB: Shape }
export interface CastHit { t: number; face: Shape; uv: Float64Array; tangent: boolean }
export interface RayCaster {
  /** For each origin, the faces its ray meets with tmin <= t <= tmax (default 0, 1e300), in order of t. */
  cast(origins: Vec3[] | Float64Array, opts?: { tmin?: number; tmax?: number }): CastHit[][];
  /** The same as one array: per ray [count, (t, face, u, v, tangent)...]. */
  castFlat(origins: Vec3[] | Float64Array, opts?: { tmin?: number; tmax?: number }): Float64Array;
  /** Where (u, v) lies on face f of the shape, from the caster's set-up (fast when asked many times). */
  inFace(f: Shape, uv: Vec2): 'in' | 'out' | 'on';
}
export interface RayHit { t: number; point: Float64Array; face: Shape; uv: Float64Array; tangent: boolean }

export type Join = 'arc' | 'intersection';
export type SweepMode = 'frenet' | 'fixed' | { guide: Shape };
export type Edges = Shape | Shape[];

export class Kernel {
  // ---- kernel state
  readonly version: string;
  /** Discard every shape and geometry (and recover after a NanoError from a trap). */
  reset(): void;
  /** Free everything except `keep`, which come back as new handles (geometry, tags, names, colours kept). */
  compact(keep: Shape[]): Shape[];
  readonly tolerance: Tolerance;
  setTolerance(t: Partial<Tolerance>): void;
  memory(): MemoryInfo;
  resetPeak(): void;
  /** Limit the kernel's memory (bytes); operations past it fail with OutOfMemory. */
  setMemoryCap(bytes: number): void;
  /** Hash of the whole kernel state (determinism checks). */
  hash(): bigint;
  /** Undo point; `rollback(mark)` returns to it, `redo()` reverses the latest rollback. */
  mark(): Mark;
  rollback(mark: Mark): void;
  redo(): void;

  // ---- geometry (ids)
  line(origin: Vec3, dir: Vec3): GeomId;
  circle(frame: Frame, r: number): GeomId;
  ellipse(frame: Frame, a: number, b: number): GeomId;
  nurbsCurve(def: NurbsCurveDef): GeomId;
  line2(origin: Vec2, dir: Vec2): GeomId;
  circle2(origin: Vec2, xDir: Vec2, r: number, ccw?: boolean): GeomId;
  ellipse2(origin: Vec2, xDir: Vec2, a: number, b: number, ccw?: boolean): GeomId;
  nurbsCurve2(def: NurbsCurve2Def): GeomId;
  planeSurface(frame: Frame): GeomId;
  cylinderSurface(frame: Frame, r: number): GeomId;
  coneSurface(frame: Frame, r: number, semiAngle: number): GeomId;
  sphereSurface(frame: Frame, r: number): GeomId;
  torusSurface(frame: Frame, R: number, r: number): GeomId;
  nurbsSurface(def: NurbsSurfaceDef): GeomId;
  extrusionSurface(curve: GeomId, dir: Vec3): GeomId;
  revolutionSurface(curve: GeomId, origin: Vec3, axis: Vec3): GeomId;
  offsetSurface(surface: GeomId, d: number): GeomId;
  interpolateCurve(points: Vec3[], degree?: number): GeomId;
  approximateCurve(points: Vec3[], tol: number, degree?: number): { curve: GeomId; error: number };
  /** grid of nu x nv points, row-major (i along u) */
  interpolateSurface(points: Vec3[], nu: number, nv: number, degree?: number): GeomId;
  approximateSurface(points: Vec3[], nu: number, nv: number, tol: number, degree?: number): { surface: GeomId; error: number };

  // ---- topology
  vertex(p: Vec3, tol?: number): Shape;
  edge(curve: GeomId | null, t0: number, t1: number, v0: Shape, v1: Shape, tol?: number): Shape;
  lineEdge(v0: Shape, v1: Shape): Shape;
  arc3(v0: Shape, mid: Vec3, v1: Shape): Shape;
  pcurve(edge: Shape, surface: GeomId, c: GeomId, cSeam?: GeomId): void;
  /** a wire through the points (closed by default) */
  polygon(points: Vec3[], closed?: boolean): Shape;
  wire(edges: Shape[]): Shape;
  face(surface: GeomId, wires?: Shape[], tol?: number): Shape;
  planarFace(wires: Shape[]): Shape;
  shell(faces: Shape[]): Shape;
  solid(shells: Shape[]): Shape;
  compound(shapes: Shape[]): Shape;
  reversed(s: Shape): Shape;

  // ---- primitives and sweeps (frame optional)
  box(dx: number, dy: number, dz: number, frame?: Frame): Shape;
  cylinder(r: number, h: number, frame?: Frame): Shape;
  cone(r1: number, r2: number, h: number, frame?: Frame): Shape;
  sphere(r: number, frame?: Frame): Shape;
  torus(R: number, r: number, frame?: Frame): Shape;
  /** a planar face gives a solid; a wire or an edge a sheet (shell or face). For a face of `body`: walls that
      run along the faces beside it are made on their surfaces, so that a fuse or cut with the body is exact there */
  extrude(profile: Shape, v: Vec3, body?: Shape): Shape;
  /** an edge or wire projected onto a shape along dir: a compound of wires in order along dir (every side of the shape it meets; empty when it misses) */
  project(shape: Shape, profile: Shape, dir: Vec3): Shape;
  /** profile as for extrude; angle in radians, default a full turn; the axis lies in the profile's plane */
  revolve(profile: Shape, origin: Vec3, axis: Vec3, angle?: number): Shape;
  /** closed wires may have different numbers of edges */
  loft(wires: Shape[], options?: { ruled?: boolean; solid?: boolean }): Shape;
  /** a face goes round corners of the spine, too (round corners; 'frenet', the default) */
  sweep(profile: Shape, spine: Shape, options?: { mode?: SweepMode }): Shape;

  // ---- queries
  kind(s: Shape): Kind;
  isReversed(s: Shape): boolean;
  counts(s: Shape): Counts;
  check(s: Shape): CheckReport;
  euler(s: Shape): Euler;
  /** every distinct sub-shape of the kind */
  explore(s: Shape, kind: Kind): Shape[];
  children(s: Shape): Shape[];
  vertexPoint(v: Shape): Float64Array;
  edgeInfo(e: Shape): EdgeInfo;
  faceSurface(f: Shape): GeomId;
  faceType(f: Shape): SurfaceType;
  surfaceEval(surface: GeomId, u: number, v: number): SurfacePoint;
  curveEval(curve: GeomId, t: number): CurvePoint;
  /** exact; `body`: for a face of a body, what is worked out for it then serves the body's own properties too */
  massProperties(s: Shape, body?: Shape): MassProperties;
  boundingBox(s: Shape): Box3;
  tessellate(s: Shape, options?: TessellateOptions): Mesh;
  classify(solid: Shape, p: Vec3, tol?: number): 'in' | 'out' | 'on';
  distance(a: Shape, b: Shape): Distance;
  closestPoint(s: Shape, p: Vec3): { distance: number; point: Float64Array; shape: Shape };
  /** faces hit by origin + t * dir, nearest first */
  /** Parallel rays along `dir` against `s`, set up once; valid until the store changes, one caster at a time. */
  rayCaster(s: Shape, dir: Vec3): RayCaster;
  /** A face's parameters: uv box of its boundary, periods (0: none), the surface's own range, knot spans (0: analytic). */
  faceDomain(f: Shape): { uv: number[]; periods: number[]; range: number[]; spans: number[] };
  /** Where (u, v) lies on face f. */
  inFace(f: Shape, uv: Vec2): 'in' | 'out' | 'on';
  /** Parameters of the point of f's surface nearest p, and its distance. */
  faceParam(f: Shape, p: Vec3): { uv: Float64Array; distance: number };
  ray(s: Shape, origin: Vec3, dir: Vec3, options?: { tmax?: number }): RayHit[];
  /** sub-shapes of `kind` in `root` containing `s` (e.g. the faces of an edge) */
  ancestors(root: Shape, s: Shape, kind: Kind): Shape[];

  // ---- Booleans (inputs untouched; a solid or a compound of solids)
  fuse(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  common(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  cut(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  section(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  split(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  /** a's faces divided where b (sheets, faces, solids) crosses them; a stays one body and no part of b is kept */
  imprint(a: Shape, b: Shape | Shape[], options?: BooleanOptions): Shape;
  generalFuse(shapes: Shape[], options?: BooleanOptions): Shape;

  // ---- intersection engine
  intersectCurveSurface(curve: GeomId, range: [number, number], surface: GeomId): CurveSurfaceHit[] | 'on';
  intersectSurfaces(s1: GeomId, s2: GeomId, box: { min: Vec3; max: Vec3 }): SurfaceBranch[] | 'coincident';
  intersectCurves(c1: GeomId, r1: [number, number], c2: GeomId, r2: [number, number]): CurveCurveHit[];

  // ---- blends
  fillet(solid: Shape, edges: Edges, radius: number): Shape;
  filletVariable(solid: Shape, edge: Shape, r0: number, r1: number, options?: { law?: 'linear' | 'occt' }): Shape;
  /** d1 measured on `face` (default: the edge's first face), d2 on the other */
  chamfer(solid: Shape, edges: Edges, d1: number, d2?: number, options?: { face?: Shape }): Shape;
  chamferAngle(solid: Shape, edges: Edges, d: number, angle: number, options?: { face?: Shape }): Shape;

  // ---- offsets, shells, drafts, patterns
  offset(s: Shape, d: number, options?: { join?: Join }): Shape;
  /** walls of thickness t inside (t < 0: outside), open at openFaces (none: a closed void) */
  hollow(solid: Shape, openFaces: Shape | Shape[], t: number, options?: { join?: Join }): Shape;
  thicken(s: Shape, t: number): Shape;
  /** Offset a planar wire or face by d in its own plane (positive outward). A wire gives a
   *  wire, a face a face; a compound when the result falls apart. An open wire gives the
   *  closed outline at distance |d| around it (`normal` sets its plane if its points are
   *  collinear). */
  offset2d(s: Shape, d: number, options?: { join?: Join; normal?: Vec3 }): Shape;
  /** Round the corners of a planar wire or face at `vertices` with radius r. */
  fillet2d(s: Shape, vertices: Shape | Shape[], r: number): Shape;
  /** Bevel the corners of a planar wire or face at `vertices`: d1 back along the incoming
   *  edge, d2 (default d1) along the outgoing one. */
  chamfer2d(s: Shape, vertices: Shape | Shape[], d1: number, d2?: number): Shape;
  draft(solid: Shape, faces: Shape | Shape[], angle: number, options?: { direction?: Vec3; origin?: Vec3 }): Shape;
  unify(s: Shape): Shape;
  /** Solid `s` without `faces` (a hole, pocket, boss, fillet, chamfer...), the gap healed by extending the faces around it (defeaturing). */
  removeFaces(s: Shape, faces: Shape | Shape[]): Shape;
  linearPattern(s: Shape, step: Vec3, n: number): Shape;
  circularPattern(s: Shape, origin: Vec3, axis: Vec3, angle: number, n: number): Shape;

  // ---- transforms (new shapes)
  translate(s: Shape, v: Vec3): Shape;
  rotate(s: Shape, origin: Vec3, axis: Vec3, angle: number): Shape;
  scale(s: Shape, center: Vec3, factor: number): Shape;
  mirror(s: Shape, point: Vec3, normal: Vec3): Shape;

  // ---- healing
  /** a damaged import made into solids: faces sewn with growing tolerance up to `tolerance` until they close, then simple openings closed (a cylinder or cone between two circles on one axis, else a flat face; this can guess wrong where more than that is missing). Returns s when it is sound already, the best sewn state when nothing closes it: check() the result. */
  /** A face in a closed wire (or loose edges): flat, or on the cylinder, sphere, cone or torus the
   *  boundary lies on, else the least-bending surface; tangent to `tangentTo`, through `through`. */
  fill(boundary: Shape | Shape[], options?: { tangentTo?: Shape | Shape[]; through?: Vec3[]; tolerance?: number }): Shape;
  repair(s: Shape, options?: { tolerance?: number }): Shape;
  sew(shapes: Shape | Shape[], options?: { tolerance?: number }): Shape;
  fixWire(edges: Shape[], options?: { tolerance?: number; maxGap?: number }): Shape;

  // ---- history
  readonly lastOperation: OpId;
  tag(s: Shape): Tag;
  modified(op: OpId, tag: Tag): Tag[];
  generated(op: OpId, tag: Tag): Tag[];
  isDeleted(op: OpId, tag: Tag): boolean;
  descendants(tag: Tag): Tag[];
  parents(tag: Tag): Tag[];

  // ---- attributes
  setName(s: Shape, name: string): void;
  name(s: Shape): string | null;
  /** components in 0..1 */
  /** null: no colour any more */
  setColor(s: Shape, rgba: [number, number, number] | [number, number, number, number] | null): void;
  color(s: Shape): number[] | null;

  // ---- files
  /** native binary file (exact; same shape, same bytes) */
  save(s: Shape): Uint8Array;
  load(data: BufferSource): Shape;
  importStep(data: string | ArrayBuffer | Uint8Array): Shape;
  /** faces of the file `importStep` read last that are missing from the result: their data are faulty */
  facesLeftOut: number;
  exportStep(s: Shape, options?: { schema?: 'AP214' | 'AP203' }): string;
  /** STL file (binary or ASCII) to a solid (closed mesh) or shell; coplanar triangles merged into faces unless merge is false. */
  importStl(data: string | ArrayBuffer | Uint8Array, options?: { merge?: boolean; tolerance?: number }): Shape;
  exportStl(s: Shape, options?: { deflection?: number; angle?: number; ascii?: false }): Uint8Array;
  exportStl(s: Shape, options: { deflection?: number; angle?: number; ascii: true }): string;
  exportGltf(s: Shape, options?: { deflection?: number; angle?: number }): Uint8Array;
  exportObj(s: Shape, options?: { deflection?: number; angle?: number; mtl?: boolean }): string;
}
