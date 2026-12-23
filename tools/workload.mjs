// Samples of every kind of work the kernel does, with what comes out of them.
// Used by tools/pool.mjs (how often does each place of the code run?) and by
// tools/outputs.mjs (do two builds give the same results, to the last bit?).
//
// works: { kind: (k, out) => ... }; `out(name, value)` gets every result: a shape's saved
// bytes, a file, a mesh, or plain numbers. A failure is a result too (its message).
import { readFileSync, readdirSync } from 'node:fs';
import { step } from '../tests/parts/parts.mjs';

const at = (p) => new URL('../' + p, import.meta.url), json = (p) => JSON.parse(readFileSync(at(p), 'utf8'));
const { PI } = Math;
const BATTERIES = ['everyday', 'freeform', 'features', 'corners', 'workflows', 'realistic'];
const SLOW = 'w18_cross_fitting_shell'; // (takes 6 s and fails: it would outweigh the rest)
/** The batteries' parts, one in `every`. */
const parts = (every) => BATTERIES.flatMap((d) => json(`tools/${d}_defs.json`)).filter((d, i) => i % every === 0 && d.name !== SLOW);
/** Random CAD-like parts, one in `every`. */
const cadParts = (every) => json('tests/parts/blends.json').filter((_, i) => i % every === 0);
const steps = (dir, limit) => readdirSync(at(dir)).filter((f) => /\.ste?p$/i.test(f)).sort()
  .map((f) => [f, readFileSync(at(dir + f))]).filter(([, d]) => d.length < limit);

/** Runs f and hands its result (or its error) to `out`. */
const attempt = (out, name, f) => { let r; try { r = f(); } catch (e) { out(name, e.message); return null; } out(name, r); return r; };
const build = (k, d) => { k.reset(); let p = null; for (const s of d.steps) p = step(k, p, s); return p; };
/** Calls f(part, name) for each part that can be built. */
const each = (k, defs, f) => { for (const d of defs) { let p; try { p = build(k, d); } catch { continue; } f(p, d.name); } };

const circle = (k, c, r, axis = [0, 0, 1], xDir = [1, 0, 0]) => {
  const v = k.vertex(c.map((q, i) => q + r * xDir[i]));
  return k.wire([k.edge(k.circle({ origin: c, axis, xDir }, r), 0, 2 * PI, v, v)]);
};
const square = (k, a, z) => k.polygon([[-a, -a, z], [a, -a, z], [a, a, z], [-a, a, z]]);
const helix = (n, turns) => Array.from({ length: n }, (_, i) => { const a = i * 2 * PI * turns / (n - 1); return [5 * Math.cos(a), 5 * Math.sin(a), 4 * a / (2 * PI)]; });

export const works = {
  import(k, out) {
    for (const dir of ['external', 'synthetic', 'regress']) for (const [f, data] of steps(`tests/models/${dir}/`, 6e5)) { k.reset(); attempt(out, f, () => k.save(k.importStep(data))); }
  },
  parts(k, out) { for (const d of parts(3)) attempt(out, d.name, () => k.save(build(k, d))); },
  blends(k, out) {
    each(k, cadParts(16), (p, name) => {
      const es = k.explore(p, 'edge');
      for (let i = 0; i < es.length; i += 12) for (const kind of ['fillet', 'chamfer']) { const m = k.mark(); attempt(out, `${name}/${i}${kind[0]}`, () => k.save(k[kind](p, [es[i]], 1))); k.rollback(m); }
      attempt(out, `${name}/variable`, () => k.save(k.filletVariable(p, es[0], 0.5, 1)));
      attempt(out, `${name}/angle`, () => k.save(k.chamferAngle(p, [es[0]], 0.7, 0.6)));
    });
  },
  mesh(k, out) {
    each(k, [...parts(8), ...cadParts(60)], (p, name) => { for (const deflection of [0.2, 0.01]) attempt(out, `${name}/${deflection}`, () => k.tessellate(p, { deflection })); });
    for (const [f, data] of steps('tests/models/external/', 2e5)) { k.reset(); attempt(out, f, () => k.tessellate(k.importStep(data), { deflection: 0.05 })); }
  },
  properties(k, out) {
    each(k, parts(4), (p, name) => {
      attempt(out, `${name}/mass`, () => k.massProperties(p)); attempt(out, `${name}/check`, () => k.check(p)); attempt(out, `${name}/euler`, () => k.euler(p));
      k.explore(p, 'face').forEach((f, i) => { attempt(out, `${name}/${i}`, () => [k.massProperties(f), k.boundingBox(f), k.faceDomain(f)]); });
    });
  },
  files(k, out) {
    each(k, parts(4), (p, name) => {
      k.setName(p, name); k.setColor(p, [0.2, 0.4, 0.6]);
      const step = attempt(out, `${name}/step`, () => k.exportStep(p)); attempt(out, `${name}/203`, () => k.exportStep(p, { schema: 'AP203' }));
      const stl = attempt(out, `${name}/stl`, () => k.exportStl(p, { deflection: 0.3 })), ascii = attempt(out, `${name}/ascii`, () => k.exportStl(p, { deflection: 0.5, ascii: true }));
      for (const [f, o] of [['exportGltf', {}], ['exportObj', {}], ['exportObj', { mtl: true }]]) attempt(out, `${name}/${f}${o.mtl ?? ''}`, () => k[f](p, { deflection: 0.3, ...o }));
      const saved = k.save(p); k.reset(); attempt(out, `${name}/load`, () => k.save(k.load(saved)));
      if (step) attempt(out, `${name}/back`, () => k.save(k.importStep(step)));
      if (stl && stl.length < 2e5) { attempt(out, `${name}/facets`, () => k.save(k.importStl(stl, { merge: false }))); attempt(out, `${name}/merged`, () => k.save(k.importStl(ascii))); }
    });
    k.reset(); attempt(out, 'no stl', () => k.importStl('not an stl')); attempt(out, 'no step', () => k.importStep('ISO-10303-21; HEADER; DATA; #1=PLANE('));
  },
  queries(k, out) {
    each(k, parts(5), (p, name) => {
      const b = k.boundingBox(p), size = b.max.map((x, i) => x - b.min[i]), point = (u, v, w) => [b.min[0] + u * size[0], b.min[1] + v * size[1], b.min[2] + w * size[2]];
      const other = k.sphere(3, { origin: point(1.4, 1.2, 0.6) }), tor = k.torus(4, 1, { origin: point(-0.5, 0.4, 0.3), axis: [1, 1, 0] });
      attempt(out, `${name}/distance`, () => [k.distance(p, other), k.distance(tor, p)]);
      for (let i = 0; i < 5; i++) { const q = point(0.13 * i, 0.5 - 0.09 * i, 0.21 * i); attempt(out, `${name}/point${i}`, () => [k.closestPoint(p, q), k.classify(p, q), k.ray(p, point(-1, 0.1 * i, 0.4), [1, 0.1, 0.05])]); }
      attempt(out, `${name}/caster`, () => k.rayCaster(p, [0, 0.1, 1]).cast(Array.from({ length: 200 }, (_, i) => point((i % 20) / 19, Math.floor(i / 20) / 9, -1))));
      const f = k.explore(p, 'face')[0]; attempt(out, `${name}/face`, () => [k.faceParam(f, point(0.5, 0.5, 0.5)), k.ancestors(p, k.explore(p, 'vertex')[0], 'face')]);
      const plane = k.translate(k.box(200, 200, 100, { origin: [-100, -100, -100], axis: [0.1, 0.2, 1] }), point(0.5, 0.5, 0.45));
      attempt(out, `${name}/section`, () => k.save(k.section(p, plane))); attempt(out, `${name}/split`, () => k.save(k.split(p, plane)));
      attempt(out, `${name}/project`, () => k.save(k.project(p, circle(k, point(0.5, 0.5, 2), 0.2 * size[0]), [0, 0, -1])));
    });
    k.reset(); // geometry alone
    const s = [k.cylinderSurface({ axis: [0, 0, 1] }, 2), k.torusSurface({ axis: [1, 0, 0] }, 4, 1), k.sphereSurface({ origin: [1, 0, 0] }, 2.5), k.coneSurface({ axis: [0, 1, 1] }, 1, 0.4), k.planeSurface({ origin: [0, 0.5, 0], axis: [1, 2, 3] })];
    for (const a of s) for (const b of s) if (a < b) attempt(out, `surfaces ${a} ${b}`, () => k.intersectSurfaces(a, b, { min: [-6, -6, -6], max: [6, 6, 6] }).map?.((c) => [c, k.curveEval(c.curve, c.range[0])]));
    const c = k.interpolateCurve(helix(30, 2)), c2 = k.circle({}, 5);
    attempt(out, 'curves', () => [k.intersectCurves(c, [0, 1], c2, [0, 6]), s.map((x) => k.intersectCurveSurface(c, [0, 1], x))]);
  },
  sketches(k, out) {
    const profile = [[0, 0], [10, 0], [10, 4], [20, 4], [20, 0], [30, 0], [30, 10], [20, 10], [20, 6], [10, 6], [10, 10], [0, 10]].map(([x, y]) => [x, y, 0]);
    for (let n = 0; n < 6; n++) {
      k.reset();
      const f = k.planarFace([k.polygon(profile.map(([x, y]) => [x * (1 + 0.1 * n), y + 0.03 * n * x, 0]))]), vs = k.explore(f, 'vertex');
      for (const d of [-1.5, -0.4, 1, 3]) for (const join of ['arc', 'intersection']) attempt(out, `${n} offset ${d} ${join}`, () => k.save(k.offset2d(f, d, { join })));
      const r = attempt(() => {}, '', () => k.fillet2d(f, vs, 0.3 + 0.1 * n)); attempt(out, `${n} fillet`, () => k.save(r)); attempt(out, `${n} rounded, offset`, () => k.save(k.offset2d(r, 0.7)));
      attempt(out, `${n} chamfer`, () => k.save(k.chamfer2d(f, vs.slice(0, 5), 0.5, 1)));
    }
    k.reset(); attempt(out, 'slot', () => k.save(k.offset2d(k.polygon([[0, 0, 0], [10, 0, 0], [15, 5, 0]], false), 2, { normal: [0, 0, 1] })));
  },
  freeform(k, out) {
    const wave = (n) => Array.from({ length: n * n }, (_, i) => { const u = Math.floor(i / n) / (n - 1), v = (i % n) / (n - 1); return [4 * u, 4 * v, u * u * v - 0.5 * v ** 3 + Math.sin(5 * u) * v]; });
    k.reset();
    attempt(out, 'interpolate', () => [k.curveEval(k.interpolateCurve(helix(80, 3)), 0.3), k.surfaceEval(k.interpolateSurface(wave(12), 12, 12), 0.3, 0.7)]);
    attempt(out, 'approximate', () => { const c = k.approximateCurve(helix(300, 3), 1e-4), s = k.approximateSurface(wave(25), 25, 25, 1e-3); return [c, k.curveEval(c.curve, 0.3), s, k.surfaceEval(s.surface, 0.3, 0.7)]; });
    const solid = (name, f) => { k.reset(); const s = attempt(() => {}, '', f); attempt(out, name, () => k.save(s)); attempt(out, name + '/check', () => [k.check(s), k.massProperties(s)]); return s; };
    solid('ruled loft', () => k.loft([square(k, 2, 0), circle(k, [0, 0, 4], 1)], { ruled: true }));
    solid('smooth loft', () => k.loft([circle(k, [0, 0, 0], 2), circle(k, [0.5, 0, 2], 1.5), circle(k, [0, 0, 5], 2.5)]));
    solid('square loft', () => k.loft([square(k, 2, 0), square(k, 1.5, 2), square(k, 2.5, 5)]));
    const bar = () => k.planarFace([circle(k, [5, 0, 0], 0.7, [0, 1, 0])]);
    const spring = () => { const c = k.interpolateCurve(helix(81, 2)), t = [0, 1]; return k.wire([k.edge(c, ...t, ...t.map((x) => k.vertex([...k.curveEval(c, x).point])))]); };
    solid('spring', () => k.sweep(bar(), spring())); solid('fixed sweep', () => k.sweep(bar(), k.wire([k.arc3(k.vertex([5, 0, 0]), [4, 3, 0], k.vertex([0, 5, 1]))]), { mode: 'fixed' }));
    solid('threaded', () => k.cut(k.cylinder(5, 7), k.sweep(bar(), spring())));
    solid('filled', () => { const p = k.loft([square(k, 2, 0), square(k, 1.5, 2), square(k, 2.5, 5)]), fs = k.explore(p, 'face'), es = k.explore(fs[1], 'edge'); return k.sew([...fs.filter((_, i) => i !== 1), k.fill(es, { tangentTo: [fs[2]] })], { tolerance: 1e-3 }); });
    solid('thick', () => k.thicken(k.fill([circle(k, [0, 0, 0], 3)], { through: [[0, 0, 1]] }), 0.3));
  },
  features(k, out) {
    each(k, parts(9), (p, name) => {
      const fs = k.explore(p, 'face'), m = k.mark();
      const op = (what, f) => { attempt(out, `${name}/${what}`, () => k.save(f())); k.rollback(m); };
      op('hollow', () => k.hollow(p, [fs[0]], 0.5)); op('grown', () => k.offset(p, 0.4)); op('sharp', () => k.offset(p, 0.3, { join: 'intersection' })); op('shrunk', () => k.offset(p, -0.3));
      op('draft', () => k.draft(p, fs.slice(1, 3), 0.05)); op('unify', () => k.unify(k.fuse(p, k.translate(p, [3, 0, 0]))));
      for (const i of [2, 5, 8]) if (fs[i]) op(`without ${i}`, () => k.removeFaces(p, [fs[i]]));
      op('line', () => k.linearPattern(p, [7, 1, 0], 3)); op('ring', () => k.circularPattern(p, [0, 0, 0], [0, 0, 1], 0.7, 3)); op('scaled', () => k.scale(k.mirror(p, [0, 0, 0], [1, 2, 0]), [1, 1, 1], 1.7));
      op('sewn', () => k.sew(fs)); op('general', () => k.generalFuse([p, k.translate(p, [2, 2, 2])]));
    });
    for (const [f, data] of steps('tests/models/damaged/', 3e5)) { k.reset(); attempt(out, f, () => k.save(k.repair(k.importStep(data)))); }
  },
};
