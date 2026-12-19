// Nano side of tools/bench (wasm, as an app runs it): the same parts, steps and
// measurements as bench_occt.py. Usage: node bench_nano.mjs out.json defs.json...
import { readFileSync, writeFileSync } from 'node:fs';
import { init } from '../../dist/nano.js';
import { step } from '../../tests/parts/parts.mjs';
const k = await init(readFileSync(new URL('../../dist/nano.wasm', import.meta.url)));
const out = {};
const now = () => performance.now();
for (const f of process.argv.slice(3)) for (const d of JSON.parse(readFileSync(f))) {
  k.reset(); k.resetPeak();
  const r = { steps: [] };
  let p = null;
  try {
    for (const s of d.steps) { const t0 = now(); p = step(k, p, s); r.steps.push([s[0], now() - t0]); }
    const tc = now(); const ok = k.check(p).valid; r.check_ms = now() - tc;
    if (!ok) { r.error = 'invalid'; out[d.name] = r; continue; }
  } catch (e) { r.error = String(e.message).slice(0, 80); out[d.name] = r; continue; }
  let t0 = now(); r.volume = k.massProperties(p).volume; r.mass_ms = now() - t0;
  t0 = now(); const m = k.tessellate(p, { deflection: 0.1, angle: 0.5 }); r.mesh_ms = now() - t0; r.tris = m.indices.length / 3;
  // mesh fidelity: enclosed volume against the exact one; edges used once after welding
  { const P = m.positions, I = m.indices, W = m.ids; let v = 0; const use = new Map();
    for (let i = 0; i < I.length; i += 3) {
      const [a, b, c] = [I[i], I[i + 1], I[i + 2]];
      const ax = P[3*a], ay = P[3*a+1], az = P[3*a+2], bx = P[3*b], by = P[3*b+1], bz = P[3*b+2], cx = P[3*c], cy = P[3*c+1], cz = P[3*c+2];
      v += (ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx)) / 6;
      for (const [x, y] of [[W[a], W[b]], [W[b], W[c]], [W[c], W[a]]]) { const key = x < y ? x + ',' + y : y + ',' + x; use.set(key, (use.get(key) || 0) + 1); }
    }
    r.mesh_vol_err = Math.abs(v - r.volume) / Math.abs(r.volume); r.mesh_free_edges = [...use.values()].filter(n => n === 1).length; }
  const cn = k.counts(p); r.faces = cn.faces; r.edges = cn.edges;
  r.max_tol = Math.max(0, ...k.explore(p, 'edge').map(e => k.edgeInfo(e).tolerance));
  t0 = now(); const txt = k.exportStep(p); r.step_write_ms = now() - t0; r.step_bytes = Buffer.byteLength(txt);
  writeFileSync(`/tmp/kr/bench/nano_step/${d.name}.step`, txt);
  t0 = now(); const q = k.importStep(txt); r.step_read_ms = now() - t0;
  r.step_rt_vol_err = Math.abs(k.massProperties(q).volume - r.volume) / Math.abs(r.volume); r.step_rt_valid = k.check(q).valid;
  { const mi = k.memory(); r.peak = mi.peak; r.footprint = mi.footprint; }
  t0 = now(); const bin = k.save(p); r.native_bytes = bin.length; r.save_ms = now() - t0;
  t0 = now(); k.load(bin); r.load_ms = now() - t0;
  // determinism: the part built again in a fresh store saves to the same bytes (lineage
  // tags number from the store, so a rebuild in the same store shifts them by design)
  { k.reset(); let p2 = null; for (const s of d.steps) p2 = step(k, p2, s); const b2 = k.save(p2); r.deterministic = b2.length === bin.length && Buffer.compare(Buffer.from(b2), Buffer.from(bin)) === 0; }
    out[d.name] = r;
}
writeFileSync(process.argv[2], JSON.stringify(out));
