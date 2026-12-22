// Last step of the build, after wasm-opt: two rewrites it does not do, both exact.
// 1. Constants used often become immutable globals: `global.get` takes 2 bytes where
//    `f64.const` takes 9 (and wide integer constants 4 to 11).
// 2. A struct copied field by field (get dst, get src, load, store, again at the next
//    offsets) becomes a call of a function doing the same loads and stores in that order.
// Functions are then numbered by how often they are called (short indices for the most).
// usage: node tools/pool.mjs in.wasm out.wasm [--no-copies] [--no-constants]
import { readFileSync, writeFileSync } from 'node:fs';
const [, , IN, OUT, ...opts] = process.argv;
const b = readFileSync(IN);
let p = 0;
const uleb = () => { let r = 0, m = 1, x; do { x = b[p++]; r += (x & 127) * m; m *= 128; } while (x & 128); return r; };
const skip = () => { while (b[p++] & 128); };
const enc = (n) => { const o = []; do { let x = n % 128; n = Math.floor(n / 128); if (n) x |= 128; o.push(x); } while (n); return o; };
const senc = (n) => { const o = []; for (;;) { const x = n & 127; n >>= 7; if ((n === 0 && !(x & 64)) || (n === -1 && x & 64)) { o.push(x); return o; } o.push(x | 128); } };
const sect = [];
p = 8;
while (p < b.length) { const id = b[p++], n = uleb(); sect.push({ id, at: p, end: p + n }); p += n; }
const get = (id) => sect.find((s) => s.id === id);
const at = (id) => { const s = get(id); p = s ? s.at : 0; return s ? uleb() : 0; };

// ---- decode the code: each instruction as {o: opcode, a: argument (index), s: start, e: end}
if (get(2) && at(2)) throw new Error('imports: not handled');
const locals = [], code = [];
for (let n = at(10); n--;) {
  const end = uleb() + p, q = p;
  for (let k = uleb(); k--;) { skip(); p++; }
  locals.push(b.subarray(q, p));
  const L = [];
  while (p < end) {
    const s = p, o = b[p++]; let a = 0;
    if (o === 2 || o === 3 || o === 4) skip();
    else if ((o >= 0x20 && o <= 0x24) || o === 0x0c || o === 0x0d || o === 0x10 || o === 0xd2) a = uleb();
    else if (o === 0x0e) for (let k = uleb() + 1; k--;) skip();
    else if (o === 0x11) { skip(); skip(); } else if (o >= 0x28 && o <= 0x3e) { skip(); a = uleb(); } else if (o === 0x3f || o === 0x40) p++;
    else if (o === 0x41 || o === 0x42) skip();
    else if (o === 0x43) p += 4;
    else if (o === 0x44) p += 8;
    else if (o === 0xfc) { const k = uleb(); if (k === 8 || k === 10) { skip(); skip(); } else if (k === 9 || k === 11) skip(); else if (k > 7) throw new Error('opcode fc ' + k); } else if (o === 0x1c || o === 0xd0 || (o > 0xc4 && o !== 0xfc) || (o > 0x11 && o < 0x1a)) throw new Error('opcode ' + o.toString(16));
    L.push({ o, a, s, e: p });
  }
  code.push(L);
}
const bytes = (i) => i.b ?? b.subarray(i.s, i.e);

// ---- copies
const added = []; // {key, body}
if (!opts.includes('--no-copies')) {
  const W = { '41,55': 8, '43,57': 8, '40,54': 4 }; // (load, store) -> width
  const width = (L, i) => (L[i]?.o === 0x20 && L[i + 1]?.o === 0x20 && L[i + 2] && L[i + 3] ? W[`${L[i + 2].o},${L[i + 3].o}`] : 0);
  const cost = (off) => (off ? 2 + senc(off).length : 0);
  const found = new Map(); // widths -> [{f, i, n, gain}]
  code.forEach((L, f) => {
    for (let i = 0; i < L.length; i++) {
      let w = width(L, i); if (!w) continue;
      const [d, s] = [L[i].a, L[i + 1].a], [o1, o2] = [L[i + 2].a, L[i + 3].a];
      let k = i, n = 0; const ws = [];
      while (w && L[k].a === d && L[k + 1].a === s && L[k + 2].a === o1 + n && L[k + 3].a === o2 + n) { ws.push(w); n += w; k += 4; w = width(L, k); }
      if (ws.length > 1) {
        let was = 0; for (let j = i; j < k; j++) was += L[j].e - L[j].s;
        const gain = was - 7 - cost(o1) - cost(o2), key = ws.join();
        if (gain > 0) { if (!found.has(key)) found.set(key, []); found.get(key).push({ L, i, k, gain }); }
      }
      i = k - 1;
    }
  });
  for (const [key, uses] of found) {
    const ws = key.split(',').map(Number), body = [0]; let off = 0;
    for (const w of ws) { body.push(0x20, 0, 0x20, 1, w === 8 ? 0x29 : 0x28, 0, ...enc(off), w === 8 ? 0x37 : 0x36, 0, ...enc(off)); off += w; }
    body.push(0x0b);
    if (uses.reduce((t, u) => t + u.gain, 0) <= body.length + 4) continue;
    const a = code.length + added.length;
    added.push(body);
    const add = (off) => (off ? [{ b: [0x41, ...senc(off)] }, { b: [0x6a] }] : []);
    for (const u of uses) u.to = [u.L[u.i], ...add(u.L[u.i + 3].a), u.L[u.i + 1], ...add(u.L[u.i + 2].a), { o: 0x10, a }];
  }
  const by = new Map();
  for (const uses of found.values()) for (const u of uses) if (u.to) { if (!by.has(u.L)) by.set(u.L, []); by.get(u.L).push(u); }
  for (const [L, us] of by) for (const u of us.sort((x, y) => y.i - x.i)) L.splice(u.i, u.k - u.i, ...u.to);
}

// ---- constants
const globals = []; const G = at(6);
if (!opts.includes('--no-constants')) {
  const n = new Map();
  for (const L of code) for (const i of L) if (i.o >= 0x41 && i.o <= 0x44 && i.e - i.s > 3) { const k = Buffer.from(bytes(i)).toString('hex'); n.set(k, (n.get(k) || 0) + 1); }
  const slot = new Map();
  for (const [k, c] of [...n].sort((x, y) => (y[0].length / 2 - 2) * y[1] - (x[0].length / 2 - 2) * x[1])) {
    const l = k.length / 2, idx = G + globals.length;
    if ((l - 1 - enc(idx).length) * c <= l + 3) continue;
    slot.set(k, idx); globals.push([{ 41: 0x7f, 42: 0x7e, 43: 0x7d, 44: 0x7c }[k.slice(0, 2)], 0, ...Buffer.from(k, 'hex'), 0x0b]);
  }
  for (const L of code) for (const i of L) if (i.o >= 0x41 && i.o <= 0x44) { const g = slot.get(Buffer.from(bytes(i)).toString('hex')); if (g !== undefined) i.b = [0x23, ...enc(g)]; }
}

// ---- function numbers by use
const F = code.length + added.length, calls = new Array(F).fill(0);
for (const L of code) for (const i of L) if (i.o === 0x10) calls[i.a]++;
const order = calls.map((_, i) => i).sort((x, y) => calls[y] - calls[x] || x - y), num = [];
order.forEach((f, i) => { num[f] = i; });

// ---- write
const out = [Buffer.from(b.subarray(0, 8))];
const put = (id, body) => { const c = Buffer.concat(body.map((x) => Buffer.from(x))); out.push(Buffer.from([id, ...enc(c.length)]), c); };
const func = (() => { const r = []; for (let n = at(3); n--;) r.push(uleb()); return r; })();
let types = at(1); const tb = b.subarray(p, get(1).end);
let copyType = -1;
{ let q = p; for (let t = 0; t < types; t++) { const s = q; p = q + 1; const np = uleb(); p += np; const nr = uleb(); p += nr; q = p; if (Buffer.from(b.subarray(s, q)).toString('hex') === '60027f7f00') copyType = t; } }
const newType = added.length && copyType < 0; if (newType) copyType = types++;
for (const s of sect) {
  const raw = b.subarray(s.at, s.end);
  if (s.id === 1) put(1, [enc(types), tb, newType ? [0x60, 2, 0x7f, 0x7f, 0] : []]);
  else if (s.id === 3) put(3, [enc(F), ...order.map((f) => enc(func[f] ?? copyType))]);
  else if (s.id === 6) { at(6); put(6, [enc(G + globals.length), b.subarray(p, s.end), ...globals]); } else if (s.id === 7) {
    const r = []; let n = at(7); r.push(enc(n));
    while (n--) { const q = p, l = uleb(); p += l; const k = b[p++]; r.push(b.subarray(q, p)); const i = uleb(); r.push(enc(k === 0 ? num[i] : i)); }
    put(7, r);
  } else if (s.id === 8) { p = s.at; put(8, [enc(num[uleb()])]); } else if (s.id === 9) {
    const r = []; let n = at(9); r.push(enc(n));
    while (n--) { // (active, table 0: offset expression, then function numbers)
      const q = p; if (uleb() !== 0 || b[p++] !== 0x41) throw new Error('element segment form'); skip(); p++; r.push(b.subarray(q, p));
      let k = uleb(); r.push(enc(k)); while (k--) r.push(enc(num[uleb()]));
    }
    put(9, r);
  } else if (s.id === 10) {
    put(10, [enc(F), ...order.map((f) => {
      const c = f < code.length ? Buffer.concat([locals[f], ...code[f].map((i) => Buffer.from(i.o === 0x10 ? [0x10, ...enc(num[i.a])] : i.o === 0xd2 ? [0xd2, ...enc(num[i.a])] : bytes(i)))]) : Buffer.from(added[f - code.length]);
      return Buffer.concat([Buffer.from(enc(c.length)), c]);
    })]);
  } else put(s.id, [raw]);
}
const r = Buffer.concat(out);
new WebAssembly.Module(r); // (throws if it does not validate)
writeFileSync(OUT, r);
console.log(`pool: ${b.length} -> ${r.length} bytes (${globals.length} constants, ${added.length} copy functions)`);
