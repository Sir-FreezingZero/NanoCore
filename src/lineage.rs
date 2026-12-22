//! Persistent topology lineage and the operation log.
//!
//! Every vertex, edge and face carries a small integer `tag` that never changes and is
//! never reused. Because entities are immutable and shared, a face that an operation
//! leaves untouched appears in the result with the same tag and needs no record.
//! Everything else is recorded per operation, following OCCT's BRepTools_History:
//!   Modified(from, to)  - `to` replaces `from` (a split gives several records with the
//!                         same `from`; a merge gives several with the same `to`)
//!   Generated(from, to) - `to` was created from `from` (e.g. a fillet face from an edge)
//!   Deleted(from)       - `from` has no image in the result (`to` = 0)
//! Each operation also stores its kind, its serialized parameters and its inputs, so a
//! feature tree can replay it deterministically.

use crate::err::{fail, Code, R, NONE};
use crate::topo::{Rng, Store, S};
use alloc::vec::Vec;

#[repr(u8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum H {
    Modified = 0,
    Generated = 1,
    Deleted = 2,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct HRec {
    pub op: u32,
    pub k: H,
    pub from: u32,
    pub to: u32,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OpRec {
    pub kind: u16,
    /// serialized parameters in `Store::bytes`
    pub params: Rng,
    /// input shapes in `Store::refs`
    pub inputs: Rng,
    pub out: S,
    /// first history record and count
    pub hist: Rng,
}

impl Store {
    /// Open an operation record. Parameters are stored verbatim (deterministic replay).
    pub fn op_begin(&mut self, kind: u16, params: &[u8], inputs: &[S]) -> u32 {
        self.redo.clear();
        let p = Rng { off: self.bytes.len() as u32, n: params.len() as u32 };
        self.bytes.extend_from_slice(params);
        let i = Rng { off: self.refs.len() as u32, n: inputs.len() as u32 };
        self.refs.extend_from_slice(inputs);
        self.ops.push(OpRec { kind, params: p, inputs: i, out: S::NONE, hist: Rng { off: self.hist.len() as u32, n: 0 } });
        self.ops.len() as u32 - 1
    }

    pub fn op_rec(&mut self, op: u32, k: H, from: u32, to: u32) -> R<()> {
        if op as usize + 1 != self.ops.len() {
            return fail(Code::Internal, op, 1.0);
        }
        self.hist.push(HRec { op, k, from, to });
        self.ops[op as usize].hist.n += 1;
        Ok(())
    }

    /// Record that op generated `to` from `from`.
    pub fn op_gen(&mut self, op: u32, from: S, to: S) -> R<()> {
        let (a, b) = (self.tag(from), self.tag(to));
        self.op_rec(op, H::Generated, a, b)
    }

    pub fn op_end(&mut self, op: u32, out: S) {
        self.ops[op as usize].out = out;
    }

    fn recs(&self, op: u32) -> &[HRec] {
        match self.ops.get(op as usize) {
            Some(o) => &self.hist[o.hist.off as usize..(o.hist.off + o.hist.n) as usize],
            None => &[],
        }
    }
    fn images(&self, op: u32, k: H, tag: u32) -> Vec<u32> {
        self.recs(op).iter().filter(|r| r.k == k && r.from == tag).map(|r| r.to).collect()
    }
    /// Tags that replace `tag` in operation `op` (OCCT Modified).
    pub fn modified(&self, op: u32, tag: u32) -> Vec<u32> {
        self.images(op, H::Modified, tag)
    }
    /// Tags generated from `tag` in operation `op` (OCCT Generated).
    pub fn generated(&self, op: u32, tag: u32) -> Vec<u32> {
        self.images(op, H::Generated, tag)
    }
    /// True if `tag` has no image after operation `op` (OCCT IsDeleted).
    pub fn deleted(&self, op: u32, tag: u32) -> bool {
        self.recs(op).iter().any(|r| r.k == H::Deleted && r.from == tag)
    }
    /// Direct ancestors of `tag` over all operations (Modified or Generated).
    pub fn parents(&self, tag: u32) -> Vec<u32> {
        let mut v: Vec<u64> = self.hist.iter().filter(|r| r.to == tag && r.k != H::Deleted).map(|r| r.from as u64).collect();
        crate::math::sort_dedup_u64(&mut v);
        v.into_iter().map(|x| x as u32).collect()
    }
    /// All tags that descend from `tag` through any chain of later operations.
    pub fn descendants(&self, tag: u32) -> Vec<u32> {
        let mut out: Vec<u32> = Vec::new();
        let mut front = alloc::vec![tag];
        // records are in creation order, so one forward pass per generation suffices;
        // bounded by the number of records.
        let mut guard = self.hist.len() + 1;
        while let Some(t) = front.pop() {
            guard -= 1;
            if guard == 0 {
                break;
            }
            for r in self.hist.iter().filter(|r| r.from == t && r.k != H::Deleted) {
                if !out.contains(&r.to) {
                    out.push(r.to);
                    front.push(r.to);
                }
            }
        }
        let mut o: Vec<u64> = out.into_iter().map(|x| x as u64).collect();
        crate::math::sort_u64(&mut o);
        o.into_iter().map(|x| x as u32).collect()
    }
    pub fn op_params(&self, op: u32) -> &[u8] {
        let p = self.ops[op as usize].params;
        &self.bytes[p.off as usize..(p.off + p.n) as usize]
    }
    /// Tag of a vertex, edge or face reference (NONE for other kinds).
    pub fn tag(&self, s: S) -> u32 {
        match s.kind() {
            crate::topo::Kind::Vertex => self.v[s.i()].tag,
            crate::topo::Kind::Edge => self.e[s.i()].tag,
            crate::topo::Kind::Face => self.f[s.i()].tag,
            _ => NONE,
        }
    }
}
