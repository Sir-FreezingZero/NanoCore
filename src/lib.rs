//! Nano Kernel: a compact B-Rep CAD geometry kernel for WebAssembly.
//! Design notes: docs/DESIGN.md. Standing rules: CLAUDE.md.
#![cfg_attr(target_arch = "wasm32", no_std)]
#![feature(core_float_math)]

extern crate alloc;

pub mod api;
pub mod blend;
pub mod boolean;
pub mod build;
pub mod err;
pub mod eval;
pub mod fill;
pub mod fit;
pub mod geom;
pub mod heal;
pub mod cast;
pub mod defeature;
pub mod io;
pub mod isect;
pub mod lineage;
pub mod mass;
pub mod mesh;
pub mod offset;
pub mod pcurve;
pub mod query;
pub mod rollball;
pub mod math;
pub mod serial;
pub mod sketch;
pub mod step;
pub mod sweep;
pub mod tol;
pub mod valid;
pub mod topo;
pub mod xform;

#[cfg(target_arch = "wasm32")]
mod rt;
