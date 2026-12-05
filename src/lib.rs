//! Nano Kernel: a compact B-Rep CAD geometry kernel for WebAssembly.
//! Design notes: docs/DESIGN.md. Standing rules: CLAUDE.md.
#![cfg_attr(target_arch = "wasm32", no_std)]
#![feature(core_float_math)]

extern crate alloc;

pub mod api;
pub mod err;
pub mod geom;
pub mod lineage;
pub mod math;
pub mod tol;
pub mod topo;

#[cfg(target_arch = "wasm32")]
mod rt;
