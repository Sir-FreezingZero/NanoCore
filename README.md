# Nano Kernel

A B-rep CAD kernel written from scratch in Rust (`no_std`), compiled to WebAssembly:
about 690 KB of wasm plus a small ES module with TypeScript declarations. Solids,
Booleans, fillets and chamfers, shells, offsets, drafts, lofts and sweeps, patterns,
healing, exact mass properties, queries, history, tessellation, and STEP / STL / glTF /
OBJ / native files.

- Use it: [docs/GETTING_STARTED.md](docs/GETTING_STARTED.md), reference [docs/API.md](docs/API.md)
- What works and how it was verified (against OCCT): [CAPABILITIES.md](CAPABILITIES.md)
- Design: [docs/DESIGN.md](docs/DESIGN.md); engineering notes and known limits: [NOTES.md](NOTES.md)

Build: `tools/build.sh` (needs the Rust toolchain with `wasm32-unknown-unknown` sources and
binaryen's `wasm-opt`; see NOTES.md) writes the package to `dist/`. Tests:
`tools/test_all.sh`.
