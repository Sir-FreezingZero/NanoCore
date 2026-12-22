# What is left to do

The list to pick from when looking for the next task. Core = 3D modelling only.

## Next, in the order suggested (22 December 2026)
1. **Rest of defeaturing:** pipe tees and cross holes, whose neighbouring fillets are
   B-spline surfaces (Nano does not extend those yet). 69 test removals only OCCT heals.
2. **Smooth bands:** rebuilding a missing free-form fillet between two curved loops (7 of
   the 12 missing curved faces repair() still leaves open).

## Done
- 22 December 2026: repair of damaged imported files (2,106 of 2,128 against OCCT's 1,660).
- 22 December 2026: filling an opening with a face (`fill`), used by `repair`.
- 22 December 2026: size from 943,908 (with filling) to 842,075 bytes.

## Last piece of the kernel (decided by the user: not before everything else)
- **Text as geometry:** font outlines to faces, for labels and part numbers; goes on
  curved faces with `imprint` + `thicken`. Needs a small font reader. Open question:
  optional add-on file (like nanodraw.js) or built into the core.

## Future options, not planned
- Multithreading (stay single-core for now).
- Smaller display meshes.
- Engineering drawings: separate add-on, `dist/nanodraw.js`, on hold.
