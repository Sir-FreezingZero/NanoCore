# What is left to do

The list to pick from when looking for the next task. Core = 3D modelling only.

## Next, in the order suggested (23 December 2026)
0. **Size:** 21 bytes under the 900,000 target; blends (158 KB) are the place to look.
1. **Blends still behind OCCT** (55 of 784 on unseen parts): Booleans that lay a free-form
   blend next to a face it touches, edges ending at walls that are splines or slant two
   ways, a smooth patch at corners tighter than the fillet (now a crease).
2. **Blend speed on hard cases:** the median on CAD-like parts rose from 33 to
   76 ms (sweep on set 3), and a few take 5 to 13 s.
3. **Round splines:** a cylinder or cone given as a B-spline (lofts, imports) read as what
   it is, as planes now are.
4. **Smooth bands:** rebuilding a missing free-form fillet between two curved loops (7 of
   the 12 missing curved faces repair() still leaves open).

## Done
- 23 December 2026: clean-up of the code: no function over 250 lines (were up to 1,135), the
  big modules one file per step, a regression check that cannot overwrite its own records.
- 22 December 2026: blends on random CAD-like parts (only OCCT 225 -> 55 of 784, only Nano
  76 -> 180); hyperbolas and parabolas in STEP; chamfers on edges with a changing section.
- 22 December 2026: defeaturing finished: 635 of 1,117 test removals (OCCT 556); the 26
  only OCCT heals are mostly removals without a sensible answer.
- 22 December 2026: repair of damaged imported files (2,107 of 2,128 against OCCT's 1,660).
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
