# What is left to do

The list to pick from when looking for the next task. Core = 3D modelling only.

## Next, in the order suggested (23 December 2026)
1. **Blends still behind OCCT** (12 of 808 on unseen parts): Booleans that lay a free-form
   blend's sides on the faces it came from (most of what is left), a blend whose contact
   should roll on over a face that rises beside it (now cut under it: c4242_3), a smooth
   patch at corners tighter than the fillet (now a crease).
0. **Shells to the outside** (t < 0) about blended pockets and bosses, and beside curved
   walls that lean at the opening; hard shells take 5 to 25 s (each cut a full Boolean).
1a. **Screw threads cut by a swept profile:** refused (the two crossing curves are right, the
   faces between them are not found).
2. **Blend speed on hard cases:** the median on CAD-like parts rose from 33 to
   76 ms (sweep on set 3), and a few take 5 to 13 s.
3. **Round splines:** a cylinder or cone given as a B-spline (lofts, imports) read as what
   it is, as planes now are.
4. **Smooth bands:** rebuilding a missing free-form fillet between two curved loops (7 of
   the 12 missing curved faces repair() still leaves open).

5. **Contact lines in fragments:** where a blend's side touches a free-form or torus face, the
   touching line is traced in pieces (c777_4, c777_75, c101_17: refused); the tool knows that
   line and should hand it to the Boolean.

## Done
- 26 December 2026: working on imported parts: extruding from, cutting into and deleting faces of
  real STEP files many times faster, and failing far less (see "Working on imported parts" in
  NOTES.md).
- 24 December 2026: in NanoCAD beside Open Cascade, every feature; shells checked against the
  wall's definition; sweeps round corners, lofts of unlike sections.
- 23 December 2026: real models from public projects (205 files, 2,974 solids): silently wrong
  cuts 18 -> 0, refused cuts 68 -> 12, import, export and mesh faults they showed.
- 23 December 2026: blends that only OCCT could do: 23 -> 12 of 808 on unseen parts; inside or
  outside of free-form shapes made reliable.
- 23 December 2026: size from 899,979 to 747,930 bytes with the same results.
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
