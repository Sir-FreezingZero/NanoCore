# What is left to do

The list to pick from when looking for the next task. Core = 3D modelling only.

## Next, in the order suggested (21 December 2026)
1. **Repair of damaged imported files.** Collect broken STEP files, measure against
   OCCT's ShapeFix, fix what fails most.
2. **Filling an n-sided hole with a smooth surface** (BRepOffsetAPI_MakeFilling). Also
   gives repair a way to close missing faces.
3. **Rest of defeaturing:** pipe tees and cross holes, whose neighbouring fillets are
   B-spline surfaces (Nano does not extend those yet). 69 test removals only OCCT heals.

## Last piece of the kernel (decided by the user: not before everything else)
- **Text as geometry:** font outlines to faces, for labels and part numbers; goes on
  curved faces with `imprint` + `thicken`. Needs a small font reader. Open question:
  optional add-on file (like nanodraw.js) or built into the core.

## Future options, not planned
- Multithreading (stay single-core for now).
- Smaller display meshes.
- Engineering drawings: separate add-on, `dist/nanodraw.js`, on hold.
