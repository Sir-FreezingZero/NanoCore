# IGES import (removed from the kernel, kept for reference)

IGES import was built and then removed (2026-12-19): the kernel supports STEP and STL
only. This folder is not compiled or shipped. It holds what is needed to bring IGES
back:

- `iges.rs.txt`: the reader (`src/iges.rs` at commit 6a4feaa), about 45 KB of wasm.
- `m11_iges.rs.txt`, `m12.test.mjs.txt`: its Rust and JS tests.
- The test files (`tests/models/iges/`) are in git history at 6a4feaa.

## How it worked

The reader parses the S/G/D/P sections: 80-column records, with or without line ends.
Parameters are free-format with D exponents and Hollerith strings. From the global
section it takes the delimiters, the units (flag 14, converted to mm) and the resolution
(field 19, the sewing tolerance). Transforms (124) are chained.

- **Curves:**
  - 110 line;
  - 100 arc (frame from the transformed start point; full circle when start = end);
  - 104 conic: an ellipse exactly; parabola and hyperbola as a rational quadratic,
    weight w² = −B(P0,P2) / 2Q(P1);
  - 102 composite;
  - 106 copious data as a degree-1 B-spline;
  - 112 parametric spline, each cubic segment converted to Bezier;
  - 126 B-spline.
- **Surfaces:**
  - 128 B-spline: IGES control points run u fastest, so they are transposed;
  - 108, 190 to 198 analytic (194's angle in degrees);
  - 120 revolution: a circle becomes a sphere or torus, a line a cylinder, cone or plane.
    The full generatrix circle would otherwise cover a sphere twice;
  - 122 extrusion;
  - 118 ruled: both rails interpolated at the same parameters;
  - 114 bicubic patches converted to Bezier form;
  - 140 offset.
- **Faces** were assembled by the STEP reader's `assemble` through a `Reader::face_of`
  hook (own surface record, retry with edge splits). `chain` joins the 3D pieces head to
  tail:
  - a closed piece is turned round only if that is clearly better (ties broke it);
  - a piece retracing an earlier one is the same edge used backwards (seam).
- **Loop orientation:** loops are reversed if the face's coarse area (`mass::face`,
  fast) is negative. On B-rep faces the face is then turned back. A 120's swapped
  parameters flip the normal.
- **Parameter-space curves** (142 BPTR, 508 CURV) on B-spline surfaces became the pcurves:
  - linearly reparameterised when the surface along them stays on the 3D curve;
  - else matched point by point (`pcurve::follow`).
  A side table `Reader::given` was read first in `Reader::pcurve`. This made B-rep imports
  5 to 12 times faster.
- **Untrimmed surfaces** (144 with N1 = 0, or a free 128/114): four iso-curve edges.
  - Corners are merged at the resolution.
  - A collapsed side is a pole.
  - Coinciding sides are one seam, only where the surface is periodic that way.
- **B-rep (186/514/510/508/504/502):**
  - vertex and edge lists are parsed once into tables, since one list usually holds
    everything (otherwise quadratic);
  - an edge's curve is reversed when it runs from the end vertex.
- **Roots:** entities with subordinate switch 00 or 02, plus bodies that are members of
  402 groups. Free curves became wires.
- **Sewing:** `heal::sew` per 402 group. Closed shells inside another (box test, then a
  vote of probe points inside faces with `boolean::classify_all`) became its voids,
  oriented by `Reader::nested`.

## What stayed in the kernel (general fixes found through IGES)

- path-following projections in `pcurve::compute` on every surface type;
- the dimensionally consistent pole test;
- `pcurve::follow`;
- revolution poles inside a generatrix (`pole_v`);
- sewing:
  - `heal::carry` keeps a face's own pcurve on merged edges;
  - coincident edges of one face become a seam;
  - control-hull boxes;
- mass:
  - breakpoints where curved pcurves cross surface knots;
  - the 4-point rule on line pcurves only;
- nesting by vote with prepared classification.

## Results when removed

- The 14 OCCT-written models matched their STEP imports, typically to 1e-11, in both IGES
  forms.
- OCCT's hammer sample was valid, where OCCT's own result is not.
- B-rep IGES was often faster than OCCT's reader (11752: 306 ms against 752 ms).
- Trimmed-surface IGES was still slower than OCCT's read plus sew on some files.

## To restore

1. Copy `iges.rs.txt` to `src/iges.rs` and add `pub mod iges;` to `src/lib.rs`.
2. Restore `Reader::face_of`, the `given` field and its lookup in `Reader::pcurve`, and
   `pub(crate)` on `iso` and `fit_c2` (see the diff of the removal commit).
3. Restore `nk_iges_read` (`api_snippet.txt`) and `importIges` in `js/nano.js` and
   `js/nano.d.ts`, plus the tests and `tests/models/iges/` from 6a4feaa.
