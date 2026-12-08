# Regression against OCCT, 2026-12-07 (commit after bd60ffb)

Comparator: tools/occt_fuzz.py (volume 1e-6, area 1e-5; Monte Carlo referee where they differ).

| set | parts | ok | OCCT bad | gap | FAIL |
|---|---|---|---|---|---|
| CSG seeds 1-7, 21, 23 | 1800 | 1773 | 18 | 0 | 9 |
| blend seeds 11, 12, 22, 24 | 540 | 377 | 146 | 5 | 12 |
| everyday parts | 37 | 33 | 3 | 1 | 0 |
| free-form fillets | 8 | 8 | 0 | 0 | 0 |
| features | 13 | 11 | 0 | 0 | 2 (OCCT empty; ours equal the closed forms) |
| oblique corners | 9 | 9 | 0 | 0 | 0 |

ok = equal to OCCT; OCCT bad = OCCT fails or is invalid (hollows mostly; ours checked by
Monte Carlo where noted in NOTES); gap = kernel Unsupported where OCCT succeeds.

Remaining FAILs:
- kernel errors (clean, no wrong result): f2_120, f2_140, f3_160, f5_146, f7_90 (tori,
  NotClosed); f12_42, f22_148, f24_84 (Topology); f22_2 (SelfIntersect); f22_63, f24_47
  (Geometry); f22_133, f24_74 (NotClosed)
- solid counts differ: f2_138, f5_26, f24_50 (OCCT splits a touching result into more solids)
- volumes differ: f6_112 (Monte Carlo sides with the kernel), f23_164 (volume equal, OCCT
  area wrong), f22_102 9e-7, f24_99 2.6e-6, f24_52 1.9e-4
- gaps: f12_78, f12_89, f24_8, f24_44, f11_72 (Unsupported)

Update (after the blend interference check and the pocket-rim mitre): f24_52 is refused
(the r 2 fillet would cut through a 0.5 wall; OCCT's result is not a fillet either);
f24_99 now equals OCCT. Corner battery 13 parts: 12 equal to OCCT, 1 where OCCT is off and
ours equals the closed form.
