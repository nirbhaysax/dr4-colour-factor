# Review request 004, round 4 (confirmation, agreed by Nirbhay): FoV-dependent chromatic calibration in DR4 (C1)

**Gate:** design gate before QUESTION.md "Version 3, consolidated" is frozen and the full sample is downloaded
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-17 | **Round:** 4 (confirmation; rounds 1-3 used up,
Nirbhay asked for this one). Answer APPROVE if the rule can be frozen as written, else REVISE with only what blocks it.

## Claim (reframed after round 3)
1. In the following FoV, DR4's colour_factor_al predicts ~0.6 of the chromatic AL shift of RR Lyrae, in both the
   within-transit (CCD-to-CCD) part (g_w = 0.652 +- 0.029) and the transit-to-transit part (g_t = 0.568 +- 0.038),
   injection-calibrated (results/c1_fov.json, "gs").
2. The FoVs differ: pooled Delta_g = +0.409 +- 0.035; within part +0.459 +- 0.039; transit part +0.260 +- 0.087.
3. FoV 1's pooled g ~1 rests mostly on the CCD-to-CCD pattern (g_w 1.100, g_t 0.865 +- 0.073), which is degenerate
   with CCD-dependent chromatic zero-points (czcc, raw: 0.758); so no "FoV 1 is calibrated" claim.

## Files to read
- reviews/004-c1-fov/gemini-r3.md
- reviews/004-c1-fov/response-r3.md
- QUESTION.md   [read the last section, "Version 3, consolidated"; the rest is the record]
- notes/c1-full-sample-draft.md
- src/c1_fit.py
- src/c1_fov_tests.py
- src/c1_injection_fov.py
- src/c1_fov.py
- tests/test_thin_stars.py
- data/derived/c1_smoke_thin.json
- results/c1_fov.json
- reviews/004-c1-fov/extract-r4.json   [code-written subset of results/c1_fov_tests.json and c1_injection_fov.json:
  every key c1_fov.py reads for models fov, fe, cz, gs, plus czcc, fccm, fcc and skip counts; the full JSONs pushed
  the round-3 bundle to ~824k tokens]

## What to attack
1. Are round-3 findings resolved?
2. Is the consolidated rule (tests 1-7) consistent with the code, and is anything missing that would make a full-sample
   result uninterpretable? In particular: is the g_w / g_t split set up correctly (src/c1_fov_tests.gsplit_columns),
   and is it right that the injection (g_w = g_t = g_true) calibrates it?
3. APPROVE to freeze, or the minimum that must change.

## Not in scope
Blazars, G4, earlier rounds' closed points, the not-yet-written full-sample loader (draft item 7a).
