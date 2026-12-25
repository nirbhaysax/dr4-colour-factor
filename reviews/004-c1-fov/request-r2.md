# Review request 004, round 2: FoV-dependent chromatic calibration error in DR4 (C1 pilot)

**Gate:** design gate before QUESTION.md Version 3 is frozen and the full sample is downloaded
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-16 | **Round:** 2 (round 1: gemini.md; answers: response.md)

## Claim (revised)
1. DR4's colour_factor_al predicts the chromatic AL shift of RR Lyrae in the preceding field of view (g = 1.049 +-
   0.027) but not in the following one (g = 0.640 +- 0.025): per-star, de-attenuated contrast Delta_g = +0.409 +-
   0.035 (results/c1_fov.json). It survives matched FoV pairs, a per-FoV pseudo-colour, per-FoV 0.25-mag offsets,
   other colours, G instead of 1/F, per-FoV chromatic zero-points and the gate cut (results/c1_fov_tests.json).
2. The opposite-sign k per FoV is absorbed by a chromatic zero-point per FoV (+1.03 / -1.30 mas per um^-1): no flux
   claim. No time claim (within-FoV era contrasts ~2 sigma each).
3. The full-sample rule (notes/c1-full-sample-draft.md items 3-8; QUESTION.md v3 + amendment 2026-12-16b) is one
   consistent specification with separate kill rules.

## Files to read
- reviews/004-c1-fov/gemini.md
- reviews/004-c1-fov/response.md
- QUESTION.md   [Version 3 DRAFT and amendment 2026-12-16b at the end]
- notes/c1-full-sample-draft.md
- LOG.md   [entries dated 2026-12-16 from 21:30]
- src/c1_fit.py
- src/c1_injection.py   [star_setup, simulate]
- src/c1_injection_fov.py
- src/c1_fov_tests.py
- src/c1_fov.py
- results/c1_fov_tests.json
- results/c1_injection_fov.json
- results/c1_fov.json
- results/figures/c1_fov.png
- results/figures/c1_time.png
- data/derived/c1_fov_tests_fits.csv
- verify.py

## What to attack
1. Are the round-1 findings resolved? Which are not?
2. What else could make g lower in the following FoV only (instrument, processing, selection, our model)?
3. Is the rule ready to freeze? What must change before ~1,500 stars are downloaded?

## Not in scope
Blazars, G4, review 003's closed points.
