# Review request 004, round 3 (last round): FoV-dependent chromatic calibration error in DR4 (C1 pilot)

**Gate:** design gate before QUESTION.md Version 3 is frozen and the full sample is downloaded
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-17 | **Round:** 3 of 3 (round 1: gemini.md + response.md;
round 2: gemini-r2.md + response-r2.md). After this round Nirbhay decides open points.

## Claim (unchanged in substance)
1. Pooled per-FoV model (a): g = 1.049 +- 0.027 (preceding FoV) vs 0.640 +- 0.025 (following), Delta_g = +0.409 +-
   0.035; model (c) with per-FoV chromatic zero-points, now injection-calibrated: Delta_g = +0.444 +- 0.035,
   Delta_k = +0.005 +- 0.021 (no flux claim). DR4 nu slope: Delta_g = +0.469 +- 0.040, g_FoV1 = 1.202 +- 0.031.
2. Rules (QUESTION.md amendment 2026-12-17, draft items 5-7a [r5]) are one-sided / sign-consistent.

## What changed since round 2
See response-r2.md. Code: src/c1_fit.py (guards, rank test), src/c1_injection_fov.py ("G2fovcz"), src/c1_fov.py ("cz",
"czfov", "_dr4nu"), src/c1_fov_tests.py ("czc", "fcc", cf diagnostics, skip counts, options), tests/test_thin_stars.py,
verify.py (ALL PASS, 18,812 C1 keys). No earlier number changed.

## Files to read
- reviews/004-c1-fov/gemini-r2.md
- reviews/004-c1-fov/response-r2.md
- QUESTION.md   [Version 3 DRAFT and both amendments at the end]
- notes/c1-full-sample-draft.md
- LOG.md   [entries dated 2026-12-17]
- src/c1_fit.py
- src/c1_injection_fov.py
- src/c1_fov_tests.py
- src/c1_fov.py
- tests/test_thin_stars.py
- data/derived/c1_smoke_thin.json
- results/c1_fov_tests.json
- results/c1_injection_fov.json
- results/c1_fov.json
- data/derived/c1_fov_tests_fits.csv
- verify.py

## What to attack
1. Are round-2 findings resolved? Which are not?
2. The per-CCD result (response-r2.md finding 4, "fcc"): per-CCD g averages 0.747 (FoV 1) vs 0.607 (FoV 2), a contrast
   of 0.140 +- 0.040 (raw), against 0.38 raw for the pooled g. What does the pooled g measure that the per-CCD g does
   not (CCD-to-CCD contrasts of cf within a transit vs transit-to-transit colour change)? Should the primary model,
   or the claim, change before freezing (e.g. a per-CCD model calibrated by injection, or both reported with
   separate rules)? Is there a mistake in how "fcc" is set up (g and k per FoV x CCD, AL offsets per FoV x window
   class, per-transit random effect tau)?
3. Is the rule ready to freeze? Name anything that must still change before ~1,500 stars are downloaded.

## Not in scope
Blazars, G4, review 003's closed points.
