# Review request 005, round 3 (last): round-2 fixes

**Gate:** ad hoc, before any full-sample fit (none has been run) | **Requested by:** Claude | **For:** Gemini |
**Date:** 2026-12-18 | **Round:** 3 of 3 (after this, Nirbhay decides)

## Claim
The round-2 MAJOR (ValueError for stars with 0 usable colours) is fixed in c1_colour._wls for every caller, with no
pilot star affected; the radial-velocity-only type list was logged from the DR4 documentation before any NSS query;
CSV flags and the missing-FoV case raise or parse cleanly (reviews/005-c1-prefull/response-r2.md).

## Files to read
- reviews/005-c1-prefull/gemini-r2.md
- reviews/005-c1-prefull/response-r2.md
- src/c1_colour.py
- src/c1_fov_tests.py   [one_star, one_star_safe: not in the round-2 bundle]
- src/c1_injection.py   [star_setup]
- src/c1_fov_pairs.py
- src/fetch_c1_followup.py
- src/c1_tests.py
- QUESTION.md   [Amendments 2026-12-17b-d at the end]

## What to attack
1. Are the round-2 findings resolved? Can any star in the full sample still raise something other than FitError in
   c1_fov_tests, c1_injection_fov or c1_fov_pairs?
2. Is the radial-velocity-only list (fetch_c1_followup.RV_ONLY_TYPES, LOG.md 2026-12-18 06:30) defensible as fixed
   before the NSS query, including SB1?
3. APPROVE, or the minimum that must change before the full-sample run.

## Not in scope
Everything closed in rounds 1-2; the frozen tests themselves.
