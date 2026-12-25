# Review request 005, round 2: answers to round 1 and Amendment 2026-12-17d

**Gate:** ad hoc, before any full-sample fit (none has been run) | **Requested by:** Claude | **For:** Gemini |
**Date:** 2026-12-17 | **Round:** 2 of 3

## Claim
All six round-1 findings are fixed or turned into pre-registered steps (reviews/005-c1-prefull/response.md):
Fourier-truth guard (0 pilot stars affected), Amendment 2026-12-17c (guards), Amendment 2026-12-17d (Nirbhay's choice:
a secondary [12,13) analysis that adds radial-velocity-only NSS stars, and the [16,17) top-up to 250), pair test with
fitted nulls for the rho's and a full-sample run, and the colour-weighted synthetic ratio s_w = 0.929.

## Files to read
- reviews/005-c1-prefull/gemini.md
- reviews/005-c1-prefull/response.md
- QUESTION.md   [read Amendments 2026-12-17b, c and d at the end; "Version 3, consolidated" is the frozen rule]
- src/c1_injection.py   [star_setup, _curve, MIN_FOURIER_DOF]
- src/c1_injection_fov.py   [you could not check it in round 1]
- src/c1_colour.py   [fit_curve, _wls; you could not check it in round 1]
- src/c1_nss_bright.py
- results/c1_nss_bright.json
- src/fetch_c1_followup.py   [archive steps of amendment d; runs only after the main download]
- src/run_c1_full.py
- src/c1_fov_pairs.py
- results/c1_fov_pairs.json
- src/c1_synth_nu_weighted.py
- results/c1_synth_nu_weighted.json

## What to attack
1. Are the round-1 findings resolved?
2. Amendment 2026-12-17d: is the secondary analysis defined tightly enough before data (which NSS stars, how the
   radial-velocity-only types are chosen, what is reported if [12,13) flags differ)? Is the top-up faithful to the
   frozen "first 250 passing by random_index"?
3. src/fetch_c1_followup.py and the driver: anything that would select the wrong stars or mix the secondary sample
   into the primary?
4. APPROVE, or the minimum that must change before the full-sample run.

## Not in scope
The frozen tests themselves; findings closed in round 1 beyond checking the fixes; full-sample results (none exist).
