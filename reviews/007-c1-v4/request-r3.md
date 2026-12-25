# Review request 007, round 3 (last round allowed): revised pre-registration (QUESTION.md Version 4, round 2 revision)

**Gate:** design gate before Version 4 is frozen and before its data is fetched
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-19 | **Round:** 3 of 3 (round 1: gemini.md, response.md;
round 2: gemini-r2.md, response-r2.md). After this round Nirbhay decides.

## Claim
None (a test plan): V4-1 (RVS epoch Teff), V4-3 (dust map), V4-4 (bright-star readout).

## Files to read
- reviews/007-c1-v4/gemini-r2.md   [your round-2 review]
- reviews/007-c1-v4/response-r2.md
- QUESTION.md   [from: ## Version 4, revised after review 007 round 2]
- src/c1_v4_spec.py
- src/c1_v4_readout.py
- src/c1_synth_star.py
- src/c1_fit.py

## What to attack
1. Is every round-2 blocker and major finding resolved by the revised text AND by the code? Does the code do what the
   text says (reading order, thresholds, masks, injections, calibration order)?
2. V4-1: does the "cens" injection (truth from colour-derived Teff at the astrometric transits, observed only at the
   surviving RVS epochs) measure the censoring/truncation bias you found? Is the hot-coverage check sound?
3. V4-3: can the five-step reading still give a false DUST EXPLAINS or a false NOT DUST?
4. V4-4: are the split-fraction-matched controls, the 6-transit cells, mixed-gate handling and the either-FoV /
   combined thresholds adequate? Is the 0.25 power bound right?
5. Anything left to choose after the data is seen.
Please mark as BLOCKER only what would make a result wrong or open to choice after the data; mark the rest MAJOR/MINOR.

## Not in scope
V4-2 and V4-5 (later version); Version 3 and review 006 (closed).
