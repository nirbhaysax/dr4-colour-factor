# Review request 006, round 3 (last): the colour -> nu_eff conversion test (PF8) and the final claim

**Gate:** G4 (claim review) for C1, round 3 of 3 (round 2: gemini-r2.md, VERDICT APPROVE; answers: response-r2.md)
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-19 | **Round:** 3

## Claim (proposed; the label and wording are Nirbhay's to decide)
As response-r2.md "Claim after round 2", with point 2 replaced after PF8 (response-r2.md, Addendum):
2. Candidate: under every colour -> nu_eff conversion tested (Lindegren 2021; per-star synthetic relations from
   Castelli & Kurucz models with A_V 0, 0.3, 1.0, 2.0 for all stars, or A_V from each star's colour; each also with
   its mean level matched to Lindegren's), calibrated g_t stays 0.63-0.80 in both FoVs, at least 10.8 sigma below 1:
   the chromatic AL shift of RR Lyrae is smaller than colour_factor_al predicts. The dependence of g on BP-RP is
   removed by a synthetic conversion only if all stars share one reddening; with per-star reddening from colour it
   remains (z 4.2-5.4). PF8's reading fixed in advance: UNDECIDED (shortfall holds in every case; colour slope does
   not vanish in the per-star-reddening case).
Points 1, 3, 4, 5 unchanged.

## Files to read
- reviews/006-c1-full/gemini-r2.md   [your round-2 review]
- reviews/006-c1-full/response-r2.md   [answers and the PF8 addendum]
- notes/c1-postfreeze-checks.md   [from: ## PF8]
- src/c1_synth_star.py   [PF8 code]
- src/c1_synth_nu.py   [passbands, spectra, CCM89, synthetic photometry reused by PF8]
- results/c1_synth_star.json
- results/c1_synth_nu.json
- src/c1_postfreeze.py   [prep, czcc_frame, deatt_contrast reused]
- src/c1_fov_tests.py
- src/c1_fit.py
- LOG.md   [from: ## 2026-12-19 11:15 IST]

## What to attack
1. Was PF8 run as written down (notes, PF8), including the mean-aligned variant added after the smoke test? Is the
   alignment the right way to test the conversion's shape, and is the "raw" set still meaningful?
2. Does "g < 1 under every conversion tested" hold up? Which conversion or reddening, not tested here, could bring g
   to 1 (e.g. a different atmosphere grid, pulsation effects on the spectrum, a reddening law other than CCM89 R_V 3.1)?
3. Code: replacing c1_fit.nu_from_colour per star (does it reach every regressor and every model?), the A_V solve,
   linear extrapolation beyond the grid, the calibration with injection ratios made under Lindegren's conversion.
4. Is the proposed claim 2 worded no stronger than PF8 allows, given the UNDECIDED reading?
5. Anything that should stop candidate claims 2 and 3 from leaving the repo.

## Not in scope
The frozen tests; findings closed in rounds 1-2 and in reviews 003-005.
