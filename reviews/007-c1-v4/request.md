# Review request 007: pre-registration of QUESTION.md Version 4 (new-data tests of C1's candidate claims)

**Gate:** design gate before Version 4 is frozen and before any of its data is fetched
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-19 | **Round:** 1 (round 2: request-r2.md)

## Claim
None. This review is of a test plan. Review 006 closed with two candidate claims (decision.md): C2, colour_factor_al
over-predicts RR Lyrae's chromatic AL shift in both FoVs, carried by bright stars and rising with BP-RP; C3, g changes
between the DR3 span and after. Version 4 tests them with data not yet used, by rules fixed before the data is fetched.

## Files to read
- QUESTION.md   [from: ## Version 3, consolidated]
- reviews/006-c1-full/decision.md
- reviews/006-c1-full/gemini-r3.md   [your last review of the results]
- notes/c1-postfreeze-checks.md   [PF1-PF9: what was already tried on the present data]
- src/c1_synth_star.py   [reused by V4-1 and V4-3]
- src/c1_fit.py

## What to attack
1. Does each test (V4-1 ... V4-5) actually discriminate between C2 / C3 and the named alternatives (colour -> nu_eff
   conversion, reddening, bright-star readout, RR Lyrae-specific physics)? Is any reading able to pass whatever happens?
2. Are the readings, thresholds, feasibility gates and partial-data rules complete and fixed enough that nothing is left
   to choose after the data is seen? What is missing (e.g. sample sizes, how a star is counted out, what "calibrated"
   means for the new regressors)?
3. V4-1: is RVS epoch Teff (GSP-Spec, low S/N) with a Fourier fit in phase good enough to carry the regressor? Are the
   quality cuts right? Is the "mean-aligned" regressor the right choice?
4. V4-2: is an internal photon-weighted nu from partially calibrated epoch XP spectra, calibrated with GaiaXPy's
   forward model, sound? Is the feasibility gate sensible?
5. V4-3: SFD98 for halo RR Lyrae at |b| >= 20 deg, CCM89 R_V 3.1: adequate? Better choice?
6. V4-4: is the within-star window-class / gating comparison a fair test of a readout effect, given that the data has
   been seen in aggregate?
7. V4-5: is the Cepheid sample definition sound (crowding, saturation at G < 8, period range, NSS)? Is 300 enough?
8. Wording and multiple testing: is the "discovery" rule right?

## Not in scope
The Version 3 results and review 006's findings (closed).
