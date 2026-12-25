# Review request 006, round 2: C1 full-sample results after the post-freeze checks

**Gate:** G4 (claim review) for C1, round 2 (round 1: gemini.md, VERDICT REVISE; answers: response.md)
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-19 | **Round:** 2

## Claim (revised; every number copied from the files listed; the label and final wording are Nirbhay's to decide)
The frozen verdicts stand (results/c1_tests_full.json; 1,447 stars selected, 1,445 fitted, 1,444 injected). Round 1's
findings were answered with checks written down before they were computed (notes/c1-postfreeze-checks.md, commit
4c39c23; src/c1_postfreeze.py; all EXPLORATORY because they come after the freeze). Proposed claim:
1. Not claimed: a FoV-wide difference in DR4's chromatic response. T1 (Delta g +0.174 +- 0.008) is carried by a
   CCD-to-CCD chromatic pattern in FoV 1: with per FoV x CCD zero-points the calibrated contrast is -0.196 +- 0.015,
   with per-CCD g combined per FoV -0.003 +- 0.012; in FoV 1 the per-CCD zero-points follow DR4's own mean cf across
   AF1-AF9 (slope 0.431 +- 0.043; FoV 2 -0.073 +- 0.075). Interpretation, not claimed (response.md, MAJOR 1): the
   same AF CCDs serve both FoVs and FoV 2's cf spans a similar range, so a detector fault should show in both; one
   confined to FoV 1 points to DR4's chromatic calibration of FoV 1's optical path.
2. Candidate: colour_factor_al over-predicts the chromatic AL shift of RR Lyrae in both FoVs (T2; calibrated g_t
   0.635 / 0.586, czcc 0.412 / 0.602, fccm 0.583 / 0.585; with the global nu-slope ratio 0.846, g_t 0.750 / 0.693),
   most at the bright end (g_FoV2 rises with G by +0.053 +- 0.005 per mag). T2 in [16,17) depends on the nu relation.
3. Candidate: g changes between the DR3 span and after in both FoVs (T7), also with a chromatic zero-point per FoV x
   era (fecz: +0.154 +- 0.013 and +0.091 +- 0.012); the k part of T7 is not claimed (vanishes in fecz).
4. Exploratory only: a common flux term at the bright end (model cz, (k_1 + k_2)/2 = +0.0175, z 7.7 overall; [12,13)
   z 6.4); a FoV half-difference linked to the change of colour_factor_al between paired transits (rho(hd, dcal)
   excess z 4.5 / 3.7 with cz / czcc, while the colour coupling rho(hd, dC) is absorbed).
5. Size on the sky: state what DR4 leaves (parallax shift median 7.31 uas, 95th pct 28.76 uas; 0.21 / 1.39 sigma).
   The "corrected" columns are idealised; a correction with the epoch colour leaves a residual of 54.98 uas rms
   (median) against 59.49 uas uncorrected.
6. Pulsation-only secondary sample (404 stars): Delta g +0.0949 +- 0.0090, flags identical to nssrv and primary.

## Files to read
- reviews/006-c1-full/gemini.md   [your round-1 review]
- reviews/006-c1-full/response.md   [answers to every finding]
- notes/c1-postfreeze-checks.md   [the checks and readings, committed before computing]
- QUESTION.md   [from: ## Version 3, consolidated]
- src/c1_postfreeze.py   [all post-freeze checks]
- results/c1_postfreeze.json   [PF1-PF5, PF7: subset injection, calibrated contrasts, zero-points, pairs, k, regressions]
- results/c1_postfreeze_impact.json   [PF6: size-on-the-sky variants, 5- and 6-parameter projections]
- results/c1_tests_full_nssrv_puls.json
- results/c1_fov_full_nssrv_puls.json
- results/c1_injection_fov_full_nssrv.json   [nssrv injection: failed draws, skipped stars]
- paper/c1_results_table_full.md
- results/c1_tests_full.json
- results/c1_fov_full.json
- src/c1_fit.py
- src/c1_fov_tests.py
- src/c1_fov.py
- src/c1_injection_fov.py
- src/c1_tests.py
- src/c1_results.py
- src/c1_impact.py
- LOG.md   [from: ## 2026-12-18 07:02 IST]
- results/figures/c1_results_full.png

## What to attack
1. Do the post-freeze checks follow notes/c1-postfreeze-checks.md as written (models, subset, readings)? Was any
   reading bent after the fact?
2. Is the revised claim justified by the files, and worded no stronger than they allow? In particular: is "DR4
   over-predicts in both FoVs" (point 2) robust to the colour -> nu_eff conversion, the colour-vs-G model and the
   injection calibration? Is the FoV 1 CCD pattern (point 1) an instrumental chromatic effect, or could it come from
   how cf varies with CCD in DR4's own calibration model? Does the "same CCDs, only FoV 1 affected" argument hold, or is
   there a way a detector-level effect could appear in one FoV only?
3. Code: src/c1_postfreeze.py (subset injection and de-attenuation, czcc / fecz frames, the pair-test extension with
   extra columns, the 6-parameter projection, the zero-point slope) and the round-1 fixes in c1_results.py / c1_tests.py.
4. Is a 299-star, 20-draw injection adequate to calibrate czcc, fccm and fecz (it reproduces the frozen T1 within
   0.007)?
5. Anything that should stop the candidate claims 2 and 3 from leaving the repo.

## Not in scope
The frozen tests; the pilot; findings closed in reviews 003-005.
